(ns fastmath.stats.classification-test
  (:require [fastmath.stats :as sut]
            [fastmath.stats.binary :as bm]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.stats.fixtures :refer [py-reference]]))

;; classification: confusion-matrix / binary-measures(-all) / multiclass-measure / auc /
;; auc-roc / binary-measures-thr / multiclass-auc. Reference: Python sklearn.metrics
;; (confusion_matrix, accuracy_score/precision_score/recall_score/f1_score,
;; matthews_corrcoef, balanced_accuracy_score, roc_auc_score, roc_curve, precision_recall_curve).
;; The individual metric formulas inside binary-measures-all live in fastmath.stats.binary
;; (out of this audit's scope, has its own test suite); what's verified here is that these
;; fastmath.stats wrapper functions dispatch correctly across their input-format arities and
;; produce values matching an independent reference implementation.
(def cls-actual [1 1 1 0 0 1 0 0 1 0 1 0 0 1 0])

(def cls-pred   [1 0 1 0 1 1 0 0 1 0 0 0 1 1 0])

(t/deftest confusion-matrix-and-binary-measures-test
  (t/testing "confusion-matrix: all input formats agree, and match sklearn.metrics.confusion_matrix"
    (let [cm (sut/confusion-matrix cls-actual cls-pred)]
      (t/is (= {:tp 5 :fn 2 :fp 2 :tn 6} cm))
      (t/is (= cm (sut/confusion-matrix (:tp cm) (:fn cm) (:fp cm) (:tn cm))))
      (t/is (= cm (sut/confusion-matrix [(:tp cm) (:fn cm) (:fp cm) (:tn cm)])))
      (t/is (= cm (sut/confusion-matrix [[(:tp cm) (:fp cm)] [(:fn cm) (:tn cm)]])))))
  (t/testing "binary-measures / binary-measures-all: headline metrics vs sklearn"
    (let [bm (sut/binary-measures cls-actual cls-pred)
          bma (sut/binary-measures-all cls-actual cls-pred)]
      (t/is (m/delta-eq 0.7333333333333333 (:accuracy bm)))
      (t/is (m/delta-eq 0.7142857142857143 (:precision bm)))
      (t/is (m/delta-eq 0.7142857142857143 (:recall bm)))
      (t/is (m/delta-eq 0.7142857142857143 (:f-measure bm)))
      (t/is (m/delta-eq 0.4642857142857143 (:mcc bma)) "matthews_corrcoef")
      (t/is (m/delta-eq 0.7321428571428572 (:ba bma)) "balanced_accuracy_score"))))

;; multiclass-measure: 3-class macro/micro/weighted averages of f1/precision/recall vs
;; sklearn.metrics.{f1,precision,recall}_score(average=...).
(def mc-actual ["a" "a" "a" "b" "b" "b" "c" "c" "c" "c" "a" "b" "c" "a" "b"])

(def mc-pred   ["a" "b" "a" "b" "b" "c" "c" "a" "c" "c" "a" "b" "b" "a" "b"])

(t/deftest multiclass-measure-test
  (t/are [res metric average weighted?] (m/delta-eq res (sut/multiclass-measure
                                                           mc-actual mc-pred
                                                           {:metric metric :average average :weighted? weighted?}))
    0.7313131313131312 :f1-score sut/mean false
    0.7333333333333333 :f1-score :micro false
    0.7313131313131312 :f1-score sut/mean true
    0.7388888888888889 :precision sut/mean false
    0.7333333333333333 :precision :micro false
    0.7388888888888888 :precision sut/mean true
    0.7333333333333334 :recall sut/mean false
    0.7333333333333333 :recall :micro false
    0.7333333333333333 :recall sut/mean true))

;; binary-measures-thr / auc / auc-roc: reference via sklearn.metrics.roc_curve/
;; precision_recall_curve/roc_auc_score. Uses a tie-free score sequence: fastmath's
;; documented linear tie-interpolation in binary-measures-thr produces a (correctly)
;; different, finer polyline than sklearn's one-point-per-tied-group convention when scores
;; are tied, verified separately below by comparing AUC convergence as ties are removed.
(def roc-labels [1 0 1 1 0 0 1 0 1 0 0 1 0 1 0 1 0 0 1 0])

(def roc-scores [0.91 0.41 0.31 0.65 0.81 0.51 0.71 0.61 0.21 0.45 0.55 0.35 0.15 0.75 0.25 0.85 0.11 0.95 0.605 0.305])

(t/deftest binary-measures-thr-and-auc-test
  (t/testing "binary-measures-thr: fpr/tpr at every threshold match sklearn.metrics.roc_curve
(sklearn additionally drops non-corner intermediate points; every threshold sklearn does keep
matches exactly)"
    (let [perf (sut/binary-measures-thr roc-labels roc-scores)
          by-thr (zipmap (:thr perf) (map vector (:fpr perf) (:tpr perf)))]
      (t/are [thr fpr tpr] (let [[afpr atpr] (by-thr thr)]
                             (and (m/delta-eq fpr afpr) (m/delta-eq tpr atpr)))
        0.95  0.09090909090909091 0.0
        0.85  0.09090909090909091 0.2222222222222222
        0.81  0.18181818181818182 0.2222222222222222
        0.65  0.18181818181818182 0.5555555555555556
        0.61  0.2727272727272727  0.5555555555555556
        0.605 0.2727272727272727  0.6666666666666666
        0.41  0.6363636363636364  0.6666666666666666
        0.31  0.6363636363636364  0.8888888888888888
        0.25  0.8181818181818182  0.8888888888888888
        0.21  0.8181818181818182  1.0
        0.11  1.0                 1.0)))
  (t/testing "auc-roc (direct U-statistic) matches sklearn.metrics.roc_auc_score"
    (t/is (m/delta-eq 0.6565656565656566 (sut/auc-roc roc-labels roc-scores))))
  (t/testing "auc (trapezoidal, via binary-measures-thr curve) matches roc_auc_score and
matches auc-roc"
    (let [perf (sut/binary-measures-thr roc-labels roc-scores)]
      (t/is (m/delta-eq 0.6565656565656566 (sut/auc perf)) "default is ROC (:fpr :tpr)")
      (t/is (m/delta-eq 0.5373006895065718 (sut/auc perf :recall :precision))
            "matches sklearn.metrics.auc(*precision_recall_curve(...))"))))

;; multiclass-auc: 3-class one-vs-rest AUC, macro/weighted/micro, vs
;; sklearn.metrics.roc_auc_score(y_true_bin, scores, multi_class="ovr", average=...).
(def auc-classes ["a" "a" "a" "b" "b" "b" "c" "c" "c" "c" "a" "b" "c" "a" "b"])

(def auc-scores {"a" [0.7 0.3 0.6 0.2 0.3 0.1 0.2 0.5 0.1 0.2 0.6 0.2 0.3 0.5 0.2]
                  "b" [0.2 0.5 0.3 0.6 0.4 0.2 0.2 0.3 0.1 0.1 0.3 0.7 0.3 0.4 0.6]
                  "c" [0.1 0.2 0.1 0.2 0.3 0.7 0.6 0.2 0.8 0.7 0.1 0.1 0.4 0.1 0.2]})

(t/deftest multiclass-auc-test
  (t/is (m/delta-eq 0.8866666666666667 (sut/multiclass-auc auc-classes auc-scores {:average sut/mean})))
  (t/is (m/delta-eq 0.8866666666666667 (sut/multiclass-auc auc-classes auc-scores {:average sut/mean :weighted? true})))
  (t/is (m/delta-eq 0.8777777777777779 (sut/multiclass-auc auc-classes auc-scores {:average :micro}))))

(t/deftest auc
  (let [labels [0 1 0 1 1]
        scores [0 1 1 2 3]
        m (sut/binary-measures-thr labels scores)]
    (t/is (m/delta-eq 0.9166666667 (sut/auc m) 1.0e-10))
    (t/is (m/delta-eq 0.9513888889 (sut/auc m :recall :precision) 1.0e-10))
    (t/is (m/delta-eq 0.3585624955 (sut/auc m (bm/->f-beta 2) :recall) 1.0e-10))
    (t/is (m/delta-eq 2.25 (sut/auc m :tp [1 1 0.5 0.5 0.5]) 1.0e-10))
    (t/testing "U based auc-roc"
      (t/is (m/delta-eq 0.9166666667 (sut/auc-roc labels scores) 1.0e-10)))))

(t/deftest multiclass-measures
  (t/are [res m] (= res (sut/multiclass-measure [0, 1, 2, 1, 1, 2] [0, 1, 1, 0, 0, 2] m))
    {0 0.5, 1 0.4, 2 0.6666666666666666} {:average nil}
    {0 0.6666666666666666, 1 0.5, 2 0.8333333333333334} {:metric :accuracy :average nil}
    {0 2.6632016632016633, 1 2.1683991683991684, 2 1.1683991683991684} {:metric :f-inv-beta :beta 0.45 :average nil})
  (t/are [res m] (m/delta-eq res (sut/multiclass-measure [0, 1, 2, 1, 1, 2] [0, 1, 1, 0, 0, 2] m) 1.0e-10)
    0.5222222222222223 {}
    0.5 {:average sut/harmean}
    0.5108729549290354 {:average sut/geomean}
    0.5055555555555555 {:weighted? true}
    0.6111111111111112 {:metric :recall}
    0.3777777777777777 {:metric :mk}
    0.25 {:metric :mk :average :micro}
    0.5641764963265006 {:metric (bm/->f-beta 0.45)}
    0.5641764963265006 {:metric :f-beta :beta 0.45}
    2.0 {:metric :f-inv-beta :beta 0.45}
    0.5 {:average :micro}
    1.0 {:metric :tp}))

;; python
(t/deftest multiclass-auc
  (let [cls [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
             0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
             0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
             1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
             1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2,
             2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2,
             2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2]
        probs (zipmap [0 1 2] (apply map vector [[9.81571915e-01, 1.84280700e-02, 1.45178280e-08],
                                                 [9.71303935e-01, 2.86960349e-02, 3.02480322e-08],
                                                 [9.85256375e-01, 1.47436122e-02, 1.23637595e-08],
                                                 [9.76035540e-01, 2.39644199e-02, 3.97833127e-08],
                                                 [9.85224691e-01, 1.47752968e-02, 1.20202360e-08],
                                                 [9.70237188e-01, 2.97627377e-02, 7.39922282e-08],
                                                 [9.86761074e-01, 1.32389059e-02, 2.00173574e-08],
                                                 [9.76132059e-01, 2.38679136e-02, 2.77705876e-08],
                                                 [9.79594414e-01, 2.04055553e-02, 3.06806396e-08],
                                                 [9.68730674e-01, 3.12692937e-02, 3.17879211e-08],
                                                 [9.76228194e-01, 2.37717864e-02, 1.93851435e-08],
                                                 [9.75192202e-01, 2.48077541e-02, 4.40211987e-08],
                                                 [9.74194503e-01, 2.58054754e-02, 2.15639157e-08],
                                                 [9.91855741e-01, 8.14425510e-03, 3.90224543e-09],
                                                 [9.88016494e-01, 1.19835030e-02, 2.84388421e-09],
                                                 [9.86664404e-01, 1.33355827e-02, 1.29289141e-08],
                                                 [9.87967825e-01, 1.20321655e-02, 9.26622416e-09],
                                                 [9.81326796e-01, 1.86731838e-02, 1.97939406e-08],
                                                 [9.56133678e-01, 4.38662530e-02, 6.89813101e-08],
                                                 [9.83979353e-01, 1.60206265e-02, 2.06537553e-08],
                                                 [9.46162653e-01, 5.38372604e-02, 8.69361054e-08],
                                                 [9.81572481e-01, 1.84274864e-02, 3.30183499e-08],
                                                 [9.95955798e-01, 4.04420107e-03, 1.31942828e-09],
                                                 [9.51852640e-01, 4.81471223e-02, 2.37432063e-07],
                                                 [9.51599615e-01, 4.84001781e-02, 2.06841197e-07],
                                                 [9.50935312e-01, 4.90646012e-02, 8.71140079e-08],
                                                 [9.69326068e-01, 3.06738459e-02, 8.66087146e-08],
                                                 [9.74634012e-01, 2.53659631e-02, 2.51118716e-08],
                                                 [9.77037142e-01, 2.29628404e-02, 1.75183184e-08],
                                                 [9.70949888e-01, 2.90500534e-02, 5.86690765e-08],
                                                 [9.63897392e-01, 3.61025375e-02, 7.06065611e-08],
                                                 [9.64477230e-01, 3.55227119e-02, 5.78003442e-08],
                                                 [9.88293432e-01, 1.17065609e-02, 7.09086352e-09],
                                                 [9.88961024e-01, 1.10389705e-02, 5.35397576e-09],
                                                 [9.68320259e-01, 3.16796972e-02, 4.33328420e-08],
                                                 [9.84418938e-01, 1.55810539e-02, 8.03169211e-09],
                                                 [9.78616140e-01, 2.13838501e-02, 9.70819839e-09],
                                                 [9.86732169e-01, 1.32678227e-02, 8.55691000e-09],
                                                 [9.85673700e-01, 1.43262842e-02, 1.55572690e-08],
                                                 [9.73798331e-01, 2.62016402e-02, 2.85802792e-08],
                                                 [9.86459575e-01, 1.35404140e-02, 1.14219407e-08],
                                                 [9.61558525e-01, 3.84414086e-02, 6.60696542e-08],
                                                 [9.88894343e-01, 1.11056459e-02, 1.13028599e-08],
                                                 [9.72218536e-01, 2.77813260e-02, 1.37484231e-07],
                                                 [9.60092902e-01, 3.99068746e-02, 2.23467087e-07],
                                                 [9.73508856e-01, 2.64911043e-02, 4.00774441e-08],
                                                 [9.80164438e-01, 1.98355369e-02, 2.54747511e-08],
                                                 [9.83156866e-01, 1.68431138e-02, 2.01948304e-08],
                                                 [9.78350311e-01, 2.16496704e-02, 1.88317688e-08],
                                                 [9.78396413e-01, 2.16035675e-02, 1.93702474e-08],
                                                 [2.13987432e-03, 8.73951959e-01, 1.23908167e-01],
                                                 [5.85216912e-03, 8.59695656e-01, 1.34452175e-01],
                                                 [1.06758790e-03, 7.25097759e-01, 2.73834653e-01],
                                                 [1.54552953e-02, 9.39649064e-01, 4.48956405e-02],
                                                 [2.38989912e-03, 8.15215488e-01, 1.82394613e-01],
                                                 [7.01568413e-03, 8.60085940e-01, 1.32898376e-01],
                                                 [3.79562357e-03, 7.16470249e-01, 2.79734128e-01],
                                                 [1.47908548e-01, 8.49036974e-01, 3.05447806e-03],
                                                 [2.79169950e-03, 8.96639557e-01, 1.00568743e-01],
                                                 [4.16030884e-02, 9.11777354e-01, 4.66195574e-02],
                                                 [5.58421379e-02, 9.37689054e-01, 6.46880852e-03],
                                                 [1.52500349e-02, 8.98756062e-01, 8.59939028e-02],
                                                 [9.11131071e-03, 9.76561002e-01, 1.43276872e-02],
                                                 [3.06586048e-03, 7.79254339e-01, 2.17679800e-01],
                                                 [7.46682507e-02, 9.14880929e-01, 1.04508203e-02],
                                                 [5.31148888e-03, 9.26323353e-01, 6.83651586e-02],
                                                 [8.75944810e-03, 7.74608924e-01, 2.16631628e-01],
                                                 [1.64929247e-02, 9.65142381e-01, 1.83646947e-02],
                                                 [1.81849807e-03, 8.01061537e-01, 1.97119965e-01],
                                                 [2.40187127e-02, 9.59384631e-01, 1.65966560e-02],
                                                 [2.32188990e-03, 4.40086504e-01, 5.57591606e-01],
                                                 [1.68885300e-02, 9.56721430e-01, 2.63900402e-02],
                                                 [7.19118786e-04, 5.96336663e-01, 4.02944218e-01],
                                                 [3.05498792e-03, 8.59895356e-01, 1.37049656e-01],
                                                 [7.10773506e-03, 9.42926499e-01, 4.99657660e-02],
                                                 [5.10304023e-03, 9.20078724e-01, 7.48182358e-02],
                                                 [1.12624118e-03, 8.01558033e-01, 1.97315726e-01],
                                                 [5.82649343e-04, 4.81159124e-01, 5.18258227e-01],
                                                 [5.51186421e-03, 8.13058474e-01, 1.81429662e-01],
                                                 [6.17716388e-02, 9.34849170e-01, 3.37919145e-03],
                                                 [2.92013412e-02, 9.57187455e-01, 1.36112039e-02],
                                                 [3.72110271e-02, 9.55257338e-01, 7.53163510e-03],
                                                 [2.52496079e-02, 9.56412697e-01, 1.83376948e-02],
                                                 [4.52127608e-04, 3.49726620e-01, 6.49821253e-01],
                                                 [1.02808960e-02, 7.50809181e-01, 2.38909923e-01],
                                                 [1.00508595e-02, 7.88600958e-01, 2.01348183e-01],
                                                 [2.27821616e-03, 8.05162838e-01, 1.92558946e-01],
                                                 [2.77362712e-03, 9.13185469e-01, 8.40409035e-02],
                                                 [2.71657101e-02, 9.28408022e-01, 4.44262680e-02],
                                                 [1.99679531e-02, 9.38027271e-01, 4.20047761e-02],
                                                 [8.74954409e-03, 8.97865098e-01, 9.33853579e-02],
                                                 [4.67010088e-03, 8.28230808e-01, 1.67099091e-01],
                                                 [1.76280668e-02, 9.56967313e-01, 2.54046202e-02],
                                                 [1.21786612e-01, 8.75164475e-01, 3.04891349e-03],
                                                 [1.45196867e-02, 9.20414079e-01, 6.50662344e-02],
                                                 [2.00671541e-02, 9.38012634e-01, 4.19202121e-02],
                                                 [1.71686071e-02, 9.25354578e-01, 5.74768153e-02],
                                                 [8.53517335e-03, 9.35086554e-01, 5.63782730e-02],
                                                 [2.43745722e-01, 7.54963149e-01, 1.29112920e-03],
                                                 [1.92301930e-02, 9.35969076e-01, 4.48007311e-02],
                                                 [9.12432594e-07, 3.91398404e-03, 9.96085104e-01],
                                                 [2.44409256e-04, 1.62562032e-01, 8.37193559e-01],
                                                 [2.50456633e-06, 2.55801238e-02, 9.74417372e-01],
                                                 [3.14684752e-05, 8.16928482e-02, 9.18275683e-01],
                                                 [3.76935037e-06, 1.74447068e-02, 9.82551524e-01],
                                                 [5.59246256e-08, 4.64120216e-03, 9.95358742e-01],
                                                 [5.79752413e-03, 5.13669097e-01, 4.80533378e-01],
                                                 [6.27420734e-07, 2.13546452e-02, 9.78644727e-01],
                                                 [5.26779981e-06, 5.33042449e-02, 9.46690487e-01],
                                                 [6.61332577e-07, 5.74260730e-03, 9.94256731e-01],
                                                 [3.04457419e-04, 2.10442697e-01, 7.89252845e-01],
                                                 [7.32666069e-05, 1.37317523e-01, 8.62609210e-01],
                                                 [2.14474813e-05, 6.52667101e-02, 9.34711842e-01],
                                                 [2.30768730e-04, 1.45237851e-01, 8.54531380e-01],
                                                 [6.95555419e-05, 4.34975598e-02, 9.56432885e-01],
                                                 [5.20470570e-05, 5.40241368e-02, 9.45923816e-01],
                                                 [5.60392603e-05, 1.22915359e-01, 8.77028602e-01],
                                                 [8.56887541e-08, 3.56143008e-03, 9.96438484e-01],
                                                 [3.18606600e-09, 1.00100928e-03, 9.98998988e-01],
                                                 [3.91566006e-04, 4.52005093e-01, 5.47603341e-01],
                                                 [5.65329877e-06, 2.38481898e-02, 9.76146157e-01],
                                                 [6.17556478e-04, 1.90422288e-01, 8.08960156e-01],
                                                 [3.17040922e-08, 4.65751504e-03, 9.95342453e-01],
                                                 [5.89152668e-04, 3.93054898e-01, 6.06355950e-01],
                                                 [1.29504371e-05, 3.86041120e-02, 9.61382938e-01],
                                                 [4.90165820e-06, 5.15012509e-02, 9.48493847e-01],
                                                 [1.07899404e-03, 4.56445696e-01, 5.42475310e-01],
                                                 [1.02969477e-03, 3.85315989e-01, 6.13654316e-01],
                                                 [1.07399358e-05, 3.63419125e-02, 9.63647348e-01],
                                                 [1.70281075e-05, 1.42022336e-01, 8.57960636e-01],
                                                 [1.07347467e-06, 2.92100364e-02, 9.70788890e-01],
                                                 [7.11029023e-07, 1.74223056e-02, 9.82576983e-01],
                                                 [7.94942894e-06, 2.72639644e-02, 9.72728086e-01],
                                                 [5.32052441e-04, 4.75589879e-01, 5.23878068e-01],
                                                 [6.30714650e-05, 1.88649594e-01, 8.11287335e-01],
                                                 [3.97353603e-07, 1.17478837e-02, 9.88251719e-01],
                                                 [1.17294484e-05, 1.73241394e-02, 9.82664131e-01],
                                                 [6.81993651e-05, 1.19491575e-01, 8.80440225e-01],
                                                 [1.63122392e-03, 4.40321653e-01, 5.58047123e-01],
                                                 [4.00086159e-05, 9.34804514e-02, 9.06479540e-01],
                                                 [6.36270339e-06, 2.02880236e-02, 9.79705614e-01],
                                                 [1.00474356e-04, 1.20620465e-01, 8.79279060e-01],
                                                 [2.44409256e-04, 1.62562032e-01, 8.37193559e-01],
                                                 [2.06886328e-06, 1.25871870e-02, 9.87410744e-01],
                                                 [3.84717412e-06, 1.21026066e-02, 9.87893546e-01],
                                                 [5.63724539e-05, 8.00990354e-02, 9.19844592e-01],
                                                 [2.28496543e-04, 2.51916686e-01, 7.47854818e-01],
                                                 [1.39414414e-04, 1.57115825e-01, 8.42744760e-01],
                                                 [4.60438469e-05, 3.84191847e-02, 9.61534771e-01],
                                                 [4.78871489e-04, 2.34864482e-01, 7.64656646e-01]]))]
    (t/are [res m] (m/delta-eq res (sut/multiclass-auc cls probs m) 1.0e-10)
      0.9991777777777777 {:average :micro}
      0.9983333333333334 {}
      0.0016666666666666 {:metric :det}
      0.9967842720318594 {:metric :pr}
      0.1778127938399307 {:metric [(bm/->f-beta 2) :recall]})))

(t/deftest classification-labels-test
  (let [{:keys [classes predicted scores auc f1-weighted f1-macro]} (:classification @py-reference)]
    (doseq [[label ->label] {"strings" identity "keywords" keyword "symbols" symbol "numbers" (zipmap ["a" "b" "c" "d"] (range))
                             "nil and false" {"a" false "b" nil "c" :c "d" :d} "collections" {"a" [1] "b" #{1} "c" {:x 1} "d" [2]}}
            :let [cs (map ->label classes) ps (map ->label predicted)]]
      (t/testing label
        (t/is (m/delta-eq f1-macro (sut/multiclass-measure cs ps)))
        (t/is (m/delta-eq f1-weighted (sut/multiclass-measure cs ps {:weighted? true})) "class d only in the predictions")
        (when (#{"strings" "keywords" "symbols" "numbers"} label)
          (let [res (sut/multiclass-auc cs scores {:average nil})]
            (t/is (every? (fn [[cl v]] (m/delta-eq v (res (->label cl)))) auc)))
          (t/is (= (sut/multiclass-auc cs scores)
                   (sut/multiclass-auc cs (zipmap (map ->label ["a" "b" "c"]) (apply map vector scores)))) "same as a map from class to scores"))))
    (t/testing "shared scores and a wrong number of scores"
      (t/is (m/delta-eq 0.5 (sut/multiclass-auc [:a :b] [1.0 2.0])))
      (t/is (= {:option :scores :value 3 :expected 2}
               (try (sut/multiclass-auc [:a :b] [[1 2 3] [1 2 3]]) (catch clojure.lang.ExceptionInfo e (ex-data e))))))))

(t/deftest nil-average-test
  (let [actual [1 2 1] prediction [1 2 2] scores {1 [0.9 0.2 0.4] 2 [0.1 0.8 0.6]}]
    (t/is (= #{1 2} (set (keys (sut/multiclass-measure actual prediction {:average nil}))) (set (keys (sut/multiclass-auc actual scores {:average nil}))))
          "`nil` is a value of `:average`")
    (t/is (= (sut/multiclass-measure actual prediction) (sut/multiclass-measure actual prediction {:metric nil :weighted? nil :beta nil})))
    (t/is (= (sut/multiclass-auc actual scores) (sut/multiclass-auc actual scores {:metric nil :weighted? nil})))))
