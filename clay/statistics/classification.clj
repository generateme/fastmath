^:kindly/hide-code
(ns statistics.classification
  (:require [fastmath.stats :as s]
            [fastmath.stats.binary :as binary]
            [fastmath.core :as m]
            [fastmath.distance :as dist]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats 'fastmath.stats.binary)

;; # Classification {.unnumbered}

;; A classifier predicts a class: ill or healthy, spam or not, one of three species. This page measures how good the
;; predictions are:
;;
;; * **Confusion matrix**: `confusion-matrix`, the counts of right and wrong predictions of two classes.
;; * **Binary measures**: `binary-measures` and `binary-measures-all`, precision, recall, F1 and about 40 others.
;; * **Single measures**: the functions of `fastmath.stats.binary`, one per measure, and the parts to build own ones.
;; * **Thresholds**: `binary-measures-thr`, `auc` and `auc-roc`, a classifier which returns a score, its ROC and
;;   precision-recall curves.
;; * **Many classes**: `multiclass-measure` and `multiclass-auc`.
;; * **Comparison**: which measures survive a rare class.
;; * **Use cases**: a threshold for a blood marker, and a choice of features which separate three species.

(require '[fastmath.stats :as s]
         '[fastmath.stats.binary :as binary]
         '[fastmath.core :as m]
         '[fastmath.distance :as dist])

;; ## Confusion matrix

(book/defined-functions "Confusion matrix" '[confusion-matrix])

;; One of the two classes is called positive, usually the one to be found: the illness, the spam, the fraud. Each
;; prediction then falls into one of four cells:

(book/table ["" "predicted positive" "predicted negative"]
            [["**actually positive**" "`:tp`, true positive" "`:fn`, false negative, a miss"]
             ["**actually negative**" "`:fp`, false positive, a false alarm" "`:tn`, true negative"]])

;; The calls, all return a map with the keys `:tp`, `:fn`, `:fp` and `:tn`:
;;
;; * `(confusion-matrix actual prediction)`, `(confusion-matrix actual prediction encode-true)` - counts two sequences
;;   of labels.
;; * `(confusion-matrix tp fn fp tn)` - from four counts.
;; * `(confusion-matrix confusion-mat)` - from another representation.

(book/parameters [{:name "`actual`, `prediction`" :meaning "the true and the predicted labels" :values "sequences of any values of the same length"}
                  {:name "`encode-true`" :meaning "which labels are positive"
                   :values "`nil` (default) - numbers other than 0, for other labels everything except `nil` and `false`; a keyword, string, symbol, number or `false` - this label; a sequence or a set - any of these labels; a function or a map - called with the label"}
                  {:name "`tp`, `fn`, `fp`, `tn`" :meaning "the counts, row by row" :values "non-negative numbers"}
                  {:name "`confusion-mat`" :meaning "a ready matrix" :values "`[[tp fn] [fp tn]]`, `[tp fn fp tn]`, a map with some of the keys `:tp`, `:fn`, `:fp`, `:tn`, or of the keys `[:t :p]`, `[:f :n]`, `[:f :p]`, `[:t :n]`, the letters of the same names"}])

;; 113 patients after a haemorrhage of the brain. The `outcome` after six months was good or poor, and the protein
;; `s100b` was measured in the blood at the beginning:

(def patients (data/dataset :aSAH))

(data/data-table patients)

(data/source-note :aSAH)

(def outcomes (map :outcome patients))

(def s100b (map :s100b patients))

(charts/groups (for [outcome ["Good" "Poor"]] [outcome (map :s100b (filter (fn [row] (= outcome (:outcome row))) patients))])
               {:title "A blood marker and the outcome" :x "outcome" :y "S100B (µg/l)"})

;; High values are more frequent for the poor outcome. A simple classifier: predict "Poor" above 0.3 µg/l:

(def predicted-outcomes (map (fn [v] (if (> v 0.3) "Poor" "Good")) s100b))

(def outcome-matrix (s/confusion-matrix outcomes predicted-outcomes "Poor"))

outcome-matrix

(charts/heat-table {["Poor" "Poor"] (:tp outcome-matrix) ["Poor" "Good"] (:fn outcome-matrix)
                    ["Good" "Poor"] (:fp outcome-matrix) ["Good" "Good"] (:tn outcome-matrix)}
                   {:rows ["Poor" "Good"] :columns ["Poor" "Good"] :title "Outcomes predicted by S100B > 0.3" :color "patients" :x "predicted" :y "actual"})

;; The marker finds 20 of the 41 poor outcomes, with 12 false alarms.

(book/warning "Name the positive class"
              "Without `encode-true` every label except `nil`, `false` and 0 is positive, so both \"yes\" and \"no\" count as positive. Zeros and ones, `true` and `false` need no encoding.")

(book/examples
 (s/confusion-matrix [1 1 0 0] [1 0 1 0])
 (s/confusion-matrix ["yes" "no" "no"] ["yes" "yes" "no"] "yes")
 (s/confusion-matrix ["yes" "no" "no"] ["yes" "yes" "no"])
 (s/confusion-matrix [:cat :dog :fox] [:cat :fox :dog] #{:dog :fox})
 (s/confusion-matrix [1 2 3 4] [2 2 3 3] odd?)
 (s/confusion-matrix 30 10 5 55)
 (s/confusion-matrix [[30 10] [5 55]])
 (s/confusion-matrix {:tp 30 :tn 55}))

;; ## Binary measures

(book/defined-functions "Binary measures" '[binary-measures binary-measures-all])

;; One number can't describe both kinds of errors, so there are many measures. Start with two questions:
;;
;; * **Recall**: which part of the positive cases was found?
;; * **Precision**: which part of the alarms was right?
;;
;; A more careful classifier usually gains precision and loses recall. The other measures look at the negative class, or
;; combine several rates.
;;
;; The calls, both functions accept the same arguments and return a map:
;;
;; * `(binary-measures actual prediction)`, `(binary-measures-all actual prediction)` - from labels.
;; * `(binary-measures actual prediction true-value)`, `(binary-measures-all actual prediction true-value)` - with the
;;   name of the positive class.
;; * `(binary-measures tp fn fp tn)`, `(binary-measures-all tp fn fp tn)` - from counts.
;; * `(binary-measures confusion-matrix)`, `(binary-measures-all confusion-matrix)` - from a matrix.

(book/parameters [{:name "`actual`, `prediction`" :meaning "the true and the predicted labels" :values "sequences of the same length"}
                  {:name "`true-value`" :meaning "which labels are positive" :values (str "as `encode-true` in " (book/see "statistics/classification.clj" "Confusion matrix"))}
                  {:name "`tp`, `fn`, `fp`, `tn`, `confusion-matrix`" :meaning "the counts" :values "as in `confusion-matrix`"}])

;; `binary-measures` returns the 13 most used:
;;
;; * `:tp`, `:fn`, `:fp`, `:tn` - the counts;
;; * `:accuracy`, `:precision`, `:recall`, `:sensitivity`, `:specificity`, `:fall-out`, `:fdr`, `:f-measure`,
;;   `:prevalence` - the measures of the tables below.

(s/binary-measures outcome-matrix)

;; `binary-measures-all` returns everything from the tables below, with the other names as separate keys.
;;
;; Counts:

(book/table ["key" "other names" "formula"]
            [["`:p`" "`:cp`" "$P = TP + FN$, positive cases"]
             ["`:n`" "`:cn`" "$N = FP + TN$, negative cases"]
             ["`:pp`" "`:pcp`" "$TP + FP$, predicted positive"]
             ["`:pn`" "`:pcn`" "$FN + TN$, predicted negative"]
             ["`:total`" "" "$P + N$"]]
            {:widths [2 3 5]})

;; Rates, the share of one cell in its row or column:

(book/table ["key" "other names" "formula"]
            [["`:recall`" "`:sensitivity`, `:tpr`, `:hit-rate`" "$TPR = TP/P$"]
             ["`:specificity`" "`:tnr`, `:selectivity`" "$TNR = TN/N$"]
             ["`:fall-out`" "`:fpr`" "$FPR = FP/N$"]
             ["`:miss-rate`" "`:fnr`" "$FNR = FN/P$"]
             ["`:precision`" "`:ppv`" "$PPV = TP/(TP + FP)$"]
             ["`:npv`" "" "$NPV = TN/(TN + FN)$"]
             ["`:fdr`" "" "$1 - PPV$, the share of wrong alarms"]
             ["`:for`" "" "$1 - NPV$, the share of positives among predicted negatives"]
             ["`:prevalence`" "" "$P/(P + N)$"]]
            {:widths [2 3 5]})

;; Combined measures. 1 is the best value, except where stated:

(book/table ["key" "other names" "formula"]
            [["`:accuracy`" "" "$(TP + TN)/(P + N)$"]
             ["`:error`" "" "$1 - \\text{accuracy}$, 0 is the best"]
             ["`:ba`" "" "balanced accuracy, $(TPR + TNR)/2$"]
             ["`:f1-score`" "`:f-measure`" "harmonic mean of precision and recall, $2TP/(2TP + FP + FN)$"]
             ["`:f-beta`" "" "a function of $\\beta$ which returns $F_\\beta$, where recall is $\\beta$ times as important as precision"]
             ["`:adj-f-score`" "`:agf`" "adjusted F-score, the geometric mean of $F_2$ and of $F_{0.5}$ computed for the exchanged classes"]
             ["`:fm`" "" "Fowlkes-Mallows index, $\\sqrt{PPV \\cdot TPR}$"]
             ["`:gmean`" "" "$\\sqrt{TPR \\cdot TNR}$"]
             ["`:jaccard`" "`:ts`, `:csi`" "$TP/(TP + FN + FP)$"]
             ["`:p4`" "" "harmonic mean of precision, recall, specificity and NPV"]
             ["`:mcc`" "`:phi`" "Matthews correlation coefficient, from -1 to 1"]
             ["`:kappa`" "" (str "Cohen's kappa, from -1 to 1, see " (book/see "statistics/contingency.clj" "Agreement"))]
             ["`:informedness`" "`:bm`" "$TPR + TNR - 1$, from -1 to 1, also called Youden's J"]
             ["`:markedness`" "`:mk`, `:deltaP`" "$PPV + NPV - 1$, from -1 to 1"]
             ["`:lr+`" "" "$TPR/FPR$, how many times an alarm raises the odds of a positive case, no upper limit"]
             ["`:lr-`" "" "$FNR/TNR$, the same for no alarm, 0 is the best"]
             ["`:dor`" "" "diagnostic odds ratio, $LR_+/LR_-$, no upper limit"]
             ["`:pt`" "" "prevalence threshold, $(\\sqrt{TPR \\cdot FPR} - FPR)/(TPR - FPR)$, 0 is the best"]]
            {:widths [2 3 5]})

;; $$F_\beta = \frac{(1 + \beta^2)\, PPV \cdot TPR}{\beta^2\, PPV + TPR}$$
;;
;; $$\text{MCC} = \frac{TP \cdot TN - FP \cdot FN}{\sqrt{(TP + FP)(TP + FN)(TN + FP)(TN + FN)}}$$

;; All the values for the classifier of the blood marker:

(book/table ["key" "value" "key" "value" "key" "value"]
            (for [row (partition 3 3 (repeat nil) (sort-by key (s/binary-measures-all outcome-matrix)))]
              (mapcat (fn [[k v]] (cond (nil? k) ["" ""]
                                        (fn? v) [(str "`" k "`") "a function"]
                                        :else [(str "`" k "`") (str (m/approx v 4))])) row)))

;; #### Careful and sensitive

;; A higher threshold for the marker finds fewer patients and raises fewer false alarms:

(def threshold-measures
  (for [threshold [0.1 0.2 0.3 0.5]]
    [threshold (s/binary-measures-all outcomes (map (fn [v] (if (> v threshold) "Poor" "Good")) s100b) "Poor")]))

(book/table ["threshold" "recall" "precision" "specificity" "accuracy" "F1" "MCC"]
            (for [[threshold measures] threshold-measures]
              (into [threshold] (map (fn [k] (format "%.3f" (k measures))) [:recall :precision :specificity :accuracy :f1-score :mcc]))))

;; `:f-beta` is a function. When a miss is worse than a false alarm, take $\beta = 2$:

(for [[threshold measures] threshold-measures
      :let [f-beta (:f-beta measures)]]
  [threshold (f-beta 0.5) (f-beta 2)])

;; $F_2$ prefers the lowest threshold, $F_{0.5}$ the highest.

(book/warning "No positive predictions"
              "A classifier which never predicts the positive class has no precision: `:precision`, `:mcc` and others are `NaN`. `:f1-score` and `:f-beta` are 0, because all the positive cases are missed. `binary-measures-thr` starts with such a case and gives there the precision of the next threshold, so that the curve has a beginning.")

(book/examples
 (:recall (s/binary-measures 30 10 5 55))
 (:precision (s/binary-measures [[30 10] [5 55]]))
 (:accuracy (s/binary-measures [1 1 0 0] [1 0 1 0]))
 (:recall (s/binary-measures [:a :a :b] [:a :b :b] :a))
 (:lr+ (s/binary-measures-all 30 10 5 55))
 (:precision (s/binary-measures {:fn 2 :tn 10}))
 (:f-measure (s/binary-measures {:fn 2 :tn 10})))

;; ## Single measures

(book/defined-functions "Single measures"
  '[["counts" [binary/tp binary/fn binary/fp binary/tn binary/p binary/n binary/pp binary/pn binary/total binary/prevalence]]
    ["rates" [binary/recall binary/sensitivity binary/tpr binary/hit-rate binary/specificity binary/tnr binary/selectivity
              binary/fall-out binary/fpr binary/miss-rate binary/fnr binary/precision binary/ppv binary/npv binary/fdr binary/for]]
    ["combined" [binary/accuracy binary/error binary/ba binary/f1-score binary/->f-beta binary/->f-inv-beta binary/adj-f-score binary/agf
                 binary/fm binary/gmean binary/jaccard binary/ts binary/csi binary/p4 binary/mcc binary/phi binary/kappa
                 binary/informedness binary/bm binary/markedness binary/mk binary/deltaP binary/lr+ binary/lr- binary/dor binary/pt]]
    ["tools" [binary/measures binary/binary-process-list binary/binary-confusion binary/infer-confusion-matrix
              binary/binary-measures-all-calc binary/binary-measures-thr]]])

;; When only one measure is needed, or a function has to be passed to another one, `fastmath.stats.binary` has each
;; measure as a function with the name of its key.
;;
;; The calls. `measure` is any function of the groups "counts", "rates" and "combined" except the two with an arrow:
;;
;; * `(measure confusion-matrix)`, `(measure tp fn fp tn)` - return a double.
;; * `(->f-beta beta)` - returns the measure $F_\beta$, a function with the calls above.
;; * `(->f-inv-beta beta)` - returns the measure $1/F_\beta$, for methods which look for a minimum.
;; * `measures` - a map from a key to its function, for the choice by name.
;; * `(binary-process-list xs)`, `(binary-process-list xs true-value)` - labels turned into `true` and `false`; a
;;   sequence.
;; * `(binary-confusion t p)` - the cell of one pair of booleans: `:tp`, `:fn`, `:fp` or `:tn`.
;; * `(infer-confusion-matrix confusion-matrix)` - any representation of the matrix turned into a map.
;; * `(binary-measures-all-calc confusion-matrix)` - the map of `binary-measures-all`, from a map of counts only.
;; * `(binary-measures-thr labels scores)`, `(binary-measures-thr labels scores true-value)` - the function of
;;   [Thresholds](#thresholds).

(book/parameters [{:name "`confusion-matrix`" :meaning "the counts" :values "a map with all the keys `:tp`, `:fn`, `:fp`, `:tn`, e.g. from `s/confusion-matrix`; `infer-confusion-matrix` accepts the other representations"}
                  {:name "`tp`, `fn`, `fp`, `tn`" :meaning "the counts, row by row, as in `confusion-matrix`" :values "numbers"}
                  {:name "`beta`" :meaning "the weight $\\beta$ of recall" :values "a positive number; above 1 recall is more important, below 1 precision"}
                  {:name "`xs`, `labels`, `true-value`" :meaning "labels and the positive class" :values "as `actual` and `encode-true` of `confusion-matrix`"}
                  {:name "`t`, `p`" :meaning "the actual and the predicted value" :values "`true` or `false`"}])

;; #### Chosen by name

(def chosen-measures [:recall :precision :mcc :p4])

(zipmap chosen-measures (map (fn [k] ((binary/measures k) outcome-matrix)) chosen-measures))

(book/examples
 (binary/recall {:tp 30 :fn 10 :fp 5 :tn 55})
 (binary/specificity 30 10 5 55)
 ((binary/->f-beta 2) {:tp 30 :fn 10 :fp 5 :tn 55})
 ((binary/->f-inv-beta 2) {:tp 30 :fn 10 :fp 5 :tn 55})
 (binary/binary-process-list [0 1 2])
 (binary/binary-process-list [:a :b :c] [:a :c])
 (binary/binary-confusion true false)
 (binary/infer-confusion-matrix {[:t :p] 30 [:f :n] 10 [:f :p] 5 [:t :n] 55})
 (:gmean (binary/binary-measures-all-calc {:tp 30 :fn 10 :fp 5 :tn 55})))

;; ## Thresholds

(book/defined-functions "Thresholds" '[binary-measures-thr auc auc-roc])

;; Many classifiers return a score, e.g. a probability, and the class depends on a threshold. `binary-measures-thr`
;; computes the measures for every threshold at once. Two curves summarise them:
;;
;; * **ROC**: the recall against the false positive rate. It does not depend on the prevalence.
;; * **Precision-recall**: better for a rare positive class, because it shows how many alarms are false.
;;
;; `auc` is the area under a curve, computed by the trapezoid rule. `auc-roc` computes the area under the ROC curve
;; directly from the ranks. It is the probability that a random positive case has a higher score than a random negative
;; one: 1 is a perfect order, 0.5 a random one, below 0.5 the scores are reversed.
;;
;; With the sum $R$ of the ranks of the positive cases:
;;
;; $$\text{AUC} = \frac{R - P(P + 1)/2}{P N}$$
;;
;; The calls:
;;
;; * `(binary-measures-thr labels scores)`, `(binary-measures-thr labels scores true-value)` - return a map of
;;   sequences.
;; * `(auc-roc labels scores)`, `(auc-roc labels scores true-value)` - return a double.
;; * `(auc performance)` - the area under the ROC curve; returns a double.
;; * `(auc performance x-axis y-axis)` - the area under any curve of two measures; returns a double.
;; * `(auc x-axis y-axis)` - the area under a curve given by its points; returns a double.

(book/parameters [{:name "`labels`" :meaning "the true labels" :values "a sequence with both classes present"}
                  {:name "`scores`" :meaning "the scores, higher for the positive class" :values "numbers, one per label"}
                  {:name "`true-value`" :meaning "which labels are positive" :values "as `encode-true` of `confusion-matrix`"}
                  {:name "`performance`" :meaning "the result of `binary-measures-thr`" :values "a map"}
                  {:name "`x-axis`, `y-axis`" :meaning "the coordinates of the curve" :values "keys of `performance`, sequences of numbers, or functions of the four counts `tp fn fp tn`"}])

;; The map of `binary-measures-thr` has the numbers `:p`, `:n`, `:total`, `:prevalence`, and the sequences below. They
;; go from the highest threshold, and start with an infinite one, for which nothing is positive:
;;
;; * `:thr` - the thresholds, a case is positive when its score is **equal or higher**;
;; * `:tp`, `:fn`, `:fp`, `:tn` - the counts;
;; * `:recall`, `:sensitivity`, `:tpr`, `:miss-rate`, `:fnr`, `:fall-out`, `:fpr`, `:specificity`, `:tnr`, `:precision`,
;;   `:ppv`, `:npv`, `:fdr`, `:for` - the rates;
;; * `:accuracy`, `:error`, `:f1-score`, `:mcc`, `:kappa`, `:fm`, `:jaccard`, `:ts` - the combined measures.

;; Five cases, three of them positive. Each row is one threshold and the classifier it makes:

(def five-cases (s/binary-measures-thr [1 0 1 1 0] [0.9 0.7 0.6 0.4 0.2]))

(let [columns [:thr :tp :fn :fp :tn :recall :fall-out :precision :f1-score]]
  (book/table (map (fn [k] (str "`" k "`")) columns)
              (apply map (fn [& row] (map (fn [v] (if (m/inf? v) "∞" (str (m/approx v 3)))) row)) ((apply juxt columns) five-cases))))

;; From the top to the bottom the threshold falls, more cases are positive, so both the recall and the false alarms
;; grow.
;;
;; Two markers of the patients with the haemorrhage:

(def s100b-performance (s/binary-measures-thr outcomes s100b "Poor"))

(def ndka-performance (s/binary-measures-thr outcomes (map :ndka patients) "Poor"))

(charts/arrange [(charts/rate-curves (for [[label performance] [["S100B" s100b-performance] ["NDKA" ndka-performance]]]
                                       [label (map vector (:fpr performance) (:tpr performance))])
                                     {:title "ROC"})
                 (charts/rate-curves (for [[label performance] [["S100B" s100b-performance] ["NDKA" ndka-performance]]]
                                       [label (map vector (:recall performance) (:precision performance))])
                                     {:kind :pr :baseline (:prevalence s100b-performance) :title "Precision-recall"})]
                {:columns 2 :height 420})

(book/table ["marker" "area under ROC" "area under precision-recall"]
            (for [[label performance] [["S100B" s100b-performance] ["NDKA" ndka-performance]]]
              [label (format "%.3f" (s/auc performance)) (format "%.3f" (s/auc performance :recall :precision))]))

;; Each point of a curve is one threshold, from the highest on the left to the lowest on the right:
;;
;; * **ROC**: the best corner is the upper left one, all the positive cases found without a false alarm.
;; * **Precision-recall**: the best corner is the upper right one, all the positive cases found and every alarm right.
;; * The **dashed line** is a random classifier. On the ROC chart it is the diagonal, as it finds the same part of the
;;   positive and of the negative cases, with the area 0.5. On the other chart its precision is always the prevalence,
;;   here 0.363, which is also its area.
;;
;; The curve of S100B lies above that of NDKA almost everywhere and has the larger areas, so it orders the patients
;; better.
;;
;; `auc-roc` gives the same area without the curve:

(s/auc-roc outcomes s100b "Poor")

;; #### Equal scores

;; Cases with the same score can't be separated by a threshold. Each of them gets its own entry with an equal part of
;; the step, so the curve is a straight line there and the counts may be fractions:

(select-keys (s/binary-measures-thr [1 0 1 0] [0.9 0.5 0.5 0.1]) [:thr :tp :fp])

;; For a choice of a threshold use the last of the equal entries, see [Use cases](#use-cases).

(book/examples
 (s/auc-roc [0 0 1 1] [0.1 0.4 0.35 0.8])
 (s/auc-roc [0 0 1 1] [0.1 0.2 0.3 0.4])
 (s/auc-roc [0 0 1 1] [0.4 0.3 0.2 0.1])
 (s/auc-roc [:ill :well :ill] [0.7 0.6 0.5] :ill)
 (s/auc-roc [1 1] [0.1 0.2])
 (s/auc (s/binary-measures-thr [0 0 1 1] [0.1 0.4 0.35 0.8]))
 (s/auc (s/binary-measures-thr [0 0 1 1] [0.1 0.4 0.35 0.8]) :fpr :fnr)
 (s/auc (s/binary-measures-thr [0 0 1 1] [0.1 0.4 0.35 0.8]) binary/fpr binary/tpr)
 (s/auc [0 1 2] [0 1 0]))

;; ## Many classes

(book/defined-functions "Many classes" '[multiclass-measure multiclass-auc])

;; With more than two classes each class in turn is the positive one against all the others. This gives one value per
;; class, and three ways to combine them:
;;
;; * **macro**: the mean of the classes, each equally important;
;; * **weighted**: the mean weighted by the size of the classes;
;; * **micro**: the counts of all the classes are added first, so each case is equally important.
;;
;; The calls, both return a double, or a map from a class to its value for `:average nil`:
;;
;; * `(multiclass-measure actual prediction)`, `(multiclass-measure actual prediction params)` - from predicted classes.
;; * `(multiclass-auc classes scores)`, `(multiclass-auc classes scores params)` - from scores.

(book/parameters [{:name "`actual`, `prediction`" :meaning "the true and the predicted classes" :values "sequences of the same length"}
                  {:name "`classes`" :meaning "the true classes" :values "a sequence"}
                  {:name "`scores`" :meaning "the scores of each case" :values "a map from a class to its scores, one per case; or a sequence of vectors, one per case, with a score for each class in sorted order; or one number per case, common for all the classes"}
                  {:name "`:metric` of `multiclass-measure`" :meaning "the measure" :values "a key of `binary/measures`, default `:f1-score`; `:f-beta`, `:f-inv-beta`; or a function of a confusion matrix"}
                  {:name "`:metric` of `multiclass-auc`" :meaning "the curve" :values "`:roc` (default); `:pr` - precision-recall; `:det` - misses against false alarms, a lower area is better; or `[x-axis y-axis]` as in `auc`"}
                  {:name "`:average`" :meaning "how to combine the classes" :values "a function of the values, default `mean` (macro); `:micro`; `nil` - no combining"}
                  {:name "`:weighted?`" :meaning "call the `:average` function with the sizes of the classes as weights" :values "`false` (default), `true`"}
                  {:name "`:beta`" :meaning "$\\beta$ of `:f-beta` and `:f-inv-beta`" :values "a positive number, default 1"}])

;; Three species of iris, classified by the length of the petal with two thresholds:

(def iris (data/dataset :iris))

(data/data-table iris)

(data/source-note :iris)

(def species (map :species iris))

(def predicted-species
  (map (fn [{:keys [petal_length]}] (cond (< petal_length 2.5) "setosa" (< petal_length 4.8) "versicolor" :else "virginica")) iris))

(charts/heat-table (s/contingency-table species predicted-species)
                   {:title "Species predicted by the petal length" :color "flowers" :x "predicted" :y "actual"})

;; F1 of each class. All the flowers of setosa are recognised:

(s/multiclass-measure species predicted-species {:average nil})

;; The macro, weighted and micro averages:

[(s/multiclass-measure species predicted-species)
 (s/multiclass-measure species predicted-species {:weighted? true})
 (s/multiclass-measure species predicted-species {:average :micro})]

;; The first two are equal here because all the classes have 50 flowers. The micro average of F1 is the accuracy:

(/ (count (filter true? (map = species predicted-species))) 150.0)

;; The sizes matter when a large class is easy and a small one difficult:

(def unequal-actual (concat (repeat 90 :common) (repeat 10 :rare)))

(def unequal-predicted (concat (repeat 88 :common) (repeat 2 :rare) (repeat 7 :common) (repeat 3 :rare)))

(for [params [{:average nil} {} {:weighted? true} {:average :micro}]]
  [params (s/multiclass-measure unequal-actual unequal-predicted params)])

(book/warning "Undefined values count as 0"
              "A class which was never predicted has no precision. Both functions replace such `NaN` by 0.0 before averaging.")

(book/examples
 (s/multiclass-measure [:a :b :c :a] [:a :b :b :a])
 (s/multiclass-measure [:a :b :c :a] [:a :b :b :a] {:metric :recall})
 (s/multiclass-measure [:a :b :c :a] [:a :b :b :a] {:metric :f-beta :beta 2})
 (s/multiclass-measure [:a :b :c :a] [:a :b :b :a] {:metric binary/accuracy})
 (s/multiclass-measure [:a :b :c :a] [:a :b :b :a] {:average s/minimum})
 (s/multiclass-auc [:a :b :c :a] {:a [0.8 0.2 0.1 0.3] :b [0.1 0.5 0.2 0.6] :c [0.1 0.3 0.7 0.1]})
 (s/multiclass-auc [:a :b :c :a] [[0.8 0.1 0.1] [0.2 0.5 0.3] [0.1 0.2 0.7] [0.3 0.6 0.1]] {:average nil})
 (s/multiclass-auc [:a :b :c :a] [[0.8 0.1 0.1] [0.2 0.5 0.3] [0.1 0.2 0.7] [0.3 0.6 0.1]] {:metric :pr})
 (s/multiclass-auc [:a :b :c :a] [[0.8 0.1 0.1] [0.2 0.5 0.3] [0.1 0.2 0.7] [0.3 0.6 0.1]] {:average :micro}))

;; ## Comparison

;; The same classifier, which finds 90% of the positive cases and gives a false alarm for 10% of the negative ones, used
;; for populations with a different prevalence:

(defn matrix-of-prevalence [prevalence]
  (let [p (* 1000.0 prevalence)
        n (- 1000.0 p)]
    {:tp (* 0.9 p) :fn (* 0.1 p) :fp (* 0.1 n) :tn (* 0.9 n)}))

(charts/functions (for [k [:accuracy :informedness :precision :f1-score :mcc :p4]]
                    [(name k) (fn [prevalence] ((binary/measures k) (matrix-of-prevalence prevalence)))])
                  {:domain [0.001 0.999] :y-domain [0 1] :title "Measures of one classifier against the prevalence" :x "prevalence" :y "measure"})

(update-vals (select-keys (s/binary-measures-all (matrix-of-prevalence 0.01)) [:accuracy :informedness :precision :f1-score :mcc :p4])
             (fn [v] (m/approx v 3)))

;; * `:accuracy` stays at 0.9, although for 1% of positive cases a "classifier" which never gives an alarm reaches 0.99.
;; * `:informedness` depends only on the classifier, not on the population.
;; * `:precision` and `:f1-score` fall for a rare class, as most alarms are then false. For a frequent positive class
;;   they are high, whatever happens to the few negative cases.
;; * `:mcc` and `:p4` are symmetric: they fall when either class is rare.
;;
;; Compare classifiers on the same data, and don't compare precision or F1 from data with a different prevalence.

;; ## Use cases

;; #### A threshold for a blood marker

;; Choose the threshold of S100B when missing a patient with a poor outcome costs twice as much as a false alarm, and
;; when it costs four times as much:
;;
;; 1. Compute the counts for every threshold.
;; 2. For each one compute the cost.
;; 3. Take the threshold with the lowest cost for each price of a miss, and show them on the ROC curve.
;; 4. Compare the measures at both thresholds.

;; Step 1. The counts are in `s100b-performance`. Equal scores have several entries, and the last one belongs to the
;; threshold itself. Its counts are whole numbers, `m/rint` removes the rounding errors of the fractions before:

(def threshold-rows
  (->> (apply map (fn [thr & counts] (into {:thr thr} (map vector [:tp :fn :fp :tn] (map m/rint counts))))
              ((juxt :thr :tp :fn :fp :tn) s100b-performance))
       (partition-by :thr)
       (map last)))

;; Step 2:

(defn cost [price-of-miss {misses :fn false-alarms :fp}] (+ (* price-of-miss misses) false-alarms))

(charts/series (for [price [2.0 4.0]] [(str "a miss costs " (long price)) (for [{:keys [thr] :as row} (rest threshold-rows)] [thr (cost price row)])])
               {:x-domain [0.0 1.0] :title "Cost against the threshold" :x "threshold of S100B (µg/l)" :y "cost"})

;; Step 3:

(defn cheapest-threshold [price] (apply min-key (fn [row] (cost price row)) threshold-rows))

(def cheapest (map cheapest-threshold [2.0 4.0]))

cheapest

(charts/rate-curves [["S100B" (map vector (:fpr s100b-performance) (:tpr s100b-performance))]]
                    {:points (for [row cheapest] [(binary/fpr row) (binary/tpr row) (str (:thr row))])
                     :title "Two thresholds on the ROC curve"})

;; Step 4:

(map (fn [row] (select-keys (s/binary-measures-all (dissoc row :thr)) [:recall :specificity :precision :npv])) cheapest)

;; The first threshold, 0.22 µg/l, finds 26 of the 41 poor outcomes with 14 false alarms. When a miss is more
;; expensive, the best choice jumps to 0.07 µg/l, where 102 of the 113 patients raise an alarm: this marker alone can't
;; exclude a poor outcome at a reasonable price.
;;
;; The threshold was chosen and judged on the same patients, so for new ones the result will be a bit worse.

;; #### Which features separate the species?

;; Compare two pairs of features of the iris, the size of the sepal and the size of the petal:
;;
;; 1. The classifier: the score of a species is minus the squared distance to its mean flower.
;; 2. Compute the scores, leaving the classified flower out of the mean.
;; 3. Compare the areas under ROC and F1 of the predicted species.

;; Step 1:

(def species-names (distinct species))

(defn species-scores [features flower others]
  (vec (for [name (sort species-names)
             :let [rows (filter (fn [row] (= name (:species row))) others)]]
         (- (dist/euclidean-sq (map flower features) (for [k features] (s/mean (map k rows))))))))

;; Step 2:

(defn all-scores [features]
  (map-indexed (fn [i flower] (species-scores features flower (concat (take i iris) (drop (inc i) iris)))) iris))

(def scores-by-features {"sepal" (all-scores [:sepal_length :sepal_width])
                         "petal" (all-scores [:petal_length :petal_width])})

;; Step 3. The predicted species is the one with the highest score:

(defn best-species [scores]
  (nth (sort species-names) (apply max-key scores (range 3))))

(book/table ["features" "macro AUC" "macro F1" "F1 setosa" "F1 versicolor" "F1 virginica"]
            (for [[label scores] scores-by-features
                  :let [predicted (map best-species scores)
                        f1 (s/multiclass-measure species predicted {:average nil})]]
              (into [label (format "%.3f" (s/multiclass-auc species scores)) (format "%.3f" (s/multiclass-measure species predicted))]
                    (map (fn [name] (format "%.3f" (f1 name))) ["setosa" "versicolor" "virginica"]))))

;; The petal is much better. Setosa is easy with both, and the sepal mixes versicolor with virginica:

(charts/heat-table (s/contingency-table species (map best-species (scores-by-features "sepal")))
                   {:title "Species predicted by the sepal" :color "flowers" :x "predicted" :y "actual"})

;; ## Reference

;; Deprecated functions, each entry names its replacement:

(book/defined-functions "Deprecated" '[->confusion-matrix])

(reference/reference)
