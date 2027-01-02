(ns fastmath.stats.binary
  "Measures of binary classification, one function per measure.

  Every measure accepts a confusion matrix, a map with the keys `:tp`, `:fn`, `:fp` and `:tn`, or the four counts in this order, `tp fn fp tn`: the matrix read by rows, with the actual classes in rows, the predicted ones in columns and the positive class first. `fastmath.stats/confusion-matrix` uses the same order."
  (:refer-clojure :exclude [for fn])
  (:require [fastmath.core :as m]
            [fastmath.vector :as v]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defn tp
  "True positive"
  (^double [{:keys [^double tp ^double _fn ^double _fp ^double _tn]}] tp)
  (^double [^double tp ^double _fn ^double _fp ^double _tn] tp))

(defn fp
  "False positive"
  (^double [{:keys [^double _tp ^double _fn ^double fp ^double _tn]}] fp)
  (^double [^double _tp ^double _fn ^double fp ^double _tn] fp))

(defn fn
  "False negative"
  (^double [{:keys [^double _tp ^double fn ^double _fp ^double _tn]}] fn)
  (^double [^double _tp ^double fn ^double _fp ^double _tn] fn))

(defn tn
  "True negative"
  (^double [{:keys [^double _tp ^double _fn ^double _fp ^double tn]}] tn)
  (^double [^double _tp ^double _fn ^double _fp ^double tn] tn))

;;

(defn p
  "Real positive"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (p tp fn fp tn))
  (^double [^double tp ^double fn ^double _fp ^double _tn] (m/+ tp fn)))

(defn n
  "Real negative"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (n tp fn fp tn))
  (^double [^double _tp ^double _fn ^double fp ^double tn] (m/+ fp tn)))

(defn pp
  "Predicted positive"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (pp tp fn fp tn))
  (^double [^double tp ^double _fn ^double fp ^double _tn] (m/+ tp fp)))

(defn pn
  "Predicted negative"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (pn tp fn fp tn))
  (^double [^double _tp ^double fn ^double _fp ^double tn] (m/+ fn tn)))

(defn total
  "Total"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (total tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (m/+ tp fn fp tn)))

;;

(defn precision
  "Precision, positive predictive value, PPV"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (precision tp fn fp tn))
  (^double [^double tp ^double _fn ^double fp ^double _tn] (m// tp (m/+ tp fp))))

(defn ppv
  "Precision, positive predictive value, PPV"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (precision tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (precision tp fn fp tn)))

(defn fdr
  "False discovery rate"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (fdr tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (m/- 1.0 (ppv tp fn fp tn))))

(defn for
  "False omission rate, FOR"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (for tp fn fp tn))
  (^double [^double _tp ^double fn ^double _fp ^double tn] (m// fn (m/+ tn fn))))

(defn npv
  "Negative predictive value"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (npv tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (m/- 1.0 (for tp fn fp tn))))

(defn recall
  "True positive rate, TPR, recall, sensitivity, hit-rate"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (recall tp fn fp tn))
  (^double [^double tp ^double fn ^double _fp ^double _tn] (m// tp (m/+ tp fn))))

(defn sensitivity
  "True positive rate, TPR, recall, sensitivity, hit-rate"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (recall tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (recall tp fn fp tn)))

(defn tpr
  "True positive rate, TPR, recall, sensitivity, hit-rate"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (recall tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (recall tp fn fp tn)))

(defn hit-rate
  "True positive rate, TPR, recall, sensitivity, hit-rate"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (recall tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (recall tp fn fp tn)))

(defn fnr
  "False negative rate, FNR, miss-rate"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (fnr tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (m/- 1.0 (recall tp fn fp tn))))

(defn miss-rate
  "False negative rate, FNR, miss-rate"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (fnr tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (m/- 1.0 (recall tp fn fp tn))))

(defn fall-out
  "False positive rate, FPR, fall-out"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (fall-out tp fn fp tn))
  (^double [^double _tp ^double _fn ^double fp ^double tn] (m// fp (m/+ fp tn))))

(defn fpr
  "False positive rate, FPR, fall-out"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (fall-out tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (fall-out tp fn fp tn)))

(defn specificity
  "True negative rate, TNR, specificity, selectivity"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (specificity tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (m/- 1.0 (fall-out tp fn fp tn))))

(defn tnr
  "True negative rate, TNR, specificity, selectivity"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (specificity tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (specificity tp fn fp tn)))

(defn selectivity
  "True negative rate, TNR, specificity, selectivity"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (specificity tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (specificity tp fn fp tn)))

;;

(defn prevalence
  "Prevalence, p/(p+n)"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (prevalence tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn]
   (let [-p (p tp fn fp tn)
         -n (n tp fn fp tn)]
     (m// -p (m/+ -p -n)))))

(defn accuracy
  "Accuracy"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (accuracy tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn]
   (let [num (m/+ tp tn)]
     (m// num (m/+ num fp fn)))))

(defn error
  "Error"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (error tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn]
   (let [num (m/+ fp fn)]
     (m// num (m/+ num tp tn)))))

(defn ba
  "Balanced accuracy"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (ba tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn]
   (m/* 0.5 (m/+ (m// tp (m/+ tp fn))
                 (m// tn (m/+ tn fp))))))

;;

(defn lr+
  "Positive likelihood ratio"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (lr+ tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn]
   (m// (tpr tp fn fp tn)
        (fpr tp fn fp tn))))

(defn lr-
  "Negative likelihood ratio"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (lr- tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn]
   (m// (fnr tp fn fp tn)
        (tnr tp fn fp tn))))

(defn dor
  "Diagnostic odds ratio"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (dor tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn]
   (m// (m/* tp tn)
        (m/* fp fn))))

;;

(defn informedness
  "Bookmaker informedness, BM"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (informedness tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn]
   (m/dec (m/+ (tpr tp fn fp tn)
               (tnr tp fn fp tn)))))

(defn bm
  "Bookmaker informedness, BM"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (informedness tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (informedness tp fn fp tn)))

(defn markedness
  "Markedness, MK, deltaP"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (markedness tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn]
   (m/dec (m/+ (ppv tp fn fp tn)
               (npv tp fn fp tn)))))

(defn mk
  "Markedness, MK, deltaP"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (markedness tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (markedness tp fn fp tn)))

(defn deltaP
  "Markedness, MK, deltaP"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (markedness tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (markedness tp fn fp tn)))

;;

(defn mcc
  "Matthews correlation coefficient, MCC, phi

  Returns `##NaN` when any of `tp+fp`, `tp+fn`, `tn+fp`, `tn+fn` is zero (the
  denominator is undefined), matching R's `metrica::mcc` convention. Note this
  differs from scikit-learn's `matthews_corrcoef`, which returns `0.0` (with a
  warning) in that case."
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (mcc tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] 
   (m// (m/- (m/* tp tn)
             (m/* fp fn))
        (m/sqrt (m/* (m/+ tp fp)
                     (m/+ tp fn)
                     (m/+ tn fp)
                     (m/+ tn fn))))))

(defn phi
  "Matthews correlation coefficient, MCC, phi. Alias of [[mcc]] -- see its
  docstring for the `##NaN`-on-degenerate-input behavior."
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (mcc tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (mcc tp fn fp tn)))

;;

(defn p4
  "P4 metric, "
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (p4 tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn]
   (let [v4 (m/* 4.0 tn tp)]
     (m// v4 (m/+ v4 (m/* (m/+ tp tn) (m/+ fp fn)))))))

(defn f1-score
  "F1 score, the harmonic mean of precision and recall: `2*tp/(2*tp+fp+fn)`.

  Returns `0.0` when there are no true positives, also when nothing is predicted as positive and the precision is `##NaN`. Returns `##NaN` when there are neither actual nor predicted positives.

  Equivalent to [[->f-beta]] with `beta=1`. See also [[->f-inv-beta]]."
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (f1-score tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double _tn]
   (let [tp2 (m/* 2.0 tp)]
     (m// tp2 (m/+ tp2 fp fn)))))

(defn ->f-beta
  "f-beta score creator, returns f-beta measure function for given `beta`.

  `beta` only appears squared in the formula, so its sign doesn't matter --
  `beta` and `-beta` produce the same measure function. See also [[f1-score]]
  (the `beta=1` case) and [[->f-inv-beta]] (the reciprocal)."
  [^double beta]
  (let [beta2 (m/* beta beta)]
    (clojure.core/fn f-beta-score
      (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (f-beta-score tp fn fp tn))
      (^double [^double tp ^double fn ^double fp ^double _tn]
       (m// (m/* (m/inc beta2) tp)
            (m/+ (m/* beta2 (m/+ tp fn)) tp fp))))))

(defn ->f-inv-beta
  "Inversed f-beta score creator, returns inversed f-beta measure function for given `beta`"
  [^double beta]
  (let [beta2 (m/* beta beta)]
    (clojure.core/fn f-inv-beta-score
      (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (f-inv-beta-score tp fn fp tn))
      (^double [^double tp ^double fn ^double fp ^double _tn]
       (m/inc (m// (m/+ (m/* beta2 fn) fp)
                   (m/* (m/inc beta2) tp)))))))

(defn adj-f-score
  "Adjusted f-score, agf"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (adj-f-score tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn]
   (let [rec (m// tp (m/+ tp fn))
         prec (m// tp (m/+ tp fp))
         npv (m// tn (m/+ fn tn))
         spec (m// tn (m/+ tn fp))]
     (m/sqrt (m/* (m// (m/* 5.0 rec prec)
                       (m/+ (m/* 4.0 prec) rec))
                  (m// (m/* 1.25 npv spec)
                       (m/+ (m/* 0.25 npv) spec)))))))

(defn agf
  "Adjusted f-score, agf"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (adj-f-score tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (adj-f-score tp fn fp tn)))

;;

(defn fm
  "Fowlkes-Mallows index, FM"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (fm tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn]
   (m/sqrt (m/* (ppv tp fn fp tn)
                (tpr tp fn fp tn)))))

(defn gmean
  "Geometric mean score, sqrt(specificity * recall)"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (gmean tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn]
   (m/sqrt (m/* (specificity tp fn fp tn)
                (recall tp fn fp tn)))))


(defn jaccard
  "Jaccard index, threat score, TS, critical success index CSI"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (jaccard tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double _tn]
   (m// tp (m/+ tp fp fn))))

(defn ts
  "Jaccard index, threat score, TS, critical success index CSI"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (jaccard tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (jaccard tp fn fp tn)))

(defn csi
  "Jaccard index, threat score, TS, critical success index CSI"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (jaccard tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn] (jaccard tp fn fp tn)))

;;

(defn pt
  "Prevalence threshold"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (pt tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn]
   (let [-tpr (tpr tp fn fp tn)
         -fpr (fpr tp fn fp tn)]
     (m// (m/- (m/sqrt (m/* -tpr -fpr)) -fpr)
          (m/- -tpr -fpr)))))

(defn kappa
  "Cohen's kappa"
  (^double [{:keys [^double tp ^double fn ^double fp ^double tn]}] (kappa tp fn fp tn))
  (^double [^double tp ^double fn ^double fp ^double tn]
   (m// (m/* 2.0 (m/- (m/* tp tn) (m/* fp fn)))
        (m/+ (m/* (m/+ tp fp)
                  (m/+ fp tn))
             (m/* (m/+ tp fn)
                  (m/+ fn tn))))))

(def ^{:doc "Map from measure keyword to its corresponding function.

  Every value is a function accepting either a confusion-matrix map (`:tp`/`:fn`/`:fp`/`:tn`
  keys) or the four counts as separate arguments (`tp fn fp tn`), returning a `double`.

  Useful for looking up a measure function by name, e.g. `((measures :mcc) confusion-matrix)`.

  See also [[binary-measures-all-calc]] (computes every measure in one pass) and
  [[infer-confusion-matrix]] (builds the confusion-matrix map this expects)."}
  measures
  {:p p :n n :pp pp :pn pn :total total
   :tp tp :fp fp :fn fn :tn tn
   :precision precision :ppv ppv
   :fdr fdr :for for :npv npv
   :recall recall :sensitivity sensitivity :hit-rate hit-rate
   :tpr tpr :miss-rate miss-rate :fnr fnr :fall-out fall-out :fpr fpr
   :specificity specificity :tnr tnr :selectivity selectivity
   :prevalence prevalence
   :accuracy accuracy :error error :ba ba
   :lr+ lr+ :lr- lr- :dor dor
   :informedness informedness :bm bm
   :markedness markedness :mk mk :deltaP deltaP
   :mcc mcc :phi phi :f1-score f1-score
   :fm fm :jaccard jaccard :ts ts :csi csi
   :pt pt :kappa kappa
   :gmean gmean :p4 p4
   :adj-f-score adj-f-score :agf agf})

;;;;;;

(defn binary-confusion
  "Assign category to a pair of true and predicted values.

  Returned category is one of the following:

  * `:tp` - true positive
  * `:fn` - false negative
  * `:fp` - false positive
  * `:tn` - true negative"
  [t p]
  (cond
    (and t p) :tp
    (and t (not p)) :fn
    (and (not t) p) :fp
    :else :tn))

(defn binary-process-list
  "Convert binary labels to a true/false values.

  Optional `true-value` when is:

  * `nil` - if labels are numbers, all non-zero values are treated as true. Otherwise each label is coerced with `boolean` (`nil`/`false` become `false`, anything else becomes `true`).
  * a sequence or a set - all values in the collection are treated as true.
  * a function or a map - called with a label, should return any value for true and `false`/`nil` for false.
  * any other value, including a keyword, a symbol and `false` - the labels equal to this value are treated as true."
  ([xs] (binary-process-list xs nil))
  ([xs true-value]
   (let [f (cond
             (nil? true-value) (if (every? number? xs) m/not-zero? boolean)
             (sequential? true-value) (partial contains? (set true-value))
             (set? true-value) (partial contains? true-value)
             (and (ifn? true-value) (not (ident? true-value))) (comp boolean true-value)
             :else #(= % true-value))]
     (map f xs))))

(defn infer-confusion-matrix
  "Construct a confusion matrix from the input.

  Returns a map with `:tp`, `:fn`, `:fp` and `:tn` keys.  

  Input can be one of:

  * a map with keys [:t :p], [:t :n], [:f :p] and [:f :n]
  * pair of pairs [[tp fn] [fp tn]]
  * a sequence of values [tp fn fp tn]
  * a confusion matrix"
  [confusion-matrix]
  (cond

    (and (map? confusion-matrix)
         (every? #{[:t :p] [:t :n] [:f :p] [:f :n]} (keys confusion-matrix))
         (every? number? (vals confusion-matrix)))
    (merge {:tp 0 :fn 0 :fp 0 :tn 0}
           (into {} (map (clojure.core/fn [[[a b] v]] [(keyword (str (name a) (name b))) v]) confusion-matrix)))

    (and (map? confusion-matrix)
         (every? #{:tp :tn :fp :fn} (keys confusion-matrix))
         (every? number? (vals confusion-matrix)))
    (merge {:tp 0 :fn 0 :fp 0 :tn 0} confusion-matrix )
    
    (and (sequential? confusion-matrix)
         (m/== 2 (count confusion-matrix))
         (every? sequential? confusion-matrix))
    (zipmap [:tp :fn :fp :tn] (flatten confusion-matrix))

    (and (sequential? confusion-matrix)
         (every? number? confusion-matrix))
    (zipmap [:tp :fn :fp :tn] confusion-matrix)
    
    :else (throw (ex-info "Can't infer confusion matrix from the input." {:input confusion-matrix}))))

(defn binary-measures-all-calc
  "Calculates the full battery of binary classification measures from a confusion matrix in a single pass.

  This is a bulk, self-contained calculation of nearly every measure also available
  individually (`accuracy`, `precision`, `mcc`, `kappa`, etc., see [[measures]]) plus
  a few convenience keys not exposed as standalone functions (`:cp`/`:cn`/`:pcp`/`:pcn`
  as aliases of `:p`/`:n`/`:pp`/`:pn`, `:f-measure` as an alias of `:f1-score`, and
  `:f-beta`, an f-beta score function of one argument `beta`).

  Parameters:

  - `confusion-matrix` (map): A map with `:tp`, `:fp`, `:fn`, `:tn` keys (numbers,
    missing keys default to `0.0`), such as one returned by [[infer-confusion-matrix]].

  Returns a map containing every key in [[measures]] plus `:cp`, `:cn`, `:pcp`, `:pcn`,
  `:f-measure`, `:f-beta`.

  Individual measures follow their own function's corner-case behavior, e.g. `:mcc`/`:phi`
  are `##NaN` when their denominator is zero (see [[mcc]]), while `:f1-score` and `:f-beta` are
  `0.0` when nothing is predicted as positive and positives exist, although `:precision` is `##NaN` then.

  See also [[measures]] (individual measure functions), [[binary-measures-thr]]
  (the same set of measures swept across score thresholds)."
  [{:keys [^double tp ^double fn ^double fp ^double tn]
    :or {tp 0.0 fp 0.0 fn 0.0 tn 0.0}}]
  (let [cp (m/+ tp fn)
        cn (m/+ fp tn)
        total (m/+ cp cn)
        pcp (m/+ tp fp)
        pcn (m/+ fn tn)
        ppv (m// tp pcp)
        npv (m// tn pcn)
        tpr (m// tp cp)
        fpr (m// fp cn)
        tnr (m/- 1.0 fpr)
        fnr (m/- 1.0 tpr)
        lr+ (m// tpr fpr)
        lr- (m// fnr tnr)
        ts (m// tp (m/+ tp fn fp))
        f-beta (clojure.core/fn ^double [^double beta] (double ((->f-beta beta) tp fn fp tn)))
        f1-score (f1-score tp fn fp tn)
        mcc (mcc tp fn fp tn)
        bm (m/dec (m/+ tpr tnr))
        mk (m/dec (m/+ ppv npv))
        agf (agf tp fn fp tn)]
    {:tp tp :fp fp :fn fn :tn tn
     :cp cp :p cp
     :cn cn :n cn
     :pcp pcp :pp pcp
     :pcn pcn :pn pcn
     :total total
     :tpr tpr
     :recall tpr
     :sensitivity tpr
     :hit-rate tpr
     :fnr fnr
     :miss-rate fnr
     :fpr fpr
     :fall-out fpr
     :tnr tnr
     :specificity tnr
     :selectivity tnr
     :prevalence (m// cp total)
     :accuracy (m// (m/+ tp tn) total)
     :error (m// (m/+ fp fn) total)
     :ba (m// (m/+ tpr tnr) 2.0)
     :ppv ppv
     :precision ppv
     :fdr (m/- 1.0 ppv)
     :npv npv
     :for (m/- 1.0 npv)
     :lr+ lr+
     :lr- lr-
     :dor (m// lr+ lr-)
     :fm (m/sqrt (m/* ppv tpr))
     :pt (m// (m/- (m/sqrt (m/* tpr fpr)) fpr)
              (m/- tpr fpr))
     :ts ts :jaccard ts :csi ts
     :f-measure f1-score
     :f1-score f1-score
     :f-beta f-beta
     :mcc mcc :phi mcc
     :bm bm :informedness bm
     :kappa (kappa tp fn fp tn)
     :mk mk :markedness mk :deltaP mk
     :gmean (m/sqrt (m/* tnr tpr))
     :p4 (p4 tp fn fp tn)
     :adj-f-score agf :agf agf}))

(defn binary-measures-thr
  "Calculates binary classification measures at every distinct score threshold, for building ROC/PR-style curves.

  For each distinct value in `scores`, treats it as a decision threshold (predict
  positive when score >= threshold) and computes the resulting confusion matrix and
  derived measures. Observations that share the same score are treated as tied: each of them
  has its own entry with the same threshold and an equal part of that threshold's step (fractional `:tp`/`:fp`/`:fn`/`:tn`
  counts can occur as a result).

  Parameters:

  - `labels` (sequence): The true class labels, converted via [[binary-process-list]]
    (see `true-value` below).
  - `scores` (sequence of numbers): A score per label; higher scores are predicted
    positive at lower thresholds. Must be the same length as `labels`.
  - `true-value` (optional): Passed through to [[binary-process-list]] to determine
    which label values count as `true`.

  Returns a map with `:p`, `:n`, `:total`, `:prevalence` (scalars) and per-threshold
  sequences (one entry per observation, from highest to lowest threshold, preceded by the threshold `##Inf`) for
  `:thr`, `:tp`, `:fp`, `:fn`, `:tn`, and every rate/score measure (`:accuracy`,
  `:error`, `:tpr`/`:recall`/`:sensitivity`, `:fnr`/`:miss-rate`, `:fpr`/`:fall-out`,
  `:tnr`/`:specificity`, `:ppv`/`:precision`, `:fdr`, `:for`, `:npv`, `:mcc`,
  `:f1-score`, `:kappa`, `:fm`, `:ts`/`:jaccard`).

  At the two ends of the threshold sweep, some of these sequences hit a `0/0`
  division; those boundary values are guarded to the nearest well-defined value
  (e.g. `:ppv`/`:fdr` at the highest threshold, `:for`/`:npv` at the lowest) rather
  than left as `##NaN`, matching R `precrec`'s convention for the same case.

  See also [[binary-measures-all-calc]] (the same measures at a single, fixed
  confusion matrix rather than swept across thresholds)."
  ([labels scores] (binary-measures-thr labels scores nil))
  ([labels scores true-value]
   (let [labels (binary-process-list labels true-value)
         [tp fp thr] (->> (map vector labels scores)
                          (group-by second)
                          (sort-by first m/>)
                          (reduce (clojure.core/fn [curr [score lst]]
                                    (let [[^long tpn ^long fpn] (->> (map first lst)
                                                                     (reduce (clojure.core/fn [[^long t ^long f] l]
                                                                               (if l
                                                                                 [(m/inc t) f]
                                                                                 [t (m/inc f)])) [0 0]))
                                          cnt (double (m/+ tpn fpn))
                                          tp-step (m// tpn cnt)
                                          fp-step (m// fpn cnt)]
                                      (->> (range cnt)
                                           (reduce (clojure.core/fn [[[^double tp-last :as tp]
                                                                      [^double fp-last :as fp]
                                                                      thr] _]
                                                     [(conj tp (m/+ tp-last tp-step))
                                                      (conj fp (m/+ fp-last fp-step))
                                                      (conj thr score)]) curr)))) ['(0.0) '(0.0) '(##Inf)]))
         ^double p (first tp)
         ^double n (first fp)
         total (m/+ p n)
         -tp (reverse tp)
         -fp (reverse fp)
         -fn (map (clojure.core/fn [^double v] (m/- p v)) -tp)
         -tn (map (clojure.core/fn [^double v] (m/- n v)) -fp)
         tpr (when (m/pos? p) (v/div -tp p))
         fnr (when (m/pos? p) (v/div -fn p))
         fpr (when (m/pos? n) (v/div -fp n))
         tnr (when (m/pos? n) (v/div -tn n))
         ppv (let [tmp (rest (map (clojure.core/fn [^double tp ^double fp] (m// tp (m/+ tp fp))) -tp -fp))]
               (conj tmp (first tmp)))
         fdr (map (clojure.core/fn [^double v] (m/- 1.0 v)) ppv)
         for (let [tmp (butlast (map (clojure.core/fn [^double tn ^double fn] (m// fn (m/+ tn fn))) -tn -fn))]
               (concat tmp [(last tmp)]))
         npv (map (clojure.core/fn [^double v] (m/- 1.0 v)) for)
         ts (map (clojure.core/fn [^double tp ^double fn ^double fp]
                   (m// tp (m/+ tp fn fp))) -tp -fn -fp)] 
     {:p p :n n :total total :prevalence (m// p total)
      :tp -tp :fp -fp :fn -fn :tn -tn
      :accuracy (map accuracy -tp -fn -fp -tn)
      :error (map error -tp -fn -fp -tn)
      :tpr tpr :recall tpr :sensitivity tpr
      :fnr fnr :miss-rate fnr
      :fpr fpr :fall-out fpr
      :tnr tnr :specificity tnr
      :ppv ppv :precision ppv
      :fdr fdr :for for :npv npv
      :mcc (map mcc -tp -fn -fp -tn)
      :f1-score (map f1-score -tp -fn -fp -tn)
      :kappa (map kappa -tp -fn -fp -tn)
      :fm (v/sqrt (v/emult ppv tpr))
      :ts ts :jaccard ts
      :thr (reverse thr)})))

