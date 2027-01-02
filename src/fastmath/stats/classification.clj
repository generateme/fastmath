(ns ^:no-doc fastmath.stats.classification
  "Confusion matrices, measures of binary and multiclass classification, ROC curves and the areas under them."
  (:require [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.vector :as v]
            [fastmath.stats.binary :as binary]
            [fastmath.stats.descriptive :refer [mean]]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defn confusion-matrix
  "Creates a 2x2 confusion matrix for binary classification.

  A confusion matrix summarizes the results of a binary classification problem, showing
  the counts of True Positives (TP), False Positives (FP), False Negatives (FN),
  and True Negatives (TN).

  TP: Actual is True, Predicted is True
  FP: Actual is False, Predicted is True (Type I error)
  FN: Actual is True, Predicted is False (Type II error)
  TN: Actual is False, Predicted is False

  The function supports several input formats:

  1.  `(confusion-matrix tp fn fp tn)`: Direct input of the four counts.
      - `tp` (long): True Positive count.
      - `fn` (long): False Negative count.
      - `fp` (long): False Positive count.
      - `tn` (long): True Negative count.

  2.  `(confusion-matrix confusion-matrix-representation)`: Input as a structured representation.
      - `confusion-matrix-representation`: Can be:
        - A map with keys like `:tp`, `:fn`, `:fp`, `:tn` (e.g., `{:tp 10 :fn 2 :fp 5 :tn 80}`).
        - A sequence of sequences representing rows `[[TP FN] [FP TN]]` (e.g., `[[10 2] [5 80]]`), a row for each actual value.
        - A flat sequence `[TP FN FP TN]` (e.g., `[10 2 5 80]`).

  3.  `(confusion-matrix actual prediction)`: Input as two sequences of outcomes.
      - `actual` (sequence): Sequence of true outcomes.
      - `prediction` (sequence): Sequence of predicted outcomes. Must have the same length as `actual`.
      Values in `actual` and `prediction` are compared element-wise. By default,
      any non-`nil` or non-zero value is treated as `true`, and `nil` or `0.0` is
      treated as `false`.

  4.  `(confusion-matrix actual prediction encode-true)`: Input as two sequences with a specified encoding for `true`.
      - `actual`, `prediction`: Sequences as in the previous arity.
      - `encode-true`: Specifies how values in `actual` and `prediction` are converted to boolean `true` or `false`.
        - `nil` (default): Non-`nil`/non-zero is true.
        - Any sequence/set: Values found in this collection are true.
        - A keyword, symbol, string, number or boolean: Values equal to it are true.
        - A map: Values are mapped according to the map; if a key is not found or maps to `false`, the value is false.
        - A predicate function: Returns `true` if the value satisfies the predicate.

  Returns a map with keys `:tp`, `:fn`, `:fp`, and `:tn` representing the counts.

  This function is commonly used to prepare input for binary classification
  metrics like those provided by [[binary-measures-all]] and [[binary-measures]]."
  ([tp fn fp tn] {:tp tp :fn fn :fp fp :tn tn})
  ([confusion-mat] (binary/infer-confusion-matrix confusion-mat))
  ([actual prediction] (confusion-matrix actual prediction nil))
  ([actual prediction encode-true]
   (let [truth (binary/binary-process-list actual encode-true)
         prediction (binary/binary-process-list prediction encode-true)]
     (merge {:tp 0 :fn 0 :fp 0 :tn 0}
            (frequencies (map binary/binary-confusion truth prediction))))))

(def ^{:deprecated "Use `confusion-matrix`"} ->confusion-matrix confusion-matrix)

(defn binary-measures-all
  "Calculates a comprehensive set of evaluation metrics for binary classification results.

  This function computes various statistics derived from a 2x2 confusion matrix,
  summarizing the performance of a binary classifier.

  The 2x2 confusion matrix is based on True Positives (TP), False Positives (FP),
  False Negatives (FN), and True Negatives (TN):

  |                | Predicted True | Predicted False |
  |:---------------|:---------------|:----------------|
  | **Actual True**  | TP             | FN              |
  | **Actual False** | FP             | TN              |

  The function supports several input formats:

  1.  `(binary-measures-all tp fn fp tn)`: Direct input of the four counts as arguments.
      - `tp` (long): True Positive count.
      - `fn` (long): False Negative count.
      - `fp` (long): False Positive count.
      - `tn` (long): True Negative count.

  2.  `(binary-measures-all confusion-matrix)`: Input as a structured representation of the confusion matrix.
      - `confusion-matrix`: Can be:
        - A map with keys like `:tp`, `:fn`, `:fp`, `:tn` (e.g., `{:tp 10 :fn 2 :fp 5 :tn 80}`).
        - A sequence of sequences representing rows `[[TP FN] [FP TN]]` (e.g., `[[10 2] [5 80]]`), a row for each actual value.
        - A flat sequence `[TP FN FP TN]` (e.g., `[10 2 5 80]`).

  3.  `(binary-measures-all actual prediction)`: Input as two sequences of outcomes.
      - `actual` (sequence): Sequence of true outcomes.
      - `prediction` (sequence): Sequence of predicted outcomes. Must have the same length as `actual`.
      Values in `actual` and `prediction` are converted to boolean `true`/`false`. By default,
      any non-`nil` or non-zero numeric value is treated as `true`, and `nil` or `0.0` is
      treated as `false`.

  4.  `(binary-measures-all actual prediction true-value)`: Input as two sequences with a specified encoding for `true`.
      - `actual`, `prediction`: Sequences as in the previous arity.
      - `true-value` (optional): Specifies how values in `actual` and `prediction` are converted to boolean `true` (success) or `false` (failure).
        - `nil` (default): Non-`nil`/non-zero (for numbers) is true.
        - Any sequence/set: Values found in this collection are true.
        - A keyword, symbol, string, number or boolean: Values equal to it are true.
        - A map: Values are mapped according to the map; if a key is not found or maps to `false`, the value is false.
        - A predicate function: Returns `true` if the value satisfies the predicate.

  Returns a map containing a wide array of calculated metrics. This includes, but is not limited to:

  - Basic Counts: `:tp`, `:fn`, `:fp`, `:tn`
  - Totals: `:cp` (Actual Positives), `:cn` (Actual Negatives), `:pcp` (Predicted Positives), `:pcn` (Predicted Negatives), `:total` (Grand Total)
  - Rates (often ratios of counts):
    - `:tpr` (True Positive Rate, Recall, Sensitivity, Hit Rate)
    - `:fnr` (False Negative Rate, Miss Rate)
    - `:fpr` (False Positive Rate, Fall-out)
    - `:tnr` (True Negative Rate, Specificity, Selectivity)
    - `:ppv` (Positive Predictive Value, Precision)
    - `:fdr` (False Discovery Rate, `1 - ppv`)
    - `:npv` (Negative Predictive Value)
    - `:for` (False Omission Rate, `1 - npv`)
  - Ratios/Odds:
    - `:lr+` (Positive Likelihood Ratio)
    - `:lr-` (Negative Likelihood Ratio)
    - `:dor` (Diagnostic Odds Ratio)
  - Combined Scores:
    - `:accuracy`
    - `:ba` (Balanced Accuracy)
    - `:fm` (Fowlkes–Mallows index)
    - `:pt` (Prevalence Threshold)
    - `:ts` (Threat Score, Jaccard index)
    - `:f-measure` / `:f1-score` (F1 Score, special case of F-beta score)
    - `:f-beta` (Function to calculate F-beta for any beta)
    - `:mcc` / `:phi` (Matthews Correlation Coefficient, Phi coefficient)
    - `:bm` (Bookmaker Informedness)
    - `:kappa` (Cohen's Kappa, for 2x2 table)
    - `:mk` (Markedness)

  Metrics are generally calculated using standard formulas based on the TP, FN, FP, TN counts.
  For more details on specific metrics, refer to standard classification literature or
  the Wikipedia page on [Precision and recall](https://en.wikipedia.org/wiki/Precision_and_recall),
  which covers many of these concepts.

  See also [[confusion-matrix]], [[binary-measures]] (for a selected subset of metrics),
  [[mcc]], [[contingency-2x2-measures-all]] (for a broader set of 2x2 table measures).
  "
  ([tp fn fp tn] (binary/binary-measures-all-calc (binary-measures-all {:tp tp :fn fn :fp fp :tn tn})))
  ([confusion-matrix] (binary/binary-measures-all-calc (binary/infer-confusion-matrix confusion-matrix)))
  ([actual prediction] (binary-measures-all actual prediction nil))
  ([actual prediction true-value]
   (let [truth (binary/binary-process-list actual true-value)
         prediction (binary/binary-process-list prediction true-value)]
     (binary/binary-measures-all-calc (frequencies (map binary/binary-confusion truth prediction))))))

(defn- cm-select-keys
  [cm]
  (select-keys cm [:tp :tn :fp :fn :accuracy :fdr :f-measure :fall-out :precision :recall :sensitivity :specificity :prevalence]))

(defn binary-measures
  "Calculates a selected subset of common evaluation metrics for binary classification results.

  This function is a convenience wrapper around [[binary-measures-all]], providing
  a map containing the most frequently used metrics derived from a 2x2 confusion matrix.

  The 2x2 confusion matrix is based on True Positives (TP), False Positives (FP),
  False Negatives (FN), and True Negatives (TN):

  |                | Predicted True | Predicted False |
  |:---------------|:---------------|:----------------|
  | **Actual True**  | TP             | FN              |
  | **Actual False** | FP             | TN              |

  The function accepts the same input formats as [[binary-measures-all]]:

  1.  `(binary-measures tp fn fp tn)`: Direct input of the four counts.
  2.  `(binary-measures confusion-matrix)`: Input as a structured representation
      (map with keys like `:tp`, `:fn`, `:fp`, `:tn`; sequence of sequences
      `[ [TP FN] [FP TN] ]`; or flat sequence `[TP FN FP TN]`).
  3.  `(binary-measures actual prediction)`: Input as two sequences of outcomes.
  4.  `(binary-measures actual prediction true-value)`: Input as two sequences with
      a specified encoding for `true` (success).

  Parameters:

  - `tp, fn, fp, tn` (long): Counts from the confusion matrix.
  - `confusion-matrix` (map or sequence): Representation of the confusion matrix.
  - `actual`, `prediction` (sequences): Sequences of true and predicted outcomes.
  - `true-value` (optional): Specifies how outcomes are converted to boolean `true`/`false`.

  Returns a map containing the following selected metrics:

  - `:tp` (True Positives)
  - `:tn` (True Negatives)
  - `:fp` (False Positives)
  - `:fn` (False Negatives)
  - `:accuracy`
  - `:fdr` (False Discovery Rate, 1 - Precision)
  - `:f-measure` (F1 Score, harmonic mean of Precision and Recall)
  - `:fall-out` (False Positive Rate)
  - `:precision` (Positive Predictive Value)
  - `:recall` (True Positive Rate / Sensitivity)
  - `:sensitivity` (Alias for Recall/TPR)
  - `:specificity` (True Negative Rate)
  - `:prevalence` (Proportion of positive cases)

  See also [[confusion-matrix]], [[binary-measures-all]], [[mcc]], [[contingency-2x2-measures-all]]."
  ([tp fn fp tn] (cm-select-keys (binary-measures-all tp fn fp tn)))
  ([confusion-matrix] (cm-select-keys (binary-measures-all confusion-matrix)))
  ([actual prediction] (binary-measures actual prediction nil))
  ([actual prediction true-value] (cm-select-keys (binary-measures-all actual prediction true-value))))

(defn- ->metric-fn
  "Converts metric keyword to a function, processing `:f-beta` or `:f-inv-beta` case."
  [f ^double beta]
  (cond
    (= f :f-beta) (binary/->f-beta beta)
    (= f :f-inv-beta) (binary/->f-inv-beta beta)
    (keyword? f) (binary/measures f)
    :else f))

(defn multiclass-measure
  "Calculates an average of selected metric for multiclass binary classification results using one vs the rest strategy. Possible variants are `macro`, `weighted` and `micro`. 

  Possible metrics are the same as in [[binary-measures-all]].  

  Options:

  - `:average` - average function, `nil` or `:micro` (default: `mean`)
  - `:metric` - measure to calculate (default: `:f1-score`).
  - `:weighted?` - `weighted` average variant (default: `false`)
  - `:beta` - beta for `:f-beta` (default: `1.0`)"
  ([actual prediction] (multiclass-measure actual prediction nil))
  ([actual prediction params]
   (let [{:keys [metric weighted? ^double beta]
          :or {metric :f1-score weighted? false beta 1.0}} (opts/drop-nil-options params)
         average (get params :average mean) ;; `nil` is a value: no average
         metric-fn (->metric-fn metric beta)
         all-classes (distinct (concat actual prediction))
         cm (fn [cl] (confusion-matrix actual prediction [cl]))]
     (when-not metric-fn (throw (ex-info "Unknown metric!" {:metric metric})))
     (if (= average :micro)
       (->> (map cm all-classes)
            (apply merge-with m/+)
            (metric-fn))
       (let [measures (->> all-classes
                           (map (comp metric-fn cm))
                           (map (fn [^double v] (if (m/nan? v) 0.0 v))))]
         (cond
           (not average) (zipmap all-classes measures)
           weighted? (let [weights (map #(get (frequencies actual) % 0) all-classes)]
                       (average measures weights))
           :else (average measures)))))))

(defn binary-measures-thr
  "Calculate binary metrics at given thresholds (a performance).
  
  Each measure is a sequence with value for given threshold. Ties are interpolated lineary.

  A `true-value` determines which label(s) is true.  

  Curves:

  * ROC (Receiver Operating Characteristic) - `:fpr` and `:tpr`
  * PR or PrecRec (Precision-Recall) - `:recall` and `:precision`
  * DET (Detection Error Tradeoff) - `:fpr` and `:fnr`

  Returned measures contain:

  * `:thr` - thresholds  
  * `:p`, `:n`, `:total`
  * `:tp`, `:fp`, `:fn`, `:tn`
  * `:tpr`/`:recall`/`:sensitivity`, `:fnr`/`:miss-rate`, `:fpr`/`:fall-out`, `:tnr`/`:specificity`
  * `:ppv`/`:precision`, `:fdr`, `:for`, `:npv`
  * `:mcc`
  * `:f1-score`
  * `:kappa`
  * `:fm`
  * `:ts`/`:jaccard`"
  ([labels scores] (binary-measures-thr labels scores nil))
  ([labels scores true-value] (binary/binary-measures-thr labels scores true-value)))

(defn- auc-axis
  [performance axis]
  (cond
    (keyword? axis) (performance axis)
    (fn? axis) (apply map axis ((juxt :tp :fn :fp :tn) performance))
    :else axis))

(defn auc
  "Calculates the Area Under the Curve (AUC) using trapezoidal integration.

  The curve is defined by an x-axis and a y-axis, each resolved from a performance map,
  a plain sequence of values, or a metric function. Common use cases are:

  - ROC curve (default): `x-axis` = `:fpr`, `y-axis` = `:tpr`
  - Precision-Recall curve: `x-axis` = `:recall`, `y-axis` = `:precision`
  - DET curve: `x-axis` = `:fpr`, `y-axis` = `:fnr`

  Parameters:

  - `performance` - a performance map returned by [[binary-measures-thr]]; when called with
    one argument, defaults to the ROC curve (`:fpr` vs `:tpr`).
  - `x-axis`, `y-axis` - each can be:
    - a keyword looked up in `performance` (e.g. `:fpr`, `:tpr`, `:recall`, `:precision`, `:fnr`)
    - a sequence of numeric values used directly as axis coordinates
    - a function of four counts in the order `tp`, `fn`, `fp`, `tn`, called for every threshold of `performance`, e.g. a measure from `fastmath.stats.binary`
  - `[x-axis y-axis]` - when called with two arguments and no `performance` map, treats both as
    plain sequences of coordinates and integrates directly.

  Returns the AUC as a double. The value is not constrained; it depends on the direction and
  range of the input axes. For a standard ROC curve the result lies in `[0.0, 1.0]`.
  Returns `0.0` for an empty or single-point input.

  See also [[auc-roc]], [[binary-measures-thr]], [[multiclass-auc]]."
  ([performance] (auc performance :fpr :tpr))
  ([performance x-axis y-axis]
   (auc (auc-axis performance x-axis)
        (auc-axis performance y-axis)))
  ([x-axis y-axis]
   (->> (map vector x-axis y-axis)
        (partition 2 1)
        (reduce (fn [^double curr [[^double x1 ^double y1] [^double x2 ^double y2]]]
                  (m/+ curr (m/* 0.5 (m/- x2 x1)
                                 (m/+ y1 y2)))) 0.0))))

(defn auc-roc
  "Calculates the ROC AUC (Area Under the Receiver Operating Characteristic Curve) using the U-statistic (Wilcoxon-Mann-Whitney statistic).

  This method computes AUC directly from labels and continuous scores without constructing the ROC curve explicitly.
  It is equivalent to the probability that a randomly chosen positive instance is ranked higher than a randomly chosen negative instance.
  The result is constrained to `[0.0, 1.0]`.

  Parameters:

  - `labels` - a sequence of class labels (binary).
  - `scores` - a sequence of continuous scores or predicted probabilities, one per label.
  - `true-value` - (optional) the label value to treat as positive; when `nil`, the positive class is inferred via [[binary-process-list]].

  Returns the AUC score as a double in the range `[0.0, 1.0]`. A value of `1.0` means perfect ranking,
  `0.5` corresponds to a random classifier, and values below `0.5` indicate worse-than-random ranking.
  Returns `##NaN` when there are no positive or no negative examples.

  See also [[auc]], [[binary-measures-thr]], [[multiclass-auc]]."
  ([labels scores] (auc-roc labels scores nil))
  ([labels scores true-value]
   (let [labels (binary/binary-process-list labels true-value)
         {^long t true ^long f false :or {t 0 f 0}} (frequencies labels)
         rank (m/rank1 scores)
         sum (v/sum (map (fn [l r] (if l r 0.0)) labels rank))]
     (m/constrain (m// (m/- sum (m/* t (m/inc t) 0.5))
                       (m/* t f)) 0.0 1.0))))

(defn- multiclass-scores
  "Map from every class to the sequence of its scores, one per instance, for all the forms accepted by `multiclass-auc`."
  [all-classes scores]
  (cond
    (map? scores) scores
    (number? (first scores)) (zipmap all-classes (repeat scores))
    :else (let [n (count all-classes)]
            (when-let [invalid (first (remove #(m/== n (count %)) scores))]
              (throw (ex-info "A score vector should have one score per class, use a map from class to scores otherwise."
                              {:option :scores :value (count invalid) :expected n})))
            (zipmap (sort all-classes) (apply map vector scores)))))

(defn multiclass-auc
  "Calculates AUC for a multiclass problem using a one-vs-rest strategy.

  Each class is treated as the positive class in turn, and its AUC is computed against all remaining classes.
  The final result is aggregated across classes according to the chosen averaging strategy.

  Parameters:

  - `classes` - a sequence of true class labels (any comparable values).
  - `scores` - one of:
    - a map from class label to a sequence of per-instance scores for that class.
    - a sequence of score vectors, one per instance. A vector contains one score per class, in the order of the sorted class labels.
      Throws `ex-info` when the number of scores differs from the number of classes present in `classes`.
    - a sequence of numbers, one per instance, shared across all classes.
  - `opts` - (optional) a map of options:
    - `:metric` - the curve to integrate over (default: `:roc`); supported values:
      - `:roc` - ROC curve (`:fpr` vs `:tpr`)
      - `:pr` - Precision-Recall curve (`:recall` vs `:precision`)
      - `:det` - Detection Error Tradeoff curve (`:fpr` vs `:fnr`)
      - a two-element vector `[x-axis y-axis]` of keywords or metric functions accepted by [[auc]]
    - `:average` - how to aggregate per-class AUC values (default: `mean`); supported values:
      - a function (e.g. `mean`) - macro average, applies the function to per-class AUC scores
      - `:micro` - micro average, concatenates all classes before computing a single AUC
      - `nil` - returns a map of `{class auc}` with no aggregation
    - `:weighted?` - when `true`, passes per-class instance counts as weights to `:average` function (default: `false`); ignored when `:average` is `:micro` or `nil`

  Returns a single aggregated AUC double when `:average` is a function or `:micro`,
  or a map of `{class auc}` when `:average` is `nil`. `NaN` per-class AUC values are replaced with `0.0`.

  See also [[auc]], [[auc-roc]], [[binary-measures-thr]]."
  ([classes scores] (multiclass-auc classes scores nil))
  ([classes scores params]
   (let [{:keys [metric weighted?]
          :or {metric :roc weighted? false}} (opts/drop-nil-options params)
         average (get params :average mean) ;; `nil` is a value: no average
         [x-axis y-axis] (case metric
                           :roc [:fpr :tpr]
                           :pr [:recall :precision]
                           :det [:fpr :fnr]
                           metric)
         all-classes (distinct classes)
         scores-map (multiclass-scores all-classes scores)]
     (if (= average :micro)
       (let [combined-classes (mapcat (fn [cl] (binary/binary-process-list classes [cl])) all-classes)
             combined-scores (mapcat scores-map all-classes)]
         (auc (binary-measures-thr combined-classes combined-scores) x-axis y-axis))
       (let [measures (->> all-classes
                           (map (fn [cl] (-> (binary-measures-thr classes (scores-map cl) [cl])
                                             (auc x-axis y-axis))))
                           (map (fn [^double v] (if (m/nan? v) 0.0 v))))]
         (cond
           (not average) (zipmap all-classes measures)
           weighted? (let [weights (map (frequencies classes) all-classes)]
                       (average measures weights))
           :else (average measures)))))))
