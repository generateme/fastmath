(ns ^:no-doc fastmath.stats.correlation
  "Covariance and correlation of sequences."
  (:require [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.vector :as v]
            [fastmath.stats.descriptive :refer [mean variance]])
  (:import [org.apache.commons.math3.stat.correlation KendallsCorrelation SpearmansCorrelation PearsonsCorrelation]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defn covariance
  "Covariance of two sequences.

  This function calculates the *sample* covariance.

  Parameters:

  - `[vs1 vs2]` (sequence of two sequences): A sequence containing the two sequences of numbers.
  - `vs1`, `vs2` (sequences): The two sequences of numbers directly as arguments.

  Both sequences must have the same length. Throws `ex-info` otherwise.

  Returns the calculated sample covariance as a double.

  See also [[correlation]], [[covariance-matrix]]."
  (^double [[vs1 vs2]] (covariance vs1 vs2))
  (^double [vs1 vs2]
   (opts/require-equal-sizes [vs1 vs2])
   (let [avs1 (m/seq->double-array vs1)
         avs2 (m/seq->double-array vs2)]
     (m// (v/dot (v/shift avs1 (m/- (mean avs1)))
               (v/shift avs2 (m/- (mean avs2))))
        (m/dec (alength avs1))))))

(defn correlation
  "Calculates the correlation coefficient between two sequences.

  By default, this function calculates the Pearson product-moment correlation
  coefficient, which measures the linear relationship between two datasets.

  This function handles the standard deviation normalization based on whether
  the inputs `vs1` and `vs2` are treated as samples or populations (it uses
  sample standard deviation derived from [[variance]]).

  Parameters:

  - `[vs1 vs2]` (sequence of two sequences): A sequence containing the two sequences of numbers.
  - `vs1`, `vs2` (sequences): The two sequences of numbers directly as arguments.

  Both sequences must have the same length. Throws `ex-info` otherwise.

  Returns the calculated correlation coefficient (a value between -1.0 and 1.0) as a double.
  Returns `NaN` if one or both sequences have zero variance (are constant).

  See also [[covariance]], [[pearson-correlation]], [[spearman-correlation]], [[kendall-correlation]], [[correlation-matrix]]."
  (^double [[vs1 vs2]] (correlation vs1 vs2))
  (^double [vs1 vs2]
   (opts/require-equal-sizes [vs1 vs2])
   (let [avs1 (m/seq->double-array vs1)
         avs2 (m/seq->double-array vs2)
         cov (covariance avs1 avs2)
         v1 (variance avs1)
         v2 (variance avs2)]
     (if (or (m/zero? v1) (m/zero? v2))
       ##NaN
       (m// cov (m/sqrt (m/* v1 v2)))))))

(defn spearman-correlation
  "Calculates Spearman's rank correlation coefficient between two sequences.

  Spearman's rank correlation is a non-parametric measure of the monotonic
  relationship between two datasets. It assesses how well the relationship between
  two variables can be described using a monotonic function. It does not require
  the data to be linearly related or follow a specific distribution. The
  coefficient is calculated on the ranks of the data rather than the raw values.

  Parameters:

  - `[vs1 vs2]` (sequence of two sequences): A sequence containing the two sequences of numbers.
  - `vs1`, `vs2` (sequences): The two sequences of numbers directly as arguments.

  Both sequences must have the same length.

  Returns the calculated Spearman rank correlation coefficient (a value between -1.0 and 1.0) as a double.
  A value of 1 indicates a perfect monotonic increasing relationship, -1 a perfect
  monotonic decreasing relationship, and 0 no monotonic relationship.

  See also [[pearson-correlation]], [[kendall-correlation]], [[correlation]]."
  (^double [[vs1 vs2]] (spearman-correlation vs1 vs2))
  (^double [vs1 vs2]
   (.correlation (SpearmansCorrelation.) (m/seq->double-array vs1) (m/seq->double-array vs2))))

(defn pearson-correlation
  "Calculates the Pearson product-moment correlation coefficient between two sequences.

  This function measures the linear relationship between two datasets. The coefficient
  value ranges from -1.0 (perfect negative linear correlation) to 1.0 (perfect
  positive linear correlation), with 0.0 indicating no linear correlation.

  Parameters:

  - `[vs1 vs2]` (sequence of two sequences): A sequence containing the two sequences of numbers.
  - `vs1`, `vs2` (sequences): The two sequences of numbers directly as arguments.

  Both input sequences must contain only numbers and must have the same length.

  Returns the calculated Pearson correlation coefficient as a double. Returns `NaN` if
  either sequence has zero variance (i.e., all elements are the same).

  See also [[correlation]] (general correlation, defaults to Pearson), [[spearman-correlation]],
  [[kendall-correlation]], [[correlation-matrix]]."
  (^double [[vs1 vs2]] (pearson-correlation vs1 vs2))
  (^double [vs1 vs2]
   (.correlation (PearsonsCorrelation.) (m/seq->double-array vs1) (m/seq->double-array vs2))))

(defn kendall-correlation
  "Calculates Kendall's rank correlation coefficient (Kendall's Tau) between two sequences.

  Kendall's Tau is a non-parametric statistic used to measure the ordinal association
  between two measured quantities. It assesses the degree of similarity between the
  orderings of data when ranked by each of the quantities.

  The coefficient value ranges from -1.0 (perfect disagreement in ranking) to 1.0
  (perfect agreement in ranking), with 0.0 indicating no monotonic relationship.
  Unlike Pearson correlation, it does not require the relationship to be linear.

  Parameters:

  - `[vs1 vs2]` (sequence of two sequences): A sequence containing the two sequences of numbers.
  - `vs1`, `vs2` (sequences): The two sequences of numbers directly as arguments.

  Both input sequences must contain only numbers and must have the same length.

  Returns the calculated Kendall's Tau coefficient as a double.

  See also [[pearson-correlation]], [[spearman-correlation]], [[correlation]]."
  (^double [[vs1 vs2]] (kendall-correlation vs1 vs2))
  (^double [vs1 vs2]
   (.correlation (KendallsCorrelation.) (m/seq->double-array vs1) (m/seq->double-array vs2))))

(defn coefficient-matrix
  "Generates a matrix of pairwise coefficients from a sequence of sequences.

  This function calculates a matrix where the element at row `i` and column `j`
  is the result of applying the provided `measure-fn` to the `i`-th sequence
  and the `j`-th sequence from the input `vss`.

  Parameters:

  - `vss` (sequence of sequences of numbers): The collection of data sequences. Each
    inner sequence is treated as a variable or set of observations. All inner
    sequences should ideally have the same length if the `measure-fn` expects it.
  - `measure-fn` (function, optional): A function of two arguments (sequences)
    that returns a double representing the coefficient or measure between them.
    Defaults to [[pearson-correlation]].
  - `symmetric?` (boolean, optional): If `true`, the function assumes that
    `measure-fn(a, b)` is equal to `measure-fn(b, a)`. It calculates the upper
    (or lower) triangle of the matrix and mirrors the values to the other side.
    This is an optimization for symmetric measures like correlation and covariance.
    If `false` (default), all pairwise combinations `(i, j)` are calculated independently.

  Returns a sequence of sequences (a matrix) of doubles.

  Note: While this function's `symmetric?` parameter defaults to `false`,
  convenience functions like [[correlation-matrix]] and [[covariance-matrix]]
  wrap this function and explicitly set `symmetric?` to `true` as their
  respective measures are symmetric.

  See also [[correlation-matrix]], [[covariance-matrix]]."
  ([vss] (coefficient-matrix vss pearson-correlation))
  ([vss measure-fn] (coefficient-matrix vss measure-fn false))
  ([vss measure-fn symmetric?]
   (if symmetric?
     (let [avss (map-indexed (fn [id v] [id (m/seq->double-array v)]) vss)
           cache (atom {})]
       (for [[^long id1 ^doubles a] avss]
         (mapv (fn [[^long id2 ^doubles b]]
                 (let [key (if (m/< id1 id2) [id1 id2] [id2 id1])]
                   (if (contains? @cache key)
                     (@cache key)
                     (let [cov (measure-fn a b)]
                       (swap! cache assoc key cov)
                       cov)))) avss)))
     (let [avss (map m/seq->double-array vss)]
       (for [^doubles a avss]
         (mapv #(measure-fn a ^doubles %) avss))))))

(defn correlation-matrix
  "Generates a matrix of pairwise correlation coefficients from a sequence of sequences.

  Given a collection of data sequences `vss`, where each inner sequence represents
  a variable, this function calculates a square matrix where the element at row `i`
  and column `j` is the correlation coefficient between the `i`-th and `j`-th
  sequences in `vss`.

  Parameters:

  - `vss` (sequence of sequences of numbers): The collection of data sequences.
    Each inner sequence is treated as a variable. All inner sequences must have the same length.
  - `measure` (keyword, optional): Specifies the type of correlation coefficient to calculate.
    Defaults to `:pearson`.
    - `:pearson` (default): Calculates the Pearson product-moment correlation coefficient.
    - `:kendall`: Calculates Kendall's Tau rank correlation coefficient.
    - `:spearman`: Calculates Spearman's rank correlation coefficient.

  Returns a sequence of sequences (a matrix) of doubles representing the correlation matrix.
  The matrix is symmetric, as correlation is a symmetric measure.

  See also [[pearson-correlation]], [[spearman-correlation]], [[kendall-correlation]],
  [[covariance-matrix]], [[coefficient-matrix]]."
  ([vss] (correlation-matrix vss :pearson))
  ([vss measure]
   (let [measure (get {:pearson pearson-correlation
                       :kendall kendall-correlation
                       :spearman spearman-correlation} measure pearson-correlation)]
     (coefficient-matrix vss measure true))))

(defn covariance-matrix
  "Generates a matrix of pairwise covariance coefficients from a sequence of sequences.

  Given a collection of data sequences `vss`, where each inner sequence represents
  a variable, this function calculates a square matrix where the element at row `i`
  and column `j` is the sample covariance between the `i`-th and `j`-th sequences
  in `vss`.

  Parameters:

  - `vss` (sequence of sequences of numbers): The collection of data sequences.
    Each inner sequence is treated as a variable. All inner sequences must have the same length.

  Returns a sequence of sequences (a matrix) of doubles representing the covariance matrix.
  The matrix is symmetric, as covariance is a symmetric measure ($Cov(X,Y) = Cov(Y,X)$).

  Internally uses [[coefficient-matrix]] with the [[covariance]] function and `symmetric?` set to `true`.

  See also [[covariance]], [[correlation-matrix]], [[coefficient-matrix]]."
  [vss] (coefficient-matrix vss covariance true))
