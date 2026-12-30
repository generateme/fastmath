(ns fastmath.stats
  "Namespace provides a comprehensive collection of functions for
  performing statistical analysis in Clojure. It focuses on providing efficient
  implementations for common statistical tasks, leveraging fastmath's underlying
  numerical capabilities.

  This namespace covers a wide range of statistical methods, including:

  *   **Descriptive Statistics**: Measures of central tendency (mean, median, mode, expectile),
      dispersion (variance, standard deviation, MAD, SEM), and shape (skewness, kurtosis, L-moments).
  *   **Quantiles and Percentiles**: Functions for calculating percentiles, quantiles, and the median,
      including weighted versions and various estimation strategies.
  *   **Intervals and Extents**: Methods for defining ranges within data, such as span, IQR,
      standard deviation/MAD/SEM extents, percentile/quantile intervals, prediction intervals (PI, HPDI),
      and fence boundaries for outlier detection.
  *   **Outlier Detection**: Functions for identifying data points outside conventional fence boundaries.
  *   **Data Transformation**: Utilities for scaling, centering, trimming, winsorizing,
      and applying power transformations (Box-Cox, Yeo-Johnson) to data.
  *   **Correlation and Covariance**: Measures of the linear and monotonic relationship
      between two or more variables (Pearson, Spearman, Kendall), and functions for
      generating covariance and correlation matrices.
  *   **Distance and Similarity Metrics**: Functions for quantifying differences or
      likeness between data sequences or distributions, including error metrics (MAE, MSE, RMSE),
      L-p norms, and various distribution dissimilarity/similarity measures.
  *   **Contingency Tables**: Functions for creating, analyzing, and deriving measures
      of association and agreement (Cramer's V, Cohen's Kappa) from contingency tables,
      including specialized functions for 2x2 tables.
  *   **Binary Classification Metrics**: Functions for generating confusion matrices
      and calculating a wide array of performance metrics (Accuracy, Precision, Recall, F1, MCC, etc.).
  *   **Effect Size**: Measures quantifying the magnitude of statistical effects,
      including difference-based (Cohen's d, Hedges' g, Glass's delta), ratio-based,
      ordinal/non-parametric (Cliff's Delta, Vargha-Delaney A), and overlap-based (Cohen's U, p-overlap),
      as well as measures related to explained variance (Eta-squared, Omega-squared, Cohen's f²).
  *   **Statistical Tests**: Functions for performing hypothesis tests, including:
      -   Normality and Shape tests (Skewness, Kurtosis, D'Agostino-Pearson K², Jarque-Bera, Bonett-Seier, Shapiro-Wilk).
      -   Binomial tests and confidence intervals, exact Fisher and McNemar tests of 2x2 tables.
      -   Location tests (one-sample and two-sample T/Z tests, paired/unpaired; Mann-Whitney and Wilcoxon rank tests).
      -   Correlation tests (Pearson, Spearman, Kendall).
      -   Variance tests (F-test, Levene's, Brown-Forsythe, Fligner-Killeen).
      -   Goodness-of-Fit and Independence tests (Power Divergence family including Chi-squared, G-test; AD/KS/CvM tests and their statistics).
      -   ANOVA and Rank Sum tests (One-way and Welch ANOVA, Tukey HSD, Kruskal-Wallis, Friedman).
      -   Permutation tests, adjustment of p-values for multiple tests and power analysis.
      -   Autocorrelation tests (Durbin-Watson).
  *   **Time Series Analysis**: Functions for analyzing the dependence structure of
      time series data, such as Autocorrelation (ACF) and Partial Autocorrelation (PACF).
  *   **Histograms**: Functions for computing 1d and 2d (grid-based) histograms and estimating optimal binning strategies.

  This namespace aims to provide a robust set of statistical tools for data analysis
  and modeling within the Clojure ecosystem."
  (:require [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.distance :as d]
            [fastmath.vector :as v]
            [fastmath.optimization.lbfgsb :as lbfgsb]
            [fastmath.stats.binary :as binary]
            [fastmath.facade :refer [export]]
            [fastmath.stats.descriptive :as descriptive]
            [fastmath.stats.correlation :as correlation]
            [fastmath.stats.contingency :as contingency]
            [fastmath.stats.effect-size :as effect-size]
            [fastmath.stats.hypothesis.common :as common]
            [fastmath.stats.hypothesis.normality :as normality]
            [fastmath.stats.hypothesis.counts :as counts]
            [fastmath.stats.hypothesis.location :as location]
            [fastmath.stats.hypothesis.anova :as anova]
            [fastmath.stats.hypothesis.variance :as variance]
            [fastmath.stats.hypothesis.rank :as rank]
            [fastmath.stats.hypothesis.goodness-of-fit :as goodness-of-fit]
            [fastmath.stats.hypothesis.association :as association]
            [fastmath.stats.hypothesis.multiple-comparisons :as multiple-comparisons]
            [fastmath.stats.hypothesis.permutation :as permutation]
            [fastmath.stats.hypothesis.power :as power])
  (:import [fastmath.vector Vec2]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

#_{:clj-kondo/ignore [:deprecated-var]}
(export descriptive/minimum
        descriptive/maximum
        descriptive/estimation-strategies-list
        descriptive/sum
        descriptive/percentile
        descriptive/percentiles
        descriptive/quantile
        descriptive/quantiles
        descriptive/wquantile
        descriptive/wquantiles
        descriptive/wmedian
        descriptive/median
        descriptive/median-3
        descriptive/mean
        descriptive/geomean
        descriptive/harmean
        descriptive/powmean
        descriptive/logmean
        descriptive/wmean
        descriptive/population-variance
        descriptive/population-wvariance
        descriptive/variance
        descriptive/wvariance
        descriptive/population-stddev
        descriptive/population-wstddev
        descriptive/stddev
        descriptive/wstddev
        descriptive/variation
        descriptive/median-absolute-deviation
        descriptive/mad
        descriptive/mean-absolute-deviation
        descriptive/sem
        descriptive/stddev-extent
        descriptive/mad-extent
        descriptive/sem-extent
        descriptive/percentile-extent
        descriptive/quantile-extent
        descriptive/pi
        descriptive/pi-extent
        descriptive/hpdi-extent
        descriptive/iqr
        descriptive/adjacent-values
        descriptive/inner-fence-extent
        descriptive/outer-fence-extent
        descriptive/span
        descriptive/extent
        descriptive/outliers
        descriptive/remove-outliers
        descriptive/wmodes
        descriptive/wmode
        descriptive/modes
        descriptive/mode
        descriptive/moment
        descriptive/second-moment
        descriptive/l-moment
        descriptive/l-variation
        descriptive/expectile
        descriptive/winsor
        descriptive/trim
        descriptive/trim-lower
        descriptive/trim-upper
        descriptive/robust-stddev
        descriptive/skewness
        descriptive/kurtosis
        descriptive/ci
        descriptive/bootstrap-ci
        descriptive/bootstrap
        descriptive/stats-map
        descriptive/standardize
        descriptive/robust-standardize
        descriptive/demean
        descriptive/rescale
        correlation/covariance
        correlation/correlation
        correlation/spearman-correlation
        correlation/pearson-correlation
        correlation/kendall-correlation)

(defn ^{:deprecated "Use [[dissimilarity]]."} kullback-leibler-divergence
  "Kullback-Leibler divergence of two sequences."
  (^double [[vs1 vs2]] (kullback-leibler-divergence vs1 vs2))
  (^double [vs1 vs2]
   (let [pairs (map vector vs1 vs2)]
     (if (some (fn [[^double p ^double q]] (and (not (m/zero? p)) (m/zero? q))) pairs)
       ##Inf
       (let [res (->> pairs
                      (remove (fn [[^double p _]] (m/zero? p)))
                      (map (fn [[^double p ^double q]] (m/* p (m/log (m// p q))))))]
         (if (seq res) (sum res) 0.0))))))

(defn ^{:deprecated "Use [[dissimilarity]]."} jensen-shannon-divergence
  "Jensen-Shannon divergence of two sequences."
  (^double [[vs1 vs2]] (jensen-shannon-divergence vs1 vs2))
  (^double [vs1 vs2]
   (let [m (v/mult (mapv m/+ vs1 vs2) 0.5)]
     (m/* 0.5 (m/+ (kullback-leibler-divergence vs1 m)
                   (kullback-leibler-divergence vs2 m))))))

(export correlation/coefficient-matrix
        correlation/correlation-matrix
        correlation/covariance-matrix)

(defn- maybe-number->seq [vs1 vs2] (if (number? vs2) [(seq vs1) (repeat (count vs1) vs2)] [vs1 vs2]))

(defn me
  "Calculates the Mean Error (ME) between two sequences or a sequence and constant value.

  Parameters:

  - `vs1` (sequence of numbers): The first sequence.
  - `vs2-or-val` (sequence of numbers or single number): The second sequence of
    numbers, or a single number to compare against each element of `vs1`.

  Both sequences (`vs1` and `vs2`) must have the same length if both are sequences.
  If `vs2-or-val` is a single number, it is compared element-wise to `vs1`.

  Returns the calculated Mean Error as a double.

  Note: Positive ME indicates that `vs1` values tend to be greater than `vs2` values
  on average, while negative ME indicates `vs1` values tend to be smaller. ME can be
  influenced by the magnitude of errors and their signs. It does not directly measure
  the magnitude of the typical error due to potential cancellation of positive and
  negative differences.

  See also [[mae]] (Mean Absolute Error), [[mse]] (Mean Squared Error), [[rmse]] (Root Mean Squared Error)."
  (^double [[vs1 vs2-or-val]] (me vs1 vs2-or-val))
  (^double [vs1 vs2-or-val]
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val)]
     (mean (map m/- v1 v2))))
  (^double [vs1 vs2-or-val weights]
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val)]
     (m// (sum (map (fn [^double a ^double b ^double w] (m/* w (m/- a b))) v1 v2 weights))
          (sum weights)))))

(defn mae
  "Calculates the Mean Absolute Error (MAE) between two sequences or a sequence and constant value.

  MAE is a measure of the difference between two sequences of values. It quantifies
  the average magnitude of the errors, without considering their direction.

  Parameters:

  - `vs1` (sequence of numbers): The first sequence (often the observed or true values).
  - `vs2-or-val` (sequence of numbers or single number): The second sequence
    (often the predicted or reference values), or a single number to compare
    against each element of `vs1`.

  If both inputs are sequences, they must have the same length. If `vs2-or-val`
  is a single number, it is effectively treated as a sequence of that number
  repeated `count(vs1)` times.

  Returns the calculated Mean Absolute Error as a double.

  Note: MAE is less sensitive to large outliers than metrics like Mean Squared Error (MSE)
  because it uses the absolute value of differences rather than the squared difference.

  See also [[me]] (Mean Error), [[mse]] (Mean Squared Error), [[rmse]] (Root Mean Squared Error)."
  (^double [[vs1 vs2-or-val]] (mae vs1 vs2-or-val))
  (^double [vs1 vs2-or-val]
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val)]
     (mean (map (comp m/abs m/-) v1 v2))))
  (^double [vs1 vs2-or-val weights]
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val)]
     (m// (sum (map (fn [^double a ^double b ^double w] (m/* w (m/abs (m/- a b)))) v1 v2 weights))
          (sum weights)))))

(defn mape
  "Calculates the Mean Absolute Percentage Error (MAPE) between two sequences
  or a sequence and a constant value.

  MAPE is a measure of prediction accuracy of a forecasting method, for example
  in time series analysis. It is calculated as the average of the absolute
  percentage errors.

  Parameters:

  - `vs1` (sequence of numbers): The first sequence (conventionally, the actual or true values).
  - `vs2-or-val` (sequence of numbers or single number): The second sequence
    (conventionally, the predicted or reference values), or a single number to
    compare against each element of `vs1`.

  If both inputs are sequences, they must have the same length. If `vs2-or-val`
  is a single number, it is effectively treated as a sequence of that number
  repeated `count(vs1)` times.

  The optional third argument `weights` (sequence of numbers) gives the weighted average of the absolute percentage errors.

  Returns the calculated Mean Absolute Percentage Error as a double.

  Note: MAPE is scale-independent and useful for comparing performance across
  different datasets. However, it is undefined if any of the actual values (`x_i`)
  are zero, and can be skewed by small actual values.

  See also [[me]] (Mean Error), [[mae]] (Mean Absolute Error), [[mse]] (Mean Squared Error), [[rmse]] (Root Mean Squared Error)."
  (^double [[vs1 vs2-or-val]] (mape vs1 vs2-or-val))
  (^double [vs1 vs2-or-val]
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val)]
     (mean (map (fn [^double a ^double b]
                  (m/abs (m// (m/- a b) a))) v1 v2))))
  (^double [vs1 vs2-or-val weights]
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val)]
     (m// (sum (map (fn [^double a ^double b ^double w]
                      (m/* w (m/abs (m// (m/- a b) a)))) v1 v2 weights))
          (sum weights)))))

(defn rss
  "Calculates the Residual Sum of Squares (RSS) between two sequences or a sequence and a constant value.

  RSS is a measure of the discrepancy between data and a model, often used in
  regression analysis to quantify the total squared difference between observed
  values and predicted (or reference) values.

  Parameters:

  - `vs1` (sequence of numbers): The first sequence (often observed values).
  - `vs2-or-val` (sequence of numbers or single number): The second sequence
    (often predicted or reference values), or a single number to compare
    against each element of `vs1`.

  If both sequences (`vs1` and `vs2`) are provided, they must have the same length.
  If `vs2-or-val` is a single number, it is effectively treated as a sequence
  of that number repeated `count(vs1)` times.

  Returns the calculated Residual Sum of Squares as a double.

  See also [[mse]] (Mean Squared Error), [[rmse]] (Root Mean Squared Error), [[r2]] (Coefficient of Determination)."
  (^double [[vs1 vs2-or-val]] (rss vs1 vs2-or-val))
  (^double [vs1 vs2-or-val]
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val)]
     (sum (map (comp m/sq m/-) v1 v2)))))

(defn r2
  "Calculates the Coefficient of Determination ($R^2$) or adjusted version between two sequences or a sequence and a constant value.

  $R^2$ is a statistical measure that represents the proportion of the variance in the
  dependent variable that is predictable from the independent variable(s) in a
  statistical model. It indicates how well the model fits the observed data.

  The standard $R^2$ is calculated as $1 - (RSS / TSS)$, where:
  - $RSS$ (Residual Sum of Squares) is the sum of the squared differences
    between the observed values (`vs1`) and the predicted/reference values (`vs2` or `vs2-or-val`).
    See [[rss]].
  - $TSS$ (Total Sum of Squares) is the sum of the squared differences
    between the observed values (`vs1`) and their mean. This is calculated
    using [[moment]] of order 2 with `:mean?` set to `false`.

  This function has two arities:

  1.  `(r2 vs1 vs2-or-val)`: Calculates the standard $R^2$.

      - `vs1` (seq of numbers): The sequence of observed or actual values.
      - `vs2-or-val` (seq of numbers or single number): The sequence of predicted or
        reference values, or a single constant value to compare against.

      Returns the calculated standard $R^2$ as a double. For simple linear regression,
      this is equal to the square of the Pearson correlation coefficient ([[r2-determination]]).
      $R^2$ typically ranges from 0 to 1 in this context, but can be negative
      if the chosen model fits the data worse than a horizontal line through the mean
      of the observed data.

  2.  `(r2 vs1 vs2-or-val no-of-variables)`: Calculates the **Adjusted $R^2$**.
      The adjusted $R^2$ is a modified version of $R^2$ that has been adjusted
      for the number of predictors in the model. It increases only if the new term
      improves the model more than would be expected by chance.
      The formula for adjusted $R^2$ is:
      $$ R^2_{adj} = 1 - (1 - R^2) \\frac{n-1}{n-p-1} $$
      where $n$ is the number of observations (length of `vs1`) and $p$ is the
      number of independent variables (`no-of-variables`).

      - `vs1` (seq of numbers): The sequence of observed or actual values.
      - `vs2-or-val` (seq of numbers or single number): The sequence of predicted or
        reference values, or a single constant value to compare against.
      - `no-of-variables` (double): The number of independent variables ($p$) used in the model
        that produced the `vs2-or-val` predictions.

      Returns the calculated adjusted $R^2$ as a double.

  Both `vs1` and `vs2` (if `vs2-or-val` is a sequence) must have the same length.

  See also [[rss]], [[mse]], [[rmse]], [[pearson-correlation]], [[r2-determination]]."
  (^double [[vs1 vs2-or-val]] (r2 vs1 vs2-or-val))
  (^double [vs1 vs2-or-val]
   (m/- 1.0 (m// (rss vs1 vs2-or-val)
             (moment vs1 2 {:mean? false}))))
  (^double [vs1 vs2-or-val ^double no-of-variables]
   (let [rr (r2 vs1 vs2-or-val)
         n (count vs1)]
     (m/- 1.0 (m/* (m/- 1.0 rr)
               (m// (m/dec n)
                  (m/- n no-of-variables 1.0)))))))

(defn mse
  "Calculates the Mean Squared Error (MSE) between two sequences or a sequence and a constant value.

  MSE is a measure of the quality of an estimator or predictor. It quantifies
  the average of the squared differences between corresponding elements of the
  input sequences.

  Parameters:

  - `vs1` (sequence of numbers): The first sequence (often the observed or true values).
  - `vs2-or-val` (sequence of numbers or single number): The second sequence
    (often the predicted or reference values), or a single number to compare
    against each element of `vs1`.

  If both inputs are sequences, they must have the same length. If `vs2-or-val`
  is a single number, it is effectively treated as a sequence of that number
  repeated `count(vs1)` times.

  Returns the calculated Mean Squared Error as a double.

  Note: MSE penalizes larger errors more heavily than smaller errors because the
  errors are squared. This makes it sensitive to outliers. It is the average
  of the [[rss]] (Residual Sum of Squares). Its square root is the [[rmse]].

  See also [[rss]] (Residual Sum of Squares), [[rmse]] (Root Mean Squared Error),
  [[me]] (Mean Error), [[mae]] (Mean Absolute Error), [[r2]] (Coefficient of Determination)."
  (^double [[vs1 vs2-or-val]] (mse vs1 vs2-or-val))
  (^double [vs1 vs2-or-val]
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val)]
     (mean (map (comp m/sq m/-) v1 v2))))
  (^double [vs1 vs2-or-val weights]
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val)]
     (m// (sum (map (fn [^double a ^double b ^double w] (m/* w (m/sq (m/- a b)))) v1 v2 weights))
          (sum weights)))))

(defn rmse
  "Calculates the Root Mean Squared Error (RMSE) between two sequences or a sequence and a constant value.

  RMSE is the square root of the [[mse]] (Mean Squared Error). It represents the
  standard deviation of the residuals (prediction errors) and has the same units
  as the original data, making it more interpretable than MSE. It measures the
  average magnitude of the errors, penalizing larger errors more than smaller ones
  due to the squaring involved.

  Parameters:

  - `vs1` (sequence of numbers): The first sequence (often the observed or true values).
  - `vs2-or-val` (sequence of numbers or single number): The second sequence
    (often the predicted or reference values), or a single number to compare
    against each element of `vs1`.

  If both inputs are sequences, they must have the same length. If `vs2-or-val`
  is a single number, it is effectively treated as a sequence of that number
  repeated `count(vs1)` times.

  Returns the calculated Root Mean Squared Error as a double.

  See also [[mse]] (Mean Squared Error), [[rss]] (Residual Sum of Squares),
  [[me]] (Mean Error), [[mae]] (Mean Absolute Error), [[r2]] (Coefficient of Determination)."
  (^double [[vs1 vs2-or-val]] (rmse vs1 vs2-or-val))
  (^double [vs1 vs2-or-val] (m/sqrt (mse vs1 vs2-or-val)))
  (^double [vs1 vs2-or-val weights] (m/sqrt (mse vs1 vs2-or-val weights))))

(defn count=
  "Count equal values in both seqs. Same as [[L0]]

  Calculates the number of pairs of corresponding elements that are equal between
  two sequences, or between a sequence and a single scalar value.

  Parameters:

  - `vs1` (sequence of numbers): The first sequence.
  - `vs2-or-val` (sequence of numbers or single number): The second sequence of
    numbers, or a single number to compare against each element of `vs1`.

  If both inputs are sequences, they must have the same length. If `vs2-or-val`
  is a single number, it is effectively treated as a sequence of that number
  repeated `count(vs1)` times.

  Returns the count of equal elements as a long integer."
  (^long [[vs1 vs2-or-val]] (count= vs1 vs2-or-val))
  (^long [vs1 vs2-or-val]
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val)]
     (count (filter (fn [^double v] (m/zero? v)) (map m/- v1 v2))))))

(def ^{:doc "Count equal values in both seqs. Alias for [[count=]]"} L0 count=)

(defn L1
  "Calculates the L1 distance (Manhattan or City Block distance) between two sequences or a sequence and a constant value.

  The L1 distance is the sum of the absolute differences between corresponding elements.

  Parameters:

  - `vs1` (sequence of numbers): The first sequence.
  - `vs2-or-val` (sequence of numbers or single number): The second sequence of numbers, or a single number to compare against each element of `vs1`.

  If both inputs are sequences, they must have the same length. If `vs2-or-val`
  is a single number, it is effectively treated as a sequence of that number
  repeated `count(vs1)` times.

  Returns the calculated L1 distance as a double.

  See also [[L2]], [[L2sq]], [[LInf]], [[mae]] (Mean Absolute Error)."
  (^double [[vs1 vs2-or-val]] (L1 vs1 vs2-or-val))
  (^double [vs1 vs2-or-val]
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val)]
     (d/manhattan v1 v2))))

(defn L2sq
  "Calculates the Squared Euclidean distance between two sequences or a sequence and a constant value.

  This is the sum of the squared differences between corresponding elements.
  It is equivalent to the [[rss]] (Residual Sum of Squares).

  Parameters:

  - `vs1` (sequence of numbers): The first sequence.
  - `vs2-or-val` (sequence of numbers or single number): The second sequence of numbers, or a single number to compare against each element of `vs1`.

  If both inputs are sequences, they must have the same length. If `vs2-or-val`
  is a single number, it is effectively treated as a sequence of that number
  repeated `count(vs1)` times.

  Returns the calculated Squared Euclidean distance as a double.

  See also [[L1]], [[L2]], [[LInf]], [[rss]] (Residual Sum of Squares), [[mse]] (Mean Squared Error)."
  (^double [[vs1 vs2-or-val]] (L2sq vs1 vs2-or-val))
  (^double [vs1 vs2-or-val]
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val)]
     (d/euclidean-sq v1 v2))))

(defn L2
  "Calculates the L2 distance (Euclidean distance) between two sequences or a sequence and a constant value.

  This is the standard straight-line distance between two points (vectors) in Euclidean space.
  It is the square root of the [[L2sq]] distance.

  Parameters:

  - `vs1` (sequence of numbers): The first sequence.
  - `vs2-or-val` (sequence of numbers or single number): The second sequence of numbers, or a single number to compare against each element of `vs1`.

  If both inputs are sequences, they must have the same length. If `vs2-or-val`
  is a single number, it is effectively treated as a sequence of that number
  repeated `count(vs1)` times.

  Returns the calculated L2 distance as a double.

  See also [[L1]], [[L2sq]], [[LInf]], [[rmse]] (Root Mean Squared Error)."
  (^double [[vs1 vs2-or-val]] (L2 vs1 vs2-or-val))
  (^double [vs1 vs2-or-val]
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val)]
     (d/euclidean v1 v2))))

(defn LInf
  "Calculates the L-infinity distance (Chebyshev distance) between two sequences or a sequence and a constant value.

  The Chebyshev distance is the maximum absolute difference between corresponding elements.

  Parameters:

  - `vs1` (sequence of numbers): The first sequence.
  - `vs2-or-val` (sequence of numbers or single number): The second sequence of numbers, or a single number to compare against each element of `vs1`.

  If both inputs are sequences, they must have the same length. If `vs2-or-val`
  is a single number, it is effectively treated as a sequence of that number
  repeated `count(vs1)` times.

  Returns the calculated L-infinity distance as a double.

  See also [[L1]], [[L2]], [[L2sq]]."
  (^double [[vs1 vs2-or-val]] (LInf vs1 vs2-or-val))
  (^double [vs1 vs2-or-val]
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val)]
     (d/chebyshev v1 v2))))

(defn psnr
  "Peak Signal-to-Noise Ratio (PSNR).

  PSNR is a measure used to quantify the quality of reconstruction of lossy
  compression codecs (e.g., for images or video). It is calculated using the
  Mean Squared Error (MSE) between the original and compressed images/signals.
  A higher PSNR generally indicates a higher quality signal reconstruction
  (i.e., less distortion).

  Parameters:

  - `vs1` (sequence of numbers): The first sequence (conventionally, the original or reference signal/data).
  - `vs2-or-val` (sequence of numbers or single number): The second sequence
    (conventionally, the reconstructed or noisy signal/data), or a single number
    to compare against each element of `vs1`.
  - `max-value` (optional, double): The maximum possible value of a sample in the data.
    If not provided, the function automatically determines the maximum value present
    across both input sequences (`vs1` and `vs2` if a sequence, or `vs1` and the scalar value
    if `vs2-or-val` is a number). Providing an explicit `max-value` is often more
    appropriate based on the data type's theoretical maximum range (e.g., 255 for 8-bit).

  If `vs2-or-val` is a sequence, both `vs1` and `vs2` must have the same length.

  Returns the calculated Peak Signal-to-Noise Ratio as a double. Returns `##Inf`
  if the MSE is zero (perfect match).

  See also [[mse]], [[rmse]]."
  (^double [[vs1 vs2-or-val]] (psnr vs1 vs2-or-val))
  (^double [vs1 vs2-or-val]
   (let [mx1 (maximum vs1)
         mx2 (double (if (number? vs2-or-val) vs2-or-val (maximum vs2-or-val)))]
     (psnr vs1 vs2-or-val (m/max mx1 mx2))))
  (^double [vs1 vs2-or-val ^double max-value]
   (m/- (m/* 20.0 (m/log10 max-value))
        (m/* 10.0 (m/log10 (mse vs1 vs2-or-val))))))

(export descriptive/estimate-bins
        descriptive/estimate-grid-size
        descriptive/histogram
        descriptive/histogram2d)

(defn- pq-from-histograms
  [P Q bins]
  (let [[Ph Qh] (histogram [P Q] bins)]
    [(map second (:bins Ph))
     (map second (:bins Qh))]))

(defn- normalize-PQ
  [P-observed Q-expected bins probabilities?]
  (let [[P Q] (cond
                (r/distribution? Q-expected) (descriptive/quantize-distribution P-observed Q-expected bins)
                bins (pq-from-histograms P-observed Q-expected bins) 
                :else [P-observed Q-expected])]
    (cond
      (r/distribution? Q-expected) [(v/div P (v/sum P)) Q]
      probabilities? [(v/div P (v/sum P)) (v/div Q (v/sum Q))]
      :else [P Q])))

(defn- remove-zeros-pairwise
  [[P Q]]
  (let [pairs (->> (map v/vec2 P Q)
                   (remove (fn [^Vec2 v] (or (m/zero? (.x v))
                                            (m/zero? (.y v))))))]
    [(map first pairs) (map second pairs)]))

(defn- safe-div
  ^double [^double n ^double d ^double e]
  (if (m/zero? d) (m// n e) (m// n d)))

(defn- make-safe-log
  [^double ex ^double e]
  (cond
    (m/== ex m/E) (fn ^double [^double v] (m/log (if (m/zero? v) e v)))
    (m/== ex 2.0) (fn ^double [^double v] (m/log2 (if (m/zero? v) e v)))
    (m/== ex 10.0) (fn ^double [^double v] (m/log10 (if (m/zero? v) e v)))
    :else (fn ^double [^double v] (m/logb ex (if (m/zero? v) e v)))))

(defn dissimilarity
  "Calculates a dissimilarity (distance) measure between two probability density functions, `P-observed` and `Q-expected`, given as histograms, frequencies, probabilities, or raw data.

  If `Q-expected` is a distribution object, a histogram is built from `P-observed` and compared against it directly. If `:bins` is set (and `Q-expected` is not a distribution), both `P-observed` and `Q-expected` are treated as raw data and turned into a matching pair of histograms.

  Parameters:

  - `method` (keyword): Dissimilarity method to use, see below.
  - `P-observed` (sequence of numbers): Frequencies, probabilities, or raw data.
  - `Q-expected` (sequence of numbers, or distribution object): Frequencies, probabilities, raw data, or a distribution object to compare `P-observed` against.
  - `opts` (map, optional):
    - `:probabilities?` (boolean): Whether `P-observed`/`Q-expected` are normalized to probabilities (summing to `1`) before computing the distance. Defaults to `true`.
    - `:bins` (long or keyword): Number of bins, or a bin-count estimation method, used to turn raw `P-observed`/`Q-expected` data into histograms, see [[histogram]] and [[estimate-bins]].
    - `:remove-zeros?` (boolean): Whether to drop paired entries where either `P-observed` or `Q-expected` is zero before computing the distance. Defaults to `false`.
    - `:epsilon` (double): Small number substituted for `0.0` wherever a division or logarithm would otherwise be undefined. Defaults to `1.0e-6`.
    - `:log-base` (double): Base of the logarithm used by log-based methods. Defaults to `e`.
    - `:power` (double): Exponent used by the `:minkowski` method. Defaults to `2.0`.

  `method` is one of: `:euclidean`, `:city-block`, `:manhattan`, `:chebyshev`, `:minkowski`, `:sorensen`, `:gower`, `:soergel`, `:kulczynski`, `:canberra`, `:lorentzian`, `:non-intersection`, `:wave-hedges`, `:czekanowski`, `:motyka`, `:tanimoto`, `:jaccard`, `:dice`, `:bhattacharyya`, `:hellinger`, `:matusita`, `:squared-chord`, `:euclidean-sq`, `:squared-euclidean`, `:pearson-chisq`, `:chisq`, `:neyman-chisq`, `:squared-chisq`, `:symmetric-chisq`, `:divergence`, `:clark`, `:additive-symmetric-chisq`, `:kullback-leibler`, `:jeffreys`, `:k-divergence`, `:topsoe`, `:jensen-shannon`, `:jensen-difference`, `:taneja`, `:kumar-johnson`, `:avg` (the mean of the `:city-block` and `:chebyshev` distances).

  `:hellinger` and `:matusita` are calculated from the differences of the square roots of the values and include the pairs dropped by `:remove-zeros?`.

  When `Q-expected` is a distribution, the first and the last bin are extended to the infinities.

  Returns the calculated dissimilarity as a double.

  Definitions for the individual methods are given in the Comprehensive Survey on Distance/Similarity Measures between Probability Density Functions by Sung-Hyuk Cha.

  See also [[similarity]], [[histogram]], [[estimate-bins]]."
  (^double [method P-observed Q-expected] (dissimilarity method P-observed Q-expected nil))
  (^double [method P-observed Q-expected {:keys [bins probabilities? ^double epsilon ^double log-base ^double power remove-zeros?]
                                          :or {probabilities? true epsilon 1.0e-6 log-base m/E power 2.0}}]
   (let [pq (normalize-PQ P-observed Q-expected bins probabilities?)
         [P Q] (if remove-zeros? (remove-zeros-pairwise pq) pq)
         log-fn (make-safe-log log-base epsilon)]
     (case method
       :euclidean (L2 P Q)
       :city-block (L1 P Q)
       :manhattan (L1 P Q)
       :chebyshev (LInf P Q)
       :minkowski (m/pow (v/sum (map (fn [^double p ^double q] (m/pow (m/abs (m/- p q)) power)) P Q))
                         (m// power))
       :sorensen (safe-div (L1 P Q) (m/+ (v/sum P) (v/sum Q)) epsilon)
       :gower (safe-div (L1 P Q) (count P) epsilon)
       :soergel (safe-div (L1 P Q) (v/sum (v/emx P Q)) epsilon)
       :kulczynski (safe-div (L1 P Q) (v/sum (v/emn P Q)) epsilon)
       :canberra (v/sum (map (fn [^double p ^double q]
                               (safe-div (m/abs (m/- p q)) (m/+ p q) epsilon)) P Q))
       :lorentzian (v/sum (map (fn [^double p ^double q] (log-fn (m/inc (m/abs (m/- p q))))) P Q))
       :non-intersection (m/* 0.5 (L1 P Q))
       :wave-hedges (v/sum (map (fn [^double p ^double q]
                                  (safe-div (m/abs (m/- p q)) (m/max p q) epsilon)) P Q))
       :czekanowski (safe-div (L1 P Q) (m/+ (v/sum P) (v/sum Q)) epsilon)
       :motyka (safe-div (v/sum (v/emx P Q)) (m/+ (v/sum P) (v/sum Q)) epsilon)
       :tanimoto (let [mx (v/emx P Q)]
                   (safe-div (v/sum (v/sub mx (v/emn P Q))) (v/sum mx) epsilon))
       :jaccard (safe-div (L2sq P Q) (m/- (m/+ (v/sum (v/sq P))
                                               (v/sum (v/sq Q)))
                                          (v/sum (v/emult P Q))) epsilon)
       :dice (safe-div (L2sq P Q) (m/+ (v/sum (v/sq P))
                                       (v/sum (v/sq Q))) epsilon)
       :bhattacharyya (m/- (double (log-fn (v/sum (v/sqrt (v/emult P Q))))))
       ;; a pair with one zero contributes here, so `:remove-zeros?` does not apply
       :hellinger (m/* m/SQRT2 (L2 (v/sqrt (first pq)) (v/sqrt (second pq))))
       :matusita (L2 (v/sqrt (first pq)) (v/sqrt (second pq)))
       :squared-chord (L2sq (v/sqrt P) (v/sqrt Q))
       :euclidean-sq (L2sq P Q)
       :squared-euclidean (L2sq P Q)
       :pearson-chisq (v/sum (map (fn [^double p ^double q]
                                    (safe-div (m/sq (m/- p q)) q epsilon)) P Q))
       :chisq (v/sum (map (fn [^double p ^double q]
                            (safe-div (m/sq (m/- p q)) q epsilon)) P Q))
       :neyman-chisq (v/sum (map (fn [^double p ^double q]
                                   (safe-div (m/sq (m/- p q)) p epsilon)) P Q))
       :squared-chisq (v/sum (map (fn [^double p ^double q]
                                    (safe-div (m/sq (m/- p q)) (m/+ p q) epsilon)) P Q))
       :symmetric-chisq (m/* 2.0 (v/sum (map (fn [^double p ^double q]
                                               (safe-div (m/sq (m/- p q)) (m/+ p q) epsilon)) P Q)))
       :divergence (m/* 2.0 (v/sum (map (fn [^double p ^double q]
                                          (safe-div (m/sq (m/- p q)) (m/sq (m/+ p q)) epsilon)) P Q)))
       :clark (m/sqrt (v/sum (map (fn [^double p ^double q]
                                    (m/sq (safe-div (m/abs (m/- p q)) (m/+ p q) epsilon))) P Q)))
       :additive-symmetric-chisq (v/sum (map (fn [^double p ^double q]
                                               (safe-div (m/* (m/sq (m/- p q)) (m/+ p q))
                                                         (m/* p q)
                                                         epsilon)) P Q))
       :kullback-leibler (v/sum (map (fn [^double p ^double q]
                                       (m/* p (double (log-fn (safe-div p q epsilon))))) P Q))
       :jeffreys (v/sum (map (fn [^double p ^double q]
                               (m/* (m/- p q) (double (log-fn (safe-div p q epsilon))))) P Q))
       :k-divergence (v/sum (map (fn [^double p ^double q]
                                   (m/* p (double (log-fn (safe-div (m/* 2.0 p) (m/+ p q) epsilon))))) P Q))
       :topsoe (v/sum (map (fn [^double p ^double q]
                             (m/+ (m/* p (double (log-fn (safe-div (m/* 2.0 p) (m/+ p q) epsilon))))
                                  (m/* q (double (log-fn (safe-div (m/* 2.0 q) (m/+ p q) epsilon)))))) P Q))
       :jensen-shannon (m/* 0.5 (m/+ (v/sum (map (fn [^double p ^double q]
                                                   (m/* p (double (log-fn (safe-div (m/* 2.0 p) (m/+ p q) epsilon))))) P Q))
                                     (v/sum (map (fn [^double p ^double q]
                                                   (m/* q (double (log-fn (safe-div (m/* 2.0 q) (m/+ p q) epsilon))))) P Q))))
       :jensen-difference (v/sum (map (fn [^double p ^double q]
                                        (let [pq2 (m/* 0.5 (m/+ p q))]
                                          (m/- (m/* 0.5 (m/+ (m/* p (double (log-fn p)))
                                                             (m/* q (double (log-fn q))))) (m/* pq2 (double (log-fn pq2)))))) P Q))
       :taneja (v/sum (map (fn [^double p ^double q]
                             (let [pq2 (m/* 0.5 (m/+ p q))]
                               (m/* pq2 (double (log-fn (safe-div pq2 (m/sqrt (m/* p q)) epsilon)))))) P Q))
       :kumar-johnson (v/sum (map (fn [^double p ^double q]
                                    (safe-div (m/sq (m/- (m/sq p) (m/sq q)))
                                              (m/* 2.0 (m/sqrt (m/cb (m/* p q)))) epsilon)) P Q))
       :avg (m/* 0.5 (m/+ (L1 P Q) (LInf P Q)))))))

(defn similarity
  "Calculates a similarity measure between two probability density functions, `P-observed` and `Q-expected`, given as histograms, frequencies, probabilities, or raw data.

  If `Q-expected` is a distribution object, a histogram is built from `P-observed` and compared against it directly. If `:bins` is set (and `Q-expected` is not a distribution), both `P-observed` and `Q-expected` are treated as raw data and turned into a matching pair of histograms.

  Parameters:

  - `method` (keyword): Similarity method to use, see below.
  - `P-observed` (sequence of numbers): Frequencies, probabilities, or raw data.
  - `Q-expected` (sequence of numbers, or distribution object): Frequencies, probabilities, raw data, or a distribution object to compare `P-observed` against.
  - `opts` (map, optional):
    - `:probabilities?` (boolean): Whether `P-observed`/`Q-expected` are normalized to probabilities (summing to `1`) before computing the similarity. Defaults to `true`.
    - `:bins` (long or keyword): Number of bins, or a bin-count estimation method, used to turn raw `P-observed`/`Q-expected` data into histograms, see [[histogram]] and [[estimate-bins]].
    - `:epsilon` (double): Small number substituted for `0.0` wherever a division would otherwise be undefined. Defaults to `1.0e-6`.

  `method` is one of: `:intersection`, `:czekanowski`, `:motyka`, `:kulczynski`, `:ruzicka`, `:inner-product`, `:harmonic-mean`, `:cosine`, `:jaccard`, `:dice`, `:fidelity`, `:squared-chord`.

  Returns the calculated similarity as a double. Higher values generally indicate more similar distributions, though the range and interpretation depend on the chosen `method`.

  Definitions for the individual methods are given in the Comprehensive Survey on Distance/Similarity Measures between Probability Density Functions by Sung-Hyuk Cha.

  See also [[dissimilarity]], [[histogram]], [[estimate-bins]]."
  (^double [method P-observed Q-expected] (similarity method P-observed Q-expected nil))
  (^double [method P-observed Q-expected {:keys [bins probabilities? ^double epsilon]
                                          :or {probabilities? true epsilon 1.0e-6}}]
   (let [[P Q] (normalize-PQ P-observed Q-expected bins probabilities?)]
     (case method
       :intersection (v/sum (v/emn P Q))
       :czekanowski (safe-div (m/* 2.0 (v/sum (v/emn P Q))) (m/+ (v/sum P) (v/sum Q)) epsilon)
       :motyka (safe-div (v/sum (v/emn P Q)) (m/+ (v/sum P) (v/sum Q)) epsilon)
       :kulczynski (safe-div (v/sum (v/emn P Q)) (L1 P Q) epsilon)
       :ruzicka (safe-div (v/sum (v/emn P Q)) (v/sum (v/emx P Q)) epsilon)
       :inner-product (v/dot P Q)
       :harmonic-mean (m/* 2.0 (v/sum (map (fn [^double p ^double q]
                                           (safe-div (m/* p q) (m/+ p q) epsilon)) P Q)))
       :cosine (safe-div (v/sum (v/emult P Q)) (m/* (v/mag P) (v/mag Q)) epsilon)
       :jaccard (let [pq (v/sum (v/emult P Q))]
                  (safe-div pq (m/- (m/+ (v/magsq P) (v/magsq Q)) pq) epsilon))
       :dice (let [pq (v/sum (v/emult P Q))]
               (safe-div (m/* 2.0 pq) (m/+ (v/magsq P) (v/magsq Q)) epsilon))
       :fidelity (v/sum (v/sqrt (v/emult P Q)))
       :squared-chord (m/dec (m/* 2.0 (v/sum (v/sqrt (v/emult P Q)))))))))

(export effect-size/pooled-variance
        effect-size/pooled-stddev
        effect-size/pooled-mad
        effect-size/cohens-d
        effect-size/cohens-d-corrected
        effect-size/hedges-g
        effect-size/hedges-g-corrected
        effect-size/hedges-g*
        effect-size/glass-delta
        effect-size/means-ratio
        effect-size/means-ratio-corrected
        effect-size/cliffs-delta
        effect-size/ameasure
        effect-size/wmw-odds
        effect-size/p-overlap
        effect-size/cohens-u1-normal
        effect-size/cohens-u2-normal
        effect-size/cohens-u3-normal
        effect-size/cohens-u2
        effect-size/cohens-u1
        effect-size/cohens-u3
        effect-size/pearson-r
        effect-size/r2-determination
        effect-size/eta-sq
        effect-size/omega-sq
        effect-size/epsilon-sq
        effect-size/cohens-f2
        effect-size/cohens-f
        effect-size/anova-eta-sq
        effect-size/anova-omega-sq
        effect-size/anova-epsilon-sq
        effect-size/anova-cohens-f2
        effect-size/anova-cohens-f
        effect-size/cohens-q
        effect-size/rank-eta-sq
        effect-size/rank-epsilon-sq
        contingency/contingency-table
        contingency/rows->contingency-table
        contingency/contingency-table->marginals
        contingency/mcc
        contingency/cramers-c
        contingency/cramers-v
        contingency/cramers-v-corrected
        contingency/cohens-w
        contingency/tschuprows-t
        contingency/entropy
        contingency/joint-entropy
        contingency/mutual-information
        contingency/theils-u
        contingency/cohens-kappa
        contingency/weighted-kappa)

(defn durbin-watson
  "Calculates the Durbin-Watson statistic (d) for a sequence of residuals.

  This statistic is used to test for the presence of serial correlation,
  especially first-order (lag-1) autocorrelation, in the residuals from a
  regression analysis. Autocorrelation violates the assumption of independent errors.

  Parameters:

  - `rs` (sequence of numbers): The sequence of residuals from a regression model.
    The sequence should represent observations ordered by time or sequence index.

  Returns the calculated Durbin-Watson statistic as a double. The value ranges from 0 to 4.

  Interpretation:

  - Values near 2 suggest no first-order autocorrelation.
  - Values less than 2 suggest positive autocorrelation (residuals tend to be followed by residuals of the same sign).
  - Values greater than 2 suggest negative autocorrelation (residuals tend to be followed by residuals of the opposite sign)."
  [rs]
  (let [es (map (fn [[^double x1 ^double x2]] (m/- x1 x2)) (partition 2 1 rs))]
    (m// (v/dot es es) (v/dot rs rs))))

;; binary classification statistics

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

;; https://www.evidentlyai.com/classification-metrics/multi-class-metrics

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
  ([actual prediction {:keys [average metric weighted? ^double beta]
                       :or {average mean metric :f1-score weighted? false beta 1.0}}]
   (let [metric-fn (->metric-fn metric beta)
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
    (fn? axis) (apply map axis ((juxt :tp :fp :fn :tn) performance))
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
    - a function of `tp`, `fp`, `fn`, `tn` (called with the four columns from `performance`) that returns a sequence of values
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
  ([classes scores {:keys [average metric weighted?]
                    :or {average mean metric :roc weighted? false}}]
   (let [[x-axis y-axis] (case metric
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

(export contingency/contingency-2x2-measures-all
        contingency/contingency-2x2-measures)

;; acf/pacf

(defn- cov-for-acf
  ^double [xs1 xs2]
  (reduce m/+ 0.0 (map m/* xs1 xs2)))

;; http://feldman.faculty.pstat.ucsb.edu/174-03/lectures/l12
(defn acf
  "Calculates the Autocorrelation Function (ACF) for a given time series `data`.

  The ACF measures the linear dependence between a time series and its lagged values.
  It helps identify patterns (like seasonality or trend) and inform the selection of
  models for time series analysis (e.g., in ARIMA modeling).

  Parameters:

  * `data` (seq of numbers): The time series data.
  * `lags` (long or seq of longs, optional):
    * If a number, calculates ACF for lags from 0 up to this maximum lag.
    * If a sequence of numbers, calculates ACF for each lag specified in the sequence.
    * If omitted (1-arity call), calculates ACF for lags from 0 up to `(m/dec (count data))`.

  Returns a sequence of doubles: the autocorrelation coefficients for the specified lags.
  The value at lag 0 is always 1.0.

  See also [[acf-ci]] (Calculates ACF with confidence intervals), [[pacf]], [[pacf-ci]]."
  ([data] (acf data (m/dec (count data))))
  ([data lags]
   (let [vdata (vec (demean data))
         rcov0 (m// (cov-for-acf vdata vdata))]
     (map (fn [^long lag]
            (if (m/zero? lag)
              1.0
              (let [v2 (subvec vdata lag)
                    v1 (subvec vdata 0 (count v2))]
                (m/* rcov0 (cov-for-acf v1 v2))))) (if (number? lags)
                                                     (range (m/inc (long lags)))
                                                     (seq lags))))))

;; http://feldman.faculty.pstat.ucsb.edu/174-03/lectures/l13
(defn- pacf-durbin-levinson
  [data ^long lags]
  (let [acfs (vec (acf data lags))
        phis (reductions (fn [curr ^long id]
                           (let [phi (m// (m/- (double (acfs id))
                                               (sum
                                                (map-indexed (fn [^long idx ^double c]
                                                               (m/* c (double (acfs (m/dec (m/- id idx)))))) curr)))
                                          (m/- 1.0
                                               (sum (map-indexed (fn [^long id ^double c]
                                                                   (m/* c (double (acfs (m/inc id))))) curr))))]

                             (conj (mapv (fn [^double p1 ^double p2]
                                           (m/- p1 (m/* phi p2))) curr (reverse curr)) phi))) [(acfs 1)] (range 2 (m/inc lags)))]
    (conj (map last phis) 0.0)))

(defn pacf
  "Calculates the Partial Autocorrelation Function (PACF) for a given time series `data`.

  The PACF measures the linear dependence between a time series and its lagged values *after removing* the effects of the intermediate lags. It helps identify the direct relationship at each lag and is used to determine the order of autoregressive (AR) components in time series models (e.g., ARIMA).

  Parameters:

  * `data` (seq of numbers): The time series data.
  * `lags` (long, optional): The maximum lag for which to calculate the PACF. If omitted, calculates PACF for lags from 0 up to `(dec (count data))`.

  Returns a sequence of doubles representing the partial autocorrelation coefficients for the specified lags. The value at lag 0 is always 0.0 (it is 1.0 in some other software).

  See also [[acf]], [[acf-ci]], [[pacf-ci]]."
  ([data] (pacf data (m/long-dec (count data))))
  ([data ^long lags]
   (if (m/zero? lags)
     '(0.0)
     (pacf-durbin-levinson data lags))))

(defn- p-acf-ci-value
  ^double [data ^double alpha]
  (m/* (m// (m/sqrt (count data)))
       (double (r/icdf r/default-normal (m/* 0.5 (m/inc (m/- 1.0 alpha)))))))

(defn pacf-ci
  "Calculates the Partial Autocorrelation Function (PACF) for a time series and provides approximate confidence intervals.

  This function computes the PACF of the input time series `data` for specified lags
  (see [[pacf]]) and includes approximate confidence intervals around the PACF
  estimates. These intervals help determine whether the partial autocorrelation at
  a specific lag is statistically significant (i.e., likely non-zero in the population).

  Parameters:

  * `data` (seq of numbers): The time series data.
  * `lags` (long, optional): The maximum lag for which to calculate the PACF and CI.
    If omitted, calculates for lags up to `(dec (count data))`.
  * `alpha` (double, optional): The significance level for the confidence intervals.
    Defaults to `0.05` (for a 95% CI).

  Returns a map containing:

  * `:ci` (double): The value of the approximate standard confidence interval bound
    for lags > 0. If the absolute value of a PACF
    coefficient at lag `k > 0` exceeds this value, it is considered statistically significant.
  * `:pacf` (seq of doubles): The sequence of partial autocorrelation coefficients
    at lags from 0 up to `lags` (calculated using [[pacf]]).

  See also [[pacf]], [[acf]], [[acf-ci]]."
  ([data] (pacf-ci data (m/long-dec (count data))))
  ([data lags] (pacf-ci data lags 0.05))
  ([data ^long lags ^double alpha]
   (let [pacf-data (pacf data lags)
         ci (p-acf-ci-value data alpha)]
     {:ci ci
      :pacf pacf-data})))

(defn acf-ci
  "Calculates the Autocorrelation Function (ACF) for a time series and provides approximate confidence intervals.

  This function computes the ACF of the input time series `data` for specified lags
  (see [[acf]]) and includes approximate confidence intervals around the ACF
  estimates. These intervals help determine whether the autocorrelation at a
  specific lag is statistically significant (i.e., likely non-zero in the population).

  Parameters:

  * `data` (seq of numbers): The time series data.
  * `lags` (long or seq of longs, optional):
    * If a number, calculates ACF for lags from 0 up to this maximum lag.
    * If a sequence of numbers, calculates ACF for each lag specified in the sequence.
    * If omitted (1-arity call), calculates ACF for lags from 0 up to `(dec (count data))`.
  * `alpha` (double, optional): The significance level for the confidence intervals.
    Defaults to `0.05` (for a 95% CI).

  Returns a map containing:

  * `:ci` (double): The value of the approximate standard confidence interval bound
    for lags > 0. If the absolute value of an ACF
    coefficient at lag `k > 0` exceeds this value, it is considered statistically significant.
  * `:acf` (seq of doubles): The sequence of autocorrelation coefficients
    at lags from 0 up to `lags` (or specified lags if `lags` is a sequence), calculated
    using [[acf]].
  * `:cis` (seq of doubles): Bartlett's confidence interval bound for every returned lag. The bound at lag `k`
    is based on the autocorrelations at the lags from 1 to `k - 1`, assuming that the series is a moving
    average of order `k - 1`. It is `0.0` at lag 0 and equal to `:ci` at lag 1.

  See also [[acf]], [[pacf]], [[pacf-ci]]."
  ([data] (acf-ci data (m/long-dec (count data))))
  ([data lags] (acf-ci data lags 0.05))
  ([data lags ^double alpha]
   (let [ci (p-acf-ci-value data alpha)
         max-lag (long (if (number? lags) lags (reduce m/max 0 lags)))
         all-acf (vec (acf data max-lag))
         ;; Bartlett: the variance at lag k uses the correlations at the lags 1 to k-1
         all-cis (->> (subvec all-acf 1)
                      (reductions (fn [^double acc ^double r] (m/+ acc (m/* 2.0 r r))) 1.0)
                      (map (fn [^double v] (m/* ci (m/sqrt v))))
                      (cons 0.0)
                      (vec))
         selected-lags (if (number? lags) (range (m/inc max-lag)) lags)]
     {:ci ci
      :acf (map all-acf selected-lags)
      :cis (map all-cis selected-lags)})))

;;

(defn- estimate-acceleration
  "Estimates acceleration for BCA bootstrap confidence interval computation"
  ^double [avs]
  (m// (skewness avs :skew) -6.0))

(defn- cdf-accelerated-quantile
  ^double [^double z0 ^double z ^double a]
  (let [num (m/+ z0 z)
        a (if (m/nan? a) 0.0 a) ;; undefined skewness of constant data
        denom (m/- 1.0 (m/* a num))]
    ;; `z0` is infinite when no replicate is below (or above) the statistic
    (r/cdf r/default-normal (if (m/inf? z0) z0 (m/+ z0 (m// num denom))))))

(defn- empirical-cdf
  ^double [vs ^double value]
  (m// (double (count (filter (fn [^double v] (m/< v value)) vs))) (count vs)))

(defn- percentile-bca-common
  [avs p1 p2 m accel estimation-strategy]
  (let [z0 (double (r/icdf r/default-normal (empirical-cdf avs m)))
        z1 (double (r/icdf r/default-normal (m// (double p1) 100.0)))
        z2 (double (r/icdf r/default-normal (m// (double p2) 100.0)))
        q1 (cdf-accelerated-quantile z0 z1 accel)
        q2 (cdf-accelerated-quantile z0 z2 accel)]
    [(quantile avs q1 estimation-strategy)
     (quantile avs q2 estimation-strategy)
     m]))

(defn percentile-bca-extent
  "Return bias corrected percentile range and mean for bootstrap samples. Also accounts for variance
   variations throught the accelaration parameter.
  See https://projecteuclid.org/euclid.ss/1032280214

  `p` - calculates extent of bias corrected `p` and `100-p` (default: `p=2.5`)

  Set `estimation-strategy` to `:r7` to get the same result as in R `coxed::bca`."
  ([vs] (percentile-bca-extent vs 2.5))
  ([vs ^double p] (percentile-bca-extent vs p (m/- 100.0 p)))
  ([vs p1 p2] (percentile-bca-extent vs p1 p2 :legacy))
  ([vs p1 p2 estimation-strategy]
   (let [avs (m/seq->double-array vs)
         accel (estimate-acceleration avs)]
     (percentile-bca-common avs p1 p2 (mean avs) accel estimation-strategy)))
  ([vs p1 p2 accel estimation-strategy]
   (let [avs (m/seq->double-array vs)]
     (percentile-bca-common avs p1 p2 (mean avs) accel estimation-strategy))))

(defn percentile-bc-extent
  "Return bias corrected percentile range and mean for bootstrap samples.
  See https://projecteuclid.org/euclid.ss/1032280214

  `p` - calculates extent of bias corrected `p` and `100-p` (default: `p=2.5`)

  Set `estimation-strategy` to `:r7` to get the same result as in R `coxed::bca`."
  ([vs] (percentile-bc-extent vs 2.5))
  ([vs ^double p] (percentile-bc-extent vs p (m/- 100.0 p)))
  ([vs p1 p2] (percentile-bc-extent vs p1 p2 :legacy))
  ([vs p1 p2 estimation-strategy]
   (percentile-bca-extent vs p1 p2 0.0 estimation-strategy)))

#_{:clj-kondo/ignore [:deprecated-var]}
(export counts/binomial-ci-methods
        counts/binomial-ci
        common/p-value
        normality/skewness-test
        normality/kurtosis-test
        normality/normality-test
        normality/jarque-bera-test
        normality/bonett-seier-test
        counts/binomial-test
        location/t-test-one-sample
        location/ttest-one-sample
        location/z-test-one-sample
        location/t-test-two-samples
        location/ttest-two-samples
        location/z-test-two-samples
        variance/f-test
        counts/power-divergence-test
        counts/chisq-test
        counts/multinomial-likelihood-ratio-test
        counts/minimum-discrimination-information-test
        counts/neyman-modified-chisq-test
        counts/freeman-tukey-test
        counts/cressie-read-test
        anova/one-way-anova-test
        variance/levene-test
        variance/brown-forsythe-test
        variance/fligner-killeen-test
        goodness-of-fit/ks-statistic
        goodness-of-fit/cvm-statistic
        goodness-of-fit/ad-statistic
        goodness-of-fit/ad-test-one-sample
        goodness-of-fit/cvm-test-one-sample
        goodness-of-fit/ks-test-one-sample
        goodness-of-fit/ks-test-two-samples
        rank/kruskal-test
        rank/mann-whitney-test
        rank/wilcoxon-test
        rank/friedman-test
        counts/fisher-exact-test
        counts/mcnemar-test
        normality/shapiro-wilk-test
        association/correlation-test
        multiple-comparisons/tukey-hsd-test
        multiple-comparisons/adjust-p-values
        permutation/permutation-test
        effect-size/cohens-d-ci
        effect-size/anova-eta-sq-ci
        power/power-analysis)

;; transformations

(defn- box-cox-scaled
  [nxs sgn ^double lambda gm]
  (let [gm (if (number? gm) (double gm) (geomean nxs))]
    (if (seq sgn)
      (if (m/zero? lambda)
        (map (fn [^double s ^double x] (m/* gm s (m/log (m/inc x)))) sgn nxs)
        (let [fact (m/* lambda (m/pow gm (m/dec lambda)))]
          (map (fn [^double s ^double x] (m// (m/dec (m/* s (m/pow x lambda))) fact)) sgn nxs)))
      (if (m/zero? lambda)
        (map (fn [^double x] (m/* gm (m/log x))) nxs)
        (let [fact (m/* lambda (m/pow gm (m/dec lambda)))]
          (map (fn [^double x] (m// (m/dec (m/pow x lambda)) fact)) nxs))))))

(defn- box-cox-scaled-inv
  [xs ^double lambda {:keys [^double alpha negative? scaled?] :or {alpha 0.0}}]
  (when-not (number? scaled?)
    (throw (ex-info "Inverse of a scaled Box-Cox transformation requires the actual numeric geometric mean (`:scaled?`) used by the forward transformation; the auto-compute sentinel `true` can't be inverted, since it can't be recovered from the already-transformed data."
                     {:scaled? scaled?})))
  (-> (let [gm (double scaled?)]
        (if negative?
          (if (m/zero? lambda)
            (map (fn [^double x] (m/* (m/sgn x) (m/dec (m/exp (m// (m/abs x) gm))))) xs)
            (let [rl (m// lambda)
                  fact (m/* lambda (m/pow gm (m/dec lambda)))]
              (map (fn [^double x]
                     (let [y (m/inc (m/* fact x))]
                       (m/* (m/sgn y) (m/pow (m/abs y) rl)))) xs))            )
          (if (m/zero? lambda)
            (map (fn [^double x] (m/exp (m// x gm))) xs)
            (let [fact (m/* lambda (m/pow gm (m/dec lambda)))
                  rl (m// lambda)]
              (map (fn [^double x] (m/pow (m/inc (m/* fact x)) rl)) xs)))))
      (v/shift (m/- alpha))))

(defn- box-cox-not-scaled
  [nxs sgn ^double lambda]
  (if (seq sgn)
    (if (m/zero? lambda)
      (map (fn [^double s ^double x] (m/* s (m/log (m/inc x)))) sgn nxs)
      (map (fn [^double s ^double x] (m// (m/dec (m/* s (m/pow x lambda))) lambda)) sgn nxs))
    (if (m/zero? lambda)
      (map m/log nxs)
      (map (fn [^double x] (m// (m/dec (m/pow x lambda)) lambda)) nxs))))

(defn- box-cox-not-scaled-inv
  [xs ^double lambda {:keys [^double alpha negative?] :or {alpha 0.0}}]
  (-> (if negative?
        (if (m/zero? lambda)
          (map (fn [^double x] (m/* (m/sgn x) (m/dec (m/exp (m/abs x))))) xs)
          (let [rl (m// lambda)]
            (map (fn [^double x]
                   (let [y (m/inc (m/* lambda x))]
                     (m/* (m/sgn y) (m/pow (m/abs y) rl)))) xs)))
        (if (m/zero? lambda)
          (map m/exp xs)
          (let [rl (m// lambda)]
            (map (fn [^double x] (m/pow (m/inc (m/* lambda x)) rl)) xs))))
      (v/shift (m/- alpha))))

(defn- box-cox-prepare-data
  [xs {:keys [^double alpha negative?]
       :or {alpha 0.0}}]
  (let [d (if (m/zero? alpha) xs (v/shift xs alpha))]
    (if negative?
      [(v/abs d) (map m/sgn d)]
      [(map (fn [^double x] (if (m/neg? x) ##NaN x)) d) nil])))

(defn- box-cox-maximize-ll
  ^double [nxs sgn lambda-range]
  (let [[^double lambda-min ^double lambda-max :as lr] (or lambda-range [-3.0 3.0])
        lxs (v/sum (map m/log nxs))
        n- (m/- (m/* 0.5 (count nxs)))
        target (fn ^double [[^double l]]
                 (let [res (box-cox-not-scaled nxs sgn l)
                       v (variance res)]
                   (m/+ (m/* n- (m/log v))
                        (m/* (m/dec l) lxs))))]
    (if (m/nan? lxs)
      ##NaN
      (-> (lbfgsb/lbfgsb target {:bounds [lr]
                                 :goal :maximize
                                 :initial [(m/lerp lambda-min lambda-max 0.51)]})
          (ffirst)))))

(defn box-cox-infer-lambda
  "Finds the optimal lambda (λ) parameter for the Box-Cox transformation of a dataset using the Maximum Likelihood Estimation (MLE) method.

  The Box-Cox transformation is a family of power transformations often applied to positive data to make it more closely resemble a normal distribution and stabilize variance. This function estimates the lambda value that maximizes the log-likelihood function of the transformed data, assuming the transformed data is normally distributed.

  Parameters:

  - `xs` (sequence of numbers): The input numerical data sequence.
  - `lambda-range` (vector of two numbers, optional): A sequence `[min-lambda, max-lambda]` defining the closed interval within which the optimal lambda is searched. Defaults to `[-3.0, 3.0]`.
  - `opts` (map, optional): Additional options affecting the data used for the likelihood calculation. These options are passed to the internal data preparation step. Key options include:
    - `:alpha` (double, default 0.0): A constant value added to `xs` before estimating lambda. This is often used when `xs` contains zero or negative values and the standard Box-Cox (which requires positive input) is desired, or to explore transformations around a shifted location.
    - `:negative?` (boolean, default `false`): If `true`, indicates that the likelihood is estimated based on the modified Box-Cox transformation (Bickel and Doksum approach) suitable for negative values. The estimation process will work with the absolute values of the data shifted by `:alpha`.

  Returns the estimated optimal lambda value as a double. Returns `##NaN` when the data contain negative values (after the shift by `:alpha`) and `:negative?` is not set.

  The inferred lambda value can then be used as the `lambda` parameter for the [[box-cox-transformation]] function to apply the actual transformation to the dataset.

  See also [[box-cox-transformation]], [[yeo-johnson-infer-lambda]], [[yeo-johnson-transformation]]."
  (^double [xs] (box-cox-infer-lambda xs nil))
  (^double [xs lambda-range] (box-cox-infer-lambda xs lambda-range nil))
  (^double [xs lambda-range opts]
   (let [[nxs sgn] (box-cox-prepare-data xs opts)]
     (box-cox-maximize-ll nxs sgn lambda-range))))

(defn box-cox-transformation
  "Applies Box-Cox transformation to a data.

   The Box-Cox transformation is a family of power transformations used to stabilize variance and make data more normally distributed.

  Parameters:

  - `xs` (seq of numbers): The input data.
  - `lambda` (optional): The power parameter. If omitted, `nil` or `[lambda-min, lambda-max]`, `lambda` is inferred using maximum log likelihood.
  - Options map:
    - `alpha` (optional): A shift parameter applied before transformation.
    - `scaled?` (default `false`): Scale by geometric mean or any other number
    - `negative?` (default `false`): Allow negative values, the modified (Bickel and Doksum) transformation is used
    - `inverse?` (default: `false`): Perform inverse operation, `lambda` can't be inferred.

  Returns transformed data. Without `negative?` a negative value (after the shift by `alpha`) gives `##NaN`, and the results are all `##NaN` when `lambda` is inferred or the geometric mean is calculated from such data.

  See also [[box-cox-infer-lambda]], [[yeo-johnson-transformation]]."
  ([xs] (box-cox-transformation xs nil))
  ([xs lambda] (box-cox-transformation xs lambda nil))
  ([xs lambda {:keys [scaled? inverse?] :as opts}]
   (if inverse?
     (if scaled?
       (box-cox-scaled-inv xs lambda opts)
       (box-cox-not-scaled-inv xs lambda opts))
     (let [[nxs sgn] (box-cox-prepare-data xs opts)
           lambda (if (number? lambda) lambda (box-cox-maximize-ll nxs sgn lambda))]
       (if scaled?
         (box-cox-scaled nxs sgn lambda scaled?)
         (box-cox-not-scaled nxs sgn lambda))))))

(defn- yeo-johnson
  [nxs ^double lambda]
  (let [l2 (m/- 2.0 lambda)]
    (map (fn [^double x]
           (if (m/neg? x)
             (if (m/== lambda 2.0)
               (m/- (m/log (m/- 1.0 x)))
               (m/- (m// (m/dec (m/pow (m/- 1.0 x) l2)) l2)))
             (if (m/zero? lambda)
               (m/log (m/inc x))
               (m// (m/dec (m/pow (m/inc x) lambda)) lambda)))) nxs)))

(defn- yeo-johnson-inv
  [nxs ^double lambda]
  (let [l2 (m/- 2.0 lambda)]
    (map (fn [^double x]
           (if (m/neg? x)
             (if (m/== lambda 2.0)
               (m/- 1.0 (m/exp (m/- x)))
               (m/- 1.0 (m/pow (m/inc (m/* l2 (m/- x))) (m// l2))))
             (if (m/zero? lambda)
               (m/dec (m/exp x))
               (m/dec (m/pow (m/inc (m/* lambda x)) (m// lambda)))))) nxs)))

(defn- yeo-johnson-maximize-ll
  ^double [nxs lambda-range]
  (let [[^double lambda-min ^double lambda-max :as lr] (or lambda-range [-3.0 3.0])
        lxs (v/sum (map (fn [^double x] (m/* (m/signum x) (m/log (m/inc (m/abs x))))) nxs))
        n- (m/- (m/* 0.5 (count nxs)))
        target (fn ^double [[^double l]]
                 (let [res (yeo-johnson nxs l)
                       v (variance res)]
                   (m/+ (m/* n- (m/log v))
                        (m/* (m/dec l) lxs))))]
    (-> (lbfgsb/lbfgsb target {:bounds [lr]
                               :goal :maximize
                               :initial [(m/lerp lambda-min lambda-max 0.51)]})
        (ffirst))))

(defn yeo-johnson-infer-lambda
  "Find optimal `lambda` parameter for Yeo-Johnson tranformation using maximum log likelihood method."
  (^double [xs] (yeo-johnson-infer-lambda xs nil))
  (^double [xs lambda-range] (yeo-johnson-infer-lambda xs lambda-range nil))
  (^double [xs lambda-range {:keys [^double alpha] :or {alpha 0.0}}]
   (let [nxs (if (m/zero? alpha) xs (v/shift xs alpha))]
     (yeo-johnson-maximize-ll nxs lambda-range))))

(defn yeo-johnson-transformation
  "Applies the Yeo-Johnson transformation to a dataset.

  This transformation is used to stabilize variance and make data more normally distributed. It extends the Box-Cox transformation to allow for zero and negative values.

  Parameters:

  - `xs`: The input dataset.
  - `lambda` (optional): The power parameter controlling the transformation. If `lambda` is omitted, `nil` or a range `[lambda-min, lambda-max]` it will be inferred using maximum log-likelihood method.
  - Options map:
    - `:alpha` (optional): A shift parameter applied before transformation.
    - `:inverse?` (optional): Perform inverse operation, `lambda` should be provided (can't be inferred). 

  Returns:

  - A transformed sequence of numbers.

  Related: `box-cox-tranformation`"
  ([xs] (yeo-johnson-transformation xs nil))
  ([xs lambda] (yeo-johnson-transformation xs lambda nil))
  ([xs lambda {:keys [^double alpha inverse?] :or {alpha 0.0}}]
   (if inverse?
     (let [nxs (yeo-johnson-inv xs lambda)]
       (if (m/zero? alpha) nxs (v/shift nxs (m/- alpha))))
     (let [nxs (if (m/zero? alpha) xs (v/shift xs alpha))
           lambda (if (number? lambda) lambda (yeo-johnson-maximize-ll nxs lambda))]
       (yeo-johnson nxs lambda)))))

;;

(defn power-transformation
  "Applies a power transformation to a data."
  {:deprecated "Use `(box-cox-transformation xs lambda {:scaled? true})"}
  ([xs] (power-transformation xs 0.0))
  ([xs ^double lambda]
   (box-cox-transformation xs lambda {:scaled? true}))
  ([xs ^double lambda ^double alpha]
   (box-cox-transformation xs lambda {:scaled? true :alpha alpha})))

(defn modified-power-transformation
  "Applies a modified power transformation (Bickel and Doksum) to a data."
  {:deprecated "Use `(box-cox-transformation xs lambda {:negative? true})"}
  ([xs] (modified-power-transformation xs 0.0))
  ([xs ^double lambda]
   (box-cox-transformation xs lambda {:negative? true}))
  ([xs ^double lambda ^double alpha]
   (box-cox-transformation xs lambda {:negative? true :alpha alpha})))
