(ns ^:no-doc fastmath.stats.error-measures
  "Error measures of two sequences and norms of their difference."
  (:require [fastmath.core :as m]
            [fastmath.distance :as d]
            [fastmath.options :as opts]
            [fastmath.stats.descriptive :refer [maximum mean moment sum]]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defn- maybe-number->seq
  "The compared sequences, a number is repeated. Throws `ex-info` when their sizes, or the one of `weights`, differ."
  ([vs1 vs2]
   (if (number? vs2)
     [(seq vs1) (repeat (count vs1) vs2)]
     (do (opts/require-equal-sizes [vs1 vs2])
         [vs1 vs2])))
  ([vs1 vs2 weights]
   (opts/require-equal-sizes [vs1 weights])
   (maybe-number->seq vs1 vs2)))

(defn me
  "Calculates the Mean Error (ME) between two sequences or a sequence and constant value.

  Parameters:

  - `vs1` (sequence of numbers): The first sequence.
  - `vs2-or-val` (sequence of numbers or single number): The second sequence of
    numbers, or a single number to compare against each element of `vs1`.

  Both sequences (`vs1` and `vs2`) must have the same length if both are sequences. Throws `ex-info` otherwise.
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
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val weights)]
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

  If both inputs are sequences, they must have the same length (throws `ex-info` otherwise). If `vs2-or-val`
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
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val weights)]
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

  If both inputs are sequences, they must have the same length (throws `ex-info` otherwise). If `vs2-or-val`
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
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val weights)]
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

  If both sequences (`vs1` and `vs2`) are provided, they must have the same length. Throws `ex-info` otherwise.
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

  Both `vs1` and `vs2` (if `vs2-or-val` is a sequence) must have the same length. Throws `ex-info` otherwise.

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

  If both inputs are sequences, they must have the same length (throws `ex-info` otherwise). If `vs2-or-val`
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
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val weights)]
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

  If both inputs are sequences, they must have the same length (throws `ex-info` otherwise). If `vs2-or-val`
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

  If both inputs are sequences, they must have the same length (throws `ex-info` otherwise). If `vs2-or-val`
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

  If both inputs are sequences, they must have the same length (throws `ex-info` otherwise). If `vs2-or-val`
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

  If both inputs are sequences, they must have the same length (throws `ex-info` otherwise). If `vs2-or-val`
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

  If both inputs are sequences, they must have the same length (throws `ex-info` otherwise). If `vs2-or-val`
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

  If both inputs are sequences, they must have the same length (throws `ex-info` otherwise). If `vs2-or-val`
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

  If `vs2-or-val` is a sequence, both `vs1` and `vs2` must have the same length. Throws `ex-info` otherwise.

  Returns the calculated Peak Signal-to-Noise Ratio as a double. Returns `##Inf`
  if the MSE is zero (perfect match).

  See also [[mse]], [[rmse]]."
  (^double [[vs1 vs2-or-val]] (psnr vs1 vs2-or-val))
  (^double [vs1 vs2-or-val]
   (let [[v1 v2] (maybe-number->seq vs1 vs2-or-val)]
     (psnr v1 v2 (m/max (maximum v1) (maximum v2)))))
  (^double [vs1 vs2-or-val ^double max-value]
   (m/- (m/* 20.0 (m/log10 max-value))
        (m/* 10.0 (m/log10 (mse vs1 vs2-or-val))))))
