(ns ^:no-doc fastmath.stats.autocorrelation
  "Autocorrelation of time series and residuals."
  (:require [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.random :as r]
            [fastmath.vector :as v]
            [fastmath.stats.descriptive :refer [demean sum]]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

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
    Defaults to `0.05` (for a 95% CI), also for `nil`. Throws `ex-info` unless it is between 0 and 1.

  Returns a map containing:

  * `:ci` (double): The value of the approximate standard confidence interval bound
    for lags > 0. If the absolute value of a PACF
    coefficient at lag `k > 0` exceeds this value, it is considered statistically significant.
  * `:pacf` (seq of doubles): The sequence of partial autocorrelation coefficients
    at lags from 0 up to `lags` (calculated using [[pacf]]).

  See also [[pacf]], [[acf]], [[acf-ci]]."
  ([data] (pacf-ci data (m/long-dec (count data))))
  ([data lags] (pacf-ci data lags nil))
  ([data ^long lags alpha]
   (let [ci (p-acf-ci-value data (opts/significance-level alpha))
         pacf-data (pacf data lags)]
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
    Defaults to `0.05` (for a 95% CI), also for `nil`. Throws `ex-info` unless it is between 0 and 1.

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
  ([data lags] (acf-ci data lags nil))
  ([data lags alpha]
   (let [ci (p-acf-ci-value data (opts/significance-level alpha))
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
