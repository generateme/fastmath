(ns ^:no-doc fastmath.stats.descriptive
  "Descriptive statistics of one sample: location, spread, shape, extents, outliers, trimming, scaling and histograms."
  (:require [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.random :as r]
            [fastmath.vector :as v]
            [fastmath.grid :as grid]
            [fastmath.kernel.density :as kd]
            [fastmath.solver :as solver]
            [fastmath.stats.bins :as bins]
            [fastmath.stats.logmean :as logmean])
  (:import [org.apache.commons.math3.stat StatUtils]
           [org.apache.commons.math3.stat.descriptive.rank Percentile Percentile$EstimationType]
           [org.apache.commons.math3.stat.descriptive.moment Kurtosis Skewness]
           [fastmath.java Array]
           [fastmath.vector Vec2 Vec3]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defn minimum
  "Finds the smallest value in a sequence of numbers.

  Accepts either a `double-array` (handled with an optimized, array-specific path) or any other sequence of numbers.

  Parameters:

  - `vs` (sequence of numbers or `double-array`): Input data.

  Returns the minimum value as a double, `##NaN` for empty `vs`.

  See also [[maximum]], [[extent]]."
  ^double [vs]
  (cond
    (empty? vs) ##NaN
    (= (type vs) m/double-array-type) (Array/min ^doubles vs)
    :else (reduce m/min vs)))

(defn maximum
  "Finds the largest value in a sequence of numbers.

  Accepts either a `double-array` (handled with an optimized, array-specific path) or any other sequence of numbers.

  Parameters:

  - `vs` (sequence of numbers or `double-array`): Input data.

  Returns the maximum value as a double, `##NaN` for empty `vs`.

  See also [[minimum]], [[extent]]."
  ^double [vs]
  (cond
    (empty? vs) ##NaN
    (= (type vs) m/double-array-type) (Array/max ^doubles vs)
    :else (reduce m/max vs)))

(def ^{:doc "Map of available estimation strategies usable by [[percentile]] and [[quantile]].

  Each strategy defines how a percentile position is computed from a sorted sample and how the value at a (possibly fractional) position is estimated, following Hyndman and Fan's classification of sample quantile methods. Pass the corresponding keyword as the `estimation-strategy` argument.

  Available strategies:

  - `:legacy` - Apache Commons Math's original method, close to `:r6` but with min/max returned for out-of-range positions. Default when no strategy is specified.
  - `:r1` - Inverse of the empirical CDF, no interpolation (a step function).
  - `:r2` - Like `:r1`, but averages the two candidate values at discontinuities.
  - `:r3` - Nearest, rounding to even (SAS default).
  - `:r4` - Linear interpolation of the empirical CDF.
  - `:r5` - Hazen's method, linear interpolation through the midpoints of the order statistics.
  - `:r6` - Weibull's method, linear interpolation of the expectations of the order statistics (used by SPSS and Minitab).
  - `:r7` - Linear interpolation of the modes of the order statistics (default in R and NumPy).
  - `:r8` - Linear interpolation giving an estimate that is approximately median-unbiased regardless of the underlying distribution.
  - `:r9` - Linear interpolation giving an estimate that is approximately unbiased for a normal distribution.

  See also [[percentile]], [[quantile]]."}
  estimation-strategies-list {:legacy Percentile$EstimationType/LEGACY
                              :r1 Percentile$EstimationType/R_1
                              :r2 Percentile$EstimationType/R_2
                              :r3 Percentile$EstimationType/R_3
                              :r4 Percentile$EstimationType/R_4
                              :r5 Percentile$EstimationType/R_5
                              :r6 Percentile$EstimationType/R_6
                              :r7 Percentile$EstimationType/R_7
                              :r8 Percentile$EstimationType/R_8
                              :r9 Percentile$EstimationType/R_9})

(defn- kahan-step
  ^Vec2 [^Vec2 b ^double v]
  (let [av (m/- v (.y b))
        nsum (m/+ av (.x b))]
    (Vec2. nsum (m/- nsum (.x b) av))))

(defn- neumayer-step
  ^Vec2 [^Vec2 b ^double v]
  (let [t (m/+ (.x b) v)]
    (Vec2. t (m/+ (.y b) (if (m/>= (m/abs (.x b)) (m/abs v))
                           (m/+ (m/- (.x b) t) v)
                           (m/+ (m/- v t) (.x b)))))))

(defn- klein-step
  ^Vec3 [^Vec3 b ^double v]
  (let [t (m/+ (.x b) v)
        c (if (m/>= (m/abs (.x b)) (m/abs v))
            (m/+ (m/- (.x b) t) v)
            (m/+ (m/- v t) (.x b)))
        nt (m/+ (.y b) c)
        cc (if (m/>= (m/abs (.y b)) (m/abs c))
             (m/+ (m/- (.y b) nt) c)
             (m/+ (m/- c nt) (.y b)))]
    (Vec3. t nt (m/+ (.z b) cc))))

(defn sum
  "Calculates the sum of all values in `vs`.

  By default, plain summation is used (an optimized array-specific path for `double-array`, or a simple reduction otherwise), which is fast but can accumulate floating-point rounding error for long sequences or values of widely differing magnitude. An optional compensated summation algorithm can be selected instead to improve numerical accuracy at the cost of extra computation.

  Parameters:

  - `vs` (sequence of numbers or `double-array`): Values to sum.
  - `compensation-method` (keyword, optional): Compensated summation algorithm. One of `:kahan`, `:neumayer` (Neumaier's improved Kahan algorithm) or `:klein` (second-order compensated summation).

  Returns the sum as a double. Throws for an unknown `compensation-method`."
  (^double [vs]
   (if (= (type vs) m/double-array-type)
     (Array/sum ^doubles vs)
     (reduce m/+ vs)))
  (^double [vs compensation-method]
   (case compensation-method
     :kahan (let [^Vec2 r (reduce kahan-step (Vec2. 0.0 0.0) vs)] (.x r))
     :neumayer (v/sum (reduce neumayer-step (Vec2. 0.0 0.0) vs))
     :klein (v/sum (reduce klein-step (Vec3. 0.0 0.0 0.0) vs)))))

;; https://www.amherst.edu/media/view/129116/original/Sample+Quantiles.pdf

(defn percentile
  "Calculates the p-th percentile of a sequence `vs`.

  The percentile `p` is a value between 0 and 100, inclusive.

  An optional `estimation-strategy` keyword can be provided to specify the
  method used for estimating the percentile, particularly how interpolation is
  handled when the desired percentile falls between data points in the sorted
  sequence.

  Available `estimation-strategy` values:

  - `:legacy` (Default): The original method used in Apache Commons Math.
  - `:r1` through `:r9`: Correspond to the nine quantile estimation algorithms recommended by Hyndman and Fan (1996). Each strategy differs slightly in how it calculates the index (e.g., using `np` or `(n+1)p`) and how it interpolates between points.

  For detailed mathematical descriptions of each estimation strategy, refer to
  the [Apache Commons Math Percentile documentation](http://commons.apache.org/proper/commons-math/javadocs/api-3.6.1/org/apache/commons/math3/stat/descriptive/rank/Percentile.EstimationType.html).

  See also [[quantile]] (which uses a 0.0-1.0 range) and [[percentiles]]."
  (^double [vs ^double p]
   (if (m/zero? p)
     (minimum vs)
     (StatUtils/percentile (m/seq->double-array vs) p)))
  (^double [vs ^double p estimation-strategy]
   (if (m/zero? p)
     (minimum vs)
     (let [^Percentile perc (.withEstimationType (Percentile.) (get estimation-strategies-list estimation-strategy Percentile$EstimationType/LEGACY))]
       (.evaluate perc (m/seq->double-array vs) p)))))

(defn percentiles
  "Calculates the sequence of p-th percentiles of a sequence `vs`.

  Percentiles `ps` is sequence of values between 0 and 100, inclusive.

  An optional `estimation-strategy` keyword can be provided to specify the
  method used for estimating the percentile, particularly how interpolation is
  handled when the desired percentile falls between data points in the sorted
  sequence.

  Available `estimation-strategy` values:

  - `:legacy` (Default): The original method used in Apache Commons Math.
  - `:r1` through `:r9`: Correspond to the nine quantile estimation algorithms recommended by Hyndman and Fan (1996). Each strategy differs slightly in how it calculates the index (e.g., using `np` or `(n+1)p`) and how it interpolates between points.

  For detailed mathematical descriptions of each estimation strategy, refer to
  the [Apache Commons Math Percentile documentation](http://commons.apache.org/proper/commons-math/javadocs/api-3.6.1/org/apache/commons/math3/stat/descriptive/rank/Percentile.EstimationType.html).

  See also [[quantiles]] (which uses a 0.0-1.0 range) and [[percentile]]."
  ([vs] (percentiles vs [25 50 75 100]))
  ([vs ps] (percentiles vs ps nil))
  ([vs ps estimation-strategy]
   (let [^Percentile perc (.withEstimationType (Percentile.) (or (estimation-strategies-list estimation-strategy) Percentile$EstimationType/LEGACY))
         d (m/seq->double-array vs)]
     (.setData perc d)
     (mapv (fn [^double p] (if (m/zero? p) (minimum d) (.evaluate perc p))) ps))))

(defn quantile
  "Calculates the q-th quantile of a sequence `vs`.

  The quantile `q` is a value between 0.0 and 1.0, inclusive.

  An optional `estimation-strategy` keyword can be provided to specify the
  method used for estimating the quantile, particularly how interpolation is
  handled when the desired quantile falls between data points in the sorted
  sequence.

  Available `estimation-strategy` values:

  - `:legacy` (Default): The original method used in Apache Commons Math.
  - `:r1` through `:r9`: Correspond to the nine quantile estimation algorithms recommended by Hyndman and Fan (1996). Each strategy differs slightly in how it calculates the index (e.g., using `np` or `(n+1)p`) and how it interpolates between points.

  For detailed mathematical descriptions of each estimation strategy, refer to
  the [Apache Commons Math Percentile documentation](http://commons.apache.org/proper/commons-math/javadocs/api-3.6.1/org/apache/commons/math3/stat/descriptive/rank/Percentile.EstimationType.html).

  See also [[percentile]] (which uses a 0-100 range) and [[quantiles]]."
  (^double [vs ^double q]
   (percentile vs (m/constrain (m/* q 100.0) 0.0 100.0)))
  (^double [vs ^double q estimation-strategy]
   (percentile vs (m/constrain (m/* q 100.0) 0.0 100.0) estimation-strategy)))

(defn quantiles
  "Calculates the sequence of q-th quantiles of a sequence `vs`.

  Quantiles `q` is a sequence of values between 0.0 and 1.0, inclusive.

  An optional `estimation-strategy` keyword can be provided to specify the
  method used for estimating the quantile, particularly how interpolation is
  handled when the desired quantile falls between data points in the sorted
  sequence.

  Available `estimation-strategy` values:

  - `:legacy` (Default): The original method used in Apache Commons Math.
  - `:r1` through `:r9`: Correspond to the nine quantile estimation algorithms recommended by Hyndman and Fan (1996). Each strategy differs slightly in how it calculates the index (e.g., using `np` or `(n+1)p`) and how it interpolates between points.

  For detailed mathematical descriptions of each estimation strategy, refer to
  the [Apache Commons Math Percentile documentation](http://commons.apache.org/proper/commons-math/javadocs/api-3.6.1/org/apache/commons/math3/stat/descriptive/rank/Percentile.EstimationType.html).

  See also [[percentiles]] (which uses a 0-100 range) and [[quantile]]."
  ([vs] (quantiles vs [0.25 0.5 0.75 1.0]))
  ([vs qs]
   (percentiles vs (map (fn [^double v] (m/constrain (m/* v 100.0) 0.0 100.0)) qs)))
  ([vs qs estimation-strategy]
   (percentiles vs (map (fn [^double v] (m/constrain (m/* v 100.0) 0.0 100.0)) qs) estimation-strategy)))

(defn- cumulative-shares
  "Shares of the total weight reached at each of `weights`; compensated sums keep a share like 1/2 exact."
  ^doubles [weights]
  (let [sums (map v/sum (rest (reductions neumayer-step (Vec2. 0.0 0.0) weights)))
        total (double (or (last sums) 0.0))]
    (m/seq->double-array (map (fn [^double s] (m// s total)) sums))))

(defn- first-reaching
  "Index of the first of the increasing `shares` not below `q`, the last index when all are below."
  ^long [^doubles shares ^double q]
  (let [last-id (m/dec (alength shares))]
    (loop [lo 0 hi last-id]
      (if (m/< lo hi)
        (let [mid (m/>> (m/long-add lo hi) 1)]
          (if (m/< (Array/aget shares mid) q) (recur (m/inc mid) hi) (recur lo mid)))
        lo))))

;; R: spatstat.univar::weighted.quantile, :step is type 1, :average type 2, :linear type 4
(defn- weighted-quantile-function
  "The function of the level `q` for the values `vs` with the weights `ws`; `##NaN` for a `NaN` level or without a positive
  weight."
  [vs ws method]
  (let [sorted (->> (map vector vs ws)
                    (filter (fn [[_ ^double w]] (m/pos? w)))
                    (sort-by first))
        xs (m/seq->double-array (map first sorted))
        shares (cumulative-shares (map second sorted))
        last-id (m/dec (alength xs))
        step (fn ^double [^long id ^double _] (Array/aget xs id))
        average (fn ^double [^long id ^double q]
                  (if (and (m/< id last-id) (m/== q (Array/aget shares id)))
                    (m/* 0.5 (m/+ (Array/aget xs id) (Array/aget xs (m/inc id))))
                    (Array/aget xs id)))
        linear (fn ^double [^long id ^double q]
                 (if (m/zero? id)
                   (Array/aget xs 0)
                   (let [share (Array/aget shares (m/dec id))]
                     (m/lerp (Array/aget xs (m/dec id)) (Array/aget xs id)
                             (m// (m/- (m/min q 1.0) share) (m/- (Array/aget shares id) share))))))
        value-at (case method :linear linear :average average :step step)]
    (if (m/neg? last-id)
      (constantly ##NaN)
      (fn [^double q] (if (m/nan? q) ##NaN (value-at (first-reaching shares q) q))))))

(defn wquantile
  "Calculates the q-th weighted quantile of a sequence `vs` with corresponding weights `ws`.

  The quantile `q` is a value between 0.0 and 1.0, inclusive.

  The calculation involves constructing a weighted empirical cumulative distribution
  function (ECDF) and interpolating to find the value at quantile `q`.

  Parameters:

  - `vs`: Sequence of data values.
  - `ws`: Sequence of corresponding non-negative weights. Must have the same count as `vs`.
  - `q`: The quantile level (0.0 < q <= 1.0).
  - `method` (optional keyword): Specifies the interpolation method used when `q` falls
    between points in the weighted ECDF. Defaults to `:linear`.
      - `:linear`: Performs linear interpolation between the data values corresponding
        to the cumulative weights surrounding `q`.
      - `:step`: The value whose cumulative weight is the first to reach `q`.
      - `:average`: As `:step`, but the mean of this value and the next one when the cumulative weight equals `q`
        exactly. With equal weights, or counts as weights, the 0.5 quantile is the [[median]].

  See also: [[wmedian]], [[wquantiles]], [[quantile]]."
  (^double [vs ws ^double q] (wquantile vs ws q :linear))
  (^double [vs ws ^double q method]
   ((weighted-quantile-function vs ws method) q)))

(defn wquantiles
  "Calculates the sequence of q-th weighted quantiles of a sequence `vs` with corresponding weights `ws`.

  Quantiles `qs` is a sequence of values between 0.0 and 1.0, inclusive.

  The calculation involves constructing a weighted empirical cumulative distribution
  function (ECDF) and interpolating to find the value at quantiles `qs`.

  Parameters:

  - `vs`: Sequence of data values.
  - `ws`: Sequence of corresponding non-negative weights. Must have the same count as `vs`.
  - `qs`: Sequence of quantiles level (0.0 < q <= 1.0).
  - `method` (optional keyword): Specifies the interpolation method used when `qs` falls
    between points in the weighted ECDF. Defaults to `:linear`.
      - `:linear`: Performs linear interpolation between the data values corresponding
        to the cumulative weights surrounding `q`.
      - `:step`: The value whose cumulative weight is the first to reach `q`.
      - `:average`: As `:step`, but the mean of this value and the next one when the cumulative weight equals `q`
        exactly. With equal weights, or counts as weights, the 0.5 quantile is the [[median]].

  See also: [[wquantile]], [[quantiles]]."
  ([vs ws] (wquantiles vs ws [0.25 0.5 0.75 1.0]))
  ([vs ws qs] (wquantiles vs ws qs :linear))
  ([vs ws qs method]
   (mapv (weighted-quantile-function vs ws method) qs)))

(defn wmedian
  "Calculates median of a sequence `vs` with corresponding weights `ws`.

  Parameters:

  - `vs`: Sequence of data values.
  - `ws`: Sequence of corresponding non-negative weights. Must have the same count as `vs`.
  - `method` (optional keyword): Specifies the interpolation method used when `qs` falls
    between points in the weighted ECDF. Defaults to `:linear`.
      - `:linear`: Performs linear interpolation between the data values corresponding
        to the cumulative weights surrounding `q=0.5`.
      - `:step`: The value whose cumulative weight is the first to reach 0.5.
      - `:average`: As `:step`, but the mean of this value and the next one when the cumulative weight equals 0.5
        exactly. With equal weights, or counts as weights, it is the [[median]].

  See also: [[wquantile]], [[quantile]]."
  (^double [vs ws] (wquantile vs ws 0.5))
  (^double [vs ws method] (wquantile vs ws 0.5 method)))

(defn median
  "Calculates median of a sequence `vs`.

  An optional `estimation-strategy` keyword can be provided to specify the
  method used for estimating the quantile, particularly how interpolation is
  handled when the desired quantile falls between data points in the sorted
  sequence.

  Available `estimation-strategy` values:

  - `:legacy` (Default): The original method used in Apache Commons Math.
  - `:r1` through `:r9`: Correspond to the nine quantile estimation algorithms
      recommended by Hyndman and Fan (1996). Each strategy differs slightly in how it calculates the index (e.g., using `np` or `(n+1)p`) and how it interpolates between points.

  For detailed mathematical descriptions of each estimation strategy, refer to
  the [Apache Commons Math Percentile documentation](http://commons.apache.org/proper/commons-math/javadocs/api-3.6.1/org/apache/commons/math3/stat/descriptive/rank/Percentile.EstimationType.html).

  See also [[quantile]], [[median-3]]"
  (^double [vs estimation-strategy]
   (percentile vs 50.0 estimation-strategy))
  (^double [vs]
   (percentile vs 50.0)))

(defn median-3
  "Median of three values. See [[median]]."
  ^double [^double a ^double b ^double c]
  (m/max (m/min a b) (m/min (m/max a b) c)))

(defn mean
  "Calculates the arithmetic mean (average) of a sequence `vs`.

  If `weights` are provided, calculates the weighted arithmetic mean.

  Parameters:

  - `vs`: Sequence of numbers.
  - `weights` (optional): Sequence of non-negative weights corresponding to `vs`.
    Must have the same count as `vs`.

  Returns the calculated mean as a double.

  See also [[geomean]], [[harmean]], [[powmean]], [[median]]."
  (^double [vs] (StatUtils/mean (m/seq->double-array vs)))
  (^double [vs weights] (m// (v/dot vs weights) (sum weights))))

(defn geomean
  "Calculates the geometric mean of a sequence `vs`.

  The geometric mean is suitable for averaging ratios or rates of change and requires
  all values in the sequence to be positive. It is calculated as the n-th root
  of the product of n numbers.

  Parameters:

  - `vs`: Sequence of numbers. Non-positive values will result in `NaN` or `0.0` due
          to the internal use of `log`.
  - `weights` (optional): Sequence of non-negative weights corresponding to `vs`.
    Must have the same count as `vs`.

  Returns the calculated geometric mean as a double.

  See also [[mean]], [[harmean]], [[powmean]]."
  (^double [vs] (m/exp (mean (map m/log vs))))
  (^double [vs weights] (m/exp (mean (map m/log vs) weights))))

(defn harmean
  "Calculates the harmonic mean of a sequence `vs`.

  The harmonic mean is the reciprocal of the arithmetic mean of the reciprocals
  of the observations.

  Parameters:

  - `vs`: Sequence of numbers. Values must be non-zero.
  - `weights` (optional): Sequence of non-negative weights corresponding to `vs`.
    Must have the same count as `vs`.

  Returns the calculated harmonic mean as a double.

  See also [[mean]], [[geomean]], [[powmean]]."
  (^double [vs] (m// (mean (map m// vs))))
  (^double [vs weights] (m// (mean (map m// vs) weights))))

(defn powmean
  "Calculates the generalized power mean (also known as the Hölder mean) of a sequence `vs`.

  The power mean is a generalization of the Pythagorean means (arithmetic, geometric, harmonic)
  and other means like the quadratic mean (RMS). It is defined for a non-zero real number `power`.

  Parameters:

  - `vs`: Sequence of numbers. Constraints depend on the `power`:
    - For `power > 0`, values should be non-negative.
    - For `power = 0`, values must be positive (reduces to geometric mean).
    - For `power < 0`, values must be positive and non-zero.
  - `weights` (optional): Sequence of non-negative weights corresponding to `vs`.
    Must have the same count as `vs`.
  - `power` (double): The exponent defining the mean.

  Special Cases:

  - `power = 0`: Returns the [[geomean]].
  - `power = 1`: Returns the arithmetic [[mean]].
  - `power = -1`: Equivalent to the [[harmean]]. (Handled by the general formula)
  - `power = 2`: Returns the Root Mean Square (RMS) or quadratic mean.
  - `power = inf`: Returns maximum.
  - `power = -inf`: Returms minimum.
  - The implementation includes optimized paths for `power` values 1/3, 0.5, 2, and 3.

  Returns the calculated power mean as a double.

  See also [[mean]], [[geomean]], [[harmean]]."
  (^double [vs ^double power]
   (cond
     (m/zero? power) (geomean vs)
     (m/one? power) (mean vs)
     (m/== power m/THIRD) (m/cb (mean (map m/cbrt vs)))
     (m/== power 0.5) (m/sq (mean (map m/sqrt vs)))
     (m/== power 2.0) (m/sqrt (mean (map m/sq vs)))
     (m/== power 3.0) (m/cbrt (mean (map m/cb vs)))
     (m/pos-inf? power) (maximum vs)
     (m/neg-inf? power) (minimum vs)
     :else (m/pow (mean (map (fn [^double v] (m/pow v power)) vs)) (m// power))))
  (^double [vs weights ^double power]
   (cond
     (m/zero? power) (geomean vs weights)
     (m/one? power) (mean vs weights)
     (m/== power m/THIRD) (m/cb (mean (map m/cbrt vs) weights))
     (m/== power 0.5) (m/sq (mean (map m/sqrt vs) weights))
     (m/== power 2.0) (m/sqrt (mean (map m/sq vs) weights))
     (m/== power 3.0) (m/cbrt (mean (map m/cb vs) weights))
     (m/pos-inf? power) (maximum vs)
     (m/neg-inf? power) (minimum vs)
     :else (m/pow (mean (map (fn [^double v] (m/pow v power)) vs) weights) (m// power)))))

;; https://www.survo.fi/papers/logmean.pdf

(defn logmean
  "Calculates the generalized logarithmic mean of a sequence of positive numbers.

  The logarithmic mean generalizes the two-argument logarithmic mean `L(x,y) = (x-y)/(ln(x)-ln(y))`
  to `n` arguments. For `n=1` the single value is returned as-is; for `n=2` the classical
  two-argument formula is used; for `n>=3` one of two methods is applied.

  Parameters:

  - `xs` - a sequence of positive numbers (length `n >= 1`)
  - `params` - optional map of configuration keys:
    - `:method` - algorithm to use, one of `:integral` (default) or `:mean-value`
      (aliases `:divided`, `:divided-differences`); `:integral` uses the integral
      representation of the generalized log-mean; `:mean-value` uses divided differences
    - `:tol` - convergence tolerance for the `:integral` series expansion (default `1.0e-15`)
    - `:max-iters` - maximum number of series iterations for the `:integral` method (default `1000`)

  Returns the generalized logarithmic mean as a `double`. Returns `##NaN` for an empty sequence.
  All values in `xs` must be strictly positive.

  Note 1: `:mean-value` for more than three values loses accuracy when their number grows or when the differences are small. The relative error is about `1.0e-8` for 10 values and exceeds `1.0e-3` from 15 values when the values lie within a factor of 2. It is about `1.0e-4` for 25 values spread over a factor of 10. Use `:integral` for longer sequences.
  Note 2: `:mean-value` and `:integral` are two different interpretations (definitions) and produce different results.

  See also [[mean]], [[geomean]], [[harmean]].

  Generalized integral method is made with Opus 4.8"
  (^double [xs] (logmean xs nil))
  (^double [xs params]
   (let [{:keys [^double tol ^long max-iters method]
          :or {tol 1.0e-15 max-iters 1000 method :integral}} (opts/drop-nil-options params)
         xs (vec xs)
         n (count xs)]
     (case n
       0 ##NaN
       1 (xs 0)
       2 (logmean/logmean2 xs)
       (case method
         (:mean-value :divided :divided-differences) (if (m/== n 3)
                                                       (logmean/logmean3-mean-value xs)
                                                       (logmean/logmean-mean-value xs n))
         :integral (if (m/== n 3)
                     (logmean/logmean3-integral xs)
                     (logmean/logmean-integral xs n max-iters tol)))))))

(defn wmean
  "Weighted mean"
  {:deprecated "Use `mean`"}
  (^double [vs] (mean vs))
  (^double [vs weights]
   (m// (v/dot vs weights) (sum weights))))

(defn population-variance
  "Calculates the population (biased) variance of `vs`.

  The mean of the squared deviations from the mean is divided by the number of observations `n`, unlike the sample variance [[variance]], which divides by `n-1` (Bessel's correction). Use this version when `vs` represents the entire population rather than a sample drawn from it.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `mu` (double, optional): Precomputed mean of `vs`. When omitted, the mean is computed from `vs`. It is not another centre: the result is always the spread around the mean, also for a different `mu`. Use [[moment]] with `:center` for another centre.

  Returns the population variance as a double.

  See also [[variance]], [[population-stddev]], [[population-wvariance]]."
  (^double [vs]
   (StatUtils/populationVariance (m/seq->double-array vs)))
  (^double [vs ^double mu]
   (StatUtils/populationVariance (m/seq->double-array vs) mu)))

(defn population-wvariance
  "Calculates the weighted population (biased) variance of `vs`.

  Each value is weighted by the corresponding entry in `freqs`, and the weighted mean of the squared deviations from the weighted mean is divided by the sum of the weights. This is the weighted analogue of [[population-variance]]; for the unbiased version, dividing by `(sum freqs) - 1` instead, see [[wvariance]].

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `freqs` (sequence of numbers): Weights (e.g. frequencies) corresponding to each value in `vs`, same length as `vs`.

  Returns the weighted population variance as a double.

  See also [[wvariance]], [[population-variance]], [[population-wstddev]]."
  ^double [vs freqs]
  (let [sw (sum freqs)
        mu (m// (v/dot vs freqs) sw)
        v (sum (map (fn [^double x ^double w]
                      (m/* w (m/sq (m/- x mu)))) vs freqs))]
    (m// v sw)))

(defn variance
  "Calculates the sample (unbiased) variance of `vs`.

  The sum of squared deviations from the mean is divided by `n-1` (Bessel's correction), where `n` is the number of observations. Use this version when `vs` is a sample drawn from a larger population; for the biased version dividing by `n`, see [[population-variance]].

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `mu` (double, optional): Precomputed mean of `vs`. When omitted, the mean is computed from `vs`. It is not another centre: the result is always the spread around the mean, also for a different `mu`. Use [[moment]] with `:center` for another centre.

  Returns the sample variance as a double.

  See also [[population-variance]], [[stddev]], [[wvariance]]."
  (^double [vs]
   (StatUtils/variance (m/seq->double-array vs)))
  (^double [vs ^double mu]
   (StatUtils/variance (m/seq->double-array vs) mu)))

(defn wvariance
  "Calculates the weighted sample (unbiased) variance of `vs`.

  Each value is weighted by the corresponding entry in `freqs`, and the weighted sum of squared deviations from the weighted mean is divided by `(sum freqs) - 1`. This is the weighted analogue of [[variance]]; for the biased version dividing by `(sum freqs)`, see [[population-wvariance]].

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `freqs` (sequence of numbers): Weights (e.g. frequencies) corresponding to each value in `vs`, same length as `vs`.

  Returns the weighted sample variance as a double.

  See also [[population-wvariance]], [[variance]], [[wstddev]]."
  ^double [vs freqs]
  (let [sw (sum freqs)
        mu (m// (v/dot vs freqs) sw)
        v (sum (map (fn [^double x ^double w]
                      (m/* w (m/sq (m/- x mu)))) vs freqs))]
    (m// v (m/dec sw))))

(defn population-stddev
  "Calculates the population (biased) standard deviation of `vs`.

  Computed as the square root of [[population-variance]], i.e. it divides the sum of squared deviations by `n` rather than `n-1`. Use this version when `vs` represents the entire population rather than a sample drawn from it.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `mu` (double, optional): Precomputed mean of `vs`. When omitted, the mean is computed from `vs`. It is not another centre: the result is always the spread around the mean, also for a different `mu`. Use [[moment]] with `:center` for another centre.

  Returns the population standard deviation as a double.

  See also [[stddev]], [[population-variance]], [[population-wstddev]]."
  (^double [vs]
   (m/sqrt (population-variance vs)))
  (^double [vs ^double mu]
   (m/sqrt (population-variance vs mu))))

(defn population-wstddev
  "Calculates the weighted population (biased) standard deviation of `vs`.

  Computed as the square root of [[population-wvariance]], i.e. each value is weighted by the corresponding entry in `freqs` and the sum of squared deviations is divided by the sum of the weights.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `weights` (sequence of numbers): Weights (e.g. frequencies) corresponding to each value in `vs`, same length as `vs`.

  Returns the weighted population standard deviation as a double.

  See also [[wstddev]], [[population-wvariance]], [[population-stddev]]."
  ^doubles [vs weights]
  (m/sqrt (population-wvariance vs weights)))

(defn stddev
  "Calculates the sample (unbiased) standard deviation of `vs`.

  Computed as the square root of [[variance]], i.e. it divides the sum of squared deviations by `n-1` (Bessel's correction). Use this version when `vs` is a sample drawn from a larger population.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `mu` (double, optional): Precomputed mean of `vs`. When omitted, the mean is computed from `vs`. It is not another centre: the result is always the spread around the mean, also for a different `mu`. Use [[moment]] with `:center` for another centre.

  Returns the sample standard deviation as a double.

  See also [[population-stddev]], [[variance]], [[wstddev]]."
  (^double [vs]
   (m/sqrt (variance vs)))
  (^double [vs ^double mu]
   (m/sqrt (variance vs mu))))

(defn wstddev
  "Calculates the weighted sample (unbiased) standard deviation of `vs`.

  Computed as the square root of [[wvariance]], i.e. each value is weighted by the corresponding entry in `freqs` and the sum of squared deviations is divided by `(sum freqs) - 1`.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `freqs` (sequence of numbers): Weights (e.g. frequencies) corresponding to each value in `vs`, same length as `vs`.

  Returns the weighted sample standard deviation as a double.

  See also [[population-wstddev]], [[wvariance]], [[stddev]]."
  ^doubles [vs freqs]
  (m/sqrt (wvariance vs freqs)))

(defn variation
  "Calculates the coefficient of variation (CV) for a sequence `vs`.

  The CV is a standardized measure of dispersion of a probability distribution or
  frequency distribution. It is defined as the ratio of the standard deviation
  to the mean:

  `CV = stddev(vs) / mean(vs)`

  This measure is unitless and allows for comparison of variability between
  datasets with different means or different units.

  Parameters:

  - `vs`: Sequence of numbers.

  Returns the calculated coefficient of variation as a double.

  Note: The CV is undefined if the mean is zero, and may be misleading if the
  mean is close to zero or if the data can take both positive and negative values.
  All values in `vs` should ideally be positive.

  See also [[stddev]], [[mean]]."
  ^double [vs]
  (let [vs (m/seq->double-array vs)]
    (m// (stddev vs)
         (mean vs))))

(defn median-absolute-deviation
  "Calculates the Median Absolute Deviation (MAD) of a sequence `vs`.

  MAD is a robust measure of the variability of a univariate sample of quantitative
  data. It is defined as the median of the absolute deviations from the data's median
  (or a specified center).

  `MAD = median(|X_i - median(X)|)`

  Parameters:

  - `vs`: Sequence of numbers.
  - `center-or-estimation-strategy` (optional): The central point from which to calculate deviations or estimation strategy.
    If `nil` or not provided, the [[median]] of `vs` is used as the center. If keyword, it's treated as estimation strategy for median.
  - `estimation-strategy` (optional, keyword): The estimation strategy to use for
    calculating the median(s). This applies to the calculation of the central
    value (if `center` is not provided) and to the final median of the absolute
    deviations. See [[median]] or [[quantile]] for available strategies (e.g.,
    `:legacy`, `:r1` through `:r9`).

  Returns the calculated MAD as a double.

  MAD is less sensitive to outliers than the standard deviation.

  See also [[mean-absolute-deviation]], [[stddev]], [[median]], [[quantile]]."
  (^double [vs] (median-absolute-deviation vs nil))
  (^double [vs center-or-estimation-strategy]
   (let [[es center] (if (keyword? center-or-estimation-strategy)
                       [center-or-estimation-strategy nil]
                       [nil center-or-estimation-strategy])
         m (double (or center (median vs es)))]
     (median (map (fn [^double x] (m/abs (m/- x m))) vs) es)))
  (^double [vs center estimation-strategy]
   (let [m (double (or center (median vs estimation-strategy)))]
     (median (map (fn [^double x] (m/abs (m/- x m))) vs) estimation-strategy))))

(def ^{:doc "Alias for [[median-absolute-deviation]]"}
  mad median-absolute-deviation)

(defn mean-absolute-deviation
  "Calculates the Mean Absolute Deviation of a sequence `vs`.

  MeanAD is a measure of the variability of a univariate sample of quantitative data.
  It is defined as the mean of the absolute deviations from a central point,
  typically the data's mean.

  `MeanAD = mean(|X_i - center|)`

  Parameters:

  - `vs`: Sequence of numbers.
  - `center` (optional, double): The central point from which to calculate deviations.
    If `nil` or not provided, the arithmetic [[mean]] of `vs` is used as the center.

  Returns the calculated Mean Absolute Deviation as a double.

  Unlike [[median-absolute-deviation]], which uses the median of absolute deviations
  from the median, the Mean Absolute Deviation uses the mean of absolute deviations
  from the mean (or specified center). This makes it more sensitive to outliers
  than [[median-absolute-deviation]] but less sensitive than the standard deviation.

  See also [[median-absolute-deviation]], [[stddev]], [[mean]]."
  (^double [vs] (mean-absolute-deviation vs nil))
  (^double [vs center]
   (let [m (double (or center (mean vs)))]
     (mean (map (fn [^double x] (m/abs (m/- x m))) vs)))))

(defn sem
  "Calculates the Standard Error of the Mean (SEM) for a sequence `vs`.

  The SEM estimates the standard deviation of the sample mean, providing an
  indication of how accurately the sample mean represents the population mean.
  It is calculated as:

  `SEM = stddev(vs) / sqrt(count(vs))`

  where `stddev(vs)` is the sample standard deviation and `count(vs)` is the
  sample size.

  Parameters:

  - `vs`: Sequence of numbers.

  Returns the calculated SEM as a double.

  A smaller SEM indicates that the sample mean is likely to be a more precise
  estimate of the population mean.

  See also [[stddev]], [[mean]]."
  ^double [vs]
  (m// (stddev vs)
       (m/sqrt (count vs))))

(defn stddev-extent
  "Calculates the mean of `vs` together with its `-/+` standard deviation extent.

  Parameters:

  - `vs` (sequence of numbers): Input data.

  Returns a 3-element vector `[(m/- mean stddev), (m/+ mean stddev), mean]`.

  See also [[mean]], [[stddev]], [[mad-extent]], [[sem-extent]]."
  [vs]
  (let [vs (m/seq->double-array vs)
        m (mean vs)
        s (stddev vs)]
    [(m/- m s) (m/+ m s) m]))

(defn mad-extent
  "Calculates the median of `vs` together with its `-/+` median absolute deviation (MAD) extent.

  Parameters:

  - `vs` (sequence of numbers): Input data.

  Returns a 3-element vector `[(m/- median mad), (m/+ median mad), median]`.

  See also [[median]], [[median-absolute-deviation]], [[stddev-extent]], [[sem-extent]]."
  [vs]
  (let [vs (m/seq->double-array vs)
        m (median vs)
        s (median-absolute-deviation vs)]
    [(m/- m s) (m/+ m s) m]))

(defn sem-extent
  "Calculates the mean of `vs` together with its `-/+` standard error of the mean (SEM) extent.

  Parameters:

  - `vs` (sequence of numbers): Input data.

  Returns a 3-element vector `[(m/- mean sem), (m/+ mean sem), mean]`.

  See also [[mean]], [[sem]], [[stddev-extent]], [[mad-extent]]."
  [vs]
  (let [vs (m/seq->double-array vs)
        m (mean vs)
        s (sem vs)]
    [(m/- m s) (m/+ m s) m]))

(defn percentile-extent
  "Calculates a pair of percentiles of `vs` together with its median.

  By default, computes the `p`-th and `(100-p)`-th percentiles, forming a symmetric interval around the median; two independent percentiles `p1` and `p2` can be given instead.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `p` (double): Lower percentile, in range `[0,100]`. The upper percentile is `100-p`. Defaults to `25.0`.
  - `p1`, `p2` (doubles): Two independent percentiles, in range `[0,100]`, used instead of `p`/`100-p`.
  - `estimation-strategy` (keyword): Percentile estimation method, one of the keys of [[estimation-strategies-list]]. Defaults to `:legacy`.

  Returns a 3-element vector `[(percentile vs p1), (percentile vs p2), (median vs)]`.

  See also [[percentile]], [[median]], [[quantile-extent]], [[pi-extent]]."
  ([vs] (percentile-extent vs 25.0))
  ([vs ^double p] (percentile-extent vs p (m/- 100.0 p)))
  ([vs p1 p2] (percentile-extent vs p1 p2 :legacy))
  ([vs ^double p1 ^double p2 estimation-strategy]
   (let [avs (m/seq->double-array vs)]
     [(percentile avs p1 estimation-strategy)
      (percentile avs p2 estimation-strategy)
      (median avs)])))

(defn quantile-extent
  "Calculates a pair of quantiles of `vs` together with its median.

  By default, computes the `q`-th and `(1.0-q)`-th quantiles, forming a symmetric interval around the median; two independent quantiles `q1` and `q2` can be given instead.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `q` (double): Lower quantile, in range `[0,1]`. The upper quantile is `1.0-q`. Defaults to `0.25`.
  - `q1`, `q2` (doubles): Two independent quantiles, in range `[0,1]`, used instead of `q`/`1.0-q`.
  - `estimation-strategy` (keyword): Quantile estimation method, one of the keys of [[estimation-strategies-list]]. Defaults to `:legacy`.

  Returns a 3-element vector `[(quantile vs q1), (quantile vs q2), (median vs)]`.

  See also [[quantile]], [[median]], [[percentile-extent]], [[pi-extent]]."
  ([vs] (quantile-extent vs 0.25))
  ([vs ^double q] (quantile-extent vs q (m/- 1.0 q)))
  ([vs q1 q2] (quantile-extent vs q1 q2 :legacy))
  ([vs ^double q1 ^double q2 estimation-strategy]
   (let [avs (m/seq->double-array vs)]
     [(quantile avs q1 estimation-strategy)
      (quantile avs q2 estimation-strategy)
      (median avs)])))

(defn pi
  "Calculates the Percentile Interval (PI), a symmetric quantile-based credible interval of `vs`.

  Given a target probability mass `size`, the interval spans the quantiles `(1-size)/2` and `1-(1-size)/2`, so that `size` proportion of the data lies within it. Unlike [[hpdi-extent]], this interval is not necessarily the narrowest one covering `size`, but it is symmetric with respect to probability mass on each tail.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `size` (double): Target probability content of the interval, in range `[0,1]`. Defaults to `0.5`.
  - `estimation-strategy` (keyword): Quantile estimation method, one of the keys of [[estimation-strategies-list]]. Defaults to `:legacy`.

  Returns a map of two entries, keyed by the lower and upper bound percentage (rounded to 10 decimal places) mapping to the corresponding quantile values. For `size` `0` both bounds are the median and the map has one entry.

  See also [[pi-extent]] (vector form including the median), [[hpdi-extent]], [[quantile]]."
  ([vs] (pi vs 0.5))
  ([vs ^double size] (pi vs size :legacy))
  ([vs ^double size estimation-strategy]
   (let [a (m/* 0.5 (m/- 1.0 size))
         avs (m/seq->double-array vs)
         q1 (quantile avs a estimation-strategy)
         q2 (quantile avs (m/- 1.0 a) estimation-strategy)]
     (array-map (m/approx (m/* a 100.0) 10) q1
                (m/approx (m/* (m/- 1.0 a) 100.0) 10) q2))))

(defn pi-extent
  "Calculates the Percentile Interval (PI) of `vs` together with its median.

  Given a target probability mass `size`, the interval spans the quantiles `(1-size)/2` and `1-(1-size)/2`. This is the vector-returning counterpart of [[pi]], following the same convention as [[percentile-extent]] and [[quantile-extent]].

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `size` (double): Target probability content of the interval, in range `[0,1]`. Defaults to `0.5`.
  - `estimation-strategy` (keyword): Quantile estimation method, one of the keys of [[estimation-strategies-list]]. Defaults to `:legacy`.

  Returns a 3-element vector `[lower-bound upper-bound median]`.

  See also [[pi]], [[hpdi-extent]], [[quantile-extent]]."
  ([vs] (pi-extent vs 0.5))
  ([vs ^double size] (pi-extent vs size :legacy))
  ([vs ^double size estimation-strategy]
   (let [a (m/* 0.5 (m/- 1.0 size))]
     (quantile-extent vs a (m/- 1.0 a) estimation-strategy))))

(defn sorted-doubles
  "Sorted copy of `vs`; `vs` itself, possibly a `double[]`, stays unchanged."
  ^doubles [vs]
  (let [avs (m/seq->double-array vs)
        ^doubles avs (if (identical? avs vs) (aclone avs) avs)]
    (java.util.Arrays/sort avs)
    avs))

(defn hpdi-extent
  "Calculates the Highest Posterior Density Interval (HPDI) of `vs` together with its median.

  Unlike the symmetric [[pi-extent]], which fixes the probability mass on each tail, the HPDI is the narrowest interval that contains the target probability content `size` of the (sorted) samples. It is found by sliding a fixed-size window across the sorted data and picking the position with the smallest width.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `size` (double): Target probability content of the interval, in range `(0,1)`. Defaults to `0.95`.

  Returns a 3-element vector `[lower-bound upper-bound median]`.

  See also [[pi-extent]], [[quantile-extent]]."
  ([vs] (hpdi-extent vs 0.95))
  ([vs ^double size]
   (let [avs (sorted-doubles vs)
         nsamp (alength avs)
         gap (m/constrain (m/round (m/* nsamp size)) 1 (m/dec nsamp))
         max-idx (m/- nsamp gap)]
     (loop [idx (long 0)
            min-idx (long 0)
            mn Double/MAX_VALUE]
       (if (m/< idx max-idx)
         (let [diff (m/- (Array/aget avs (m/+ idx gap))
                         (Array/aget avs idx))]
           (if (m/< diff mn)
             (recur (m/inc idx) idx diff)
             (recur (m/inc idx) min-idx mn)))
         [(Array/aget avs min-idx) (Array/aget avs (m/+ min-idx gap)) (median avs)])))))

(defn iqr
  "Calculates the interquartile range (IQR) of `vs`.

  The IQR is the difference between the third quartile (75th percentile) and the first quartile (25th percentile), and is a robust measure of statistical dispersion that is insensitive to outliers.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `estimation-strategy` (keyword): Percentile estimation method, one of the keys of [[estimation-strategies-list]]. Defaults to `:legacy`.

  Returns the IQR as a double.

  See also [[percentile-extent]], [[inner-fence-extent]], [[outer-fence-extent]]."
  (^double [vs] (iqr vs :legacy))
  (^double [vs estimation-strategy]
   (let [[^double q1 ^double q3] (percentile-extent vs 25.0 75.0 estimation-strategy)]
     (m/- q3 q1))))

(defn adjacent-values
  "Calculates the lower and upper adjacent values (LAV and UAV) of `vs`, together with its median.

  LAV and UAV are the actual data values used as whisker endpoints in a Tukey box-and-whisker plot: rather than the inner-fence thresholds themselves (see [[inner-fence-extent]]), they are the most extreme observed values that still fall within those thresholds. Let `Q1` and `Q3` be the 25th and 75th percentiles and `IQR = Q3 - Q1`:

  - LAV is the smallest value in `vs` that is greater than or equal to the lower inner fence, `Q1 - 1.5*IQR`.
  - UAV is the largest value in `vs` that is less than or equal to the upper inner fence, `Q3 + 1.5*IQR`.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `estimation-strategy` (keyword): Percentile estimation method, one of the keys of [[estimation-strategies-list]]. Defaults to `:legacy`.
  - `q1`, `q3`, `m` (doubles): Precomputed first quartile, third quartile, and median, used instead of computing them from `vs`.

  Returns a 3-element vector `[LAV UAV median]`.

  See also [[inner-fence-extent]], [[outer-fence-extent]], [[iqr]], [[percentile-extent]]."
  ([vs]
   (adjacent-values vs :legacy))
  ([vs estimation-strategy]
   (let [avs (m/seq->double-array vs)
         [q1 m q3] (percentiles avs [25.0 50.0 75.0] estimation-strategy)]
     (adjacent-values avs q1 q3 m)))
  ([vs ^double q1 ^double q3 ^double m]
   (let [avs (sorted-doubles vs)
         iqr (m/* 1.5 (m/- q3 q1))
         lav-thr (m/- q1 iqr)
         uav-thr (m/+ q3 iqr)]
     [(first (filter (fn [^double v] (m/>= v lav-thr)) avs))
      (last (filter (fn [^double v] (m/<= v uav-thr)) avs))
      m])))

(defn inner-fence-extent
  "Calculates the lower and upper inner fence thresholds (LIF and UIF) of `vs`, together with its median.

  The inner fences are the classic Tukey box-and-whisker plot outlier thresholds, computed from `Q1` and `Q3`, the 25th and 75th percentiles, and `IQR = Q3 - Q1`:

  - LIF is the lower inner fence, `Q1 - 1.5*IQR`.
  - UIF is the upper inner fence, `Q3 + 1.5*IQR`.

  Unlike [[adjacent-values]], these are threshold values and not necessarily values present in `vs`. Values below LIF or above UIF are considered (mild) outliers, see [[outliers]] and [[remove-outliers]].

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `estimation-strategy` (keyword): Percentile estimation method, one of the keys of [[estimation-strategies-list]]. Defaults to `:legacy`.

  Returns a 3-element vector `[LIF UIF median]`.

  See also [[outer-fence-extent]], [[adjacent-values]], [[iqr]], [[percentile-extent]]."
  ([vs] (inner-fence-extent vs :legacy))
  ([vs estimation-strategy]
   (let [[^double q1 ^double m ^double q3] (percentiles vs [25.0 50.0 75.0] estimation-strategy)
         iqr+ (m/* 1.5 (m/- q3 q1))]
     [(m/- q1 iqr+) (m/+ q3 iqr+) m])))

(defn outer-fence-extent
  "Calculates the lower and upper outer fence thresholds (LOF and UOF) of `vs`, together with its median.

  The outer fences are wider outlier thresholds than the inner fences (see [[inner-fence-extent]]), computed from `Q1` and `Q3`, the 25th and 75th percentiles, and `IQR = Q3 - Q1`:

  - LOF is the lower outer fence, `Q1 - 3*IQR`.
  - UOF is the upper outer fence, `Q3 + 3*IQR`.

  Values beyond the outer fences are considered extreme (far) outliers, in contrast to the milder outliers flagged by the inner fences.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `estimation-strategy` (keyword): Percentile estimation method, one of the keys of [[estimation-strategies-list]]. Defaults to `:legacy`.

  Returns a 3-element vector `[LOF UOF median]`.

  See also [[inner-fence-extent]], [[adjacent-values]], [[iqr]], [[percentile-extent]]."
  ([vs] (outer-fence-extent vs :legacy))
  ([vs estimation-strategy]
   (let [[^double q1 ^double m ^double q3] (percentiles vs [25.0 50.0 75.0] estimation-strategy)
         iqr+ (m/* 3.0 (m/- q3 q1))]
     [(m/- q1 iqr+) (m/+ q3 iqr+) m])))

(defn span
  "Calculates the span (range width) of `vs`.

  The span is the difference between the maximum and the minimum values of the data, and gives the total width covered by the sample.

  Parameters:

  - `vs` (sequence of numbers): Input data.

  Returns the span as a double. Returns `0.0` when all values in `vs` are equal.

  See also [[extent]], [[maximum]], [[minimum]]."
  ^double [vs]
  (let [avs (m/seq->double-array vs)]
    (m/- (maximum avs) (minimum avs))))

(defn extent
  "Calculates the minimum and maximum values of `vs`, optionally together with the mean.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `mean?` (boolean): Whether to append the mean value to the result. Defaults to `true`.

  Returns a 2-element vector `[min max]` when `mean?` is `false`, or a 3-element vector `[min max mean]` when `mean?` is `true`.

  See also [[span]], [[maximum]], [[minimum]], [[mean]]."
  ([vs] (extent vs true))
  ([vs mean?]
   (let [fv (double (first vs))
         mm (reduce (fn [^Vec2 curr ^double v]
                      (Vec2. (m/min (.x curr) v) (m/max (.y curr) v))) (Vec2. fv fv) (rest vs))]
     (if mean? (conj mm (mean vs)) mm))))

(defn- process-outliers
  ([f vs] (process-outliers f vs :legacy))
  ([f vs estimation-strategy]
   (let [avs (m/seq->double-array vs)
         q1 (percentile avs 25.0 estimation-strategy)
         q3 (percentile avs 75.0 estimation-strategy)]
     (process-outliers f avs q1 q3)))
  ([f vs ^double q1 ^double q3]
   (let [iqr (m/* 1.5 (m/- q3 q1))
         lif-thr (m/- q1 iqr)
         uif-thr (m/+ q3 iqr)]
     (f (fn [^double v]
          (or (m/< v lif-thr)
              (m/> v uif-thr))) vs))))

(defn outliers
  "Finds outliers in `vs`, defined as values falling outside the inner fences.

  Let `Q1` and `Q3` be the 25th and 75th percentiles and `IQR = Q3 - Q1`. A value is considered an outlier when it is below the lower inner fence, `Q1 - 1.5*IQR`, or above the upper inner fence, `Q3 + 1.5*IQR`.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `estimation-strategy` (keyword): Percentile estimation method, one of the keys of [[estimation-strategies-list]]. Defaults to `:legacy`.
  - `q1`, `q3` (doubles): Precomputed first and third quartiles, used instead of computing them from `vs`.

  Returns a lazy sequence of the values from `vs` that lie outside the inner fences, in their original order.

  See also [[remove-outliers]], [[inner-fence-extent]], [[adjacent-values]], [[iqr]]."
  ([vs] (process-outliers filter vs))
  ([vs estimation-strategy] (process-outliers filter vs estimation-strategy))
  ([vs ^double q1 ^double q3] (process-outliers filter vs q1 q3)))

(defn remove-outliers
  "Removes outliers from `vs`, defined as values falling outside the inner fences.

  Let `Q1` and `Q3` be the 25th and 75th percentiles and `IQR = Q3 - Q1`. A value is considered an outlier when it is below the lower inner fence, `Q1 - 1.5*IQR`, or above the upper inner fence, `Q3 + 1.5*IQR`.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `estimation-strategy` (keyword): Percentile estimation method, one of the keys of [[estimation-strategies-list]]. Defaults to `:legacy`.
  - `q1`, `q3` (doubles): Precomputed first and third quartiles, used instead of computing them from `vs`.

  Returns a lazy sequence of the values from `vs` that lie within the inner fences, in their original order.

  See also [[outliers]], [[inner-fence-extent]], [[adjacent-values]], [[iqr]]."
  ([vs] (process-outliers remove vs))
  ([vs estimation-strategy] (process-outliers remove vs estimation-strategy))
  ([vs ^double q1 ^double q3] (process-outliers remove vs q1 q3)))

(defn wmodes
  "Returns the weighted mode(s) of a sequence `vs`.

  The mode is the value that appears most often in a dataset. This function
  generalizes the mode concept by considering weights associated with each value.
  A value's contribution to the mode calculation is proportional to its weight.

  Parameters:

  - `vs`: Sequence of data values. Can contain any data type (numbers, keywords, etc.).
  - `weights` (optional): Sequence of non-negative weights corresponding to `vs`.
    Must have the same count as `vs`. Defaults to a sequence of 1.0s if omitted,
    effectively calculating the unweighted modes.

  Returns a sequence containing all values that have the highest total weight.
  If there are ties (multiple values share the same maximum total weight), all
  tied values are included in the returned sequence. The order of modes in the
  returned sequence is not guaranteed.
  
  See also [[wmode]] (returns only one mode in case of ties) and [[modes]] (for unweighted numeric data)."
  ([vs] (wmodes vs (repeat 1.0)))
  ([vs weights]
   (let [all (->> (map vector vs weights)
                  (reduce (fn [b [v w]]
                            (update b v (fnil m/+ 0.0) w)) {})
                  (sort-by second m/>))
         best-score (-> all first second double)]
     (->> all
          (take-while (fn [p] (m/== best-score (double (second p)))))
          (map first)))))

(defn wmode
  "Returns the primary weighted mode of a sequence `vs`.

  The mode is the value that appears most often in a dataset. This function
  generalizes the mode concept by considering weights associated with each value.
  A value's contribution to the mode calculation is proportional to its weight.

  If multiple values share the same highest total weight (i.e., there are ties
  for the mode), this function returns only the first one encountered during
  processing. The specific mode returned in case of a tie is not guaranteed
  to be stable across different runs or environments. Use [[wmodes]] if you
  need all tied modes.

  Parameters:

  - `vs`: Sequence of data values. Can contain any data type (numbers, keywords, etc.).
  - `weights` (optional): Sequence of non-negative weights corresponding to `vs`.
    Must have the same count as `vs`. Defaults to a sequence of 1.0s if omitted,
    effectively calculating the unweighted mode.

  Returns a single value representing the mode (or one of the modes if ties exist).

  See also [[wmodes]] (returns all modes) and [[mode]] (for unweighted numeric data)."
  ([vs] (wmode vs (repeat 1.0)))
  ([vs weights]
   (first (wmodes vs weights))))

(declare histogram)

(defn modes
  "Find the values that appear most often in a dataset `vs`.

  Returns sequence with all most appearing values. For the default method
  (discrete data), modes are sorted in increasing order.

  For samples potentially drawn from a continuous distribution, simply finding the
  most frequent exact value might not be meaningful. Several estimation methods
  are provided via the `method` argument:

  * `:histogram`: Calculates the mode(s) based on the peak(s) of a histogram constructed
    from `vs`. Uses interpolation within the bin(s) with the highest frequency.
    Accepts options via `opts`, primarily `:bins` to control histogram
    construction (see [[histogram]]).
  * `:pearson`: Estimates the mode using Pearson's second skewness coefficient
    formula: `mode ≈ 3 * median - 2 * mean`. Accepts `:estimation-strategy`
    in `opts` for median calculation (see [[median]]). Returns a single estimated mode.
  * `:kde`: Estimates the mode(s) by finding the original data points in `vs`
    with the highest estimated probability density, based on Kernel Density
    Estimation (KDE). Accepts KDE options in `opts` like `:kernel`, `:bandwidth`,
    etc. (passed to [[fastmath.kernel/kernel-density]]).
  * `:default` (or when `method` is omitted): Finds the exact value(s) that occur
    most frequently in `vs`. Suitable for discrete data.

  The optional `opts` map provides method-specific configuration.

  See also [[mode]] (returns only the first mode) and [[wmodes]] (for weighted data)."
  ([vs method] (modes vs method {}))
  ([vs method opts]
   (let [avs (m/seq->double-array vs)]
     (case method
       :histogram (let [{:keys [bins ^double step]} (histogram avs (or (:bins opts) :rice))
                        ibins (vec (map-indexed #(conj %2 %1) bins))]
                    (->> ibins
                         (map (fn [[^double L ^long fm ^long id]]
                                (let [f1 (long (second (get ibins (m/dec id) [0 0])))
                                      f2 (long (second (get ibins (m/inc id) [0 0])))]
                                  [(m/+ L (m/* step (m// (m/- fm f1)
                                                         (m/- (m/* 2.0 fm) f1 f2)))) (m/- fm)])))
                         (sort-by second)
                         (map first)))
       :pearson (let [mu (mean avs)
                      m (median avs (:estimation-strategy opts))]
                  [(m/- (m/* 3.0 m) (m/* 2.0 mu))])
       :kde (let [kde (kd/kernel-density (or (:kernel opts) :gaussian) avs opts)]
              (->> (map (fn [^double v] [v (m/- (double (kde v)))]) vs)
                   (sort-by second)
                   (map first)))
       (seq (StatUtils/mode avs)))))
  ([vs] (seq (StatUtils/mode (m/seq->double-array vs)))))

(defn mode
  "Find the value that appears most often in a dataset `vs`.

  If multiple values share the same highest frequency (or estimated density/histogram peak),
  this function returns only the *first* one encountered during processing. The specific
  mode returned in case of a tie is not guaranteed to be stable. Use [[modes]] if
  you need all tied modes.

  For samples potentially drawn from a continuous distribution, several estimation
  methods are provided via the `method` argument:

  * `:histogram`: Calculates the mode based on the peak of a histogram constructed from `vs`.
    Uses interpolation within the bin with the highest frequency.
    Accepts options via `opts`, primarily `:bins` to control histogram
    construction (see [[histogram]]).
  * `:pearson`: Estimates the mode using Pearson's second skewness coefficient
    formula: `mode ≈ 3 * median - 2 * mean`. Accepts `:estimation-strategy`
    in `opts` for median calculation (see [[median]]).
  * `:kde`: Estimates the mode by finding the original data point in `vs`
    with the highest estimated probability density, based on Kernel Density
    Estimation (KDE). Accepts KDE options in `opts` like `:kernel`, `:bandwidth`,
    etc. (passed to [[fastmath.kernel/kernel-density]]).
  * `:default` (or when `method` is omitted): Finds the exact value that occurs
    most frequently in `vs`. Suitable for discrete data.

  The optional `opts` map provides method-specific configuration.

  See also [[modes]] (returns all modes) and [[wmode]] (for weighted data)."
  (^double [vs method] (mode vs method {}))
  (^double [vs method opts]
   (first (modes vs method opts)))
  (^double [vs]
   (let [m (StatUtils/mode (m/seq->double-array vs))]
     (Array/aget ^doubles m 0))))

(defn moment
  "Calculates the statistical moment of `vs` of the given `order` (default: `2.0`).

  This is a general building block used to compute variance-like, skewness-like, and kurtosis-like statistics by combining a few switches: whether deviations are taken as absolute values, around which center, whether the result is averaged, and whether it is normalized by the standard deviation. For example, `order=2.0` with default options gives the population variance, `order=3.0` with `:normalize?` set to `true` gives a skewness-like statistic, and `order=4.0` with `:normalize?` set to `true` gives a kurtosis-like statistic.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `order` (double): Power to raise the (optionally absolute) deviations to. Defaults to `2.0`.
  - `params` (map, optional):
    - `:absolute?` (boolean) - when `true`, deviations are taken as absolute values before raising to `order`. Defaults to `false`.
    - `:mean?` (boolean) - when `true`, averages the deviations (a proper moment); when `false`, returns their plain sum. Defaults to `true`.
    - `:center` (double) - the center to compute deviations from. Defaults to `nil`, meaning the mean of `vs` is used.
    - `:normalize?` (boolean) - when `true`, divides the result by the standard deviation of `vs` raised to `order`. Defaults to `false`.

  Returns the computed moment as a double.

  See also [[variance]], [[skewness]], [[kurtosis]]."
  (^double [vs] (moment vs 2.0 nil))
  (^double [vs ^double order] (moment vs order nil))
  (^double [vs ^double order params]
   (let [{:keys [absolute? center mean? normalize?]
          :or {mean? true}} (opts/drop-nil-options params)
         in (m/seq->double-array vs)
         cin (alength in)
         out (double-array cin)
         nf (if normalize? (m/pow (population-variance in) (m/* 0.5 order)) 1.0)
         center (double (or center (mean in)))
         f (cond
             (m/one? order) m/identity-double
             (m/== order 2.0) m/sq
             (m/== order 3.0) m/cb
             (m/== order 4.0) (fn ^double [^double diff] (m/sq (m/sq diff)))
             :else (fn ^double [^double diff] (m/pow diff order)))
         a (if absolute? m/abs m/identity-double)]
     (loop [idx (long 0)]
       (when (m/< idx cin)
         (Array/aset out idx (double (f (a (m/- (Array/aget in idx) center)))))
         (recur (m/inc idx))))
     (m// (if mean? (mean out) (sum out)) nf))))

(def ^{:deprecated "Use [[moment]] function"} second-moment moment)

;;

(defn l-moment
  "Calculates the L-moment, TL-moment (trimmed L-moment), or (T)L-moment ratio of `vs` for a given `order`.

  L-moments are summary statistics for describing the shape of a probability distribution, computed as linear combinations of the expected order statistics of the sample. Unlike conventional moments, they exist whenever the mean of the distribution exists, are more robust to outliers, and suffer less from bias in small samples. Trimming (`:s`, `:t`) further excludes extreme order statistics, yielding TL-moments, which remain well-defined even for distributions without a finite mean.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `order` (long): The order of the L-moment. Order `0` always returns `1.0`.
  - `opts` (map, optional):
    - `:s` (long) - number of smallest (left) values trimmed from the sample. Defaults to `0`.
    - `:t` (long) - number of largest (right) values trimmed from the sample. Defaults to `0`.
    - `:sorted?` (boolean) - set to `true` when `vs` is already sorted ascending, to skip re-sorting. Defaults to `false`.
    - `:ratio?` (boolean) - when `true`, returns the (T)L-moment ratio, i.e. the L-moment of `order` normalized by the second L-moment, instead of the raw L-moment. Defaults to `false`.

  Returns the computed (T)L-moment or (T)L-moment ratio as a double.

  See also [[moment]], [[variance]], [[skewness]]."
  (^double [vs ^long order] (l-moment vs order nil))
  (^double [vs ^long order opts]
   (let [{:keys [^long s ^long t sorted? ratio?]
          :or {s 0 t 0}
          :as opts} (opts/drop-nil-options opts)]
     (if (m/zero? order)
       1.0
       (let [^doubles svs (m/seq->double-array (if sorted? vs (sort vs)))]
         (if ratio?
           (let [nopts (assoc opts :sorted? true :ratio? false)
                 l2 (l-moment svs 2 nopts)]
             (m// (l-moment svs order nopts) l2))
           (let [r- (m/long-dec order)
                 s+ (m/inc s)
                 n (alength svs)
                 n-t+ (m/- n t -1)]
             (m// (double (reduce (fn [^double b1 ^long k]
                                    (let [c1 (m/long-sub (m/long-add r- s) k)
                                          c2 (m/long-add t k)]
                                      (-> (if (m/even? k) (m/combinations r- k) (m/- (m/combinations r- k)))
                                          (m/* (double (reduce (fn [^double b2 ^long j]
                                                                 (let [j- (m/long-dec j)]
                                                                   (-> (m/* (m/combinations j- c1)
                                                                            (m/combinations (m/long-sub n j) c2)
                                                                            (Array/aget svs j-))
                                                                       (m/+ b2)))) 0.0 (range s+ n-t+))))
                                          (m/+ b1))))
                                  0.0 (range order)))
                  (m/* order (m/combinations n (m/long-add order s t)))))))))))

(defn l-variation
  "Calculates the coefficient of L-variation (L-CV) of `vs`.

  This is a robust analogue of the ordinary coefficient of variation [[variation]]: instead of the ratio of the standard deviation to the mean, it is the ratio of the second L-moment (a measure of scale, see [[l-moment]]) to the mean.

  Parameters:

  - `vs` (sequence of numbers): Input data.

  Returns the L-CV as a double.

  See also [[l-moment]], [[variation]], [[mean]]."
  ^double [vs]
  (let [svs (sorted-doubles vs)]
    (m// (l-moment svs 2 {:sorted? true})
         (mean svs))))

;;; expectile

(defn- expectile-map
  [vs ^double tau ^double tau- ^double t]
  (map (fn [^double v]
         (m/* (if (m/<= v t) tau- tau) (m/- t v))) vs))

(defn- expectile-target
  ([vs weights ^double tau ^double tau-]
   (fn ^double [^double t]
     (let [m (expectile-map vs tau tau- t)]
       (if weights (mean m weights) (mean m)))))  )

(defn expectile
  "Calculate the tau-th expectile of a sequence `vs`.

  Expectiles are related to quantiles but are determined by minimizing an
  asymmetrically weighted sum of squared differences, rather than absolute
  differences. The `tau` parameter controls the asymmetry.

  A key property is that the expectile for `tau = 0.5` is equal to the [[mean]].

  The calculation involves finding the value `t` such that the weighted sum
  of `w_i * (v_i - t)` is zero, where the effective weights depend on `tau` and whether
  `v_i` is above or below `t`.

  Parameters:

  - `vs`: Sequence of data values.
  - `weights` (optional): Sequence of corresponding non-negative weights.
    Must have the same count as `vs`. If omitted, calculates the unweighted expectile.
  - `tau`: The expectile level, a value between 0.0 and 1.0 (inclusive).

  Returns the calculated expectile as a double.

  See also [[quantile]], [[mean]], [[median]]."
  (^double [vs ^double tau] (expectile vs nil tau))
  (^double [vs weights ^double tau]
   (let [avg (if weights (mean vs weights) (mean vs))]
     (if (m/== tau 0.5)
       avg
       (let [[^double x0 ^double x1] (if (m/> tau 0.5)
                                       [avg (maximum vs)]
                                       [(minimum vs) avg])]
         (if (m/== x0 x1)
           x0
           (solver/find-root (expectile-target vs weights tau (m/- 1.0 tau)) x0 x1)))))))

(defn winsor
  "Winsorizes `vs`, clamping extreme values to a pair of quantile-based bounds.

  Values below the lower bound are replaced by the lower bound, and values above the upper bound are replaced by the upper bound, so the size of the sequence is unchanged. `NaN` entries are always replaced by a given replacement value (the median, unless given explicitly).

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `quantile` (double): Trimming proportion applied to each tail, e.g. `0.2` clamps the bottom 20% and top 20% of the data to the 20th and 80th percentile values respectively. Defaults to `0.2`.
  - `estimation-strategy` (keyword): Quantile estimation method, one of the keys of [[estimation-strategies-list]]. Defaults to `:legacy`.
  - `low`, `high` (doubles): Explicit lower and upper bounds, used instead of computing them from `quantile`. Order does not matter, the smaller value is always used as the lower bound.
  - `nan` (double): Replacement value for `NaN` entries in `vs`.

  Returns a lazy sequence of the same length as `vs`, with out-of-bound values clamped and `NaN` values replaced.

  See also [[trim]], [[remove-outliers]], [[quantile]]."
  ([vs] (winsor vs 0.2))
  ([vs quantile] (winsor vs quantile :legacy))
  ([vs ^double quantile estimation-strategy]
   (let [[qlow qmid qhigh] (quantiles (remove m/nan? vs)
                                      [quantile 0.5 (m/- 1.0 quantile)] estimation-strategy)]
     (winsor vs qlow qhigh qmid)))
  ([vs ^double low ^double high nan]
   (let [[^double low ^double high] (if (m/< low high) [low high] [high low])]
     (map (fn [^double v]
            (if (m/nan? v)
              nan
              (m/constrain v low high))) vs))))

(defn trim
  "Trims `vs`, discarding values falling outside a pair of quantile-based bounds.

  Unlike [[winsor]], which clamps out-of-bound values, this function removes them entirely, so the resulting sequence may be shorter than `vs`. `NaN` entries are always kept but replaced by a given replacement value (the median, unless given explicitly).

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `quantile` (double): Trimming proportion applied to each tail, e.g. `0.2` discards the bottom 20% and top 20% of the data, below the 20th and above the 80th percentile. Defaults to `0.2`.
  - `estimation-strategy` (keyword): Quantile estimation method, one of the keys of [[estimation-strategies-list]]. Defaults to `:legacy`.
  - `low`, `high` (doubles): Explicit lower and upper bounds, used instead of computing them from `quantile`. Order does not matter, the smaller value is always used as the lower bound.
  - `nan` (double): Replacement value for `NaN` entries in `vs`.

  Returns a lazy sequence containing only the values from `vs` within `[low,high]`, with `NaN` values replaced.

  See also [[trim-lower]], [[trim-upper]], [[winsor]], [[remove-outliers]], [[quantile]]."
  ([vs] (trim vs 0.2))
  ([vs quantile] (trim vs quantile :legacy))
  ([vs ^double quantile estimation-strategy]
   (let [[qlow qmid qhigh] (quantiles (remove m/nan? vs)
                                      [quantile 0.5 (m/- 1.0 quantile)] estimation-strategy)]
     (trim vs qlow qhigh qmid)))
  ([vs ^double low ^double high nan]
   (let [[^double low ^double high] (if (m/< low high) [low high] [high low])]
     (->> vs
          (filter (fn [^double v]
                    (or (m/nan? v)
                        (m/<= low v high))))
          (map (fn [^double v] (if (m/nan? v) nan v)))))))

(defn trim-lower
  "Trims `vs`, discarding values below a given quantile.

  This is a one-sided version of [[trim]]: only values below the cutoff are discarded, values above it are all kept.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `quantile` (double): Trimming proportion, e.g. `0.2` discards values below the 20th percentile. Defaults to `0.2`.
  - `estimation-strategy` (keyword): Quantile estimation method, one of the keys of [[estimation-strategies-list]]. Defaults to `:legacy`.

  `NaN` entries are always kept but replaced by the median of `vs`.

  Returns a lazy sequence containing only the values from `vs` at or above the cutoff quantile, with `NaN` values replaced.

  See also [[trim-upper]], [[trim]], [[winsor]]."
  ([vs] (trim-lower vs 0.2))
  ([vs quantile] (trim-lower vs quantile :legacy))
  ([vs ^double quantile estimation-strategy]
   (let [[q qmid] (quantiles (remove m/nan? vs) [quantile 0.5] estimation-strategy)]
     (trim vs q ##Inf qmid))))

(defn trim-upper
  "Trims `vs`, discarding values above a given quantile.

  This is a one-sided version of [[trim]]: only values above the cutoff are discarded, values below it are all kept.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `quantile` (double): Trimming proportion, e.g. `0.2` discards values above the 80th percentile (`1.0-quantile`). Defaults to `0.2`.
  - `estimation-strategy` (keyword): Quantile estimation method, one of the keys of [[estimation-strategies-list]]. Defaults to `:legacy`.

  `NaN` entries are always kept but replaced by the median of `vs`.

  Returns a lazy sequence containing only the values from `vs` at or below the cutoff quantile, with `NaN` values replaced.

  See also [[trim-lower]], [[trim]], [[winsor]]."
  ([vs] (trim-upper vs 0.2))
  ([vs quantile] (trim-upper vs quantile :legacy))
  ([vs ^double quantile estimation-strategy]
   (let [[q qmid] (quantiles (remove m/nan? vs) [(m/- 1.0 quantile) 0.5] estimation-strategy)]
     (trim vs ##-Inf q qmid))))

;; Robust stddev

(defn- gini-scale
  "Gini's mean difference (mean of `|xi - xj|` over the pairs `i < j`) of `vs` scaled to the normal standard deviation."
  ^double [vs]
  (let [^doubles avs (aclone ^doubles (m/seq->double-array vs)) ;; sorted in place, `vs` can be an array
        n (alength avs)]
    (java.util.Arrays/sort avs)
    ;; sum of |xi - xj| over i < j = sum of (2i - n - 1) x(i) for the sorted data, i = 1..n
    (let [pairs-sum (double (loop [i 0
                                   s 0.0]
                              (if (m/< i n)
                                (recur (m/inc i) (m/+ s (m/* (m/- (m/* 2.0 (m/inc i)) (m/inc n)) (Array/aget avs i))))
                                s)))]
      (m/* (m// (m/* 2.0 pairs-sum) (m/* n (m/dec n))) 0.5 m/SQRTPI))))

(defn- qn-scale
  "Rousseeuw-Croux Qn of `vs`: the k-th smallest distance `|xi - xj|`, `i < j`, with `k = h (h - 1) / 2`, `h = floor(n / 2) + 1`, scaled to the normal standard deviation (no finite sample correction)."
  ^double [vs]
  (let [^doubles avs (m/seq->double-array vs)
        n (alength avs)
        h (m/long-inc (m/long-quot n 2))
        k (m/long-quot (m/long-mult h (m/long-dec h)) 2)
        ^doubles ds (double-array (m/long-quot (m/long-mult n (m/long-dec n)) 2))]
    (loop [i 0
           idx 0]
      (when (m/< i n)
        (let [xi (Array/aget avs i)
              idx (long (loop [j (m/inc i)
                               idx idx]
                          (if (m/< j n)
                            (do (Array/aset ds idx (m/abs (m/- xi (Array/aget avs j))))
                                (recur (m/inc j) (m/inc idx)))
                            idx)))]
          (recur (m/inc i) idx))))
    (java.util.Arrays/sort ds)
    (m/* 2.21914 (Array/aget ds (m/dec k)))))

(defn- sn-scale
  ^double [vs ^long cnt]
  (let [scale (double (get [0.743, 1.851, 0.954, 1.351, 0.993, 1.198, 1.005, 1.131]
                           (m/- cnt 2)
                           (if (m/odd? cnt) (m// cnt (m/- cnt 0.9)) 1.0)))]
    (m/* 1.1926 scale (median (for [^double xi vs]
                                (median (for [^double xj vs]
                                          (m/abs (m/- xi xj)))))))))

(defn- biweight-scale
  "Square root of Tukey's biweight midvariance of `vs` (tuning constant 9, centered at the median, scaled by the not normalized MAD)."
  ^double [vs]
  (let [^doubles avs (m/seq->double-array vs)
        n (alength avs)
        center (median avs)
        mad (median-absolute-deviation avs)]
    (if (m/zero? mad)
      0.0
      (let [scale (m/* 9.0 mad)
            [^double num ^double den]
            (loop [i 0
                   num 0.0
                   den 0.0]
              (if (m/< i n)
                (let [d (m/- (Array/aget avs i) center)
                      u2 (m/sq (m// d scale))]
                  (if (m/< u2 1.0)
                    (let [w (m/- 1.0 u2)]
                      (recur (m/inc i)
                             (m/+ num (m/* (m/sq d) (m/sq w) (m/sq w)))
                             (m/+ den (m/* w (m/- 1.0 (m/* 5.0 u2))))))
                    (recur (m/inc i) num den)))
                [num den]))]
        (m// (m/sqrt (m/* n num)) (m/abs den))))))

(defn robust-stddev
  "Estimates the standard deviation of `vs` with a (more or less) outlier resistant scale estimator.

  Every method measures the spread of the data in its own way and multiplies it by a constant, so that the result estimates `sigma` for a large sample from the normal distribution `N(mu, sigma)`. For other distributions the methods give different values.

  Parameters:

  - `vs` (sequence of numbers): Input data. It should not contain `NaN`.
  - `typ` (keyword or number): Estimation method, defaults to `:mad`. One of:
    - `:mad`: median absolute deviation from the median, see [[median-absolute-deviation]], divided by `0.6744897501960816` (the 75th percentile of the standard normal distribution). Equals R `mad(x, constant=1/qnorm(0.75))`.
    - `:iqr`: interquartile range, see [[iqr]] (quantiles of the `:legacy` estimation strategy, R `type=6`), divided by `1.3489795003921632`.
    - `:sn`: Rousseeuw-Croux `Sn`, `1.1926 c_n med_i med_j |xi - xj|`, with medians of all `n` values including `j = i`. `c_n` is the finite sample correction of `robustbase`: `0.743 1.851 0.954 1.351 0.993 1.198 1.005 1.131` for `n = 2..9`, `n / (n - 0.9)` for odd `n > 9` and `1` for even `n > 9`. Needs `O(n^2)` time. Equals R `robustbase::Sn(x, constant=1.1926, finite.corr=TRUE)` for odd `n`. For even `n` the medians are averages of the two middle values, while `robustbase` takes the low median of the high medians, so the results differ (for `n = 2` by the factor of 2).
    - `:qn`: Rousseeuw-Croux `Qn`, `2.21914` times the `k`-th smallest distance `|xi - xj|`, `i < j`, `k = h (h - 1) / 2`, `h = floor(n / 2) + 1`, without the finite sample correction. Equals R `robustbase::Qn(x, constant=2.21914, finite.corr=FALSE)`. Needs `O(n^2)` time and memory (`n (n - 1) / 2` distances), use it for samples up to a few thousands values.
    - `:tukey` (or `:biweight`): square root of Tukey's biweight midvariance, centered at the median, with the tuning constant `9` times the (not normalized) MAD. Equals `astropy.stats.biweight_scale(x, c=9)`. Returns `0.0` when the MAD is zero.
    - `:stddev`: the sample standard deviation, see [[stddev]]. Not robust.
    - `:meanad`: mean absolute deviation from the mean, see [[mean-absolute-deviation]], multiplied by `sqrt(pi/2)`. Not robust.
    - `:gini`: Gini's mean difference, the mean of `|xi - xj|` over all pairs `i < j`, multiplied by `sqrt(pi)/2`. Equals R `Hmisc::GiniMd(x) * sqrt(pi) / 2`. Less sensitive to outliers than `:stddev`, not robust.
    - a number `p` from `(0, 0.5)`: the spread between the quantiles `p` and `1-p` (the `:legacy` strategy) divided by `2 z`, where `z` is the `1-p` quantile of the standard normal distribution. `0.25` is `:iqr`. The values `p` and `1-p` give the same result.

  Returns the estimate as a double.

  Corner cases:

  - an empty `vs` gives `NaN` and a single value gives `0.0`, for every method; a constant sequence gives `0.0`; `:mad` and `:tukey` also give `0.0` when more than half of the values are equal
  - `p = 0.5` gives `NaN`, `p = 0` or `p = 1` gives `0.0`, `p` outside of `[0,1]` throws `OutOfRangeException`
  - an unknown `typ` throws `IllegalArgumentException` (not checked for an empty `vs` and a single value)

  See also [[median-absolute-deviation]], [[mean-absolute-deviation]], [[iqr]], [[stddev]], [[robust-standardize]]."
  (^double [vs] (robust-stddev vs :mad))
  (^double [vs typ]
   (let [size (count vs)] 
     (cond
       (m/zero? size) ##NaN
       (m/one? size) 0.0
       (number? typ) (let [p (double typ)
                           p- (m/- 1.0 p)
                           [^double q1 ^double q2] (quantiles vs [p p-])]
                       (m// (m/- q2 q1) (m/* 2.0 (double (r/icdf r/default-normal p-)))))
       :else (case typ
               :stddev (stddev vs)
               :mad (m// (median-absolute-deviation vs) 0.6744897501960816)
               :meanad (m/* (mean-absolute-deviation vs) m/SQRT_HALFPI)
               :iqr (m// (iqr vs) 1.3489795003921632)
               :sn (sn-scale vs size)
               :qn (qn-scale vs)
               :gini (gini-scale vs)
               (:biweight :tukey) (biweight-scale vs))))))

;; On More Robust Estimation of Skewness and Kurtosis: Simulation and Application to the S&P500 Index

(defn- yule-skewness
  ^double [vs ^double u]
  (let [[^double q1 ^double q2 ^double q3] (quantiles vs [u 0.5 (m/- 1.0 u)])]
    (m// (m/+ q3 (m/* -2.0 q2) q1)
         (m/- q3 q1))))

(defn- bowley-skewness
  ^double [vs]
  (yule-skewness vs 0.25))

(defn- hogg-skewness
  ^double [vs]
  (let [m25 (mean (trim vs 0.25))
        u005 (mean (trim-lower vs 0.95))
        l005 (mean (trim-upper vs 0.95))]
    (m// (m/- u005 m25) (m/- m25 l005))))

(defn skewness
  "Calculates the skewness of `vs`, a measure of the asymmetry of a probability distribution about its mean.

  Several skewness definitions are supported through the `typ` argument, ranging from moment-based estimators to robust, quantile- or trimmed-mean-based estimators.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `typ` (keyword or sequence): Skewness measure to calculate. Defaults to `:G1`. One of:
    - `:G1` (default): sample skewness based on the third standardized moment, adjusted for sample size bias, as implemented by Apache Commons Math `Skewness`.
    - `:g1` or `:pearson`: Pearson's moment coefficient of skewness, the third standardized moment without a bias adjustment (`:G1` is the adjusted version). Expected value `0` for symmetric distributions.
    - `:b1`: sample skewness coefficient (b1), related to `:g1`.
    - `:B1` or `:yule`: Yule's coefficient (robust), based on quantiles. The sequence form `[:B1 u]` or `[:yule u]` sets the quantile `u` used, default `0.25`.
    - `:B3`: robust measure comparing the mean and median relative to the mean absolute deviation around the median.
    - `:skew`: an adjusted skewness definition sometimes used in bootstrap (BCa) calculations.
    - `:mode`: Pearson's first skewness coefficient, `(mean - mode) / stddev`. The sequence form `[:mode method opts]` sets the mode estimation `method` and its `opts`, see [[mode]].
    - `:median`: Pearson's second skewness coefficient, `3 * (mean - median) / stddev`.
    - `:bowley`: Bowley's coefficient (robust), also known as the Yule-Bowley coefficient, based on quartiles `Q1`, `Q2`, `Q3`: `(Q3 + Q1 - 2*Q2) / (Q3 - Q1)`.
    - `:hogg`: Hogg's robust measure, the ratio of the distances of the means of the upper and the lower 5% from the mean of the middle half. Expected value `1`, not `0`, for symmetric distributions.
    - `:l-skewness`: L-skewness (τ₃), the ratio of the third L-moment (λ₃) to the second L-moment (λ₂, L-scale), a robust measure of asymmetry. Calculated directly using [[l-moment]] with `:ratio?` set to `true`. Expected value `0` for symmetric distributions.

  Positive values generally indicate a distribution skewed to the right (a longer tail on the right), negative values indicate a distribution skewed to the left (a longer tail on the left), and values near `0` suggest relative symmetry. For `:hogg` the limit is `1` instead of `0`.

  Returns the calculated skewness as a double.

  See also [[skewness-test]], [[kurtosis]], [[normality-test]], [[jarque-bera-test]], [[l-moment]], [[moment]]."
  (^double [vs] (skewness vs :G1))
  (^double [vs typ]
   (let [vs (m/seq->double-array vs)]
     (if (sequential? typ)
       (let [[typ a b] typ]
         (case typ
           :mode (m// (m/- (mean vs) (mode vs a b)) (stddev vs))
           (:B1 :yule) (yule-skewness vs a)))
       (case typ
         :mode (m// (m/- (mean vs) (mode vs)) (stddev vs))
         :median (m// (m/* 3.0 (m/- (mean vs) (median vs))) (stddev vs))
         :bowley (bowley-skewness vs)
         :hogg (hogg-skewness vs)
         (:B1 :yule) (yule-skewness vs 0.25)
         :B3 (let [v (median vs)]
               (m// (m/- (mean vs) v)
                    (moment vs 1.0 {:absolute? true :center v})))
         :l-skewness (l-moment vs 3 {:ratio? true})
         (let [^Skewness k (Skewness.)
               n (alength vs)
               v (.evaluate k vs)]
           (case typ
             :b1 (m/* v (m// (m/* (m/- n 2.0) (m/dec n)) (m/* n n)))
             (:pearson :g1) (m/* v (m// (m/- n 2.0) (m/sqrt (m/* n (m/dec n)))))
             :skew (m/* v (m// (m/- n 2.0) (m/* n (m/sqrt (m/dec n))))) ;; BCa based, g1/sqrt(n)
             v)))))))

;; centered
(defn- moors-kurtosis
  ^double [vs]
  (let [[^double e1 ^double e2 ^double e3
         ^double e5 ^double e6 ^double e7] (quantiles vs [0.125 0.25 0.375 0.625 0.75 0.875])]
    (m/- (m// (m/+ (m/- e7 e5) (m/- e3 e1))
            (m/- e6 e2)) 1.233)))

;; centered
(defn- crow-kurtosis
  (^double [vs] (crow-kurtosis vs 0.025 0.25))
  (^double [vs ^double alpha ^double beta]
   (let [[^double a1 ^double a2 ^double b1 ^double b2] (quantiles vs [alpha (m/- 1.0 alpha)
                                                                      beta (m/- 1.0 beta)])
         c (m// (double (r/icdf r/default-normal alpha))
                (double (r/icdf r/default-normal beta)))]
     (m/- (m// (m/- a2 a1) (m/- b2 b1)) c))))

;; centered
(defn- hogg-kurtosis
  (^double [vs] (hogg-kurtosis vs 0.05 0.5))
  (^double [vs ^double alpha ^double beta]
   (let [ua (mean (trim-lower vs (m/- 1.0 alpha)))
         ub (mean (trim-lower vs (m/- 1.0 beta)))
         la (mean (trim-upper vs (m/- 1.0 alpha)))
         lb (mean (trim-upper vs (m/- 1.0 beta)))]
     (m/- (m// (m/- ua la) (m/- ub lb)) 2.585))))

;; https://aakinshin.net/posts/misleading-kurtosis/
(defn kurtosis
  "Calculates the kurtosis of `vs`, a measure of the tailedness or peakedness of a distribution compared to a normal distribution.

  Several kurtosis definitions are supported through the `typ` argument, ranging from moment-based estimators to robust, quantile- or trimmed-mean-based estimators. Different types use different algorithms and have different expected values under normality (`0` or `3`).

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `typ` (keyword or sequence): Kurtosis measure to calculate. Defaults to `:G2`. One of:
    - `:G2` (default): sample excess kurtosis based on the fourth standardized moment, as implemented by Apache Commons Math `Kurtosis`. Expected value `0` for a normal distribution.
    - `:g2` or `:excess`: an alternative sample excess kurtosis, obtained from `:G2` by inverting its finite-sample bias correction. Expected value `0` for a normal distribution.
    - `:kurt`: the classical kurtosis definition where normal is `3`, calculated as `:g2 + 3`.
    - `:b2`: another excess kurtosis variant, obtained by applying an additional finite-sample correction factor to `:kurt`. Expected value `0` for a normal distribution.
    - `:geary`: Geary's g, a robust measure calculated as `mean-absolute-deviation / population-stddev`. Expected value for normal is `sqrt(2/pi) ≈ 0.798`, lower values indicate leptokurtosis.
    - `:moors`: Moors' robust kurtosis measure based on octiles, centered so that the expected value for normal is `0`.
    - `:crow`: Crow-Siddiqui robust kurtosis measure based on quantiles, centered so that the expected value for normal is `0`. The sequence form `[:crow alpha beta]` sets the quantile parameters `alpha` and `beta`.
    - `:hogg`: Hogg's robust kurtosis measure based on trimmed means, centered so that the expected value for normal is `0`. The sequence form `[:hogg alpha beta]` sets the trimming parameters `alpha` and `beta`.
    - `:l-kurtosis`: L-kurtosis (τ₄), the ratio of the fourth L-moment (λ₄) to the second L-moment (λ₂, L-scale), a robust measure. Calculated directly using [[l-moment]] with `:ratio?` set to `true`. Expected value for a normal distribution is approximately `0.1226`.

  For the excess-kurtosis variants (`:G2`, `:g2`, `:excess`, `:b2` and the centered robust measures), positive values indicate a leptokurtic distribution (heavier tails, more peaked than normal), negative values indicate a platykurtic distribution (lighter tails, flatter than normal), and values near `0` suggest kurtosis similar to a normal distribution.

  Returns the calculated kurtosis as a double.

  See also [[kurtosis-test]], [[bonett-seier-test]], [[skewness]], [[normality-test]], [[jarque-bera-test]], [[l-moment]], [[moment]]."
  (^double [vs] (kurtosis vs :G2))      ; Default to :G2 as per code
  (^double [vs typ]
   (let [vs (m/seq->double-array vs)
         n (alength vs)]
     (if (sequential? typ)
       (let [[typ ^double a ^double b] typ]
         (case typ
           :crow (crow-kurtosis vs a b)
           :hogg (hogg-kurtosis vs a b)))
       (case typ
         :geary (m// (mean-absolute-deviation vs)
                     (population-stddev vs))
         :moors (moors-kurtosis vs)
         :crow (crow-kurtosis vs)
         :hogg (hogg-kurtosis vs)
         ;; Use l-moment directly with :ratio? true for L-kurtosis (λ₄ / λ₂)
         :l-kurtosis (l-moment vs 4 {:ratio? true})
         ;; Default case for moment-based kurtosis
         (let [^Kurtosis k (Kurtosis.)
               v (.evaluate k vs)]
           (case typ
             (:excess :g2) (m// (m/- (m// (m/* v (m/- n 2) (m/- n 3)) (m/dec n)) 6.0) 
                              (m/inc n))
             :kurt (m/+ 3.0 (m// (m/- (m// (m/* v (m/- n 2) (m/- n 3)) (m/dec n)) 6.0) ; g2 + 3
                             (m/inc n)))
             :b2 (m/- (m/* (m/+ 3.0 (m// (m/- (m// (m/* v (m/- n 2) (m/- n 3)) (m/dec n)) 6.0) ; g2 + 3
                                 (m/inc n)))
                       (m/sq (m/- 1.0 (m// 1.0 n)))) 3.0)
             v    ; Default is :G2 (sample kurtosis from Commons Math)
             )))))))

(defn ci
  "Calculates the Student's t-distribution based confidence interval for the mean of `vs`, together with the mean itself.

  The interval is built as `mean ± critical-value * stddev / sqrt(n)`, where the critical value is the `1-alpha/2` quantile of the t-distribution with `n-1` degrees of freedom (`n` being the sample size). This is the standard parametric confidence interval for the mean, assuming approximately normal data.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `alpha` (double): Significance level, in range `(0,1)`. Defaults to `0.05` (also for `nil`), giving a 95% confidence interval. Throws `ex-info` for other values.

  Returns a 3-element vector `[lower-bound upper-bound mean]`.

  See also [[bootstrap-ci]], [[mean]], [[stddev]], [[sem-extent]]."
  ([vs] (ci vs nil))
  ([vs alpha]
   (let [alpha (opts/significance-level alpha)
         vsa (m/seq->double-array vs)
         cnt (count vs)
         dist (r/distribution :t {:degrees-of-freedom (m/dec cnt)})
         crit-val (double (r/icdf dist (m/- 1.0 (m/* 0.5 alpha))))
         mean-ci (m// (m/* crit-val (stddev vsa)) (m/sqrt cnt))
         mn (mean vsa)]
     [(m/- mn mean-ci) (m/+ mn mean-ci) mn])))

;; https://ocw.mit.edu/courses/mathematics/18-05-introduction-to-probability-and-statistics-spring-2014/readings/MIT18_05S14_Reading24.pdf
(defn bootstrap-ci
  "Bootstrap method to calculate confidence interval.

  Alpha defaults to 0.98, samples to 1000.
  Last parameter is statistical function used to measure, default: [[mean]].

  Returns ci and statistical function value."
  {:deprecated "Please use fastmath.stats.bootstrap/ci-basic instead"}
  ([vs] (bootstrap-ci vs 0.98))
  ([vs alpha] (bootstrap-ci vs alpha 1000))
  ([vs alpha samples] (bootstrap-ci vs alpha samples mean))
  ([vs ^double alpha ^long samples stat-fn]
   (let [vsa (m/seq->double-array vs)
         cnt (count vs)
         dist (r/distribution :enumerated-real {:data vsa})
         m (double (stat-fn vsa))
         deltas (m/seq->double-array (repeatedly samples #(m/- (double (stat-fn (r/->seq dist cnt))) m)))
         q1 (quantile deltas alpha)
         q2 (quantile deltas (m/- 1.0 alpha))]
     [(m/- m q1) (m/- m q2) m])))

(defn bootstrap
  {:doc "Generate set of samples of given size from provided data.

  Default `samples` is 200, number of `size` defaults to sample size."
   :deprecated "Please use fastmath.stats.bootstrap/bootstrap instead"}
  ([vs] (bootstrap vs 200))
  ([vs samples] (bootstrap vs samples (count vs)))
  ([vs samples size]
   (let [dist (r/distribution :enumerated-real {:data vs})]
     (repeatedly samples #(r/->seq dist size)))))

(defn stats-map
  "Calculates a comprehensive set of descriptive statistics for `vs` and returns them as a map, giving a quick overview of the data's central tendency, dispersion, shape, and potential outliers.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `estimation-strategy` (keyword): Quantile estimation method used for the quartiles and the statistics derived from them (`:IQR`, fences, adjacent values, outliers), one of the keys of [[estimation-strategies-list]]. Defaults to `:legacy`. It does not affect `:Median` and `:MAD`.

  Returns a map with the following keys:

  - `:Size`: number of data points, `count`.
  - `:Min`: minimum value, see [[minimum]].
  - `:Max`: maximum value, see [[maximum]].
  - `:Range`: `Max - Min`.
  - `:Mean`: arithmetic average, see [[mean]].
  - `:Median`: middle value, see [[median]].
  - `:Mode`: most frequent value, see [[mode]] (default method).
  - `:Q1`: first quartile (25th percentile), see [[percentile]].
  - `:Q3`: third quartile (75th percentile), see [[percentile]].
  - `:Total`: sum of all values, see [[sum]].
  - `:SD`: sample standard deviation, see [[stddev]].
  - `:Variance`: sample variance, `SD^2`, see [[variance]].
  - `:MAD`: median absolute deviation, see [[median-absolute-deviation]].
  - `:SEM`: standard error of the mean, see [[sem]].
  - `:LAV`: lower adjacent value, the smallest value within the lower inner fence, see [[adjacent-values]].
  - `:UAV`: upper adjacent value, the largest value within the upper inner fence, see [[adjacent-values]].
  - `:IQR`: interquartile range, `Q3 - Q1`.
  - `:LOF`: lower outer fence, `Q1 - 3*IQR`, see [[outer-fence-extent]].
  - `:UOF`: upper outer fence, `Q3 + 3*IQR`, see [[outer-fence-extent]].
  - `:LIF`: lower inner fence, `Q1 - 1.5*IQR`, see [[inner-fence-extent]].
  - `:UIF`: upper inner fence, `Q3 + 1.5*IQR`, see [[inner-fence-extent]].
  - `:Outliers`: sequence of data points falling outside the inner fences, see [[outliers]].
  - `:Kurtosis`: measure of tailedness/peakedness, see [[kurtosis]] (default `:G2` type).
  - `:Skewness`: measure of asymmetry, see [[skewness]] (default `:G1` type).

  See also [[extent]], [[percentile-extent]], [[adjacent-values]], [[inner-fence-extent]], [[outer-fence-extent]], [[outliers]]."
  ([vs] (stats-map vs :legacy))
  ([vs estimation-strategy]
   (let [avs (m/seq->double-array vs)
         sz (alength avs)
         mn (Array/min avs)
         mx (Array/max avs)
         sm (Array/sum avs)
         u (m// sm sz)
         mdn (median avs)
         q1 (percentile avs 25.0 estimation-strategy)
         q3 (percentile avs 75.0 estimation-strategy)
         iqr (m/- q3 q1)
         sd (stddev avs)
         mad (median-absolute-deviation avs)
         [lav uav] (adjacent-values avs q1 q3 mdn)]
     {:Size sz
      :Min mn
      :Max mx
      :Range (m/- mx mn)
      :Mean u
      :Median mdn
      :Mode (mode avs)
      :Q1 q1
      :Q3 q3
      :Total sm
      :SD sd
      :Variance (m/* sd sd)
      :MAD mad
      :SEM (m// sd (m/sqrt sz))
      :LAV lav
      :UAV uav
      :IQR iqr
      :LOF (m/- q1 (m/* 3.0 iqr))
      :UOF (m/+ q3 (m/* 3.0 iqr))
      :LIF (m/- q1 (m/* 1.5 iqr))
      :UIF (m/+ q3 (m/* 1.5 iqr))
      :Outliers (outliers avs q1 q3)
      :Kurtosis (kurtosis avs)
      :Skewness (skewness avs)})))

;;

(defn standardize
  "Standardizes `vs` (z-scores) so that the result has a mean of `0` and a standard deviation of `1`.

  Each value `x` in `vs` is transformed to `(x - mean) / stddev`, using the sample mean and sample standard deviation of `vs`.

  Parameters:

  - `vs` (sequence of numbers): Input data.

  Returns a lazy sequence of standardized values, of the same length as `vs`.

  Not robust to outliers; use [[robust-standardize]] for a median/MAD-based alternative.

  See also [[robust-standardize]], [[mean]], [[stddev]]."
  [vs]
  (seq (StatUtils/normalize (m/seq->double-array vs))))

(defn robust-standardize
  "Standardizes `vs` using robust, outlier-resistant statistics instead of mean and standard deviation.

  Each value `x` in `vs` is transformed to `(x - median) / scale`. By default `scale` is the median absolute deviation (MAD, see [[median-absolute-deviation]]), giving a result centered at `0` with `MAD = 1`. This is a robust counterpart of [[standardize]], less sensitive to outliers.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `q` (double, optional): When provided, `scale` is instead the quantile difference `Q(1-q) - Q(q)`, in range `(0,0.5)`. For example, `0.25` uses the interquartile range (IQR) as the scale.

  Returns a lazy sequence of standardized values, of the same length as `vs`.

  See also [[standardize]], [[median]], [[median-absolute-deviation]], [[iqr]], [[quantiles]]."
  ([vs]
   (let [avs (m/seq->double-array vs)
         mad (median-absolute-deviation avs)
         md (median avs)]
     (map (fn [^double x] (m// (m/- x md) mad)) vs)))
  ([vs ^double q]
   (let [[^double q1 ^double md ^double q2] (quantiles vs [q 0.5 (m/- 1.0 q)])
         diff (m/abs (m/- q2 q1))]
     (map (fn [^double x] (m// (m/- x md) diff)) vs))))

(defn demean
  "Subtracts the mean of `vs` from each of its values, centering the data around `0`.

  Parameters:

  - `vs` (sequence of numbers): Input data.

  Returns a lazy sequence of the same length as `vs`, with mean `0`.

  See also [[standardize]], [[mean]]."
  [vs]
  (let [m (mean vs)]
    (map (fn [^double v]
           (m/- v m)) vs)))

(defn rescale
  "Linearly rescales `vs` from its observed range to a target range, `[0,1]` by default.

  Each value is mapped from `[min(vs), max(vs)]` to `[low, high]` using linear interpolation, see [[fastmath.core/make-norm]].

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `low`, `high` (doubles): Target range bounds. Default to `0.0` and `1.0`.

  Returns a lazy sequence of the same length as `vs`, rescaled to `[low, high]`.

  Values are not clamped beyond `[low, high]`, since `min(vs)` and `max(vs)` always map exactly to `low` and `high`. Constant input (`min(vs) = max(vs)`) gives `low` for every value.

  See also [[standardize]], [[demean]], [[extent]]."
  ([vs] (rescale vs 0.0 1.0))
  ([vs ^double low ^double high]
   (let [avs (m/seq->double-array vs)
         mn (minimum avs)
         mx (maximum avs)
         n (m/make-norm mn mx low high)]
     (map n vs))))

;;

(defn estimate-bins
  "Estimates a suitable number of bins for a histogram of `vs`.

  Several standard rules of thumb are available, balancing resolution against noise: some rely only on sample size, while others also take the spread or shape of the data into account.

  Parameters:

  - `vs` (sequence of numbers): Input data.
  - `bins-or-estimate-method` (keyword or long): Estimation method to use, or an explicit bin count. Defaults to `:freedman-diaconis`. One of:
    - `:sqrt`: `ceil(sqrt(n))`, depends only on sample size, the simplest of the estimators.
    - `:sturges`: `ceil(log2(n)) + 1`, assumes roughly normal data, tends to undersmooth for large or non-normal samples.
    - `:rice`: `ceil(2 * cbrt(n))`, depends only on sample size.
    - `:terrell-scott`: `ceil(cbrt(2 * n))`, depends only on sample size, an asymptotically minimal-risk rule related to `:rice`.
    - `:doane`: a refinement of Sturges' rule that accounts for the sample skewness (see [[skewness]]), better suited for non-normal data.
    - `:scott`: bin width `3.5 * stddev / cbrt(n)`, assumes roughly normal data.
    - `:freedman-diaconis` (default): bin width `2 * IQR / cbrt(n)` (see [[iqr]]), robust to outliers.
    - `:cross-validation`: the bin count minimizing the leave-one-out cross-validation estimate of the integrated squared error (Rudemo 1982, `stone` in numpy), adapts to the shape of the data, see [[fastmath.stats.bins/cross-validation-bins]].
    - `:shimazaki-shinomoto`: the bin count minimizing the cost of Shimazaki and Shinomoto (2007), adapts to the shape of the data, see [[fastmath.stats.bins/shimazaki-shinomoto-bins]].
    - a `long`: used directly as the number of bins, bypassing estimation.
  - `opts` (map, optional): options of `:cross-validation` and `:shimazaki-shinomoto`, `:candidates` (the number of candidate bin counts, default `200`) and `:shifts` (the number of bin origins the cost is averaged over, default `1`).

  The data-driven methods (`:cross-validation`, `:shimazaki-shinomoto`) pass over the data once per candidate and vary more from sample to sample than the rules of thumb. For discretized data their bin count is limited to the range divided by twice the smallest gap between values.

  Returns the estimated number of bins as a long, never higher than the number of samples in `vs` when a method is used. An explicit bin count is returned unchanged.

  See also [[histogram]]."
  (^long [vs] (estimate-bins vs :freedman-diaconis))
  (^long [vs bins-or-estimate-method] (estimate-bins vs bins-or-estimate-method nil))
  (^long [vs bins-or-estimate-method opts]
   (if-not (keyword? bins-or-estimate-method)
     (or bins-or-estimate-method (estimate-bins vs))
     (let [n (count vs)]
       (m/min n (int (case bins-or-estimate-method
                       :sqrt (bins/sqrt n)
                       :sturges (bins/sturges n)
                       :rice (bins/rice n)
                       :terrell-scott (bins/terrell-scott n)
                       :doane (bins/doane (m/seq->double-array vs) n)
                       :scott (bins/scott (m/seq->double-array vs) n)
                       :freedman-diaconis (bins/freedman-diaconis (m/seq->double-array vs) n)
                       :cross-validation (bins/cross-validation-bins (m/seq->double-array vs) opts)
                       :shimazaki-shinomoto (bins/shimazaki-shinomoto-bins (m/seq->double-array vs) opts))))))))

(defn estimate-grid-size
  "Estimates a suitable [[fastmath.grid]] `size` for a 2d histogram ([[histogram2d]]) of 2d points `vs`.

  Every method estimates a cell area (in `fastmath.stats.bins`), converted into the `size` of the cell type `:grid` via [[fastmath.grid/area->size]], so the estimated area is consistent across cell types.

  Parameters:

  - `vs` (sequence of 2d points): each point a `[x y]` pair (or any 2-element indexable, e.g. `Vec2`).
  - `estimate-method` (keyword, default `:scott-correlated`, `nil` means the default):
    - `:scott-correlated`: the normal-reference rule for cells of one shape and size, taking the correlation of the axes into account ([[fastmath.stats.bins/scott-correlated]]); cheap, smaller cells than `:scott` for correlated data.
    - `:scott`: the multivariate normal-reference rule (Scott 1992), the area of the best rectangle for uncorrelated normal data ([[fastmath.stats.bins/scott-2d]]).
    - `:freedman-diaconis`: `:scott` with the standard deviations replaced by `IQR / 1.349` ([[fastmath.stats.bins/freedman-diaconis-2d]]); robust to outliers and heavy tails, coarse for multimodal data.
    - `:cross-validation`: the cell size minimizing the leave-one-out cross-validation estimate of the integrated squared error, counted on the grid of [[histogram2d]] ([[fastmath.stats.bins/cross-validation-2d]]).
    - `:shimazaki-shinomoto`: the cell size minimizing the cost of Shimazaki and Shinomoto (2007), counted on the grid of [[histogram2d]] ([[fastmath.stats.bins/shimazaki-shinomoto-2d]]).
  - `opts` (map, optional):
    - `:grid` - the cell type, one of [[fastmath.grid/cell-names]], default: `:square`
    - `:sv` - the grid offset (translating vector) of [[histogram2d]], default: `[0.0 0.0]` (used by the data-driven methods)
    - `:candidates` - the number of candidate cell sizes, default: `200` (data-driven methods)
    - `:shifts` - the number of grid offsets the cost is averaged over, default: `1` (data-driven methods)

  The rules of thumb (`:scott-correlated`, `:scott`, `:freedman-diaconis`) assume roughly normal data and give coarse cells for multimodal or curved data. The data-driven methods adapt to the shape of the data, pass over the data once per candidate and vary more from sample to sample; for discretized data their cell area is at least four times the product of the smallest gaps between values along the axes.

  Points on a line have no 2d density, the size is then the 1d bin width along the line: for any line with `:scott-correlated` (the 1d Scott width), for a line parallel to an axis with every method (the 1d Freedman-Diaconis width with `:freedman-diaconis`, the 1d Scott width otherwise).

  Returns the estimated `size` as a `double`. Falls back to `1.0` when the area cannot be estimated (`vs` has fewer than 2 points or is constant), rather than propagating `0.0`/`NaN`/`Infinity` into [[fastmath.grid/grid]]. Throws `ex-info` when `:candidates` or `:shifts` is not an integer at least 1.

  See also [[histogram2d]], [[estimate-bins]], [[fastmath.grid/area->size]]."
  (^double [vs] (estimate-grid-size vs :scott-correlated nil))
  (^double [vs estimate-method] (estimate-grid-size vs estimate-method nil))
  (^double [vs estimate-method opts]
   (let [type (or (:grid opts) :square)
         xs (m/seq->double-array (map first vs))
         ys (m/seq->double-array (map second vs))
         target-area (case (or estimate-method :scott-correlated)
                       :scott-correlated (bins/scott-correlated xs ys)
                       :scott (bins/scott-2d xs ys)
                       :freedman-diaconis (bins/freedman-diaconis-2d xs ys)
                       :cross-validation (bins/cross-validation-2d xs ys type opts)
                       :shimazaki-shinomoto (bins/shimazaki-shinomoto-2d xs ys type opts))]
     (if (and (m/valid-double? target-area) (m/pos? target-area))
       (grid/area->size type target-area)
       1.0))))

(defn- constrain-data
  [vs ^double mn ^double mx]
  (filter (fn [^double v] (m/<= mn v mx)) vs))

(defn- process-vs-and-bins
  [vs bins-or-estimate-method ^double mn ^double mx]
  (if (sequential? bins-or-estimate-method)
    (let [[^double nmn ^double nmx] (extent bins-or-estimate-method)]
      [(constrain-data vs nmn nmx)
       nmn nmx (sort bins-or-estimate-method)])
    (let [nvs (constrain-data vs mn mx)
          bins (if (m/== mn mx) 1 (estimate-bins nvs bins-or-estimate-method))]
      [nvs mn mx (m/slice-range mn mx (m/long-inc bins))])))

(defn- histogram-internal
  [[vs ^double mn ^double mx intervals]]
  (let [diff (m/- mx mn)
        bins (if (m/zero? diff) 1 (m/dec (count intervals)))
        bins- (m/dec bins)
        step (m// diff bins)
        search-array (double-array intervals)
        buff (long-array bins)
        sum (double-array bins)
        size (count vs)
        dsize (double size)]

    (doseq [^double v vs]
      (let [b (java.util.Arrays/binarySearch ^doubles search-array v)
            pos (unchecked-int (m/min bins- (long (if (m/neg? b) (m/abs (m/+ b 2)) b))))]
        (fastmath.java.Array/inc ^longs buff pos)
        (fastmath.java.Array/add ^doubles sum pos v)))

    (let [bins-map (map (fn [[^double mn ^double mx] ^long cnt ^double s]
                          (let [step (m/- mx mn)]
                            {:min mn :max mx :count cnt
                             :step step
                             :mid (m/+ mn (m/* 0.5 step))
                             :avg (m// s cnt)
                             :probability (m// cnt dsize)})) (partition 2 1 search-array) buff sum)]
      {:size bins
       :step step
       :samples size
       :min mn
       :max mx
       :bins (map (juxt :min :count) bins-map)
       :bins-maps bins-map
       :intervals intervals
       :frequencies (into {} (map (juxt :avg :count) bins-map))})))

(defn- groups?
  "Is `vs` a sequence of samples (sequences or arrays) rather than one sample?"
  [vs]
  (let [v (first vs)]
    (or (sequential? v) (some-> v class .isArray))))

(defn histogram
  "Builds a histogram of `vs`, partitioning the data into equal-width bins and counting the samples in each.

  `vs` can also be a sequence of sequences, in which case a shared set of bin boundaries is derived across all of them (from their combined extent and the largest estimated bin count), and a histogram is computed for each inner sequence using those boundaries, letting the results be compared directly.

  Parameters:

  - `vs` (sequence of numbers, or sequence of sequences of numbers): Input data.
  - `bins-or-estimate-method` (keyword, long or sequence): Number of bins, or bin-count estimation method, see [[estimate-bins]] (default `:freedman-diaconis`). Alternatively, a sequence of numbers to use directly as explicit bin boundaries (intervals).
  - `mn`, `mx` (doubles, or a 2-element vector `[mn mx]`): Optional bounds. When provided, data is filtered to keep only values in `[mn,mx]` before binning, and this range is used instead of the data extent. Ignored when `bins-or-estimate-method` is a sequence of boundaries, since its own extent is used instead.

  Returns a map (or, when `vs` is a sequence of sequences, a sequence of such maps, one per inner sequence, sharing the same `:intervals`) with the following keys:

  - `:size`: number of bins.
  - `:step`: average distance between bins.
  - `:samples`: number of samples actually used (after filtering to `[mn,mx]`).
  - `:min`, `:max`: lower and upper bounds used for binning.
  - `:bins`: sequence of pairs `[bin-lower-bound bin-count]`.
  - `:bins-maps`: sequence of maps, one per bin, with keys `:min` (lower bound), `:max` (upper bound), `:mid` (middle value), `:step` (actual bin width), `:count` (number of elements), `:avg` (average value of the elements in the bin), and `:probability` (fraction of samples in the bin).
  - `:intervals`: the bin boundaries used to build the histogram.
  - `:frequencies`: a map from each bin's `:avg` to its `:count`.

  If the difference between `mn` and `mx` is `0`, the number of bins is set to `1`.

  See also [[estimate-bins]]."
  ([vs] (histogram vs :freedman-diaconis))
  ([vs bins-or-estimate-method] (histogram vs bins-or-estimate-method (extent (if (groups? vs) (mapcat seq vs) vs))))
  ([vs bins-or-estimate-method [^double mn ^double mx]] (histogram vs bins-or-estimate-method mn mx))
  ([vs bins-or-estimate-method ^double mn ^double mx]
   (if (groups? vs)
     (let [sbins? (sequential? bins-or-estimate-method)
           [^double nmn ^double nmx] (if sbins? (extent bins-or-estimate-method) [mn mx])
           nvs (map #(constrain-data % nmn nmx) vs)
           intervals (if sbins?
                       (sort bins-or-estimate-method)
                       (if (m/== nmn nmx)
                         [nmn nmx]
                         (->> nvs
                              (map #(estimate-bins % bins-or-estimate-method))
                              (reduce m/max 1.0)
                              (long)
                              (m/long-inc)
                              (m/slice-range nmn nmx))))]
       (map (fn [vs] (histogram-internal [vs nmn nmx intervals])) nvs))
     (histogram-internal (process-vs-and-bins vs bins-or-estimate-method mn mx)))))

(defn histogram2d
  "Builds a 2d histogram of 2d points `vs`, binning them onto a [[fastmath.grid]] tessellation.

  Unlike [[histogram]], only occupied cells are returned (sparse) — a non-square, non-rectangular tessellation of a bounding box can otherwise include far more empty edge cells than a square binning would. Only a single sequence of points is supported (no [[histogram]]-style sequence-of-sequences overload).

  Parameters:

  - `vs` (sequence of 2d points): each point a `[x y]` pair (or any 2-element indexable, e.g. `Vec2`).
  - `size-or-estimate-method` (double or keyword, default `:scott-correlated`, `nil` means the default): explicit [[fastmath.grid/grid]] `size` (bin width, i.e. anchor-to-anchor spacing), or a bin-size estimation method keyword, see [[estimate-grid-size]].
  - `opts` (map, optional):
    - `:grid` - the cell type (keyword), one of [[fastmath.grid/cell-names]], default: `:square`
    - `:sv` - the grid translating vector `[sx sy]`, see [[fastmath.grid/grid]], default: `[0.0 0.0]`
    - `:candidates`, `:shifts` - options of the data-driven estimation methods, see [[estimate-grid-size]]

  The size is estimated on the same grid (cell type and offset) the histogram is built on.

  Returns a map, adapted key-by-key from [[histogram]]'s 1d result (some 1d keys have no 2d equivalent and are replaced or dropped — see each key below):

  - `:size`: number of *occupied* bins (not all cells in the bounding region).
  - `:step`: the grid's resolved `size`.
  - `:samples`: number of input points (`(count vs)`).
  - `:min`, `:max`: the 2d bounding box of `vs`, as `[x y]` pairs. `nil` when `vs` is empty.
  - `:bins`: sequence of `[cell-coords count]` pairs (cell-coords is a `[q r]` `Vec2`, from [[fastmath.grid/coords->cell]]) — the 2d analogue of 1d `[bin-lower-bound count]`.
  - `:bins-maps`: sequence of maps, one per occupied cell, with keys `:cell` (`[q r]`), `:mid` (the cell's geometric center, [[fastmath.grid/cell->mid]]), `:avg` (centroid of the *actual points* landing in that cell — distinct from `:mid`), `:count`, `:probability` (fraction of samples in the bin). No `:min`/`:max`/`:step` (no per-bin interval bounds in 2d) and no `:corners` (derivable from `:grid` + `:cell` via [[fastmath.grid/corners]]).
  - `:grid`: the constructed grid object (satisfies [[fastmath.protocols/GridProto]]; not the cell type keyword of the `:grid` option) — lets callers call [[fastmath.grid/corners]]/[[fastmath.grid/cell->anchor]]/etc. on any returned cell without reconstructing the grid. Replaces 1d `:intervals`, which has no 2d equivalent.
  - `:frequencies`: a map from each occupied cell's coords to its count (repurposed from 1d's avg-value-keyed map, which would have duplicated `:bins` in 2d).

  Empty `vs` returns a well-formed, empty result (`:size` `0`, `:samples` `0`, `:min`/`:max` `nil`, `:bins`/`:bins-maps` `()`, `:frequencies` `{}`) rather than throwing.

  Throws `ex-info` (from [[fastmath.grid/grid]]) when an explicit `size` is not a positive finite number or `:grid` is not one of [[fastmath.grid/cell-names]], also for empty `vs`; an estimated size is always valid.

  See also [[histogram]], [[estimate-grid-size]], [[fastmath.grid/grid]]."
  ([vs] (histogram2d vs nil nil))
  ([vs size-or-estimate-method] (histogram2d vs size-or-estimate-method nil))
  ([vs size-or-estimate-method opts]
   (let [type (or (:grid opts) :square)
         sv (or (:sv opts) [0.0 0.0])
         size (double (if (number? size-or-estimate-method)
                        size-or-estimate-method
                        (estimate-grid-size vs size-or-estimate-method (assoc opts :grid type :sv sv))))
         gr (grid/grid type size sv)
         by-cell (group-by (fn [[x y]] (grid/coords->cell gr x y)) vs)
         samples (count vs)
         dsamples (double samples)
         bins-maps (map (fn [[cell pts]]
                          {:cell cell
                           :mid (grid/cell->mid gr cell)
                           :avg (v/vec2 (v/average-vectors pts))
                           :count (count pts)
                           :probability (m// (double (count pts)) dsamples)})
                        by-cell)
         bins (map (juxt :cell :count) bins-maps)]
     {:size (count bins-maps)
      :step size
      :samples samples
      :min (when (seq vs) (reduce v/emn vs))
      :max (when (seq vs) (reduce v/emx vs))
      :bins bins
      :bins-maps bins-maps
      :grid gr
      :frequencies (into {} bins)})))

;; distances

(defn quantize-distribution
  "Counts of the histogram bins of `xs` and their probabilities under `distr`, the outer bins being open-ended."
  [xs distr bins]
  (let [{:keys [bins intervals]} (if (map? xs) xs (histogram xs bins))
        inner-cdfs (map (fn [^double edge] (r/cdf distr edge)) (rest (butlast intervals)))]
    [(map second bins)
     (map (fn [^double lower ^double upper] (m/- upper lower))
          (cons 0.0 inner-cdfs)
          (concat inner-cdfs [1.0]))]))

;; bias corrected percentile extents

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
