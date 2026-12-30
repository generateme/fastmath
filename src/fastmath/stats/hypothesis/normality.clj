(ns ^:no-doc fastmath.stats.hypothesis.normality
  "Tests of normality and shape."
  (:require [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.random :as r]
            [fastmath.stats.shapiro-wilk :as shapiro-wilk]
            [fastmath.stats.descriptive :refer [kurtosis skewness sorted-doubles]]
            [fastmath.stats.hypothesis.common :refer [known-sides p-value]])
  (:import [fastmath.java Array]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defn skewness-test
  "Performs the D'Agostino test for normality based on sample skewness.

  This test assesses the null hypothesis that the data comes from a normally
  distributed population by checking if the sample skewness significantly deviates
  from the zero skewness expected under normality.

  The test works by:

  1. Calculating the sample skewness (type configurable via `:type`, default `:g1`).
  2. Standardizing the sample skewness relative to its expected value (0) and
     standard error under the null hypothesis.
  3. Applying a further transformation (inverse hyperbolic sine based) to this
     standardized score to yield a final test statistic `Z` that more closely
     follows a standard normal distribution under the null hypothesis.

  Parameters:

  - `xs` (seq of numbers): The sample data.
  - `skew` (double, optional): A pre-calculated skewness value. If omitted, it's calculated from `xs`.
  - `params` (map, optional): Options map:
    - `:sides` (keyword, default `:two-sided`): Specifies the alternative hypothesis.
      - `:two-sided` (default): The population skewness is different from 0.
      - `:one-sided-greater`: The population skewness is greater than 0 (right-skewed).
      - `:one-sided-less`: The population skewness is less than 0 (left-skewed).
    - `:type` (keyword, default `:g1`): The type of skewness to calculate if `skew` is not provided. Note that the internal normalization constants are derived based on `:g1`. See [[skewness]] for options.

  Returns a map containing:

  - `:Z`: The final test statistic, approximately standard normal under H0.
  - `:stat`: Alias for `:Z`.
  - `:p-value`: The p-value associated with `Z` and the specified `:sides`.
  - `:skewness`: The sample skewness value used in the test (either provided or calculated).
  - `:sides`: The alternative hypothesis side used.

  See also [[kurtosis-test]], [[normality-test]], [[jarque-bera-test]]."
  ([xs] (skewness-test xs nil))
  ([xs params] (skewness-test xs nil params))
  ([xs skew params]
   (let [{:keys [sides type]
          :or {sides :two-sided type :g1}} (opts/drop-nil-options params)
         sides (known-sides sides :two-sided)
         skew (double (or skew (skewness xs type)))
         n (count xs)
         y (m/* skew (m/sqrt (m// (m/* (m/inc n) (m/+ n 3))
                                  (m/* 6.0 (m/- n 2)))))
         beta2- (m/dec (m// (m/* 3.0 (m/+ (m/* n n) (m/* 27 n) -70) (m/+ n 1) (m/+ n 3))
                            (m/* (m/- n 2) (m/+ n 5) (m/+ n 7) (m/+ n 9))))
         w2 (m/dec (m/sqrt (m/* 2.0 beta2-)))
         delta (m// 1.0 (m/sqrt (m/* 0.5 (m/log w2))))
         alpha (m/sqrt (m// 2.0 (m/dec w2)))
         ya (double (if (m/zero? y) (m// 1.0 alpha) (m// y alpha)))
         Z (m/* delta (m/log (m/+ ya (m/sqrt (m/inc (m/* ya ya))))))]
     {:p-value (p-value r/default-normal Z sides)
      :stat Z :Z Z
      :sides sides
      :skewness skew})))

(defn- kurtosis->kurt
  "Converts a moment based kurtosis of a sample of size `n` from the definition `type` to `:kurt` (3 for a normal distribution)."
  ^double [^double k type ^long n]
  (let [n (double n)]
    (case type
      (:g2 :excess) (m/+ k 3.0)
      :G2 (m/+ 3.0 (m// (m/- (m// (m/* k (m/- n 2.0) (m/- n 3.0)) (m/dec n)) 6.0) (m/inc n)))
      :b2 (m// (m/+ k 3.0) (m/sq (m/- 1.0 (m// n))))
      k)))

(defn kurtosis-test
  "Performs a test for normality based on sample kurtosis.

  This test assesses the null hypothesis that the data comes from a normally
  distributed population by checking if the sample kurtosis significantly deviates
  from the kurtosis expected under normality (approximately 3).

  The test works by:

  1. Calculating the sample kurtosis (type configurable via `:type`, default `:kurt`).
  2. Standardizing the difference between the sample kurtosis and the expected
     kurtosis under normality using the theoretical standard error.
  3. Applying a further transformation (e.g., Anscombe-Glynn/D'Agostino) to this standardized
     score to yield a final test statistic `Z` that more closely follows a
     standard normal distribution under the null hypothesis, especially for
     smaller sample sizes.

  Parameters:

  - `xs` (seq of numbers): The sample data.
  - `kurt` (double, optional): A pre-calculated kurtosis value. If omitted, it's calculated from `xs`.
  - `params` (map, optional): Options map:
    - `:sides` (keyword, default `:two-sided`): Specifies the alternative hypothesis.
      - `:two-sided` (default): The population kurtosis is different from normal.
      - `:one-sided-greater`: The population kurtosis is greater than normal (leptokurtic).
      - `:one-sided-less`: The population kurtosis is less than normal (platykurtic).
    - `:type` (keyword, default `:kurt`): The type of kurtosis to calculate if `kurt` is not provided. One of `:kurt`, `:g2` (or `:excess`), `:G2`, `:b2`, see [[kurtosis]]. It also tells the type of a provided `kurt`. The test itself always uses `:kurt`, so the p-value does not depend on the type.

  Returns a map containing:

  - `:Z`: The final test statistic, approximately standard normal under H0.
  - `:stat`: Alias for `:Z`.
  - `:p-value`: The p-value associated with `Z` and the specified `:sides`.
  - `:kurtosis`: The sample kurtosis of the given `:type` (either provided or calculated).
  - `:sides`: The alternative hypothesis side used.

  See also [[skewness-test]], [[normality-test]], [[jarque-bera-test]], [[bonett-seier-test]]."
  ([xs] (kurtosis-test xs nil))
  ([xs params] (kurtosis-test xs nil params))
  ([xs kurt params]
   (let [{:keys [sides type]
          :or {sides :two-sided type :kurt}} (opts/drop-nil-options params)
         sides (known-sides sides :two-sided)
         type (if (#{:kurt :g2 :excess :G2 :b2} type) type :kurt)
         reported-kurt (double (or kurt (kurtosis xs type)))
         n (count xs)
         kurt (kurtosis->kurt reported-kurt type n)
         e (m// (m/* 3.0 (m/dec n)) (m/inc n))
         varb2 (m// (m/* 24.0 n (m/- n 2) (m/- n 3))
                  (m/* (m/sq (m/inc n)) (m/+ n 3) (m/+ n 5)))
         x (m// (m/- kurt e) (m/sqrt varb2))
         sqrtbeta1 (m/* (m// (m/* 6.0 (m/+ (m/* n n) (m/* -5 n) 2))
                         (m/* (m/+ n 7) (m/+ n 9)))
                      (m/sqrt (m// (m/* 6.0 (m/+ n 3) (m/+ n 5))
                                 (m/* n (m/- n 2) (m/- n 3)))))
         a (m/+ 6.0 (m/* (m// 8.0 sqrtbeta1) (m/+ (m// 2.0 sqrtbeta1)
                                          (m/sqrt (m/inc (m// 4.0 (m/* sqrtbeta1 sqrtbeta1)))))))
         term1 (m/- 1.0 (m// 2.0 (m/* 9.0 a)))
         denom (m/inc (m/* x (m/sqrt (m// 2.0 (m/- a 4.0)))))
         term2 (m/* (m/signum denom) (m/cbrt (m// (m/- 1.0 (m// 2.0 a))
                                              (m/abs denom))))
         Z (m// (m/- term1 term2)
              (m/sqrt (m// 2.0 (m/* 9.0 a))))]
     {:p-value (p-value r/default-normal Z sides)
      :stat Z :Z Z
      :sides sides
      :kurtosis reported-kurt})))

(defn normality-test
  "Performs the D'Agostino-Pearson K² omnibus test for normality.

  This test combines the results of the skewness and kurtosis tests to provide
  an overall assessment of whether the sample data deviates from a normal distribution
  in terms of either asymmetry or peakedness/tailedness.

  The test works by:
  1. Calculating a normalized test statistic (Z₁) for skewness using [[skewness-test]].
  2. Calculating a normalized test statistic (Z₂) for kurtosis using [[kurtosis-test]].
  3. Combining these into an omnibus statistic: K² = Z₁² + Z₂².
  4. Under the null hypothesis that the data comes from a normal distribution,
     K² approximately follows a Chi-squared distribution with 2 degrees of freedom.

  Parameters:

  - `xs` (seq of numbers): The sample data.
  - `skew` (double, optional): A pre-calculated skewness value (type `:g1` used by default in underlying test).
  - `kurt` (double, optional): A pre-calculated kurtosis value (type `:kurt` used by default in underlying test).
  - `params` (map, optional): Options map:
    - `:sides` (keyword, default `:one-sided-greater`): Specifies the side(s) of the
      Chi-squared(2) distribution used for p-value calculation.
      - `:one-sided-greater` (default and standard): Tests if K² is significantly large,
        indicating departure from normality in skewness, kurtosis, or both.
      - `:one-sided-less`: Tests if the K² statistic is significantly small.
      - `:two-sided`: Tests if the K² statistic is extreme in either tail.

  Returns a map containing:

  - `:Z`: The calculated K² omnibus test statistic (labeled `:Z` for consistency,
           though it follows Chi-squared(2)).
  - `:stat`: Alias for `:Z`.
  - `:p-value`: The p-value associated with the K² statistic and `:sides`.
  - `:skewness`: The sample skewness value used (either provided or calculated).
  - `:kurtosis`: The sample kurtosis value used (either provided or calculated).
  - `:sides`: The side used for the p-value.

  See also [[skewness-test]], [[kurtosis-test]], [[jarque-bera-test]]."
  ([xs] (normality-test xs nil))
  ([xs params] (normality-test xs nil nil params))
  ([xs skew kurt params]
   (let [{:keys [sides]
          :or {sides :one-sided-greater}} (opts/drop-nil-options params)
         sides (known-sides sides :one-sided-greater)
         {^double skew-Z :Z skew :skewness} (skewness-test xs skew nil)
         {^double kurt-Z :Z kurt :kurtosis} (kurtosis-test xs kurt nil)
         Z (m/+ (m/* skew-Z skew-Z)
              (m/* kurt-Z kurt-Z))]
     {:p-value (p-value (r/distribution :chi-squared {:degrees-of-freedom 2}) Z sides)
      :stat Z :Z Z
      :sides sides
      :skewness skew
      :kurtosis kurt})))

(defn jarque-bera-test
  "Performs the Jarque-Bera goodness-of-fit test to determine if sample data
  exhibits skewness and kurtosis consistent with a normal distribution.

  The test assesses the null hypothesis that the data comes from a normally
  distributed population (i.e., population skewness is 0 and population excess
  kurtosis is 0).

  The test statistic is calculated as:
  `JB = (n/6) * (S^2 + (1/4)*K^2)`
  where `n` is the sample size, `S` is the sample skewness (using `:g1` type),
  and `K` is the excess kurtosis `:g2`.
  Under the null hypothesis, the JB statistic asymptotically follows a Chi-squared
  distribution with 2 degrees of freedom.

  Parameters:

  - `xs` (seq of numbers): The sample data.
  - `skew` (double, optional): A pre-calculated sample skewness value (type `:g1`).
    If omitted, it's calculated from `xs`.
  - `kurt` (double, optional): A pre-calculated sample *excess* kurtosis value (type `:g2`).
    If omitted, it's calculated from `xs`.
  - `params` (map, optional): Options map:
    - `:sides` (keyword, default `:one-sided-greater`): Specifies the side(s) of the
      Chi-squared(2) distribution used for p-value calculation.
      - `:one-sided-greater` (default and standard for JB): Tests if the JB statistic is
        significantly large, indicating departure from normality.
      - `:one-sided-less`: Tests if the statistic is significantly small.
      - `:two-sided`: Tests if the statistic is extreme in either tail.

  Returns a map containing:

  - `:Z`: The calculated Jarque-Bera test statistic (labeled `:Z` for consistency,
           though it follows Chi-squared(2)).
  - `:stat`: Alias for `:Z`.
  - `:p-value`: The p-value associated with the test statistic and `:sides`, derived
                 from the Chi-squared(2) distribution.
  - `:skewness`: The sample skewness (type `:g1`) used in the calculation.
  - `:kurtosis`: The sample kurtosis (type `:g2`) used in the calculation.
  - `:sides`: The side used for the p-value.

  See also [[skewness-test]], [[kurtosis-test]], [[normality-test]], [[bonett-seier-test]]."
  ([xs] (jarque-bera-test xs nil))
  ([xs params] (jarque-bera-test xs nil nil params))
  ([xs skew kurt params]
   (let [{:keys [sides]
          :or {sides :one-sided-greater}} (opts/drop-nil-options params)
         sides (known-sides sides :one-sided-greater)
         skew (double (or skew (skewness xs :g1)))
         kurt (double (or kurt (kurtosis xs :g2)))
         n (count xs)
         Z (m/* n m/SIXTH (m/+ (m/* skew skew) (m/* 0.25 kurt kurt)))]
     {:p-value (p-value (r/distribution :chi-squared {:degrees-of-freedom 2}) Z sides)
      :stat Z :Z Z
      :sides sides
      :skewness skew
      :kurtosis kurt})))

(defn bonett-seier-test
  "Performs the Bonett-Seier test for normality based on Geary's 'g' kurtosis measure.

  This test assesses the null hypothesis that the data comes from a normally
  distributed population by checking if the sample Geary's 'g' statistic
  significantly deviates from the value expected under normality (`sqrt(2/pi)`).

  Parameters:

  - `xs` (seq of numbers): The sample data. Requires `(count xs) > 3` for variance calculation.
  - `geary-kurtosis` (double, optional): A pre-calculated Geary's 'g' kurtosis value.
    If omitted, it's calculated from `xs`.
  - `params` (map, optional): Options map:
    - `:sides` (keyword, default `:two-sided`): Specifies the alternative hypothesis
      regarding the deviation from normal kurtosis.
      - `:two-sided` (default): The population kurtosis (measured by 'g') is different from normal.
      - `:one-sided-greater`: Population is leptokurtic ('g' < sqrt(2/pi)). Note Geary's 'g' decreases with peakedness.
      - `:one-sided-less`: Population is platykurtic ('g' > sqrt(2/pi)). Note Geary's 'g' increases with flatness.

  Returns a map containing:

  - `:Z`: The final test statistic (approximately standard normal under H0).
  - `:stat`: Alias for `:Z`.
  - `:p-value`: The p-value associated with `Z` and the specified `:sides`.
  - `:kurtosis`: The Geary's 'g' kurtosis value used in the test.
  - `:n`: The sample size.
  - `:sides`: The alternative hypothesis side used.

  References:
  - Bonett, D. G., & Seier, E. (2002). A test of normality with high uniform power.
    Computational Statistics & Data Analysis, 40(3), 435-445. (Provides theoretical basis)

  See also [[kurtosis]], [[kurtosis-test]], [[normality-test]], [[jarque-bera-test]]."
  ([xs] (bonett-seier-test xs nil))
  ([xs params] (bonett-seier-test xs nil params))
  ([xs geary-kurtosis params]
   (let [{:keys [sides]
          :or {sides :two-sided}} (opts/drop-nil-options params)
         sides (known-sides sides :two-sided)
         n (count xs)]
     (when (m/<= n 3) (throw (ex-info "Test requires sample size > 3 for variance calculation." {:n n})))
     (let [g (double (or geary-kurtosis (kurtosis xs :geary)))
           omega (m/* -13.29 (m/log g))
           Z (m// (m/* (m/sqrt (m/+ n 2))
                       (m/- omega 3.0)) 3.54)]
       {:p-value (p-value r/default-normal Z sides)
        :stat Z :Z Z
        :kurtosis g
        :n n
        :sides sides}))))

;; normality, correlation

(defn shapiro-wilk-test
  "Performs the Shapiro-Wilk test of normality.

  The null hypothesis is that the data come from a normal distribution with any mean and variance.

  Parameters:

  - `xs` (sequence of numbers): The sample, from 3 to 5000 values.

  Returns a map containing:

  - `:W`, `:stat`: The statistic, at most 1. Values close to 1 agree with a normal distribution.
  - `:p-value`: The p-value; small values of `W` are evidence against normality.
  - `:n`: Number of values.

  The statistic and the p-value are `NaN` outside 3-5000 values, for constant data and for data with `NaN` or infinite values.

  See also [[normality-test]], [[jarque-bera-test]], [[ad-test-one-sample]]."
  [xs]
  (let [sorted (sorted-doubles xs)
        n (alength sorted)
        complement (if (and (m/<= 3 n 5000) (m/valid-double? (m/- (Array/aget sorted (m/dec n)) (Array/aget sorted 0)))
                              (m/< (Array/aget sorted 0) (Array/aget sorted (m/dec n)))) (shapiro-wilk/w-complement sorted) ##NaN)
        W (m/- 1.0 complement)]
    {:W W :stat W :n n
     :p-value (if (m/nan? complement) ##NaN (shapiro-wilk/p-value complement n))}))
