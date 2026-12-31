(ns ^:no-doc fastmath.stats.hypothesis.goodness-of-fit
  "Anderson-Darling, Cramer-von Mises and Kolmogorov-Smirnov tests."
  (:require [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.random :as r]
            [fastmath.vector :as v]
            [fastmath.stats.descriptive :refer [mean stddev]]
            [fastmath.stats.hypothesis.common :refer [known-sides p-value sides-case]])
  (:import [fastmath.java Array]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

;; ad/ks tests

(def ^:private ad-variants #{:ad :adr :adl :ad2r :ad2l :ad2})

(defn- gof-sample
  "Observations of `xs` in ascending order (`sorted?` skips sorting); throws for empty data."
  [xs sorted?]
  (let [sxs (if sorted? xs (sort xs))]
    (when (empty? sxs)
      (throw (ex-info "Goodness-of-fit statistic requires at least one observation." {:option :xs :value xs :expected "non-empty data"})))
    sxs))

(defn ks-statistic
  "Calculates the Kolmogorov-Smirnov statistic of a sample against a distribution.

  The statistic is the largest absolute difference between the empirical cumulative distribution function of `xs` and the cumulative distribution function of `distribution`. Unlike [[ks-test-one-sample]] it returns the statistic only, keeps all observations (ties included) and does not compute a p-value, so it is suitable as an objective for fitting a distribution or for ranking candidate distributions.

  Parameters:

  - `xs` (sequence of numbers): The sample.
  - `distribution`: A `fastmath.random` distribution.
  - `params` (map, optional):
    - `:sorted?` (boolean, default `false`): Set to `true` when `xs` is already sorted ascending, to skip sorting.

  Returns the statistic as a double, in `[0, 1]`. Throws `ex-info` for empty `xs`. The result is `NaN` when the cumulative distribution function returns `NaN`.

  For discrete and mixed distributions the statistic is still computed from the cumulative distribution function, but it is only descriptive: its null distribution is not the one used by [[ks-test-one-sample]].

  See also [[ks-test-one-sample]], [[cvm-statistic]], [[ad-statistic]]."
  (^double [xs distribution] (ks-statistic xs distribution nil))
  (^double [xs distribution {:keys [sorted?]}]
   (let [sxs (gof-sample xs sorted?)
         n (double (count sxs))]
     (reduce m/max (map-indexed (fn [^long i ^double x]
                                  (let [f (r/cdf distribution x)]
                                    (m/max (m/- (m// (m/inc i) n) f)
                                           (m/- f (m// i n)))))
                                sxs)))))

(defn cvm-statistic
  "Calculates the Cramer-von Mises statistic of a sample against a distribution.

  The statistic `W2` measures the squared distance between the empirical cumulative distribution function of `xs` and the cumulative distribution function of `distribution`: `W2 = 1 / (12 n) + sum_i (F(x_(i)) - (2 i - 1) / (2 n))^2` over the sorted observations. It returns the statistic only, without a p-value, so it is suitable as an objective for fitting a distribution or for ranking candidate distributions.

  Parameters:

  - `xs` (sequence of numbers): The sample.
  - `distribution`: A `fastmath.random` distribution.
  - `params` (map, optional):
    - `:sorted?` (boolean, default `false`): Set to `true` when `xs` is already sorted ascending, to skip sorting.

  Returns the statistic as a double, non-negative. Throws `ex-info` for empty `xs`. The result is `NaN` when the cumulative distribution function returns `NaN`.

  For discrete and mixed distributions the statistic is still computed from the cumulative distribution function, but it is only descriptive.

  See also [[ks-statistic]], [[ad-statistic]], [[cvm-test-one-sample]]."
  (^double [xs distribution] (cvm-statistic xs distribution nil))
  (^double [xs distribution {:keys [sorted?]}]
   (let [sxs (gof-sample xs sorted?)
         n (count sxs)
         n2 (m/* 2.0 n)]
     (m/+ (m// (m/* 12.0 n))
          (v/sum (map-indexed (fn [^long i ^double x]
                                (m/sq (m/- (r/cdf distribution x)
                                           (m// (m/inc (m/* 2.0 i)) n2))))
                              sxs))))))

(defn ad-statistic
  "Calculates the Anderson-Darling statistic, or one of its variants, of a sample against a distribution.

  The statistic gives more weight to the tails of the distribution than [[cvm-statistic]]. The default `:ad` is the classic `A2`, the one returned by [[ad-test-one-sample]]. The variants put the weight on one tail only (`:adr` right, `:adl` left) or use second-order weights (`:ad2r`, `:ad2l`, `:ad2`), as used for the minimum goodness-of-fit estimation of distribution parameters. The upper tail probabilities are taken from `ccdf`, which keeps the precision in the right tail.

  Parameters:

  - `xs` (sequence of numbers): The sample.
  - `distribution`: A `fastmath.random` distribution.
  - `params` (map, optional):
    - `:variant` (keyword, default `:ad`): One of `:ad`, `:adr`, `:adl`, `:ad2r`, `:ad2l`, `:ad2`.
    - `:sorted?` (boolean, default `false`): Set to `true` when `xs` is already sorted ascending, to skip sorting.

  Returns the statistic as a double. A `NaN` result, which comes from a distribution whose cumulative distribution function is `0` or `1` at observations, is returned as `##Inf`, so the value can be minimized. Throws `ex-info` for empty `xs` or an unknown `:variant`.

  For discrete and mixed distributions the statistic is still computed from the cumulative distribution function, but it is only descriptive.

  See also [[ad-test-one-sample]], [[ks-statistic]], [[cvm-statistic]]."
  (^double [xs distribution] (ad-statistic xs distribution nil))
  (^double [xs distribution params]
   (let [{:keys [variant sorted?]
          :or {variant :ad}} (opts/drop-nil-options params)]
     (when-not (ad-variants variant)
       (throw (ex-info "Unknown Anderson-Darling variant." {:option :variant :value variant :expected ad-variants})))
     (let [sxs (gof-sample xs sorted?)
           n (double (count sxs))
           fs (mapv (fn [^double x] (r/cdf distribution x)) sxs)
           ;; upper tail probabilities, in the reversed order of the observations
           gs (when-not (#{:adl :ad2l} variant)
                (mapv (fn [^double x] (r/ccdf distribution x)) sxs))
           rgs (when gs (rseq gs))
           ws (iterate (fn [^double w] (m/+ w 2.0)) 1.0)
           res (case variant
                 :ad (m/- (m/- n)
                          (m// (v/sum (map (fn [^double w ^double f ^double rg]
                                             (m/* w (m/+ (m/log f) (m/log rg)))) ws fs rgs)) n))
                 :adr (m/- (m/- (m/* 0.5 n) (m/* 2.0 (v/sum fs)))
                           (m// (v/sum (map (fn [^double w ^double rg] (m/* w (m/log rg))) ws rgs)) n))
                 :adl (m/- (m/- (m/* 2.0 (v/sum fs)) (m/* 1.5 n))
                           (m// (v/sum (map (fn [^double w ^double f] (m/* w (m/log f))) ws fs)) n))
                 :ad2r (m/+ (m/* 2.0 (v/sum (map m/log gs)))
                            (m// (v/sum (map (fn [^double w ^double rg] (m// w rg)) ws rgs)) n))
                 :ad2l (m/+ (m/* 2.0 (v/sum (map m/log fs)))
                            (m// (v/sum (map (fn [^double w ^double f] (m// w f)) ws fs)) n))
                 :ad2 (m/+ (m/* 2.0 (v/sum (map (fn [^double f ^double g] (m/+ (m/log f) (m/log g))) fs gs)))
                           (m// (v/sum (map (fn [^double w ^double f ^double rg] (m/* w (m/+ (m// f) (m// rg)))) ws fs rgs)) n)))]
       (if (m/nan? res) ##Inf res)))))

(defn ad-test-one-sample
  "Performs the Anderson-Darling (AD) test for goodness-of-fit.

  This test assesses the null hypothesis that a sample `xs` comes from a
  specified theoretical distribution or another empirical distribution. It is
  sensitive to differences in the tails of the distributions.

  Parameters:

  - `xs` (seq of numbers): The sample data to be tested.
  - `distribution-or-ys` (optional):
    - A `fastmath.random` distribution object to test against. If omitted, defaults
      to the standard normal distribution (`fastmath.random/default-normal`).
    - A sequence of numbers (`ys`). In this case, an empirical distribution is
      estimated from `ys` using Kernel Density Estimation (KDE) or an enumerated
      distribution (see `:kernel` option).
  - `params` (map, optional): Options map:
    - `:sides` (keyword, default `:right`): Specifies the side(s) of the
      A^2 statistic's distribution used for p-value calculation.
      - `:right` (default): Tests if the observed A^2 statistic is significantly
        large (standard approach for AD test, indicating poor fit).
      - `:left`: Tests if the observed A^2 statistic is significantly small.
      - `:two-sided`: Tests if the observed A^2 statistic is extreme in either tail.
    - `:kernel` (keyword, default `:gaussian`): Used only when `distribution-or-ys`
      is a sequence. Specifies the method to estimate the empirical distribution:
        - `:gaussian` (or other KDE kernels): Uses Kernel Density Estimation.
        - `:enumerated`: Creates a discrete empirical distribution from `ys`.
    - `:bandwidth` (double, optional): Bandwidth for KDE (if applicable).

  A sequence `ys` is treated as the exact true distribution, its own sampling error is ignored. The p-value is then too small: samples from the same distribution are rejected far more often than the significance level. Use [[ks-test-two-samples]] to compare two samples.

  Returns a map containing:

  - `:A2`: The Anderson-Darling test statistic (A^2).
  - `:stat`: Alias for `:A2`.
  - `:p-value`: The p-value associated with the test statistic and the specified `:sides`.
  - `:n`: Sample size of `xs`.
  - `:mean`: Mean of the sample `xs` (for context).
  - `:stddev`: Standard deviation of the sample `xs` (for context).
  - `:sides`: The alternative hypothesis side used for p-value calculation."
  ([xs] (ad-test-one-sample xs r/default-normal))
  ([xs distribution-or-ys] (ad-test-one-sample xs distribution-or-ys {}))
  ([xs distribution-or-ys params]
   (let [{:keys [sides kernel bandwidth]
          :or {sides :right kernel :gaussian}} (opts/drop-nil-options params)
         sides (known-sides sides :right)
         d (cond
             (r/distribution? distribution-or-ys) distribution-or-ys
             (= kernel :enumerated) (r/distribution :enumerated-real {:data distribution-or-ys})
             :else (r/distribution :continuous-distribution {:data distribution-or-ys :kde kernel
                                                             :bandwidth bandwidth}))
         axs (m/seq->double-array (sort xs))
         stat (ad-statistic axs d {:sorted? true})
         n (alength axs)
         distr (r/distribution :anderson-darling {:n n})]
     {:stat stat :A2 stat :mean (mean axs) :stddev (stddev axs) :n n :sides sides
      :p-value (p-value distr stat sides)})))

(defn cvm-test-one-sample
  "Performs the Cramer-von Mises (CvM) test for goodness-of-fit.

  This test assesses the null hypothesis that a sample `xs` comes from a specified theoretical distribution or another empirical distribution. It uses the squared distance between the empirical and the theoretical cumulative distribution functions, which makes it more sensitive to differences along the whole range than the Kolmogorov-Smirnov test, and less focused on the tails than the Anderson-Darling test.

  Parameters:

  - `xs` (seq of numbers): The sample data to be tested.
  - `distribution-or-ys` (optional):
    - A `fastmath.random` distribution object to test against. If omitted, defaults to the standard normal distribution (`fastmath.random/default-normal`).
    - A sequence of numbers (`ys`). In this case, an empirical distribution is estimated from `ys` using Kernel Density Estimation (KDE) or an enumerated distribution (see `:kernel` option).
  - `params` (map, optional): Options map:
    - `:sides` (keyword, default `:right`): Specifies the side(s) of the statistic's distribution used for the p-value.
      - `:right` (default): Tests if the observed statistic is significantly large (indicating poor fit).
      - `:left`: Tests if the observed statistic is significantly small.
      - `:two-sided`: Tests if the observed statistic is extreme in either tail.
    - `:kernel` (keyword, default `:gaussian`): Used only when `distribution-or-ys` is a sequence. `:gaussian` (or other KDE kernels) uses Kernel Density Estimation, `:enumerated` creates a discrete empirical distribution from `ys`.
    - `:bandwidth` (double, optional): Bandwidth for KDE (if applicable).

  A sequence `ys` is treated as the exact true distribution, its own sampling error is ignored. The p-value is then too small: samples from the same distribution are rejected far more often than the significance level. Use [[ks-test-two-samples]] to compare two samples.

  Returns a map containing:

  - `:W2`: The Cramer-von Mises statistic, see [[cvm-statistic]].
  - `:stat`: Alias for `:W2`.
  - `:p-value`: The p-value associated with the statistic and the specified `:sides`.
  - `:n`: Sample size of `xs`.
  - `:mean`: Mean of the sample `xs` (for context).
  - `:stddev`: Standard deviation of the sample `xs` (for context).
  - `:sides`: The alternative hypothesis side used for the p-value.

  The p-value uses the finite-sample distribution of the statistic for the sample size `n`, so it differs slightly from the asymptotic p-value (for example by about `1e-3` at `n` equal to 5 against the value of R `goftest::cvm.test`, and by about `1e-5` at `n` equal to 30). The parameters of the tested distribution are treated as known: when they are estimated from `xs`, the p-value is too large.

  See also [[cvm-statistic]], [[ad-test-one-sample]], [[ks-test-one-sample]]."
  ([xs] (cvm-test-one-sample xs r/default-normal))
  ([xs distribution-or-ys] (cvm-test-one-sample xs distribution-or-ys {}))
  ([xs distribution-or-ys params]
   (let [{:keys [sides kernel bandwidth]
          :or {sides :right kernel :gaussian}} (opts/drop-nil-options params)
         sides (known-sides sides :right)
         d (cond
             (r/distribution? distribution-or-ys) distribution-or-ys
             (= kernel :enumerated) (r/distribution :enumerated-real {:data distribution-or-ys})
             :else (r/distribution :continuous-distribution {:data distribution-or-ys :kde kernel
                                                             :bandwidth bandwidth}))
         axs (m/seq->double-array (sort xs))
         stat (cvm-statistic axs d {:sorted? true})
         n (alength axs)
         distr (r/distribution :cramer-von-mises {:n n})]
     {:stat stat :W2 stat :mean (mean axs) :stddev (stddev axs) :n n :sides sides
      :p-value (p-value distr stat sides)})))

(defn- ks-jitter-range
  ^double [xs]
  (m/* 0.1 (double (->> (sort xs)
                        (partition 2 1)
                        (map (fn [[^double x ^double y]] (m/- y x)))
                        (filter m/pos?)
                        (reduce m/min)))))

(defn- ks-jitter-seq
  [xs ^double mdiff]
  (let [mdiff- (m/- mdiff)]
    (map m/+ xs (repeatedly #(r/randval (r/drand mdiff- -1.0e-15) (r/drand 1.0e-15 mdiff))))))

(defn- ks-jitter
  ([xs] (ks-jitter-seq xs (ks-jitter-range xs)))
  ([xs ys]
   (let [mdiff (ks-jitter-range (concat xs ys))
         jxs (ks-jitter-seq xs mdiff)
         jys (ks-jitter-seq ys mdiff)]
     [jxs jys])))

(defn ks-test-one-sample
  "Performs the one-sample Kolmogorov-Smirnov (KS) test.

  This test compares the empirical cumulative distribution function (ECDF) of a
  sample `xs` against a specified theoretical distribution or the ECDF of
  another empirical sample. It assesses the null hypothesis that `xs` is drawn
  from the reference distribution.

  Parameters:

  - `xs` (seq of numbers): The sample data to be tested.
  - `distribution-or-ys` (optional):
    - A `fastmath.random` distribution object to test against. If omitted, defaults
      to the standard normal distribution (`fastmath.random/default-normal`).
    - A sequence of numbers (`ys`). In this case, an empirical distribution is
      estimated from `ys` using Kernel Density Estimation (KDE) or an enumerated
      distribution (see `:kernel` option).
  - `params` (map, optional): Options map:
    - `:sides` (keyword, default `:two-sided`): Specifies the alternative hypothesis
      regarding the difference between the ECDF of `xs` and the reference CDF.
      - `:two-sided` (default): Tests if the ECDF of `xs` is different from the reference CDF.
      - `:right`: Tests if the ECDF of `xs` is *above* the reference CDF, i.e., `xs` tends to have smaller values (stochastically smaller). The same as `greater` in R `ks.test`.
      - `:left`: Tests if the ECDF of `xs` is *below* the reference CDF, i.e., `xs` tends to have larger values (stochastically greater).
    - `:kernel` (keyword, default `:gaussian`): Used only when `distribution-or-ys`
      is a sequence. Specifies the method to estimate the empirical distribution:
      - `:gaussian` (or other KDE kernels): Uses Kernel Density Estimation.
      - `:enumerated`: Creates a discrete empirical distribution from `ys`.
    - `:bandwidth` (double, optional): Bandwidth for KDE (if applicable).
    - `:distinct?` (boolean or keyword, default `true`): How to handle duplicate values in `xs`.
      - `true` (default): Removes duplicate values from `xs` before computation.
      - `false`: Uses all values in `xs`, including duplicates.
      - `:jitter`: Adds a small amount of random noise to each value in `xs` to break ties.

  A sequence `ys` is treated as the exact true distribution, its own sampling error is ignored. The p-value is then too small: samples from the same distribution are rejected far more often than the significance level. Use [[ks-test-two-samples]] to compare two samples.

  Returns a map containing:

  - `:n`: Sample size of `xs` (after applying `:distinct?`).
  - `:dp`: Maximum positive difference (ECDF(xs) - CDF(ref)).
  - `:dn`: Maximum positive difference (CDF(ref) - ECDF(xs)).
  - `:d`: The KS test statistic (max absolute difference: `max(dp, dn)`).
  - `:stat`: The specific statistic used for p-value calculation, depending on `:sides` (`d`, `dp`, or `dn`).
  - `:p-value`: The p-value associated with the test statistic and the specified `:sides`.
  - `:sides`: The alternative hypothesis side used."
  ([xs] (ks-test-one-sample xs r/default-normal))
  ([xs distribution-or-ys] (ks-test-one-sample xs distribution-or-ys {}))
  ([xs distribution-or-ys params]
   (let [{:keys [sides kernel bandwidth distinct?]
          :or {sides :two-sided kernel :gaussian distinct? true}} (opts/drop-nil-options params)
         sides (known-sides sides :two-sided)
         d (cond
             (r/distribution? distribution-or-ys) distribution-or-ys
             (= kernel :enumerated) (r/distribution :enumerated-real {:data distribution-or-ys})
             :else (r/distribution :continuous-distribution {:data distribution-or-ys :kde kernel
                                                             :bandwidth bandwidth}))
         xs (cond
              (= :jitter distinct?) (ks-jitter xs)
              distinct? (distinct xs)
              :else xs)
         n (count xs)
         dn (m// (double n))
         idxs (map (fn [^long i] (m/* i dn)) (range (m/inc n)))
         cdfs (map (partial r/cdf d) (sort xs))
         dp (double (reduce m/max (map m/- (rest idxs) cdfs)))
         dn (m/- (double (reduce m/min (map m/- (butlast idxs) cdfs))))
         d (m/max dp dn)]
     {:n n :dp dp :dn dn :d d :sides sides
      :stat (sides-case sides d dp dn) 
      :p-value (sides-case sides
                           (p-value (r/distribution :kolmogorov-smirnov {:n n}) d :right)
                           (p-value (r/distribution :kolmogorov-smirnov+ {:n n}) dp :right)
                           (p-value (r/distribution :kolmogorov-smirnov+ {:n n}) dn :right))})))

(defn- process-ks-diffs
  [vs ^long nx ^long ny]
  (let [vs (vec vs)           ;; concatenated xs and ys
        os (vec (m/order vs)) ;; order of it
        cnt- (m/dec (count vs))
        dx (m// 1.0 nx)
        dy (m// -1.0 ny)]
    (loop [i (long 0)
           d 0.0
           dn 0.0
           dp 0.0]
      (let [id (long (os i))
            nd (m/+ d (if (m/< id nx) dx dy))]
        (if (m/== i cnt-)
          [(m/min nd dn) (m/max nd dp)]
          (let [v1 (double (vs id))
                v2 (double (vs (os (m/inc i))))]
            (if (m/not== v1 v2)
              (recur (m/inc i) nd (m/min nd dn) (m/max nd dp))
              (recur (m/inc i) nd dn dp))))))))

(defn- ks-c-test
  [^double v ^double x ^double y abs?]
  (if abs?
    (m/>= (m/abs (m/- x y)) v)
    (m/>= (m/- x y) v)))

(defn- ks-exact
  ^double [^double d ^long m ^long n {:keys [abs? ties]}]
  (let [not-ties? (not ties)
        lag (double-array (m/inc n))
        md (double m)
        nd (double n)]
    (dotimes [j- n]
      (let [j (m/inc j-)]
        (if (and (ks-c-test d 0.0 (m// j nd) abs?) (or not-ties? (ties j)))
          (Array/aset lag j 1.0)
          (Array/aset lag j (Array/aget lag j-)))))
    (dotimes [i- m]
      (let [i (m/inc i-)
            idmd (m// i md)]
        (when (and (ks-c-test d idmd 0.0 abs?) (or not-ties? (ties i)))
          (Array/aset lag 0 1.0))
        (dotimes [j- n]
          (let [j (m/inc j-)
                i+j (m/+ i j)]
            (if (and (ks-c-test d idmd (m// j nd) abs?) (or not-ties? (ties i+j)))
              (Array/aset lag j 1.0)
              (let [di+j (double i+j)
                    v (m// i di+j)
                    w (m// j di+j)]
                (Array/aset lag j (m/+ (m/* v (Array/aget lag j))
                                       (m/* w (Array/aget lag j-))))))))))
    (Array/aget lag n)))

(defn- ks-correction
  ^double [^double d ^long m ^long n]
  (let [mn (m/* m n)]
    (m// (m/+ 0.5 (m/floor (m/- (m/* d mn) 1.0e-7))) mn)))

(defn- ks-distinct
  [xs ys distinct?]
  (cond
    (= :jitter distinct?) (ks-jitter xs ys)
    (and (not (keyword? distinct?)) distinct?) [(distinct xs) (distinct ys)]
    :else [xs ys]))

(defn- ks-find-ties
  [vs]
  (let [svs (sort vs)
        ties (vec (conj (map (comp m/not-zero? m/-) (rest svs) svs) false))]
    (when (some identity ties) (conj ties true))))

(defn ks-test-two-samples
  "Performs the two-sample Kolmogorov-Smirnov (KS) test.

  This test compares the empirical cumulative distribution functions (ECDFs) of two
  independent samples, `xs` and `ys`, to assess the null hypothesis that they
  are drawn from the same continuous distribution.

  Parameters:

  - `xs` (seq of numbers): The first sample.
  - `ys` (seq of numbers): The second sample.
  - `params` (map, optional): Options map:
    - `:method` (keyword, optional): Specifies the calculation method for the p-value.
        - `:exact`: Attempts an exact calculation (suitable for small samples, sensitive to ties). Default if `nx * ny < 10000`.
        - `:approximate`: Uses the asymptotic Kolmogorov distribution (suitable for larger samples). Default otherwise.
    - `:sides` (keyword, default `:two-sided`): Specifies the alternative hypothesis.
        - `:two-sided` (default): Tests if the distributions differ (ECDFs are different).
        - `:right`: Tests if `xs` is stochastically smaller than `ys` (ECDF(xs) is above ECDF(ys)). The same as `greater` in R `ks.test`.
        - `:left`: Tests if `xs` is stochastically greater than `ys` (ECDF(xs) is below ECDF(ys)).
    - `:distinct?` (keyword or boolean, default `:ties`): How to handle duplicate values (ties).
        - `:ties` (default): Includes all points. Passes information about ties to the `:exact` calculation method. Accuracy depends on the exact method's tie handling.
        - `:jitter`: Adds a small amount of random noise to break ties before comparison. A practical approach if exact tie handling is complex or not required.
        - `true`: Applies `distinct` to `xs` and `ys` separately before combining. May not resolve all ties between the combined samples.
        - `false`: Uses the data as-is, without attempting to handle ties explicitly (may lead to less accurate p-values, especially with the exact method).
    - `:correct?` (boolean, default `true`): Apply continuity correction when using the `:exact` calculation method for a more accurate p-value especially for smaller sample sizes.

  Returns a map containing:

  - `:nx`: Number of observations in `xs` (after `:distinct?` processing if applicable).
  - `:ny`: Number of observations in `ys` (after `:distinct?` processing if applicable).
  - `:n`: Number of observations `nx+ny` for `:exact`, effective sample size `nx*ny / (nx+ny)` for `:approximate`.
  - `:dp`: Maximum positive difference (ECDF(xs) - ECDF(ys)).
  - `:dn`: Maximum positive difference (ECDF(ys) - ECDF(xs)).
  - `:d`: The KS test statistic (max absolute difference: `max(dp, dn)`).
  - `:stat`: The specific statistic used for p-value calculation (`d`, `dp`, or `dn` for exact; scaled version for approximate).
  - `:KS`: Alias for `:stat`.
  - `:p-value`: The p-value associated with the test statistic and `:sides`.
  - `:sides`: The alternative hypothesis side used.
  - `:method`: The calculation method used (`:exact` or `:approximate`).

  Note on Ties: The KS test is strictly defined for continuous distributions where ties have zero probability.
  The presence of ties in sample data affects the p-value calculation. The `:distinct?` option provides ways to manage this, with `:jitter` being a common pragmatic choice."
  ([xs ys] (ks-test-two-samples xs ys {}))
  ([xs ys params]
   (let [{:keys [method sides distinct? correct?]
          :or {sides :two-sided distinct? :ties  correct? true}} (opts/drop-nil-options params)
         sides (known-sides sides :two-sided)
         [xs ys] (ks-distinct xs ys distinct?)
         nx (count xs)
         ny (count ys)
         method (or method (if (m/< (m/* nx ny) 10000) :exact :approximate))
         vs (concat xs ys)
         ties (when (= distinct? :ties) (ks-find-ties vs))
         [dn dp] (process-ks-diffs vs nx ny)
         dn (m/- (double dn))
         dp (double dp)
         d (m/max dn dp)
         res {:nx nx :ny ny :dp dp :dn dn :d d
              :method method
              :sides sides}]
     (if (= method :exact)
       (let [n (m/+ nx ny)
             stat (sides-case sides d dp dn)
             corrected-stat (if correct? (ks-correction stat nx ny) stat)]
         (assoc res :n n :stat stat :KS stat
                :p-value (sides-case sides
                                     (ks-exact corrected-stat nx ny {:abs? true :ties ties})
                                     (ks-exact corrected-stat nx ny {:abs? false :ties ties})
                                     (ks-exact corrected-stat nx ny {:abs? false :ties ties}))))
       (let [n (m// (m/* nx ny) (double (m/long-add nx ny)))
             stat (m/* (m/sqrt n) (sides-case sides d dp dn))]
         (assoc res :n n :stat stat :KS stat
                :p-value (sides-case sides
                                     (p-value (r/distribution :kolmogorov) stat :right)
                                     (m/exp (m/* -2.0 stat stat))
                                     (m/exp (m/* -2.0 stat stat)))))))))
