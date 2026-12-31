(ns ^:no-doc fastmath.stats.hypothesis.counts
  "Tests of proportions, counts and contingency tables."
  (:require [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.random :as r]
            [fastmath.vector :as v]
            [fastmath.stats.binary :as binary]
            [fastmath.stats.ranks :as ranks]
            [fastmath.stats.descriptive :refer [quantile quantiles quantize-distribution sum]]
            [fastmath.stats.contingency :refer [infer-ct pdt-multi power-divergence]]
            [fastmath.stats.hypothesis.common :refer [canonical-sides known-sides p-value root-around sides-case test-options two-sided-tails]])
  (:import [fastmath.java Array]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

;;

(def ^{:doc "Methods accepted by [[binomial-ci]], without `:all`."} binomial-ci-methods
  (sort [:asymptotic :agresti-coull :clopper-pearson :wilson :prop.test
         :cloglog :logit :probit :arcsine]))

(defn- binomial-interval
  "Implementation of [[binomial-ci]]. `alpha` is not checked: a one-sided bound uses `2 alpha`, which can exceed 1."
  [^long number-of-successes ^long number-of-trials method ^double alpha]
  (let [p (m// (double number-of-successes) number-of-trials)
        alpha2 (m/* 0.5 alpha)
        z (double (r/icdf r/default-normal (m/- 1.0 alpha2)))
        z2 (m/* z z)
        x0? (m/zero? number-of-successes)
        xn? (m/== number-of-trials number-of-successes)]
    (case method
      :all (into {} (map #(vector % (binomial-interval number-of-successes number-of-trials % alpha))
                         binomial-ci-methods))
      :cloglog (let [logp (m/log p)
                     mu (m/log (m/- logp))
                     sd (m/* z (m/sqrt (-> (m/- 1.0 p) (m// number-of-trials) (m// p) (m// (m/* logp logp)))))
                     lcl (cond
                           x0? 0.0
                           xn? (m/pow alpha2 (m// 1.0 number-of-trials))
                           :else (m/exp (m/- (m/exp (m/+ mu sd)))))
                     ucl (cond
                           x0? (m/- 1.0 (m/pow alpha2 (m// 1.0 number-of-trials)))
                           xn? 1.0
                           :else (m/exp (m/- (m/exp (m/- mu sd)))))]
                 [lcl ucl p])
      :logit (let [logitp (m/- (m/log p) (m/log1p (m/- p)))
                   sd (m/* z (m/sqrt (-> (m// 1.0 number-of-trials) (m// p) (m// (m/- 1.0 p)))))
                   lcl (cond
                         x0? 0.0
                         xn? (m/pow alpha2 (m// 1.0 number-of-trials))
                         :else (let [lcl (m/exp (m/- logitp sd))]
                                 (m// lcl (m/inc lcl))))
                   ucl (cond
                         x0? (m/- 1.0 (m/pow alpha2 (m// 1.0 number-of-trials)))
                         xn? 1.0
                         :else (let [ucl (m/exp (m/+ logitp sd))]
                                 (m// ucl (m/inc ucl))))]
               [lcl ucl p])
      :probit (let [probitp (double (r/icdf r/default-normal p))
                    sd (m/* z (m/sqrt (-> (m/* p (m/- 1.0 p))
                                          (m// number-of-trials)
                                          (m// (m/sq (r/pdf r/default-normal probitp))))))
                    lcl (cond
                          x0? 0.0
                          xn? (m/pow alpha2 (m// 1.0 number-of-trials))
                          :else (r/cdf r/default-normal (m/- probitp sd)))
                    ucl (cond
                          x0? (m/- 1.0 (m/pow alpha2 (m// 1.0 number-of-trials)))
                          xn? 1.0
                          :else (r/cdf r/default-normal (m/+ probitp sd)))]
                [lcl ucl p])
      :prop.test (let [yatesn (m// (m/min 0.5 (m/abs (m/- number-of-successes (m/* number-of-trials 0.5))))
                                   number-of-trials)
                       nn (m/* 2.0 number-of-trials)
                       z22n (m// z2 nn)
                       z22n+ (m/inc (m/* 2.0 z22n))
                       z22n2n (m// z22n nn)
                       pc (m/- p yatesn)
                       pl (if-not (m/pos? pc) 0.0
                                  (m// (m/- (m/+ pc z22n) (m/* z (m/sqrt (m/+ (m/* pc (m// (m/- 1.0 pc) number-of-trials))
                                                                              z22n2n))))
                                       z22n+))
                       pc (m/+ p yatesn)
                       pu (if (m/>= pc 1.0) 1.0
                              (m// (m/+ pc z22n (m/* z (m/sqrt (m/+ (m/* pc (m// (m/- 1.0 pc) number-of-trials))
                                                                    z22n2n))))
                                   z22n+))]
                   [pl pu p])
      :wilson (let [z2n (m// z2 number-of-trials)
                    p1 (m/+ p (m/* 0.5 z2n))
                    p2 (m/* z (m/sqrt (m// (m/+ (m/* p (m/- 1.0 p))
                                                (m/* 0.25 z2n)) number-of-trials)))
                    p3 (m/inc z2n)]
                [(m// (m/- p1 p2) p3) (m// (m/+ p1 p2) p3) p])
      :clopper-pearson (let [diff (m/- number-of-trials
                                       number-of-successes)
                             lclbeta (if x0? 1.0 (double (r/icdf
                                                          (r/distribution :beta
                                                                          {:alpha (m/inc diff)
                                                                           :beta number-of-successes})
                                                          (m/- 1.0 alpha2))))
                             uclbeta (if xn? 0.0 (double (r/icdf
                                                          (r/distribution :beta
                                                                          {:alpha diff
                                                                           :beta (m/inc number-of-successes)})
                                                          alpha2)))]
                         [(m/- 1.0 lclbeta) (m/- 1.0 uclbeta) p])
      :agresti-coull (let [x (m/+ number-of-successes (m/* 0.5 z2))
                           n (m/+ number-of-trials z2)
                           p' (m// x n)
                           zse (m/* z (m/sqrt (m/* p' (m// (m/- 1.0 p') n))))]
                       [(m/- p' zse) (m/+ p' zse) p])
      :arcsine (let [ap (m/asin (m/sqrt p))
                     zn (m// z (m/* 2.0 (m/sqrt number-of-trials)))]
                 [(m/sq (m/sin (m/max 0.0 (m/- ap zn))))
                  (m/sq (m/sin (m/min m/HALF_PI (m/+ ap zn)))) p])
      (let [zse (m/* z (m/sqrt (m/* p (m// (m/- 1.0 p) number-of-trials))))]
        [(m/- p zse) (m/+ p zse) p]))))

(defn binomial-ci
  "Calculates a confidence interval for a binomial proportion.

  Given the number of observed `successes` in a fixed number of `trials`, this function
  estimates a confidence interval for the true underlying probability of success (`p`).

  Different statistical methods are available for calculating the interval, as the
  accuracy and behavior of the interval can vary, especially for small sample sizes
  or probabilities close to 0 or 1.

  Parameters:

  - `number-of-successes` (long): The count of successful outcomes.
  - `number-of-trials` (long): The total number of independent trials.
  - `method` (keyword, optional): The method used to calculate the confidence interval.
    Defaults to `:asymptotic`.
  - `alpha` (double, optional): The significance level (alpha) for the interval.
    The confidence level is `1 - alpha`. Defaults to `0.05` (yielding a 95% CI), also for `nil`. Throws `ex-info` unless it is between 0 and 1.

  Available `method` values:

  - `:asymptotic`: Normal approximation interval (Wald interval), based on the Central Limit Theorem. Simple but can be inaccurate for small samples or probabilities near 0 or 1.
  - `:agresti-coull`: An adjustment to the asymptotic interval, adding 'pseudo-counts' to improve performance for small samples.
  - `:clopper-pearson`: An exact method based on inverting binomial tests. Provides guaranteed coverage but can be overly conservative (wider than necessary).
  - `:wilson`: Score interval, derived from the score test. Generally recommended as a good balance of accuracy and coverage for various sample sizes.
  - `:prop.test`: Interval typically used with `prop.test` in R, applies a continuity correction.
  - `:cloglog`: Confidence interval based on the complementary log-log transformation.
  - `:logit`: Confidence interval based on the logit transformation.
  - `:probit`: Confidence interval based on the probit transformation (inverse of standard normal CDF).
  - `:arcsine`: Confidence interval based on the arcsine transformation.
  - `:all`: Applies all available methods and returns a map where keys are method keywords and values are their respective confidence intervals (as triplets).

  Returns:

  - A vector `[lower-bound, upper-bound, estimated-p]`.
    - `lower-bound` (double): The lower limit of the confidence interval.
    - `upper-bound` (double): The upper limit of the confidence interval.
    - `estimated-p` (double): The observed proportion of successes (`number-of-successes / number-of-trials`).

  If `method` is `:all`, returns a map of results from each method.

  See also [[binomial-test]] for performing a hypothesis test on a binomial proportion."
  ([^long number-of-successes ^long number-of-trials]
   (binomial-ci number-of-successes number-of-trials :asymptotic))
  ([^long number-of-successes ^long number-of-trials method]
   (binomial-ci number-of-successes number-of-trials method nil))
  ([^long number-of-successes ^long number-of-trials method alpha]
   (binomial-interval number-of-successes number-of-trials method (opts/significance-level alpha))))

(defn binomial-test
  "Performs an exact test of a simple null hypothesis about the probability of success
  in a Bernoulli experiment, based on the binomial distribution.

  This test assesses the null hypothesis that the true probability of success (`p`)
  in the underlying population is equal to a specified value (default 0.5).

  The function can be called in two ways:

  1. With counts: `(binomial-test number-of-successes number-of-trials params)`
  2. With data: `(binomial-test xs params)`, where `xs` is a sequence of outcomes.
     In this case, the outcomes in `xs` are converted to true/false based on the
     `:true-false-conv` parameter (if provided, otherwise numeric 1s are true),
     and the number of successes and total trials are derived from `xs`.

  Parameters:

  - `number-of-successes` (long): Observed number of successful outcomes.
  - `number-of-trials` (long): Total number of trials.
  - `xs` (sequence): Sample data (used in the alternative call signature).
  - `params` (map, optional): Options map:
    - `:p` (double, default `0.5`): The hypothesized probability of success under the null hypothesis.
    - `:alpha` (double, default `0.05`): Significance level for confidence interval calculation. Throws `ex-info` unless it is between 0 and 1.
    - `:sides` (keyword, default `:two-sided`): Specifies the alternative hypothesis.
      - `:two-sided` (default): True probability `p` is not equal to the hypothesized `p`.
      - `:one-sided-greater`: True probability `p` is greater than the hypothesized `p`.
      - `:one-sided-less`: True probability `p` is less than the hypothesized `p`.
    - `:ci-method` (keyword, default `:asymptotic`): Method used to calculate the confidence interval for the probability of success. See [[binomial-ci]] and [[binomial-ci-methods]] for available options (e.g., `:wilson`, `:clopper-pearson`).
    - `:true-false-conv` (optional, used only with `xs`): A function, set, or map to convert elements of `xs` into boolean `true` (success) or `false` (failure). See [[binary-measures-all]] documentation for details. If `nil` and `xs` contains numbers, `1.0` is treated as success.

  Returns a map containing:

  - `:p-value`: The probability of observing a result as extreme as, or more extreme than, the observed number of successes, assuming the null hypothesis is true. Calculated using the binomial distribution.
  - `:p`: The hypothesized probability of success used in the test.
  - `:successes`: The observed number of successes.
  - `:trials`: The total number of trials.
  - `:alpha`: Significance level used for the confidence interval.
  - `:level`: Confidence level (`1 - alpha`).
  - `:sides` / `:test-type`: Alternative hypothesis side used.
  - `:stat`: The test statistic (the observed number of successes).
  - `:estimate`: The observed proportion of successes (`successes / trials`).
  - `:ci-method`: Confidence interval method used. With `:all`, `:confidence-interval` is a map from every method to its interval.
  - `:confidence-interval`: A confidence interval for the true probability of success, calculated using the specified `:ci-method` and adjusted for the `:sides` parameter."
  ([xs] (binomial-test xs {}))
  ([xs maybe-params]
   (if (or (nil? maybe-params) (map? maybe-params))
     (let [{:keys [true-false-conv] :as params} maybe-params
           xxs (binary/binary-process-list xs true-false-conv)
           nos (count (filter identity xxs))
           not (count xxs)]
       (binomial-test nos not params))
     (binomial-test xs maybe-params {})))
  ([^long number-of-successes ^long number-of-trials params]
   (let [{:keys [^double alpha ^double p ci-method sides]
          :or {p 0.5 ci-method :asymptotic sides :two-sided}} (test-options params)
         sides (known-sides sides :two-sided)
         distr (r/distribution :binomial {:trials number-of-trials :p p})]
     {:p-value (p-value distr (double number-of-successes) sides)
      :p p
      :successes number-of-successes
      :trials number-of-trials
      :alpha alpha
      :level (m/- 1.0 alpha)
      :sides sides
      :test-type sides
      :stat number-of-successes
      :estimate (m// (double number-of-successes) number-of-trials)
      :ci-method ci-method
      :confidence-interval (let [ci (fn [method]
                                      (let [bci (partial binomial-interval number-of-successes number-of-trials method)]
                                        (sides-case sides
                                                    (vec (butlast (bci alpha)))
                                                    [(first (bci (m/* alpha 2.0))) 1.0]
                                                    [0.0 (second (bci (m/* alpha 2.0)))])))]
                             (if (= ci-method :all)
                               (into {} (map (juxt identity ci)) binomial-ci-methods)
                               (ci ci-method)))})))

(defn- pdt-gof
  "Goodness of fit"
  [xs p ^double lambda]
  (let [cnt (count xs)
        n (sum xs)
        df (m/dec cnt)
        p (or p (repeat cnt 1.0))
        psum (sum p)
        p (map (fn [^double p] (m// p psum)) p)
        xhat (map (fn [^double p] (m/* n p)) p)]
    {:stat (power-divergence xs xhat lambda) :df df :n n :expected xhat :p p
     :estimate (map (fn [^double v] (m// v n)) xs)}))

(defn- pdt-distribution
  [xs distr bins ^double lambda]
  (let [[counts probabilities] (quantize-distribution xs distr bins)]
    (pdt-gof counts probabilities lambda)))

(defn- pdt-bootstrap-ci
  [{:keys [estimate ^long n ^double alpha ci-sides]} samples rng]
  (let [alpha (if (= :two-sided (canonical-sides ci-sides)) alpha (m/* alpha 2.0))
        d (r/distribution :multinomial {:n n :ps (if (map? estimate) (vals estimate) estimate) :rng (r/ensure-rng rng)})
        rands (apply map (comp m/seq->double-array vector) (r/->seq d samples))
        vs (sides-case ci-sides
                       (let [qs [(m// alpha 2.0) (m/- 1.0 (m// alpha 2.0))]]
                         (map #(v/div (quantiles % qs) (double n)) rands))
                       (let [q (m// alpha 2.0)]
                         (map #(vector (m// (quantile % q) n) 1.0) rands))
                       (let [q (m/- 1.0 (m// alpha 2.0))]
                         (map #(vector 0.0 (m// (quantile % q) n)) rands)))]
    (if (map? estimate) (zipmap (keys estimate) vs) vs)))

(defn power-divergence-test
  "Performs a power divergence test, which encompasses several common statistical tests
  like Chi-squared, G-test (likelihood ratio), etc., based on the lambda parameter.
  This function can perform either a goodness-of-fit test or a test for independence
  in a contingency table.

  Usage:

  1.  **Goodness-of-Fit (GOF):**
      - Input: `observed-counts` (sequence of numbers) and `:p` (expected probabilities/weights).
      - Input: `data` (sequence of numbers) and `:p` (a distribution object).
        In this case, a histogram of `data` is created (controlled by `:bins`) and
        compared against the probability mass/density of the distribution in those bins.

  2.  **Test for Independence:**
      - Input: `contingency-table` (2D sequence or map format). The `:p` option is ignored.

  Options map:

  * `:lambda` (double, default: `2/3`): Determines the specific test statistic. Common values:
      * `1.0`: Pearson Chi-squared test ([[chisq-test]]).
      * `0.0`: G-test / Multinomial Likelihood Ratio test ([[multinomial-likelihood-ratio-test]]).
      * `-0.5`: Freeman-Tukey test ([[freeman-tukey-test]]).
      * `-1.0`: Minimum Discrimination Information test ([[minimum-discrimination-information-test]]).
      * `-2.0`: Neyman Modified Chi-squared test ([[neyman-modified-chisq-test]]).
      * `2/3`: Cressie-Read test (default, [[cressie-read-test]]).
  * `:p` (seq of numbers or distribution): Expected probabilities/weights (for GOF with counts)
    or a `fastmath.random` distribution object (for GOF with data). Ignored for independence tests.
  * `:alpha` (double, default: `0.05`): Significance level for confidence intervals. Throws `ex-info` unless it is between 0 and 1.
  * `:ci-sides` (keyword, default: `:two-sided`): Sides for bootstrap confidence intervals
    (`:two-sided`, `:one-sided-greater`, `:one-sided-less`).
  * `:sides` (keyword, default: `:one-sided-greater`): Alternative hypothesis side for the p-value calculation
    against the Chi-squared distribution (`:one-sided-greater`, `:one-sided-less`, `:two-sided`).
  * `:bootstrap-samples` (long, default: `1000`): Number of bootstrap samples for confidence interval estimation.
  * `:rng` (random number generator, optional): Generator of the bootstrap samples, a seeded one makes the intervals reproducible. Defaults to a new generator.
  * `:ddof` (long, default: `0`): Delta degrees of freedom. Adjustment subtracted from the calculated degrees of freedom.
  * `:bins` (number, keyword, or seq): Used only for GOF test against a distribution.
    Specifies the number of bins, an estimation method (see [[histogram]]), or explicit bin edges for histogram creation.

  Returns a map containing:

  - `:stat`: The calculated power divergence test statistic.
    Cells with a zero observed count are allowed: they give `##Inf` (and the p-value `0.0`) for `:lambda` equal to
    or lower than `-1.0`, and a finite term otherwise.
  - `:chi2`: Alias for `:stat`.
  - `:df`: Degrees of freedom for the test.
  - `:p-value`: The p-value associated with the test statistic.
  - `:n`: Total number of observations.
  - `:estimate`: Observed proportions.
  - `:expected`: Expected counts or proportions under the null hypothesis.
  - `:confidence-interval`: Bootstrap confidence intervals for the observed proportions.
  - `:lambda`, `:alpha`, `:sides`, `:ci-sides`: Input options used.
  - `:yates`, `:yates-p-value`: Present only for a test for independence on a 2x2 contingency table
    (i.e. `:df` is `1`). `:yates` is the same `:lambda`-family statistic recomputed after applying
    Yates' continuity correction (each cell's observed count is shifted towards its expected count
    by `min(0.5, |observed-expected|)`), matching R's `chisq.test(correct=TRUE)` and SciPy's
    `chi2_contingency(correction=True)`. `:yates-p-value` is the corresponding p-value. The
    correction is not applied (and these keys are absent) for larger tables or for goodness-of-fit
    tests, matching the reference implementations above."
  ([contingency-table-or-xs] (power-divergence-test contingency-table-or-xs {}))
  ([contingency-table-or-xs params]
   (let [{:keys [^double lambda ci-sides sides p ^double alpha ^long bootstrap-samples ^long ddof bins rng]
          :or {lambda m/TWO_THIRD sides :one-sided-greater ci-sides :two-sided bootstrap-samples 1000 ddof 0}} (test-options params)
         sides (known-sides sides :one-sided-greater)
         ci-sides (known-sides ci-sides :two-sided)
         {:keys [df stat yates] :as res} (-> (cond
                                                (and p (r/distribution? p))
                                                (pdt-distribution contingency-table-or-xs p bins lambda)

                                                (and (sequential? contingency-table-or-xs)
                                                     (every? number? contingency-table-or-xs))
                                                (pdt-gof contingency-table-or-xs p lambda)

                                                :else (pdt-multi contingency-table-or-xs lambda))
                                              (update :df (fn [^long df] (m/- df ddof))))
         distr (r/distribution :chi-squared {:degrees-of-freedom df})
         res (cond-> (assoc res :lambda lambda :sides sides :test-type sides :ci-sides ci-sides :chi2 stat :alpha alpha :level (m/- 1.0 alpha)
                            :p-value (p-value distr stat sides))
               yates (assoc :yates-p-value (p-value distr yates sides)))]
     (assoc res :confidence-interval (pdt-bootstrap-ci res bootstrap-samples rng)))))

(defn chisq-test
  "Chi square test, a power divergence test for `lambda` 1.0"
  ([contingency-table-or-xs] (power-divergence-test contingency-table-or-xs {:lambda 1.0}))
  ([contingency-table-or-xs params]
   (power-divergence-test contingency-table-or-xs (assoc params :lambda 1.0))))

(defn multinomial-likelihood-ratio-test
  "Multinomial likelihood ratio test, a power divergence test for `lambda` 0.0"
  ([contingency-table-or-xs] (power-divergence-test contingency-table-or-xs {:lambda 0.0}))
  ([contingency-table-or-xs params]
   (power-divergence-test contingency-table-or-xs (assoc params :lambda 0.0))))

(defn minimum-discrimination-information-test
  "Minimum discrimination information test, a power divergence test for `lambda` -1.0"
  ([contingency-table-or-xs] (power-divergence-test contingency-table-or-xs {:lambda -1.0}))
  ([contingency-table-or-xs params]
   (power-divergence-test contingency-table-or-xs (assoc params :lambda -1.0))))

(defn neyman-modified-chisq-test
  "Neyman modifield chi square test, a power divergence test for `lambda` -2.0"
  ([contingency-table-or-xs] (power-divergence-test contingency-table-or-xs {:lambda -2.0}))
  ([contingency-table-or-xs params]
   (power-divergence-test contingency-table-or-xs (assoc params :lambda -2.0))))

(defn freeman-tukey-test
  "Freeman-Tukey test, a power divergence test for `lambda` -0.5"
  ([contingency-table-or-xs] (power-divergence-test contingency-table-or-xs {:lambda -0.5}))
  ([contingency-table-or-xs params]
   (power-divergence-test contingency-table-or-xs (assoc params :lambda -0.5))))

(defn cressie-read-test
  "Cressie-Read test, a power divergence test for `lambda` 2/3"
  ([contingency-table-or-xs] (power-divergence-test contingency-table-or-xs {:lambda m/TWO_THIRD}))
  ([contingency-table-or-xs params]
   (power-divergence-test contingency-table-or-xs (assoc params :lambda m/TWO_THIRD))))

;; copy docs
(doseq [v [#'chisq-test #'multinomial-likelihood-ratio-test #'minimum-discrimination-information-test
           #'neyman-modified-chisq-test #'freeman-tukey-test #'cressie-read-test]]
  (alter-meta! v update :doc str "\n\n" (:doc (meta #'power-divergence-test))))

(defn- table-2x2
  "Counts `[a b c d]` of a table with at most two rows and columns, a missing category gives zeros. When `same-categories?`, rows and columns share the categories."
  [ct same-categories?]
  (let [table (infer-ct ct)
        _ (when-not (every? (fn [k] (and (sequential? k) (m/== 2 (count k)))) (keys table))
            (opts/invalid-option! :contingency-table ct "rows or a map with pairs of categories as keys"))
        ascending (fn [categories]
                    (try (sort (distinct categories))
                         (catch ClassCastException _
                           (opts/invalid-option! :contingency-table ct "categories comparable with each other"))))
        rows (ascending (map first (keys table)))
        cols (ascending (map second (keys table)))
        categories (when same-categories? (ascending (concat rows cols)))
        [rows cols] (if same-categories? [categories categories] [rows cols])]
    (when (or (m/> (count rows) 2) (m/> (count cols) 2))
      (opts/invalid-option! :contingency-table ct "a 2x2 table"))
    (let [counts (for [i [0 1] j [0 1]]
                   (if (and (m/< (long i) (count rows)) (m/< (long j) (count cols)))
                     (get table [(nth rows i) (nth cols j)] 0) 0))]
      (when-not (every? (fn [^double v] (and (m/not-neg? v) (m/== v (m/rint v)))) counts)
        (opts/invalid-option! :contingency-table ct "counts, nonnegative integers"))
      (mapv long counts))))

;; exact tests of 2x2 tables

(defn- tilted-probabilities
  "Function of the logarithm of the odds ratio returning the probabilities of the first count `lower`, `lower + 1`, ..., `log-probabilities` are those for the odds ratio 1."
  [^doubles log-probabilities]
  (let [size (alength log-probabilities)]
    (fn [^double log-odds]
      (let [target (double-array size)]
        (dotimes [i size] (Array/aset target i (m/+ (Array/aget log-probabilities i) (m/* i log-odds))))
        (let [normalizer (m/logsumexp target)]
          (dotimes [i size] (Array/aset target i (m/exp (m/- (Array/aget target i) normalizer)))))
        target))))

(defn fisher-exact-test
  "Performs Fisher's exact test of independence for a 2x2 contingency table.

  The null hypothesis is that the odds ratio is 1. The p-value is exact given the row and column totals, so the test is valid for small counts, unlike [[chisq-test]].

  Parameters:

  - `contingency-table`: Rows `[[a b] [c d]]` or a map with pairs of categories as keys, as returned by [[contingency-table]]; the categories are sorted, a missing one counts as zeros. Throws `ex-info` for a larger table, for categories which cannot be sorted and for values which are not counts.
  - `params` (map, optional):
    - `:sides` (keyword, default `:two-sided`): The alternative hypothesis: `:two-sided`, `:one-sided-greater` (the odds ratio is greater than 1) or `:one-sided-less`. See [[p-value]] for other names.
    - `:alpha` (double, default `0.05`): Significance level of the confidence interval. Throws `ex-info` unless it is between 0 and 1.

  Returns a map containing:

  - `:stat`: The first count, `a`.
  - `:p-value`: The p-value. The two-sided one sums the probabilities of all the tables which are not more probable than the observed one.
  - `:odds-ratio`, `:estimate`: Conditional maximum likelihood estimate of the odds ratio, as in R. It differs from the sample odds ratio `ad/bc`, which is `:OR` of [[contingency-2x2-measures]].
  - `:confidence-interval`: Exact confidence interval of the odds ratio.
  - `:n`: Sum of the counts.
  - `:alpha`, `:level`, `:sides`: Options used.

  When the totals allow one table only, the p-value is `1.0`, the odds ratio `NaN` and the interval `[0.0 ##Inf]`.

  See also [[chisq-test]] (larger tables), [[mcnemar-test]] (paired data), [[contingency-2x2-measures]]."
  ([contingency-table] (fisher-exact-test contingency-table {}))
  ([contingency-table params]
   (let [{:keys [sides ^double alpha]
          :or {sides :two-sided}} (test-options params)
         sides (known-sides sides :two-sided)
         [^long a ^long b ^long c ^long d] (table-2x2 contingency-table false)
         row1 (m/long-add a b)
         row2 (m/long-add c d)
         col1 (m/long-add a c)
         lower (m/long-max 0 (m/long-sub col1 row2))
         upper (m/long-min row1 col1)
         i (m/long-sub a lower)
         probabilities (tilted-probabilities
                        (if (m/== lower upper)
                          (double-array 1)
                          (let [d (r/distribution :hypergeometric {:population-size (m/+ row1 row2) :number-of-successes row1 :sample-size col1})]
                            (double-array (map (fn [a] (r/lpdf d a)) (range lower (m/inc upper)))))))
         ^doubles under-null (probabilities 0.0)
         log-odds (m/- (m/+ (m/log (m/+ a 0.5)) (m/log (m/+ d 0.5))) (m/log (m/+ b 0.5)) (m/log (m/+ c 0.5)))
         odds-at (fn [f ^double target] (m/exp (root-around f log-odds target)))
         odds-ratio (cond
                      (m/== lower upper) ##NaN
                      (m/== a lower) 0.0
                      (m/== a upper) ##Inf
                      :else (odds-at (fn [log-odds] (let [^doubles ps (probabilities log-odds)]
                                                      (areduce ps j mean 0.0 (m/+ mean (m/* j (Array/aget ps j)))))) i))
         [^double below ^double above] (two-sided-tails sides alpha)]
     {:stat a
      :p-value (sides-case sides
                           (let [limit (m/* (Array/aget under-null i) (m/inc 1.0e-7))] ;; equal probabilities differ by rounding, as in R
                             (m/min 1.0 (sum (filter (fn [^double p] (m/<= p limit)) under-null))))
                           (ranks/upper-tail under-null i)
                           (ranks/lower-tail under-null i))
      :odds-ratio odds-ratio
      :estimate odds-ratio
      :confidence-interval [(if (or (m/== a lower) (m/zero? below))
                              0.0 (odds-at (fn [log-odds] (ranks/upper-tail (probabilities log-odds) i)) below))
                            (if (or (m/== a upper) (m/zero? above))
                              ##Inf (odds-at (fn [log-odds] (ranks/lower-tail (probabilities log-odds) i)) above))]
      :n (m/+ row1 row2)
      :alpha alpha
      :level (m/- 1.0 alpha)
      :sides sides})))

(defn mcnemar-test
  "Performs McNemar's test for paired binary data.

  The null hypothesis is that the row and the column proportions are equal, for example that a treatment does not change the answers of the same subjects. Only the discordant pairs, `b` and `c`, are used.

  Parameters:

  - `contingency-table`: Rows `[[a b] [c d]]` or a map with pairs of categories as keys, as returned by [[contingency-table]] for two paired sequences; rows and columns have the same categories, a missing one counts as zeros. Throws `ex-info` for a larger table, for categories which cannot be sorted and for values which are not counts.
  - `params` (map, optional):
    - `:exact?` (boolean, default `false`): Use the exact binomial distribution, recommended for a few discordant pairs.
    - `:correct?` (boolean, default `true`): Continuity correction of the chi-squared statistic, not used by the exact test.

  Returns a map containing:

  - `:stat`: The chi-squared statistic with one degree of freedom, or `b` for the exact test.
  - `:p-value`: The two-sided p-value.
  - `:df`: Degrees of freedom, `1` (not present for the exact test).
  - `:n`: Number of the discordant pairs.
  - `:exact?`, `:correct?`: Options used.

  Without discordant pairs the exact p-value is `1.0`, the other one is `NaN`.

  See also [[fisher-exact-test]] (independent data), [[cohens-kappa]], [[binomial-test]]."
  ([contingency-table] (mcnemar-test contingency-table {}))
  ([contingency-table params]
   (let [{:keys [exact? correct?]
          :or {exact? false correct? true}} (opts/drop-nil-options params)
         [_ ^long b ^long c _] (table-2x2 contingency-table true)
         n (m/+ b c)]
     (if exact?
       {:stat b :n n :exact? true :correct? false
        :p-value (if (m/zero? n) 1.0 (p-value (r/distribution :binomial {:trials n :p 0.5}) b))}
       (let [stat (m// (m/sq (m/max 0.0 (m/- (m/abs (m/- (double b) c)) (if correct? 1.0 0.0)))) n)]
         {:stat stat :df 1 :n n :exact? false :correct? (boolean correct?)
          :p-value (if (m/nan? stat) ##NaN (p-value (r/distribution :chi-squared {:degrees-of-freedom 1}) stat :right))})))))
