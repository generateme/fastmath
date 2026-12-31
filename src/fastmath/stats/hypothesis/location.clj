(ns ^:no-doc fastmath.stats.hypothesis.location
  "Student and z tests of means."
  (:require [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.random :as r]
            [fastmath.stats.descriptive :refer [mean variance]]
            [fastmath.stats.hypothesis.common :refer [known-sides p-value sides-case test-options]]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

;; t/z

(defn- test-update-ci
  [^double mu ^double stderr [^double l ^double r]]
  [(m/+ mu (m/* l stderr)) (m/+ mu (m/* r stderr))])

(defn- test-pvalue-ci
  [d sides ^double stat ^double alpha]
  {:confidence-interval (sides-case sides
                                    (let [cint (double (r/icdf d (m/- 1.0 (m/* 0.5 alpha))))]
                                      [(m/- stat cint) (m/+ stat cint)])
                                    [(m/- stat (double (r/icdf d (m/- 1.0 alpha)))) ##Inf]
                                    [##-Inf (m/+ stat (double (r/icdf d (m/- 1.0 alpha))))])
   :p-value (p-value d stat sides)})

(defn- known-stddev
  "The known standard deviation `sd` as a double, throws `ex-info` unless it is a positive finite number."
  ^double [sd]
  (if (and (number? sd) (m/pos? (double sd)) (m/valid-double? (double sd)))
    (double sd)
    (opts/invalid-option! :sd sd "a positive number, or a pair of them for two independent samples")))

(defn- test-one-sample
  "Common part of the one-sample tests, `sd` is the known standard deviation or `nil`."
  [xs params sd]
  (let [{:keys [^double alpha sides ^double mu]
         :or {sides :two-sided mu 0.0}} (test-options params)
        sides (known-sides sides :two-sided)
        axs (m/seq->double-array xs)
        n (alength axs)
        m (mean axs)
        stderr (if sd
                 (m// (known-stddev sd) (m/sqrt n))
                 (m/sqrt (m// (variance axs) n)))]
    (when (and (not sd) (m/< stderr (m/* 10.0 m/MACHINE-EPSILON (m/abs m)))) (throw (ex-info "Constant data, can't perform test." {:stderr stderr :mean m})))
    {:n n
     :estimate m
     :mu mu
     :stat (m// (m/- m mu) stderr)
     :sides sides
     :test-type sides
     :stderr stderr
     :alpha alpha
     :level (m/- 1.0 alpha)}))

(defn t-test-one-sample
  "Performs a one-sample Student's t-test to compare the sample mean against a hypothesized population mean.

  This test assesses the null hypothesis that the true population mean is equal to `mu`.
  It is suitable when the population standard deviation is unknown and is estimated
  from the sample.

  Parameters:

  - `xs` (seq of numbers): The sample data.
  - `params` (map, optional): Options map:
    - `:alpha` (double, default `0.05`): Significance level for the confidence interval. Throws `ex-info` unless it is between 0 and 1.
    - `:sides` (keyword, default `:two-sided`): Specifies the alternative hypothesis.
      - `:two-sided` (default): The true mean is not equal to `mu`.
      - `:one-sided-greater`: The true mean is greater than `mu`.
      - `:one-sided-less`: The true mean is less than `mu`.
    - `:mu` (double, default `0.0`): The hypothesized population mean under the null hypothesis.

  Returns a map containing:

  - `:t`: The calculated t-statistic.
  - `:stat`: Alias for `:t`.
  - `:df`: Degrees of freedom (`n-1`).
  - `:p-value`: The p-value associated with the t-statistic and `:sides`.
  - `:confidence-interval`: Confidence interval for the true population mean.
  - `:estimate`: The calculated sample mean.
  - `:n`: The sample size.
  - `:mu`: The hypothesized population mean used in the test.
  - `:stderr`: The standard error of the mean (calculated from the sample).
  - `:alpha`: Significance level used.
  - `:sides`: Alternative hypothesis side used.
  - `:test-type`: Alias for `:sides`.

  Assumptions:

  - The data are independent observations.
  - The data are drawn from a population that is approximately normally distributed.
    (The t-test is relatively robust to moderate violations, especially with larger sample sizes).

  See also [[z-test-one-sample]] for a known population standard deviation, given as its option `:sd`."
  ([xs] (t-test-one-sample xs {}))
  ([xs m]
   (let [{:keys [^long n ^double stat test-type ^double alpha ^double mu ^double stderr]
          :as res} (test-one-sample xs m nil)
         df (m/dec n)
         pvals (-> (test-pvalue-ci (r/distribution :t {:degrees-of-freedom df}) test-type stat alpha)
                   (update :confidence-interval (partial test-update-ci mu stderr)))]
     (assoc (merge pvals res) :df df :t stat))))

(def ^{:deprecated "Use [[t-test-one-sample]]"} ttest-one-sample t-test-one-sample)

(defn z-test-one-sample
  "Performs a one-sample Z-test to compare the sample mean against a hypothesized population mean.

  This test assesses the null hypothesis that the true population mean is equal to `mu`.
  It assumes either a known population standard deviation (`:sd`) or a large sample, whose
  own standard deviation, used without `:sd`, is a reliable estimate.

  Parameters:

  - `xs` (seq of numbers): The sample data.
  - `params` (map, optional): Options map:
    - `:alpha` (double, default `0.05`): Significance level for the confidence interval. Throws `ex-info` unless it is between 0 and 1.
    - `:sides` (keyword, default `:two-sided`): Specifies the alternative hypothesis.
      - `:two-sided` (default): The true mean is not equal to `mu`.
      - `:one-sided-greater`: The true mean is greater than `mu`.
      - `:one-sided-less`: The true mean is less than `mu`.
    - `:mu` (double, default `0.0`): The hypothesized population mean under the null hypothesis.
    - `:sd` (positive number, optional): The known population standard deviation, estimated from the sample when missing. Throws `ex-info` for other values.

  Returns a map containing:

  - `:z`: The calculated Z-statistic.
  - `:stat`: Alias for `:z`.
  - `:p-value`: The p-value associated with the Z-statistic and the specified `:sides`.
  - `:confidence-interval`: Confidence interval for the true population mean.
  - `:estimate`: The calculated sample mean.
  - `:n`: The sample size.
  - `:mu`: The hypothesized population mean used in the test.
  - `:stderr`: The standard error of the mean, from `:sd` or from the sample standard deviation.
  - `:sd`: The known standard deviation (if given).
  - `:alpha`: Significance level used.
  - `:sides`: Alternative hypothesis side used.
  - `:test-type`: Alias for `:sides`.

  Constant data and a single value need `:sd`, they throw `ex-info` without it.

  See also [[t-test-one-sample]] when the population standard deviation is unknown."
  ([xs] (z-test-one-sample xs {}))
  ([xs {:keys [sd] :as params}]
   (let [{:keys [^double stat test-type ^double alpha ^double mu ^double stderr]
          :as res} (test-one-sample xs params sd)
         pvals (-> (test-pvalue-ci r/default-normal test-type stat alpha)
                   (update :confidence-interval (partial test-update-ci mu stderr)))]
     (cond-> (assoc (merge pvals res) :z stat)
       sd (assoc :sd sd)))))

(defn- test-equal-variances
  [^double nx ^double ny ^double vx ^double vy]
  (let [df (m/- (m/+ nx ny) 2.0)
        v (m// (m/+ (m/* vx (m/dec nx))
                (m/* vy (m/dec ny))) df)]
    [df (m/sqrt (m/* v (m/+ (m// 1.0 nx)
                        (m// 1.0 ny))))]))

(defn- test-not-equal-variances
  [^double nx ^double ny ^double vx ^double vy]
  (let [stderrx (m/sqrt (m// vx nx))
        stderry (m/sqrt (m// vy ny))
        stderr (m/hypot-sqrt stderrx stderry)
        df (m// (m/sq (m/sq stderr))
              (m/+ (m// (m/sq (m/sq stderrx)) (m/dec nx))
                 (m// (m/sq (m/sq stderry)) (m/dec ny))))]
    [df stderr]))

(defn- test-two-samples-not-paired
  "Common part of the tests of two independent samples, `sds` is the pair of the known standard deviations or `nil`."
  [xs ys params sds]
  (let [{:keys [^double alpha sides ^double mu equal-variances?]
         :or {sides :two-sided mu 0.0 equal-variances? false}} (test-options params)
        sides (known-sides sides :two-sided)
        axs (m/seq->double-array xs)
        ays (m/seq->double-array ys)
        nx (alength axs)
        ny (alength ays)
        mx (mean axs)
        my (mean ays)
        [vx vy] (if sds (map m/sq sds) [(variance axs) (variance ays)])
        [df ^double stderr] (if (and equal-variances? (not sds))
                              (test-equal-variances nx ny vx vy)
                              (test-not-equal-variances nx ny vx vy))]
    {:n [nx ny] :nx nx :ny ny
     :estimated-mu [mx my]
     :mu mu
     :estimate (m/- mx my)
     :stat (m// (m/- mx my mu) stderr)
     :sides sides
     :test-type sides
     :stderr stderr
     :alpha alpha
     :level (m/- 1.0 alpha)
     :df df
     :paired? false
     :equal-variances? equal-variances?}))

(defn t-test-two-samples
  "Performs a two-sample Student's t-test to compare the means of two samples.

  This function can perform:

  - An **unpaired t-test** (assuming independent samples) using either:
    - **Welch's t-test** (default: `:equal-variances? false`): Does not assume equal population variances. Uses the Satterthwaite approximation for degrees of freedom. Recommended unless variances are known to be equal.
    - **Student's t-test** (`:equal-variances? true`): Assumes equal population variances and uses a pooled variance estimate.
  - A **paired t-test** (`:paired? true`): Assumes observations in `xs` and `ys` are paired (e.g., before/after measurements on the same subjects). This performs a one-sample t-test on the differences between paired observations.

  The test assesses the null hypothesis that the true difference between the population
  means (or the mean of the differences for paired test) is equal to `mu`.

  Parameters:

  - `xs` (seq of numbers): The first sample.
  - `ys` (seq of numbers): The second sample.
  - `params` (map, optional): Options map:
    - `:alpha` (double, default `0.05`): Significance level for the confidence interval. Throws `ex-info` unless it is between 0 and 1.
    - `:sides` (keyword, default `:two-sided`): Specifies the alternative hypothesis.
      - `:two-sided` (default): The true difference in means is not equal to `mu`.
      - `:one-sided-greater`: The true difference (`mean(xs) - mean(ys)` or `mean(diff)`) is greater than `mu`.
      - `:one-sided-less`: The true difference (`mean(xs) - mean(ys)` or `mean(diff)`) is less than `mu`.
    - `:mu` (double, default `0.0`): The hypothesized difference in means under the null hypothesis.
    - `:paired?` (boolean, default `false`): If `true`, performs a paired t-test (requires `xs` and `ys` to have the same length). If `false`, performs an unpaired test.
    - `:equal-variances?` (boolean, default `false`): Used only when `paired?` is `false`. If `true`, assumes equal population variances (Student's). If `false`, does not assume equal variances (Welch's).

  Returns a map containing:

  - `:t`: The calculated t-statistic.
  - `:stat`: Alias for `:t`.
  - `:df`: Degrees of freedom used for the t-distribution.
  - `:p-value`: The p-value associated with the t-statistic and `:sides`.
  - `:confidence-interval`: Confidence interval for the true difference in means.
  - `:estimate`: The observed difference between sample means, `:mu` is not subtracted (`mean(xs) - mean(ys)` or `mean(differences)`).
  - `:n`: Sample sizes as `[count xs, count ys]` (or `count diffs` if paired).
  - `:nx`: Sample size of `xs` (if unpaired).
  - `:ny`: Sample size of `ys` (if unpaired).
  - `:estimated-mu`: Observed sample means as `[mean xs, mean ys]` (if unpaired).
  - `:mu`: The hypothesized difference under the null hypothesis.
  - `:stderr`: The standard error of the difference between the means (or of the mean difference if paired).
  - `:alpha`: Significance level used.
  - `:sides`: Alternative hypothesis side used.
  - `:test-type`: Alias for `:sides`.
  - `:paired?`: Boolean indicating if a paired test was performed.
  - `:equal-variances?`: Boolean indicating the variance assumption used (if unpaired).

  Assumptions:
  - Independence of observations (within and between groups for unpaired).
  - Normality of the underlying populations (or of the differences for paired). The t-test is relatively robust to violations of normality, especially with larger sample sizes.
  - Equal variances (only if `:equal-variances? true`)."
  ([xs ys] (t-test-two-samples xs ys {}))
  ([xs ys params]
   (let [{:keys [paired? equal-variances?]
          :or {paired? false equal-variances? false}
          :as params} (opts/drop-nil-options params)
         nx (count xs)
         ny (count ys)]
     (when-not (or (and equal-variances? (m/< 2 (m/+ nx ny)) (m/pos? nx) (m/pos? ny))
                   (and (not equal-variances?)
                        (m/> nx 1) (m/> ny 1))) (throw (ex-info "Not enough observations." {:nx nx :ny ny :equal-variances? equal-variances?})))
     (when (and paired? (m/not== nx ny)) (throw (ex-info "Lengths of xs and ys should be equal." {:nx nx :ny ny})))
     (if paired?
       (-> (t-test-one-sample (map m/- xs ys) params)
           (assoc :paired? true))
       (let [{:keys [test-type ^double stat ^double alpha ^double df ^double mu ^double stderr]
              :as res} (test-two-samples-not-paired xs ys params nil)
             pvals (-> (test-pvalue-ci (r/distribution :t {:degrees-of-freedom df}) test-type stat alpha)
                       (update :confidence-interval (partial test-update-ci mu stderr)))]
         (assoc (merge pvals res) :t stat))))))

(def ^{:deprecated "Use [[t-test-two-samples]]"} ttest-two-samples t-test-two-samples)

(defn z-test-two-samples
  "Performs a two-sample Z-test to compare the means of two independent or paired samples.

  This test assesses the null hypothesis that the difference between the population
  means is equal to `mu` (default 0). It assumes either known population standard
  deviations (`:sd`) or large samples, whose own variances, used without `:sd`, are good estimates.

  Parameters:

  - `xs` (seq of numbers): The first sample.
  - `ys` (seq of numbers): The second sample.
  - `params` (map, optional): Options map:
    - `:alpha` (double, default `0.05`): Significance level for the confidence interval. Throws `ex-info` unless it is between 0 and 1.
    - `:sides` (keyword, default `:two-sided`): Specifies the alternative hypothesis.
      - `:two-sided` (default): The true difference in means is not equal to `mu`.
      - `:one-sided-greater`: The true difference in means (`mean(xs) - mean(ys)`) is greater than `mu`.
      - `:one-sided-less`: The true difference in means (`mean(xs) - mean(ys)`) is less than `mu`.
    - `:mu` (double, default `0.0`): The hypothesized difference in means under the null hypothesis.
    - `:paired?` (boolean, default `false`): If `true`, performs a paired Z-test by applying [[z-test-one-sample]] to the differences between paired observations in `xs` and `ys` (requires `xs` and `ys` to have the same length). If `false`, performs a two-sample test assuming independence.
    - `:equal-variances?` (boolean, default `false`): Used only when `paired?` is `false`. If `true`, assumes population variances are equal and calculates a pooled standard error. If `false`, calculates the standard error without assuming equal variances (Welch's approach adapted for Z-test). This affects the standard error calculation but the standard normal distribution is still used for inference. Not used with `:sd`.
    - `:sd` (positive number or a pair, optional): The known standard deviation of both populations, or a pair `[sd-xs sd-ys]`. For `:paired? true` it is a number, the known standard deviation of the differences. Throws `ex-info` for other values.

  Returns a map containing:

  - `:z`: The calculated Z-statistic.
  - `:stat`: Alias for `:z`.
  - `:p-value`: The p-value associated with the Z-statistic and the specified `:sides`.
  - `:confidence-interval`: Confidence interval for the true difference in means.
  - `:estimate`: The observed difference between sample means, `:mu` is not subtracted (`mean(xs) - mean(ys)`).
  - `:n`: Sample sizes as `[count xs, count ys]`.
  - `:nx`: Sample size of `xs`.
  - `:ny`: Sample size of `ys`.
  - `:estimated-mu`: The observed sample means as `[mean xs, mean ys]`.
  - `:mu`: The hypothesized difference under the null hypothesis.
  - `:stderr`: The standard error of the difference between the means.
  - `:alpha`: Significance level used.
  - `:sides`: Alternative hypothesis side used.
  - `:test-type`: Alias for `:sides`.
  - `:paired?`: Boolean indicating if a paired test was performed.
  - `:equal-variances?`: Boolean indicating the assumption used for standard error calculation (if unpaired and without `:sd`).
  - `:sd`: The known standard deviation (if given).

  Each sample needs at least two values, with `:sd` one is enough.

  See also [[t-test-two-samples]] when the population variances are unknown."
  ([xs ys] (z-test-two-samples xs ys {}))
  ([xs ys params]
   (let [{:keys [paired? equal-variances? sd]
          :or {paired? false equal-variances? false}
          :as params} (opts/drop-nil-options params)
         sds (when (and sd (not paired?))
               (let [sds (if (sequential? sd) sd [sd sd])]
                 (if (m/== 2 (count sds)) (mapv known-stddev sds) (known-stddev sd))))
         nx (count xs)
         ny (count ys)]
     (when-not (or (and sd (m/pos? nx) (m/pos? ny))
                   (and equal-variances? (m/< 2 (m/+ nx ny)) (m/pos? nx) (m/pos? ny))
                   (and (not equal-variances?)
                        (m/> nx 1) (m/> ny 1))) (throw (ex-info "Not enough observations." {:nx nx :ny ny :equal-variances? equal-variances?})))
     (when (and paired? (m/not== nx ny)) (throw (ex-info "Lengths of xs and ys should be equal." {:nx nx :ny ny})))
     (if paired?
       (-> (z-test-one-sample (map m/- xs ys) params)
           (assoc :paired? true))
       (let [{:keys [test-type ^double stat ^double alpha ^double mu ^double stderr]
              :as res} (test-two-samples-not-paired xs ys params sds)
             pvals (-> (test-pvalue-ci r/default-normal test-type stat alpha)
                       (update :confidence-interval (partial test-update-ci mu stderr)))]
         (cond-> (-> (merge res pvals)
                     (assoc :z stat)
                     (dissoc :df))
           sds (-> (assoc :sd sd) (dissoc :equal-variances?))))))))
