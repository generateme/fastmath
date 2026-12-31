(ns ^:no-doc fastmath.stats.effect-size
  "Effect sizes and their confidence intervals."
  (:require [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.random :as r]
            [fastmath.vector :as v]
            [fastmath.kernel.density :as kd]
            [fastmath.special :as special]
            [fastmath.stats.noncentral :as noncentral]
            [fastmath.stats.descriptive :refer [mean median median-absolute-deviation stddev sum variance]]
            [fastmath.stats.correlation :refer [pearson-correlation]]
            [fastmath.stats.hypothesis.common :refer [root-around test-options]]
            [fastmath.stats.hypothesis.anova :refer [anova]]
            [fastmath.stats.hypothesis.rank :refer [kruskal-test]])
  (:import [org.apache.commons.math3.stat.regression SimpleRegression]
           [org.apache.commons.math3.analysis.integration RombergIntegrator]
           [org.apache.commons.math3.analysis UnivariateFunction]
           [fastmath.vector Vec2]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

;;

(defn- weighted-variance-average
  ^double [groups]
  (reduce (fn [^double sum xs]
            (m/+ sum (m/* (m/dec (count xs))
                      (variance xs)))) 0.0 groups))

(defn pooled-variance
  "Calculates the pooled variance of several samples, a weighted combination of their individual variances, used when the samples are assumed to share a common (unknown) variance.

  Parameters:

  - `groups` (sequence of sequences of numbers): The independent samples to pool.
  - `method` (keyword): Pooling method. Defaults to `:unbiased`. One of:
    - `:unbiased` (default): each group's variance is weighted by its degrees of freedom `n_i - 1`, then the weighted sum is divided by the total degrees of freedom `sum(n_i) - k`, where `k` is the number of groups. This is the classic unbiased pooled-variance estimator.
    - `:biased`: same weighted sum of variances as `:unbiased`, but divided by the total sample size `sum(n_i)` instead of the total degrees of freedom.
    - `:avg`: plain, unweighted average of the individual group variances, each group contributing equally regardless of its size.

  Returns the pooled variance as a double.

  See also [[pooled-stddev]], [[variance]], [[cohens-d]]."
  (^double [groups] (pooled-variance groups :unbiased))
  (^double [groups method]
   (let [agroups (map m/seq->double-array groups)]
     (case method
       :biased (m// (weighted-variance-average agroups)
                  (sum (map alength agroups)))
       :avg (m// (sum (map variance agroups))
               (count groups))
       (m// (weighted-variance-average agroups)
          (m/- (sum (map alength agroups)) (count groups)))))))

(defn pooled-stddev
  "Calculates the pooled standard deviation of several samples, the square root of [[pooled-variance]].

  Parameters:

  - `groups` (sequence of sequences of numbers): The independent samples to pool.
  - `method` (keyword): Pooling method, see [[pooled-variance]] for details. Defaults to `:unbiased`.

  Returns the pooled standard deviation as a double.

  See also [[pooled-variance]], [[stddev]], [[cohens-d]]."
  (^double [groups] (m/sqrt (pooled-variance groups)))
  (^double [groups method] (m/sqrt (pooled-variance groups method))))

(defn pooled-mad
  "Calculates a pooled, robust measure of scale across several samples, based on the median absolute deviation (MAD) of their pooled residuals.

  Each group is first centered by subtracting its own median, and all the centered groups are then concatenated into a single pooled sample of residuals, whose MAD is computed and scaled by `const`.

  Parameters:

  - `groups` (sequence of sequences of numbers): The independent samples to pool.
  - `const` (double): Scaling constant applied to the MAD of the pooled residuals. Defaults to `1.4826022185056023`, the constant that makes MAD a consistent estimator of the standard deviation for normally distributed data, see [[median-absolute-deviation]].

  Returns the pooled MAD as a double.

  See also [[median-absolute-deviation]], [[pooled-variance]], [[pooled-stddev]]."
  (^double [groups] (pooled-mad groups 1.4826022185056023))
  (^double [groups ^double const]
   (let [Y (mapcat (fn [g] (let [md (median g)]
                             (v/shift g (m/- md)))) groups)]
     (m/* const (median-absolute-deviation Y)))))

;; effect size

(defn cohens-d
  "Calculate Cohen's d effect size between two groups.

  Cohen's d is a standardized measure used to quantify the magnitude of the
  difference between the means of two independent groups. It expresses the mean
  difference in terms of standard deviation units.

  The most common formula for Cohen's d is:

      d = (mean(group1) - mean(group2)) / pooled_stddev

  where `pooled_stddev` is the pooled standard deviation of the two groups,
  calculated under the assumption of equal variances.

  Parameters:

  - `group1` (seq of numbers): The first independent sample.
  - `group2` (seq of numbers): The second independent sample.
  - `method` (optional keyword): Specifies the method for calculating the pooled standard deviation,
    affecting the denominator of the formula. Possible values are `:unbiased` (default),
    `:biased`, or `:avg`. See [[pooled-stddev]] for details on these methods.

  Returns the calculated Cohen's d effect size as a double.

  Interpretation guidelines (approximate for normal distributions):
  - |d| = 0.2: small effect
  - |d| = 0.5: medium effect
  - |d| = 0.8: large effect

  Assumptions:
  - The two samples are independent.
  - Data within each group are approximately normally distributed.
  - The choice of `:method` implies assumptions about equal variances (default `:unbiased` and `:biased` assume equal variances, while `:avg` does not but might be less standard).

  See also [[hedges-g]] (a version bias-corrected for small sample sizes),
  [[glass-delta]] (an alternative effect size measure using the control group standard deviation),
  [[pooled-stddev]]."
  (^double [[group1 group2]] (cohens-d group1 group2))
  (^double [group1 group2] (cohens-d group1 group2 :unbiased))
  (^double [group1 group2 method]
   (let [group1 (m/seq->double-array group1)
         group2 (m/seq->double-array group2)
         diff (m/- (mean group1) (mean group2))]
     (m// diff (pooled-stddev [group1 group2] method)))))

(defn- effect-size-correction
  ^double [^long df]
  (m/- 1.0 (m// 3.0 (m/dec (m/* 4.0 df)))))

(defn cohens-d-corrected
  "Calculates Cohen's d effect size corrected for bias in small sample sizes.

  This function applies a correction factor (derived from the gamma function) to
  Cohen's d ([[cohens-d]]) to provide a less biased estimate of the population
  effect size when sample sizes are small. This corrected measure is sometimes
  referred to as Hedges' g, though this function specifically implements the
  correction applied to Cohen's d.

  The correction factor is `(1 - 3 / (4 * df - 1))` where `df` is the degrees of
  freedom used in the standard Cohen's d calculation.

  Parameters:

  - `group1` (seq of numbers): The first independent sample.
  - `group2` (seq of numbers): The second independent sample.
  - `method` (optional keyword): Specifies the method for calculating the pooled
    standard deviation, affecting the denominator of the formula (passed to
    [[cohens-d]]). Possible values are `:unbiased` (default), `:biased`, or `:avg`.
    See [[pooled-stddev]] for details on these methods.

  Returns the calculated bias-corrected Cohen's d effect size as a double.

  Note: While this function is named `cohens-d-corrected`, Hedges' g (calculated
  by [[hedges-g-corrected]]) also applies a similar small-sample bias correction.
  Differences might exist based on the specific correction formula or degree of
  freedom definition used. This function uses `(count group1) + (count group2) - 2`
  as the degrees of freedom for the correction by default (when `:unbiased` method
  is used for `cohens-d`).

  See also [[cohens-d]], [[hedges-g]], [[hedges-g-corrected]]."
  (^double [[group1 group2]] (cohens-d-corrected group1 group2))
  (^double [group1 group2] (cohens-d-corrected group1 group2 :unbiased))
  (^double [group1 group2 method]
   (m/* (effect-size-correction (long (if (= method :biased)
                                        (m/+ (count group1)
                                             (count group2))
                                        (m/+ (count group1)
                                             (count group2) -2))))
        (cohens-d group1 group2 method))))

(defn hedges-g
  "Calculates Hedges's g effect size for comparing the means of two independent groups.

  Hedges's g is a standardized measure quantifying the magnitude of the difference
  between the means of two independent groups. It is similar to Cohen's d but
  uses the *unbiased* pooled standard deviation in the denominator.

  This implementation calculates g using the unbiased pooled standard deviation as the denominator.

  Parameters:

  - `group1`, `group2` (sequences): The two independent samples directly as arguments.

  Returns the calculated Hedges's g effect size as a double.

  Note: This specific function uses the unbiased pooled standard deviation but does
  *not* apply the small-sample bias correction factor (often denoted as J)
  sometimes associated with Hedges's g. For a bias-corrected version, see [[hedges-g-corrected]].
  This function is equivalent to calling `(cohens-d group1 group2 :unbiased)`.

  See also [[cohens-d]], [[hedges-g-corrected]], [[glass-delta]], [[pooled-stddev]]."
  (^double [[group1 group2]] (hedges-g group1 group2))
  (^double [group1 group2]
   (cohens-d group1 group2 :unbiased)))

(defn hedges-g-corrected
  "Calculates a small-sample bias-corrected effect size for comparing the means
  of two independent groups, often referred to as a form of Hedges's g.

  This function calculates Cohen's d ([[cohens-d]]) using the *unbiased*
  pooled standard deviation (equivalent to [[hedges-g]]), and then applies
  a specific correction factor designed to reduce the bias in the effect size
  estimate for small sample sizes.

  The correction factor applied is `(1 - 3 / (4 * df - 1))`, where `df` is the
  degrees of freedom for the unbiased pooled variance calculation (`n1 + n2 - 2`).
  This corresponds to calling [[cohens-d-corrected]] with the `:unbiased` method
  for pooled standard deviation.

  Parameters:

  - `group1` (seq of numbers): The first independent sample.
  - `group2` (seq of numbers): The second independent sample.

  Returns the calculated bias-corrected effect size as a double.

  Note: This function applies *a* correction factor. For the more
  standard Hedges's g bias correction using the exact gamma function
  based correction factor, see [[hedges-g*]].

  See also [[cohens-d]], [[cohens-d-corrected]], [[hedges-g]], [[hedges-g*]],
  [[pooled-stddev]]."
  (^double [[group1 group2]] (hedges-g-corrected group1 group2))
  (^double [group1 group2]
   (cohens-d-corrected group1 group2 :unbiased)))

(defn hedges-g*
  "Calculates a less biased estimate of Hedges's g effect size for comparing the means of two independent groups, using the exact J bias correction.

  Hedges's g is a standardized measure of the difference between two means. For small sample sizes, the standard Hedges's g (and Cohen's d) can overestimate the true population effect size. This function applies a specific correction factor, often denoted as J, to mitigate this bias.

  The calculation involves:
  1. Calculating the standard Hedges's g (equivalent to [[hedges-g]], which uses the unbiased pooled standard deviation).
  2. Calculating the J correction factor based on the degrees of freedom (`n1 + n2 - 2`) using the gamma function.
  3. Multiplying the standard Hedges's g by the J factor.

  The J factor is calculated as `(Gamma(df/2) / (sqrt(df/2) * Gamma((df-1)/2)))`.

  Parameters:

  - `group1` (seq of numbers): The first independent sample.
  - `group2` (seq of numbers): The second independent sample.

  Returns the calculated bias-corrected Hedges's g effect size as a double.

  This version of Hedges's g is generally preferred over the standard version or Cohen's d when working with small sample sizes, as it provides a more accurate estimate of the population effect size.

  Assumptions:
  - The two samples are independent.
  - Data within each group are approximately normally distributed.
  - Equal variances are assumed for calculating the pooled standard deviation.

  See also [[cohens-d]], [[hedges-g]] (uncorrected), [[hedges-g-corrected]] (another correction method)."
  (^double [[group1 group2]] (hedges-g* group1 group2))
  (^double [group1 group2]
   (let [df (m/+ (count group1) (count group2) -2)
         df2 (m/* 0.5 df)
         j (m/exp (m/- (special/log-gamma df2)
                     (m/log (m/sqrt df2))
                     (special/log-gamma (m/* 0.5 (m/dec df)))))]
     (m/* j (hedges-g group1 group2)))))

(defn glass-delta
  "Calculates Glass's delta (Δ), an effect size measure for the difference
  between two group means, using the standard deviation of the control group.

  Glass's delta is used to quantify the magnitude of the difference between an
  experimental group and a control group, specifically when the control group's
  standard deviation is considered a better estimate of the population
  standard deviation than a pooled variance.

  Parameters:

  - `group1` (seq of numbers): The experimental group.
  - `group2` (seq of numbers): The control group.

  Returns the calculated Glass's delta as a double.

  This measure is less common than [[cohens-d]] or [[hedges-g]] but is preferred
  when the intervention is expected to affect the variance or when group2 (the control)
  is clearly the baseline against which variability should be assessed.

  See also [[cohens-d]], [[hedges-g]]."
  (^double [[group1 group2]] (glass-delta group1 group2))
  (^double [group1 group2]
   (let [group2 (m/seq->double-array group2)]
     (m// (m/- (mean group1) (mean group2)) (stddev group2)))))

(defn means-ratio
  "Calculates the ratio of the mean of `group1` to the mean of `group2`.

  This is a measure of effect size in the 'Ratio Family', comparing the central tendency
  of two groups multiplicatively.

  Parameters:

  - `group1` (seq of numbers): The first independent sample. The mean of this group is the numerator.
  - `group2` (seq of numbers): The second independent sample. The mean of this group is the denominator.
  - `adjusted?` (boolean, optional): If `true`, applies a small-sample bias correction to the ratio.
    Defaults to `false`.

  Returns the calculated ratio of means as a double.

  A value greater than 1 indicates that `group1` has a larger mean than `group2`.
  A value less than 1 indicates `group1` has a smaller mean.
  A value close to 1 indicates similar means.

  The `adjusted?` version attempts to provide a less biased estimate of the population
  mean ratio, particularly for small sample sizes, by incorporating variances into the calculation
  (based on Bickel and Doksum, see also [[means-ratio-corrected]]).

  See also [[means-ratio-corrected]] (which is equivalent to calling this with `adjusted?` set to `true`)."
  (^double [[group1 group2]] (means-ratio group1 group2))
  (^double [group1 group2] (means-ratio group1 group2 false))
  (^double [group1 group2 adjusted?]
   (let [ag1 (m/seq->double-array group1)
         ag2 (m/seq->double-array group2)
         m1 (mean ag1)
         m2 (mean ag2)]
     (if-not adjusted?
       (m// m1 m2)
       (let [v1 (variance ag1)
             v2 (variance ag2)
             n1 (alength ag1)
             n2 (alength ag2)
             J (m/* 0.5 (m/- (m// v1 (m/* n1 m1 m1))
                         (m// v2 (m/* n2 m2 m2))))]
         (m/exp (m/+ (m/- (m/log m1) (m/log m2)) J)))))))

(defn means-ratio-corrected
  "Calculates a bias-corrected ratio of the mean of `group1` to the mean of `group2`.

  This function applies a correction (based on Bickel and Doksum) to the simple
  ratio `mean(group1) / mean(group2)` to reduce bias, particularly for small
  sample sizes.

  It is equivalent to calling `(means-ratio group1 group2 true)`.

  Parameters:

  - `group1` (seq of numbers): The first independent sample. The mean of this group
    is the numerator.
  - `group2` (seq of numbers): The second independent sample. The mean of this group
    is the denominator.

  Returns the calculated bias-corrected ratio of means as a double.

  See also [[means-ratio]] (for the simple, uncorrected ratio)."
  (^double [[group1 group2]] (means-ratio-corrected group1 group2))
  (^double [group1 group2]
   (means-ratio group1 group2 true)))

(defn cliffs-delta
  "Calculates Cliff's Delta (δ), a non-parametric effect size measure for assessing the difference between two groups of ordinal or continuous data.

  Cliff's Delta quantifies the degree of overlap between two distributions. It represents the probability that a randomly chosen value from the first group is greater than a randomly chosen value from the second group, minus the reverse probability.

  Parameters:

  - `group1` (seq of numbers): The first sample.
  - `group2` (seq of numbers): The second sample.

  Returns the calculated Cliff's Delta value as a double.

  Interpretation:

  - A value of +1 indicates complete separation where every value in `group1` is greater than every value in `group2`.
  - A value of -1 indicates complete separation where every value in `group2` is greater than every value in `group1`.
  - A value of 0 indicates complete overlap between the distributions.
  - Values between -1 and 1 indicate varying degrees of overlap. Commonly quoted thresholds, credited to Romano et al. (2006), are: |δ| < 0.147 (negligible), 0.147 ≤ |δ| < 0.33 (small), 0.33 ≤ |δ| < 0.474 (medium), |δ| ≥ 0.474 (large).

  Cliff's Delta is a robust measure, suitable for ordinal data or when assumptions of parametric tests (like normality or equal variances) are violated. It is closely related to the [[wmw-odds]] (Wilcoxon-Mann-Whitney odds) and the [[ameasure]] (Vargha-Delaney A).

  See also [[wmw-odds]], [[ameasure]], [[cohens-d]], [[glass-delta]]."
  (^double [[group1 group2]] (cliffs-delta group1 group2))
  (^double [group1 group2]
   (m// (sum (for [a group1
                 b group2]
             (m/signum (compare a b))))
      (m/* (count group1) (count group2)))))

;;

(defn ameasure
  "Calculates the Vargha-Delaney A measure for two independent samples.

  A non-parametric effect size measure quantifying the probability that a randomly chosen value from the first sample (`group1`) is greater than a randomly chosen value from the second sample (`group2`).

  Parameters:

  - `group1`: The first independent sample.
  - `group2`: The second independent sample.

  Returns the calculated A measure (a double) in the range [0, 1].
  A value of 0.5 indicates stochastic equality (distributions are overlapping). Values > 0.5 mean `group1` tends to be larger; values < 0.5 mean `group2` tends to be larger.

  Related to [[cliffs-delta]] and the Wilcoxon-Mann-Whitney U test statistic.

  See also [[cliffs-delta]], [[wmw-odds]]."
  (^double [[group1 group2]] (ameasure group1 group2))
  (^double [group1 group2]
   (let [m (count group1)
         n (count group2)
         r1 (sum (take m (m/rank1 (concat group1 group2))))]
     (m// (m/- (m/+ r1 r1) (m/* m (m/inc m)))
        (m/* 2.0 m n)))))

(defn wmw-odds
  "Calculates the Wilcoxon-Mann-Whitney odds (often denoted as ψ) for two independent samples.

  This non-parametric effect size measure quantifies the odds that a randomly chosen
  observation from the first group (`group1`) is greater than a randomly chosen
  observation from the second group (`group2`).

  The statistic is directly related to [[cliffs-delta]] (δ): ψ = (1 + δ) / (1 - δ).

  Parameters:

  - `group1` (seq of numbers): The first independent sample.
  - `group2` (seq of numbers): The second independent sample.

  Returns the calculated WMW odds as a double.

  Interpretation:

  - A value greater than 1 indicates that values from `group1` tend to be larger than values from `group2`.
  - A value less than 1 indicates that values from `group1` tend to be smaller than values from `group2`.
  - A value of 1 indicates stochastic equality between the distributions (50/50 odds).

  This measure is robust to violations of normality and is suitable for ordinal data.
  It is closely related to Cliff's Delta (δ) and the Mann-Whitney U test statistic.

  See also [[cliffs-delta]], [[ameasure]]."
  (^double [[group1 group2]] (wmw-odds group1 group2))
  (^double [group1 group2]
   (m/exp (m/logit (m/* 0.5 (m/inc (cliffs-delta group1 group2)))))))

(defn- integrate-kde
  [iterations kde ranges]
  (let [^RombergIntegrator integrator
        (RombergIntegrator. iterations RombergIntegrator/ROMBERG_MAX_ITERATIONS_COUNT)
        
        f (reify UnivariateFunction (value [_ x] (kde x)))]
    (map (fn [[^double mn ^double mx]]
           (.integrate integrator Integer/MAX_VALUE f mn mx)) ranges)))

(defn p-overlap
  "Calculates the overlapping index between the estimated distributions of two samples using Kernel Density Estimation (KDE).

  This function estimates the probability density function (PDF) for `group1` and `group2` using KDE and then calculates the area of overlap between the two estimated PDFs. The area of overlap is the integral of the minimum of the two density functions.

  Parameters:

  - `group1` (seq of numbers): The first sample.
  - `group2` (seq of numbers): The second sample.
  - `opts` (map, optional): Options map for KDE and integration:
    - `:kde` (keyword, default `:gaussian`): The kernel function to use for KDE. See [[fastmath.kernel/kernel-density]] for the kernels.
    - `:bandwidth` (double, optional): The bandwidth for KDE. If omitted, it is automatically estimated.
    - `:min-iterations` (long, default 3): Minimum number of iterations for Romberg integration.
    - `:steps` (long, default 500): Number of steps (subintervals) for numerical integration over the relevant range.

  Returns the calculated overlapping index as a double, representing the area of overlap between the two estimated distributions. A value closer to 1 indicates greater overlap, while a value closer to 0 indicates less overlap.

  This measure quantifies the degree to which two distributions share common values and can be seen as a measure of similarity."
  (^double [[group1 group2]] (p-overlap group1 group2))
  (^double [group1 group2] (p-overlap group1 group2 {}))
  (^double [group1 group2 params]
   (let [{:keys [kde bandwidth ^long min-iterations ^long steps]
          :or {kde :gaussian min-iterations 3 steps 500}} (opts/drop-nil-options params)
         {kde1 :kde ^double h1 :h
          ^double mn1 :mn ^double mx1 :mx} (kd/kernel-density+ kde group1 {:bandwidth bandwidth})
         {kde2 :kde ^double h2 :h
          ^double mn2 :mn ^double mx2 :mx} (kd/kernel-density+ kde group2 {:bandwidth bandwidth})
         h (m/* 2.0 (m/+ h1 h2))
         mn (m/- (m/min mn1 mn2) h)
         mx (m/+ (m/max mx1 mx2) h)
         iters (m/max 2 min-iterations)
         ranges (partition 2 1 (m/slice-range mn mx steps))
         i1 (integrate-kde iters kde1 ranges)
         i2 (integrate-kde iters kde2 ranges)]
     (sum (map m/min i1 i2)))))

;; https://www.psy.gla.ac.uk/~steve/best/effectsize.ppt.pdf

(defn cohens-u1-normal
  "Calculates Cohen's U1, a measure of non-overlap between two distributions assumed to be normal with equal variances.

  Cohen's U1 is the proportion of the combined area of both distributions that is not shared.
  A U1 of 0 means complete overlap (distributions are identical), values close to 1 mean almost no overlap.

  This measure is calculated directly from Cohen's d statistic ([[cohens-d]]) assuming
  normal distributions and equal variances.

  Parameters:

  - `group1` (seq of numbers): The first sample.
  - `group2` (seq of numbers): The second sample.
  - `method` (optional keyword): Specifies the method for calculating the pooled standard deviation
    used in the underlying [[cohens-d]] calculation. Possible values are `:unbiased` (default),
    `:biased`, or `:avg`. See [[pooled-stddev]] for details.
  - `d` (double): A pre-calculated Cohen's d value. If provided, `group1`, `group2`, and `method` are ignored.

  Returns the calculated Cohen's U1 as a double [0, 1].

  Assumptions:
  - Both samples are drawn from normally distributed populations.
  - The populations have equal variances (homoscedasticity).

  See also [[cohens-d]], [[cohens-u2-normal]], [[cohens-u3-normal]], [[p-overlap]] (a non-parametric overlap measure)."
  (^double [group1 group2] (cohens-u1-normal group1 group2 :unbiased))
  (^double [group1 group2 method] (cohens-u1-normal (cohens-d group1 group2 method)))
  (^double [^double d]
   (let [p (r/cdf r/default-normal (m/* 0.5 (m/abs d)))]
     (m// (m/dec (m/* 2.0 p)) p))))

(defn cohens-u2-normal
  "Calculates Cohen's U2, a measure of overlap between two distributions assumed to be normal with equal variances.

  Cohen's U2 quantifies the proportion of scores in the lower-scoring group that are below the point located halfway between the means of the two groups (or equivalently, the proportion of scores in the higher-scoring group that are above this halfway point). This measure is calculated from Cohen's d statistic ([[cohens-d]]) using the standard normal cumulative distribution function ($\\Phi$): $\\Phi(0.5 |d|)$.

  Parameters:

  - `group1` (seq of numbers): The first sample.
  - `group2` (seq of numbers): The second sample.
  - `method` (optional keyword): Specifies the method for calculating the pooled standard deviation used in the underlying [[cohens-d]] calculation. Possible values are `:unbiased` (default), `:biased`, or `:avg`. See [[pooled-stddev]] for details.
  - `d` (double): A pre-calculated Cohen's d value. If provided, `group1`, `group2`, and `method` are ignored.

  Returns the calculated Cohen's U2 as a double. The value is in the range [0.5, 1.0]: 0.5 indicates complete overlap, values closer to 1 indicate less overlap.

  Assumptions:
  - Both samples are drawn from normally distributed populations.
  - The populations have equal variances (homoscedasticity).

  See also [[cohens-d]], [[cohens-u1-normal]], [[cohens-u3-normal]], [[p-overlap]] (a non-parametric overlap measure)."
  (^double [group1 group2] (cohens-u2-normal group1 group2 :unbiased))
  (^double [group1 group2 method] (cohens-u2-normal (cohens-d group1 group2 method)))
  (^double [^double d] (r/cdf r/default-normal (m/* 0.5 (m/abs d)))))

(defn cohens-u3-normal
  "Calculates Cohen's U3, a measure of overlap between two distributions assumed to be normal with equal variances.

  Cohen's U3 quantifies the proportion of scores in the lower-scoring group that fall
  below the mean of the higher-scoring group. It is calculated from Cohen's d statistic
  ([[cohens-d]]) using the standard normal cumulative distribution function ($\\Phi$):
  `U3 = Φ(d)`.

  The measure is asymmetric: `U3(group1, group2)` is not necessarily equal to
  `U3(group2, group1)`. The interpretation depends on which group is considered
  the 'higher-scoring' one based on the sign of d. By convention, the result
  often represents the proportion of the *first* group (`group1`) that is below the
  mean of the *second* group (`group2`) if d is negative, or the proportion of the
  *second* group (`group2`) that is below the mean of the *first* group (`group1`) if d is positive.

  Parameters:

  - `group1` (seq of numbers): The first sample.
  - `group2` (seq of numbers): The second sample.
  - `method` (optional keyword): Specifies the method for calculating the pooled standard deviation
    used in the underlying [[cohens-d]] calculation. Possible values are `:unbiased` (default),
    `:biased`, or `:avg`. See [[pooled-stddev]] for details.
  - `d` (double): A pre-calculated Cohen's d value. If provided, `group1`, `group2`, and `method` are ignored.

  Returns the calculated Cohen's U3 as a double [0.0, 1.0].
  A value close to 0.5 suggests significant overlap. Values closer to 0 or 1 suggest
  less overlap (greater separation between the means).

  Assumptions:
  - Both samples are drawn from normally distributed populations.
  - The populations have equal variances (homoscedasticity).

  See also [[cohens-d]], [[cohens-u1-normal]], [[cohens-u2-normal]], [[p-overlap]] (a non-parametric overlap measure)."
  (^double [group1 group2] (cohens-u3-normal group1 group2 :unbiased))
  (^double [group1 group2 method] (cohens-u3-normal (cohens-d group1 group2 method)))
  (^double [^double d] (r/cdf r/default-normal d)))

(defn- empirical-cumulative-breakpoints
  "Ascending cumulative-probability breakpoints of `data`'s empirical distribution:
  the p-values at which a `:real-discrete-distribution` step-function icdf built
  from `data` jumps to its next value. Used by [[cohens-u2]] to search its
  piecewise-constant objective exactly."
  [data]
  (let [n (count data)
        freqs (frequencies data)]
    (->> (sort (keys freqs))
         (reductions (fn [^double acc v] (m/+ acc (m// (double (freqs v)) n))) 0.0)
         (rest))))

(defn cohens-u2
  "Calculates a measure of overlap between two samples, referred to as Cohen's U2.

  This function quantifies the degree to which the distributions of `group1` and `group2` overlap. It is the proportion of one group that exceeds the same proportion of the other group. A value of 0.5 indicates complete overlap (distributions are identical), higher values indicate less overlap.

  The measure is symmetric, meaning `(cohens-u2 group1 group2)` is equal to `(cohens-u2 group2 group1)`.

  This is a non-parametric measure, suitable for any data samples, and does not assume normality, unlike [[cohens-u2-normal]].

  Parameters:

  - `group1`, `group2` (sequences): The two samples directly as arguments.

  Returns the calculated Cohen's U2 value as a double. The value ranges from 0.5 to 1. The highest value is reached by fully separated samples and is a bit lower than 1, e.g. `1 - 1/n` for two samples of size `n`.

  Implementation note: the underlying objective (a function of the two samples'
  empirical, step-function quantiles) is piecewise-constant with jumps only at
  each sample's empirical cumulative-probability breakpoints, so it is generally
  non-unimodal. The true global minimum is found by an exact search over that
  finite breakpoint set, rather than by a continuous bracketing optimizer (which
  can converge to a non-global local minimum on this kind of objective)."
  (^double [[group1 group2]] (cohens-u2 group1 group2))
  (^double [group1 group2]
   (let [g1 (r/distribution :real-discrete-distribution {:data group1})
         g2 (r/distribution :real-discrete-distribution {:data group2})
         target-fn (fn [^double p]
                     (let [p (m/constrain p 4.9E-324 0.9999999999999999)
                           p- (m/- 1.0 p)
                           q1 (Vec2. (r/icdf g1 p) (r/icdf g1 p-))
                           q2 (Vec2. (r/icdf g2 p-) (r/icdf g2 p))]
                       (-> (v/sub q1 q2) v/abs v/mn)))
         bp1 (empirical-cumulative-breakpoints group1)
         bp2 (empirical-cumulative-breakpoints group2)
         interior (->> (concat bp1 bp2
                                (map (fn [^double p] (m/- 1.0 p)) bp1)
                                (map (fn [^double p] (m/- 1.0 p)) bp2))
                       (filter (fn [^double p] (m/< 0.5 p 1.0)))
                       (sort)
                       ;; merge near-duplicate breakpoints (the same rational
                       ;; value computed via different arithmetic paths, e.g.
                       ;; k/n directly vs 1-((n-k)/n), can differ by 1 ULP):
                       ;; two breakpoints closer than this are the same jump.
                       (reduce (fn [acc ^double p]
                                 (if (and (seq acc) (m/< (m/- p ^double (peek acc)) 1.0e-9))
                                   acc
                                   (conj acc p)))
                               []))
         ;; `edges` are the p-values where the objective's value can change;
         ;; each consecutive pair delimits a shelf [edges[i], edges[i+1]) on
         ;; which the objective is constant.
         edges (vec (concat [0.5] interior [1.0]))
         ;; [left-edge, value-at-shelf] for every shelf: the value is sampled
         ;; at the shelf's *midpoint* (never exactly on a jump boundary,
         ;; avoiding floating-point ambiguity about which side of a jump a
         ;; boundary value itself falls on) but the *left edge* is what gets
         ;; reported, so that e.g. two identical/fully-overlapping samples
         ;; -- whose minimal shelf always starts exactly at p=0.5 -- report
         ;; the canonical `u2 = 0.5`.
         shelf-values (map (fn [[^double a ^double b]]
                              [a (target-fn (m/* 0.5 (m/+ a b)))])
                            (partition 2 1 edges))
         ;; Two of the objective's four icdf lookups are taken at `p` directly
         ;; (non-decreasing in p: each of their own breakpoints starts a new,
         ;; genuinely constant right-open shelf), but the other two are taken
         ;; at `1-p` (non-*increasing* in p: each of *their* breakpoints, once
         ;; reflected into p-space, only holds its value up to and including
         ;; that point, not after). Whenever a direct breakpoint coincides
         ;; with a reflected one at the same p (always true at p=0.5, since
         ;; that is where p and 1-p coincide; also possible at any interior
         ;; edge where one sample's breakpoint exactly equals 1 minus
         ;; another's), the objective has an isolated single point whose
         ;; value differs from *both* neighboring shelves -- invisible to
         ;; shelf-midpoint sampling. Evaluating `target-fn` directly at every
         ;; edge (exact, since each edge is one of the underlying cumulative
         ;; probabilities themselves -- no separate rounding is introduced by
         ;; evaluating it) finds these.
         shelf-values (concat shelf-values (map (fn [^double p] [p (target-fn p)]) edges))]
     ;; Ties are broken toward the smallest p (shelf-midpoint and direct-edge
     ;; candidates are each ascending on their own, but their concatenation
     ;; is not, so tie-breaking is done explicitly rather than by encounter
     ;; order).
     (first (reduce (fn [[^double best-p ^double best-v :as best] [^double p ^double v :as cur]]
                       (cond
                         (m/< v best-v) cur
                         (and (m/== v best-v) (m/< p best-p)) cur
                         :else best))
                     shelf-values)))))

(defn cohens-u1
  "Calculates a non-parametric measure of difference or separation between two samples.

  This function computes a value derived from [[cohens-u2]], which internally
  quantifies a minimal difference between corresponding quantiles of the two
  empirical distributions.

  Parameters:

  - `group1` (seq of numbers): The first sample.
  - `group2` (seq of numbers): The second sample.

  Returns the calculated measure as a double, in the range [0, 1] (since
  [[cohens-u2]] itself is restricted to [0.5, 1]).

  Interpretation:

  - A value of 0 indicates maximum overlap (the two distributions are identical).
  - Higher values indicate a greater separation. The highest value is reached by fully separated samples
    and is a bit lower than 1, e.g. `(n-2)/(n-1)` for two samples of size `n`.

  This measure is symmetric, meaning the order of `group1` and `group2` does not
  affect the result. It is a non-parametric measure applicable to any data samples.

  See also [[cohens-u2]] (the measure this calculation is based on),
  [[cohens-u3]] (related non-parametric measure), [[cohens-u1-normal]]
  (the version applicable to normal data)."
  (^double [[group1 group2]] (cohens-u1 group1 group2))
  (^double [group1 group2]
   (let [u2 (cohens-u2 group1 group2)]
     (m// (m/dec (m/* 2.0 u2)) u2))))

(defn cohens-u3
  "Calculates Cohen's U3 for two samples.

  In this implementation, Cohen's U3 is defined as the proportion of values
  in the second sample (`group2`) that are less than the median of the first
  sample (`group1`).

  Parameters:

  - `group1` (seq of numbers): The first sample. The median of this sample is used as the threshold.
  - `group2` (seq of numbers): The second sample. Values from this sample are counted if they fall below the median of `group1`.
  - `estimation-strategy` (optional keyword): The strategy used to estimate the median of `group1`.
    Defaults to `:legacy`. See [[median]] or [[quantile]] for available strategies
    (e.g., `:r1` through `:r9`).

  Returns the calculated proportion as a double between 0.0 and 1.0.

  Interpretation:

  - A value close to 0 means most values in `group2` are greater than or equal to the median of `group1`.
  - A value close to 0.5 means approximately half the values in `group2` are below the median of `group1`.
  - A value close to 1 means most values in `group2` are less than the median of `group1`.

  Note: This measure is **not symmetric**. `(cohens-u3 group1 group2)` is generally
  not equal to `(cohens-u3 group2 group1)`.

  This is a non-parametric measure, suitable for any data samples, and does not
  assume normality, unlike [[cohens-u3-normal]].

  See also [[cohens-u3-normal]] (the version applicable to normal data), [[cohens-u2]]
  (a related symmetric non-parametric measure), [[median]], [[quantile]]."
  (^double [[group1 group2]] (cohens-u3 group1 group2))
  (^double [group1 group2] (cohens-u3 group1 group2 :legacy))
  (^double [group1 group2 estimation-strategy]
   (let [m (median group1 estimation-strategy)]
     (m// (count (filter (fn [^double v] (m/< v m)) group2)) (double (count group2))))))

;;

(defn pearson-r
  "Calculates the Pearson `r` correlation coefficient between two sequences.

  This function is an alias for [[pearson-correlation]].

  See [[pearson-correlation]] for detailed documentation, parameters, and usage examples."
  (^double [[group1 group2]] (pearson-r group1 group2))
  (^double [group1 group2]
   (pearson-correlation group1 group2)))

(defn r2-determination
  "Calculates the Coefficient of Determination ($R^2$) between two sequences.

  This function computes the square of the Pearson product-moment correlation
  coefficient ([[pearson-correlation]]) between `group1` and `group2`.

  $R^2$ measures the proportion of the variance in one variable that is predictable
  from the other variable in a linear relationship. For a simple linear regression
  with one independent variable, this value is equivalent to the $R^2$ calculated
  from the Residual Sum of Squares (RSS) and Total Sum of Squares (TSS).

  Parameters:

  - `group1` (seq of numbers): The first sequence.
  - `group2` (seq of numbers): The second sequence.

  Both sequences must have the same length.

  Returns the calculated $R^2$ value (a double between 0.0 and 1.0) as a double.
  Returns `NaN` if the Pearson correlation cannot be calculated (e.g., one sequence is constant).

  See also [[r2]] (for general $R^2$ and adjusted $R^2$), [[pearson-correlation]]."
  (^double [[group1 group2]] (r2-determination group1 group2))
  (^double [group1 group2]
   (m/sq (pearson-correlation group1 group2))))

(defn- local-linear-regression
  ^SimpleRegression [group1 group2]
  (let [lm (SimpleRegression. true)]
    (.addData lm (m/seq->double-double-array (map vector group1 group2)))
    (.regress lm)
    lm))

(defn eta-sq
  "Calculates a measure of association between two sequences, named `eta-sq` (Eta-squared).

  *Note*: The current implementation calculates the R-squared coefficient of determination from a simple linear regression where the first input sequence (`group1`) is treated as the dependent variable and the second (`group2`) as the independent variable. In this context, it quantifies the proportion of the variance in `group1` that is linearly predictable from `group2`.

  Parameters:

  - `group1` (seq of numbers): The first sequence (treated as dependent variable).
  - `group2` (seq of numbers): The second sequence (treated as independent variable).

  Returns the calculated R-squared value as a double [0.0, 1.0].

  Interpretation:

  - 0.0 indicates that `group2` explains none of the variance in `group1` linearly.
  - 1.0 indicates that `group2` linearly explains all the variance in `group1`.

  While Eta-squared ($\\eta^2$) is commonly used in ANOVA to quantify the proportion of variance in a dependent variable explained by group membership, this function's calculation method differs from the standard ANOVA $\\eta^2$ unless `group2` explicitly represents numeric codes for two groups.

  See also [[r2-determination]] (which is equivalent to this function), [[pearson-correlation]], [[omega-sq]], [[epsilon-sq]], [[one-way-anova-test]]."
  (^double [[group1 group2]] (eta-sq group1 group2))
  (^double [group1 group2]
   (.getRSquare (local-linear-regression group1 group2))))

(defn omega-sq
  "Calculates Omega squared (ω²), an effect size measure for the simple linear regression of `group1` on `group2`.

  Omega squared estimates the proportion of variance in the dependent variable (`group1`) that is accounted for by the independent variable (`group2`) in the population. It is considered a less biased alternative to [[r2-determination]].

  Parameters:

  - `group1` (seq of numbers): The dependent variable.
  - `group2` (seq of numbers): The independent variable. Must have the same length as `group1`.
  - `degrees-of-freedom` (double, optional): The degrees of freedom for the regression model. Defaults to 1.0, which is standard for simple linear regression and used in the 2-arity version. Providing a different value allows calculating ω² for cases with multiple predictors if the sums of squares are computed for the overall model.

  Returns the calculated Omega squared value as a double. The value typically ranges from 0.0 to 1.0.

  Interpretation:

  - 0.0 indicates that `group2` explains none of the variance in `group1` in the population.
  - 1.0 indicates that `group2` perfectly explains the variance in `group1` in the population.

  Note: While often presented in the context of ANOVA, this implementation applies the formula to the sums of squares obtained from a simple linear regression between the two sequences. The 3-arity version allows specifying a custom degrees of freedom for regression, which might be relevant for calculating overall $\\omega^2$ in multiple regression contexts (where `degrees-of-freedom` would be the number of predictors).

  See also [[eta-sq]] (Eta-squared, often based on $R^2$), [[epsilon-sq]] (another adjusted R²-like measure), [[r2-determination]] (R-squared)."
  (^double [[group1 group2]] (omega-sq group1 group2))
  (^double [group1 group2]
   (let [lm (local-linear-regression group1 group2)
         mse (.getMeanSquareError lm)]
     (m// (m/- (.getRegressionSumSquares lm) mse)
        (m/+ (.getTotalSumSquares lm) mse))))
  (^double [group1 group2 ^double degrees-of-freedom]
   (let [lm (local-linear-regression group1 group2)
         mse (.getMeanSquareError lm)]
     (m// (m/- (.getRegressionSumSquares lm) (m/* degrees-of-freedom mse))
        (m/+ (.getTotalSumSquares lm) mse)))))

(defn epsilon-sq
  "Calculates Epsilon squared (ε²), an effect size measure for the simple linear regression of `group1` on `group2`.

  Epsilon squared estimates the proportion of variance in the dependent variable (`group1`)
  that is accounted for by the independent variable (`group2`) in the population. It is
  considered a less biased alternative to the sample R-squared ([[r2-determination]]).

  The calculation is based on the sums of squares from the simple linear regression of
  `group1` on `group2`.

  Parameters:

  - `group1` (seq of numbers): The dependent variable.
  - `group2` (seq of numbers): The independent variable. Must have the same length as `group1`.

  Returns the calculated Epsilon squared value as a double. The value typically ranges
  from 0.0 to 1.0.

  Interpretation:

  - 0.0 indicates that `group2` explains none of the variance in `group1` in the population.
  - 1.0 indicates that `group2` perfectly explains the variance in `group1` in the population.

  Note: While often presented in the context of ANOVA, this implementation applies the
  formula to the sums of squares obtained from a simple linear regression between the
  two sequences.

  See also [[eta-sq]] (Eta-squared, often based on $R^2$), [[omega-sq]] (another adjusted
  R²-like measure), [[r2-determination]] (R-squared)."
  (^double [[group1 group2]] (epsilon-sq group1 group2))
  (^double [group1 group2]
   (let [lm (local-linear-regression group1 group2)]
     (m// (m/- (.getRegressionSumSquares lm) (.getMeanSquareError lm))
        (.getTotalSumSquares lm)))))

(defn cohens-f2
  "Calculates Cohen's f², a measure of effect size often used in ANOVA or regression.

  Cohen's f² quantifies the magnitude of the effect of an independent variable or set
  of predictors on a dependent variable, expressed as the ratio of the variance
  explained by the effect to the unexplained variance.

  This function allows calculating f² using different measures for the 'Proportion of Variance Explained',
  specified by the `type` parameter:

  - `:eta` (default): Uses [[eta-sq]] (Eta-squared), which in this implementation is
    equivalent to the sample $R^2$ from a linear regression of `group1` on `group2`.
    This is a measure of the proportion of variance explained in the sample.
  - `:omega`: Uses [[omega-sq]] (Omega-squared), a less biased estimate of the
    proportion of variance explained in the population.
  - `:epsilon`: Uses [[epsilon-sq]] (Epsilon-squared), another less biased estimate
    of the proportion of variance explained in the population, similar to adjusted $R^2$.
  - Any function: A function accepting `group1` and `group2` and returning a double representing the proportion of variance explained.

  Parameters:

  - `group1` (seq of numbers): The dependent variable.
  - `group2` (seq of numbers): The independent variable (or predictor). Must have the same length as `group1`.
  - `type` (keyword, optional): Specifies the measure of 'Proportion of Variance Explained' to use (`:eta`, `:omega`, `:epsilon` or any function). Defaults to `:eta`.

  Returns the calculated Cohen's f² effect size as a double. Values range from 0 upwards.

  Interpretation Guidelines (approximate, often used for F-tests in ANOVA/regression):
  - $f^2 = 0.02$: small effect
  - $f^2 = 0.15$: medium effect
  - $f^2 = 0.35$: large effect

  See also [[cohens-f]], [[eta-sq]], [[omega-sq]], [[epsilon-sq]]."
  (^double [[group1 group2]] (cohens-f2 group1 group2))
  (^double [group1 group2] (cohens-f2 group1 group2 :eta))
  (^double [group1 group2 type]
   (let [f (if (keyword? type) (case type
                                 :omega omega-sq
                                 :epsilon epsilon-sq
                                 eta-sq)
               type)
         v (double (f group1 group2))]
     (m// v (m/- 1.0 v)))))

(defn cohens-f
  "Calculates Cohen's f, a measure of effect size derived as the square root of Cohen's f² ([[cohens-f2]]).

  Cohen's f is a standardized measure quantifying the magnitude of an effect,
  often used in the context of ANOVA or regression. It is the square root of
  the ratio of the variance explained by the effect to the unexplained variance.

  Parameters:

  - `group1` (seq of numbers): The dependent variable.
  - `group2` (seq of numbers): The independent variable (or predictor). Must have the same length as `group1`.
  - `type` (keyword, optional): Specifies the measure of 'Proportion of Variance Explained'
    used in the underlying [[cohens-f2]] calculation. Defaults to `:eta`.
    - `:eta` (default): Uses Eta-squared (sample R²), a measure of variance explained in the sample.
    - `:omega`: Uses Omega-squared, a less biased estimate of variance explained in the population.
    - `:epsilon`: Uses Epsilon-squared, another less biased estimate of variance explained in the population.
    - Any function: A function accepting `group1` and `group2` and returning a double representing the proportion of variance explained.

  Returns the calculated Cohen's f effect size as a double. Values range from 0 upwards.

  Interpretation:

  - Values are positive. Larger values indicate a stronger effect (more variance in `group1` explained by `group2`).
  - Cohen's guidelines for interpreting the magnitude of f² (and by extension, f) are:
    - $f = 0.10$ (approx. $f^2 = 0.01$): small effect
    - $f = 0.25$ (approx. $f^2 = 0.0625$): medium effect
    - $f = 0.40$ (approx. $f^2 = 0.16$): large effect
    (Note: Guidelines are often quoted for f², interpret f as $\\sqrt{f^2}$)

  See also [[cohens-f2]], [[eta-sq]], [[omega-sq]], [[epsilon-sq]]."
  (^double [[group1 group2]] (cohens-f group1 group2))
  (^double [group1 group2] (cohens-f group1 group2 :eta))
  (^double [group1 group2 type] (m/sqrt (cohens-f2 group1 group2 type))))

(defn anova-eta-sq
  "Calculates Eta-squared (η²), the correlation ratio effect size for a one-way ANOVA design.

  Eta-squared is the classical correlation ratio: the proportion of the total variance in the (numeric) dependent variable that is accounted for by group membership (the categorical independent variable). Unlike [[eta-sq]] (which fits a straight-line regression between two numeric sequences), this function treats `xss` as a genuine grouping of observations, exactly as used by [[one-way-anova-test]] and [[kruskal-test]], so it correctly captures non-linear (arbitrary group-mean) relationships between the grouping variable and the outcome.

  Parameters:

  - `xss` (sequence of sequences): A collection where each element is a sequence representing a group of observations.

  Returns the calculated Eta-squared value as a double, always within `[0.0, 1.0]`.

  Interpretation:

  - `0.0` indicates that group membership explains none of the variance in the outcome.
  - `1.0` indicates that group membership explains all of the variance in the outcome (all within-group variance is zero).

  Eta-squared is a sample-based estimate and tends to overestimate the population effect size, especially with small samples or many groups; [[anova-omega-sq]] and [[anova-epsilon-sq]] provide less biased alternatives.

  See also [[anova-omega-sq]], [[anova-epsilon-sq]], [[anova-cohens-f2]], [[anova-cohens-f]], [[one-way-anova-test]], [[rank-eta-sq]] (rank-based analogue), [[eta-sq]] (pairwise regression-based measure with a similar name but different design)."
  ^double [xss]
  (let [{:keys [^double SSt ^double SSe]} (anova xss)]
    (m// SSt (m/+ SSt SSe))))

(defn anova-omega-sq
  "Calculates Omega-squared (ω²), a less biased effect size for a one-way ANOVA design.

  Omega-squared estimates the proportion of variance in the (numeric) dependent variable that is accounted for by group membership (the categorical independent variable) in the population, correcting for the upward bias of [[anova-eta-sq]]. It plays the same role for genuinely grouped (categorical) data as [[omega-sq]] does for a pair of numeric sequences related by simple linear regression.

  Parameters:

  - `xss` (sequence of sequences): A collection where each element is a sequence representing a group of observations, as used in [[one-way-anova-test]].

  Returns the calculated Omega-squared value as a double, within `[0.0, 1.0]`. Following common convention (e.g. R's `effectsize` package), a theoretically-possible negative estimate (which can occur when the true effect is close to zero) is clamped to `0.0`.

  See also [[anova-eta-sq]], [[anova-epsilon-sq]], [[anova-cohens-f2]], [[anova-cohens-f]], [[one-way-anova-test]], [[omega-sq]] (pairwise regression-based measure with a similar name but different design)."
  ^double [xss]
  (let [{:keys [^double SSt ^double SSe ^long DFt ^double MSe]} (anova xss)]
    (m/max 0.0 (m// (m/- SSt (m/* DFt MSe))
                    (m/+ SSt SSe MSe)))))

(defn anova-epsilon-sq
  "Calculates Epsilon-squared (ε²), a less biased effect size for a one-way ANOVA design.

  Epsilon-squared estimates the proportion of variance in the (numeric) dependent variable that is accounted for by group membership (the categorical independent variable) in the population, correcting for the upward bias of [[anova-eta-sq]]. It plays the same role for genuinely grouped (categorical) data as [[epsilon-sq]] does for a pair of numeric sequences related by simple linear regression.

  Parameters:

  - `xss` (sequence of sequences): A collection where each element is a sequence representing a group of observations, as used in [[one-way-anova-test]].

  Returns the calculated Epsilon-squared value as a double, within `[0.0, 1.0]`. Following common convention (e.g. R's `effectsize` package), a theoretically-possible negative estimate (which can occur when the true effect is close to zero) is clamped to `0.0`.

  See also [[anova-eta-sq]], [[anova-omega-sq]], [[anova-cohens-f2]], [[anova-cohens-f]], [[one-way-anova-test]], [[epsilon-sq]] (pairwise regression-based measure with a similar name but different design), [[rank-epsilon-sq]] (rank-based analogue)."
  ^double [xss]
  (let [{:keys [^double SSt ^double SSe ^long DFt ^double MSe]} (anova xss)]
    (m/max 0.0 (m// (m/- SSt (m/* DFt MSe))
                    (m/+ SSt SSe)))))

(defn anova-cohens-f2
  "Calculates Cohen's f², a measure of effect size for a one-way ANOVA design.

  Cohen's f² quantifies the magnitude of the effect of group membership on the (numeric) dependent variable, expressed as the ratio of the variance explained by the effect to the unexplained variance. It is the multi-group, categorical-predictor counterpart of [[cohens-f2]].

  This function allows calculating f² using different measures for the 'Proportion of Variance Explained', specified by the `type` parameter:

  - `:eta` (default): Uses [[anova-eta-sq]] (Eta-squared / correlation ratio), a measure of the proportion of variance explained in the sample.
  - `:omega`: Uses [[anova-omega-sq]] (Omega-squared), a less biased estimate of the proportion of variance explained in the population.
  - `:epsilon`: Uses [[anova-epsilon-sq]] (Epsilon-squared), another less biased estimate of the proportion of variance explained in the population.
  - Any function: A function accepting `xss` and returning a double representing the proportion of variance explained.

  Parameters:

  - `xss` (sequence of sequences): A collection where each element is a sequence representing a group of observations, as used in [[one-way-anova-test]].
  - `type` (keyword or function, optional): Specifies the measure of 'Proportion of Variance Explained' to use (`:eta`, `:omega`, `:epsilon` or any function). Defaults to `:eta`.

  Returns the calculated Cohen's f² effect size as a double. Values range from `0.0` upwards.

  Interpretation Guidelines (approximate, often used for F-tests in ANOVA):
  - $f^2 = 0.02$: small effect
  - $f^2 = 0.15$: medium effect
  - $f^2 = 0.35$: large effect

  See also [[anova-cohens-f]], [[anova-eta-sq]], [[anova-omega-sq]], [[anova-epsilon-sq]], [[cohens-f2]]."
  (^double [xss] (anova-cohens-f2 xss :eta))
  (^double [xss type]
   (let [f (if (keyword? type) (case type
                                 :omega anova-omega-sq
                                 :epsilon anova-epsilon-sq
                                 anova-eta-sq)
               type)
         v (double (f xss))]
     (m// v (m/- 1.0 v)))))

(defn anova-cohens-f
  "Calculates Cohen's f, a measure of effect size derived as the square root of Cohen's f² ([[anova-cohens-f2]]) for a one-way ANOVA design.

  Cohen's f is a standardized measure quantifying the magnitude of the effect of group membership on the (numeric) dependent variable. It is the multi-group, categorical-predictor counterpart of [[cohens-f]].

  Parameters:

  - `xss` (sequence of sequences): A collection where each element is a sequence representing a group of observations, as used in [[one-way-anova-test]].
  - `type` (keyword or function, optional): Specifies the measure of 'Proportion of Variance Explained' used in the underlying [[anova-cohens-f2]] calculation. Defaults to `:eta`.
    - `:eta` (default): Uses Eta-squared (correlation ratio), a measure of variance explained in the sample.
    - `:omega`: Uses Omega-squared, a less biased estimate of variance explained in the population.
    - `:epsilon`: Uses Epsilon-squared, another less biased estimate of variance explained in the population.
    - Any function: A function accepting `xss` and returning a double representing the proportion of variance explained.

  Returns the calculated Cohen's f effect size as a double. Values range from `0.0` upwards.

  Interpretation:

  - Cohen's guidelines for interpreting the magnitude of f² (and by extension, f) are:
    - $f = 0.10$ (approx. $f^2 = 0.01$): small effect
    - $f = 0.25$ (approx. $f^2 = 0.0625$): medium effect
    - $f = 0.40$ (approx. $f^2 = 0.16$): large effect
    (Note: Guidelines are often quoted for f², interpret f as $\\sqrt{f^2}$)

  See also [[anova-cohens-f2]], [[anova-eta-sq]], [[anova-omega-sq]], [[anova-epsilon-sq]], [[cohens-f]]."
  (^double [xss] (anova-cohens-f xss :eta))
  (^double [xss type] (m/sqrt (anova-cohens-f2 xss type))))

(defn cohens-q
  "Compares two correlation coefficients by calculating the difference between their Fisher z-transformations.

  The Fisher z-transformation (`atanh`) of a correlation coefficient `r` helps normalize the sampling distribution of correlation coefficients. The difference between two z'-transformed correlations is often used as a test statistic.

  The function supports comparing correlations in different scenarios via its arities:

  - `(cohens-q r1 r2)`: Calculates the difference between the Fisher z-transformations of two correlation values `r1` and `r2` provided directly. This is typically used when comparing two *independent* correlation coefficients (e.g., correlations from two separate studies). Returns `atanh(r1) - atanh(r2)`.
    - `r1`, `r2` (double): Correlation coefficient values (-1.0 to 1.0).

  - `(cohens-q group1 group2a group2b)`: Calculates the difference between the correlation of `group1` with `group2a` and the correlation of `group1` with `group2b`. This is commonly used for comparing *dependent* correlations (where `group1` is a common variable). Calculates `atanh(pearson-correlation(group1, group2a)) - atanh(pearson-correlation(group1, group2b))`.
    - `group1`, `group2a`, `group2b` (sequences): Data sequences from which Pearson correlations are computed.

  - `(cohens-q group1a group2a group1b group2b)`: Calculates the difference between the correlation of `group1a` with `group2a` and the correlation of `group1b` with `group2b`. This is typically used for comparing two *independent* correlations obtained from two distinct pairs of variables (all four sequences are independent). Calculates `atanh(pearson-correlation(group1a, group2a)) - atanh(pearson-correlation(group1b, group2b))`.
    - `group1a`, `group2a`, `group1b`, `group2b` (sequences): Data sequences from which Pearson correlations are computed.

  Returns the difference between the Fisher z-transformed correlation values as a double.

  Note: For comparing dependent correlations (3-arity case), standard statistical tests (e.g., Steiger's test) are more complex than a simple difference of z-transforms and involve the correlation between `group2a` and `group2b`. This function provides the basic difference value."
  (^double [^double r1 ^double r2]
   (m/- (m/atanh r1) (m/atanh r2)))
  (^double [group1 group2a group2b]
   (cohens-q (pearson-correlation group1 group2a)
             (pearson-correlation group1 group2b)))
  (^double [group1a group2a group1b group2b]
   (cohens-q (pearson-correlation group1a group2a)
             (pearson-correlation group1b group2b))))

(defn rank-eta-sq
  "Calculates the Rank Eta-squared (η²), an effect size measure for the Kruskal-Wallis H-test.

  Rank Eta-squared is a non-parametric measure quantifying the proportion of the
  total variability (based on ranks) in the dependent variable that is associated
  with group membership (the independent variable). It is analogous to Eta-squared
  in one-way ANOVA but used for the rank-based Kruskal-Wallis test.

  The statistic is calculated based on the Kruskal-Wallis H statistic, the number
  of groups (`k`), and the total number of observations (`n`).

  Parameters:

  - `xss` (sequence of sequences): A collection where each element is a sequence
    representing a group of observations, as used in [[kruskal-test]].

  Returns the calculated Rank Eta-squared value as a double, ranging from 0 to 1.

  Interpretation:
  - A value of 0 indicates no difference in the distributions across groups (all variability is within groups).
  - A value closer to 1 indicates that a large proportion of the variability is
    due to differences between group ranks.

  Rank Eta-squared is a useful supplement to the Kruskal-Wallis test, providing a
  measure of the magnitude of the group effect that is not sensitive to assumptions
  about the data distribution shape (beyond having similar shapes for valid
  interpretation of the Kruskal-Wallis test itself).

  See also [[kruskal-test]], [[rank-epsilon-sq]] (another rank-based effect size)."
  ^double [xss]
  (let [{:keys [^double stat ^long k ^long n]} (kruskal-test xss)]
    (m/max 0.0 (m// (m/inc (m/- stat k))
                    (m/- n k)))))

(defn rank-epsilon-sq
  "Calculates Rank Epsilon-squared (ε²), a measure of effect size for the Kruskal-Wallis H-test.

  Rank Epsilon-squared is a non-parametric measure quantifying the proportion of the
  total variability (based on ranks) in the dependent variable that is associated
  with group membership (the independent variable). It is analogous to Eta-squared
  or Epsilon-squared in one-way ANOVA but used for the rank-based Kruskal-Wallis test.

  This function calculates Epsilon-squared based on the Kruskal-Wallis H statistic (`H`)
  and the total number of observations (`n`) across all groups.

  Parameters:

  - `xss` (sequence of sequences): A collection where each element is a sequence
    representing a group of observations, as used in [[kruskal-test]].

  Returns the calculated Rank Epsilon-squared value as a double, ranging from 0 to 1.

  Interpretation:

  - A value of 0 indicates no difference in the distributions across groups.
  - A value closer to 1 indicates that a large proportion of the variability is
    due to differences between group ranks.

  Rank Epsilon-squared is a useful supplement to the Kruskal-Wallis test, providing a
  measure of the magnitude of the group effect that is not sensitive to assumptions
  about the data distribution shape (beyond having similar shapes for valid
  interpretation of the Kruskal-Wallis test itself).

  See also [[kruskal-test]], [[rank-eta-sq]] (another rank-based effect size)."
  ^double [xss]
  (let [{:keys [^double stat ^long n]} (kruskal-test xss)]
    (m// stat (m// (m/dec (m/* n n)) (m/inc n)))))

;; confidence intervals of effect sizes

(defn cohens-d-ci
  "Calculates the confidence interval of Cohen's d for two independent groups, together with d itself.

  Uses the noncentral t distribution. It assumes normal data with equal variances.

  Parameters:

  - `group1`, `group2` (sequences of numbers): The groups, also as one pair `[group1 group2]`.
  - `params` (map, optional):
    - `:alpha` (double, default `0.05`): Significance level. Throws `ex-info` unless it is between 0 and 1.

  Returns a vector `[lower-bound upper-bound d]`, `d` is the value of [[cohens-d]]. The bounds are `NaN` when `d` is not finite.

  See also [[cohens-d]], [[anova-eta-sq-ci]], [[t-test-two-samples]], [[power-analysis]]."
  ([[group1 group2]] (cohens-d-ci group1 group2 {}))
  ([group1 group2] (cohens-d-ci group1 group2 {}))
  ([group1 group2 params]
   (let [{:keys [^double alpha]} (test-options params)
         n1 (count group1)
         n2 (count group2)
         d (cohens-d group1 group2)
         scale (m/sqrt (m/+ (m// 1.0 n1) (m// 1.0 n2)))
         t (m// d scale)
         bound (fn [^double tail]
                 (if (m/valid-double? t)
                   (m/* scale (root-around (fn [ncp] (noncentral/t-upper-tail t (m/- (m/+ n1 n2) 2) ncp)) t tail))
                   ##NaN))]
     [(bound (m/* 0.5 alpha)) (bound (m/- 1.0 (m/* 0.5 alpha))) d])))

(defn anova-eta-sq-ci
  "Calculates the confidence interval of eta-squared for one-way ANOVA, together with eta-squared itself.

  Uses the noncentral F distribution. It assumes normal data with equal variances.

  Parameters:

  - `xss` (sequence of sequences): The groups.
  - `params` (map, optional):
    - `:alpha` (double, default `0.05`): Significance level of the two-sided interval. The interval with `:alpha` 0.1 excludes 0 exactly when [[one-way-anova-test]] is significant at 0.05. Throws `ex-info` unless it is between 0 and 1.

  Returns a vector `[lower-bound upper-bound eta-sq]`, `eta-sq` is the value of [[anova-eta-sq]]. The bounds are cut at 0. They are `NaN` when the F statistic is not finite.

  See also [[anova-eta-sq]], [[cohens-d-ci]], [[one-way-anova-test]]."
  ([xss] (anova-eta-sq-ci xss {}))
  ([xss params]
   (let [{:keys [^double alpha]} (test-options params)
         {:keys [^long DFt ^long DFe ^double MSt ^double MSe]} (anova xss)
         F (m// MSt MSe)
         bound (fn [^double tail]
                 (let [upper-tail (fn [^double ncp] (noncentral/f-upper-tail F DFt DFe ncp))]
                   (cond
                     (not (and (m/valid-double? F) (m/pos? DFe))) ##NaN
                     (m/>= (double (upper-tail 0.0)) tail) 0.0
                     :else (let [ncp (m/exp (root-around (fn [log-ncp] (upper-tail (m/exp log-ncp)))
                                                         (m/log (m/max 1.0 (m/* F DFt))) tail))]
                             (m// ncp (m/+ ncp DFe))))))]
     [(bound (m/* 0.5 alpha)) (bound (m/- 1.0 (m/* 0.5 alpha))) (anova-eta-sq xss)])))
