(ns ^:no-doc fastmath.stats.hypothesis.variance
  "Tests of equal variances."
  (:require [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.random :as r]
            [fastmath.stats.descriptive :refer [mean median variance]]
            [fastmath.stats.hypothesis.common :refer [known-sides p-value sides-case test-options]]
            [fastmath.stats.hypothesis.anova :refer [anova update-f-p-value]]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defn f-test
  "Performs an F-test to compare the variances of two independent samples.

  The test assesses the null hypothesis that the variances of the populations
  from which `xs` and `ys` are drawn are equal.

  Assumes independence of samples. The test is sensitive to departures from
  the assumption that both populations are normally distributed.

  Parameters:

  - `xs` (seq of numbers): The first sample.
  - `ys` (seq of numbers): The second sample.
  - `params` (map, optional): Options map:
    - `:sides` (keyword, default `:two-sided`): Specifies the alternative hypothesis
      regarding the ratio of variances (Var(xs) / Var(ys)).
      - `:two-sided` (default): Variances are not equal (ratio != 1).
      - `:one-sided-greater`: Variance of `xs` is greater than variance of `ys` (ratio > 1).
      - `:one-sided-less`: Variance of `xs` is less than variance of `ys` (ratio < 1).
    - `:alpha` (double, default `0.05`): Significance level for the confidence interval. Throws `ex-info` unless it is between 0 and 1.

  Returns a map containing:

  - `:F`: The calculated F-statistic (ratio of sample variances: Var(xs) / Var(ys)).
  - `:stat`: Alias for `:F`.
  - `:estimate`: Alias for `:F`, representing the estimated ratio of variances.
  - `:df`: Degrees of freedom as `[numerator-df, denominator-df]`, corresponding to `[(count xs)-1, (count ys)-1]`.
  - `:n`: Sample sizes as `[count xs, count ys]`.
  - `:nx`: Sample size of `xs`.
  - `:ny`: Sample size of `ys`.
  - `:sides`: The alternative hypothesis side used (`:two-sided`, `:one-sided-greater`, or `:one-sided-less`).
  - `:test-type`: Alias for `:sides`.
  - `:alpha`: Significance level used.
  - `:level`: Confidence level (`1 - alpha`).
  - `:p-value`: The p-value associated with the F-statistic and the specified `:sides`.
  - `:confidence-interval`: A confidence interval for the true ratio of the population variances (Var(xs) / Var(ys))."
  ([xs ys] (f-test xs ys {}))
  ([xs ys params]
   (let [{:keys [sides ^double alpha]
          :or {sides :two-sided}} (test-options params)
         sides (known-sides sides :two-sided)
         nx (count xs)
         ny (count ys)
         dfx (m/dec nx)
         dfy (m/dec ny)
         F (m// (variance xs) (variance ys))
         distr (r/distribution :f {:denominator-degrees-of-freedom dfy
                                   :numerator-degrees-of-freedom dfx})]
     {:F F
      :stat F
      :estimate F
      :df [dfx dfy]
      :n [nx ny] :nx nx :ny ny
      :sides sides
      :test-type sides
      :alpha alpha
      :level (m/- 1.0 alpha)
      :p-value (p-value distr F sides)
      :confidence-interval (sides-case sides
                                       [(m// F (double (r/icdf distr (m/- 1.0 (m/* alpha 0.5)))))
                                        (m// F (double (r/icdf distr (m/* alpha 0.5))))]
                                       [(m// F (double (r/icdf distr (m/- 1.0 alpha)))) ##Inf]
                                       [0.0 (m// F (double (r/icdf distr alpha)))])})))

(defn levene-test
  "Performs Levene's test for homogeneity of variances across two or more groups.

  Levene's test assesses the null hypothesis that the variances of the groups are equal.
  It calculates an ANOVA on the absolute deviations of the data points from their group
  center (mean by default).

  Parameters:

  - `xss` (sequence of sequences): A collection where each element is a sequence representing a group of observations.
  - `params` (map, optional): Options map with the following keys:
    - `:sides` (keyword, default `:one-sided-greater`): Alternative hypothesis side for the F-test.
      Possible values: `:one-sided-greater`, `:one-sided-less`, `:two-sided`.
    - `:statistic` (fn, default [[mean]]): Function to calculate the center of each group (e.g., [[mean]], [[median]]). Using [[median]] results in the Brown-Forsythe test.
    - `:scorediff` (fn, default [[abs]]): Function applied to the difference between each data point and its group center (e.g., [[abs]], [[sq]]).

  Returns a map containing:

  - `:W`: The Levene test statistic (which is an F-statistic).
  - `:stat`: Alias for `:W`.
  - `:p-value`: The p-value for the test.
  - `:df`: Degrees of freedom for the F-statistic ([DFt, DFe]).
  - `:n`: Sequence of sample sizes for each group.
  - `:SSt`: Sum of squares between groups (treatment).
  - `:SSe`: Sum of squares within groups (error).
  - `:DFt`: Degrees of freedom between groups.
  - `:DFe`: Degrees of freedom within groups.
  - `:MSt`: Mean square between groups.
  - `:MSe`: Mean square within groups.
  - `:sides`: Test side used.

  See also [[brown-forsythe-test]]."
  ([xss] (levene-test xss {}))
  ([xss params]
   (let [{:keys [sides statistic scorediff]
          :or {sides :one-sided-greater statistic mean scorediff m/abs}} (opts/drop-nil-options params)
         res (update-f-p-value (anova (map (fn [xs]
                                             (let [s (double (statistic xs))]
                                               (map (fn [^double v]
                                                      (scorediff (m/- v s))) xs))) xss)) sides)]
     (-> (assoc res :W (:F res))
         (dissoc :F)))))

(defn brown-forsythe-test
  "Brown-Forsythe test for homogeneity of variances.

  This test is a modification of Levene's test, using the median instead of the mean
  for calculating the spread within each group. This makes the test more robust
  against non-normally distributed data.

  Calls [[levene-test]] with `:statistic` set to [[median]]. Accepts the same parameters
  as [[levene-test]], except for `:statistic`.

  Parameters:
  - `xss` (sequence of sequences): A collection of data groups.
  - `params` (map, optional): Options map (see [[levene-test]])."
  ([xss] (levene-test xss {:statistic median}))
  ([xss params] (levene-test xss (assoc params :statistic median))))

(defn fligner-killeen-test
  "Performs the Fligner-Killeen test for homogeneity of variances across two or more groups.

  The Fligner-Killeen test is a non-parametric test that assesses the null hypothesis
  that the variances of the groups are equal. It is robust against departures from normality.
  The test is based on ranks of the absolute deviations from the group medians.

  Parameters:
  
  - `xss` (sequence of sequences): A collection where each element is a sequence representing a group of observations.
  - `params` (map, optional): Options map with the following key:
    - `:sides` (keyword, default `:one-sided-greater`): Alternative hypothesis side for the Chi-squared test.
      Possible values: `:one-sided-greater`, `:one-sided-less`, `:two-sided`.

  Returns a map containing:

  - `:chi2`: The Fligner-Killeen test statistic (Chi-squared value).
  - `:stat`: Alias for `:chi2`.
  - `:p-value`: The p-value for the test.
  - `:df`: Degrees of freedom for the test (number of groups - 1).
  - `:n`: Sequence of sample sizes for each group.
  - `:SSt`: Sum of squares between groups (treatment) based on transformed ranks.
  - `:SSe`: Sum of squares within groups (error) based on transformed ranks.
  - `:DFt`: Degrees of freedom between groups.
  - `:DFe`: Degrees of freedom within groups.
  - `:MSt`: Mean square between groups.
  - `:MSe`: Mean square within groups.
  - `:sides`: Test side used."
  ([xss] (fligner-killeen-test xss {}))
  ([xss params]
   (let [{:keys [sides]
          :or {sides :one-sided-greater}} (opts/drop-nil-options params)
         sides (known-sides sides :one-sided-greater)
         Z (mapcat (fn [xs]
                     (let [s (median xs)]
                       (map (fn [^double v] (m/abs (m/- v s))) xs))) xss)
         ranks (m/rank Z)
         rden (m// (m/* 2.0 (m/inc (count ranks))))
         qij (map (fn [^double r]
                    (r/icdf r/default-normal (m/+ 0.5 (m/* rden (m/inc r))))) ranks)
         {:keys [^double SSt ^double SSe ^int DFt ^int DFe]
          :as res} (->> (map count xss)
                        (reductions m/+ 0)
                        (partition 2 1)
                        (map (fn [[d t]] (drop d (take t qij))))
                        (anova))
         y (m// SSt SSe)
         chi2 (m// (m/* y (m/+ DFt DFe)) (m/inc y))
         distr (r/distribution :chi-squared {:degrees-of-freedom DFt})]
     (assoc res
            :chi2 chi2 :df DFt :stat chi2
            :sides sides
            :p-value (p-value distr chi2 sides)))))
