(ns ^:no-doc fastmath.stats.hypothesis.rank
  "Rank tests of location."
  (:require [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.random :as r]
            [fastmath.stats.descriptive :refer [sorted-doubles sum]]
            [fastmath.stats.ranks :as ranks :refer [cubed-ties unify-zeros]]
            [fastmath.stats.hypothesis.common :refer [known-sides p-value sides-case test-options two-sided-tails]]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defn kruskal-test
  "Performs the Kruskal-Wallis H-test (rank sum test) for independent samples.

  The Kruskal-Wallis test is a non-parametric alternative to one-way ANOVA.
  It determines whether there is a statistically significant difference between the distributions of two or more independent groups. It does not assume normality but requires that distributions have a similar shape for the test to be valid.

  Parameters:

  - `data-groups` (vector of sequences): A collection where each element is a sequence 
    representing a group of observations.
  - a map containing `:sides` key with values of: `:right` (default), `:left` or `:both`

  Returns a map containing:

  - `:stat`: The Kruskal-Wallis H statistic.
  - `:n`: Total number of observations across all groups.
  - `:df`: Degrees of freedom (number of groups - 1).
  - `:k`: Number of groups.
  - `:sides`: Test side
  - `:p-value`: The p-value for the test (null hypothesis: all groups have the same distribution).

  The statistic and the p-value are `NaN` for data with `NaN`, for equal values and without values.

  See also [[friedman-test]] (dependent samples), [[mann-whitney-test]] (two samples), [[one-way-anova-test]]."
  ([xss] (kruskal-test xss {}))
  ([xss params]
   (let [{:keys [sides] :or {sides :right}} (opts/drop-nil-options params) ;; as in R
         sides (known-sides sides :right)
         k (count xss)
         df (m/dec k)
         xs (unify-zeros (mapcat identity xss))
         groups (mapcat (fn [[xs id]] (repeat (count xs) id)) (map vector xss (range)))
         n (count xs)
         stat (if (some m/nan? xs)
                ##NaN
                (let [stat (->> (map vector (m/rank1 xs) groups)
                                (group-by second)
                                (vals)
                                (map #(let [ranks (map first %)]
                                        (m// (m/sq (sum ranks)) (count ranks))))
                                (sum))]
                  (m// (m/- (m// (m/* 12.0 stat)
                                 (m/* (double n) (m/inc n)))
                            (m/* 3.0 (m/inc n)))
                       (m/- 1.0 (m// (cubed-ties xs)
                                     (m/- (m/cb (double n)) n))))))]
     {:stat stat :n n :df df :k k :sides sides
      :p-value (if (m/nan? stat) ##NaN (p-value (r/distribution :chi-squared {:degrees-of-freedom df}) stat sides))})))

(defn- continuity-correction
  "Shift of a statistic with the unit steps towards its mean, `z` is the distance from the mean."
  ^double [sides ^double z correct?]
  (if correct? (sides-case sides (m/* 0.5 (m/signum z)) 0.5 -0.5) 0.0))

(defn- rank-test
  "Results common for the rank tests.

  `size` is the number of pairwise values, `kth` returns their `k`-th lowest one. `stat` is the number of the values above `mu`, its null distribution is given by `probabilities` or by the normal approximation with the standard deviation `stddev`; `ci-stddev` is the one of the shifted data."
  [{:keys [^double stat ^long size kth probabilities ^double stddev ^double ci-stddev sides ^double alpha correct? mu]}]
  (let [distance (m/- stat (m/* 0.5 size))
        z (m// (m/- distance (continuity-correction sides distance correct?)) stddev)
        valid? (and (m/pos? size) (m/valid-double? stat))
        s (if valid? (long (m/rint stat)) 0)
        ;; the interval is made of the pairwise values number `skipped` from both ends
        skipped (fn ^long [^double tail]
                  (if probabilities
                    (ranks/quantile probabilities tail)
                    (let [lower (double (r/icdf r/default-normal tail))]
                      (m/inc (long (m/max 0.0 (m/floor (m/+ (m/* 0.5 size) (if correct? -0.5 0.0) (m/* lower ci-stddev)))))))))
        bound (fn [^double tail from-top?]
                (cond (not valid?) ##NaN
                      (m/zero? tail) (if from-top? ##Inf ##-Inf)
                      :else (let [k (m/constrain (long (skipped tail)) 1 size)]
                              (kth (if from-top? (m/- (m/inc size) k) k)))))
        [below above] (two-sided-tails sides alpha)]
    {:stat stat
     :z z
     :p-value (cond (not valid?) ##NaN
                    probabilities (sides-case sides
                                              (m/min 1.0 (m/* 2.0 (m/min (ranks/lower-tail probabilities s)
                                                                         (ranks/upper-tail probabilities s))))
                                              (ranks/upper-tail probabilities s)
                                              (ranks/lower-tail probabilities s))
                    :else (p-value r/default-normal z sides))
     :estimate (if valid?
                 (let [k (m// (m/inc size) 2)]
                   (m/* 0.5 (m/+ (double (kth k)) (double (kth (m/- (m/inc size) k))))))
                 ##NaN)
     :confidence-interval [(bound below false) (bound above true)]
     :method (if probabilities :exact :approximate)
     :correct? (boolean correct?)
     :mu mu
     :alpha alpha
     :level (m/- 1.0 alpha)
     :sides sides}))

(def ^{:private true :const true :tag 'long :doc "Samples of this size or larger use the normal approximation by default, as in R."} exact-rank-limit 50)

(defn- exact-rank-test?
  "Exact distributions are used on request or for small samples, only without ties."
  [method small? ties?]
  (when-not (contains? #{nil :exact :approximate} method)
    (opts/invalid-option! :method method "one of :exact, :approximate"))
  (and (not ties?) (if method (= method :exact) small?)))

(defn mann-whitney-test
  "Performs the Mann-Whitney U test (Wilcoxon rank sum test) for two independent samples.

  The null hypothesis is that `xs` and `ys` shifted by `mu` come from the same distribution. The test detects that the values of one sample tend to be larger. When the spreads or the shapes differ, the p-value is not reliable, even if neither sample tends to be larger. It is a non-parametric alternative to the two-sample t-test: it uses only the order of the values.

  Parameters:

  - `xs`, `ys` (sequences of numbers): The samples, not empty.
  - `params` (map, optional):
    - `:sides` (keyword, default `:two-sided`): The alternative hypothesis: `:two-sided`, `:one-sided-greater` (values of `xs` tend to be larger) or `:one-sided-less`. See [[p-value]] for other names.
    - `:mu` (double, default `0.0`): Shift between the samples under the null hypothesis.
    - `:method` (keyword): `:exact` or `:approximate` (normal approximation). By default the exact distribution is used when both samples have less than 50 values. Tied values always select `:approximate`. The time of the exact distribution grows quickly: 0.4 s for two samples of 300 values, over 10 s for 800.
    - `:correct?` (boolean, default `true`): Continuity correction of the normal approximation.
    - `:alpha` (double, default `0.05`): Significance level of the confidence interval. Throws `ex-info` unless it is between 0 and 1.

  Returns a map containing:

  - `:U`, `:stat`: Number of pairs with the value of `xs` above the value of `ys` (plus `mu`), ties count as a half.
  - `:z`: Standardized statistic of the normal approximation.
  - `:p-value`: The p-value.
  - `:estimate`: Hodges-Lehmann estimate of the shift, the median of all the differences between a value of `xs` and a value of `ys`. It is not the difference of the medians.
  - `:confidence-interval`: Confidence interval of the shift, its ends are differences too. The level of the exact interval is at least `1 - alpha`, unless the samples are too small to reach it; the interval is then the whole range of the differences.
  - `:nx`, `:ny`: Sizes of the samples.
  - `:method`: The method used.
  - `:mu`, `:correct?`, `:alpha`, `:level`, `:sides`: Options used.

  Empty samples and samples with `NaN` give `NaN`. When all the values are equal, the two-sided p-value is `NaN` and the one-sided ones are `1.0`, as in R.

  See also [[wilcoxon-test]] (paired samples), [[t-test-two-samples]], [[kruskal-test]] (more samples), [[ameasure]] (probability of a larger value)."
  ([xs ys] (mann-whitney-test xs ys {}))
  ([xs ys params]
   (let [{:keys [sides ^double mu method correct? ^double alpha]
          :or {sides :two-sided mu 0.0 correct? true}} (test-options params)
         sides (known-sides sides :two-sided)
         sorted-xs (sorted-doubles (unify-zeros xs))
         sorted-ys (sorted-doubles (unify-zeros ys))
         nx (alength sorted-xs)
         ny (alength sorted-ys)
         n (m/+ nx ny)
         size (m/* nx ny)
         shifted (concat (unify-zeros (map (fn [^double x] (m/- x mu)) sorted-xs)) sorted-ys)
         undefined? (boolean (some m/nan? shifted))
         stat (cond undefined? ##NaN
                    (m/zero? size) ##NaN
                    :else (m/- (sum (take nx (m/rank1 shifted))) (m/* 0.5 nx (m/inc nx))))
         stddev (fn ^double [^double ties]
                  (m/sqrt (m/* (m// size 12.0) (m/- (m/inc n) (m// ties (m/* (double n) (m/dec n)))))))
         ties (cubed-ties shifted)
         exact? (exact-rank-test? method (and (m/< nx exact-rank-limit) (m/< ny exact-rank-limit)) (m/pos? ties))]
     (assoc (rank-test {:stat stat :size size
                        :kth (fn [k] (ranks/kth-difference sorted-xs sorted-ys k))
                        :probabilities (when exact? (ranks/rank-sum-probabilities nx ny))
                        :stddev (stddev ties)
                        :ci-stddev (stddev (m/+ (cubed-ties sorted-xs) (cubed-ties sorted-ys)))
                        :sides sides :alpha alpha :correct? correct? :mu mu})
            :U stat :nx nx :ny ny))))

(defn wilcoxon-test
  "Performs the Wilcoxon signed rank test for one sample or for paired samples.

  The null hypothesis is that the values (or the differences between the paired values) are symmetric around `mu`. It is a non-parametric alternative to the one-sample and the paired t-test.

  Parameters:

  - `xs` (sequence of numbers): The sample.
  - `ys` (sequence of numbers, optional): The second sample, paired with `xs`. The differences between `xs` and `ys` are tested. Throws `ex-info` for samples of different sizes.
  - `params` (map, optional):
    - `:sides` (keyword, default `:two-sided`): The alternative hypothesis: `:two-sided`, `:one-sided-greater` (the values tend to be larger than `mu`) or `:one-sided-less`. See [[p-value]] for other names.
    - `:mu` (double, default `0.0`): Center of the symmetry under the null hypothesis.
    - `:method` (keyword): `:exact` or `:approximate` (normal approximation). By default the exact distribution is used for less than 50 values. Values equal to `mu` and ties always select `:approximate`.
    - `:correct?` (boolean, default `true`): Continuity correction of the normal approximation.
    - `:alpha` (double, default `0.05`): Significance level of the confidence interval. Throws `ex-info` unless it is between 0 and 1.

  Returns a map containing:

  - `:W`, `:stat`: Sum of the ranks of the values above `mu`, the ranks being those of the distances from `mu`.
  - `:z`: Standardized statistic of the normal approximation.
  - `:p-value`: The p-value.
  - `:estimate`: Hodges-Lehmann estimate of the center (pseudomedian), the median of the averages of all the pairs of values.
  - `:confidence-interval`: Confidence interval of the center, its ends are such averages too. The level of the exact interval is at least `1 - alpha`, unless the sample is too small to reach it; the interval is then the whole range of the averages.
  - `:n`: Number of values used. Values equal to `mu` are dropped, as in R.
  - `:method`: The method used.
  - `:mu`, `:correct?`, `:alpha`, `:level`, `:sides`: Options used.

  Data without values different from `mu` and data with `NaN` give `NaN`.

  See also [[mann-whitney-test]] (independent samples), [[t-test-one-sample]], [[friedman-test]] (more samples)."
  ([xs] (wilcoxon-test xs {}))
  ([xs ys-or-params]
   (if (or (nil? ys-or-params) (map? ys-or-params))
     (let [{:keys [sides ^double mu method correct? ^double alpha]
            :or {sides :two-sided mu 0.0 correct? true}} (test-options ys-or-params)
           sides (known-sides sides :two-sided)
           used (remove (fn [^double x] (m/zero? (m/- x mu))) xs)
           sorted-xs (sorted-doubles (unify-zeros used))
           n (alength sorted-xs)
           size (m// (m/* n (m/inc n)) 2)
           shifted (map (fn [^double x] (m/- x mu)) sorted-xs)
           distances (map m/abs shifted)
           stat (if (or (m/zero? n) (some m/nan? shifted))
                  ##NaN
                  (sum (map (fn [^double x ^double rank] (if (m/pos? x) rank 0.0)) shifted (m/rank1 distances))))
           stddev (fn ^double [^double ties]
                    (m/sqrt (m/- (m// (m/* (double n) (m/inc n) (m/inc (m/* 2.0 n))) 24.0) (m// ties 48.0))))
           ties (cubed-ties distances)
           exact? (exact-rank-test? method (m/< n exact-rank-limit) (or (m/pos? ties) (m/< n (count xs))))]
       (assoc (rank-test {:stat stat :size size
                          :kth (fn [k] (ranks/kth-walsh-average sorted-xs k))
                          :probabilities (when exact? (ranks/signed-rank-probabilities n))
                          :stddev (stddev ties)
                          :ci-stddev (stddev (cubed-ties sorted-xs))
                          :sides sides :alpha alpha :correct? correct? :mu mu})
              :W stat :n n))
     (wilcoxon-test xs ys-or-params {})))
  ([xs ys params]
   (opts/require-equal-sizes [xs ys])
   (wilcoxon-test (map m/- xs ys) (or params {}))))

(defn friedman-test
  "Performs the Friedman rank sum test for dependent samples (repeated measures).

  The null hypothesis is that the treatments do not differ. The values are ranked within each block (subject), so the test is a non-parametric alternative to the repeated measures ANOVA.

  Parameters:

  - `xss` (sequence of sequences): One sequence for each treatment, with the values of the same blocks in the same order. Throws `ex-info` for sequences of different sizes.
  - a map containing `:sides` key with values of: `:right` (default), `:left` or `:both`

  Returns a map containing:

  - `:stat`: The Friedman statistic, corrected for ties.
  - `:p-value`: The p-value, from the chi-squared approximation of the null distribution.
  - `:df`: Degrees of freedom (number of treatments - 1).
  - `:n`: Number of blocks.
  - `:k`: Number of treatments.
  - `:sides`: Test side.

  The approximation is poor for a few blocks. Values equal in every block give `NaN`.

  See also [[kruskal-test]] (independent samples), [[wilcoxon-test]] (two treatments), [[permutation-test]]."
  ([xss] (friedman-test xss {}))
  ([xss params]
   (let [{:keys [sides]
          :or {sides :right}} (opts/drop-nil-options params)
         sides (known-sides sides :right)
         _ (opts/require-equal-sizes xss)
         n (count (first xss))
         k (count xss)
         k+ (m/inc k)
         df (m/dec k)
         blocks (map unify-zeros (apply map vector xss))
         stat (if (or (m/zero? n) (some m/nan? (mapcat identity blocks)))
                ##NaN
                (let [rank-sums (apply map (fn [& ranks] (sum ranks)) (map m/rank1 blocks))
                      spread (sum (map (fn [^double s] (m/sq (m/- s (m/* 0.5 n k+)))) rank-sums))
                      ties (sum (map cubed-ties blocks))]
                  (m// (m/* 12.0 spread) (m/- (m/* (double n) k k+) (m// ties df)))))]
     {:stat stat :n n :df df :k k :sides sides
      :p-value (if (m/nan? stat) ##NaN (p-value (r/distribution :chi-squared {:degrees-of-freedom df}) stat sides))})))
