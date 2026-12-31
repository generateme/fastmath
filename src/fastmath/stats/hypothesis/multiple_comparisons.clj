(ns ^:no-doc fastmath.stats.hypothesis.multiple-comparisons
  "Pairwise comparisons after ANOVA and adjustment of p-values."
  (:require [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.stats.noncentral :as noncentral]
            [fastmath.stats.descriptive :refer [mean sum]]
            [fastmath.stats.hypothesis.common :refer [root-around test-options]]
            [fastmath.stats.hypothesis.anova :refer [anova]]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

;; multiple comparisons

(defn tukey-hsd-test
  "Performs Tukey's honestly significant difference test, all the pairwise comparisons of group means after ANOVA.

  The p-values and the intervals are adjusted for the number of comparisons. Unequal group sizes are allowed (Tukey-Kramer). The assumptions are those of [[one-way-anova-test]]: normal data and equal variances.

  Parameters:

  - `xss` (sequence of sequences): The groups.
  - `params` (map, optional):
    - `:alpha` (double, default `0.05`): Family-wise significance level of the confidence intervals. Throws `ex-info` unless it is between 0 and 1.

  Returns a sequence of maps, one for each pair of groups, containing:

  - `:groups`: Indices `[i j]` of the compared groups, `i > j`.
  - `:estimate`: The difference between the mean of the group `i` and the mean of the group `j`.
  - `:confidence-interval`: Simultaneous confidence interval of the difference.
  - `:stat`: The studentized range statistic, `|estimate| / stderr`.
  - `:p-value`: The adjusted p-value.
  - `:stderr`: The standard error used by the studentized range.
  - `:df`: Degrees of freedom of the error.
  - `:alpha`, `:level`: Options used.

  Returns an empty sequence for one group.

  See also [[one-way-anova-test]], [[adjust-p-values]]."
  ([xss] (tukey-hsd-test xss {}))
  ([xss params]
   (let [{:keys [^double alpha]} (test-options params)
         k (count xss)
         {:keys [n ^long DFe ^double MSe]} (anova xss)
         sizes (vec n)
         means (mapv mean xss)
         upper-tail (fn ^double [^double q] (noncentral/studentized-range-upper-tail q k DFe))
         critical (delay (if (or (m/< k 2) (m/not-pos? DFe))
                           ##NaN
                           (root-around (fn [log-q] (upper-tail (m/exp log-q))) 1.0 alpha)))]
     (for [^long j (range k)
           ^long i (range (m/inc j) k)
           :let [estimate (m/- (double (means i)) (double (means j)))
                 stderr (m/sqrt (m/* 0.5 MSe (m/+ (m// (double (sizes i))) (m// (double (sizes j))))))
                 stat (m// (m/abs estimate) stderr)
                 margin (m/* stderr (m/exp (double @critical)))]]
       {:groups [i j]
        :estimate estimate
        :confidence-interval [(m/- estimate margin) (m/+ estimate margin)]
        :stat stat
        :p-value (upper-tail stat)
        :stderr stderr
        :df DFe
        :alpha alpha
        :level (m/- 1.0 alpha)}))))

(defn adjust-p-values
  "Adjusts p-values for multiple tests.

  A hypothesis is rejected at the level `alpha` when its adjusted p-value is not greater than `alpha`.

  Parameters:

  - `ps` (sequence of numbers): P-values. Throws `ex-info` for a value outside 0-1.
  - `method` (keyword, default `:holm`, also for `nil`): Throws `ex-info` for other values.
    - Family-wise error rate (the probability of any false rejection):
      - `:bonferroni`: The simplest one, never better than `:holm`.
      - `:holm`: Valid for any dependence between the tests.
      - `:hochberg`: More powerful, for independent or positively dependent tests.
    - False discovery rate (the expected proportion of false rejections among all rejections):
      - `:bh`: Benjamini-Hochberg, for independent or positively dependent tests.
      - `:by`: Benjamini-Yekutieli, valid for any dependence.

  Returns a vector of the adjusted p-values in the order of `ps`, each at most 1. `NaN` values stay `NaN` and are not counted as tests, as in R.

  See also [[tukey-hsd-test]], [[p-value]]."
  ([ps] (adjust-p-values ps :holm))
  ([ps method]
   (let [method (or method :holm)
         ps (vec ps)
         _ (when-let [invalid (first (remove (fn [^double p] (or (m/nan? p) (m/<= 0.0 p 1.0))) ps))]
             (opts/invalid-option! :ps invalid "numbers between 0 and 1"))
         tests (vec (remove (fn [i] (m/nan? (double (ps i)))) (range (count ps))))
         order (mapv tests (m/order (map ps tests)))
         n (count order)
         scaled (fn [f] (map-indexed (fn [^long i id] (m/min 1.0 (m/* (double (f (m/inc i))) (double (ps id))))) order))
         increasing (fn [vs] (reductions m/max vs))
         decreasing (fn [vs] (reverse (reductions m/min (reverse vs))))
         adjusted (if (m/zero? n) []
                      (case method
                        :bonferroni (scaled (constantly n))
                        :holm (increasing (scaled (fn [^long rank] (m/- (m/inc n) rank))))
                        :hochberg (decreasing (scaled (fn [^long rank] (m/- (m/inc n) rank))))
                        :bh (decreasing (scaled (fn [^long rank] (m// n (double rank)))))
                        :by (let [harmonic (sum (map (fn [^long i] (m// 1.0 i)) (range 1 (m/inc n))))]
                              (decreasing (scaled (fn [^long rank] (m// (m/* n harmonic) rank)))))
                        (opts/invalid-option! :method method "one of :bonferroni, :holm, :hochberg, :bh, :by")))]
     (reduce (fn [result [id p]] (assoc result id p)) (mapv double ps) (map vector order adjusted)))))
