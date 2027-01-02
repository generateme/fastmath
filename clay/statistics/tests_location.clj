^:kindly/hide-code
(ns statistics.tests-location
  (:require [fastmath.stats :as s]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats)

;; # Tests of location and variance {.unnumbered}

;; Do two groups really differ, or is the difference what random samples give anyway? The tests of this page answer it
;; for means, for ranks and for variances. This page covers:
;;
;; * **What the tests share**: how to read a test, the options `:sides` and `:alpha`.
;; * **Mean of one sample**: `t-test-one-sample` and `z-test-one-sample`, is the mean equal to a given value?
;; * **Means of two samples**: `t-test-two-samples` and `z-test-two-samples`, for independent and for paired samples.
;; * **Means of several groups**: `one-way-anova-test`, does any group differ, and `tukey-hsd-test`, which one?
;; * **Ranks of one or two samples**: `wilcoxon-test` and `mann-whitney-test`, for values far from normal and for
;;   grades.
;; * **Ranks of several groups**: `kruskal-test` for independent groups, `friedman-test` for repeated measurements.
;; * **Variances**: `f-test`, `levene-test`, `brown-forsythe-test` and `fligner-killeen-test`, is the spread equal?
;; * **Comparison**: false alarms and power of the tests when their assumptions fail.
;; * **Use cases**: a skewed blood marker of two groups of patients, and three species with unequal variances.
;;
;; A table which leads from a question to a test is in [Choosing a
;; function](statistics.overview.html#choosing-a-function).
;; `fastmath.stats` has no Bartlett test (use `brown-forsythe-test`), no Dunn test (use `mann-whitney-test` for the
;; pairs with `adjust-p-values`) and no repeated-measures ANOVA (use `friedman-test`).

(require '[fastmath.stats :as s]
         '[fastmath.core :as m]
         '[fastmath.random :as r])

;; ## What the tests share

;; Each test below follows the same steps:
;;
;; 1. The question and the null hypothesis $H_0$, usually "there is no difference".
;; 2. The assumptions. When they fail, the p-value is wrong.
;; 3. A chart of the data, before any computation.
;; 4. The call. It returns a map with the statistic `:stat`, the `:p-value` and mostly an estimate with its interval.
;; 5. The distribution of the statistic under $H_0$ with the p-value shaded.
;; 6. The conclusion in one sentence, with the size of the difference.
;;
;; The options which mean the same in all the tests:

(book/parameters [{:name "`:sides`" :meaning "the alternative hypothesis"
                   :values (str "`:two-sided` - different, the default for one or two samples; `:greater` - larger than under $H_0$; `:less` - smaller; see "
                                (book/see "statistics/overview.clj" "P-value and sides"))}
                  {:name "`:alpha`" :meaning "1 minus the level of the confidence interval" :values "between 0 and 1, default 0.05"}
                  {:name "`:mu`" :meaning "the value of the mean, of the difference or of the shift under $H_0$" :values "a number, default 0"}])

;; `:alpha` changes only the interval, never the p-value. Tests of several groups have a statistic which grows with
;; every difference, so their default is the upper tail, `:right`. Keep it.

(book/warning "A large p-value does not prove H0"
              "It says that the data do not contradict it. A small sample rarely contradicts anything, so look at the confidence interval: it shows which differences are still possible.")

;; ## Mean of one sample

(book/defined-functions "Mean of one sample" '[t-test-one-sample z-test-one-sample])

;; Is the mean of the population equal to a given value $\mu_0$? The distance of the sample mean from $\mu_0$ is
;; measured in standard errors:
;;
;; $$t = \frac{\bar{x} - \mu_0}{s / \sqrt{n}}$$
;;
;; `t-test-one-sample` compares it with Student's t distribution with $n - 1$ degrees of freedom, which accounts for
;; the standard deviation $s$ being estimated from the same data. `z-test-one-sample` compares the same number with the
;; standard normal distribution. This is right for large samples, and for every size when the standard deviation
;; $\sigma$ of the population is known. Give it as `:sd`, it replaces $s$.
;;
;; The confidence interval holds all the $\mu_0$ which the test would not reject:
;;
;; $$\bar{x} \pm t_{1-\alpha/2,\,n-1} \frac{s}{\sqrt n}$$
;;
;; The calls, all return a map:
;;
;; * `(t-test-one-sample xs)`, `(t-test-one-sample xs m)` - the t-test, `m` is the map of options.
;; * `(z-test-one-sample xs)`, `(z-test-one-sample xs m)` - the z-test.

(book/parameters [{:name "`xs`" :meaning "the sample" :values "numbers, at least two different ones; with `:sd` one value is enough"}
                  {:name "`:sd`" :meaning "for `z-test-one-sample`, the known standard deviation of the population" :values "a positive number, estimated from `xs` by default"}
                  {:name "`:mu`, `:sides`, `:alpha`" :meaning "options" :values "see [What the tests share](#what-the-tests-share)"}])

;; The returned map:
;;
;; * `:stat`, also `:t` or `:z` - the statistic;
;; * `:df` - the degrees of freedom, only for the t-test;
;; * `:p-value` - the p-value;
;; * `:estimate` - the mean of the sample;
;; * `:confidence-interval` - the interval of the mean, one end is infinite for one side;
;; * `:stderr` - the standard error $s/\sqrt n$, or $\sigma/\sqrt n$;
;; * `:sd` - the known standard deviation, only when given;
;; * `:n` - the size of the sample;
;; * `:mu`, `:alpha`, `:level`, `:sides`, `:test-type` - the options used, `:level` is 1 - `:alpha` and `:test-type` is
;;   `:sides` again.

;; #### Does the drug add sleep?

;; Ten patients took two drugs, one after the other. For each drug we know how many hours of sleep it added to a
;; patient, compared with a night without a drug:

(def sleep (data/dataset :sleep))

(data/data-table sleep)

(data/source-note :sleep)

(defn extra-sleep [drug] (map :extra (filter (fn [row] (== drug (:group row))) sleep)))

(def drug-1 (extra-sleep 1))

(def drug-2 (extra-sleep 2))

;; * **Question**: does drug 2 change the length of sleep?
;; * **$H_0$**: the mean extra sleep is 0.
;; * **Assumptions**: independent patients, values not far from normal. The larger the sample, the less it matters.

(charts/groups [["drug 1" drug-1] ["drug 2" drug-2]] {:reference 0.0 :title "Extra sleep of ten patients" :y "extra sleep (h)"})

(def drug-2-test (s/t-test-one-sample drug-2))

drug-2-test

(def t9 (r/distribution :t {:degrees-of-freedom 9}))

(charts/null-distribution t9 (:stat drug-2-test) {:title "Drug 2: Student's t distribution with 9 degrees of freedom" :x "t"})

;; **Conclusion**: patients slept longer with drug 2, by 2.3 hours on average with the 95% interval from 0.9 to 3.8
;; (p = 0.005).
;;
;; Drug 1 gave 0.75 hours. This is not evidence of an effect, and not evidence of its absence either: the interval
;; reaches from half an hour less to two hours more.

(select-keys (s/t-test-one-sample drug-1) [:estimate :p-value :confidence-interval])

;; #### t or z?

;; For ten values the normal distribution is too narrow. A statistic beyond ±1.96 has the probability 0.05 under the
;; normal distribution, but 0.08 under Student's. The z-test would raise false alarms in 8% of the experiments instead
;; of 5%:

[(s/p-value 1.96) (s/p-value t9 1.96)]

(book/table ["n" "false alarms of the z-test at the level 0.05"]
            (for [n [5 10 30 100 1000]]
              [n (format "%.3f" (s/p-value (r/distribution :t {:degrees-of-freedom (dec n)}) 1.96))]))

;; The t-test is right for every size, so use it by default.

;; #### A known standard deviation

;; A machine fills bottles of 500 ml. From thousands of earlier measurements we know that its standard deviation is
;; 2 ml, whatever the mean is. Four bottles of today (example data):

(def bottles [501.9 503.1 502.6 502.4])

(select-keys (s/z-test-one-sample bottles {:mu 500 :sd 2}) [:estimate :z :p-value :confidence-interval])

;; The machine fills too much (p = 0.012). Without `:sd` the z-test takes the spread of these four values, 0.5 ml, and
;; pretends to be far more certain than it can be:

(select-keys (s/z-test-one-sample bottles {:mu 500}) [:estimate :z :p-value :confidence-interval])

(book/possible-issue "Constant data"
                     "Equal values have no standard error, both tests throw. The z-test with `:sd` does not need it:"
                     (book/examples
                      (try (s/t-test-one-sample [2 2 2]) (catch Exception e (ex-message e)))
                      (:p-value (s/z-test-one-sample [2 2 2] {:mu 1 :sd 1}))))

(book/examples
 (:p-value (s/t-test-one-sample [5.1 4.9 5.6 5.4] {:mu 5}))
 (:p-value (s/t-test-one-sample [5.1 4.9 5.6 5.4] {:mu 5 :sides :greater}))
 (:confidence-interval (s/t-test-one-sample [5.1 4.9 5.6 5.4] {:mu 5 :alpha 0.1}))
 (:confidence-interval (s/t-test-one-sample [5.1 4.9 5.6 5.4] {:mu 5 :sides :greater}))
 (select-keys (s/z-test-one-sample [5.1 4.9 5.6 5.4] {:mu 5}) [:z :p-value]))

;; ## Means of two samples

(book/defined-functions "Means of two samples" '[t-test-two-samples z-test-two-samples])

;; Do two groups have the same mean? The answer depends on how the data were collected:
;;
;; * **independent** samples - different subjects in each group. The statistic is the difference of the means in its
;;   standard errors:
;;
;; $$t = \frac{\bar{x} - \bar{y} - \mu_0}{SE}$$
;;
;; * **paired** samples - two values of the same subject. The test is the one-sample test of the differences
;;   $x_i - y_i$.
;;
;; For independent samples there are two standard errors. Welch's test (default) estimates the variance of each group
;; separately. $\nu$ is its number of degrees of freedom, usually a fraction:
;;
;; $$SE = \sqrt{\frac{s_x^2}{n_x} + \frac{s_y^2}{n_y}}, \quad
;;   \nu = \frac{SE^4}{\frac{(s_x^2/n_x)^2}{n_x - 1} + \frac{(s_y^2/n_y)^2}{n_y - 1}}$$
;;
;; Student's test (`:equal-variances? true`) assumes one common variance $s_p^2$, see
;; [Pooled spread](statistics.effect_size.html#pooled-spread), and has $n_x + n_y - 2$ degrees of freedom:
;;
;; $$SE = s_p \sqrt{\frac{1}{n_x} + \frac{1}{n_y}}$$
;;
;; Welch's test loses almost nothing when the variances are equal and stays right when they are not. There is no need to
;; test the variances first.
;;
;; The calls, all return a map:
;;
;; * `(t-test-two-samples xs ys)`, `(t-test-two-samples xs ys params)` - the t-test.
;; * `(z-test-two-samples xs ys)`, `(z-test-two-samples xs ys params)` - the same statistic with the normal
;;   distribution, for large samples or known standard deviations.

(book/parameters [{:name "`xs`, `ys`" :meaning "the samples" :values "numbers, at least two in each; the same length and order when paired"}
                  {:name "`:paired?`" :meaning "are the values at the same position a pair?" :values "`false` (default), `true`"}
                  {:name "`:equal-variances?`" :meaning "for independent samples, the common variance" :values "`false` (default) - Welch's test, `true` - Student's test"}
                  {:name "`:sd`" :meaning "for `z-test-two-samples`, the known standard deviations" :values "a positive number for both populations, or a pair `[sd-xs sd-ys]`; when paired, a number for the differences. Estimated by default"}
                  {:name "`:mu`, `:sides`, `:alpha`" :meaning "options, about the difference `xs` minus `ys`" :values "see [What the tests share](#what-the-tests-share)"}])

;; The returned map has the keys of the [one-sample test](#mean-of-one-sample), with:
;;
;; * `:estimate` - the observed difference of the means, `:mu` is not subtracted;
;; * `:confidence-interval` - the interval of the difference;
;; * `:paired?` - the option used;
;; * `:equal-variances?`, `:estimated-mu`, `:nx`, `:ny` - only for independent samples: the option used, both means and
;;   both sizes. `:n` is then a pair of the sizes.

;; #### Independent samples: transmission and fuel

;; * **Question**: do cars with manual and automatic transmission use the same amount of fuel?
;; * **$H_0$**: the mean mpg (miles per US gallon) of both kinds is equal.
;; * **Assumptions**: independent cars, values not far from normal in each group.

(def cars (data/dataset :mtcars))

(data/data-table cars)

(data/source-note :mtcars)

(def automatic (map :mpg (filter (fn [car] (zero? (:am car))) cars)))

(def manual (map :mpg (remove (fn [car] (zero? (:am car))) cars)))

(charts/groups [["automatic" automatic] ["manual" manual]] {:title "Fuel consumption by transmission" :y "mpg"})

(def transmission-test (s/t-test-two-samples manual automatic))

transmission-test

(charts/null-distribution (r/distribution :t {:degrees-of-freedom (:df transmission-test)}) (:stat transmission-test)
                          {:title "Student's t distribution with 18.3 degrees of freedom" :x "t"})

;; **Conclusion**: manual cars go 7.2 mpg further on average, with the 95% interval from 3.2 to 11.3 (p = 0.001).
;;
;; It does not mean that the transmission is the reason: the manual cars of this sample are also lighter.

[(s/mean (map :wt (filter (fn [car] (zero? (:am car))) cars))) (s/mean (map :wt (remove (fn [car] (zero? (:am car))) cars)))]

;; #### Paired samples: two drugs

;; Every patient of the sleep experiment took both drugs, so the samples are paired. Patients differ a lot from each
;; other, and the pairs remove these differences:

(charts/groups [["drug 1" drug-1] ["drug 2" drug-2]] {:pairs? true :title "Extra sleep, one line per patient" :y "extra sleep (h)"})

(def drugs-test (s/t-test-two-samples drug-2 drug-1 {:paired? true}))

(select-keys drugs-test [:estimate :confidence-interval :t :df :p-value])

(charts/null-distribution t9 (:stat drugs-test) {:title "Paired test: Student's t distribution with 9 degrees of freedom" :x "t"})

;; **Conclusion**: drug 2 adds 1.6 hours more than drug 1, with the 95% interval from 0.7 to 2.5 (p = 0.003).
;;
;; Treating the samples as independent is an error here. The difference is the same, but its standard error doubles:

(book/table ["test" "difference" "standard error" "p-value"]
            (for [[label options] [["paired" {:paired? true}] ["Welch" {}] ["Student" {:equal-variances? true}]]
                  :let [{:keys [estimate stderr p-value]} (s/t-test-two-samples drug-2 drug-1 options)]]
              [label (format "%.2f" estimate) (format "%.2f" stderr) (format "%.4f" p-value)]))

(book/examples
 (:p-value (s/t-test-two-samples [5 6 7 8] [1 2 4 5]))
 (:p-value (s/t-test-two-samples [5 6 7 8] [1 2 4 5] {:equal-variances? true}))
 (:p-value (s/t-test-two-samples [5 6 7 8] [1 2 4 5] {:sides :greater}))
 (:p-value (s/t-test-two-samples [5 6 7 8] [1 2 4 5] {:mu 1}))
 (:confidence-interval (s/t-test-two-samples [5 6 7 8] [1 2 4 5] {:paired? true :alpha 0.1}))
 (select-keys (s/z-test-two-samples [5 6 7 8] [1 2 4 5]) [:z :p-value])
 (select-keys (s/z-test-two-samples [5 6 7 8] [1 2 4 5] {:sd 2}) [:z :p-value])
 (select-keys (s/z-test-two-samples [5 6 7 8] [1 2 4 5] {:sd [1 3]}) [:z :p-value])
 (try (s/t-test-two-samples [5 6 7] [1 2] {:paired? true}) (catch Exception e (ex-message e))))

;; ## Means of several groups

(book/defined-functions "Means of several groups" '[one-way-anova-test tukey-hsd-test])

;; With three groups or more, testing each pair at the level 0.05 raises too many false alarms: three pairs already
;; give one in up to 14% of the experiments:

(m/approx (- 1 (m/pow 0.95 3)) 3)

;; Do it in two steps:
;;
;; 1. `one-way-anova-test` asks one question: does any of the groups differ?
;; 2. `tukey-hsd-test` compares all the pairs with one common error rate.
;;
;; The analysis of variance compares the spread between the means of $k$ groups with the spread inside the groups,
;; $n = \sum_j n_j$:
;;
;; $$F = \frac{SS_t / (k - 1)}{SS_e / (n - k)}, \quad
;;   SS_t = \sum_j n_j (\bar{x}_j - \bar{x})^2, \quad SS_e = \sum_j \sum_i (x_{ij} - \bar{x}_j)^2$$
;;
;; Under $H_0$ it follows the F distribution with $k - 1$ and $n - k$ degrees of freedom. It assumes one common
;; variance.
;;
;; Welch's version (`:equal-variances? false`) does not. It weighs each group by its precision:
;;
;; $$w_j = \frac{n_j}{s_j^2}, \quad W = \sum_j w_j, \quad \tilde{x} = \frac{1}{W}\sum_j w_j \bar{x}_j, \quad
;;   \lambda = \frac{1}{k^2 - 1} \sum_j \frac{(1 - w_j/W)^2}{n_j - 1}$$
;;
;; $$F = \frac{\frac{1}{k-1}\sum_j w_j (\bar{x}_j - \tilde{x})^2}{1 + 2(k-2)\lambda}, \quad \text{degrees of freedom } k - 1 \text{ and } \frac{1}{3\lambda}$$
;;
;; Tukey's test uses the error variance $MS_e = SS_e/(n-k)$ of all the groups and compares
;;
;; $$q_{ij} = \frac{|\bar{x}_i - \bar{x}_j|}{\sqrt{\frac{MS_e}{2}\left(\frac{1}{n_i} + \frac{1}{n_j}\right)}}$$
;;
;; with the studentized range, the distribution of the largest difference among $k$ equal means.
;;
;; The calls:
;;
;; * `(one-way-anova-test xss)`, `(one-way-anova-test xss params)` - returns a map.
;; * `(tukey-hsd-test xss)`, `(tukey-hsd-test xss params)` - returns a sequence of maps, one per pair of groups.

(book/parameters [{:name "`xss`" :meaning "the groups" :values "a sequence of at least two sequences of numbers"}
                  {:name "`:equal-variances?`" :meaning "for `one-way-anova-test`, the common variance" :values "`true` (default) - the classic test, `false` - Welch's test"}
                  {:name "`:sides`" :meaning "for `one-way-anova-test`, the tail of F" :values "`:right` (default), any difference of the means makes F large"}
                  {:name "`:alpha`" :meaning "for `tukey-hsd-test`, 1 minus the level of all the intervals together" :values "between 0 and 1, default 0.05"}])

;; The map of `one-way-anova-test`:
;;
;; * `:stat`, also `:F` - the statistic;
;; * `:p-value`, `:df` - the p-value and both degrees of freedom;
;; * `:DFt`, `:DFe` - the degrees of freedom again: between and inside the groups;
;; * `:SSt`, `:SSe`, `:MSt`, `:MSe` - the sums and the means of squares, not for Welch's test;
;; * `:n` - the sizes of the groups;
;; * `:sides`, `:equal-variances?` - the options used.
;;
;; Each map of `tukey-hsd-test`:
;;
;; * `:groups` - the indices `[i j]` of the compared groups;
;; * `:estimate`, `:confidence-interval` - the mean of the group `i` minus the mean of the group `j` and its interval;
;; * `:p-value` - the p-value adjusted for the number of the pairs;
;; * `:stat`, `:stderr`, `:df` - $q$, its denominator and the degrees of freedom $n - k$;
;; * `:alpha`, `:level` - the options used.

;; #### Three groups of plants

;; Thirty plants grew under three conditions, a control and two treatments, and their dried weight was measured.
;;
;; * **Question**: do the conditions change the yield?
;; * **$H_0$**: the three means are equal.
;; * **Assumptions**: independent plants, values not far from normal in each group, equal variances.

(def plants (data/dataset :PlantGrowth))

(data/data-table plants)

(data/source-note :PlantGrowth)

(def conditions ["ctrl" "trt1" "trt2"])

(def yields (map (fn [condition] (map :weight (filter (fn [plant] (= condition (:group plant))) plants))) conditions))

(charts/groups (map vector conditions yields) {:title "Yield under three conditions" :y "dried weight"})

(def yield-test (s/one-way-anova-test yields))

yield-test

(charts/null-distribution (r/distribution :f {:numerator-degrees-of-freedom 2 :denominator-degrees-of-freedom 27}) (:stat yield-test)
                          {:sides :right :title "F distribution with 2 and 27 degrees of freedom" :x "F"})

;; **Conclusion**: the conditions do not all give the same yield (p = 0.016). Which of them differ?

(def yield-pairs (s/tukey-hsd-test yields))

;; The map of the first pair, the group 1 against the group 0:

(first yield-pairs)

(defn pair-name [{[i j] :groups}] (str (conditions i) " - " (conditions j)))

(charts/intervals (map (fn [pair] [(pair-name pair) (conj (:confidence-interval pair) (:estimate pair))]) yield-pairs)
                  {:reference 0.0 :title "Differences of the mean yield, simultaneous 95% intervals" :x "difference of dried weight"})

(book/table ["pair" "difference" "p-value"]
            (map (fn [pair] [(pair-name pair) (format "%.3f" (:estimate pair)) (format "%.3f" (:p-value pair))]) yield-pairs))

;; **Conclusion**: only the two treatments differ from each other, by 0.87 (interval 0.17 to 1.56, p = 0.012). Neither
;; differs clearly from the control.
;;
;; The answer of Welch's test is close, because the spreads of the groups are similar:

(select-keys (s/one-way-anova-test yields {:equal-variances? false}) [:F :df :p-value])

(book/examples
 (:p-value (s/one-way-anova-test [[1 2 3] [2 3 4] [5 6 7]]))
 (:df (s/one-way-anova-test [[1 2 3] [2 3 4] [5 6 7]] {:equal-variances? false}))
 (map :groups (s/tukey-hsd-test [[1 2 3] [2 3 4] [5 6 7]]))
 (map :p-value (s/tukey-hsd-test [[1 2 3] [2 3 4] [5 6 7]]))
 (:confidence-interval (first (s/tukey-hsd-test [[1 2 3] [2 3 4] [5 6 7]] {:alpha 0.1}))))

;; ## Ranks of one or two samples

(book/defined-functions "Ranks of one or two samples" '[wilcoxon-test mann-whitney-test])

;; Rank tests use only the order of the values. An outlier counts no more than the largest usual value, and grades such
;; as "good" and "very good" can be tested as numbers. They replace the t-tests when the values are far from normal:
;;
;; * `mann-whitney-test` for two independent samples. $U$ counts the pairs in which the value of `xs` is larger, a tie
;;   counts as a half. $H_0$: both samples come from the same distribution. $U$ is then about a half of the $n_x n_y$
;;   pairs:
;;
;; $$U = \sum_{i,j} \left([x_i > y_j] + \tfrac12 [x_i = y_j]\right)$$
;;
;; * `wilcoxon-test` for one sample or for paired samples. The differences from $\mu_0$ get ranks $R_i$ by their size,
;;   and $W$ is the sum of the ranks of the positive ones. $H_0$: the values are symmetric around $\mu_0$:
;;
;; $$W = \sum_{x_i > \mu_0} R_i$$
;;
;; Both estimate the shift by the Hodges-Lehmann estimate, which resists outliers: the median of all the differences
;; $x_i - y_j$, or of all the averages $(x_i + x_j)/2$ of one sample.
;;
;; The null distribution is exact below 50 values without ties, and normal otherwise.
;;
;; The calls, all return a map:
;;
;; * `(mann-whitney-test xs ys)`, `(mann-whitney-test xs ys params)` - two independent samples.
;; * `(wilcoxon-test xs)`, `(wilcoxon-test xs params)` - one sample.
;; * `(wilcoxon-test xs ys)`, `(wilcoxon-test xs ys params)` - paired samples, their differences `xs` minus `ys`.

(book/parameters [{:name "`xs`, `ys`" :meaning "the samples" :values "numbers; the same length and order in `wilcoxon-test`"}
                  {:name "`:method`" :meaning "the null distribution" :values "`:exact` or `:approximate` (normal); default exact below 50 values in each sample. Ties always select `:approximate`"}
                  {:name "`:correct?`" :meaning "the continuity correction of the normal approximation" :values "`true` (default), `false`"}
                  {:name "`:mu`, `:sides`, `:alpha`" :meaning "options, about the shift of `xs` against `ys` or 0" :values "see [What the tests share](#what-the-tests-share)"}])

;; The returned map:
;;
;; * `:stat`, also `:U` or `:W` - the statistic;
;; * `:z` - the statistic standardized for the normal approximation;
;; * `:p-value` - the p-value;
;; * `:estimate`, `:confidence-interval` - the Hodges-Lehmann estimate of the shift and its interval;
;; * `:n`, or `:nx` and `:ny` - the sizes. `wilcoxon-test` drops the values equal to `:mu` first;
;; * `:method`, `:correct?`, `:mu`, `:alpha`, `:level`, `:sides` - the options used.

;; #### Independent samples

;; * **Question**: does a random manual car go further than a random automatic one?
;; * **$H_0$**: the consumption has the same distribution for both kinds of cars.
;; * **Assumptions**: independent cars. To read the estimate as a shift, both distributions should have the same shape.

(def ranks-of-transmission (s/mann-whitney-test manual automatic))

ranks-of-transmission

;; The long decimals, such as 6.800000000000001, are rounding noise of differences like 22.8 - 16.0.
;;
;; Some cars have equal values, so the test is approximate and the p-value comes from `:z`:

(charts/null-distribution r/default-normal (:z ranks-of-transmission) {:title "Standard normal distribution" :x "z"})

;; **Conclusion**: manual cars go further, by about 6.8 mpg with the 95% interval from 2.9 to 11.7 (p = 0.002). In 205
;; of the 247 pairs, 83%, the manual car is ahead. This share is the effect size `ameasure`:

[(/ (:U ranks-of-transmission) (* (:nx ranks-of-transmission) (:ny ranks-of-transmission))) (s/ameasure manual automatic)]

(book/warning "Not a test of medians"
              (str "Two samples with equal medians can give a small p-value when their shapes differ. The test finds which group tends to have larger values, "
                   "and groups of a different spread raise too many false alarms, see [Comparison](#comparison)."))

;; #### Paired samples

;; * **Question**: do the two drugs differ?
;; * **$H_0$**: the differences of the patients are symmetric around 0.
;; * **Assumptions**: independent patients, symmetric differences.

(def drug-differences (map - drug-2 drug-1))

(charts/groups [["drug 2 - drug 1" drug-differences]] {:reference 0.0 :title "Difference of the extra sleep of ten patients" :y "difference (h)" :width 500})

(def ranks-of-drugs (s/wilcoxon-test drug-2 drug-1))

(select-keys ranks-of-drugs [:W :n :z :p-value :estimate :confidence-interval :method])

(charts/null-distribution r/default-normal (:z ranks-of-drugs) {:title "Standard normal distribution" :x "z"})

;; One patient slept the same with both drugs and was dropped. The other nine slept longer with drug 2, so $W$ has its
;; largest value, 45.
;;
;; **Conclusion**: drug 2 adds more sleep, about 1.4 hours (p = 0.009). The outlier of 4.6 hours pulls the
;; mean difference up to 1.58, the Hodges-Lehmann estimate resists it.

;; #### An outlier

;; One wrong value, 180 instead of 18, hides the difference from the t-test. The rank test does not notice:

(def before [10 11 12 13 14 15 16 17])

(def after [16.5 17.5 18.5 19.5 20.5 21.5 22.5 18])

(def after-with-error (conj (pop after) 180))

(book/table ["data" "t-test" "Mann-Whitney"]
            (for [[label ys] [["correct" after] ["one wrong value" after-with-error]]]
              [label (format "%.4f" (:p-value (s/t-test-two-samples ys before))) (format "%.4f" (:p-value (s/mann-whitney-test ys before)))]))

(book/possible-issue "Tiny samples"
                     "The smallest two-sided p-value of two samples of three values is 0.1, so the test can't reach 0.05, whatever the data are:"
                     (book/examples
                      (:p-value (s/mann-whitney-test [101 102 103] [1 2 3]))
                      (:p-value (s/mann-whitney-test [101 102 103 104] [1 2 3 4]))))

(book/examples
 (:p-value (s/mann-whitney-test [1.1 2.2 3.3 4.4] [2.5 3.5 4.5 5.5 6.5]))
 (:p-value (s/mann-whitney-test [1.1 2.2 3.3 4.4] [2.5 3.5 4.5 5.5 6.5] {:method :approximate}))
 (:p-value (s/mann-whitney-test [1.1 2.2 3.3 4.4] [2.5 3.5 4.5 5.5 6.5] {:method :approximate :correct? false}))
 (:p-value (s/mann-whitney-test [1.1 2.2 3.3 4.4] [2.5 3.5 4.5 5.5 6.5] {:sides :less}))
 (:W (s/wilcoxon-test [1.5 -0.5 2.5 3.5 -1]))
 (:p-value (s/wilcoxon-test [1.5 -0.5 2.5 3.5 -1] {:mu 1}))
 (:p-value (s/wilcoxon-test [3 5 8 9] [1 4 5 5])))

;; ## Ranks of several groups

(book/defined-functions "Ranks of several groups" '[kruskal-test friedman-test])

;; The rank versions of the analysis of variance ask whether any of the groups tends to have larger or smaller values:
;;
;; * `kruskal-test` for independent groups. All the $n$ values get ranks together, and $R_j$ is the sum of the ranks of
;;   the group $j$. Without ties:
;;
;; $$H = \frac{12}{n(n+1)} \sum_j \frac{R_j^2}{n_j} - 3(n+1)$$
;;
;; * `friedman-test` for repeated measurements: each of the $n$ subjects has a value under every one of $k$ conditions.
;;   The values get ranks **within** a subject, so the differences between the subjects do not matter. Without ties:
;;
;; $$Q = \frac{12}{nk(k+1)} \sum_j \left(R_j - \frac{n(k+1)}{2}\right)^2$$
;;
;; Ties are corrected in both. The statistics follow approximately the $\chi^2$ distribution with $k - 1$ degrees of
;; freedom, which needs about 5 values in a group or 10 subjects.
;;
;; The calls, both return a map:
;;
;; * `(kruskal-test xss)`, `(kruskal-test xss params)` - independent groups.
;; * `(friedman-test xss)`, `(friedman-test xss params)` - matched groups, one sequence per condition.

(book/parameters [{:name "`xss`" :meaning "the groups" :values "a sequence of at least two sequences of numbers; for `friedman-test` with the same subjects in the same order"}
                  {:name "`:sides`" :meaning "the tail of the statistic" :values "`:right` (default), any difference makes it large"}])

;; The returned map:
;;
;; * `:stat`, `:p-value`, `:df` - the statistic, the p-value and the degrees of freedom;
;; * `:k` - the number of the groups;
;; * `:n` - for `kruskal-test` the number of all the values, for `friedman-test` the number of the subjects;
;; * `:sides` - the option used.

;; #### Independent groups

;; * **Question**: do the conditions change the yield of the plants?
;; * **$H_0$**: the yield has the same distribution under every condition.
;; * **Assumptions**: independent plants.

(def ranks-of-yields (s/kruskal-test yields))

ranks-of-yields

(charts/null-distribution (r/distribution :chi-squared {:degrees-of-freedom 2}) (:stat ranks-of-yields)
                          {:sides :right :title "Chi-squared distribution with 2 degrees of freedom" :x "H"})

;; **Conclusion**: the conditions differ (p = 0.018), the same answer as from the analysis of variance.

;; #### Repeated measurements

;; Eight people rated three coffees from 1 to 10 (example data):

(def ratings {"coffee A" [6 7 5 8 6 7 4 6]
              "coffee B" [7 8 7 8 7 9 6 7]
              "coffee C" [5 8 4 6 6 6 3 5]})

;; * **Question**: do people prefer one of the coffees?
;; * **$H_0$**: every order of the three ratings of a person is equally likely.
;; * **Assumptions**: independent people.

(charts/groups (seq ratings) {:pairs? true :title "Ratings, one line per person" :y "rating"})

(def coffee-test (s/friedman-test (vals ratings)))

coffee-test

(charts/null-distribution (r/distribution :chi-squared {:degrees-of-freedom 2}) (:stat coffee-test)
                          {:sides :right :title "Chi-squared distribution with 2 degrees of freedom" :x "Q"})

;; **Conclusion**: the ratings differ (p = 0.003), coffee B is the favourite.
;;
;; `kruskal-test` is the wrong test here. It mixes the taste of the coffee with the strictness of the person, and gives
;; a p-value six times larger:

(:p-value (s/kruskal-test (vals ratings)))

(book/examples
 (:df (s/kruskal-test [[1 2 3] [4 5 6] [7 8 9]]))
 (:p-value (s/kruskal-test [[1 2 3] [4 5 6] [7 8 9]]))
 (:stat (s/friedman-test [[1 2 3 1] [2 3 4 5] [3 4 5 6]]))
 (:p-value (s/friedman-test [[1 2 3 1] [2 3 4 5] [3 4 5 6]]))
 (:p-value (s/kruskal-test [[1 1] [1 1]])))

;; ## Variances

(book/defined-functions "Variances" '[f-test levene-test brown-forsythe-test fligner-killeen-test])

;; Is the spread of the groups equal? The question matters for its own sake, e.g. for the precision of two instruments,
;; and for tests which assume equal variances.
;;
;; * `f-test` compares two groups by the ratio of their variances. It is exact for normal data and wrong for others:
;;
;; $$F = \frac{s_x^2}{s_y^2}$$
;;
;; * `levene-test` replaces each value by its distance from the centre of its group, the mean by default, and does the
;;   [analysis of variance](#means-of-several-groups) of the distances. A group with a larger spread has larger
;;   distances:
;;
;; $$Z_{ij} = |x_{ij} - \text{centre}_j|$$
;;
;; * `brown-forsythe-test` is the same with the median, which also works for skewed data.
;; * `fligner-killeen-test` ranks the distances from the medians among all the $n$ values and replaces the rank
;;   $R_{ij}$ by a normal quantile. $\bar{a}_j$ is the mean of the group $j$, $\bar{a}$ and $s_a^2$ are the mean and the
;;   variance of all:
;;
;; $$a_{ij} = \Phi^{-1}\left(\frac12 + \frac{R_{ij}}{2(n+1)}\right), \quad \chi^2 = \frac{1}{s_a^2}\sum_j n_j (\bar{a}_j - \bar{a})^2$$
;;
;; The calls, all return a map:
;;
;; * `(f-test xs ys)`, `(f-test xs ys params)` - two groups.
;; * `(levene-test xss)`, `(levene-test xss params)` - two groups or more, the distances from the means.
;; * `(brown-forsythe-test xss)`, `(brown-forsythe-test xss params)` - the distances from the medians.
;; * `(fligner-killeen-test xss)`, `(fligner-killeen-test xss params)` - the ranks of these distances.

(book/parameters [{:name "`xs`, `ys`" :meaning "two samples" :values "numbers, at least two in each"}
                  {:name "`xss`" :meaning "the groups" :values "a sequence of at least two sequences of numbers"}
                  {:name "`:statistic`" :meaning "for `levene-test`, the centre of a group" :values "a function of a sample, default `mean`"}
                  {:name "`:scorediff`" :meaning "for `levene-test` and `brown-forsythe-test`, the distance made of a difference" :values "a function of a number, default the absolute value"}
                  {:name "`:sides`" :meaning "for `f-test` the alternative of the ratio, for the others the tail"
                   :values "`f-test`: `:two-sided` (default), `:greater` - `xs` varies more, `:less`. The others: `:right` (default)"}
                  {:name "`:alpha`" :meaning "for `f-test`, 1 minus the level of the interval" :values "between 0 and 1, default 0.05"}])

;; The map of `f-test`:
;;
;; * `:stat`, also `:F` and `:estimate` - the ratio of the variances;
;; * `:confidence-interval` - the interval of the ratio;
;; * `:p-value`, `:df` - the p-value and both degrees of freedom;
;; * `:n`, `:nx`, `:ny` - the sizes;
;; * `:alpha`, `:level`, `:sides`, `:test-type` - the options used.
;;
;; The map of the other three:
;;
;; * `:stat`, also `:W`, or `:chi2` for `fligner-killeen-test` - the statistic;
;; * `:p-value`, `:df`, `:n`, `:sides` - as above;
;; * `:SSt`, `:SSe`, `:DFt`, `:DFe`, `:MSt`, `:MSe` - the analysis of variance of the distances.

;; #### Two groups

;; * **Question**: does the consumption of manual cars vary more than the one of automatic cars?
;; * **$H_0$**: the variances are equal, their ratio is 1.
;; * **Assumptions**: independent cars, normal values in each group.

(def spread-test (s/f-test manual automatic))

spread-test

(charts/null-distribution (r/distribution :f {:numerator-degrees-of-freedom 12 :denominator-degrees-of-freedom 18}) (:stat spread-test)
                          {:title "F distribution with 12 and 18 degrees of freedom" :x "F"})

;; **Conclusion**: the variance of the manual cars is 2.6 times larger, but the interval, 0.93 to 8.0, still holds the
;; equal variances (p = 0.067). For samples this small Welch's test of the means is the safe choice.

;; #### Three groups

;; * **Question**: is the variance of the yield the same under the three conditions?
;; * **$H_0$**: the three variances are equal.
;; * **Assumptions**: independent plants. Normal values are needed only by `levene-test`.

(def yield-spread-test (s/brown-forsythe-test yields))

yield-spread-test

(charts/null-distribution (r/distribution :f {:numerator-degrees-of-freedom 2 :denominator-degrees-of-freedom 27}) (:stat yield-spread-test)
                          {:sides :right :title "Brown-Forsythe test: F distribution with 2 and 27 degrees of freedom" :x "W"})

(book/table ["test" "statistic" "p-value"]
            (for [[label f] [["`levene-test`" s/levene-test] ["`brown-forsythe-test`" s/brown-forsythe-test] ["`fligner-killeen-test`" s/fligner-killeen-test]]
                  :let [{:keys [stat p-value]} (f yields)]]
              [label (format "%.3f" stat) (format "%.3f" p-value)]))

;; The map of `fligner-killeen-test` has `:chi2` in place of `:W`:

(s/fligner-killeen-test yields)

;; **Conclusion**: the data do not contradict equal variances (p about 0.3 in all the tests), so the classic analysis of
;; variance above was justified.

(book/examples
 (:p-value (s/f-test [1 5 9 14] [4 5 6 5]))
 (:p-value (s/f-test [1 5 9 14] [4 5 6 5] {:sides :greater}))
 (:confidence-interval (s/f-test [1 5 9 14] [4 5 6 5] {:alpha 0.1}))
 (:p-value (s/levene-test [[1 5 9 14] [4 5 6 5]]))
 (:p-value (s/levene-test [[1 5 9 14] [4 5 6 5]] {:statistic s/median}))
 (:p-value (s/brown-forsythe-test [[1 5 9 14] [4 5 6 5]]))
 (:p-value (s/brown-forsythe-test [[1 5 9 14] [4 5 6 5]] {:scorediff m/sq}))
 (:p-value (s/fligner-killeen-test [[1 5 9 14] [4 5 6 5]])))

;; ## Comparison

;; A good test raises few false alarms, about 5% at the level 0.05, and finds a real difference often. Both are measured
;; here on random samples whose truth is known.

(defn random-pairs
  "1000 pairs of samples drawn from two distributions."
  [distribution-x size-x distribution-y size-y]
  (vec (repeatedly 1000 (fn [] [(vec (r/->seq distribution-x size-x)) (vec (r/->seq distribution-y size-y))]))))

(defn rejection-rate
  "The share of the pairs of samples for which `test` gives a p-value below 0.05."
  [test pairs]
  (/ (count (filter (fn [[xs ys]] (< (:p-value (test xs ys)) 0.05)) pairs)) 1000.0))

(def location-tests
  {"Student" (fn [xs ys] (s/t-test-two-samples xs ys {:equal-variances? true}))
   "Welch" s/t-test-two-samples
   "Mann-Whitney" s/mann-whitney-test})

;; #### False alarms with unequal variances

;; Two normal groups with the same mean 0. The first has 10 values, the second 40:

(defn normal [sd seed] (r/distribution :normal {:sd sd :rng (r/rng :mersenne seed)}))

(def spreads [["sd 1 and 1" 1.0 1.0] ["sd 3 and 1" 3.0 1.0] ["sd 1 and 3" 1.0 3.0]])

(book/table (into ["spread of the groups"] (keys location-tests))
            (for [[label sd-x sd-y] spreads
                  :let [pairs (random-pairs (normal sd-x 1) 10 (normal sd-y 2) 40)]]
              (into [label] (for [test (vals location-tests)] (format "%.3f" (rejection-rate test pairs))))))

;; When the small group varies more, Student's test raises several times too many false alarms, and when it varies less,
;; the test hardly ever rejects. `mann-whitney-test` suffers in the same way, less. Welch's test stays close to 5%.

;; #### Finding a shift

;; Two groups of 15 values, the second is shifted. The values come from a normal distribution, then from Student's t
;; distribution with 2 degrees of freedom, which has many outliers:

(defn power-curves
  [distribution shifts]
  (let [pairs (random-pairs distribution 15 distribution 15)]
    (for [[label test] location-tests]
      [label (for [shift shifts] [shift (rejection-rate (fn [xs ys] (test xs (map (fn [y] (+ y shift)) ys))) pairs)])])))

(def normal-power (power-curves (normal 1.0 3) [0.0 0.5 1.0 1.5 2.0]))

(def heavy-power (power-curves (r/distribution :t {:degrees-of-freedom 2 :rng (r/rng :mersenne 4)}) [0.0 1.0 2.0 3.0 4.0]))

(charts/arrange [(charts/series normal-power {:y-domain [0 1] :title "Normal values" :x "shift" :y "share of rejections"})
                 (charts/series heavy-power {:y-domain [0 1] :title "Values with many outliers" :x "shift" :y "share of rejections"})]
                {:columns 2})

;; For normal values the three tests are nearly equal, so the rank test costs little. With many outliers it finds the
;; shift much more often than the t-tests.

;; #### False alarms of the tests of variances

;; Two groups of 20 values with the same variance, from three distributions:

(def variance-tests
  {"`f-test`" s/f-test
   "`levene-test`" (fn [xs ys] (s/levene-test [xs ys]))
   "`brown-forsythe-test`" (fn [xs ys] (s/brown-forsythe-test [xs ys]))
   "`fligner-killeen-test`" (fn [xs ys] (s/fligner-killeen-test [xs ys]))})

(def shapes [["normal" (normal 1.0 5)]
             ["heavy tails, t with 5 df" (r/distribution :t {:degrees-of-freedom 5 :rng (r/rng :mersenne 6)})]
             ["skewed, exponential" (r/distribution :exponential {:rng (r/rng :mersenne 7)})]])

(book/table (into ["values"] (keys variance-tests))
            (for [[label distribution] shapes
                  :let [pairs (random-pairs distribution 20 distribution 20)]]
              (into [label] (for [test (vals variance-tests)] (format "%.3f" (rejection-rate test pairs))))))

;; Use `f-test` only for values known to be normal. `levene-test` also fails for skewed values. `brown-forsythe-test`
;; keeps its level for all three shapes, so it is the default choice, and `fligner-killeen-test` comes close to it.

;; ## Use cases

;; #### A skewed blood marker

;; Do patients with a poor outcome after a brain haemorrhage have more of the protein S100B in their blood?
;;
;; 1. Draw the data and choose a test which fits their shape.
;; 2. Test.
;; 3. Add an effect size.
;; 4. Check the conclusion with another suitable test.

(def patients (data/dataset :aSAH))

(data/data-table patients)

(data/source-note :aSAH)

(defn marker [outcome] (map :s100b (filter (fn [patient] (= outcome (:outcome patient))) patients)))

(def good-outcome (marker "Good"))

(def poor-outcome (marker "Poor"))

;; Step 1. Both groups are skewed and have outliers, so a rank test fits better than a t-test:

(charts/groups [["good" good-outcome] ["poor" poor-outcome]] {:title "Protein in the blood by outcome" :x "outcome" :y "S100B (µg/l)"})

(map s/skewness [good-outcome poor-outcome])

;; Step 2. The question has a direction, set before looking at the data: more in the poor group.

(select-keys (s/mann-whitney-test poor-outcome good-outcome {:sides :greater}) [:U :nx :ny :p-value :estimate :confidence-interval])

;; Step 3. The probability that a random patient with a poor outcome has more of the protein:

(s/ameasure poor-outcome good-outcome)

;; Step 4. The logarithm removes the skewness. A difference of logarithms is a ratio after `exp`:

(map (fn [xs] (s/skewness (map m/log xs))) [good-outcome poor-outcome])

(def log-marker-test (s/t-test-two-samples (map m/log poor-outcome) (map m/log good-outcome) {:sides :greater}))

(:p-value log-marker-test)

(m/exp (:estimate log-marker-test))

;; Patients with a poor outcome have more of the protein, 2.1 times on the geometric average (p < 0.0001 in both tests).
;; The groups still overlap: in 73% of the pairs the patient with the poor outcome has more.

;; #### Three species with unequal variances

;; Is the length of petals different in each of three species of iris?
;;
;; 1. Compare the spread of the groups.
;; 2. Test all the groups at once.
;; 3. Test the pairs and adjust the p-values.

(def iris (data/dataset :iris))

(data/data-table iris)

(data/source-note :iris)

(def petals (update-vals (group-by :species iris) (fn [rows] (map :petal_length rows))))

(charts/groups (seq petals) {:title "Petal length of three species" :y "petal length (cm)"})

;; Step 1. The spread differs, the standard deviation of `virginica` is three times the one of `setosa`:

(update-vals petals s/stddev)

(:p-value (s/brown-forsythe-test (vals petals)))

;; Step 2. So use Welch's version:

(select-keys (s/one-way-anova-test (vals petals) {:equal-variances? false}) [:F :df :p-value])

;; The p-value is below $10^{-15}$, the smallest one which the F distribution of `fastmath.random` can tell from 0.
;;
;; Step 3. Tukey's test assumes equal variances too. Use Welch's t-test for each pair and `adjust-p-values`, see
;; [Multiple testing](statistics.resampling.html#multiple-testing):

(def species-pairs [["versicolor" "setosa"] ["virginica" "setosa"] ["virginica" "versicolor"]])

(def pair-tests (map (fn [[a b]] (s/t-test-two-samples (petals a) (petals b))) species-pairs))

(book/table ["pair" "difference (cm)" "adjusted p-value"]
            (map (fn [[a b] {:keys [estimate]} p] [(str a " - " b) (format "%.2f" estimate) (format "%.1e" p)])
                 species-pairs pair-tests (s/adjust-p-values (map :p-value pair-tests))))

;; Every species differs from both others, by at least 1.3 cm.

;; ## Reference

;; Deprecated functions, each entry names its replacement:

(book/defined-functions "Deprecated" '[ttest-one-sample ttest-two-samples])

(reference/reference)
