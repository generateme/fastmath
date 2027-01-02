^:kindly/hide-code
(ns statistics.tests-distribution
  (:require [fastmath.stats :as s]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats)

;; # Tests of distribution and counts {.unnumbered}

;; Are the values normal, do they follow a given distribution, do the counts match the expected ones? The tests of this
;; page compare the whole distribution, not only its centre. This page covers:
;;
;; * **Normality**: `shapiro-wilk-test` and five tests based on skewness and kurtosis.
;; * **A given distribution**: `ks-test-one-sample`, `ad-test-one-sample` and `cvm-test-one-sample`, and their
;;   statistics without a p-value for ranking distributions.
;; * **Two samples**: `ks-test-two-samples`, do two samples have the same distribution?
;; * **Counts**: `chisq-test` and its relatives, for expected proportions and for the independence of two variables.
;; * **2×2 tables**: `fisher-exact-test` for small counts and `mcnemar-test` for paired answers.
;; * **Proportions**: `binomial-test`, is a proportion equal to a given value, and nine intervals of `binomial-ci`.
;; * **Comparison**: power of the normality tests, coverage of the intervals of a proportion.
;; * **Use cases**: a distribution with parameters estimated from the data, and a survey with four answers.
;;
;; How to read a test is explained in [What the tests share](statistics.tests_location.html#what-the-tests-share).
;; `fastmath.stats` has no Lilliefors test (the first use case replaces it) and no Fisher test for tables larger than
;; 2×2 (use `chisq-test`).

(require '[fastmath.stats :as s]
         '[fastmath.core :as m]
         '[fastmath.random :as r])

;; ## Normality

(book/defined-functions "Normality" '[shapiro-wilk-test skewness-test kurtosis-test normality-test jarque-bera-test bonett-seier-test])

;; Many methods assume normal values. These tests ask whether a sample contradicts a normal distribution with **any**
;; mean and variance. They differ in what they look at:
;;
;; * `shapiro-wilk-test` compares the ordered values $x_{(i)}$ with those expected for a normal sample, like a
;;   quantile plot. The best default. $W$ is close to 1 for normal data:
;;
;; $$W = \frac{\left(\sum_i a_i x_{(i)}\right)^2}{\sum_i (x_i - \bar{x})^2}$$
;;
;; * `skewness-test` looks only at the asymmetry, `kurtosis-test` only at the weight of the tails. Each transforms its
;;   measure to $Z$, nearly standard normal under $H_0$.
;; * `normality-test`, D'Agostino's and Pearson's $K^2$, combines both. It follows the $\chi^2$ distribution with 2
;;   degrees of freedom:
;;
;; $$K^2 = Z_{skewness}^2 + Z_{kurtosis}^2$$
;;
;; * `jarque-bera-test` combines the skewness $g_1$ and the excess kurtosis $g_2$ without the transformation. It is
;;   compared with the same $\chi^2$ distribution, which fits only large samples:
;;
;; $$JB = \frac{n}{6}\left(g_1^2 + \frac{g_2^2}{4}\right)$$
;;
;; * `bonett-seier-test` looks at the tails through Geary's $g$, the mean absolute deviation divided by the standard
;;   deviation, which is less sensitive to single outliers. It is $\sqrt{2/\pi} \approx 0.8$ for a normal distribution:
;;
;; $$Z = \frac{\sqrt{n + 2}\,(-13.29 \ln g - 3)}{3.54}$$
;;
;; The calls, all return a map:
;;
;; * `(shapiro-wilk-test xs)` - without options.
;; * `(skewness-test xs)`, `(skewness-test xs params)`, `(skewness-test xs skew params)` - the third one with a known
;;   skewness, `xs` gives then only the size.
;; * `(kurtosis-test xs)`, `(kurtosis-test xs params)`, `(kurtosis-test xs kurt params)` - the same with the kurtosis.
;; * `(normality-test xs)`, `(normality-test xs params)`, `(normality-test xs skew kurt params)` - with both.
;; * `(jarque-bera-test xs)`, `(jarque-bera-test xs params)`, `(jarque-bera-test xs skew kurt params)` - with both,
;;   `kurt` is the excess kurtosis.
;; * `(bonett-seier-test xs)`, `(bonett-seier-test xs params)`, `(bonett-seier-test xs geary-kurtosis params)` - with
;;   Geary's $g$.

(book/parameters [{:name "`xs`" :meaning "the sample" :values "numbers: 3 to 5000 values for `shapiro-wilk-test`, more than 3 for `bonett-seier-test`, at least 8 for `skewness-test` and `normality-test`"}
                  {:name "`skew`, `kurt`, `geary-kurtosis`" :meaning "the measures computed before" :values "a number, or `nil` to compute it from `xs`"}
                  {:name "`:type`" :meaning "the definition of the measure"
                   :values (str "`skewness-test`: `:g1` (default), the constants of the test are right only for it. `kurtosis-test`: `:kurt` (default), `:g2`, `:G2`, `:b2`, "
                                "it changes the reported value and not the p-value. See " (book/see "statistics/shape_intervals.clj" "Skewness") " and "
                                (book/see "statistics/shape_intervals.clj" "Kurtosis"))}
                  {:name "`:sides`" :meaning "the alternative hypothesis"
                   :values "`skewness-test`: `:two-sided` (default), `:greater` - a longer right tail, `:less`. `kurtosis-test`, `bonett-seier-test`: `:two-sided` (default), `:greater` - heavier tails, `:less`. The others: `:right` (default)"}])

;; The returned map:
;;
;; * `:stat`, also `:W` for `shapiro-wilk-test` and `:Z` for the others - the statistic, for `normality-test` and
;;   `jarque-bera-test` it is $K^2$ and $JB$;
;; * `:p-value` - the p-value;
;; * `:skewness`, `:kurtosis` - the measures used;
;; * `:n` - the size, for `shapiro-wilk-test` and `bonett-seier-test`;
;; * `:sides` - the option used, not for `shapiro-wilk-test`.

;; #### Is precipitation normal?

;; The average yearly precipitation of 70 cities of the United States.
;;
;; * **Question**: can the values come from a normal distribution?
;; * **$H_0$**: they do, with some mean and variance.
;; * **Assumptions**: independent values.

(def cities (data/dataset :precip))

(data/data-table cities)

(data/source-note :precip)

(def precipitation (map :precipitation cities))

(def fitted-normal (r/distribution :normal {:mu (s/mean precipitation) :sd (s/stddev precipitation)}))

(charts/arrange [(charts/histogram (s/histogram precipitation) {:density? true :curves [["normal" (fn [x] (r/pdf fitted-normal x))]]
                                                                :title "Precipitation of 70 cities" :x "inches per year"})
                 (charts/qq precipitation fitted-normal {:title "Quantile plot"})]
                {:columns 2 :height 420})

;; The band of the quantile plot holds about 95% of the points of a normal sample. Some points in its lower part lie
;; below it: there are more dry cities than a normal distribution expects.

(s/shapiro-wilk-test precipitation)

;; **Conclusion**: there is some evidence against a normal distribution (W = 0.965, p = 0.045), but the deviation is
;; small.
;;
;; The tests based on skewness and kurtosis do not see it, because both are close to normal. Three of their maps:

(s/skewness-test precipitation)

(s/normality-test precipitation)

(s/bonett-seier-test precipitation)

;; All the tests together:

(def normality-tests
  {"`shapiro-wilk-test`" s/shapiro-wilk-test "`skewness-test`" s/skewness-test "`kurtosis-test`" s/kurtosis-test
   "`normality-test`" s/normality-test "`jarque-bera-test`" s/jarque-bera-test "`bonett-seier-test`" s/bonett-seier-test})

(book/table ["test" "statistic" "p-value"]
            (for [[label test] normality-tests :let [{:keys [stat p-value]} (test precipitation)]]
              [label (format "%.3f" stat) (format "%.3f" p-value)]))

(charts/arrange [(charts/null-distribution r/default-normal (:Z (s/skewness-test precipitation)) {:title "skewness-test" :x "Z"})
                 (charts/null-distribution r/default-normal (:Z (s/kurtosis-test precipitation)) {:title "kurtosis-test" :x "Z"})
                 (charts/null-distribution (r/distribution :chi-squared {:degrees-of-freedom 2}) (:Z (s/normality-test precipitation))
                                           {:sides :right :title "normality-test" :x "K²"})]
                {:columns 3})

;; #### Do you need the test?

;; A small sample rarely contradicts normality, and a large one always does, because no real data are exactly normal.
;; Take samples of different sizes from Student's t distribution with 10 degrees of freedom, which is almost normal:

(def almost-normal (r/distribution :t {:degrees-of-freedom 10 :rng (r/rng :mersenne 3)}))

(book/table ["n" "p-value of `shapiro-wilk-test`"]
            (for [n [20 100 500 5000]]
              [n (format "%.2g" (:p-value (s/shapiro-wilk-test (r/->seq almost-normal n))))]))

;; The question for a t-test is not "is it normal?" but "is it normal enough?". A quantile plot answers it better, and
;; the t-test tolerates more in larger samples.

(book/examples
 (:p-value (s/shapiro-wilk-test [2 3 3 4 4 4 5 5 9]))
 (:p-value (s/skewness-test [2 3 3 4 4 4 5 5 9]))
 (:p-value (s/skewness-test [2 3 3 4 4 4 5 5 9] {:sides :greater}))
 (:p-value (s/skewness-test (range 9) 1.4 nil))
 (m/approx (:kurtosis (s/kurtosis-test [2 3 3 4 4 4 5 5 9] {:type :g2})) 3)
 (= (:p-value (s/kurtosis-test [2 3 3 4 4 4 5 5 9])) (:p-value (s/kurtosis-test [2 3 3 4 4 4 5 5 9] {:type :g2})))
 (:p-value (s/normality-test [2 3 3 4 4 4 5 5 9]))
 (:p-value (s/jarque-bera-test [2 3 3 4 4 4 5 5 9]))
 (:p-value (s/bonett-seier-test [2 3 3 4 4 4 5 5 9] {:sides :greater}))
 (:p-value (s/shapiro-wilk-test [1 2]))
 (:p-value (s/skewness-test [1 2 3 9])))

;; ## A given distribution

(book/defined-functions "A given distribution" [["tests" '[ks-test-one-sample ad-test-one-sample cvm-test-one-sample]]
                                                ["statistics" '[ks-statistic ad-statistic cvm-statistic]]])

;; Does a sample follow one fully specified distribution, e.g. an exponential one with the mean 5? The tests measure the
;; distance between the empirical distribution function of the sample and the distribution function $F$. With the
;; ordered values $x_{(1)} \le \dots \le x_{(n)}$:
;;
;; * `ks-test-one-sample`, Kolmogorov and Smirnov - the largest vertical distance:
;;
;; $$D = \max_i \max\left(\frac{i}{n} - F(x_{(i)}),\ F(x_{(i)}) - \frac{i-1}{n}\right)$$
;;
;; * `cvm-test-one-sample`, Cramér and von Mises - the squared distance along the whole range:
;;
;; $$W^2 = \frac{1}{12n} + \sum_i \left(F(x_{(i)}) - \frac{2i - 1}{2n}\right)^2$$
;;
;; * `ad-test-one-sample`, Anderson and Darling - the squared distance with more weight in the tails. Usually the most
;;   powerful one:
;;
;; $$A^2 = -n - \frac1n \sum_i (2i - 1)\left(\ln F(x_{(i)}) + \ln\left(1 - F(x_{(n+1-i)})\right)\right)$$
;;
;; `ks-statistic`, `cvm-statistic` and `ad-statistic` return the numbers only.
;;
;; The calls of the tests, all return a map:
;;
;; * `(ks-test-one-sample xs)`, `(ks-test-one-sample xs distribution-or-ys)`,
;;   `(ks-test-one-sample xs distribution-or-ys params)`
;; * `(ad-test-one-sample xs)`, `(ad-test-one-sample xs distribution-or-ys)`,
;;   `(ad-test-one-sample xs distribution-or-ys params)`
;; * `(cvm-test-one-sample xs)`, `(cvm-test-one-sample xs distribution-or-ys)`,
;;   `(cvm-test-one-sample xs distribution-or-ys params)`
;;
;; The calls of the statistics, all return a double:
;;
;; * `(ks-statistic xs distribution)`, `(ks-statistic xs distribution params)`
;; * `(ad-statistic xs distribution)`, `(ad-statistic xs distribution params)`
;; * `(cvm-statistic xs distribution)`, `(cvm-statistic xs distribution params)`

(book/parameters [{:name "`xs`" :meaning "the sample" :values "numbers"}
                  {:name "`distribution`, `distribution-or-ys`" :meaning "the distribution under $H_0$" :values "a distribution of `fastmath.random`, default the standard normal; or a sample, see the warning below"}
                  {:name "`:sides`" :meaning "the alternative hypothesis"
                   :values "`ks-test-one-sample`: `:two-sided` (default), `:right` - the empirical function lies above $F$, so the values are **smaller**, `:left` - larger. The others: `:right` (default)"}
                  {:name "`:distinct?`" :meaning "for `ks-test-one-sample`, repeated values"
                   :values "`true` (default) - removed, `false` - kept, `:jitter` - separated by random noise"}
                  {:name "`:kernel`" :meaning "for a sample `ys`, how to make a distribution of it" :values "`:gaussian` (default) or another density kernel, `:enumerated` - the steps of `ys`"}
                  {:name "`:bandwidth`" :meaning "for a sample `ys`, the width of the kernel" :values "a positive number, estimated by default"}
                  {:name "`:variant`" :meaning "for `ad-statistic`, the weights"
                   :values "`:ad` (default) - both tails; `:adr`, `:adl` - the right or the left tail; `:ad2`, `:ad2r`, `:ad2l` - the same with stronger weights"}
                  {:name "`:sorted?`" :meaning "for the statistics, is `xs` already sorted?" :values "`false` (default), `true`"}])

;; The returned map:
;;
;; * `:stat`, also `:d`, `:A2` or `:W2` - the statistic;
;; * `:p-value`, `:n`, `:sides` - the p-value, the number of values used and the option;
;; * `:dp`, `:dn` - only for `ks-test-one-sample`: the largest distance above and below $F$;
;; * `:mean`, `:stddev` - only for the other two: both statistics of the sample.

;; #### Times between customers

;; When customers come independently of each other, the time between two of them has an exponential distribution. A shop
;; counts 12 customers per hour, 5 minutes between two on average. Example data, 60 times:

(def between-customers (vec (r/->seq (r/distribution :gamma {:shape 2.5 :scale 2 :rng (r/rng :mersenne 6)}) 60)))

(data/data-table {:minutes between-customers})

;; * **Question**: do the customers come independently?
;; * **$H_0$**: the times follow the exponential distribution with the mean 5.
;; * **Assumptions**: independent times. The distribution is chosen **before** looking at the data.

(def exponential (r/distribution :exponential {:mean 5}))

(charts/ecdf [["observed" between-customers]] {:cdfs [["exponential, mean 5" (fn [x] (r/cdf exponential x))]] :distance? true
                                               :title "Times between customers" :x "minutes"})

;; The marked distance is the statistic $D$ of `ks-test-one-sample`.

(def customers-test (s/ks-test-one-sample between-customers exponential))

customers-test

;; The maps of the other two:

(s/cvm-test-one-sample between-customers exponential)

(s/ad-test-one-sample between-customers exponential)

(charts/arrange [(charts/null-distribution (r/distribution :kolmogorov-smirnov {:n 60}) (:stat customers-test)
                                           {:sides :right :title "ks-test-one-sample" :x "D"})
                 (charts/null-distribution (r/distribution :cramer-von-mises {:n 60}) (:stat (s/cvm-test-one-sample between-customers exponential))
                                           {:sides :right :title "cvm-test-one-sample" :x "W²"})
                 (charts/null-distribution (r/distribution :anderson-darling {:n 60}) (:stat (s/ad-test-one-sample between-customers exponential))
                                           {:sides :right :title "ad-test-one-sample" :x "A²"})]
                {:columns 3})

(book/table ["test" "statistic" "p-value"]
            (for [[label test] [["`ks-test-one-sample`" s/ks-test-one-sample] ["`cvm-test-one-sample`" s/cvm-test-one-sample] ["`ad-test-one-sample`" s/ad-test-one-sample]]
                  :let [{:keys [stat p-value]} (test between-customers exponential)]]
              [label (format "%.3f" stat) (format "%.4f" p-value)]))

;; **Conclusion**: the times are not exponential. There are too few short ones, so the customers keep a distance from
;; each other.

;; #### Ranking distributions

;; Without a p-value the statistics compare candidates, the smallest one fits best:

(def candidates {"exponential, mean 5" exponential
                 "gamma, shape 2.5, scale 2" (r/distribution :gamma {:shape 2.5 :scale 2})
                 "normal, mean 5, sd 3" (r/distribution :normal {:mu 5 :sd 3})})

(book/table ["distribution" "`ks-statistic`" "`cvm-statistic`" "`ad-statistic`"]
            (for [[label distribution] candidates]
              [label (format "%.3f" (s/ks-statistic between-customers distribution)) (format "%.3f" (s/cvm-statistic between-customers distribution))
               (format "%.3f" (s/ad-statistic between-customers distribution))]))

;; The times were drawn from the gamma distribution of the second row.

(book/warning "Parameters estimated from the same data"
              (str "The three tests expect a distribution known in advance. With the mean and the variance taken from the sample "
                   "the p-value is much too large. The first [use case](#a-distribution-with-estimated-parameters) shows the way out. For a normal distribution use `shapiro-wilk-test`."))

(book/warning "Repeated values"
              (str "By default `ks-test-one-sample` drops repeated values, so rounded data lose a part of the sample. Use `:distinct? false` to keep "
                   "them, as R does."))

;; Eight of the 70 values of precipitation repeat another one:

(for [distinct? [true false]]
  (select-keys (s/ks-test-one-sample precipitation (r/distribution :normal {:mu 35 :sd 14}) {:distinct? distinct?}) [:n :d :p-value]))

(book/warning "A sample instead of a distribution"
              (str "A sample `ys` is turned into a distribution which is then treated as the exact truth. Its own randomness is ignored, "
                   "and equal distributions are rejected far too often. Compare two samples with `ks-test-two-samples`."))

(book/examples
 (:p-value (s/ks-test-one-sample [-1.2 -0.3 0.1 0.4 1.5]))
 (:p-value (s/ks-test-one-sample [-1.2 -0.3 0.1 0.4 1.5] (r/distribution :uniform-real {:lower -2 :upper 2})))
 (:p-value (s/ks-test-one-sample [1.2 2.3 3.1 3.4 4.5] r/default-normal {:sides :left}))
 (:n (s/ks-test-one-sample [1 1 2 3] (r/distribution :uniform-real {:lower 0 :upper 4}) {:distinct? false}))
 (:p-value (s/ad-test-one-sample [-1.2 -0.3 0.1 0.4 1.5]))
 (:p-value (s/cvm-test-one-sample [-1.2 -0.3 0.1 0.4 1.5]))
 (:p-value (s/ad-test-one-sample [1 2 3 4] [2 3 4 5 6]))
 (:p-value (s/ad-test-one-sample [1 2 3 4] [2 3 4 5 6] {:bandwidth 0.5}))
 (:stat (s/cvm-test-one-sample [1 2 3 4] [2 3 4 5 6] {:kernel :enumerated}))
 (s/ks-statistic [-1.2 -0.3 0.1 0.4 1.5] r/default-normal {:sorted? true})
 (s/ad-statistic [-1.2 -0.3 0.1 0.4 1.5] r/default-normal {:variant :adr})
 (s/cvm-statistic [-1.2 -0.3 0.1 0.4 1.5] r/default-normal))

;; ## Two samples

(book/defined-functions "Two samples" '[ks-test-two-samples])

;; Do two samples have the same distribution? `ks-test-two-samples` finds any difference: of the centre, of the spread
;; or of the shape. The statistic is the largest vertical distance between both empirical distribution functions:
;;
;; $$D = \max_x \left|\hat{F}_x(x) - \hat{F}_y(x)\right|$$
;;
;; The calls, both return a map:
;;
;; * `(ks-test-two-samples xs ys)`, `(ks-test-two-samples xs ys params)`

(book/parameters [{:name "`xs`, `ys`" :meaning "two independent samples" :values "numbers"}
                  {:name "`:method`" :meaning "the null distribution" :values "`:exact`, the default when the product of the sizes is below 10000, or `:approximate`"}
                  {:name "`:sides`" :meaning "the alternative hypothesis" :values "`:two-sided` (default); `:right` - the function of `xs` lies above, so `xs` is **smaller**; `:left` - `xs` is larger"}
                  {:name "`:distinct?`" :meaning "repeated values" :values "`:ties` (default) - counted exactly; `:jitter` - separated by random noise; `true` - removed from each sample; `false` - ignored"}
                  {:name "`:correct?`" :meaning "the continuity correction of the exact method" :values "`true` (default), `false`"}])

;; The returned map:
;;
;; * `:d`, `:dp`, `:dn` - the largest distance, and the largest ones with `xs` above and below;
;; * `:stat`, also `:KS` - the distance used by `:sides`, for `:approximate` multiplied by $\sqrt{n}$;
;; * `:p-value` - the p-value;
;; * `:nx`, `:ny` - the sizes; `:n` - their sum, for `:approximate` the effective size $n_x n_y / (n_x + n_y)$;
;; * `:method`, `:sides` - the options used.

;; #### Two machines

;; Two machines cut rods of the same mean length. Example data, 60 rods of each, the deviations from the plan in mm:

(def machine-a (vec (r/->seq (r/distribution :normal {:mu 0 :sd 0.5 :rng (r/rng :mersenne 11)}) 60)))

(def machine-b (vec (r/->seq (r/distribution :normal {:mu 0 :sd 1.5 :rng (r/rng :mersenne 15)}) 60)))

(data/data-table {:machine-a machine-a :machine-b machine-b})

;; * **Question**: do the machines work in the same way?
;; * **$H_0$**: the deviations have the same distribution.
;; * **Assumptions**: independent samples of a continuous quantity.

(charts/ecdf [["machine A" machine-a] ["machine B" machine-b]] {:distance? true :title "Deviations of two machines" :x "deviation (mm)"})

(def machines-test (s/ks-test-two-samples machine-a machine-b))

machines-test

;; The null distribution depends on both sizes. For samples this large, Kolmogorov's distribution of $\sqrt{n} D$ is
;; close to it:

(charts/null-distribution (r/distribution :kolmogorov) (:stat (s/ks-test-two-samples machine-a machine-b {:method :approximate}))
                          {:sides :right :title "Kolmogorov distribution" :x "√n D"})

;; **Conclusion**: the machines differ (D = 0.28, p = 0.016). The means agree and machine B spreads more, which a
;; t-test cannot see:

[(:p-value machines-test) (:p-value (s/t-test-two-samples machine-a machine-b))]

(book/examples
 (:p-value (s/ks-test-two-samples [1 2 3 4 5] [4 5 6 7 8]))
 (:p-value (s/ks-test-two-samples [1 2 3 4 5] [4 5 6 7 8] {:sides :right}))
 (:p-value (s/ks-test-two-samples [1 2 3 4 5] [4 5 6 7 8] {:method :approximate}))
 (:p-value (s/ks-test-two-samples [1 2 3 4 5] [4 5 6 7 8] {:distinct? false}))
 (:p-value (s/ks-test-two-samples [1 2 3 4 5] [4 5 6 7 8] {:correct? false}))
 (select-keys (s/ks-test-two-samples [1 1 2] [2 3 3] {:distinct? true}) [:nx :ny]))

;; ## Counts

(book/defined-functions "Counts" '[chisq-test multinomial-likelihood-ratio-test power-divergence-test cressie-read-test freeman-tukey-test
                                   minimum-discrimination-information-test neyman-modified-chisq-test])

;; Do counts of categories differ from the expected ones more than by chance? The same functions answer two questions:
;;
;; * **goodness of fit** - a sequence of counts $O_i$ against proportions $p_i$, with $E_i = n p_i$;
;; * **independence** - a table of counts of two categorical variables. $E_{ij}$ comes from the totals of the row and of
;;   the column:
;;
;; $$E_{ij} = \frac{r_i c_j}{n}$$
;;
;; Pearson's statistic, `chisq-test`:
;;
;; $$\chi^2 = \sum_i \frac{(O_i - E_i)^2}{E_i}$$
;;
;; It belongs to the family of power divergences with the parameter $\lambda$:
;;
;; $$\frac{2}{\lambda(\lambda + 1)} \sum_i O_i \left(\left(\frac{O_i}{E_i}\right)^\lambda - 1\right)$$

(book/table ["function" "λ" "note"]
            [["`chisq-test`" "1" "the usual choice"]
             ["`cressie-read-test`" "2/3" "close to `chisq-test`, a compromise with the next one"]
             ["`multinomial-likelihood-ratio-test`" "0, the limit" "G-test, likelihood ratio"]
             ["`freeman-tukey-test`" "-1/2" "square roots of the counts"]
             ["`minimum-discrimination-information-test`" "-1, the limit" "infinite when a count is 0"]
             ["`neyman-modified-chisq-test`" "-2" "divides by the observed counts, infinite when one is 0"]
             ["`power-divergence-test`" "`:lambda`, default 2/3" "any member"]]
            {:widths [4 2 4]})

;; Under $H_0$ all follow approximately the $\chi^2$ distribution. Its degrees of freedom are the number of the
;; categories minus 1, or (rows - 1)(columns - 1) for a table.
;;
;; The calls, all return a map:
;;
;; * `(chisq-test contingency-table-or-xs)`, `(chisq-test contingency-table-or-xs params)`
;; * `(cressie-read-test contingency-table-or-xs)`, `(cressie-read-test contingency-table-or-xs params)`
;; * `(multinomial-likelihood-ratio-test contingency-table-or-xs)`,
;;   `(multinomial-likelihood-ratio-test contingency-table-or-xs params)`
;; * `(freeman-tukey-test contingency-table-or-xs)`, `(freeman-tukey-test contingency-table-or-xs params)`
;; * `(minimum-discrimination-information-test contingency-table-or-xs)`,
;;   `(minimum-discrimination-information-test contingency-table-or-xs params)`
;; * `(neyman-modified-chisq-test contingency-table-or-xs)`,
;;   `(neyman-modified-chisq-test contingency-table-or-xs params)`
;; * `(power-divergence-test contingency-table-or-xs)`, `(power-divergence-test contingency-table-or-xs params)`

(book/parameters [{:name "`contingency-table-or-xs`" :meaning "the data"
                   :values (str "a sequence of counts; rows of a table or a map as returned by `contingency-table`, see " (book/see "statistics/contingency.clj" "Tables" "Tables") "; or raw values when `:p` is a distribution")}
                  {:name "`:p`" :meaning "for goodness of fit, what is expected" :values "proportions or weights, default all equal; or a distribution of `fastmath.random`"}
                  {:name "`:bins`" :meaning "for a distribution, the bins of the raw values" :values (str "a number, a method or edges, see " (book/see "statistics/histograms.clj" "Histogram" "Histogram"))}
                  {:name "`:ddof`" :meaning "how many parameters of `:p` were estimated from the data, subtracted from the degrees of freedom" :values "an integer, default 0"}
                  {:name "`:lambda`" :meaning "for `power-divergence-test`, $\\lambda$" :values "a number, default 2/3"}
                  {:name "`:sides`" :meaning "the tail of the statistic" :values "`:right` (default)"}
                  {:name "`:alpha`, `:ci-sides`" :meaning "1 minus the level of the intervals and their sides" :values "between 0 and 1, default 0.05; `:two-sided` (default), `:greater`, `:less`"}
                  {:name "`:bootstrap-samples`, `:rng`" :meaning "how the intervals of the proportions are computed" :values "a positive integer, default 1000; a random generator of `fastmath.random`, give a seeded one to get the same intervals again"}])

;; The returned map:
;;
;; * `:stat`, also `:chi2` - the statistic;
;; * `:p-value`, `:df` - the p-value and the degrees of freedom;
;; * `:n` - the sum of the counts;
;; * `:expected` - the expected counts $E$;
;; * `:estimate`, `:confidence-interval` - the observed proportions and their bootstrap intervals;
;; * `:p` - for goodness of fit, the expected proportions;
;; * `:k`, `:r` - for a table, the numbers of rows and columns;
;; * `:yates`, `:yates-p-value` - for a 2×2 table, the result with Yates' continuity correction, the default of R;
;; * `:lambda`, `:alpha`, `:level`, `:sides`, `:test-type`, `:ci-sides` - the options used.

;; #### Is the die fair?

;; Counts of 120 rolls (example data).
;;
;; * **Question**: is every face equally likely?
;; * **$H_0$**: each face has the probability 1/6.
;; * **Assumptions**: independent rolls, every expected count at least about 5.

(def rolls [16 25 17 21 14 27])

(def die-test (s/chisq-test rolls {:rng (r/rng :mersenne 1)}))

die-test

(charts/intervals (map-indexed (fn [face [ci estimate]] [(str (inc face)) (conj ci estimate)]) (map vector (:confidence-interval die-test) (:estimate die-test)))
                  {:reference (/ 1.0 6) :title "Share of each face, 95% bootstrap intervals" :x "share" :y "face"})

(charts/null-distribution (r/distribution :chi-squared {:degrees-of-freedom 5}) (:stat die-test)
                          {:sides :right :title "Chi-squared distribution with 5 degrees of freedom" :x "χ²"})

;; **Conclusion**: the rolls do not contradict a fair die (χ² = 6.8, p = 0.24).

;; #### Is the colour of hair related to sex?

;; Hair colours of 592 students:

(def students (data/dataset :HairEyeColor))

(data/data-table students)

(data/source-note :HairEyeColor)

(def hair-by-sex (reduce (fn [table {:keys [Hair Sex Freq]}] (update table [Sex Hair] (fnil + 0) (long Freq))) {} students))

;; * **Question**: is the distribution of hair colours the same for men and women?
;; * **$H_0$**: hair colour and sex are independent.
;; * **Assumptions**: independent students, every expected count at least about 5.

(def hair-test (s/chisq-test hair-by-sex {:rng (r/rng :mersenne 1)}))

(def hair-residuals (merge-with (fn [observed expected] (/ (- observed expected) (m/sqrt expected))) hair-by-sex (:expected hair-test)))

(charts/heat-table hair-by-sex {:columns ["Black" "Brown" "Red" "Blond"] :colours hair-residuals :diverging? true :color "residual"
                                :title "Hair colour and sex, coloured by the residual" :x "hair" :y "sex" :width 700})

(select-keys hair-test [:stat :df :p-value])

(charts/null-distribution (r/distribution :chi-squared {:degrees-of-freedom 3}) (:stat hair-test)
                          {:sides :right :title "Chi-squared distribution with 3 degrees of freedom" :x "χ²"})

;; **Conclusion**: there is some evidence of a relation (p = 0.046): more women than expected have blond hair. The
;; relation is weak, see [Association](statistics.contingency.html#association):

(s/cramers-v hair-by-sex)

;; #### Members of the family

;; For large counts the members agree. For small ones they do not, and the $\chi^2$ approximation is poor:

(book/table ["function" "die, 120 rolls" "counts 1, 2, 9"]
            (for [[label test] [["`chisq-test`" s/chisq-test] ["`cressie-read-test`" s/cressie-read-test] ["`multinomial-likelihood-ratio-test`" s/multinomial-likelihood-ratio-test]
                                ["`freeman-tukey-test`" s/freeman-tukey-test] ["`minimum-discrimination-information-test`" s/minimum-discrimination-information-test]
                                ["`neyman-modified-chisq-test`" s/neyman-modified-chisq-test]]]
              [label (format "p = %.4f" (:p-value (test rolls))) (format "p = %.4f" (:p-value (test [1 2 9])))])
            {:widths [4 2 2]})

(book/examples
 (:p-value (s/chisq-test [12 18 30]))
 (:p-value (s/chisq-test [12 18 30] {:p [1 2 3]}))
 (:df (s/chisq-test [12 18 30] {:ddof 1}))
 (:p-value (s/chisq-test [[12 18] [25 9]]))
 (:yates-p-value (s/chisq-test [[12 18] [25 9]]))
 (:p-value (s/power-divergence-test [12 18 30] {:lambda 1}))
 (:p-value (s/multinomial-likelihood-ratio-test [12 18 30]))
 (:p-value (s/neyman-modified-chisq-test [0 18 30]))
 (first (:confidence-interval (s/chisq-test [12 18 30] {:rng (r/rng :mersenne 1)})))
 (first (:confidence-interval (s/chisq-test [12 18 30] {:rng (r/rng :mersenne 1) :alpha 0.2 :ci-sides :greater :bootstrap-samples 200}))))

;; ## 2×2 tables

(book/defined-functions "2×2 tables" '[fisher-exact-test mcnemar-test])

;; Two special tests of a table with two rows and two columns, $a, b$ and $c, d$:
;;
;; * `fisher-exact-test` - independent subjects. The question is the one of `chisq-test`, are the rows and the columns
;;   independent, but the p-value is exact for any counts. Given the totals, $a$ follows the hypergeometric
;;   distribution under $H_0$:
;;
;; $$P(a) = \frac{\binom{a+b}{a}\binom{c+d}{c}}{\binom{n}{a+c}}$$
;;
;; * `mcnemar-test` - the same subjects answer twice, the first answer in the rows, the second in the columns. Did the
;;   share of "yes" change? Only the subjects who changed their answer, $b$ and $c$, matter:
;;
;; $$\chi^2 = \frac{(|b - c| - 1)^2}{b + c}$$
;;
;; The calls, all return a map:
;;
;; * `(fisher-exact-test contingency-table)`, `(fisher-exact-test contingency-table params)`
;; * `(mcnemar-test contingency-table)`, `(mcnemar-test contingency-table params)`

(book/parameters [{:name "`contingency-table`" :meaning "the counts" :values "rows `[[a b] [c d]]`, or a map as returned by `contingency-table`, at most two categories of each variable"}
                  {:name "`:sides`" :meaning "for `fisher-exact-test`, the alternative of the odds ratio" :values "`:two-sided` (default), `:greater` - above 1, `:less`"}
                  {:name "`:alpha`" :meaning "for `fisher-exact-test`, 1 minus the level of the interval" :values "between 0 and 1, default 0.05"}
                  {:name "`:exact?`" :meaning "for `mcnemar-test`, use the binomial distribution, better below about 25 changed answers" :values "`false` (default), `true`"}
                  {:name "`:correct?`" :meaning "for `mcnemar-test`, subtract 1 in the formula" :values "`true` (default), `false`"}])

;; The map of `fisher-exact-test`:
;;
;; * `:p-value`, `:stat`, `:n` - the p-value, the count $a$ and the sum of the counts;
;; * `:odds-ratio`, also `:estimate` - the estimate given the totals, a bit closer to 1 than $ad/bc$;
;; * `:confidence-interval` - the exact interval of the odds ratio;
;; * `:alpha`, `:level`, `:sides` - the options used.
;;
;; The map of `mcnemar-test`:
;;
;; * `:stat`, `:p-value` - the statistic, for the exact test $b$, and the p-value of both sides;
;; * `:n` - the number of the changed answers $b + c$;
;; * `:df` - 1, not for the exact test;
;; * `:exact?`, `:correct?` - the options used.

;; #### The lady tasting tea

;; Fisher's example. A lady says she can tell whether milk or tea was poured first. She gets eight cups, knows that four
;; of them had milk first, and points at them:

(def tea [[3 1]
          [1 3]])

;; The rows are the truth, the columns her answers. She found three of the four.
;;
;; * **Question**: is she better than guessing?
;; * **$H_0$**: her answers do not depend on the truth, the odds ratio is 1.
;; * **Assumptions**: both totals are fixed, as here.

(def tea-test (s/fisher-exact-test tea {:sides :greater}))

tea-test

(charts/null-distribution (r/distribution :hypergeometric {:population-size 8 :number-of-successes 4 :sample-size 4}) (:stat tea-test)
                          {:sides :greater :domain [0 4] :title "Correct cups of a guessing person" :x "correct cups"})

;; **Conclusion**: three correct cups are no evidence, guessing gives at least three in 24% of the trials. Only all four
;; would be, with the probability 1/70:

(:p-value (s/fisher-exact-test [[4 0] [0 4]] {:sides :greater}))

;; #### Did the opinion change?

;; 1600 people were asked twice, a month apart, whether they approve of the president's work (Agresti, 1990). The rows
;; are the first answer, the columns the second:

(def approval [[794 86]
               [150 570]])

(charts/heat-table {["approve" "approve"] 794 ["approve" "disapprove"] 86 ["disapprove" "approve"] 150 ["disapprove" "disapprove"] 570}
                   {:title "Two answers of 1600 people" :x "second answer" :y "first answer"})

;; * **Question**: did the share of the approving people change?
;; * **$H_0$**: a change to "disapprove" is as likely as a change to "approve".
;; * **Assumptions**: independent people.

(def approval-test (s/mcnemar-test approval))

approval-test

(charts/null-distribution (r/distribution :chi-squared {:degrees-of-freedom 1}) (:stat approval-test)
                          {:sides :right :title "Chi-squared distribution with 1 degree of freedom" :x "χ²"})

;; **Conclusion**: the approval changed (p < 0.0001), from 55% to 59%:

[(/ (+ 794 86) 1600.0) (/ (+ 794 150) 1600.0)]

;; `chisq-test` of this table answers another question, whether both answers are related. Of course they are.

(book/examples
 (:p-value (s/fisher-exact-test [[10 2] [3 9]]))
 (:p-value (s/chisq-test [[10 2] [3 9]]))
 (:confidence-interval (s/fisher-exact-test [[10 2] [3 9]] {:alpha 0.1}))
 (:p-value (s/fisher-exact-test (s/contingency-table [:a :a :a :b :b :b] [1 1 1 2 2 2])))
 (:p-value (s/mcnemar-test [[10 2] [9 14]]))
 (:p-value (s/mcnemar-test [[10 2] [9 14]] {:correct? false}))
 (:p-value (s/mcnemar-test [[10 2] [9 14]] {:exact? true}))
 (try (s/fisher-exact-test [[1 2 3] [4 5 6]]) (catch Exception e (:expected (ex-data e)))))

;; ## Proportions

(book/defined-functions "Proportions" '[binomial-test binomial-ci binomial-ci-methods])

;; A share of successes was observed: $k$ of $n$ trials. `binomial-test` asks whether the true probability is $p_0$. The
;; p-value is exact, from the binomial distribution, which $k$ follows under $H_0$:
;;
;; $$P(k) = \binom{n}{k} p_0^k (1 - p_0)^{n-k}$$
;;
;; `binomial-ci` computes an interval of the probability, by one of nine methods. With $\hat{p} = k/n$ and the normal
;; quantile $z = z_{1-\alpha/2}$, the best known are:
;;
;; * `:asymptotic`, Wald - the textbook formula and the default. It is too narrow for small $n$ and for $\hat{p}$ close
;;   to 0 or 1:
;;
;; $$\hat{p} \pm z \sqrt{\frac{\hat{p}(1-\hat{p})}{n}}$$
;;
;; * `:wilson` - a good choice for every $n$:
;;
;; $$\frac{1}{1 + z^2/n}\left(\hat{p} + \frac{z^2}{2n} \pm z\sqrt{\frac{\hat{p}(1-\hat{p})}{n} + \frac{z^2}{4n^2}}\right)$$
;;
;; * `:clopper-pearson` - from the binomial distribution itself. It never misses more often than $\alpha$, and is wider
;;   for that.
;;
;; The calls:
;;
;; * `(binomial-test xs)`, `(binomial-test xs maybe-params)` - from the outcomes; returns a map.
;; * `(binomial-test number-of-successes number-of-trials params)` - from the counts, `params` can also be left out;
;;   returns a map.
;; * `(binomial-ci number-of-successes number-of-trials)`, `(binomial-ci number-of-successes number-of-trials method)`,
;;   `(binomial-ci number-of-successes number-of-trials method alpha)` - returns a vector of the lower end, the upper
;;   end and $\hat{p}$; for the method `:all` a map of them.
;; * `binomial-ci-methods` - the sequence of the methods.

(book/parameters [{:name "`xs`, `:true-false-conv`" :meaning "the outcomes, and which of them are successes" :values "a sequence; a value, a set, a map or a function, by default 1 and `true` are successes"}
                  {:name "`number-of-successes`, `number-of-trials`" :meaning "$k$ and $n$" :values "integers, $0 \\le k \\le n$, $n > 0$"}
                  {:name "`:p`" :meaning "$p_0$, the probability under $H_0$" :values "between 0 and 1, default 0.5"}
                  {:name "`:sides`" :meaning "the alternative hypothesis" :values "`:two-sided` (default), `:greater`, `:less`"}
                  {:name "`method`, `:ci-method`" :meaning "the interval"
                   :values (str "`:asymptotic` (default); `:wilson`; `:clopper-pearson`; `:prop.test` - Wilson's with the continuity correction, as `prop.test` of R; "
                                "`:agresti-coull` - the Wald formula around the centre of Wilson's; `:arcsine`, `:logit`, `:probit`, `:cloglog` - the Wald formula on a transformed scale; `:all`")}
                  {:name "`alpha`, `:alpha`" :meaning "1 minus the level of the interval" :values "between 0 and 1, default 0.05"}])

;; The map of `binomial-test`:
;;
;; * `:p-value` - the p-value;
;; * `:stat`, also `:successes`, and `:trials` - $k$ and $n$;
;; * `:estimate`, `:confidence-interval` - $\hat{p}$ and its interval;
;; * `:p`, `:ci-method`, `:alpha`, `:level`, `:sides`, `:test-type` - the options used.

;; #### Are women affected more often?

;; 113 patients with a brain haemorrhage:

(def patients (data/dataset :aSAH))

(data/data-table patients)

(data/source-note :aSAH)

(def genders (map :gender patients))

(frequencies genders)

;; * **Question**: does the illness affect women and men equally often?
;; * **$H_0$**: the probability that a patient is a woman is 0.5.
;; * **Assumptions**: independent patients, not selected by sex.

(def women-test (s/binomial-test genders {:true-false-conv "Female" :ci-method :wilson}))

women-test

(charts/null-distribution (r/distribution :binomial {:trials 113 :p 0.5}) (:stat women-test)
                          {:title "Number of women among 113 patients when both are equally likely" :x "women"})

;; **Conclusion**: women are affected more often: 63% of the patients, with the 95% interval from 54% to 71%
;; (p = 0.008).

;; #### Nine intervals

;; Two successes in 20 trials:

(def nine-intervals (sort-by key (s/binomial-ci 2 20 :all)))

(charts/intervals nine-intervals {:reference 0.0 :title "95% intervals of the probability, 2 successes in 20 trials" :x "probability"})

;; The Wald interval, `:asymptotic`, reaches below 0, which no probability does.

(book/possible-issue "No successes"
                     "With 0 successes, or only successes, the Wald interval has the width 0, as if the probability were known:"
                     (book/examples
                      (s/binomial-ci 0 10)
                      (s/binomial-ci 0 10 :wilson)
                      (s/binomial-ci 0 10 :clopper-pearson)))

(book/examples
 (:p-value (s/binomial-test 15 20))
 (:p-value (s/binomial-test 15 20 {:p 0.6}))
 (:p-value (s/binomial-test 15 20 {:sides :greater}))
 (:confidence-interval (s/binomial-test 15 20 {:sides :greater :ci-method :wilson}))
 (:p-value (s/binomial-test [1 1 0 1 1 1 0 1]))
 (:estimate (s/binomial-test [:yes :no :maybe :yes] {:true-false-conv #{:yes :maybe}}))
 (s/binomial-ci 15 20)
 (s/binomial-ci 15 20 :wilson)
 (s/binomial-ci 15 20 :clopper-pearson 0.1)
 s/binomial-ci-methods)

;; ## Comparison

;; #### Power of the normality tests

;; The share of 500 random samples of 50 values for which each test gives a p-value below 0.05:

(defn random-samples [distribution] (vec (repeatedly 500 (fn [] (vec (r/->seq distribution 50))))))

(def shapes [["normal" (random-samples (r/distribution :normal {:rng (r/rng :mersenne 1)}))]
             ["skewed, gamma with shape 4" (random-samples (r/distribution :gamma {:shape 4 :scale 1 :rng (r/rng :mersenne 2)}))]
             ["heavy tails, t with 3 df" (random-samples (r/distribution :t {:degrees-of-freedom 3 :rng (r/rng :mersenne 3)}))]
             ["light tails, uniform" (random-samples (r/distribution :uniform-real {:rng (r/rng :mersenne 4)}))]])

(defn rejection-rate [test samples] (/ (count (filter (fn [xs] (< (:p-value (test xs)) 0.05)) samples)) 500.0))

(def normality-rates (for [[_ test] normality-tests]
                       (for [[_ samples] shapes] (rejection-rate test samples))))

(book/table (into ["test"] (map first shapes))
            (map (fn [label rates] (into [label] (map (fn [rate] (format "%.2f" rate)) rates))) (keys normality-tests) normality-rates))

;; The first column holds the false alarms, about 0.05 is right. `shapiro-wilk-test` is good against every shape.
;; `skewness-test` misses symmetric shapes with light tails, `jarque-bera-test` misses light tails completely at this
;; size, and the tests of the tails are best only for the tails.

;; #### Coverage of the intervals of a proportion

;; A 95% interval should contain the true probability in 95% of the experiments. For 20 trials this share can be
;; computed exactly, by adding the binomial probabilities of all the counts whose interval contains it:

(defn coverage
  [method]
  (let [intervals (mapv (fn [k] (s/binomial-ci k 20 method)) (range 21))]
    (fn [p]
      (let [counts (r/distribution :binomial {:trials 20 :p p})]
        (s/sum (for [k (range 21) :let [[lower upper] (intervals k)] :when (<= lower p upper)] (r/pdf counts k)))))))

(def coverages (for [method [:asymptotic :wilson :clopper-pearson :agresti-coull]] [(str method) (coverage method)]))

(charts/panels coverages {:domain [0.01 0.99] :y-domain [0.6 1] :levels [["95%" 0.95 :bottom-left]] :title "Coverage of the 95% intervals, 20 trials" :x "true probability" :y "coverage"})

;; The default, `:asymptotic`, misses the truth much more often than promised, above all near 0 and 1. `:wilson` stays
;; around 95%, `:clopper-pearson` always above.

;; ## Use cases

;; #### A distribution with estimated parameters

;; Does the precipitation follow a normal distribution whose mean and variance we estimate from the same 70 values? The
;; estimated distribution lies closer to the sample than the true one, so the usual p-value is too large. Simulate the
;; null distribution instead (a parametric bootstrap):
;;
;; 1. Estimate the parameters and compute the statistic.
;; 2. Draw many samples of the same size from the estimated distribution.
;; 3. For each of them estimate the parameters **again** and compute the statistic.
;; 4. The p-value is the share of the statistics at least as large as the observed one.

;; Step 1:

(defn statistic-of-fit [xs] (s/ad-statistic xs (r/distribution :normal {:mu (s/mean xs) :sd (s/stddev xs)})))

(def observed-statistic (statistic-of-fit precipitation))

;; Steps 2 and 3:

(def simulated-statistics
  (let [rng (r/rng :mersenne 1)]
    (repeatedly 2000 (fn [] (statistic-of-fit (repeatedly 70 (fn [] (r/grandom rng (r/mean fitted-normal) (m/sqrt (r/variance fitted-normal))))))))))

(charts/histogram (s/histogram simulated-statistics 40) {:markers [["observed" observed-statistic]] :title "Statistic of samples from a normal distribution" :x "A²"})

;; Step 4. The data count as one of the samples:

(def simulated-p-value (/ (inc (count (filter (fn [statistic] (>= statistic observed-statistic)) simulated-statistics))) 2001.0))

simulated-p-value

;; The p-value for a distribution known in advance is many times larger and wrong here:

(:p-value (s/ad-test-one-sample precipitation fitted-normal))

;; The precipitation is not normal, and `shapiro-wilk-test` agreed. The same recipe works for every distribution.

;; #### A survey with four answers

;; 200 customers rated a service. A year ago the shares were 40%, 35%, 15% and 10%. Did the opinion change?
;;
;; 1. Test all the shares together.
;; 2. If they changed, look at the residuals to see which.
;; 3. Report the shares with intervals.

(def answers ["very good" "good" "poor" "very poor"])

(def last-year [0.40 0.35 0.15 0.10])

(def this-year [66 68 46 20])

;; Step 1:

(def survey-test (s/chisq-test this-year {:p last-year}))

(select-keys survey-test [:stat :df :p-value])

;; Step 2. The residual is the difference in units of its random variation, beyond ±2 it is notable:

(def survey-residuals (map (fn [observed expected] (/ (- observed expected) (m/sqrt expected))) this-year (:expected survey-test)))

(charts/value-bars (map vector answers survey-residuals) {:title "Residuals of the answers" :x "(observed - expected) / √expected"})

;; Step 3:

(def survey-intervals (map (fn [answer k] [answer (s/binomial-ci k 200 :wilson)]) answers this-year))

(charts/intervals survey-intervals {:row-references (zipmap answers last-year) :title "Shares of the answers with 95% intervals, last year in red" :x "share"})

;; The opinion changed (p = 0.012). "Poor" grew from 15% to 23% of the answers, mostly at the cost of "very good".

;; ## Reference

(reference/reference)
