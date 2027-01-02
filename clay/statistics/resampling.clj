^:kindly/hide-code
(ns statistics.resampling
  (:require [fastmath.stats :as s]
            [fastmath.stats.bootstrap :as boot]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats 'fastmath.stats.bootstrap)

;; # Resampling, power and multiple testing {.unnumbered}

;; How precise is a median, how to test a statistic without a formula, how many observations are enough? This page
;; answers with random samples made of the data, and with the power of a test. This page covers:
;;
;; * **Bootstrap samples**: `bootstrap`, `jackknife` and `jackknife+`, new samples made of the data or of a model.
;; * **Statistic of the samples**: `bootstrap-stats`, the standard error and the bias of any statistic.
;; * **Bootstrap intervals**: seven confidence intervals, from `ci-percentile` to `ci-bca`.
;; * **Permutation test**: `permutation-test`, a test of any statistic of two groups or more.
;; * **Power**: `power-analysis`, the size of a sample, the detectable effect or the power of a test.
;; * **Multiple testing**: `adjust-p-values`, when many tests are done at once.
;; * **Comparison**: how often the bootstrap intervals contain the truth.
;; * **Use cases**: an interval of a correlation, and an experiment planned and evaluated.
;;
;; The bootstrap functions are in the namespace `fastmath.stats.bootstrap`, the others in `fastmath.stats`.

(require '[fastmath.stats :as s]
         '[fastmath.stats.bootstrap :as boot]
         '[fastmath.core :as m]
         '[fastmath.random :as r])

;; ## Bootstrap samples

(book/defined-functions "Bootstrap samples" '[fastmath.stats.bootstrap/bootstrap fastmath.stats.bootstrap/jackknife fastmath.stats.bootstrap/jackknife+])

;; How much would a statistic change if we collected the data again? We can't, but the sample is the best picture of the
;; population we have. The **bootstrap** draws new samples of the same size from the sample itself, with replacement, so
;; some values repeat and some are missing. The statistic is then computed for each of them.
;;
;; * `bootstrap` draws the samples: from the data, from a smoothed version of them or from a model.
;; * `jackknife` makes $n$ samples, each without one of the values. No randomness, but it works well only for smooth
;;   statistics such as the mean, not for the median.
;; * `jackknife+` makes $n$ samples, each with one of the values doubled.
;;
;; The calls:
;;
;; * `(bootstrap input)` - 500 samples; returns a map.
;; * `(bootstrap input params-or-statistic)` - a function is the statistic, a map holds the options; returns a map.
;; * `(bootstrap input statistic params)` - with both; returns a map.
;; * `(jackknife vs)`, `(jackknife+ vs)` - return a sequence of samples.

(book/parameters [{:name "`input`" :meaning "the data"
                   :values "numbers, or any other values, e.g. keywords or pairs; a map `{:data … :model …}` to draw from a model: a distribution of `fastmath.random` or a function without arguments"}
                  {:name "`statistic`" :meaning "computed for the data and for each sample" :values "a function of a sample returning a number, default none"}
                  {:name "`:samples`, `:size`" :meaning "the number of the samples and the size of each" :values "positive integers, default 500 and the size of the data"}
                  {:name "`:rng`" :meaning "the random generator" :values "a generator of `fastmath.random`, give a seeded one to get the same samples again. It also draws from a distribution given as `:model`, without it the distribution uses its own generator"}
                  {:name "`:smoothing`" :meaning "makes new values, not only the observed ones"
                   :values "none (default); `:kde` - drawn from a density estimate; `:gaussian` - with normal noise of the size of the standard error of the mean"}
                  {:name "`:kernel`, `:bandwidth`" :meaning "for `:kde`, the density estimate" :values "`:gaussian` (default) or another density kernel; a positive number, estimated by default"}
                  {:name "`:method`" :meaning "how to draw"
                   :values "independently (default); `:jackknife`, `:jackknife+` - the functions above; `:systematic`, `:stratified` and other methods of `fastmath.random/->seq`, for a model or `:kde`"}
                  {:name "`:antithetic?`" :meaning "draw the samples in opposite pairs, low values against high ones" :values "`false` (default), `true`"}
                  {:name "`:include?`" :meaning "add the data as the first sample" :values "`false` (default), `true`"}
                  {:name "`:dimensions`" :meaning "`:multi` - the data are several samples, each is drawn separately" :values "none (default), `:multi`"}
                  {:name "`:distribution`" :meaning "how to represent the data" :values "`:real-discrete-distribution` (default), `:integer-discrete-distribution`, `:categorical-distribution`"}
                  {:name "`vs`" :meaning "the data for the jackknife" :values "a sequence, a vector for `jackknife+`"}])

;; The returned map holds `:data`, `:model` and `:samples`. With a statistic it has also the keys of
;; [bootstrap-stats](#statistic-of-the-samples).

;; #### Samples of a small sample

(:samples (boot/bootstrap [1 2 3 4 5] {:samples 3 :rng (r/rng :mersenne 1)}))

;; About 37% of the values are missing in a sample, because each draw misses a given value with the probability
;; $1 - 1/n$:

(m/approx (m/pow (- 1 (/ 1.0 100)) 100) 3)

;; #### Kinds of samples

;; Four ways to draw one sample of the eruption times of a geyser, with the data as ticks:

(def eruptions (data/dataset :faithful))

(data/data-table eruptions)

(data/source-note :faithful)

(def eruption-times (map :eruptions eruptions))

(defn one-sample [input options] (first (:samples (boot/bootstrap input (assoc options :samples 1 :rng (r/rng :mersenne 2))))))

(def kinds-of-samples
  {"from the data" (one-sample eruption-times {})
   ":smoothing :kde" (one-sample eruption-times {:smoothing :kde})
   ":smoothing :kde, :bandwidth 0.1" (one-sample eruption-times {:smoothing :kde :bandwidth 0.1})
   "from a normal model" (one-sample {:data eruption-times :model (r/distribution :normal {:mu (s/mean eruption-times) :sd (s/stddev eruption-times)})} {})})

(charts/arrange (for [[label values] kinds-of-samples]
                  (charts/histogram (s/histogram values 25 [0 7]) {:rug eruption-times :title label :x "eruption time (min)"}))
                {:columns 2})

;; The first three keep both groups of eruptions. The normal model is wrong for these data: it loses the gap and makes
;; eruptions which never happen. A model helps only when it is right.

;; #### Several groups

;; With `:dimensions :multi` each group is resampled separately and the statistic gets a vector of groups:

(:samples (boot/bootstrap [[1 2 3] [10 20]] {:samples 2 :dimensions :multi :rng (r/rng :mersenne 1)}))

(book/examples
 (boot/jackknife [1 2 3])
 (boot/jackknife+ [1 2 3])
 (count (:samples (boot/bootstrap [1 2 3])))
 (:samples (boot/bootstrap [:a :b :c] {:samples 2 :rng (r/rng :mersenne 1)}))
 (:samples (boot/bootstrap [1 2 3 4] {:samples 2 :size 3 :rng (r/rng :mersenne 1)}))
 (:samples (boot/bootstrap [1 2 3 4] {:samples 1 :include? true :rng (r/rng :mersenne 1)}))
 (:samples (boot/bootstrap [1 2 3 4] {:samples 2 :antithetic? true :rng (r/rng :mersenne 1)}))
 (:samples (boot/bootstrap [1 2 3 4] {:samples 1 :distribution :integer-discrete-distribution :rng (r/rng :mersenne 1)}))
 (:samples (boot/bootstrap [1 2 3 4] {:method :jackknife})))

;; ## Statistic of the samples

(book/defined-functions "Statistic of the samples" '[fastmath.stats.bootstrap/bootstrap-stats])

;; The values $t^*_1, \dots, t^*_B$ of a statistic for the $B$ bootstrap samples show how it varies. Their standard
;; deviation estimates its **standard error**, and their mean minus the value $t_0$ for the data its **bias**:
;;
;; $$\widehat{SE} = \text{sd}(t^*), \quad \widehat{\text{bias}} = \bar{t^*} - t_0$$
;;
;; `bootstrap` with a statistic calls `bootstrap-stats` itself. Call it to compute another statistic of the same
;; samples.
;;
;; The call:
;;
;; * `(bootstrap-stats input statistic)` - returns the map `input` with new keys. In the reference `input` is written as
;;   its keys `data` and `samples`.

(book/parameters [{:name "`input`" :meaning "the result of `bootstrap`" :values "a map with `:data` and `:samples`"}
                  {:name "`statistic`" :meaning "the statistic" :values "a function of a sample returning a number"}])

;; The new keys:
;;
;; * `:t0` - the statistic of the data;
;; * `:ts` - the statistic of each sample;
;; * `:stddev`, `:variance` - of `:ts`. `:stddev` is the standard error of the statistic;
;; * `:bias` - the estimated bias;
;; * `:mean`, `:median` - of `:ts`;
;; * `:sem` - `:stddev` divided by the root of the size of the data. Not the standard error of the statistic, use
;;   `:stddev`;
;; * `:statistic` - the function.

;; #### How precise is the median?

;; The protein S100B in the blood of 41 patients with a poor outcome of a brain haemorrhage. The values are skewed, and
;; there is no simple formula for the standard error of their median:

(def patients (data/dataset :aSAH))

(data/data-table patients)

(data/source-note :aSAH)

(defn marker [outcome] (map :s100b (filter (fn [patient] (= outcome (:outcome patient))) patients)))

(def poor-outcome (marker "Poor"))

(def mean-bootstrap (boot/bootstrap poor-outcome s/mean {:samples 2000 :rng (r/rng :mersenne 1)}))

(def median-bootstrap (boot/bootstrap-stats mean-bootstrap s/median))

;; The returned map without the samples, their statistics, the model and the function:

(dissoc mean-bootstrap :samples :ts :model :statistic)

(charts/arrange [(charts/histogram (s/histogram (:ts mean-bootstrap) 40) {:markers [["data" (:t0 mean-bootstrap)]] :title "Mean of 2000 samples" :x "S100B (µg/l)"})
                 (charts/histogram (s/histogram (:ts median-bootstrap) 40) {:markers [["data" (:t0 median-bootstrap)]] :title "Median of 2000 samples" :x "S100B (µg/l)"})]
                {:columns 2})

(book/table ["statistic" "value" "standard error" "bias"]
            (for [[label {:keys [t0 stddev bias]}] [["mean" mean-bootstrap] ["median" median-bootstrap]]]
              [label (format "%.3f" t0) (format "%.3f" stddev) (format "%.4f" bias)]))

;; For the mean there is a formula, `sem`, and the bootstrap agrees with it:

[(:stddev mean-bootstrap) (s/sem poor-outcome)]

;; The median of a sample is one of a few observed values, so its histogram has gaps. `:smoothing :kde` fills them.

;; #### Standard error by the jackknife

;; The samples of the jackknife are almost equal, so their spread is small and needs a factor:
;;
;; $$\widehat{SE} = \frac{n - 1}{\sqrt{n}}\, \text{sd}(t^*)$$

(def jackknife-mean (boot/bootstrap poor-outcome s/mean {:method :jackknife}))

(let [n (count poor-outcome)]
  (* (/ (dec n) (m/sqrt n)) (:stddev jackknife-mean)))

;; For the mean it equals `sem`.

(book/examples
 (:t0 (boot/bootstrap [1 2 3 4 10] s/mean {:rng (r/rng :mersenne 1)}))
 (m/approx (:stddev (boot/bootstrap [1 2 3 4 10] s/mean {:rng (r/rng :mersenne 1)})) 3)
 (m/approx (s/sem [1 2 3 4 10]) 3)
 (:ts (boot/bootstrap [1 2 3 4 10] s/median {:samples 5 :rng (r/rng :mersenne 1)}))
 (:ts (boot/bootstrap-stats {:data [1 2 3] :samples [[1 1 2] [2 3 3]]} s/maximum)))

;; ## Bootstrap intervals

(book/defined-functions "Bootstrap intervals" [["from the samples" '[fastmath.stats.bootstrap/ci-percentile fastmath.stats.bootstrap/ci-basic fastmath.stats.bootstrap/ci-normal
                                                                    fastmath.stats.bootstrap/ci-t fastmath.stats.bootstrap/ci-bc fastmath.stats.bootstrap/ci-bca
                                                                    fastmath.stats.bootstrap/ci-studentized fastmath.stats.bootstrap/ci-mad-median]]
                                               ["from ready replicates" '[percentile-bca-extent percentile-bc-extent]]])

;; A confidence interval of a statistic, computed from its values $t^*$ for the bootstrap samples. $q_p$ is the quantile
;; of the order $p$ of $t^*$, and $t_0$ is the statistic of the data:
;;
;; * `ci-percentile` - the middle 95% of $t^*$. The simplest one:
;;
;; $$\left[q_{\alpha/2},\ q_{1-\alpha/2}\right]$$
;;
;; * `ci-basic` - the same distances, reflected at $t_0$. It can leave the range of possible values:
;;
;; $$\left[2t_0 - q_{1-\alpha/2},\ 2t_0 - q_{\alpha/2}\right]$$
;;
;; * `ci-normal` - assumes that $t^*$ is normal and removes the bias:
;;
;; $$t_0 - \widehat{\text{bias}} \pm z_{1-\alpha/2}\, \widehat{SE}$$
;;
;; * `ci-t` - centred at $t_0$, with the quantile of Student's t distribution with $B - 1$ degrees of freedom:
;;
;; $$t_0 \pm t_{1-\alpha/2,\,B-1}\, \widehat{SE}$$
;;
;; * `ci-bca` - the quantiles of other orders, corrected for the bias ($z_0$) and for the skewness (the acceleration
;;   $a$). $\Phi$ is the normal distribution function. The best default for skewed statistics:
;;
;; $$\left[q_{p(\alpha/2)},\ q_{p(1-\alpha/2)}\right], \quad p(\beta) = \Phi\left(z_0 + \frac{z_0 + z_\beta}{1 - a(z_0 + z_\beta)}\right)$$
;;
;; * `ci-bc` - the same without the acceleration, $a = 0$.
;; * `ci-studentized` - uses the distance in standard deviations of each sample, $z^* = (t^* - t_0)/s^*$. For the mean
;;   and other statistics whose standard error is proportional to the standard deviation $s$ of the data:
;;
;; $$\left[t_0 - s\, q_{1-\alpha/2}(z^*),\ t_0 - s\, q_{\alpha/2}(z^*)\right]$$
;;
;; * `ci-mad-median` - the median of $t^*$ and its median absolute deviation. A band of the spread without a level, not
;;   a confidence interval.
;;
;; `percentile-bca-extent` and `percentile-bc-extent` of `fastmath.stats` take a sequence of $t^*$ made elsewhere. They
;; use its mean in place of $t_0$ and percents in place of `alpha`.
;;
;; The calls:
;;
;; * `(ci-percentile boot-data)`, `(ci-percentile boot-data alpha)`,
;;   `(ci-percentile boot-data alpha estimation-strategy)`. The same three for `ci-basic`, `ci-bc`, `ci-bca` and
;;   `ci-studentized`; return a vector of the lower end, the upper end and $t_0$.
;; * `(ci-normal boot-data)`, `(ci-normal boot-data alpha)`, and the same for `ci-t`; return the same vector.
;; * `(ci-mad-median boot-data)` - returns a vector of the lower end, the upper end and the median of $t^*$.
;; * `(percentile-bca-extent vs)`, `(percentile-bca-extent vs p)`, `(percentile-bca-extent vs p1 p2)`,
;;   `(percentile-bca-extent vs p1 p2 estimation-strategy)`,
;;   `(percentile-bca-extent vs p1 p2 accel estimation-strategy)` - return a vector of the lower end, the upper end and
;;   the mean of `vs`.
;; * `(percentile-bc-extent vs)`, `(percentile-bc-extent vs p)`, `(percentile-bc-extent vs p1 p2)`,
;;   `(percentile-bc-extent vs p1 p2 estimation-strategy)` - the same without the acceleration.

(book/parameters [{:name "`boot-data`" :meaning "the result of `bootstrap` with a statistic, or of `bootstrap-stats`" :values "a map with `:t0` and `:ts`; `ci-studentized` needs also `:data` and `:samples`, `ci-bca` uses `:data` and `:statistic` when present"}
                  {:name "`alpha`" :meaning "1 minus the level of the interval" :values "between 0 and 1, default 0.05"}
                  {:name "`estimation-strategy`" :meaning "the definition of the quantiles" :values (str "`:legacy` (default) or `:r1` to `:r9`, see " (book/see "statistics/location_spread.clj" "Quantiles"))}
                  {:name "`vs`" :meaning "values of the statistic for the samples" :values "numbers"}
                  {:name "`p`, `p1`, `p2`" :meaning "the percents of both ends, `p` means `p` and 100 - `p`" :values "between 0 and 100, default 2.5"}
                  {:name "`accel`" :meaning "the acceleration $a$" :values "a number, estimated from `vs` by default"}])

;; #### Intervals of the mean and of the median

(def interval-methods
  {"`ci-percentile`" boot/ci-percentile "`ci-basic`" boot/ci-basic "`ci-normal`" boot/ci-normal "`ci-t`" boot/ci-t
   "`ci-bc`" boot/ci-bc "`ci-bca`" boot/ci-bca "`ci-studentized`" boot/ci-studentized})

(defn intervals-of [bootstrap-result] (for [[label interval] interval-methods] [(subs label 1 (dec (count label))) (interval bootstrap-result)]))

(charts/arrange [(charts/intervals (intervals-of mean-bootstrap) {:title "Mean" :x "S100B (µg/l)"})
                 (charts/intervals (intervals-of median-bootstrap) {:title "Median" :x "S100B (µg/l)"})]
                {:columns 2 :height 420 :title "95% bootstrap intervals"})

;; The data have a long right tail, so the mean is less certain upwards. `ci-bca` and `ci-studentized` see it: their
;; upper parts are longer. `ci-basic` points in the opposite direction.

(boot/ci-bca mean-bootstrap)

;; #### Level and number of samples

;; A smaller `alpha` widens the interval:

(map (fn [alpha] [alpha (boot/ci-bca mean-bootstrap alpha)]) [0.2 0.05 0.01])

;; The ends of the interval depend on the random samples. Five generators, 200 samples and then 5000 samples each. The
;; numbers are the standard deviations of the upper end:

(for [samples [200 5000]]
  [samples (s/stddev (for [seed (range 5)]
                       (second (boot/ci-percentile (boot/bootstrap poor-outcome s/mean {:samples samples :rng (r/rng :mersenne seed)})))))])

;; Use at least 1000 samples for an interval. More samples make the interval repeatable, not more precise: its width
;; comes from the size of the data.

(book/warning "A small sample stays small"
              "The bootstrap knows only the values it has. For about ten skewed values most of the intervals are too narrow, see [Comparison](#comparison).")

(book/examples
 (boot/ci-percentile {:t0 3.0 :ts [1 2 3 4 5 6 7]})
 (boot/ci-percentile {:t0 3.0 :ts [1 2 3 4 5 6 7]} 0.3)
 (boot/ci-percentile {:t0 3.0 :ts [1 2 3 4 5 6 7]} 0.3 :r1)
 (boot/ci-basic {:t0 3.0 :ts [1 2 3 4 5 6 7]} 0.3 :r1)
 (boot/ci-normal {:t0 3.0 :ts [1 2 3 4 5 6 7]} 0.3)
 (boot/ci-t {:t0 3.0 :ts [1 2 3 4 5 6 7]} 0.3)
 (boot/ci-bc {:t0 3.0 :ts [1 2 3 4 5 6 7]} 0.3)
 (boot/ci-bca {:t0 3.0 :ts [1 2 3 4 5 6 7]} 0.3)
 (boot/ci-mad-median {:ts [1 2 3 4 5 6 7]})
 (s/percentile-bca-extent [1 2 3 4 5 6 7 20])
 (s/percentile-bca-extent [1 2 3 4 5 6 7 20] 15)
 (s/percentile-bca-extent [1 2 3 4 5 6 7 20] 15 85 :r7)
 (s/percentile-bca-extent [1 2 3 4 5 6 7 20] 15 85 0.1 :r7)
 (s/percentile-bc-extent [1 2 3 4 5 6 7 20] 15 85))

;; ## Permutation test

(book/defined-functions "Permutation test" '[permutation-test])

;; Do two groups differ in a statistic for which no ready test exists? If the group does not matter ($H_0$), the labels
;; of the groups could be exchanged. The test exchanges them many times and counts how often the statistic $T^*$ is at
;; least as extreme as the observed $T$. No distribution of the values is assumed:
;;
;; $$p = \frac{1 + \#\{T^* \ge T\}}{1 + B}$$
;;
;; This is the p-value of the upper tail for $B$ random permutations. The one of two sides is twice the smaller tail.
;; When all the different permutations fit in `:samples`, each is used once and the p-value is exact.
;;
;; The calls, both return a map:
;;
;; * `(permutation-test groups statistic)`, `(permutation-test groups statistic params)`

(book/parameters [{:name "`groups`" :meaning "the samples" :values "a sequence of at least two sequences"}
                  {:name "`statistic`" :meaning "what to compare" :values "a function of the vector of groups returning a number"}
                  {:name "`:sides`" :meaning "which values are extreme" :values "`:two-sided` (default); `:greater`, also for statistics which grow with any difference, such as F; `:less`"}
                  {:name "`:samples`" :meaning "the largest number of permutations" :values "a positive integer, default 9999"}
                  {:name "`:paired?`" :meaning "exchange only the values of the same subject, at the same position" :values "`false` (default), `true`"}
                  {:name "`:rng`" :meaning "the random generator" :values "a generator of `fastmath.random`, give a seeded one to get the same p-value again"}])

;; The returned map:
;;
;; * `:stat` - the statistic of the data;
;; * `:p-value` - the p-value, never 0;
;; * `:permutations`, `:exact?` - how many permutations were used, and whether these are all;
;; * `:paired?`, `:sides` - the options used.

;; #### Difference of medians

;; * **Question**: is the median of the protein higher in patients with a poor outcome?
;; * **$H_0$**: the distribution of the protein does not depend on the outcome.
;; * **Assumptions**: independent patients.

(def good-outcome (marker "Good"))

(charts/groups [["good" good-outcome] ["poor" poor-outcome]] {:title "Protein in the blood by outcome" :x "outcome" :y "S100B (µg/l)"})

(defn difference-of-medians [[xs ys]] (- (s/median xs) (s/median ys)))

(def marker-test (s/permutation-test [poor-outcome good-outcome] difference-of-medians {:sides :greater :rng (r/rng :mersenne 1)}))

marker-test

;; To see the null distribution, exchange the labels ourselves 2000 times:

(def differences-without-effect
  (let [rng (r/rng :mersenne 2)
        all-values (vec (concat poor-outcome good-outcome))]
    (repeatedly 2000 (fn []
                       (let [shuffled (map all-values (m/order (repeatedly (count all-values) (fn [] (r/drandom rng)))))]
                         (difference-of-medians (split-at (count poor-outcome) shuffled)))))))

(charts/histogram (s/histogram differences-without-effect 30) {:markers [["observed" (:stat marker-test)]]
                                                               :title "Differences of the medians when the labels are random" :x "difference (µg/l)"})

;; **Conclusion**: the median is higher by 0.19 µg/l in patients with a poor outcome (p = 0.0001). None of the 9999
;; permutations gave such a difference, so this is the smallest p-value they can give.

;; #### Paired samples

;; Ten patients took two drugs. Only the two values of one patient can be exchanged, which gives $2^{10} = 1024$
;; permutations, so the test is exact:

(def sleep (data/dataset :sleep))

(data/data-table sleep)

(data/source-note :sleep)

(def extra-sleep (map (fn [drug] (map :extra (filter (fn [row] (== drug (:group row))) sleep))) [2 1]))

(defn difference-of-means [[xs ys]] (- (s/mean xs) (s/mean ys)))

(s/permutation-test extra-sleep difference-of-means {:paired? true})

;; The paired t-test gives a similar answer, p = 0.003.

(book/examples
 (:p-value (s/permutation-test [[1 2 3] [4 5 6]] difference-of-means))
 (:permutations (s/permutation-test [[1 2 3] [4 5 6]] difference-of-means))
 (:p-value (s/permutation-test [[1 2 3] [4 5 6]] difference-of-means {:sides :less}))
 (:p-value (s/permutation-test [[1 2 3] [4 5 6] [7 8 9]] (comp :F s/one-way-anova-test) {:sides :greater}))
 (:exact? (s/permutation-test [[1 2 3] [4 5 6]] difference-of-means {:samples 10}))
 (:p-value (s/permutation-test [[1 2 3 5] [4 5 6 9]] difference-of-means {:samples 50 :rng (r/rng :mersenne 1)})))

;; ## Power

(book/defined-functions "Power" '[power-analysis])

;; The **power** of a test is the probability that it finds an effect which exists. Four numbers depend on each other:
;; the size of the sample, the size of the effect, the significance level `:alpha` and the power. `power-analysis` takes
;; three of them and finds the fourth. Use it **before** an experiment to choose the size of the sample, usually for the
;; power 0.8 or 0.9.
;;
;; For the t-test the statistic follows, when the effect exists, the noncentral t distribution. With $d$, the size of
;; the effect, and $n$ values in each of two groups, the upper tail of the power is
;;
;; $$P\left(T_{\nu,\delta} > t_{1-\alpha/2,\nu}\right), \quad \nu = 2(n - 1), \quad \delta = d\sqrt{n/2}$$

(book/table ["test" "effect size" "`:n` counts" "function of the test"]
            [["`:t-one-sample`" "Cohen's d, the distance of the mean in standard deviations" "values" "`t-test-one-sample`"]
             ["`:t-paired`" "Cohen's d of the differences" "pairs" "`t-test-two-samples` with `:paired?`"]
             ["`:t-two-samples`" "Cohen's d" "values in **each** group" "`t-test-two-samples` with `:equal-variances?`"]
             ["`:anova`" "Cohen's f" "values in **each** group" "`one-way-anova-test`"]
             ["`:chisq`" "Cohen's w" "all the observations" "`chisq-test`"]
             ["`:correlation`" "r" "pairs" "`correlation-test`"]]
            {:widths [2 4 3 4]})

;; What the effect sizes mean is on the pages [Effect size](statistics.effect_size.html) and
;; [Contingency tables](statistics.contingency.html#association).
;;
;; The call:
;;
;; * `(power-analysis test params)` - returns a map. In the reference `params` is written as its keys.

(book/parameters [{:name "`test`" :meaning "the test" :values "one of the table above"}
                  {:name "`:n`" :meaning "the size of the sample, as counted in the table" :values "at least 2, 4 for `:correlation`, 1 for `:chisq`"}
                  {:name "`:effect-size`" :meaning "the size of the effect" :values "a number, between -1 and 1 for `:correlation`"}
                  {:name "`:power`" :meaning "the probability to find the effect" :values "between 0 and 1"}
                  {:name "`:alpha`" :meaning "the significance level" :values "between 0 and 1, default 0.05 when another option is missing"}
                  {:name "`:sides`" :meaning "for the t-tests and the correlation, the alternative" :values "`:two-sided` (default), `:greater`, `:less`"}
                  {:name "`:k`" :meaning "for `:anova`, the number of groups, required" :values "at least 2"}
                  {:name "`:df`" :meaning "for `:chisq`, the degrees of freedom, required" :values "at least 1"}])

;; The returned map holds `:test` and all the options, with the missing one filled in.

;; #### How many observations?

;; To find a medium difference of two groups, $d = 0.5$, with the probability 0.8:

(s/power-analysis :t-two-samples {:effect-size 0.5 :power 0.8})

;; Round `:n` up: 64 in each group, 128 together. Halving the effect needs four times as many:

(:n (s/power-analysis :t-two-samples {:effect-size 0.25 :power 0.8}))

(def power-by-size (for [d [0.2 0.5 0.8]] [(str "d = " d) (fn [n] (:power (s/power-analysis :t-two-samples {:effect-size d :n n})))]))

(charts/functions power-by-size {:domain [2 200] :levels [["power 0.8" 0.8]] :y-domain [0 1] :title "Power of the two-sample t-test" :x "values in each group" :y "power"})

;; #### What can a small sample find?

;; With 10 patients in a paired experiment, only an effect of one standard deviation is found with the probability 0.8:

(:effect-size (s/power-analysis :t-paired {:n 10 :power 0.8}))

;; #### Simulation agrees

;; Two thousand experiments with 20 values in each group and $d = 0.5$, the share of p-values below 0.05 against the
;; computed power:

(def simulated-power
  (let [rng (r/rng :mersenne 1)
        sample (fn [mean] (repeatedly 20 (fn [] (r/grandom rng mean 1.0))))]
    (/ (count (filter (fn [_] (< (:p-value (s/t-test-two-samples (sample 0.5) (sample 0.0) {:equal-variances? true})) 0.05)) (range 2000))) 2000.0)))

[simulated-power (:power (s/power-analysis :t-two-samples {:effect-size 0.5 :n 20}))]

;; An experiment this small misses a medium effect in two of three cases.

(book/warning "Not after the experiment"
              "The power computed from the observed effect only repeats the p-value. After an experiment look at the confidence interval.")

(book/examples
 (:n (s/power-analysis :t-one-sample {:effect-size 0.5 :power 0.9}))
 (:n (s/power-analysis :t-two-samples {:effect-size 0.5 :power 0.8 :sides :greater}))
 (:n (s/power-analysis :anova {:effect-size 0.25 :power 0.8 :k 3}))
 (:n (s/power-analysis :chisq {:effect-size 0.3 :power 0.8 :df 3}))
 (:n (s/power-analysis :correlation {:effect-size 0.3 :power 0.8}))
 (:alpha (s/power-analysis :t-two-samples {:n 20 :effect-size 0.8 :power 0.8}))
 (:n (s/power-analysis :t-two-samples {:effect-size 0 :power 0.8}))
 (try (s/power-analysis :anova {:effect-size 0.25 :power 0.8}) (catch Exception e (ex-message e))))

;; ## Multiple testing

(book/defined-functions "Multiple testing" '[adjust-p-values])

;; When every $H_0$ is true, one test gives $p < 0.05$ in 5% of the cases, but at least one of 20 independent tests in
;; 64%:

(m/approx (- 1 (m/pow 0.95 20)) 2)

;; `adjust-p-values` makes the p-values larger, so that comparing them with 0.05 is right again. There are two goals:
;;
;; * the **family-wise error rate** - the probability of any false alarm. For a few planned tests.
;; * the **false discovery rate** - the share of false alarms among the findings. For many tests, when some false
;;   alarms are acceptable.
;;
;; With the ordered p-values $p_{(1)} \le \dots \le p_{(m)}$ of $m$ tests:

(book/table ["method" "controls" "adjusted $p_{(i)}$" "valid for"]
            [["`:holm`, default" "family-wise rate" "$\\max_{j \\le i}\\, (m - j + 1)\\, p_{(j)}$" "any tests"]
             ["`:bonferroni`" "family-wise rate" "$m\\, p_{(i)}$" "any tests, never better than `:holm`"]
             ["`:hochberg`" "family-wise rate" "$\\min_{j \\ge i}\\, (m - j + 1)\\, p_{(j)}$" "independent or positively dependent tests"]
             ["`:bh`" "false discovery rate" "$\\min_{j \\ge i}\\, \\frac{m}{j}\\, p_{(j)}$" "independent or positively dependent tests"]
             ["`:by`" "false discovery rate" "`:bh` times $\\sum_{j=1}^m 1/j$" "any tests"]]
            {:widths [3 3 4 4]})

;; Every result is at most 1.
;;
;; The calls, both return a vector in the order of `ps`:
;;
;; * `(adjust-p-values ps)`, `(adjust-p-values ps method)`

(book/parameters [{:name "`ps`" :meaning "the p-values" :values "numbers between 0 and 1; `NaN` stays `NaN` and does not count as a test"}
                  {:name "`method`" :meaning "how the p-values are adjusted" :values "`:holm` (default), `:bonferroni`, `:hochberg`, `:bh`, `:by`"}])

;; #### One experiment, many tests

;; Two hundred tests, 30 of them with an effect of one standard deviation, 20 values in each group:

(def many-p-values
  (let [rng (r/rng :mersenne 4)
        sample (fn [mean] (repeatedly 20 (fn [] (r/grandom rng mean 1.0))))]
    (vec (for [i (range 200)] (:p-value (s/t-test-two-samples (sample (if (< i 30) 1.0 0.0)) (sample 0.0)))))))

(defn below-005 [ps] (count (filter (fn [p] (<= p 0.05)) ps)))

(book/table ["method" "effects found, of 30" "false alarms, of 170"]
            (for [[label ps] (cons ["not adjusted" many-p-values] (for [method [:bonferroni :holm :hochberg :by :bh]] [(str "`" method "`") (s/adjust-p-values many-p-values method)]))]
              [label (below-005 (take 30 ps)) (below-005 (drop 30 ps))]))

;; Without the adjustment a quarter of the findings are false. The family-wise methods remove the false alarms, but find
;; only 2 of the 30 effects. `:bh` finds more than a half of them for one false alarm.

(charts/functions (for [[label ps] [["not adjusted" many-p-values] [":bh" (s/adjust-p-values many-p-values :bh)] [":holm" (s/adjust-p-values many-p-values :holm)]]
                        :let [sorted-ps (vec (sort ps))]]
                    [label (fn [i] (sorted-ps (min 199 (long i))))])
                  {:domain [0 80] :title "The 80 smallest p-values of 200" :x "order" :y "p-value"})

(book/examples
 (s/adjust-p-values [0.01 0.02 0.03])
 (s/adjust-p-values [0.03 0.01 0.02] :bonferroni)
 (s/adjust-p-values [0.01 0.02 0.03] :hochberg)
 (s/adjust-p-values [0.01 0.02 0.03] :bh)
 (map (fn [p] (m/approx p 4)) (s/adjust-p-values [0.01 0.02 0.03] :by))
 (s/adjust-p-values [0.01 ##NaN 0.04])
 (s/adjust-p-values []))

;; ## Comparison

;; How often does a 95% interval contain the true value? Repeat an experiment 400 times, each with 400 bootstrap
;; samples, and count. The data are skewed, from the exponential distribution with the mean 1, and the statistic is the
;; mean:

(def skewed (r/distribution :exponential {:mean 1 :rng (r/rng :mersenne 1)}))

(defn coverages
  [size]
  (let [rng (r/rng :mersenne 1)
        methods (assoc interval-methods "`fastmath.stats/ci`" (fn [{:keys [data]}] (s/ci data)))
        hits (for [_ (range 400)
                   :let [result (boot/bootstrap (vec (r/->seq skewed size)) s/mean {:samples 400 :rng rng})]]
               (for [[_ interval] methods :let [[lower upper] (interval result)]] (if (<= lower 1.0 upper) 1 0)))]
    (zipmap (keys methods) (map s/mean (apply map vector hits)))))

(def coverage-by-size (map coverages [10 50]))

(book/table ["interval" "10 values" "50 values"]
            (for [label (sort-by (comp - (first coverage-by-size)) (keys (first coverage-by-size)))]
              (into [label] (map (fn [coverage] (format "%.3f" (coverage label))) coverage-by-size))))

;; For 10 values only `ci-studentized` comes close to 95%, the others are too narrow. For 50 values the differences are
;; small. For the mean, `ci` from Student's distribution does as well as most of the bootstrap intervals, so use the
;; bootstrap for the statistics without a formula.

;; ## Use cases

;; #### Interval of a rank correlation

;; How strong is the relation of the weight of a car and its fuel consumption? `correlation-test` has an interval only
;; for Pearson's coefficient.
;;
;; 1. Make pairs, because a car must stay together with its consumption.
;; 2. Write the statistic of a sample of pairs.
;; 3. Draw the samples and compute the interval.

(def cars (data/dataset :mtcars))

(data/data-table cars)

(data/source-note :mtcars)

;; Step 1:

(def weight-and-mpg (map (juxt :wt :mpg) cars))

;; Step 2:

(defn rank-correlation [pairs] (s/spearman-correlation (map first pairs) (map second pairs)))

;; Step 3:

(def correlation-bootstrap (boot/bootstrap weight-and-mpg rank-correlation {:samples 2000 :rng (r/rng :mersenne 1)}))

(charts/histogram (s/histogram (:ts correlation-bootstrap) 40) {:markers [["data" (:t0 correlation-bootstrap)]] :title "Spearman's correlation of 2000 samples" :x "ρ"})

(boot/ci-bca correlation-bootstrap)

;; The distribution is skewed, because no correlation is below -1, so `ci-bca` fits better than a symmetric interval.
;; The relation is strong: ρ = -0.89.

;; #### An experiment from the plan to the conclusion

;; A shop wants to know whether each of three new pages sells more than the old one. The average order is about 50 with
;; the standard deviation 20, and a difference of 8 would pay for the change.
;;
;; 1. Compute the size of the groups. Three tests are planned, so divide `:alpha` by 3.
;; 2. Collect the data (simulated here).
;; 3. Test each page against the old one and adjust the p-values.
;; 4. Report the differences with intervals.

;; Step 1. The effect size is 8/20:

(def visitors (long (m/ceil (:n (s/power-analysis :t-two-samples {:effect-size (/ 8 20.0) :power 0.8 :alpha (/ 0.05 3) :sides :greater})))))

visitors

;; Step 2. The true averages, unknown to the shop, are 50 for the old page and 51, 58 and 60 for the new ones. Orders
;; are positive and skewed, so they are drawn from gamma distributions, all with the standard deviation 20:

(def orders
  (let [rng (r/rng :mersenne 8)]
    (into {} (for [[page mean] [["old" 50] ["A" 51] ["B" 58] ["C" 60]]]
               [page (vec (r/->seq (r/distribution :gamma {:shape (m/sq (/ mean 20.0)) :scale (/ 400.0 mean) :rng rng}) visitors))]))))

(charts/groups (seq orders) {:title "Orders by page" :x "page" :y "value of the order"})

;; Step 3:

(def page-tests (into {} (for [page ["A" "B" "C"]] [page (s/t-test-two-samples (orders page) (orders "old") {:sides :greater})])))

(def adjusted (zipmap (keys page-tests) (s/adjust-p-values (map :p-value (vals page-tests)))))

(book/table ["page" "difference" "p-value" "adjusted"]
            (for [[page {:keys [estimate p-value]}] page-tests]
              [page (format "%.1f" estimate) (format "%.2g" p-value) (format "%.2g" (adjusted page))]))

;; Step 4. The intervals at the level 1 - 0.05/3, so that all three hold together with 95%:

(charts/intervals (for [page ["A" "B" "C"] :let [{:keys [estimate confidence-interval]} (s/t-test-two-samples (orders page) (orders "old") {:alpha (/ 0.05 3)})]]
                    [page (conj confidence-interval estimate)])
                  {:reference 0.0 :title "Difference from the old page" :x "value of the order" :y "page"})

;; Page C sells more than the old one, by about 8 with the interval from 2 to 14. For A and B there is no evidence.
;; For B this is a wrong conclusion: its true average is higher by 8, and a power of 0.8 means that such an effect is
;; missed in one of five experiments. Its interval, which reaches above 8, says that the question is open.

;; ## Reference

;; Deprecated functions, each entry names its replacement:

(book/defined-functions "Deprecated" '[bootstrap bootstrap-ci])

(reference/reference)
