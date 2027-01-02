^:kindly/hide-code
(ns statistics.shape-intervals
  (:require [fastmath.stats :as s]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats)

;; # Shape, intervals and outliers {.unnumbered}

;; After the location and the spread come the shape of a distribution, the range where its values lie and the values
;; which do not fit. This page covers:
;;
;; * **Moments**: `moment`, the building block of the variance, skewness and kurtosis.
;; * **L-moments**: `l-moment` and `l-variation`, measures of shape which outliers disturb less.
;; * **Skewness**: `skewness`, the asymmetry, in eleven definitions.
;; * **Kurtosis**: `kurtosis`, the weight of the tails, in nine definitions.
;; * **Extents**: `extent`, `span`, and intervals around the mean or the median: `stddev-extent`, `mad-extent`,
;;   `sem-extent`, `percentile-extent`, `quantile-extent`.
;; * **Intervals with a given share of the data**: `pi`, `pi-extent` and the shortest one, `hpdi-extent`.
;; * **Confidence interval of the mean**: `ci`.
;; * **Fences and outliers**: `inner-fence-extent`, `outer-fence-extent`, `adjacent-values`, `outliers`,
;;   `remove-outliers`.
;; * **Comparison**: all the intervals of one sample and the question each answers.
;; * **Use cases**: a check of suspicious values, and a report of a skewed simulation result.

(require '[fastmath.stats :as s]
         '[fastmath.core :as m]
         '[fastmath.random :as r])

;; ## Moments

(book/defined-functions "Moments" '[moment])

;; A moment is the mean of a power of the distances from a centre. The order 2 measures the spread, 3 the asymmetry, 4
;; the tails. Use `moment` for a measure which has no function of its own, e.g. the mean squared distance from a
;; target value.
;;
;; The moment of the order $k$ around the centre $c$, by default the mean $\bar{x}$:
;;
;; $$m_k = \frac{1}{n} \sum_{i=1}^n (x_i - c)^k$$
;;
;; and the normalised one, free of units:
;;
;; $$\frac{m_k}{\sigma^k}, \quad \sigma^2 = \frac{1}{n} \sum_{i=1}^n (x_i - \bar{x})^2$$
;;
;; The calls:
;;
;; * `(moment vs)` - the order 2, the population variance; returns a double.
;; * `(moment vs order)` - $m_k$; returns a double.
;; * `(moment vs order params)` - with options; returns a double.

(book/parameters [{:name "`vs`" :meaning "the sample" :values "numbers"}
                  {:name "`order`" :meaning "the order $k$" :values "a number, default 2; a fractional order needs `:absolute?`"}
                  {:name "`:center`" :meaning "the centre $c$" :values "a number, default the mean"}
                  {:name "`:absolute?`" :meaning "use the absolute distances $|x_i - c|$" :values "`false` (default), `true`"}
                  {:name "`:mean?`" :meaning "divide by $n$" :values "`true` (default); `false` - the plain sum"}
                  {:name "`:normalize?`" :meaning "divide by $\\sigma^k$" :values "`false` (default), `true`"}])

;; #### Distance from a target

;; A machine should fill 500 g. The variance measures only how much the weights differ from each other, the moment
;; around 500 includes the shift:

(def filled [503 505 504 506 502])

[(s/moment filled) (s/moment filled 2.0 {:center 500.0})]

;; The second value is the variance plus the squared shift of the mean, $2 + 4^2$.

(book/examples
 (s/moment [1 2 3 4])
 (s/moment [1 2 3 10] 3.0)
 (s/moment [1 2 3 10] 3.0 {:normalize? true})
 (s/moment [1 2 3 10] 1.0 {:absolute? true})
 (s/moment [1 2 3 10] 1.5 {:absolute? true})
 (s/moment [1 2 3 4] 2.0 {:mean? false}))

;; ## L-moments

(book/defined-functions "L-moments" '[l-moment l-variation])

;; L-moments answer the same questions as moments, using sums of the sorted values instead of powers of distances. A
;; large value enters without being squared or cubed, so they are steadier in small samples and exist for every
;; distribution with a mean. Hydrology uses them to describe floods and rain.
;;
;; Let $X_{j:r}$ be the $j$-th smallest of $r$ random values of the distribution. The L-moment of the order $r$ is
;;
;; $$\lambda_r = \frac{1}{r} \sum_{k=0}^{r-1} (-1)^k \binom{r-1}{k}\, E\left[X_{r-k:r}\right]$$
;;
;; $\lambda_1$ is the mean and $\lambda_2$ is half of the mean distance of two values. Trimmed L-moments draw
;; $r + s + t$ values and leave out the $s$ smallest and the $t$ largest. They exist even for distributions without a mean:
;;
;; $$\lambda_r^{(s,t)} = \frac{1}{r} \sum_{k=0}^{r-1} (-1)^k \binom{r-1}{k}\, E\left[X_{r+s-k:r+s+t}\right]$$
;;
;; The ratios are free of units. $\tau_3$ is the L-skewness, between -1 and 1, and $\tau_4$ the L-kurtosis, 0.1226 for
;; a normal distribution:
;;
;; $$\tau_r = \frac{\lambda_r}{\lambda_2}$$
;;
;; `l-variation` is the L-moment counterpart of the coefficient of variation, $\lambda_2 / \lambda_1$.
;;
;; The calls:
;;
;; * `(l-moment vs order)` - $\lambda_r$ estimated from the sample; returns a double.
;; * `(l-moment vs order opts)` - trimmed, or as a ratio; returns a double.
;; * `(l-variation vs)` - $\lambda_2 / \lambda_1$; returns a double.

(book/parameters [{:name "`vs`" :meaning "the sample" :values "numbers, at least `order` + `:s` + `:t` of them"}
                  {:name "`order`" :meaning "the order $r$" :values "an integer from 1; the order 0 gives 1.0"}
                  {:name "`:s`, `:t`" :meaning "how many of the smallest and of the largest values are left out" :values "non-negative integers, default 0"}
                  {:name "`:ratio?`" :meaning "return $\\tau_r$" :values "`false` (default), `true`"}
                  {:name "`:sorted?`" :meaning "`vs` is already sorted, which saves time" :values "`false` (default), `true`; unsorted data with `true` give a wrong result"}])

;; #### Half of the mean distance

;; The distances of the pairs of 1, 2 and 6 are 1, 5 and 4. Their mean is 10/3, and half of it, 1.67, is the L-moment
;; of the order 2:

(s/l-moment [1 2 6] 2)

;; #### Small samples

;; The skewness of a small sample is usually far below that of its distribution. A thousand samples of 20 values from
;; the exponential distribution, whose skewness is 2 and whose L-skewness is 1/3:

(def exponential-samples
  (let [d (r/distribution :exponential {:mean 1.0 :rng (r/rng :mersenne 31)})]
    (vec (repeatedly 1000 (fn [] (vec (repeatedly 20 (fn [] (r/sample d)))))))))

{:skewness (s/mean (map s/skewness exponential-samples))
 :l-skewness (s/mean (map (fn [vs] (s/l-moment vs 3 {:ratio? true})) exponential-samples))}

;; The skewness is underestimated by almost a third, the L-skewness by 5%.

(book/examples
 (s/l-moment [1 2 3 10] 1)
 (s/l-moment [1 2 3 10] 2)
 (s/l-moment [1 2 3 10] 3 {:ratio? true})
 (s/l-moment [1 2 3 4 100] 2 {:s 1 :t 1})
 (s/l-moment [1 2 3 4 100] 1 {:t 1})
 (s/l-moment [1 2 3 10] 2 {:sorted? true})
 (s/l-variation [1 2 3 10]))

;; ## Skewness

(book/defined-functions "Skewness" '[skewness])

;; Skewness tells whether the values stretch further to the right (positive) or to the left (negative). Incomes,
;; waiting times and concentrations are usually skewed to the right. For such data prefer the median to the mean, or
;; transform them first.
;;
;; The base of the moment definitions is
;;
;; $$g_1 = \frac{m_3}{m_2^{3/2}}$$
;;
;; and the default corrects its bias in small normal samples:
;;
;; $$G_1 = g_1\, \frac{\sqrt{n(n-1)}}{n-2}$$
;;
;; The calls:
;;
;; * `(skewness vs)` - $G_1$; returns a double.
;; * `(skewness vs typ)` - another definition; returns a double.

(book/parameters [{:name "`vs`" :meaning "the sample" :values "numbers, at least 3 for the moment definitions; equal values give `NaN`"}
                  {:name "`typ`" :meaning "the definition" :values "a keyword of the table below, or a vector with the arguments of `:B1`, `:yule` and `:mode`"}])

(book/table ["`typ`" "definition" "robust"]
            [["`:G1` (default)" "$G_1$, corrected for bias; SAS, spreadsheets" "no"]
             ["`:g1`, `:pearson`" "$g_1$; the default of SciPy" "no"]
             ["`:b1`" "$g_1 \\left(\\frac{n-1}{n}\\right)^{3/2}$; Minitab" "no"]
             ["`:skew`" "$g_1 / \\sqrt{n}$, used by the bootstrap interval BCa" "no"]
             ["`:mode`" "$(\\bar{x} - \\text{mode}) / s$, Pearson's first coefficient; `[:mode method opts]` chooses the method of `mode`" "no"]
             ["`:median`" "$3 (\\bar{x} - \\text{median}) / s$, Pearson's second coefficient" "no"]
             ["`:B3`" "$(\\bar{x} - \\text{median})$ divided by the mean distance from the median" "no"]
             ["`:l-skewness`" "$\\tau_3$ of [L-moments](#l-moments)" "less sensitive"]
             ["`:bowley`" "$\\frac{Q(0.75) + Q(0.25) - 2 Q(0.5)}{Q(0.75) - Q(0.25)}$, the middle half of the data" "yes"]
             ["`:B1`, `:yule`" "the same with $Q(u)$ and $Q(1-u)$; `[:B1 u]` sets $u$, default 0.25" "yes, for $u$ far from 0"]
             ["`:hogg`" "$\\frac{U - T}{T - L}$: $U$ and $L$ are the means of the upper and the lower 5%, $T$ of the middle half" "partly"]]
            {:widths [2 6 1.5]})

(book/warning "Hogg's skewness of a symmetric sample is 1"
              "All the other definitions give 0 for a symmetric distribution. `:hogg` is a ratio of two distances: 1 is symmetric, above 1 is skewed to the right, below 1 to the left.")

;; #### Three shapes

;; A thousand values of a gamma distribution, of a normal distribution, and of the gamma distribution mirrored:

(def right-skewed (vec (r/->seq (r/distribution :gamma {:shape 2.0 :scale 1.0 :rng (r/rng :mersenne 41)}) 1000)))

(def symmetric (vec (r/->seq (r/distribution :normal {:mu 5.0 :sd 1.4 :rng (r/rng :mersenne 42)}) 1000)))

(def left-skewed (mapv (fn [x] (- 10.0 x)) right-skewed))

(charts/arrange (for [[label vs] [["skewed to the right" right-skewed] ["symmetric" symmetric] ["skewed to the left" left-skewed]]]
                  (charts/histogram (s/histogram vs 25) {:markers [["mean" (s/mean vs)] ["median" (s/median vs)]] :title label :x "value"}))
                {:columns 3})

;; The mean moves towards the longer tail. The definitions agree on the sign, not on the size, so compare only values of
;; the same `typ`:

(book/table ["`typ`" "right" "symmetric" "left"]
            (for [typ [:G1 :g1 :b1 :skew [:mode :kde] :median :B3 :l-skewness :bowley [:B1 0.1] :hogg]]
              (into [(str "`" (pr-str typ) "`")] (map (fn [vs] (format "%.3f" (s/skewness vs typ))) [right-skewed symmetric left-skewed]))))

;; #### One outlier

;; The value 50 added to the symmetric sample changes the moment definition completely, the quantile one not at all:

(def with-outlier (conj symmetric 50.0))

(map (fn [typ] [typ (s/skewness symmetric typ) (s/skewness with-outlier typ)]) [:G1 :l-skewness :bowley])

(book/examples
 (s/skewness [1 2 3 10])
 (s/skewness [1 2 3 10] :g1)
 (s/skewness [1 2 3 10] :median)
 (s/skewness [1 2 2 3 10] :mode)
 (s/skewness [1 2 2 3 10] [:mode :histogram {:bins 3}])
 (s/skewness [1 2 3 10] :bowley)
 (s/skewness [1 2 3 10] [:yule 0.3])
 (s/skewness [1 1 1]))

;; ## Kurtosis

(book/defined-functions "Kurtosis" '[kurtosis])

;; Kurtosis tells how much of the variance comes from rare, distant values. A distribution with a high kurtosis has
;; heavy tails, so extreme values appear more often than the standard deviation suggests. It does not describe the
;; height of the peak.
;;
;; The base is the normalised fourth moment, 3 for a normal distribution, and its excess over 3:
;;
;; $$k = \frac{m_4}{m_2^2}, \quad g_2 = k - 3$$
;;
;; and the default corrects the bias of $g_2$:
;;
;; $$G_2 = \frac{n-1}{(n-2)(n-3)} \left((n+1)\, g_2 + 6\right)$$
;;
;; The calls:
;;
;; * `(kurtosis vs)` - $G_2$; returns a double.
;; * `(kurtosis vs typ)` - another definition; returns a double.

(book/parameters [{:name "`vs`" :meaning "the sample" :values "numbers, at least 4 for the moment definitions; equal values give `NaN`"}
                  {:name "`typ`" :meaning "the definition" :values "a keyword of the table below, or a vector with the arguments of `:crow` and `:hogg`"}])

(book/table ["`typ`" "definition" "normal" "robust"]
            [["`:G2` (default)" "$G_2$, corrected for bias; SAS, spreadsheets" "0" "no"]
             ["`:g2`, `:excess`" "$g_2$; the default of SciPy" "0" "no"]
             ["`:kurt`" "$k$" "3" "no"]
             ["`:b2`" "$k \\left(\\frac{n-1}{n}\\right)^2 - 3$; Minitab" "0" "no"]
             ["`:geary`" "the mean distance from the mean divided by $\\sigma$; heavy tails give **less**" "0.798" "less sensitive"]
             ["`:l-kurtosis`" "$\\tau_4$ of [L-moments](#l-moments)" "0.1226" "less sensitive"]
             ["`:moors`" "$\\frac{(E_7 - E_5) + (E_3 - E_1)}{E_6 - E_2} - 1.233$ with the octiles $E_i = Q(i/8)$" "0" "yes"]
             ["`:crow`" "$\\frac{Q(1-\\alpha) - Q(\\alpha)}{Q(1-\\beta) - Q(\\beta)}$ minus its normal value; `[:crow alpha beta]`, default 0.025 and 0.25" "0" "yes"]
             ["`:hogg`" "$\\frac{U_\\alpha - L_\\alpha}{U_\\beta - L_\\beta} - 2.585$ with the means $U$ and $L$ of the upper and the lower share; `[:hogg alpha beta]`, default 0.05 and 0.5" "0" "partly"]]
            {:widths [2 6 1 1.5]})

;; The constant 2.585 of `:hogg` belongs to the default shares, so other ones give a value other than 0 for a normal
;; sample.

;; #### Tails

;; Two thousand values of a uniform, a normal and a Laplace distribution, all with the standard deviation 1. Their
;; excess kurtosis is $-1.2$, 0 and 3:

(defn standardized-sample [distribution] (vec (s/standardize (r/->seq distribution 2000))))

(def tail-samples
  [["uniform" (standardized-sample (r/distribution :uniform-real {:lower -1.0 :upper 1.0 :rng (r/rng :mersenne 51)}))]
   ["normal" (standardized-sample (r/distribution :normal {:rng (r/rng :mersenne 52)}))]
   ["Laplace" (standardized-sample (r/distribution :laplace {:rng (r/rng :mersenne 53)}))]])

(charts/arrange (for [[label vs] tail-samples]
                  (charts/histogram (s/histogram vs (range -7.0 7.01 0.5)) {:density? true :y-domain [0 0.72] :title label :x "standard deviations"}))
                {:columns 3})

(book/table ["`typ`" "uniform" "normal" "Laplace"]
            (for [typ [:G2 :g2 :kurt :b2 :geary :l-kurtosis :moors :crow :hogg [:crow 0.05 0.25]]]
              (into [(str "`" (pr-str typ) "`")] (map (fn [[_ vs]] (format "%.3f" (s/kurtosis vs typ))) tail-samples))))

;; The kurtosis of the Laplace sample is below that of the distribution: even two thousand values miss the rarest
;; ones, which count the most.

(book/examples
 (s/kurtosis [1 2 3 4 10])
 (s/kurtosis [1 2 3 4 10] :g2)
 (s/kurtosis [1 2 3 4 10] :kurt)
 (s/kurtosis [1 2 3 4 10] :geary)
 (s/kurtosis [1 2 3 4 10] :moors)
 (s/kurtosis [1 2 3 4 10] [:hogg 0.2 0.5])
 (s/kurtosis [1 2 3]))

;; ## Extents

(book/defined-functions "Extents"
  [["All values" '[extent span]]
   ["Around the mean" '[stddev-extent sem-extent]]
   ["Around the median" '[mad-extent percentile-extent quantile-extent]]])

;; An extent is an interval which summarises a sample, ready to be drawn as an error bar or a box. All of them return a
;; vector `[lower upper centre]`:
;;
;; * `extent` - the smallest and the largest value, with the mean;
;; * `stddev-extent` - the mean minus and plus the standard deviation, about 68% of normal data;
;; * `sem-extent` - the mean minus and plus its standard error, the precision of the mean and not the spread of the
;;   data;
;; * `mad-extent` - the median minus and plus the median absolute deviation, half of the data when they are symmetric;
;; * `percentile-extent` and `quantile-extent` - two quantiles, by default the quartiles, with the median.
;;
;; `span` is the width of `extent`.
;;
;; The calls:
;;
;; * `(extent vs)`, `(extent vs mean?)` - the range; return a vector.
;; * `(span vs)` - the largest value minus the smallest; returns a double.
;; * `(stddev-extent vs)`, `(sem-extent vs)`, `(mad-extent vs)` - the centre and the spread; return a vector.
;; * `(percentile-extent vs)`, `(percentile-extent vs p)`, `(percentile-extent vs p1 p2)`,
;;   `(percentile-extent vs p1 p2 estimation-strategy)` - two percentiles; return a vector.
;; * `(quantile-extent vs)`, `(quantile-extent vs q)`, `(quantile-extent vs q1 q2)`,
;;   `(quantile-extent vs q1 q2 estimation-strategy)` - two quantiles; return a vector.

(book/parameters [{:name "`vs`" :meaning "the sample" :values "numbers, at least one"}
                  {:name "`mean?`" :meaning "add the mean as the third element" :values "`true` (default); `false` - only `[min max]`"}
                  {:name "`p`, `q`" :meaning "the lower share; the upper one is 100 - `p` or 1 - `q`" :values "0 to 100, default 25; 0 to 1, default 0.25"}
                  {:name "`p1`, `p2`, `q1`, `q2`" :meaning "both shares" :values "0 to 100; 0 to 1"}
                  {:name "`estimation-strategy`" :meaning "the definition of the quantiles; the centre is always the default median"
                   :values (str "`:legacy` (default) or `:r1` to `:r9`, see " (book/see "statistics/location_spread.clj" "Quantiles"))}])

;; The precipitation of 70 cities, in inches per year:

(def precipitation-data (data/dataset :precip))

(data/data-table precipitation-data)

(data/source-note :precip)

(def precipitation (map :precipitation precipitation-data))

(def precipitation-extents
  [["extent" (s/extent precipitation)]
   ["stddev-extent" (s/stddev-extent precipitation)]
   ["sem-extent" (s/sem-extent precipitation)]
   ["mad-extent" (s/mad-extent precipitation)]
   ["quantile-extent" (s/quantile-extent precipitation)]
   ["quantile-extent, q = 0.1" (s/quantile-extent precipitation 0.1)]])

(charts/intervals precipitation-extents {:rug precipitation :title "Extents of the yearly precipitation" :x "inches"})

(book/examples
 (s/extent [1 2 3 10])
 (s/extent [1 2 3 10] false)
 (s/span [1 2 3 10])
 (s/stddev-extent [1 2 3 10])
 (s/sem-extent [1 2 3 10])
 (s/mad-extent [1 2 3 10])
 (s/percentile-extent (range 1 11))
 (s/percentile-extent (range 1 11) 10)
 (s/quantile-extent (range 1 11) 0.0 0.5)
 (s/quantile-extent (range 1 11) 0.25 0.75 :r7))

;; ## Intervals with a given share of the data

(book/defined-functions "Intervals with a given share of the data" '[pi pi-extent hpdi-extent])

;; These intervals contain a chosen share of the values, e.g. 90%. They report the result of a simulation: posterior
;; samples of a Bayesian model, or possible outcomes of a project.
;;
;; * `pi-extent`, the percentile interval, leaves the same share out on both sides. `pi` returns it as a map.
;; * `hpdi-extent`, the highest density interval, is the shortest interval with this share. For skewed samples it
;;   moves towards the peak.
;;
;; For the share $\gamma$ the percentile interval is
;;
;; $$\left[Q\left(\tfrac{1-\gamma}{2}\right),\ Q\left(\tfrac{1+\gamma}{2}\right)\right]$$
;;
;; and the highest density interval is the shortest of the intervals between sorted values which are
;; $g = \text{round}(\gamma n)$ positions apart:
;;
;; $$[x_{(i)}, x_{(i+g)}], \quad i = \arg\min_i \left(x_{(i+g)} - x_{(i)}\right)$$
;;
;; It contains $g + 1$ values with both ends, one more than the share.
;;
;; The calls:
;;
;; * `(pi-extent vs)`, `(pi-extent vs size)`, `(pi-extent vs size estimation-strategy)` - the percentile interval and
;;   the median; return a vector.
;; * `(pi vs)`, `(pi vs size)`, `(pi vs size estimation-strategy)` - the same interval; return a map from the percent
;;   to the quantile.
;; * `(hpdi-extent vs)`, `(hpdi-extent vs size)` - the shortest interval and the median; return a vector.

(book/parameters [{:name "`vs`" :meaning "the sample" :values "numbers, at least two for `hpdi-extent`"}
                  {:name "`size`" :meaning "the share $\\gamma$ inside the interval" :values "between 0 and 1; default 0.5 for `pi` and `pi-extent`, 0.95 for `hpdi-extent`"}
                  {:name "`estimation-strategy`" :meaning "the definition of the quantiles"
                   :values (str "`:legacy` (default) or `:r1` to `:r9`, see " (book/see "statistics/location_spread.clj" "Quantiles"))}])

;; Both intervals with 80% of the skewed sample from [Skewness](#skewness):

(def eighty-percent [["pi-extent" (s/pi-extent right-skewed 0.8)] ["hpdi-extent" (s/hpdi-extent right-skewed 0.8)]])

(charts/arrange [(charts/histogram (s/histogram right-skewed 30) {:x-domain [0 10] :title "A thousand gamma values" :x "value"})
                 (charts/intervals eighty-percent {:x-domain [0 10] :title "Two intervals with 80% of the values" :x "value"})]
                {:columns 1 :height 560})

;; The highest density interval is shorter and starts near the smallest values, where the density is still high:

(map (fn [[label [lower upper]]] [label (- upper lower)]) eighty-percent)

;; Its centre, the third element, is the median and not the peak.

;; `pi` names the ends by their percent:

(s/pi right-skewed 0.9)

(book/possible-issue "two peaks"
                     "`hpdi-extent` returns one interval. For a sample with two separate peaks it also covers the empty space between them:"
                     (book/examples
                      (s/hpdi-extent (concat (range 0 10) (range 100 110)) 0.8)))

(book/examples
 (s/pi-extent (range 1 101))
 (s/pi-extent (range 1 101) 0.9)
 (s/pi-extent (range 1 101) 0.9 :r7)
 (s/pi (range 1 101) 0.5)
 (s/hpdi-extent [1 2 3 4 5 6 7 8 9 100] 0.8)
 (s/hpdi-extent [1 2 3]))

;; ## Confidence interval of the mean

(book/defined-functions "Confidence interval of the mean" '[ci])

;; The mean of a sample is not the mean of the population. The confidence interval gives the range of the plausible
;; values: if the sampling were repeated many times, 95% of such intervals would contain the true mean.
;;
;; With Student's $t$ quantile for $n - 1$ degrees of freedom:
;;
;; $$\bar{x} \pm t_{1 - \alpha/2,\, n-1}\, \frac{s}{\sqrt{n}}$$
;;
;; It assumes a normal population, or a sample large enough for the mean to be nearly normal. For other statistics and
;; small skewed samples use the bootstrap, on the page
;; [Resampling, power and multiple testing](statistics.resampling.html).
;;
;; The calls:
;;
;; * `(ci vs)`, `(ci vs alpha)` - the interval and the mean; return a vector `[lower upper mean]`.

(book/parameters [{:name "`vs`" :meaning "the sample" :values "numbers, at least two; one throws"}
                  {:name "`alpha`" :meaning "the share $\\alpha$ of the intervals which miss the true mean" :values "strictly between 0 and 1, default 0.05 for a 95% interval, also for `nil`; other values throw"}])

;; #### What 95% means

;; Twenty-five samples of 10 values from a normal distribution with the mean 100 and the standard deviation 15, each
;; with its interval. The dashed line is the true mean:

(def score-samples (let [rng (r/rng :mersenne 61)] (vec (repeatedly 10000 (fn [] (vec (repeatedly 10 (fn [] (r/grandom rng 100.0 15.0)))))))))

(def score-intervals (map s/ci score-samples))

(charts/intervals (map-indexed (fn [i interval] [(str (inc i)) interval]) (take 25 score-intervals))
                  {:reference 100.0 :height 700 :title "95% confidence intervals of the mean, 25 samples of 10 values" :x "score" :y "sample"})

(defn contains-true-mean? [[lower upper]] (<= lower 100.0 upper))

;; The number of the intervals drawn above which contain the true mean, and the share for all 10000 samples:

[(count (filter contains-true-mean? (take 25 score-intervals)))
 (/ (count (filter contains-true-mean? score-intervals)) 10000.0)]

;; A lower `alpha` widens the interval:

(map (fn [alpha] [alpha (s/ci precipitation alpha)]) [0.1 0.05 0.01])

(book/examples
 (s/ci [1 2 3 4 5])
 (s/ci [1 2 3 4 5] 0.1)
 (s/ci [1 2 3 4 5] nil)
 (s/ci [2 2 2]))

;; ## Fences and outliers

(book/defined-functions "Fences and outliers" '[inner-fence-extent outer-fence-extent adjacent-values outliers remove-outliers])

;; Tukey's fences mark values which lie unusually far from the middle half of the data. They use quartiles, so
;; the outliers themselves do not move them.
;;
;; The inner fences:
;;
;; $$\left[Q_1 - 1.5\, \text{IQR},\ Q_3 + 1.5\, \text{IQR}\right]$$
;;
;; and the outer fences:
;;
;; $$\left[Q_1 - 3\, \text{IQR},\ Q_3 + 3\, \text{IQR}\right]$$
;;
;; A value outside the inner fences is an outlier, one outside the outer fences an extreme outlier. The adjacent
;; values are the smallest and the largest value inside the inner fences, the ends of the whiskers of a box plot.
;;
;; The calls:
;;
;; * `(inner-fence-extent vs)`, `(inner-fence-extent vs estimation-strategy)` - the inner fences and the median;
;;   return a vector.
;; * `(outer-fence-extent vs)`, `(outer-fence-extent vs estimation-strategy)` - the outer fences and the median;
;;   return a vector.
;; * `(adjacent-values vs)`, `(adjacent-values vs estimation-strategy)`, `(adjacent-values vs q1 q3 m)` - the adjacent
;;   values and the median; return a vector.
;; * `(outliers vs)`, `(outliers vs estimation-strategy)`, `(outliers vs q1 q3)` - the values outside the inner fences;
;;   return a sequence.
;; * `(remove-outliers vs)`, `(remove-outliers vs estimation-strategy)`, `(remove-outliers vs q1 q3)` - the values
;;   inside; return a sequence.

(book/parameters [{:name "`vs`" :meaning "the sample" :values "numbers"}
                  {:name "`estimation-strategy`" :meaning "the definition of the quartiles"
                   :values (str "`:legacy` (default) or `:r1` to `:r9`, see " (book/see "statistics/location_spread.clj" "Quantiles"))}
                  {:name "`q1`, `q3`, `m`" :meaning "quartiles and the median known already, e.g. of another sample" :values "numbers"}])

;; One city is outside the inner fences of the precipitation:

(def fences [["inner-fence-extent" (s/inner-fence-extent precipitation)]
             ["adjacent-values" (s/adjacent-values precipitation)]
             ["outer-fence-extent" (s/outer-fence-extent precipitation)]])

(charts/intervals fences {:rug precipitation :title "Fences of the yearly precipitation" :x "inches"})

(s/outliers precipitation)

(filter (fn [row] (= 67.0 (:precipitation row))) precipitation-data)

;; The value is real, Mobile is the wettest city of the list. An outlier is a value to look at, not an error to delete.

;; #### The definition of the quartiles matters

;; With `:r7` the quartiles are closer to each other, the fences too, and four dry cities become outliers:

(s/outliers precipitation :r7)

;; #### New values against old quartiles

;; Quartiles given as arguments check new measurements against a trusted sample:

(let [[q1 q3] (s/quantiles precipitation [0.25 0.75])]
  (s/outliers [12.0 40.0 95.0] q1 q3))

;; #### Outliers of clean data

;; In a large sample some values always lie outside the inner fences, 0.7% for a normal distribution:

(let [normal-values (r/->seq (r/distribution :normal {:rng (r/rng :mersenne 71)}) 100000)]
  (/ (count (s/outliers normal-values)) 100000.0))

(book/examples
 (s/inner-fence-extent (range 1 11))
 (s/outer-fence-extent (range 1 11))
 (s/inner-fence-extent (range 1 11) :r7)
 (s/adjacent-values [1 2 3 4 5 6 7 30])
 (s/adjacent-values [1 2 3 4 5 6 7 30] 2.0 6.0 4.5)
 (s/outliers [1 2 3 4 5 6 7 30])
 (s/remove-outliers [1 2 3 4 5 6 7 30])
 (s/remove-outliers [1 2 3 4 5 6 7 30] 0.0 100.0)
 (s/outliers [1 2 3 4 100]))

;; In the last example the largest of only five values pulls the upper quartile with it, so nothing is outside the
;; fences.

;; ## Comparison

;; The intervals look alike and answer different questions. All of them for the skewed sample from
;; [Skewness](#skewness):

(def all-intervals
  [["extent" (s/extent right-skewed)]
   ["outer-fence-extent" (s/outer-fence-extent right-skewed)]
   ["inner-fence-extent" (s/inner-fence-extent right-skewed)]
   ["adjacent-values" (s/adjacent-values right-skewed)]
   ["pi-extent, 95%" (s/pi-extent right-skewed 0.95)]
   ["hpdi-extent, 95%" (s/hpdi-extent right-skewed)]
   ["stddev-extent" (s/stddev-extent right-skewed)]
   ["quantile-extent" (s/quantile-extent right-skewed)]
   ["mad-extent" (s/mad-extent right-skewed)]
   ["ci, 95%" (s/ci right-skewed)]
   ["sem-extent" (s/sem-extent right-skewed)]])

(charts/intervals all-intervals {:rug right-skewed :title "Intervals of a thousand gamma values" :x "value"})

(book/table ["question" "interval" "values inside"]
            (let [share (fn [label] (let [[lower upper] (some (fn [[l interval]] (when (= l label) interval)) all-intervals)]
                                      (format "%.1f%%" (/ (count (filter (fn [x] (<= lower x upper)) right-skewed)) 10.0))))]
              [["Where are all the values?" "`extent`" (share "extent")]
               ["Which values are extreme?" "outside `outer-fence-extent`" (share "outer-fence-extent")]
               ["Which values are unusual?" "outside `inner-fence-extent`" (share "inner-fence-extent")]
               ["Where are 95% of the values, equal tails?" "`pi-extent`" (share "pi-extent, 95%")]
               ["What is the shortest interval with 95% of the values?" "`hpdi-extent`" (share "hpdi-extent, 95%")]
               ["What is a typical distance from the mean?" "`stddev-extent`" (share "stddev-extent")]
               ["Where is the middle half?" "`quantile-extent`" (share "quantile-extent")]
               ["What is a typical distance from the median?" "`mad-extent`" (share "mad-extent")]
               ["Where is the mean of the population?" "`ci`" (share "ci, 95%")]])
            {:widths [5 3 2]})

;; The fences start below 0, where a gamma value cannot lie, and `stddev-extent` is symmetric although the sample is
;; not. The quantile intervals stay inside the data and follow the skewness.

;; ## Use cases

;; #### Are the high values errors?

;; Some of the 155 soil samples have a high concentration of zinc. Decide whether to treat them as outliers:
;;
;; 1. Find the values outside the inner fences.
;; 2. Check the skewness, because the fences assume a roughly symmetric distribution.
;; 3. For a skewed sample repeat the check on the logarithms.

(def meuse (data/dataset :meuse))

(data/data-table meuse)

(data/source-note :meuse)

(def zinc (map :zinc meuse))

;; Step 1:

(s/outliers zinc)

;; Step 2. The sample is skewed to the right, so many "outliers" on this side are expected:

(s/skewness zinc)

;; Step 3. No value is unusual on the logarithmic scale:

(def log-zinc (map m/log10 zinc))

[(s/skewness log-zinc) (s/outliers log-zinc)]

(charts/arrange [(charts/groups [["zinc" zinc]] {:title "Zinc" :y "ppm"})
                 (charts/groups [["log10 zinc" log-zinc]] {:title "Logarithm of zinc" :y "log10 ppm"})]
                {:columns 2})

;; The high values belong to the tail of the distribution and stay in the data.

;; #### How long will the project take?

;; Three tasks follow each other. Their durations in days are uncertain, each log-normal with the median 5, 10 and 3.
;; Report the total:
;;
;; 1. Draw 5000 possible durations of each task and add them.
;; 2. Report the median and the 90% percentile interval.
;; 3. Report the shortest interval with the same share.

;; Step 1:

(def project-durations
  (let [rng (r/rng :mersenne 81)
        duration (fn [median] (r/distribution :log-normal {:scale (m/log median) :shape 0.5 :rng rng}))]
    (apply mapv + (map (fn [median] (r/->seq (duration median) 5000)) [5.0 10.0 3.0]))))

(def project-intervals [["pi-extent, 90%" (s/pi-extent project-durations 0.9)] ["hpdi-extent, 90%" (s/hpdi-extent project-durations 0.9)]])

(charts/arrange [(charts/histogram (s/histogram project-durations 50) {:x-domain [0 60] :title "Simulated duration of the project" :x "days"})
                 (charts/intervals project-intervals {:x-domain [0 60] :title "Intervals with 90% of the simulations" :x "days"})]
                {:columns 1 :height 560})

;; Steps 2 and 3:

project-intervals

;; The sum of the three medians is 18 days, and the project takes longer in most of the simulations:

(/ (count (filter (fn [days] (> days 18.0)) project-durations)) 5000.0)

;; ## Reference

;; Deprecated functions, each entry names its replacement:

(book/defined-functions "Deprecated" '[second-moment])

(reference/reference)
