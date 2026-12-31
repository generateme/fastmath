^:kindly/hide-code
(ns statistics.location-spread
  (:require [fastmath.stats :as s]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.kernel :as k]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats)

;; # Location and spread {.unnumbered}

;; Two numbers describe a sample first: where its values lie and how far they spread. This page covers:
;;
;; * **Sum, minimum and maximum**: `sum` with compensated summation, `minimum`, `maximum`.
;; * **Means**: `mean`, `geomean`, `harmean`, `powmean`, `logmean`, averages of amounts, ratios and rates.
;; * **Quantiles**: `quantile`, `percentile`, `median` and their ten definitions.
;; * **Weighted quantiles**: `wquantile`, `wmedian`, when the values have weights.
;; * **Expectiles**: `expectile`, a quantile-like measure built on the mean.
;; * **Mode**: `mode`, `modes`, `wmode`, `wmodes`, the most frequent value or the peak of a density.
;; * **Variance and standard deviation**: of a sample, a population, or weighted values, `variation`, `sem`.
;; * **Robust spread**: `median-absolute-deviation`, `mean-absolute-deviation`, `iqr`, `robust-stddev`.
;; * **Comparison**: the errors of the measures with and without outliers.
;; * **Use cases**: an average of rates, and a comparison of spreads in different units.

(require '[fastmath.stats :as s]
         '[fastmath.core :as m]
         '[fastmath.random :as r])

;; ## Sum, minimum and maximum

(book/defined-functions "Sum, minimum and maximum" '[sum minimum maximum])

;; `minimum` and `maximum` find the extremes of a sample. `sum` adds the values, and with a compensation method it keeps
;; the digits a plain sum loses when large and small numbers meet.
;;
;; The calls:
;;
;; * `(minimum vs)`, `(maximum vs)` - the smallest and the largest value; return a double.
;; * `(sum vs)` - the plain sum; returns a double.
;; * `(sum vs compensation-method)` - the compensated sum; returns a double.

(book/parameters [{:name "`vs`" :meaning "the values" :values "numbers; `minimum` and `maximum` throw for an empty sequence"}
                  {:name "`compensation-method`" :meaning "how the lost digits are recovered"
                   :values "`:kahan` - carries the error of each addition to the next one; `:neumayer` - as Kahan, right also when a term is larger than the sum; `:klein` - corrects the correction too, for the hardest cases; anything else throws"}])

;; Ten times 0.1 is 1, but 0.1 has no exact binary form and the plain sum collects the errors:

[(s/sum (repeat 10 0.1)) (s/sum (repeat 10 0.1) :kahan)]

;; A large term which cancels takes the small one with it. Kahan's method fails here, the other two do not:

(map (fn [method] [method (s/sum [1.0e16 1.0 -1.0e16] method)]) [:kahan :neumayer :klein])

(book/examples
 (s/sum [1 2 3 4])
 (s/minimum [3 1 2])
 (s/maximum [3 1 2])
 (s/minimum (double-array []))
 (s/sum []))

;; ## Means

(book/defined-functions "Means" '[mean geomean harmean powmean logmean])

;; A mean replaces all the values by one number which keeps something unchanged. Which mean to use depends on what has
;; to stay the same:
;;
;; * `mean`, the arithmetic mean, keeps the sum: amounts, lengths, temperatures.
;; * `geomean`, the geometric mean, keeps the product: growth factors, ratios.
;; * `harmean`, the harmonic mean, keeps the sum of the reciprocals: speeds over equal distances, rates per unit.
;; * `powmean`, the power mean, contains the three above and the quadratic mean (RMS).
;; * `logmean`, the logarithmic mean, averages a quantity which changes exponentially between two ends, e.g. the
;;   temperature difference along a heat exchanger.
;;
;; With the weights $w_i$, all equal to 1 by default, the power mean of the order $p$ is
;;
;; $$M_p = \left(\frac{\sum_i w_i x_i^p}{\sum_i w_i}\right)^{1/p}$$
;;
;; Special cases: $p = 1$ is the arithmetic mean, $p = -1$ the harmonic, $p = 2$ the quadratic, and the limits are
;;
;; $$M_0 = \exp\left(\frac{\sum_i w_i \ln x_i}{\sum_i w_i}\right), \quad M_{-\infty} = \min_i x_i, \quad M_{\infty} = \max_i x_i$$
;;
;; where $M_0$ is the geometric mean. The logarithmic mean of two numbers is
;;
;; $$L(x, y) = \frac{x - y}{\ln x - \ln y}, \quad L(x, x) = x$$
;;
;; It has two different extensions to $n$ values. `:integral` averages the products of powers over all weights
;; $u_1 + \dots + u_n = 1$:
;;
;; $$L_n = (n-1)! \int x_1^{u_1} x_2^{u_2} \cdots x_n^{u_n}\, du$$
;;
;; `:mean-value` uses the divided difference of the logarithm, written $\ln[x_1, \dots, x_n]$:
;;
;; $$L_n = \left((n-1)\, \left|\ln[x_1, \dots, x_n]\right|\right)^{-1/(n-1)}$$
;;
;; The calls:
;;
;; * `(mean vs)`, `(mean vs weights)` - the arithmetic mean; return a double.
;; * `(geomean vs)`, `(geomean vs weights)` - the geometric mean; return a double.
;; * `(harmean vs)`, `(harmean vs weights)` - the harmonic mean; return a double.
;; * `(powmean vs power)`, `(powmean vs weights power)` - the power mean $M_p$; return a double.
;; * `(logmean xs)`, `(logmean xs params)` - the logarithmic mean; return a double.

(book/parameters [{:name "`vs`, `xs`" :meaning "the values" :values "numbers; positive for all the means except `mean`"}
                  {:name "`weights`" :meaning "the weights $w_i$" :values "non-negative numbers, one per value; they need not sum to 1"}
                  {:name "`power`" :meaning "the order $p$" :values "any number, also `##Inf` and `##-Inf`"}
                  {:name "`:method`" :meaning "`logmean`: the extension to three or more values" :values "`:integral` (default); `:mean-value` (also `:divided`, `:divided-differences`), for up to about 10 values"}
                  {:name "`:tol`, `:max-iters`" :meaning "`logmean`, `:integral`: when to stop the series" :values "the relative size of the last term (default 1e-15) and the number of terms (default 1000)"}])

;; #### Power means

;; The power mean grows with its order, from the smallest to the largest value. The orders $-1$, 0, 1 and 2 of the
;; values 1, 2, 4 and 8 are marked:

(def powers-of-two [1 2 4 8])

(defn power-mean [p] (s/powmean powers-of-two p))

(def named-means (map (fn [p] [p (power-mean p)]) [-1 0 1 2]))

(charts/functions [["$M_p$" power-mean]] {:domain [-10 10] :points named-means
                                         :title "Power means of 1, 2, 4 and 8" :x "order p" :y "mean"})

(book/table ["mean" "p" "value"]
            (map (fn [nm [p v]] [nm p (format "%.4f" v)]) ["harmonic" "geometric" "arithmetic" "quadratic"] named-means))

;; #### Which mean answers the question

;; An investment grows by 50% and then loses 40%, so 100 become $100 \cdot 1.5 \cdot 0.6 = 90$. The average factor per
;; year is the geometric mean, a loss of about 5% a year. The arithmetic mean suggests a gain:

[(s/geomean [1.5 0.6]) (s/mean [1.5 0.6])]

;; A car drives 60 km at 40 km/h and 60 km at 120 km/h. It needs 2 hours for 120 km, so the average speed is the
;; harmonic mean:

[(s/harmean [40 120]) (s/mean [40 120])]

;; With unequal distances the weights are the distances. 90 km at 40 km/h and 30 km at 120 km/h take 2.5 hours, which
;; is 48 km/h:

(s/harmean [40 120] [90 30])

;; Water enters a heat exchanger 60 degrees warmer than the coolant and leaves 10 degrees warmer. The mean difference
;; which drives the heat is the logarithmic mean:

[(s/logmean [60 10]) (s/mean [60 10])]

;; #### Weights as repeated values

;; A weight of 3 counts a value three times:

[(s/mean [1 2 5] [3 1 1]) (s/mean [1 1 1 2 5])]

;; #### Logarithmic mean of many values

;; Both methods agree for two values and differ slightly for more:

(map (fn [xs] [(s/logmean xs) (s/logmean xs {:method :mean-value})]) [[2 8] [1 2 4 8]])

(book/possible-issue "logarithmic mean of many values"
                     "`:mean-value` loses its digits when the number of values grows. For the 40 integers from 10 to 49 its exact value is 27.02, and the result is far below, even below the geometric mean. `:integral` stays accurate:"
                     (book/examples
                      (s/logmean (range 10 50))
                      (s/logmean (range 10 50) {:method :mean-value})
                      [(s/geomean (range 10 50)) (s/mean (range 10 50))]))

(book/examples
 (s/mean [1 2 3 4])
 (s/geomean [2 8])
 (s/harmean [1 2 4])
 (s/powmean [3 4] 2)
 (s/powmean [1 2 3] [1 1 2] 3)
 (s/powmean [1 2 3] ##Inf)
 (s/geomean [2 8] [3 1])
 (s/logmean [1 2 3] {:tol 1.0e-6 :max-iters 50})
 (s/geomean [1 -1 2])
 (s/mean []))

;; ## Quantiles

(book/defined-functions "Quantiles" '[quantile quantiles percentile percentiles median median-3 estimation-strategies-list])

;; The quantile $Q(q)$ is a value with the share $q$ of the sample below it. Quantiles describe any sample, also a
;; skewed one, and a few extreme values hardly move them. The median is $Q(0.5)$, the quartiles are $Q(0.25)$ and
;; $Q(0.75)$. A percentile is a quantile with $q$ in percent.
;;
;; A share rarely falls exactly on a value, so there are several definitions. Nearly all compute a position $h$ in the
;; sorted sample $x_{(1)} \le \dots \le x_{(n)}$ and interpolate between its two neighbours:
;;
;; $$Q(q) = x_{(\lfloor h \rfloor)} + (h - \lfloor h \rfloor)\left(x_{(\lfloor h \rfloor + 1)} - x_{(\lfloor h \rfloor)}\right)$$
;;
;; A position before the first or after the last value gives that value.
;;
;; The calls:
;;
;; * `(quantile vs q)`, `(quantile vs q estimation-strategy)` - one quantile; return a double.
;; * `(quantiles vs)`, `(quantiles vs qs)`, `(quantiles vs qs estimation-strategy)` - several at once, sorting the
;;   sample only once; return a vector.
;; * `(percentile vs p)`, `(percentile vs p estimation-strategy)` - one percentile; return a double.
;; * `(percentiles vs)`, `(percentiles vs ps)`, `(percentiles vs ps estimation-strategy)` - several at once; return a
;;   vector.
;; * `(median vs)`, `(median vs estimation-strategy)` - the median; return a double.
;; * `(median-3 a b c)` - the median of three numbers; returns a double.
;;
;; `estimation-strategies-list` is the map of the strategies, its keys are the allowed keywords.

(book/parameters [{:name "`vs`" :meaning "the sample" :values "numbers, in any order"}
                  {:name "`q`, `qs`" :meaning "the share, or a sequence of shares" :values "from 0 to 1, values outside are clamped; `qs` is by default 0.25, 0.5, 0.75 and 1"}
                  {:name "`p`, `ps`" :meaning "the share in percent, or a sequence" :values "from 0 to 100; `ps` is by default 25, 50, 75 and 100"}
                  {:name "`estimation-strategy`" :meaning "the definition of the position $h$" :values "`:legacy` (default) or `:r1` to `:r9`, see the table below"}
                  {:name "`a`, `b`, `c`" :meaning "three numbers" :values "any numbers"}])

;; #### Ten definitions

;; The numbers of the types are those of Hyndman and Fan, used also by the argument `type` of R's `quantile`:

(book/table ["strategy" "position $h$" "used by"]
            [["`:legacy`" "$(n+1)q$" "default here, gives the values of `:r6`"]
             ["`:r1`" "$nq$ rounded up, no interpolation" "the inverse of the empirical distribution function"]
             ["`:r2`" "as `:r1`, the mean of two values when $nq$ is an integer" "SAS"]
             ["`:r3`" "$nq$ rounded to the nearest, halves to even, no interpolation" "SAS, older versions"]
             ["`:r4`" "$nq$" "interpolated empirical distribution function"]
             ["`:r5`" "$nq + 1/2$" "hydrology (Hazen)"]
             ["`:r6`" "$(n+1)q$" "SPSS, Minitab"]
             ["`:r7`" "$(n-1)q + 1$" "R, NumPy, spreadsheets"]
             ["`:r8`" "$(n + 1/3)q + 1/3$" "nearly median-unbiased for every distribution"]
             ["`:r9`" "$(n + 1/4)q + 3/8$" "nearly unbiased for a normal distribution"]])

;; The definitions differ for small samples. The quantile function of six values, with steps for `:r1` and lines for the
;; others:

(def six-values [1 2 4 5 7 11])

(defn quantile-function [strategy] (fn [q] (s/quantile six-values q strategy)))

(charts/functions (for [strategy [:legacy :r1 :r4 :r7]] [(str strategy) (quantile-function strategy)])
                  {:domain [0 1] :title "Quantiles of the sample 1, 2, 4, 5, 7, 11" :x "q" :y "Q(q)"})

;; The 0.9 quantile of the six values, and of the numbers from 1 to 1000:

(book/table ["strategy" "six values" "1 to 1000"]
            (for [strategy (sort (keys s/estimation-strategies-list))]
              [(str "`" strategy "`") (format "%.3f" (s/quantile six-values 0.9 strategy)) (format "%.3f" (s/quantile (range 1 1001) 0.9 strategy))]))

;; For a large sample the choice hardly matters. Use `:r7` to repeat a result of R or NumPy.

;; #### Extreme values

;; One wrong reading moves the mean, not the median:

(def readings [10.1 9.8 10.3 10.0 9.9])

(map (fn [sample] [(s/mean sample) (s/median sample)]) [readings (conj readings 1000.0)])

(book/examples
 (s/quantile (range 1 11) 0.25)
 (s/quantile (range 1 11) 0.25 :r7)
 (s/quantiles (range 1 11))
 (s/quantiles (range 1 11) [0.1 0.9] :r7)
 (s/percentile (range 1 11) 25)
 (s/percentiles (range 1 11) [10 50 90])
 (s/median [3 1 2 10])
 (s/median [3 1 2 10] :r1)
 (s/median-3 3 1 2)
 (s/median []))

;; ## Weighted quantiles

(book/defined-functions "Weighted quantiles" '[wquantile wquantiles wmedian])

;; Weighted quantiles describe values which stand for different amounts: incomes of regions with different
;; populations, measurements with different precision, survey answers with sampling weights. The share $q$ is a share
;; of the total weight.
;;
;; The values are sorted, $w_i$ is the weight of $x_{(i)}$, and each value gets its cumulative weight:
;;
;; $$W_k = \frac{\sum_{i \le k} w_i}{\sum_i w_i}$$
;;
;; The quantile is read from the points $(W_k, x_{(k)})$ at $W = q$. The method says what happens between two points.
;;
;; The calls:
;;
;; * `(wquantile vs ws q)`, `(wquantile vs ws q method)` - one weighted quantile; return a double.
;; * `(wquantiles vs ws)`, `(wquantiles vs ws qs)`, `(wquantiles vs ws qs method)` - several at once; return a vector.
;; * `(wmedian vs ws)`, `(wmedian vs ws method)` - the weighted median; return a double.

(book/parameters [{:name "`vs`" :meaning "the values" :values "numbers, in any order"}
                  {:name "`ws`" :meaning "the weights" :values "non-negative numbers, one per value; a value with the weight 0 is ignored"}
                  {:name "`q`, `qs`" :meaning "the share of the total weight, or a sequence" :values "above 0, up to 1; `qs` is by default 0.25, 0.5, 0.75 and 1"}
                  {:name "`method`" :meaning "between two points" :values "`:linear` (default) - a line; `:step` - the value whose weight reaches $q$; `:average` - the mean of this value and the one before it"}])

;; The three methods for the values 1, 2, 3 and 6 with the weights 1, 3, 1 and 1:

(def weighted-values [1 2 3 6])

(def value-weights [1 3 1 1])

(charts/functions (for [method [:linear :step :average]]
                    [(str method) (fn [q] (s/wquantile weighted-values value-weights q method))])
                  {:domain [0.001 1] :title "Weighted quantiles of 1, 2, 3, 6 with the weights 1, 3, 1, 1" :x "q" :y "Q(q)"})

;; The value 2 holds half of the weight, so the step function stays at 2 from 1/6 to 2/3.

;; #### Income of regions

;; Three regions with the mean income 20, 30 and 90 (thousands) and 5, 4 and 1 million inhabitants. The median over the
;; regions is 30. The median over the inhabitants, taken with `:step`, is the income of the largest region:

[(s/median [20 30 90]) (s/wmedian [20 30 90] [5 4 1] :step)]

(book/warning "Equal weights do not give `median`"
              (str "With equal weights `:linear` corresponds to the strategy `:r4`, not to the default of `median`: "
                   "`(s/wmedian [1 2 3 4] [1 1 1 1])` is 2.0 and `(s/median [1 2 3 4])` is 2.5."))

(book/examples
 (s/wquantile [1 2 3 4] [1 1 1 1] 0.25)
 (s/wquantiles [1 2 3 4] [1 1 1 1])
 (s/wquantiles [1 2 3 4] [4 1 1 2] [0.5 0.875])
 (s/wquantiles [1 2 3 4] [4 1 1 2] [0.5 0.875] :step)
 (s/wmedian [1 2 3 4] [1 2 1 1])
 (s/wmedian [1 2 3 4] [1 2 1 1] :average)
 (s/quantile [1 2 3 4] 0.25 :r4)
 (s/wmedian [10 20 30] [0 1 1]))

;; ## Expectiles

(book/defined-functions "Expectiles" '[expectile])

;; An expectile is to the mean what a quantile is to the median: it moves from the smallest to the largest value as
;; $\tau$ goes from 0 to 1, and $\tau = 0.5$ is the mean. A quantile counts how many values lie on each side, an
;; expectile also uses how far they lie. It serves as a measure of risk, where the size of a rare loss matters.
;;
;; The expectile $e_\tau$ balances the weighted distances to the values above and below it:
;;
;; $$\tau \sum_{x_i > e_\tau} w_i (x_i - e_\tau) = (1 - \tau) \sum_{x_i \le e_\tau} w_i (e_\tau - x_i)$$
;;
;; The calls:
;;
;; * `(expectile vs tau)` - the expectile; returns a double.
;; * `(expectile vs weights tau)` - the weighted expectile; returns a double.

(book/parameters [{:name "`vs`" :meaning "the values $x_i$" :values "numbers"}
                  {:name "`weights`" :meaning "the weights $w_i$" :values "non-negative numbers, one per value, or `nil` for equal weights"}
                  {:name "`tau`" :meaning "the level $\\tau$" :values "from 0 (the minimum) to 1 (the maximum)"}])

;; Quantiles and expectiles of the zinc concentration in 155 soil samples, a sample with a long right tail:

(def meuse (data/dataset :meuse))

(data/data-table meuse)

(data/source-note :meuse)

(def zinc (map :zinc meuse))

(charts/functions [["quantile" (fn [q] (s/quantile zinc q))] ["expectile" (fn [tau] (s/expectile zinc tau))]]
                  {:domain [0 1] :title "Quantiles and expectiles of the zinc concentration" :x "level" :y "zinc (ppm)"})

;; In the lower half the expectile lies above the quantile, because it feels the distant large values. At 0.5 the two
;; are the median and the mean:

[(s/quantile zinc 0.5) (s/expectile zinc 0.5) (s/mean zinc)]

;; #### The size of extreme losses

;; Two portfolios lose the same amount in 95 of 100 cases, and differ in the last five. The 0.9 quantile does not see
;; the difference, the 0.9 expectile does:

(def moderate-losses (concat (repeat 95 1.0) (repeat 5 10.0)))

(def severe-losses (concat (repeat 95 1.0) (repeat 5 100.0)))

(map (fn [losses] [(s/quantile losses 0.9) (s/expectile losses 0.9)]) [moderate-losses severe-losses])

(book/examples
 (s/expectile [1 2 3 4] 0.5)
 (s/expectile [1 2 3 4] 0.9)
 (s/expectile [1 2 3 4] 0)
 (s/expectile [1 2 3 4] [1 1 1 5] 0.5)
 (s/mean [1 2 3 4] [1 1 1 5]))

;; ## Mode

(book/defined-functions "Mode" '[mode modes wmode wmodes])

;; The mode is the most frequent value. It fits counts, sizes and categories, where a mean has no meaning. For
;; measurements, which rarely repeat, the mode is the position of the peak of the density and has to be estimated.
;;
;; The methods of `mode` and `modes`:
;;
;; * without a method: the value which occurs most often;
;; * `:histogram`: the peak inside the highest bin. The bin starts at $L$, has the width $h$ and the count $f_m$, and
;;   its neighbours have the counts $f_{m-1}$ and $f_{m+1}$:
;;
;; $$\text{mode} = L + h\, \frac{f_m - f_{m-1}}{2 f_m - f_{m-1} - f_{m+1}}$$
;;
;; * `:pearson`: a rule of thumb for one peak with a small skewness:
;;
;; $$\text{mode} \approx 3\, \text{median} - 2\, \text{mean}$$
;;
;; * `:kde`: the value of the sample with the highest [kernel density](kernels.density.html).
;;
;; The calls:
;;
;; * `(mode vs)`, `(mode vs method)`, `(mode vs method opts)` - one mode; return a double.
;; * `(modes vs)`, `(modes vs method)`, `(modes vs method opts)` - several candidates; return a sequence.
;; * `(wmode vs)`, `(wmode vs weights)` - the value with the largest total weight; return an element of `vs`.
;; * `(wmodes vs)`, `(wmodes vs weights)` - all such values; return a sequence.

(book/parameters [{:name "`vs`" :meaning "the sample" :values "numbers for `mode` and `modes`; any values, also keywords and strings, for `wmode` and `wmodes`"}
                  {:name "`method`" :meaning "the estimator" :values "`:histogram`, `:pearson`, `:kde`; no method - exact counts"}
                  {:name "`opts`" :meaning "options of the method, a map"
                   :values (str "`:histogram`: `:bins`, a number or a rule of " (book/see "statistics/histograms.clj" "Number of bins") " (default `:rice`); `:pearson`: `:estimation-strategy` of the median; `:kde`: `:kernel` (default `:gaussian`), `:bandwidth` and other options of the kernel density")}
                  {:name "`weights`" :meaning "the weights of the values" :values "non-negative numbers, one per value; default 1"}])

;; #### Repeated values and ties

;; With a tie `mode` returns the smallest value, `modes` returns all in increasing order:

[(s/mode [4 2 2 7 4]) (s/modes [4 2 2 7 4])]

;; Categories need `wmode`. Four orders of a café and the number of cups in each. Tea was ordered most often, but most
;; of the cups were coffee:

(def orders [:tea :coffee :tea :juice])

[(s/wmode orders) (s/wmode orders [1 5 2 4])]

;; #### The peak of a continuous sample

;; The time between eruptions of the geyser Old Faithful has two peaks:

(def geyser (data/dataset :faithful))

(data/data-table geyser)

(data/source-note :faithful)

(def waiting (map :waiting geyser))

(def waiting-density (k/kernel-density :gaussian waiting))

(def waiting-modes [["no method" (s/mode waiting)]
                    [":histogram" (s/mode waiting :histogram)]
                    [":kde" (s/mode waiting :kde)]
                    [":pearson" (s/mode waiting :pearson)]])

(charts/histogram (s/histogram waiting :rice) {:density? true :curves [["density" waiting-density]] :markers waiting-modes
                                               :title "Four estimates of the mode" :x "waiting time (min)"})

(book/table ["method" "mode (min)"] (map (fn [[method m]] [method (format "%.2f" m)]) waiting-modes))

;; `:histogram` and `:kde` find the higher peak, their lines almost coincide. `:pearson` assumes one peak and misses it.

(book/warning "`modes` with a method returns a ranking"
              "With `:histogram` or `:kde`, `modes` returns an estimate for every bin or every value, ordered from the highest density, not only the peaks. Take the first ones, or use `mode`.")

;; The first five different values of the ranking lie next to each other around one peak:

(take 5 (distinct (s/modes waiting :kde)))

(book/examples
 (s/mode [1 2 2 3])
 (s/modes [1 1 2 2 3])
 (s/mode [1 2 2 3 7] :pearson)
 (s/mode [1 2 2 3 7] :histogram {:bins 3})
 (s/mode [1 2 2 3 7] :kde {:bandwidth 0.5 :kernel :epanechnikov})
 (s/wmode ["a" "b" "b"])
 (s/wmode [:a :b :c] [1 3 2])
 (s/wmodes [:a :b :c] [3 3 2]))

;; ## Variance and standard deviation

(book/defined-functions "Variance and standard deviation"
  [["Sample" '[variance stddev]]
   ["Population" '[population-variance population-stddev]]
   ["Weighted" '[wvariance wstddev population-wvariance population-wstddev]]
   ["Relative" '[variation sem]]])

;; The variance is the mean squared distance from the mean, and the standard deviation is its square root, in the
;; units of the data. Both use every value, so one outlier can dominate them.
;;
;; A **sample** represents something larger. Its variance is divided by $n - 1$, because the mean was estimated from the
;; same values:
;;
;; $$s^2 = \frac{1}{n-1} \sum_i (x_i - \bar{x})^2$$
;;
;; A **population** is all there is, so its variance is divided by $n$:
;;
;; $$\sigma^2 = \frac{1}{n} \sum_i (x_i - \bar{x})^2$$
;;
;; Weights are frequencies, how many times a value was seen, and $\bar{x}_w$ is the weighted mean:
;;
;; $$s_w^2 = \frac{\sum_i w_i (x_i - \bar{x}_w)^2}{\sum_i w_i - 1}, \quad \sigma_w^2 = \frac{\sum_i w_i (x_i - \bar{x}_w)^2}{\sum_i w_i}$$
;;
;; The coefficient of variation compares spreads of different units or sizes:
;;
;; $$\text{CV} = \frac{s}{\bar{x}}$$
;;
;; The standard error of the mean says how far the mean of a sample is, typically, from the mean of the population:
;;
;; $$\text{SEM} = \frac{s}{\sqrt{n}}$$
;;
;; The calls:
;;
;; * `(variance vs)`, `(variance vs mu)` - $s^2$; return a double.
;; * `(stddev vs)`, `(stddev vs mu)` - $s$; return a double.
;; * `(population-variance vs)`, `(population-variance vs mu)` - $\sigma^2$; return a double.
;; * `(population-stddev vs)`, `(population-stddev vs mu)` - $\sigma$; return a double.
;; * `(wvariance vs freqs)`, `(wstddev vs freqs)` - $s_w^2$ and $s_w$; return a double.
;; * `(population-wvariance vs freqs)`, `(population-wstddev vs weights)` - $\sigma_w^2$ and $\sigma_w$; return a
;;   double.
;; * `(variation vs)` - CV; returns a double.
;; * `(sem vs)` - SEM; returns a double.

(book/parameters [{:name "`vs`" :meaning "the values" :values "numbers; one value gives 0.0, none gives `NaN`; `variation` needs positive values"}
                  {:name "`mu`" :meaning "the mean of `vs`, when it is already known, to save time" :values "the mean of these values"}
                  {:name "`freqs`, `weights`" :meaning "the frequencies $w_i$" :values "non-negative numbers, one per value, with a sum above 1 for the sample versions"}])

;; #### Sample or population

;; Ten thousand samples of 5 normal values with the variance 1. Divided by $n-1$ the variances average to 1, divided by
;; $n$ they average to 0.8:

(def small-samples (let [rng (r/rng :mersenne 5)] (vec (repeatedly 10000 (fn [] (vec (repeatedly 5 (fn [] (r/grandom rng)))))))))

[(s/mean (map s/variance small-samples)) (s/mean (map s/population-variance small-samples))]

;; #### Frequencies

;; The value 1 seen twice, 2 and 3 once each:

[(s/wvariance [1 2 3] [2 1 1]) (s/variance [1 1 2 3])]

(book/possible-issue "weights which sum to 1"
                     "The sample versions divide by the sum of the weights minus 1. Weights normalised to the sum 1 give infinity, and smaller sums give a negative variance. Use the population version for such weights:"
                     (book/examples
                      (s/wvariance [1 2 3] [0.25 0.25 0.5])
                      (s/population-wvariance [1 2 3] [0.25 0.25 0.5])))

;; #### The precision of a mean

;; The standard deviation of the waiting times does not depend on the number of observations, the standard error does.
;; It is roughly halved by four times more data:

(map (fn [n] [n (s/stddev (take n waiting)) (s/sem (take n waiting))]) [17 68 272])

(book/warning "`mu` is not another centre"
              (str "`mu` has to be the mean of the values. With a different number the result is still the spread around the mean. For another centre use `moment` with `:center`, see "
                   (book/see "statistics/shape_intervals.clj" "Moments") "."))

(book/examples
 (s/variance [1 2 3 4])
 (s/population-variance [1 2 3 4])
 (s/variance [1 2 3 4] 2.5)
 (s/stddev [1 2 3 4])
 (s/population-stddev [1 2 3 4])
 (s/wstddev [1 2 3] [2 1 1])
 (s/population-wstddev [1 2 3] [2 1 1])
 (s/variation [1 2 3 4])
 (s/sem [1 2 3 4])
 (s/stddev [1]))

;; ## Robust spread

(book/defined-functions "Robust spread" '[median-absolute-deviation mad mean-absolute-deviation iqr robust-stddev])

;; A robust measure hardly changes when a few values are wrong. Use one when the data may have outliers, and always
;; when the spread itself is used to find them.
;;
;; * `median-absolute-deviation`, or `mad`, is the median distance from the median. Almost half of the values may be
;;   wrong before it breaks:
;;
;; $$\text{MAD} = \text{median}_i\, |x_i - \text{median}(x)|$$
;;
;; * `iqr`, the interquartile range, is the width of the middle half of the data:
;;
;; $$\text{IQR} = Q(0.75) - Q(0.25)$$
;;
;; * `mean-absolute-deviation` is the mean distance from the mean, less sensitive than the standard deviation, but not
;;   robust:
;;
;; $$\text{MeanAD} = \frac{1}{n} \sum_i |x_i - \bar{x}|$$
;;
;; * `robust-stddev` scales such a measure so that it estimates the standard deviation of normal data. Its result can
;;   replace `stddev`.
;;
;; The calls:
;;
;; * `(median-absolute-deviation vs)` - MAD; returns a double.
;; * `(median-absolute-deviation vs center-or-estimation-strategy)` - around a given centre, or with another
;;   definition of the medians; returns a double.
;; * `(median-absolute-deviation vs center estimation-strategy)` - both; returns a double.
;; * `mad` - the same function.
;; * `(mean-absolute-deviation vs)`, `(mean-absolute-deviation vs center)` - MeanAD; return a double.
;; * `(iqr vs)`, `(iqr vs estimation-strategy)` - IQR; return a double.
;; * `(robust-stddev vs)`, `(robust-stddev vs typ)` - the estimated standard deviation; return a double.

(book/parameters [{:name "`vs`" :meaning "the sample" :values "numbers"}
                  {:name "`center`" :meaning "the point the distances are measured from" :values "a number, or `nil` for the median (MAD) or the mean (MeanAD)"}
                  {:name "`estimation-strategy`" :meaning "the definition of the median or the quartiles" :values "`:legacy` (default) or `:r1` to `:r9`, see [Quantiles](#quantiles)"}
                  {:name "`typ`" :meaning "the estimator of `robust-stddev`" :values "`:mad` (default), a number between 0 and 0.5, or a keyword of the table below; anything else throws"}])

;; #### Estimators of the standard deviation

;; The breakdown point is the share of wrong values an estimator survives. The efficiency compares its precision for a
;; large clean normal sample with that of `stddev`, which is 100%:

(book/table ["`typ`" "estimator" "breakdown" "efficiency"]
            [["`:mad`" "MAD divided by 0.6745" "50%" "37%"]
             ["`:iqr`" "IQR divided by 1.349" "25%" "37%"]
             ["`:sn`" "Rousseeuw and Croux: the median over $i$ of the medians over $j$ of the distances of two values, times 1.1926" "50%" "58%"]
             ["`:qn`" "Rousseeuw and Croux: the lower quarter of the distances of two values, times 2.2191" "50%" "82%"]
             ["`:tukey`, `:biweight`" "Tukey's biweight: the weight of a value falls to 0 at 9 MAD from the median" "50%" "92%"]
             ["`:gini`" "the mean distance of two values, times $\\sqrt{\\pi}/2$" "0%" "98%"]
             ["`:meanad`" "MeanAD times $\\sqrt{\\pi/2}$" "0%" "88%"]
             ["`:stddev`" "`stddev`" "0%" "100%"]
             ["a number $p$" "the distance of the quantiles $p$ and $1-p$, divided by the same distance for the standard normal; 0.25 is `:iqr`" "$p$" "depends on $p$"]]
            {:widths [2 6 1.5 1.5]})

;; `:sn` and `:qn` compare all pairs of values. `:qn` keeps the distances in memory, so use it for up to a few thousand
;; values.

;; #### One wrong value

;; Twenty readings around 10 with the standard deviation 1, then the same readings with the last one entered without
;; its decimal point, ten times larger:

(def clean-readings (let [rng (r/rng :mersenne 11)] (vec (repeatedly 20 (fn [] (r/grandom rng 10.0 1.0))))))

(def wrong-readings (update clean-readings 19 (fn [x] (* 10.0 x))))

(book/table ["estimator" "clean" "one wrong value"]
            (for [typ [:stddev :meanad :gini :tukey :qn :sn :iqr :mad 0.1]]
              [(str "`" typ "`") (format "%.2f" (s/robust-stddev clean-readings typ)) (format "%.2f" (s/robust-stddev wrong-readings typ))]))

;; The estimators with the breakdown point 0 explode, the others hardly change.

(book/examples
 (s/mad [1 2 4 7 11 16])
 (s/mad [1 2 4 7 11 16] 2.0)
 (s/mad [1 2 4 7 11 16] :r1)
 (s/mad [1 2 4 7 11 16] 3.0 :r1)
 (s/mean-absolute-deviation [1 2 3 4 100])
 (s/mean-absolute-deviation [1 2 3 4 100] 3.0)
 (s/iqr [1 2 3 4 5 6])
 (s/iqr [1 2 3 4 5 6] :r7)
 (s/robust-stddev [1 2 3 4 5 6])
 (s/robust-stddev [1 1 1 1 5]))

;; The last result is 0: more than half of the values are equal, so the median distance is 0.

;; ## Comparison

;; The question is which measure to trust when some of the data may be wrong. A thousand samples of 50 values are
;; drawn from two distributions:
;;
;; * "normal": the standard normal distribution, the mean 0 and the standard deviation 1;
;; * "10% outliers": the same, but every value has a 10% chance to come from a ten times wider distribution.

(defn random-samples
  [outlier-share seed]
  (let [rng (r/rng :mersenne seed)]
    (vec (repeatedly 1000 (fn [] (vec (repeatedly 50 (fn [] (* (if (< (r/drandom rng) outlier-share) 10.0 1.0) (r/grandom rng))))))))))

(def normal-samples (random-samples 0.0 21))

(def contaminated-samples (random-samples 0.1 22))

(charts/histogram [["normal" (s/histogram (first normal-samples) (range -30 31))]
                   ["10% outliers" (s/histogram (first contaminated-samples) (range -30 31))]]
                  {:title "The first sample of both kinds" :x "value"})

(defn rms-error
  "The root mean square error of `estimator` over `samples`, the true value being `truth`."
  [estimator truth samples]
  (s/powmean (map (fn [sample] (m/abs (- (estimator sample) truth))) samples) 2.0))

;; The function `rms-error` above measures the typical distance of an estimate from the true value. For the centre, 0,
;; `trimmed mean` is the mean of the middle 60% of the values, `(mean (trim vs 0.2))`, see [Trimming and
;; winsorizing](statistics.transformations.html#trimming-and-winsorizing):

(def location-errors
  (for [[label estimator] [["mean" s/mean] ["median" s/median] ["trimmed mean" (fn [vs] (s/mean (s/trim vs 0.2)))]
                           ["mode :kde" (fn [vs] (s/mode vs :kde))]]]
    [label {"normal" (rms-error estimator 0.0 normal-samples) "10% outliers" (rms-error estimator 0.0 contaminated-samples)}]))

(charts/error-dots location-errors {:title "Error of the estimated centre, 50 values" :x "RMS error (log scale)"})

;; For the spread, the standard deviation 1 of the clean part:

(def spread-errors
  (for [typ [:stddev :gini :meanad :tukey :qn :sn :iqr :mad]]
    [(str typ) {"normal" (rms-error (fn [vs] (s/robust-stddev vs typ)) 1.0 normal-samples)
                "10% outliers" (rms-error (fn [vs] (s/robust-stddev vs typ)) 1.0 contaminated-samples)}]))

(charts/error-dots spread-errors {:title "Error of the estimated standard deviation, 50 values" :x "RMS error (log scale)"})

;; For clean data the classical measures are the most precise. With outliers their errors grow many times, those of
;; the robust ones much less. The trimmed mean and `:tukey` are good in both cases.

;; ## Use cases

;; #### The average fuel consumption of a fleet

;; Miles per gallon can't be averaged with `mean`, when every car drives the same distance. Find the consumption of the
;; whole fleet of 32 cars, each driving 100 miles:
;;
;; 1. Take the fuel used by each car: 100 miles divided by its mpg.
;; 2. Divide the total distance by the total fuel.
;; 3. Compare it with the harmonic mean.

(def cars (data/dataset :mtcars))

(data/data-table cars)

(data/source-note :mtcars)

(def mpg (map :mpg cars))

;; Steps 1 and 2:

(def fuel-used (map (fn [x] (/ 100.0 x)) mpg))

(/ (* 100.0 (count mpg)) (s/sum fuel-used))

;; Step 3. The harmonic mean is the same number up to rounding, the arithmetic mean is too optimistic:

[(s/harmean mpg) (s/mean mpg)]

;; #### Which measurement varies the most?

;; The columns of the car data have different units, so their standard deviations can't be compared. Rank them by their
;; relative spread:
;;
;; 1. Choose the columns with positive measurements.
;; 2. Compute the coefficient of variation of each.
;; 3. Sort and draw them.

(def relative-spread
  (sort-by second > (map (fn [column] [(name column) (s/variation (map column cars))]) [:mpg :disp :hp :drat :wt :qsec])))

(charts/value-bars relative-spread {:title "Coefficient of variation of the car measurements" :x "standard deviation / mean"})

;; The displacement (`disp`) and the power (`hp`) vary by about half of their mean, the time over a quarter of a mile
;; (`qsec`) by a tenth.

;; ## Reference

;; Deprecated functions, each entry names its replacement:

(book/defined-functions "Deprecated" '[wmean])

(reference/reference)
