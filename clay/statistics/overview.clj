^:kindly/hide-code
(ns statistics.overview
  (:require [fastmath.stats :as s]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats 'fastmath.stats.bins 'fastmath.stats.binary 'fastmath.stats.bootstrap)

;; # Statistics {.unnumbered}

;; `fastmath.stats` describes samples, measures how variables depend on each other and tests hypotheses. Three
;; namespaces extend it: `fastmath.stats.bins` (rules for the number of histogram bins), `fastmath.stats.binary`
;; (measures of a binary classifier) and `fastmath.stats.bootstrap` (resampling). This page covers:
;;
;; * **Summary of a sample**: `stats-map`, 24 statistics of a sample in one call.
;; * **Conventions**: what all the functions share: input, options, quantiles, missing values.
;; * **P-value and sides**: `p-value`, how a test turns its statistic into a probability.
;; * **Choosing a function**: a table from a question about the data to a function and its page.
;; * **Use cases**: a first look at a new variable, and a test of a paired experiment step by step.
;;
;; The pages of this part:
;;
;; * [Location and spread](statistics.location_spread.html): means, quantiles, modes, variance and robust measures.
;; * [Shape, intervals and outliers](statistics.shape_intervals.html): moments, skewness, kurtosis, intervals, fences.
;; * [Histograms](statistics.histograms.html): counts per bin in one and two dimensions, the number of bins.
;; * [Transformations](statistics.transformations.html): scaling, trimming, Box-Cox and Yeo-Johnson.
;; * [Correlation and distance](statistics.correlation_distance.html): correlation, errors of a prediction, distances
;;   between distributions.
;; * [Contingency tables](statistics.contingency.html): association and agreement of categorical variables.
;; * [Classification](statistics.classification.html): confusion matrix, binary and multiclass measures, ROC and AUC.
;; * [Effect size](statistics.effect_size.html): how large a difference is.
;; * [Tests of location and variance](statistics.tests_location.html): t, ANOVA, rank and variance tests.
;; * [Tests of distribution and counts](statistics.tests_distribution.html): normality, goodness of fit, counts.
;; * [Resampling, power and multiple testing](statistics.resampling.html): bootstrap, permutation tests, sample size.
;; * [Time series](statistics.time_series.html): autocorrelation.

(require '[fastmath.stats :as s]
         '[fastmath.core :as m]
         '[fastmath.random :as r])

;; ## Summary of a sample

(book/defined-functions "Summary of a sample" '[stats-map])

;; `stats-map` gives a quick overview of a sample: how many values there are, where they lie, how far they spread,
;; whether they are symmetric and which of them are outliers.
;;
;; The calls:
;;
;; * `(stats-map vs)` - the statistics of `vs`; returns a map.
;; * `(stats-map vs estimation-strategy)` - the same with another definition of the quartiles; returns a map.
;;
;; The returned map:
;;
;; * `:Size`, `:Total` - the number of the values and their sum;
;; * `:Min`, `:Max`, `:Range` - the smallest and the largest value and their distance;
;; * `:Mean`, `:Median`, `:Mode` - the average, the middle and the most frequent value;
;; * `:SD`, `:Variance` - the sample standard deviation and variance (divided by $n-1$);
;; * `:SEM` - the standard error of the mean;
;; * `:MAD` - the median absolute deviation;
;; * `:Q1`, `:Q3`, `:IQR` - the quartiles and their distance;
;; * `:LIF`, `:UIF` - the inner fences, 1.5 IQR below `:Q1` and above `:Q3`;
;; * `:LOF`, `:UOF` - the outer fences, 3 IQR below `:Q1` and above `:Q3`;
;; * `:LAV`, `:UAV` - the adjacent values, the smallest and the largest value inside the inner fences;
;; * `:Outliers` - the values outside the inner fences;
;; * `:Skewness`, `:Kurtosis` - the asymmetry and the weight of the tails, both 0 for a normal distribution.

(book/parameters [{:name "`vs`" :meaning "the sample" :values "numbers, at least one value"}
                  {:name "`estimation-strategy`" :meaning "the definition of the quartiles, used also by the fences, adjacent values and outliers; `:Median` and `:MAD` do not change"
                   :values (str "`:legacy` (default) or `:r1` to `:r9`, see " (book/see "statistics/location_spread.clj" "Quantiles"))}])

;; The fuel consumption of 32 cars, `mpg` (miles per US gallon, more is better), by the number of cylinders:

(def cars (data/dataset :mtcars))

(data/data-table cars)

(data/source-note :mtcars)

(def mpg-by-cylinders (sort-by key (update-vals (group-by :cyl cars) (fn [rows] (map :mpg rows)))))

(charts/groups (for [[cylinders mpg] mpg-by-cylinders] [(str (long cylinders) " cylinders") mpg])
               {:title "Fuel consumption by the number of cylinders" :y "mpg"})

;; A box spans the quartiles with the median inside, the whiskers end at the adjacent values, the red cross is the mean.
;; The numbers behind the boxes, one `stats-map` per group:

(def summaries (map (fn [[cylinders mpg]] [cylinders (s/stats-map mpg)]) mpg-by-cylinders))

(book/table (into ["statistic"] (map (fn [[cylinders]] (str (long cylinders) " cylinders")) summaries))
            (for [k [:Size :Min :Max :Range :Mean :Median :SD :SEM :MAD :Q1 :Q3 :IQR :LIF :UIF :LAV :UAV :Outliers :Skewness :Kurtosis]]
              (into [(str "`" k "`")]
                    (map (fn [[_ m]] (let [v (k m)] (cond (int? v) v
                                                          (number? v) (format "%.2f" v)
                                                          (seq v) (pr-str (vec v))
                                                          :else "none")))
                         summaries))))

;; Fewer cylinders go further: the smallest value of the 4-cylinder cars equals the largest one of the 6-cylinder cars.
;; No car lies outside the inner fences.
;;
;; Another definition of the quartiles moves the fences. With `:r7`, the default of R and NumPy, three of the
;; 8-cylinder cars are outliers:

(def eight-cylinders (val (last mpg-by-cylinders)))

[(:Outliers (s/stats-map eight-cylinders)) (:Outliers (s/stats-map eight-cylinders :r7))]

(book/examples
 (:Mean (s/stats-map [1 2 3 4 5]))
 (:IQR (s/stats-map [1 2 3 4 5]))
 (:IQR (s/stats-map [1 2 3 4 5] :r7))
 (select-keys (s/stats-map [7]) [:Size :SD :Skewness]))

;; ## Conventions

;; #### Input

;; A sample is any sequence of numbers or a `double` array. An array is never changed. Grouped data are a sequence of
;; samples:

(s/mean (double-array [1 2 3]))

(map s/mean [[1 2 3] [10 20]])

;; #### Results

;; A single number is a `double`. An interval is a vector of the lower end, the upper end and the centre. A test or a
;; histogram is a map, described on its page.

(s/ci [4.1 5.0 5.2 5.9 6.3])

;; #### Options

;; Options are a map, or for one main option a plain argument. A `nil` option is a missing one. The significance level
;; `alpha` lies strictly between 0 and 1, its default is 0.05, and any other value throws:

(= (s/ci [1 2 3 4]) (s/ci [1 2 3 4] nil) (s/ci [1 2 3 4] 0.05))

(try (s/ci [1 2 3 4] 95) (catch Exception e (ex-message e)))

(book/warning "Unknown keywords"
              (str "Most functions ignore an unknown keyword and use their default, so a typing error gives a result without a "
                   "message: `(s/skewness vs :bowly)` is the default `:G1`, not `:bowley`."))

;; #### Definitions which differ from other software

;; The defaults follow common textbook definitions, not always those of R or Python:

(book/table ["statistic" "fastmath" "R" "SciPy and NumPy"]
            [["quantiles" "type 6, `:legacy`" "type 7, here `:r7`" "type 7, here `:r7`"]
             ["variance, standard deviation" "divided by $n-1$" "divided by $n-1$" "NumPy: divided by $n$, here `population-variance`"]
             ["skewness, kurtosis" "corrected for bias, `:G1` and `:G2`; the kurtosis of a normal distribution is 0" "not in base R" "SciPy: not corrected, here `:g1` and `:g2`"]
             ["median absolute deviation" "not scaled" "`mad` is multiplied by 1.4826, here `(robust-stddev vs :mad)`" "SciPy: not scaled"]])

;; #### Missing values

;; Remove `NaN` values first, because the functions treat them differently: `mean` returns `NaN`, `median` skips them,
;; `trim` replaces them by the median.

(def with-gap [1.0 2.0 ##NaN 4.0 5.0])

[(s/mean with-gap) (s/median with-gap) (s/trim with-gap 0.0)]

(s/mean (remove m/nan? with-gap))

;; An empty sample has no statistics: some functions return `NaN`, others throw. Check the size first when it can be 0.

;; ## P-value and sides

(book/defined-functions "P-value and sides" '[p-value])

;; A test asks whether the data contradict a **null hypothesis** $H_0$, usually "there is no effect". It computes a
;; statistic $t$ whose distribution under $H_0$ is known. The **p-value** is the probability, when $H_0$ is true, of a
;; statistic at least as extreme as the observed one. A small p-value means the data would be surprising under $H_0$.
;;
;; `p-value` computes it for any statistic and any distribution of `fastmath.random`. The test functions, e.g.
;; `t-test-one-sample`, call it themselves. Call it directly for a statistic without a test function.
;;
;; What counts as extreme is the alternative hypothesis, the argument `sides`. With the distribution function
;; $F(t) = P(T \le t)$:
;;
;; * greater, the upper tail:
;;
;; $$p = P(T \ge t)$$
;;
;; * less, the lower tail:
;;
;; $$p = P(T \le t) = F(t)$$
;;
;; * two sides, both tails with the probability of the smaller one:
;;
;; $$p = \min\left(1,\ 2 \min\left(P(T \le t),\, P(T \ge t)\right)\right)$$
;;
;; For a discrete distribution both tails include the observed value.
;;
;; The calls:
;;
;; * `(p-value stat)` - two sides, the standard normal distribution; returns a double.
;; * `(p-value distribution stat)` - two sides; returns a double.
;; * `(p-value distribution stat sides)` - the chosen side; returns a double.

(book/parameters [{:name "`distribution`" :meaning "the distribution of the statistic under $H_0$" :values "a distribution of `fastmath.random`; default the standard normal"}
                  {:name "`stat`" :meaning "the observed statistic $t$" :values "a number"}
                  {:name "`sides`" :meaning "the alternative hypothesis"
                   :values "`:two-sided` (default) or `:both` - different; `:greater`, `:right` or `:one-sided-greater` - larger than under $H_0$; `:less`, `:left`, `:one-sided` or `:one-sided-less` - smaller than under $H_0$"}])

;; All the tests have the option `:sides` with these names. An unknown name or `nil` means the default of the test.

;; #### The same statistic, three questions

;; A statistic of 2 with Student's t distribution of 9 degrees of freedom:

(def t9 (r/distribution :t {:degrees-of-freedom 9}))

(map (fn [sides] [sides (s/p-value t9 2.0 sides)]) [:two-sided :greater :less])

(charts/arrange [(charts/null-distribution t9 2.0 {:sides :two-sided :title "two sides" :x "t"})
                 (charts/null-distribution t9 2.0 {:sides :greater :title "greater" :x "t"})
                 (charts/null-distribution t9 2.0 {:sides :less :title "less" :x "t"})]
                {:columns 3})

;; The shaded area is the p-value. A test rejects $H_0$ when the p-value is below a limit, usually 0.05. Here `:greater`
;; gives 0.038 and rejects it, `:two-sided` gives 0.077 and does not. Choose `sides` before looking at the data, never
;; by the result.

;; #### A discrete statistic

;; 15 heads in 20 tosses of a coin. Under $H_0$, a fair coin, the number of heads is binomial. Both tails include their
;; end, 15 or more and 5 or fewer:

(def fair-coin (r/distribution :binomial {:trials 20 :p 0.5}))

(s/p-value fair-coin 15)

(charts/null-distribution fair-coin 15 {:title "Heads in 20 tosses of a fair coin, 15 observed" :x "heads"})

;; Can the coin still be fair? Yes. A fair coin gives a result this extreme in about 4 of 100 such experiments. A test
;; with the limit 0.05 rejects $H_0$ here, and is wrong that often when the coin is fair. One head less is not enough to
;; reject:

(s/p-value fair-coin 14)

;; The p-value describes the fair coin only. A coin with 75% heads gives 15 or more of them in 62% of the experiments:

(r/ccdf (r/distribution :binomial {:trials 20 :p 0.75}) 14)

;; So 15 heads speak against the fair coin, but the probability that this coin is biased also depends on how common such
;; coins are.

;; #### What a p-value does not say

;; The p-value is not the probability that $H_0$ is true, and not the size of an effect.
;;
;; When $H_0$ is true and the statistic is continuous, every p-value between 0 and 1 is equally likely, so 5% of the
;; tests give $p < 0.05$ by chance. A discrete statistic has only a few possible p-values, 11 for the 20 tosses. Two
;; thousand experiments of 20 normal values, first with the mean 0 (no effect), then with the mean 0.5, each tested for
;; the mean 0:

(defn simulated-p-values
  [mean seed]
  (let [rng (r/rng :mersenne seed)]
    (repeatedly 2000 (fn [] (:p-value (s/t-test-one-sample (repeatedly 20 (fn [] (r/grandom rng mean 1.0))) {:mu 0.0}))))))

(def p-without-effect (simulated-p-values 0.0 1))

(def p-with-effect (simulated-p-values 0.5 2))

(charts/arrange [(charts/histogram (s/histogram p-without-effect 20 [0.0 1.0]) {:title "H0 true: the mean is 0" :x "p-value"})
                 (charts/histogram (s/histogram p-with-effect 20 [0.0 1.0]) {:title "H0 false: the mean is 0.5" :x "p-value"})]
                {:columns 2})

;; The share of the p-values below 0.05, the leftmost bar of each chart:

(map (fn [ps] (/ (count (filter (fn [p] (< p 0.05)) ps)) 2000.0)) [p-without-effect p-with-effect])

;; The first share, close to 0.05, is the rate of false alarms: the test reports an effect which does not exist.
;;
;; The second share is the **power** of the test, the probability that it detects an effect which exists. It is 57%
;; here, so 43% of the experiments miss a real effect. A larger sample has more power. Decide before the experiment
;; which power is enough, often 80%, and compute the size of the sample from it, see
;; [Power](statistics.resampling.html#power).

(book/examples
 (s/p-value 1.96)
 (s/p-value r/default-normal 1.96 :greater)
 (s/p-value r/default-normal -1.96 :less)
 (s/p-value (r/distribution :chi-squared {:degrees-of-freedom 1}) 3.84 :greater)
 (s/p-value (r/distribution :binomial {:trials 20 :p 0.5}) 15 :greater)
 (s/p-value r/default-normal 0.0))

;; ## Choosing a function

;; Describe:

(book/table ["question" "data" "functions" "page"]
            [["What is a typical value?" "numbers" "`mean`, `median`, `mode`" (book/see "statistics/location_spread.clj" nil "Location and spread")]
             ["What is the average rate, ratio or speed?" "positive numbers" "`geomean`, `harmean`" (book/see "statistics/location_spread.clj" nil "Location and spread")]
             ["How far do the values spread?" "numbers" "`stddev`, `iqr`, `robust-stddev`" (book/see "statistics/location_spread.clj" nil "Location and spread")]
             ["Is the distribution symmetric, are the tails heavy?" "numbers" "`skewness`, `kurtosis`" (book/see "statistics/shape_intervals.clj" nil "Shape, intervals and outliers")]
             ["Which values are unusual?" "numbers" "`outliers`, `inner-fence-extent`" (book/see "statistics/shape_intervals.clj" nil "Shape, intervals and outliers")]
             ["How precise is the mean?" "numbers" "`ci`, `sem`" (str (book/see "statistics/shape_intervals.clj" "Confidence interval of the mean" "Confidence interval of the mean") ", " (book/see "statistics/location_spread.clj" "Variance and standard deviation" "Variance and standard deviation"))]
             ["What does the distribution look like?" "numbers or points" "`histogram`, `histogram2d`" (book/see "statistics/histograms.clj" nil "Histograms")]
             ["How to make variables comparable or less skewed?" "numbers" "`standardize`, `box-cox-transformation`" (book/see "statistics/transformations.clj" nil "Transformations")]
             ["Do two variables change together?" "pairs of numbers" "`correlation`, `spearman-correlation`" (book/see "statistics/correlation_distance.clj" nil "Correlation and distance")]
             ["How far are the predictions from the data?" "pairs of numbers" "`rmse`, `mae`, `r2`" (book/see "statistics/correlation_distance.clj" nil "Correlation and distance")]
             ["Are two categorical variables related?" "table of counts" "`cramers-v`, `mutual-information`" (book/see "statistics/contingency.clj" nil "Contingency tables")]
             ["Do two raters agree?" "pairs of categories" "`cohens-kappa`" (book/see "statistics/contingency.clj" nil "Contingency tables")]
             ["How good is a classifier?" "labels and predictions" "`binary-measures`, `auc-roc`" (book/see "statistics/classification.clj" nil "Classification")]
             ["How large is a difference?" "two samples or more" "`cohens-d`, `cliffs-delta`, `anova-eta-sq`" (book/see "statistics/effect_size.clj" nil "Effect size")]
             ["Does a series depend on its past?" "numbers in time order" "`acf`, `pacf`" (book/see "statistics/time_series.clj" nil "Time series")]]
            {:widths [4 2 4 3]})

;; Test:

(book/table ["question" "samples" "test" "when the values are far from normal"]
            [["Is the mean equal to a given value?" "one" "`t-test-one-sample`" "`wilcoxon-test`"]
             ["Do two groups differ?" "two independent" "`t-test-two-samples`" "`mann-whitney-test`"]
             ["Did a change have an effect on the same subjects?" "two paired" "`t-test-two-samples` with `:paired?`" "`wilcoxon-test`"]
             ["Does any of the groups differ?" "three or more independent" "`one-way-anova-test`" "`kruskal-test`"]
             ["Which of the groups differ?" "three or more independent" "`tukey-hsd-test`" "`mann-whitney-test` for the pairs, then `adjust-p-values`"]
             ["Does any of the conditions differ for the same subjects?" "three or more matched" "not available" "`friedman-test`"]
             ["Are the variances equal?" "two or more" "`f-test` (two groups)" "`brown-forsythe-test`, `fligner-killeen-test`"]
             ["Does the data follow a normal distribution?" "one" "`shapiro-wilk-test`, `normality-test`" ""]
             ["Does the data follow a given distribution?" "one" "`ad-test-one-sample`, `ks-test-one-sample`" ""]
             ["Do two samples have the same distribution?" "two" "`ks-test-two-samples`" ""]
             ["Is a proportion equal to a given value?" "counts" "`binomial-test`" ""]
             ["Do the counts follow given proportions, are two categorical variables independent?" "counts" "`chisq-test`" "`fisher-exact-test` for a small 2×2 table"]
             ["Did the answers of the same subjects change?" "2×2 table of pairs" "`mcnemar-test`" ""]
             ["Is a correlation different from 0?" "pairs of numbers" "`correlation-test`" "`correlation-test` with `:method :spearman`"]
             ["Any other statistic of two groups or more" "two or more" "`permutation-test`" "`permutation-test`"]]
            {:widths [4 2 3 3]})

;; The tests of means, ranks and variances are on the page [Tests of location and
;; variance](statistics.tests_location.html), those of distributions, counts and proportions on
;; [Tests of distribution and counts](statistics.tests_distribution.html), `correlation-test` on
;; [Correlation and distance](statistics.correlation_distance.html), `permutation-test` and `adjust-p-values` on
;; [Resampling, power and multiple testing](statistics.resampling.html).

;; ## Use cases

;; #### A first look at a new variable

;; Describe the concentration of zinc in 155 soil samples from the banks of the river Meuse:
;;
;; 1. Compute the summary and compare the mean with the median.
;; 2. Draw the histogram.
;; 3. Choose the statistics which fit the shape.

(def meuse (data/dataset :meuse))

(data/data-table meuse)

(data/source-note :meuse)

(def zinc (map :zinc meuse))

;; Step 1. The mean is far above the median, and the skewness is positive:

(def zinc-summary (s/stats-map zinc))

(select-keys zinc-summary [:Size :Min :Max :Mean :Median :Skewness])

;; Step 2:

(charts/histogram (s/histogram zinc) {:markers [["mean" (:Mean zinc-summary)] ["median" (:Median zinc-summary)]] :rug zinc
                                      :title "Zinc in the topsoil of the Meuse banks" :x "zinc (ppm)"})

;; Step 3. The histogram has one peak at low values and a long tail to the right. The median and the quartiles describe
;; such a sample better than the mean and the standard deviation:

(select-keys zinc-summary [:Q1 :Median :Q3])

;; A logarithm makes the values almost symmetric, more on the page [Transformations](statistics.transformations.html):

(s/skewness (map m/log zinc))

;; #### Did the second drug add more sleep?

;; Ten patients took two drugs, one after the other, and the extra hours of sleep were measured for each:
;;
;; 1. State the hypotheses. $H_0$: the mean difference of the two drugs is 0. Alternative: it is different from 0.
;; 2. Take the differences, because the same patients took both drugs.
;; 3. Compute the statistic and its distribution under $H_0$.
;; 4. Compute the p-value and draw it.
;; 5. State the conclusion with the size of the difference and its interval.

(def sleep (data/dataset :sleep))

(data/data-table sleep)

(data/source-note :sleep)

;; Step 2. The rows of both groups are in the same order of patients:

(def extra-sleep (map (fn [drug] (map :extra (filter (fn [row] (== drug (:group row))) sleep))) [1 2]))

(charts/groups (map vector ["drug 1" "drug 2"] extra-sleep) {:pairs? true :reference 0.0 :title "Extra sleep of ten patients" :y "extra sleep (h)"})

(def differences (apply map - (reverse extra-sleep)))

;; Step 3. The mean difference divided by its standard error follows, for normal differences, Student's t distribution
;; with $n - 1 = 9$ degrees of freedom:

(def t-statistic (/ (s/mean differences) (s/sem differences)))

t-statistic

;; Step 4:

(s/p-value t9 t-statistic)

(charts/null-distribution t9 t-statistic {:title "Student's t distribution with 9 degrees of freedom" :x "t"})

;; `t-test-one-sample` does steps 3 and 4 in one call:

(select-keys (s/t-test-one-sample differences {:mu 0.0}) [:t :df :p-value])

;; Step 5. The mean difference and its 95% confidence interval:

(s/ci differences)

;; Drug 2 added about 1.6 hours more than drug 1, with the interval from 0.7 to 2.5 hours, and a difference this large
;; would be rare without an effect (p = 0.003).

;; ## Reference

(reference/reference)
