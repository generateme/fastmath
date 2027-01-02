^:kindly/hide-code
(ns statistics.correlation-distance
  (:require [fastmath.stats :as s]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats)

;; # Correlation and distance {.unnumbered}

;; How strongly do two variables change together, how far are predictions from the truth, and how different are two
;; distributions? This page covers:
;;
;; * **Covariance and correlation**: `correlation` for linear relations, `spearman-correlation` and
;;   `kendall-correlation` for monotonic ones.
;; * **Matrices**: `correlation-matrix`, `covariance-matrix`, all the pairs of several variables, and
;;   `coefficient-matrix` for any other measure.
;; * **Test of a correlation**: `correlation-test`, can the relation be a result of chance?
;; * **Errors of a prediction**: `rmse`, `mae`, `r2` and others.
;; * **Norms of a difference**: `L1`, `L2`, `LInf`, and `count=` for equal values.
;; * **Dissimilarity of distributions**: `dissimilarity`, 41 names of distances between histograms or probabilities.
;; * **Similarity of distributions**: `similarity`, 12 measures of the common part.
;; * **Comparison**: the correlation coefficients on four shapes of data, and the distances of two shifted
;;   distributions.
;; * **Use cases**: a choice between models of fuel consumption, and a map of differences between groups of wines.

(require '[fastmath.stats :as s]
         '[fastmath.core :as m]
         '[fastmath.random :as r])

;; ## Covariance and correlation

(book/defined-functions "Covariance and correlation" '[covariance correlation pearson-correlation spearman-correlation kendall-correlation])

;; A correlation coefficient tells how strongly two variables change together. It has no unit and lies between -1 and 1:
;;
;; * 1 - both grow together, -1 - one grows while the other falls. For Pearson's r the points lie exactly on a straight
;;   line, for Spearman's ρ and Kendall's τ on any curve which only grows or only falls, a monotonic relation.
;; * 0 - no relation **of this kind**. Another kind may exist: the points of a parabola have a correlation of 0 when
;;   both its arms are equally long.
;;
;; The value computed from a sample estimates the correlation in the population from which the sample comes. Another
;; sample gives another value, see [Test of a correlation](#test-of-a-correlation).
;;
;; * **Covariance** (`covariance`) is the mean product of the distances from both means. Its unit is the product of the
;;   units, so its size alone says little:
;;
;; $$\text{cov}(x, y) = \frac{1}{n-1} \sum_i (x_i - \bar{x})(y_i - \bar{y})$$
;;
;; * **Pearson's r** (`correlation`, `pearson-correlation`) divides it by both standard deviations. It measures how
;;   close the points lie to a straight line:
;;
;; $$r = \frac{\text{cov}(x, y)}{s_x s_y}$$
;;
;; * **Spearman's ρ** (`spearman-correlation`) is Pearson's r of the ranks. It measures how close the relation is to a
;;   monotonic one, of any shape. Tied values share their mean rank:
;;
;; $$\rho = r\left(\text{rank}(x), \text{rank}(y)\right)$$
;;
;; * **Kendall's τ** (`kendall-correlation`) compares all the pairs of points: $C$ is the number of concordant pairs,
;;   where $x$ and $y$ change in the same direction, $D$ of discordant ones, $T_x$ and $T_y$ of pairs tied in $x$ and
;;   in $y$. This variant is called τ-b:
;;
;; $$\tau = \frac{C - D}{\sqrt{(N - T_x)(N - T_y)}}, \quad N = \frac{n(n-1)}{2}$$
;;
;; The calls, all return a double:
;;
;; * `(covariance vs1 vs2)`, `(covariance [vs1 vs2])` - covariance of samples.
;; * `(correlation vs1 vs2)`, `(correlation [vs1 vs2])` - Pearson's r.
;; * `(pearson-correlation vs1 vs2)`, `(pearson-correlation [vs1 vs2])` - Pearson's r, checks the lengths.
;; * `(spearman-correlation vs1 vs2)`, `(spearman-correlation [vs1 vs2])` - Spearman's ρ.
;; * `(kendall-correlation vs1 vs2)`, `(kendall-correlation [vs1 vs2])` - Kendall's τ-b.

(book/parameters [{:name "`vs1`, `vs2`" :meaning "the paired observations $x_i$ and $y_i$" :values "numbers, sequences of the same length, at least two values"}])

;; #### A straight line

;; Weight and fuel consumption of 32 cars:

(def cars (data/dataset :mtcars))

(data/data-table cars)

(data/source-note :mtcars)

(def weight (map :wt cars))

(def mpg (map :mpg cars))

;; The slope of the least-squares line is the covariance divided by the variance of $x$:

(defn fit-line [xs ys]
  (let [slope (/ (s/covariance xs ys) (s/variance xs))
        intercept (- (s/mean ys) (* slope (s/mean xs)))]
    (fn [x] (+ intercept (* slope x)))))

(def mpg-line (fit-line weight mpg))

(charts/scatter (map vector weight mpg) {:fits mpg-line :title "Heavier cars use more fuel" :x "weight (1000 lb)" :y "mpg"})

[(s/covariance weight mpg) (s/correlation weight mpg)]

;; Another unit changes the covariance and not the correlation. The same with the weight in kilograms:

(def weight-kg (map (fn [w] (* w 453.592)) weight))

[(s/covariance weight-kg mpg) (s/correlation weight-kg mpg)]

;; #### A curve

;; The concentration of zinc in the soil falls with the distance from the river, fast at first and then slowly:

(def meuse (data/dataset :meuse))

(data/data-table meuse)

(data/source-note :meuse)

(def distance-to-river (map :dist meuse))

(def zinc (map :zinc meuse))

(charts/scatter (map vector distance-to-river zinc)
                {:fits (fit-line distance-to-river zinc)
                 :title "Zinc falls with the distance from the river" :x "normalised distance" :y "zinc (ppm)"})

(book/table ["coefficient" "value"]
            [["Pearson's r" (format "%.3f" (s/correlation distance-to-river zinc))]
             ["Spearman's ρ" (format "%.3f" (s/spearman-correlation distance-to-river zinc))]
             ["Kendall's τ" (format "%.3f" (s/kendall-correlation distance-to-river zinc))]])

;; ρ is stronger than r because the points follow a falling curve, not a line. τ is usually closer to 0 than ρ for the
;; same data, so compare values of one coefficient only.
;;
;; The concordant and the discordant pairs of five points, counted by hand, give τ:

(def five-points [[1 2] [2 1] [3 4] [4 3] [5 5]])

(def pair-directions
  (for [[[x1 y1] & later] (take-while seq (iterate rest five-points))
        [x2 y2] later]
    (if (pos? (* (- x2 x1) (- y2 y1))) :concordant :discordant)))

(frequencies pair-directions)

[(/ (- 8 2) 10.0) (s/kendall-correlation (map first five-points) (map second five-points))]

(book/warning "Correlation is not a cause"
              "A strong correlation can come from a third variable, and a correlation near 0 only excludes a linear (r) or a monotonic (ρ, τ) relation. Draw the points first.")

(book/warning "Sequences without a correlation"
              "Sequences of different lengths throw. A constant sequence has no correlation, the result is `NaN`.")

(book/examples
 (s/covariance [1 2 3] [2 4 6])
 (s/correlation [1 2 3] [2 4 6])
 (s/correlation [[1 2 3] [3 2 1]])
 (s/pearson-correlation [1 2 3 4] [1 3 2 4])
 (s/spearman-correlation [1 2 3 4] [1 10 100 1000])
 (s/pearson-correlation [1 2 3 4] [1 10 100 1000])
 (s/kendall-correlation [1 2 3 4] [1 3 2 4])
 (s/correlation [1 1 1] [1 2 3]))

;; ## Matrices

(book/defined-functions "Matrices" '[correlation-matrix covariance-matrix coefficient-matrix])

;; A matrix shows every pair of several variables at once: which of them carry the same information, which are
;; unrelated.
;;
;; `correlation-matrix` and `covariance-matrix` are `coefficient-matrix` with a ready measure. `coefficient-matrix`
;; takes any function of two sequences. The element in the row $i$ and the column $j$ is
;;
;; $$M_{ij} = f(v_i, v_j)$$
;;
;; The calls, all return a sequence of rows:
;;
;; * `(correlation-matrix vss)`, `(correlation-matrix vss measure)` - correlations, 1 on the diagonal.
;; * `(covariance-matrix vss)` - covariances, the variances on the diagonal.
;; * `(coefficient-matrix vss)`, `(coefficient-matrix vss measure-fn)`,
;;   `(coefficient-matrix vss measure-fn symmetric?)` - any measure.

(book/parameters [{:name "`vss`" :meaning "the variables $v_i$" :values "a sequence of sequences of the same length, one per variable (columns, not rows)"}
                  {:name "`measure`" :meaning "the coefficient" :values "`:pearson` (default), `:spearman`, `:kendall`"}
                  {:name "`measure-fn`" :meaning "the measure $f$" :values "a function of two `double` arrays, default `pearson-correlation`"}
                  {:name "`symmetric?`" :meaning "is $f(a, b) = f(b, a)$" :values "`false` (default); `true` - each pair is computed once"}])

(def car-columns [:mpg :disp :hp :drat :wt :qsec])

(def car-correlations (s/correlation-matrix (for [column car-columns] (map column cars))))

(defn matrix->cells [labels matrix]
  (into {} (for [[row values] (map vector labels matrix)
                 [column value] (map vector labels values)]
             [[row column] value])))

(charts/heat-table (matrix->cells (map name car-columns) car-correlations)
                   {:rows (map name car-columns) :columns (map name car-columns) :diverging? true :colour-domain [-1.0 1.0]
                    :format (fn [v] (format "%.2f" v)) :title "Correlations of six measurements of cars" :color "r" :x "" :y "" :width 600})

;; Displacement (`disp`), power (`hp`) and weight (`wt`) grow together, and the fuel consumption `mpg` falls with all of
;; them. The time of a quarter mile (`qsec`) depends on the power and hardly on the weight.

;; #### Another measure

;; Four measurements of 150 iris flowers, all in centimetres:

(def iris (data/dataset :iris))

(data/data-table iris)

(data/source-note :iris)

(def iris-columns [:sepal_length :sepal_width :petal_length :petal_width])

;; `LInf` is the largest difference between two variables. It needs the same unit in all of them:

(def iris-differences (s/coefficient-matrix (for [column iris-columns] (map column iris)) s/LInf true))

(charts/heat-table (matrix->cells (map name iris-columns) iris-differences)
                   {:rows (map name iris-columns) :columns (map name iris-columns) :format (fn [v] (format "%.1f" v))
                    :title "Largest difference of two measurements of one flower" :color "cm" :x "" :y "" :width 600})

;; The diagonal is 0, a variable doesn't differ from itself. The length of the sepal and the width of the petal differ
;; most, by 5.9 cm in one of the flowers.

(book/examples
 (s/correlation-matrix [[1 2 3 4] [1 3 2 4] [4 3 2 1]])
 (s/correlation-matrix [[1 2 3 4] [1 3 2 4] [4 3 2 1]] :kendall)
 (s/covariance-matrix [[1 2 3] [2 4 6]])
 (s/coefficient-matrix [[1 2 3] [3 2 1]])
 (s/coefficient-matrix [[1 2 3] [1 2 5]] s/me))

;; ## Test of a correlation

(book/defined-functions "Test of a correlation" '[correlation-test])

;; A small sample of unrelated variables has a correlation different from 0 by chance. `correlation-test` tells how
;; often chance alone gives a coefficient at least as far from 0 as the observed one.
;;
;; * **Null hypothesis**: the correlation in the population is 0.
;; * **Assumptions**: independent pairs. `:pearson` also needs a normal distribution of at least one of the variables
;;   and is sensitive to outliers. `:spearman` and `:kendall` use only the order of the values, not the distances
;;   between them. They need no normal distribution and accept grades, e.g. 1 - bad, 2 - average, 3 - good.
;;
;; Each method has its own statistic, and its p-value comes from the distribution of this statistic for unrelated
;; variables:
;;
;; * `:pearson` - Student's t distribution with $n - 2$ degrees of freedom:
;;
;; $$t = r \sqrt{\frac{n - 2}{1 - r^2}}$$
;;
;; * `:spearman` - the sum of the squared differences of the ranks. It is 0 for the same order of both variables.
;;   Without ties it gives ρ directly:
;;
;; $$S = \sum_i \left(\text{rank}(x_i) - \text{rank}(y_i)\right)^2, \quad \rho = 1 - \frac{6 S}{n(n^2 - 1)}$$
;;
;; For data with ties the statistic is replaced by $t$ computed as for `:pearson`, with ρ in place of $r$.
;;
;; * `:kendall` - the number $C$ of the concordant pairs in a small sample without ties. Otherwise the difference of the
;;   concordant and the discordant pairs in units of its standard deviation, a z-score:
;;
;; $$z = \frac{C - D}{\sqrt{n(n - 1)(2n + 5)/18}}$$
;;
;; This is the form without ties, which make the variance under the root smaller. All the p-values are those of
;; `cor.test` of R:

(book/table ["method" "data" "distribution of the statistic"]
            [["`:pearson`" "all" "Student's t, $n - 2$ degrees of freedom"]
             ["`:spearman`" "without ties, below 10 pairs" "exact, all the orders of the ranks counted"]
             ["`:spearman`" "without ties, 10 to 1290 pairs" "Edgeworth series, a corrected normal distribution"]
             ["`:spearman`" "with ties, or more pairs" "Student's t, $n - 2$ degrees of freedom"]
             ["`:kendall`" "without ties, below 50 pairs" "exact, all the orders of the ranks counted"]
             ["`:kendall`" "with ties, or more pairs" "normal"]]
            {:widths [2 4 5]})

;; The confidence interval of `:pearson` comes from Fisher's transformation, nearly normal with the standard error
;; $1/\sqrt{n-3}$:
;;
;; $$\tanh\left(\text{artanh}(r) \pm \frac{z_{1-\alpha/2}}{\sqrt{n-3}}\right)$$
;;
;; The calls:
;;
;; * `(correlation-test xs ys)`, `(correlation-test xs ys params)` - return a map.

(book/parameters [{:name "`xs`, `ys`" :meaning "the paired observations" :values "numbers, sequences of the same length, at least 3 pairs"}
                  {:name "`:method`" :meaning "the coefficient" :values "`:pearson` (default), `:spearman`, `:kendall`"}
                  {:name "`:sides`" :meaning "the alternative hypothesis"
                   :values (str "`:two-sided` (default) - a correlation different from 0; `:greater` - positive; `:less` - negative; see "
                                (book/see "statistics/overview.clj" "P-value and sides"))}
                  {:name "`:alpha`" :meaning "1 minus the level of the interval, `:pearson` only" :values "between 0 and 1, default 0.05"}])

;; The returned map:
;;
;; * `:estimate` - the coefficient;
;; * `:p-value` - the p-value;
;; * `:stat` - the statistic: $t$ for `:pearson`, $S$ for `:spearman`, the number
;;   of concordant pairs (exact) or a z-score for `:kendall`;
;; * `:n`, `:method`, `:sides` - the number of pairs and the options used;
;; * `:t`, `:df`, `:confidence-interval`, `:alpha`, `:level` - only for `:pearson`: the statistic, its degrees of
;;   freedom, the interval and its level;
;; * `:exact?` - only for the rank methods: is the exact distribution used? It is without ties, below 10 pairs for
;;   `:spearman` and below 50 for `:kendall`.

;; #### Do slower cars go further?

;; The time of a quarter mile and the fuel consumption of the 32 cars. The null hypothesis: they are not correlated.

(def quarter-mile-time (map :qsec cars))

(charts/scatter (map vector quarter-mile-time mpg)
                {:fits (fit-line quarter-mile-time mpg)
                 :title "Slower cars go further on a gallon" :x "quarter mile time (s)" :y "mpg"})

(def time-mpg-test (s/correlation-test quarter-mile-time mpg))

time-mpg-test

;; Slower cars go further: r = 0.42 with the 95% interval from 0.08 to 0.67.

;; #### The same with ranks

;; Both rank methods answer the question of a monotonic relation for the same cars:

(def time-mpg-spearman (s/correlation-test quarter-mile-time mpg {:method :spearman}))

time-mpg-spearman

(def time-mpg-kendall (s/correlation-test quarter-mile-time mpg {:method :kendall}))

time-mpg-kendall

;; Some of the cars have equal values, so neither test is exact. `:stat` of `:spearman` is $S$, with ties computed from
;; ρ by the formula above, and the p-value comes from $t$:

(def spearman-t
  (let [{:keys [estimate n]} time-mpg-spearman]
    (* estimate (m/sqrt (/ (- n 2) (- 1.0 (* estimate estimate)))))))

spearman-t

;; The three statistics on their distributions for unrelated variables. The shaded areas are the p-values:

(charts/arrange [(charts/null-distribution (r/distribution :t {:degrees-of-freedom 30}) (:stat time-mpg-test)
                                           {:title ":pearson, Student's t" :x "t"})
                 (charts/null-distribution (r/distribution :t {:degrees-of-freedom 30}) spearman-t
                                           {:title ":spearman, Student's t" :x "t"})
                 (charts/null-distribution (r/distribution :normal) (:stat time-mpg-kendall)
                                           {:title ":kendall, normal" :x "z"})]
                {:columns 3 :height 360})

;; Unrelated variables would give a correlation this far from 0 in fewer than 2% of samples, whichever coefficient is
;; used.

;; #### Sides

;; With `:greater`, the question "is the correlation positive?" stated before seeing the data, the p-value is half of
;; the two-sided one:

(book/table ["method" "estimate" "p-value, `:two-sided`" "p-value, `:greater`"]
            (for [method [:pearson :spearman :kendall]
                  :let [p-value (fn [sides] (:p-value (s/correlation-test quarter-mile-time mpg {:method method :sides sides})))]]
              [(str "`" method "`") (format "%.3f" (:estimate (s/correlation-test quarter-mile-time mpg {:method method})))
               (format "%.4f" (p-value :two-sided)) (format "%.4f" (p-value :greater))]))

(book/examples
 (:p-value (s/correlation-test [1 2 3 4 5 6] [1 3 2 5 4 6]))
 (:p-value (s/correlation-test [1 2 3 4 5 6] [1 3 2 5 4 6] {:sides :greater}))
 (:confidence-interval (s/correlation-test [1 2 3 4 5 6] [1 3 2 5 4 6] {:alpha 0.1}))
 (select-keys (s/correlation-test [1 2 3 4 5 6] [1 3 2 5 4 6] {:method :kendall}) [:stat :exact? :p-value]))

;; ## Errors of a prediction

(book/defined-functions "Errors of a prediction" '[me mae mape rss mse rmse r2 psnr])

;; These functions compare observed values $y_i$ with predictions $\hat{y}_i$, or with one constant. They differ in the
;; unit and in the weight of large errors:
;;
;; * `me`, mean error - the bias: positive when the predictions are too low. Errors of opposite signs cancel:
;;
;; $$\text{ME} = \frac{1}{n}\sum_i (y_i - \hat{y}_i)$$
;;
;; * `mae`, mean absolute error - the average size of an error, in the unit of the data:
;;
;; $$\text{MAE} = \frac{1}{n}\sum_i |y_i - \hat{y}_i|$$
;;
;; * `mape`, mean absolute percentage error - relative to the observed value, returned as a fraction (0.05 is 5%):
;;
;; $$\text{MAPE} = \frac{1}{n}\sum_i \left|\frac{y_i - \hat{y}_i}{y_i}\right|$$
;;
;; * `rss`, `mse`, `rmse` - the sum, the mean, and the root of the mean of the squared errors. Large errors count
;;   more. `rmse` has the unit of the data:
;;
;; $$\text{RSS} = \sum_i (y_i - \hat{y}_i)^2, \quad \text{MSE} = \frac{\text{RSS}}{n}, \quad \text{RMSE} = \sqrt{\text{MSE}}$$
;;
;; * `r2`, coefficient of determination - the share of the variance explained by the prediction. 1 is a perfect
;;   prediction, 0 is as good as the mean of the data, negative is worse than the mean:
;;
;; $$R^2 = 1 - \frac{\text{RSS}}{\sum_i (y_i - \bar{y})^2}$$
;;
;; * `r2` with the number of predictors $p$ is the adjusted $R^2$. It grows only when a new predictor improves the
;;   model more than chance would:
;;
;; $$R^2_{adj} = 1 - (1 - R^2)\frac{n - 1}{n - p - 1}$$
;;
;; * `psnr`, peak signal-to-noise ratio in decibels - for images and sounds with the largest possible value $M$.
;;   Higher is better, equal data give infinity:
;;
;; $$\text{PSNR} = 20 \log_{10} M - 10 \log_{10} \text{MSE}$$
;;
;; The calls, all return a double. Each also accepts one pair `[vs1 vs2-or-val]`:
;;
;; * `(me vs1 vs2-or-val)`, `(me vs1 vs2-or-val weights)`, `(me [vs1 vs2-or-val])` - mean error.
;; * `(mae vs1 vs2-or-val)`, `(mae vs1 vs2-or-val weights)`, `(mae [vs1 vs2-or-val])` - mean absolute error.
;; * `(mape vs1 vs2-or-val)`, `(mape vs1 vs2-or-val weights)`, `(mape [vs1 vs2-or-val])` - mean absolute percentage
;;   error.
;; * `(rss vs1 vs2-or-val)`, `(rss [vs1 vs2-or-val])` - sum of squared errors.
;; * `(mse vs1 vs2-or-val)`, `(mse vs1 vs2-or-val weights)`, `(mse [vs1 vs2-or-val])` - mean squared error.
;; * `(rmse vs1 vs2-or-val)`, `(rmse vs1 vs2-or-val weights)`, `(rmse [vs1 vs2-or-val])` - its square root.
;; * `(r2 vs1 vs2-or-val)`, `(r2 [vs1 vs2-or-val])` - $R^2$.
;; * `(r2 vs1 vs2-or-val no-of-variables)` - adjusted $R^2$.
;; * `(psnr vs1 vs2-or-val)`, `(psnr vs1 vs2-or-val max-value)`, `(psnr [vs1 vs2-or-val])` - peak signal-to-noise ratio.

(book/parameters [{:name "`vs1`" :meaning "the observed values $y_i$" :values "numbers; without zeros for `mape`"}
                  {:name "`vs2-or-val`" :meaning "the predictions $\\hat{y}_i$" :values "numbers, as many as in `vs1`, or one number for all"}
                  {:name "`weights`" :meaning "the weight of each error in the mean" :values "non-negative numbers"}
                  {:name "`no-of-variables`" :meaning "the number of predictors $p$ in the model" :values "a number below $n - 1$"}
                  {:name "`max-value`" :meaning "the largest possible value $M$" :values "a number, e.g. 255 for 8-bit data; default the largest value of both sequences"}])

;; #### One large error

;; Two predictions of the same five values. The first is wrong by 2 everywhere, the second is exact except for one error
;; of 10:

(def observed [10 20 30 40 50])

(def shifted-prediction [12 22 32 42 52])

(def spiked-prediction [10 20 30 40 60])

(book/table ["measure" "wrong by 2 everywhere" "one error of 10"]
            (for [[label f] [["`me`" s/me] ["`mae`" s/mae] ["`mape`" s/mape] ["`rmse`" s/rmse] ["`r2`" s/r2]]]
              [label (format "%.3f" (f observed shifted-prediction)) (format "%.3f" (f observed spiked-prediction))]))

;; The mean absolute error is the same, `rmse` is more than twice as large for the single error. Choose `mae` when an
;; error of 10 is as bad as five errors of 2, and `rmse` when it is worse.

;; #### Quality of a quantised signal

;; A sine wave stored with fewer bits loses quality, about 6 dB for each bit:

(def wave (map (fn [i] (m/sin (* 0.1 i))) (range 200)))

(defn quantise [bits]
  (let [levels (dec (m/pow 2 bits))]
    (map (fn [v] (dec (* 2.0 (/ (m/rint (* levels 0.5 (inc v))) levels)))) wave)))

(charts/series [["PSNR" (for [bits (range 2 13)] [bits (s/psnr wave (quantise bits) 1.0)])]]
               {:title "Quality of a quantised sine wave" :x "bits" :y "PSNR (dB)"})

(book/possible-issue "`mape` and values near 0"
                     "An observed zero gives `NaN` or infinity, and an observed value near 0 dominates the mean:"
                     (book/examples
                      (s/mape [0 10 10] [1 11 11])
                      (s/mape [0.01 10 10] [1 11 11])
                      (s/mae [0.01 10 10] [1 11 11])))

(book/examples
 (s/me [1 2 3] [1 2 4])
 (s/me [1 2 3] 2)
 (s/mae [1 2 3] [1 2 4] [1 1 2])
 (s/mape [10 20] [11 18])
 (s/rss [1 2 3] [1 2 4])
 (s/mse [1 2 3] [2 4 6])
 (s/rmse [1 2 3] [2 4 6] [3 1 0])
 (s/r2 [1 2 3 4] [1.1 1.9 3.2 3.8])
 (s/r2 [1 2 3 4] [1.1 1.9 3.2 3.8] 1)
 (s/r2 [1 2 3 4] 2.5)
 (s/psnr [0 128 255] [0 130 255] 255)
 (s/psnr [1 2 3] [1 2 3]))

;; ## Norms of a difference

(book/defined-functions "Norms of a difference" '[count= L0 L1 L2sq L2 LInf])

;; A norm turns the differences of two sequences into one number, without dividing by their count. The distances between
;; points of `fastmath.distance`, with many more metrics, are on the page [Distance](utilities.distance.html). Here the
;; second argument may also be one number.
;;
;; * `L1` - the sum of the absolute differences:
;;
;; $$L_1 = \sum_i |x_i - y_i|$$
;;
;; * `L2sq`, `L2` - the sum of the squared differences and its root, the straight-line distance:
;;
;; $$L_2^2 = \sum_i (x_i - y_i)^2, \quad L_2 = \sqrt{L_2^2}$$
;;
;; * `LInf` - the largest absolute difference:
;;
;; $$L_\infty = \max_i |x_i - y_i|$$
;;
;; * `count=`, `L0` - the number of **equal** pairs. It is not the $L_0$ of other software, which counts the different
;;   ones.
;;
;; The calls:
;;
;; * `(L1 vs1 vs2-or-val)`, `(L1 [vs1 vs2-or-val])` - return a double.
;; * `(L2sq vs1 vs2-or-val)`, `(L2sq [vs1 vs2-or-val])` - return a double.
;; * `(L2 vs1 vs2-or-val)`, `(L2 [vs1 vs2-or-val])` - return a double.
;; * `(LInf vs1 vs2-or-val)`, `(LInf [vs1 vs2-or-val])` - return a double.
;; * `(count= vs1 vs2-or-val)`, `(count= [vs1 vs2-or-val])` - return a long; `L0` is the same function.

(book/parameters [{:name "`vs1`" :meaning "the values $x_i$" :values "numbers"}
                  {:name "`vs2-or-val`" :meaning "the values $y_i$" :values "numbers, as many as in `vs1`, or one number for all"}])

(book/examples
 (s/L1 [1 2 3] [1 4 0])
 (s/L2sq [1 2 3] [1 4 0])
 (s/L2 [0 0] [3 4])
 (s/L2 [3 4] 0)
 (s/LInf [1 2 3] [1 4 0])
 (s/count= [1 2 3] [1 4 0])
 (s/L0 [1 2 2] 2))

;; ## Dissimilarity of distributions

(book/defined-functions "Dissimilarity of distributions" '[dissimilarity])

;; `dissimilarity` tells how different two distributions are: 0 (0.5 for `:motyka`) for identical ones, more for
;; different ones. Use it to compare histograms, colour distributions of images, word frequencies, or a sample with
;; its model.
;;
;; The calls, all return a double:
;;
;; * `(dissimilarity method P-observed Q-expected)` - with the default options.
;; * `(dissimilarity method P-observed Q-expected params)` - with options.

(book/parameters [{:name "`method`" :meaning "the distance" :values "a keyword from the tables below; an unknown one throws"}
                  {:name "`P-observed`" :meaning "the first distribution $P$" :values "counts or probabilities $p_i$ of the same categories; raw data with `:bins` or a distribution in `Q-expected`"}
                  {:name "`Q-expected`" :meaning "the second distribution $Q$" :values "counts or probabilities $q_i$; raw data with `:bins`; a distribution of `fastmath.random`"}
                  {:name "`:probabilities?`" :meaning "divide both by their sums first" :values "`true` (default); `false` - compare the numbers as they are"}
                  {:name "`:bins`" :meaning "treat the arguments as raw data and count them in common bins"
                   :values (str "a number of bins, or a rule, see " (book/see "statistics/histograms.clj" "Number of bins"))}
                  {:name "`:remove-zeros?`" :meaning "leave out the categories with a zero in $P$ or $Q$" :values "`false` (default), `true`; ignored by `:hellinger` and `:matusita`"}
                  {:name "`:epsilon`" :meaning "replaces a zero in a denominator or a logarithm" :values "a small number, default 1.0e-6"}
                  {:name "`:log-base`" :meaning "the base of the logarithms" :values "a number, default $e$; 2 gives bits"}
                  {:name "`:power`" :meaning "the exponent $k$ of `:minkowski`" :values "a positive number, default 2"}])

;; The methods follow the survey of Cha (2007). The last column, "nothing in common", is the value for two distributions
;; of $d$ categories which never occur in both, the largest possible. Here half of the four categories belongs to $P$
;; and the other half to $Q$:

(s/dissimilarity :city-block [1 1 0 0] [0 0 1 1])

;; "Unlimited" values are finite in practice, because `:epsilon` replaces the zeros.
;;
;; Differences of probabilities:

(book/table ["method" "formula" "nothing in common"]
            [["`:euclidean`" "$\\sqrt{\\sum (p_i - q_i)^2}$" "at most $\\sqrt 2$"]
             ["`:euclidean-sq`, `:squared-euclidean`" "$\\sum (p_i - q_i)^2$" "at most 2"]
             ["`:city-block`, `:manhattan`" "$\\sum \\lvert p_i - q_i \\rvert$" "2"]
             ["`:chebyshev`" "$\\max \\lvert p_i - q_i \\rvert$" "at most 1"]
             ["`:avg`" "mean of `:city-block` and `:chebyshev`" "at most 1.5"]
             ["`:minkowski`" "$\\left(\\sum \\lvert p_i - q_i \\rvert^k\\right)^{1/k}$" "at most $2^{1/k}$ for $k \\ge 1$"]
             ["`:gower`" "$\\frac{1}{d}\\sum \\lvert p_i - q_i \\rvert$" "$2/d$"]
             ["`:lorentzian`" "$\\sum \\ln(1 + \\lvert p_i - q_i \\rvert)$" "below 2"]]
            {:widths [4 4 3]})

;; Common part of the distributions. The common part is $\sum \min(p_i, q_i)$:

(book/table ["method" "formula" "nothing in common"]
            [["`:non-intersection`" "$\\frac12 \\sum \\lvert p_i - q_i \\rvert$" "1"]
             ["`:sorensen`, `:czekanowski`" "$\\frac{\\sum \\lvert p_i - q_i \\rvert}{\\sum (p_i + q_i)}$" "1"]
             ["`:soergel`, `:tanimoto`" "$\\frac{\\sum \\lvert p_i - q_i \\rvert}{\\sum \\max(p_i, q_i)}$" "1"]
             ["`:motyka`" "$\\frac{\\sum \\max(p_i, q_i)}{\\sum (p_i + q_i)}$, 0.5 for identical ones" "1"]
             ["`:kulczynski`" "$\\frac{\\sum \\lvert p_i - q_i \\rvert}{\\sum \\min(p_i, q_i)}$" "unlimited"]
             ["`:canberra`" "$\\sum \\frac{\\lvert p_i - q_i \\rvert}{p_i + q_i}$" "$d$"]
             ["`:wave-hedges`" "$\\sum \\frac{\\lvert p_i - q_i \\rvert}{\\max(p_i, q_i)}$" "$d$"]
             ["`:jaccard`" "$\\frac{\\sum (p_i - q_i)^2}{\\sum p_i^2 + \\sum q_i^2 - \\sum p_i q_i}$" "1"]
             ["`:dice`" "$\\frac{\\sum (p_i - q_i)^2}{\\sum p_i^2 + \\sum q_i^2}$" "1"]]
            {:widths [4 4 3]})

;; Square roots of probabilities:

(book/table ["method" "formula" "nothing in common"]
            [["`:bhattacharyya`" "$-\\ln \\sum \\sqrt{p_i q_i}$" "unlimited"]
             ["`:squared-chord`" "$\\sum (\\sqrt{p_i} - \\sqrt{q_i})^2$" "2"]
             ["`:matusita`" "$\\sqrt{\\sum (\\sqrt{p_i} - \\sqrt{q_i})^2}$" "$\\sqrt 2$"]
             ["`:hellinger`" "$\\sqrt{2 \\sum (\\sqrt{p_i} - \\sqrt{q_i})^2}$" "2, divide by 2 for the definition between 0 and 1"]]
            {:widths [4 4 3]})

;; Squared differences weighted by the probabilities, the family of the χ² statistic:

(book/table ["method" "formula" "nothing in common"]
            [["`:pearson-chisq`, `:chisq`" "$\\sum \\frac{(p_i - q_i)^2}{q_i}$" "unlimited"]
             ["`:neyman-chisq`" "$\\sum \\frac{(p_i - q_i)^2}{p_i}$" "unlimited"]
             ["`:squared-chisq`" "$\\sum \\frac{(p_i - q_i)^2}{p_i + q_i}$" "2"]
             ["`:symmetric-chisq`" "$2 \\sum \\frac{(p_i - q_i)^2}{p_i + q_i}$" "4"]
             ["`:divergence`" "$2 \\sum \\frac{(p_i - q_i)^2}{(p_i + q_i)^2}$" "$2d$"]
             ["`:clark`" "$\\sqrt{\\sum \\left(\\frac{\\lvert p_i - q_i \\rvert}{p_i + q_i}\\right)^2}$" "$\\sqrt d$"]
             ["`:additive-symmetric-chisq`" "$\\sum \\frac{(p_i - q_i)^2 (p_i + q_i)}{p_i q_i}$" "unlimited"]
             ["`:kumar-johnson`" "$\\sum \\frac{(p_i^2 - q_i^2)^2}{2 (p_i q_i)^{3/2}}$" "unlimited"]]
            {:widths [4 4 3]})

;; Entropy, where $m_i = \frac{p_i + q_i}{2}$ is the mean distribution:

(book/table ["method" "formula" "nothing in common"]
            [["`:kullback-leibler`" "$\\sum p_i \\ln \\frac{p_i}{q_i}$" "unlimited"]
             ["`:jeffreys`" "$\\sum (p_i - q_i) \\ln \\frac{p_i}{q_i}$" "unlimited"]
             ["`:k-divergence`" "$\\sum p_i \\ln \\frac{p_i}{m_i}$" "$\\ln 2$"]
             ["`:topsoe`" "$\\sum \\left(p_i \\ln \\frac{p_i}{m_i} + q_i \\ln \\frac{q_i}{m_i}\\right)$" "$2 \\ln 2$"]
             ["`:jensen-shannon`" "half of `:topsoe`" "$\\ln 2$"]
             ["`:jensen-difference`" "$\\sum \\left(\\frac{p_i \\ln p_i + q_i \\ln q_i}{2} - m_i \\ln m_i\\right)$, equal to `:jensen-shannon`" "$\\ln 2$"]
             ["`:taneja`" "$\\sum m_i \\ln \\frac{m_i}{\\sqrt{p_i q_i}}$" "unlimited"]]
            {:widths [4 4 3]})

;; Most methods are symmetric. The exceptions are `:kullback-leibler`, `:k-divergence`, `:pearson-chisq` and
;; `:neyman-chisq`:

(def loaded-die [10 10 10 10 10 50])

(def fair-die [1 1 1 1 1 1])

[(s/dissimilarity :kullback-leibler loaded-die fair-die) (s/dissimilarity :kullback-leibler fair-die loaded-die)]

[(s/dissimilarity :jensen-shannon loaded-die fair-die) (s/dissimilarity :jensen-shannon fair-die loaded-die)]

;; #### Counts and probabilities

;; The counts 100 and 6 above are divided by their sums first. Without this step the sizes of the samples matter:

[(s/dissimilarity :city-block loaded-die fair-die) (s/dissimilarity :city-block loaded-die fair-die {:probabilities? false})]

;; #### Raw data

;; Petal lengths of two species of the iris from [Matrices](#matrices). With `:bins` the samples are counted in common
;; bins, the same as those of `histogram`:

(def petal-lengths (update-vals (group-by :species iris) (fn [rows] (map :petal_length rows))))

(def versicolor (petal-lengths "versicolor"))

(def virginica (petal-lengths "virginica"))

(def common-histograms (s/histogram [versicolor virginica] 12))

(charts/histogram (map vector ["versicolor" "virginica"] common-histograms) {:title "Petal length of two species" :x "petal length (cm)"})

(s/dissimilarity :city-block versicolor virginica {:bins 12})

;; 2 would mean no common bin. The number of bins matters: narrow bins separate even samples of the same distribution.
;; Two samples of 50 normal values:

(def normal-pair (partition 50 (r/->seq (r/distribution :normal {:rng (r/rng :mersenne 11)}) 100)))

(charts/series (for [method [:city-block :jensen-shannon]]
                 [(name method) (for [bins (range 2 41 2)] [bins (s/dissimilarity method (first normal-pair) (second normal-pair) {:bins bins})])])
               {:title "Distance of two samples of the same distribution" :x "bins" :y "distance"})

;; #### A sample and a distribution

;; When `Q-expected` is a distribution, the probabilities of the bins come from it, and the first and the last bin
;; reach to the infinities:

(def normal-model (r/distribution :normal {:mu (s/mean versicolor) :sd (s/stddev versicolor)}))

(map (fn [sample] (s/dissimilarity :jensen-shannon sample normal-model {:bins 8})) [versicolor virginica])

(book/possible-issue "Empty bins"
                     (str "A zero makes the unlimited methods depend on `:epsilon`. Use a limited method, `:jensen-shannon` or `:hellinger`, "
                          "or leave out the zeros. "
                          "Without them the probabilities no longer sum to 1, and the result can be negative:")
                     (book/examples
                      (s/dissimilarity :kullback-leibler [2 1 1] [2 2 0])
                      (s/dissimilarity :kullback-leibler [2 1 1] [2 2 0] {:epsilon 1.0e-12})
                      (s/dissimilarity :kullback-leibler [2 1 1] [2 2 0] {:remove-zeros? true})
                      (s/dissimilarity :jensen-shannon [2 1 1] [2 2 0])))

(book/examples
 (s/dissimilarity :euclidean [1 2 3 4] [1 1 1 1])
 (s/dissimilarity :hellinger [1 2 3 4] [1 1 1 1])
 (s/dissimilarity :jensen-shannon [1 2 3 4] [1 1 1 1])
 (s/dissimilarity :jensen-shannon [1 0] [0 1] {:log-base 2})
 (s/dissimilarity :minkowski [1 2 3 4] [1 1 1 1] {:power 1})
 (s/dissimilarity :minkowski [1 2 3 4] [1 1 1 1] {:power 3})
 (s/dissimilarity :chisq [10 20 30] [20 20 20] {:probabilities? false}))

;; ## Similarity of distributions

(book/defined-functions "Similarity of distributions" '[similarity])

;; `similarity` measures what two distributions have in common: larger for more similar ones. The arguments are those
;; of `dissimilarity`.
;;
;; The calls, all return a double:
;;
;; * `(similarity method P-observed Q-expected)` - with the default options.
;; * `(similarity method P-observed Q-expected params)` - with options.

(book/parameters [{:name "`method`" :meaning "the measure" :values "a keyword from the table below; an unknown one throws"}
                  {:name "`P-observed`, `Q-expected`" :meaning "the distributions $P$ and $Q$" :values "counts, probabilities, raw data or a distribution, as in `dissimilarity`"}
                  {:name "`:probabilities?`" :meaning "divide both by their sums first" :values "`true` (default), `false`"}
                  {:name "`:bins`" :meaning "count raw data in common bins" :values "a number of bins or a rule"}
                  {:name "`:epsilon`" :meaning "replaces a zero denominator" :values "a small number, default 1.0e-6"}])

(book/table ["method" "formula" "nothing in common" "identical"]
            [["`:intersection`" "$\\sum \\min(p_i, q_i)$" "0" "1"]
             ["`:czekanowski`" "$\\frac{2 \\sum \\min(p_i, q_i)}{\\sum (p_i + q_i)}$" "0" "1"]
             ["`:motyka`" "$\\frac{\\sum \\min(p_i, q_i)}{\\sum (p_i + q_i)}$" "0" "0.5"]
             ["`:ruzicka`" "$\\frac{\\sum \\min(p_i, q_i)}{\\sum \\max(p_i, q_i)}$" "0" "1"]
             ["`:kulczynski`" "$\\frac{\\sum \\min(p_i, q_i)}{\\sum \\lvert p_i - q_i \\rvert}$" "0" "unlimited"]
             ["`:inner-product`" "$\\sum p_i q_i$" "0" "$\\sum p_i^2$"]
             ["`:harmonic-mean`" "$2 \\sum \\frac{p_i q_i}{p_i + q_i}$" "0" "1"]
             ["`:cosine`" "$\\frac{\\sum p_i q_i}{\\sqrt{\\sum p_i^2 \\sum q_i^2}}$" "0" "1"]
             ["`:jaccard`" "$\\frac{\\sum p_i q_i}{\\sum p_i^2 + \\sum q_i^2 - \\sum p_i q_i}$" "0" "1"]
             ["`:dice`" "$\\frac{2 \\sum p_i q_i}{\\sum p_i^2 + \\sum q_i^2}$" "0" "1"]
             ["`:fidelity`" "$\\sum \\sqrt{p_i q_i}$" "0" "1"]
             ["`:squared-chord`" "$2 \\sum \\sqrt{p_i q_i} - 1$" "-1" "1"]]
            {:widths [3 4 2 2]})

;; For probabilities the similarity between 0 and 1 is 1 minus the dissimilarity of the same family, e.g.
;; `:intersection` and `:non-intersection`, `:ruzicka` and `:soergel`, or `:dice` of both functions:

[(s/similarity :intersection loaded-die fair-die) (- 1.0 (s/dissimilarity :non-intersection loaded-die fair-die))]

[(s/similarity :dice loaded-die fair-die) (- 1.0 (s/dissimilarity :dice loaded-die fair-die))]

(book/warning "The same number of categories"
              (str "Both sequences must describe the same categories in the same order, different lengths throw. "
                   "Use `:bins` for raw samples of different sizes."))

(book/examples
 (s/similarity :intersection [1 2 3 4] [1 1 1 1])
 (s/similarity :cosine [1 2 3 4] [1 1 1 1])
 (s/similarity :cosine [1 2 3 4] [2 4 6 8] {:probabilities? false})
 (s/similarity :fidelity [1 2 3 4] [1 1 1 1])
 (s/similarity :kulczynski [1 2] [1 2])
 (s/similarity :kulczynski [1 2] [1 2] {:epsilon 0.01})
 (s/similarity :intersection [1 2 2 3 3 3] [2 3 3 4 4] {:bins 4}))

;; ## Comparison

;; #### Correlation coefficients

;; Four samples of 60 points: a line with noise, a curve which always grows, a line with three outliers, and a parabola:

(def shape-xs (map (fn [i] (/ i 10.0)) (range 60)))

(def noise (r/->seq (r/distribution :normal {:sd 0.4 :rng (r/rng :mersenne 5)}) 60))

(def line-ys (map (fn [x e] (+ x e)) shape-xs noise))

(def shapes
  [["line" line-ys]
   ["growing curve" (map (fn [x e] (m/exp (+ x (* 0.5 e)))) shape-xs noise)]
   ["line with 3 outliers" (map-indexed (fn [i y] (if (< i 3) (+ y 25.0) y)) line-ys)]
   ["parabola" (map (fn [x e] (+ (m/sq (- x 3.0)) e)) shape-xs noise)]])

(charts/arrange (for [[label ys] shapes] (charts/scatter (map vector shape-xs ys) {:title label :x "x" :y "y"}))
                {:columns 2 :height 700})

(book/table ["data" "Pearson's r" "Spearman's ρ" "Kendall's τ"]
            (for [[label ys] shapes]
              [label (format "%.2f" (s/correlation shape-xs ys)) (format "%.2f" (s/spearman-correlation shape-xs ys)) (format "%.2f" (s/kendall-correlation shape-xs ys))]))

;; * Pearson's r describes the line well, underestimates the curve and is destroyed by the outliers.
;; * The rank coefficients ignore the shape of the growing curve, and with the outliers they still show a clear
;;   relation.
;; * None of them sees the parabola.

;; #### Distances of two shifted distributions

;; Two normal distributions with the standard deviation 1, the second one shifted by δ, both cut into bins of the width
;; 0.25. Each distance is divided by its largest possible value, except `:kullback-leibler`, which has none:

(def bin-centres (range -6.0 12.01 0.25))

(defn shifted-normal [shift]
  (map (fn [x] (r/pdf r/default-normal (- x shift))) bin-centres))

(defn distance-of-shift [method largest]
  (fn [shift] (/ (s/dissimilarity method (shifted-normal 0.0) (shifted-normal shift)) largest)))

(charts/functions [[":city-block / 2" (distance-of-shift :city-block 2.0)]
                   [":hellinger / 2" (distance-of-shift :hellinger 2.0)]
                   [":jensen-shannon / ln 2" (distance-of-shift :jensen-shannon m/LN2)]
                   [":kullback-leibler" (distance-of-shift :kullback-leibler 1.0)]]
                  {:domain [0.0 6.0] :y-domain [0.0 2.0] :title "Distance of two normal distributions" :x "shift δ (standard deviations)" :y "distance"})

;; The limited distances stop growing when the distributions separate. `:city-block` and `:hellinger` grow in
;; proportion to small shifts, `:jensen-shannon` and `:kullback-leibler` with their square, so they almost ignore small
;; differences. `:kullback-leibler` keeps growing, here it is $\delta^2 / 2$.

;; ## Use cases

;; #### Which model of fuel consumption is better?

;; Predict the fuel consumption from the weight of a car with two models, a line in the weight, and a line in its
;; reciprocal:
;;
;; 1. Predict each car by a model fitted to the other 31, so that a car does not help to predict itself.
;; 2. Compute the errors, with the mean as the simplest model.
;; 3. Choose the model and draw it.

;; Step 1:

(defn leave-one-out [fit xs ys]
  (let [xs (vec xs) ys (vec ys)
        without (fn [v i] (concat (subvec v 0 i) (subvec v (inc i))))]
    (map-indexed (fn [i x] ((fit (without xs i) (without ys i)) x)) xs)))

(defn fit-mean [_ ys] (constantly (s/mean ys)))

(defn fit-reciprocal [xs ys]
  (let [line (fit-line (map / xs) ys)]
    (fn [x] (line (/ x)))))

(def consumption-models [["mean" fit-mean] ["line in the weight" fit-line] ["line in 1 / weight" fit-reciprocal]])

(def predictions (map (fn [[label fit]] [label (leave-one-out fit weight mpg)]) consumption-models))

;; Step 2:

(book/table ["model" "RMSE" "MAE" "MAPE" "$R^2$"]
            (for [[label predicted] predictions]
              [label (format "%.2f" (s/rmse mpg predicted)) (format "%.2f" (s/mae mpg predicted))
               (format "%.1f%%" (* 100.0 (s/mape mpg predicted))) (format "%.3f" (s/r2 mpg predicted))]))

(def rmse-of-models (map (fn [[label predicted]] [label (s/rmse mpg predicted)]) predictions))

(charts/value-bars rmse-of-models {:title "Error of the predictions of fuel consumption" :x "RMSE (mpg)"})

;; $R^2$ of the mean is below 0, because each prediction uses the mean of the other cars.

;; Step 3. All the measures choose the reciprocal, a curve which follows both the light and the heavy cars:

(charts/scatter (map vector weight mpg) {:fits (fit-reciprocal weight mpg) :title "Fuel consumption as a line in 1 / weight" :x "weight (1000 lb)" :y "mpg"})

;; #### Which groups of wines differ most?

;; Experts gave 4898 white wines a quality from 3 to 9. Compare the distributions of alcohol of the qualities 4 to 8:
;;
;; 1. Take the alcohol of the wines of each quality.
;; 2. Compute the distances of all the pairs with `coefficient-matrix` and `dissimilarity`.
;; 3. Look at the extreme pairs.

(def wines (data/dataset :winequality))

(data/data-table wines)

(data/source-note :winequality)

;; Step 1:

(def alcohol-by-quality
  (into (sorted-map) (for [[quality rows] (group-by (comp long :quality) wines) :when (<= 4 quality 8)]
                       [quality (map :alcohol rows)])))

(update-vals alcohol-by-quality count)

;; Step 2. The groups have different sizes, so `:bins` and the default normalisation are needed:

(def alcohol-distances
  (s/coefficient-matrix (vals alcohol-by-quality) (fn [a b] (s/dissimilarity :jensen-shannon a b {:bins 12 :log-base 2})) true))

(charts/heat-table (matrix->cells (keys alcohol-by-quality) alcohol-distances)
                   {:format (fn [v] (format "%.3f" v)) :title "Distance of alcohol distributions" :color "distance" :x "quality" :y "quality"})

;; Step 3. With the base 2 the distance is between 0 and 1. Qualities 4 and 5 are almost the same, 5 and 8 differ most:

(charts/groups (for [[quality alcohol] alcohol-by-quality] [(str quality) alcohol])
               {:dots? false :title "Alcohol of white wines by quality" :x "quality" :y "alcohol (% vol.)"})

;; ## Reference

;; Deprecated functions, each entry names its replacement:

(book/defined-functions "Deprecated" '[kullback-leibler-divergence jensen-shannon-divergence])

(reference/reference)
