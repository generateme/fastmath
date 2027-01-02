^:kindly/hide-code
(ns statistics.histograms
  (:require [fastmath.stats :as s]
            [fastmath.core :as m]
            [fastmath.stats.bins :as bins]
            [fastmath.calculus :as calc]
            [fastmath.grid :as grid]
            [fastmath.kernel :as k]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats 'fastmath.stats.bins)

;; # Histograms {.unnumbered}

;; A histogram divides the range of a sample into bins and counts the values in each. It shows the shape of a
;; distribution: peaks, gaps, tails and rounding. This page covers:
;;
;; * **Histogram**: `histogram`, counts and probabilities per bin, for one sample or for groups with common bins.
;; * **Number of bins**: `estimate-bins`, nine rules, from a formula of the sample size to cross-validation.
;; * **Bin rules**: the same rules as separate functions of `fastmath.stats.bins`.
;; * **Two dimensions**: `histogram2d` and `estimate-grid-size`, counts of points per cell of a grid.
;; * **Cell areas**: the rules of the cell size, `fastmath.stats.bins`.
;; * **Comparison**: the error of each rule for four known densities.
;; * **Use cases**: the two kinds of eruptions of a geyser, and the density of a histogram.
;;
;; A smooth alternative is the [kernel density](kernels.density.html).

(require '[fastmath.stats :as s]
         '[fastmath.core :as m]
         '[fastmath.stats.bins :as bins]
         '[fastmath.random :as r])

;; ## Histogram

(book/defined-functions "Histogram" '[histogram])

;; `histogram` counts the values per bin. By default it takes the whole range of the sample and chooses the number of
;; equal bins itself.
;;
;; A bin contains its lower edge and not the upper one. Only the last bin contains both. With the edges $e_0 < e_1 <
;; \dots < e_m$ the count of the bin $j$ is
;;
;; $$n_j = \#\{i : e_{j-1} \le x_i < e_j\}$$
;;
;; and its probability is $n_j / n$. To compare bins of different width, or a histogram with a density, divide the
;; probability by the width:
;;
;; $$\hat{f}_j = \frac{n_j}{n\,(e_j - e_{j-1})}$$
;;
;; The calls:
;;
;; * `(histogram vs)` - bins chosen by the rule of Freedman and Diaconis; returns a map.
;; * `(histogram vs bins-or-estimate-method)` - a given number, rule, or edges; returns a map.
;; * `(histogram vs bins-or-estimate-method [mn mx])`, `(histogram vs bins-or-estimate-method mn mx)` - bins over a
;;   given range; return a map.
;;
;; For a sequence of samples every form returns a sequence of maps with the same edges.
;;
;; The returned map:
;;
;; * `:size`, `:step` - the number of the bins and their mean width;
;; * `:samples` - the number of the counted values;
;; * `:min`, `:max` - the ends of the range;
;; * `:intervals` - the edges;
;; * `:bins` - pairs of the lower edge and the count;
;; * `:bins-maps` - a map per bin: `:min`, `:max`, `:mid`, `:step` (the edges, the middle and the width), `:count`,
;;   `:probability`, and `:avg`, the mean of the values in the bin (`NaN` when it is empty);
;; * `:frequencies` - a map from `:avg` to the count.

(book/parameters [{:name "`vs`" :meaning "the sample, or a sequence of samples" :values "numbers, at least one"}
                  {:name "`bins-or-estimate-method`" :meaning "the bins"
                   :values "a positive integer - the number of equal bins; a keyword of [Number of bins](#number-of-bins) (default `:freedman-diaconis`); a sequence of numbers - the edges"}
                  {:name "`mn`, `mx`" :meaning "the range" :values "numbers, default the smallest and the largest value; values outside are not counted; ignored when the edges are given"}])

;; The waiting time between the eruptions of the geyser Old Faithful, in minutes:

(def geyser (data/dataset :faithful))

(data/data-table geyser)

(data/source-note :faithful)

(def waiting (map :waiting geyser))

(def waiting-histogram (s/histogram waiting))

(charts/histogram waiting-histogram {:rug waiting :title "Waiting time between eruptions" :x "minutes"})

(select-keys waiting-histogram [:size :step :samples :min :max])

(first (:bins-maps waiting-histogram))

;; #### Edges

;; Give the edges yourself when the bins have a meaning, such as age groups or legal limits, or when they should be
;; narrow where the values are dense and wide where they are rare.
;;
;; A value on an edge belongs to the bin which starts there. Only the last bin contains both of its edges. With the
;; edges 1, 2 and 3 both values 2 are counted in the second bin, together with the 3:

(:bins (s/histogram [1 2 2 3] [1 2 3]))

;; The zinc concentration in soil samples, with narrow bins for the frequent small values. A wide bin collects more
;; values only because it is wide, so the counts mislead and the density, the share of the values per unit, does not:

(def meuse (data/dataset :meuse))

(data/data-table meuse)

(data/source-note :meuse)

(def zinc (map :zinc meuse))

(def zinc-histogram (s/histogram zinc [100 200 300 400 600 800 1200 2000]))

(charts/arrange [(charts/histogram zinc-histogram {:title "Counts, misleading" :x "zinc (ppm)"})
                 (charts/histogram zinc-histogram {:density? true :title "Density" :x "zinc (ppm)"})]
                {:columns 2})

;; #### A range

;; Only the values from 40 to 70 minutes, in 6 bins. `:samples` counts the values inside:

(select-keys (s/histogram waiting 6 40 70) [:samples :bins])

;; #### Groups

;; Samples given together get the same bins, so their histograms can be compared:

(def iris (data/dataset :iris))

(data/data-table iris)

(data/source-note :iris)

(def petal-lengths (update-vals (group-by :species iris) (fn [rows] (map :petal_length rows))))

(def petal-histograms (map vector (keys petal-lengths) (s/histogram (vals petal-lengths) 8)))

(charts/histogram petal-histograms {:title "Petal length of three species of iris" :x "length (cm)"})

(book/examples
 (:bins (s/histogram [1 2 2 3 4] 3))
 (:bins (s/histogram [1 2 2 3 4] :sturges))
 (:bins (s/histogram [1 2 3 9] 3 [0 6]))
 (:intervals (s/histogram [1 2 2 3 4] 3))
 (:frequencies (s/histogram [1 2 2 3 4] 3))
 (map :bins (s/histogram [[1 2 3] [2 5 9]] 4))
 (:bins (s/histogram [2 2 2])))

;; ## Number of bins

(book/defined-functions "Number of bins" '[estimate-bins])

;; Too few bins hide the shape, too many show noise. `estimate-bins` returns the number of bins a rule suggests. The
;; same keywords are accepted by `histogram`.
;;
;; Rules which use only the sample size $n$:
;;
;; * `:sqrt`, the square root, simple and common in spreadsheets:
;;
;; $$\lceil \sqrt{n} \rceil$$
;;
;; * `:sturges`, for small and nearly normal samples, too few bins for large ones:
;;
;; $$\lceil \log_2 n \rceil + 1$$
;;
;; * `:rice`, more bins than Sturges for large samples:
;;
;; $$\lceil 2 \sqrt[3]{n} \rceil$$
;;
;; * `:terrell-scott`, the smallest number of bins which can be right for a smooth density:
;;
;; $$\lceil \sqrt[3]{2n} \rceil$$
;;
;; Rules which use the values. The last two give the width $h$ of a bin, and the number is the range divided by $h$:
;;
;; * `:doane`, Sturges with more bins for a skewed sample, $g_1$ is the skewness and $\sigma_{g_1}$ its standard error:
;;
;; $$\left\lceil 1 + \log_2 n + \log_2\left(1 + \frac{|g_1|}{\sigma_{g_1}}\right) \right\rceil, \quad \sigma_{g_1} = \sqrt{\frac{6(n-2)}{(n+1)(n+3)}}$$
;;
;; * `:scott`, the best width for normal data:
;;
;; $$h = \frac{3.5\, s}{\sqrt[3]{n}}$$
;;
;; * `:freedman-diaconis` (default), the same idea with the interquartile range, so outliers do not matter:
;;
;; $$h = \frac{2\, \text{IQR}}{\sqrt[3]{n}}$$
;;
;; Rules which try many numbers of bins and take the one with the lowest estimated error. They follow the shape, also
;; with several peaks:
;;
;; * `:cross-validation`, the leave-one-out estimate of the squared error, $p_j$ is the probability of the bin $j$:
;;
;; $$\min_h \frac{2 - (n+1) \sum_j p_j^2}{h}$$
;;
;; * `:shimazaki-shinomoto`, from the mean $\bar{k}$ and the variance $v$ of the counts per bin:
;;
;; $$\min_h \frac{2 \bar{k} - v}{h^2}$$
;;
;; The calls:
;;
;; * `(estimate-bins vs)` - the rule of Freedman and Diaconis; returns a long.
;; * `(estimate-bins vs bins-or-estimate-method)` - the given rule; returns a long.
;; * `(estimate-bins vs bins-or-estimate-method opts)` - with options of the last two rules; returns a long.

(book/parameters [{:name "`vs`" :meaning "the sample" :values "numbers"}
                  {:name "`bins-or-estimate-method`" :meaning "the rule" :values "a keyword above, never more bins than values; an integer is returned as it is; `nil` means the default; another keyword throws"}
                  {:name "`:candidates`" :meaning "`:cross-validation`, `:shimazaki-shinomoto`: how many numbers of bins to try" :values "a positive integer, default 200"}
                  {:name "`:shifts`" :meaning "the same rules: average the error over so many positions of the first edge, for a steadier result" :values "a positive integer, default 1 (no averaging)"}])

;; The rules for the velocities of 82 galaxies, a small sample with several groups:

(def galaxies (data/dataset :galaxies))

(data/data-table galaxies)

(data/source-note :galaxies)

(def velocities (map (fn [row] (/ (:velocity row) 1000.0)) galaxies))

(def rules [:terrell-scott :scott :sturges :doane :rice :sqrt :freedman-diaconis :shimazaki-shinomoto :cross-validation])

(book/table ["rule" "82 galaxies" "272 waiting times"]
            (for [rule rules] [(str "`" rule "`") (s/estimate-bins velocities rule) (s/estimate-bins waiting rule)]))

(charts/arrange (for [rule [:terrell-scott :freedman-diaconis :cross-validation]]
                  (charts/histogram (s/histogram velocities rule) {:rug velocities :title (str rule) :x "velocity (1000 km/s)"}))
                {:columns 3})

;; Six bins hide the gaps between the groups of galaxies near 10, 20 and 33 thousand km/s, more bins show them.

;; #### Rounded values

;; For rounded values the error of the last two rules keeps falling once the bins are narrower than the rounding, so
;; their number of bins is limited to the range divided by twice the smallest distance of two values.

;; Five thousand normal values, rounded to one decimal:

(def rounded (let [rng (r/rng :mersenne 111)] (vec (repeatedly 5000 (fn [] (m/approx (r/grandom rng) 1))))))

(book/possible-issue "false gaps in rounded data"
                     "A bin which is not a multiple of the rounding step holds a different number of possible values than its neighbour. The rule of Freedman and Diaconis gives 50 bins, 0.15 wide, for values rounded to 0.1, and the histogram shows gaps which are not in the data. Edges in the middle between the possible values, a multiple of the step apart, remove them:"
                     (charts/arrange [(charts/histogram (s/histogram rounded) {:title ":freedman-diaconis" :x "value"})
                                      (charts/histogram (s/histogram rounded (map (fn [i] (- (* 0.2 i) 4.15)) (range 40))) {:title "edges between the values, 0.2 apart" :x "value"})]
                                     {:columns 2}))

(book/examples
 (s/estimate-bins (range 100))
 (s/estimate-bins (range 100) :sturges)
 (s/estimate-bins (range 100) 7)
 (s/estimate-bins (map (fn [x] (* x x)) (range 100)) :doane)
 (s/estimate-bins (map (fn [x] (* x x)) (range 100)) :cross-validation {:candidates 50 :shifts 5})
 (s/estimate-bins [3 3 3]))

;; ## Bin rules

(book/defined-functions "Bin rules"
  [["Sample size" '[bins/sqrt bins/sturges bins/rice bins/terrell-scott]]
   ["Values" '[bins/doane bins/scott bins/freedman-diaconis]]
   ["Search" '[bins/cross-validation-bins bins/shimazaki-shinomoto-bins]]])

;; `fastmath.stats.bins` holds the rules of [Number of bins](#number-of-bins) as functions. Use them when only the
;; sample size is known, or to avoid the cost of conversion for data in an array. The formulas are the same. Unlike
;; `estimate-bins`, they do not limit the result to the number of values.
;;
;; The calls:
;;
;; * `(bins/sqrt n)`, `(bins/sturges n)`, `(bins/rice n)`, `(bins/terrell-scott n)` - from the sample size; return a
;;   long.
;; * `(bins/doane avs n)`, `(bins/scott avs n)`, `(bins/freedman-diaconis avs n)` - from the values; return a long.
;; * `(bins/cross-validation-bins avs)`, `(bins/cross-validation-bins avs opts)` - the search; return a long.
;; * `(bins/shimazaki-shinomoto-bins avs)`, `(bins/shimazaki-shinomoto-bins avs opts)` - the search; return a long.

(book/parameters [{:name "`n`" :meaning "the sample size" :values "an integer; below 1 gives 1"}
                  {:name "`avs`" :meaning "the values" :values "a `double` array of `n` elements; other sequences throw"}
                  {:name "`opts`" :meaning "a map" :values "`:candidates` and `:shifts`, see [Number of bins](#number-of-bins)"}])

;; The rules based on the sample size grow at different rates:

(charts/functions [["sqrt" (fn [n] (bins/sqrt n))] ["rice" (fn [n] (bins/rice n))]
                   ["terrell-scott" (fn [n] (bins/terrell-scott n))] ["sturges" (fn [n] (bins/sturges n))]]
                  {:domain [1 2000] :title "Number of bins by the sample size" :x "sample size" :y "bins"})

(def waiting-array (double-array waiting))

[(bins/scott waiting-array 272) (s/estimate-bins waiting :scott)]

(book/examples
 (bins/sqrt 1000)
 (bins/sturges 1000)
 (bins/rice 1000)
 (bins/terrell-scott 1000)
 (bins/doane (double-array [1 2 3 4 50]) 5)
 (bins/scott (double-array [1 2 3 4 50]) 5)
 (bins/freedman-diaconis (double-array [1 2 3 4 50]) 5)
 (bins/cross-validation-bins (double-array [1 2 3 4 50]))
 (bins/shimazaki-shinomoto-bins (double-array [1 2 3 4 50]) {:shifts 3}))

;; ## Two dimensions

(book/defined-functions "Two dimensions" '[histogram2d estimate-grid-size])

;; `histogram2d` counts points per cell of a [grid](utilities.grid.html) covering the plane. It shows the density of
;; many points, where a scatter plot turns into one dark area. `estimate-grid-size` suggests the size of the cells.
;;
;; The calls:
;;
;; * `(histogram2d vs)` - square cells of an estimated size; returns a map.
;; * `(histogram2d vs size-or-estimate-method)` - a given size or rule; returns a map.
;; * `(histogram2d vs size-or-estimate-method opts)` - another shape of cells, offset, options of the rule; returns a
;;   map.
;; * `(estimate-grid-size vs)`, `(estimate-grid-size vs estimate-method)`, `(estimate-grid-size vs estimate-method
;;   opts)` - the size of a cell; return a double.
;;
;; The returned map has only the occupied cells:
;;
;; * `:size`, `:step` - the number of the occupied cells and the size of a cell;
;; * `:samples` - the number of the points;
;; * `:min`, `:max` - the corners of the rectangle around the points;
;; * `:grid` - the grid object, for `fastmath.grid/corners` and other functions of cells;
;; * `:bins` - pairs of the cell coordinates and the count;
;; * `:frequencies` - the same pairs as a map;
;; * `:bins-maps` - a map per cell: `:cell` (the coordinates), `:mid` (the centre), `:avg` (the mean of its points),
;;   `:count`, `:probability`.

(book/parameters [{:name "`vs`" :meaning "the points" :values "pairs `[x y]`; an empty sequence gives an empty histogram"}
                  {:name "`size-or-estimate-method`" :meaning "the size of a cell" :values "a positive number, or a rule as `estimate-method`; default `:scott-correlated`"}
                  {:name "`estimate-method`" :meaning "the rule of the cell area, converted to the size of the chosen shape"
                   :values "`:scott-correlated` (default) - normal data with correlated axes; `:scott` - normal data without correlation; `:freedman-diaconis` - as `:scott` with interquartile ranges; `:cross-validation`, `:shimazaki-shinomoto` - the search for the lowest estimated error"}
                  {:name "`:grid`" :meaning "the shape of the cells"
                   :values (str "`:square` (default), `:shifted-square`, `:triangle`, `:rhombus`, `:flat-hex`, `:pointy-hex`, see " (book/see "utilities/grid.clj" nil "Grids"))}
                  {:name "`:sv`" :meaning "the offset of the grid" :values "`[sx sy]`, default `[0.0 0.0]`"}
                  {:name "`:candidates`, `:shifts`" :meaning "options of the search" :values "positive integers, default 200 and 1"}])

;; Cells have the same size along both axes, so scale the variables first when their units differ. The duration of an
;; eruption and the following waiting time, both standardised:

(def eruptions (map vector (s/standardize (map :eruptions geyser)) (s/standardize waiting)))

(def eruption-histogram (s/histogram2d eruptions :cross-validation))

(select-keys eruption-histogram [:size :step :samples :min :max])

(first (:bins-maps eruption-histogram))

;; The counts depend on the size of the cells, so the charts show the density, the share of the points per unit of area.
;; The function `density-at` finds the cell of a point on the chart and reads its count:

(defn density-at [{:keys [frequencies samples] g :grid} [x y]]
  (/ (get frequencies (grid/coords->cell g x y) 0) (* samples (grid/area g))))

;; The six shapes, each with the size given by the rule `:scott-correlated`, which makes their areas equal:

(charts/field-panels (for [shape [:square :shifted-square :triangle :rhombus :flat-hex :pointy-hex]
                           :let [histogram (s/histogram2d eruptions :scott-correlated {:grid shape})]]
                       [(str shape) (fn [point] (density-at histogram point))])
                     {:domain {:x [-2.5 2.5] :y [-2.5 2.5]} :n 200 :columns 3 :value "density"
                      :points eruptions :point-size 2 :point-alpha 70 :height 720
                      :x "eruption duration (standardised)" :y "waiting time (standardised)" :title "Six shapes of cells of the same area"})

;; The shape changes little: all show a small group of short eruptions and a larger one of long eruptions. Hexagons have
;; the centres of all their neighbours at the same distance, so they don't favour the directions of the axes.
;;
;; The size changes much more. The same points in squares of three sizes:

(charts/field-panels (for [size [0.25 0.5 1.0]
                           :let [histogram (s/histogram2d eruptions size)]]
                       [(str "size " size) (fn [point] (density-at histogram point))])
                     {:domain {:x [-2.5 2.5] :y [-2.5 2.5]} :n 200 :columns 3 :value "density"
                      :points eruptions :point-size 2 :point-alpha 70 :height 420
                      :x "eruption duration (standardised)" :y "waiting time (standardised)" :title "Square cells of three sizes"})

;; The smallest cells show the shape of both groups, with empty cells where points are rare. The largest turn each group
;; into a few blocks.

;; The rules for the same points. The normal rules see one wide cloud, the search sees two narrow ones and suggests
;; smaller cells:

(book/table ["rule" "size of a square"]
            (for [rule [:scott-correlated :scott :freedman-diaconis :cross-validation :shimazaki-shinomoto]]
              [(str "`" rule "`") (format "%.3f" (s/estimate-grid-size eruptions rule))]))

(book/examples
 (:bins (s/histogram2d [[0 0] [0.2 0.3] [1.5 1.5]] 1.0))
 (:bins (s/histogram2d [[0 0] [0.2 0.3] [1.5 1.5]] 1.0 {:sv [0.25 0.25]}))
 (map :mid (:bins-maps (s/histogram2d [[0 0] [0.2 0.3] [1.5 1.5]] 1.0)))
 (:samples (s/histogram2d []))
 (s/estimate-grid-size [[0 0] [1 2] [2 1] [3 3]])
 (s/estimate-grid-size [[0 0] [1 2] [2 1] [3 3]] :scott {:grid :flat-hex})
 (s/estimate-grid-size [[1 1]]))

;; A single point has no spread, the size is then 1.0.

;; ## Cell areas

(book/defined-functions "Cell areas"
  [["Formulas" '[bins/scott-correlated bins/scott-2d bins/freedman-diaconis-2d]]
   ["Search" '[bins/cross-validation-2d bins/shimazaki-shinomoto-2d]]])

;; The rules behind `estimate-grid-size` return the area of a cell instead of its size. Use them for cells you draw
;; yourself, e.g. rectangles. Each function has a keyword for `histogram2d` and `estimate-grid-size`:

(book/table ["function" "keyword"]
            [["`bins/scott-correlated`" "`:scott-correlated`"]
             ["`bins/scott-2d`" "`:scott`"]
             ["`bins/freedman-diaconis-2d`" "`:freedman-diaconis`"]
             ["`bins/cross-validation-2d`" "`:cross-validation`"]
             ["`bins/shimazaki-shinomoto-2d`" "`:shimazaki-shinomoto`"]])

;; For $n$ points with the standard deviations $s_x$, $s_y$ and the correlation $\rho$:
;;
;; * `scott-2d`, the best rectangle for uncorrelated normal data:
;;
;; $$A = \frac{\sqrt{48 \pi}\, s_x s_y}{\sqrt{n}}$$
;;
;; * `freedman-diaconis-2d`, the same with $s$ replaced by $\text{IQR} / 1.349$;
;;
;; * `scott-correlated`, the best cell of equal sides for correlated normal data:
;;
;; $$A = \sqrt{\frac{96 \pi\, s_x s_y (1 - \rho^2)^{3/2}}{n \left(1/s_x^2 + 1/s_y^2\right)}}$$
;;
;; * `cross-validation-2d` and `shimazaki-shinomoto-2d` minimise the errors shown in [Number of bins](#number-of-bins)
;;   with the area $A$ in place of the width $h$.
;;
;; The calls:
;;
;; * `(bins/scott-correlated xs ys)`, `(bins/scott-2d xs ys)`, `(bins/freedman-diaconis-2d xs ys)` - the area; return a
;;   double.
;; * `(bins/cross-validation-2d xs ys type)`, `(bins/cross-validation-2d xs ys type opts)` - the area by the search;
;;   return a double.
;; * `(bins/shimazaki-shinomoto-2d xs ys type)`, `(bins/shimazaki-shinomoto-2d xs ys type opts)` - the area by the
;;   search; return a double.

(book/parameters [{:name "`xs`, `ys`" :meaning "the coordinates of the points" :values "two `double` arrays of the same length; fewer than two points give 0.0 or `NaN`"}
                  {:name "`type`" :meaning "the shape of the cells" :values (str "a keyword of " (book/see "utilities/grid.clj" nil "Grids") ", e.g. `:square`")}
                  {:name "`opts`" :meaning "a map" :values "`:sv` - the offset of the grid; `:candidates`, `:shifts` - see [Number of bins](#number-of-bins)"}])

;; The correlation makes the cells smaller. A square with the area of `scott-correlated` has the size returned by
;; `estimate-grid-size`:

(def eruption-xs (double-array (map first eruptions)))

(def eruption-ys (double-array (map second eruptions)))

[(bins/scott-2d eruption-xs eruption-ys) (bins/scott-correlated eruption-xs eruption-ys)]

[(m/sqrt (bins/scott-correlated eruption-xs eruption-ys)) (s/estimate-grid-size eruptions)]

(book/examples
 (bins/scott-2d (double-array [0 1 2 3]) (double-array [0 2 1 3]))
 (bins/scott-correlated (double-array [0 1 2 3]) (double-array [0 2 1 3]))
 (bins/freedman-diaconis-2d (double-array [0 1 2 3]) (double-array [0 2 1 3]))
 (bins/cross-validation-2d eruption-xs eruption-ys :square)
 (bins/shimazaki-shinomoto-2d eruption-xs eruption-ys :square {:shifts 2}))

;; ## Comparison

;; The question is which rule gives the histogram closest to the true density. Four densities $f$ are known, and 50
;; samples of 500 values are drawn from each:

(def known-densities
  [["normal" [[1.0 0.0 1.0]]]
   ["two peaks" [[0.5 -2.5 0.6] [0.5 2.5 0.6]]]
   ["narrow and wide" [[0.7 0.0 1.5] [0.3 3.0 0.15]]]
   ["heavy tails" [[0.9 0.0 0.8] [0.1 0.0 5.0]]]])

;; Each density is a mixture of normal distributions, a list of the weight, the mean and the standard deviation of its
;; parts:

(defn normal-mixture [parts]
  (r/distribution :mixture {:weights (map first parts)
                            :distrs (map (fn [[_ mean sd]] (r/distribution :normal {:mu mean :sd sd})) parts)
                            :rng (r/rng :mersenne 91)}))

(def mixtures (for [[label parts] known-densities] [label (normal-mixture parts)]))

(charts/panels (for [[label mixture] mixtures] [label (fn [x] (r/pdf mixture x))])
               {:domain [-8 8] :free-y? true :legend? false :title "The known densities" :x "x" :y "density"})

;; The error is the integrated squared error of the histogram density $\hat{f}$:
;;
;; $$\text{ISE} = \int \left(\hat{f}(x) - f(x)\right)^2 dx = \sum_j \frac{p_j^2}{h_j} - 2 \sum_j \frac{p_j}{h_j} \int_{e_{j-1}}^{e_j} f(x)\, dx + \int f(x)^2 dx$$

(defn squared-error [mixture sample rule]
  (+ (calc/integrate (fn [x] (let [y (r/pdf mixture x)] (* y y))) ##-Inf ##Inf)
     (reduce + (map (fn [{:keys [min max step probability]}]
                      (/ (- (* probability probability)
                            (* 2.0 probability (- (r/cdf mixture max) (r/cdf mixture min))))
                         step))
                    (:bins-maps (s/histogram sample rule))))))

(def mixture-samples (vec (for [[label mixture] mixtures] [label mixture (vec (repeatedly 50 (fn [] (vec (r/->seq mixture 500)))))])))

(def density-errors
  (vec (for [rule rules]
         [(str rule) (apply array-map
                            (mapcat (fn [[label mixture samples]]
                                      [label (s/mean (map (fn [sample] (squared-error mixture sample rule)) samples))])
                                    mixture-samples))])))

(charts/error-dots density-errors {:title "Mean error of the histogram density, 500 values" :x "integrated squared error (log scale)"})

;; Where the errors come from can be seen on a single sample. The first one of the density "narrow and wide":

(let [[_ mixture [sample]] (nth mixture-samples 2)]
  (charts/arrange (for [rule [:sturges :freedman-diaconis :sqrt :cross-validation]]
                    (charts/histogram (s/histogram sample rule)
                                      {:density? true :curves [["true density" (fn [x] (r/pdf mixture x))]] :x-domain [-6 6] :y-domain [0 1.1]
                                       :title (str rule)}))
                  {:columns 2 :height 620 :title "One sample of 500 values, four rules"}))

;; `:sturges` and `:freedman-diaconis` choose the same wide bins here, which cut the narrow peak to half of its height.
;; `:cross-validation` chooses bins narrow enough for the peak and pays with a ragged wide part.
;;
;; The mean errors of all the rules in the chart before:

;; * For the normal density the rules differ little.
;; * `:scott` and `:freedman-diaconis` take the distance of two peaks for the spread of the data, so their bins are too
;;   wide there, but both do well with heavy tails.
;; * The rules based on the sample size do not see the shape at all.
;; * `:cross-validation` and `:shimazaki-shinomoto` pay a little for the normal density and are never far from the best
;;   rule. Here they always choose the same bins.

;; ## Use cases

;; #### Two kinds of eruptions

;; Separate the short from the long waiting times of the geyser:
;;
;; 1. Build a histogram fine enough to show both peaks.
;; 2. Find the emptiest bin between them.
;; 3. Split the sample there and describe both parts.

;; Step 1:

(def fine-histogram (s/histogram waiting :rice))

;; Step 2. The peaks are near 55 and 80 minutes:

(def valley (apply min-key :count (filter (fn [bin] (< 55 (:mid bin) 80)) (:bins-maps fine-histogram))))

valley

(charts/histogram fine-histogram {:markers [["valley" (:mid valley)]] :title "Waiting time between eruptions" :x "minutes"})

;; Step 3, the share, the mean and the standard deviation of each part:

(for [part [(filter (fn [x] (< x (:mid valley))) waiting) (remove (fn [x] (< x (:mid valley))) waiting)]]
  {:share (/ (count part) 272.0) :mean (s/mean part) :stddev (s/stddev part)})

;; #### A histogram as a density

;; Estimate the probability of waiting between 60 and 70 minutes from the binned data only:
;;
;; 1. Compute the density of every bin.
;; 2. Compare it with a kernel density.
;; 3. Add the parts of the bins inside the interval and compare with the sample.

;; Step 1:

(def bin-densities (map (fn [{:keys [min max probability step]}] [min max (/ probability step)]) (:bins-maps fine-histogram)))

;; Step 2:

(def waiting-density (k/kernel-density :gaussian waiting))

(charts/histogram fine-histogram {:density? true :curves [["kernel density" waiting-density]] :title "Density of the waiting time" :x "minutes"})

;; Step 3:

(reduce + (map (fn [[lower upper density]] (* density (max 0.0 (- (min upper 70.0) (max lower 60.0))))) bin-densities))

(/ (count (filter (fn [x] (<= 60 x 70)) waiting)) 272.0)

;; The binned data know the counts, not the positions inside the bins, so the two values differ a little.

;; ## Reference

(reference/reference)
