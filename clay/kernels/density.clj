^:kindly/hide-code
(ns kernels.density
  (:require [fastmath.kernel :as k]
            [fastmath.core :as m]
            [fastmath.calculus :as calc]
            [fastmath.solver :as solver]
            [fastmath.stats :as stats]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.problems :as problems]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.kernel)

;; # Kernel density estimation {.unnumbered}

;; A kernel density estimate (KDE) is a smooth estimate of the probability density of a sample, a continuous
;; replacement of the histogram. Use it to see the shape of a distribution (modes, skewness, tails), to compute
;; probabilities and quantiles without a parametric model, or as a smooth density in simulations
;; (`fastmath.random` builds the distribution `:continuous-distribution` from it).
;;
;; For a sample $x_1, \dots, x_n$, a kernel $K$ (a symmetric density) and a bandwidth $h > 0$:
;;
;; $$\hat f(x) = \frac{1}{n h} \sum_{i=1}^n K\left(\frac{x - x_i}{h}\right)$$
;;
;; The bandwidth decides the result much more than the kernel.
;;
;; The page estimates a density with `kernel-density`, describes the kernels and their constants (`kde-data`),
;; selects the bandwidth with `bandwidth`, speeds up large samples by binning, adds confidence intervals
;; (`kernel-density-ci`) and estimates densities in two dimensions (`kernel-density-2d`). A comparison measures the
;; bandwidth selectors on normal mixtures; the use cases count the groups of galaxies and compute a probability
;; without a parametric model.

(require '[fastmath.kernel :as k])

;; The examples use the eruption times of the Old Faithful geyser, a bimodal sample:

(def faithful (data/dataset :faithful))

(data/data-table faithful)

(data/source-note :faithful)

(def eruptions (map :eruptions faithful))

;; ## Estimating a density

(book/defined-functions "Estimating a density" '[kernel-density])

;; `kernel-density` returns the estimate $\hat f$ as a function of one double. The evaluation is exact: every data
;; point within the radius of the kernel contributes. The calls:
;;
;; * `(kernel-density kernel data)` - the bandwidth `:nrd`,
;; * `(kernel-density kernel data bandwidth)` - a bandwidth, a selector or a map of parameters,
;; * `(kernel-density kernel data bandwidth info?)` - with `info? true` a map with the details.

(book/parameters [{:name "`kernel`" :meaning "the kernel $K$" :values "a keyword of `(:kde kernel-list)` or a function of a double"}
                  {:name "`data`" :meaning "the sample $x_i$" :values "a non-empty sequence of finite numbers"}
                  {:name "`bandwidth`" :meaning "the bandwidth $h$, or the parameters" :values "a number, a selector keyword (see [Bandwidth](#bandwidth)) or a map of the keys below; default `:nrd`"}
                  {:name "`info?`" :meaning "return a map with the details" :values "`false` (default), `true`"}])

;; The keys of the map `bandwidth`:

(book/parameters [{:name "`:bandwidth`" :meaning "the bandwidth $h$" :values "a number or a selector keyword, default `:nrd`"}
                  {:name "`:bandwidth-options`" :meaning "the options of the selector" :values "a map, see [Bandwidth](#bandwidth)"}
                  {:name "`:binned?`" :meaning "evaluation on a binned sample (see [Binned estimation](#binned-estimation))" :values "`false` (default), `true` (bins $h/5$), a positive number $q$ (bins $h/q$)"}
                  {:name "`:radius`, `:extent`" :meaning "for a custom kernel: the distance beyond which it is not evaluated, and beyond which the density is zero" :values "positive doubles, default `##Inf` and 5"}])

(def faithful-kde (k/kernel-density :epanechnikov eruptions :nrd-adjust))

(charts/functions faithful-kde {:domain [1 6] :x "eruption time (min)" :y "density"
                                :title "Eruption times, Epanechnikov kernel"})

(book/examples
 (faithful-kde 2.0)
 (faithful-kde 3.0)
 ((k/kernel-density :gaussian eruptions) 3.0)
 ((k/kernel-density :gaussian eruptions 0.2) 3.0)
 ((k/kernel-density :gaussian eruptions {:bandwidth 0.2}) 3.0))

;; With `info? true` the result is a map:
;;
;; * `:kde` is the density function.
;; * `:factor` is the normalising factor $1/(nh)$.
;; * `:h` is the bandwidth used.
;; * `:mn`, `:mx` are the ends of the support: the data range extended by $1.01\, h$ times the extent of the kernel.

(dissoc (k/kernel-density :epanechnikov eruptions :nrd-adjust true) :kde)

;; The procedure:
;;
;; 1. Choose a kernel, the Epanechnikov kernel is the most efficient and cheap.
;; 2. Choose a bandwidth selector: `:sj` for multimodal data, `:nrd` for a quick unimodal look.
;; 3. Check the estimate against a histogram or the data.

;; ## Kernels

(book/defined-functions "Kernels" '[kde-data])

;; The kernels are symmetric densities in a standard form: the compact ones live on $[-1, 1]$, `:gaussian` is the
;; standard normal density. `kde-data` holds each kernel function under `:kernel` with its constants:
;;
;; * `:k2` is the roughness $\int K^2$, which enters the variance of the estimate.
;; * `:x2k` is the second moment $\int x^2 K$, which enters the bias.
;; * `:delta0` is the canonical bandwidth $k_2^{1/5} x_{2k}^{-2/5}$.
;; * `:nrd-scale` is `:delta0` relative to the Gaussian kernel, the factor of `:nrd-adjust`.
;; * `:efficiency` is $k_2 \sqrt{x_{2k}}$, smaller is better.
;; * `:radius` is the distance beyond which the kernel is not evaluated.
;; * `:extent` is the distance beyond which the estimate is zero.

(charts/panels (for [nm (:kde k/kernel-list)] [(name nm) (get-in k/kde-data [nm :kernel])])
               {:domain [-3 3] :columns 5 :x "$x$" :y "$K(x)$" :title "The density kernels"})

(book/table ["kernel" "k2" "x2k" "efficiency" "nrd-scale" "radius"]
            (for [nm (:kde k/kernel-list)
                  :let [{:keys [k2 x2k efficiency nrd-scale radius]} (k/kde-data nm)]]
              [(str "`" nm "`") (format "%.4f" k2) (format "%.4f" x2k) (format "%.4f" efficiency)
               (format "%.4f" nrd-scale) radius]))

;; The kernel changes the estimate little once the bandwidths are comparable. `:nrd-adjust` scales the normal
;; reference bandwidth by `:nrd-scale`, so these four estimates are nearly the same:

(charts/functions (vec (for [nm [:gaussian :epanechnikov :triweight :cosine]]
                    [(name nm) (k/kernel-density nm eruptions :nrd-adjust)]))
                  {:domain [1 6] :x "eruption time (min)" :y "density"
                   :title "Four kernels with the bandwidth :nrd-adjust"})

;; A custom kernel is a function of a double. Without `:radius` it is evaluated at every data point:

(defn biweight-like [x] (if (< (m/abs x) 1.0) (* 0.9375 (m/sq (- 1.0 (* x x)))) 0.0))

(book/examples
 ((k/kernel-density biweight-like eruptions 0.3) 3.0)
 ((k/kernel-density biweight-like eruptions {:bandwidth 0.3 :radius 1.0 :extent 1.0}) 3.0)
 ((k/kernel-density :quartic eruptions 0.3) 3.0))

;; ## Bandwidth

(book/defined-functions "Bandwidth" '[bandwidth])

;; `bandwidth` estimates $h$ from the data. The density functions call it for a selector keyword. The calls:
;;
;; * `(bandwidth kernel data h)` - the bandwidth of the selector `h`, or `h` itself for a number,
;; * `(bandwidth kernel data h opts)` - with the options of the map `opts`.
;;
;; Too small a bandwidth makes the estimate noisy, too large merges the modes:

(charts/functions (vec (for [h [0.05 0.2 0.8]] [(str "h " h) (k/kernel-density :gaussian eruptions h)]))
                  {:domain [1 6] :x "eruption time (min)" :y "density" :title "Three bandwidths, Gaussian kernel"})

;; The selectors:
;;
;; * `:nrd`, the normal reference rule, optimal for normal data; it oversmooths multimodal data.
;; * `:nrd0`, Silverman's rule of thumb, 0.9 instead of 1.06.
;; * `:nrd-adjust`, `:nrd` scaled to the kernel by `:nrd-scale`.
;; * `:sj`, the Sheather-Jones plug-in (solve-the-equation), as `bw.SJ` in R: the recommended selector for
;;   multimodal or skewed data.
;; * `:sj-dpi`, the direct plug-in variant.
;; * `:lscv`, least squares cross-validation, minimises an estimate of the integrated squared error.
;; * `:lcv`, likelihood cross-validation, maximises the leave-one-out likelihood.
;; * `:rlcv`, robust likelihood cross-validation (Wu, 2019), less sensitive to outliers.
;;
;; The rules are, with $s = \min(\text{sd}, \text{IQR}/1.34)$:
;;
;; $$h_{\text{nrd}} = 1.06\, s\, n^{-1/5}, \qquad h_{\text{nrd0}} = 0.9\, s\, n^{-1/5}$$

(book/parameters [{:name "`kernel`" :meaning "the kernel" :values "a keyword or a function (not for `:nrd-adjust`, `:sj`, `:sj-dpi`)"}
                  {:name "`data`" :meaning "the sample" :values "finite numbers, at least 2 for a selector"}
                  {:name "`h`" :meaning "a bandwidth or a selector" :values "a number (returned as it is), a selector keyword, `nil` (`:nrd`)"}])

;; The keys of `opts`:

(book/parameters [                  {:name "`:info?`" :meaning "return a map" :values "`false` (default), `true`"}
                  {:name "`:bounds`" :meaning "the cross-validation search interval, factors of $s$" :values "`[lo hi]`, default `[0.01 5.0]`"}
                  {:name "`:grid`" :meaning "the number of log-spaced bandwidths searched first" :values "at least 3, default 60 (30 above 5000 points)"}
                  {:name "`:bins`" :meaning "the bins of `:sj`, `:sj-dpi`" :values "an integer in [2, 10000], default 1000"}
                  {:name "`:rlcv-form`" :meaning "the bias term of `:rlcv`" :values "`:printed` (default, as in the paper), `:continuous`"}
                  {:name "`:radius`, `:extent`" :meaning "for a custom kernel, as in `kernel-density`" :values "positive doubles"}])

;; The selectors on the eruption times, Gaussian kernel:

(def selectors [:nrd :nrd0 :nrd-adjust :sj :sj-dpi :lscv :lcv :rlcv])

(book/table ["selector" "h"]
            (for [s selectors] [(str "`" s "`") (format "%.4f" (k/bandwidth :gaussian eruptions s))]))

(charts/panels (for [s [:nrd :sj :lcv :rlcv]] [(name s) (k/kernel-density :gaussian eruptions s)])
               {:domain [1 6] :columns 2 :x "eruption time (min)" :y "density" :title "Four selectors"})

;; The options of the selectors:

(book/examples
 (k/bandwidth :gaussian eruptions :sj)
 (k/bandwidth :gaussian eruptions :sj {:bins 200})
 (k/bandwidth :gaussian eruptions :rlcv)
 (k/bandwidth :gaussian eruptions :rlcv {:rlcv-form :continuous})
 (k/bandwidth :gaussian eruptions :lcv {:grid 10})
 (k/bandwidth :gaussian eruptions 0.25)
 (k/bandwidth biweight-like eruptions :lcv {:radius 1.0 :extent 1.0}))

;; With `:info? true` the result is a map:
;;
;; * `:h` is the bandwidth.
;; * `:value` is the criterion at `:h` in standardised units, `##NaN` for the rules.
;; * `:at-bound?` is `true` when `:h` is at an end of the search interval.
;; * `:status` is `:closed-form` (the rules and plug-ins), `:ok` or `:degenerate` (no finite criterion).

(k/bandwidth :gaussian eruptions :lcv {:info? true})

(book/possible-issue
 "least squares cross-validation on rounded data"
 "The eruption times are rounded to a few digits and contain ties. `:lscv` then prefers a vanishing bandwidth: the result is at the lower end of the search interval, as `:at-bound?` shows. Check `:at-bound?`, then either keep the search away from 0 with `:bounds` (the second call finds an interior minimum) or use `:sj` or a likelihood selector."
 (k/bandwidth :gaussian eruptions :lscv {:info? true})
 (k/bandwidth :gaussian eruptions :lscv {:info? true :bounds [0.05 2.0]}))

;; ## Binned estimation

;; For large samples `:binned? true` replaces the data by counts on a regular grid with the spacing $h/5$ (a number
;; instead of `true` is the divisor of $h$). The cost no longer grows with the sample size, the result changes a
;; little:

(def large-sample (problems/marron-wand-sample :claw 100000 1))

(def exact-claw (k/kernel-density :gaussian large-sample 0.05))

(book/examples
 (exact-claw 0.0)
 ((k/kernel-density :gaussian large-sample {:bandwidth 0.05 :binned? true}) 0.0)
 ((k/kernel-density :gaussian large-sample {:bandwidth 0.05 :binned? 2}) 0.0)
 ((k/kernel-density :gaussian large-sample {:bandwidth 0.05 :binned? 20}) 0.0))

;; The difference from the exact estimate of 100000 points of the claw density, for two divisors:

(charts/error-chart [["binned? true (h/5)" (k/kernel-density :gaussian large-sample {:bandwidth 0.05 :binned? true}) exact-claw]
                     ["binned? 20 (h/20)" (k/kernel-density :gaussian large-sample {:bandwidth 0.05 :binned? 20}) exact-claw]]
                    {:domain [-3 3] :x "$x$" :title "Binned against exact estimate, 100000 points"})

;; ## Confidence intervals

(book/defined-functions "Confidence intervals" '[kernel-density-ci])

;; `kernel-density-ci` returns the estimate with a pointwise confidence interval from the asymptotic normal
;; approximation of the variance:
;;
;; $$\hat f(x) \pm z_{1-\alpha/2} \sqrt{\frac{k_2\, \hat f(x)}{n h}}$$
;;
;; The bias of the estimate is ignored, so the interval covers the expected estimate, not the true density. The
;; result is a function returning `[fx lower upper]`. The calls:
;;
;; * `(kernel-density-ci kernel data)` - the bandwidth `:nrd`, 95% intervals,
;; * `(kernel-density-ci kernel data bandwidth-or-params)` - a bandwidth, a selector or the map of `kernel-density`
;;   with `:alpha`.

(book/parameters [{:name "`kernel`" :meaning "the kernel" :values "a keyword of `(:kde kernel-list)` (the roughness $k_2$ is needed)"}
                  {:name "`data`" :meaning "the sample" :values "as `kernel-density`"}
                  {:name "`bandwidth-or-params`" :meaning "the bandwidth or the map of `kernel-density`" :values "as `kernel-density`"}
                  {:name "`:alpha`" :meaning "one minus the coverage" :values "a number in (0, 1), default 0.05"}])

(def faithful-ci (k/kernel-density-ci :epanechnikov eruptions :sj))
(def faithful-ci-50 (k/kernel-density-ci :epanechnikov eruptions {:bandwidth :sj :alpha 0.5}))

(charts/band [["95%" (comp first faithful-ci) (fn [x] (rest (faithful-ci x)))]
              ["50%" (comp first faithful-ci-50) (fn [x] (rest (faithful-ci-50 x)))]]
             {:domain [1 6] :x "eruption time (min)" :y "density" :title "Confidence intervals, eruption times"})

(book/examples
 (faithful-ci 3.0)
 (faithful-ci-50 3.0))

(def galaxies-ci (k/kernel-density-ci :gaussian (map :velocity (data/dataset :galaxies)) :sj))

(book/possible-issue
 "the lower bound below zero"
 "The interval is symmetric, so it goes below zero where the estimate is small compared with its standard error, in the tails and for a small sample. The lower bound is not clipped. The 82 velocities of galaxies (km/s), Gaussian kernel, `:sj`:"
 (charts/band [["95%" (comp first galaxies-ci) (fn [x] (rest (galaxies-ci x)))]]
              {:domain [5000 40000] :x "velocity (km/s)" :y "density" :title "95% interval, galaxy velocities"})
 (data/source-note :galaxies)
 "Clip the lower bound at 0 when it is reported:"
 (galaxies-ci 12000.0))

;; ## Two dimensions

(book/defined-functions "Two dimensions" '[kernel-density-2d])

;; `kernel-density-2d` estimates the density of points $(x_i, y_i)$ with a product kernel and one bandwidth per axis:
;;
;; $$\hat f(x, y) = \frac{1}{n h_x h_y} \sum_i K\left(\frac{x - x_i}{h_x}\right) K\left(\frac{y - y_i}{h_y}\right)$$
;;
;; The default `:nrd` on both axes is the default of `MASS::kde2d` in R. The calls:
;;
;; * `(kernel-density-2d kernel xs ys)` - the bandwidth `:nrd` on both axes,
;; * `(kernel-density-2d kernel xs ys bandwidth)` - a specification, a pair or a map,
;; * `(kernel-density-2d kernel xs ys bandwidth info?)` - with `info? true` a map with the details.
;;
;; The density is called as `(f x y)`.

(book/parameters [{:name "`kernel`" :meaning "the kernel $K$ on both axes" :values "a keyword or a function of a double"}
                  {:name "`xs`, `ys`" :meaning "the coordinates" :values "finite numbers, the same count"}
                  {:name "`bandwidth`" :meaning "the bandwidths" :values "a specification for both axes, a pair `[hx hy]` or a map"}
                  {:name "specification" :meaning "one bandwidth" :values "a number, `:scott` ($\\text{sd}\\, n^{-1/6}$) or a selector of `bandwidth`"}
                  {:name "`:bandwidth-options`, `:binned?`, `:radius`, `:extent`" :meaning "as `kernel-density`, per axis" :values "as `kernel-density`"}
                  {:name "`info?`" :meaning "return a map" :values "`false` (default), `true`"}])

;; The eruption time against the waiting time to the next eruption:

(def waiting (map :waiting faithful))

(def faithful-2d (k/kernel-density-2d :gaussian eruptions waiting))

(charts/field (fn [[x y]] (faithful-2d x y)) {:domain {:x [1 6] :y [35 100]} :points (map vector eruptions waiting)
                                              :iso? false :width 700 :x "eruption time (min)" :y "waiting (min)"
                                              :value "density" :title "Old Faithful, 2D density"})

(book/examples
 (faithful-2d 2.0 55.0)
 ((k/kernel-density-2d :gaussian eruptions waiting :scott) 2.0 55.0)
 ((k/kernel-density-2d :gaussian eruptions waiting [0.3 5.0]) 2.0 55.0)
 ((k/kernel-density-2d :gaussian eruptions waiting [:sj :nrd]) 2.0 55.0)
 ((k/kernel-density-2d :gaussian eruptions waiting {:bandwidth :nrd :binned? true}) 2.0 55.0))

;; With `info? true` the map has the keys of the 1D map, with pairs:
;;
;; * `:kde` is the density function of `x` and `y`.
;; * `:factor` is $1/(n h_x h_y)$.
;; * `:h` is `[hx hy]`.
;; * `:mn`, `:mx` are the corners `[x y]` of the support.

(dissoc (k/kernel-density-2d :gaussian eruptions waiting :nrd true) :kde)

;; ## Comparison

;; The selectors on seven normal mixtures of Marron and Wand (1992), from a smooth Gaussian to the claw. Each
;; selector estimates every density from 10 samples of 200 points, with the Gaussian kernel. The error is the
;; integrated squared error $\int (\hat f - f)^2$ over $[-3, 3]$, averaged over the samples.

(charts/panels (for [id problems/marron-wand-ids] [(problems/marron-wand-labels id) (problems/marron-wand-pdf id)])
               {:domain [-3 3] :columns 4 :free-y? true :x "$x$" :y "$f(x)$" :title "Seven Marron-Wand densities"})

(def comparison-selectors [:nrd :nrd0 :sj :sj-dpi :lscv :lcv :rlcv])

^:kindly/hide-code
(defn ise [f g] (calc/integrate (fn [x] (m/sq (- (f x) (g x)))) -3.0 3.0 {:subdivisions 100}))

(def mean-ise
  (into {} (for [id problems/marron-wand-ids
                 :let [samples (map (fn [seed] (problems/marron-wand-sample id 200 seed)) (range 1 11))
                       truth (problems/marron-wand-pdf id)]
                 s comparison-selectors]
             [[id s] (stats/mean (map (fn [xs] (ise (k/kernel-density :gaussian xs s) truth)) samples))])))

;; One sample of each density with its estimates:

(charts/panels (for [id problems/marron-wand-ids
                     :let [xs (problems/marron-wand-sample id 200 1)]]
                 [(problems/marron-wand-labels id)
                  (conj (vec (for [s [:nrd :sj :lcv]] [(name s) (k/kernel-density :gaussian xs s)]))
                        ["truth" (problems/marron-wand-pdf id)])])
               {:domain [-3 3] :columns 4 :free-y? true :x "$x$" :y "density"
                :title "Estimates from one sample of 200 points"})

;; The mean integrated squared errors, one colour per density:

(charts/error-dots (for [s comparison-selectors]
                     [(name s) (into (array-map) (for [id problems/marron-wand-ids]
                                                   [(problems/marron-wand-labels id) (mean-ise [id s])]))])
                   {:title "Mean integrated squared error of the selectors" :x "MISE (log scale)"})

;; The same errors, the smallest of each row in bold:

(book/table (cons "density" (map name comparison-selectors))
            (for [id problems/marron-wand-ids
                  :let [errs (map (fn [s] (mean-ise [id s])) comparison-selectors)
                        best (apply min errs)]]
              (cons (problems/marron-wand-labels id)
                    (map (fn [e] (let [c (format "%.2e" e)] (if (== e best) (str "**" c "**") c))) errs))))

;; ## Use cases

;; #### The groups of galaxies

;; The velocities of galaxies cluster around a few values, each a group of galaxies at a similar distance. The modes
;; of the density count the groups. The procedure:
;;
;; 1. Estimate the density with a selector for multimodal data.
;; 2. Find the zeros of its derivative.
;; 3. Keep the maxima.

(def velocities (map :velocity (data/dataset :galaxies)))

(data/data-table (data/dataset :galaxies))

(data/source-note :galaxies)

;; The density, with the Sheather-Jones bandwidth:

(def galaxies-kde (k/kernel-density :gaussian velocities :sj))

;; The zeros of the derivative over the range of the data:

(def galaxies-d (calc/derivative galaxies-kde))

(def stationary (solver/find-roots galaxies-d 8000.0 36000.0))

;; The maxima are the stationary points where the second derivative is negative:

(def modes (filter (fn [x] (neg? ((calc/derivative galaxies-kde 2) x))) stationary))

modes

(charts/functions galaxies-kde {:domain [5000 38000] :points (map (fn [x] [x (galaxies-kde x)]) modes)
                                :x "velocity (km/s)" :y "density" :title "Galaxy velocities and the modes"})

;; #### A probability without a model

;; The share of US cities with more than 50 inches of rain a year: the integral of the density from 50 on. The
;; procedure:
;;
;; 1. Estimate the density.
;; 2. Integrate it over the support from 50 on (`:info? true` gives the support).
;; 3. Compare it with the share in the data and with a normal model.

(def precip (data/dataset :precip))

(data/data-table precip)

(data/source-note :precip)

(def rainfall (map :precipitation precip))

(def precip-kde (k/kernel-density :epanechnikov rainfall :sj true))

(def tail-probability (calc/integrate (:kde precip-kde) 50.0 (:mx precip-kde)))

tail-probability

(charts/area [["density" (:kde precip-kde)]] {:domain [0 80] :interval [50 (:mx precip-kde)] :shade "above 50"
                                             :points (map (fn [x] [x 0.0]) rainfall)
                                             :x "precipitation (in)" :y "density"
                                             :title "The probability above 50 inches"})

;; The share in the data is 6 of 70 cities, with the standard error $\sqrt{p(1-p)/n}$:

(def above-50 (/ (count (filter (fn [x] (> x 50.0)) rainfall)) (double (count rainfall))))

[above-50 (m/sqrt (/ (* above-50 (- 1.0 above-50)) (count rainfall)))]

;; The estimate is 40% higher than the share. Two causes:
;;
;; * **Smoothing across the threshold.** Each city spreads its mass over $\pm h$ around its value, $h = 8.7$ here
;;   (the support of the Epanechnikov kernel). Nine cities lie between 44.7 and 49.2, just below 50, and part of
;;   their mass falls above 50. Mass moves the other way too, but less: the six cities above 50 lie 4.5 to 17 inches
;;   from the threshold, the nine below it 0.8 to 5.3.
;; * **The bandwidth.** `:sj` chooses $h$ for the whole density, not for a tail probability. A smaller $h$ moves the
;;   estimate to the share in the data, a larger one towards a smooth model.
;;
;; The cities near 50:

(sort (filter (fn [x] (< 44.0 x 60.0)) rainfall))

;; The probability for a range of bandwidths, against the share in the data and a normal model fitted by the mean
;; and the standard deviation:

(def normal-model (- 1.0 (r/cdf (r/distribution :normal {:mu (stats/mean rainfall) :sd (stats/stddev rainfall)}) 50.0)))

(defn tail-for [h]
  (let [{:keys [kde mx]} (k/kernel-density :epanechnikov rainfall h true)]
    (calc/integrate kde 50.0 mx)))

(def bandwidths (m/slice-range 0.5 14.0 28))

(charts/series [["KDE" (map (fn [h] [h (tail-for h)]) bandwidths)]
                ["share in the data" [[0.5 above-50] [14.0 above-50]]]
                ["normal model" [[0.5 normal-model] [14.0 normal-model]]]]
               {:x "bandwidth h (in)" :y "probability above 50 in" :markers? false
                :title "Tail probability against the bandwidth"})

normal-model

;; The estimate starts at the count (no smoothing) for a small $h$ and grows with $h$; it reaches the normal model (one
;; smooth shape for all data) at $h \approx 12$ and passes it beyond. Near a threshold with many observations on one side, report it with a
;; smaller bandwidth or next to the share in the data.

;; ## Reference

(reference/reference)
