^:kindly/hide-code
(ns interpolation.overview
  (:require [fastmath.interpolation :as interp]
            [fastmath.kernel.variogram :as vgram]
            [fastmath.kernel :as k]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.interpolation 'fastmath.interpolation.gp 'fastmath.kernel.variogram)

;; # Interpolation {.unnumbered}

;; `fastmath.interpolation` builds a function from known points: it passes through them (interpolation) or follows them
;; (smoothing). Every constructor takes the data and returns a Clojure function of a query point.
;;
;; This page:
;;
;; * **Choosing a method**: the families of methods by the shape of the data, with links to their pages.
;; * **The dispatcher**: `interpolation`, choosing a method by a keyword.
;; * **Helpers**: `aggregate-duplicates`, one value per repeated point before fitting.
;; * **Shared data**: the test functions and datasets of all pages, with the names used in the code.
;; * **Comparison**: one method of each family on the 1D target.
;;
;; The other pages of this part:
;;
;; * [1D interpolation](interpolation.one_d.html): exact methods for `xs ys`.
;; * [Smoothing and isotonic regression](interpolation.smoothing.html): loess, smoothing splines, monotone fits, bootstrap bands.
;; * [2D grids](interpolation.grid_2d.html): values on a rectangular grid.
;; * [Scattered data](interpolation.scattered.html): microsphere projection, Shepard, radial basis functions.
;; * [Variograms and kriging](interpolation.variograms.html): `fastmath.kernel.variogram` and `kriging`.
;; * [Gaussian processes](interpolation.gp.html): `fastmath.interpolation.gp`.
;; * [Extrapolation](interpolation.extrapolation.html): the values outside the data.

(require '[fastmath.interpolation :as interp])

;; ## Choosing a method

;; The shape of the data decides the family. Within a family the methods trade smoothness, locality and cost.
;;
;; * **1D, exact**, arguments `xs ys` ([1D interpolation](interpolation.one_d.html)):
;;   * `linear`, `step-before`, `step-after`, `step`: piecewise linear or constant,
;;   * `cubic`, `b-spline`: smooth splines, may overshoot,
;;   * `monotone`, `pchip`, `akima`: shape-preserving cubics, local,
;;   * `sprague`: quintic, uniformly spaced data,
;;   * `polynomial`, `neville`, `divided-difference`, `barycentric`: global polynomial and rational forms.
;; * **1D, noisy**, arguments `xs ys [opts]` ([Smoothing](interpolation.smoothing.html)):
;;   * `loess`: local regression, with a standard error,
;;   * `cubic-smoothing`: a global roughness penalty.
;; * **1D, monotone trend**, arguments `xs ys [opts]` ([Smoothing](interpolation.smoothing.html#isotonic-regression)):
;;   * `pava`: steps,
;;   * `cir`: a centred, strictly increasing curve.
;; * **2D, rectangular grid**, arguments `xs ys vss` ([2D grids](interpolation.grid_2d.html)):
;;   * `bilinear`: continuous, creased,
;;   * `bicubic`: $C^1$,
;;   * `cubic-2d`: $C^2$.
;; * **Any dimension, scattered**, arguments `xss ys [kernel] [opts]` ([Scattered data](interpolation.scattered.html)):
;;   * `microsphere-projection`, `shepard`: weighted means, fast, no system to solve,
;;   * `rbf`: a linear system, accurate on smooth data.
;; * **Any dimension, with an error estimate**, arguments `xss ys [variogram|kernel] [opts]`:
;;   * `kriging`: a variogram fitted to the data ([Variograms and kriging](interpolation.variograms.html)),
;;   * `gp`: a covariance kernel ([Gaussian processes](interpolation.gp.html)).

;; ## The dispatcher

(book/defined-functions "The dispatcher" '[interp/interpolation])

;; Use `interpolation` to choose the method by data, e.g. from a configuration:
;;
;; * `(interpolation interpolation-name & args)` calls the constructor of the method `interpolation-name` with `args` and returns its result.
;;
;; `(interpolation :cubic xs ys)` is `(cubic xs ys)`.

(book/parameters [{:name "`interpolation-name`" :meaning "the method" :values "a keyword, see the list of methods below"}
                  {:name "`args`" :meaning "the arguments of the method's constructor, in its order" :values "as the constructor of the method"}])

(book/examples
 ((interp/interpolation :linear [1 2 3] [4 5 -1]) 2.5)
 ((interp/linear [1 2 3] [4 5 -1]) 2.5)
 ((interp/interpolation :akima [1 2 3 4 5] [0 1 0 1 0] {:method :makima}) 2.5))

;; All method names:

(sort (keys (methods interp/interpolation)))

;; An unknown keyword throws `IllegalArgumentException` (no method in the multimethod), not `ex-info`:

(try (interp/interpolation :no-such-method [1 2] [3 4])
     (catch IllegalArgumentException e (ex-message e)))

;; ## Helpers

(book/defined-functions "Helpers" '[interp/aggregate-duplicates])

;; Use `aggregate-duplicates` to prepare measured data with repeated points (several measurements at one time or
;; place): most methods need distinct, in 1D strictly increasing, nodes.
;;
;; * `(aggregate-duplicates xs ys)` returns `[xs ys]` with one entry per distinct point, the values of a repeated point averaged, 1D points sorted.
;; * `(aggregate-duplicates xs ys opts)` chooses the statistic and the sorting.

(book/parameters [{:name "`xs`" :meaning "the points" :values "numbers (1D) or sequences of coordinates; equal when all coordinates are equal as doubles"}
                  {:name "`ys`" :meaning "the values" :values "numbers, as many as `xs`"}
                  {:name "`:statistic`" :meaning "how the values of a point are combined" :values "`:mean` (default), `:median`, or a function of the sequence of values returning a number"}
                  {:name "`:sort?`" :meaning "1D: sort the points in increasing order" :values "`true` (default); `false` keeps the order of first appearance, as always for higher dimensions"}])

(book/examples
 (interp/aggregate-duplicates [3 1 2 1] [4 4 2 6])
 (interp/aggregate-duplicates [3 1 2 1] [4 4 2 6] {:sort? false})
 (interp/aggregate-duplicates [1 1 1 2] [1 2 10 5] {:statistic :median})
 (interp/aggregate-duplicates [[0 0] [1 0] [0 0]] [1 5 3]))

;; Any statistic of the values works, e.g. the largest one:

(interp/aggregate-duplicates [1 1 2] [1 10 3] {:statistic #(apply max %)})

;; The result fits a method directly:

(let [[xs ys] (interp/aggregate-duplicates [0 1 1 2 3 3] [0 1 3 2 5 7])]
  ((interp/linear xs ys) 1.5))

;; `bootstrap` (see [Smoothing](interpolation.smoothing.html#bootstrap-band)) applies it with `:mean` to the data and to every sample.

;; ## Shared data

;; The pages share these test functions and samples (namespace `fastmath.dev.clay.data` of the book, alias `data`), so
;; the methods can be compared. Random samples are seeded.

;; ### 1D target: `data/target-1d`, `data/target-1d-xs`

;; `data/target-1d` is the function
;;
;; $$f(x) = \sin\left(\frac{x\cos(x+1)}{2}\right)$$
;;
;; and `data/target-1d-xs` its 14 irregular nodes in $[0.5, 6.5]$:

(data/data-table {:x data/target-1d-xs :y (map data/target-1d data/target-1d-xs)})

(charts/functions [["$f(x)$" data/target-1d]] {:domain [0.5 6.5] :x "$x$" :y "$f(x)$" :title "1D target and its nodes"
                                                :points (map vector data/target-1d-xs (map data/target-1d data/target-1d-xs))})

;; ### Runge's function: `data/runge`, `data/runge-xs`

;; `data/runge` is
;;
;; $$f(x) = \frac{1}{1 + 25x^2}$$
;;
;; and `data/runge-xs` its 11 equally spaced nodes of $[-1, 1]$. A polynomial through equally spaced nodes oscillates
;; near the ends.

(data/data-table {:x data/runge-xs :y (map data/runge data/runge-xs)})

(charts/functions [["Runge's function" data/runge]] {:domain [-1 1] :x "$x$" :y "$f(x)$" :title "Runge's function and its nodes"
                                                    :points (map vector data/runge-xs (map data/runge data/runge-xs))})

;; ### Noisy sample: `data/noisy-sample`, `data/noisy-target`

;; `data/noisy-sample` holds 80 points `{:x :y}` with $x$ uniform on $[0, 10]$ and $y$ = `data/noisy-target` plus
;; noise:
;;
;; $$y = \sin(x) + x/5 + \varepsilon, \qquad \varepsilon \sim N(0, 0.3^2)$$

(data/data-table data/noisy-sample)

(charts/functions [["trend $\\sin(x) + x/5$" data/noisy-target]]
                  {:domain [0 10] :x "$x$" :y "$y$" :title "Noisy sample and its trend" :points (map (juxt :x :y) data/noisy-sample)})

;; ### Sample with outliers: `data/outlier-sample`

;; `data/outlier-sample` is the noisy sample with 8 points (every 10th, from the 5th) raised by 2.5:

(data/data-table data/outlier-sample)

(charts/functions [["trend $\\sin(x) + x/5$" data/noisy-target]]
                  {:domain [0 10] :x "$x$" :y "$y$" :title "Sample with outliers and the trend"
                   :points (map (juxt :x :y) data/outlier-sample)})

;; ### Isotonic sample: `data/isotonic-sample`, `data/isotonic-target`

;; `data/isotonic-sample` holds 30 points of the increasing trend `data/isotonic-target` with noise, at
;; $x = 0, 3, \dots, 87$:
;;
;; $$y = 50\log(1+x) + \varepsilon, \qquad \varepsilon \sim N(0, 15^2)$$
;;
;; The noise makes the data itself not monotone.

(data/data-table data/isotonic-sample)

(charts/functions [["trend $50\\log(1+x)$" data/isotonic-target]]
                  {:domain [0 87] :x "$x$" :y "$y$" :title "Isotonic sample and its trend"
                   :points (map (juxt :x :y) data/isotonic-sample)})

;; ### Franke's function: `data/franke`, `data/franke-sample`

;; `data/franke` is a standard test surface on $[0,1]^2$ (two peaks, a bump and a dip), a function of a point `[x y]`:
;;
;; $$
;; \begin{aligned}
;; f(x,y) ={}& \tfrac{3}{4} e^{-\left((9x-2)^2 + (9y-2)^2\right)/4} + \tfrac{3}{4} e^{-(9x+1)^2/49 - (9y+1)/10} \\
;;  &+ \tfrac{1}{2} e^{-\left((9x-7)^2 + (9y-3)^2\right)/4} - \tfrac{1}{5} e^{-(9x-4)^2 - (9y-7)^2}
;; \end{aligned}
;; $$
;;
;; `data/franke-sample` holds 100 uniform random points `{:x :y :z}`:

(data/data-table data/franke-sample)

(charts/field data/franke {:domain {:x [0 1] :y [0 1]} :x "$x$" :y "$y$" :value "$f(x, y)$" :title "Franke's function and its sample"
                           :points (map (juxt :x :y) data/franke-sample)})

;; ### Volcano: `data/volcano-grid`, `data/volcano-thinned`, `data/volcano-sample`

;; The heights (m) of Maunga Whau on an 87 × 61 grid with 10 m spacing:

(data/data-table (data/dataset :volcano))

(data/source-note :volcano)

;; Three sets are derived from it, each a function without arguments that reads the dataset on its first call:
;;
;; * `(data/volcano-grid)`: the full grid `{:xs :ys :vss}`, the truth,
;; * `(data/volcano-thinned)`: every 6th node along both axes (15 × 11 nodes), for the grid methods,
;; * `(data/volcano-sample)`: 200 random nodes `{:x :y :height}`, for the scattered methods.

(def volcano-thinned (data/volcano-thinned))

[(count (:xs volcano-thinned)) (count (:ys volcano-thinned))]

;; The thinned grid as rows:

(data/data-table (let [{:keys [xs ys vss]} volcano-thinned]
                   (for [[x vs] (map vector xs vss) [y v] (map vector ys vs)] {:x x :y y :height v})))

;; The random sample:

(data/data-table (data/volcano-sample))

(charts/field (data/volcano-grid) {:title "Volcano, the full grid" :value "height (m)" :x "x (m)" :y "y (m)"
                                   :width 700 :height 520})

(charts/arrange [(charts/field volcano-thinned {:title "every 6th node" :value "height (m)" :x "x (m)" :y "y (m)"
                                                :points (for [x (:xs volcano-thinned) y (:ys volcano-thinned)] [x y])})
                 (charts/field (data/volcano-grid) {:title "200 random nodes" :value "height (m)" :x "x (m)" :y "y (m)"
                                                    :points (map (juxt :x :y) (data/volcano-sample))})]
                {:columns 2 :height 380 :title "Volcano, the derived sets"})

;; ## Comparison

;; One exact method of each family on the 1D target:
;;
;; * a cubic spline ([1D interpolation](interpolation.one_d.html)),
;; * a radial basis function ([Scattered data](interpolation.scattered.html)),
;; * kriging ([Variograms and kriging](interpolation.variograms.html)),
;; * a Gaussian process ([Gaussian processes](interpolation.gp.html)).

(def xs data/target-1d-xs)
(def ys (map data/target-1d xs))

(def methods-1d
  [["cubic" (interp/cubic xs ys)]
   ["rbf" (interp/rbf xs ys (k/rbf :gaussian {:scale 1.0}))]
   ["kriging" (interp/kriging xs ys (vgram/gaussian {:nugget 0.0 :psill 0.5 :range 1.5}))]
   ["gp" (interp/gp xs ys (k/kernel :gaussian {:sigma 0.7}) {:kscale 0.5})]])

(charts/panels methods-1d {:truth data/target-1d :domain [0.5 6.5] :points (map vector xs ys)
                           :title "One method of each family on the 1D target" :x "$x$" :y "$f(x)$"})

;; The absolute errors against the target, the nodes on the lower edge:

(charts/error-panels methods-1d data/target-1d {:domain [0.5 6.5] :nodes xs :x "$x$" :title "Errors on the 1D target"})

;; The L2 error and the largest error over $[0.5, 6.5]$:

(def errors-1d (data/error-measures-1d methods-1d data/target-1d [0.5 6.5]))

(charts/error-dots errors-1d {:title "Errors on the 1D target"})

(book/table ["method" "L2 error" "max error"] (data/error-rows errors-1d ["L2" "max"]))

;; ## Reference

(reference/reference)
