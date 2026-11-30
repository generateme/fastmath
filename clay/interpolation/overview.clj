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
;; The pages of this part:
;;
;; * **Overview** (this page): choosing a method, the `interpolation` dispatcher, extrapolation, the shared data.
;; * **1D interpolation**: exact methods for `(f xs ys)`.
;; * **Smoothing and isotonic regression**: loess, smoothing splines, monotone fits, bootstrap bands.
;; * **2D grids**: values on a rectangular grid.
;; * **Scattered data**: microsphere projection, Shepard, radial basis functions.
;; * **Variograms and kriging**: `fastmath.kernel.variogram` and `kriging`.
;; * **Gaussian processes**: `fastmath.interpolation.gp`.

(require '[fastmath.interpolation :as interp])

;; ## Choosing a method

;; The shape of the data decides the family. Within a family the methods trade smoothness, locality and cost.
;;
;; * **1D, exact**, arguments `xs ys` (*1D interpolation*):
;;   * `linear`, `step-before`, `step-after`, `step`: piecewise linear or constant,
;;   * `cubic`, `b-spline`: smooth splines, may overshoot,
;;   * `monotone`, `pchip`, `akima`: shape-preserving cubics, local,
;;   * `sprague`: quintic, uniformly spaced data,
;;   * `polynomial`, `neville`, `divided-difference`, `barycentric`: global polynomial and rational forms.
;; * **1D, noisy**, arguments `xs ys [opts]` (*Smoothing and isotonic regression*):
;;   * `loess`: local regression, with a standard error,
;;   * `cubic-smoothing`: a global roughness penalty.
;; * **1D, monotone trend**, arguments `xs ys [opts]`:
;;   * `pava`: steps,
;;   * `cir`: a centred, strictly increasing curve.
;; * **2D, rectangular grid**, arguments `xs ys vss` (*2D grids*):
;;   * `bilinear`: continuous, creased,
;;   * `bicubic`: $C^1$,
;;   * `cubic-2d`: $C^2$.
;; * **Any dimension, scattered**, arguments `xss ys [kernel] [opts]` (*Scattered data*):
;;   * `microsphere-projection`, `shepard`: weighted means, fast, no system to solve,
;;   * `rbf`: a linear system, accurate on smooth data.
;; * **Any dimension, with an error estimate**, arguments `xss ys [variogram|kernel] [opts]`:
;;   * `kriging`: a variogram fitted to the data (*Variograms and kriging*),
;;   * `gp`: a covariance kernel (*Gaussian processes*).

;; ## The dispatcher

(book/defined-functions "The dispatcher" '[interp/interpolation])

;; `interpolation` selects the constructor by a keyword. `(interpolation :cubic xs ys)` is `(cubic xs ys)`, so a
;; method can be chosen by data, e.g. from a configuration.

(book/parameters [{:name "`interpolation-name`" :meaning "the method" :values "a keyword, see the list of methods below"}
                  {:name "`args`" :meaning "the arguments of the method's function" :values "as the function of the method"}])

(book/examples
 ((interp/interpolation :linear [1 2 3] [4 5 -1]) 2.5)
 ((interp/linear [1 2 3] [4 5 -1]) 2.5)
 ((interp/interpolation :akima [1 2 3 4 5] [0 1 0 1 0] {:method :makima}) 2.5))

;; All method names:

(sort (keys (methods interp/interpolation)))

(book/warning "Unknown names"
              "An unknown keyword throws `IllegalArgumentException` (no method in the multimethod), not `ex-info`.")

;; ## Extrapolation

(book/defined-functions "Extrapolation" '[interp/extrapolation])

;; Each method continues outside the data in its own way (a line, the end cubic, a constant). `extrapolation` wraps a
;; 1D interpolator with a policy for the points outside `[start, end]`. Inside the interval the wrapped function is the
;; interpolator.

(book/parameters [{:name "`interpolator`" :meaning "a 1D function of `x`" :values "any 1D interpolator"}
                  {:name "`method`" :meaning "the policy outside `[start, end]`" :values "`:skip` (default), `:constant`, `:zero`, `:error`, a number, `[left right]`, `{:left :right}`"}
                  {:name "`start`, `end`" :meaning "the interval of the data" :values "doubles, `start < end`"}])

;; The policies:
;;
;; * `:skip` returns the interpolator itself (its own continuation).
;; * `:constant` holds the values at `start` and `end`.
;; * `:zero` returns 0.
;; * `:error` throws `IndexOutOfBoundsException`.
;; * a number, `[left right]` or `{:left left :right right}` returns these constants.

(def cubic-target (interp/cubic data/target-1d-xs (map data/target-1d data/target-1d-xs)))

(charts/functions [[":skip" cubic-target]
                   [":constant" (interp/extrapolation cubic-target :constant 0.5 6.5)]
                   ["[-1 1]" (interp/extrapolation cubic-target [-1 1] 0.5 6.5)]]
                  {:domain [-1 8] :y-domain [-1.5 3] :x "$x$"
                   :points (map vector data/target-1d-xs (map data/target-1d data/target-1d-xs))})

(book/examples
 ((interp/extrapolation cubic-target :constant 0.5 6.5) 10.0)
 ((interp/extrapolation cubic-target :zero 0.5 6.5) 10.0)
 ((interp/extrapolation cubic-target {:left -1 :right 1} 0.5 6.5) 0.0)
 ((interp/extrapolation cubic-target :constant 0.5 6.5) ##NaN))

;; `:error` throws outside the interval:

(try ((interp/extrapolation cubic-target :error 0.5 6.5) 7.0)
     (catch IndexOutOfBoundsException e (ex-message e)))

(book/warning "`:skip` is the default"
              "With three arguments the policy is `:skip`: the interpolator is returned unchanged. Pass a policy to bound the values. The 2D and scattered methods have no `extrapolation`.")

;; ## Shared data

;; The pages share these targets, so the methods can be compared. Random samples are seeded.

;; ### 1D target

;; $$f(x) = \sin\left(\frac{x\cos(x+1)}{2}\right)$$
;;
;; sampled at 14 irregular nodes of $[0.5, 6.5]$:

(data/data-table {:x data/target-1d-xs :y (map data/target-1d data/target-1d-xs)})

(charts/functions data/target-1d {:domain [0.5 6.5] :x "$x$"
                                  :points (map vector data/target-1d-xs (map data/target-1d data/target-1d-xs))})

;; ### Runge's function

;; $$f(x) = \frac{1}{1 + 25x^2}$$
;;
;; at 11 equally spaced nodes of $[-1, 1]$. A polynomial through equally spaced nodes oscillates near the ends.

(charts/functions [["Runge's function" data/runge]] {:domain [-1 1] :x "$x$"
                                                    :points (map vector data/runge-xs (map data/runge data/runge-xs))})

(data/data-table {:x data/runge-xs :y (map data/runge data/runge-xs)})

;; ### Noisy sample

;; 80 points with $x$ uniform on $[0, 10]$ and $y = \sin(x) + x/5 + \varepsilon$, $\varepsilon \sim N(0, 0.3^2)$.

(data/data-table data/noisy-sample)

(charts/functions data/noisy-target {:domain [0 10] :x "$x$" :points (map (juxt :x :y) data/noisy-sample)})

;; ### Isotonic sample

;; 30 points $y = 50\log(1+x) + \varepsilon$, $x = 0, 3, \dots, 87$, $\varepsilon \sim N(0, 15^2)$: an increasing
;; trend with noise, so the data itself is not monotone.

(charts/functions [["$50\\log(1+x)$" (fn [x] (* 50.0 (Math/log1p x)))]]
                  {:domain [0 87] :x "$x$" :points (map (juxt :x :y) data/isotonic-sample)})

;; ### Sample with outliers

;; The noisy sample with 8 points (every 10th) raised by 2.5:

(data/data-table data/outlier-sample)

(data/data-table data/isotonic-sample)

;; ### Franke's function

;; A standard test surface on $[0,1]^2$ (two peaks, a bump and a dip), with 100 uniform random points:
;;
;; $$
;; \begin{aligned}
;; f(x,y) ={}& \tfrac{3}{4} e^{-\left((9x-2)^2 + (9y-2)^2\right)/4} + \tfrac{3}{4} e^{-(9x+1)^2/49 - (9y+1)/10} \\
;;  &+ \tfrac{1}{2} e^{-\left((9x-7)^2 + (9y-3)^2\right)/4} - \tfrac{1}{5} e^{-(9x-4)^2 - (9y-7)^2}
;; \end{aligned}
;; $$

(data/data-table data/franke-sample)

(charts/field data/franke {:domain {:x [0 1] :y [0 1]} :x "$x$" :y "$y$"
                           :points (map (juxt :x :y) data/franke-sample)})

;; ### Volcano

;; The heights of Maunga Whau on an 87 × 61 grid with 10 m spacing.

(data/data-table (data/dataset :volcano))

(data/source-note :volcano)

;; The pages use three derived sets:
;;
;; * the full grid `{:xs :ys :vss}`, the truth,
;; * every 6th node along both axes (15 × 11 nodes), for the grid methods,
;; * 200 random nodes, for the scattered methods.

(data/data-table (let [{:keys [xs ys vss]} @data/volcano-thinned]
                   (for [[x vs] (map vector xs vss) [y v] (map vector ys vs)] {:x x :y y :height v})))

(data/data-table @data/volcano-sample)

(charts/field @data/volcano-grid {:title "full grid" :value "height" :width 700 :height 520})

(charts/arrange [(charts/field @data/volcano-thinned {:title "every 6th node" :value "height"
                                                      :points (for [x (:xs @data/volcano-thinned) y (:ys @data/volcano-thinned)] [x y])})
                 (charts/field @data/volcano-grid {:title "200 random nodes" :value "height"
                                                   :points (map (juxt :x :y) @data/volcano-sample)})]
                {:columns 2 :height 380})

;; ## Comparison

;; One exact method of each family on the 1D target:
;;
;; * a cubic spline (*1D interpolation*),
;; * a radial basis function (*Scattered data*),
;; * kriging (*Variograms and kriging*),
;; * a Gaussian process (*Gaussian processes*).

(def xs data/target-1d-xs)
(def ys (map data/target-1d xs))

(def methods-1d
  [["cubic" (interp/cubic xs ys)]
   ["rbf" (interp/rbf xs ys (k/rbf :gaussian {:scale 1.0}))]
   ["kriging" (interp/kriging xs ys (vgram/gaussian {:nugget 0.0 :psill 0.5 :range 1.5}))]
   ["gp" (interp/gp xs ys (k/kernel :gaussian {:sigma 0.7}) {:kscale 0.5})]])

(charts/panels methods-1d {:truth data/target-1d :domain [0.5 6.5] :points (map vector xs ys)})

(charts/error-chart (mapv (fn [[label f]] [label f data/target-1d]) methods-1d) {:domain [0.5 6.5] :x "$x$"})

;; The errors against the target over $[0.5, 6.5]$:

(book/table ["method" "L2 error" "max error"] (data/errors-1d methods-1d data/target-1d [0.5 6.5]))

;; ## Reference

(reference/reference)
