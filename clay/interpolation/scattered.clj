^:kindly/hide-code
(ns interpolation.scattered
  (:require [fastmath.interpolation :as interp]
            [fastmath.kernel :as k]
            [fastmath.random :as r]
            [fastmath.distance :as dist]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.interpolation)

;; # Scattered data {.unnumbered}

;; Methods for nodes at arbitrary positions in any number of dimensions. Each constructor takes the points `xss`
;; (numbers in 1D, sequences of coordinates otherwise) and the values `ys`, and returns a function of a point.
;; Kriging and Gaussian processes, which also give an error estimate, have their own pages.

(require '[fastmath.interpolation :as interp]
         '[fastmath.kernel :as k]
         '[fastmath.distance :as dist])

;; The examples use the 100 random points of Franke's function (see the *Overview*):

(def xss (map (juxt :x :y) data/franke-sample))
(def zs (map :z data/franke-sample))

;; The truth on a 51 × 51 grid of $[0,1]^2$, for the errors:

(def franke-grid
  (let [g (vec (range 0 1.0001 0.02))]
    {:xs g :ys g :vss (vec (for [x g] (vec (for [y g] (data/franke [x y])))))}))

(def unit {:x [0 1] :y [0 1]})

;; ## Microsphere projection

(book/defined-functions "Microsphere projection" '[microsphere-projection])

;; `microsphere-projection` (Apache Commons Math) places a sphere of facets at the query point $x$. Each node $x_i$
;; lights the facets facing it with the brightness $\cos\theta / d_i^{\,p}$, $d_i$ the distance and $\theta$ the angle
;; between the facet and the direction to the node. Each facet keeps its brightest node, and $f(x)$ is the mean of the
;; kept values weighted by the brightness. Where too many facets stay dark (no node in their direction) it returns
;; `:background`.

(book/parameters [{:name "`xss`" :meaning "the nodes" :values "numbers (1D) or sequences of coordinates"}
                  {:name "`ys`" :meaning "the values" :values "numbers, as many as `xss`"}
                  {:name "`:elements`" :meaning "the number of facets" :values "default `max(5, 4 + dims, n/5)`"}
                  {:name "`:exponent`" :meaning "the power $p$ of the distance" :values "non-negative, default 1"}
                  {:name "`:max-dark-friction`" :meaning "the largest fraction of dark facets" :values "default 0.9, above it `:background` is returned"}
                  {:name "`:dark-threshold`" :meaning "the brightness below which a facet is dark" :values "default 0.01"}
                  {:name "`:background`" :meaning "the value where the sphere is dark" :values "default 0.0"}
                  {:name "`:no-interpolation-tolerance`" :meaning "the distance below which the node's value is returned" :values "default `1.0e-6`"}
                  {:name "`:rng`" :meaning "the random generator of the facets" :values "seed it for reproducible results (not used in 2D, where the facets are fixed)"}])

(def microsphere (interp/microsphere-projection xss zs))

(charts/field microsphere {:domain unit :points xss})

;; `:exponent` sets how fast a node's light fades with the distance, `:elements` the number of facets:

(charts/field-panels [["default" microsphere]
                      [":exponent 3" (interp/microsphere-projection xss zs {:exponent 3.0})]
                      [":elements 8" (interp/microsphere-projection xss zs {:elements 8})]]
                     {:domain unit :points xss})

;; Away from the nodes more facets of the sphere stay dark. Where the fraction of dark facets exceeds
;; `:max-dark-friction` (a facet is dark below `:dark-threshold`) the result is `:background`. On a larger square, with
;; `:background` set to `-0.5`, the default settings never reach it. A lower `:max-dark-friction` or a higher
;; `:dark-threshold` cuts off the far region:

(def wide {:x [-1 2] :y [-1 2]})

(charts/field-panels [["default (0.9)" (interp/microsphere-projection xss zs {:background -0.5})]
                      [":max-dark-friction 0.3" (interp/microsphere-projection xss zs {:background -0.5 :max-dark-friction 0.3})]
                      [":dark-threshold 2" (interp/microsphere-projection xss zs {:background -0.5 :dark-threshold 2.0})]]
                     {:domain wide :points xss})

(book/examples
 ((interp/microsphere-projection [[0 0] [1 0] [0 1] [1 1]] [0 1 1 2]) [0.5 0.5])
 ((interp/microsphere-projection [[0 0] [1 0] [0 1] [1 1]] [0 1 1 2]) [0.0 1.0e-7])
 ((interp/microsphere-projection [[0 0] [1 0] [0 1] [1 1]] [0 1 1 2] {:no-interpolation-tolerance 1.0e-9}) [0.0 1.0e-7])
 ((interp/microsphere-projection [[0 0] [1 0] [0 1] [1 1]] [0 1 1 2]) 0.25 0.5)
 ((interp/microsphere-projection [0 1 2 3] [0 1 4 9] {:rng (r/rng :mersenne 1)}) 1.5))

;; ## Shepard

(book/defined-functions "Shepard" '[shepard])

;; `shepard` (inverse distance weighting) returns the mean of the values weighted by a power of the inverse distance:
;;
;; $$f(x) = \frac{\sum_i w_i\, y_i}{\sum_i w_i}, \qquad w_i = d(x, x_i)^{-p}$$
;;
;; It passes through the nodes and stays within the range of `ys`. Far from the nodes it tends to the mean of all
;; values, and around each node it is flat, which gives the "bull's eye" pattern.

(book/parameters [{:name "`xss`" :meaning "the nodes $x_i$" :values "at least one, numbers (1D) or sequences of coordinates of one dimension"}
                  {:name "`ys`" :meaning "the values $y_i$" :values "numbers, as many as `xss`"}
                  {:name "`:p`" :meaning "the power $p$" :values "finite, non-negative, default 2, 0 gives the mean"}
                  {:name "`:distance`" :meaning "the distance $d$" :values "a function of two points, default Euclidean"}])

(charts/field-panels (for [p [0.5 1 3]] [(str ":p " p) (interp/shepard xss zs {:p p})])
                     {:domain unit :points xss})

;; `:distance` changes the geometry of the influence of a node (`fastmath.distance`). It shows on a few nodes with a
;; large power, `:p 8`, where Shepard is close to the value of the nearest node: the cells around the nodes have the
;; borders of each metric:

(def few-nodes [[0.2 0.2] [0.8 0.25] [0.5 0.55] [0.25 0.8] [0.8 0.8]])
(def few-values [0.0 1.0 2.0 3.0 4.0])

(charts/field-panels (for [[label d] [["euclidean" dist/euclidean] ["manhattan" dist/manhattan] ["chebyshev" dist/chebyshev]]]
                       [label (interp/shepard few-nodes few-values {:distance d :p 8})])
                     {:domain unit :points few-nodes})

(book/examples
 ((interp/shepard [[0 0] [1 0] [0 1]] [0 1 2]) [0.5 0.5])
 ((interp/shepard [[0 0] [1 0] [0 1]] [0 1 2] {:p 0}) [0.5 0.5])
 ((interp/shepard [0 1 2] [0 1 4]) 10.0))

;; ## Radial basis functions

(book/defined-functions "Radial basis functions" '[rbf])

;; `rbf` is a combination of a radial function $\varphi$ of the distances to the nodes, plus an optional polynomial
;; drift $p_j$:
;;
;; $$f(x) = \sum_i w_i\, \varphi\big(d(x, x_i)\big) + \sum_j c_j\, p_j(x)$$
;;
;; The weights solve the linear system $f(x_i) = y_i$ (with $\sum_i w_i p_j(x_i) = 0$ for the drift). The kernel
;; $\varphi$ comes from `fastmath.kernel/rbf`, its `:scale` sets the length scale. Conditionally positive definite
;; kernels (thin plate splines, polyharmonic, linear) need a polynomial drift: `[1 x y]` for the thin plate spline in
;; 2D. A positive `:lambda` smooths instead of interpolating.

(book/parameters [{:name "`xss`" :meaning "the nodes $x_i$" :values "at least one, numbers (1D) or sequences of coordinates"}
                  {:name "`ys`" :meaning "the values $y_i$" :values "numbers, as many as `xss`"}
                  {:name "`kernel`" :meaning "the radial function $\\varphi$ of the distance" :values "a function of a double, default `(k/rbf :gaussian)`"}
                  {:name "`:polynomial-terms`" :meaning "the drift basis $p_j$" :values "a function of a point returning a sequence, e.g. `(fn [[x y]] [1.0 x y])`"}
                  {:name "`:lambda`" :meaning "the regularisation strength $\\lambda$" :values "finite, non-negative, default 0 (exact)"}
                  {:name "`:regularization`" :meaning "how $\\lambda$ enters the system" :values "`:normal` (default, ridge on the normal equations), `:ridge` (kernel ridge $(\\Phi + \\lambda I)w = y$, scipy's `smoothing`)"}
                  {:name "`:kscale`" :meaning "a multiplier of the kernel, cancels without regularisation" :values "default 1"}
                  {:name "`:distance`" :meaning "the distance $d$" :values "a function of two points, default Euclidean"}])

(def thin-plate (interp/rbf xss zs (k/rbf :thin-plate) {:polynomial-terms (fn [[x y]] [1.0 x y])}))

(def multiquadratic-kernel (k/rbf :multiquadratic {:scale 0.2}))

(def multiquadratic (interp/rbf xss zs multiquadratic-kernel))

(charts/field-panels [["thin plate, [1 x y]" thin-plate] ["multiquadratic, scale 0.2" multiquadratic]]
                     {:domain unit :points xss})

;; The polynomial drift decides the continuation away from the nodes. A Gaussian kernel with a small scale falls to
;; zero between distant nodes, the drift `[1 x y]` keeps a plane there:

(def gaussian-01 (k/rbf :gaussian {:scale 0.1}))

(charts/field-panels [["gaussian 0.1" (interp/rbf xss zs gaussian-01)]
                      ["gaussian 0.1, [1 x y]" (interp/rbf xss zs gaussian-01 {:polynomial-terms (fn [[x y]] [1.0 x y])})]]
                     {:domain wide :points xss})

;; With a positive `:lambda` the result smooths the data instead of passing through it. On Franke's values with normal
;; noise of standard deviation 0.05:

(def noisy-zs (let [rng (r/rng :mersenne 5)] (mapv (fn [z] (+ z (* 0.05 (r/grandom rng)))) zs)))

(charts/field-panels (for [[label opts] [["exact" {}]
                                         [":lambda 0.01, :ridge" {:lambda 0.01 :regularization :ridge}]
                                         [":lambda 0.01, :normal" {:lambda 0.01}]]]
                       [label (interp/rbf xss noisy-zs (k/rbf :thin-plate) (assoc opts :polynomial-terms (fn [[x y]] [1.0 x y])))])
                     {:domain unit :points xss})

;; `:kscale` multiplies the kernel. Without regularisation it cancels; with it, it rescales `:lambda` (by `1/kscale`
;; for `:ridge`, `1/kscale^2` for `:normal`). `:distance` replaces the Euclidean distance:

(book/examples
 ((interp/rbf xss zs multiquadratic-kernel) [0.3 0.3])
 ((interp/rbf xss zs multiquadratic-kernel {:kscale 10.0}) [0.3 0.3])
 ((interp/rbf xss noisy-zs multiquadratic-kernel {:lambda 0.01 :regularization :ridge}) [0.3 0.3])
 ((interp/rbf xss noisy-zs multiquadratic-kernel {:lambda 0.01 :regularization :ridge :kscale 10.0}) [0.3 0.3])
 ((interp/rbf xss zs multiquadratic-kernel {:distance dist/manhattan}) [0.3 0.3]))

(book/examples
 ((interp/rbf [[0 0] [1 0] [0 1] [1 1]] [0 1 1 2]) [0.5 0.5])
 ((interp/rbf [[0 0] [1 0] [0 1] [1 1]] [0 1 1 2] (k/rbf :linear) {:polynomial-terms (fn [[x y]] [1.0 x y])}) [0.5 0.5])
 ((interp/rbf [0 1 2 3] [0 1 0 1] (k/rbf :gaussian) {:lambda 0.1 :regularization :ridge}) 1.0))

(book/possible-issue
 "smooth kernels with a large scale"
 "The Gaussian kernel with a length scale of the size of the domain makes the system nearly singular: the weights are huge and cancel, and the interpolant swings away from the data where the nodes are sparse (the corners). A tiny kernel ridge (`:lambda 1e-10` with `:regularization :ridge`) stabilises it. The error maps (the result minus Franke's function) of `(k/rbf :gaussian {:scale 1.0})`:"
 (charts/field-panels (for [[label opts] [["exact" {}] ["ridge, lambda 1e-10" {:lambda 1e-10 :regularization :ridge}]]]
                        [label (data/error-grid (interp/rbf xss zs (k/rbf :gaussian {:scale 1.0}) opts) franke-grid unit)])
                      {:value "f - franke" :diverging? true :colour-domain [-0.5 0.5]})
 (book/table ["system" "RMS error" "max error"]
             (data/errors-2d (for [[label opts] [["exact" {}] ["ridge, lambda 1e-10" {:lambda 1e-10 :regularization :ridge}]]]
                               [label (interp/rbf xss zs (k/rbf :gaussian {:scale 1.0}) opts)])
                             franke-grid nil "%.4f")))

;; ## Volcano

;; The steps for the volcano heights from 200 random nodes (see the *Overview*):
;;
;; 1. take the points and the heights of the sample,
;; 2. build the interpolants,
;; 3. compare them with the full grid.

;; Take the points and the heights:

(def volcano-xss (map (juxt :x :y) @data/volcano-sample))
(def volcano-heights (map :height @data/volcano-sample))

;; Build the interpolants. The length scales are in metres:

(def volcano-methods
  [["microsphere" (interp/microsphere-projection volcano-xss volcano-heights)]
   ["shepard, p 3" (interp/shepard volcano-xss volcano-heights {:p 3})]
   ["thin plate" (interp/rbf volcano-xss volcano-heights (k/rbf :thin-plate) {:polynomial-terms (fn [[x y]] [1.0 x y])})]
   ["multiquadratic" (interp/rbf volcano-xss volcano-heights (k/rbf :multiquadratic {:scale 50.0}))]])

;; Compare with the full grid: the surfaces and the errors at the 87 × 61 nodes.

(charts/field-panels volcano-methods {:domain {:x [10 870] :y [10 610]} :value "height" :columns 2 :n 60
                                     :colour-domain [90 200] :points volcano-xss})

(book/table ["method" "RMS error" "max error"] (data/errors-2d volcano-methods @data/volcano-grid))

;; ## Comparison

;; The methods on Franke's function. The error maps show the signed difference $f(x, y) - \text{franke}(x, y)$ on one
;; colour scale:

(def methods-2d
  [["microsphere" microsphere]
   ["shepard" (interp/shepard xss zs)]
   ["thin plate" thin-plate]
   ["multiquadratic" multiquadratic]])

(charts/field-panels (for [[label f] methods-2d] [label (data/error-grid f franke-grid unit)])
                     {:value "f - franke" :diverging? true :colour-domain [-0.3 0.3] :columns 2})

;; The RMS error and the largest $|f - \text{franke}|$ on the 51 × 51 grid:

(book/table ["method" "RMS error" "max error"] (data/errors-2d methods-2d franke-grid nil "%.4f"))

;; ## Reference

(reference/reference)
