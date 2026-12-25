^:kindly/hide-code
(ns interpolation.grid-2d
  (:require [fastmath.interpolation :as interp]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.interpolation)

;; # 2D grids {.unnumbered}

;; Methods for values on a rectangular grid: the nodes are all pairs $(x_i, y_j)$ of two increasing axes, which may be
;; irregularly spaced. Each constructor takes `xs`, `ys` and the values `vss` and returns a function called as
;; `(f x y)` or `(f [x y])`. The page:
;;
;; * **Bilinear**: continuous, with creases along the grid lines.
;; * **Bicubic**: smooth ($C^1$) cubic patches.
;; * **Cubic 2D**: tensor product of cubic splines ($C^2$).
;; * **Comparison**: the three methods against the full volcano grid, error maps and errors.

(require '[fastmath.interpolation :as interp])

;; The examples interpolate the thinned volcano grid `(data/volcano-thinned)`, every 6th node (15 × 11 nodes), and
;; compare the result with the full grid `(data/volcano-grid)` (87 × 61 nodes), see
;; [Shared data](interpolation.overview.html#shared-data). The coordinates and the heights are in metres.

(def thinned (data/volcano-thinned))

(def full (data/volcano-grid))

(def domain {:x [10 850] :y [10 610]})

(book/warning "The shape of `vss`"
              "`vss` has a row for each value of `xs` and a value for each value of `ys` in a row: `(get-in vss [i j])` is the value at $(x_i, y_j)$. A matrix printed with the rows along $y$ needs a transpose.")

;; For `xs` = `[0 1]`, `ys` = `[0 10]` the value at $(1, 0)$ is `(get-in vss [1 0])`:

((interp/bilinear [0 1] [0 10] [[1 2] [3 4]]) 1 0)

;; ## Bilinear

(book/defined-functions "Bilinear" '[bilinear])

;; Use bilinear interpolation for a fast, continuous surface that never leaves the range of the corner values, e.g.
;; images and lookup tables.
;;
;; * `(bilinear xs ys vss)` returns the function $f$.
;;
;; It blends the four corners of the cell $[x_i, x_{i+1}] \times [y_j, y_{j+1}]$ with the local coordinates
;; $t = (x - x_i)/(x_{i+1} - x_i)$ and $u = (y - y_j)/(y_{j+1} - y_j)$:
;;
;; $$f(x, y) = (1-t)(1-u)\,v_{i,j} + t(1-u)\,v_{i+1,j} + (1-t)u\,v_{i,j+1} + tu\,v_{i+1,j+1}$$
;;
;; The surface has creases along the grid lines. Outside the grid the border cells continue.

(book/parameters [{:name "`xs`" :meaning "the grid coordinates $x_i$" :values "finite, strictly increasing, at least 2"}
                  {:name "`ys`" :meaning "the grid coordinates $y_j$" :values "finite, strictly increasing, at least 2"}
                  {:name "`vss`" :meaning "the values $v_{i,j}$" :values "`(count xs)` rows of `(count ys)` numbers"}])

(def bilinear (interp/bilinear (:xs thinned) (:ys thinned) (:vss thinned)))

(charts/field bilinear {:domain domain :value "height (m)" :x "x (m)" :y "y (m)" :title "Bilinear interpolation of the thinned volcano"})

(book/examples
 ((interp/bilinear [0 1] [0 1] [[0 1] [2 3]]) 0.5 0.5)
 ((interp/bilinear [0 1] [0 1] [[0 1] [2 3]]) [0.25 0.75])
 ((interp/bilinear [0 1] [0 1] [[0 1] [2 3]]) 2.0 0.0))

;; ## Bicubic

(book/defined-functions "Bicubic" '[bicubic])

;; Use bicubic interpolation for a smooth surface with continuous slopes, e.g. terrain or a smooth field on a grid.
;;
;; * `(bicubic xs ys vss)` returns the function $f$, in each cell the bicubic polynomial

;; $$f(x, y) = \sum_{p=0}^{3} \sum_{q=0}^{3} a_{pq}\, t^p u^q$$

;; matching the values and the derivatives $f_x$, $f_y$, $f_{xy}$ at the four corners. The derivatives are finite
;; differences of the neighbouring nodes (central inside, one-sided at the border). The surface is $C^1$ and reproduces
;; $a + bx + cy + dxy$ exactly:

((interp/bicubic [0 1 2] [0 1 2] (vec (for [x [0 1 2]] (vec (for [y [0 1 2]] (+ 1 (* 2 x) (* 3 y) (* x y))))))) 0.5 1.5)

(+ 1 (* 2 0.5) (* 3 1.5) (* 0.5 1.5))

(book/parameters [{:name "`xs`" :meaning "the grid coordinates $x_i$" :values "finite, strictly increasing, at least 2"}
                  {:name "`ys`" :meaning "the grid coordinates $y_j$" :values "finite, strictly increasing, at least 2"}
                  {:name "`vss`" :meaning "the values $v_{i,j}$" :values "`(count xs)` rows of `(count ys)` numbers"}])

(def bicubic (interp/bicubic (:xs thinned) (:ys thinned) (:vss thinned)))

(charts/field bicubic {:domain domain :value "height (m)" :x "x (m)" :y "y (m)" :title "Bicubic interpolation of the thinned volcano"})

(book/examples
 ((interp/bicubic [0 1 2] [0 1 2] [[0 1 4] [1 2 5] [4 5 8]]) 0.5 0.5)
 ((interp/bicubic [0 1] [0 1] [[0 1] [2 3]]) 0.5 0.5))

;; ## Cubic 2D

(book/defined-functions "Cubic 2D" '[cubic-2d])

;; Use `cubic-2d` for the smoothest surface ($C^2$) through all nodes.
;;
;; * `(cubic-2d xs ys vss)` returns the tensor product of natural cubic splines: a spline along $y$ through each row of `vss` gives the values at $y$, a spline along $x$ through these values gives $f(x, y)$.
;;
;; The end cubics continue outside the grid.

(book/parameters [{:name "`xs`" :meaning "the grid coordinates $x_i$" :values "finite, strictly increasing, at least 2"}
                  {:name "`ys`" :meaning "the grid coordinates $y_j$" :values "finite, strictly increasing, at least 2"}
                  {:name "`vss`" :meaning "the values $v_{i,j}$" :values "`(count xs)` rows of `(count ys)` numbers"}])

(def cubic-2d (interp/cubic-2d (:xs thinned) (:ys thinned) (:vss thinned)))

(charts/field cubic-2d {:domain domain :value "height (m)" :x "x (m)" :y "y (m)" :title "Cubic 2D interpolation of the thinned volcano"})

(book/examples
 ((interp/cubic-2d [0 1 2] [0 1 2] [[0 1 4] [1 2 5] [4 5 8]]) 0.5 0.5)
 ((interp/interpolation :cubic-2d [0 1 2] [0 1 2] [[0 1 4] [1 2 5] [4 5 8]]) [0.5 0.5]))

;; ## Comparison

;; The three methods against the full grid, at its nodes inside the thinned grid. The error is the signed difference
;; $f(x, y) - v$ of the interpolated and the true height (m) at each node, on one colour scale (blue: below the truth,
;; red: above):

(def methods-2d [["bilinear" bilinear] ["bicubic" bicubic] ["cubic-2d" cubic-2d]])

(charts/field-panels (for [[label f] methods-2d] [label (data/error-grid f full domain)])
                     {:value "f - v (m)" :colour-domain [-10 10] :diverging? true :columns 1 :width 420 :height 800 :x "x (m)" :y "y (m)"
                      :title "Errors of the grid methods against the full volcano grid"})

;; The RMS error $\sqrt{\overline{(f - v)^2}}$ and the largest $|f - v|$ (m):

(def errors-2d (data/error-measures-2d methods-2d full domain))

(charts/error-dots errors-2d {:title "Errors of the grid methods (m)"})

(book/table ["method" "RMS error" "max error"] (data/error-rows errors-2d ["RMS" "max"] "%.2f"))

;; * `bilinear` cuts the crater rim and lifts the crater floor between the nodes,
;; * the smooth surfaces have smaller errors, spread over the slopes.

;; ## Reference

(reference/reference)
