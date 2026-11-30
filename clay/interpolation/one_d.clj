^:kindly/hide-code
(ns interpolation.one-d
  (:require [fastmath.interpolation :as interp]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.interpolation)

;; # 1D interpolation {.unnumbered}

;; Exact methods for one-dimensional data: the result passes through every node $(x_i, y_i)$. Each constructor takes
;; `xs` and `ys` (and sometimes options) and returns a function of `x`.

(require '[fastmath.interpolation :as interp])

;; The examples use the 1D target of the *Overview*, $f(x) = \sin(x\cos(x+1)/2)$ at 14 irregular nodes:

(def xs data/target-1d-xs)
(def ys (map data/target-1d xs))
(def nodes (map vector xs ys))

(book/warning "Data validation"
              "Most methods need finite, strictly increasing `xs` and as many `ys`. Invalid data throws `ex-info` with `:type :invalid-input`, the `:method` and the violated `:property`. `neville`, `polynomial` and `barycentric` accept distinct `xs` in any order.")

;; ## Linear and steps

(book/defined-functions "Linear and steps" '[linear step-before step-after step])

;; * `linear` joins the nodes with segments and continues the end segments outside the data.
;; * `step-before` takes on $(x_i, x_{i+1}]$ the value of the right node.
;; * `step-after` takes on $[x_i, x_{i+1})$ the value of the left node.
;; * `step` switches from $y_i$ to $y_{i+1}$ at the fraction `:point` of the interval.
;;
;; The steps hold the first and the last value outside the data. On $[x_i, x_{i+1}]$:
;;
;; $$\text{linear}(x) = y_i + \frac{y_{i+1} - y_i}{x_{i+1} - x_i}\,(x - x_i)$$
;;
;; $$\text{step}(x) = \begin{cases} y_i & x < x_i + p\,(x_{i+1} - x_i) \\ y_{i+1} & \text{otherwise} \end{cases}$$

(book/parameters [{:name "`xs`" :meaning "the nodes $x_i$" :values "finite, strictly increasing, at least 2 (1 for `step-before`, `step-after`)"}
                  {:name "`ys`" :meaning "the values $y_i$" :values "numbers, as many as `xs`"}
                  {:name "`:point`" :meaning "`step`: the fraction $p$ where the value switches" :values "`[0, 1]`, default 0.5, 0 is `step-before`, 1 is `step-after`"}])

(charts/panels [["linear" (interp/linear xs ys)]
                ["step-before" (interp/step-before xs ys)]
                ["step-after" (interp/step-after xs ys)]
                ["step, :point 0.25" (interp/step xs ys {:point 0.25})]
                ["step, :point 0.5" (interp/step xs ys)]
                ["step, :point 0.75" (interp/step xs ys {:point 0.75})]]
               {:truth data/target-1d :domain [0 7] :points nodes})

(book/examples
 ((interp/linear [0 1 2] [0 10 0]) 0.25)
 ((interp/linear [0 1 2] [0 10 0]) 3.0)
 ((interp/step-before [0 1 2] [0 10 20]) 0.5)
 ((interp/step-after [0 1 2] [0 10 20]) 0.5)
 ((interp/step [0 1 2] [0 10 20] {:point 0.25}) 0.3))

;; ## Cubic spline

(book/defined-functions "Cubic spline" '[cubic])

;; `cubic` is the natural cubic spline: a cubic $s_i$ on each interval, joined so that $s$, $s'$ and $s''$ are
;; continuous, with $s''(x_0) = s''(x_n) = 0$. Outside the data the end cubics continue. It is smooth, but a change of
;; one value moves the whole curve, and it overshoots at steps (see *Overshoot and outliers*).

(book/parameters [{:name "`xs`" :meaning "the nodes $x_i$" :values "finite, strictly increasing, at least 2"}
                  {:name "`ys`" :meaning "the values $y_i$" :values "numbers, as many as `xs`"}])

(charts/functions [["cubic" (interp/cubic xs ys)] ["truth" data/target-1d]]
                  {:domain [0.5 6.5] :x "$x$" :points nodes})

(book/examples
 ((interp/cubic [0 1 2 3] [0 1 0 1]) 1.5)
 ((interp/cubic [0 1 2 3] [0 1 0 1]) 4.0))

;; ## Shape-preserving cubics

(book/defined-functions "Shape-preserving cubics" '[monotone pchip akima])

;; These are cubic Hermite interpolants: on $[x_i, x_{i+1}]$ the cubic with the values $y_i$, $y_{i+1}$ and the slopes
;; $d_i$, $d_{i+1}$. The methods differ in the slopes. With $h_i = x_{i+1} - x_i$ and the secants
;; $\delta_i = (y_{i+1} - y_i)/h_i$:
;;
;; * `monotone` (Fritsch-Carlson): $d_i = (\delta_{i-1} + \delta_i)/2$, zero where the secants change sign, limited so
;;   that the curve stays monotone where the data is.
;; * `pchip` (Fritsch-Butland, scipy's `PchipInterpolator`): the weighted harmonic mean of the secants, zero where they
;;   change sign:
;;
;; $$\frac{w_1 + w_2}{d_i} = \frac{w_1}{\delta_{i-1}} + \frac{w_2}{\delta_i}, \qquad w_1 = 2h_i + h_{i-1},\ w_2 = h_i + 2h_{i-1}$$
;;
;; * `akima`: a weighted mean of the neighbouring secants, the weights from the more distant secants:
;;
;; $$d_i = \frac{|\delta_{i+1} - \delta_i|\,\delta_{i-1} + |\delta_{i-1} - \delta_{i-2}|\,\delta_i}{|\delta_{i+1} - \delta_i| + |\delta_{i-1} - \delta_{i-2}|}$$
;;
;; * `akima` with `{:method :makima}`: the weights get $|\delta_{i+1} + \delta_i|/2$ and $|\delta_{i-1} + \delta_{i-2}|/2$
;;   added, which removes the overshoot on flat parts.
;;
;; All are $C^1$. `monotone` and `pchip` never overshoot the data.

(book/parameters [{:name "`xs`" :meaning "the nodes $x_i$" :values "finite, strictly increasing, at least 2 (5 for `akima`)"}
                  {:name "`ys`" :meaning "the values $y_i$" :values "numbers, as many as `xs`"}
                  {:name "`:method`" :meaning "`akima`: the weights" :values "`:akima` (default), `:makima`"}])

(charts/panels [["monotone" (interp/monotone xs ys)]
                ["pchip" (interp/pchip xs ys)]
                ["akima" (interp/akima xs ys)]
                ["akima, :makima" (interp/akima xs ys {:method :makima})]]
               {:truth data/target-1d :domain [0.5 6.5] :points nodes})

(book/examples
 ((interp/monotone [0 1 2 3] [0 1 1 2]) 1.5)
 ((interp/pchip [0 1 2 3] [0 1 1 2]) 1.5)
 ((interp/akima [0 1 2 3 4] [0 1 1 2 2]) 1.5)
 ((interp/akima [0 1 2 3 4] [0 1 1 2 2] {:method :makima}) 1.5))

;; ### Overshoot and outliers

;; Data with a step and data with one outlier:

(def step-xs (range 11))
(def step-ys [0 0 0 0 0 1 1 1 1 1 1])
(def outlier-ys [0 0.5 1 1.5 2 5 3 3.5 4 4.5 5])

(data/data-table {:x step-xs :step step-ys :outlier outlier-ys})

;; The natural cubic spline overshoots on both sides of the step and spreads the outlier over the neighbouring
;; intervals. `pchip` and `monotone` stay within the data. `akima` limits the effect to the intervals next to the
;; outlier, `makima` also keeps the flat parts flat.

(charts/arrange [(charts/functions [["cubic" (interp/cubic step-xs step-ys)]
                                    ["pchip" (interp/pchip step-xs step-ys)]
                                    ["akima" (interp/akima step-xs step-ys)]
                                    ["makima" (interp/akima step-xs step-ys {:method :makima})]]
                                   {:domain [0 10] :title "step" :points (map vector step-xs step-ys)})
                 (charts/functions [["cubic" (interp/cubic step-xs outlier-ys)]
                                    ["pchip" (interp/pchip step-xs outlier-ys)]
                                    ["akima" (interp/akima step-xs outlier-ys)]
                                    ["makima" (interp/akima step-xs outlier-ys {:method :makima})]]
                                   {:domain [0 10] :title "outlier" :points (map vector step-xs outlier-ys)})]
                {:columns 2})

;; ### Local and global methods

;; A change of one value moves a local method only near the node. Each facet shows the interpolant of the original
;; nodes and the one after the value at $x = 4.18$ is raised by 0.5 (the extra dot):

(def raised-ys (assoc (vec ys) 7 (+ (nth ys 7) 0.5)))

(def local-global [["linear" interp/linear] ["pchip" interp/pchip] ["akima" interp/akima] ["cubic" interp/cubic]])

(charts/panels (vec (for [[label method] local-global]
                     [label [["original" (method xs ys)] ["raised" (method xs raised-ys)]]]))
               {:domain [0.5 6.5] :points (conj (vec nodes) [(nth xs 7) (nth raised-ys 7)])})

;; The difference of the two, the change of each interpolant. The dots are the changes of the data: 0 at every node
;; except the raised one:

(charts/panels (vec (for [[label method] local-global
                         :let [f (method xs ys) g (method xs raised-ys)]]
                     [label (fn [x] (- (g x) (f x)))]))
               {:domain [0.5 6.5] :y-domain [-0.15 0.75] :y "change"
                :points (map (fn [x y y-raised] [x (- y-raised y)]) xs ys raised-ys)})

;; The changes:
;;
;; * `linear` changes on the two neighbouring intervals,
;; * `pchip` and `akima` on a few more,
;; * the cubic spline everywhere.

;; ## Polynomial interpolation

(book/defined-functions "Polynomial interpolation" '[polynomial neville divided-difference])

;; The three functions give the polynomial $p$ of degree $n - 1$ through $n$ nodes, the Lagrange form
;;
;; $$p(x) = \sum_{i=1}^{n} y_i \prod_{j \neq i} \frac{x - x_j}{x_i - x_j}$$
;;
;; evaluated in three ways:
;;
;; * `polynomial` in the barycentric form, $O(n)$ per point,
;; * `neville` with Neville's recursive scheme, $O(n^2)$ per point, the most accurate far from the data,
;; * `divided-difference` in Newton's form.
;;
;; A high-degree polynomial through equally spaced nodes oscillates near the ends (Runge's phenomenon):

(book/parameters [{:name "`xs`" :meaning "the nodes $x_i$" :values "finite, distinct, at least 2, any order (strictly increasing for `divided-difference`)"}
                  {:name "`ys`" :meaning "the values $y_i$" :values "numbers, as many as `xs`"}])

(charts/panels [["polynomial" (interp/polynomial data/runge-xs (map data/runge data/runge-xs))]
                ["neville" (interp/neville data/runge-xs (map data/runge data/runge-xs))]
                ["divided-difference" (interp/divided-difference data/runge-xs (map data/runge data/runge-xs))]
                ["cubic" (interp/cubic data/runge-xs (map data/runge data/runge-xs))]]
               {:truth data/runge :domain [-1 1] :y-domain [-0.5 2.1] :points (map vector data/runge-xs (map data/runge data/runge-xs))})

(book/examples
 ((interp/polynomial [0 1 2] [1 2 5]) 3.0)
 ((interp/neville [2 0 1] [5 1 2]) 3.0)
 ((interp/divided-difference [0 1 2] [1 2 5]) 3.0))

;; ## Barycentric rational interpolation

(book/defined-functions "Barycentric rational interpolation" '[barycentric])

;; `barycentric` is the Floater-Hormann rational interpolant: a blend of the polynomials of degree $d$ (`:order`)
;; through consecutive nodes. It has no poles on the real line and in the barycentric form
;;
;; $$r(x) = \frac{\sum_{k=0}^{n} \frac{w_k}{x - x_k}\,y_k}{\sum_{k=0}^{n} \frac{w_k}{x - x_k}}$$
;;
;; with the weights
;;
;; $$w_k = (-1)^{k-d} \sum_{i \in J_k} \prod_{j=i,\, j \neq k}^{i+d} \frac{1}{|x_k - x_j|}, \qquad J_k = \{i : k - d \le i \le k,\ 0 \le i \le n - d\}$$
;;
;; $d = 0$ is Berrut's interpolant, $d = n$ the interpolating polynomial. Small $d$ avoids Runge's phenomenon:

(book/parameters [{:name "`xs`" :meaning "the nodes $x_k$" :values "finite, distinct, any order"}
                  {:name "`ys`" :meaning "the values $y_k$" :values "numbers, as many as `xs`"}
                  {:name "`:order`" :meaning "the degree $d$ of the blended polynomials" :values "integer in $[0, n]$, $n + 1$ nodes, default 1"}])

(charts/panels (vec (for [d [0 1 3 10]]
                     [(str ":order " d) (interp/barycentric data/runge-xs (map data/runge data/runge-xs) {:order d})]))
               {:truth data/runge :domain [-1 1] :y-domain [-0.5 2.1] :points (map vector data/runge-xs (map data/runge data/runge-xs))})

(book/examples
 ((interp/barycentric [0 1 2 3] [0 1 0 1]) 1.5)
 ((interp/barycentric [0 1 2 3] [0 1 0 1] {:order 3}) 1.5)
 ((interp/polynomial [0 1 2 3] [0 1 0 1]) 1.5))

;; ## B-spline

(book/defined-functions "B-spline" '[b-spline])

;; `b-spline` is the interpolating spline of degree $k$ (`:degree`), a combination of B-splines $B_{j,k}$ on a knot
;; vector, with the coefficients $c_j$ solving $s(x_i) = y_i$:
;;
;; $$s(x) = \sum_j c_j\, B_{j,k}(x)$$
;;
;; The default knots are not-a-knot for an odd degree and the midpoints of the nodes for an even degree (as scipy's
;; `make_interp_spline`). Degree 1 is `linear`, degree 3 is the not-a-knot cubic spline.

(book/parameters [{:name "`xs`" :meaning "the nodes $x_i$" :values "finite, strictly increasing, at least `degree + 1`"}
                  {:name "`ys`" :meaning "the values $y_i$" :values "numbers, as many as `xs`"}
                  {:name "`:degree`" :meaning "the degree $k$" :values "integer, at least 1, default 3"}
                  {:name "`:knots`" :meaning "the full knot vector" :values "`(count xs) + degree + 1` non-decreasing values (Schoenberg-Whitney conditions)"}])

;; The knots can also be given. With the averages of three consecutive nodes as the interior knots (de Boor's
;; choice) the cubic spline differs from the not-a-knot default:

(def averaged-knots
  (vec (concat (repeat 4 (first xs))
               (map (fn [i] (/ (+ (nth xs i) (nth xs (+ i 1)) (nth xs (+ i 2))) 3.0)) (range 1 11))
               (repeat 4 (last xs)))))

(charts/panels (conj (vec (for [d [1 2 3 4 5]] [(str ":degree " d) (interp/b-spline xs ys {:degree d})]))
                     [":degree 3, averaged :knots" (interp/b-spline xs ys {:knots averaged-knots})])
               {:truth data/target-1d :domain [0.5 6.5] :points nodes})

(book/examples
 ((interp/b-spline [0 1 2 3 4] [0 1 0 1 0]) 1.5)
 ((interp/b-spline [0 1 2 3 4] [0 1 0 1 0] {:degree 1}) 1.5)
 ((interp/b-spline [0 1 2 3] [0 1 0 1] {:degree 2 :knots [0 0 0 1.5 3 3 3]}) 1.5))

;; ## Sprague

(book/defined-functions "Sprague" '[sprague])

;; `sprague` fits on each interval the quintic through six nodes, two on each side, with two synthetic nodes added at
;; each end (the CIE rule used for spectral data). Polynomials up to degree 4 are reproduced in the interior intervals.

(book/parameters [{:name "`xs`" :meaning "the nodes $x_i$" :values "finite, strictly increasing, uniformly spaced, at least 6"}
                  {:name "`ys`" :meaning "the values $y_i$" :values "numbers, as many as `xs`"}])

(def uniform-xs (range 0.5 6.75 0.5))

(charts/functions [["sprague" (interp/sprague uniform-xs (map data/target-1d uniform-xs))] ["truth" data/target-1d]]
                  {:domain [0.5 6.5] :x "$x$" :points (map vector uniform-xs (map data/target-1d uniform-xs))})

(book/examples
 ((interp/sprague [0 1 2 3 4 5] [0 1 4 9 16 25]) 2.5))

(book/warning "Uniform spacing is not checked"
              "`sprague` assumes equally spaced `xs`. Irregular nodes give wrong values without an error.")

;; ## Comparison

;; The exact methods on the 1D target:

(def methods-1d
  [["linear" (interp/linear xs ys)]
   ["cubic" (interp/cubic xs ys)]
   ["monotone" (interp/monotone xs ys)]
   ["pchip" (interp/pchip xs ys)]
   ["akima" (interp/akima xs ys)]
   ["barycentric d=3" (interp/barycentric xs ys {:order 3})]
   ["b-spline" (interp/b-spline xs ys)]
   ["polynomial" (interp/polynomial xs ys)]])

(charts/panels methods-1d {:truth data/target-1d :domain [0.5 6.5] :y-domain [-1.5 1.5] :points nodes})

(charts/error-chart (mapv (fn [[label f]] [label f data/target-1d]) methods-1d) {:domain [0.5 6.5] :x "$x$"})

;; The errors over $[0.5, 6.5]$:
;;
;; * the polynomial of degree 13 through irregular nodes is the worst,
;; * `linear`, `monotone` and `pchip` flatten the peaks between the nodes,
;; * the smooth splines and the barycentric interpolant are close to each other.

(book/table ["method" "L2 error" "max error"] (data/errors-1d methods-1d data/target-1d [0.5 6.5]))

;; ## Reference

(reference/reference)
