^:kindly/hide-code
(ns kernels.rbf
  (:require [fastmath.kernel :as k]
            [fastmath.interpolation :as interp]
            [fastmath.core :as m]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.kernel)

;; # Radial basis functions {.unnumbered}

;; A radial basis function (RBF) $\varphi(r)$ is a function of the distance $r$ from a centre. Sums of shifted copies
;; $\sum_i w_i \varphi(\lVert x - x_i \rVert)$ interpolate scattered data in any dimension (`fastmath.interpolation/rbf`),
;; and $\varphi(d(x, y))$ is a vector kernel (`rbf->kernel`) or the correlation of a variogram
;; (`fastmath.kernel.variogram/rbf->variogram`).

(require '[fastmath.kernel :as k])

;; ## Creating an RBF

(book/defined-functions "Creating an RBF" '[rbf])

;; `rbf` returns the function $\varphi$ of a family, chosen by a keyword. Every family takes `:scale` $s$: the
;; function sees $\rho = r/s$, so a larger scale widens a decaying function (or the support of a compact one).

(book/parameters [{:name "`k`" :meaning "the family or a preset" :values "a keyword of `(:rbf kernel-list)`"}
                  {:name "`params`" :meaning "the parameters of the family" :values "a map or `nil`, see the families below"}
                  {:name "`:scale`" :meaning "the length scale $s$, $\\rho = r/s$" :values "a positive double, default 1"}])

;; The function takes a double, the distance (a negative value is treated as its absolute value), and returns a
;; double.

(charts/functions [["scale 0.5" (k/rbf :gaussian {:scale 0.5})]
                   ["scale 1" (k/rbf :gaussian)]
                   ["scale 2" (k/rbf :gaussian {:scale 2.0})]]
                  {:domain [0 4] :x "$r$" :y "$\\varphi(r)$" :title "gaussian"})

(book/examples
 ((k/rbf :gaussian) 1.0)
 ((k/rbf :gaussian {:scale 2.0}) 1.0)
 ((k/rbf :gaussian) -1.0)
 ((k/rbf :matern-c2) 1.0))

;; #### Choosing a family

;; The families differ in three properties:
;;
;; * **Support.** A compactly supported function is zero from $r = s$ on: the interpolation matrix is sparse and a node
;;   influences only its neighbourhood. A global one couples all nodes.
;; * **Definiteness.** A positive definite function gives a solvable interpolation system without extra terms in the
;;   dimensions where it holds. A conditionally positive definite function of order $m$ needs a polynomial drift of
;;   degree $m - 1$ (the option `:polynomial-terms` of `interpolation/rbf`).
;; * **Smoothness.** The interpolant inherits the smoothness of $\varphi$: compare the Matérn orders or the Wendland
;;   smoothness.

(book/table ["family" "support" "definiteness" "parameters"]
            [["`:gaussian`" "global" "positive definite in every dimension" "`:scale`"]
             ["`:matern`" "global" "positive definite in every dimension" "`:order`"]
             ["`:generalized-multiquadratic`" "global" "positive definite for $\\beta < 0$, conditionally of order $\\lceil\\beta\\rceil$ for $\\beta > 0$" "`:beta`, `:negate?`"]
             ["`:gaussians-laguerre`" "global, oscillating" "positive definite in $\\mathbb{R}^d$, $d \\le$ `:dimension`" "`:dimension`, `:degree`"]
             ["`:poisson`" "global, oscillating" "positive definite in $\\mathbb{R}^s$, $s \\le d$" "`:d`"]
             ["`:whittaker`" "global" "positive definite in $\\mathbb{R}^d$, $d \\le 2k - 3$" "`:alpha`, `:k`, `:beta`"]
             ["`:linear`" "global" "conditionally negative definite of order 1" "`:scale`"]
             ["`:radial-powers`" "global" "conditionally of order $\\lceil\\beta/2\\rceil$" "`:beta`, `:negate?`"]
             ["`:thin-plate-splines`" "global" "conditionally of order $\\beta + 1$ (integer $\\beta$)" "`:beta`, `:negate?`"]
             ["`:shifted-surface-splines`" "global" "conditionally of order $\\lceil t\\rceil$ (odd $s$) or $t + 1$ (even $s$)" "`:s`, `:beta`"]
             ["`:truncated-power`" "compact" "positive definite in $\\mathbb{R}^d$, $d \\le 2k - 1$" "`:k`"]
             ["`:wendland`" "compact" "positive definite in $\\mathbb{R}^d$, $d \\le s$" "`:s`, `:k`"]
             ["`:wu`" "compact" "positive definite in $\\mathbb{R}^d$, $d \\le 2k + 1$" "`:l`, `:k`"]
             ["`:gneiting`" "compact, oscillating" "positive definite in $\\mathbb{R}^s$ iff $l \\ge (s + 5)/2$" "`:s`, `:l`"]])

;; All registered names, families and presets:

(:rbf k/kernel-list)

(book/warning "Presets fix parameters"
              "A preset such as `:matern-c2` is its family with some parameters fixed (`:order 3`). `:scale` and the other parameters stay free. A conflicting value throws `ex-info`, a missing required parameter of a family throws `ex-info` naming the key.")

(try (k/rbf :wendland {:s 3})
     (catch clojure.lang.ExceptionInfo e (ex-message e)))

;; ## Gaussian and linear

;; The Gaussian is smooth and positive definite in every dimension. The linear function is the distance itself, the
;; simplest conditionally (negative) definite function:
;;
;; $$\varphi(r) = e^{-\rho^2} \quad \texttt{:gaussian}$$
;; $$\varphi(r) = |\rho| \quad \texttt{:linear}$$

(charts/functions [["gaussian" (k/rbf :gaussian)] ["linear" (k/rbf :linear)]]
                  {:domain [0 2.5] :x "$r$" :y "$\\varphi(r)$"})

(book/examples
 ((k/rbf :gaussian) 0.5)
 ((k/rbf :linear) 0.5)
 ((k/rbf :linear {:scale 2.0}) 0.5))

;; ## Matérn

;; The Matérn functions decay exponentially and are $\lceil \nu \rceil - 1$ times differentiable at 0, so the order
;; controls the smoothness of the interpolant. With $\nu = $ `order`$/2$ for an odd `order`:
;;
;; $$\varphi(r) = \frac{2^{1-\nu}}{\Gamma(\nu)} \rho^\nu K_\nu(\rho)$$
;;
;; The orders 1, 3 and 5 are $e^{-\rho}$, $(1 + \rho)e^{-\rho}$ and $(1 + \rho + \rho^2/3)e^{-\rho}$, the presets
;; `:matern-c0`, `:matern-c2` and `:matern-c4`.

(book/parameters [{:name "`:order`" :meaning "twice the smoothness $\\nu$" :values "an odd positive integer, required"}])

(charts/functions (charts/family "order %d" (fn [o x] ((k/rbf :matern {:order o}) x)) [1 3 5 7 9])
                  {:domain [0 4] :x "$r$" :y "$\\varphi(r)$"})

(book/examples
 ((k/rbf :matern {:order 3}) 1.0)
 ((k/rbf :matern-c2) 1.0))

;; ## Generalized multiquadratic

;; Powers of $1 + \rho^2$: the multiquadric ($\beta = 1/2$) and the inverse multiquadric ($\beta = -1/2$) are classic
;; choices for scattered data:
;;
;; $$\varphi(r) = \pm (1 + \rho^2)^\beta$$
;;
;; The sign makes the conditionally positive definite form for $\beta > 0$. The presets `:multiquadratic` and
;; `:inverse-multiquadratic` fix $\beta = \pm 1/2$ with the positive sign.

(book/parameters [{:name "`:beta`" :meaning "the exponent $\\beta$" :values "a double, required"}
                  {:name "`:negate?`" :meaning "the sign" :values "`:auto` (default, $(-1)^{\\lceil\\beta\\rceil}$ for $\\beta > 0$, $+1$ otherwise), `true` ($-1$), `false` ($+1$)"}])

(charts/functions [["beta -1" (k/rbf :generalized-multiquadratic {:beta -1.0})]
                   ["beta -1/2" (k/rbf :generalized-multiquadratic {:beta -0.5})]
                   ["beta 1/2" (k/rbf :generalized-multiquadratic {:beta 0.5})]
                   ["beta 1/2, negate? false" (k/rbf :generalized-multiquadratic {:beta 0.5 :negate? false})]
                   ["beta 3/2" (k/rbf :generalized-multiquadratic {:beta 1.5})]]
                  {:domain [0 2.5] :x "$r$" :y "$\\varphi(r)$" :y-domain [-3 4]})

(book/examples
 ((k/rbf :generalized-multiquadratic {:beta 0.5}) 1.0)
 ((k/rbf :generalized-multiquadratic {:beta 0.5 :negate? false}) 1.0)
 ((k/rbf :multiquadratic) 1.0)
 ((k/rbf :inverse-multiquadratic) 1.0))

;; ## Gaussians-Laguerre

;; A Gaussian times a generalized Laguerre polynomial, positive definite up to a given dimension. It oscillates and
;; reaches higher approximation orders than the Gaussian:
;;
;; $$\varphi(r) = e^{-\rho^2} L_n^{(d/2)}(\rho^2)$$
;;
;; The value at 0 is $\binom{n + d/2}{n}$, not 1. The presets `:gaussians-laguerre-11`, `-12`, `-21` and `-22` fix
;; the dimension and the degree.

(book/parameters [{:name "`:dimension`" :meaning "the dimension $d$, the order $d/2$ of the polynomial" :values "a positive double, required"}
                  {:name "`:degree`" :meaning "the degree $n$ of the polynomial" :values "a non-negative integer, required"}])

(charts/functions [["d 1, n 1" (k/rbf :gaussians-laguerre-11)]
                   ["d 1, n 2" (k/rbf :gaussians-laguerre-12)]
                   ["d 2, n 1" (k/rbf :gaussians-laguerre-21)]
                   ["d 2, n 2" (k/rbf :gaussians-laguerre-22)]
                   ["d 3, n 2" (k/rbf :gaussians-laguerre {:dimension 3 :degree 2})]]
                  {:domain [0 3] :x "$r$" :y "$\\varphi(r)$"})

(book/examples
 ((k/rbf :gaussians-laguerre-11) 0.0)
 ((k/rbf :gaussians-laguerre {:dimension 1 :degree 1}) 0.5))

;; ## Poisson

;; Normalised Bessel functions, the Fourier transforms of the uniform measure on a sphere. They oscillate and decay
;; slowly. With $p = d/2 - 1$:
;;
;; $$\varphi(r) = 2^p\, \Gamma(p + 1) \frac{J_p(\rho)}{\rho^p}$$
;;
;; $d = 1$ is $\cos\rho$, $d = 3$ is $\sin(\rho)/\rho$. The presets `:poisson-2`, `-3` and `-4` fix $d$.

(book/parameters [{:name "`:d`" :meaning "the dimension $d$" :values "a double $\\ge 1$, required"}])

(charts/functions (charts/family "d %d" (fn [d x] ((k/rbf :poisson {:d d}) x)) [1 2 3 4 6])
                  {:domain [0 15] :x "$r$" :y "$\\varphi(r)$"})

(book/examples
 ((k/rbf :poisson {:d 3}) m/PI)
 ((k/rbf :poisson-3) 1.0))

;; ## Whittaker

;; A positive mixture of truncated powers, with an algebraic tail $\rho^{-(\alpha+1)}$:
;;
;; $$\varphi(r) = \frac{W(\rho)}{W(0)}, \qquad W(\rho) = \int_0^\infty (1 - \rho t)_+^{k-1}\, t^\alpha e^{-\beta t}\, dt$$
;;
;; Closed forms exist for $\alpha \in \{0, 1\}$ with $k \in \{2, 3\}$, other values use numerical integration.

(book/parameters [{:name "`:alpha`" :meaning "the power weight $t^\\alpha$" :values "a double $> -1$, required"}
                  {:name "`:k`" :meaning "the order of the truncated powers" :values "a positive double, required"}
                  {:name "`:beta`" :meaning "the rate of the exponential weight" :values "a positive double, required"}])

(charts/functions [["alpha 0, k 2, beta 1" (k/rbf :whittaker {:alpha 0 :k 2 :beta 1})]
                   ["alpha 1, k 2, beta 1" (k/rbf :whittaker {:alpha 1 :k 2 :beta 1})]
                   ["alpha 0, k 3, beta 1" (k/rbf :whittaker {:alpha 0 :k 3 :beta 1})]
                   ["alpha 0, k 2, beta 3" (k/rbf :whittaker {:alpha 0 :k 2 :beta 3})]]
                  {:domain [0 5] :x "$r$" :y "$\\varphi(r)$"})

(book/examples
 ((k/rbf :whittaker {:alpha 0 :k 2 :beta 1}) 1.0)
 ((k/rbf :whittaker {:alpha 0.5 :k 2 :beta 1}) 1.0))

;; ## Radial powers and thin plate splines

;; The polyharmonic splines. They grow with the distance, have no shape parameter (the scale only multiplies the
;; result for an integer exponent) and need a polynomial drift. The cubic $r^3$ and the thin plate spline
;; $r^2 \log r$ are the usual choices in 1D and 2D:
;;
;; $$\varphi(r) = \pm \rho^\beta \quad \texttt{:radial-powers}$$
;; $$\varphi(r) = \pm \rho^{2\beta} \log\rho \quad \texttt{:thin-plate-splines}$$
;;
;; The presets `:radial-powers-3` ($\beta = 3$) and `:thin-plate` ($\beta = 1$) use the positive sign.

(book/parameters [{:name "`:beta`" :meaning "the exponent $\\beta$" :values "a double, required (positive for the thin plate splines)"}
                  {:name "`:negate?`" :meaning "the sign" :values "`:auto` (default: $(-1)^{\\lceil\\beta/2\\rceil}$ for the powers, $(-1)^{\\lceil\\beta\\rceil + 1}$ for the thin plate splines), `true`, `false`"}])

(charts/arrange [(charts/functions [["beta 1" (k/rbf :radial-powers {:beta 1})]
                                    ["beta 3" (k/rbf :radial-powers {:beta 3})]
                                    ["beta 3, negate? true" (k/rbf :radial-powers {:beta 3 :negate? true})]
                                    ["beta 5" (k/rbf :radial-powers {:beta 5})]]
                                   {:domain [0 2] :y-domain [-5 5] :x "$r$" :title "radial powers"})
                 (charts/functions [["beta 1" (k/rbf :thin-plate-splines {:beta 1})]
                                    ["beta 2" (k/rbf :thin-plate-splines {:beta 2})]
                                    ["beta 1, negate? true" (k/rbf :thin-plate-splines {:beta 1 :negate? true})]
                                    ["beta 3" (k/rbf :thin-plate-splines {:beta 3})]]
                                   {:domain [0 2] :y-domain [-3 3] :x "$r$" :title "thin plate splines"})]
                {:columns 2 :height 400})

(book/examples
 ((k/rbf :radial-powers {:beta 3}) 2.0)
 ((k/rbf :radial-powers-3) 2.0)
 ((k/rbf :thin-plate) 2.0)
 ((k/rbf :thin-plate-splines {:beta 2}) 2.0))

;; ## Shifted surface splines

;; Smooth versions of the polyharmonic splines, without the singular derivatives at 0. With $t = \beta - s/2$:
;;
;; $$\varphi(r) = (-1)^{\lceil t\rceil} (1 + \rho^2)^t \quad \text{odd } s$$
;; $$\varphi(r) = (-1)^{1 + t} (1 + \rho^2)^t \log\sqrt{1 + \rho^2} \quad \text{even } s$$

(book/parameters [{:name "`:s`" :meaning "the space dimension $s$" :values "a positive integer, required"}
                  {:name "`:beta`" :meaning "the exponent $\\beta$" :values "$\\beta > s/2$, an integer for an even $s$, required"}])

(charts/functions [["s 1, beta 1" (k/rbf :shifted-surface-splines {:s 1 :beta 1})]
                   ["s 1, beta 2" (k/rbf :shifted-surface-splines {:s 1 :beta 2})]
                   ["s 2, beta 2" (k/rbf :shifted-surface-splines {:s 2 :beta 2})]
                   ["s 3, beta 2.5" (k/rbf :shifted-surface-splines {:s 3 :beta 2.5})]]
                  {:domain [0 2] :x "$r$" :y "$\\varphi(r)$"})

(book/examples
 ((k/rbf :shifted-surface-splines {:s 3 :beta 2.5}) 1.0)
 ((k/rbf :shifted-surface-splines {:s 2 :beta 2}) 1.0))

;; ## Truncated power

;; The simplest compactly supported function, zero from $r = s$ on:
;;
;; $$\varphi(r) = (1 - \rho)_+^k$$
;;
;; The presets `:truncated-power-1`, `-2`, `-3`, `-half` and `-third` fix $k$.

(book/parameters [{:name "`:k`" :meaning "the exponent $k$" :values "a double, required"}])

(charts/functions [["k 1/3" (k/rbf :truncated-power-third)]
                   ["k 1/2" (k/rbf :truncated-power-half)]
                   ["k 1" (k/rbf :truncated-power-1)]
                   ["k 2" (k/rbf :truncated-power-2)]
                   ["k 3" (k/rbf :truncated-power-3)]
                   ["k 3, scale 1.5" (k/rbf :truncated-power {:k 3 :scale 1.5})]]
                  {:domain [0 1.7] :x "$r$" :y "$\\varphi(r)$"})

(book/examples
 ((k/rbf :truncated-power {:k 2}) 0.5)
 ((k/rbf :truncated-power-2) 1.2))

;; ## Wendland

;; Compactly supported polynomials of minimal degree for a given smoothness $2k$ and dimension $s$: the usual choice
;; when the interpolation matrix should be sparse. With $l = \lfloor s/2\rfloor + k + 1$ and
;; $I f(\rho) = \int_\rho^1 t f(t)\, dt$:
;;
;; $$\varphi(r) \propto I^k (1 - \rho)_+^l$$
;;
;; For example $k = 1$, $s = 3$ is $(1-\rho)_+^4 (4\rho + 1)$.

(book/parameters [{:name "`:s`" :meaning "the space dimension $s$ (only $\\lfloor s/2\\rfloor$ matters)" :values "a double $\\ge 1$, required"}
                  {:name "`:k`" :meaning "the smoothness, $\\varphi \\in C^{2k}$" :values "an integer from 0 to 4, required"}])

(charts/functions (into (charts/family "s 3, k %d" (fn [kk x] ((k/rbf :wendland {:s 3 :k kk}) x)) [0 1 2 3 4])
                          [["s 1, k 1" (k/rbf :wendland {:s 1 :k 1})]])
                  {:domain [0 1.2] :x "$r$" :y "$\\varphi(r)$"})

(book/examples
 ((k/rbf :wendland {:s 3 :k 1}) 0.5)
 ((k/rbf :wendland {:s 3 :k 1 :scale 2.0}) 1.0))

;; ## Wu

;; Compactly supported functions from the convolution of $(1 - t^2)_+^l$ with itself, differentiated $k$ times by
;; $D f = -f'/\rho$:
;;
;; $$\varphi(r) \propto D^k \psi_l(\rho)$$
;;
;; The presets `:wu-10` to `:wu-33` are the closed forms for $l \le 3$, $k \le l$; other values use numerical
;; integration and differentiation.

(book/parameters [{:name "`:l`" :meaning "the exponent $l$ of the convolved function" :values "a double $\\ge 0$, required"}
                  {:name "`:k`" :meaning "the number of derivatives $D$" :values "an integer $\\ge 0$, required"}])

(charts/functions [["l 1, k 0" (k/rbf :wu-10)] ["l 1, k 1" (k/rbf :wu-11)]
                   ["l 2, k 1" (k/rbf :wu-21)] ["l 3, k 0" (k/rbf :wu-30)]
                   ["l 3, k 3" (k/rbf :wu-33)]]
                  {:domain [0 1.2] :x "$r$" :y "$\\varphi(r)$"})

(book/examples
 ((k/rbf :wu {:l 2 :k 1}) 0.5)
 ((k/rbf :wu-21) 0.5))

;; ## Gneiting

;; An oscillating compactly supported function, the turning bands operator applied to a Wendland function. The
;; negative lobe models a hole effect:
;;
;; $$\varphi(r) = (1 - \rho)_+^l \left(1 + l\rho - \frac{(l + 1)(l + s + 2)}{s} \rho^2\right)$$

(book/parameters [{:name "`:s`" :meaning "the space dimension $s$" :values "a positive double, required"}
                  {:name "`:l`" :meaning "the exponent $l$, positive definite for $l \\ge (s+5)/2$" :values "a double, required"}])

(charts/functions [["s 2, l 3.5" (k/rbf :gneiting {:s 2 :l 3.5})]
                   ["s 2, l 5" (k/rbf :gneiting {:s 2 :l 5})]
                   ["s 3, l 4" (k/rbf :gneiting {:s 3 :l 4})]
                   ["s 1, l 3" (k/rbf :gneiting {:s 1 :l 3})]]
                  {:domain [0 1.2] :x "$r$" :y "$\\varphi(r)$"})

(book/examples
 ((k/rbf :gneiting {:s 2 :l 3.5}) 0.5))

;; ## Comparison

;; One representative of each family interpolates Runge's function $1/(1+25x^2)$ from 15 equally spaced nodes on
;; $[-1, 1]$, a node spacing of $1/7$. The conditionally positive definite functions get the drift $[1, x]$ or
;; $[1, x, x^2]$. The scales are two node spacings for the global functions and four for the compact ones.

(def nodes (m/slice-range -1.0 1.0 15))
(def values (map data/runge nodes))

(def drift-1 {:polynomial-terms (fn [x] [1.0 x])})
(def drift-2 {:polynomial-terms (fn [x] [1.0 x (* x x)])})

(def interpolants
  [["gaussian 0.3" (interp/rbf nodes values (k/rbf :gaussian {:scale 0.3}))]
   ["matern-c2 0.2" (interp/rbf nodes values (k/rbf :matern-c2 {:scale 0.2}))]
   ["multiquadratic 0.3" (interp/rbf nodes values (k/rbf :multiquadratic {:scale 0.3}) drift-1)]
   ["inverse multiquadratic 0.3" (interp/rbf nodes values (k/rbf :inverse-multiquadratic {:scale 0.3}))]
   ["linear" (interp/rbf nodes values (k/rbf :linear) drift-1)]
   ["cubic" (interp/rbf nodes values (k/rbf :radial-powers-3) drift-2)]
   ["thin plate" (interp/rbf nodes values (k/rbf :thin-plate) drift-2)]
   ["wendland s 3, k 1, 0.6" (interp/rbf nodes values (k/rbf :wendland {:s 3 :k 1 :scale 0.6}))]
   ["wu-21 0.6" (interp/rbf nodes values (k/rbf :wu-21 {:scale 0.6}))]])

(charts/panels interpolants {:domain [-1 1] :truth data/runge :points (map vector nodes values) :columns 3
                             :x "$x$"})

;; The errors against Runge's function:

(charts/error-chart (mapv (fn [[label f]] [label f data/runge]) interpolants) {:domain [-1 1] :x "$x$"})

(book/table ["function" "L2 error" "max error"] (data/errors-1d interpolants data/runge [-1 1]))

;; ## Use cases

;; #### A surface from scattered points with a compact kernel

;; A compactly supported function couples only near nodes. Its support radius trades the smoothness of the surface
;; for locality. The procedure:
;;
;; 1. Take scattered points and values, here 100 random points of Franke's function on the unit square.
;; 2. Choose a compact function and two support radii.
;; 3. Interpolate.
;; 4. Measure the error on a grid.
;;
;; The points and the values:

(def xss (map (juxt :x :y) data/franke-sample))
(def zs (map :z data/franke-sample))

;; The Wendland function for the plane, $C^2$ smooth, with two support radii:

(def wendland-small (k/rbf :wendland {:s 2 :k 1 :scale 0.2}))
(def wendland-large (k/rbf :wendland {:s 2 :k 1 :scale 0.6}))

;; The interpolants:

(def surfaces [["support 0.2" (interp/rbf xss zs wendland-small)]
               ["support 0.6" (interp/rbf xss zs wendland-large)]])

(charts/field-panels surfaces {:domain {:x [0 1] :y [0 1]} :points xss :columns 2 :value "z"})

;; The small support leaves dips between the nodes, the large one is smooth. The errors at the nodes of a 51 × 51
;; grid:

(def franke-grid (let [g (vec (m/slice-range 0.0 1.0 51))]
                   {:xs g :ys g :vss (mapv (fn [x] (mapv (fn [y] (data/franke [x y])) g)) g)}))

(book/table ["support" "RMS error" "max error"] (data/errors-2d surfaces franke-grid nil "%.4f"))

;; ## Reference

(reference/reference)
