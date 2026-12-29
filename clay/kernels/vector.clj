^:kindly/hide-code
(ns kernels.vector
  (:require [fastmath.kernel :as k]
            [fastmath.core :as m]
            [fastmath.vector :as v]
            [fastmath.matrix :as mat]
            [fastmath.random :as r]
            [fastmath.stats :as stats]
            [fastmath.interpolation :as interp]
            [fastmath.interpolation.gp :as gp]
            [fastmath.signal :as sig]
            [clojure.string :as str]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.kernel)

;; # Vector kernels {.unnumbered}

;; A vector kernel $k(x, y)$ measures the similarity of two points. Kernel methods (support vector machines, kernel
;; ridge regression, kernel PCA) use it in place of a dot product, Gaussian processes and kriging use it as a
;; covariance. Most kernels of this page depend on the distance of the points only (stationary kernels); the others
;; on the dot product or on the coordinates.
;;
;; The page creates a kernel with `kernel` (the distance, the definiteness), converts a radial function with
;; `rbf->kernel`, combines kernels (`sum`, `product`, `wmean`, `scale`, `exp`) and shows the families: dot product,
;; decaying, Matérn and geometric, oscillating, conditionally positive definite, componentwise and histogram kernels.
;; It then draws Gaussian process priors, lists the functions of fastmath which take a kernel, compares the Gram
;; matrices of all kernels and smooths data with three kernel regressions.

(require '[fastmath.kernel :as k])

^:kindly/hide-code
(defn slice
  "The slice k(x, y0) of a kernel as a function of x."
  ([kernel] (slice kernel 0.0))
  ([kernel y0] (fn [x] (kernel x y0))))

^:kindly/hide-code
(defn family-charts
  "One chart per `[title curves]` entry (`curves` - a function or `[label f]` pairs), each with its own legend."
  [entries {:keys [domain columns x y y-domain]}]
  (charts/arrange (for [[title curves] entries]
                    (charts/functions curves (cond-> {:domain domain :title title :x x :y y}
                                               y-domain (assoc :y-domain y-domain))))
                  {:columns columns}))

;; ## Creating a vector kernel

(book/defined-functions "Creating a vector kernel" '[kernel])

;; `kernel` returns the kernel of a family chosen by a keyword, a function of two points. The points are numbers or
;; sequences of numbers of one length. The calls:
;;
;; * `(kernel k)` - the family or preset `k` with its default parameters,
;; * `(kernel k params)` - with the parameters of the map `params`.
;;
;; The kernel is called as `(f x y)` and returns a double.

(book/parameters [{:name "`k`" :meaning "the family or a preset" :values "a keyword of `(:vector kernel-list)`"}
                  {:name "`params`" :meaning "the parameters of the family" :values "a map or `nil`, see the families below"}
                  {:name "`:distance`" :meaning "the distance $d(x, y)$ of the stationary kernels" :values "a function of two points (default: euclidean, `fastmath.vector/dist`)"}])

(book/examples
 ((k/kernel :gaussian) [0 0] [1 1])
 ((k/kernel :gaussian {:sigma 2.0}) [0 0] [1 1])
 ((k/kernel :gaussian) 0.0 1.0)
 ((k/kernel :polynomial {:p 3}) [1 2] [3 4]))

;; #### The distance

;; The stationary kernels are functions of the distance. `:distance` replaces the euclidean distance, for example by
;; the manhattan distance, which gives the Laplacian kernel of scikit-learn. The Laplacian kernel around the origin
;; with both distances:

(charts/field-panels [["euclidean" (fn [p] ((k/kernel :laplacian) p [0 0]))]
                      ["manhattan" (fn [p] ((k/kernel :laplacian {:distance v/dist-abs}) p [0 0]))]]
                     {:domain {:x [-2 2] :y [-2 2]} :columns 2 :value "$k(x, 0)$"
                      :title "The Laplacian kernel around the origin" :x "$x_1$" :y "$x_2$"})

(book/examples
 ((k/kernel :laplacian) [0 0] [1 1])
 ((k/kernel :laplacian {:distance v/dist-abs}) [0 0] [1 1]))

;; #### Definiteness

;; A kernel is positive definite when every Gram matrix $K_{ij} = k(x_i, x_j)$ has non-negative eigenvalues. Gaussian
;; processes and most kernel methods need it. A conditionally positive definite kernel has this property only for
;; coefficients which sum to zero, so it needs a constant term in the model.

(book/table ["class" "kernels"]
            [["positive definite" "`:linear`, `:polynomial` (integer $p$, $\\alpha, c \\ge 0$), `:gaussian`, `:exponential`, `:laplacian`, `:cauchy`, `:rational-quadratic`, `:inverse-multiquadratic`, `:pearson`, `:matern`, `:generalized-t-student` ($0 < p \\le 2$), `:spline`, `:b-spline`, `:anova`, `:chi-square`, `:histogram`, `:generalized-histogram`, `:hellinger`"]
             ["positive definite in low dimensions" "`:geometric` ($\\le n$), `:wave` ($\\le 3$), `:periodic` (1D, see [Comparison](#comparison)), `:hyperbolic-secant` (1D), `:dirichlet` (integer $n$)"]
             ["conditionally positive definite" "`:power`, `:log` ($0 < p \\le 2$), `:chi-square2`, the negated `:multiquadratic`"]
             ["not positive definite" "`:hyperbolic-tangent`, `:bessel` in general"]])

;; All registered names:

(:vector k/kernel-list)

;; ## From a radial function to a vector kernel

(book/defined-functions "From a radial function to a vector kernel" '[rbf->kernel])

;; A [radial basis function](kernels.rbf.html) depends on a distance only. `rbf->kernel` composes it with a distance
;; of two points, so it can be used wherever a vector kernel is expected:
;;
;; $$K(x, y) = \varphi(d(x, y))$$
;;
;; The calls:
;;
;; * `(rbf->kernel rbf-kernel)` - with the euclidean distance,
;; * `(rbf->kernel rbf-kernel distance)` - with the distance function `distance`.

(book/parameters [{:name "`rbf-kernel`" :meaning "the radial function $\\varphi$" :values "a function of one double, e.g. from `rbf`"}
                  {:name "`distance`" :meaning "the distance $d$" :values "a function of two points (default: euclidean, `fastmath.vector/dist`)"}])

;; The Gaussian RBF $e^{-(r/s)^2}$ with the scale $s = \sqrt{2}$ is the Gaussian vector kernel
;; $e^{-d^2/(2\sigma^2)}$ with $\sigma = 1$:

(book/examples
 ((k/rbf->kernel (k/rbf :gaussian {:scale m/SQRT2})) [0 0] [1 1])
 ((k/kernel :gaussian) [0 0] [1 1]))

;; The manhattan distance gives $d = 2$ between the same points instead of $\sqrt{2}$:

((k/rbf->kernel (k/rbf :gaussian {:scale m/SQRT2}) v/dist-abs) [0 0] [1 1])

;; ## Combinators

(book/defined-functions "Combinators" '[sum product mult wmean scale exp])

;; Combinators build a new kernel from the values of other kernels, for example a covariance with a trend and a
;; periodic part. They take kernels, functions `(f x y)`, and return a kernel. The calls:
;;
;; * `(sum k1 k2 ...)` - $k_1(x, y) + k_2(x, y) + \dots$, one kernel or more,
;; * `(product k1 k2 ...)` and its alias `(mult k1 k2 ...)` - $k_1(x, y)\, k_2(x, y) \cdots$,
;; * `(wmean kernels)` and `(wmean kernels weights)` - $\sum_i w_i k_i(x, y) / \sum_i w_i$, all weights 1 by default,
;; * `(scale k factor)` - $c\, k(x, y)$,
;; * `(exp k)` and `(exp k t)` - $e^{t\, k(x, y)}$, $t = 1$ by default.
;;
;; The sum, the product, the weighted mean with non-negative weights, the scaling with $c \ge 0$ and the exponential
;; with $t \ge 0$ of positive definite kernels are positive definite.

(book/parameters [{:name "`k1`, `k2`, ..." :meaning "the kernels of `sum`, `product`, `mult`" :values "functions of two arguments returning a double, at least one"}
                  {:name "`kernels`" :meaning "the kernels of `wmean`" :values "a sequence of such functions, at least one"}
                  {:name "`weights`" :meaning "the weights $w_i$ of `wmean`" :values "finite numbers, one per kernel, non-zero sum (default: all 1)"}
                  {:name "`k`" :meaning "the kernel of `scale` and `exp`" :values "a function of two arguments returning a double"}
                  {:name "`factor`" :meaning "the multiplier $c$ of `scale`" :values "a double"}
                  {:name "`t`" :meaning "the multiplier inside the exponential of `exp`" :values "a double (default 1)"}])

;; The slices $k(x, 0)$ of a Gaussian, a periodic kernel and their combinations. The product is a locally periodic
;; kernel: periodic near 0, decaying further away.

(def gaussian-2 (k/kernel :gaussian {:sigma 2.0}))
(def periodic (k/kernel :periodic {:periodicity 1.5}))

(family-charts [["gaussian, periodic" [["gaussian" (slice gaussian-2)] ["periodic" (slice periodic)]]]
                ["sum, product" [["sum" (slice (k/sum gaussian-2 periodic))]
                                 ["product" (slice (k/product gaussian-2 periodic))]]]
                ["wmean, weights [1 3]" (slice (k/wmean [gaussian-2 periodic] [1 3]))]
                ["scale 0.5, exp with t = 2" [["scale" (slice (k/scale gaussian-2 0.5))]
                                             ["exp" (slice (k/exp gaussian-2 2.0))]]]]
               {:domain [-6 6] :columns 2 :x "$x$" :y "$k(x, 0)$"})

(book/examples
 ((k/sum gaussian-2 periodic) 1.0 0.0)
 ((k/product gaussian-2 periodic) 1.0 0.0)
 ((k/mult gaussian-2 periodic) 1.0 0.0)
 ((k/wmean [gaussian-2 periodic]) 1.0 0.0)
 ((k/wmean [gaussian-2 periodic] [1 3]) 1.0 0.0)
 ((k/scale gaussian-2 0.5) 1.0 0.0)
 ((k/exp gaussian-2) 1.0 0.0)
 ((k/exp gaussian-2 2.0) 1.0 0.0))

(book/warning "Checked arguments"
              "`sum`, `product` and `wmean` throw `ex-info` when an argument is not a function. `wmean` also throws when the numbers of kernels and weights differ, or the weights are not finite or sum to zero.")

(try (k/wmean [gaussian-2 periodic] [1 -1])
     (catch clojure.lang.ExceptionInfo e (ex-message e)))

;; ## Dot product kernels

;; Functions of the dot product $\langle x, y\rangle$, not of the distance. The polynomial kernel is the dot product
;; of all monomials up to degree $p$, so a linear method with it fits a polynomial:
;;
;; $$k(x, y) = \langle x, y\rangle \quad \texttt{:linear}$$
;; $$k(x, y) = (c + \alpha \langle x, y\rangle)^p \quad \texttt{:polynomial}$$
;; $$k(x, y) = \tanh(c + \alpha \langle x, y\rangle) \quad \texttt{:hyperbolic-tangent}$$

(book/parameters [{:name "`:alpha`" :meaning "the multiplier $\\alpha$ of the dot product" :values "a double, default 1"}
                  {:name "`:c`" :meaning "the shift $c$" :values "a double, default 0"}
                  {:name "`:p`" :meaning "the degree $p$ of `:polynomial`" :values "a double, default 2; positive definite for a positive integer"}])

;; The slices $k(x, 1)$:

(family-charts [["linear" (slice (k/kernel :linear) 1.0)]
                ["polynomial" [["p 2" (slice (k/kernel :polynomial) 1.0)]
                               ["p 3, c 1" (slice (k/kernel :polynomial {:p 3 :c 1}) 1.0)]
                               ["p 2, alpha 0.5" (slice (k/kernel :polynomial {:alpha 0.5}) 1.0)]]]
                ["hyperbolic tangent" [["alpha 1" (slice (k/kernel :hyperbolic-tangent) 1.0)]
                                       ["alpha 2, c -1" (slice (k/kernel :hyperbolic-tangent {:alpha 2 :c -1}) 1.0)]]]]
               {:domain [-2 2] :columns 3 :x "$x$" :y "$k(x, 1)$"})

(book/examples
 ((k/kernel :linear) [1 2] [3 4])
 ((k/kernel :polynomial {:alpha 0.5 :c 1 :p 2}) [1 2] [3 4])
 ((k/kernel :hyperbolic-tangent {:alpha 0.1 :c -1}) [1 2] [3 4]))

;; ## Decaying stationary kernels

;; Functions of the distance $d$ which decay from 1 at $d = 0$. They differ in the shape of the peak and in the tail.
;; The Gaussian gives very smooth functions, the exponential and the Laplacian rough ones, the Cauchy family heavy
;; tails:
;;
;; $$e^{-d^2/(2\sigma^2)} \quad \texttt{:gaussian}$$
;; $$e^{-d/(2\sigma^2)} \quad \texttt{:exponential}$$
;; $$e^{-d/\sigma} \quad \texttt{:laplacian}$$
;; $$\frac{1}{1 + (d/\sigma)^2} \quad \texttt{:cauchy}$$
;; $$\frac{c}{d^2 + c} \quad \texttt{:rational-quadratic}$$
;; $$\frac{1}{\sqrt{d^2 + c^2}} \quad \texttt{:inverse-multiquadratic}$$
;; $$\frac{1}{1 + d^p} \quad \texttt{:generalized-t-student}$$
;; $$\operatorname{sech}(a d) \quad \texttt{:hyperbolic-secant}$$
;; $$\left(1 + \left(2d\sqrt{2^{1/\omega} - 1}/\sigma\right)^2\right)^{-\omega} \quad \texttt{:pearson}$$

(book/parameters [{:name "`:sigma`" :meaning "the scale $\\sigma$; the full width at half maximum for `:pearson`" :values "a positive double, default 1"}
                  {:name "`:c`" :meaning "the shift $c$, a squared distance for `:rational-quadratic`, a distance for `:inverse-multiquadratic`" :values "a positive double, default 1"}
                  {:name "`:p`" :meaning "the exponent $p$ of `:generalized-t-student`" :values "a double, default 2"}
                  {:name "`:a`" :meaning "the scale $a$ of `:hyperbolic-secant`" :values "a positive double, default 1"}
                  {:name "`:omega`" :meaning "the tail $\\omega$ of `:pearson`: 1 is the Cauchy shape, large values approach the Gaussian" :values "a positive double, default 1"}])

;; The slices $k(x, 0)$, each family with a sweep of its parameters:

(family-charts [["gaussian" [["sigma 0.5" (slice (k/kernel :gaussian {:sigma 0.5}))]
                             ["sigma 1" (slice (k/kernel :gaussian))]
                             ["sigma 2" (slice (k/kernel :gaussian {:sigma 2}))]]]
                ["exponential" [["sigma 0.5" (slice (k/kernel :exponential {:sigma 0.5}))]
                                ["sigma 1" (slice (k/kernel :exponential))]
                                ["sigma 2" (slice (k/kernel :exponential {:sigma 2}))]]]
                ["laplacian" [["sigma 0.5" (slice (k/kernel :laplacian {:sigma 0.5}))]
                              ["sigma 1" (slice (k/kernel :laplacian))]
                              ["sigma 2" (slice (k/kernel :laplacian {:sigma 2}))]]]
                ["cauchy" [["sigma 0.5" (slice (k/kernel :cauchy {:sigma 0.5}))]
                           ["sigma 1" (slice (k/kernel :cauchy))]
                           ["sigma 2" (slice (k/kernel :cauchy {:sigma 2}))]]]
                ["rational quadratic" [["c 0.5" (slice (k/kernel :rational-quadratic {:c 0.5}))]
                                       ["c 1" (slice (k/kernel :rational-quadratic))]
                                       ["c 4" (slice (k/kernel :rational-quadratic {:c 4}))]]]
                ["inverse multiquadratic" [["c 0.5" (slice (k/kernel :inverse-multiquadratic {:c 0.5}))]
                                           ["c 1" (slice (k/kernel :inverse-multiquadratic))]
                                           ["c 2" (slice (k/kernel :inverse-multiquadratic {:c 2}))]]]
                ["generalized t-student" [["p 1" (slice (k/kernel :generalized-t-student {:p 1}))]
                                          ["p 2" (slice (k/kernel :generalized-t-student))]
                                          ["p 4" (slice (k/kernel :generalized-t-student {:p 4}))]]]
                ["hyperbolic secant" [["a 0.5" (slice (k/kernel :hyperbolic-secant {:a 0.5}))]
                                      ["a 1" (slice (k/kernel :hyperbolic-secant))]
                                      ["a 2" (slice (k/kernel :hyperbolic-secant {:a 2}))]]]
                ["pearson" [["omega 0.5" (slice (k/kernel :pearson {:omega 0.5}))]
                            ["omega 1" (slice (k/kernel :pearson))]
                            ["omega 10" (slice (k/kernel :pearson {:omega 10}))]
                            ["omega 1, sigma 2" (slice (k/kernel :pearson {:sigma 2}))]]]]
               {:domain [-4 4] :columns 3 :x "$x$" :y "$k(x, 0)$"})

;; The first value of each parameter gives the narrowest peak, except for `:inverse-multiquadratic`, whose peak value
;; $1/c$ falls with $c$.

(book/examples
 ((k/kernel :gaussian) [0 0] [1 0])
 ((k/kernel :exponential) [0 0] [1 0])
 ((k/kernel :laplacian) [0 0] [1 0])
 ((k/kernel :cauchy) [0 0] [1 0])
 ((k/kernel :rational-quadratic) [0 0] [1 0])
 ((k/kernel :inverse-multiquadratic) [0 0] [1 0])
 ((k/kernel :generalized-t-student) [0 0] [1 0])
 ((k/kernel :hyperbolic-secant) [0 0] [1 0])
 ((k/kernel :pearson) [0 0] [0.5 0]))

;; ## Matérn and geometric kernels

;; The Matérn kernels control the smoothness of a Gaussian process: its samples are $\lceil\nu\rceil - 1$ times
;; differentiable. With $\nu = $ `order`$/2$ and $u = 2\sqrt{\nu}\, d/\theta$:
;;
;; $$k(x, y) = \frac{2^{1-\nu}}{\Gamma(\nu)} u^\nu K_\nu(u) \quad \texttt{:matern}$$
;;
;; The presets `:matern-12`, `:matern-32` and `:matern-52` fix the order to 1, 3 and 5. The geometric kernels are
;; the volume of the intersection of two balls of radius $r$ in $n$ dimensions at the distance $d$, relative to the
;; volume of one ball: compactly supported, zero from $d = 2r$ on. The presets `:triangular`, `:circular` and
;; `:spherical` fix $n$ to 1, 2 and 3.

(book/parameters [{:name "`:order`" :meaning "twice the smoothness $\\nu$" :values "an odd positive integer, default 1"}
                  {:name "`:theta`" :meaning "the scale $\\theta$, $\\sqrt{2}$ times the length scale of scikit-learn" :values "a positive double, default 1"}
                  {:name "`:n`" :meaning "the dimension of the balls of `:geometric`" :values "an integer $\\ge 1$, required"}
                  {:name "`:r`" :meaning "the radius of the balls, the support is $2r$" :values "a positive double, default 1"}])

(family-charts [["matern" [["order 1" (slice (k/kernel :matern-12))]
                           ["order 3" (slice (k/kernel :matern-32))]
                           ["order 5" (slice (k/kernel :matern-52))]
                           ["order 5, theta 2" (slice (k/kernel :matern {:order 5 :theta 2}))]]]
                ["geometric" [["n 1 (triangular)" (slice (k/kernel :triangular))]
                              ["n 2 (circular)" (slice (k/kernel :circular))]
                              ["n 3 (spherical)" (slice (k/kernel :spherical))]
                              ["n 5, r 1.5" (slice (k/kernel :geometric {:n 5 :r 1.5}))]]]]
               {:domain [-3.5 3.5] :columns 2 :x "$x$" :y "$k(x, 0)$"})

(book/examples
 ((k/kernel :matern-32) [0 0] [1 0])
 ((k/kernel :matern {:order 3 :theta 2}) [0 0] [1 0])
 ((k/kernel :spherical) [0 0] [1 0])
 ((k/kernel :geometric {:n 3 :r 0.5}) [0 0] [1 0]))

;; ## Oscillating stationary kernels

;; Kernels with negative values or repeated peaks, for periodic data or a hole effect:
;;
;; $$e^{-2\sin^2(\pi d/P)/\sigma^2} \quad \texttt{:periodic}$$
;; $$\frac{\sigma}{d}\sin\frac{d}{\sigma} \quad \texttt{:wave}$$
;; $$J_{v+1}(\sigma d)\, d^{-n(v+1)} \quad \texttt{:bessel}$$
;; $$\left(\frac{J_\nu(\sigma d)\,(\sigma d)^{-\nu}}{1/(\Gamma(\nu+1) 2^\nu)}\right)^{\text{degree}} \quad \texttt{:bessel2}$$
;;
;; Here $\nu$ is the `:order` of `:bessel2`. `:bessel` is not normalised and is not positive definite in general,
;; `:bessel2` is the Bessel kernel of the R package kernlab.

(book/parameters [{:name "`:sigma`" :meaning "the scale $\\sigma$" :values "a positive double, default 1"}
                  {:name "`:periodicity`" :meaning "the period $P$ of `:periodic`" :values "a positive double, default 1"}
                  {:name "`:n`" :meaning "the exponent factor $n$ of `:bessel`" :values "a double, default 2"}
                  {:name "`:v`" :meaning "the order minus one $v$ of `:bessel`" :values "a double, default -1"}
                  {:name "`:order`" :meaning "the order $\\nu$ of `:bessel2`" :values "a double, default 0"}
                  {:name "`:degree`" :meaning "the exponent of `:bessel2`" :values "a double, default 1"}])

(family-charts [["periodic" [["sigma 1, P 1" (slice (k/kernel :periodic))]
                             ["sigma 0.5, P 1" (slice (k/kernel :periodic {:sigma 0.5}))]
                             ["sigma 1, P 2.5" (slice (k/kernel :periodic {:periodicity 2.5}))]]]
                ["wave" [["sigma 0.5" (slice (k/kernel :wave {:sigma 0.5}))]
                         ["sigma 1" (slice (k/kernel :wave))]]]
                ["bessel" [["default" (slice (k/kernel :bessel))]
                           ["v 0, n 1" (slice (k/kernel :bessel {:v 0 :n 1}))]
                           ["sigma 2" (slice (k/kernel :bessel {:sigma 2}))]]]
                ["bessel2" [["default" (slice (k/kernel :bessel2))]
                            ["order 1" (slice (k/kernel :bessel2 {:order 1}))]
                            ["degree 2" (slice (k/kernel :bessel2 {:degree 2}))]
                            ["sigma 2" (slice (k/kernel :bessel2 {:sigma 2}))]]]]
               {:domain [-6 6] :columns 2 :x "$x$" :y "$k(x, 0)$"})

(book/examples
 ((k/kernel :periodic) [0] [1.0])
 ((k/kernel :periodic) [0] [0.5])
 ((k/kernel :wave) [0] [m/PI])
 ((k/kernel :bessel) [0] [1.0])
 ((k/kernel :bessel2) [0] [1.0]))

;; ## Conditionally positive definite kernels

;; Growing functions of the distance, negated so that they are conditionally positive definite. They need a constant
;; term in the model (for example ordinary kriging or an intercept):
;;
;; $$-d^p \quad \texttt{:power}$$
;; $$-\log(1 + d^p) \quad \texttt{:log}$$
;; $$\sqrt{d^2 + c^2} \quad \texttt{:multiquadratic}$$
;;
;; `:multiquadratic` keeps the positive sign: its negation is the conditionally positive definite kernel.

(book/parameters [{:name "`:p`" :meaning "the exponent $p$, conditionally positive definite for $0 < p \\le 2$" :values "a double, default 2"}
                  {:name "`:c`" :meaning "the shift $c$ of `:multiquadratic`, a distance" :values "a double, default 1"}])

(family-charts [["power" [["p 0.5" (slice (k/kernel :power {:p 0.5}))]
                          ["p 1" (slice (k/kernel :power {:p 1}))]
                          ["p 2" (slice (k/kernel :power))]]]
                ["log" [["p 1" (slice (k/kernel :log {:p 1}))]
                        ["p 2" (slice (k/kernel :log))]]]
                ["multiquadratic" [["c 0.5" (slice (k/kernel :multiquadratic {:c 0.5}))]
                                   ["c 1" (slice (k/kernel :multiquadratic))]]]]
               {:domain [-3 3] :columns 3 :x "$x$" :y "$k(x, 0)$"})

(book/examples
 ((k/kernel :power) [0 0] [1 1])
 ((k/kernel :log) [0 0] [1 1])
 ((k/kernel :multiquadratic) [0 0] [1 1]))

;; ## Componentwise kernels

;; Sums or products over the coordinates $x_i$, $y_i$, for data whose coordinates are separate features:
;;
;; $$\sum_i \left(e^{-\sigma (x_i^k - y_i^k)^2}\right)^d \quad \texttt{:anova}$$
;; $$\prod_i B_{2n+1}(x_i - y_i) \quad \texttt{:b-spline}$$
;; $$\prod_i \frac{\sin((n + \tfrac{1}{2})\delta_i)}{2\sin(\delta_i/2)},\ \delta_i = x_i - y_i \quad \texttt{:dirichlet}$$
;; $$\prod_i \left(1 + x_i y_i + x_i y_i \min - \tfrac{x_i + y_i}{2}\min^2 + \tfrac{\min^3}{3}\right),\ \min = \min(x_i, y_i) \quad \texttt{:spline}$$
;;
;; $B_{2n+1}$ is the centred cardinal B-spline of degree $2n + 1$. `:spline` expects non-negative coordinates.

(book/parameters [{:name "`:sigma`" :meaning "the multiplier $\\sigma$ of `:anova`" :values "a double, default 1"}
                  {:name "`:k`" :meaning "the power of the coordinates of `:anova`" :values "a double, default 1"}
                  {:name "`:d`" :meaning "the power of the terms of `:anova`" :values "a double, default 1"}
                  {:name "`:n`" :meaning "the degree parameter of `:b-spline` (degree $2n+1$), the order of `:dirichlet`" :values "a double, default 2 (`:b-spline`), 1 (`:dirichlet`)"}])

(family-charts [["anova" [["default" (slice (k/kernel :anova) 1.0)]
                          ["sigma 3" (slice (k/kernel :anova {:sigma 3}) 1.0)]
                          ["k 2" (slice (k/kernel :anova {:k 2}) 1.0)]
                          ["d 3" (slice (k/kernel :anova {:d 3}) 1.0)]]]
                ["b-spline" [["n 0" (slice (k/kernel :b-spline {:n 0}))]
                             ["n 1" (slice (k/kernel :b-spline {:n 1}))]
                             ["n 2" (slice (k/kernel :b-spline))]]]
                ["dirichlet" [["n 1" (slice (k/kernel :dirichlet))]
                              ["n 3" (slice (k/kernel :dirichlet {:n 3}))]]]
                ["spline" (slice (k/kernel :spline) 1.0)]]
               {:domain [0 4] :columns 2 :x "$x$" :y "$k(x, y)$"})

;; The charts show $k(x, 1)$ for `:anova` and `:spline` and $k(x, 0)$ for the others.

(book/examples
 ((k/kernel :anova) [1 2] [1 3])
 ((k/kernel :b-spline) [1 2] [1 3])
 ((k/kernel :dirichlet) [1 2] [1 3])
 ((k/kernel :spline) [1 2] [1 3]))

;; ## Histogram kernels

;; Similarities of non-negative vectors, for example histograms or bags of words:
;;
;; $$\sum_i \frac{2 x_i y_i}{x_i + y_i} \quad \texttt{:chi-square}$$
;; $$1 - \sum_i \frac{(x_i - y_i)^2}{(x_i + y_i)/2} \quad \texttt{:chi-square2}$$
;; $$\sum_i \min(x_i, y_i) \quad \texttt{:histogram}$$
;; $$\sum_i \min(|x_i|^p, |y_i|^p) \quad \texttt{:generalized-histogram}$$
;; $$\sum_i \sqrt{x_i y_i} \quad \texttt{:hellinger}$$
;;
;; A component with $x_i + y_i = 0$ adds 0 to the chi-square kernels.

(book/parameters [{:name "`:p`" :meaning "the exponent $p$ of `:generalized-histogram`" :values "a positive double, default 2"}])

(family-charts [["chi-square" (slice (k/kernel :chi-square) 1.0)]
                ["chi-square2" (slice (k/kernel :chi-square2) 1.0)]
                ["histogram" (slice (k/kernel :histogram) 1.0)]
                ["generalized histogram" [["p 0.5" (slice (k/kernel :generalized-histogram {:p 0.5}) 1.0)]
                                          ["p 2" (slice (k/kernel :generalized-histogram) 1.0)]]]
                ["hellinger" (slice (k/kernel :hellinger) 1.0)]]
               {:domain [0 3] :columns 3 :x "$x$" :y "$k(x, 1)$"})

(def histogram-a [3 0 5 2])
(def histogram-b [2 1 4 2])

(book/examples
 ((k/kernel :chi-square) histogram-a histogram-b)
 ((k/kernel :chi-square2) histogram-a histogram-b)
 ((k/kernel :histogram) histogram-a histogram-b)
 ((k/kernel :generalized-histogram {:p 0.5}) histogram-a histogram-b)
 ((k/kernel :hellinger) histogram-a histogram-b))

;; ## Gaussian process priors

;; A positive definite stationary kernel is the covariance of a Gaussian process: the functions it draws show what
;; the kernel assumes about the data (smoothness, scale, periodicity). The
;; [Gaussian processes](interpolation.gp.html) page of the Interpolation part fits them to data.
;;
;; `fastmath.interpolation.gp/prior-samples` draws them: a model of `gp/gaussian-process` carries the kernel, the
;; training data do not take part in the prior. The procedure:
;;
;; 1. Create a model with the kernel, here from one dummy point.
;; 2. Choose the points.
;; 3. Draw samples with a seeded generator.

(def grid (vec (m/slice-range 0.0 10.0 120)))

(defn prior-model [kernel] (gp/gaussian-process [0.0] [0.0] {:kernel kernel}))

(defn prior-curves [kernel]
  (let [rng (r/rng :mersenne 3)
        model (prior-model kernel)]
    (vec (for [i (range 3)]
           [(str "sample " (inc i)) (interp/linear grid (gp/prior-samples model grid rng))]))))

;; The samples of each kernel as curves (linear between the 120 points):

(charts/panels (for [[label kernel] [["gaussian" (k/kernel :gaussian)]
                                     ["exponential" (k/kernel :exponential {:sigma 1.5})]
                                     ["matern-32" (k/kernel :matern-32 {:theta 2})]
                                     ["matern-52" (k/kernel :matern-52 {:theta 2})]
                                     ["rational quadratic" (k/kernel :rational-quadratic)]
                                     ["periodic, P 3" (k/kernel :periodic {:periodicity 3})]
                                     ["triangular" (k/kernel :triangular)]
                                     ["product: periodic × gaussian 4" (k/product (k/kernel :periodic {:periodicity 3})
                                                                                 (k/kernel :gaussian {:sigma 4}))]
                                     ["sum: linear × 0.05 + gaussian" (k/sum (k/scale (k/kernel :linear) 0.05)
                                                                            (k/kernel :gaussian))]]]
                 [label (prior-curves kernel)])
               {:domain [0 10] :columns 3 :x "$x$" :y "$f(x)$" :title "Prior samples of nine kernels"})

;; The Gaussian samples are smooth, the exponential ones rough. The Matérn orders lie between. The last two charts
;; use the [combinators](#combinators): a locally periodic kernel and a linear trend plus a smooth deviation.

(book/examples
 (gp/prior-samples (prior-model (k/kernel :matern-32)) [0.0 0.5 1.0] (r/rng :mersenne 1)))

;; ## Using a vector kernel

;; Functions of fastmath which take a vector kernel:
;;
;; * `fastmath.interpolation/gp` and `fastmath.interpolation.gp/gaussian-process` - Gaussian process regression,
;;   the kernel is the covariance (`:kernel`), see [Gaussian processes](interpolation.gp.html).
;; * `fastmath.optimization/bayesian-optimization` - the Gaussian process of the surrogate model, `:kernel` is a
;;   kernel or a keyword of `kernel` (default `:matern-52`).
;; * `fastmath.signal/kernel-smoothing-filter` - a Nadaraya-Watson smoother of evenly spaced samples, with the
;;   weights $k(0, i\,\text{step})$.
;;
;; The [use case](#use-cases) below writes kernel regressions by hand.

(def xs [0.0 1.0 2.0 3.0 4.0])
(def ys [0.0 0.8 0.9 0.1 -0.7])

(book/examples
 ((interp/gp xs ys (k/kernel :matern-52)) 1.5)
 (gp/predict (gp/gaussian-process xs ys {:kernel (k/kernel :matern-52) :noise 0.01}) 1.5 true)
 ((sig/kernel-smoothing-filter (k/kernel :gaussian) 5) [0.0 0.0 1.0 0.0 0.0]))

;; ## Comparison

;; The Gram matrices of all registered kernels on 40 random points of the square $[0, 3]^2$. A negative eigenvalue
;; shows that the kernel is not positive definite on these points. The kernels need no parameters except
;; `:geometric` (here $n = 3$).

(def points (let [rng (r/rng :mersenne 9)] (vec (repeatedly 40 (fn [] [(r/drandom rng 0 3) (r/drandom rng 0 3)])))))

;; The points over the Gaussian kernel centred at the first of them:

(charts/field (fn [p] ((k/kernel :gaussian) p (first points))) {:domain {:x [0 3] :y [0 3]} :points points
                                                                 :value "$k(x, x_1)$" :x "$x_1$" :y "$x_2$"
                                                                 :title "The 40 points over a Gaussian kernel"})

(defn gram [kernel xs]
  (mat/rows->RealMatrix (for [x xs] (for [y xs] (kernel x y)))))

(defn eigenvalue-range [kernel xs]
  (let [es (sort (map first (mat/eigenvalues (gram kernel xs))))]
    [(first es) (last es)]))

;; Four of the Gram matrices, the rows and columns in the order of the points, each with its own colour scale:

(charts/arrange (for [nm [:gaussian :laplacian :hyperbolic-tangent :power]]
                  (charts/field (let [rows (mapv (fn [x] (mapv (fn [y] ((k/kernel nm) x y)) points)) points)
                                      idx (vec (range 40))]
                                  {:xs idx :ys idx :vss rows})
                                {:title (name nm) :value "$K_{ij}$" :x "$i$" :y "$j$"}))
                {:columns 2 :height 800})

;; The class of the smallest eigenvalue $\lambda_{\min}$ relative to the largest $\lambda_{\max}$:
;;
;; * **negative** - below $-10^{-10} \lambda_{\max}$, the kernel is not positive definite on these points,
;; * **rounding** - negative, but of the order of the rounding error of the eigenvalues,
;; * **positive** - the kernel is positive definite on these points; a small value means an ill-conditioned matrix.
;;
;; Kernels with equal matrices under the default parameters share a row: the presets, `:cauchy`,
;; `:rational-quadratic` and `:generalized-t-student` ($1/(1 + d^2)$ by default), `:bessel` and `:bessel2`
;; ($J_0(d)$ by default).

(def eigenvalues
  (->> (:vector k/kernel-list)
       (map (fn [nm] [nm (eigenvalue-range (if (= nm :geometric) (k/kernel nm {:n 3}) (k/kernel nm)) points)]))
       (group-by second)
       (map (fn [[[lo hi] entries]]
              {:names (str/join ", " (map (comp name first) entries))
               :lo lo :hi hi
               :class (cond (< lo (* -1.0e-10 (m/abs hi))) "negative"
                            (neg? lo) "rounding"
                            :else "positive")}))
       (sort-by :lo)))

(charts/error-dots (for [{:keys [names lo hi class]} eigenvalues] [names {class (/ (m/abs lo) hi)}])
                   {:title "Smallest eigenvalue of the Gram matrix" :x "$|\\lambda_{\\min}| / \\lambda_{\\max}$ (log scale)"})

(book/table ["kernels" "smallest eigenvalue" "largest eigenvalue" "class"]
            (for [{:keys [names lo hi class]} eigenvalues]
              [names (format "%.3e" lo) (format "%.3e" hi) class]))

;; The periodic kernel is in the class negative: with the euclidean distance it is positive definite in 1D only, these
;; points are in 2D. The rows of the class rounding are singular or nearly singular matrices, for example the linear
;; kernel has rank 2 in the plane and the polynomial kernel ($p = 2$, $c = 0$) rank 3.

;; ## Use cases

;; #### Kernel regression

;; Three regressions smooth noisy data with one kernel, the Gaussian with $\sigma = 2$ ms. Each estimate is a weighted
;; sum of the observations:
;;
;; * **Nadaraya-Watson** - the mean of the observations $y_i$ weighted by $k(x, x_i)$,
;;   $$\hat f(x) = \frac{\sum_i k(x, x_i)\, y_i}{\sum_i k(x, x_i)}$$
;; * **Kernel ridge regression** - a linear model in the space of the kernel with the penalty $\lambda$,
;;   $$\hat f(x) = \sum_i \alpha_i k(x, x_i), \qquad (K + \lambda I)\alpha = y$$
;; * **Gaussian process** - the posterior mean of a zero mean process with the covariance $s\,k$ and the noise variance
;;   $\sigma^2$ is the formula of kernel ridge regression with $\lambda = \sigma^2 / s$; the process adds the posterior
;;   standard deviation, in the units of the data when the signal variance $s$ (`:kscale`) matches them.
;;
;; The procedure:
;;
;; 1. Take the data, the head accelerations of a simulated motorcycle crash.
;; 2. Create the kernel.
;; 3. Write the two estimators and fit the Gaussian process.
;; 4. Compare them.
;;
;; The data:

(def mcycle (data/dataset :mcycle))

(data/data-table mcycle)

(data/source-note :mcycle)

(def times (mapv :times mcycle))
(def accel (mapv :accel mcycle))

;; The kernel:

(def kernel (k/kernel :gaussian {:sigma 2.0}))

;; The Nadaraya-Watson estimator:

(defn nadaraya-watson [xs ys]
  (fn [x]
    (let [ws (map (fn [xi] (kernel x xi)) xs)]
      (/ (reduce + (map * ws ys)) (reduce + ws)))))

;; Kernel ridge regression, the weights $\alpha$ from the regularised Gram matrix:

(defn ridge-fit [lambda]
  (let [K (mat/rows->RealMatrix (for [[i x] (map-indexed vector times)]
                                  (for [[j y] (map-indexed vector times)]
                                    (+ (kernel x y) (if (== i j) lambda 0.0)))))
        alpha (v/vec->seq (mat/solve K (v/vec->RealVector accel)))]
    (fn [x] (reduce + (map (fn [a xi] (* a (kernel x xi))) alpha times)))))

;; The Gaussian process with the signal variance $s$ of the data and the noise variance $\sigma^2 = 10 s$, so
;; $\lambda = 10$:

(def signal-variance (stats/variance accel))

signal-variance

(def gp-10 (gp/gaussian-process times accel {:kernel kernel :kscale signal-variance :noise (* 10.0 signal-variance)}))

;; Nadaraya-Watson against kernel ridge regression with two penalties. The small penalty follows the noise, the
;; large one shrinks the fit towards 0 where the data are sparse (the zero mean of the model); Nadaraya-Watson is a
;; local mean and does not shrink:

(charts/functions [["Nadaraya-Watson" (nadaraya-watson times accel)]
                   ["ridge, lambda 0.1" (ridge-fit 0.1)]
                   ["ridge, lambda 10" (ridge-fit 10.0)]]
                  {:domain [2 58] :points (map vector times accel) :x "time (ms)" :y "acceleration (g)"
                   :title "Kernel regressions of the motorcycle data"})

;; The Gaussian process with the 95% band of its mean:

(charts/band [["GP mean, lambda 10" (fn [x] (gp/predict gp-10 x))
               (fn [x] (let [[mu sd] (gp/predict gp-10 x true)] [(- mu (* 1.96 sd)) (+ mu (* 1.96 sd))]))]]
             {:domain [2 58] :points (map vector times accel) :x "time (ms)" :y "acceleration (g)"
              :title "Gaussian process with the 95% band of the mean"})

;; The band is narrowest around 20 ms, where the data are densest, and widest at the ends of the range. The ridge fit
;; and the Gaussian process mean agree to rounding at 20 ms:

((ridge-fit 10.0) 20.0)

(gp/predict gp-10 20.0)

;; Nadaraya-Watson at 20 ms:

((nadaraya-watson times accel) 20.0)

;; ## Reference

(reference/reference)
