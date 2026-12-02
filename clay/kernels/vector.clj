^:kindly/hide-code
(ns kernels.vector
  (:require [fastmath.kernel :as k]
            [fastmath.core :as m]
            [fastmath.vector :as v]
            [fastmath.matrix :as mat]
            [fastmath.random :as r]
            [fastmath.interpolation :as interp]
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

(require '[fastmath.kernel :as k])

^:kindly/hide-code
(defn- slice
  "The slice k(x, y0) of a kernel as a function of x."
  ([kernel] (slice kernel 0.0))
  ([kernel y0] (fn [x] (kernel x y0))))

;; ## Creating a vector kernel

(book/defined-functions "Creating a vector kernel" '[kernel])

;; `kernel` returns the kernel of a family chosen by a keyword, a function of two points. The points are numbers or
;; sequences of numbers of one length.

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
                     {:domain {:x [-2 2] :y [-2 2]} :columns 2 :value "$k(x, 0)$"})

(book/examples
 ((k/kernel :laplacian) [0 0] [1 1])
 ((k/kernel :laplacian {:distance v/dist-abs}) [0 0] [1 1]))

;; #### Definiteness

;; A kernel is positive definite when every Gram matrix $K_{ij} = k(x_i, x_j)$ has non-negative eigenvalues. Gaussian
;; processes and most kernel methods need it. A conditionally positive definite kernel has this property only for
;; coefficients which sum to zero, so it needs a constant term in the model.

(book/table ["class" "kernels"]
            [["positive definite" "`:linear`, `:polynomial` (integer $p$, $\\alpha, c \\ge 0$), `:gaussian`, `:exponential`, `:laplacian`, `:cauchy`, `:rational-quadratic`, `:inverse-multiquadratic`, `:pearson`, `:matern`, `:generalized-t-student` ($0 < p \\le 2$), `:spline`, `:b-spline`, `:anova`, `:chi-square`, `:histogram`, `:generalized-histogram`, `:hellinger`"]
             ["positive definite in low dimensions" "`:geometric` ($\\le n$), `:wave` ($\\le 3$), `:periodic`, `:hyperbolic-secant` (1D), `:dirichlet` (integer $n$)"]
             ["conditionally positive definite" "`:power`, `:log` ($0 < p \\le 2$), `:chi-square2`, the negated `:multiquadratic`"]
             ["not positive definite" "`:hyperbolic-tangent`, `:bessel` in general"]])

;; All registered names:

(:vector k/kernel-list)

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

(charts/panels [["linear" (slice (k/kernel :linear) 1.0)]
                ["polynomial" [["p 2" (slice (k/kernel :polynomial) 1.0)]
                               ["p 3, c 1" (slice (k/kernel :polynomial {:p 3 :c 1}) 1.0)]
                               ["p 2, alpha 0.5" (slice (k/kernel :polynomial {:alpha 0.5}) 1.0)]]]
                ["hyperbolic tangent" [["alpha 1" (slice (k/kernel :hyperbolic-tangent) 1.0)]
                                       ["alpha 2, c -1" (slice (k/kernel :hyperbolic-tangent {:alpha 2 :c -1}) 1.0)]]]]
               {:domain [-2 2] :columns 3 :free-y? true :x "$x$" :y "$k(x, 1)$"})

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

(charts/panels [["gaussian" [["sigma 0.5" (slice (k/kernel :gaussian {:sigma 0.5}))]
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
               {:domain [-4 4] :columns 3 :x "$x$" :y "$k(x, 0)$" :legend? false})

;; The curves of a facet follow the order of the parameter values in the formulas above: the first value is the
;; narrowest peak except for `:inverse-multiquadratic`, whose peak value $1/c$ falls with $c$.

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

(charts/panels [["matern" [["order 1" (slice (k/kernel :matern-12))]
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

(charts/panels [["periodic" [["sigma 1, P 1" (slice (k/kernel :periodic))]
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
               {:domain [-6 6] :columns 2 :free-y? true :x "$x$" :y "$k(x, 0)$"})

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

(charts/panels [["power" [["p 0.5" (slice (k/kernel :power {:p 0.5}))]
                          ["p 1" (slice (k/kernel :power {:p 1}))]
                          ["p 2" (slice (k/kernel :power))]]]
                ["log" [["p 1" (slice (k/kernel :log {:p 1}))]
                        ["p 2" (slice (k/kernel :log))]]]
                ["multiquadratic" [["c 0.5" (slice (k/kernel :multiquadratic {:c 0.5}))]
                                   ["c 1" (slice (k/kernel :multiquadratic))]]]]
               {:domain [-3 3] :columns 3 :free-y? true :x "$x$" :y "$k(x, 0)$"})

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

(charts/panels [["anova" [["default" (slice (k/kernel :anova) 1.0)]
                          ["sigma 3" (slice (k/kernel :anova {:sigma 3}) 1.0)]
                          ["k 2" (slice (k/kernel :anova {:k 2}) 1.0)]
                          ["d 3" (slice (k/kernel :anova {:d 3}) 1.0)]]]
                ["b-spline" [["n 0" (slice (k/kernel :b-spline {:n 0}))]
                             ["n 1" (slice (k/kernel :b-spline {:n 1}))]
                             ["n 2" (slice (k/kernel :b-spline))]]]
                ["dirichlet" [["n 1" (slice (k/kernel :dirichlet))]
                              ["n 3" (slice (k/kernel :dirichlet {:n 3}))]]]
                ["spline" (slice (k/kernel :spline) 1.0)]]
               {:domain [0 4] :columns 2 :free-y? true :x "$x$" :y "$k(x, y)$"})

;; The facets show $k(x, 1)$ for `:anova` and `:spline` and $k(x, 0)$ for the others.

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

(charts/panels [["chi-square" (slice (k/kernel :chi-square) 1.0)]
                ["chi-square2" (slice (k/kernel :chi-square2) 1.0)]
                ["histogram" (slice (k/kernel :histogram) 1.0)]
                ["generalized histogram" [["p 0.5" (slice (k/kernel :generalized-histogram {:p 0.5}) 1.0)]
                                          ["p 2" (slice (k/kernel :generalized-histogram) 1.0)]]]
                ["hellinger" (slice (k/kernel :hellinger) 1.0)]]
               {:domain [0 3] :columns 3 :free-y? true :x "$x$" :y "$k(x, 1)$"})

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
;; the kernel assumes about the data (smoothness, scale, periodicity). The *Gaussian processes* page of the
;; Interpolation part fits them to data. A sample at the points $x_1, \dots, x_n$ is
;;
;; $$f = L z, \qquad L L^T = K + \varepsilon I, \qquad z \sim N(0, I)$$
;;
;; with the Gram matrix $K$ and a small $\varepsilon$ for the rounding errors. The procedure:
;;
;; 1. Choose the points.
;; 2. Build the Gram matrix of the kernel and its Cholesky factor $L$.
;; 3. Multiply $L$ by vectors of standard normal numbers, the same vectors for every kernel.

(def grid (vec (m/slice-range 0.0 10.0 120)))

(def normal-vectors (let [rng (r/rng :mersenne 3)]
                      (vec (repeatedly 3 (fn [] (vec (repeatedly (count grid) #(r/grandom rng))))))))

(defn prior-samples [kernel]
  (let [K (mat/rows->RealMatrix (for [x grid] (for [y grid] (+ (kernel x y) (if (== x y) 1.0e-8 0.0)))))
        L (mat/decomposition-component (mat/cholesky-decomposition K) :L)]
    (mapv (fn [z] (seq (mat/mulv L (double-array z)))) normal-vectors)))

;; The samples of a kernel as curves (linear between the 120 points):

^:kindly/hide-code
(defn- sample-curves [kernel]
  (vec (map-indexed (fn [i ys] [(str "sample " (inc i)) (interp/linear grid ys)]) (prior-samples kernel))))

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
                 [label (sample-curves kernel)])
               {:domain [0 10] :columns 3 :x "$x$" :y "$f(x)$"})

;; The Gaussian samples are smooth, the exponential ones rough. The Matérn orders lie between. The last two facets use
;; the combinators of the *Overview*: a locally periodic kernel and a linear trend plus a smooth deviation.

;; ## Comparison

;; The Gram matrices of all registered kernels on 40 random points of the square $[0, 3]^2$. A negative eigenvalue
;; shows that the kernel is not positive definite on these points; the table lists the smallest and the largest
;; eigenvalue. The kernels need no parameters except `:geometric` (here $n = 3$).

(def points (let [rng (r/rng :mersenne 9)] (vec (repeatedly 40 (fn [] [(r/drandom rng 0 3) (r/drandom rng 0 3)])))))

;; The points over the Gaussian kernel centred at the first of them:

(charts/field (fn [p] ((k/kernel :gaussian) p (first points))) {:domain {:x [0 3] :y [0 3]} :points points
                                                                 :value "$k(x, x_1)$"})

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

(book/table ["kernel" "smallest eigenvalue" "largest eigenvalue" "negative eigenvalue"]
            (->> (:vector k/kernel-list)
                 (map (fn [nm] (let [kernel (if (= nm :geometric) (k/kernel nm {:n 3}) (k/kernel nm))
                                     [lo hi] (eigenvalue-range kernel points)]
                                 [(str "`" nm "`") lo hi])))
                 (sort-by second)
                 (map (fn [[nm lo hi]] [nm (format "%.3e" lo) (format "%.3e" hi)
                                        (if (< lo (* -1.0e-10 (m/abs hi))) "yes" "")]))))

;; A positive definite kernel can still give tiny negative eigenvalues of the order of the rounding error, these are
;; not marked.

;; ## Use cases

;; #### Kernel ridge regression

;; Kernel ridge regression fits a smooth function to noisy data: a linear model in the space of the kernel, with a
;; penalty $\lambda$ on the norm. The fitted function is
;;
;; $$\hat f(x) = \sum_i \alpha_i k(x, x_i), \qquad (K + \lambda I)\alpha = y$$
;;
;; The procedure:
;;
;; 1. Take the data.
;; 2. Build the Gram matrix of a kernel and add $\lambda$ to the diagonal.
;; 3. Solve for the weights $\alpha$.
;; 4. Evaluate $\hat f$.
;;
;; The data, the motorcycle crash accelerations:

(def mcycle (data/dataset :mcycle))

(data/data-table mcycle)

(data/source-note :mcycle)

(def times (mapv :times mcycle))
(def accel (mapv :accel mcycle))

;; The regularised Gram matrix of a Gaussian kernel with $\sigma = 2$ ms:

(def kernel (k/kernel :gaussian {:sigma 2.0}))

(defn regularised-gram [lambda]
  (mat/rows->RealMatrix (for [[i x] (map-indexed vector times)]
                          (for [[j y] (map-indexed vector times)]
                            (+ (kernel x y) (if (== i j) lambda 0.0))))))

;; The weights and the fitted function, for two penalties:

(defn ridge-fit [lambda]
  (let [alpha (v/vec->seq (mat/solve (regularised-gram lambda) (v/vec->RealVector accel)))]
    (fn [x] (reduce + (map (fn [a xi] (* a (kernel x xi))) alpha times)))))

(charts/functions [["lambda 0.1" (ridge-fit 0.1)] ["lambda 10" (ridge-fit 10.0)]]
                  {:domain [2 58] :points (map vector times accel) :x "time (ms)" :y "acceleration (g)"})

;; The small penalty follows the noise, the large one shrinks the fit towards 0 where the data are sparse. At 20 ms:

((ridge-fit 0.1) 20.0)

((ridge-fit 10.0) 20.0)

;; ## Reference

(reference/reference)
