^:kindly/hide-code
(ns calculus.derivatives
  (:require [fastmath.calculus :as calc]
            [fastmath.calculus.autodiff :as ad]
            [fastmath.core :as m]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.calculus)

;; # Derivatives {.unnumbered}

;; Numerical derivatives of functions known only through their values, for example a simulation, an integral or an
;; interpolated curve: slopes and sensitivities, gradients for optimisation, Jacobians for systems of equations,
;; Hessians for curvature. Each constructor returns a function of the point. The page covers:
;;
;; * **Finite differences**: `derivative` of any order and accuracy, `f'`, `f''`, `f'''`, the choice of the step.
;; * **Richardson extrapolation**: `extrapolate` of any approximation $g(x, h)$ to $h \to 0$, with `fx->gx+h` and
;;   `fx->gx-h` for one-sided limits; derivatives, series, limits.
;; * **Several variables**: `gradient`, `jacobian`, `hessian`, `hessian-diagonal`, `laplacian`.
;; * **Divided differences**: `divided`, `divided-all`, Newton's form, Hermite interpolation.
;; * **Comparison** of the stencils with [Automatic differentiation](calculus.autodiff.html), and **Use cases**.
;;
;; When the function can be written with the operations of `fastmath.calculus.autodiff`,
;; [Automatic differentiation](calculus.autodiff.html) gives exact derivatives instead.

(require '[fastmath.calculus :as calc])

;; The examples use $f(x) = x \sin x$ with the derivatives
;;
;; $$f' = \sin x + x\cos x, \qquad f'' = 2\cos x - x\sin x, \qquad f''' = -3\sin x - x\cos x$$

(defn xsinx [x] (* x (m/sin x)))

(def xsinx-derivatives
  [(fn [x] (+ (m/sin x) (* x (m/cos x))))
   (fn [x] (- (* 2.0 (m/cos x)) (* x (m/sin x))))
   (fn [x] (- (* -3.0 (m/sin x)) (* x (m/cos x))))])

;; ## Finite differences

(book/defined-functions "Finite differences" '[derivative f' f'' f'''])

;; `derivative` returns the $n$-th derivative of a function of one variable, computed from its values near the point.
;; A finite difference is a weighted sum of values on a stencil of points $x + k h$:
;;
;; $$f^{(n)}(x) \approx \frac{1}{h^n} \sum_{k} c_k\, f(x + k h)$$
;;
;; The weights $c_k$ come from Fornberg's algorithm for the order of accuracy `:acc`: the error falls like $h^{acc}$.
;; The stencils:
;;
;; * `:central` is symmetric, $k = -p, \dots, p$,
;; * `:forward` uses $k \ge 0$, for a function defined only right of the point,
;; * `:backward` uses $k \le 0$.
;;
;; For example the central differences of accuracy 2:
;;
;; $$f'(x) \approx \frac{f(x+h) - f(x-h)}{2h}$$
;;
;; $$f''(x) \approx \frac{f(x+h) - 2f(x) + f(x-h)}{h^2}$$
;;
;; The error has two parts. The truncation error falls like $h^{acc}$, the rounding error of the values grows like
;; $\epsilon/h^n$ ($\epsilon$ - the machine epsilon). The default step balances both:
;;
;; $$h = \epsilon^{1/(n + acc)} \max(1, |x|/10)$$
;;
;; The calls:
;;
;; * `(derivative f)`, `(derivative f n)`, `(derivative f n options)` return the function `d` of the $n$-th derivative:
;;   `(d x)` with the step of the options, `(d x h)` with the absolute step `h` (not positive: automatic).
;; * `(f' f)`, `(f'' f)`, `(f''' f)` are `derivative` of the orders 1 to 3 with the default options.

(book/parameters [{:name "`f`" :meaning "the function" :values "a function of a double returning a double"}
                  {:name "`n`" :meaning "the order of the derivative" :values "integer $\\ge 0$, default 1; 0 returns `f`"}
                  {:name "`:acc`" :meaning "order of accuracy" :values "integer $\\ge 1$, default 2; an odd value is raised to the next even one for `:central`"}
                  {:name "`:h`" :meaning "the step" :values "number $\\ge 0$, default 0 (automatic)"}
                  {:name "`:method`" :meaning "the stencil" :values "`:central` (default) - symmetric, $k = -p, \\dots, p$; `:forward` - $k \\ge 0$, right of the point; `:backward` - $k \\le 0$, left of the point"}
                  {:name "`:extrapolate?`" :meaning "Richardson extrapolation of the difference to $h \\to 0$ (see [Richardson extrapolation](#richardson-extrapolation))" :values "`false` (default), `true`, or a map of options of `extrapolate`"}])

(book/examples
 ((calc/derivative xsinx) 1.0)
 ((calc/derivative xsinx 1 {:acc 4}) 1.0)
 ((calc/derivative xsinx 1 {:method :forward}) 1.0)
 ((calc/derivative xsinx 1 {:method :backward :acc 3}) 1.0)
 ((calc/derivative xsinx 1 {:h 0.1}) 1.0)
 ((calc/derivative xsinx 1) 1.0 0.1)
 ((calc/derivative xsinx 1 {:extrapolate? true}) 1.0)
 ((calc/f' xsinx) 1.0)
 ((calc/f'' xsinx) 1.0)
 ((calc/f''' xsinx) 1.0)
 ((first xsinx-derivatives) 1.0))

;; #### The error of the defaults

;; The absolute errors of the first three derivatives of $x \sin x$ with the default options. Each order loses two to
;; three digits:

(charts/error-chart (vec (for [n [1 2 3]]
                           [(str "order " n) (calc/derivative xsinx n) (nth xsinx-derivatives (dec n))]))
                    {:domain [-6.0 6.0] :x "$x$" :title "Errors of the default derivatives of x sin x"})

;; #### The step

;; The error of the first derivative of $e^x$ at $x = 1$ against the step $h$:
;;
;; * on the right the truncation error, proportional to $h^{acc}$ (the slope of the line is the accuracy),
;; * on the left the rounding error, proportional to $\epsilon/h$.
;;
;; A higher accuracy has its minimum at a larger step and a smaller error. The one-sided stencils of accuracy 1 are the
;; least accurate.

^:kindly/hide-code
(def steps (map #(m/pow 10.0 (/ (double %) 4.0)) (range -64 1)))

(charts/series (vec (for [[label options] [["central, :acc 2" {}]
                                           ["central, :acc 4" {:acc 4}]
                                           ["central, :acc 8" {:acc 8}]
                                           ["forward, :acc 1" {:method :forward :acc 1}]
                                           ["backward, :acc 1" {:method :backward :acc 1}]]
                          :let [d (calc/derivative m/exp 1 options)]]
                      [label (map (fn [h] [h (m/abs (- (d 1.0 h) m/E))]) steps)]))
               {:log-x? true :log-y? true :markers? false :x "step $h$" :y "absolute error"
                :title "Error of the derivative of exp at 1 against the step"})

;; The default steps for these cases and the errors at them:

(book/table ["stencil" "default step" "error at the default step"]
            (for [[label n options] [["central, :acc 2" 1 {}] ["central, :acc 4" 1 {:acc 4}] ["central, :acc 8" 1 {:acc 8}]
                                     ["forward, :acc 1" 1 {:method :forward :acc 1}]]
                  :let [acc (long (get options :acc 2))
                        acc (if (and (not= :forward (:method options)) (odd? acc)) (inc acc) acc)]]
              [label (format "%.1e" (m/pow m/MACHINE-EPSILON (/ 1.0 (+ n acc))))
               (format "%.1e" (m/abs (- ((calc/derivative m/exp n options) 1.0) m/E)))]))

;; #### Higher orders

(book/possible-issue "the loss of digits"
                     "The rounding error grows like $\\epsilon/h^n$, so the attainable accuracy falls quickly with the order. The fifth derivative of $e^x$ at 1, equal to $e \\approx 2.718281828$, with the default options, a higher accuracy and with extrapolation:"
                     (book/examples
                      ((calc/derivative m/exp 5) 1.0)
                      ((calc/derivative m/exp 5 {:acc 6}) 1.0)
                      ((calc/derivative m/exp 5 {:extrapolate? true}) 1.0)))

;; ## Richardson extrapolation

(book/defined-functions "Richardson extrapolation" '[extrapolate fx->gx+h fx->gx-h])

;; Many quantities are limits $L = \lim_{h \to 0} g(x, h)$ of an approximation with a step $h$:
;;
;; * a finite difference,
;; * the partial sums of a series ($h = 1/n$),
;; * the value of a function at a point where it is undefined (a removable singularity),
;; * a limit at infinity.
;;
;; The limit itself cannot be computed. $h = 0$ is undefined, and a small $h$ loses digits to rounding or costs too
;; much. `extrapolate` evaluates $g$ at a few moderate steps and estimates the limit from them. It assumes the error
;; expansion
;;
;; $$g(x, h) = L + a_1 h^p + a_2 h^{2p} + \dots$$
;;
;; and evaluates $g$ at the steps $h, ch, c^2h, \dots$ (`:init-h`, `:contract` $c$, `:power` $p$). Neville's scheme
;; eliminates the error terms one by one:
;;
;; $$T_{i,k} = T_{i,k-1} + \frac{T_{i,k-1} - T_{i-1,k-1}}{c^{-pk} - 1}$$
;;
;; It stops when the error estimate is small or starts to grow. The method is a port of Richardson.jl. For a limit at
;; infinity the argument `x` is `##Inf` and $g(0, 1/h)$ is evaluated.
;;
;; The calls:
;;
;; * `(extrapolate g)`, `(extrapolate g options)` return a function of `x`, the estimated limit.
;; * `(fx->gx+h f)` and `(fx->gx-h f)` turn a function $f(x)$ of one double into $g(x, h) = f(x + h)$ or $f(x - h)$.
;;   With them `extrapolate` computes the limit of $f$ at a point from the right or from the left.

(book/parameters [{:name "`g`" :meaning "the function $g(x, h)$" :values "a function of two doubles, finite at the steps used"}
                  {:name "`:contract`" :meaning "the factor $c$ of the steps" :values "$(0, 1)$, default 0.5"}
                  {:name "`:power`" :meaning "the power $p$ of the leading error term" :values "number, default 1.0 (2.0 for central differences)"}
                  {:name "`:init-h`" :meaning "the first step" :values "a nonzero number, default 0.5"}
                  {:name "`:rel`" :meaning "relative tolerance" :values "default: the square root of the ulp of `:init-h`"}
                  {:name "`:abs`" :meaning "absolute tolerance" :values "default: the machine epsilon"}
                  {:name "`:max-evals`" :meaning "limit of evaluations of `g`" :values "integer $\\ge 1$, default `Integer/MAX_VALUE`"}
                  {:name "`:tol`" :meaning "stop when the error estimate grows by more than this factor" :values "number, default 2.0"}])

;; The procedure:
;;
;; 1. Write $g(x, h)$, or build it from $f$ with `fx->gx+h` or `fx->gx-h`.
;; 2. Create the extrapolated function with `extrapolate`.
;; 3. Call it at the point.

;; #### A derivative from a coarse difference

;; The forward difference $(f(x + h) - f(x))/h$ with the large first step $h = 0.5$ has the error $O(h)$. Its limit is
;; the derivative $f'(1) = 1.3817732906760363$ of $x \sin x$:

(defn forward-difference [x h] (/ (- (xsinx (+ x h)) (xsinx x)) h))

(forward-difference 1.0 0.5)

((calc/extrapolate forward-difference) 1.0)

;; The options change the steps, the stopping rule and the cost:

(book/table ["options" "result" "error"]
            (for [options [{} {:contract 0.25} {:init-h 0.1 :max-evals 4} {:rel 1.0e-4} {:abs 1.0e-4 :rel 0.0} {:tol 1.0}]
                  :let [v ((calc/extrapolate forward-difference options) 1.0)]]
              [(str options) (format "%.16f" v) (format "%.1e" (m/abs (- v ((first xsinx-derivatives) 1.0))))]))

;; A looser tolerance stops earlier. Four evaluations leave an error of $6\cdot 10^{-8}$. `:tol` matters only when
;; the error estimate starts to grow. Here it falls until the tolerance is met, so the result does not change.

;; #### The sum of a series

;; The series $\sum_{n=1}^\infty 1/n^2 = \pi^2/6$ converges slowly: a thousand terms give three digits. With
;; `fx->gx+h` and $x = \infty$ the partial sums are taken for $n = 1/h$, that is for $2, 4, 8, \dots$ terms. The
;; relative tolerance 0 stops on the absolute one:

(defn partial-sum [n] (reduce + (map (fn [k] (/ 1.0 (* k k))) (range 1 (inc (long n))))))

(partial-sum 1000)

((calc/extrapolate (calc/fx->gx+h partial-sum) {:rel 0}) ##Inf)

(/ (* m/PI m/PI) 6.0)

;; #### A limit at infinity

;; $\lim_{x\to\infty} \ln x / x = 0$ decays slowly. The default first steps are too small for it, a larger initial
;; step and the relative tolerance alone (`:abs 0`) work:

(defn log-ratio [x] (/ (m/log x) x))

((calc/extrapolate (calc/fx->gx+h log-ratio)) ##Inf)

((calc/extrapolate (calc/fx->gx+h log-ratio) {:init-h 10 :abs 0}) ##Inf)

;; #### A one-sided limit

;; $\sin x / x$ is `NaN` at 0, its limit is 1. The values left of 0 give it. The error expansion has only even powers
;; of $h$ (`:power 2`):

((fn [x] (/ (m/sin x) x)) 0.0)

((calc/extrapolate (calc/fx->gx-h (fn [x] (/ (m/sin x) x))) {:power 2.0}) 0.0)

;; ## Several variables

(book/defined-functions "Several variables" '[gradient jacobian hessian hessian-diagonal laplacian])

;; Derivatives of functions of several variables, computed with central differences in each coordinate:
;;
;; * `gradient` returns the vector of the first partial derivatives of a scalar function, the direction of the
;;   steepest ascent (optimisation, sensitivity),
;; * `jacobian` returns the matrix of the first partial derivatives of a vector function (Newton's method for
;;   systems, propagation of errors),
;; * `hessian` returns the matrix of the second partial derivatives of a scalar function (curvature, the type of a
;;   critical point, standard errors of estimates),
;; * `hessian-diagonal` returns only the diagonal of the Hessian, with fewer evaluations,
;; * `laplacian` returns the sum of the second partial derivatives (diffusion, harmonic functions).
;;
;; The gradient of $f(x_1, \dots, x_n)$:
;;
;; $$\nabla f = \left(\frac{\partial f}{\partial x_1}, \dots, \frac{\partial f}{\partial x_n}\right)$$
;;
;; The Jacobian of $(f_1, \dots, f_m)$, row $j$ for the function $f_j$:
;;
;; $$J_{ji} = \frac{\partial f_j}{\partial x_i}$$
;;
;; The Hessian:
;;
;; $$H_{ij} = \frac{\partial^2 f}{\partial x_i \partial x_j}$$
;;
;; The Laplacian:
;;
;; $$\Delta f = \sum_{i=1}^{n} \frac{\partial^2 f}{\partial x_i^2}$$
;;
;; The first derivatives use the step $h_i = \epsilon^{1/(1+acc)} \max(1, |x_i|/10)$ in the coordinate $x_i$, the
;; second derivatives $h_i = \epsilon^{1/4}\max(1, |x_i|/10)$. The mixed second derivative is
;;
;; $$\frac{\partial^2 f}{\partial x_i \partial x_j} \approx \frac{f_{++} - f_{+-} - f_{-+} + f_{--}}{4 h_i h_j}$$
;;
;; where $f_{\pm\pm} = f(x \pm h_i e_i \pm h_j e_j)$.
;;
;; Each constructor returns a function of a point (any sequence of numbers), with an optional explicit step as the
;; second argument:
;;
;; * `(gradient f)`, `(gradient f options)` - a vector of doubles; options `:acc`, `:h`,
;; * `(jacobian f)`, `(jacobian f options)` - a vector of rows, one per component of `f`; options `:acc`, `:h`,
;; * `(hessian f)`, `(hessian f options)` - a symmetric matrix as a vector of vectors; option `:h`,
;; * `(hessian-diagonal f)`, `(hessian-diagonal f options)` - the diagonal as a `double[]`; option `:h`,
;; * `(laplacian f)`, `(laplacian f options)` - a double; option `:h`.

(book/parameters [{:name "`f`" :meaning "the function of a point" :values "a function of a vector of doubles returning a double (a sequence of numbers for `jacobian`)"}
                  {:name "`:acc`" :meaning "`gradient`, `jacobian`: order of accuracy of the central difference" :values "integer $\\ge 1$, default 2"}
                  {:name "`:h`" :meaning "the step of every coordinate" :values "number $\\ge 0$, default 0 (automatic per coordinate, $\\epsilon^{1/(1+acc)}$ or $\\epsilon^{1/4}$ times $\\max(1, |x_i|/10)$)"}])

;; #### A function of two variables

;; $f(x, y) = x^2 \sin y$ has the gradient and the Hessian
;;
;; $$\nabla f = (2x\sin y,\ x^2\cos y)$$
;;
;; $$H = \begin{pmatrix} 2\sin y & 2x\cos y \\ 2x\cos y & -x^2\sin y \end{pmatrix}$$

(defn x2siny [[x y]] (* x x (m/sin y)))

;; Their values at $(1, 2)$:

(def analytic-gradient [(* 2.0 (m/sin 2.0)) (m/cos 2.0)])

(def analytic-hessian [[(* 2.0 (m/sin 2.0)) (* 2.0 (m/cos 2.0))] [(* 2.0 (m/cos 2.0)) (- (m/sin 2.0))]])

[analytic-gradient analytic-hessian]

;; The numerical values:

(book/examples
 ((calc/gradient x2siny) [1.0 2.0])
 ((calc/gradient x2siny {:acc 6}) [1.0 2.0])
 ((calc/gradient x2siny {:h 0.1}) [1.0 2.0])
 ((calc/hessian x2siny) [1.0 2.0])
 ((calc/hessian x2siny {:h 1.0e-3}) [1.0 2.0])
 (seq ((calc/hessian-diagonal x2siny) [1.0 2.0]))
 ((calc/laplacian x2siny) [1.0 2.0]))

;; #### A vector function

;; The Jacobian of $(xy,\ x + y,\ \sin x)$ is $\begin{pmatrix} y & x \\ 1 & 1 \\ \cos x & 0 \end{pmatrix}$:

((calc/jacobian (fn [[x y]] [(* x y) (+ x y) (m/sin x)])) [1.0 2.0])

;; ## Divided differences

(book/defined-functions "Divided differences" '[divided divided-all])

;; Divided differences are the coefficients of Newton's interpolating polynomial and a discrete form of the
;; derivatives. Use them to build an interpolating polynomial node by node, for Hermite interpolation through values
;; and derivatives, and for the difference quotients of a function. They are defined recursively:
;;
;; $$f[x_i] = f(x_i)$$
;;
;; $$f[x_i, \dots, x_{i+k}] = \frac{f[x_{i+1}, \dots, x_{i+k}] - f[x_i, \dots, x_{i+k-1}]}{x_{i+k} - x_i}$$
;;
;; $f[x_0, \dots, x_n] = f^{(n)}(\xi)/n!$ for some $\xi$ between the nodes. For $k + 1$ equal nodes the value is
;; $f^{(k)}(x)/k!$ (Hermite, or confluent, divided differences). The derivatives come from `:derivatives`, or are
;; approximated by extrapolated finite differences.
;;
;; * `(divided f xs)`, `(divided f xs options)` return $f[x_0, \dots, x_n]$, a double.
;; * `(divided-all f xs)`, `(divided-all f xs options)` return all the levels of the table as a list of lists, from
;;   the top level $f[x_0, \dots, x_n]$ down to the values $f(x_i)$.

(book/parameters [{:name "`f`" :meaning "the function of a node" :values "a function, or a vector or map (lookup by the node) for distinct nodes"}
                  {:name "`xs`" :meaning "the nodes $x_i$" :values "numbers, at least one, equal nodes adjacent"}
                  {:name "`:derivatives`" :meaning "the derivatives $f', f'', \\dots$ for repeated nodes" :values "a sequence of functions, up to the longest run of equal nodes minus one; default: finite differences"}])

(book/examples
 (calc/divided (fn [x] (* x x x)) [0 1 2 3])
 (calc/divided (fn [x] (* x x x)) [0 1 2])
 (calc/divided [0 1 8 27] [0 1 2 3])
 (calc/divided m/exp [1 1 1])
 (calc/divided m/exp [1 1 1] {:derivatives [m/exp m/exp]})
 (/ m/E 2.0))

;; #### The table

;; The divided differences of $x^3$ at the nodes $0, 1, 2, 3$ from `divided-all`, one row per level. The third level
;; is constant 1, the leading coefficient of $x^3$:

(def cube-table (calc/divided-all (fn [x] (* x x x)) [0 1 2 3]))

(book/table ["level" "divided differences"]
            (map-indexed (fn [k level] [k (str (vec level))]) (reverse cube-table)))

;; #### Newton's form

;; The first element of every level, $f[x_0, \dots, x_k]$, is a coefficient of Newton's form of the interpolating
;; polynomial:
;;
;; $$p(x) = f[x_0] + f[x_0,x_1](x - x_0) + f[x_0,x_1,x_2](x-x_0)(x-x_1) + \dots$$

(def newton-coefficients (map first (reverse cube-table)))

newton-coefficients

(defn newton-form [nodes coefficients x]
  (reduce + (map-indexed (fn [k c] (* c (reduce * (map (fn [node] (- x node)) (take k nodes))))) coefficients)))

(newton-form [0 1 2 3] newton-coefficients 1.5)

;; #### Hermite interpolation

;; Repeated nodes give a polynomial through values and derivatives. The cubic which matches $\sin$ and its derivative
;; $\cos$ at $0$ and $\pi/2$, with the nodes $0, 0, \pi/2, \pi/2$:

(def hermite-nodes [0.0 0.0 m/HALF_PI m/HALF_PI])

(def hermite-coefficients
  (map first (reverse (calc/divided-all m/sin hermite-nodes {:derivatives [m/cos]}))))

hermite-coefficients

(charts/functions [["Hermite cubic" (fn [x] (newton-form hermite-nodes hermite-coefficients x))] ["sin" m/sin]]
                  {:domain [-0.5 2.1] :points [[0.0 0.0] [m/HALF_PI 1.0]] :title "The Hermite cubic of sin at 0 and pi/2"
                   :x "$x$" :y "$y$"})

;; ## Comparison

;; The first derivative with each stencil and with extrapolation, at the default steps, and with
;; [Automatic differentiation](calculus.autodiff.html), on functions with known derivatives at three points each:

^:kindly/hide-code
(def test-functions
  [["exp" m/exp m/exp [-1.0 0.5 3.0] ad/exp]
   ["sin" m/sin m/cos [0.1 1.0 10.0] ad/sin]
   ["log" m/log (fn [x] (/ x)) [0.1 1.0 50.0] ad/log]
   ["x sin x" xsinx (first xsinx-derivatives) [-2.0 1.0 4.0] (fn [x] (ad/* x (ad/sin x)))]
   ["atan" m/atan (fn [x] (/ (inc (* x x)))) [-3.0 0.0 0.5] ad/atan]])

(charts/panels (mapv (fn [[label f]] [label f]) test-functions)
               {:domains {"exp" [-1.5 3.5] "sin" [0.0 11.0] "log" [0.05 50.0] "x sin x" [-3.0 5.0] "atan" [-3.5 1.0]}
                :facet-points (into {} (map (fn [[label f _ xs]] [label (map (fn [x] [x (f x)]) xs)])) test-functions)
                :columns 3 :height 500 :title "The test functions and their points" :x "$x$" :y "$f(x)$"})

^:kindly/hide-code
(def derivative-methods
  [["central, :acc 2" {}]
   ["central, :acc 4" {:acc 4}]
   ["central, :acc 6" {:acc 6}]
   ["forward, :acc 1" {:method :forward :acc 1}]
   ["forward, :acc 4" {:method :forward :acc 4}]
   ["backward, :acc 2" {:method :backward}]
   ["central, extrapolated" {:extrapolate? true}]])

^:kindly/hide-code
(def derivative-comparison
  (vec (for [[method options] derivative-methods
             [label f df xs] test-functions
             x xs]
         {:method method :problem (str label " at " x) :function label :value ((calc/derivative f 1 options) x)
          :truth (df x)})))

^:kindly/hide-code
(def autodiff-comparison
  (vec (for [[label _ df xs adf] test-functions
             x xs]
         {:method "autodiff" :problem (str label " at " x) :function label :value ((ad/derivative adf) x)
          :truth (df x)})))

^:kindly/hide-code
(def all-comparison (into derivative-comparison autodiff-comparison))

(book/table ["method" "error at most 1e-10" "largest error of these"]
            (map #(subvec % 0 3) (data/errors-summary all-comparison 1.0e-10)))

;; The largest error of each method per function (an error is capped at 1):

(charts/error-dots (data/error-measures-scalar all-comparison :function)
                   {:title "Largest error of the first derivative per function" :x "absolute error (log scale)"})

;; The errors at each point:

(let [order (map first (data/errors-summary all-comparison 1.0e-10))
      by-key (into {} (map (juxt (juxt :method :problem) identity)) all-comparison)]
  (book/table (cons "derivative of" order)
              (for [[label _ _ xs] test-functions x xs
                    :let [problem (str label " at " x)]]
                (cons problem (for [method order
                                    :let [{:keys [value truth]} (by-key [method problem])]]
                                (format "%.1e" (m/abs (- value truth))))))))

;; The results:
;;
;; * automatic differentiation is exact up to the rounding,
;; * a higher accuracy gains several digits over the default central difference,
;; * the extrapolated central difference is the most accurate of the finite differences, near the rounding level,
;;   except near the edge of the domain: its first step 0.5 takes $\log$ at 0.1 to negative arguments, and the result
;;   is `NaN` (a smaller `:init-h` in the `:extrapolate?` map avoids it),
;; * the one-sided stencils of accuracy 1 give about half of the digits.

;; ## Use cases

;; #### The sensitivity of an integral

;; How fast does $I(a) = \int_0^1 e^{-a x^2} dx$ change with $a$? The exact answer at $a = 1$ is
;; $I'(1) = -\int_0^1 x^2 e^{-x^2} dx \approx -0.1894723458$. The procedure:
;;
;; 1. Write $I$ as a function of $a$ with `integrate`.
;; 2. Differentiate it with `derivative`. The adaptive integral of this smooth integrand is accurate to the rounding
;;    level, so the default step works.
;; 3. When the inner computation is noisy (a loose tolerance, a Monte Carlo integral), its error is divided by $h^n$.
;;    Use a larger step with a higher accuracy, as in the last call.

(defn I [a] (calc/integrate (fn [x] (m/exp (- (* a x x)))) 0.0 1.0))

;; The derivative of `I` at $a = 1$, with the default step, with a large step, and with a large step of a higher
;; accuracy:

(def dI (calc/derivative I))

(dI 1.0)

((calc/derivative I 1 {:h 1.0e-3}) 1.0)

((calc/derivative I 1 {:h 1.0e-3 :acc 4}) 1.0)

;; The exact value, from the integral of the derivative of the integrand:

(- (calc/integrate (fn [x] (* x x (m/exp (- (* x x))))) 0.0 1.0 {:rel 1.0e-14}))

;; #### The curvature of a curve

;; The curvature of $y = g(x)$ is $\kappa = |g''|/(1 + g'^2)^{3/2}$, the inverse of the radius of the circle which
;; touches the curve. For $g = \sin$ at $\pi/2$ (the top) it is exactly 1:

(defn curvature [g x]
  (let [d1 ((calc/f' g) x)
        d2 ((calc/f'' g) x)]
    (/ (m/abs d2) (m/pow (inc (* d1 d1)) 1.5))))

(curvature m/sin m/HALF_PI)

(curvature m/sin 0.0)

;; ## Reference

(reference/reference)
