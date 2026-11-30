^:kindly/hide-code
(ns root-finding
  (:require [fastmath.solver :as solver]
            [fastmath.core :as m]
            [fastmath.polynomials :as poly]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.problems :as problems]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.solver)

;; # Root finding {.unnumbered}

;; `fastmath.solver` solves equations $f(x) = 0$ in one variable: inverse functions and quantiles, intersections of
;; curves, equilibria, implicit equations, all the roots of a polynomial. The solvers take the function and an
;; interval $[a, b]$ on which $f$ changes the sign, and return the root as a double.

(require '[fastmath.solver :as solver])

;; The running example is Wallis's cubic, with one real root $2.0945514815423265\dots$ in $[2, 3]$:
;;
;; $$f(x) = x^3 - 2x - 5$$

(defn wallis [x] (- (* x x x) (* 2.0 x) 5.0))

(charts/functions wallis {:domain [1.5 3.0] :points [[2.0945514815423265 0.0]] :x "$x$" :y "$f(x)$"})

;; ## Finding a root

(book/defined-functions "Finding a root" '[find-root solvers])

;; `find-root` is the entry point for every solver: it finds a root of $f$ on $[a, b]$ where $f(a)$ and $f(b)$ have
;; opposite signs. The option `:solver` selects the method (see the next sections), the default is Brent's method.
;; `solvers` maps the keywords of `:solver` to the solver functions, which take the arguments of `find-root`.
;;
;; The search stops when the root is located within the tolerance
;;
;; $$\text{abs} + \text{rel}\,|x|$$
;;
;; The default relative tolerance is four machine epsilons, the resolution of doubles at any scale of the root. The
;; value of $f$ never stops the search, so a function with tiny values is solved as accurately as any other.

(book/parameters [{:name "`f`" :meaning "the function" :values "a function of a number returning a number, with a sign change on the interval"}
                  {:name "`lower`, `upper`" :meaning "the interval $[a, b]$" :values "finite numbers; reversed ends are swapped"}
                  {:name "`:solver`" :meaning "the method" :values "a key of `solvers`, default `:brent`"}
                  {:name "`:absolute-accuracy`" :meaning "absolute tolerance of the root" :values "default `1e-300`"}
                  {:name "`:relative-accuracy`" :meaning "tolerance relative to the root" :values "default $4\\epsilon \\approx 8.9\\cdot 10^{-16}$"}
                  {:name "`:max-iters`" :meaning "limit of evaluations of `f`" :values "integer, default 1200; exceeding it is a failure"}
                  {:name "`:initial-value`" :meaning "the first point, inside the interval" :values "number; used by `:brent`, `:muller`, `:newton`, `:halley`"}
                  {:name "`:df`, `:d2f`" :meaning "the derivatives for `:newton` and `:halley`" :values "functions, default finite differences (see *Derivative methods*)"}
                  {:name "`:info?`" :meaning "return a map instead of the root, and the status of a failure instead of throwing" :values "`false` (default), `true`"}])

;; `find-root` returns the root as a double. With `:info? true` it returns a map:
;;
;; * `:root` - the root, `NaN` after a failure,
;; * `:evaluations` - the number of calls of `f`,
;; * `:status` - `:converged`, or the reason of the failure.
;;
;; The statuses of a failure:
;;
;; * `:no-bracket` - no sign change on the interval,
;; * `:max-evals` - the limit of evaluations is reached,
;; * `:nan` - `f` returned `NaN`,
;; * `:invalid-result` - `f` returned a non-number,
;; * `:diverged` - an open method ran away (see *Open methods*).
;;
;; Without `:info?` a failure throws `ex-info` with the status in its data.

(book/examples
 (solver/find-root wallis 2.0 3.0)
 (solver/find-root wallis 3.0 2.0)
 (solver/find-root wallis 2.0 3.0 {:solver :toms748})
 (solver/find-root wallis 2.0 3.0 {:solver :bisection :absolute-accuracy 1.0e-3 :relative-accuracy 0.0})
 (solver/find-root wallis 2.0 3.0 {:solver :bisection :relative-accuracy 1.0e-6})
 ((solver/solvers :ridders) wallis 2.0 3.0 {})
 (solver/ridders wallis 2.0 3.0))

;; #### The details of a solve

;; A procedure for an unknown function:
;;
;; 1. Plot $f$ or tabulate it to see the roots.
;; 2. Find an interval with a sign change, by hand or with `find-bracket` (see *Brackets and all roots*).
;; 3. Call `find-root`, with `:info? true` to see the cost and the status.

(solver/find-root wallis 2.0 3.0 {:info? true})

;; A failure with `:info? true` and without it:

(solver/find-root wallis 3.0 4.0 {:info? true})

(try (solver/find-root wallis 3.0 4.0) (catch Exception e (ex-data e)))

;; The limit of evaluations reached by bisection:

(solver/find-root wallis 2.0 3.0 {:solver :bisection :max-iters 20 :info? true})

;; ## Bracketing methods

(book/defined-functions "Bracketing methods" '[brent bisection illinois pegasus regula-falsi ridders toms748 muller])

;; A bracketing method keeps an interval $[a, b]$ with $f(a) f(b) < 0$ and shrinks it. It cannot fail on a continuous
;; function with a sign change. The methods differ in the next point $x$ inside the bracket:
;;
;; * `bisection` takes the midpoint and gains one bit of the root per evaluation.
;; * `regula-falsi` takes the root of the secant through the ends. One end may stay fixed, then the convergence is
;;   slow.
;; * `illinois` and `pegasus` are the regula falsi with the value at a fixed end scaled down.
;; * `ridders` takes the root of an exponential fitted through the ends and the midpoint.
;; * `brent` (the default) uses inverse quadratic interpolation through the last three points, with bisection whenever
;;   it does not shrink the bracket fast enough.
;; * `toms748` is Alefeld, Potra and Shi's Algorithm 748, with inverse cubic interpolation and double-length secant
;;   steps.
;; * `muller` takes the root of the parabola through three points, inside the bracket.
;;
;; The midpoint and the secant point:
;;
;; $$x_{\text{bisection}} = \frac{a + b}{2}, \qquad x_{\text{secant}} = b - f(b)\frac{b - a}{f(b) - f(a)}$$
;;
;; The scaled value of the fixed end $a$, when the new point has the sign of the previous one:
;;
;; $$f(a) \leftarrow \frac{f(a)}{2}\ \ (\text{Illinois}), \qquad f(a) \leftarrow f(a)\frac{f(b)}{f(b) + f(x)}\ \ (\text{Pegasus})$$
;;
;; Ridders' point from the midpoint $c$:
;;
;; $$x = c + (c - a)\frac{\operatorname{sign}(f(a) - f(b))\, f(c)}{\sqrt{f(c)^2 - f(a) f(b)}}$$
;;
;; The parameters and the result are those of `find-root` (without `:solver`). `:initial-value` is used by `brent`
;; and `muller`.

;; #### The cost on Wallis's cubic

(book/table ["solver" "root" "evaluations"]
            (for [s [:bisection :regula-falsi :illinois :pegasus :ridders :muller :brent :toms748]
                  :let [{:keys [root evaluations]} (solver/find-root wallis 2.0 3.0 {:solver s :info? true})]]
              [(name s) (format "%.16f" root) evaluations]))

;; `:initial-value` starts Brent's method near the root:

(solver/find-root wallis 2.0 3.0 {:solver :brent :initial-value 2.1 :info? true})

;; #### Convergence

;; The distance of every evaluated point from the root against the number of the evaluation (recorded with a wrapper
;; of $f$, the ends of the interval are the first two points):
;;
;; * bisection gains one bit per evaluation,
;; * `regula-falsi` keeps one end and converges linearly,
;; * the other methods converge superlinearly.

^:kindly/hide-code
(def wallis-root 2.0945514815423265)

^:kindly/hide-code
(defn evaluated-points
  [method]
  (let [[g calls] (data/recording wallis)]
    (solver/find-root g 2.0 3.0 {:solver method})
    (map-indexed (fn [i [x _]] [(inc i) (m/abs (- x wallis-root))]) @calls)))

(charts/series (vec (for [method [:bisection :regula-falsi :illinois :pegasus :ridders :muller :brent :toms748]]
                      [(name method) (evaluated-points method)]))
               {:log-y? true :x "evaluation" :y "distance from the root"})

;; ## Open methods

(book/defined-functions "Open methods" '[secant muller2])

;; The open methods drop the bracket to converge faster near a simple root. They suit smooth functions with a good
;; starting interval:
;;
;; * `secant` iterates the secant step from the ends of the interval (order 1.62),
;; * `muller2` takes the root of the parabola through the last three points (order 1.84).
;;
;; $$x_{k+1} = x_k - f(x_k)\frac{x_k - x_{k-1}}{f(x_k) - f(x_{k-1})}$$
;;
;; They can run away from the root. The status is then `:diverged`. The secant may evaluate $f$ outside the interval,
;; but the result has to lie in it. The parameters and the result are those of `find-root`.

(book/table ["solver" "function" "root" "evaluations" "status"]
            (for [[label f] [["Wallis's cubic" wallis] ["atan 10x" (fn [x] (m/atan (* 10.0 x)))]]
                  s [:secant :muller2 :brent]
                  :let [[a b] (if (= label "Wallis's cubic") [2.0 3.0] [-1.0 3.0])
                        {:keys [root evaluations status]} (solver/find-root f a b {:solver s :info? true})]]
              [(name s) label (format "%.12f" root) evaluations (name status)]))

;; The secant on $\arctan 10x$ over $[-1, 3]$ overshoots on the flat tails and diverges. Brent's method keeps the
;; bracket and finds the root 0.

;; ## Derivative methods

(book/defined-functions "Derivative methods" '[newton halley])

;; Newton's and Halley's methods use the derivatives of $f$ for quadratic and cubic convergence. They pay off when the
;; derivatives are cheap or known in closed form:
;;
;; $$x_{k+1} = x_k - \frac{f}{f'} \qquad (\text{Newton})$$
;;
;; $$x_{k+1} = x_k - \frac{2 f f'}{2 f'^2 - f f''} \qquad (\text{Halley})$$
;;
;; Both keep the bracket. A step outside it, or a zero or invalid derivative, is replaced by bisection. Without `:df`
;; and `:d2f` the derivatives are central finite differences, whose evaluations of $f$ count. The other parameters and
;; the result are those of `find-root`.

(book/table ["solver" "derivatives" "root" "evaluations"]
            (let [df (fn [x] (- (* 3.0 x x) 2.0))
                  d2f (fn [x] (* 6.0 x))]
              (for [[s label options] [[:newton "finite differences" {}]
                                       [:newton "`:df`" {:df df}]
                                       [:newton "`:df`, `:initial-value 2.9`" {:df df :initial-value 2.9}]
                                       [:halley "finite differences" {}]
                                       [:halley "`:df`, `:d2f`" {:df df :d2f d2f}]]
                    :let [{:keys [root evaluations]} (solver/find-root wallis 2.0 3.0 (assoc options :solver s :info? true))]]
                [(name s) label (format "%.16f" root) evaluations])))

;; ## Fixed points

(book/defined-functions "Fixed points" '[fixed-point])

;; `fixed-point` solves $g(x) = x$, the natural form of many equilibrium and self-consistency equations, by the
;; iteration
;;
;; $$x_{k+1} = g(x_k)$$
;;
;; It converges when $|g'| < 1$ near the solution, linearly with the rate $|g'|$. The Steffensen acceleration
;; (`:steffensen?`) extrapolates every two steps with Aitken's $\Delta^2$:
;;
;; $$x_{k+1} = x_k - \frac{(g(x_k) - x_k)^2}{g(g(x_k)) - 2g(x_k) + x_k}$$
;;
;; The step size is the only stopping rule, so a slow iteration stops with an error larger than the tolerance.

(book/parameters [{:name "`g`" :meaning "the function" :values "a function of a number returning a number"}
                  {:name "`x0`" :meaning "the start" :values "a finite number"}
                  {:name "`:steffensen?`" :meaning "Aitken extrapolation, two evaluations per step" :values "`false` (default), `true`"}
                  {:name "`:absolute-accuracy`, `:relative-accuracy`" :meaning "the tolerance of the step" :values "as in `find-root`"}
                  {:name "`:max-iters`" :meaning "limit of evaluations" :values "integer, default 1200"}
                  {:name "`:info?`" :meaning "return the map of `find-root`" :values "`false` (default), `true`"}])

;; The solution of $\cos x = x$, the Dottie number $0.7390851332151607\dots$:

(book/examples
 (solver/fixed-point m/cos 1.0)
 (solver/fixed-point m/cos 1.0 {:steffensen? true}))

(book/table ["options" "root" "evaluations" "status"]
            (for [[label g options] [["$\\cos x$" m/cos {}]
                                     ["$\\cos x$" m/cos {:steffensen? true}]
                                     ["$\\cos x$" m/cos {:relative-accuracy 1.0e-6}]
                                     ["$\\cos x$" m/cos {:max-iters 10}]
                                     ["$2x$" (fn [x] (* 2.0 x)) {}]]
                  :let [{:keys [root evaluations status]} (solver/fixed-point g 1.0 (assoc options :info? true))]]
              [(str label " " options) (format "%.16f" root) evaluations (name status)]))

;; $2x$ has the fixed point 0, but $|g'| = 2$ and the iteration runs away from it.

;; ## Brackets and all roots

(book/defined-functions "Brackets and all roots" '[find-bracket find-roots])

;; The bracketing methods need an interval with a sign change, and they find one root:
;;
;; * `find-bracket` searches an interval with a sign change around a point $x_0$. The end with the smaller $|f|$ moves
;;   out by a growing step.
;; * `find-roots` finds all the roots in an interval. It divides it into `:samples` parts and solves every part with a
;;   sign change. A pole (a sign change through infinity) is dropped.

(book/parameters [{:name "`x0`" :meaning "`find-bracket`: the point" :values "a finite number"}
                  {:name "`:step`" :meaning "`find-bracket`: half-width of the first interval" :values "positive, default $0.1\\max(1, |x_0|)$"}
                  {:name "`:factor`" :meaning "`find-bracket`: growth of the interval per step" :values "$> 1$, default 1.6"}
                  {:name "`:lower`, `:upper`" :meaning "`find-bracket`: limits of the search" :values "numbers, default none"}
                  {:name "`:max-iters`" :meaning "`find-bracket`: limit of evaluations; `find-roots`: per root" :values "integer, default 200 (`find-bracket`)"}
                  {:name "`:samples`" :meaning "`find-roots`: number of parts" :values "integer $\\ge 1$, default 1000"}
                  {:name "options of `find-root`" :meaning "`find-roots`: passed to every solve" :values "`:info?` and `:initial-value` ignored; default `:absolute-accuracy` $10^{-15}\\max(|a|, |b|)$"}])

;; The results:
;;
;; * `find-bracket` - a vector `[a b]` with a sign change, ready for `find-root`,
;; * `find-roots` - a vector of the roots in ascending order, empty when there is none.

(book/examples
 (solver/find-bracket wallis 0.0)
 (solver/find-bracket wallis 0.0 {:step 1.0})
 (solver/find-bracket wallis 0.0 {:factor 3.0})
 (apply solver/find-root wallis (solver/find-bracket wallis 0.0))
 (solver/find-roots m/sin 0.0 10.0)
 (solver/find-roots m/tan 0.0 10.0)
 (solver/find-roots m/sin 0.0 10.0 {:solver :bisection :relative-accuracy 1.0e-4}))

;; A search limited to $[-1, 1]$, where Wallis's cubic has no sign change:

(try (solver/find-bracket wallis 0.0 {:lower -1.0 :upper 1.0 :max-iters 50}) (catch Exception e (ex-data e)))

;; #### Close roots

;; Close roots need enough parts. The function $\cos x^2 + \cos^2 x$ on $[0, 10]$ (from the Roots.jl documentation)
;; with its 32 roots:

(defn close-roots [x] (+ (m/cos (* x x)) (m/sq (m/cos x))))

(charts/functions close-roots {:domain [0.0 10.0] :points (map (fn [x] [x 0.0]) (solver/find-roots close-roots 0.0 10.0))})

(book/examples
 (count (solver/find-roots close-roots 0.0 10.0))
 (count (solver/find-roots close-roots 0.0 10.0 {:samples 50}))
 (count (solver/find-roots close-roots 0.0 10.0 {:samples 10000})))

;; ## Polynomials

(book/defined-functions "Polynomials" '[quadratic cubic polyroot])

;; Polynomial equations have dedicated solvers, which need no interval and find every root:
;;
;; * `quadratic` returns the real roots of $ax^2 + bx + c$,
;; * `cubic` returns the real roots of $ax^3 + bx^2 + cx + d$,
;; * `polyroot` returns all the complex roots of $c_0 + c_1 z + \dots + c_n z^n$.
;;
;; The quadratic formula is evaluated without cancellation and with the coefficients scaled by a power of two, so no
;; overflow occurs:
;;
;; $$x_1 = \frac{-b - \operatorname{sign}(b)\sqrt{b^2 - 4ac}}{2a}, \qquad x_2 = \frac{c}{a x_1}$$
;;
;; The cubic is solved by bracketing its monotone parts in the scale of each group of roots. `polyroot` uses the FPML
;; algorithm (Cameron 2019), a simultaneous Aberth-Ehrlich iteration started from the Newton polygon of the
;; coefficients.

(book/parameters [{:name "`a`, `b`, `c`, `d`" :meaning "`quadratic`, `cubic`: the coefficients" :values "numbers; `a = 0` lowers the degree"}
                  {:name "`coeffs`" :meaning "`polyroot`: $c_0, \\dots, c_n$ in ascending order" :values "a sequence or array of reals, `Vec2` or `[re im]` (complex), or a polynomial object of `fastmath.polynomials`"}
                  {:name "`:max-iters`" :meaning "`polyroot`: limit of sweeps over the roots" :values "integer, default 1200"}
                  {:name "`:info?`" :meaning "`polyroot`: return a map with the accuracy of each root" :values "`false` (default), `true`"}])

;; The results:
;;
;; * `quadratic` - a `Vec2` of the real roots in ascending order, `NaN` in the places of missing roots,
;; * `cubic` - a `Vec3` in the same way,
;; * `polyroot` - a vector of the $n$ roots as `Vec2` (complex numbers), the real ones first in ascending order.
;;
;; With `:info? true` `polyroot` returns a map:
;;
;; * `:roots` - the roots,
;; * `:backward-errors` - for each root the smallest relative change of the coefficients which makes it exact,
;; * `:condition-numbers` - for each root the factor between that change and the relative error of the root,
;; * `:converged?` - for each root whether it converged,
;; * `:iterations` - the number of sweeps,
;; * `:status` - `:converged`, `:max-evals` or `:diverged`.

(book/examples
 (solver/quadratic 1.0 -3.0 2.0)
 (solver/quadratic 1.0 2.0 1.0)
 (solver/quadratic 1.0 0.0 1.0)
 (solver/quadratic 0.0 2.0 -1.0)
 (solver/quadratic 1.0e200 -3.0e200 2.0e200)
 (solver/cubic 1.0 -6.0 11.0 -6.0)
 (solver/cubic 1.0 0.0 0.0 -1.0)
 (solver/cubic 1.0 -3.0 3.0 -1.0)
 (solver/polyroot [-2 0 1])
 (solver/polyroot [1 0 1])
 (solver/polyroot [[0 1] 0 1])
 (solver/polyroot [-1 0 0 0 0 1] {:max-iters 5}))

;; The accuracy of the roots of $z^5 - 1$:

(solver/polyroot [-1 0 0 0 0 1] {:info? true})

;; #### Polynomial objects

;; `polyroot` accepts the polynomial objects of `fastmath.polynomials` directly. The roots of the Chebyshev polynomial
;; $T_5$ are the Chebyshev nodes $\cos\frac{(2k - 1)\pi}{10}$:

(solver/polyroot (poly/chebyshev-T 5))

(map (fn [k] (m/cos (/ (* (dec (* 2 k)) m/PI) 10.0))) (range 5 0 -1))

;; The roots of the derivative are the extrema of $T_5$ inside $[-1, 1]$, $\cos\frac{k\pi}{5}$:

(solver/polyroot (poly/derivative (poly/chebyshev-T 5)))

;; A product of polynomials and an exact (ratio) polynomial:

(book/examples
 (solver/polyroot (poly/mult (poly/polynomial [-1 1]) (poly/polynomial [2 0 1])))
 (solver/polyroot (poly/ratio-polynomial [-6 11 -6 1])))

;; #### The roots in the complex plane

;; The roots of $z^7 - 2z^3 + z - 1$ on its domain colouring (the hue is the argument, dark is a small modulus):

(def septic [-1 1 0 -2 0 0 0 1])

(charts/domain-colouring (fn [z] (apply poly/evalpoly-complex z septic))
                         {:domain {:x [-1.6 1.6] :y [-1.6 1.6]} :points (solver/polyroot septic)})

;; #### Multiple and clustered roots

(book/possible-issue "ill-conditioned roots"
                     "A root of multiplicity $k$ is found with the accuracy of about $\\epsilon^{1/k}$, because the rounding of the coefficients moves it that far. Clustered roots behave in the same way. The roots of $(x - 1)^3$, with `polyroot` and with `cubic`:"
                     (book/examples
                      (solver/polyroot [-1 3 -3 1])
                      (solver/cubic 1.0 -3.0 3.0 -1.0))
                     "The roots of Wilkinson's polynomial $\\prod_{k=1}^{20}(x - k)$ near 15 have condition numbers of about $10^{12}$: a relative change of the coefficients of $10^{-16}$ moves them by $10^{-4}$. `:info?` reports the condition numbers:"
                     (book/table ["root" "computed" "condition number"]
                                 (let [w (reduce poly/mult (map (fn [k] (poly/polynomial [(- k) 1])) (range 1 21)))
                                       {:keys [roots condition-numbers]} (solver/polyroot w {:info? true})]
                                   (for [i [0 9 14 19]]
                                     [(inc i) (format "%.10f" (first (nth roots i))) (format "%.1e" (nth condition-numbers i))]))))

;; ## Multiple roots of functions

(book/possible-issue "a flat root"
                     "The triple root of $\\cos x\\,(x - 1)^3$ at 1 is flat: the function is about $10^{-16}$ in an interval of width $10^{-5}$ around it. The methods lose their order of convergence on a multiple root. Bisection takes 53 evaluations, the interpolating methods 60 to 160, Newton and Halley with finite difference derivatives several hundred, and `regula-falsi` reaches the limit of evaluations. A root of even multiplicity has no sign change at all, so no bracket exists and `find-roots` misses it."
                     (book/table ["solver" "status" "root" "evaluations"]
                                 (for [s (sort (keys solver/solvers))
                                       :let [{:keys [root status evaluations]}
                                             (solver/find-root (fn [x] (* (m/cos x) (m/cb (- x 1.0)))) -1.1 1.1
                                                               {:solver s :info? true})]]
                                   [(name s) (name status) (if (m/valid-double? root) (format "%.10f" root) "") evaluations]))
                     (book/examples
                      (solver/find-roots (fn [x] (m/sq (- x 1.0))) 0.0 3.0)))

;; ## Comparison

;; All the solvers with their defaults on the test functions of Alefeld, Potra and Shi (TOMS 748, Table 1, as
;; transcribed in Roots.jl), several of them for two or three values of their parameter $n$:

(book/table ["id" "function" "interval" "root"]
            (map (fn [{:keys [id label bracket root]}] [(name id) label (str bracket) (format "%.15g" root)]) problems/roots))

;; The functions, each on its interval or on the part given in the title (the dot is the root):

^:kindly/hide-code
(def display-domains
  {:aps-2-1 [2.0 3.9] :aps-2-5 [26.0 35.0] :aps-2-10 [101.5 120.5] :aps-3 [-1.0 5.0] :aps-4-4 [0.0 1.5]
   :aps-4-12 [0.0 1.5] :aps-4-8 [-0.95 1.5] :aps-14-1 [-1.0 2.0] :aps-14-40 [-1.0 2.0]
   :aps-15-20 [-2.0e-5 1.0e-4] :aps-15-1000 [-1.0e-6 5.0e-6]})

^:kindly/hide-code
(defn root-facet [{:keys [id bracket]}]
  (let [d (get display-domains id bracket)]
    (str (name id) (when (contains? display-domains id) (format " on [%.3g, %.3g]" (double (first d)) (double (second d)))))))

^:kindly/hide-code
(defn root-panels [problems]
  (charts/panels (mapv (juxt root-facet :f) problems)
                 {:domains (into {} (map (fn [{:keys [id bracket] :as p}] [(root-facet p) (get display-domains id bracket)])) problems)
                  :facet-points (into {} (map (fn [{:keys [root] :as p}] [(root-facet p) [[root 0.0]]])) problems)
                  :columns 3 :height 800}))

(root-panels (take 15 problems/roots))

(root-panels (drop 15 problems/roots))

^:kindly/hide-code
(def root-comparison
  (vec (for [{:keys [id f bracket root]} problems/roots
             s (sort (keys solver/solvers))
             :let [[a b] bracket
                   {r :root status :status evaluations :evaluations}
                   (try (solver/find-root f a b {:solver s :info? true})
                        (catch Exception _ {:status :exception}))]]
         {:method (name s) :problem id :value (when (= :converged status) r) :truth root :evaluations evaluations})))

;; The solvers sorted by the number of roots found within $10^{-10}$, then by the evaluations of all problems:

(book/table ["solver" "roots within 1e-10" "largest error of these" "evaluations"] (data/errors-summary root-comparison 1.0e-10))

;; The evaluations per problem ("failed": an error or a root farther than $10^{-10}$):

(let [order (map first (data/errors-summary root-comparison 1.0e-10))
      by-key (into {} (map (juxt (juxt :method :problem) identity)) root-comparison)]
  (book/table (cons "problem" order)
              (for [{:keys [id]} problems/roots]
                (cons (name id) (for [method order
                                      :let [{:keys [value truth evaluations]} (by-key [method id])]]
                                  (if (and value (<= (m/abs (- value truth)) 1.0e-10)) evaluations "failed"))))))

;; The results:
;;
;; * Brent and TOMS748 need the fewest evaluations of the methods which solve every problem but one.
;; * The safeguarded Newton and Halley methods pay for the finite difference derivatives, whose evaluations of $f$
;;   count.
;; * Bisection needs about 50 evaluations, but 1003 for the root 0 of `aps-3`. At 0 the relative tolerance is zero
;;   and only the absolute one, $10^{-300}$, remains. Set `:absolute-accuracy` for roots at 0.
;; * The open methods `muller2` and `secant` and the slow `regula-falsi` fail on many problems.
;; * Every solver fails on `aps-13`, $x e^{-1/x^2}$, which underflows to 0 on $|x| < 0.037$. A solver stops at any
;;   point where $f$ is exactly zero.

;; ## Use cases

;; #### A quantile

;; The quantile $q$ of a distribution solves $F(q) = p$ for its cumulative distribution function $F$. The procedure:
;;
;; 1. Write $F(q) - p$.
;; 2. Find a bracket: $F - p$ is negative far left and positive far right.
;; 3. Solve it. For the standard normal distribution and $p = 0.975$ the quantile is $1.959963984540054$.

(def normal (r/distribution :normal))

(solver/find-root (fn [q] (- (r/cdf normal q) 0.975)) -10.0 10.0)

(r/icdf normal 0.975)

;; #### Kepler's equation

;; The eccentric anomaly $E$ of an orbit with the eccentricity $e$ and the mean anomaly $M$ solves
;; $E - e \sin E = M$. The derivative $1 - e\cos E$ is known, so Newton's method needs few evaluations. $E$ lies in
;; $[M - e, M + e]$:

(defn eccentric-anomaly [e M]
  (solver/find-root (fn [E] (- E (* e (m/sin E)) M)) (- M e) (+ M e)
                    {:solver :newton :df (fn [E] (- 1.0 (* e (m/cos E))))}))

(eccentric-anomaly 0.5 1.0)

(let [E (eccentric-anomaly 0.5 1.0)] (- E (* 0.5 (m/sin E))))

;; ## Reference

(reference/reference)
