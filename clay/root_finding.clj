^:kindly/hide-code
(ns root-finding
  (:require [fastmath.solver :as solver]
            [fastmath.calculus :as calc]
            [fastmath.calculus.autodiff :as ad]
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
;; curves, equilibria, implicit equations, all the roots of a polynomial. The page covers:
;;
;; * **Finding a root**: `find-root`, the entry point to the 12 solvers, and `find-roots` for all the roots in an
;;   interval.
;; * **Bracketing methods**: bisection, regula falsi, Illinois, Pegasus, Ridders, Brent, TOMS 748, Muller - they keep
;;   an interval with a sign change and cannot fail on a continuous function.
;; * **Open methods**: secant and Muller's parabola without the bracket - faster, but they can diverge.
;; * **Derivative methods**: Newton and Halley with derivatives written by hand, by finite differences or by automatic
;;   differentiation.
;; * **Fixed points**: `fixed-point` for $g(x) = x$, plain iteration and Steffensen's acceleration.
;; * **Brackets**: `find-bracket`, an interval with a sign change around a point.
;; * **Polynomials**: `quadratic`, `cubic` and `polyroot` (all the complex roots), without an interval.
;; * **Multiple roots**, a **Comparison** of the solvers on the Alefeld-Potra-Shi test set, and **Use cases**.

(require '[fastmath.solver :as solver])

;; The running example is Wallis's cubic, with one real root $2.0945514815423265\dots$ in $[2, 3]$:
;;
;; $$f(x) = x^3 - 2x - 5$$

(defn wallis [x] (- (* x x x) (* 2.0 x) 5.0))

(charts/functions wallis {:domain [1.5 3.0] :points [[2.0945514815423265 0.0]] :x "$x$" :y "$f(x)$"
                          :title "Wallis's cubic and its root"})

;; ## Finding a root

(book/defined-functions "Finding a root" '[find-root find-roots solvers])

;; `find-root` finds a root of $f$ on $[a, b]$ where $f(a)$ and $f(b)$ have opposite signs, with the solver selected by
;; `:solver`:
;;
;; * bracketing ([Bracketing methods](#bracketing-methods)): `:brent` (the default), `:bisection`, `:regula-falsi`,
;;   `:illinois`, `:pegasus`, `:ridders`, `:toms748`, `:muller`,
;; * open ([Open methods](#open-methods)): `:secant`, `:muller2`,
;; * with derivatives ([Derivative methods](#derivative-methods)): `:newton`, `:halley`.
;;
;; The search stops when the root is located within the tolerance
;;
;; $$\text{abs} + \text{rel}\,|x|$$
;;
;; The default relative tolerance is four machine epsilons, the resolution of doubles at any scale of the root. The
;; value of $f$ never stops the search, so a function with tiny values is solved as accurately as any other.
;;
;; The calls:
;;
;; * `(find-root f lower upper)` and `(find-root f lower upper options)` return the root as a double, or a map with
;;   `:info? true`,
;; * `(find-roots f lower upper)` and `(find-roots f lower upper options)` return all the roots in the interval, a
;;   vector in ascending order (see [All the roots](#all-the-roots)),
;; * `solvers` is a map from the keywords of `:solver` to the solver functions, which take the arguments of
;;   `find-root`.

(book/parameters [{:name "`f`" :meaning "the function" :values "a function of a number returning a number, with a sign change on the interval"}
                  {:name "`lower`, `upper`" :meaning "the interval $[a, b]$" :values "finite numbers; reversed ends are swapped"}
                  {:name "`:solver`" :meaning "the method" :values "`:brent` (default), `:bisection`, `:regula-falsi`, `:illinois`, `:pegasus`, `:ridders`, `:toms748`, `:muller`, `:secant`, `:muller2`, `:newton`, `:halley`"}
                  {:name "`:absolute-accuracy`" :meaning "absolute tolerance of the root" :values "default `1e-300`"}
                  {:name "`:relative-accuracy`" :meaning "tolerance relative to the root" :values "default $4\\epsilon \\approx 8.9\\cdot 10^{-16}$"}
                  {:name "`:max-iters`" :meaning "limit of evaluations of `f`" :values "integer, default 1200; exceeding it is a failure"}
                  {:name "`:initial-value`" :meaning "the first point, strictly inside the interval" :values "number; used by `:brent`, `:muller`, `:newton`, `:halley`, ignored by the others"}
                  {:name "`:df`, `:d2f`" :meaning "the first and the second derivative for `:newton` (`:df`) and `:halley` (both)" :values (str "functions of a number, default central finite differences (see " (book/see "root_finding.clj" "Derivative methods") ")")}
                  {:name "`:info?`" :meaning "return a map instead of the root, and the status of a failure instead of throwing" :values "`false` (default), `true`"}])

;; With `:info? true` `find-root` returns a map:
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
;; * `:diverged` - an open method ran away (see [Open methods](#open-methods)).
;;
;; Without `:info?` a failure throws `ex-info` with the status in its data.

(book/examples
 (solver/find-root wallis 2.0 3.0)
 (solver/find-root wallis 2.0 3.0 {:solver :toms748})
 (solver/find-root wallis 2.0 3.0 {:solver :bisection :absolute-accuracy 1.0e-3 :relative-accuracy 0.0})
 (solver/find-root wallis 2.0 3.0 {:solver :bisection :relative-accuracy 1.0e-6})
 ((solver/solvers :ridders) wallis 2.0 3.0 {})
 (solver/find-roots m/sin 0.0 10.0))

;; Reversed ends give the same root:

(solver/find-root wallis 3.0 2.0)

;; #### The details of a solve

;; A procedure for an unknown function:
;;
;; 1. Plot $f$ or tabulate it to see the roots.
;; 2. Find an interval with a sign change, by hand or with `find-bracket` (see [Brackets](#brackets)).
;; 3. Call `find-root`, with `:info? true` to see the cost and the status.

(solver/find-root wallis 2.0 3.0 {:info? true})

;; A failure with `:info? true` and without it:

(solver/find-root wallis 3.0 4.0 {:info? true})

(try (solver/find-root wallis 3.0 4.0) (catch Exception e (ex-data e)))

;; The limit of evaluations reached by bisection:

(solver/find-root wallis 2.0 3.0 {:solver :bisection :max-iters 20 :info? true})

;; #### All the roots

;; `find-roots` divides the interval into `:samples` parts and solves every part with a sign change with `find-root`.
;; A grid point where $f = 0$ is a root. A pole (a sign change through infinity) is dropped: a solution where $|f|$ is
;; larger than at both ends of its part.

(book/parameters [{:name "`f`, `lower`, `upper`" :meaning "the function and the interval" :values "as `find-root`"}
                  {:name "`:samples`" :meaning "the number of parts" :values "integer $\\ge 1$, default 1000"}
                  {:name "`:max-iters`" :meaning "limit of evaluations per root" :values "integer, default 1200"}
                  {:name "`:absolute-accuracy`" :meaning "absolute tolerance of each root" :values "default $10^{-15}\\max(|a|, |b|)$, so the search of a pole ends quickly"}
                  {:name "other options of `find-root`" :meaning "passed to every solve" :values "`:solver`, `:relative-accuracy`, `:df`, `:d2f`; `:info?` and `:initial-value` are ignored"}])

;; It returns a vector of the roots in ascending order, empty when there is none. The poles of $\tan x$ are dropped,
;; its roots $0, \pi, 2\pi, 3\pi$ stay:

(book/examples
 (solver/find-roots m/tan 0.0 10.0)
 (solver/find-roots m/sin 0.0 10.0 {:solver :bisection :relative-accuracy 1.0e-4})
 (solver/find-roots wallis -5.0 0.0))

;; Close roots need enough parts. The function $\cos x^2 + \cos^2 x$ on $[0, 10]$ (from the Roots.jl documentation)
;; has 32 roots; 50 parts miss most of them, because a part with two roots has no sign change:

(defn close-roots [x] (+ (m/cos (* x x)) (m/sq (m/cos x))))

(charts/functions close-roots {:domain [0.0 10.0] :points (map (fn [x] [x 0.0]) (solver/find-roots close-roots 0.0 10.0))
                               :title "The 32 roots of cos x² + cos² x" :x "$x$" :y "$f(x)$"})

(book/examples
 (count (solver/find-roots close-roots 0.0 10.0))
 (count (solver/find-roots close-roots 0.0 10.0 {:samples 50}))
 (count (solver/find-roots close-roots 0.0 10.0 {:samples 10000})))

;; ## Bracketing methods

(book/defined-functions "Bracketing methods" '[brent bisection illinois pegasus regula-falsi ridders toms748 muller])

;; A bracketing method keeps an interval $[a, b]$ with $f(a) f(b) < 0$ and shrinks it. It cannot fail on a continuous
;; function with a sign change. Each takes `(solver f lower upper)` or `(solver f lower upper options)` and returns
;; the root as `find-root` does; they differ in the next point $x$ inside the bracket:
;;
;; * `(bisection f lower upper)` - the midpoint; one bit of the root per evaluation.
;; * `(regula-falsi f lower upper)` - the root of the secant through the ends. One end may stay fixed, then the
;;   convergence is slow.
;; * `(illinois f lower upper)`, `(pegasus f lower upper)` - the regula falsi with the value at a fixed end scaled
;;   down.
;; * `(ridders f lower upper)` - the root of an exponential fitted through the ends and the midpoint.
;; * `(brent f lower upper)` - inverse quadratic interpolation through the last three points, with bisection whenever
;;   it does not shrink the bracket fast enough; the default of `find-root`.
;; * `(toms748 f lower upper)` - Alefeld, Potra and Shi's Algorithm 748: inverse cubic interpolation and double-length
;;   secant steps.
;; * `(muller f lower upper)` - the root of the parabola through three points, inside the bracket.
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

(book/parameters [{:name "`f`" :meaning "the function" :values "a function of a number with a sign change on the interval"}
                  {:name "`lower`, `upper`" :meaning "the bracket $[a, b]$" :values "finite numbers"}
                  {:name "`:initial-value`" :meaning "`brent`, `muller`: the first point" :values "a number strictly inside the bracket"}
                  {:name "`:absolute-accuracy`, `:relative-accuracy`, `:max-iters`, `:info?`" :meaning "tolerances, limit and result" :values (str "as " (book/see "root_finding.clj" "Finding a root" "`find-root`"))}])

(book/examples
 (solver/bisection wallis 2.0 3.0)
 (solver/regula-falsi wallis 2.0 3.0)
 (solver/illinois wallis 2.0 3.0)
 (solver/pegasus wallis 2.0 3.0)
 (solver/ridders wallis 2.0 3.0)
 (solver/brent wallis 2.0 3.0)
 (solver/brent wallis 2.0 3.0 {:initial-value 2.1})
 (solver/toms748 wallis 2.0 3.0)
 (solver/muller wallis 2.0 3.0)
 (solver/bisection wallis 2.0 3.0 {:info? true}))

;; #### The cost on Wallis's cubic

(book/table ["solver" "root" "evaluations"]
            (for [s [:bisection :regula-falsi :illinois :pegasus :ridders :muller :brent :toms748]
                  :let [{:keys [root evaluations]} (solver/find-root wallis 2.0 3.0 {:solver s :info? true})]]
              [(name s) (format "%.16f" root) evaluations]))

;; `:initial-value` starts Brent's method near the root and saves evaluations:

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
               {:log-y? true :x "evaluation" :y "distance from the root"
                :title "Convergence of the bracketing methods on Wallis's cubic"})

;; ## Open methods

(book/defined-functions "Open methods" '[secant muller2])

;; The open methods drop the bracket to converge faster near a simple root. They suit smooth functions with a good
;; starting interval:
;;
;; * `(secant f lower upper)` - the secant step from the ends of the interval, then from the last two points
;;   (order 1.62):
;;
;;   $$x_{k+1} = x_k - f(x_k)\frac{x_k - x_{k-1}}{f(x_k) - f(x_{k-1})}$$
;;
;; * `(muller2 f lower upper)` - the root of the parabola through the last three points (order 1.84).
;;
;; They can run away from the root. The status is then `:diverged`. The secant may evaluate $f$ outside the interval,
;; but the result has to lie in it.

(book/parameters [{:name "`f`" :meaning "the function" :values "a function of a number, smooth near the root"}
                  {:name "`lower`, `upper`" :meaning "the starting points, the root inside" :values "finite numbers"}
                  {:name "`:absolute-accuracy`, `:relative-accuracy`, `:max-iters`, `:info?`" :meaning "tolerances, limit and result" :values (str "as " (book/see "root_finding.clj" "Finding a root" "`find-root`"))}])

(book/examples
 (solver/secant wallis 2.0 3.0)
 (solver/muller2 wallis 2.0 3.0)
 (solver/secant wallis 2.0 3.0 {:info? true}))

;; The secant on $\arctan 10x$ over $[-1, 3]$ overshoots on the flat tails and diverges. Brent's method keeps the
;; bracket and finds the root 0:

(book/table ["solver" "function" "root" "evaluations" "status"]
            (for [[label f] [["Wallis's cubic" wallis] ["atan 10x" (fn [x] (m/atan (* 10.0 x)))]]
                  s [:secant :muller2 :brent]
                  :let [[a b] (if (= label "Wallis's cubic") [2.0 3.0] [-1.0 3.0])
                        {:keys [root evaluations status]} (solver/find-root f a b {:solver s :info? true})]]
              [(name s) label (format "%.12f" root) evaluations (name status)]))

;; ## Derivative methods

(book/defined-functions "Derivative methods" '[newton halley])

;; Newton's and Halley's methods use the derivatives of $f$ for quadratic and cubic convergence. They pay off when the
;; derivatives are cheap or known:
;;
;; * `(newton f lower upper)`, `(newton f lower upper options)` - the tangent step with $f'$ (`:df`):
;;
;;   $$x_{k+1} = x_k - \frac{f}{f'}$$
;;
;; * `(halley f lower upper)`, `(halley f lower upper options)` - the step with $f'$ and $f''$ (`:df`, `:d2f`):
;;
;;   $$x_{k+1} = x_k - \frac{2 f f'}{2 f'^2 - f f''}$$
;;
;; Both keep the bracket. A step outside it, or a zero or invalid derivative, is replaced by bisection.

(book/parameters [{:name "`f`" :meaning "the function" :values "a function of a number with a sign change on the interval"}
                  {:name "`lower`, `upper`" :meaning "the bracket" :values "finite numbers"}
                  {:name "`:df`" :meaning "the derivative $f'$" :values "a function of a number; default central finite differences of `f`, their evaluations counted"}
                  {:name "`:d2f`" :meaning "`halley`: the second derivative $f''$" :values "a function of a number; default finite differences"}
                  {:name "`:initial-value`" :meaning "the first point" :values "a number strictly inside the bracket"}
                  {:name "`:absolute-accuracy`, `:relative-accuracy`, `:max-iters`, `:info?`" :meaning "tolerances, limit and result" :values (str "as " (book/see "root_finding.clj" "Finding a root" "`find-root`"))}])

;; The derivatives can come from three sources:
;;
;; * written by hand: $f'(x) = 3x^2 - 2$, $f''(x) = 6x$ for Wallis's cubic,
;; * finite differences of [Derivatives](calculus.derivatives.html), `calc/derivative`, for any function,
;; * [Automatic differentiation](calculus.autodiff.html), `ad/derivative`, exact, for a function written with the
;;   `ad/` operations (which also accept plain numbers, so the same function is the `f` of the solver).

(def wallis-df (fn [x] (- (* 3.0 x x) 2.0)))
(def wallis-d2f (fn [x] (* 6.0 x)))
(defn wallis-ad [x] (ad/- (ad/* x x x) (ad/* 2.0 x) 5.0))

(book/examples
 (solver/newton wallis 2.0 3.0)
 (solver/newton wallis 2.0 3.0 {:df wallis-df})
 (solver/newton wallis 2.0 3.0 {:df (calc/derivative wallis)})
 (solver/newton wallis-ad 2.0 3.0 {:df (ad/derivative wallis-ad)})
 (solver/halley wallis 2.0 3.0 {:df wallis-df :d2f wallis-d2f})
 (solver/halley wallis-ad 2.0 3.0 {:df (ad/derivative wallis-ad) :d2f (ad/derivative wallis-ad 2)}))

;; The cost of each source. `:evaluations` counts the calls of `f` by the solver: the default derivatives are counted,
;; the calls of `f` inside a `:df` given as `calc/derivative` are not, so that row hides two calls per step:

(book/table ["solver" "derivatives" "root" "evaluations"]
            (for [[s label f options] [[:newton "default (finite differences)" wallis {}]
                                       [:newton "`:df` by hand" wallis {:df wallis-df}]
                                       [:newton "`:df` by `calc/derivative`" wallis {:df (calc/derivative wallis)}]
                                       [:newton "`:df` by `ad/derivative`" wallis-ad {:df (ad/derivative wallis-ad)}]
                                       [:newton "`:df` by hand, `:initial-value 2.9`" wallis {:df wallis-df :initial-value 2.9}]
                                       [:halley "default (finite differences)" wallis {}]
                                       [:halley "`:df`, `:d2f` by hand" wallis {:df wallis-df :d2f wallis-d2f}]
                                       [:halley "`:df`, `:d2f` by `ad/derivative`" wallis-ad {:df (ad/derivative wallis-ad)
                                                                                             :d2f (ad/derivative wallis-ad 2)}]]
                  :let [{:keys [root evaluations]} (solver/find-root f 2.0 3.0 (assoc options :solver s :info? true))]]
              [(name s) label (format "%.16f" root) evaluations]))

;; ## Fixed points

(book/defined-functions "Fixed points" '[fixed-point])

;; `fixed-point` solves $g(x) = x$, the natural form of many equilibrium and self-consistency equations. The calls
;; `(fixed-point g x0)` and `(fixed-point g x0 options)` return the fixed point as a double, or the map of `find-root`
;; with `:info? true`. Two methods:
;;
;; * **plain (Picard) iteration** (the default) repeats
;;
;;   $$x_{k+1} = g(x_k)$$
;;
;; * **Steffensen's method** (`:steffensen? true`) applies Aitken's $\Delta^2$ extrapolation to every three values
;;   $x_k, g(x_k), g(g(x_k))$. With the forward differences $\Delta x_k = x_{k+1} - x_k$ and
;;   $\Delta^2 x_k = x_{k+2} - 2x_{k+1} + x_k$ the extrapolated value is $x_k - (\Delta x_k)^2 / \Delta^2 x_k$:
;;
;;   $$x_{k+1} = x_k - \frac{(g(x_k) - x_k)^2}{g(g(x_k)) - 2g(x_k) + x_k}$$
;;
;; Near a fixed point $x^*$ the error of the plain iteration is multiplied by $g'(x^*)$ in every step:
;;
;; * $|g'(x^*)| < 1$ - an **attractor**: the error shrinks, linearly with the rate $|g'(x^*)|$,
;; * $|g'(x^*)| > 1$ - a **repeller**: the error grows and the iteration runs away, from any start except $x^*$.
;;
;; Steffensen's method converges quadratically near a simple fixed point, attracting or repelling. The step size is
;; the only stopping rule, so a slow iteration stops with an error larger than the tolerance.

(book/parameters [{:name "`g`" :meaning "the function" :values "a function of a number returning a number"}
                  {:name "`x0`" :meaning "the start" :values "a finite number"}
                  {:name "`:steffensen?`" :meaning "Aitken's extrapolation, two evaluations per step" :values "`false` (default) - plain iteration, `true` - Steffensen's method"}
                  {:name "`:absolute-accuracy`, `:relative-accuracy`" :meaning "the tolerance of the step" :values "as in `find-root`"}
                  {:name "`:max-iters`" :meaning "limit of evaluations" :values "integer, default 1200"}
                  {:name "`:info?`" :meaning "return the map of `find-root`" :values "`false` (default), `true`"}])

;; The solution of $\cos x = x$, the Dottie number $0.7390851332151607\dots$:

(book/examples
 (solver/fixed-point m/cos 1.0)
 (solver/fixed-point m/cos 1.0 {:steffensen? true})
 (solver/fixed-point m/cos 1.0 {:relative-accuracy 1.0e-6}))

;; $\cos$ attracts: $|g'(x^*)| = \sin 0.739 \approx 0.67$, the staircase spirals into the crossing. $2x$ repels its
;; fixed point 0: $|g'| = 2$, the staircase leaves it:

(charts/arrange [(charts/cobweb m/cos 0.1 {:domain [0.0 1.2] :steps 8 :label "cos x"
                                           :title "cos x: an attracting fixed point" :x "$x$" :y "$y$"})
                 (charts/cobweb (fn [x] (* 2.0 x)) 0.1 {:domain [-0.2 2.0] :y-domain [-0.2 2.0] :steps 4 :label "2x"
                                                        :title "2x: a repelling fixed point" :x "$x$" :y "$y$"})]
                {:columns 2 :height 500})

(book/table ["function and options" "root" "evaluations" "status"]
            (for [[label g options] [["$\\cos x$" m/cos {}]
                                     ["$\\cos x$" m/cos {:steffensen? true}]
                                     ["$\\cos x$" m/cos {:relative-accuracy 1.0e-6}]
                                     ["$\\cos x$" m/cos {:max-iters 10}]
                                     ["$2x$" (fn [x] (* 2.0 x)) {}]
                                     ["$2x$" (fn [x] (* 2.0 x)) {:steffensen? true}]]
                  :let [{:keys [root evaluations status]} (solver/fixed-point g 1.0 (assoc options :info? true))]]
              [(str label " " options) (format "%.16f" root) evaluations (name status)]))

;; The plain iteration of $2x$ diverges. Steffensen's method finds the repelling fixed point 0 in a few steps: the
;; extrapolation of $1, 2, 4$ is exactly 0.

;; ## Brackets

(book/defined-functions "Brackets" '[find-bracket])

;; The bracketing methods need an interval with a sign change. `(find-bracket f x0)` and
;; `(find-bracket f x0 options)` search one around the point $x_0$: the end with the smaller $|f|$ moves out by a
;; growing step. They return a vector `[a b]` with a sign change, ready for `find-root`, and throw when the search
;; fails.

(book/parameters [{:name "`f`" :meaning "the function" :values "a function of a number"}
                  {:name "`x0`" :meaning "the point" :values "a finite number"}
                  {:name "`:step`" :meaning "half-width of the first interval" :values "positive, default $0.1\\max(1, |x_0|)$"}
                  {:name "`:factor`" :meaning "growth of the interval per step" :values "$> 1$, default 1.6"}
                  {:name "`:lower`, `:upper`" :meaning "limits of the search" :values "numbers, default none"}
                  {:name "`:max-iters`" :meaning "limit of evaluations" :values "integer, default 200"}])

(book/examples
 (solver/find-bracket wallis 0.0)
 (solver/find-bracket wallis 0.0 {:step 1.0})
 (solver/find-bracket wallis 0.0 {:factor 3.0})
 (apply solver/find-root wallis (solver/find-bracket wallis 0.0)))

;; A search limited to $[-1, 1]$, where Wallis's cubic has no sign change:

(try (solver/find-bracket wallis 0.0 {:lower -1.0 :upper 1.0 :max-iters 50}) (catch Exception e (ex-data e)))

;; ## Polynomials

(book/defined-functions "Polynomials" '[quadratic cubic polyroot])

;; Polynomial equations have dedicated solvers, which need no interval and find every root:
;;
;; * `(quadratic a b c)` returns the real roots of $ax^2 + bx + c$: a `Vec2` in ascending order, `NaN` in the places
;;   of missing roots,
;; * `(cubic a b c d)` returns the real roots of $ax^3 + bx^2 + cx + d$: a `Vec3` in the same way,
;; * `(polyroot coeffs)` and `(polyroot coeffs options)` return all the complex roots of $c_0 + c_1 z + \dots + c_n z^n$:
;;   a vector of the $n$ roots as `Vec2` (complex numbers), the real ones first in ascending order.
;;
;; The quadratic formula is evaluated without cancellation and with the coefficients scaled by a power of two, so no
;; overflow occurs:
;;
;; $$x_1 = \frac{-b - \operatorname{sign}(b)\sqrt{b^2 - 4ac}}{2a}, \qquad x_2 = \frac{c}{a x_1}$$
;;
;; The cubic is solved by bracketing its monotone parts in the scale of each group of roots. `polyroot` uses the FPML
;; algorithm (Cameron 2019), a simultaneous Aberth-Ehrlich iteration started from the Newton polygon of the
;; coefficients.

(book/parameters [{:name "`a`, `b`, `c`, `d`" :meaning "`quadratic`, `cubic`: the coefficients, the highest power first" :values "numbers; `a = 0` lowers the degree"}
                  {:name "`coeffs`" :meaning "`polyroot`: $c_0, \\dots, c_n$ in ascending order" :values "a sequence or array of reals, `Vec2` or `[re im]` (complex), or a polynomial object of `fastmath.polynomials`"}
                  {:name "`:max-iters`" :meaning "`polyroot`: limit of sweeps over the roots" :values "integer, default 1200"}
                  {:name "`:info?`" :meaning "`polyroot`: return a map with the accuracy of each root" :values "`false` (default), `true`"}])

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

;; `polyroot` accepts the polynomial objects of [Polynomials](polynomials.html) directly. The roots of the Chebyshev
;; polynomial $T_5$ are the Chebyshev nodes $\cos\frac{(2k - 1)\pi}{10}$:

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
                         {:domain {:x [-1.6 1.6] :y [-1.6 1.6]} :points (solver/polyroot septic)
                          :title "The roots of z⁷ - 2z³ + z - 1"})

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

;; A multiple root of a general function slows every solver, and a root of even multiplicity cannot be bracketed:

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
(defn root-panels [problems title]
  (charts/panels (mapv (juxt root-facet :f) problems)
                 {:domains (into {} (map (fn [{:keys [id bracket] :as p}] [(root-facet p) (get display-domains id bracket)])) problems)
                  :facet-points (into {} (map (fn [{:keys [root] :as p}] [(root-facet p) [[root 0.0]]])) problems)
                  :columns 3 :height 800 :title title :x "$x$" :y "$f(x)$"}))

(root-panels (take 15 problems/roots) "The test functions (1 of 2)")

(root-panels (drop 15 problems/roots) "The test functions (2 of 2)")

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

;; The median and the largest error of each solver over the 31 problems (a failure, and an error above 1, count as 1):

(charts/error-dots (data/error-quantiles-scalar root-comparison)
                   {:title "Errors of the solvers on the Alefeld-Potra-Shi problems" :x "absolute error (log scale)"})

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

(def q975 (solver/find-root (fn [q] (- (r/cdf normal q) 0.975)) -10.0 10.0))

q975

(r/icdf normal 0.975)

(charts/functions [["F(q)" (fn [q] (r/cdf normal q))] ["p = 0.975" (constantly 0.975)]]
                  {:domain [-4.0 4.0] :points [[q975 0.975]]
                   :title "The 0.975 quantile of the standard normal distribution" :x "$q$" :y "$F(q)$"})

;; #### Kepler's equation

;; The eccentric anomaly $E$ of an orbit with the eccentricity $e$ and the mean anomaly $M$ solves
;; $E - e \sin E = M$. The derivative $1 - e\cos E$ is known, so Newton's method needs few evaluations. $E$ lies in
;; $[M - e, M + e]$:

(defn eccentric-anomaly [e M]
  (solver/find-root (fn [E] (- E (* e (m/sin E)) M)) (- M e) (+ M e)
                    {:solver :newton :df (fn [E] (- 1.0 (* e (m/cos E))))}))

(eccentric-anomaly 0.5 1.0)

(let [E (eccentric-anomaly 0.5 1.0)] (- E (* 0.5 (m/sin E))))

;; The eccentric anomaly over a whole orbit for three eccentricities; the larger $e$, the farther $E$ from $M$:

(charts/functions (vec (for [e [0.2 0.5 0.9]] [(str "e = " e) (fn [M] (eccentric-anomaly e M))]))
                  {:domain [0.0 m/TWO_PI] :title "The eccentric anomaly E against the mean anomaly M"
                   :x "$M$" :y "$E$"})

;; ## Reference

(reference/reference)
