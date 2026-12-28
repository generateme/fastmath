^:kindly/hide-code
(ns calculus.integration
  (:require [fastmath.calculus :as calc]
            [fastmath.core :as m]
            [fastmath.interpolation :as interp]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.problems :as problems]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.calculus)

;; # Univariate integration {.unnumbered}

;; Definite integrals $\int_a^b f(x)\,dx$ of functions of one variable, and integrals of sampled data. Use them when
;; the antiderivative is unknown or has no closed form: probabilities and moments of densities, areas, arc lengths,
;; averages, normalising constants. The page covers:
;;
;; * **`integrate`**: the entry point, tolerances, limits, infinite bounds, the details of a result.
;; * **Integrators**: the six rules of `:integrator` with their options and their convergence.
;; * **Integration of samples**: `integrate-samples`, the trapezoid and Simpson rules on data, running integrals.
;; * **Comparison** of the integrators on integrals with closed forms, and **Use cases** (moments of a density, arc
;;   length).
;;
;; The methods:
;;
;; * `:gauss-kronrod` (default) - adaptive Gauss-Kronrod quadrature: divides the interval where the error is large,
;;   estimates its error, handles singularities at the ends and infinite bounds,
;; * `:gauss-legendre` - the Gauss-Legendre rule on $2^k$ equal pieces, exact for polynomials of degree $2n-1$ on a
;;   piece,
;; * `:romberg` - the trapezoid rule with halved steps, extrapolated to the step 0,
;; * `:simpson` - parabolas through consecutive points, halved steps,
;; * `:trapezoid` - segments between the points, halved steps,
;; * `:midpoint` - the value in the middle of each step, steps divided by three,
;; * `integrate-samples` with `:method :trapezoid` or `:simpson` - the same rules on fixed samples $(x_i, y_i)$.

(require '[fastmath.calculus :as calc])

;; ## `integrate`

(book/defined-functions "`integrate`" '[integrate])

;; `integrate` is the entry point for every univariate integral. It evaluates $f$ at chosen points and sums the
;; weighted values. The option `:integrator` selects the rule:
;;
;; $$\int_a^b f(x)\,dx \approx \sum_{i} w_i\, f(x_i)$$
;;
;; The default `:gauss-kronrod` rule is adaptive: it refines the points where the error is large and estimates its
;; own error. The other five rules come from Apache Commons Math and refine everywhere (see [Integrators](#integrators)). Every
;; rule stops when its error measure meets the tolerance
;;
;; $$E \le \max(\text{rel}\,|I|, \text{abs})$$
;;
;; or when a limit of iterations or evaluations is reached. An infinite bound is replaced by a finite one with a
;; substitution $x = x(t)$, and the integrand by $f(x(t))\,x'(t)$:
;;
;; $$[a, \infty):\ x = a + \frac{t}{1 - t},\ \ x' = \frac{1}{(1-t)^2},\ \ t \in [0, 1)$$
;;
;; $$(-\infty, b]:\ x = b + \frac{t}{1 + t},\ \ x' = \frac{1}{(1+t)^2},\ \ t \in (-1, 0]$$
;;
;; $$(-\infty, \infty):\ x = \frac{t}{1 - t^2},\ \ x' = \frac{1 + t^2}{(1-t^2)^2},\ \ t \in (-1, 1)$$
;;
;; Reversed bounds change the sign of the result.
;;
;; The calls:
;;
;; * `(integrate f)` - over $[0, 1]$,
;; * `(integrate f lower upper)` and `(integrate f lower upper options)` - over $[a, b]$, returning the integral as a
;;   double, or a map with `:info? true`.

(book/parameters [{:name "`f`" :meaning "the integrand" :values "a function of a double returning a double, finite inside the interval"}
                  {:name "`lower`, `upper`" :meaning "the bounds $a$, $b$" :values "numbers, `##-Inf`, `##Inf` (default `0.0`, `1.0`)"}
                  {:name "`:integrator`" :meaning "the rule" :values "`:gauss-kronrod` (default), `:gauss-legendre`, `:romberg`, `:simpson`, `:midpoint`, `:trapezoid` (see [Integrators](#integrators)), or a Commons Math `UnivariateIntegrator` instance, which keeps its own tolerances and limits (only `:max-evals` and `:info?` apply)"}
                  {:name "`:rel`" :meaning "relative tolerance" :values "default `1e-8` (Gauss-Kronrod), `1e-6` (the others)"}
                  {:name "`:abs`" :meaning "absolute tolerance" :values "default `1e-8` (Gauss-Kronrod), `1e-15` (the others)"}
                  {:name "`:max-iters`" :meaning "limit of iterations" :values "integer, default 64 (32 for Romberg)"}
                  {:name "`:max-evals`" :meaning "limit of calls of `f`" :values "integer, default `Integer/MAX_VALUE` (Gauss-Kronrod), $10^7$ (the others)"}
                  {:name "`:info?`" :meaning "return a map with the details instead of the value" :values "`false` (default), `true`"}])

;; The options of single integrators are described in [Integrators](#integrators). With `:info? true` `integrate`
;; returns a map:
;;
;; * `:result` - the value of the integral,
;; * `:error` - the error estimate (Gauss-Kronrod only),
;; * `:iterations` - the number of iterations (divisions for Gauss-Kronrod, refinements for the others),
;; * `:evaluations` - the number of calls of `f`,
;; * `:subdivisions` - the final number of intervals (Gauss-Kronrod only),
;; * `:integrator` - the integrator (the Commons Math rules only),
;; * `:fail?` - `false`, or `:max-iters` or `:max-evals` when that limit stopped the computation.
;;
;; A reached limit is not an exception. Gauss-Kronrod then returns its best estimate, the other rules `NaN`.

(book/examples
 (calc/integrate m/sin 0.0 m/PI)
 (calc/integrate m/sq)
 (calc/integrate m/sin m/PI 0.0)
 (calc/integrate (fn [x] (/ (m/sqrt x))) 0.0 1.0)
 (calc/integrate (fn [x] (m/exp (- (* x x)))) ##-Inf ##Inf)
 (calc/integrate m/sin 0.0 m/PI {:integrator :romberg})
 (calc/integrate m/sin 0.0 m/PI {:rel 1.0e-3 :abs 0.0}))

;; #### The details of an integral

;; A procedure to check a result:
;;
;; 1. Integrate with `:info? true`.
;; 2. Check `:fail?`: a reached limit means the result did not converge.
;; 3. Compare `:error` with the required accuracy.
;; 4. When the result is not good enough, raise the limits or change the rule.

;; The integral of $e^{-x^2}$ over the real line, $\sqrt{\pi} \approx 1.7724538509$:

(calc/integrate (fn [x] (m/exp (- (* x x)))) ##-Inf ##Inf {:info? true})

;; The same integral with Romberg's rule, which reports no error estimate:

(calc/integrate (fn [x] (m/exp (- (* x x)))) ##-Inf ##Inf {:integrator :romberg :info? true})

;; #### Limits

;; `:max-iters` limits the iterations, `:max-evals` the calls of $f$. The singular $1/\sqrt{x}$ needs more than 5
;; divisions of the Gauss-Kronrod rule. The slowly converging $x^{-0.9}$ exhausts 1000 evaluations of Romberg's rule:

(calc/integrate (fn [x] (/ (m/sqrt x))) 0.0 1.0 {:max-iters 5 :info? true})

(calc/integrate (fn [x] (m/pow x -0.9)) 0.0 1.0 {:integrator :romberg :max-evals 1000 :info? true})

;; ## Integrators

;; The six rules of `:integrator`, each with its own options:
;;
;; * `:gauss-kronrod` - the default and the most reliable, adaptive, with an error estimate,
;; * `:gauss-legendre`, `:romberg`, `:simpson`, `:trapezoid`, `:midpoint` - the rules of Apache Commons Math, refined
;;   everywhere until two successive estimates agree; they suit smooth integrands on finite intervals.

;; ### Gauss-Kronrod

;; The adaptive Gauss-Kronrod rule (a port of QuadGK.jl) handles singularities at the ends, infinite bounds, kinks and
;; peaks. Its rule of order $n$ evaluates $f$ at $2n + 1$ points of an interval $[a, b]$, the nodes $x_i$ of $[-1, 1]$
;; mapped to $\frac{b-a}{2}x_i + \frac{a+b}{2}$:
;;
;; * the $n$ Gauss points give the Gauss rule $G_n$, exact for polynomials of degree $2n - 1$,
;; * all the points give the Kronrod rule $K_{2n+1}$, exact up to degree $3n + 1$.
;;
;; The difference is the error estimate of the interval:
;;
;; $$E = |K_{2n+1} - G_n|$$
;;
;; The interval with the largest error is divided in two until the sum of the errors meets the tolerance. The points
;; never include the ends, so an integrand infinite at an end is accepted.

(book/parameters [{:name "`:integration-points`" :meaning "the order $n$ of the rule, $2n + 1$ points" :values "integer $\\ge 1$, default 7 (the 15-point rule)"}
                  {:name "`:initdiv`" :meaning "equal pieces of the interval at the start" :values "integer $\\ge 1$, default 1"}
                  {:name "`:points`" :meaning "break points inside the interval, divided at the start" :values "sequence of numbers in the variable of the integrand, outside points ignored"}
                  {:name "`:peak-guard`" :meaning "default `:abs` 0: accept only a relative error" :values "`false` (default), `true`"}])

;; #### Order of the rule

;; A higher order needs fewer divisions on smooth integrands. The evaluations and errors of $\int_0^1 e^x dx$ at the
;; tolerance $10^{-14}$:

(book/table ["`:integration-points`" "evaluations" "error"]
            (for [n [1 2 3 7 15]
                  :let [{:keys [evaluations result]} (calc/integrate m/exp 0.0 1.0 {:integration-points n :rel 1.0e-14
                                                                                    :info? true})]]
              [n evaluations (format "%.1e" (m/abs (- result (m/dec m/E))))]))

;; #### Break points and initial division

;; A kink or a jump at a known point slows the rule, which has to locate it by halving. `:points` divides the interval
;; at given points at the start, `:initdiv` into equal pieces. The kink of $|x - 1/e|$ on $[0, 1]$, with the exact
;; integral $\frac{1}{2}\left(e^{-2} + (1 - e^{-1})^2\right)$:

(def kink (fn [x] (m/abs (- x (/ m/E)))))

(book/table ["options" "result" "evaluations"]
            (for [options [{} {:points [(/ m/E)]} {:initdiv 10}]
                  :let [{:keys [result evaluations]} (calc/integrate kink 0.0 1.0 (assoc options :info? true))]]
              [(str options) (format "%.15f" result) evaluations]))

;; With the break point both pieces are polynomials and one application of the rule on each is exact. Equal pieces help
;; only when a division falls on the kink. Here ten pieces cost more than none.

;; #### Missed peaks

(book/possible-issue "a peak between the first points"
                     "The first 15 points on $[0, 10]$ miss the narrow peak $e^{-((x - 7.3)/0.01)^2}$, whose integral is $0.01\\sqrt{\\pi} \\approx 0.0177$. The estimate is almost zero, below the default absolute tolerance $10^{-8}$, so it is accepted. `:peak-guard` sets the absolute tolerance to 0: the rule divides until the relative error is met and finds the peak. A break point or an initial division near the peak works too. An integral equal to 0 is not accepted with `:peak-guard` before `:max-iters` is reached."
                     (book/table ["options" "result" "evaluations"]
                                 (for [options [{} {:peak-guard true} {:initdiv 20} {:points [7.3]}]
                                       :let [{:keys [result evaluations]}
                                             (calc/integrate (fn [x] (m/exp (- (m/sq (/ (- x 7.3) 0.01))))) 0.0 10.0
                                                             (assoc options :info? true))]]
                                   [(str options) (format "%.10g" result) evaluations])))

;; ### Gauss-Legendre

;; `:gauss-legendre` applies the $n$-point Gauss-Legendre rule (`:integration-points`, default 7) to $2^k$ equal
;; pieces, doubling them until two successive estimates agree:
;;
;; $$\int_{-1}^{1} f(x)\,dx \approx \sum_{i=1}^{n} w_i\, f(x_i)$$
;;
;; ($x_i$ - the roots of the Legendre polynomial $P_n$, $w_i$ - their weights). A piece $[a, b]$ is mapped to
;; $[-1, 1]$:
;;
;; $$\int_a^b f(x)\,dx \approx \frac{b-a}{2} \sum_{i=1}^{n} w_i\, f\!\left(\frac{b-a}{2}x_i + \frac{a+b}{2}\right)$$
;;
;; and the estimate is the sum over the pieces. It is exact for polynomials of degree $2n - 1$ and does not evaluate
;; the ends.

(book/parameters [{:name "`:integration-points`" :meaning "the number of points $n$" :values "integer $\\ge 1$, default 7"}
                  {:name "`:min-iters`" :meaning "minimum of refinements" :values "integer, default 3, below `:max-iters`"}])

(book/examples
 (calc/integrate m/exp 0.0 1.0 {:integrator :gauss-legendre})
 (calc/integrate m/exp 0.0 1.0 {:integrator :gauss-legendre :integration-points 3})
 (calc/integrate m/exp 0.0 1.0 {:integrator :gauss-legendre :min-iters 5}))

;; ### Romberg

;; `:romberg` computes the trapezoid rule $T(h)$ with the steps $h, h/2, h/4, \dots$ and extrapolates them to
;; $h \to 0$, eliminating the error terms $h^2, h^4, \dots$ one by one:
;;
;; $$R_{k,j} = R_{k,j-1} + \frac{R_{k,j-1} - R_{k-1,j-1}}{4^j - 1}$$
;;
;; It converges fast on smooth periodic or analytic integrands and evaluates the ends.

(book/parameters [{:name "`:min-iters`" :meaning "minimum of refinements" :values "integer, default 3, below `:max-iters` (default 32)"}])

(book/examples
 (calc/integrate m/exp 0.0 1.0 {:integrator :romberg})
 (calc/integrate m/exp 0.0 1.0 {:integrator :romberg :min-iters 6}))

;; #### Oscillating integrands

(book/possible-issue "agreement by chance"
                     "The first estimates of the Romberg and Simpson rules use 9 and 35 equally spaced points. On $\\cos 200x$ over $[0, 1]$ these coarse estimates agree by chance, both rules stop and report success with a wrong result. The truth is $\\sin 200/200 \\approx -0.00437$. The adaptive Gauss-Kronrod rule divides until its error estimate is small, `:min-iters` forces the classical rules to refine further."
                     (book/table ["integrator" "options" "result" "evaluations" "`:fail?`"]
                                 (for [[integrator options] [[:romberg {}] [:simpson {}] [:romberg {:min-iters 10}]
                                                             [:gauss-kronrod {}]]
                                       :let [{:keys [result evaluations fail?]}
                                             (calc/integrate (fn [x] (m/cos (* 200.0 x))) 0.0 1.0
                                                             (assoc options :integrator integrator :info? true))]]
                                   [(name integrator) (str options) (format "%.6f" result) evaluations (str fail?)])))

;; ### Simpson, trapezoid and midpoint

;; The composite Newton-Cotes rules on $m$ equal steps $h$, refined until two successive estimates agree:
;;
;; * `:trapezoid` joins the points with segments and halves the step,
;; * `:simpson` fits parabolas through three consecutive points and halves the step,
;; * `:midpoint` takes the value in the middle of each step and divides the step by three.
;;
;; $$T = h\left(\tfrac{1}{2}f_0 + f_1 + \dots + f_{m-1} + \tfrac{1}{2}f_m\right) \qquad S = \frac{h}{3}\left(f_0 + 4f_1 + 2f_2 + 4f_3 + \dots + f_m\right)$$
;;
;; Their errors fall like $h^2$ (trapezoid, midpoint) and $h^4$ (Simpson) on smooth integrands. The trapezoid and
;; Simpson rules evaluate the ends.

(book/parameters [{:name "`:min-iters`" :meaning "minimum of refinements" :values "integer, default 3, at least 2 for `:simpson` and `:midpoint`, below `:max-iters`"}])

(book/examples
 (calc/integrate m/exp 0.0 1.0 {:integrator :trapezoid})
 (calc/integrate m/exp 0.0 1.0 {:integrator :simpson})
 (calc/integrate m/exp 0.0 1.0 {:integrator :simpson :min-iters 6})
 (calc/integrate m/exp 0.0 1.0 {:integrator :midpoint}))

;; ### Convergence

;; The error against the number of evaluations, for tolerances `:rel` from $10^{-2}$ to $10^{-12}$ (with `:abs 0` and
;; at most $10^6$ evaluations), on four integrands:
;;
;; * `exp-cos` - a smooth integrand, $\int_0^{\pi/2} e^t\cos t\,dt = \frac{e^{\pi/2} - 1}{2}$,
;; * `quarter-circle` - a singular derivative at an end, $\int_0^1 \sqrt{1-t^2}\,dt = \frac{\pi}{4}$,
;; * `half-gaussian` - an infinite interval, $\int_0^\infty e^{-t^2/2}\,dt = \sqrt{\pi/2}$,
;; * `cos-200` - an oscillating integrand, $\int_0^1 \cos 200x\,dx = \frac{\sin 200}{200}$.

^:kindly/hide-code
(def integrators [:gauss-kronrod :gauss-legendre :romberg :simpson :midpoint :trapezoid])

^:kindly/hide-code
(defn problem [id] (first (filter #(= id (:id %)) problems/integrals-1d)))

^:kindly/hide-code
(def convergence
  (vec (for [id [:exp-cos :quarter-circle :half-gaussian :cos-200]
             :let [{:keys [f lower upper truth]} (problem id)]]
         [(name id) (vec (for [integrator integrators]
                       [(name integrator)
                        (->> (range 2 13)
                             (keep (fn [k] (let [{:keys [result evaluations]}
                                                 (calc/integrate f lower upper {:integrator integrator :info? true
                                                                                :rel (m/pow 10.0 (- k)) :abs 0.0
                                                                                :max-evals 1000000})]
                                             (when (m/valid-double? result)
                                               [evaluations (m/abs (- result truth))]))))
                             distinct
                             (sort-by first))]))])))

(charts/series-panels convergence {:log-x? true :log-y? true :x "evaluations" :y "absolute error" :columns 2
                                   :height 700 :title "Error against evaluations of the six integrators"})

;; The panels show:
;;
;; * Gauss-Kronrod and Gauss-Legendre reach the rounding level on the smooth integrand with a few dozen evaluations.
;; * The singular derivative of $\sqrt{1-t^2}$ at 1 slows every rule. The adaptive Gauss-Kronrod rule refines only
;;   near the end and stays the cheapest.
;; * Romberg and Simpson stop on $\cos 200x$ with a wrong value at loose tolerances (see
;;   [Oscillating integrands](#oscillating-integrands)).

;; ## Integration of samples

(book/defined-functions "Integration of samples" '[integrate-samples])

;; `integrate-samples` integrates values $y_i$ known only at points $x_i$: measurements, the output of a simulation, a
;; tabulated function. It gives the total integral or the running integral at every sample. The composite trapezoid
;; rule joins the samples with segments, the composite Simpson rule fits a parabola through every three consecutive
;; samples:
;;
;; $$\int_{x_0}^{x_n} y\,dx \approx \sum_{i=0}^{n-1} \frac{x_{i+1} - x_i}{2}\,(y_i + y_{i+1})$$
;;
;; $$\int_{x_0}^{x_2} y\,dx \approx \frac{h}{3}\,(y_0 + 4y_1 + y_2), \qquad h = x_1 - x_0 = x_2 - x_1$$
;;
;; The second form is for equal spacing. Unequal spacing and an even number of samples have corrected weights. The
;; results are those of scipy's `trapezoid`, `simpson`, `cumulative_trapezoid` and `cumulative_simpson`.

(book/parameters [{:name "`ys`" :meaning "the samples $y_i$" :values "a sequence or `double[]` of numbers"}
                  {:name "`x-or-dx`" :meaning "the points $x_i$, or their equal spacing" :values "a sequence of numbers as long as `ys`, or a number (default `1.0`)"}
                  {:name "`:method`" :meaning "the rule" :values "`:trapezoid` (default) - segments between the samples; `:simpson` - parabolas through three consecutive samples"}
                  {:name "`:cumulative?`" :meaning "return the running integral" :values "`false` (default), `true`"}])

;; It returns the integral as a double, or with `:cumulative? true` a vector as long as `ys`: the integral from the
;; first sample to each sample, starting with 0.

(book/examples
 (calc/integrate-samples [0 1 4 9 16])
 (calc/integrate-samples [0 1 4 9 16] 1.0 {:method :simpson})
 (calc/integrate-samples [0 1 4 9 16] [0 1 2 3 4] {:cumulative? true})
 (calc/integrate-samples [0 1 4 9 16] 0.5 {:method :simpson :cumulative? true}))

;; The calls:
;;
;; * `(integrate-samples ys)` - samples with the spacing 1,
;; * `(integrate-samples ys x-or-dx)` and `(integrate-samples ys x-or-dx options)` - with the points or the spacing.
;;
;; The samples above are $x^2$ at $0, 1, \dots, 4$. The Simpson rule is exact for this quadratic (the integral is
;; $64/3$), the trapezoid rule overestimates it.

;; #### A running integral

;; The running integral of $\cos x$ sampled at 9 irregular points (joined by segments), against $\sin x$:

(def sample-xs [0.0 0.3 0.9 1.4 2.2 2.8 3.5 4.4 5.0])
(def sample-ys (map m/cos sample-xs))

(data/data-table {:x sample-xs :y (map #(format "%.5f" %) sample-ys)})

(defn cumulative-points
  [method]
  (map vector sample-xs (calc/integrate-samples sample-ys sample-xs {:method method :cumulative? true})))

(charts/panels [["trapezoid" [["running integral" (apply interp/linear (apply map vector (cumulative-points :trapezoid)))]]]
                ["simpson" [["running integral" (apply interp/linear (apply map vector (cumulative-points :simpson)))]]]]
               {:truth m/sin :domain [0.0 5.0] :title "Running integrals of cos from 9 samples against sin"
                :x "$x$" :y "$\\int_0^x \\cos t\\,dt$"})

;; ## Comparison

;; The six integrators with their default options (and at most $10^6$ evaluations) on univariate integrals with closed
;; forms:
;;
;; * smooth integrands,
;; * singularities at an end (`endpoint`),
;; * infinite intervals,
;; * an oscillating integrand.
;;
;; Most of the integrals are from the test set of Bailey, Jeyabalan and Li (2005).

(book/table ["id" "integral" "kind"] (map (fn [{:keys [id label kind]}] [(name id) label (name kind)]) problems/integrals-1d))

;; The integrands, each on the interval given in its title (the singular ends and the infinite intervals are cut):

^:kindly/hide-code
(defn display-label [{:keys [id display]}] (format "%s on [%.3g, %.3g]" (name id) (double (first display)) (double (second display))))

(charts/panels (mapv (juxt display-label :f) problems/integrals-1d)
               {:domains (into {} (map (juxt display-label :display)) problems/integrals-1d)
                :columns 3 :height 800 :x "$x$" :y "$f(x)$" :title "The integrands of the comparison"})

^:kindly/hide-code
(def comparison
  (vec (for [{:keys [id f lower upper truth kind]} problems/integrals-1d
             integrator integrators
             :let [{:keys [result evaluations]} (calc/integrate f lower upper {:integrator integrator :info? true
                                                                                :max-evals 1000000})]]
         {:method (name integrator) :problem id :kind kind :value result :truth truth :evaluations evaluations})))

;; The integrators sorted by the number of integrals with an error at most $10^{-6}$, then by the evaluations of all
;; runs:

(book/table ["integrator" "solved" "largest error of the solved" "evaluations"] (data/errors-summary comparison 1.0e-6))

;; The largest error of each integrator per kind of integral (a failure and an error above 1 are drawn at 1):

(charts/error-dots (data/error-measures-scalar comparison (comp name :kind))
                   {:title "Largest error per kind of integral" :x "absolute error (log scale)"})

;; The absolute error of each integral ("failed": `NaN`, a reached limit):

(let [summary-order (map first (data/errors-summary comparison 1.0e-6))
      by-key (into {} (map (juxt (juxt :method :problem) identity)) comparison)]
  (book/table (cons "id" summary-order)
              (for [{:keys [id]} problems/integrals-1d]
                (cons (name id) (for [method summary-order
                                      :let [{:keys [value truth]} (by-key [method id])]]
                                  (if (m/valid-double? value) (format "%.1e" (m/abs (- value truth))) "failed"))))))

;; The results:
;;
;; * Gauss-Kronrod solves every integral with a few hundred to two thousand evaluations.
;; * The rules which evaluate the ends fail at the endpoint singularities and on the infinite intervals with singular
;;   integrands.
;; * Gauss-Legendre does not evaluate the ends and gives four to five digits there.
;; * `:midpoint` needs more than $10^6$ evaluations for most integrals.

;; ## Use cases

;; #### Moments of a density

;; The density $p(x) \propto x^2 e^{-x}$ on $[0, \infty)$ is known up to its normalising constant $Z$. The procedure:
;;
;; 1. Integrate the unnormalised density to get $Z$ (here $\Gamma(3) = 2$).
;; 2. Divide to get the density $p$.
;; 3. Integrate $x\,p(x)$ for the mean and $x^2 p(x)$ for the second moment, which gives the variance (here 3 and 3).

(def unnormalised (fn [x] (* x x (m/exp (- x)))))

(def Z (calc/integrate unnormalised 0.0 ##Inf))

(defn density [x] (/ (unnormalised x) Z))

(def mean (calc/integrate (fn [x] (* x (density x))) 0.0 ##Inf))

(def variance (- (calc/integrate (fn [x] (* x x (density x))) 0.0 ##Inf) (* mean mean)))

[Z mean variance]

;; The normalising constant $Z$ is the shaded area under the unnormalised density:

(charts/area unnormalised {:domain [0.0 15.0] :shade "Z" :title "The area Z under x² exp(-x)" :x "$x$"
                           :y "$x^2 e^{-x}$"})

;; #### Arc length

;; The length of a curve $y = g(x)$ over $[a, b]$ is $\int_a^b \sqrt{1 + g'(x)^2}\,dx$. For $g = \sin$ over
;; $[0, \pi]$, with the derivative $\cos$, the length is $3.820197789\dots$:

(defn arc-integrand [x] (m/sqrt (inc (m/sq (m/cos x)))))

(calc/integrate arc-integrand 0.0 m/PI)

;; The length is the shaded area under the integrand $\sqrt{1 + \cos^2 x}$:

(charts/area [["sqrt(1 + cos² x)" arc-integrand]] {:domain [0.0 m/PI] :shade "length"
                                                   :title "The arc length of sin on [0, π]" :x "$x$" :y "$y$"})

;; ## Reference

(reference/reference)
