^:kindly/hide-code
(ns calculus.overview
  (:require [fastmath.calculus :as calc]
            [fastmath.solver :as solver]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.problems :as problems]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.calculus)

;; # Calculus {.unnumbered}

;; `fastmath.calculus` computes integrals and derivatives numerically, from values of a function or from samples.
;; Use it when a closed form is unknown or too complicated: areas, probabilities, moments, sensitivities, slopes and
;; curvatures.
;;
;; The pages of this part:
;;
;; * **Overview** (this page): choosing a method, the common conventions.
;; * **Integration**: integrals of functions of one variable and of samples.
;; * **Multidimensional integration**: integrals over boxes in several variables.
;; * **Derivatives**: finite differences, Richardson extrapolation, gradients, Hessians, divided differences.

(require '[fastmath.calculus :as calc])

;; ## Choosing a method

;; The kind of the input decides the function:
;;
;; * **A function of one variable**: `integrate` (*Integration*).
;;   * The default `:gauss-kronrod` rule is adaptive, estimates its error, handles singularities at the ends and
;;     infinite bounds.
;;   * `:gauss-legendre`, `:romberg`, `:simpson`, `:midpoint` and `:trapezoid` suit smooth integrands.
;; * **Samples** $y_i$ at points $x_i$: `integrate-samples` (*Integration*).
;; * **A function of several variables** (*Multidimensional integration*):
;;   * `cubature` is deterministic and adaptive, for smooth integrands in a few dimensions,
;;   * `vegas` is a Monte Carlo method with a statistical error, for many dimensions or rough integrands.
;; * **A derivative** (*Derivatives*):
;;   * `derivative` and `f'`, `f''`, `f'''` of a function of one variable,
;;   * `gradient`, `jacobian`, `hessian`, `hessian-diagonal` and `laplacian` of a function of several variables,
;;   * `extrapolate` for any limit $h \to 0$ of an approximation with a step $h$,
;;   * `divided` and `divided-all` for divided differences, also with repeated nodes.

;; ## Conventions

;; The integrators share their conventions:
;;
;; * The result is a double.
;; * `:info? true` returns a map with the result, the number of calls of the integrand (`:evaluations`), the
;;   iterations and the error estimate.
;; * A limit reached without convergence is reported in `:fail?` of that map, not by an exception.
;; * Infinite bounds are mapped to a finite interval by a substitution.
;; * Reversed bounds change the sign of the result.
;; * A `nil` option is a missing option: its default is used.
;;
;; The derivatives return functions of the point. An optional second argument is an explicit step.

(book/examples
 (calc/integrate m/sin 0.0 m/PI)
 (calc/integrate m/sin m/PI 0.0)
 (calc/integrate (fn [x] (m/exp (- x))) 0.0 ##Inf)
 (calc/integrate m/sin 0.0 m/PI {:rel nil})
 ((calc/derivative m/sin) 0.0)
 ((calc/derivative m/sin) 0.0 0.1)
 ((calc/derivative m/sin 2) (/ m/PI 2))
 ((calc/gradient (fn [[x y]] (* x y))) [2.0 3.0]))

;; The map of `:info? true`:

(calc/integrate m/sin 0.0 m/PI {:info? true})

;; ## Comparison

;; The four ways to integrate a function of one variable on the Genz test integrands over $[0, 1]$:
;;
;; * `integrate` with the default Gauss-Kronrod rule,
;; * `cubature` on the one-dimensional box,
;; * `vegas` with its default accuracy (seeded),
;; * `integrate-samples` (Simpson, on the *Integration* page) with 101 equally spaced samples.
;;
;; Each family has the difficulty $a = 5$ and the offset $u = 0.3$:
;;
;; * oscillatory: $\cos(2\pi u + a x)$,
;; * product peak: $1/(a^{-2} + (x - u)^2)$,
;; * corner peak: $(1 + a x)^{-2}$,
;; * gaussian: $e^{-a^2 (x - u)^2}$,
;; * continuous: $e^{-a|x - u|}$, a kink at $u$,
;; * discontinuous: $e^{a x}$ for $x \le u$, $0$ otherwise.

^:kindly/hide-code
(def genz-1d (mapv #(problems/genz % 1) problems/genz-families))

(charts/panels (mapv (juxt :label :f) genz-1d) {:domain [0.0 1.0] :columns 3 :y "$f(x)$" :free-y? true})

^:kindly/hide-code
(def sample-grid (mapv #(/ % 100.0) (range 101)))

^:kindly/hide-code
(def genz-results
  (vec (for [{:keys [label f truth]} genz-1d
             [method run] [["integrate" #(calc/integrate f 0.0 1.0 {:info? true})]
                           ["cubature" #(calc/cubature (fn [[x]] (f x)) [0.0] [1.0] {:info? true})]
                           ["vegas" #(calc/vegas (fn [v] (f (nth v 0))) [0.0] [1.0] {:info? true :rng (r/rng :mersenne 7)})]
                           ["integrate-samples" #(hash-map :result (calc/integrate-samples (map f sample-grid) 0.01 {:method :simpson})
                                                           :evaluations 101)]]
             :let [{:keys [result evaluations]} (run)]]
         {:method method :problem label :value result :truth truth :evaluations evaluations})))

(book/table ["method" "solved (error at most 1e-6)" "largest error of the solved" "evaluations"]
            (data/errors-summary genz-results 1.0e-6))

;; The errors per integrand:

(book/table ["method" "integrand" "value" "error" "evaluations"] (data/errors-scalar genz-results))

;; The results:
;;
;; * `integrate` and `cubature` meet their default tolerances (relative $10^{-8}$ and $10^{-7}$) on every integrand,
;;   the kink and the jump included.
;; * The smooth integrands take one or a few applications of the rule.
;; * The Simpson rule on fixed samples is as good as the samples allow. It is close on the smooth integrands and wrong
;;   in the second digit at the jump, which falls between two samples.
;; * `vegas` stops when its standard deviation meets the default accuracy $5 \cdot 10^{-4}$. Its 15000 random samples
;;   give errors of $10^{-7}$ to $10^{-5}$.

;; ## Use cases

;; #### The area between two curves

;; The area enclosed by $\sin x$ and $x/2$ for $x \ge 0$. The procedure:
;;
;; 1. Find the crossings, the roots of $\sin x - x/2$ (`fastmath.solver/find-roots`, see *Root finding*).
;; 2. Integrate $|\sin x - x/2|$ between the first and the last crossing.

(def gap (fn [x] (- (m/sin x) (/ x 2.0))))

(def crossings (solver/find-roots gap 0.0 4.0))

crossings

(calc/integrate (fn [x] (m/abs (gap x))) (first crossings) (last crossings))

(charts/functions [["sin x" m/sin] ["x/2" (fn [x] (/ x 2.0))]]
                  {:domain [0.0 3.0] :points (map (fn [x] [x (m/sin x)]) crossings)})

;; ## Reference

(reference/reference)
