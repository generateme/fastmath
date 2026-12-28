^:kindly/hide-code
(ns calculus.overview
  (:require [fastmath.calculus :as calc]
            [fastmath.calculus.autodiff :as ad]
            [fastmath.solver :as solver]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.problems :as problems]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.calculus 'fastmath.calculus.autodiff)

;; # Calculus {.unnumbered}

;; `fastmath.calculus` computes integrals and derivatives numerically, from values of a function or from samples;
;; `fastmath.calculus.autodiff` computes exact derivatives of functions written with its operations. Use them when a
;; closed form is unknown or too complicated: areas, probabilities, moments, sensitivities, slopes and curvatures.
;;
;; The methods, by page:
;;
;; * [Univariate integration](calculus.integration.html) - `integrate` of a function of one variable with six rules:
;;   adaptive Gauss-Kronrod (the default, with an error estimate), Gauss-Legendre, Romberg, Simpson, trapezoid and
;;   midpoint; infinite bounds by substitution; `integrate-samples` of data with the trapezoid or Simpson rule, total
;;   or running.
;; * [Multidimensional integration](calculus.multidimensional.html) - `cubature`, an adaptive deterministic rule for
;;   smooth integrands in a few dimensions, and `vegas`, Monte Carlo integration with importance and stratified
;;   sampling for many dimensions or rough integrands.
;; * [Derivatives](calculus.derivatives.html) - finite differences of any order and accuracy (`derivative`, `f'`,
;;   `f''`, `f'''`), Richardson extrapolation of any limit (`extrapolate`), `gradient`, `jacobian`, `hessian`,
;;   `hessian-diagonal`, `laplacian`, and divided differences (`divided`, `divided-all`).
;; * [Automatic differentiation](calculus.autodiff.html) - exact derivatives with dual numbers: `derivative` of any
;;   order, `gradient`, `jacobian`, `hessian`, the products `jvp` and `hvp`, user rules.
;; * [AutoDiff functions](calculus.autodiff_functions.html) - the about 190 differentiable functions: elementary,
;;   special, piecewise.
;;
;; This page: choosing a method, the conventions, examples of every function, a comparison of the methods and a use
;; case.

(require '[fastmath.calculus :as calc]
         '[fastmath.calculus.autodiff :as ad])

;; ## Choosing a method

;; The kind of the input decides the function:
;;
;; * **A function of one variable**: `integrate`.
;;   * The default `:gauss-kronrod` rule is adaptive, estimates its error, handles singularities at the ends and
;;     infinite bounds.
;;   * `:gauss-legendre`, `:romberg`, `:simpson`, `:midpoint` and `:trapezoid` suit smooth integrands.
;; * **Samples** $y_i$ at points $x_i$: `integrate-samples`.
;; * **A function of several variables**:
;;   * `cubature` is deterministic and adaptive, for smooth integrands in a few dimensions,
;;   * `vegas` has a statistical error, for many dimensions or rough integrands.
;; * **A derivative of any function** (a library call, a simulation, an integral): finite differences, which lose
;;   digits to the step.
;;   * `derivative` (any order, accuracy and stencil) and `f'`, `f''`, `f'''` of a function of one variable,
;;   * `gradient`, `jacobian`, `hessian`, `hessian-diagonal` and `laplacian` of a function of several variables,
;;   * `derivative` with `:extrapolate? true` recovers most of the lost digits, away from the edge of the domain.
;; * **A derivative of a function written with the `ad/` operations**: automatic differentiation, exact up to the
;;   rounding.
;;   * `ad/derivative` (any order) of a function of one variable,
;;   * `ad/gradient`, `ad/jacobian`, `ad/hessian` of a function of several variables,
;;   * `ad/jvp`, `ad/hvp` - directional derivatives without the full matrices.
;; * **A limit** $h \to 0$ of an approximation with a step $h$ (a series, a removable singularity): `extrapolate`.
;; * **Divided differences**, also with repeated nodes: `divided` and `divided-all`.

;; ## Conventions

;; #### Integrators

;; `integrate`, `cubature` and `vegas` share their conventions:
;;
;; * The result is a double.
;; * Reversed bounds change the sign of the result.
;; * Infinite bounds are mapped to a finite interval by a substitution.
;; * A limit reached without convergence is reported in `:fail?` of the `:info?` map, not by an exception.
;; * A `nil` option is a missing option: its default is used.
;; * `:info? true` returns a map with the result, the number of calls of the integrand (`:evaluations`) and the
;;   iterations. The error measure differs: `:error` (an estimate) of the Gauss-Kronrod rule and of `cubature`, `:sd`
;;   (the standard deviation) of `vegas`, none of the five other rules of `integrate`.

(calc/integrate m/sin m/PI 0.0)

(calc/cubature (fn [[x y]] (* x y)) [1 0] [0 1])

(calc/integrate m/sin 0.0 m/PI {:rel nil})

(calc/integrate m/sin 0.0 m/PI {:info? true})

(calc/integrate m/sin 0.0 m/PI {:integrator :romberg :info? true})

;; `integrate-samples` integrates data: it returns a double, or a vector of running integrals with
;; `:cumulative? true`. It has no `:info?`.

(calc/integrate-samples [0 1 4 9 16] 1.0 {:cumulative? true})

;; #### Derivatives

;; The finite-difference constructors (`derivative`, `f'`, `f''`, `f'''`, `gradient`, `jacobian`, `hessian`,
;; `hessian-diagonal`, `laplacian`) return functions of the point. An optional second argument of the returned
;; function is an explicit step. A `nil` option is a missing option.

((calc/derivative m/sin) 0.0)

((calc/derivative m/sin) 0.0 0.1)

;; `extrapolate` returns a function of `x`, the limit of $g(x, h)$ for $h \to 0$:

((calc/extrapolate (fn [x h] (/ (m/sin (* x h)) h))) 2.0)

;; `divided` returns a double, `divided-all` the levels of the table as a list of lists:

(calc/divided-all (fn [x] (* x x)) [0 1 2])

;; The automatic-differentiation constructors (`ad/derivative`, `ad/gradient`, `ad/jacobian`, `ad/hessian`,
;; `ad/jvp`, `ad/hvp`) return functions of the point too, for a function written with the `ad/` operations:

((ad/derivative ad/sin) 0.0)

;; ## Examples

(book/examples
 (calc/integrate m/sin 0.0 m/PI)
 (calc/integrate (fn [x] (m/exp (- x))) 0.0 ##Inf)
 (calc/integrate-samples [0 1 4 9 16] 1.0 {:method :simpson})
 (calc/cubature (fn [[x y]] (* x y)) [0 0] [1 1])
 (calc/vegas (fn [v] (* (aget ^doubles v 0) (aget ^doubles v 1))) [0 0] [1 1] {:rng (r/rng :mersenne 1)})
 ((calc/derivative m/sin 2) m/HALF_PI)
 ((calc/f' m/exp) 1.0)
 ((calc/f'' m/exp) 1.0)
 ((calc/f''' m/exp) 1.0)
 ((calc/extrapolate (calc/fx->gx+h (fn [x] (/ (m/sin x) x)))) 0.0)
 ((calc/extrapolate (calc/fx->gx-h (fn [x] (/ (m/sin x) x)))) 0.0)
 ((calc/gradient (fn [[x y]] (* x y))) [2.0 3.0])
 ((calc/jacobian (fn [[x y]] [(* x y) (+ x y)])) [2.0 3.0])
 ((calc/hessian (fn [[x y]] (* x x y))) [1.0 2.0])
 (seq ((calc/hessian-diagonal (fn [[x y]] (* x x y))) [1.0 2.0]))
 ((calc/laplacian (fn [[x y]] (+ (* x x) (* y y)))) [1.0 2.0])
 (calc/divided (fn [x] (* x x x)) [0 1 2 3])
 ((ad/derivative (fn [x] (ad/* x (ad/sin x))) 2) 1.0)
 ((ad/gradient (fn [[x y]] (ad/* x y))) [2.0 3.0])
 ((ad/jacobian (fn [[x y]] [(ad/* x y) (ad/+ x y)])) [2.0 3.0])
 ((ad/hessian (fn [[x y]] (ad/* x x y))) [1.0 2.0])
 ((ad/jvp (fn [[x y]] (ad/* x y))) [2.0 3.0] [1.0 0.0])
 ((ad/hvp (fn [[x y]] (ad/* x x y))) [1.0 2.0] [1.0 0.0]))

;; ## Comparison

;; #### Integration

;; The four ways to integrate a function of one variable on the Genz test integrands over $[0, 1]$:
;;
;; * `integrate` with the default Gauss-Kronrod rule,
;; * `cubature` on the one-dimensional box,
;; * `vegas` with its default accuracy (seeded),
;; * `integrate-samples` (Simpson) with 101 equally spaced samples.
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

(charts/panels (mapv (juxt :label :f) genz-1d) {:domain [0.0 1.0] :columns 3 :x "$x$" :y "$f(x)$" :free-y? true
                                                :title "The Genz integrands on [0, 1]"})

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

(charts/error-dots (data/error-measures-scalar genz-results :problem)
                   {:title "Errors of the integrals of the Genz families" :x "absolute error (log scale)"})

(book/table ["method" "solved (error at most 1e-6)" "largest error of the solved" "evaluations"]
            (data/errors-summary genz-results 1.0e-6))

;; The results:
;;
;; * `integrate` and `cubature` meet their default tolerances (relative $10^{-8}$ and $10^{-7}$) on every integrand,
;;   the kink and the jump included.
;; * The Simpson rule on fixed samples is as good as the samples allow. It is close on the smooth integrands and wrong
;;   in the second digit at the jump, which falls between two samples.
;; * `vegas` stops when its standard deviation meets the default accuracy $5 \cdot 10^{-4}$. Its random samples give
;;   errors of $10^{-7}$ to $10^{-4}$.
;;
;; Each integration page compares its methods in detail.

;; #### Derivatives

;; The first derivative of five functions at three points each, by the default central difference, the extrapolated
;; central difference and automatic differentiation (an error 0 is drawn at $10^{-17}$):

^:kindly/hide-code
(def derivative-functions
  [["exp" m/exp m/exp ad/exp [-1.0 0.5 3.0]]
   ["sin" m/sin m/cos ad/sin [0.1 1.0 10.0]]
   ["log" m/log (fn [x] (/ x)) ad/log [0.1 1.0 50.0]]
   ["atan" m/atan (fn [x] (/ (inc (* x x)))) ad/atan [-3.0 0.0 0.5]]
   ["sqrt" m/sqrt (fn [x] (/ 0.5 (m/sqrt x))) ad/sqrt [0.01 1.0 100.0]]])

^:kindly/hide-code
(def derivative-results
  (vec (for [[method d] [["central" (fn [f _] (calc/derivative f))]
                         ["central, extrapolated" (fn [f _] (calc/derivative f 1 {:extrapolate? true}))]
                         ["autodiff" (fn [_ adf] (ad/derivative adf))]]
             [label f df adf xs] derivative-functions
             x xs]
         {:method method :problem (str label " at " x) :function label :value ((d f adf) x) :truth (df x)})))

(charts/error-dots (data/error-measures-scalar derivative-results :function)
                   {:title "Largest error of the first derivative per function" :x "absolute error (log scale)"})

;; The results:
;;
;; * automatic differentiation is exact up to the rounding,
;; * the default central difference has errors from $10^{-11}$ to $10^{-8}$,
;; * the extrapolated central difference reaches $10^{-16}$ to $10^{-14}$, but fails (`NaN`, drawn at 1) near the edge
;;   of the domain, $\log$ at 0.1 and $\sqrt{x}$ at 0.01, where its first step 0.5 leaves the domain.
;;
;; [Derivatives](calculus.derivatives.html) compares the stencils in detail.

;; ## Use cases

;; #### The area between two curves

;; The area enclosed by $\sin x$ and $x/2$ for $x \ge 0$. The procedure:
;;
;; 1. Find the crossings, the roots of $\sin x - x/2$ (`fastmath.solver/find-roots`, see
;;    [Root finding](root_finding.html)).
;; 2. Integrate $|\sin x - x/2|$ between the first and the last crossing.

(def gap (fn [x] (- (m/sin x) (/ x 2.0))))

(def crossings (solver/find-roots gap 0.0 4.0))

crossings

(calc/integrate (fn [x] (m/abs (gap x))) (first crossings) (last crossings))

(charts/area [["sin x" m/sin] ["x/2" (fn [x] (/ x 2.0))]]
             {:domain [0.0 3.0] :interval [(first crossings) (last crossings)] :shade "area"
              :points (map (fn [x] [x (m/sin x)]) crossings)
              :title "The area between sin x and x/2" :x "$x$" :y "$y$"})

;; ## Reference

(reference/reference)
