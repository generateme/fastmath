^:kindly/hide-code
(ns optimization.local
  (:require [fastmath.optimization :as opt]
            [fastmath.optimization.problems :as p]
            [fastmath.optimization.acm :as acm]
            [fastmath.optimization.lbfgsb :as lbfgsb]
            [fastmath.calculus.autodiff :as ad]
            [fastmath.core :as m]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.problems :as problems]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.optimization 'fastmath.optimization.acm 'fastmath.optimization.lbfgsb)

;; # Local methods {.unnumbered}

;; A local method walks downhill from a starting point to the nearest minimum. It is fast and accurate, and it finds
;; the global minimum when the function has one minimum or the start is close to it. This page covers:
;;
;; * **Brent's method**: one variable in an interval.
;; * **Simplex methods**: Nelder-Mead and the multidirectional simplex, which compare values only.
;; * **Powell's method**: line searches along a set of directions.
;; * **BOBYQA**: quadratic models in a box.
;; * **Conjugate gradient** and **L-BFGS-B**: methods which follow the gradient.
;; * **Gradients**: finite differences (the default), a gradient by hand and automatic differentiation, with their
;;   costs.
;; * A **Comparison** on eight test functions, and a **Use case**: a least squares fit.
;;
;; All methods are called through `minimize`, `maximize` or `optimize` with the common options of
;; [Minimizing and maximizing](optimization.overview.html#minimizing-and-maximizing). The method functions of
;; `fastmath.optimization.acm` and `fastmath.optimization.lbfgsb` take the same arguments and are listed for their
;; reference entries.

(require '[fastmath.optimization :as opt])

;; The running example is the Rosenbrock function `p/rosenbrock` of the [test problems](optimization.problems.html),
;; with the minimum $f(1, 1) = 0$:
;;
;; $$f(x, y) = (1 - x)^2 + 100\,(y - x^2)^2$$

(require '[fastmath.optimization.problems :as p])

(def rosenbrock-bounds [[-2.0 2.0] [-1.0 3.0]])

(def start [-1.5 2.5])

;; and the recording wrapper of [Recording evaluations](optimization.overview.html#recording-evaluations):

(defn recorded [f]
  (let [points (atom [])]
    [(fn [pt] (swap! points conj (vec pt)) (f pt)) points]))

(defn evaluated-points
  "The points evaluated by `method` on the Rosenbrock function from `start`."
  [method options]
  (let [[f points] (recorded p/rosenbrock)]
    (opt/minimize method f (merge {:bounds rosenbrock-bounds :initial start} options))
    @points))

^:kindly/hide-code
(defn rosenbrock-panels
  "One Rosenbrock map per method, each with the evaluated points of its method; `paths` - `[method points]` pairs."
  [paths title]
  (let [log-rosenbrock (fn [x] (m/log10 (inc (p/rosenbrock x))))]
    (charts/field-panels (mapv (fn [[method]] [method log-rosenbrock]) paths)
                         {:domain {:x [-2 2] :y [-1 3]} :columns (count paths) :width (if (= 1 (count paths)) 600 1000) :height (if (= 1 (count paths)) 470 520)
                          :facet-paths (into {} (map (fn [[method points]] [method [["evaluations" points]]]) paths))
                          :x "$x$" :y "$y$" :value "$\\log_{10}(1 + f)$" :title (str title ", log colour scale")})))

;; The maps colour $\log_{10}(1 + f)$: the values reach about 2500 on the box, the logarithm shows the valley and the
;; shift keeps the minimum at 0.

;; ## Brent's method

(book/defined-functions "Brent's method" '[acm/brent])

;; `:brent` minimizes a function of one variable in an interval $[a, b]$. It combines golden section steps with
;; parabolas through three points and needs no derivative. It finds a local minimum of the interval, not necessarily
;; the smallest one. `f` receives a number, the point is a number.
;;
;; The call:
;;
;; * `(minimize :brent f options)` returns `[x value]`, `x` a number; `(acm/brent f options)` is the same with `:goal`
;;   in `options`.

(book/parameters [{:name "`:bounds`" :meaning "the interval, required" :values "`[[a b]]` or `[a b]`, finite, $a < b$"}
                  {:name "`:initial`" :meaning "the first point" :values "a number inside the interval, default the middle"}
                  {:name "`:rel`, `:abs`" :meaning "the relative and the absolute tolerance of the point" :values "defaults `1e-8` and `1e-10`"}
                  {:name "`:find-bracket`" :meaning "move the interval to a bracket of a minimum first" :values "`nil` (default) - search `:bounds`, `true` - find a bracket from the ends of `:bounds`, a map `{:grow-limit :max-evals}` (defaults 100 and 500) - with these settings"}
                  {:name "`:vector-arg?`" :meaning "how `f` receives the point" :values "`false` (default) - a number, `true` - a sequence with one number"}])

;; Problem 02 of Gavana's collection, `p/problem02`, has three local minima in $[2.7, 7.5]$:
;;
;; $$f(x) = \sin x + \sin\frac{10x}{3}$$

;; The interval decides the minimum:

(def brent-results
  (for [bounds [[2.7 7.5] [2.7 4.0] [6.5 7.5]]]
    (opt/minimize :brent p/problem02 {:bounds [bounds]})))

brent-results

(charts/functions p/problem02 {:domain [2.7 7.5] :points (map vec brent-results) :x "$x$" :y "$f(x)$"
                             :title "Problem 02: the minima found in three intervals"})

;; The global minimum is $f(x^*) = -1.899599\dots$ (mpmath); the error of the first result:

(- (second (first brent-results)) (problems/truth :opt-gavana-02))

(book/examples
 (opt/minimize :brent p/problem02 {:bounds [[2.7 7.5]] :initial 3.5})
 (opt/minimize :brent p/problem02 {:bounds [[2.7 7.5]] :rel 1.0e-4 :abs 1.0e-4})
 (opt/minimize :brent p/problem02 {:bounds [[3.0 3.2]] :find-bracket true})
 (opt/minimize :brent p/problem02 {:bounds [[3.0 3.2]] :find-bracket {:grow-limit 10.0 :max-evals 50}})
 (opt/minimize :brent (fn [[x]] (p/problem02 x)) {:bounds [[2.7 7.5]] :vector-arg? true})
 (acm/brent p/problem02 {:bounds [[2.7 7.5]] :goal :maximize}))

;; With `:find-bracket` the searched interval is in the statistics:

(opt/minimize :brent p/problem02 {:bounds [[3.0 3.2]] :find-bracket true :stats? true})

;; ## Simplex methods

(book/defined-functions "Simplex methods" '[acm/nelder-mead acm/multidirectional-simplex])

;; A simplex is a set of $d + 1$ points in $d$ dimensions, a triangle in the plane. A simplex method compares the
;; values at its points and replaces the worst one: it reflects it through the others, expands or contracts the
;; step, or shrinks the simplex towards the best point. Only values are compared, so the function can be noisy or
;; have kinks. The bounds are not constraints: they set the start and the size of the initial simplex.
;;
;; * `:nelder-mead` moves one point at a time; it adapts its shape to the valley.
;; * `:multidirectional-simplex` (Torczon) moves all points but the best; it keeps its shape, which is safer and slower.
;;
;; The calls:
;;
;; * `(minimize :nelder-mead f options)` returns `[point value]`; `(acm/nelder-mead f options)` is the same,
;; * `(minimize :multidirectional-simplex f options)` returns `[point value]`; `(acm/multidirectional-simplex f options)`
;;   is the same.

(book/parameters [{:name "`:bounds`, `:initial`" :meaning "the start" :values "one of them is required; `:bounds` finite with $lo < hi$"}
                  {:name "`:length`" :meaning "the edge of the initial simplex" :values "a fraction of each range of `:bounds` (default 0.4), or an absolute length without `:bounds` (default 1.0)"}
                  {:name "`:rho`" :meaning "reflection, Nelder-Mead" :values "default 1.0"}
                  {:name "`:khi`" :meaning "expansion" :values "default 2.0"}
                  {:name "`:gamma`" :meaning "contraction" :values "default 0.5"}
                  {:name "`:sigma`" :meaning "shrinkage, Nelder-Mead" :values "default 0.5"}
                  {:name "`:rel`, `:abs`" :meaning "the tolerance of the change of the value" :values "defaults `1e-10`"}])

(rosenbrock-panels [["nelder-mead" (evaluated-points :nelder-mead {})]
                    ["multidirectional" (take 300 (evaluated-points :multidirectional-simplex {:max-evals 100000 :max-iters 100000}))]]
                   "Evaluated points of the simplex methods (the first 300 of the multidirectional simplex)")

;; The number of evaluations:

[(count (evaluated-points :nelder-mead {}))
 (count (evaluated-points :multidirectional-simplex {:max-evals 100000 :max-iters 100000}))]

(book/examples
 (opt/minimize :nelder-mead p/rosenbrock {:initial start})
 (opt/minimize :nelder-mead p/rosenbrock {:initial start :length 0.1})
 (opt/minimize :nelder-mead p/rosenbrock {:bounds rosenbrock-bounds :length 0.1})
 (opt/minimize :nelder-mead p/rosenbrock {:initial start :rho 1.2 :khi 2.5 :gamma 0.4 :sigma 0.6})
 (opt/minimize :nelder-mead p/rosenbrock {:initial start :rel 1.0e-4 :abs 1.0e-4})
 (opt/minimize :multidirectional-simplex p/rosenbrock {:initial start :khi 3.0 :gamma 0.3 :max-evals 100000 :max-iters 100000}))

;; The bounds don't constrain the search: the minimum of $(x - 5)^2 + y^2$ is found outside them:

(opt/minimize :nelder-mead (fn [[x y]] (+ (m/sq (- x 5.0)) (m/sq y))) {:bounds [[-1.0 1.0] [-1.0 1.0]]})

;; ## Powell's method

(book/defined-functions "Powell's method" '[acm/powell])

;; `:powell` minimizes along one direction at a time with a line search, then replaces a direction by the overall
;; step of the cycle. It needs no derivatives and no bounds. Maximization minimizes $-f$.
;;
;; The call:
;;
;; * `(minimize :powell f options)` returns `[point value]`; `(acm/powell f options)` is the same.

(book/parameters [{:name "`:initial`, `:bounds`" :meaning "the start" :values "`:initial`, or the middle of `:bounds` (not constraints)"}
                  {:name "`:rel`, `:abs`" :meaning "the tolerance of the change of the value" :values "defaults `1e-10`"}
                  {:name "`:line-rel`, `:line-abs`" :meaning "the tolerance of each line search" :values "defaults the square roots of `:rel` and `:abs`"}])

(rosenbrock-panels [["powell" (evaluated-points :powell {})]] "Evaluated points of Powell's method")

(book/examples
 (opt/minimize :powell p/rosenbrock {:initial start})
 (opt/minimize :powell p/rosenbrock {:initial start :rel 1.0e-6 :abs 1.0e-6})
 (opt/minimize :powell p/rosenbrock {:initial start :line-rel 1.0e-3 :line-abs 1.0e-3})
 (opt/maximize :powell (fn [[x y]] (- (p/rosenbrock [x y]))) {:initial start}))

;; ## BOBYQA

(book/defined-functions "BOBYQA" '[acm/bobyqa])

;; BOBYQA (bound optimization by quadratic approximation, Powell) fits a quadratic model to values at interpolation
;; points and minimizes the model in a trust region, a ball where the model is believed. It needs no derivatives,
;; keeps every point inside the bounds and needs two or more variables. It is economical: few evaluations for a
;; smooth function.
;;
;; The call:
;;
;; * `(minimize :bobyqa f options)` returns `[point value]`; `(acm/bobyqa f options)` is the same.

(book/parameters [{:name "`:bounds`" :meaning "the box, required, constraints" :values "finite pairs, 2 or more dimensions"}
                  {:name "`:number-of-points`" :meaning "the interpolation points of the model" :values "from $d + 2$ to $(d + 1)(d + 2)/2$, default $2d + 1$"}
                  {:name "`:initial-radius`" :meaning "the first trust region radius" :values "`:inferred` (default) - half of the widest range, `:default` - the Apache Commons Math default 10, a number"}
                  {:name "`:stopping-radius`" :meaning "the radius at which it stops" :values "default `1e-8`"}])

(rosenbrock-panels [["bobyqa" (evaluated-points :bobyqa {})]] "Evaluated points of BOBYQA")

(book/examples
 (opt/minimize :bobyqa p/rosenbrock {:bounds rosenbrock-bounds :initial start})
 (opt/minimize :bobyqa p/rosenbrock {:bounds rosenbrock-bounds :number-of-points 6})
 (opt/minimize :bobyqa p/rosenbrock {:bounds rosenbrock-bounds :initial-radius 0.1})
 (opt/minimize :bobyqa p/rosenbrock {:bounds rosenbrock-bounds :initial-radius :default})
 (opt/minimize :bobyqa p/rosenbrock {:bounds rosenbrock-bounds :stopping-radius 1.0e-4}))

;; The bounds are constraints: the minimum in $[-1, 0.5]^2$ lies on the edge:

(opt/minimize :bobyqa p/rosenbrock {:bounds [[-1.0 0.5] [-1.0 0.5]]})

;; ## Conjugate gradient

(book/defined-functions "Conjugate gradient" '[acm/non-linear-conjugate-gradient])

;; The conjugate gradient method searches along directions built from the gradient: the first one is the steepest
;; descent, each next one is the new gradient corrected by the previous direction, so the steps don't undo each
;; other. It needs the gradient (finite differences by default, see [Gradients](#gradients)) and uses no bounds.
;;
;; The calls:
;;
;; * `(minimize :conjugate-gradient f options)` returns `[point value]`, `:non-linear-conjugate-gradient` is the same
;;   method,
;; * `(acm/non-linear-conjugate-gradient f options)` is the same with `:goal` in `options`.

(book/parameters [{:name "`:initial`, `:bounds`" :meaning "the start" :values "`:initial`, or the middle of `:bounds` (not constraints)"}
                  {:name "`:gradient`" :meaning "the gradient of `f`" :values "a function of the point (one sequence) returning a sequence, default finite differences"}
                  {:name "`:gradient-h`" :meaning "the step of the finite differences" :values "positive, default `1e-6`"}
                  {:name "`:gradient-acc`" :meaning "the order of the finite differences" :values "2 (default) - central, 4 - fourth order"}
                  {:name "`:formula`" :meaning "the update of the direction" :values "`:polak-ribiere` (default) - restarts by itself when progress stalls, `:fletcher-reeves` - the classical one"}
                  {:name "`:preconditioner`" :meaning "scaling of the gradient" :values "`:identity` (default) - none, `:hessian` - divided by the diagonal of the Hessian (finite differences with step `:hessian-h`, default `5e-3`)"}
                  {:name "`:bracketing-range`" :meaning "the first step of the line search" :values "default `1e-10`"}
                  {:name "`:rel`, `:abs`" :meaning "the tolerance of the change of the value" :values "defaults `1e-10`"}
                  {:name "`:line-rel`, `:line-abs`" :meaning "the tolerance of each line search" :values "defaults the square roots of `:rel` and `:abs`"}])

(rosenbrock-panels [["conjugate gradient" (evaluated-points :conjugate-gradient {})]]
                   "Evaluated points of the conjugate gradient method")

(book/examples
 (opt/minimize :conjugate-gradient p/rosenbrock {:initial start})
 (opt/minimize :conjugate-gradient p/rosenbrock {:initial start :formula :fletcher-reeves :max-evals 100000 :max-iters 100000})
 (opt/minimize :conjugate-gradient p/rosenbrock {:initial start :preconditioner :hessian :hessian-h 1.0e-3})
 (opt/minimize :conjugate-gradient p/rosenbrock {:initial start :gradient-h 1.0e-4 :gradient-acc 4})
 (opt/minimize :conjugate-gradient p/rosenbrock {:initial start :bracketing-range 1.0e-6})
 (opt/minimize :conjugate-gradient p/rosenbrock {:initial start :rel 1.0e-6 :abs 1.0e-6 :line-rel 1.0e-2 :line-abs 1.0e-2}))

;; ## L-BFGS-B

(book/defined-functions "L-BFGS-B" '[lbfgsb/lbfgsb lbfgsb/parameters])

;; L-BFGS-B is a quasi-Newton method: it builds an approximation of the inverse Hessian from the last `:m` steps and
;; gradients and steps along the resulting Newton direction, inside the box of `:bounds`. It is usually the fastest
;; method for a smooth function, also with the default finite difference gradient. `f` is never evaluated outside
;; the bounds, and an infinite bound is allowed when `:initial` is given.
;;
;; The calls:
;;
;; * `(minimize :lbfgsb f options)` returns `[point value]`; `(lbfgsb/lbfgsb f options)` is the same with `:goal` in
;;   `options`,
;; * `(lbfgsb/parameters options)` returns the settings object of the algorithm built from the keys below; `minimize`
;;   builds it from the options.

(book/parameters [{:name "`:bounds`" :meaning "the box, required, constraints" :values "pairs, infinite ends allowed with `:initial`"}
                  {:name "`:initial`" :meaning "the start" :values "default the middle of the bounds; a point outside is moved to the nearest bound"}
                  {:name "`:gradient`, `:gradient-h`" :meaning "the gradient of `f` and the step of its finite differences" :values (str "default finite differences with step `1e-6`, one-sided near a bound (" (book/see "optimization/local.clj" "Gradients") ")")}
                  {:name "`:m`" :meaning "the memory: the number of stored steps" :values "integer, default 6"}
                  {:name "`:abs`, `:rel`" :meaning "the tolerance of the norm of the projected gradient" :values "defaults `1e-8`; stops when the norm is below `:abs` or `:rel` times the norm of the point (status `:converged`)"}
                  {:name "`:past`, `:delta`" :meaning "the stall test" :values "stops when the value changed by less than `:delta` (default `1e-10`, relative) over `:past` iterations (default 3; 0 - no test), status `:stalled`"}
                  {:name "`:max-iters`" :meaning "the limit of iterations" :values "default 1000, 0 - unlimited; reaching it is status `:max-iterations`, not an error"}
                  {:name "`:max-submin`" :meaning "the iterations of the subspace minimization" :values "default 10"}
                  {:name "`:max-linesearch`" :meaning "the iterations of a line search" :values "default 20"}
                  {:name "`:linesearch`" :meaning "the line search" :values "`:more-thuente` (also `:orig`, default) - Moré-Thuente, `:more-thuente-lbfgspp` (also `:lbfgsb`) - the LBFGS++ variant, `:lewis-overton` - bisection on the weak Wolfe conditions (experimental)"}
                  {:name "`:xtol`" :meaning "the relative tolerance of the line search interval" :values "default `1e-8`"}
                  {:name "`:min-step`, `:max-step`" :meaning "the limits of a line search step" :values "defaults `1e-20` and `1e20`"}
                  {:name "`:ftol`" :meaning "the sufficient decrease of a step" :values "default `1e-4`"}
                  {:name "`:wolfe`, `:weak-wolfe?`" :meaning "the curvature condition of a step" :values "`:wolfe` default 0.9; `:weak-wolfe?` `true` (default) - weak, `false` - strong"}
                  {:name "`:debug?`" :meaning "print the progress" :values "`false` (default), `true` - to the standard output, for every call"}])

(rosenbrock-panels [["lbfgsb" (evaluated-points :lbfgsb {})]] "Evaluated points of L-BFGS-B")

;; The statistics tell why the method stopped:

(opt/minimize :lbfgsb p/rosenbrock {:bounds rosenbrock-bounds :initial start :stats? true})

(opt/minimize :lbfgsb p/rosenbrock {:bounds rosenbrock-bounds :initial start :stats? true :max-iters 5})

(opt/minimize :lbfgsb p/rosenbrock {:bounds rosenbrock-bounds :initial start :stats? true :delta 1.0e-3})

(book/examples
 (opt/minimize :lbfgsb p/rosenbrock {:bounds [[##-Inf ##Inf] [##-Inf ##Inf]] :initial start})
 (opt/minimize :lbfgsb p/rosenbrock {:bounds rosenbrock-bounds :m 3})
 (opt/minimize :lbfgsb p/rosenbrock {:bounds rosenbrock-bounds :abs 1.0e-4 :rel 1.0e-4})
 (opt/minimize :lbfgsb p/rosenbrock {:bounds rosenbrock-bounds :past 0})
 (opt/minimize :lbfgsb p/rosenbrock {:bounds rosenbrock-bounds :max-submin 2 :max-linesearch 5})
 (opt/minimize :lbfgsb p/rosenbrock {:bounds rosenbrock-bounds :linesearch :more-thuente-lbfgspp})
 (opt/minimize :lbfgsb p/rosenbrock {:bounds rosenbrock-bounds :linesearch :lewis-overton})
 (opt/minimize :lbfgsb p/rosenbrock {:bounds rosenbrock-bounds :xtol 1.0e-4 :ftol 1.0e-3 :wolfe 0.5 :weak-wolfe? false})
 (opt/minimize :lbfgsb p/rosenbrock {:bounds rosenbrock-bounds :min-step 1.0e-10 :max-step 1.0})
 (opt/minimize :lbfgsb p/rosenbrock {:bounds rosenbrock-bounds :gradient-h 1.0e-4})
 (lbfgsb/lbfgsb p/rosenbrock {:bounds rosenbrock-bounds :goal :minimize})
 (some? (lbfgsb/parameters {:m 10})))

;; `:debug? true` prints the iterations to the standard output; this page doesn't show it.

;; ## Gradients

;; `:lbfgsb` and `:conjugate-gradient` use the gradient $\nabla f$, a function of the point (always one sequence)
;; returning the sequence of the partial derivatives. It is the gradient of `f` itself, also when maximizing. The
;; three sources:
;;
;; 1. **Finite differences** (the default): $\partial f/\partial x_i \approx (f(x + h e_i) - f(x - h e_i))/2h$, two
;;    evaluations of `f` per variable, step `:gradient-h`.
;; 2. **By hand**: the derivatives written as a function.
;; 3. **Automatic differentiation**: `ad/gradient` of `fastmath.calculus.autodiff` builds the exact gradient from
;;    `f` written with the `ad/` operations (see [Calculus with AutoDiff](calculus.autodiff.html)).

;; The gradient of the Rosenbrock function by hand:
;;
;; $$\nabla f = \left(-2(1 - x) - 400\,x\,(y - x^2),\; 200\,(y - x^2)\right)$$

(defn rosenbrock-gradient [[x y]]
  [(- (* -2.0 (- 1.0 x)) (* 400.0 x (- y (* x x))))
   (* 200.0 (- y (* x x)))])

;; (the test problems give the same as `p/rosenbrock-gradient`) and by automatic differentiation, from the function
;; written with `ad/` operations:

(defn rosenbrock-ad [[x y]] (ad/+ (ad/sq (ad/- 1.0 x)) (ad/* 100.0 (ad/sq (ad/- y (ad/* x x))))))

(def rosenbrock-ad-gradient (ad/gradient rosenbrock-ad))

;; Both give the same values:

[(rosenbrock-gradient [-1.5 2.5]) (rosenbrock-ad-gradient [-1.5 2.5])]

;; The evaluations of `f` and the calls of the gradient for both methods. The counts of `f` include the evaluations of
;; the finite differences:

(def gradient-costs
  (for [method [:lbfgsb :conjugate-gradient]
        [source gradient] [["finite differences" nil] ["by hand" rosenbrock-gradient] ["ad/gradient" rosenbrock-ad-gradient]]]
    (let [[f points] (recorded p/rosenbrock)
          [g calls] (if gradient (recorded gradient) [nil (atom [])])
          [_ value] (opt/minimize method f (cond-> {:bounds rosenbrock-bounds :initial start :max-evals 100000 :max-iters 100000}
                                             g (assoc :gradient g)))]
      [method source (count @points) (count @calls) value])))

(book/table ["method" "gradient" "evaluations of f" "gradient calls" "value"] gradient-costs)

;; With an exact gradient L-BFGS-B evaluates `f` five times less and ends closer to the minimum. The conjugate gradient
;; spends most evaluations in its line searches, so the source of the gradient matters less.

;; ## Comparison

;; Eight [test problems](optimization.problems.html) of two variables on their usual domains; the minima are
;; computed with mpmath.

(def problems
  [{:name "Rosenbrock" :f p/rosenbrock :bounds (p/rosenbrock-bounds 2) :truth :opt-rosenbrock}
   {:name "Beale" :f p/beale :bounds (p/beale-bounds) :truth :opt-beale}
   {:name "Booth" :f p/booth :bounds (p/booth-bounds) :truth :opt-booth}
   {:name "Matyas" :f p/matyas :bounds (p/matyas-bounds) :truth :opt-matyas}
   {:name "Himmelblau" :f p/himmelblau :bounds (p/himmelblau-bounds) :truth :opt-himmelblau}
   {:name "six-hump camel" :f p/six-hump-camel :bounds (p/six-hump-camel-bounds) :truth :opt-six-hump-camel}
   {:name "Branin" :f p/branin :bounds (p/branin-bounds) :truth :opt-branin}
   {:name "McCormick" :f p/mccormick :bounds (p/mccormick-bounds) :truth :opt-mccormick}])

(charts/arrange (for [{:keys [name f bounds truth]} problems
                      :let [[[x0 x1] [y0 y1]] bounds lo (problems/truth truth)]]
                  (charts/field (fn [pt] (m/log10 (+ 1.0 (- (f pt) lo))))
                                {:domain {:x [x0 x1] :y [y0 y1]} :iso? false :x "$x$" :y "$y$" :value "log"
                                 :title (str name " [" x0 ", " x1 "] × [" y0 ", " y1 "]")}))
                {:columns 3 :height 800 :title "The test functions, $\\log_{10}(1 + f - f^*)$"})

;; Every method starts from the default point, the middle of the bounds. A local method can stop in a local minimum or
;; at another point where the gradient is 0, so the error shows whether the start led to the global minimum.

(def local-methods [:nelder-mead :multidirectional-simplex :powell :bobyqa :conjugate-gradient :lbfgsb])

(def comparison
  (for [method local-methods
        {:keys [name f bounds truth]} problems]
    (let [[g points] (recorded f)
          value (try (second (opt/minimize method g {:bounds bounds :max-evals 100000 :max-iters 100000}))
                     (catch Exception _ nil))]
      {:method (clojure.core/name method) :problem name :value value :truth (problems/truth truth)
       :evaluations (count @points)})))

(charts/error-dots (data/error-quantiles-scalar comparison)
                   {:title "Errors of the minima over the eight functions"})

;; Per function:

(book/table ["method" "problem" "value" "error" "evaluations"] (data/errors-scalar comparison))

;; Two failures stand out:
;;
;; * the middle of the six-hump camel box, $(0, 0)$, has a zero gradient: the gradient methods and the multidirectional
;;   simplex stop there at once,
;; * the multidirectional simplex leaves the box of McCormick's function, which falls without end outside it, and
;;   returns a value below the minimum of the box (the bounds of the simplex methods are not constraints).
;;
;; The evaluations per method, summed over the functions:

(book/table ["method" "error at most 1e-6" "largest error of these" "evaluations"] (data/errors-summary comparison 1.0e-6))

;; ## Use cases

;; #### Least squares with an exact gradient

;; The fuel consumption of cars falls with the engine power. A model $mpg = a\,e^{-b\,hp} + c$ is fitted to the
;; `mtcars` data by least squares: the sum of the squared residuals is minimized over $(a, b, c)$.
;;
;; 1. Read the data.
;; 2. Write the sum of squares with `ad/` operations.
;; 3. Build its gradient with `ad/gradient`.
;; 4. Minimize with `:lbfgsb`, in a box which keeps the decay $b$ positive.
;; 5. Plot the fit over the data.

(def cars (map (juxt :hp :mpg) (data/dataset :mtcars)))

(data/source-note :mtcars)

(defn sum-of-squares [[a b c]]
  (ad/sum (map (fn [[hp mpg]] (ad/sq (ad/- mpg (ad/+ c (ad/* a (ad/exp (ad/* -1.0 b hp))))))) cars)))

(def sum-of-squares-gradient (ad/gradient sum-of-squares))

(def fit (opt/minimize :lbfgsb sum-of-squares {:bounds [[0.0 100.0] [0.0 0.1] [0.0 30.0]] :initial [30.0 0.01 10.0]
                                               :gradient sum-of-squares-gradient :stats? true}))

fit

(charts/functions [["fit" (let [[a b c] (:point fit)] (fn [hp] (+ c (* a (m/exp (- (* b hp)))))))]]
                  {:domain [40 340] :points cars :x "horse power" :y "miles per gallon"
                   :title "Fuel consumption of 32 cars and the fitted exponential decay"})

;; ## Reference

(reference/reference)
