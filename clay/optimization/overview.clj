^:kindly/hide-code
(ns optimization.overview
  (:require [fastmath.optimization :as opt]
            [fastmath.optimization.problems :as p]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.problems :as problems]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.optimization 'fastmath.optimization.acm 'fastmath.optimization.lbfgsb 'fastmath.optimization.sceua
               'fastmath.optimization.problems)

;; # Optimization {.unnumbered}

;; `fastmath.optimization` finds the minimum or the maximum of a function: parameters of a model fitted to data,
;; a likelihood maximised, a cost or an error minimised, the best setting of an expensive experiment, a linear
;; program. This page covers:
;;
;; * **Minimizing and maximizing**: `minimize`, `maximize` and `optimize`, the entry points to the methods, the function
;;   they accept, their common options and the `:stats?` maps.
;; * **Methods**: what each method needs and gives, and the page where it is described.
;; * **Procedures around a method**: `minimizer` and `maximizer` for many runs from chosen points, `scan-and-minimize`
;;   and `scan-and-maximize` for a search of the whole domain.
;; * **Recording evaluations**: a few lines which show where a method evaluated the function.
;; * A **Comparison** of all the methods on the Rosenbrock function, and a **Use case**: a maximum likelihood fit.
;;
;; The pages of this part:
;;
;; * [Local methods](optimization.local.html): Brent, Nelder-Mead and the multidirectional simplex, Powell, BOBYQA,
;;   the conjugate gradient and L-BFGS-B, with the gradient from finite differences, by hand or by automatic
;;   differentiation.
;; * [Global methods](optimization.global.html): CMA-ES and the shuffled complex evolution for functions with many
;;   local minima.
;; * [Bayesian optimization](optimization.bayesian.html): `bayesian-optimization` for expensive functions.
;; * [Linear programming](optimization.linear.html): `linear-optimization`, the simplex method.
;; * [Test problems](optimization.problems.html): `fastmath.optimization.problems`, functions with known minima.
;;
;; The methods, by their keys:
;;
;; * `:brent` - Brent's method, one variable in an interval,
;; * `:nelder-mead` - the Nelder-Mead simplex,
;; * `:multidirectional-simplex` - the multidirectional simplex of Torczon,
;; * `:powell` - Powell's conjugate directions,
;; * `:bobyqa` - BOBYQA, quadratic models in a box,
;; * `:conjugate-gradient` (also `:non-linear-conjugate-gradient`) - the non-linear conjugate gradient,
;; * `:lbfgsb` - L-BFGS-B, a quasi-Newton method in a box,
;; * `:cmaes` - CMA-ES, the covariance matrix adaptation evolution strategy,
;; * `:sceua` - SCE-UA, the Shuffled Complex Evolution method of the University of Arizona.

(require '[fastmath.optimization :as opt])

;; The running example is the Rosenbrock function `p/rosenbrock` of the [test problems](optimization.problems.html),
;; a curved valley with the minimum $f(1, 1) = 0$ at its flat bottom:
;;
;; $$f(x, y) = (1 - x)^2 + 100\,(y - x^2)^2$$

(require '[fastmath.optimization.problems :as p])

(def rosenbrock-bounds [[-2.0 2.0] [-1.0 3.0]])

;; Its values on this box reach about 2500, so a linear colour scale shows only the two high corners. The maps of this
;; part colour $\log_{10}(1 + f)$: the logarithm shows the valley, the shift keeps the minimum $f = 0$ at 0. The
;; surface beside the map shows the same values in 3D:

(charts/arrange [(charts/field (fn [x] (m/log10 (inc (p/rosenbrock x))))
                               {:domain {:x [-2 2] :y [-1 3]} :points [[1.0 1.0]] :x "$x$" :y "$y$" :value "$\\log_{10}(1 + f)$"
                                :title "Rosenbrock, log colour scale, minimum (1, 1)"})
                 (charts/surface (fn [x] (m/log10 (inc (p/rosenbrock x))))
                                 {:domain {:x [-2 2] :y [-1 3]} :x "$x$" :y "$y$" :z "$\\log_{10}(1 + f)$"
                                  :title "Rosenbrock surface, log scale"})]
                {:height 450})

;; ## Minimizing and maximizing

(book/defined-functions "Minimizing and maximizing" '[minimize maximize optimize])

;; `minimize` finds a point where a function has its smallest value, `maximize` its largest one. The method is the
;; first argument. A minimum is local: the smallest value in a neighbourhood. Local methods (the
;; [Local methods](optimization.local.html) page) find the one nearest to the start, global methods
;; ([Global methods](optimization.global.html)) search for the smallest one of a box. For a cheap function with many
;; minima `scan-and-minimize` is the alternative (see [Scan and optimize](#scan-and-optimize)).
;;
;; The function `f` receives the point and returns a number:
;;
;; * by default the point is one sequence of numbers: a Java `double` array in the methods, a lazy sequence at the
;;   scanned points of the scan, a vector in `bayesian-optimization`. Read it with destructuring or `nth`, not with
;;   functions of vectors only, and don't change it (SCE-UA reuses the array),
;; * with `:vector-arg? false` the coordinates are separate arguments, `(f x y)`,
;; * `:brent` passes a number by default, a sequence with one number with `:vector-arg? true`.
;;
;; The calls:
;;
;; * `(minimize method f options)` returns `[point value]`, the point of the minimum and the value of `f` there,
;; * `(maximize method f options)` returns `[point value]` of the maximum,
;; * `(optimize method f options)` returns the same, with the goal from `:goal` of `options`.
;;
;; With `:stats? true` the result is a map (see [The statistics](#the-statistics)).

;; The three forms of `f`, one call each:

[(opt/minimize :nelder-mead (fn [[x y]] (+ (m/sq (- x 1.0)) (m/sq (+ y 2.0)))) {:initial [0.0 0.0]})
 (opt/minimize :nelder-mead (fn [x y] (+ (m/sq (- x 1.0)) (m/sq (+ y 2.0)))) {:initial [0.0 0.0] :vector-arg? false})
 (opt/minimize :brent (fn [x] (m/sq (- x 1.0))) {:bounds [[-3.0 3.0]]})]

;; The types of the points `f` receives from a method, from the scan and from `bayesian-optimization`:

(defn point-types
  "The set of the types of the points passed to `f` by `run`, a function of `f`."
  [run]
  (let [types (atom #{})]
    (run (fn [v] (swap! types conj (type v)) (p/sphere v)))
    @types))

(def square [[-1.0 1.0] [-1.0 1.0]])

[(point-types (fn [f] (opt/minimize :lbfgsb f {:bounds square})))
 (point-types (fn [f] (opt/scan-and-minimize :nelder-mead f {:bounds square :parallel? false :rng (r/rng :jdk 1)})))
 (point-types (fn [f] (doall (take 2 (opt/bayesian-optimization f {:bounds square :warm-up 50 :rng (r/rng :jdk 1)})))))]

(book/parameters [{:name "`method`" :meaning "the algorithm" :values (str "`:brent`, `:nelder-mead`, `:multidirectional-simplex`, `:powell`, `:bobyqa`, `:conjugate-gradient` (also `:non-linear-conjugate-gradient`), `:lbfgsb` (" (book/see "optimization/local.clj") "), `:cmaes`, `:sceua` (" (book/see "optimization/global.clj") ")")}
                  {:name "`f`" :meaning "the function" :values "a function of the point returning a number; the point is one sequence (`:vector-arg? true`) or separate arguments"}
                  {:name "`:bounds`" :meaning "the box searched" :values "`[[lo hi] ...]`, one pair per dimension; required by `:brent`, `:bobyqa`, `:lbfgsb`, `:cmaes`, `:sceua`; for the other methods it only sets the start and the initial step"}
                  {:name "`:initial`" :meaning "the starting point" :values "a sequence of numbers (a number for `:brent`), default the middle of `:bounds`"}
                  {:name "`:goal`" :meaning "minimum or maximum (`optimize` only)" :values "`:minimize` (default) - the smallest value, `:maximize` - the largest value"}
                  {:name "`:vector-arg?`" :meaning "how `f` receives the point" :values "`true` - one sequence (default), `false` - separate arguments (default for `:brent`, which receives a number)"}
                  {:name "`:gradient`" :meaning "the gradient of `f` (`:lbfgsb`, `:conjugate-gradient`)" :values (str "a function of the point returning a sequence, default finite differences (" (book/see "optimization/local.clj" "Gradients") ")")}
                  {:name "`:max-evals`" :meaning "limit of evaluations of `f`" :values "integer, default 10000; exceeding it throws (`:lbfgsb` has no limit)"}
                  {:name "`:max-iters`" :meaning "limit of iterations" :values "integer; exceeding it throws, except `:lbfgsb`, `:cmaes` and `:sceua`, which return the best point found"}
                  {:name "`:stats?`" :meaning "the form of the result" :values "`false` - `[point value]` (default), `true` - a map"}])

(book/examples
 (opt/minimize :nelder-mead p/rosenbrock {:bounds rosenbrock-bounds})
 (opt/minimize :lbfgsb p/rosenbrock {:bounds rosenbrock-bounds :initial [-1.5 2.5]})
 (opt/maximize :brent m/sin {:bounds [[0.0 3.0]]})
 (opt/optimize :brent m/sin {:bounds [[0.0 3.0]] :goal :maximize})
 (opt/minimize :powell (fn [x y] (p/rosenbrock [x y])) {:initial [0.0 0.0] :vector-arg? false}))

;; The value is the value of `f`, also when maximizing:

(opt/maximize :bobyqa (fn [[x y]] (- 2.0 (m/sq x) (m/sq y))) {:bounds [[-1.0 1.0] [-1.0 1.0]]})

;; A method stops when the value changes less than its tolerance, so the point is accurate to about the square root
;; of the tolerance, the value to the tolerance itself:

(opt/minimize :nelder-mead p/rosenbrock {:bounds rosenbrock-bounds :initial [-1.5 2.5]})

;; A limit too small throws:

(try (opt/minimize :nelder-mead p/rosenbrock {:bounds rosenbrock-bounds :max-evals 50})
     (catch Exception e (ex-message e)))

(try (opt/minimize :nelder-mead p/rosenbrock {:bounds rosenbrock-bounds :max-iters 10})
     (catch Exception e (ex-message e)))

;; An unknown method throws `ex-info` with the allowed values:

(try (opt/minimize :bfgs p/rosenbrock {:bounds rosenbrock-bounds})
     (catch Exception e (ex-data e)))

;; #### The statistics

;; `:stats? true` returns a map. The Apache Commons Math methods (`:brent`, `:nelder-mead`,
;; `:multidirectional-simplex`, `:powell`, `:bobyqa`, `:conjugate-gradient`, `:cmaes`) give:
;;
;; * `:point`, `:value` - the result,
;; * `:evaluations` - the number of calls of `f` (without the calls of a finite difference gradient),
;; * `:iterations` - the number of iterations (always 0 for `:bobyqa`),
;; * `:lo`, `:hi` - the interval searched, `:brent` only.

(opt/minimize :nelder-mead p/rosenbrock {:bounds rosenbrock-bounds :stats? true})

(opt/minimize :brent m/sin {:bounds [[2.0 6.0]] :stats? true})

;; `:lbfgsb` gives:
;;
;; * `:point`, `:value` - the result,
;; * `:iterations` - the number of iterations,
;; * `:gradient` - the gradient at the point,
;; * `:status` - why it stopped: `:converged` (the gradient is small), `:stalled` (the value stopped changing) or
;;   `:max-iterations`.

(opt/minimize :lbfgsb p/rosenbrock {:bounds rosenbrock-bounds :stats? true})

;; `:sceua` gives:
;;
;; * `:point`, `:value`, `:evaluations`, `:iterations` (loops),
;; * `:status` - `:converged-range` (the population shrank), `:converged-improvement` (the best value stopped
;;   improving) or `:max-iterations`,
;; * `:complexes` - the number of complexes in the last loop.

(opt/minimize :sceua p/rosenbrock {:bounds rosenbrock-bounds :stats? true :rng (r/rng :jdk 1)})

;; ## Methods

;; The methods differ in what they need (bounds, a gradient) and what they are for (one minimum near a start, or
;; the smallest one of a box). The method-specific options are described with each method.

(book/table ["method" "dimensions" "bounds" "derivatives" "search"]
            [["`:brent`" "1" "required, an interval" "none" "local"]
             ["`:nelder-mead`" "any" "optional, the size of the initial simplex" "none" "local"]
             ["`:multidirectional-simplex`" "any" "optional, the size of the initial simplex" "none" "local"]
             ["`:powell`" "any" "optional, only the default start" "none" "local"]
             ["`:bobyqa`" "2 or more" "required, constraints" "none" "local"]
             ["`:conjugate-gradient`" "any" "optional, only the default start" "gradient" "local"]
             ["`:lbfgsb`" "any" "required, constraints, infinite with `:initial`" "gradient" "local"]
             ["`:cmaes`" "any" "required, constraints" "none" "global, random"]
             ["`:sceua`" "any" "required, constraints" "none" "global, random"]]
            {:widths [5 2 6 2 3]})

;; A procedure to choose:
;;
;; 1. One variable: `:brent`.
;; 2. A smooth function with a gradient (by hand or automatic differentiation): `:lbfgsb`, `:conjugate-gradient`
;;    without bounds.
;; 3. A smooth function without a gradient: `:bobyqa` in a box, `:nelder-mead` or `:powell` without bounds; `:lbfgsb`
;;    with finite differences is often the fastest.
;; 4. Many local minima: `:cmaes`, `:sceua`, or the scan (see [Scan and optimize](#scan-and-optimize)).
;; 5. Every evaluation is expensive (seconds or more): `bayesian-optimization`
;;    ([Bayesian optimization](optimization.bayesian.html)).
;; 6. A linear function with linear constraints: `linear-optimization`
;;    ([Linear programming](optimization.linear.html)).

;; ## Procedures around a method

;; #### Starting points

(book/defined-functions "Starting points" '[minimizer maximizer])

;; `minimizer` and `maximizer` fix the method, the function and the options. The returned function runs the search
;; from a given start, so several starts are one `map`.
;;
;; The calls:
;;
;; * `(minimizer method f options)` returns a function of the initial point; it returns what `minimize` returns,
;; * `(maximizer method f options)` returns the same for `maximize`.
;;
;; The initial point replaces `:initial` of `options`, `nil` means the default start.

(book/parameters [{:name "`method`, `f`, `options`" :meaning "as `minimize`" :values (str "see " (book/see "optimization/overview.clj" "Minimizing and maximizing"))}
                  {:name "the argument of the result" :meaning "the initial point" :values "a sequence of numbers (a number for `:brent`), `nil` - the default"}])

;; Himmelblau's function `p/himmelblau` has four minima with the value 0:
;;
;; $$f(x, y) = (x^2 + y - 11)^2 + (x + y^2 - 7)^2$$

(charts/arrange [(charts/field (fn [x] (m/log10 (inc (p/himmelblau x))))
                               {:domain {:x [-5 5] :y [-5 5]} :x "$x$" :y "$y$" :value "$\\log_{10}(1 + f)$"
                                :title "Himmelblau, log colour scale"})
                 (charts/surface p/himmelblau {:domain {:x [-5 5] :y [-5 5]} :x "$x$" :y "$y$" :z "$f$"
                                               :title "Himmelblau surface"})]
                {:height 450})

(def himmelblau-minimizer (opt/minimizer :lbfgsb p/himmelblau {:bounds (p/himmelblau-bounds)}))

;; Four starts give the four minima:

(def himmelblau-starts [[4.0 4.0] [-4.0 4.0] [-4.0 -4.0] [4.0 -4.0]])

(def himmelblau-minima (map himmelblau-minimizer himmelblau-starts))

himmelblau-minima

(charts/field (fn [x] (m/log10 (inc (p/himmelblau x))))
              {:domain {:x [-5 5] :y [-5 5]} :points (map first himmelblau-minima) :x "$x$" :y "$y$"
               :value "$\\log_{10}(1 + f)$" :title "Himmelblau, log colour scale: minima from four starts"})

(book/examples
 (himmelblau-minimizer nil)
 ((opt/maximizer :brent m/sin {:bounds [[0.0 7.0]]}) 1.0))

;; #### Scan and optimize

(book/defined-functions "Scan and optimize" '[scan-and-minimize scan-and-maximize scan-and-optimize])

;; The scan searches a whole box: it evaluates `f` at `:N` points spread over the box, starts the method from the best
;; `:n` of them in parallel and returns the best result. Use it for a cheap function with several minima.
;;
;; The calls:
;;
;; * `(scan-and-minimize method f options)` returns the best `[point value]` (a map with `:stats?`), `nil` when every
;;   run failed,
;; * `(scan-and-maximize method f options)` returns the same for the maximum,
;; * `(scan-and-optimize method f options)` returns the same with the goal from `:goal`.

(book/parameters [{:name "`method`, `f`" :meaning "as `minimize`" :values (str "see " (book/see "optimization/overview.clj" "Minimizing and maximizing"))}
                  {:name "`:bounds`" :meaning "the box scanned, required" :values "finite `[[lo hi] ...]`"}
                  {:name "`:N`" :meaning "the number of scanned points" :values "integer, default 100, at least $4.5 + d\\log_2 d$ in $d$ dimensions"}
                  {:name "`:n`" :meaning "the number of runs" :values "a fraction of `:N` when at most 1 (default 0.05), else the count; at least 1"}
                  {:name "`:jitter`" :meaning "the randomness of the scanned points" :values "0 - a regular low discrepancy sequence, 1 - fully jittered, default 0.25"}
                  {:name "`:parallel?`" :meaning "run the searches in parallel" :values "`true` (default; `f` must be thread safe), `false` - one after another"}
                  {:name "`:rng`" :meaning "the random generator of the scan and of the runs" :values "a generator of `fastmath.random/rng`; seed it to repeat a result, default a new one per call"}
                  {:name "`:take-last-n`" :meaning "how many results" :values "0 or 1 - the best one (default), more - the best `n` results, best first"}
                  {:name "`:goal`" :meaning "minimum or maximum (`scan-and-optimize` only)" :values "`:minimize` (default), `:maximize`"}
                  {:name "other options" :meaning "the options of the method" :values "`:initial` is replaced by the scanned points"}])

;; The four best results on Himmelblau's function are the four minima:

(opt/scan-and-minimize :lbfgsb p/himmelblau {:bounds [[-5.0 5.0] [-5.0 5.0]] :N 200 :n 20 :take-last-n 4
                                            :rng (r/rng :jdk 1)})

;; The same seed gives the same result, in parallel and one after another:

(= (opt/scan-and-minimize :cmaes p/himmelblau {:bounds [[-5.0 5.0] [-5.0 5.0]] :rng (r/rng :jdk 3)})
   (opt/scan-and-minimize :cmaes p/himmelblau {:bounds [[-5.0 5.0] [-5.0 5.0]] :rng (r/rng :jdk 3) :parallel? false}))

(book/examples
 (opt/scan-and-minimize :nelder-mead p/himmelblau {:bounds [[-5.0 5.0] [-5.0 5.0]] :N 50 :n 3 :rng (r/rng :jdk 2)})
 (opt/scan-and-maximize :brent m/sin {:bounds [[0.0 20.0]] :rng (r/rng :jdk 2)})
 (opt/scan-and-optimize :powell p/himmelblau {:bounds [[-5.0 5.0] [-5.0 5.0]] :goal :minimize :n 0.1 :jitter 0.0 :rng (r/rng :jdk 2)}))

;; A run which throws (a limit exceeded) is skipped; when every run fails the result is `nil`:

(opt/scan-and-minimize :nelder-mead p/himmelblau {:bounds [[-5.0 5.0] [-5.0 5.0]] :max-evals 5 :rng (r/rng :jdk 2)})

;; ## Recording evaluations

;; A method calls `f` many times. A wrapper which stores each point shows where: the path of the search, the cost of
;; a method. These lines are all that is needed, the point is copied into a vector because the methods pass an array:

(defn recorded
  "`f` which stores every evaluated point, and the atom with the points."
  [f]
  (let [points (atom [])]
    [(fn [pt] (swap! points conj (vec pt)) (f pt)) points]))

;; The evaluations of Nelder-Mead and of L-BFGS-B on the Rosenbrock function from $(-1.5, 2.5)$:

(def nelder-mead-points
  (let [[f points] (recorded p/rosenbrock)]
    (opt/minimize :nelder-mead f {:bounds rosenbrock-bounds :initial [-1.5 2.5]})
    @points))

(def lbfgsb-points
  (let [[f points] (recorded p/rosenbrock)]
    (opt/minimize :lbfgsb f {:bounds rosenbrock-bounds :initial [-1.5 2.5]})
    @points))

[(count nelder-mead-points) (count lbfgsb-points)]

(charts/field-panels [["nelder-mead" (fn [x] (m/log10 (inc (p/rosenbrock x))))]
                      ["lbfgsb" (fn [x] (m/log10 (inc (p/rosenbrock x))))]]
                     {:domain {:x [-3.2 2.2] :y [-1.2 4.2]} :columns 2
                      :facet-paths {"nelder-mead" [["evaluations" nelder-mead-points]]
                                    "lbfgsb" [["evaluations" lbfgsb-points]]}
                      :x "$x$" :y "$y$" :value "$\\log_{10}(1 + f)$"
                      :title "Evaluated points from (-1.5, 2.5) to the minimum (1, 1), log colour scale"})

;; Nelder-Mead leaves the box of the bounds early: its bounds only size the first simplex. Each finite difference
;; gradient of L-BFGS-B evaluates two neighbours per variable around the point, so its points form small clusters;
;; it reaches the corners of the box in its first line searches.

;; ## Comparison

;; Every method from $(-1.5, 2.5)$ on the Rosenbrock function (`:brent` takes one variable and is left out): the
;; error of the value (the minimum is 0), the distance of the point from $(1, 1)$, and the number of evaluations
;; counted by `recorded`.

^:kindly/hide-code
(def comparison-methods [:nelder-mead :multidirectional-simplex :powell :bobyqa :conjugate-gradient :lbfgsb :cmaes :sceua])

(def comparison
  (for [method comparison-methods]
    (let [[f points] (recorded p/rosenbrock)
          [[x y] value] (opt/minimize method f {:bounds rosenbrock-bounds :initial [-1.5 2.5] :rng (r/rng :jdk 1)
                                                :max-evals 100000 :max-iters 100000})]
      {:method method :value value :distance (m/hypot (- x 1.0) (- y 1.0)) :evaluations (count @points)})))

(book/table ["method" "value" "distance from (1, 1)" "evaluations"]
            (map (juxt :method :value :distance :evaluations) comparison))

(charts/arrange
 [(charts/error-dots (map (fn [{:keys [method value distance]}]
                            [(name method) (array-map "value error" (- value (problems/truth :opt-rosenbrock))
                                                      "distance" distance)])
                          comparison)
                     {:title "Errors on the Rosenbrock function"})
  (charts/labelled-scatter (map (fn [{:keys [method value evaluations]}] [evaluations (max 1.0e-17 value) (name method)])
                           comparison)
                           {:log-x? true :log-y? true :x "evaluations" :y "value error"
                            :title "Cost against error"})]
 {:height 450})

;; BOBYQA and L-BFGS-B reach the rounding level, with 131 and 465 evaluations; most evaluations of L-BFGS-B go to the
;; finite difference gradient (see [Gradients](optimization.local.html#gradients)). The multidirectional simplex
;; needs over twenty thousand for a much larger error: the simplex keeps its shape and crawls along the curved valley.

;; ## Use cases

;; #### Maximum likelihood

;; The eruption times of the Old Faithful geyser form two groups. A mixture of two normal distributions models
;; them: a weight $w$ of the first component and the means and standard deviations of both. The fit maximises the log
;; likelihood.
;;
;; 1. Read the data.
;; 2. Write the log likelihood as a function of the parameter vector.
;; 3. Maximise it in a box of sensible parameters with a method for smooth functions.
;; 4. Plot the fitted density over the data.

;; The data:

(def eruptions (map :eruptions (data/dataset :faithful)))

(data/source-note :faithful)

;; The log likelihood of the mixture:

(defn mixture [[w mu1 sd1 mu2 sd2]]
  (r/distribution :mixture {:distrs [(r/distribution :normal {:mu mu1 :sd sd1})
                                     (r/distribution :normal {:mu mu2 :sd sd2})]
                            :weights [w (- 1.0 w)]}))

(defn log-likelihood [params] (r/log-likelihood (mixture params) eruptions))

;; The maximum, with BOBYQA in a box:

(def fitted
  (opt/maximize :bobyqa log-likelihood {:bounds [[0.05 0.95] [1.0 6.0] [0.05 2.0] [1.0 6.0] [0.05 2.0]]
                                        :initial [0.5 2.0 0.5 4.0 0.5]}))

fitted

(charts/functions [["fitted mixture" (fn [x] (r/pdf (mixture (first fitted)) x))]]
                  {:domain [1.0 6.0] :points (map (fn [x] [x 0.0]) eruptions) :x "eruption time [min]" :y "density"
                   :title "Old Faithful eruptions: the fitted mixture of two normal distributions"})

;; ## Reference

(reference/reference)
