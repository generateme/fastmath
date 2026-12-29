^:kindly/hide-code
(ns optimization.global
  (:require [fastmath.optimization :as opt]
            [fastmath.optimization.acm :as acm]
            [fastmath.optimization.sceua :as sceua]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.problems :as problems]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.optimization 'fastmath.optimization.acm 'fastmath.optimization.sceua)

;; # Global methods {.unnumbered}

;; A function with many local minima traps a local method in the minimum nearest to its start. A global method
;; searches the whole box with a population of points and random moves. It needs many more evaluations, and it finds
;; the smallest minimum with a high probability, not with certainty. This page covers:
;;
;; * **CMA-ES**: the covariance matrix adaptation evolution strategy.
;; * **Shuffled complex evolution**: SCE-UA, evolving complexes of points.
;; * **Reproducible runs**: the `:rng` option.
;; * A **Comparison** over 20 seeds on four functions, with the scan of
;;   [Scan and optimize](optimization.overview.html#scan-and-optimize) as a third global method, and a **Use case**.
;;
;; Both methods are called through `minimize`, `maximize` or `optimize` with the common options of
;; [Minimizing and maximizing](optimization.overview.html#minimizing-and-maximizing); both require `:bounds`.

(require '[fastmath.optimization :as opt])

;; The running example is the egg holder function on $[-512, 512]^2$, with the minimum
;; $f(512, 404.2319\dots) = -959.6406\dots$ on the edge of the box:
;;
;; $$f(x, y) = -(y + 47)\sin\sqrt{\left|\tfrac{x}{2} + y + 47\right|} - x\sin\sqrt{|x - (y + 47)|}$$

(defn egg-holder [[x y]]
  (let [y47 (+ y 47.0)]
    (- (* (- y47) (m/sin (m/sqrt (m/abs (+ y47 (* 0.5 x))))))
       (* x (m/sin (m/sqrt (m/abs (- x y47))))))))

(def egg-holder-bounds [[-512.0 512.0] [-512.0 512.0]])

(def egg-holder-minimum (problems/truth :opt-eggholder))

egg-holder-minimum

(charts/field egg-holder {:domain {:x [-512 512] :y [-512 512]} :points [[512.0 404.2319]] :x "$x$" :y "$y$"
                          :value "$f$" :title "The egg holder function and its minimum at (512, 404.23)"})

;; A local method from the middle stops in a nearby local minimum:

(opt/minimize :lbfgsb egg-holder {:bounds egg-holder-bounds})

;; ## CMA-ES

(book/defined-functions "CMA-ES" '[acm/cmaes])

;; CMA-ES samples a population of points from a normal distribution, moves the mean towards the best of them and
;; adapts the covariance matrix to the directions of the successful steps, so the cloud of points stretches along a
;; valley and shrinks near a minimum. It needs no derivatives and keeps the points in the bounds. Its result
;; depends on the random generator.
;;
;; The call:
;;
;; * `(minimize :cmaes f options)` returns `[point value]`; `(acm/cmaes f options)` is the same with `:goal` in
;;   `options`.

(book/parameters [{:name "`:bounds`" :meaning "the box, required, constraints" :values "finite pairs"}
                  {:name "`:initial`" :meaning "the first mean" :values "default the middle of the bounds"}
                  {:name "`:sigma`" :meaning "the first spread of the population" :values "a fraction of each range, default 0.2"}
                  {:name "`:population-size`" :meaning "the points of a generation" :values "default $\\lceil 4 + 3\\ln d \\rceil$ in $d$ dimensions; larger - a more global search"}
                  {:name "`:stop-fitness`" :meaning "stop when the value is below it (above it when maximizing)" :values "a number; default `nil` - no such test"}
                  {:name "`:active-cma?`" :meaning "learn also from the worst points" :values "`true` (default) - active update of the covariance, `false` - only the best points"}
                  {:name "`:diagonal-only`" :meaning "first iterations with a diagonal covariance" :values "integer, default 0; faster in many dimensions"}
                  {:name "`:check-feasible-count`" :meaning "resampling of a point outside the bounds" :values "integer, default 0"}
                  {:name "`:rng`" :meaning "the random generator" :values "a generator of `fastmath.random/rng`; default a new one per call"}
                  {:name "`:rel`, `:abs`" :meaning "the tolerance of the change of the value" :values "defaults `1e-10`"}
                  {:name "`:max-iters`" :meaning "the limit of generations" :values "default 10000; reaching it returns the best point (`:max-evals` is ignored)"}])

;; Twenty runs from the middle with different seeds, the default population and a larger one:

(defn cmaes-runs [options]
  (for [seed (range 20)]
    (opt/minimize :cmaes egg-holder (merge {:bounds egg-holder-bounds :rng (r/rng :jdk seed)} options))))

(def cmaes-default (cmaes-runs {}))

(def cmaes-large (cmaes-runs {:population-size 40 :sigma 0.5}))

;; The number of runs which found the minimum (an error below 0.1):

(defn found [runs] (count (filter (fn [[_ v]] (< (- v egg-holder-minimum) 0.1)) runs)))

[(found cmaes-default) (found cmaes-large)]

(charts/arrange [(charts/field egg-holder {:domain {:x [-512 512] :y [-512 512]} :points (map first cmaes-default)
                                           :x "$x$" :y "$y$" :value "$f$" :title "Default population: 20 results"})
                 (charts/field egg-holder {:domain {:x [-512 512] :y [-512 512]} :points (map first cmaes-large)
                                           :x "$x$" :y "$y$" :value "$f$" :title "40 points, sigma 0.5: 20 results"})]
                {:height 450})

(book/examples
 (opt/minimize :cmaes egg-holder {:bounds egg-holder-bounds :rng (r/rng :jdk 1)})
 (opt/minimize :cmaes egg-holder {:bounds egg-holder-bounds :initial [400.0 400.0] :rng (r/rng :jdk 1)})
 (opt/minimize :cmaes egg-holder {:bounds egg-holder-bounds :sigma 0.5 :population-size 40 :rng (r/rng :jdk 1)})
 (opt/minimize :cmaes egg-holder {:bounds egg-holder-bounds :stop-fitness -900.0 :population-size 40 :rng (r/rng :jdk 1)})
 (opt/minimize :cmaes egg-holder {:bounds egg-holder-bounds :active-cma? false :rng (r/rng :jdk 1)})
 (opt/minimize :cmaes egg-holder {:bounds egg-holder-bounds :diagonal-only 10 :check-feasible-count 5 :rng (r/rng :jdk 1)})
 (opt/minimize :cmaes egg-holder {:bounds egg-holder-bounds :rel 1.0e-4 :abs 1.0e-4 :max-iters 50 :rng (r/rng :jdk 1)})
 (acm/cmaes egg-holder {:bounds egg-holder-bounds :goal :maximize :rng (r/rng :jdk 1)}))

;; The statistics:

(opt/minimize :cmaes egg-holder {:bounds egg-holder-bounds :rng (r/rng :jdk 1) :stats? true})

;; ## Shuffled complex evolution

(book/defined-functions "Shuffled complex evolution" '[sceua/sceua])

;; SCE-UA (Duan, Sorooshian and Gupta) spreads a population over the box and splits it into complexes. Each complex
;; evolves by simplex steps of random subcomplexes, then the complexes are shuffled, which shares the information
;; between them. It needs many evaluations and is robust on rough functions.
;;
;; The call:
;;
;; * `(minimize :sceua f options)` returns `[point value]`; `(sceua/sceua f options)` is the same with `:goal` in
;;   `options`.

(book/parameters [{:name "`:bounds`" :meaning "the box, required, constraints" :values "finite pairs with $lo < hi$, up to 1000 dimensions"}
                  {:name "`:initial`" :meaning "a point added to the first population" :values "default none"}
                  {:name "`:complexes`" :meaning "the number of complexes" :values "default 5"}
                  {:name "`:complex-size`" :meaning "the points of a complex" :values "default $2d + 1$"}
                  {:name "`:subcomplex-size`" :meaning "the points of an evolution step" :values "from 2 to `:complex-size`, default $d + 1$"}
                  {:name "`:evolution-steps`" :meaning "the steps of a complex in one loop" :values "default `:complex-size`"}
                  {:name "`:min-complexes`" :meaning "the number of complexes at the end" :values "default `:complexes` (constant); smaller - one complex less after each loop, the worst points removed"}
                  {:name "`:stop-loops`, `:stop-improvement`" :meaning "stop when the best value improved by less than `:stop-improvement` (relative, default `1e-5`) over `:stop-loops` loops (default 40)" :values "status `:converged-improvement`"}
                  {:name "`:stop-range`" :meaning "stop when the population is smaller than this fraction of the box" :values "default `1e-3`, status `:converged-range`"}
                  {:name "`:max-evals`" :meaning "the limit of evaluations" :values "default 10000; exceeding it throws"}
                  {:name "`:max-iters`" :meaning "the limit of loops" :values "default 10000; reaching it returns the best point, status `:max-iterations`"}
                  {:name "`:rng`" :meaning "the random generator" :values "a generator of `fastmath.random/rng`, default a new one; `:mersenne` is faster"}
                  {:name "`:jitter`" :meaning "the randomness of the first population" :values "from 0 (a regular sequence) to 1, default 0.25"}
                  {:name "`:parallel?`" :meaning "evolve the complexes in parallel" :values "`false` (default), `true` - `f` must be thread safe; each complex gets its own generator"}
                  {:name "`:pca-recovery?`" :meaning "repair a population collapsed into a subspace" :values "`false` (default), `true` - points moved along the lost directions"}])

(def sceua-default
  (for [seed (range 20)]
    (opt/minimize :sceua egg-holder {:bounds egg-holder-bounds :rng (r/rng :jdk seed)})))

(found sceua-default)

;; SCE-UA finds the minimum in some runs; CMA-ES ends in a local minimum in every run above.

(charts/field egg-holder {:domain {:x [-512 512] :y [-512 512]} :points (map first sceua-default) :x "$x$" :y "$y$"
                          :value "$f$" :title "SCE-UA: 20 results"})

(book/examples
 (opt/minimize :sceua egg-holder {:bounds egg-holder-bounds :rng (r/rng :jdk 1)})
 (opt/minimize :sceua egg-holder {:bounds egg-holder-bounds :initial [500.0 400.0] :rng (r/rng :jdk 1)})
 (opt/minimize :sceua egg-holder {:bounds egg-holder-bounds :complexes 10 :complex-size 7 :subcomplex-size 4 :rng (r/rng :jdk 1)})
 (opt/minimize :sceua egg-holder {:bounds egg-holder-bounds :evolution-steps 3 :min-complexes 2 :rng (r/rng :jdk 1)})
 (opt/minimize :sceua egg-holder {:bounds egg-holder-bounds :stop-loops 5 :stop-improvement 1.0e-3 :rng (r/rng :jdk 1)})
 (opt/minimize :sceua egg-holder {:bounds egg-holder-bounds :stop-range 1.0e-5 :max-iters 100 :rng (r/rng :jdk 1)})
 (opt/minimize :sceua egg-holder {:bounds egg-holder-bounds :jitter 0.0 :parallel? true :pca-recovery? true :rng (r/rng :mersenne 1)})
 (sceua/sceua egg-holder {:bounds egg-holder-bounds :goal :maximize :rng (r/rng :jdk 1)}))

;; The statistics tell why the run ended:

(opt/minimize :sceua egg-holder {:bounds egg-holder-bounds :rng (r/rng :jdk 1) :stats? true})

(opt/minimize :sceua egg-holder {:bounds egg-holder-bounds :rng (r/rng :jdk 1) :stats? true :stop-loops 3})

;; A limit of evaluations below the first population (`:complexes` times `:complex-size`) throws:

(try (opt/minimize :sceua egg-holder {:bounds egg-holder-bounds :max-evals 10}) (catch Exception e (ex-message e)))

;; ## Reproducible runs

;; Both methods draw random numbers from `:rng`. A generator seeded with the same value gives the same result; without
;; `:rng` every call creates a new generator, so the results differ:

(= (opt/minimize :cmaes egg-holder {:bounds egg-holder-bounds :rng (r/rng :jdk 7)})
   (opt/minimize :cmaes egg-holder {:bounds egg-holder-bounds :rng (r/rng :jdk 7)}))

(= (opt/minimize :sceua egg-holder {:bounds egg-holder-bounds})
   (opt/minimize :sceua egg-holder {:bounds egg-holder-bounds}))

;; ## Comparison

;; Four functions with many local minima; CMA-ES with a population of 40, SCE-UA with the defaults and the scan with
;; L-BFGS-B (200 scanned points, 10 runs). Each method runs with 20 seeds; the minima are computed with mpmath. The
;; errors are capped at 1, so a run which ended in another local minimum is drawn at 1.

(def problems
  [{:name "egg holder" :f egg-holder :bounds egg-holder-bounds :truth :opt-eggholder}
   {:name "Rastrigin" :f (fn [[x y]] (+ 20.0 (* x x) (* -10.0 (m/cos (* m/TWO_PI x))) (* y y) (* -10.0 (m/cos (* m/TWO_PI y)))))
    :bounds [[-5.12 5.12] [-5.12 5.12]] :truth :opt-rastrigin}
   {:name "Ackley" :f (fn [[x y]] (+ (* -20.0 (m/exp (* -0.2 (m/sqrt (* 0.5 (+ (* x x) (* y y)))))))
                                     (- (m/exp (* 0.5 (+ (m/cos (* m/TWO_PI x)) (m/cos (* m/TWO_PI y))))))
                                     20.0 m/E))
    :bounds [[-32.768 32.768] [-32.768 32.768]] :truth :opt-ackley}
   {:name "six-hump camel" :f (fn [[x y]] (+ (* (+ 4.0 (* -2.1 x x) (/ (* x x x x) 3.0)) x x) (* x y) (* (+ -4.0 (* 4.0 y y)) y y)))
    :bounds [[-3.0 3.0] [-2.0 2.0]] :truth :opt-six-hump-camel}])

(charts/arrange (for [{:keys [name f bounds]} problems :let [[[x0 x1] [y0 y1]] bounds]]
                  (charts/field f {:domain {:x [x0 x1] :y [y0 y1]} :iso? false :x "$x$" :y "$y$" :value "$f$"
                                   :title (str name " [" x0 ", " x1 "] × [" y0 ", " y1 "]")}))
                {:columns 2 :height 700 :title "The test functions"})

(defn run [method f bounds seed]
  (let [calls (atom 0)
        g (fn [p] (swap! calls inc) (f p))
        rng (r/rng :jdk seed)
        [_ value] (case method
                    "cmaes" (opt/minimize :cmaes g {:bounds bounds :population-size 40 :sigma 0.5 :rng rng})
                    "sceua" (opt/minimize :sceua g {:bounds bounds :rng rng})
                    "scan + lbfgsb" (opt/scan-and-minimize :lbfgsb g {:bounds bounds :N 200 :n 10 :parallel? false :rng rng}))]
    [value @calls]))

(def comparison
  (for [method ["cmaes" "sceua" "scan + lbfgsb"]
        {:keys [name f bounds truth]} problems
        seed (range 20)]
    (let [[value evaluations] (run method f bounds seed)]
      {:method method :problem name :value value :truth (problems/truth truth) :evaluations evaluations})))

(charts/error-dots (for [{:keys [name]} problems
                         [method {:strs [median largest]}] (data/error-quantiles-scalar (filter #(= name (:problem %)) comparison))]
                     [(str method ", " name) (array-map "median" median "largest" largest)])
                   {:title "Errors over 20 seeds: the median and the largest"})

;; The median number of evaluations of a run:

(book/table ["method" "egg holder" "Rastrigin" "Ackley" "six-hump camel"]
            (for [method ["cmaes" "sceua" "scan + lbfgsb"]]
              (cons method (for [{:keys [name]} problems]
                             (let [es (sort (map :evaluations (filter #(and (= method (:method %)) (= name (:problem %))) comparison)))]
                               (nth es 10))))))

;; ## Use cases

;; #### A maximum in a rough landscape

;; The procedure for an unknown function with many extrema:
;;
;; 1. Plot it, or evaluate it on a grid, to see the scale of its features.
;; 2. Run a global method with several seeds.
;; 3. Polish the best result with a local method started from it.
;; 4. Accept the result when the seeds agree.

;; The function: the maximum of $\sin x\,\sin y\,e^{-(x^2 + y^2)/50}$ on $[-10, 10]^2$, a grid of bumps under a wide
;; bell.

(defn bumps [[x y]] (* (m/sin x) (m/sin y) (m/exp (/ (- (+ (* x x) (* y y))) 50.0))))

(charts/field bumps {:domain {:x [-10 10] :y [-10 10]} :x "$x$" :y "$y$" :value "$f$"
                     :title "Bumps under a bell"})

;; Global runs with five seeds:

(def bump-runs
  (for [seed (range 5)]
    (opt/maximize :sceua bumps {:bounds [[-10.0 10.0] [-10.0 10.0]] :rng (r/rng :jdk seed)})))

bump-runs

;; The best one polished with BOBYQA; a small first trust region keeps it near the start:

(opt/maximize :bobyqa bumps {:bounds [[-10.0 10.0] [-10.0 10.0]] :initial (first (apply max-key second bump-runs))
                             :initial-radius 0.1})

;; The seeds agree on the value; the two points are the symmetric maxima $\pm(1.51, 1.51)$.

;; ## Reference

(reference/reference)
