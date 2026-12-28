^:kindly/hide-code
(ns calculus.multidimensional
  (:require [fastmath.calculus :as calc]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.problems :as problems]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.calculus)

;; # Multidimensional integration {.unnumbered}

;; Integrals of a function of several variables over a box $[a_1, b_1] \times \dots \times [a_d, b_d]$: probabilities
;; of regions, volumes, expected values of functions of several random variables, averages over a domain. Two methods
;; are available:
;;
;; * `cubature` is deterministic and adaptive, accurate for smooth integrands in a few dimensions,
;; * `vegas` is a Monte Carlo method with a statistical error, for many dimensions or rough integrands.
;;
;; Both take the integrand as a function of one argument, the point, and the bounds as sequences. The page covers:
;;
;; * **Cubature**: the Genz-Malik rule, its limits and options, infinite bounds, convergence.
;; * **VEGAS**: importance and stratified sampling, the adaptation of the samples, the options, many dimensions,
;;   missed peaks.
;; * **Comparison** of both on test integrals, and **Use cases** (the probability of a region).

(require '[fastmath.calculus :as calc]
         '[fastmath.random :as r])

;; The examples integrate a crescent-shaped function over $[-\pi, \pi]^2$:
;;
;; $$f(x, y) = e^{-2(\cos y - x^2/2)^2 - \cos(x + 1)}$$

(defn crescent [[x y]] (m/exp (- (* -2.0 (m/sq (- (m/cos y) (/ (* x x) 2.0)))) (m/cos (inc x)))))

(def box-lower [(- m/PI) (- m/PI)])
(def box-upper [m/PI m/PI])

(charts/field crescent {:domain {:x [(- m/PI) m/PI] :y [(- m/PI) m/PI]} :x "$x$" :y "$y$" :value "$f$"
                        :title "The crescent integrand"})

;; Its integral, computed with high precision, is:

(problems/truth :crescent-2d)

;; ## Cubature

(book/defined-functions "Cubature" '[cubature])

;; `cubature` (a port of HCubature.jl) integrates a smooth function over a box to a requested accuracy. It applies the
;; Genz-Malik rule of degree 7 to a box: $2^d + 2d^2 + 2d + 1$ points, exact for polynomials of degree 7, with an
;; embedded rule of degree 5 for the error estimate. The box with the largest error is divided in two along the axis
;; with the largest fourth difference of $f$, until
;;
;; $$E \le \max(\text{rel}\,|I|, \text{abs})$$
;;
;; The number of points of one box grows like $2^d$, so the method suits a few dimensions, up to about 7. Infinite
;; bounds are substituted as in `integrate` (see [Univariate integration](calculus.integration.html)). A
;; one-dimensional box goes to the Gauss-Kronrod rule of `integrate`.
;;
;; The calls `(cubature f lower upper)` and `(cubature f lower upper options)` return the integral as a double (the
;; best estimate when a limit stopped it), or a map with `:info? true`.

(book/parameters [{:name "`f`" :meaning "the integrand" :values "a function of a vector of doubles returning a double"}
                  {:name "`lower`, `upper`" :meaning "the bounds $a_i$, $b_i$" :values "sequences of numbers or infinities of equal length; a reversed dimension changes the sign"}
                  {:name "`:initdiv`" :meaning "equal pieces of each dimension at the start" :values "integer $\\ge 1$, default 2"}
                  {:name "`:max-evals`" :meaning "limit of calls of `f`" :values "integer, default `Integer/MAX_VALUE`"}
                  {:name "`:max-iters`" :meaning "limit of rounds (applications of the rule), the first included" :values "integer, default 64"}
                  {:name "`:rel`" :meaning "relative tolerance" :values "default `1e-7`"}
                  {:name "`:abs`" :meaning "absolute tolerance" :values "default `1e-7`"}
                  {:name "`:info?`" :meaning "return a map with the details instead of the value" :values "`false` (default), `true`"}])

;; The map of `:info? true`:
;;
;; * `:result` - the value of the integral,
;; * `:error` - the error estimate,
;; * `:iterations` - the number of rounds,
;; * `:evaluations` - the number of calls of `f`,
;; * `:subdivisions` - the final number of boxes,
;; * `:fail?` - `false`, or `:max-iters` or `:max-evals` when that limit stopped the computation.

(book/examples
 (calc/cubature crescent box-lower box-upper)
 (calc/cubature (fn [[x y]] (* x y)) [0 0] [1 1])
 (calc/cubature (fn [[x y]] (* x y)) [1 0] [0 1]))

;; #### Limits and options

;; The default 64 rounds are not enough for the relative tolerance $10^{-7}$ on the crescent. The first run ends with
;; `:fail? :max-iters`. The options change the accuracy and the cost:

(book/table ["options" "result" "error estimate" "evaluations" "boxes" "`:fail?`"]
            (for [options [{} {:max-iters 2000} {:rel 1.0e-3} {:initdiv 8} {:max-iters 10} {:max-evals 500}
                           {:abs 1.0e-3 :rel 0.0 :max-iters 2000}]
                  :let [{:keys [result error evaluations subdivisions fail?]}
                        (calc/cubature crescent box-lower box-upper (assoc options :info? true))]]
              [(str options) (format "%.9f" result) (format "%.1e" error) evaluations subdivisions (str fail?)]))

;; #### Infinite bounds

;; A bivariate normal density with the means $(-1, 1)$ integrates to 1 over the plane:

(calc/cubature (fn [[x y]] (/ (m/exp (* -0.5 (+ (m/sq (inc x)) (m/sq (dec y))))) m/TWO_PI))
               [##-Inf ##-Inf] [##Inf ##Inf])

;; #### Convergence

;; The error against the evaluations for tolerances `:rel` from $10^{-2}$ to $10^{-10}$ (with `:abs 0`, no limit of
;; rounds, at most $2\cdot 10^5$ evaluations) on the Genz integrands over $[0, 1]^2$ (see [Comparison](#comparison)):
;;
;; * the oscillatory and corner-peak integrands converge fastest,
;; * the sharp product peak, the kink (continuous) and the jump (discontinuous) need 10 to 100 times more evaluations
;;   for the same error, because the boxes have to shrink around the peak and the lines where $f$ is not smooth.

^:kindly/hide-code
(def cubature-convergence
  (vec (for [family problems/genz-families
             :let [{:keys [label f lower upper truth]} (problems/genz family 2)]]
         [label (->> (range 2 11)
                     (map (fn [k] (let [{:keys [result evaluations]}
                                        (calc/cubature f lower upper {:rel (m/pow 10.0 (- k)) :abs 0.0 :info? true
                                                                      :max-iters 100000 :max-evals 200000})]
                                    [evaluations (m/abs (- result truth))])))
                     distinct
                     (sort-by first))])))

(charts/series cubature-convergence {:log-x? true :log-y? true :x "evaluations" :y "absolute error"
                                    :title "Error of cubature against evaluations on the 2D Genz integrands"})

;; ## VEGAS

(book/defined-functions "VEGAS" '[vegas])

;; `vegas` estimates an integral from random samples, so its cost does not grow exponentially with the dimension. It
;; returns the estimate with its standard deviation. The plain Monte Carlo estimate with $N$ samples $x_k$ drawn from
;; a density $p$ is
;;
;; $$I \approx \frac{1}{N}\sum_{k=1}^{N} \frac{f(x_k)}{p(x_k)}$$
;;
;; with the variance
;;
;; $$\sigma^2 \approx \frac{1}{N}\left(\frac{1}{N}\sum_{k=1}^{N}\frac{f(x_k)^2}{p(x_k)^2} - I^2\right)$$
;;
;; The variance is smallest when $p$ follows $|f|$. VEGAS adapts $p$ to $f$ in two ways:
;;
;; * importance sampling: $p$ is a product of one-dimensional densities, each piecewise constant on a grid of
;;   `:nintervals` intervals, and the grid moves after every iteration towards the regions of large $|f|$ (`:alpha`
;;   sets the speed),
;; * stratified sampling (VEGAS+): the box is divided into hypercubes, `:nstrats` per dimension, and each gets a
;;   number of samples proportional to its variance (`:beta` damps the changes).
;;
;; The estimates $I_j \pm \sigma_j$ of the iterations are combined with the weights $1/\sigma_j^2$:
;;
;; $$I = \sigma^2 \sum_j \frac{I_j}{\sigma_j^2}, \qquad \frac{1}{\sigma^2} = \sum_j \frac{1}{\sigma_j^2}$$
;;
;; Their consistency is measured by
;;
;; $$\chi^2 = \sum_j \frac{(I_j - I)^2}{\sigma_j^2}$$
;;
;; $\chi^2$ per degree of freedom about 1 and its probability $Q$ above 0.25 mean consistent iterations. The error
;; falls like $1/\sqrt{N}$ in any dimension. The method is from Lepage (2021).

(book/parameters [{:name "`f`" :meaning "the integrand" :values "a function of a point (a reused `double[]` for finite bounds, a vector otherwise) returning a finite double"}
                  {:name "`lower`, `upper`" :meaning "the bounds $a_i$, $b_i$" :values "sequences of numbers or infinities of equal length"}
                  {:name "`:max-iters`" :meaning "iterations after the warmup" :values "integer $\\ge 1$, default 10"}
                  {:name "`:nevals`" :meaning "samples per iteration" :values "integer $\\ge 2$, default 10000"}
                  {:name "`:nintervals`" :meaning "grid intervals per dimension" :values "integer $\\ge 1$, default 1000"}
                  {:name "`:nstrats`" :meaning "strata per dimension" :values "a number or a sequence cycled over the dimensions, default from `:nevals`; 1 is the original VEGAS"}
                  {:name "`:warmup`" :meaning "iterations which only adapt the grid" :values "integer $\\ge 0$, default 0"}
                  {:name "`:alpha`" :meaning "speed of the grid adaptation" :values "number $\\ge 0$, default 0.5 (VEGAS+), 1.5 (VEGAS)"}
                  {:name "`:beta`" :meaning "damping of the stratification" :values "number $\\ge 0$, default 0.75"}
                  {:name "`:rel`" :meaning "relative accuracy of $\\sigma$" :values "default `5e-4`"}
                  {:name "`:abs`" :meaning "absolute accuracy of $\\sigma$" :values "default `5e-4`"}
                  {:name "`:random-sequence`" :meaning "source of the samples" :values "`:uniform` (default) - independent random points; the low-discrepancy sequences, which cover the box more evenly: `:r2` - Roberts' R2 additive recurrence (at most 15 dimensions), `:sobol` - Sobol (1000), `:halton` - Halton (40)"}
                  {:name "`:jitter`" :meaning "the amount of random noise added to the points of a low-discrepancy sequence (breaks its regular pattern, see `fastmath.random/jittered-sequence-generator`); 0 - the plain sequence" :values "number $\\ge 0$, default 0.75"}
                  {:name "`:rng`" :meaning "random number generator, seed it to reproduce a result" :values "`fastmath.random/rng`, default a new generator per call"}
                  {:name "`:info?`" :meaning "return a map with the details instead of the value" :values "`false` (default), `true`"}
                  {:name "`:record-data?`" :meaning "store the samples and the grid of every iteration (with `:info?`)" :values "`false` (default), `true`"}])

;; The iterations stop when $\sigma \le \max(\text{rel}\,|I|, \text{abs})$, or after `:max-iters` iterations. The calls
;; `(vegas f lower upper)` and `(vegas f lower upper options)` return the estimate as a double, or a map with
;; `:info? true`:
;;
;; * `:result` - the estimate $I$,
;; * `:sd` - its standard deviation $\sigma$,
;; * `:iterations` - the number of iterations, without the warmup,
;; * `:evaluations` - the number of calls of `f`, with the warmup,
;; * `:nintervals` - the size of the grid,
;; * `:nstrats` - the strata per dimension,
;; * `:nhcubes` - the number of hypercubes,
;; * `:chi2-avg` - $\chi^2$ per degree of freedom,
;; * `:dof` - the degrees of freedom, the iterations minus one,
;; * `:Q` - the probability of $\chi^2$, `NaN` after one iteration,
;; * `:data`, `:hcubes` - the recorded samples and grids, with `:record-data?`.

(book/examples
 (calc/vegas crescent box-lower box-upper {:rng (r/rng :mersenne 1)})
 (calc/vegas crescent box-lower box-upper {:rng (r/rng :mersenne 1)})
 (calc/vegas crescent box-lower box-upper {:rng (r/rng :mersenne 2)}))

;; The same seed gives the same estimate. The map of one run:

(calc/vegas crescent box-lower box-upper {:rng (r/rng :mersenne 1) :info? true})

;; #### Adaptation

;; The samples of the iterations 1, 3 and 10 (rows; 5000 samples each, a grid of 20 intervals), for the original VEGAS
;; (`:nstrats 1`, left) and VEGAS+ with 10 strata per dimension (right). The grid of VEGAS concentrates the
;; samples in the rectangles where $f$ is large and leaves the rest almost empty. The strata of VEGAS+ keep a share of
;; samples in every hypercube and follow the crescent more closely.

^:kindly/hide-code
(defn adaptation-samples
  [options]
  (:data (calc/vegas crescent box-lower box-upper
                     (merge {:info? true :record-data? true :max-iters 10 :nevals 5000 :nintervals 20
                             :rel 0.0 :abs 0.0 :rng (r/rng :mersenne 3)}
                            options))))

^:kindly/hide-code
(def adaptation
  (let [runs (for [[label options] [["VEGAS" {:nstrats 1}] ["VEGAS+" {:nstrats 10}]]]
               [label (adaptation-samples options)])]
    (for [i [0 2 9] [label data] runs]
      [(str label ", iteration " (inc i)) (:samples (nth data i))])))

(charts/field-panels (mapv (fn [[label _]] [label crescent]) adaptation)
                     {:domain {:x [(- m/PI) m/PI] :y [(- m/PI) m/PI]} :columns 2 :n 60
                      :facet-points (into {} adaptation) :point-size 2 :point-alpha 60
                      :width 560 :height 800 :value "$f$" :x "$x$" :y "$y$"
                      :title "Samples of VEGAS and VEGAS+ in the iterations 1, 3 and 10"})

;; #### Options

;; Each row changes one option of the default run (seeded generators):

^:kindly/hide-code
(def option-runs
  [["default" {}]
   [":nstrats 1 (VEGAS)" {:nstrats 1}]
   [":nstrats 5" {:nstrats 5}]
   [":alpha 1.5" {:alpha 1.5}]
   [":alpha 0" {:alpha 0.0}]
   [":beta 0" {:beta 0.0}]
   [":warmup 5" {:warmup 5}]
   [":nevals 1000" {:nevals 1000}]
   [":nintervals 10" {:nintervals 10}]
   [":max-iters 3, :rel 0, :abs 0" {:max-iters 3 :rel 0.0 :abs 0.0}]
   [":rel 1e-5, :abs 0" {:rel 1.0e-5 :abs 0.0}]
   [":random-sequence :sobol" {:random-sequence :sobol}]
   [":random-sequence :halton" {:random-sequence :halton}]
   [":random-sequence :r2" {:random-sequence :r2}]
   [":random-sequence :r2, :jitter 0" {:random-sequence :r2 :jitter 0.0}]])

(book/table ["options" "result" "error" "sd" "iterations" "evaluations" "Q"]
            (for [[label options] option-runs
                  :let [{:keys [result sd iterations evaluations Q]}
                        (calc/vegas crescent box-lower box-upper (merge {:info? true :rng (r/rng :mersenne 11)} options))]]
              [label (format "%.6f" result) (format "%.1e" (m/abs (- result (problems/truth :crescent-2d))))
               (format "%.1e" sd) iterations evaluations (if (m/nan? Q) "NaN" (format "%.2f" Q))]))

;; The table shows:
;;
;; * the default run stops after 4 iterations, when $\sigma$ meets the accuracy $5 \cdot 10^{-4}$ relative to the
;;   result,
;; * the error is mostly below $\sigma$, as expected of a statistical error,
;; * the original VEGAS and few samples per iteration (`:nevals 1000`) give the largest $\sigma$,
;; * the accuracy `:rel 1e-5` is not reached in 10 iterations,
;; * the low-discrepancy sequences cover the box more evenly than random samples and give smaller errors for the same
;;   $\sigma$.

;; #### Many dimensions

;; The error of Monte Carlo integration does not depend on the dimension. The integral of $e^{-\|v\|^2}$ over
;; $[-1, 3]^{16}$ has the closed form
;;
;; $$\left[\frac{\sqrt{\pi}}{2}(\operatorname{erf} 1 + \operatorname{erf} 3)\right]^{16}$$

(problems/truth :exp-norm-16d)

;; The first round of `cubature` alone would need about $4 \cdot 10^9$ evaluations ($2^{16}$ boxes, each with
;; $2^{16} + 2\cdot 16^2 + 2\cdot 16 + 1$ points). Strata in every dimension would give too many hypercubes, so
;; `:nstrats` is a cycled sequence:

(calc/vegas (fn [v] (m/exp (- (reduce + (map m/sq v))))) (repeat 16 -1.0) (repeat 16 3.0)
            {:nstrats [4 1 2 1] :beta 0.5 :rng (r/rng :mersenne 5) :info? true})

;; #### Missed peaks

(book/possible-issue "the default absolute accuracy"
                     "A narrow peak $e^{-10^4\\|x - 0.3\\|^2}$ in $[0, 1]^4$ has the integral $(\\sqrt{\\pi}/100)^4 \\approx 9.87 \\cdot 10^{-8}$. The first 10000 samples miss it. The estimate and its $\\sigma$ are tiny, below the default absolute accuracy $5 \\cdot 10^{-4}$, so the run stops after one iteration. With a zero absolute accuracy the run goes on and the grid finds the peak, but the early iterations which missed it stay in the weighted mean. The result is still 20% low and `:Q` is 0, the sign of inconsistent iterations. Warmup iterations adapt the grid without entering the result. `cubature` misses the peak in the same way with its default `:abs`."
                     (book/table ["method" "options" "result" "sd or error" "iterations" "Q"]
                                 (let [peak (fn [v] (m/exp (* -1.0e4 (reduce + (map (fn [x] (m/sq (- x 0.3))) v)))))]
                                   (concat
                                    (for [options [{} {:abs 0.0 :max-iters 50} {:abs 0.0 :warmup 10}]
                                          :let [{:keys [result sd iterations Q]}
                                                (calc/vegas peak [0 0 0 0] [1 1 1 1]
                                                            (merge {:rng (r/rng :mersenne 1) :info? true} options))]]
                                      ["vegas" (str options) (format "%.3e" result) (format "%.1e" sd) iterations
                                       (if (m/nan? Q) "NaN" (format "%.2f" Q))])
                                    (for [options [{} {:abs 0.0 :max-evals 2000000}]
                                          :let [{:keys [result error iterations]}
                                                (calc/cubature peak [0 0 0 0] [1 1 1 1] (assoc options :info? true))]]
                                      ["cubature" (str options) (format "%.3e" result) (format "%.1e" error) iterations ""])))))

;; ## Comparison

;; `cubature`, `vegas` and the original VEGAS (`:nstrats 1`) with their default options on integrals with known values:
;;
;; * the Genz integrands over $[0, 1]^2$ ($a = 5$, $u = (0.3, 0.6)$) and $[0, 1]^3$ ($a = 3$, $u = (0.3, 0.6, 0.45)$),
;; * the crescent above,
;; * $e^{-\|v\|^2}$ over $[-1, 3]^2$,
;; * the random walk integral of the GSL manual, singular at four corners of the box:
;;
;; $$\frac{1}{\pi^3}\int_{[0,\pi]^3} \frac{dx\,dy\,dz}{1 - \cos x\cos y\cos z} = \frac{\Gamma(1/4)^4}{4\pi^3}$$
;;
;; The Genz integrands over $[0, 1]^2$, each with its own colour scale:

(charts/arrange (mapv (fn [family] (let [{:keys [label f]} (problems/genz family 2)]
                                     (charts/field f {:domain {:x [0.0 1.0] :y [0.0 1.0]} :title label})))
                      problems/genz-families)
                {:columns 3 :height 640 :title "The Genz integrands over the unit square"})

;; The random walk integrand grows without bound towards four corners of the box, where $\cos x \cos y \cos z = 1$:
;; $(0, 0, 0)$, $(\pi, \pi, 0)$, $(\pi, 0, \pi)$ and $(0, \pi, \pi)$. Its slice at $z = 0.3$ shows two of the peaks:

(charts/surface (fn [[x y]] (problems/gsl-walk [x y 0.3]))
                {:domain {:x [0.0 m/PI] :y [0.0 m/PI]} :x "$x$" :y "$y$" :z "$f(x, y, 0.3)$"
                 :title "The random walk integrand at z = 0.3"})

^:kindly/hide-code
(def multi-problems
  (concat (for [d [2 3] family problems/genz-families
                :let [{:keys [label] :as p} (problems/genz family d)]]
            (assoc p :label (str label " " d "D") :group (str "Genz " d "D")))
          [{:label "crescent 2D" :group "smooth" :f crescent :lower box-lower :upper box-upper :truth (problems/truth :crescent-2d)}
           {:label "exp-norm 2D" :group "smooth" :f problems/exp-norm :lower [-1.0 -1.0] :upper [3.0 3.0] :truth (m/sq problems/exp-norm-1d)}
           {:label "GSL walk 3D" :group "singular" :f problems/gsl-walk :lower [0.0 0.0 0.0] :upper [m/PI m/PI m/PI] :truth problems/gsl-walk-truth}]))

^:kindly/hide-code
(def multi-comparison
  (vec (for [{:keys [label group f lower upper truth]} multi-problems
             [method run] [["cubature" #(calc/cubature f lower upper {:info? true :max-evals 1000000})]
                           ["vegas" #(calc/vegas f lower upper {:info? true :rng (r/rng :mersenne 21)})]
                           ["vegas, :nstrats 1" #(calc/vegas f lower upper {:info? true :nstrats 1 :rng (r/rng :mersenne 21)})]]
             :let [{:keys [result evaluations]} (try (run) (catch Exception _ {:result nil}))]]
         {:method method :problem label :group group :value result :truth truth :evaluations evaluations})))

;; The methods sorted by the number of integrals with an error at most $10^{-4}$:

(book/table ["method" "error at most 1e-4" "largest error of these" "evaluations"] (data/errors-summary multi-comparison 1.0e-4))

;; The largest error of each method per group of integrals (a failure and an error above 1 are drawn at 1):

(charts/error-dots (data/error-measures-scalar multi-comparison :group)
                   {:title "Largest error per group of integrals" :x "absolute error (log scale)"})

;; The errors and the evaluations of each integral:

(let [order (map first (data/errors-summary multi-comparison 1.0e-4))
      by-key (into {} (map (juxt (juxt :method :problem) identity)) multi-comparison)]
  (book/table (cons "integral" (mapcat (fn [o] [(str o " error") "evaluations"]) order))
              (for [{:keys [label]} multi-problems]
                (cons label (mapcat (fn [method]
                                      (let [{:keys [value truth evaluations]} (by-key [method label])]
                                        (if (and value (m/valid-double? value))
                                          [(format "%.1e" (m/abs (- value truth))) evaluations]
                                          ["failed" ""])))
                                    order)))))

;; The results:
;;
;; * `cubature` stops at its 64 rounds on most integrals. It is still far more accurate than `vegas` on the smooth
;;   ones ($10^{-6}$ to $10^{-11}$) with a few thousand evaluations.
;; * The jump (discontinuous) and the singular random walk integrand leave `cubature` at $10^{-3}$.
;; * `vegas` reaches its statistical accuracy with $10^4$ to $10^5$ samples. It is the better method only for the
;;   singular integrand.
;; * The original VEGAS, without strata, is less accurate than VEGAS+ on most integrals.

;; ## Use cases

;; #### The probability of a region

;; The probability that two independent standard normal variables satisfy $x^2 + y^2 \le 1$ (inside the unit disk) is
;; $1 - e^{-1/2} \approx 0.3935$. The procedure:
;;
;; 1. Write the integrand: the joint density times the indicator of the region.
;; 2. Integrate it over a box containing the region.
;; 3. Compare the methods. The indicator jumps on the circle: `vegas` is not affected, `cubature` reaches its limit of
;;    rounds with an error of about $2 \cdot 10^{-3}$.

(defn in-disk-density [[x y]]
  (if (<= (+ (* x x) (* y y)) 1.0) (/ (m/exp (* -0.5 (+ (* x x) (* y y)))) m/TWO_PI) 0.0))

(charts/field in-disk-density {:domain {:x [-1.0 1.0] :y [-1.0 1.0]} :x "$x$" :y "$y$" :value "density"
                               :title "The integrand: the normal density inside the unit disk"})

(calc/vegas in-disk-density [-1 -1] [1 1] {:rng (r/rng :mersenne 8) :info? true})

(calc/cubature in-disk-density [-1 -1] [1 1] {:info? true})

(- 1.0 (m/exp -0.5))

;; ## Reference

(reference/reference)
