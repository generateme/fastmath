^:kindly/hide-code
(ns optimization.bayesian
  (:require [fastmath.optimization :as opt]
            [fastmath.optimization.problems :as p]
            [fastmath.interpolation.gp :as gp]
            [fastmath.kernel :as k]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.problems :as problems]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.optimization)

;; # Bayesian optimization {.unnumbered}

;; Bayesian optimization finds the maximum of a function which is expensive to evaluate: a simulation, a training of
;; a model, a physical experiment. It spends computation between the evaluations to choose each next point well. A
;; Gaussian process (see [Gaussian processes](interpolation.gp.html)) models the function from the visited points.
;; An acquisition (utility) function of the model's mean and uncertainty picks the next point. This page covers:
;;
;; * **Bayesian optimization**: `bayesian-optimization`, its options and the steps it returns, drawn step by step.
;; * **Acquisition functions**: the expected improvement, the upper confidence bound, the probability of improvement
;;   and their logarithms.
;; * **The Gaussian process**: the kernel, its scale, the noise and the normalisation.
;; * **Minimizing** a function by negation, and a function of two variables.
;; * A **Comparison** of the acquisition functions over seeds, and a **Use case**: a bandwidth tuned on held-out data.

(require '[fastmath.optimization :as opt])

;; ## Bayesian optimization

(book/defined-functions "Bayesian optimization" '[bayesian-optimization])

;; The procedure:
;;
;; 1. Evaluate `f` at a few initial points (`:init-points`).
;; 2. Fit a Gaussian process to the visited points: the posterior mean $\mu(x)$ and standard deviation $\sigma(x)$.
;; 3. Maximize the acquisition function $u(x)$, built from $\mu$ and $\sigma$, over the bounds.
;; 4. Evaluate `f` at the maximum of $u$, add the point, go to step 2.
;;
;; `bayesian-optimization` always maximizes. It returns a lazy sequence of the steps, so the number of evaluations is
;; the number of steps taken (plus the initial points).
;;
;; The call:
;;
;; * `(bayesian-optimization f options)` returns a lazy sequence of maps, one per step.
;;
;; Each step is a map:
;;
;; * `:x`, `:y` - the best point visited so far and its value,
;; * `:xs`, `:ys` - all visited points and their values, vectors in the order of evaluation (the initial points first,
;;   the point of the step last),
;; * `:gp` - the Gaussian process fitted before the step,
;; * `:util-fn` - the acquisition function of the step, a function of a point,
;; * `:util-best` - the maximum of the acquisition function, the point evaluated in the step.

(book/parameters [{:name "`f`" :meaning "the function to maximize" :values "a function of the point (one vector, or separate arguments with `:vector-arg? false`) returning a finite number; anything else throws `ex-info` with the point and the value"}
                  {:name "`:bounds`" :meaning "the box, required" :values "finite `[[lo hi] ...]`, one pair per dimension"}
                  {:name "`:init-points`" :meaning "the initial evaluations" :values "a positive integer (default 3) - points of a jittered low discrepancy sequence, or a non-empty sequence of points inside the bounds"}
                  {:name "`:utility-function-type`" :meaning "the acquisition function" :values (str "`:ei` (default), `:ucb`, `:poi`, `:log-ei`, `:log-ucb`, `:log-poi` (" (book/see "optimization/bayesian.clj" "Acquisition functions") ")")}
                  {:name "`:utility-param`" :meaning "the parameter of the acquisition" :values "$\\kappa$ of `:ucb` and `:log-ucb` (default 2.576), $\\xi$ of the others (default 0.001)"}
                  {:name "`:kernel`" :meaning "the covariance of the Gaussian process" :values (str "a keyword of `fastmath.kernel/kernel` (default `:matern-52`) or a kernel function (" (book/see "kernels/vector.clj") ")")}
                  {:name "`:kscale`" :meaning "the scale of the kernel" :values "positive, default 1.0"}
                  {:name "`:noise`" :meaning "the noise variance of the observations" :values "not negative, default `1e-8`; larger for a noisy `f`"}
                  {:name "`:normalize?`" :meaning "standardize the values before the fit" :values "`true` (default; the Gaussian process default is `false`), `false` - the values as they are"}
                  {:name "`:warm-up`" :meaning "points scanned to maximize the acquisition" :values "a positive integer, default 1000 per dimension"}
                  {:name "`:jitter`" :meaning "the randomness of the initial and the scanned points" :values "from 0 to 1, default 0.25"}
                  {:name "`:optimizer`" :meaning "the method maximizing the acquisition" :values (str "a method of `minimize`, default `:lbfgsb` (" (book/see "optimization/overview.clj" "Methods") ")")}
                  {:name "`:optimizer-params`" :meaning "options of that method" :values "a map; the scan options, `:bounds`, `:rng`, `:stats?` are set by the function"}
                  {:name "`:vector-arg?`" :meaning "how `f` receives the point" :values "`true` (default) - one sequence, `false` - separate arguments"}
                  {:name "`:rng`" :meaning "the random generator" :values "a generator of `fastmath.random/rng`; seed it to repeat the steps, default a new one per call"}])

;; The running example is a function of one variable with two maxima in $[-1, 2]$, the global one at the left:
;;
;; $$f(x) = -\sin 3x - x^2 + 0.7x$$

(defn f1 [[x]] (- (- (m/sin (* 3.0 x))) (* x x) (* -0.7 x)))

(def bounds-1 [[-1.0 2.0]])

;; Five steps from three initial points:

(def steps (take 5 (opt/bayesian-optimization f1 {:bounds bounds-1 :rng (r/rng :jdk 3)})))

;; The best point and value after each step:

(map (juxt :x :y) steps)

;; The visited points of the last step, the newest last:

(:xs (last steps))

^:kindly/hide-code
(defn step-row
  "Two charts of a step: the posterior with its band, the truth and the points, and the acquisition with its maximum."
  [i {:keys [gp util-fn util-best xs ys]}]
  (let [visited (remove (fn [[p _]] (= p util-best)) (map vector xs ys))
        [ux] util-best]
    [(charts/band [["posterior" (fn [x] (first (gp/predict gp [x] true)))
                    (fn [x] (let [[mu sd] (gp/predict gp [x] true)] [(- mu (* 2.0 sd)) (+ mu (* 2.0 sd))]))]]
                  {:domain [-1.0 2.0] :truth (fn [x] (f1 [x])) :points (map (fn [[[x] y]] [x y]) visited) :point-size 8
                   :x "$x$" :y "$f(x)$" :title (str "Step " (inc i) ": posterior, band $\\pm 2\\sigma$")})
     (charts/functions [["acquisition" (fn [x] (util-fn [x]))]]
                       {:domain [-1.0 2.0] :points [[ux (util-fn [ux])]] :x "$x$" :y "$u(x)$"
                        :title (str "Step " (inc i) ": expected improvement, next point")})]))

(charts/arrange (mapcat step-row (range) (take 4 steps)) {:columns 2 :height 800
                                                          :title "The first four steps"})

;; Each row is a step. The left chart shows the posterior mean with its band and the visited points. The right chart
;; shows the acquisition function with its maximum, the next point. The band is narrow at the visited points and
;; wide between them. The expected improvement is large where the mean is high or the band is wide.

(book/examples
 (:y (nth (opt/bayesian-optimization f1 {:bounds bounds-1 :init-points 5 :rng (r/rng :jdk 1)}) 3))
 (:y (nth (opt/bayesian-optimization f1 {:bounds bounds-1 :init-points [[0.0] [1.0]] :rng (r/rng :jdk 1)}) 3))
 (:y (nth (opt/bayesian-optimization f1 {:bounds bounds-1 :warm-up 50 :rng (r/rng :jdk 1)}) 3))
 (:y (nth (opt/bayesian-optimization f1 {:bounds bounds-1 :jitter 0.0 :rng (r/rng :jdk 1)}) 3))
 (:y (nth (opt/bayesian-optimization f1 {:bounds bounds-1 :optimizer :brent :rng (r/rng :jdk 1)}) 3))
 (:y (nth (opt/bayesian-optimization f1 {:bounds bounds-1 :optimizer :nelder-mead :optimizer-params {:max-evals 500} :rng (r/rng :jdk 1)}) 3))
 (:y (nth (opt/bayesian-optimization (fn [x] (f1 [x])) {:bounds bounds-1 :vector-arg? false :rng (r/rng :jdk 1)}) 3)))

;; The same seed gives the same steps:

(= (map :xs (take 3 (opt/bayesian-optimization f1 {:bounds bounds-1 :rng (r/rng :jdk 5)})))
   (map :xs (take 3 (opt/bayesian-optimization f1 {:bounds bounds-1 :rng (r/rng :jdk 5)}))))

;; Invalid options throw `ex-info` at the call, before any step; a `nil` option means its default:

(try (opt/bayesian-optimization f1 {:bounds bounds-1 :init-points 0}) (catch Exception e (ex-data e)))

(try (opt/bayesian-optimization f1 {:bounds bounds-1 :kernel :foo}) (catch Exception e (dissoc (ex-data e) :allowed)))

;; ## Acquisition functions

;; The acquisition function $u(x)$ balances exploitation (a high mean $\mu$) and exploration (a large uncertainty
;; $\sigma$). With the best visited value $y^*$ and $z = (\mu - y^* - \xi)/\sigma$:
;;
;; * `:ei`, the expected improvement over $y^*$:
;;
;; $$u(x) = (\mu - y^* - \xi)\,\Phi(z) + \sigma\,\varphi(z)$$
;;
;; * `:ucb`, the upper confidence bound:
;;
;; $$u(x) = \mu + \kappa\,\sigma$$
;;
;; * `:poi`, the probability of improvement:
;;
;; $$u(x) = \Phi(z)$$
;;
;; $\Phi$ and $\varphi$ are the standard normal distribution function and density. Where $\sigma = 0$ (a visited point
;; without noise) `:ei` is $\max(\mu - y^* - \xi, 0)$ and `:poi` is 1 or 0. The log versions have the same maxima
;; with a better scale for the optimizer:
;;
;; * `:log-ei` and `:log-poi` are $\log(\epsilon + u)$, with the machine epsilon $\epsilon$,
;; * `:log-ucb` is the logarithm of the softplus of the standardized bound, finite for any values of `f`:
;;
;; $$u(x) = \log\log\left(1 + e^{(\mu + \kappa\sigma - \bar{y})/s_y}\right)$$
;;
;; where $\bar{y}$ and $s_y$ are the mean and the standard deviation of the visited values. Larger $\kappa$ and $\xi$
;; explore more.

;; The six functions after the three initial points of the running example, the same posterior for all:

(def first-steps
  (for [t [:ei :ucb :poi :log-ei :log-ucb :log-poi]]
    [t (first (opt/bayesian-optimization f1 {:bounds bounds-1 :utility-function-type t :rng (r/rng :jdk 3)}))]))

(charts/arrange (for [[t {:keys [util-fn util-best]}] first-steps]
                  (charts/functions [[(name t) (fn [x] (util-fn [x]))]]
                                    {:domain [-1.0 2.0] :points [[(first util-best) (util-fn util-best)]]
                                     :x "$x$" :y "$u(x)$" :title (str (name t) ": next point " (format "%.3f" (first util-best)))}))
                {:columns 3 :height 600 :title "Acquisition functions on one posterior"})

;; The parameter moves the next point: a small $\kappa$ exploits the high mean, a large one explores the uncertain
;; ends.

(def kappas
  (for [kappa [0.1 1.0 5.0]]
    [kappa (first (opt/bayesian-optimization f1 {:bounds bounds-1 :utility-function-type :ucb :utility-param kappa
                                                 :rng (r/rng :jdk 3)}))]))

(charts/arrange (for [[kappa {:keys [util-fn util-best]}] kappas]
                  (charts/functions [["ucb" (fn [x] (util-fn [x]))]]
                                    {:domain [-1.0 2.0] :points [[(first util-best) (util-fn util-best)]]
                                     :x "$x$" :y "$u(x)$" :title (str "$\\kappa = " kappa "$")}))
                {:columns 3 :height 330 :title "Upper confidence bound for three values of $\\kappa$"})

(book/examples
 (:util-best (first (opt/bayesian-optimization f1 {:bounds bounds-1 :utility-function-type :ei :utility-param 0.5 :rng (r/rng :jdk 3)})))
 (:util-best (first (opt/bayesian-optimization f1 {:bounds bounds-1 :utility-function-type :poi :utility-param 0.1 :rng (r/rng :jdk 3)}))))

;; ## The Gaussian process

;; The model is the Gaussian process of `fastmath.interpolation.gp` (see [Gaussian processes](interpolation.gp.html))
;; with the covariance $k_s \cdot k(x, x')$: the kernel `:kernel` (see [Vector kernels](kernels.vector.html)) and its
;; scale `:kscale`, plus the noise variance `:noise` on the diagonal. With `:normalize? true` the values are
;; standardized first, so the kernel scale 1 fits any range of values.

(defn posterior-chart [title options]
  (let [{:keys [gp xs ys]} (first (opt/bayesian-optimization f1 (merge {:bounds bounds-1 :init-points [[-0.8] [0.2] [0.6] [1.8]]
                                                                         :rng (r/rng :jdk 3)}
                                                                        options)))
        visited (butlast (map vector xs ys))]
    (charts/band [["posterior" (fn [x] (first (gp/predict gp [x] true)))
                   (fn [x] (let [[mu sd] (gp/predict gp [x] true)] [(- mu (* 2.0 sd)) (+ mu (* 2.0 sd))]))]]
                 {:domain [-1.0 2.0] :points (map (fn [[[x] y]] [x y]) visited) :point-size 8
                  :y-domain [-4.0 3.0] :x "$x$" :y "$f(x)$" :title title})))

;; Four given initial points, the posterior of the first step for three kernels. A rough kernel (Matérn 1/2) gives
;; a jagged mean, the Gaussian kernel a smooth one:

(charts/arrange [(posterior-chart "kernel :matern-12" {:kernel :matern-12})
                 (posterior-chart "kernel :matern-52 (default)" {})
                 (posterior-chart "kernel :gaussian" {:kernel :gaussian})]
                {:columns 3 :height 330 :title "Posterior for three kernels"})

;; The scale, the noise and the normalisation:

(charts/arrange [(posterior-chart "kscale 4" {:kscale 4.0})
                 (posterior-chart "noise 0.1" {:noise 0.1})
                 (posterior-chart "normalize? false" {:normalize? false})]
                {:columns 3 :height 330 :title "Posterior for a larger scale, noise and raw values"})

;; With noise the mean doesn't pass through the points. Without normalisation the process reverts to 0, far from the
;; values, between the points.

(book/examples
 (:y (nth (opt/bayesian-optimization f1 {:bounds bounds-1 :kernel (k/kernel :matern-52 {:theta 0.5}) :rng (r/rng :jdk 1)}) 3))
 (:y (nth (opt/bayesian-optimization f1 {:bounds bounds-1 :kscale 2.0 :noise 1.0e-4 :rng (r/rng :jdk 1)}) 3))
 (:y (nth (opt/bayesian-optimization f1 {:bounds bounds-1 :normalize? false :rng (r/rng :jdk 1)}) 3)))

;; ## Minimizing

;; `bayesian-optimization` maximizes, so a minimum is the maximum of $-f$; the values in the steps are then the
;; values of $-f$. Branin's function `p/branin` of the [test problems](optimization.problems.html) has three minima
;; $f^* = 5/(4\pi) \approx 0.397887$ in $[-5, 10] \times [0, 15]$:
;;
;; $$f(x, y) = \left(y - \frac{5.1}{4\pi^2}x^2 + \frac{5}{\pi}x - 6\right)^2 + 10\left(1 - \frac{1}{8\pi}\right)\cos x + 10$$

(require '[fastmath.optimization.problems :as p])

(def branin-steps
  (vec (take 25 (opt/bayesian-optimization (fn [pt] (- (p/branin pt))) {:bounds (p/branin-bounds)
                                                                    :warm-up 500 :rng (r/rng :jdk 1)}))))

;; The best point and the error of its value after 25 steps:

(let [{:keys [x y]} (peek branin-steps)] [x (- (- y) (problems/truth :opt-branin))])

(charts/arrange
 [(charts/field (fn [pt] (m/log10 (p/branin pt)))
                {:domain {:x [-5 10] :y [0 15]} :points (:xs (peek branin-steps)) :x "$x$" :y "$y$"
                 :value "$\\log_{10} f$" :title "Branin's function, log colour scale: the 28 visited points"})
  (charts/series [["best value" (map-indexed (fn [i s] [(inc i) (- (- (:y s)) (problems/truth :opt-branin))]) branin-steps)]]
                 {:log-y? true :x "step" :y "$f - f^*$" :title "Error of the best value"})]
 {:height 450})

;; The points gather around one of the three minima, $(3\pi, 2.475)$; the error falls in the first eight steps and
;; then stays, the later steps refine the model elsewhere without a better value. Finding all minima is not the aim:
;; one global minimum is enough.

;; ## Comparison

;; The three acquisition functions and their log versions on the running example and on Branin's function (by
;; negation): the error of the best value after 10 steps, over 10 seeds.

(def comparison
  (for [t [:ei :ucb :poi :log-ei :log-ucb :log-poi]
        [problem f bounds truth] [["f1" f1 bounds-1 (apply max (map (fn [x] (f1 [x])) (m/slice-range -1.0 2.0 30001)))]
                                  ["Branin" (fn [pt] (- (p/branin pt))) (p/branin-bounds) (- (problems/truth :opt-branin))]]
        seed (range 10)]
    (let [{:keys [y]} (nth (opt/bayesian-optimization f {:bounds bounds :utility-function-type t :warm-up 200
                                                         :rng (r/rng :jdk seed)}) 9)]
      {:method (str (name t) ", " problem) :value y :truth truth})))

(charts/error-dots (data/error-quantiles-scalar comparison)
                   {:title "Errors of the best value after 10 steps, 10 seeds"})

;; The truth of `f1` is the largest value on a grid of 30001 points.

;; ## Use cases

;; #### A bandwidth tuned on held-out data

;; The bandwidth of a kernel density estimate decides how smooth it is. A good one gives a high likelihood to new
;; data. Each evaluation builds a density and scores it, so a few well chosen evaluations matter.
;;
;; 1. Split the eruption times of Old Faithful into a training and a test half.
;; 2. Write the score: the log likelihood of the test half under the density of the training half.
;; 3. Maximize the score over the bandwidth with `bayesian-optimization`.
;; 4. Compare with a rule of thumb.

(def eruptions (map :eruptions (data/dataset :faithful)))

(data/source-note :faithful)

(def train (take-nth 2 eruptions))

(def test-half (take-nth 2 (rest eruptions)))

(defn score [[h]]
  (let [density (k/kernel-density :gaussian train h)]
    (reduce + (map (fn [x] (m/log (density x))) test-half))))

(def bandwidth-steps (vec (take 8 (opt/bayesian-optimization score {:bounds [[0.1 1.0]] :rng (r/rng :jdk 1)}))))

;; The best bandwidth and score after 8 steps, then the `:nrd` bandwidth and its score. The tuned bandwidth is about a
;; third of the rule's and scores higher: the rule assumes one normal bump and oversmooths the two groups.

[(:x (peek bandwidth-steps)) (:y (peek bandwidth-steps)) (k/bandwidth :gaussian train :nrd) (score [(k/bandwidth :gaussian train :nrd)])]

(charts/functions [["score" (fn [h] (score [h]))]]
                  {:domain [0.1 1.0] :points (map (fn [[h] y] [h y]) (:xs (peek bandwidth-steps)) (:ys (peek bandwidth-steps)))
                   :x "bandwidth $h$" :y "log likelihood of the test half"
                   :title "Held-out score of the bandwidth and the 11 evaluated points"})

;; ## Reference

(reference/reference)
