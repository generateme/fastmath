^:kindly/hide-code
(ns interpolation.gp
  (:require [fastmath.interpolation :as interp]
            [fastmath.interpolation.gp :as gp]
            [fastmath.kernel :as k]
            [fastmath.kernel.variogram :as vgram]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.interpolation.gp 'fastmath.interpolation)

;; # Gaussian processes {.unnumbered}

;; A Gaussian process is a distribution of random functions: the values at any points are jointly normal, with the
;; covariance given by a kernel, $\mathrm{Cov}(f(x), f(x')) = s\,k(x, x')$. `fastmath.interpolation.gp` takes a zero
;; mean process, observes the data with a normal noise of variance $\sigma_n^2$, $y_i = f(x_i) + \varepsilon_i$, and
;; gives the posterior: its mean (the interpolant), its standard deviation and random functions drawn from it.
;; The kernel and its parameters are fixed: nothing is optimised.

(require '[fastmath.interpolation.gp :as gp]
         '[fastmath.kernel :as k])

;; The examples follow the article [Practical introduction to Gaussian Processes](https://nextjournal.com/generateme/gaussian-processes)
;; (written for fastmath 1.x) in the current API. Four points, two of them almost at one place:

(def xs [0 1 -2 -2.001])
(def ys [-2 3 0.5 -0.6])
(def points (map vector xs ys))

;; ## Creating a process

(book/defined-functions "Creating a process" '[gaussian-process ->GaussianProcess map->GaussianProcess])

;; `gaussian-process` builds the model: the covariance matrix $K_{ij} = s\,k(x_i, x_j) + \sigma_n^2 \delta_{ij}$ of the
;; data, its Cholesky decomposition and the weights $K^{-1}y$. The model is a function: `(model x)` is the posterior
;; mean, `(model x true)` is `[mean sd]`, and a sequence of points gives a sequence of results. `->GaussianProcess` and
;; `map->GaussianProcess` are the record constructors, use `gaussian-process` instead.

(book/parameters [{:name "`xss`" :meaning "the points $x_i$" :values "at least one, numbers (1D) or sequences of coordinates of one dimension"}
                  {:name "`ys`" :meaning "the values $y_i$" :values "numbers, as many as `xss`"}
                  {:name "`:kernel`" :meaning "the kernel $k$ of two points" :values "a function, default `(k/kernel :gaussian)` (sigma 1)"}
                  {:name "`:kscale`" :meaning "the signal variance $s$" :values "positive, default 1"}
                  {:name "`:noise`" :meaning "the noise variance $\\sigma_n^2$, in the units of the normalised values" :values "non-negative, default `1.0e-8`"}
                  {:name "`:normalize?`" :meaning "shift `ys` to mean 0 and scale to standard deviation 1 before the fit" :values "boolean, default `false`"}
                  {:name "`:L?`" :meaning "compute the log marginal likelihood now" :values "boolean, default `true`"}])

(def gp1 (gp/gaussian-process xs ys))

(def gp2 (gp/gaussian-process xs ys {:kernel (k/kernel :gaussian {:sigma 0.8}) :noise 0.01}))

(book/examples
 (gp1 1.5)
 (gp1 1.5 true)
 (gp2 1.5)
 (gp2 [[0] [1]])
 (:noise gp2))

(charts/panels [["default" gp1] ["sigma 0.8, noise 0.01" gp2]] {:domain [-3 3] :y-domain [-8 8] :points points})

(book/warning "One point or many"
              "The model treats a sequence of sequences as many points and anything else as one point. For 1D data `[0 1]` is one point of dimension 2 (and throws): write `[[0] [1]]` or use `predict-all`.")

(book/warning "Close points need noise"
              "Two points closer than the kernel's scale make the covariance matrix nearly singular. With the default `:noise` of `1.0e-8` the process passes through both values at $x = -2$ and $x = -2.001$ with a steep swing between them; a larger `:noise` averages them. A matrix which is not positive definite throws `ex-info` asking for more `:noise`.")

;; ## Prediction

(book/defined-functions "Prediction" '[predict predict-all])

;; With the vector $k_* = (s\,k(x, x_i))_i$ the posterior mean and variance at $x$ are
;;
;; $$\mu(x) = k_*^T K^{-1} y$$
;;
;; $$\sigma^2(x) = s\,k(x, x) - k_*^T K^{-1} k_*$$
;;
;; `predict` gives them for one point, `predict-all` for a sequence of points. The standard deviation is the one of the
;; latent function $f$ (without the noise).

(book/parameters [{:name "`gp-object`" :meaning "the model" :values "a `GaussianProcess` from `gaussian-process`"}
                  {:name "`xval`, `xvals`" :meaning "a point, a sequence of points" :values "numbers (1D) or sequences of coordinates"}
                  {:name "`stddev?`" :meaning "also return the standard deviation" :values "boolean, default `false`"}])

;; The band of 95% around the mean ($\pm 1.96\sigma$), for three points of the article:

(def sd-xs [-5 1 2])
(def sd-ys [17 10 12])

^:kindly/hide-code
(defn band-95
  [model]
  (fn [x] (let [[mu sd] (gp/predict model x true)] [(- mu (* 1.96 sd)) (+ mu (* 1.96 sd))])))

(charts/band-panels (vec (for [[label opts] [["zero mean" {}] [":normalize? true" {:normalize? true}]]
                               :let [model (gp/gaussian-process sd-xs sd-ys opts)]]
                           [label model (band-95 model)]))
                    {:domain [-5 5] :points (map vector sd-xs sd-ys)})

;; Without normalisation the mean falls to zero away from the data, the prior mean. With `:normalize? true` it returns
;; to the mean of `ys`, and the band is wider, in the units of the data.

(book/examples
 (gp/predict gp1 0.5)
 (gp/predict gp1 0.5 true)
 (gp/predict-all gp1 [0.5 1.5])
 (gp/predict-all gp1 [0.5 1.5] true))

;; ## Interpolator

(book/defined-functions "Interpolator" '[gp/gp interp/gp])

;; `gp` (in both namespaces) returns the posterior mean as a plain function, with the kernel as a positional argument,
;; for use with the other interpolators. `(interp/interpolation :gp xss ys kernel opts)` is the same.

(book/parameters [{:name "`xss`, `ys`" :meaning "the data" :values "as `gaussian-process`"}
                  {:name "`kernel`" :meaning "the kernel $k$" :values "a function, default `(k/kernel :gaussian)`"}
                  {:name "`opts`" :meaning "`:kscale`, `:noise`, `:normalize?`" :values "as `gaussian-process`"}])

(book/examples
 ((gp/gp xs ys) 1.5)
 ((interp/gp xs ys (k/kernel :gaussian {:sigma 0.8}) {:noise 0.01}) 1.5)
 ((interp/interpolation :gp xs ys) 1.5))

;; ## Log marginal likelihood

(book/defined-functions "Log marginal likelihood" '[L])

;; `L` is the log of the probability of the data under the model:
;;
;; $$L = -\tfrac{1}{2}\left(y^T K^{-1} y + \log\det K + n \log 2\pi\right)$$
;;
;; A higher $L$ means the kernel explains the data better; compare models by it.

(book/parameters [{:name "`gp-object`" :meaning "the model" :values "a `GaussianProcess`"}
                  {:name "`ys`, `w`, `chol`, `n`" :meaning "the long form: the values, $K^{-1}y$, the Cholesky decomposition of $K$, the number of points" :values "internal"}])

;; The kernel scale for the noisy sample of the *Overview*, normalised, with the noise 0.1:

(book/table ["sigma" "L"]
            (for [sigma [0.1 0.3 1.0 3.0 10.0]]
              [sigma (format "%.2f" (gp/L (gp/gaussian-process (map :x data/noisy-sample) (map :y data/noisy-sample)
                                                               {:kernel (k/kernel :gaussian {:sigma sigma})
                                                                :noise 0.1 :normalize? true})))]))

(book/examples
 (gp/L gp1)
 (gp/L gp2)
 (:L (gp/gaussian-process xs ys {:L? false}))
 (gp/L (gp/gaussian-process xs ys {:L? false})))

;; ## Prior samples

(book/defined-functions "Prior samples" '[prior-samples])

;; `prior-samples` draws the values of a random function of the prior at the given points: a normal vector with the
;; covariance $s\,k(x_i, x_j) + \sigma_n^2\delta_{ij}$ (and the mean of `ys` with `:normalize?`). The data is not used.
;; The kernel decides the shape of the functions. Between the sampled points the charts join the values with
;; `interp/linear`.

(book/parameters [{:name "`gp-object`" :meaning "the model" :values "a `GaussianProcess`"}
                  {:name "`xvals`" :meaning "the points" :values "numbers (1D) or sequences of coordinates"}
                  {:name "`rng`" :meaning "the random generator" :values "default a new unseeded one, seed it to reproduce"}])

(def grid (range -3 3.05 0.05))

^:kindly/hide-code
(defn samples
  [draw n seed]
  (let [rng (r/rng :mersenne seed)]
    (vec (for [_ (range n)] ["sample" (interp/linear grid (draw rng))]))))

(charts/panels (vec (for [[title model] [["gaussian" (gp/gaussian-process xs ys)]
                                         ["gaussian, noise 0.05" (gp/gaussian-process xs ys {:noise 0.05})]
                                         ["periodic" (gp/gaussian-process xs ys {:kernel (k/kernel :periodic {:sigma 2.0 :periodicity 2.0})})]
                                         ["linear" (gp/gaussian-process xs ys {:kernel (k/kernel :linear) :noise 0.01})]]]
                     [title (samples (fn [rng] (gp/prior-samples model grid rng)) 5 1)]))
               {:domain [-3 3]})

(book/examples
 (gp/prior-samples gp1 [0.0 0.5 1.0] (r/rng :mersenne 1)))

;; ## Posterior samples

(book/defined-functions "Posterior samples" '[posterior-samples])

;; `posterior-samples` draws random functions of the posterior at the given points: a normal vector with the posterior
;; mean and covariance. The draws pass close to the data and spread where the data is missing, around the mean.

(book/parameters [{:name "`gp-object`" :meaning "the model" :values "a `GaussianProcess`"}
                  {:name "`xvals`" :meaning "the points" :values "numbers (1D) or sequences of coordinates"}
                  {:name "`stddev?`" :meaning "return `[value sd]` pairs" :values "boolean, default `false`"}
                  {:name "`rng`" :meaning "the random generator" :values "default a new unseeded one, seed it to reproduce"}])

(def post-xs [-4 -1 2])
(def post-ys [-5 -1 2])

(def grid-5 (range -5 5.05 0.05))

(charts/panels (vec (for [[title model] [["gaussian, sigma 0.5" (gp/gaussian-process post-xs post-ys {:kernel (k/kernel :gaussian {:sigma 0.5})})]
                                         ["periodic" (gp/gaussian-process post-xs post-ys {:kernel (k/kernel :periodic {:sigma 0.2 :periodicity 6.5})})]]
                         :let [rng (r/rng :mersenne 7)]]
                     [title (conj (vec (for [_ (range 8)]
                                         ["draw" (interp/linear grid-5 (gp/posterior-samples model grid-5 false rng))]))
                                  ["mean" model])]))
               {:domain [-5 5] :points (map vector post-xs post-ys) :height 380})

(book/examples
 (gp/posterior-samples (gp/gaussian-process post-xs post-ys) [-1.0 0.0] false (r/rng :mersenne 1))
 (gp/posterior-samples (gp/gaussian-process post-xs post-ys) [-1.0 0.0] true (r/rng :mersenne 1)))

(book/warning "The order of the arguments"
              "`rng` is the fourth argument of `posterior-samples`: pass `stddev?` (e.g. `false`) before it.")

;; ## Noise and kernels

;; The noise variance trades the fit for the smoothness. 30 seeded random points of $e^x - 5\cos 3x$ with a standard
;; normal noise, as in the article:

(defn toy [x] (- (m/exp x) (* 5.0 (m/cos (* 3.0 x)))))

(def toy-data (let [rng (r/rng :mersenne 3)]
                (vec (sort-by first (for [_ (range 30) :let [x (r/drandom rng -3.0 3.0)]]
                                      [x (+ (toy x) (r/grandom rng))])))))

(data/data-table (map (fn [[x y]] {:x x :y y}) toy-data))

(charts/panels (vec (for [noise [5.0e-5 0.1 0.5 2.0]]
                     [(str ":noise " noise) (gp/gp (map first toy-data) (map second toy-data) (k/kernel :gaussian)
                                                   {:noise noise :normalize? true})]))
               {:truth toy :domain [-3 3] :points toy-data})

;; `:kscale` is the signal variance $s$. Against a fixed noise it sets how much the process trusts the data: a small
;; one pulls the mean towards zero (the prior mean), a large one follows the points. Here without normalisation, so
;; the scale of the data matters:

(charts/panels (vec (for [s [0.1 1.0 3.0 30.0]]
                     [(str ":kscale " s) (gp/gp (map first toy-data) (map second toy-data) (k/kernel :gaussian)
                                                {:kscale s :noise 1.0})]))
               {:truth toy :domain [-3 3] :points toy-data})

;; The kernel decides the shape of the interpolant (see `fastmath.kernel/kernel`):

(def toy-kernels [["gaussian" (k/kernel :gaussian {:sigma 0.5})]
                  ["matern 3/2" (k/kernel :matern-32)]
                  ["cauchy" (k/kernel :cauchy)]
                  ["periodic" (k/kernel :periodic {:sigma 1.0 :periodicity 2.1})]])

(charts/panels (vec (for [[label kernel] toy-kernels]
                     [label (gp/gp (map first toy-data) (map second toy-data) kernel {:noise 0.01 :normalize? true})]))
               {:truth toy :domain [-3 3] :points toy-data})

;; ## Comparison

;; The methods with an error estimate on the noisy sample of the *Overview*, against its trend $\sin(x) + x/5$:
;; a Gaussian process, kriging with a measurement error, and the smoothers of *Smoothing*.

(def nx (map :x data/noisy-sample))
(def ny (map :y data/noisy-sample))

(def noisy-gp (gp/gaussian-process nx ny {:kernel (k/kernel :gaussian {:sigma 1.0}) :noise 0.1 :normalize? true}))

(def noisy-kriging (interp/kriging nx ny (vgram/gaussian {:nugget 0.0 :psill 1.0 :range 1.5}) {:error 0.3}))

(def smoothers
  [["gp" noisy-gp]
   ["kriging, error 0.3" noisy-kriging]
   ["loess" (interp/loess nx ny)]
   ["cubic-smoothing" (interp/cubic-smoothing nx ny {:rho 0.9})]])

(charts/band [["gp" noisy-gp (fn [x] (let [[mu sd] (noisy-gp x true)] [(- mu (* 2 sd)) (+ mu (* 2 sd))]))]
              ["kriging" noisy-kriging (fn [x] (let [[v sd] (noisy-kriging x true)] [(- v (* 2 sd)) (+ v (* 2 sd))]))]]
             {:domain [0 10] :x "$x$" :truth data/noisy-target :points (map vector nx ny)})

(charts/error-chart (mapv (fn [[label f]] [label f data/noisy-target]) smoothers) {:domain [(first nx) (last nx)] :x "$x$"})

(book/table ["method" "L2 error" "max error"] (data/errors-1d smoothers data/noisy-target [(first nx) (last nx)]))

;; ## Reference

(reference/reference)
