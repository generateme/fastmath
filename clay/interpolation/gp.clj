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
;; gives the posterior. The kernel and its parameters are fixed: nothing is optimised. The page:
;;
;; * **Creating a process**: the model from the data, the kernel and the noise.
;; * **Prediction**: the posterior mean and standard deviation.
;; * **Interpolator**: the posterior mean as a plain function, like the other interpolators.
;; * **Log marginal likelihood**: how well a kernel explains the data, to compare settings.
;; * **Prior samples** and **Posterior samples**: random functions of the process before and after the data.
;; * **Noise and kernels**: how `:noise`, `:kscale` and the kernel shape the mean.
;; * **Comparison**: the methods with an error estimate on the noisy sample.

(require '[fastmath.interpolation.gp :as gp]
         '[fastmath.kernel :as k])

;; The examples follow the article [Practical introduction to Gaussian Processes](https://nextjournal.com/generateme/gaussian-processes)
;; (written for fastmath 1.x) in the current API. Four points, two of them almost at one place:

(def xs [0 1 -2 -2.001])
(def ys [-2 3 0.5 -0.6])
(def points (map vector xs ys))

;; ## Creating a process

(book/defined-functions "Creating a process" '[gaussian-process])

;; Use `gaussian-process` to model data as a smooth random function, when the mean, its uncertainty or random
;; functions consistent with the data are needed.
;;
;; * `(gaussian-process xss ys)` and `(gaussian-process xss ys opts)` return a `GaussianProcess`, a function:
;;   * `(model x)` returns the posterior mean,
;;   * `(model x true)` returns `[mean sd]`,
;;   * a sequence of points gives a sequence of results.
;;
;; It builds the covariance matrix of the data, its Cholesky decomposition and the weights $K^{-1}y$:
;;
;; $$K_{ij} = s\,k(x_i, x_j) + \sigma_n^2 \delta_{ij}$$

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

(charts/panels [["default" gp1] ["sigma 0.8, noise 0.01" gp2]]
               {:domain [-3 3] :y-domain [-8 8] :points points :x "$x$" :y "$y$" :title "Posterior means of the four points"})

;; #### One point or many

;; The model treats a sequence of sequences as many points and anything else as one point. For 1D data `[0 1]` is one
;; point of dimension 2, which throws; `[[0] [1]]` is two points:

(try (gp1 [0 1]) (catch Exception e (class e)))

(gp1 [[0] [1]])

;; #### Close points need noise

;; Two points closer than the kernel's scale make the covariance matrix nearly singular. With the default `:noise` of
;; `1.0e-8` the process passes through both values at $x = -2$ and $x = -2.001$, with a steep swing between them; a
;; larger `:noise` averages them:

[(gp1 -2.0) (gp1 -2.001) (gp2 -2.0) (gp2 -2.001)]

;; A matrix which is not positive definite throws `ex-info` asking for more `:noise`.

;; ## Prediction

(book/defined-functions "Prediction" '[predict predict-all])

;; Use these for the posterior mean and its standard deviation at one or many points.
;;
;; * `(predict gp-object xval)` and `(predict gp-object xval stddev?)` return the mean, or `[mean sd]`.
;; * `(predict-all gp-object xvals)` and `(predict-all gp-object xvals stddev?)` return a sequence of them.
;;
;; With the vector $k_* = (s\,k(x, x_i))_i$ the posterior mean and variance at $x$ are
;;
;; $$\mu(x) = k_*^T K^{-1} y$$
;;
;; $$\sigma^2(x) = s\,k(x, x) - k_*^T K^{-1} k_*$$
;;
;; The standard deviation is the one of the latent function $f$ (without the noise).

(book/parameters [{:name "`gp-object`" :meaning "the model" :values "a `GaussianProcess` from `gaussian-process`"}
                  {:name "`xval`, `xvals`" :meaning "a point, a sequence of points" :values "numbers (1D) or sequences of coordinates"}
                  {:name "`stddev?`" :meaning "also return the standard deviation" :values "boolean, default `false`"}])

(book/examples
 (gp/predict gp1 0.5)
 (gp/predict gp1 0.5 true)
 (gp/predict-all gp1 [0.5 1.5])
 (gp/predict-all gp1 [0.5 1.5] true))

;; #### The 95% band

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
                    {:domain [-5 5] :points (map vector sd-xs sd-ys) :point-size 9 :point-alpha 255
                     :x "$x$" :y "$y$" :title "95% bands of three points, without and with :normalize?"})

;; Without normalisation the mean falls to zero away from the data, the prior mean. With `:normalize? true` it returns
;; to the mean of `ys`, and the band is wider, in the units of the data:

(let [plain (gp/gaussian-process sd-xs sd-ys)
      normalized (gp/gaussian-process sd-xs sd-ys {:normalize? true})]
  [(plain 50.0) (normalized 50.0) (/ (+ 17 10 12) 3.0)])

;; ## Interpolator

(book/defined-functions "Interpolator" '[gp/gp interp/gp])

;; Use `gp` to put a Gaussian process among the other interpolators: it returns the posterior mean as a plain
;; function, with the kernel as a positional argument.
;;
;; * `(gp xss ys)`, `(gp xss ys kernel)` and `(gp xss ys kernel opts)` return the function $x \mapsto \mu(x)$, in both namespaces.
;; * `(interp/interpolation :gp xss ys kernel opts)` is the same.

(book/parameters [{:name "`xss`, `ys`" :meaning "the data" :values "as `gaussian-process`"}
                  {:name "`kernel`" :meaning "the kernel $k$" :values "a function, default `(k/kernel :gaussian)`"}
                  {:name "`opts`" :meaning "`:kscale`, `:noise`, `:normalize?`" :values "as `gaussian-process`"}])

(book/examples
 ((gp/gp xs ys) 1.5)
 ((interp/gp xs ys (k/kernel :gaussian {:sigma 0.8}) {:noise 0.01}) 1.5)
 ((interp/interpolation :gp xs ys) 1.5))

;; ## Log marginal likelihood

(book/defined-functions "Log marginal likelihood" '[L])

;; Use the log marginal likelihood to compare kernels and their parameters on the same data: a higher $L$ means the
;; kernel explains the data better.
;;
;; * `(L gp-object)` returns $L$, computed once and stored when the process was created with `:L? true`.
;;
;; $$L = -\tfrac{1}{2}\left(y^T K^{-1} y + \log\det K + n \log 2\pi\right)$$

(book/parameters [{:name "`gp-object`" :meaning "the model" :values "a `GaussianProcess`"}])

;; The kernel scale for the noisy sample `data/noisy-sample` (see
;; [Shared data](interpolation.overview.html#shared-data)), normalised, with the noise 0.1:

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

;; Use prior samples to see which functions a kernel considers likely before any data. The data is not used.
;;
;; * `(prior-samples gp-object xvals)` and `(prior-samples gp-object xvals rng)` return the values of one random function of the prior at the points `xvals`: a normal vector with the covariance $s\,k(x_i, x_j) + \sigma_n^2\delta_{ij}$ (and the mean of `ys` with `:normalize?`).
;;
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
               {:domain [-3 3] :x "$x$" :y "$f(x)$" :title "Five prior samples by kernel"})

(book/examples
 (gp/prior-samples gp1 [0.0 0.5 1.0] (r/rng :mersenne 1)))

;; ## Posterior samples

(book/defined-functions "Posterior samples" '[posterior-samples])

;; Use posterior samples for random functions consistent with the data, e.g. to propagate the uncertainty of the fit
;; through a further computation.
;;
;; * `(posterior-samples gp-object xvals)`, `(posterior-samples gp-object xvals stddev?)` and `(posterior-samples gp-object xvals stddev? rng)` return the values of one random function of the posterior at `xvals`: a normal vector with the posterior mean and covariance.
;;
;; The draws pass close to the data and spread where the data is missing, around the mean.

(book/parameters [{:name "`gp-object`" :meaning "the model" :values "a `GaussianProcess`"}
                  {:name "`xvals`" :meaning "the points" :values "numbers (1D) or sequences of coordinates"}
                  {:name "`stddev?`" :meaning "return `[value sd]` pairs" :values "boolean, default `false`"}
                  {:name "`rng`" :meaning "the random generator, the fourth argument (pass `stddev?` before it)" :values "default a new unseeded one, seed it to reproduce"}])

(def post-xs [-4 -1 2])
(def post-ys [-5 -1 2])

(def grid-5 (range -5 5.05 0.05))

(charts/panels (vec (for [[title model] [["gaussian, sigma 0.5" (gp/gaussian-process post-xs post-ys {:kernel (k/kernel :gaussian {:sigma 0.5})})]
                                         ["periodic" (gp/gaussian-process post-xs post-ys {:kernel (k/kernel :periodic {:sigma 0.2 :periodicity 6.5})})]]
                          :let [rng (r/rng :mersenne 7)]]
                      [title (conj (vec (for [_ (range 8)]
                                          ["draw" (interp/linear grid-5 (gp/posterior-samples model grid-5 false rng))]))
                                   ["mean" model])]))
               {:domain [-5 5] :points (map vector post-xs post-ys) :height 380 :x "$x$" :y "$f(x)$"
                :title "Eight posterior draws and the mean by kernel"})

(book/examples
 (gp/posterior-samples (gp/gaussian-process post-xs post-ys) [-1.0 0.0] false (r/rng :mersenne 1))
 (gp/posterior-samples (gp/gaussian-process post-xs post-ys) [-1.0 0.0] true (r/rng :mersenne 1)))

;; ## Noise and kernels

;; 30 seeded random points of $e^x - 5\cos 3x$ with a standard normal noise, as in the article:

(defn toy [x] (- (m/exp x) (* 5.0 (m/cos (* 3.0 x)))))

(def toy-data (let [rng (r/rng :mersenne 3)]
                (vec (sort-by first (for [_ (range 30) :let [x (r/drandom rng -3.0 3.0)]]
                                      [x (+ (toy x) (r/grandom rng))])))))

(data/data-table (map (fn [[x y]] {:x x :y y}) toy-data))

;; #### Noise

;; The noise variance trades the fit for the smoothness:

(charts/panels (vec (for [noise [5.0e-5 0.1 0.5 2.0]]
                      [(str ":noise " noise) (gp/gp (map first toy-data) (map second toy-data) (k/kernel :gaussian)
                                                    {:noise noise :normalize? true})]))
               {:truth toy :domain [-3 3] :points toy-data :x "$x$" :y "$y$" :title "Posterior means by :noise, normalised"})

;; #### Signal variance

;; `:kscale` is the signal variance $s$. Against a fixed noise it sets how much the process trusts the data: a small
;; one pulls the mean towards zero (the prior mean), a large one follows the points. Here without normalisation, so
;; the scale of the data matters:

(charts/panels (vec (for [s [0.1 1.0 3.0 30.0]]
                      [(str ":kscale " s) (gp/gp (map first toy-data) (map second toy-data) (k/kernel :gaussian)
                                                 {:kscale s :noise 1.0})]))
               {:truth toy :domain [-3 3] :points toy-data :x "$x$" :y "$y$" :title "Posterior means by :kscale, noise 1"})

;; #### Kernels

;; The kernel decides the shape of the interpolant (see [Vector kernels](kernels.vector.html)):

(def toy-kernels [["gaussian" (k/kernel :gaussian {:sigma 0.5})]
                  ["matern 3/2" (k/kernel :matern-32)]
                  ["cauchy" (k/kernel :cauchy)]
                  ["periodic" (k/kernel :periodic {:sigma 1.0 :periodicity 2.1})]])

(charts/panels (vec (for [[label kernel] toy-kernels]
                      [label (gp/gp (map first toy-data) (map second toy-data) kernel {:noise 0.01 :normalize? true})]))
               {:truth toy :domain [-3 3] :points toy-data :x "$x$" :y "$y$" :title "Posterior means by kernel"})

;; ## Comparison

;; The methods with an error estimate on the noisy sample, against its trend $\sin(x) + x/5$: a Gaussian process,
;; kriging with a measurement error, and two smoothers of
;; [Smoothing and isotonic regression](interpolation.smoothing.html) without an error estimate.

(def nx (map :x data/noisy-sample))
(def ny (map :y data/noisy-sample))

(def noisy-gp (gp/gaussian-process nx ny {:kernel (k/kernel :gaussian {:sigma 1.0}) :noise 0.1 :normalize? true}))

(def noisy-kriging (interp/kriging nx ny (vgram/gaussian {:nugget 0.0 :psill 1.0 :range 1.5}) {:error 0.3}))

(def smoothers
  [["gp" noisy-gp]
   ["kriging, error 0.3" noisy-kriging]
   ["loess" (interp/loess nx ny)]
   ["cubic-smoothing" (interp/cubic-smoothing nx ny {:rho 0.9})]])

;; The two bands of two standard deviations, each in its facet:

(charts/band-panels [["gp" noisy-gp (fn [x] (let [[mu sd] (noisy-gp x true)] [(- mu (* 2 sd)) (+ mu (* 2 sd))]))]
                     ["kriging, error 0.3" noisy-kriging (fn [x] (let [[v sd] (noisy-kriging x true)] [(- v (* 2 sd)) (+ v (* 2 sd))]))]]
                    {:domain [0 10] :x "$x$" :y "$y$" :truth data/noisy-target :points (map vector nx ny)
                     :title "Gaussian process and kriging with two standard deviations"})

;; The errors of all four `smoothers` against the trend:

(charts/error-panels smoothers data/noisy-target {:domain [(first nx) (last nx)] :x "$x$"
                                                  :title "Errors against the trend of the noisy sample"})

(def smoother-errors (data/error-measures-1d smoothers data/noisy-target [(first nx) (last nx)]))

(charts/error-dots smoother-errors {:title "Errors against the trend of the noisy sample"})

(book/table ["method" "L2 error" "max error"] (data/error-rows smoother-errors ["L2" "max"]))

;; ## Reference

(reference/reference)
