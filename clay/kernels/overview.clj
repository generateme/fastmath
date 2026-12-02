^:kindly/hide-code
(ns kernels.overview
  (:require [fastmath.kernel :as k]
            [fastmath.core :as m]
            [fastmath.vector :as v]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.kernel)

;; # Kernels {.unnumbered}

;; `fastmath.kernel` creates kernels: functions which measure how close two things are. Use them as weights
;; (smoothing, interpolation), as similarities or covariances (kernel methods, Gaussian processes), to estimate a
;; density from a sample, and to taper a signal before a Fourier transform.
;;
;; The pages of this part:
;;
;; * **Overview** (this page): choosing a kernel, the registry, the conversion of a radial function to a vector
;;   kernel, the combinators.
;; * **Radial basis functions**: functions of a distance, `rbf`.
;; * **Vector kernels**: functions of two points, `kernel`.
;; * **Kernel density estimation**: densities from samples, bandwidth selection, confidence intervals, 2D.
;; * **Windows**: tapering windows and their spectra.
;;
;; Semivariograms, the kernels of kriging, are in `fastmath.kernel.variogram`, on the page *Variograms and kriging*
;; of the Interpolation part.

(require '[fastmath.kernel :as k])

;; ## Choosing a kernel

;; The kind of the arguments decides the family:
;;
;; * **A distance** $r$, a function `(f r)`: `rbf` (*Radial basis functions*).
;;   * Scattered data interpolation (`fastmath.interpolation/rbf`) uses it.
;;   * `rbf->kernel` turns it into a vector kernel.
;; * **Two points** $x$, $y$, a function `(f x y)`: `kernel` (*Vector kernels*).
;;   * Gaussian processes, kriging and kernel methods use it as a similarity or a covariance.
;;   * The combinators build new kernels from it.
;; * **A sample**, a density `(f x)`: `kernel-density`, `kernel-density-ci`, `kernel-density-2d`
;;   (*Kernel density estimation*).
;; * **A number of samples** $N$, a sequence of coefficients: `window` (*Windows*).
;;
;; The families are created by a keyword with an optional map of parameters, and return Clojure functions.

(book/examples
 ((k/rbf :gaussian) 1.0)
 ((k/kernel :gaussian) [0 0] [1 1])
 ((k/kernel-density :gaussian [1 2 3]) 2.0)
 (k/window :hann 5))

;; ## The registry

(book/defined-functions "The registry" '[kernel-list])

;; `kernel-list` maps each family to the sorted names it accepts. Use it to find a name or to loop over a family.
;;
;; * `:rbf` lists the names of `rbf`.
;; * `:vector` lists the names of `kernel`.
;; * `:kde` lists the kernels of the density estimation.
;; * `:window` lists the names of `window`.
;;
;; The number of names in each family:

(update-vals k/kernel-list count)

;; The names of the density kernels:

(:kde k/kernel-list)

;; #### Presets

;; A preset is a name which fixes some parameters of a family, for example `:matern-32` is `:matern` with
;; `:order 3`. The other parameters stay free.

(book/examples
 ((k/kernel :matern-32) [0] [1])
 ((k/kernel :matern {:order 3}) [0] [1])
 ((k/kernel :matern-32 {:theta 2.0}) [0] [1]))

(book/warning "Parameters are maps"
              "A number in place of the map, for example `(rbf :gaussian 2.0)`, throws `ex-info`; write `{:scale 2.0}`. A value which conflicts with a preset, for example `(kernel :matern-32 {:order 5})`, throws too. An unknown name throws `IllegalArgumentException` for `rbf` and `kernel` and `ex-info` for the densities and the windows.")

(try (k/kernel :matern-32 {:order 5})
     (catch clojure.lang.ExceptionInfo e (ex-message e)))

;; ## From a radial function to a vector kernel

(book/defined-functions "From a radial function to a vector kernel" '[rbf->kernel])

;; A radial basis function depends on a distance only. `rbf->kernel` composes it with a distance of two points, so
;; it can be used wherever a vector kernel is expected:
;;
;; $$K(x, y) = \varphi(d(x, y))$$

(book/parameters [{:name "`rbf-kernel`" :meaning "the radial function $\\varphi$" :values "a function of one double, e.g. from `rbf`"}
                  {:name "`distance`" :meaning "the distance $d$" :values "a function of two points (default: euclidean, `fastmath.vector/dist`)"}])

;; The Gaussian RBF $e^{-(r/s)^2}$ with the scale $s = \sqrt{2}$ is the Gaussian vector kernel
;; $e^{-d^2/(2\sigma^2)}$ with $\sigma = 1$:

(book/examples
 ((k/rbf->kernel (k/rbf :gaussian {:scale m/SQRT2})) [0 0] [1 1])
 ((k/kernel :gaussian) [0 0] [1 1])
 ((k/rbf->kernel (k/rbf :gaussian {:scale m/SQRT2}) v/dist-abs) [0 0] [1 1]))

;; The last call measures the distance in the manhattan metric, $d = 2$ instead of $\sqrt{2}$.

;; ## Combinators

(book/defined-functions "Combinators" '[sum product mult wmean scale exp])

;; Combinators build a new kernel from the values of other kernels, for example a covariance with a trend and a
;; periodic part. Each takes kernels, functions `(f x y)`, and returns a kernel:

;; $$(k_1 + k_2 + \dots)(x, y) = k_1(x, y) + k_2(x, y) + \dots \quad \texttt{sum}$$
;; $$(k_1 k_2 \cdots)(x, y) = k_1(x, y)\, k_2(x, y) \cdots \quad \texttt{product},\ \texttt{mult}$$
;; $$\frac{\sum_i w_i k_i(x, y)}{\sum_i w_i} \quad \texttt{wmean}$$
;; $$c\, k(x, y) \quad \texttt{scale}$$
;; $$e^{t\, k(x, y)} \quad \texttt{exp}$$

;; The sum, the product, the weighted mean with non-negative weights, the scaling with $c \ge 0$ and the exponential
;; with $t \ge 0$ of positive definite kernels are positive definite.

(book/parameters [{:name "`k1`, `ks`, `kernels`" :meaning "the kernels to combine" :values "functions of two arguments returning a double, at least one"}
                  {:name "`weights`" :meaning "the weights $w_i$ of `wmean`" :values "finite numbers, one per kernel, non-zero sum (default: all 1)"}
                  {:name "`factor`" :meaning "the multiplier $c$ of `scale`" :values "a double"}
                  {:name "`t`" :meaning "the multiplier inside the exponential of `exp`" :values "a double (default 1)"}])

;; The slices $k(x, 0)$ of a Gaussian, a periodic kernel and their combinations. The product is a locally periodic
;; kernel: periodic near 0, decaying further away.

(def gaussian-2 (k/kernel :gaussian {:sigma 2.0}))
(def periodic (k/kernel :periodic {:periodicity 1.5}))

(charts/panels [["gaussian, periodic" [["gaussian" (fn [x] (gaussian-2 x 0.0))]
                                       ["periodic" (fn [x] (periodic x 0.0))]]]
                ["sum, product" [["sum" (fn [x] ((k/sum gaussian-2 periodic) x 0.0))]
                                 ["product" (fn [x] ((k/product gaussian-2 periodic) x 0.0))]]]
                ["wmean [1 3]" (fn [x] ((k/wmean [gaussian-2 periodic] [1 3]) x 0.0))]
                ["scale 0.5, exp t = 2" [["scale" (fn [x] ((k/scale gaussian-2 0.5) x 0.0))]
                                         ["exp" (fn [x] ((k/exp gaussian-2 2.0) x 0.0))]]]]
               {:domain [-6 6] :x "$x$" :y "$k(x, 0)$"})

(book/examples
 ((k/sum gaussian-2 periodic) 1.0 0.0)
 ((k/product gaussian-2 periodic) 1.0 0.0)
 ((k/mult gaussian-2 periodic) 1.0 0.0)
 ((k/wmean [gaussian-2 periodic] [1 3]) 1.0 0.0)
 ((k/scale gaussian-2 0.5) 1.0 0.0)
 ((k/exp gaussian-2) 1.0 0.0)
 ((k/exp gaussian-2 2.0) 1.0 0.0))

(book/warning "Checked arguments"
              "`sum`, `product` and `wmean` throw `ex-info` when an argument is not a function. `wmean` also throws when the numbers of kernels and weights differ, or the weights are not finite or sum to zero.")

;; ## Comparison

;; The Gaussian bell $e^{-x^2/2}$ in the four families, each in its own parametrisation:
;;
;; * `rbf :gaussian` is $e^{-(r/s)^2}$, so $s = \sqrt{2}$.
;; * `kernel :gaussian` is $e^{-d^2/(2\sigma^2)}$, so $\sigma = 1$.
;; * the density kernel `:gaussian` is the standard normal density, divided here by its value at 0.
;; * `window-function :gaussian` is defined on $[-\tfrac{1}{2}, \tfrac{1}{2}]$ with $e^{-2\alpha^2 u^2}$; on
;;   $[-3, 3]$, $u = x/6$, so $\alpha = 3$, divided by its value at 0.

(def bell (fn [x] (m/exp (* -0.5 x x))))

(def gaussians
  (let [rbf (k/rbf :gaussian {:scale m/SQRT2})
        kernel (k/kernel :gaussian)
        density (get-in k/kde-data [:gaussian :kernel])
        window (k/window-function :gaussian {:alpha 3.0})]
    [["rbf" rbf]
     ["kernel" (fn [x] (kernel x 0.0))]
     ["density" (fn [x] (/ (density x) (density 0.0)))]
     ["window" (fn [x] (/ (window (/ x 6.0)) (window 0.0)))]]))

(charts/panels gaussians {:domain [-3 3] :truth bell :columns 4 :x "$x$"})

;; The differences from $e^{-x^2/2}$ are rounding errors:

(charts/error-chart (mapv (fn [[label f]] [label f bell]) gaussians) {:domain [-3 3] :x "$x$"})

(book/table ["family" "max abs error on [-3, 3]"]
            (for [[label f] gaussians]
              [label (format "%.1e" (data/max-error f bell [-3 3]))]))

;; ## Use cases

;; #### Kernel regression

;; The Nadaraya-Watson estimator smooths noisy data with a kernel: the estimate at $x$ is the mean of the
;; observations $y_i$ weighted by $k(x, x_i)$:
;;
;; $$\hat f(x) = \frac{\sum_i k(x, x_i)\, y_i}{\sum_i k(x, x_i)}$$
;;
;; The procedure:
;;
;; 1. Take the data, the head accelerations of a simulated motorcycle crash.
;; 2. Create a kernel. Its scale is the bandwidth of the smoother.
;; 3. Write the estimator.
;; 4. Compare two bandwidths.
;;
;; The data:

(def mcycle (data/dataset :mcycle))

(data/data-table mcycle)

(data/source-note :mcycle)

(def times (map :times mcycle))
(def accel (map :accel mcycle))

;; The kernels, Gaussians with two bandwidths:

(def narrow (k/kernel :gaussian {:sigma 1.0}))
(def wide (k/kernel :gaussian {:sigma 4.0}))

;; The estimator, a function of the kernel:

(defn nadaraya-watson [kernel xs ys]
  (fn [x]
    (let [ws (map (fn [xi] (kernel x xi)) xs)]
      (/ (reduce + (map * ws ys)) (reduce + ws)))))

;; The narrow kernel follows the oscillation and the noise, the wide one flattens the peaks:

(charts/functions [["sigma 1" (nadaraya-watson narrow times accel)]
                   ["sigma 4" (nadaraya-watson wide times accel)]]
                  {:domain [2 58] :points (map vector times accel) :x "time (ms)" :y "acceleration (g)"})

((nadaraya-watson narrow times accel) 20.0)

;; ## Reference

(reference/reference)
