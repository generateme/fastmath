^:kindly/hide-code
(ns kernels.overview
  (:require [fastmath.kernel :as k]
            [fastmath.core :as m]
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
;; This page chooses the family for a task, lists the registered names and the presets, and compares the
;; parametrisations of the Gaussian bell in the four families. The pages of this part:
;;
;; * [Radial basis functions](kernels.rbf.html): `rbf`, functions of a distance, and how scattered data
;;   interpolation, vector kernels and variograms use them.
;; * [Vector kernels](kernels.vector.html): `kernel`, functions of two points, the conversion of a radial function,
;;   the combinators, Gaussian process priors and kernel regression.
;; * [Kernel density estimation](kernels.density.html): densities from samples, bandwidth selection, confidence
;;   intervals, two dimensions.
;; * [Taper windows](kernels.windows.html): window coefficients, their spectra and the spectral metrics.
;;
;; Semivariograms, the kernels of kriging, are in `fastmath.kernel.variogram`, on the page
;; [Variograms and kriging](interpolation.variograms.html) of the Interpolation part.

(require '[fastmath.kernel :as k])

;; ## Choosing a kernel

;; The kind of the arguments decides the family:
;;
;; * **A distance** $r$, a function `(f r)`: `rbf` ([Radial basis functions](kernels.rbf.html)).
;;   * Scattered data interpolation (`fastmath.interpolation/rbf`) uses it.
;;   * `rbf->kernel` turns it into a vector kernel.
;; * **Two points** $x$, $y$, a function `(f x y)`: `kernel` ([Vector kernels](kernels.vector.html)).
;;   * Gaussian processes, kriging and kernel methods use it as a similarity or a covariance.
;;   * The combinators build new kernels from it.
;; * **A sample**, a density `(f x)`: `kernel-density`, `kernel-density-ci`, `kernel-density-2d`
;;   ([Kernel density estimation](kernels.density.html)).
;; * **A number of samples** $N$, a sequence of coefficients: `window` ([Taper windows](kernels.windows.html)).
;;
;; Each family is chosen by a keyword with an optional map of parameters. `rbf` and `kernel` return functions,
;; the density functions return a density of the sample, `window` returns the coefficients.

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

(charts/panels gaussians {:domain [-3 3] :truth bell :columns 2 :x "$x$" :y "value"
                          :title "The Gaussian bell in the four families"})

;; The differences from $e^{-x^2/2}$ on $[-3, 3]$ are rounding errors:

(charts/error-dots (data/error-measures-1d gaussians bell [-3 3])
                   {:title "Errors of the four Gaussians against $e^{-x^2/2}$"})

;; ## Reference

(reference/reference)
