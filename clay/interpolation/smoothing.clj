^:kindly/hide-code
(ns interpolation.smoothing
  (:require [fastmath.interpolation :as interp]
            [fastmath.kernel :as k]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.interpolation)

;; # Smoothing and isotonic regression {.unnumbered}

;; Methods for noisy 1D data: the result follows the data instead of passing through every point. The page:
;;
;; * **LOESS**: local regression with a standard error of the fit.
;; * **Smoothing spline**: a cubic spline with a roughness penalty.
;; * **Isotonic regression**: `pava` and `cir`, the best monotone fit.
;; * **Bootstrap band**: the uncertainty of a smoother without its own error estimate, from resampled data.
;; * **Comparison**: the smoothers on the noisy sample, with their errors against the trend.

(require '[fastmath.interpolation :as interp])

;; The examples use the noisy sample `data/noisy-sample` (see [Shared data](interpolation.overview.html#shared-data)):
;; 80 points of the trend `data/noisy-target`, $\sin(x) + x/5$, with noise of standard deviation 0.3.

(def xs (map :x data/noisy-sample))
(def ys (map :y data/noisy-sample))
(def points (map vector xs ys))

;; ## LOESS

(book/defined-functions "LOESS" '[loess])

;; Use LOESS to draw a smooth trend through scattered noisy points, with a standard error of the fit. It fits at
;; every node a weighted least squares line (or parabola) to its nearest neighbours and joins the smoothed values with a
;; natural cubic spline.
;;
;; * `(loess xs ys)` and `(loess xs ys opts)` return a `Loess` record, a function of `x`:
;;   * `(f x)` returns the fit,
;;   * `(f x true)` returns `[fit stderr]`, the standard error of the fit.

(def loess-fit (interp/loess xs ys))

loess-fit

;; The fields of the record:

(book/table ["field" "meaning" "value"]
            [["`:sigma`" "the residual scale $\\hat\\sigma$" (format "%.4f" (:sigma loess-fit))]
             ["`:df`" "the residual degrees of freedom (R's `one.delta`), for t intervals" (format "%.2f" (:df loess-fit))]
             ["`:trace`" "the trace of the hat matrix, the equivalent number of parameters" (format "%.2f" (:trace loess-fit))]
             ["`:spline`" "the fit as a function of `x`, `(f x)` calls it" "a function"]
             ["`:stderr-spline`" "the standard error as a function of `x`, used by `(f x true)`" "a function"]])

;; The local fit at a node takes its $k = \lfloor \text{bandwidth} \cdot n \rfloor$ nearest neighbours with the tricube
;; weights of the distance $d$, scaled by the largest distance in the window $d_{\max}$:
;;
;; $$w = \left(1 - (d/d_{\max})^3\right)^3$$
;;
;; Robustness iterations refit with the weights multiplied by bisquare weights of the residuals, which lowers the
;; influence of outliers.

(book/parameters [{:name "`xs`" :meaning "the nodes" :values "finite, strictly increasing, at least 2"}
                  {:name "`ys`" :meaning "the values" :values "numbers, as many as `xs`"}
                  {:name "`:bandwidth`" :meaning "the fraction of points in each local fit" :values "`(0, 1]`, default 0.3, $k \\ge 2$"}
                  {:name "`:degree`" :meaning "the degree of the local fits" :values "1 (default, lines) or 2 (parabolas)"}
                  {:name "`:iters`" :meaning "the number of robustness iterations" :values "non-negative integer, default 2, 0 for none"}
                  {:name "`:accuracy`" :meaning "the robustness iterations stop when the median absolute residual falls below it" :values "default `1.0e-12`"}
                  {:name "`:weights`" :meaning "observation weights, multiplied into the local weights" :values "non-negative numbers, as many as `xs`, default equal"}])

(book/examples
 (loess-fit 5.0)
 (loess-fit 5.0 true)
 ((interp/loess xs ys {:degree 2 :iters 0}) 5.0))

;; #### Bandwidth

;; The bandwidth sets how local the fit is. A small one follows the noise, a large one flattens the trend:

(charts/panels (vec (for [b [0.1 0.3 0.5 0.7]] [(str ":bandwidth " b) (interp/loess xs ys {:bandwidth b})]))
               {:truth data/noisy-target :domain [0 10] :points points :title "LOESS by :bandwidth" :x "$x$" :y "$y$"})

;; #### Degree

;; `:degree 2` fits parabolas and follows the peaks better at the same bandwidth:

(charts/panels [[":degree 1" (interp/loess xs ys {:bandwidth 0.5})]
                [":degree 2" (interp/loess xs ys {:bandwidth 0.5 :degree 2})]]
               {:truth data/noisy-target :domain [0 10] :points points :height 300 :title "LOESS by :degree, bandwidth 0.5"
                :x "$x$" :y "$y$"})

;; #### Outliers: robustness iterations and weights

;; On the sample with outliers `data/outlier-sample` the fit without robustness iterations (`:iters 0`) is pulled up.
;; Weights do the same when the outliers are known: the 8 raised points (every 10th, from the 5th) get the weight
;; 0.05, all other points 1.

(def outlier-xs (map :x data/outlier-sample))
(def outlier-ys (map :y data/outlier-sample))
(def outlier-weights (map-indexed (fn [i _] (if (= 5 (mod i 10)) 0.05 1.0)) data/outlier-sample))

(charts/panels [[":iters 0" (interp/loess outlier-xs outlier-ys {:iters 0})]
                [":iters 2 (default)" (interp/loess outlier-xs outlier-ys)]
                [":iters 0, :weights" (interp/loess outlier-xs outlier-ys {:iters 0 :weights outlier-weights})]
                [":iters 2, :weights" (interp/loess outlier-xs outlier-ys {:weights outlier-weights})]]
               {:truth data/noisy-target :domain [0 10] :points (map vector outlier-xs outlier-ys)
                :title "LOESS on the sample with outliers" :x "$x$" :y "$y$"})

;; `:accuracy` stops the robustness iterations early. A large one stops them after the first fit:

[((interp/loess outlier-xs outlier-ys {:accuracy 1.0e-12}) 5.0)
 ((interp/loess outlier-xs outlier-ys {:accuracy 1.0}) 5.0)
 ((interp/loess outlier-xs outlier-ys {:iters 0}) 5.0)]

;; #### Standard error

;; The band of two standard errors around the fit, about 95%:

(charts/band [["loess" loess-fit (fn [x] (let [[fit se] (loess-fit x true)] [(- fit (* 2 se)) (+ fit (* 2 se))]))]]
             {:domain [(first xs) (last xs)] :x "$x$" :y "$y$" :truth data/noisy-target :points points
              :title "LOESS with two standard errors"})

;; The standard error is `NaN` outside `[(first xs), (last xs)]`; the fit itself continues with the end cubics:

(loess-fit 12.0 true)

;; ## Smoothing spline

(book/defined-functions "Smoothing spline" '[cubic-smoothing])

;; Use the smoothing spline for a smooth curve through noisy data with one parameter, the balance of the fit and the
;; smoothness.
;;
;; * `(cubic-smoothing xs ys)` and `(cubic-smoothing xs ys {:rho rho :weights ws})` return the cubic spline $s$ minimising

;; $$\rho \sum_i w_i\,\big(y_i - s(x_i)\big)^2 + (1 - \rho) \int s''(x)^2\,dx$$

;; $\rho = 1$ is the natural interpolating spline, $\rho = 0$ the least squares line. It equals scipy's
;; `make_smoothing_spline` with $\lambda = (1 - \rho)/\rho$. The useful values of $\rho$ depend on the spacing and the
;; scale of the data.

(book/parameters [{:name "`xs`" :meaning "the nodes $x_i$" :values "finite, strictly increasing, at least 2"}
                  {:name "`ys`" :meaning "the values $y_i$" :values "numbers, as many as `xs`"}
                  {:name "`:rho`" :meaning "the weight $\\rho$ of the fit against the roughness" :values "`[0, 1]`, default 1"}
                  {:name "`:weights`" :meaning "the weights $w_i$" :values "positive numbers, as many as `xs`, default equal"}])

(charts/panels (vec (for [rho [0.999 0.9 0.5 0.01]] [(str ":rho " rho) (interp/cubic-smoothing xs ys {:rho rho})]))
               {:truth data/noisy-target :domain [0 10] :points points :title "Smoothing spline by :rho" :x "$x$" :y "$y$"})

;; On four points, at $x = 1$, from the interpolating spline ($\rho = 1$) to the least squares line ($\rho = 0$):

(book/examples
 ((interp/cubic-smoothing [0 1 2 3] [0 1 0 1] {:rho 1.0}) 1.0)
 ((interp/cubic-smoothing [0 1 2 3] [0 1 0 1] {:rho 0.5}) 1.0)
 ((interp/cubic-smoothing [0 1 2 3] [0 1 0 1] {:rho 0.0}) 1.0))

;; #### Weights

;; The weights $w_i$ set how closely the spline follows each point. With the weights of the LOESS example (0.05 for the
;; 8 raised points, 1 for the others) the spline ignores the outliers:

(charts/panels [["equal weights" (interp/cubic-smoothing outlier-xs outlier-ys {:rho 0.9})]
                [":weights" (interp/cubic-smoothing outlier-xs outlier-ys {:rho 0.9 :weights outlier-weights})]]
               {:truth data/noisy-target :domain [0 10] :points (map vector outlier-xs outlier-ys) :height 300
                :title "Smoothing spline with :rho 0.9 on the sample with outliers" :x "$x$" :y "$y$"})

;; ## Isotonic regression

(book/defined-functions "Isotonic regression" '[pava cir])

;; Use isotonic regression when the trend is known to be monotone (a dose response, a calibration curve) but the data
;; is noisy. It fits the monotone values $\hat y_i$ closest to the data:
;;
;; $$\min \sum_i w_i (y_i - \hat y_i)^2 \quad \text{subject to} \quad \hat y_1 \le \hat y_2 \le \dots \le \hat y_n$$
;;
;; The solution is constant on blocks of neighbouring points. A 1D method (`:method`) then joins the fitted values.
;;
;; * `(pava xs ys)` and `(pava xs ys opts)` (pool adjacent violators) keep every node with its block value.
;; * `(cir xs ys)` and `(cir xs ys opts)` (centred isotonic regression) shrink each block to one point at its mean $x$, so a smooth method gives a strictly increasing curve.
;;
;; The data: the isotonic sample `data/isotonic-sample`, 30 noisy points of the increasing trend
;; `data/isotonic-target`, $50\log(1+x)$.

(def iso-xs (map :x data/isotonic-sample))
(def iso-ys (map :y data/isotonic-sample))
(def iso-points (map vector iso-xs iso-ys))

(book/parameters [{:name "`xs`" :meaning "the nodes" :values "numbers in increasing order (the order of the fit)"}
                  {:name "`ys`" :meaning "the values $y_i$" :values "numbers, as many as `xs`"}
                  {:name "`:order`" :meaning "the direction" :values "`:asc`, `:increasing`, `:non-decreasing` (default, all three the same); `:desc`, `:decreasing`, `:non-increasing` (the same)"}
                  {:name "`:weights`" :meaning "the weights $w_i$" :values "non-negative numbers, default equal"}
                  {:name "`:method`" :meaning "the method joining the fitted values" :values "a 1D method keyword of `interpolation` (default `:linear`) or a function `(fn [xs ys] f)`"}])

;; The fits against the trend, the grey segments are the residuals:

(def pava-fit (interp/pava iso-xs iso-ys))
(def cir-fit (interp/cir iso-xs iso-ys))

(charts/panels [["pava" pava-fit] ["cir" cir-fit]]
               {:truth data/isotonic-target :domain [0 87] :points iso-points :residuals? true :height 320
                :title "Isotonic fits of the isotonic sample" :x "$x$" :y "$y$"})

(book/examples
 ((interp/pava [0 1 2 3] [1 3 2 4]) 1.5)
 ((interp/pava [0 1 2 3] [1 3 2 4] {:method :step-after}) 1.5)
 ((interp/cir [0 1 2 3] [1 3 2 4]) 1.5)
 ((interp/pava [0 1 2 3] [4 2 3 1] {:order :desc}) 1.5)
 ((interp/pava [0 1 2 3] [1 3 2 4] {:weights [1 10 1 1]}) 1.5))

;; #### Joining method

;; `:method` joins the fitted values: steps with `:step-after`, a smooth monotone curve with `:pchip` (with `cir`,
;; whose knots are strictly increasing):

(charts/panels [["pava, :step-after" (interp/pava iso-xs iso-ys {:method :step-after})]
                ["cir, :pchip" (interp/cir iso-xs iso-ys {:method :pchip})]]
               {:truth data/isotonic-target :domain [0 87] :points iso-points :height 320
                :title "Isotonic fits by :method" :x "$x$" :y "$y$"})

;; #### Direction and weights

;; `:order :desc` fits a decreasing trend, here of the negated data. `:weights` pull the fit towards the heavy points:
;; here the 10 points with $x < 30$ get the weight 10, the other 20 points 1:

(charts/arrange [(charts/functions [[":order :desc" (interp/pava iso-xs (map - iso-ys) {:order :desc})]]
                                   {:domain [0 87] :points (map vector iso-xs (map - iso-ys)) :title ":order :desc, negated data"
                                    :x "$x$" :y "$y$"})
                 (charts/functions [[":weights" (interp/pava iso-xs iso-ys {:weights (map (fn [x] (if (< x 30) 10.0 1.0)) iso-xs)})]
                                    ["pava" pava-fit]]
                                   {:domain [0 87] :points iso-points :title ":weights, 10 below x = 30" :x "$x$" :y "$y$"})]
                {:columns 2 :title "Isotonic fits by direction and weights"})

(book/warning "The order of the data"
              "`pava` and `cir` fit the data in the given order and don't sort it: pass `xs` in increasing order, e.g. through `aggregate-duplicates` (see [Helpers](interpolation.overview.html#helpers)).")

;; ## Bootstrap band

(book/defined-functions "Bootstrap band" '[bootstrap])

;; Use a bootstrap band to see how much a smoother of noisy data depends on the sample, for methods without their own
;; error estimate (`loess` and `gp` have one). `bootstrap` fits the method to the data and refits it to resampled data
;; (pairs drawn with replacement). For an exact interpolator of exact data the band is not an uncertainty: it only shows
;; which nodes the resampling dropped.
;;
;; * `(bootstrap method xs ys)` and `(bootstrap method xs ys opts)` return a `Bootstrap` record, a function:
;;   * `(f x)` returns the fit of the data,
;;   * `(f x level)` returns `[lo hi]`, a bootstrap confidence interval at `level` of the refitted values at `x`.
;;
;; The data and every sample go through `aggregate-duplicates`: sorted, repeated `xs` averaged.

(book/parameters [{:name "`method`" :meaning "the method" :values "a 1D method keyword of `interpolation` or a function `(fn [xs ys] f)`"}
                  {:name "`xs`, `ys`" :meaning "the data" :values "numbers of equal length, any order, repeated `xs` allowed"}
                  {:name "`:params`" :meaning "the extra positional arguments of the method after `xs ys`" :values "a vector: `[{:rho 0.5}]` for `:cubic-smoothing`, `[kernel opts]` for `:rbf`; default none"}
                  {:name "`:samples`" :meaning "the number of bootstrap samples" :values "positive integer, default 200"}
                  {:name "`:rng`" :meaning "the random generator of the samples" :values "default a new unseeded one; seed it to reproduce the band"}
                  {:name "`:ci`" :meaning "the bootstrap interval" :values "`:percentile` (default, the quantiles of the refitted values), `:basic` (the percentile interval reflected around the fit), `:normal` (fit ± z times the standard deviation of the refitted values), `:bc` (bias-corrected percentiles)"}
                  {:name "`:estimation`" :meaning "the quantile strategy of the percentile-based intervals" :values "`:legacy` (default, Commons Math) or `:r1` to `:r9` (Hyndman and Fan, `:r7` is R's default), see `fastmath.stats/quantile`"}
                  {:name "`level`" :meaning "the confidence level of `(f x level)`" :values "`(0, 1)`"}])

;; #### `:params`: the extra arguments of the method

;; `:params` is a vector because a method takes its extra arguments positionally, after `xs ys`. `:cubic-smoothing`
;; takes one, the options map. `:rbf` takes two, the kernel and the options:

(def rbf-band (interp/bootstrap :rbf xs ys {:params [(k/rbf :gaussian {:scale 1.0}) {:lambda 1.0 :regularization :ridge}]
                                            :samples 100 :rng (r/rng :mersenne 42)}))

(rbf-band 5.0 0.95)

;; #### Motorcycle crash data

;; The head acceleration after an impact. The procedure:
;;
;; 1. read the dataset,
;; 2. combine the repeated times with `aggregate-duplicates` and fit the smoother,
;; 3. build the bootstrap with a seeded generator,
;; 4. draw the band of the 95% intervals.

;; Read the dataset:

(def mcycle (data/dataset :mcycle))

(data/data-table mcycle)

(data/source-note :mcycle)

;; The times repeat, so a method can't take them directly. Combine the repeated times by the mean of their
;; accelerations:

(def mcycle-data (interp/aggregate-duplicates (map :times mcycle) (map :accel mcycle)))

[(count mcycle) (count (first mcycle-data))]

;; Fit the smoothing spline with $\rho = 0.5$ (the times are in milliseconds):

(def mcycle-spline (interp/cubic-smoothing (first mcycle-data) (second mcycle-data) {:rho 0.5}))

;; Build the bootstrap of the same method, 200 samples, seeded. It combines the repeated times itself:

(def mcycle-band (interp/bootstrap :cubic-smoothing (map :times mcycle) (map :accel mcycle)
                                   {:params [{:rho 0.5}] :samples 200 :rng (r/rng :mersenne 42)}))

;; Its fit is the spline above:

[(mcycle-band 20.0) (mcycle-spline 20.0)]

;; Draw the band:

(charts/band [["cubic-smoothing" mcycle-band (fn [t] (mcycle-band t 0.95))]]
             {:domain [2.4 57.6] :x "time (ms)" :y "acceleration (g)" :points (map (juxt :times :accel) mcycle)
              :title "95% bootstrap band of cubic-smoothing, rho 0.5"})

;; #### Interval types

;; The interval types (`:ci`) differ in the tails of the refitted values, here with 100 samples each:

(charts/band-panels (vec (for [ci [:percentile :basic :normal :bc]
                               :let [b (interp/bootstrap :cubic-smoothing (map :times mcycle) (map :accel mcycle)
                                                         {:params [{:rho 0.5}] :samples 100 :ci ci :rng (r/rng :mersenne 42)})]]
                           [(str ":ci " ci) b (fn [t] (b t 0.95))]))
                    {:domain [2.4 57.6] :x "time (ms)" :y "acceleration (g)" :points (map (juxt :times :accel) mcycle)
                     :title "95% bootstrap bands by :ci"})

;; #### Quantile strategy

;; `:estimation` chooses how the quantiles of the percentile-based intervals are computed. The intervals at 20 ms with
;; the default and with R's default `:r7`:

(for [estimation [:legacy :r7]]
  [estimation ((interp/bootstrap :cubic-smoothing (map :times mcycle) (map :accel mcycle)
                                 {:params [{:rho 0.5}] :samples 100 :estimation estimation :rng (r/rng :mersenne 42)})
               20.0 0.95)])

;; ## Comparison

;; The smoothers on the noisy sample, against its trend $\sin(x) + x/5$. The exact cubic spline is included to show
;; what following the noise costs.

(def smoothers
  [["loess" (interp/loess xs ys)]
   ["loess, degree 2" (interp/loess xs ys {:degree 2 :bandwidth 0.4})]
   ["cubic-smoothing" (interp/cubic-smoothing xs ys {:rho 0.9})]
   ["cubic (exact)" (interp/cubic xs ys)]])

(charts/panels smoothers {:truth data/noisy-target :domain [(first xs) (last xs)] :y-domain [-1 3.5] :points points
                          :title "Smoothers on the noisy sample" :x "$x$" :y "$y$"})

(charts/error-chart (mapv (fn [[label f]] [label f data/noisy-target]) smoothers)
                    {:domain [(first xs) (last xs)] :x "$x$" :title "Errors of the smoothers against the trend"})

;; The L2 error and the largest error against the trend over the range of the data:

(def smoother-errors (data/error-measures-1d smoothers data/noisy-target [(first xs) (last xs)]))

(charts/error-dots smoother-errors {:title "Errors of the smoothers against the trend"})

(book/table ["method" "L2 error" "max error"] (data/error-rows smoother-errors ["L2" "max"]))

;; ## Reference

(reference/reference)
