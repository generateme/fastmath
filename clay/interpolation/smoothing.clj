^:kindly/hide-code
(ns interpolation.smoothing
  (:require [fastmath.interpolation :as interp]
            [fastmath.random :as r]
            [fastmath.stats :as stats]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.interpolation)

;; # Smoothing and isotonic regression {.unnumbered}

;; Methods for noisy 1D data: the result follows the data instead of passing through every point. A bootstrap band
;; shows the uncertainty of any 1D method.

(require '[fastmath.interpolation :as interp])

;; The examples use the noisy sample of the *Overview*: 80 points of $\sin(x) + x/5$ with noise of standard deviation
;; 0.3.

(def xs (map :x data/noisy-sample))
(def ys (map :y data/noisy-sample))
(def points (map vector xs ys))

;; ## LOESS

(book/defined-functions "LOESS" '[loess])

;; `loess` fits at every node a weighted least squares line (or parabola, `:degree 2`) to its $k$ nearest neighbours,
;; $k = \lfloor \text{bandwidth} \cdot n \rfloor$, with the tricube weights of the distance $d$ scaled by the largest
;; distance in the window $d_{\max}$:
;;
;; $$w = \left(1 - (d/d_{\max})^3\right)^3$$
;;
;; Robustness iterations (`:iters`) refit with the weights multiplied by bisquare weights of the residuals, which
;; lowers the influence of outliers. A natural cubic spline joins the smoothed values.
;;
;; The result is a function: `(f x)` returns the fit, `(f x true)` returns `[fit stderr]`, the standard error of the
;; fit.

(book/parameters [{:name "`xs`" :meaning "the nodes" :values "finite, strictly increasing, at least 2"}
                  {:name "`ys`" :meaning "the values" :values "numbers, as many as `xs`"}
                  {:name "`:bandwidth`" :meaning "the fraction of points in each local fit" :values "`(0, 1]`, default 0.3, $k \\ge 2$"}
                  {:name "`:degree`" :meaning "the degree of the local fits" :values "1 (default) or 2"}
                  {:name "`:iters`" :meaning "the number of robustness iterations" :values "non-negative integer, default 2"}
                  {:name "`:accuracy`" :meaning "the robustness iterations stop below this median absolute residual" :values "default `1.0e-12`"}
                  {:name "`:weights`" :meaning "observation weights, multiplied into the local weights" :values "non-negative numbers, as many as `xs`, default equal"}])

;; The bandwidth sets how local the fit is. A small one follows the noise, a large one flattens the trend:

(charts/panels (vec (for [b [0.1 0.3 0.5 0.7]] [(str ":bandwidth " b) (interp/loess xs ys {:bandwidth b})]))
               {:truth data/noisy-target :domain [0 10] :points points})

;; `:degree 2` fits parabolas and follows the peaks better at the same bandwidth:

(charts/panels [[":degree 1" (interp/loess xs ys {:bandwidth 0.5})]
                [":degree 2" (interp/loess xs ys {:bandwidth 0.5 :degree 2})]]
               {:truth data/noisy-target :domain [0 10] :points points :height 300})

;; The robustness iterations lower the influence of outliers. On the sample with outliers (see the *Overview*) the fit
;; without them (`:iters 0`) is pulled up. Weights can do the same when the outliers are known: the 8 raised points
;; (every 10th, from the 5th) get the weight 0.05, all other points 1.

(def outlier-xs (map :x data/outlier-sample))
(def outlier-ys (map :y data/outlier-sample))
(def outlier-weights (map-indexed (fn [i _] (if (= 5 (mod i 10)) 0.05 1.0)) data/outlier-sample))

(charts/panels [[":iters 0" (interp/loess outlier-xs outlier-ys {:iters 0})]
                [":iters 2 (default)" (interp/loess outlier-xs outlier-ys)]
                [":iters 0, :weights" (interp/loess outlier-xs outlier-ys {:iters 0 :weights outlier-weights})]
                [":iters 2, :weights" (interp/loess outlier-xs outlier-ys {:weights outlier-weights})]]
               {:truth data/noisy-target :domain [0 10] :points (map vector outlier-xs outlier-ys)})

;; The result is a `Loess` record, a function of `x` with these fields:

(def loess-fit (interp/loess xs ys))

(book/table ["field" "meaning" "value"]
            [["`:sigma`" "the residual scale $\\hat\\sigma$" (format "%.4f" (:sigma loess-fit))]
             ["`:df`" "the residual degrees of freedom (R's `one.delta`), for t intervals" (format "%.2f" (:df loess-fit))]
             ["`:trace`" "the trace of the hat matrix, the equivalent number of parameters" (format "%.2f" (:trace loess-fit))]
             ["`:spline`" "the fit as a function of `x`, `(f x)` calls it" "a function"]
             ["`:stderr-spline`" "the standard error as a function of `x`, used by `(f x true)`" "a function"]])

;; The band of two standard errors around the fit, about 95%:

(charts/band [["loess" loess-fit (fn [x] (let [[fit se] (loess-fit x true)] [(- fit (* 2 se)) (+ fit (* 2 se))]))]]
             {:domain [(first xs) (last xs)] :x "$x$" :truth data/noisy-target :points points})

(book/examples
 (loess-fit 5.0)
 (loess-fit 5.0 true)
 (:sigma loess-fit)
 ((interp/loess xs ys {:degree 2 :iters 0}) 5.0)
 ((interp/loess outlier-xs outlier-ys {:accuracy 1.0e-12}) 5.0)
 ((interp/loess outlier-xs outlier-ys {:accuracy 1.0}) 5.0))

(book/warning "Standard errors inside the data only"
              "`(f x true)` gives `NaN` as the standard error outside `[(first xs), (last xs)]`; the fit itself continues with the end cubics.")

;; ## Smoothing spline

(book/defined-functions "Smoothing spline" '[cubic-smoothing])

;; `cubic-smoothing` is the cubic spline $s$ minimising
;;
;; $$\rho \sum_i w_i\,\big(y_i - s(x_i)\big)^2 + (1 - \rho) \int s''(x)^2\,dx$$
;;
;; $\rho = 1$ is the natural interpolating spline, $\rho = 0$ the least squares line. It equals scipy's
;; `make_smoothing_spline` with $\lambda = (1 - \rho)/\rho$. The useful values of $\rho$ depend on the spacing and the
;; scale of the data:

(book/parameters [{:name "`xs`" :meaning "the nodes $x_i$" :values "finite, strictly increasing, at least 2"}
                  {:name "`ys`" :meaning "the values $y_i$" :values "numbers, as many as `xs`"}
                  {:name "`:rho`" :meaning "the weight $\\rho$ of the fit against the roughness" :values "`[0, 1]`, default 1"}
                  {:name "`:weights`" :meaning "the weights $w_i$" :values "positive numbers, as many as `xs`, default equal"}])

(charts/panels (vec (for [rho [0.999 0.9 0.5 0.01]] [(str ":rho " rho) (interp/cubic-smoothing xs ys {:rho rho})]))
               {:truth data/noisy-target :domain [0 10] :points points})

;; The weights $w_i$ set how closely the spline follows each point. With the weights of the loess example (0.05 for the
;; 8 raised points, 1 for the others) the spline ignores the outliers:

(charts/panels [["equal weights" (interp/cubic-smoothing outlier-xs outlier-ys {:rho 0.9})]
                [":weights" (interp/cubic-smoothing outlier-xs outlier-ys {:rho 0.9 :weights outlier-weights})]]
               {:truth data/noisy-target :domain [0 10] :points (map vector outlier-xs outlier-ys) :height 300})

(book/examples
 ((interp/cubic-smoothing [0 1 2 3] [0 1 0 1] {:rho 1.0}) 1.5)
 ((interp/cubic-smoothing [0 1 2 3] [0 1 0 1] {:rho 0.5}) 1.5)
 ((interp/cubic-smoothing [0 1 2 3] [0 1 0 1] {:rho 0.0}) 1.5))

;; ## Isotonic regression

(book/defined-functions "Isotonic regression" '[pava cir])

;; Isotonic regression fits the monotone values $\hat y_i$ closest to the data:
;;
;; $$\min \sum_i w_i (y_i - \hat y_i)^2 \quad \text{subject to} \quad \hat y_1 \le \hat y_2 \le \dots \le \hat y_n$$
;;
;; The solution is constant on blocks of neighbouring points. A 1D method (`:method`) then joins the fitted values.
;;
;; * `pava` (pool adjacent violators) keeps every node with its block value.
;; * `cir` (centred isotonic regression) shrinks each block to one point at its mean $x$, so a smooth method gives a
;;   strictly increasing curve.
;;
;; The data: 30 points of the increasing trend $50\log(1+x)$ with normal noise (the isotonic sample of the *Overview*).
;; The noise makes the data itself not monotone.

(def iso-xs (map :x data/isotonic-sample))
(def iso-ys (map :y data/isotonic-sample))
(def iso-points (map vector iso-xs iso-ys))

(defn trend [x] (* 50.0 (Math/log1p x)))

(book/parameters [{:name "`xs`" :meaning "the nodes" :values "numbers in increasing order (the order of the fit)"}
                  {:name "`ys`" :meaning "the values $y_i$" :values "numbers, as many as `xs`"}
                  {:name "`:order`" :meaning "the direction" :values "`:asc` (default), `:increasing`, `:non-decreasing`, `:desc`, `:decreasing`, `:non-increasing`"}
                  {:name "`:weights`" :meaning "the weights $w_i$" :values "non-negative numbers, default equal"}
                  {:name "`:method`" :meaning "the method joining the fitted values" :values "a 1D method keyword of `interpolation` (default `:linear`) or a function `(fn [xs ys] f)`"}])

;; The fits against the trend, the grey segments are the residuals:

(def pava-fit (interp/pava iso-xs iso-ys))
(def cir-fit (interp/cir iso-xs iso-ys))

(charts/panels [["pava" pava-fit] ["cir" cir-fit]]
               {:truth trend :domain [0 87] :points iso-points :residuals? true :height 320})

;; `:method` joins the fitted values: steps with `:step-after`, a smooth monotone curve with `:pchip` (with `cir`,
;; whose knots are strictly increasing):

(charts/panels [["pava, :step-after" (interp/pava iso-xs iso-ys {:method :step-after})]
                ["cir, :pchip" (interp/cir iso-xs iso-ys {:method :pchip})]]
               {:truth trend :domain [0 87] :points iso-points :height 320})

;; `:order :desc` fits a decreasing trend, here of the negated data. `:weights` pull the fit towards the heavy points:
;; here the 10 points with $x < 30$ get the weight 10, the other 20 points 1:

(charts/arrange [(charts/functions [[":order :desc" (interp/pava iso-xs (map - iso-ys) {:order :desc})]]
                                   {:domain [0 87] :points (map vector iso-xs (map - iso-ys)) :title ":order :desc"})
                 (charts/functions [[":weights" (interp/pava iso-xs iso-ys {:weights (map (fn [x] (if (< x 30) 10.0 1.0)) iso-xs)})]
                                    ["pava" pava-fit]]
                                   {:domain [0 87] :points iso-points :title ":weights, 10 below x = 30"})]
                {:columns 2})

(book/examples
 ((interp/pava [0 1 2 3] [1 3 2 4]) 1.5)
 ((interp/pava [0 1 2 3] [1 3 2 4] {:method :step-after}) 1.5)
 ((interp/cir [0 1 2 3] [1 3 2 4]) 1.5)
 ((interp/pava [0 1 2 3] [4 2 3 1] {:order :desc}) 1.5)
 ((interp/pava [0 1 2 3] [1 3 2 4] {:weights [1 10 1 1]}) 1.5))

(book/warning "The order of the data"
              "`pava` and `cir` fit the data in the given order and don't sort it: pass `xs` in increasing order.")

;; ## Bootstrap band

(book/defined-functions "Bootstrap band" '[bootstrap])

;; `bootstrap` fits a 1D method to the data and refits it to resampled data (pairs drawn with replacement). The
;; result is a function: `(f x)` returns the fit, `(f x level)` returns `[lo hi]`, a bootstrap confidence interval of
;; the refitted values at `x`. Use it for methods without their own error estimate (`loess` and `gp` have one).

(book/parameters [{:name "`method`" :meaning "the method" :values "a 1D method keyword of `interpolation` or a function `(fn [xs ys] f)`"}
                  {:name "`xs`, `ys`" :meaning "the data" :values "numbers of equal length, repeated `xs` are averaged"}
                  {:name "`:samples`" :meaning "the number of bootstrap samples" :values "default 200"}
                  {:name "`:rng`" :meaning "the random generator" :values "seed it to reproduce the band"}
                  {:name "`:params`" :meaning "extra arguments of the method" :values "a vector, e.g. `[{:rho 0.9}]`"}
                  {:name "`:ci`" :meaning "the bootstrap interval" :values "`:percentile` (default), `:basic`, `:normal`, `:bc`"}
                  {:name "`:estimation`" :meaning "the quantile strategy of the interval" :values "default `:legacy`"}
                  {:name "`level`" :meaning "the confidence level of `(f x level)`" :values "`(0, 1)`"}])

;; The steps for the motorcycle crash data (head acceleration after an impact):
;;
;; 1. read the dataset,
;; 2. fit the method to the data, the repeated times averaged,
;; 3. build the bootstrap with a seeded generator,
;; 4. draw the band of the 95% intervals.

;; Read the dataset:

(def mcycle (data/dataset :mcycle))

(data/data-table mcycle)

(data/source-note :mcycle)

;; Average the repeated times and fit the smoothing spline with $\rho = 0.5$ (the times are in milliseconds):

(def mcycle-means (for [[t rows] (sort-by key (group-by :times mcycle))] [t (stats/mean (map :accel rows))]))

(def mcycle-spline (interp/cubic-smoothing (map first mcycle-means) (map second mcycle-means) {:rho 0.5}))

;; Build the bootstrap: 200 samples, seeded:

(def mcycle-band (interp/bootstrap :cubic-smoothing (map :times mcycle) (map :accel mcycle)
                                   {:params [{:rho 0.5}] :samples 200 :rng (r/rng :mersenne 42)}))

;; Draw the band:

(charts/band [["cubic-smoothing" mcycle-band (fn [t] (mcycle-band t 0.95))]]
             {:domain [2.4 57.6] :x "time (ms)" :y "acceleration (g)" :points (map (juxt :times :accel) mcycle)
              :title "95% bootstrap band of cubic-smoothing, rho 0.5"})

(book/examples
 (mcycle-band 20.0)
 (mcycle-band 20.0 0.95)
 (mcycle-spline 20.0))

;; The interval types (`:ci`) differ in the tails of the refitted values, here with 100 samples each:

(charts/band-panels (vec (for [ci [:percentile :basic :normal :bc]
                               :let [b (interp/bootstrap :cubic-smoothing (map :times mcycle) (map :accel mcycle)
                                                         {:params [{:rho 0.5}] :samples 100 :ci ci :rng (r/rng :mersenne 42)})]]
                           [(str ":ci " ci) b (fn [t] (b t 0.95))]))
                    {:domain [2.4 57.6] :x "time (ms)" :y "acceleration (g)" :points (map (juxt :times :accel) mcycle)})

;; `:estimation` chooses the quantile strategy of the interval (see `fastmath.stats/quantile`):

(def band-legacy (interp/bootstrap :cubic-smoothing (map :times mcycle) (map :accel mcycle)
                                   {:params [{:rho 0.5}] :samples 100 :rng (r/rng :mersenne 42)}))

(def band-r7 (interp/bootstrap :cubic-smoothing (map :times mcycle) (map :accel mcycle)
                               {:params [{:rho 0.5}] :samples 100 :estimation :r7 :rng (r/rng :mersenne 42)}))

(book/examples
 (band-legacy 20.0 0.95)
 (band-r7 20.0 0.95))

(book/warning "Repeated x"
              "`loess`, `cubic-smoothing` and the other methods need strictly increasing `xs`; `bootstrap` averages repeated `xs` itself. Average them first when you call a method directly, as for `mcycle-spline` above.")

;; ## Comparison

;; The smoothers on the noisy sample, against its trend $\sin(x) + x/5$:

(def smoothers
  [["loess" (interp/loess xs ys)]
   ["loess, degree 2" (interp/loess xs ys {:degree 2 :bandwidth 0.4})]
   ["cubic-smoothing" (interp/cubic-smoothing xs ys {:rho 0.9})]
   ["cubic (exact)" (interp/cubic xs ys)]])

(charts/panels smoothers {:truth data/noisy-target :domain [(first xs) (last xs)] :y-domain [-1 3.5] :points points})

(charts/error-chart (mapv (fn [[label f]] [label f data/noisy-target]) smoothers)
                    {:domain [(first xs) (last xs)] :x "$x$"})

;; The errors against the trend over the range of the data. The exact cubic spline follows the noise:

(book/table ["method" "L2 error" "max error"] (data/errors-1d smoothers data/noisy-target [(first xs) (last xs)]))

;; ## Reference

(reference/reference)
