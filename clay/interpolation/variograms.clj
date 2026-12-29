^:kindly/hide-code
(ns interpolation.variograms
  (:require [fastmath.interpolation :as interp]
            [fastmath.kernel.variogram :as vgram]
            [fastmath.kernel :as k]
            [fastmath.distance :as dist]
            [fastmath.random :as r]
            [fastmath.stats :as stats]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.kernel.variogram 'fastmath.interpolation)

;; # Variograms and kriging {.unnumbered}

;; Kriging maps a quantity measured at scattered places (metal in soil, rainfall, heights) and tells how uncertain the
;; map is. It weights the data by how similar values are at a given distance, which the semivariogram describes:
;;
;; $$\gamma(h) = \tfrac{1}{2}\,\mathrm{E}\big[(Z(x + h) - Z(x))^2\big]$$
;;
;; Half the mean squared difference of two values $h$ apart. Close values are similar, so $\gamma$ is small at small
;; lags and grows with the distance. Its shape has three parameters:
;;
;; * the **nugget** $c_0$: the jump at $h \to 0^+$, measurement error and variation below the sampling distance,
;; * the **sill** $c_0 + c$: the level where $\gamma$ stops growing, the variance of the data,
;; * the **range** $a$: the distance where it gets there, beyond which values are uncorrelated.
;;
;; `fastmath.kernel.variogram` estimates $\gamma$ from the data (the empirical variogram), provides parametric models
;; and fits them. `fastmath.interpolation/kriging` uses a model to interpolate and gives the kriging standard
;; deviation. The page follows the procedure on the Meuse data:
;;
;; 1. **The Meuse data**: look at the data and transform it.
;; 2. **Estimators and outliers**: choose how the variogram of each lag bin is estimated, and whether to drop outlying values.
;; 3. **Empirical variogram**: estimate $\gamma$ in lag bins.
;; 4. **Models** and **Fitting**: fit parametric models to the bins and compare them.
;; 5. **Conversions**: kernels as variograms, variograms as covariances.
;; 6. **Kriging**: map the values with their standard deviation (ordinary, universal, simple kriging, measurement error).
;; 7. **Comparison**: the choices of the procedure compared by cross-validation on Meuse, and on the volcano, whose truth is known.

(require '[fastmath.kernel.variogram :as vgram]
         '[fastmath.interpolation :as interp]
         '[fastmath.distance :as dist]
         '[fastmath.random :as r])

;; ## The Meuse data

;; Heavy metals in the topsoil of a flood plain of the river Meuse, 155 samples. Read the dataset:

(def meuse (data/dataset :meuse))

(data/data-table meuse)

(data/source-note :meuse)

;; Zinc concentrations near the river are high, and the distribution is skewed:

(charts/bubbles (map (juxt :x :y :zinc) meuse) {:value "zinc (ppm)" :x "x (m)" :y "y (m)" :title "Zinc in the Meuse topsoil"})

;; Take the logarithm of zinc, the usual transform for this data (a skewed variable inflates the variogram with its
;; few large values), and the coordinates as points:

(def xss (map (juxt :x :y) meuse))
(def log-zinc (map #(Math/log (:zinc %)) meuse))

;; ## Estimators and outliers

;; The empirical variogram estimates $\gamma$ in each lag bin from the differences $d = z_i - z_j$ of its $N$ pairs.
;; The estimator is an option of `empirical` (`:estimator`), not a function to call. Choose a robust one when a few
;; large differences would dominate the mean of the squares: a skewed variable, isolated spikes, contaminated
;; measurements.
;;
;; * `:classical` (`:matheron`): the mean of the squares, the default. Efficient for normal data, sensitive to outliers:
;;
;; $$2\hat\gamma = \overline{d^2}$$
;;
;; * `:cressie`: the mean of $|d|^{1/2}$ raised to the 4th power, corrected for bias; robust to a few outliers:
;;
;; $$2\hat\gamma = \frac{\left(\overline{|d|^{1/2}}\right)^4}{0.457 + 0.494/N + 0.045/N^2}$$
;;
;; * `:dowd`: from the median of $|d|$, robust to up to half of outlying differences:
;;
;; $$2\hat\gamma = 2.1981\,\mathrm{median}(|d|)^2$$
;;
;; * `:quantile` with `:quantile p`: the $p$-quantile of $d^2$ divided by the $p$-quantile of $\chi^2_1$.
;; * `:genton` (`:highly-robust`): from $Q$, a low quantile of the differences $|d_i - d_j|$ of all pairs of differences; the most robust, and the slowest:
;;
;; $$2\hat\gamma = (2.2191\,Q)^2$$
;;
;; * `:m-robust`: a biweight M-estimate of the location of $|d|^{1/2}$, raised to the 4th power, with Cressie's correction.
;;
;; A custom estimator is a function `(fn [n diffs])` returning $2\hat\gamma$.
;;
;; `:remove-outliers?` drops outlying *values* (not differences) before the pairs are formed: `true` keeps the values
;; within Tukey's fences $[Q_1 - 1.5\,\mathrm{IQR},\ Q_3 + 1.5\,\mathrm{IQR}]$, `:mad` within a multiple of the median
;; absolute deviation from the median. Use it when a few values are errors or belong to another process; a robust
;; estimator is the softer choice when they are real.

;; The estimators on log zinc, each in its own facet:

(charts/variogram-panels (vec (for [e [:classical :cressie :dowd :genton :m-robust :quantile]]
                                [(name e) (vgram/empirical xss log-zinc {:estimator e})]))
                         {:x "lag $h$ (m)" :y "$\\hat\\gamma(h)$" :title "Empirical variograms of log zinc by :estimator"})

;; Raw zinc is skewed: a few very large values. Tukey's upper fence and the number of values above it:

(let [zinc (map :zinc meuse)
      [q1 q3] (stats/quantiles zinc [0.25 0.75])
      fence (+ q3 (* 1.5 (- q3 q1)))]
  [fence (count (filter #(> % fence) zinc))])

(charts/variogram-panels [["all values" (vgram/empirical xss (map :zinc meuse))]
                          [":remove-outliers? true" (vgram/empirical xss (map :zinc meuse) {:remove-outliers? true})]
                          [":remove-outliers? :mad" (vgram/empirical xss (map :zinc meuse) {:remove-outliers? :mad})]]
                         {:x "lag $h$ (m)" :y "$\\hat\\gamma(h)$ (ppm²)" :title "Empirical variograms of raw zinc by :remove-outliers?"})

;; ## Empirical variogram

(book/defined-functions "Empirical variogram" '[empirical bounding-box-diagonal])

;; The empirical variogram is the data's own estimate of $\gamma$, the input of a model fit. It forms all pairs of
;; points, keeps the pairs closer than the cutoff, splits them into lag bins and estimates $\gamma$ in each bin, e.g.
;; with the classical estimator over the $N(h)$ pairs of a bin:
;;
;; $$\hat\gamma(h) = \frac{1}{2N(h)} \sum_{(i,j)} (z_i - z_j)^2$$
;;
;; Binning is needed because exact lags rarely repeat in scattered data. The cutoff keeps the lags where many pairs
;; exist; far lags have few pairs and matter little for kriging.
;;
;; * `(empirical xs ys)` and `(empirical xs ys opts)` return one map `{:h :gamma :n}` per non-empty bin, sorted by the lag.
;; * `(bounding-box-diagonal dist xs)` returns the diagonal of the bounding box of the points, whose third is the default cutoff.

(book/parameters [{:name "`xs`" :meaning "`empirical`, `bounding-box-diagonal`: the points" :values "numbers (1D) or sequences of coordinates"}
                  {:name "`ys`" :meaning "`empirical`: the values $z_i$" :values "finite numbers, as many as `xs`"}
                  {:name "`:bins`" :meaning "the number of lag bins" :values "at least 1, default 15"}
                  {:name "`:cutoff`" :meaning "the largest lag of a pair" :values "default: the bounding box diagonal divided by `:diagonal-den`"}
                  {:name "`:diagonal-den`" :meaning "the divisor of the diagonal for the default cutoff" :values "default 3.0"}
                  {:name "`:estimator`" :meaning (str "the estimator of a bin, see " (book/see "interpolation/variograms.clj" "Estimators and outliers")) :values "`:classical` (default), `:matheron`, `:cressie`, `:dowd`, `:quantile`, `:genton`, `:highly-robust`, `:m-robust`, or a function `(fn [n diffs])`"}
                  {:name "`:quantile`" :meaning "the level of the `:quantile` estimator" :values "`(0, 1)`, default 0.9"}
                  {:name "`:remove-outliers?`" :meaning "removes outlying values before the pairs are formed" :values "`false` (default), `true` (Tukey's fences), `:mad`"}
                  {:name "`:distance`" :meaning "`empirical`: the distance of points" :values "a function of two points, default Euclidean"}
                  {:name "`dist`" :meaning "`bounding-box-diagonal`: the distance" :values "a function of two points"}])

;; The empirical variogram of log zinc:

(def emp (vgram/empirical xss log-zinc))

;; The keys of each bin:
;;
;; * `:h`: the mean lag of the pairs of the bin (m), the $h$ of the formula,
;; * `:gamma`: the estimate $\hat\gamma(h)$,
;; * `:n`: the number of pairs $N(h)$, the default weight of a fit.

(book/table ["h (m)" "gamma" "n"] (for [{:keys [h gamma n]} emp] [(format "%.1f" h) (format "%.4f" gamma) n]))

(charts/variogram emp {:x "lag $h$ (m)" :y "semivariance $\\hat\\gamma(h)$" :title "Empirical variogram of log zinc"})

(book/examples
 (vgram/bounding-box-diagonal dist/euclidean xss)
 (count (vgram/empirical xss log-zinc {:bins 10}))
 (first (vgram/empirical xss log-zinc {:cutoff 1000.0})))

;; #### The options

;; Each option in its own facet with its own lag axis:
;;
;; * `:bins` and `:cutoff` change the resolution and the reach,
;; * `:diagonal-den` sets the default cutoff as a fraction of the diagonal,
;; * `:distance` replaces the Euclidean distance of the pairs ([Distances](utilities.distance.html)),
;; * `:quantile` sets the level of the `:quantile` estimator.

(charts/variogram-panels [[":bins 30" (vgram/empirical xss log-zinc {:bins 30})]
                          [":cutoff 3000" (vgram/empirical xss log-zinc {:cutoff 3000.0})]
                          [":diagonal-den 6" (vgram/empirical xss log-zinc {:diagonal-den 6.0})]
                          [":distance manhattan" (vgram/empirical xss log-zinc {:distance dist/manhattan})]
                          [":quantile 0.5" (vgram/empirical xss log-zinc {:estimator :quantile :quantile 0.5})]
                          [":quantile 0.9" (vgram/empirical xss log-zinc {:estimator :quantile :quantile 0.9})]]
                         {:x "lag $h$ (m)" :y "$\\hat\\gamma(h)$" :title "Empirical variograms of log zinc by option"})

;; ## Models

(book/defined-functions "Models" [["Hard sill" '[spherical circular linear cubic pentaspherical tpower]]
                                  ["Asymptotic sill" '[exponential gaussian expower cauchy rational hole]]
                                  ["Unbounded" '[power]]
                                  ["Shape order" '[matern ->matern bessel ->bessel hyperspherical ->hyperspherical
                                                   superspherical ->superspherical tplstable ->tplstable]]])

;; A model is a valid variogram in closed form, so kriging can use it at any lag. The shape near 0 decides the
;; smoothness of the map: linear (spherical, exponential) gives a rough surface, parabolic (gaussian) a smooth one.
;;
;; * `(model params)` (e.g. `(spherical {:nugget c0 :psill c :range a})`) returns $\gamma$ as a function of the lag.
;; * `(->model order)` (e.g. `(->matern 2.5)`) returns the constructor of a shape-order model with the order fixed.
;;
;; Every model has the nugget $c_0$, the partial sill $c$ and the range $a$, and $\gamma(0) = 0$. The formulas below
;; are for $h > 0$, with the scaled lag $u = h/a$.
;;
;; #### Hard sill
;;
;; These reach the sill $c_0 + c$ at $h = a$ and stay there; the formulas hold for $0 < h \le a$.
;;
;; `spherical`:
;;
;; $$\gamma(h) = c_0 + c\left(\tfrac{3}{2}u - \tfrac{1}{2}u^3\right)$$
;;
;; `circular`:
;;
;; $$\gamma(h) = c_0 + c\,\frac{2}{\pi}\left(u\sqrt{1 - u^2} + \arcsin u\right)$$
;;
;; `linear`:
;;
;; $$\gamma(h) = c_0 + c\,u$$
;;
;; `cubic`:
;;
;; $$\gamma(h) = c_0 + c\left(7u^2 - 8.75u^3 + 3.5u^5 - 0.75u^7\right)$$
;;
;; `pentaspherical`:
;;
;; $$\gamma(h) = c_0 + c\left(1.875u - 1.25u^3 + 0.375u^5\right)$$
;;
;; `tpower` (truncated power, shape $\beta$):
;;
;; $$\gamma(h) = c_0 + c\left(1 - (1 - u)^\beta\right)$$
;;
;; #### Asymptotic sill
;;
;; These approach $c_0 + c$ as $h \to \infty$; $a$ is a scale, not the distance where the sill is reached.
;;
;; `exponential`:
;;
;; $$\gamma(h) = c_0 + c\left(1 - e^{-u}\right)$$
;;
;; `gaussian`:
;;
;; $$\gamma(h) = c_0 + c\left(1 - e^{-u^2}\right)$$
;;
;; `expower` (exponential power, stable, $0 < \beta \le 2$):
;;
;; $$\gamma(h) = c_0 + c\left(1 - e^{-u^\beta}\right)$$
;;
;; `cauchy` (generalised Cauchy):
;;
;; $$\gamma(h) = c_0 + c\left(1 - (1 + u^2)^{-\beta}\right)$$
;;
;; `rational` (rational quadratic):
;;
;; $$\gamma(h) = c_0 + c\left(1 - \left(1 + u^2/\beta\right)^{-\beta}\right)$$
;;
;; `hole` (hole effect, oscillates around the sill), with $\operatorname{sinc} t = \sin(\pi t)/(\pi t)$:
;;
;; $$\gamma(h) = c_0 + c\left(1 - \operatorname{sinc} u\right)$$
;;
;; #### Unbounded
;;
;; `power` grows without a sill, $0 < \beta \le 2$:
;;
;; $$\gamma(h) = c_0 + c\,u^\beta$$
;;
;; #### Shape order
;;
;; A family member chosen by `:order` $\nu$ (`:H` for `tplstable`).
;;
;; `matern` (smoothness $\nu$, $K_\nu$ the modified Bessel function of the second kind; $\nu = 1/2$ is `exponential`):
;;
;; $$\gamma(h) = c_0 + c\left(1 - \frac{2^{1-\nu}}{\Gamma(\nu)} \left(\sqrt{2\nu}\,u\right)^\nu K_\nu\!\left(\sqrt{2\nu}\,u\right)\right)$$
;;
;; `bessel` ($J_\nu$ the Bessel function of the first kind, oscillates around the sill):
;;
;; $$\gamma(h) = c_0 + c\left(1 - \Gamma(\nu + 1) \left(\frac{2}{u}\right)^\nu J_\nu(u)\right)$$
;;
;; `superspherical` (order $\nu$; 0 is `linear`, 1/2 `circular`, 1 `spherical`), for $u \le 1$, the sill beyond:
;;
;; $$\gamma(h) = c_0 + c\,\frac{u\;{}_2F_1\!\left(\tfrac12, -\nu; \tfrac32; u^2\right)}{{}_2F_1\!\left(\tfrac12, -\nu; \tfrac32; 1\right)}$$
;;
;; `hyperspherical` (sphere dimension $m$): the same with $-\nu$ replaced by $d = -(m - 1)/2$.
;;
;; `tplstable` (truncated power law stable, Hurst exponent $H$, $E_n$ the generalised exponential integral):
;;
;; $$\gamma(h) = c_0 + c\left(1 - H_a\,E_{1 + H_a}\!\left(u^\beta\right)\right), \qquad H_a = \frac{2H}{\beta}$$

(book/parameters [{:name "`:nugget`" :meaning "the nugget $c_0$, the jump at $0^+$" :values "non-negative"}
                  {:name "`:psill`" :meaning "the partial sill $c$" :values "non-negative"}
                  {:name "`:range`" :meaning "the range $a$" :values "positive"}
                  {:name "`:beta`" :meaning "the shape exponent of `power`, `expower`, `cauchy`, `rational`, `tpower`, `tplstable`" :values "positive, model-specific bounds"}
                  {:name "`:order`, `order`" :meaning "the order of `matern`, `bessel`, `hyperspherical`, `superspherical`" :values "positive, default 1 (`hyperspherical` 2)"}
                  {:name "`:H`, `H`" :meaning "the Hurst exponent of `tplstable`" :values "`(0, 1]`, default 0.5"}])

(def model-params {:nugget 0.1 :psill 1.0 :range 1.0 :beta 1.5})

(charts/arrange [(charts/functions (vec (for [[l f] [["spherical" vgram/spherical] ["circular" vgram/circular]
                                                     ["linear" vgram/linear] ["cubic" vgram/cubic]
                                                     ["pentaspherical" vgram/pentaspherical] ["tpower" vgram/tpower]]]
                                          [l (f model-params)]))
                                   {:domain [0 2] :title "hard sill" :x "lag $h$" :y "$\\gamma(h)$"})
                 (charts/functions (vec (for [[l f] [["exponential" vgram/exponential] ["gaussian" vgram/gaussian]
                                                     ["expower" vgram/expower] ["cauchy" vgram/cauchy]
                                                     ["rational" vgram/rational] ["hole" vgram/hole]]]
                                          [l (f model-params)]))
                                   {:domain [0 6] :title "asymptotic sill" :x "lag $h$" :y "$\\gamma(h)$"})
                 (charts/functions (vec (for [o [0.5 1.5 2.5]] [(str "matern " o) (vgram/matern (assoc model-params :order o))]))
                                   {:domain [0 4] :title "matern" :x "lag $h$" :y "$\\gamma(h)$"})
                 (charts/functions [["power" (vgram/power model-params)]
                                    ["bessel" (vgram/bessel model-params)]
                                    ["hyperspherical" (vgram/hyperspherical model-params)]
                                    ["superspherical" (vgram/superspherical model-params)]
                                    ["tplstable" (vgram/tplstable model-params)]]
                                   {:domain [0 4] :y-domain [0 2] :title "other families" :x "lag $h$" :y "$\\gamma(h)$"})]
                {:columns 2 :title "Variogram models, nugget 0.1, partial sill 1, range 1"})

(book/examples
 ((vgram/spherical {:nugget 0.1 :psill 1.0 :range 2.0}) 0.0)
 ((vgram/spherical {:nugget 0.1 :psill 1.0 :range 2.0}) 1.0)
 ((vgram/spherical {:nugget 0.1 :psill 1.0 :range 2.0}) 5.0)
 (((vgram/->matern 2.5) {:nugget 0.0 :psill 1.0 :range 1.0}) 1.0)
 ((vgram/matern {:nugget 0.0 :psill 1.0 :range 1.0 :order 2.5}) 1.0))

(book/warning "The range of `exponential`"
              "The `:range` of `exponential` (and of the other asymptotic models) is a scale, the gstat convention: the structured part reaches 95% of the sill at about `3 * range`. Compare fitted ranges of different models with this in mind.")

;; ## Fitting

(book/defined-functions "Fitting" '[fit fit-params])

;; Fitting turns the bins into a model kriging can use. It minimises a weighted loss over the bins $k$ (L-BFGS-B from
;; several starting points):
;;
;; $$\sum_k w_k\,\ell\big(\hat\gamma(h_k), \gamma(h_k)\big)$$
;;
;; * `(fit-params empirical-variogram semivariogram-model)` and `(fit-params empirical-variogram semivariogram-model params)` return a map:
;;   * `:semivariogram`: the fitted model, a function of the lag,
;;   * `:params`: the fitted `:nugget`, `:psill`, `:range` (and `:beta`),
;;   * `:weights`: the weights $w_k$ used,
;;   * `:loss`: the minimised loss,
;;   * `:semivariogram-creator`: the model constructor.
;; * `(fit empirical-variogram semivariogram-model)` and `(fit empirical-variogram semivariogram-model params)` return only the fitted model.
;;
;; #### Weights: which lags matter
;;
;; Kriging uses mostly the short lags, so weights that favour them often krige better than the equal or pair-count
;; weights, which favour the many pairs at long lags. The values of `:weights`:
;;
;; * `:n` (default): bins with more pairs count more,
;; * `nil`: every bin counts the same,
;; * `:nh`: short lags count more,
;; * `:nhh`: short lags count much more,
;; * `:nh+`, `:nhh+`: the same with the scaled lag $h_+$, milder and free of the units of $h$,
;; * `:nexp`: the shortest lags count less,
;; * `:nsqrt`: short lags count slightly more,
;; * `:ngg` (Cressie): equal relative errors, the model's $\gamma$ recomputed during the fit,
;; * `:ngg2`: the same with the empirical $\hat\gamma$ in the numerator,
;; * a sequence (one weight per bin) or a function of $h$ (the weight is $N$ divided by it).
;;
;; With $N$ the pairs of a bin, $h$ its lag and $h_+ = (h + 1)/(h_{\max} + 1)$:
;;
;; $$w_k = \begin{cases} N & \texttt{:n} \\ 1 & \texttt{nil} \\ N/h & \texttt{:nh} \\ N/h^2 & \texttt{:nhh} \\ N/h_+ & \texttt{:nh+} \\ N/h_+^2 & \texttt{:nhh+} \\ N e^{-1/h_+} & \texttt{:nexp} \\ N/\sqrt{h_+} & \texttt{:nsqrt} \\ N/\gamma(h)^2 & \texttt{:ngg} \\ N\hat\gamma(h)/\gamma(h)^3 & \texttt{:ngg2} \end{cases}$$
;;
;; #### Estimation: the loss of a bin
;;
;; The loss decides how far an outlying bin pulls the fit. The values of `:estimation`:
;;
;; * `:sq` (default): least squares, a far bin pulls hard,
;; * `:abs`: least absolute deviations,
;; * `:soft`: soft L1 (pseudo-Huber), squares near 0, absolute values far,
;; * `:huber`: squares up to 1, absolute values beyond,
;; * `:cauchy`: grows logarithmically, far bins have little influence,
;; * `:atan`: bounded, far bins have almost none.
;;
;; For the difference $r = \hat\gamma(h_k) - \gamma(h_k)$:
;;
;; $$\ell(r) = \begin{cases} r^2 & \texttt{:sq} \\ |r| & \texttt{:abs} \\ 2\left(\sqrt{1 + r^2} - 1\right) & \texttt{:soft} \\ r^2 \text{ for } |r| \le 1, \quad 2|r| - 1 \text{ beyond} & \texttt{:huber} \\ \log\left(1 + r^2\right) & \texttt{:cauchy} \\ \arctan\left(r^2\right) & \texttt{:atan} \end{cases}$$
;;
;; The robust losses differ from the squares only for $|r|$ near 1 and above, in the units of $\gamma$: on a variogram
;; with a sill well below 1 they fit almost as the squares do.

(book/parameters [{:name "`empirical-variogram`" :meaning "the bins `{:h :gamma :n}`" :values "the result of `empirical`"}
                  {:name "`semivariogram-model`" :meaning "the model" :values "a model keyword (`:spherical`, `:matern`, ...) or an RBF kernel (wrapped by `rbf->variogram`)"}
                  {:name "`:estimation`" :meaning "the loss $\\ell$ of a bin, see [Estimation](#estimation-the-loss-of-a-bin) above" :values "`:sq` (default), `:abs`, `:soft`, `:huber`, `:cauchy`, `:atan`"}
                  {:name "`:weights`" :meaning "the weights $w_k$ of the bins, see [Weights](#weights-which-lags-matter) above" :values "`:n` (default), `nil`, `:nh`, `:nhh`, `:nh+`, `:nhh+`, `:nexp`, `:nsqrt`, `:ngg`, `:ngg2`, a sequence or a function of $h$"}
                  {:name "`:defaults`" :meaning "parameters fixed at the given values" :values "a map of `:nugget`, `:psill`, `:range`, `:beta`"}
                  {:name "`:parameter`" :meaning "the order (`:H` of `tplstable`) of a shape-order model" :values "positive"}
                  {:name "`:bounds`" :meaning "the search bounds" :values "a map of `[lo hi]` per parameter, default: nugget up to 5 times the smallest gamma, psill up to 5 times the largest, range up to the largest lag"}
                  {:name "`:rng`" :meaning "the generator of the starting points" :values "seed it to reproduce the fit"}
                  {:name "`:N`" :meaning "the number of starting points" :values "default 100, more for wide bounds"}])

;; Fit four models to the empirical variogram of log zinc:

(def fits (into {} (for [model [:spherical :exponential :gaussian :matern]]
                     [model (vgram/fit-params emp model {:rng (r/rng :mersenne 1)})])))

(charts/variogram emp {:x "lag $h$ (m)" :y "semivariance $\\hat\\gamma(h)$" :title "Models fitted to the variogram of log zinc"
                       :models (vec (for [[model r] fits] [(name model) (:semivariogram r)]))})

(book/table ["model" "nugget" "psill" "range (m)" "loss"]
            (for [[model {:keys [params loss]}] fits]
              [(name model) (format "%.4f" (:nugget params)) (format "%.4f" (:psill params))
               (format "%.1f" (:range params)) (format "%.3f" loss)]))

;; #### The options

;; Each option against the default (the spherical model):
;;
;; * `:weights`: `:n` weights the bins by their pairs, `nil` equally, `:nhh` favours the short lags,
;; * `:estimation`: a robust loss (`:cauchy`); the differences of this variogram are far below 1, so the fit is close to the default one,
;; * `:defaults`: a fixed nugget,
;; * `:bounds`: a range capped at 500 m, which binds.

(def option-fits
  [["default" (vgram/fit-params emp :spherical {:rng (r/rng :mersenne 1)})]
   [":weights nil" (vgram/fit-params emp :spherical {:weights nil :rng (r/rng :mersenne 1)})]
   [":weights :nhh" (vgram/fit-params emp :spherical {:weights :nhh :rng (r/rng :mersenne 1)})]
   [":estimation :cauchy" (vgram/fit-params emp :spherical {:estimation :cauchy :rng (r/rng :mersenne 1)})]
   [":defaults nugget 0" (vgram/fit-params emp :spherical {:defaults {:nugget 0.0} :rng (r/rng :mersenne 1)})]
   [":bounds range up to 500" (vgram/fit-params emp :spherical {:bounds {:range [1.0 500.0]} :rng (r/rng :mersenne 1)})]])

(charts/variogram emp {:x "lag $h$ (m)" :y "semivariance $\\hat\\gamma(h)$" :title "Spherical fits by option"
                       :models (mapv (fn [[label r]] [label (:semivariogram r)]) option-fits)})

(book/table ["options" "nugget" "psill" "range (m)"]
            (for [[label {:keys [params]}] option-fits]
              [label (format "%.4f" (:nugget params)) (format "%.4f" (:psill params)) (format "%.1f" (:range params))]))

;; `:parameter` sets the smoothness order of `matern`:

(charts/variogram emp {:x "lag $h$ (m)" :y "semivariance $\\hat\\gamma(h)$" :title "Matern fits by :parameter"
                       :models (vec (for [order [0.5 1.5 2.5]]
                                      [(str "matern, :parameter " order)
                                       (vgram/fit emp :matern {:parameter order :rng (r/rng :mersenne 1)})]))})

(book/examples
 (:params (vgram/fit-params emp :spherical {:defaults {:nugget 0.05} :rng (r/rng :mersenne 1)}))
 ((vgram/fit emp :spherical {:rng (r/rng :mersenne 1)}) 500.0)
 (:loss (vgram/fit-params emp :spherical {:N 20 :rng (r/rng :mersenne 1)})))

(book/warning "Bounds bind"
              "A fitted parameter at its search bound (e.g. a range at the largest lag) means the model doesn't fit the data well; widen `:bounds` or choose another model.")

;; ## Conversions

(book/defined-functions "Conversions" '[rbf->variogram variogram->covariance])

;; Use these to build a variogram from a kernel and a covariance from a variogram (simple kriging, Gaussian processes).
;;
;; * `(rbf->variogram kernel)` turns an RBF kernel $\varphi$ with $\varphi(0) = 1$, decaying to 0, into a model constructor.
;; * `(variogram->covariance semivariogram sill)` turns a model into a covariance function.
;;
;; The variogram of a kernel and the covariance of a variogram with the total sill $\sigma^2 = c_0 + c$:
;;
;; $$\gamma(h) = c_0 + c\,\big(1 - \varphi(h/a)\big)$$
;;
;; $$C(h) = \sigma^2 - \gamma(h)$$

(book/parameters [{:name "`kernel`" :meaning "the RBF kernel $\\varphi$" :values "a function of a double, `1.0` at 0, decaying to 0 (`fastmath.kernel/rbf`)"}
                  {:name "`semivariogram`" :meaning "the model $\\gamma$" :values "a function of the lag, 0 at 0"}
                  {:name "`sill`" :meaning "the total sill $\\sigma^2$" :values "finite, non-negative"}])

(def wendland ((vgram/rbf->variogram (k/rbf :wendland {:s 2 :k 1})) {:nugget 0.0 :psill 1.0 :range 1.0}))

(charts/functions [["wendland variogram" wendland]
                   ["its covariance" (vgram/variogram->covariance wendland 1.0)]]
                  {:domain [0 1.5] :x "lag $h$" :y "$\\gamma(h)$, $C(h)$" :title "A Wendland kernel as a variogram and its covariance"})

(book/examples
 ((vgram/variogram->covariance (vgram/spherical {:nugget 0.1 :psill 1.0 :range 2.0}) 1.1) 1.0)
 (((vgram/rbf->variogram (k/rbf :gaussian)) {:nugget 0.0 :psill 1.0 :range 2.0}) 1.0)
 ((vgram/gaussian {:nugget 0.0 :psill 1.0 :range 2.0}) 1.0))

;; ## Kriging

(book/defined-functions "Kriging" '[interp/kriging])

;; Kriging gives the best linear unbiased estimate of the value at $x$ from the data, with its standard deviation. The
;; estimate is a weighted sum of the data, $\hat z(x) = \sum_i \lambda_i z_i$, with the weights solving the system of
;; the variogram $\gamma_{ij} = \gamma(d(x_i, x_j))$, $\gamma_{i0} = \gamma(d(x_i, x))$ and the drift functions $p_k$:
;;
;; $$\sum_j \lambda_j \gamma_{ij} + \sum_k \mu_k p_k(x_i) = \gamma_{i0}, \qquad \sum_j \lambda_j p_k(x_j) = p_k(x)$$
;;
;; The kriging variance is zero at a node:
;;
;; $$\sigma^2(x) = \sum_i \lambda_i \gamma_{i0} + \sum_k \mu_k p_k(x)$$
;;
;; * `(kriging xss ys variogram)` and `(kriging xss ys variogram opts)` return the function $f$:
;;   * `(f x)` returns $\hat z(x)$,
;;   * `(f x true)` returns `[value sd]` with $\mathrm{sd} = \sigma(x)$.
;; * `(kriging xss ys)` fits a gaussian model to the data itself.
;;
;; The variants, by the options:
;;
;; * **ordinary** (default): the drift is an unknown constant, the mean is estimated locally,
;; * **universal** (`:polynomial-terms`): the drift is a combination of the given functions, e.g. a trend in the coordinates,
;; * **simple** (`:mean` with `:sill`): the mean is known, no drift; the system uses the covariance $C(h) = \text{sill} - \gamma(h)$,
;; * **with measurement error** (`:error`): the data is smoothed, the value at a node is no longer the data,
;; * **without drift** (`:polynomial-terms nil`): the plain variogram system, rarely wanted, no `sd`.

(book/parameters [{:name "`xss`" :meaning "the points $x_i$" :values "numbers (1D) or sequences of coordinates"}
                  {:name "`ys`" :meaning "the values $z_i$" :values "numbers, as many as `xss`"}
                  {:name "`variogram`" :meaning "the model $\\gamma$" :values "a function of the lag; `nil` or missing fits a gaussian model to the data"}
                  {:name "`:polynomial-terms`" :meaning "the drift basis $p_k$" :values "a function of a point returning a sequence, default `(constantly [1.0])` (ordinary), `nil` removes it (no `sd` then)"}
                  {:name "`:mean`" :meaning "the known mean of the field: simple kriging" :values "a finite number; needs an explicit `variogram` and `:sill`, excludes `:polynomial-terms`"}
                  {:name "`:sill`" :meaning "the total sill $c_0 + c$ of the variogram, the covariance at lag 0" :values "positive, required by `:mean`"}
                  {:name "`:error`" :meaning "the standard deviation of the measurement error" :values "a number or one per point, default 0"}
                  {:name "`:distance`" :meaning "the distance $d$" :values "a function of two points, default Euclidean"}
                  {:name "`:rng`, `:N`" :meaning "the generator and the number of starting points of the default fit" :values "used only when `variogram` is `nil`"}])

;; #### Ordinary kriging of log zinc

;; The full procedure from the data to the map:
;;
;; 1. the empirical variogram of log zinc (classical estimator, default bins),
;; 2. a spherical model fitted to it,
;; 3. the kriging interpolator,
;; 4. the map of the values and of the standard deviation.

(def zinc-emp (vgram/empirical xss log-zinc))

(def zinc-model (vgram/fit-params zinc-emp :spherical {:rng (r/rng :mersenne 1)}))

(:params zinc-model)

(def zinc-kriging (interp/kriging xss log-zinc (:semivariogram zinc-model)))

(def meuse-domain {:x [178500 181600] :y [329600 333700]})

(charts/field zinc-kriging {:domain meuse-domain :points xss :title "Ordinary kriging of log zinc" :value "log zinc"
                            :x "x (m)" :y "y (m)" :width 600 :height 720})

(charts/field (fn [p] (second (zinc-kriging p true))) {:domain meuse-domain :points xss :title "Its kriging standard deviation"
                                                       :value "sd" :x "x (m)" :y "y (m)" :width 600 :height 720})

;; The standard deviation is zero at the points and grows with the distance from them, up to about the square root of
;; the sill away from the data:

[(zinc-kriging (first xss) true) (zinc-kriging [178600 333600] true)
 (Math/sqrt (+ (:nugget (:params zinc-model)) (:psill (:params zinc-model))))]

(book/examples
 (zinc-kriging [179500 331500])
 (zinc-kriging [179500 331500] true)
 (zinc-kriging (first xss) true)
 (first log-zinc))

;; #### Universal kriging

;; A linear trend in the coordinates as the drift:

(def zinc-universal (interp/kriging xss log-zinc (:semivariogram zinc-model) {:polynomial-terms (fn [[x y]] [1.0 x y])}))

(zinc-universal [179500 331500] true)

;; #### Simple kriging

;; With a known mean, here the mean of log zinc, and the sill of the fitted model:

(def zinc-sill (+ (:nugget (:params zinc-model)) (:psill (:params zinc-model))))

(def zinc-simple (interp/kriging xss log-zinc (:semivariogram zinc-model) {:mean (stats/mean log-zinc) :sill zinc-sill}))

(zinc-simple [179500 331500] true)

;; Far from the data simple kriging returns to the known mean, ordinary kriging to a local estimate of it:

[(zinc-simple [170000 320000]) (zinc-kriging [170000 320000]) (stats/mean log-zinc)]

;; #### Measurement error

;; With a measurement error the value at a point is smoothed and the standard deviation no longer vanishes there:

(def zinc-error (interp/kriging xss log-zinc (:semivariogram zinc-model) {:error 0.2}))

(zinc-error (first xss) true)

;; #### Without drift

;; `:polynomial-terms nil` drops the drift and the unbiasedness constraint; the standard deviation is then `NaN`:

(def zinc-no-drift (interp/kriging xss log-zinc (:semivariogram zinc-model) {:polynomial-terms nil}))

(zinc-no-drift [179500 331500] true)

;; #### Another distance

;; `:distance` replaces the Euclidean distance in the kriging system, here the Manhattan distance. A model valid for
;; Euclidean lags is not guaranteed to be valid for another distance: the spherical model with Manhattan lags in 2D
;; gives a kriging system that is not conditionally negative definite, and the map oscillates (see the maps below):

(def zinc-manhattan (interp/kriging xss log-zinc (:semivariogram zinc-model) {:distance dist/manhattan}))

(zinc-manhattan [179500 331500] true)

;; #### The automatic fit

;; Without a variogram `kriging` fits a gaussian model to the empirical variogram of the data. The fitted model is not
;; returned, so do the same steps explicitly to check it: with the same seed the results are equal.

(def auto-kriging (interp/kriging xss log-zinc nil {:rng (r/rng :mersenne 1)}))

(def auto-model (vgram/fit (vgram/empirical xss log-zinc) :gaussian {:rng (r/rng :mersenne 1)}))

[(auto-kriging [179500 331500]) ((interp/kriging xss log-zinc auto-model) [179500 331500])]

(charts/variogram (vgram/empirical xss log-zinc) {:x "lag $h$ (m)" :y "semivariance $\\hat\\gamma(h)$"
                                                  :title "The gaussian model of the automatic fit"
                                                  :models [["gaussian (automatic)" auto-model]]})

;; #### Maps of the variants

;; The values of all variants on one colour scale, clipped to $[4, 7.6]$. The linear drift of universal kriging takes
;; over away from the data (the corners); simple kriging returns to the known mean there; the measurement error smooths
;; the map; the Manhattan distance breaks the model:

(def kriging-variants [["ordinary" zinc-kriging] ["universal [1 x y]" zinc-universal] ["simple" zinc-simple]
                       [":error 0.2" zinc-error] ["no drift" zinc-no-drift] ["manhattan" zinc-manhattan]
                       ["automatic fit" auto-kriging]])

(charts/field-panels kriging-variants {:domain meuse-domain :columns 3 :n 60 :colour-domain [4.0 7.6] :value "log zinc"
                                       :x "x (m)" :y "y (m)" :title "Kriging of log zinc by variant"})

;; The standard deviations, on one colour scale (`NaN` without the drift, so that variant is left out):

(charts/field-panels (for [[label f] kriging-variants :when (not= label "no drift")]
                       [label (fn [p] (second (f p true)))])
                     {:domain meuse-domain :columns 3 :n 60 :colour-domain [0.0 1.0] :value "sd" :width 860
                      :x "x (m)" :y "y (m)" :title "Kriging standard deviation of log zinc by variant"})

;; #### Kriging in 1D

;; The 1D target of [Shared data](interpolation.overview.html#shared-data) with an exponential model. The band of two
;; standard deviations closes at the nodes and opens between them. With a measurement error (`:error`) the result
;; smooths and the band no longer closes:

(def xs-1d data/target-1d-xs)
(def ys-1d (map data/target-1d xs-1d))
(def model-1d (vgram/exponential {:nugget 0.0 :psill 0.5 :range 1.0}))

^:kindly/hide-code
(defn kriging-band
  [f]
  (fn [x] (let [[v sd] (f x true)] [(- v (* 2 sd)) (+ v (* 2 sd))])))

(charts/band-panels (vec (for [[label opts] [["exact" {}] [":error 0.3" {:error 0.3}]]
                               :let [f (interp/kriging xs-1d ys-1d model-1d opts)]]
                           [label f (kriging-band f)]))
                    {:domain [0 7] :truth data/target-1d :points (map vector xs-1d ys-1d) :x "$x$" :y "$y$"
                     :title "Kriging of the 1D target with two standard deviations"})

;; ## Comparison

;; #### Meuse: cross-validation

;; Meuse has no known truth between the samples, so the choices are compared by leave-one-out cross-validation: each
;; of the 155 points is kriged from the other 154 and compared with its value. The procedure:
;;
;; 1. for each choice build a function from the data to a kriging interpolator,
;; 2. leave each point out, krige it from the others, keep the error and the standard deviation,
;; 3. summarise: the RMS error, the mean error (bias), the share of errors within two standard deviations (about 95%
;;    for a well calibrated variance).

(defn cross-validation
  "Leave-one-out errors of `make-kriging` (a function of `[xss ys]` returning a kriging interpolator):
  `{:rmse :mean-error :within-2sd}`."
  [make-kriging xss ys]
  (let [xss (vec xss) ys (vec ys)
        results (for [i (range (count xss))
                      :let [others (fn [v] (vec (concat (subvec v 0 i) (subvec v (inc i)))))
                            f (make-kriging (others xss) (others ys))
                            [v sd] (f (xss i) true)
                            e (- v (ys i))]]
                  [e (<= (Math/abs e) (* 2.0 sd))])]
    {:rmse (Math/sqrt (stats/mean (map #(* (first %) (first %)) results)))
     :mean-error (stats/mean (map first results))
     :within-2sd (/ (count (filter second results)) (double (count results)))}))

;; The choices: the estimator, the model, the fit weights and loss, and the kriging variant. Each fits its model to the
;; empirical variogram of all data; only the kriging leaves the point out.

(defn fitted
  "The fit of `model` to the empirical variogram of log zinc with `empirical-opts`, `fit-opts`."
  [empirical-opts model fit-opts]
  (vgram/fit-params (vgram/empirical xss log-zinc empirical-opts) model (merge {:rng (r/rng :mersenne 1)} fit-opts)))

(def choices
  (let [ordinary (fn [{:keys [semivariogram]}] (fn [xs ys] (interp/kriging xs ys semivariogram)))
        default (fitted {} :spherical {})]
    [["default: classical, spherical, :n, :sq, ordinary" (ordinary default)]
     ["estimator :cressie" (ordinary (fitted {:estimator :cressie} :spherical {}))]
     ["estimator :dowd" (ordinary (fitted {:estimator :dowd} :spherical {}))]
     ["model :exponential" (ordinary (fitted {} :exponential {}))]
     ["model :gaussian" (ordinary (fitted {} :gaussian {}))]
     ["model :matern" (ordinary (fitted {} :matern {}))]
     ["weights :nhh" (ordinary (fitted {} :spherical {:weights :nhh}))]
     ["weights nil" (ordinary (fitted {} :spherical {:weights nil}))]
     ["loss :cauchy" (ordinary (fitted {} :spherical {:estimation :cauchy}))]
     ["universal, drift [1 x y]" (fn [xs ys] (interp/kriging xs ys (:semivariogram default) {:polynomial-terms (fn [[x y]] [1.0 x y])}))]
     ["simple, mean of log zinc" (fn [xs ys] (interp/kriging xs ys (:semivariogram default)
                                                             {:mean (stats/mean log-zinc)
                                                              :sill (+ (:nugget (:params default)) (:psill (:params default)))}))]]))

(def cv-results (vec (for [[label make] choices] [label (cross-validation make xss log-zinc)])))

(book/table ["choice" "RMS error" "mean error" "within 2 sd"]
            (for [[label {:keys [rmse mean-error within-2sd]}] (sort-by (comp :rmse second) cv-results)]
              [label (format "%.4f" rmse) (format "%+.4f" mean-error) (format "%.1f%%" (* 100.0 within-2sd))]))

(def cv-default-rmse (:rmse (second (first cv-results))))

;; The RMS errors differ by a few percent only, so the chart shows each one relative to the default (negative: better):

(charts/value-bars (mapv (fn [[label {:keys [rmse]}]] [label (* 100.0 (- (/ rmse cv-default-rmse) 1.0))]) cv-results)
                   {:x "RMS error relative to the default (%)" :title "Cross-validation RMS error of log zinc by choice"})

;; The share of the errors within two standard deviations, about 95% for a well calibrated variance:

(charts/value-bars (mapv (fn [[label {:keys [within-2sd]}]] [label (* 100.0 within-2sd)]) cv-results)
                   {:x "errors within 2 sd (%)" :title "Cross-validation: calibration of the standard deviation by choice"})

;; The RMS errors of all choices are close on this data. The share of errors within two standard deviations checks the
;; variance: a well calibrated one gives about 95%, a lower share means a too optimistic standard deviation.

;; #### Volcano: a known truth

;; The volcano gives a known truth. Krige the 200 random nodes `(data/volcano-sample)` with models fitted to their
;; empirical variogram, and compare with the full grid `(data/volcano-grid)`:

(def volcano-xss (map (juxt :x :y) (data/volcano-sample)))
(def volcano-heights (map :height (data/volcano-sample)))
(def volcano-emp (vgram/empirical volcano-xss volcano-heights))

(def volcano-models
  (into [] (for [model [:spherical :exponential :gaussian]]
             [(name model) (vgram/fit volcano-emp model {:rng (r/rng :mersenne 1)})])))

(charts/variogram volcano-emp {:x "lag $h$ (m)" :y "semivariance $\\hat\\gamma(h)$ (m²)" :models volcano-models
                               :title "Models fitted to the variogram of the volcano sample"})

(def volcano-krigings (mapv (fn [[label model]] [label (interp/kriging volcano-xss volcano-heights model)]) volcano-models))

(charts/field-panels (for [[label f] volcano-krigings]
                       [label (data/error-grid f (data/volcano-grid) {:x [10 870] :y [10 610]})])
                     {:value "f - v (m)" :diverging? true :colour-domain [-30 30] :x "x (m)" :y "y (m)"
                      :title "Errors of kriging the volcano from 200 nodes"})

;; The errors at the 87 × 61 nodes, and the share of the errors within two kriging standard deviations:

(def volcano-errors (data/error-measures-2d volcano-krigings (data/volcano-grid)))

(charts/error-dots volcano-errors {:title "Errors of kriging the volcano (m)"})

(book/table ["model" "RMS error" "max error" "within 2 sd"]
            (for [[label f] volcano-krigings
                  :let [{:keys [rms max]} (data/grid-errors f (data/volcano-grid))
                        {:keys [xs ys vss]} (data/volcano-grid)
                        checks (for [[x vs] (map vector xs vss) [y v] (map vector ys vs)
                                     :let [[value sd] (f [x y] true)]]
                                 (<= (Math/abs (- value v)) (* 2.0 sd)))]]
              [label (format "%.2f" rms) (format "%.2f" max)
               (format "%.1f%%" (* 100.0 (/ (count (filter true? checks)) (double (count checks)))))]))

;; The model closest to the empirical variogram is not necessarily the best interpolant. The losses of the three fits,
;; to compare with the errors above:

(for [model [:spherical :exponential :gaussian]]
  [model (:loss (vgram/fit-params volcano-emp model {:rng (r/rng :mersenne 1)}))])

;; ## Reference

(reference/reference)
