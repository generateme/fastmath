^:kindly/hide-code
(ns interpolation.variograms
  (:require [fastmath.interpolation :as interp]
            [fastmath.kernel.variogram :as vgram]
            [fastmath.kernel :as k]
            [fastmath.distance :as dist]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.kernel.variogram 'fastmath.interpolation)

;; # Variograms and kriging {.unnumbered}

;; Kriging interpolates spatial data with weights derived from a semivariogram, which measures how the dissimilarity
;; of values grows with their distance $h$:
;;
;; $$\gamma(h) = \tfrac{1}{2}\,\mathrm{E}\big[(Z(x + h) - Z(x))^2\big]$$
;;
;; `fastmath.kernel.variogram` estimates $\gamma$ from the data (the empirical variogram), provides parametric models
;; and fits them. `fastmath.interpolation/kriging` uses a model to interpolate and gives the kriging standard
;; deviation.

(require '[fastmath.kernel.variogram :as vgram]
         '[fastmath.interpolation :as interp]
         '[fastmath.distance :as dist]
         '[fastmath.random :as r])

;; The topics follow the geostatistical procedure on the Meuse data (heavy metals in the topsoil of a flood plain):
;;
;; 1. look at the data and transform it,
;; 2. compute the empirical variogram,
;; 3. choose an estimator,
;; 4. fit models and compare them,
;; 5. krige a map with its standard deviation,
;; 6. check the result on data with a known truth (the volcano).

;; ## The Meuse data

;; Read the dataset:

(def meuse (data/dataset :meuse))

(data/data-table meuse)

(data/source-note :meuse)

;; Zinc concentrations near the river are high, and the distribution is skewed:

(charts/bubbles (map (juxt :x :y :zinc) meuse) {:value "zinc (ppm)" :x "x (m)" :y "y (m)"})

;; Take the logarithm of zinc, the usual transform for this data, and the coordinates as points:

(def xss (map (juxt :x :y) meuse))
(def log-zinc (map #(Math/log (:zinc %)) meuse))

;; ## Empirical variogram

(book/defined-functions "Empirical variogram" '[empirical bounding-box-diagonal])

;; `empirical` forms all pairs of points, keeps the pairs closer than `:cutoff`, splits them into `:bins` lag bins and
;; estimates $\gamma$ in each bin. The classical estimate over the $N(h)$ pairs of a bin is
;;
;; $$\hat\gamma(h) = \frac{1}{2N(h)} \sum_{(i,j)} (z_i - z_j)^2$$
;;
;; It returns one map `{:h :gamma :n}` per non-empty bin: the mean lag, the estimate and the number of pairs. The
;; default cutoff is a third of the diagonal of the bounding box of the points (`bounding-box-diagonal`).

(book/parameters [{:name "`xs`" :meaning "the points" :values "numbers (1D) or sequences of coordinates"}
                  {:name "`ys`" :meaning "the values $z_i$" :values "finite numbers, as many as `xs`"}
                  {:name "`:bins`" :meaning "the number of lag bins" :values "at least 1, default 15"}
                  {:name "`:cutoff`" :meaning "the largest lag of a pair" :values "default: the bounding box diagonal divided by `:diagonal-den`"}
                  {:name "`:diagonal-den`" :meaning "the divisor of the diagonal for the default cutoff" :values "default 3.0"}
                  {:name "`:estimator`" :meaning "the estimator of a bin" :values "a keyword (see *Estimators*) or a function `(fn [n diffs])`, default `:classical`"}
                  {:name "`:quantile`" :meaning "the level of the `:quantile` estimator" :values "`(0, 1)`, default 0.9"}
                  {:name "`:remove-outliers?`" :meaning "removes outlying values before the pairs are formed" :values "`false` (default), `true` (Tukey's fences), `:mad`"}
                  {:name "`:distance`" :meaning "the distance of points" :values "a function of two points, default Euclidean"}
                  {:name "`dist`" :meaning "`bounding-box-diagonal`: the distance" :values "a function of two points"}])

;; The result is a vector of maps, one per non-empty bin, sorted by the lag:

(book/table ["key" "meaning"]
            [["`:h`" "the mean lag of the pairs of the bin"]
             ["`:gamma`" "the estimate $\\hat\\gamma(h)$ of the bin"]
             ["`:n`" "the number of pairs $N(h)$ of the bin, the default weight of a fit"]])

;; The empirical variogram of log zinc:

(def emp (vgram/empirical xss log-zinc))

(book/table ["h" "gamma" "n"] (for [{:keys [h gamma n]} emp] [(format "%.1f" h) (format "%.4f" gamma) n]))

(charts/variogram emp {:x "lag (m)"})

;; The options of `empirical`, each in its own facet with its own lag axis:
;;
;; * `:bins` and `:cutoff` change the resolution and the reach,
;; * `:diagonal-den` sets the default cutoff as a fraction of the diagonal,
;; * `:distance` replaces the Euclidean distance of the pairs,
;; * `:quantile` sets the level of the `:quantile` estimator.

(charts/variogram-panels [[":bins 30" (vgram/empirical xss log-zinc {:bins 30})]
                          [":cutoff 3000" (vgram/empirical xss log-zinc {:cutoff 3000.0})]
                          [":diagonal-den 6" (vgram/empirical xss log-zinc {:diagonal-den 6.0})]
                          [":distance manhattan" (vgram/empirical xss log-zinc {:distance dist/manhattan})]
                          [":quantile 0.5" (vgram/empirical xss log-zinc {:estimator :quantile :quantile 0.5})]
                          [":quantile 0.9" (vgram/empirical xss log-zinc {:estimator :quantile :quantile 0.9})]]
                         {:x "lag (m)"})

(book/examples
 (vgram/bounding-box-diagonal dist/euclidean xss)
 (count (vgram/empirical xss log-zinc {:bins 10}))
 (first (vgram/empirical xss log-zinc {:cutoff 1000.0})))

;; ## Estimators

(book/defined-functions "Estimators" '[matheron-estimator cressie-estimator dowd-estimator ->quantile-estimator
                                        highly-robust-estimator robust-m-estimator])

;; An estimator takes the number of pairs $N$ of a bin and the differences $d = z_i - z_j$, and returns the variogram
;; $2\hat\gamma$ (`empirical` halves it). The robust ones lower the influence of outlying pairs.
;;
;; * `matheron-estimator` (`:classical`, `:matheron`): $2\hat\gamma = \overline{d^2}$, the mean of the squares.
;; * `cressie-estimator` (`:cressie`): the mean of $|d|^{1/2}$ raised to the 4th power, corrected for bias:
;;
;; $$2\hat\gamma = \frac{\left(\overline{|d|^{1/2}}\right)^4}{0.457 + 0.494/N + 0.045/N^2}$$
;;
;; * `dowd-estimator` (`:dowd`): $2\hat\gamma = 2.1981\,\mathrm{median}(|d|)^2$.
;; * `->quantile-estimator` (`:quantile` with `:quantile p`): the $p$-quantile of $d^2$ divided by the $p$-quantile of
;;   $\chi^2_1$.
;; * `highly-robust-estimator` (`:genton`, `:highly-robust`): $2\hat\gamma = (2.2191\,Q)^2$, $Q$ a low quantile of the
;;   differences $|d_i - d_j|$ of all pairs of differences.
;; * `robust-m-estimator` (`:m-robust`): a biweight M-estimate of the location of $|d|^{1/2}$, raised to the 4th power,
;;   with Cressie's correction.

(book/parameters [{:name "`n`" :meaning "the number of pairs $N$ of the bin" :values "positive integer"}
                  {:name "`diffs`" :meaning "the differences $d$ of the values of the pairs" :values "numbers"}
                  {:name "`p`" :meaning "`->quantile-estimator`: the level" :values "`(0, 1)`"}])

(charts/variogram (vec (for [e [:classical :cressie :dowd :highly-robust :m-robust]]
                         [(name e) (vgram/empirical xss log-zinc {:estimator e})]))
                  {:x "lag (m)"})

(book/examples
 (vgram/matheron-estimator 4 [1.0 -1.0 2.0 0.0])
 (vgram/cressie-estimator 4 [1.0 -1.0 2.0 0.0])
 (vgram/dowd-estimator 4 [1.0 -1.0 2.0 0.0])
 ((vgram/->quantile-estimator 0.5) 4 [1.0 -1.0 2.0 0.0]))

;; ## Outliers

(book/defined-functions "Outliers" '[maybe-remove-outliers remove-outliers-fence remove-outliers-mad])

;; `empirical` with `:remove-outliers?` drops points with outlying values before it forms the pairs. The functions take
;; the points as `[id x y]` triples and their values `ys`:
;;
;; * `remove-outliers-fence` keeps the values within Tukey's fences $[Q_1 - 1.5\,\mathrm{IQR},\ Q_3 + 1.5\,\mathrm{IQR}]$,
;; * `remove-outliers-mad` keeps the values within a multiple of the median absolute deviation from the median,
;; * `maybe-remove-outliers` dispatches on the option: `:mad`, another truthy value (fences) or none.

(book/parameters [{:name "`combined`" :meaning "the points" :values "a sequence of `[id x y]` triples"}
                  {:name "`ys`" :meaning "the values `y` of the triples" :values "numbers"}
                  {:name "`remove-outliers?`" :meaning "the filter" :values "`:mad`, a truthy value (fences), `false` or `nil` (none)"}])

(book/examples
 (vgram/remove-outliers-fence [[0 0 1.0] [1 1 1.2] [2 2 0.9] [3 3 9.0]] [1.0 1.2 0.9 9.0])
 (vgram/maybe-remove-outliers [[0 0 1.0] [1 1 1.2] [2 2 0.9] [3 3 9.0]] [1.0 1.2 0.9 9.0] false)
 (count (vgram/empirical xss (map :zinc meuse) {:remove-outliers? true})))

;; ## Models

(book/defined-functions "Models" [["Hard sill" '[spherical circular linear cubic pentaspherical tpower]]
                                  ["Asymptotic sill" '[exponential gaussian expower cauchy rational hole]]
                                  ["Unbounded" '[power]]
                                  ["Shape order" '[matern ->matern bessel ->bessel hyperspherical ->hyperspherical
                                                   superspherical ->superspherical tplstable ->tplstable]]])

;; A model is built from a map of parameters and returns $\gamma$ as a function of the lag. With the nugget $c_0$, the
;; partial sill $c$ and the range $a$, $\gamma(0) = 0$ and for $h > 0$, e.g.:
;;
;; $$\text{spherical: } \gamma(h) = c_0 + c\left(\tfrac{3}{2}\tfrac{h}{a} - \tfrac{1}{2}\left(\tfrac{h}{a}\right)^3\right) \text{ for } h \le a, \quad c_0 + c \text{ beyond}$$
;;
;; $$\text{exponential: } \gamma(h) = c_0 + c\left(1 - e^{-h/a}\right)$$
;;
;; $$\text{gaussian: } \gamma(h) = c_0 + c\left(1 - e^{-(h/a)^2}\right)$$
;;
;; The families:
;;
;; * hard sill: reach $c_0 + c$ at $h = a$,
;; * asymptotic sill: approach $c_0 + c$, `hole` oscillates around it,
;; * unbounded: `power`, $c_0 + c\,(h/a)^\beta$, $0 < \beta \le 2$,
;; * shape order: a family member chosen by `:order` (`:H` for `tplstable`); `->matern` etc. take the order and return
;;   the constructor.
;;
;; The formula of every model is in its reference entry.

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
                                   {:domain [0 2] :title "hard sill"})
                 (charts/functions (vec (for [[l f] [["exponential" vgram/exponential] ["gaussian" vgram/gaussian]
                                                     ["expower" vgram/expower] ["cauchy" vgram/cauchy]
                                                     ["rational" vgram/rational] ["hole" vgram/hole]]]
                                          [l (f model-params)]))
                                   {:domain [0 6] :title "asymptotic sill"})
                 (charts/functions (vec (for [o [0.5 1.5 2.5]] [(str "matern " o) (vgram/matern (assoc model-params :order o))]))
                                   {:domain [0 4] :title "matern"})
                 (charts/functions [["power" (vgram/power model-params)]
                                    ["bessel" (vgram/bessel model-params)]
                                    ["hyperspherical" (vgram/hyperspherical model-params)]
                                    ["superspherical" (vgram/superspherical model-params)]
                                    ["tplstable" (vgram/tplstable model-params)]]
                                   {:domain [0 4] :y-domain [0 2] :title "other families"})] {:columns 2})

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

;; `fit-params` fits a model to an empirical variogram by weighted least squares (L-BFGS-B from several starting
;; points): it minimises $\sum_k w_k\,\ell\big(\hat\gamma(h_k), \gamma(h_k)\big)$ over the bins $k$, by default with
;; $\ell$ the squared difference and $w_k = N(h_k)$. It returns `:semivariogram` (the fitted model), `:params`,
;; `:weights`, `:loss` and `:semivariogram-creator`. `fit` returns only the fitted model.

(book/parameters [{:name "`empirical-variogram`" :meaning "the bins `{:h :gamma :n}`" :values "the result of `empirical`"}
                  {:name "`semivariogram-model`" :meaning "the model" :values "a model keyword (`:spherical`, `:matern`, ...) or an RBF kernel (wrapped by `rbf->variogram`)"}
                  {:name "`:estimation`" :meaning "the loss $\\ell$" :values "`:sq` (default), `:abs`, `:soft`, `:huber`, `:cauchy`, `:atan`"}
                  {:name "`:weights`" :meaning "the weights $w_k$" :values "`:n` (default), `:nh`, `:nh+`, `:nhh`, `:nhh+`, `:nexp`, `:nsqrt`, `:ngg`, `:ngg2`, `nil` (equal), a sequence or a function of $h$"}
                  {:name "`:defaults`" :meaning "parameters fixed at the given values" :values "a map of `:nugget`, `:psill`, `:range`, `:beta`"}
                  {:name "`:parameter`" :meaning "the order (`:H` of `tplstable`) of a shape-order model" :values "positive"}
                  {:name "`:bounds`" :meaning "the search bounds" :values "a map of `[lo hi]` per parameter, default: nugget up to 5 times the smallest gamma, psill up to 5 times the largest, range up to the largest lag"}
                  {:name "`:rng`" :meaning "the generator of the starting points" :values "seed it to reproduce the fit"}
                  {:name "`:N`" :meaning "the number of starting points" :values "default 100, more for wide bounds"}])

;; Fit four models to the empirical variogram of log zinc:

(def fits (into {} (for [model [:spherical :exponential :gaussian :matern]]
                     [model (vgram/fit-params emp model {:rng (r/rng :mersenne 1)})])))

(charts/variogram emp {:x "lag (m)" :models (vec (for [[model r] fits] [(name model) (:semivariogram r)]))})

(book/table ["model" "nugget" "psill" "range" "loss"]
            (for [[model {:keys [params loss]}] fits]
              [(name model) (format "%.4f" (:nugget params)) (format "%.4f" (:psill params))
               (format "%.1f" (:range params)) (format "%.3f" loss)]))

;; The options of the fit, each against the default (the spherical model):
;;
;; * `:weights` - `:n` weights the bins by their pairs, `nil` equally, `:nhh` favours the short lags,
;; * `:estimation` - a robust loss (`:cauchy`) lowers the influence of outlying bins (this variogram has none: the fit
;;   is the default one),
;; * `:defaults` - a fixed nugget,
;; * `:bounds` - a range capped at 500 m, which binds,
;; * `:parameter` - the smoothness order of `matern`.

(def option-fits
  [["default" (vgram/fit-params emp :spherical {:rng (r/rng :mersenne 1)})]
   [":weights nil" (vgram/fit-params emp :spherical {:weights nil :rng (r/rng :mersenne 1)})]
   [":weights :nhh" (vgram/fit-params emp :spherical {:weights :nhh :rng (r/rng :mersenne 1)})]
   [":estimation :cauchy" (vgram/fit-params emp :spherical {:estimation :cauchy :rng (r/rng :mersenne 1)})]
   [":defaults nugget 0" (vgram/fit-params emp :spherical {:defaults {:nugget 0.0} :rng (r/rng :mersenne 1)})]
   [":bounds range up to 500" (vgram/fit-params emp :spherical {:bounds {:range [1.0 500.0]} :rng (r/rng :mersenne 1)})]])

(charts/variogram emp {:x "lag (m)" :models (mapv (fn [[label r]] [label (:semivariogram r)]) option-fits)})

(book/table ["options" "nugget" "psill" "range"]
            (for [[label {:keys [params]}] option-fits]
              [label (format "%.4f" (:nugget params)) (format "%.4f" (:psill params)) (format "%.1f" (:range params))]))

(charts/variogram emp {:x "lag (m)"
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

;; * `rbf->variogram` turns an RBF kernel $\varphi$ with $\varphi(0) = 1$, decaying to 0, into a model constructor:
;;   $\gamma(h) = c_0 + c\,(1 - \varphi(h/a))$.
;; * `variogram->covariance` turns a model into the covariance $C(h) = \sigma^2 - \gamma(h)$, $\sigma^2$ the total sill
;;   $c_0 + c$.

(book/parameters [{:name "`kernel`" :meaning "the RBF kernel $\\varphi$" :values "a function of a double, `1.0` at 0, decaying to 0 (`fastmath.kernel/rbf`)"}
                  {:name "`semivariogram`" :meaning "the model $\\gamma$" :values "a function of the lag, 0 at 0"}
                  {:name "`sill`" :meaning "the total sill $\\sigma^2$" :values "finite, non-negative"}])

(def wendland ((vgram/rbf->variogram (k/rbf :wendland {:s 2 :k 1})) {:nugget 0.0 :psill 1.0 :range 1.0}))

(charts/functions [["wendland variogram" wendland]
                   ["its covariance" (vgram/variogram->covariance wendland 1.0)]]
                  {:domain [0 1.5] :x "lag $h$"})

(book/examples
 ((vgram/variogram->covariance (vgram/spherical {:nugget 0.1 :psill 1.0 :range 2.0}) 1.1) 1.0)
 (((vgram/rbf->variogram (k/rbf :gaussian)) {:nugget 0.0 :psill 1.0 :range 2.0}) 1.0)
 ((vgram/gaussian {:nugget 0.0 :psill 1.0 :range 2.0}) 1.0))

;; ## Kriging

(book/defined-functions "Kriging" '[interp/kriging])

;; `kriging` estimates the value at $x$ as a weighted sum of the data, $\hat z(x) = \sum_i \lambda_i z_i$, with the
;; weights solving the system of the variogram $\gamma_{ij} = \gamma(d(x_i, x_j))$, $\gamma_{i0} = \gamma(d(x_i, x))$
;; and the drift functions $p_j$ (ordinary kriging: a constant):
;;
;; $$\sum_j \lambda_j \gamma_{ij} + \sum_k \mu_k p_k(x_i) = \gamma_{i0}, \qquad \sum_j \lambda_j p_k(x_j) = p_k(x)$$
;;
;; The kriging variance is $\sigma^2(x) = \sum_i \lambda_i \gamma_{i0} + \sum_k \mu_k p_k(x)$, zero at a node.
;; `(f x)` returns $\hat z(x)$, `(f x true)` returns `[value sd]` with $\mathrm{sd} = \sigma(x)$. A measurement error
;; (`:error`) smooths the data: the value at a node is no longer the data.

(book/parameters [{:name "`xss`" :meaning "the points $x_i$" :values "numbers (1D) or sequences of coordinates"}
                  {:name "`ys`" :meaning "the values $z_i$" :values "numbers, as many as `xss`"}
                  {:name "`variogram`" :meaning "the model $\\gamma$" :values "a function of the lag; `nil` fits a gaussian model to the data"}
                  {:name "`:polynomial-terms`" :meaning "the drift basis $p_k$" :values "a function of a point, default `(constantly [1.0])`, `nil` removes it (no `sd` then)"}
                  {:name "`:error`" :meaning "the standard deviation of the measurement error" :values "a number or one per point, default 0"}
                  {:name "`:distance`" :meaning "the distance $d$" :values "a function of two points, default Euclidean"}
                  {:name "`:rng`, `:N`" :meaning "the generator and the number of starting points of the default fit" :values "used only when `variogram` is `nil`"}])

;; Krige log zinc with the fitted spherical model:

(def spherical-fit (:semivariogram (:spherical fits)))

(def zinc-kriging (interp/kriging xss log-zinc spherical-fit))

(def meuse-domain {:x [178500 181600] :y [329600 333700]})

(charts/field zinc-kriging {:domain meuse-domain :points xss :title "log zinc" :value "log zinc" :width 600 :height 720})

(charts/field (fn [p] (second (zinc-kriging p true))) {:domain meuse-domain :points xss :title "kriging sd" :value "sd"
                                                       :width 600 :height 720})

;; The standard deviation is zero at the points and grows with the distance from them, up to about the square root of
;; the sill away from the data.

(book/examples
 (zinc-kriging [179500 331500])
 (zinc-kriging [179500 331500] true)
 (zinc-kriging (first xss) true)
 ((interp/kriging xss log-zinc spherical-fit {:error 0.2}) (first xss) true)
 (first log-zinc)
 ((interp/kriging xss log-zinc spherical-fit {:polynomial-terms nil}) [179500 331500] true))

;; Universal kriging with a linear drift in the coordinates, and kriging with another distance:

(def zinc-universal (interp/kriging xss log-zinc spherical-fit {:polynomial-terms (fn [[x y]] [1.0 x y])}))

(zinc-universal [179500 331500] true)

((interp/kriging xss log-zinc spherical-fit {:distance dist/manhattan}) [179500 331500] true)

;; Without a variogram `kriging` fits a gaussian model to the empirical variogram of the data. `:rng` and `:N` control
;; that fit; check it before use:

((interp/kriging xss log-zinc nil {:rng (r/rng :mersenne 1)}) [179500 331500] true)

;; ### Kriging in 1D

;; The 1D target of the *Overview* with an exponential model. The band of two standard deviations closes at the nodes and
;; opens between them. With a measurement error (`:error`) the result smooths and the band no longer closes:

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
                    {:domain [0 7] :truth data/target-1d :points (map vector xs-1d ys-1d)})

;; ## Comparison

;; The volcano gives a known truth. Krige the 200 random nodes (see the *Overview*) with models fitted to their
;; empirical variogram, and compare with the full grid:

(def volcano-xss (map (juxt :x :y) @data/volcano-sample))
(def volcano-heights (map :height @data/volcano-sample))
(def volcano-emp (vgram/empirical volcano-xss volcano-heights))

(def volcano-models
  (into [] (for [model [:spherical :exponential :gaussian]]
             [(name model) (vgram/fit volcano-emp model {:rng (r/rng :mersenne 1)})])))

(charts/variogram volcano-emp {:x "lag (m)" :models volcano-models})

(def volcano-krigings (mapv (fn [[label model]] [label (interp/kriging volcano-xss volcano-heights model)]) volcano-models))

(charts/field-panels (for [[label f] volcano-krigings]
                       [label (data/error-grid f @data/volcano-grid {:x [10 870] :y [10 610]})])
                     {:value "f - v (m)" :diverging? true :colour-domain [-30 30]})

;; The errors at the 87 × 61 nodes, and the share of the errors within two kriging standard deviations. The best fit
;; to the empirical variogram (gaussian) is not the best interpolant:

(book/table ["model" "RMS error" "max error" "within 2 sd"]
            (->> (for [[label f] volcano-krigings
                       :let [{:keys [rms max]} (data/grid-errors f @data/volcano-grid)
                             {:keys [xs ys vss]} @data/volcano-grid
                             checks (for [[x vs] (map vector xs vss) [y v] (map vector ys vs)
                                          :let [[value sd] (f [x y] true)]]
                                      (<= (Math/abs (- value v)) (* 2.0 sd)))]]
                   [label rms max (* 100.0 (/ (count (filter true? checks)) (count checks)))])
                 (sort-by second)
                 (map (fn [[label rms mx within]] [label (format "%.2f" rms) (format "%.2f" mx) (format "%.1f%%" within)]))))

;; ## Reference

(reference/reference)
