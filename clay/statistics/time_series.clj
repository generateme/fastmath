^:kindly/hide-code
(ns statistics.time-series
  (:require [fastmath.stats :as s]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats)

;; # Time series {.unnumbered}

;; Values measured one after another often depend on the previous ones: a warm day follows a warm day. This page
;; measures this dependence:
;;
;; * **Autocorrelation**: `acf` and `acf-ci`, the correlation of a series with its own past.
;; * **Partial autocorrelation**: `pacf` and `pacf-ci`, the part of it not explained by the values in between.
;; * **Autocorrelation of residuals**: `durbin-watson`, one number for a quick check of a model.
;; * **Comparison**: the patterns of three kinds of random series.
;; * **Use cases**: a model of the level of Lake Huron, and the period of a noisy signal.

(require '[fastmath.stats :as s]
         '[fastmath.core :as m]
         '[fastmath.random :as r])

;; ## Autocorrelation

(book/defined-functions "Autocorrelation" '[acf acf-ci])

;; The autocorrelation at the lag $k$ is the correlation of the values with the values $k$ steps earlier. It shows how
;; long the past matters, and reveals a trend or a period.
;;
;; With the mean $\bar{x}$ of the whole series of $n$ values:
;;
;; $$r_k = \frac{\sum_{i=1}^{n-k} (x_i - \bar{x})(x_{i+k} - \bar{x})}{\sum_{i=1}^{n} (x_i - \bar{x})^2}$$
;;
;; Even a series of independent values has autocorrelations different from 0 by chance. `acf-ci` adds the limits which
;; they rarely cross:
;;
;; * `:ci`, one limit for every lag, valid when **all** the values are independent:
;;
;; $$c = \frac{z_{1-\alpha/2}}{\sqrt{n}}$$
;;
;; * `:cis`, Bartlett's limits, which grow with the lag. They answer the question "is there anything new at the lag
;;   $k$, when the autocorrelations at the shorter lags are real?":
;;
;; $$c_k = \frac{z_{1-\alpha/2}}{\sqrt{n}} \sqrt{1 + 2 \sum_{j=1}^{k-1} r_j^2}$$
;;
;; The calls:
;;
;; * `(acf data)`, `(acf data lags)` - return a sequence of doubles, one per lag, 1.0 at the lag 0.
;; * `(acf-ci data)`, `(acf-ci data lags)`, `(acf-ci data lags alpha)` - return a map.
;;
;; The returned map of `acf-ci`:
;;
;; * `:acf` - the autocorrelations, as from `acf`;
;; * `:ci` - the limit $c$, a number;
;; * `:cis` - the limits $c_k$, a sequence, 0.0 at the lag 0.
;;
;; Both limits are half-widths around 0: an autocorrelation $r_k$ is significant when $|r_k|$ is larger.

(book/parameters [{:name "`data`" :meaning "the series $x_i$ in the order of time, with equal steps" :values "numbers, not all equal"}
                  {:name "`lags`" :meaning "which lags" :values "the largest lag, all from 0 are returned; or a sequence of lags; default $n-1$; every lag below $n$"}
                  {:name "`alpha`" :meaning "the probability of crossing the limit by chance" :values "between 0 and 1, default 0.05"}])

;; The level of Lake Huron in 98 years:

(def huron (data/dataset :LakeHuron))

(data/data-table huron)

(data/source-note :LakeHuron)

(def level (map :level huron))

(charts/series [["level" (map (juxt :year :level) huron)]] {:title "Level of Lake Huron" :x "year" :y "level (feet)"})

(def level-acf (s/acf-ci level 20))

(select-keys (s/acf-ci level 3) [:acf :ci :cis])

(charts/stems (:acf level-acf) {:limits (:cis level-acf) :title "Autocorrelation of the level, Bartlett's limits" :x "lag (years)" :y "r"})

;; A year is similar to the previous one, and the similarity fades over the years. The dashed lines are $\pm c_k$. The
;; lags significant by these limits, and by the simpler limit $c$:

(defn significant-lags [limits]
  (filter (fn [k] (> (abs (nth (:acf level-acf) k)) (nth limits k))) (range 1 21)))

[(significant-lags (:cis level-acf)) (significant-lags (repeat (:ci level-acf)))]

;; The lags 4 to 9 can be an echo of the first three, so Bartlett's limits don't count them.

(book/warning "Many lags, some false alarms"
              "Each lag crosses the limit by chance with the probability `alpha`. Among 20 lags of independent values one is expected outside. Look for a pattern, not for a single lag.")

(book/examples
 (s/acf [1 2 3 4 5])
 (s/acf [1 2 3 4 5] 2)
 (s/acf [1 2 3 4 5] [1 3])
 (s/acf [1 -1 1 -1] 2)
 (:ci (s/acf-ci [1 2 3 4 5]))
 (:ci (s/acf-ci [1 2 3 4 5] 2 0.1))
 (:cis (s/acf-ci [1 2 3 4 5] [1 3]))
 (s/acf [1 1 1] 1))

;; ## Partial autocorrelation

(book/defined-functions "Partial autocorrelation" '[pacf pacf-ci])

;; When every value depends on the previous one, it also correlates with the one before that, because the dependence is
;; passed on. The partial autocorrelation at the lag $k$ removes this effect: it is the correlation of $x_i$ and
;; $x_{i-k}$ left after the values between them are accounted for. Its last significant lag suggests how many previous
;; values an autoregressive model needs.
;;
;; It is the last coefficient $\varphi_{kk}$ of the best prediction from $k$ previous values:
;;
;; $$x_i - \bar{x} = \varphi_{k1} (x_{i-1} - \bar{x}) + \dots + \varphi_{kk} (x_{i-k} - \bar{x})$$
;;
;; computed from the autocorrelations by the Durbin-Levinson recursion:
;;
;; $$\varphi_{kk} = \frac{r_k - \sum_{j=1}^{k-1} \varphi_{k-1,j}\, r_{k-j}}{1 - \sum_{j=1}^{k-1} \varphi_{k-1,j}\, r_j}, \quad \varphi_{kj} = \varphi_{k-1,j} - \varphi_{kk}\, \varphi_{k-1,k-j}$$
;;
;; The calls:
;;
;; * `(pacf data)`, `(pacf data lags)` - return a sequence of doubles, one per lag from 0.
;; * `(pacf-ci data)`, `(pacf-ci data lags)`, `(pacf-ci data lags alpha)` - return a map.
;;
;; The returned map of `pacf-ci`:
;;
;; * `:pacf` - the partial autocorrelations, as from `pacf`;
;; * `:ci` - the limit for every lag, the same as `:ci` of `acf-ci`.

(book/parameters [{:name "`data`" :meaning "the series in the order of time, with equal steps" :values "numbers, not all equal"}
                  {:name "`lags`" :meaning "the largest lag" :values "an integer below the size of the series, default the size minus 1; not a sequence"}
                  {:name "`alpha`" :meaning "the probability of crossing the limit by chance" :values "between 0 and 1, default 0.05"}])

(def level-pacf (s/pacf-ci level 20))

(charts/stems (:pacf level-pacf) {:rules [(:ci level-pacf) (- (:ci level-pacf))] :title "Partial autocorrelation of the level" :x "lag (years)" :y "φ"})

(take 4 (:pacf level-pacf))

;; Only the first two lags are clearly outside: two previous years are enough to describe the next one.

(book/warning "The lag 0"
              "`pacf` returns 0.0 at the lag 0, R omits this lag and `statsmodels` of Python returns 1.0.")

(book/examples
 (s/pacf [1 3 2 5 4 6 5 8])
 (s/pacf [1 3 2 5 4 6 5 8] 2)
 (:ci (s/pacf-ci [1 3 2 5 4 6 5 8]))
 (:pacf (s/pacf-ci [1 3 2 5 4 6 5 8] 2))
 (:ci (s/pacf-ci [1 3 2 5 4 6 5 8] 2 0.01)))

;; ## Autocorrelation of residuals

(book/defined-functions "Autocorrelation of residuals" '[durbin-watson])

;; The errors of a good model are independent. `durbin-watson` compares each residual $e_i$ with the previous one:
;;
;; $$d = \frac{\sum_{i=2}^{n} (e_i - e_{i-1})^2}{\sum_{i=1}^{n} e_i^2}$$
;;
;; It is close to $2(1 - r_1)$: 2 means no autocorrelation at the lag 1, 0 a strong positive and 4 a strong negative
;; one.
;;
;; The calls:
;;
;; * `(durbin-watson rs)` - returns a double.

(book/parameters [{:name "`rs`" :meaning "the residuals $e_i$ in the order of time" :values "numbers with the mean 0, not all 0"}])

;; The residuals of a straight line through the level of the lake. Neighbouring years stay on the same side of the
;; line, so the level is not a trend with independent errors:

(def years (map :year huron))

(def trend-slope (/ (s/covariance years level) (s/variance years)))

(def trend-residuals (s/demean (map (fn [year value] (- value (* trend-slope year))) years level)))

(charts/stems trend-residuals {:xs years :title "Residuals of the linear trend" :x "year" :y "residual (feet)"})

[(s/durbin-watson trend-residuals) (* 2.0 (- 1.0 (second (s/acf trend-residuals 1))))]

(book/warning "Residuals, not the data"
              "`durbin-watson` does not subtract the mean. For raw data far from 0 the result is near 0, whatever the order of the values.")

(book/examples
 (s/durbin-watson [1 -1 1 -1 1 -1])
 (s/durbin-watson [1 1 1 -1 -1 -1])
 (s/durbin-watson [1 -1 -1 1 1 -1 -1 1])
 (s/durbin-watson [101 99 101 99]))

;; ## Comparison

;; The two functions together identify the kind of a series. Four hundred values of each of the three basic kinds, with
;; the random part $\varepsilon_i$:
;;
;; * white noise, independent values:
;;
;; $$x_i = \varepsilon_i$$
;;
;; * autoregressive, AR(1), a value remembers the previous **value**:
;;
;; $$x_i = 0.8\, x_{i-1} + \varepsilon_i$$
;;
;; * moving average, MA(1), a value remembers the previous **random part**:
;;
;; $$x_i = \varepsilon_i + 0.8\, \varepsilon_{i-1}$$

(def simulated
  [["white noise" (take 400 (r/white-noise (r/rng :mersenne 3)))]
   ["AR(1)" (take 400 (r/ar 0.8 {:rng (r/rng :mersenne 3)}))]
   ["MA(1)" (take 400 (r/ma 0.8 {:rng (r/rng :mersenne 3)}))]])

(charts/arrange (concat (for [[label series] simulated] (charts/series [[label (map-indexed vector (take 100 series))]] {:markers? false :title label :x "time" :y "x"}))
                        (for [[_ series] simulated :let [{:keys [acf cis]} (s/acf-ci series 15)]] (charts/stems acf {:limits cis :y-domain [-0.5 1.0] :title "acf" :x "lag" :y "r"}))
                        (for [[_ series] simulated :let [{:keys [pacf ci]} (s/pacf-ci series 15)]] (charts/stems pacf {:rules [ci (- ci)] :y-domain [-0.5 1.0] :title "pacf" :x "lag" :y "φ"})))
                {:columns 3 :height 800})

(book/table ["series" "`acf`" "`pacf`"]
            [["white noise" "a few lags outside by chance" "a few lags outside by chance"]
             ["AR(p)" "fades slowly" "ends after the lag p"]
             ["MA(q)" "ends after the lag q" "fades, often with alternating signs"]
             ["trend" "stays high for many lags" "one large value at the lag 1"]
             ["period" "waves, high at multiples of the period" "large values up to the period"]])

;; ## Use cases

;; #### A model of the lake level

;; Predict the level of Lake Huron from the previous years:
;;
;; 1. Choose the number of previous years from `pacf`. It ends after the lag 2, so AR(2).
;; 2. Compute the coefficients from the autocorrelations. For AR(2) the Yule-Walker equations have the solution below.
;; 3. Compute the residuals.
;; 4. Check that nothing is left: the residuals should have no autocorrelation.

;; $$\varphi_1 = \frac{r_1 (1 - r_2)}{1 - r_1^2}, \quad \varphi_2 = \frac{r_2 - r_1^2}{1 - r_1^2}$$

;; Step 2:

(def ar-coefficients
  (let [[_ r1 r2] (s/acf level 2)
        d (- 1.0 (* r1 r1))]
    [(/ (* r1 (- 1.0 r2)) d) (/ (- r2 (* r1 r1)) d)]))

ar-coefficients

;; Step 3:

(def ar-residuals
  (let [[phi1 phi2] ar-coefficients]
    (map (fn [[x2 x1 x]] (- x (* phi1 x1) (* phi2 x2))) (partition 3 1 (s/demean level)))))

;; The standard deviation of the errors, in feet, is about half of that of the level itself:

[(s/stddev level) (s/stddev ar-residuals)]

;; Step 4. The Durbin-Watson statistic is close to 2, and all the autocorrelations are inside the limits:

(s/durbin-watson ar-residuals)

(def ar-residuals-acf (s/acf-ci ar-residuals 20))

(charts/stems (:acf ar-residuals-acf) {:limits (:cis ar-residuals-acf) :title "Autocorrelation of the errors of AR(2)" :x "lag (years)" :y "r"})

;; #### The period of a noisy signal

;; Find the period of a sensor signal hidden in noise:
;;
;; 1. Compute the autocorrelation. The noise is independent, so it disappears at every lag except 0, and the period
;;    remains.
;; 2. Find the highest peak after the first negative value, here up to the lag 40.

(def noisy-wave
  (map (fn [i e] (+ (m/sin (/ (* m/TWO_PI i) 24.0)) e))
       (range 480) (r/->seq (r/distribution :normal {:sd 1.2 :rng (r/rng :mersenne 8)}) 480)))

(charts/series [["signal" (map-indexed vector (take 120 noisy-wave))]] {:title "A period of 24 samples under noise" :x "sample" :y "signal"})

;; Step 1:

(def wave-acf (s/acf-ci noisy-wave 80))

(charts/stems (:acf wave-acf) {:limits (:cis wave-acf) :title "Autocorrelation of the noisy signal" :x "lag (samples)" :y "r"})

;; Step 2. One noisy autocorrelation can be the largest by chance, so take the mean of each one and its neighbours:

(let [smooth (map s/mean (partition 3 1 (:acf wave-acf)))
      first-negative (count (take-while pos? smooth))
      candidates (range first-negative 40)]
  (inc (apply max-key (fn [i] (nth smooth i)) candidates)))

;; For long signals and several periods use the spectrum, see [Spectral analysis](signal.spectral.html).

;; ## Reference

(reference/reference)
