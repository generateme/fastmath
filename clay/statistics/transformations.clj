^:kindly/hide-code
(ns statistics.transformations
  (:require [fastmath.stats :as s]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.distance :as dist]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats)

;; # Transformations {.unnumbered}

;; A transformation prepares a sample for a method: it makes variables comparable, limits extreme values, or makes a
;; skewed distribution nearly normal. This page covers:
;;
;; * **Scaling**: `standardize`, `robust-standardize`, `demean`, `rescale`, a common centre and unit.
;; * **Trimming and winsorizing**: `trim`, `trim-lower`, `trim-upper`, `winsor`, remove or limit the extreme values.
;; * **Box-Cox transformation**: `box-cox-transformation` and `box-cox-infer-lambda`, powers and the logarithm for
;;   positive data.
;; * **Yeo-Johnson transformation**: `yeo-johnson-transformation` and `yeo-johnson-infer-lambda`, the same for data of
;;   any sign.
;; * **Comparison**: the transformations of one skewed sample against the normal distribution.
;; * **Use cases**: a distance between wines measured in different units, and an interval for a typical concentration.

(require '[fastmath.stats :as s]
         '[fastmath.core :as m]
         '[fastmath.distance :as dist])

;; ## Scaling

(book/defined-functions "Scaling" '[standardize robust-standardize demean rescale])

;; Scaling changes the centre and the unit, not the shape. Use it before a method which adds or compares variables:
;; distances, clustering, regression with a penalty.
;;
;; * `standardize` gives the mean 0 and the standard deviation 1. The results, called z-scores, count standard
;;   deviations from the mean:
;;
;; $$z_i = \frac{x_i - \bar{x}}{s}$$
;;
;; * `robust-standardize` uses the median and the median absolute deviation, or the distance of two quantiles, so
;;   outliers do not change the scale of the other values:
;;
;; $$z_i = \frac{x_i - \text{median}(x)}{\text{MAD}}, \quad z_i = \frac{x_i - \text{median}(x)}{Q(1-q) - Q(q)}$$
;;
;; * `demean` only subtracts the mean.
;; * `rescale` maps the range of the sample to $[a, b]$:
;;
;; $$y_i = a + (b - a)\, \frac{x_i - \min x}{\max x - \min x}$$
;;
;; The calls, all return a sequence:
;;
;; * `(standardize vs)` - z-scores.
;; * `(robust-standardize vs)`, `(robust-standardize vs q)` - robust z-scores by MAD or by quantiles.
;; * `(demean vs)` - distances from the mean.
;; * `(rescale vs)`, `(rescale vs low high)` - values between 0 and 1, or `low` and `high`.

(book/parameters [{:name "`vs`" :meaning "the sample" :values "numbers"}
                  {:name "`q`" :meaning "the lower quantile of the scale" :values "between 0 and 0.5; 0.25 is the interquartile range"}
                  {:name "`low`, `high`" :meaning "the new range $[a, b]$" :values "numbers, default 0 and 1; `low` may be larger, which reverses the order"}])

;; Seven values, the last of them an outlier, scaled in five ways:

(def with-outlier [2 3 4 5 6 7 40])

(def scaled [["standardize" (s/standardize with-outlier)]
             ["robust-standardize" (s/robust-standardize with-outlier)]
             ["robust-standardize, q = 0.25" (s/robust-standardize with-outlier 0.25)]
             ["demean" (s/demean with-outlier)]
             ["rescale" (s/rescale with-outlier)]])

(book/table (into ["function"] (map str with-outlier))
            (for [[label values] scaled] (into [(str "`" label "`")] (map (fn [x] (format "%.2f" x)) values))))

;; `standardize` and `rescale` squeeze the first six values together, because the outlier determines the scale. After
;; `robust-standardize` they keep their distances, and the outlier stands out: its robust z-score is 17.5, the
;; ordinary one only 2.25.

(book/warning "No spread, no scale"
              (str "Equal values have the standard deviation 0, so `standardize` returns `NaN`. "
                   "`robust-standardize` does it also when more than half of the values are equal, because MAD is then 0. `rescale` returns `low`."))

(book/examples
 (s/standardize [1 2 3])
 (s/robust-standardize [1 2 3 4 100])
 (s/demean [1 2 6])
 (s/rescale [1 2 5])
 (s/rescale [1 2 5] -1 1)
 (s/rescale [1 2 5] 1 0)
 (s/robust-standardize [1 1 1 2])
 (s/rescale [2 2]))

;; ## Trimming and winsorizing

(book/defined-functions "Trimming and winsorizing" '[trim trim-lower trim-upper winsor])

;; Both limit the influence of the extreme values on a mean or a variance. `trim` removes them, `winsor` replaces them
;; by the nearest allowed value and keeps the size of the sample. The mean of a trimmed sample, the trimmed mean, lies
;; between the mean and the median in its behaviour.
;;
;; The limits are the quantiles $Q(q)$ and $Q(1-q)$. Trimming keeps $x_i$ when
;;
;; $$Q(q) \le x_i \le Q(1-q)$$
;;
;; and winsorizing gives
;;
;; $$y_i = \min\left(\max\left(x_i, Q(q)\right), Q(1-q)\right)$$
;;
;; The calls, all return a sequence:
;;
;; * `(trim vs)`, `(trim vs quantile)`, `(trim vs quantile estimation-strategy)` - remove the share $q$ on both sides.
;; * `(trim vs low high nan)` - keep the values between two given limits.
;; * `(trim-lower vs)`, `(trim-lower vs quantile)`, `(trim-lower vs quantile estimation-strategy)` - remove the
;;   smallest values only.
;; * `(trim-upper vs)`, `(trim-upper vs quantile)`, `(trim-upper vs quantile estimation-strategy)` - remove the
;;   largest values only.
;; * `(winsor vs)`, `(winsor vs quantile)`, `(winsor vs quantile estimation-strategy)` - limit both sides.
;; * `(winsor vs low high nan)` - limit to two given values.

(book/parameters [{:name "`vs`" :meaning "the sample" :values "numbers; `NaN` is replaced by the median, or by `nan`"}
                  {:name "`quantile`" :meaning "the share $q$ of the values on each side" :values "between 0 and 0.5, default 0.2"}
                  {:name "`estimation-strategy`" :meaning "the definition of the quantiles"
                   :values (str "`:legacy` (default) or `:r1` to `:r9`, see " (book/see "statistics/location_spread.clj" "Quantiles"))}
                  {:name "`low`, `high`" :meaning "the limits instead of quantiles" :values "numbers, in any order"}
                  {:name "`nan`" :meaning "the replacement of `NaN`, when the limits are given" :values "a number"}])

;; The residual sugar of 4898 white wines has a long right tail, with one wine far away:

(def wines (data/dataset :winequality))

(data/data-table wines)

(data/source-note :winequality)

(def sugar (map :residual-sugar wines))

(def limited-sugar [["original" sugar] ["trim" (s/trim sugar 0.05)] ["winsor" (s/winsor sugar 0.05)]])

(charts/groups limited-sugar {:dots? false :title "Residual sugar, 5% limited on each side" :y "sugar (g/l)"})

(book/table ["sample" "size" "minimum" "maximum" "mean" "standard deviation"]
            (for [[label vs] limited-sugar]
              [label (count vs) (s/minimum vs) (s/maximum vs) (format "%.3f" (s/mean vs)) (format "%.3f" (s/stddev vs))]))

;; Both have the same limits. `trim` drops the values outside, `winsor` moves them to the limits, so its spread is
;; larger.

;; #### One side

;; `trim-upper` removes only the largest values, here the top 5%:

[(count (s/trim-upper sugar 0.05)) (s/maximum (s/trim-upper sugar 0.05)) (s/minimum (s/trim-upper sugar 0.05))]

(book/examples
 (s/trim (range 1 11))
 (s/trim (range 1 11) 0.1)
 (s/trim (range 1 11) 0.1 :r7)
 (s/trim [1 2 3 4 5] 2 4 0.0)
 (s/trim-lower (range 1 11))
 (s/trim-upper (range 1 11))
 (s/winsor (range 1 11))
 (s/winsor (range 1 11) 0.1 :r1)
 (s/winsor [1 2 ##NaN 4 5] 2 4 0.0)
 (s/trim [1 2 ##NaN 4 5] 0.0))

;; ## Box-Cox transformation

(book/defined-functions "Box-Cox transformation" '[box-cox-transformation box-cox-infer-lambda])

;; The Box-Cox transformation makes a skewed positive variable nearly normal, with a similar variance for small and
;; large values. Many methods assume this, among them t-tests, ANOVA and linear regression. The parameter $\lambda$
;; chooses the shape: 1 only shifts the data, 0.5 is a square root, 0 the logarithm, $-1$ the reciprocal.
;;
;; $$y_i = \begin{cases} \dfrac{(x_i + \alpha)^\lambda - 1}{\lambda} & \lambda \ne 0 \\ \ln(x_i + \alpha) & \lambda = 0 \end{cases}$$
;;
;; The shift $\alpha$ moves data with zeros or negative values above 0.
;;
;; `box-cox-infer-lambda` finds the $\lambda$ which makes the result most similar to a normal sample. It maximises the
;; log-likelihood, where $s^2(\lambda)$ is the variance of the transformed values:
;;
;; $$\ell(\lambda) = -\frac{n}{2} \ln s^2(\lambda) + (\lambda - 1) \sum_i \ln(x_i + \alpha)$$
;;
;; Two variants:
;;
;; * `:scaled?` divides by a power of the geometric mean $G$ of the data. The results have the unit of the data for
;;   every $\lambda$, so errors of models with different $\lambda$ can be compared:
;;
;; $$y_i = \frac{(x_i + \alpha)^\lambda - 1}{\lambda\, G^{\lambda - 1}}, \quad y_i = G \ln(x_i + \alpha) \text{ for } \lambda = 0$$
;;
;; * `:negative?` accepts negative values (Bickel and Doksum), for $\lambda > 0$:
;;
;; $$y_i = \frac{\text{sgn}(x_i + \alpha)\, |x_i + \alpha|^\lambda - 1}{\lambda}$$
;;
;; The calls:
;;
;; * `(box-cox-transformation xs)` - with the inferred $\lambda$; returns a sequence.
;; * `(box-cox-transformation xs lambda)`, `(box-cox-transformation xs lambda params)` - with a given $\lambda$ and
;;   options; return a sequence.
;; * `(box-cox-infer-lambda xs)`, `(box-cox-infer-lambda xs lambda-range)`, `(box-cox-infer-lambda xs lambda-range
;;   params)` - the best $\lambda$; return a double.

(book/parameters [{:name "`xs`" :meaning "the data $x_i$" :values "positive numbers (after the shift by `:alpha`); a negative one gives `NaN`; a zero or equal values throw when $\\lambda$ is inferred"}
                  {:name "`lambda`" :meaning "$\\lambda$" :values "a number; `nil` (default) - inferred between -3 and 3; `[min max]` - inferred in this range"}
                  {:name "`lambda-range`" :meaning "where to look for $\\lambda$" :values "`[min max]`, default `[-3.0 3.0]`, also for `nil`"}
                  {:name "`:alpha`" :meaning "the shift $\\alpha$" :values "a number, default 0"}
                  {:name "`:scaled?`" :meaning "divide by a power of $G$" :values "`false` (default); `true` - $G$ is the geometric mean of the shifted data; a number - this $G$"}
                  {:name "`:negative?`" :meaning "accept negative values" :values "`false` (default), `true`"}
                  {:name "`:inverse?`" :meaning "transform back" :values "`false` (default); `true` - needs the number $\\lambda$, and the number $G$ in `:scaled?` when the data were scaled"}])

;; #### The shape of the power

(def lambdas [-1 0 0.5 1 2])

(charts/functions (for [lambda lambdas] [(str "λ = " lambda) (fn [x] (first (s/box-cox-transformation [x] lambda)))])
                  {:domain [0.2 4] :y-domain [-4 6] :title "Box-Cox transformation" :x "x" :y "y"})

;; All the curves pass through $(1, 0)$ with the slope 1. A $\lambda$ below 1 compresses large values, above 1 it
;; stretches them.

;; #### The best λ

;; The concentration of zinc in 155 soil samples:

(def meuse (data/dataset :meuse))

(data/data-table meuse)

(data/source-note :meuse)

(def zinc (map :zinc meuse))

(def zinc-lambda (s/box-cox-infer-lambda zinc))

zinc-lambda

;; The log-likelihood computed from the formula has its maximum there:

(defn log-likelihood [lambda]
  (+ (* -0.5 (count zinc) (m/log (s/variance (s/box-cox-transformation zinc lambda))))
     (* (- lambda 1.0) (s/sum (map m/log zinc)))))

(charts/functions [["log-likelihood" log-likelihood]] {:domain [-2 2] :points [[zinc-lambda (log-likelihood zinc-lambda)]]
                                                       :title "Log-likelihood of λ for zinc" :x "λ" :y "log-likelihood"})

(def zinc-transformed (s/box-cox-transformation zinc))

(charts/arrange [(charts/histogram (s/histogram zinc 15) {:title "Zinc" :x "zinc (ppm)"})
                 (charts/histogram (s/histogram zinc-transformed 15) {:title "Box-Cox transformed" :x "y"})]
                {:columns 2})

[(s/skewness zinc) (s/skewness zinc-transformed)]

;; A simple value near the best one is easier to explain. Here it is $\lambda = 0$, the logarithm.

;; #### Back to the original unit

(take 3 zinc)

(take 3 (s/box-cox-transformation zinc-transformed zinc-lambda {:inverse? true}))

;; The scaled variant keeps the unit. Its inverse needs the geometric mean of the original data:

(def zinc-scaled (s/box-cox-transformation zinc 0.5 {:scaled? true}))

(take 3 (s/box-cox-transformation zinc-scaled 0.5 {:inverse? true :scaled? (s/geomean zinc)}))

;; #### Zeros and negative values

;; Without an option a negative value has no transformation. A shift moves all the values above 0, `:negative?` keeps
;; the sign:

(s/box-cox-transformation [-1 2 4] 0.5)

(s/box-cox-transformation [-1 2 4] 0.5 {:alpha 2})

(s/box-cox-transformation [-1 2 4] 0.5 {:negative? true})

(book/possible-issue "`:negative?` near λ = 0"
                     "With `:negative?` a negative value grows without limit when λ approaches 0, and jumps to a finite value at 0. For data of both signs the Yeo-Johnson transformation is a better choice:"
                     (book/examples
                      (s/box-cox-transformation [-1 2] 0.001 {:negative? true})
                      (s/box-cox-transformation [-1 2] 0.0 {:negative? true})
                      (s/yeo-johnson-transformation [-1 2] 0.001)
                      (s/yeo-johnson-transformation [-1 2] 0.0)))

(book/examples
 (s/box-cox-transformation [1 2 4] 1)
 (s/box-cox-transformation [1 2 4] 0)
 (s/box-cox-transformation [1 2 4] 0.5 {:scaled? true})
 (s/box-cox-transformation [1 2 4 9] [0.2 1.0])
 (s/box-cox-infer-lambda [1 2 4 9])
 (s/box-cox-infer-lambda [1 2 4 9] [0.2 1.0])
 (s/box-cox-infer-lambda [1 2 4 9] nil {:alpha 1})
 (s/box-cox-infer-lambda [-1 2 4 9])
 (s/box-cox-infer-lambda [-1 2 4 9] nil {:negative? true}))

;; ## Yeo-Johnson transformation

(book/defined-functions "Yeo-Johnson transformation" '[yeo-johnson-transformation yeo-johnson-infer-lambda])

;; The Yeo-Johnson transformation has the purpose of Box-Cox and accepts any values: zeros, negative numbers,
;; differences, profits and losses. Zero stays zero and the order of the values is kept. For positive values it is the
;; Box-Cox transformation of $x + 1$. For negative ones it uses the power $2 - \lambda$ of their mirror image:
;;
;; $$y_i = \begin{cases}
;; \dfrac{(x_i + 1)^\lambda - 1}{\lambda} & x_i \ge 0,\ \lambda \ne 0 \\
;; \ln(x_i + 1) & x_i \ge 0,\ \lambda = 0 \\
;; -\dfrac{(1 - x_i)^{2 - \lambda} - 1}{2 - \lambda} & x_i < 0,\ \lambda \ne 2 \\
;; -\ln(1 - x_i) & x_i < 0,\ \lambda = 2
;; \end{cases}$$
;;
;; With a shift $\alpha$, $x_i + \alpha$ replaces $x_i$. The best $\lambda$ maximises
;;
;; $$\ell(\lambda) = -\frac{n}{2} \ln s^2(\lambda) + (\lambda - 1) \sum_i \text{sgn}(x_i) \ln(|x_i| + 1)$$
;;
;; The calls:
;;
;; * `(yeo-johnson-transformation xs)` - with the inferred $\lambda$; returns a sequence.
;; * `(yeo-johnson-transformation xs lambda)`, `(yeo-johnson-transformation xs lambda params)` - with a given
;;   $\lambda$ and options; return a sequence.
;; * `(yeo-johnson-infer-lambda xs)`, `(yeo-johnson-infer-lambda xs lambda-range)`,
;;   `(yeo-johnson-infer-lambda xs lambda-range params)` - the best $\lambda$; return a double.

(book/parameters [{:name "`xs`" :meaning "the data $x_i$" :values "any numbers"}
                  {:name "`lambda`" :meaning "$\\lambda$, 1 changes nothing" :values "a number; `nil` (default) - inferred between -3 and 3; `[min max]` - inferred in this range"}
                  {:name "`lambda-range`" :meaning "where to look for $\\lambda$" :values "`[min max]`, default `[-3.0 3.0]`, also for `nil`"}
                  {:name "`:alpha`" :meaning "the shift $\\alpha$" :values "a number, default 0"}
                  {:name "`:inverse?`" :meaning "transform back" :values "`false` (default); `true` - needs the number $\\lambda$"}])

(charts/functions (for [lambda [-1 0 1 2 3]] [(str "λ = " lambda) (fn [x] (first (s/yeo-johnson-transformation [x] lambda)))])
                  {:domain [-4 4] :y-domain [-8 8] :title "Yeo-Johnson transformation" :x "x" :y "y"})

;; The curves pass through 0 without a break. A $\lambda$ below 1 compresses the right tail and stretches the left
;; one, above 1 it is the opposite.

;; #### Profits and losses

;; Two hundred results of a gamble which usually loses a little and sometimes wins a lot. Box-Cox can't be used
;; because of the losses:

(def results (mapv (fn [x] (- x 1.5)) (r/->seq (r/distribution :gamma {:shape 1.5 :scale 1.5 :rng (r/rng :mersenne 101)}) 200)))

(def results-lambda (s/yeo-johnson-infer-lambda results))

(def results-transformed (s/yeo-johnson-transformation results results-lambda))

results-lambda

(charts/arrange [(charts/histogram (s/histogram results 12) {:title "Results" :x "result"})
                 (charts/histogram (s/histogram results-transformed 12) {:title "Yeo-Johnson transformed" :x "y"})]
                {:columns 2})

[(s/skewness results) (s/skewness results-transformed)]

(book/examples
 (s/yeo-johnson-transformation [-2 0 2] 0)
 (s/yeo-johnson-transformation [-2 0 2] 1)
 (s/yeo-johnson-transformation [-2 0 2] 2)
 (s/yeo-johnson-transformation [-2 0 2] 0.5 {:alpha 1})
 (s/yeo-johnson-transformation [-1.5 0.0 3.0] 2 {:inverse? true})
 (s/yeo-johnson-transformation [-2 0 2 9] [0 0.5])
 (s/yeo-johnson-infer-lambda [-2 0 2 9])
 (s/yeo-johnson-infer-lambda [-2 0 2 9] [0 0.5])
 (s/yeo-johnson-infer-lambda [-2 0 2 9] nil {:alpha 2}))

;; ## Comparison

;; Which transformation makes the zinc concentration look normal? A quantile-quantile plot shows it: the points of a
;; normal sample stay near the line, inside the band which holds 95% of them. All the samples are standardised first,
;; so they share the line:

(def zinc-versions
  [["original" zinc]
   ["winsor, 5%" (s/winsor zinc 0.05)]
   ["square root (λ = 0.5)" (s/box-cox-transformation zinc 0.5)]
   ["logarithm (λ = 0)" (s/box-cox-transformation zinc 0)]
   ["Box-Cox, inferred λ" (s/box-cox-transformation zinc)]
   ["Yeo-Johnson, inferred λ" (s/yeo-johnson-transformation zinc)]])

(charts/arrange (for [[label vs] zinc-versions]
                  (charts/qq (s/standardize vs) r/default-normal {:title label}))
                {:columns 3 :height 700})

(book/table ["version" "skewness" "excess kurtosis" "Shapiro-Wilk W"]
            (for [[label vs] zinc-versions]
              [label (format "%.3f" (s/skewness vs)) (format "%.3f" (s/kurtosis vs)) (format "%.4f" (:W (s/shapiro-wilk-test vs)))]))

;; W is 1 for a perfectly normal sample. The power transformations remove the skewness, winsorizing only cuts the
;; tail. None of them gives a normal sample: the points still bend, because the distribution is flat, with a negative
;; kurtosis, which no power can change.

;; ## Use cases

;; #### The most similar wine

;; Find the wine most similar to the first one by its sugar, alcohol and pH:
;;
;; 1. Take the three columns.
;; 2. Standardise each, so that a difference of one unit means the same in all.
;; 3. Compute the distances from the first wine and take the nearest one with other values.

;; Step 1:

(def wine-columns [:residual-sugar :alcohol :pH])

(def raw-columns (map (fn [column] (map column wines)) wine-columns))

;; The standard deviations differ by a factor of more than 30, so the raw distance would depend almost only on the
;; sugar:

(map s/stddev raw-columns)

;; Step 2:

(def standardized-wines (apply mapv vector (map s/standardize raw-columns)))

;; Step 3:

(defn nearest-wine [rows]
  (let [distance (fn [row] (dist/euclidean-sq row (first rows)))]
    (->> (map-indexed vector rows)
         (remove (fn [[_ row]] (zero? (distance row))))
         (apply min-key (fn [[_ row]] (distance row)))
         (first))))

(map (fn [i] (select-keys (nth wines i) wine-columns))
     [0 (nearest-wine (apply mapv vector raw-columns)) (nearest-wine standardized-wines)])

;; The first row is the wine itself. The second, the nearest by the raw values, has almost the same sugar and another
;; pH. The third, the nearest by the standardised values, is similar in all three.

;; #### A typical concentration with its interval

;; Report the typical zinc concentration in the soil with a 95% interval. The sample is skewed, so the usual interval
;; of the mean describes the few high values too:
;;
;; 1. Take the logarithms, `box-cox-transformation` with $\lambda = 0$.
;; 2. Compute the confidence interval of the mean on this scale.
;; 3. Transform the interval back.

;; Steps 1 and 2:

(def log-interval (s/ci (s/box-cox-transformation zinc 0)))

;; Step 3. The centre is the geometric mean:

(def zinc-interval (vec (s/box-cox-transformation log-interval 0 {:inverse? true})))

[zinc-interval (s/geomean zinc)]

(charts/intervals [["mean" (s/ci zinc)] ["geometric mean" zinc-interval]]
                  {:rug zinc :title "95% intervals of two typical values" :x "zinc (ppm)"})

;; The geometric mean, about 360 ppm, is closer to the median of 326 ppm, while the mean of 470 ppm is pulled up by
;; the tail.

;; ## Reference

;; Deprecated functions, each entry names its replacement:

(book/defined-functions "Deprecated" '[power-transformation modified-power-transformation])

(reference/reference)
