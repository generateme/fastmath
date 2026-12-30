^:kindly/hide-code
(ns signal.padding
  (:require [fastmath.signal :as s]
            [fastmath.signal.pad :as pad]
            [fastmath.signal.denoise :as dn]
            [fastmath.signal.test-signals :as ts]
            [fastmath.transform :as t]
            [fastmath.transform.wavelets :as wv]
            [fastmath.random :as r]
            [fastmath.core :as m]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.signal 'fastmath.signal.pad 'fastmath.signal.denoise)

;; # Padding and denoising {.unnumbered}

;; A finite signal has ends, and every transform or filter must assume something beyond them; padding makes that
;; assumption explicit by extending the signal. Wavelet denoising removes noise while keeping jumps and peaks, by
;; shrinking the small wavelet coefficients. This page covers:
;;
;; * **Padding**: `pad` and the eight boundary extensions of `fastmath.signal.pad`, with their placement helpers.
;; * **Padding before a transform**: the edge artefacts of a scalogram with and without padding.
;; * **Thresholds**: `threshold` and its rules `sure`, `top-N-threshold`, `minfdr-threshold`, the level below which
;;   coefficients count as noise.
;; * **Denoising**: `denoise`, wavelet shrinkage of bands, coefficients or signals, and its four shrinkage rules.
;; * **Comparison**: shrinkage rules and thresholds on the noisy Doppler and Blocks signals.
;; * **Use cases**: a finer spectrum by zero padding and the denoising of a measurement.
;;
;; The boundary modes of the discrete wavelet transform (the same extensions) are on the [Discrete
;; wavelets](transform.wavelets.html) page; the test signals on [Generation](signal.generation.html#test-signals).

(require '[fastmath.signal :as s]
         '[fastmath.signal.pad :as pad]
         '[fastmath.signal.denoise :as dn])

;; ## Padding

(book/defined-functions "Padding" '[["fastmath.signal" [pad]]
                                    ["extensions" [pad/zero pad/edge pad/periodic pad/symmetric]]
                                    ["" [pad/reflect pad/antisymmetric pad/antireflect pad/linear]]
                                    ["placement" [pad/pad-position pad/out-len-pos]]])

;; Padding extends a signal $s_1, \dots, s_n$ to the length $N$: to reach the length a transform needs, to keep a
;; filter or a transform away from the ends, or to interpolate a spectrum. The extension chooses what the signal is
;; assumed to do beyond its ends (shown here on the right side; the left side mirrors it), in the names of PyWavelets
;; and NumPy:
;;
;; * `:zero` - zeros, nothing beyond: $\dots 0, 0 \mid s_1 \dots s_n \mid 0, 0 \dots$
;; * `:edge` - the edge value repeated (PyWavelets `constant`): $\mid s_1 \dots s_n \mid s_n, s_n \dots$
;; * `:periodic` - the signal repeated (`periodic`, NumPy `wrap`): $\mid s_1 \dots s_n \mid s_1, s_2 \dots$
;; * `:symmetric` - the mirror image with the edge sample (`symmetric`): $\mid s_1 \dots s_n \mid s_n, s_{n-1} \dots$
;; * `:reflect` - the mirror image without the edge sample (`reflect`): $\mid s_1 \dots s_n \mid s_{n-1}, s_{n-2} \dots$
;; * `:antisymmetric` - the negated mirror image (`antisymmetric`): $\mid s_1 \dots s_n \mid -s_n, -s_{n-1} \dots$
;; * `:antireflect` - the point reflection around the edge sample (`antireflect`, NumPy `reflect` with
;;   `reflect_type='odd'`), the slope continues: $\mid s_1 \dots s_n \mid 2s_n - s_{n-1}, 2s_n - s_{n-2} \dots$
;; * `:linear` - the line through the two edge samples (`smooth`): $\mid s_1 \dots s_n \mid s_n + d, s_n + 2d \dots$ with
;;   $d = s_n - s_{n-1}$.
;;
;; A padding longer than the signal repeats the pattern. `side` places the signal: `:right` pads after it, `:left`
;; before it, `:both` on both sides with the extra sample of an odd padding on the left. `pad-position` gives the index
;; of the first signal sample, `out-len-pos` a zero-padded copy with the placement, the first step of every extension.
;;
;; The calls:
;;
;; * `(pad signal)` - periodic padding on both sides to the next power of two; returns a `double` array.
;; * `(pad signal N)`, `(pad signal N pad-method)`, `(pad signal N pad-method side)` - padding to `N` with the method and
;;   the side; returns a `double` array.
;; * `(pad/zero signal N side)` and the same for `edge`, `periodic`, `symmetric`, `reflect`, `antisymmetric`,
;;   `antireflect`, `linear` - one extension of a `double` array; returns a new `double` array of length `N`.
;; * `(pad/pad-position side N len)` - the index of the first signal sample; returns a long.
;; * `(pad/out-len-pos signal N side)` - `[out len start end]`: the zero-padded array, the signal length and the indices
;;   of its first sample and just after its last; returns a vector.

(book/parameters [{:name "`signal`" :meaning "the signal $s$" :values "`pad`: numbers or a `double` array; the extensions: a `double` array; not empty"}
                  {:name "`N`" :meaning "the padded length" :values "at least the signal length; `pad` default: the next power of two"}
                  {:name "`pad-method`" :meaning "the extension" :values "`:periodic` (default), `:zero`, `:edge`, `:symmetric`, `:reflect`, `:antisymmetric`, `:antireflect`, `:linear` - as above"}
                  {:name "`side`" :meaning "where the padding goes" :values "`:both` (default) - both sides, the extra sample on the left; `:left` - before the signal; `:right` - after it"}
                  {:name "`len`" :meaning "`pad-position`: the signal length" :values "at most `N`"}])

;; Five samples padded to 21 on both sides by each method; the signal is drawn in black on each facet:

(def short-signal [1.0 2.0 4.0 3.5 2.5])

(def pad-methods [:zero :edge :periodic :symmetric :reflect :antisymmetric :antireflect :linear])

(charts/series-panels (for [method pad-methods]
                        [(name method) [["padded" (map-indexed vector (s/pad short-signal 21 method))]
                                        ["signal" (map-indexed (fn [i x] [(+ i 8) x]) short-signal)]]])
                      {:title "Eight extensions of five samples, padded to 21 on both sides" :x "index" :y "value" :height 800})

;; The default pads periodically to the next power of two, the extra sample on the left:

(seq (s/pad [1.0 2.0 3.0]))

;; The sides:

[(seq (s/pad [1.0 2.0 3.0] 6 :symmetric :left)) (seq (s/pad [1.0 2.0 3.0] 6 :symmetric :right))
 (seq (s/pad [1.0 2.0 3.0] 6 :symmetric :both))]

;; A padding longer than the signal repeats the extension; a one-sample signal is padded with its value except by
;; `:zero` and `:antisymmetric`:

(seq (s/pad [1.0 2.0] 8 :symmetric :right))

[(seq (s/pad [5.0] 4 :linear :right)) (seq (s/pad [5.0] 4 :antisymmetric :right))]

;; The extensions of `fastmath.signal.pad` take a `double` array and all three arguments:

(seq (pad/antireflect (double-array [1.0 2.0 4.0]) 7 :both))

;; The placement: four samples of padding on both sides of three put the signal at index 2; padding three puts the
;; extra one on the left:

[(pad/pad-position :both 7 3) (pad/pad-position :left 7 3) (pad/pad-position :right 7 3)]

(let [[out len start end] (pad/out-len-pos (double-array [1.0 2.0 3.0]) 6 :both)]
  [(seq out) len start end])

(book/examples
 (seq (s/pad [1.0 2.0 3.0] 5 :zero))
 (seq (s/pad [1.0 2.0 3.0] 5 :edge))
 (seq (s/pad [1.0 2.0 3.0] 7 :linear))
 (seq (pad/periodic (double-array [1.0 2.0 3.0]) 5 :right))
 (seq (pad/reflect (double-array [1.0 2.0 3.0]) 5 :right))
 (seq (pad/antisymmetric (double-array [1.0 2.0 3.0]) 5 :right))
 (seq (pad/zero (double-array [1.0]) 3 :left))
 (pad/pad-position :both 8 3))

;; ## Padding before a transform

;; A transform that runs past the ends of a signal meets whatever is assumed there. The continuous wavelet transform
;; pads with zeros, so a signal that does not end at zero has jumps at its ends, and the large coefficients of the
;; jumps fill the low frequencies near both ends. Padding the signal first with a smooth extension and cutting the
;; coefficients back to the original samples removes the jumps.
;;
;; A 40 Hz tone on a rising trend, one second at 512 Hz, and its scalograms (Morlet wavelet, frequencies from 4 Hz to
;; 120 Hz) without padding and padded by 256 samples on each side with `:symmetric`:

(def trend-tone (s/sample-waveform (fn [t] (+ (* 2.0 t) 1.0 (* 0.5 (m/sin (* m/TWO_PI 40.0 t))))) 512.0))

(def cwt-scales (mapv (fn [i] (wv/frequency->scale "morl" (* 4.0 (m/pow 30.0 (/ i 63.0))) (/ 512.0))) (range 64)))

(def unpadded-cwt (t/cwt trend-tone "morl" cwt-scales {:dt (/ 512.0)}))

;; `crop-cwt` cuts the rows of a transform of the padded signal back to the original samples and fixes the length in
;; its metadata:

(defn crop-cwt
  "The rows of the cwt result `coeffs` from `start` to `start + n`, with the length `n` in the metadata."
  [coeffs start n]
  (with-meta (mapv (fn [row] (subvec row start (+ start n))) coeffs)
    (assoc-in (meta coeffs) [:fastmath.transform/cwt :n] n)))

(def padded-cwt (crop-cwt (t/cwt (s/pad trend-tone 1024 :symmetric) "morl" cwt-scales {:dt (/ 512.0)}) 256 512))

(charts/arrange [(charts/scalogram unpadded-cwt {:title "No padding (zeros beyond the ends)" :x "time (s)" :y "frequency (Hz)" :width 500
                                                  :colour-domain [0.0 2.0]})
                 (charts/scalogram padded-cwt {:title "Symmetric padding, cropped" :x "time (s)" :y "frequency (Hz)" :width 500
                                               :colour-domain [0.0 2.0]})]
                {:height 420})

;; Both panels share the colour scale (values above 2 drawn at its top). The tone at 40 Hz is the same in both; without
;; padding the jumps at the ends add large coefficients below 20 Hz near both ends, strongest at the right end, where
;; the trend is highest. The shaded cone of influence marks where the ends affect the coefficients either way.

;; ## Thresholds

(book/defined-functions "Thresholds" '[dn/threshold dn/sure dn/top-N-threshold dn/minfdr-threshold])

;; Wavelet coefficients of a noisy signal are of two kinds: a few large ones carry the signal, many small ones the
;; noise. A threshold $\lambda$ separates them. Most rules estimate the noise level $\sigma$ first, robustly, from the
;; median absolute deviation of the finest detail coefficients, $\sigma = \operatorname{MAD}/0.6745$. With $n$
;; coefficients:
;;
;; * `:visu` - the universal threshold of Donoho and Johnstone, above the largest of $n$ Gaussian noise values with high
;;   probability:
;;
;; $$\lambda = \sigma \sqrt{2 \ln n}$$
;;
;; * `:universal` - the same with the standard deviation instead of the robust $\sigma$;
;; * `:sure` (`:rigrsure`) - minimizes Stein's unbiased risk estimate of the soft shrinkage error; for the sorted squared
;;   coefficients $c_{(1)}^2 \le \dots \le c_{(n)}^2$ of unit noise, the risk of the threshold $|c_{(k)}|$ is
;;
;; $$R_k = \frac{1}{n}\left(n - 2k + \sum_{j=1}^{k} c_{(j)}^2 + (n - k)\, c_{(k)}^2\right)$$
;;
;; * `:hybrid` (`:heursure`) - the universal threshold when the signal is weak, otherwise the smaller of SURE and the
;;   universal one (MATLAB `heursure`);
;; * `:avg` - the mean absolute value; `:peaksavg` (`:peaks-avg`) - the mid point between the smallest and the largest
;;   absolute value;
;; * `:topn` (`:top-n`) - keeps the given fraction $q$ of the largest coefficients: the $1 - q$ quantile of $|c|$
;;   (`top-N-threshold`);
;; * `:minfdr`, `:minfdr-robust` - the value whose two-sided normal p-value is the $q$ quantile of the p-values of the
;;   coefficients, with the standard deviation or the robust $\sigma$ (`minfdr-threshold`).
;;
;; The calls:
;;
;; * `(dn/threshold coeffs)`, `(dn/threshold coeffs thr)`, `(dn/threshold coeffs thr top-n-ratio)` - $\lambda$ of a rule
;;   (default `:visu`; a number is returned as is); returns a double.
;; * `(dn/sure xs)` - the SURE threshold of coefficients of unit noise; returns a double.
;; * `(dn/top-N-threshold xs top-n)` - the threshold keeping the fraction `top-n`; returns a double.
;; * `(dn/minfdr-threshold xs top-n robust?)` - the minimum FDR threshold; returns a double.

(book/parameters [{:name "`coeffs`, `xs`" :meaning "the coefficients" :values "numbers, not empty; pass only detail coefficients to estimate from them"}
                  {:name "`thr`" :meaning "the rule" :values "`:visu` (default), `:universal`, `:sure`/`:rigrsure`, `:hybrid`/`:heursure`, `:avg`, `:peaksavg`/`:peaks-avg`, `:topn`/`:top-n`, `:minfdr`, `:minfdr-robust` - as above; a number"}
                  {:name "`top-n-ratio`, `top-n`" :meaning "the fraction $q$" :values "from 0 to 1 (default 0.25); used by `:topn`, `:minfdr`, `:minfdr-robust`"}
                  {:name "`robust?`" :meaning "`minfdr-threshold`: the noise level" :values "`true` - the robust $\\sigma$; `false` - the standard deviation"}])

;; The finest detail band of the Doppler signal (scaled by 10, 1024 samples) with white noise of $\sigma = 1$, and the
;; threshold of each rule. This band is almost all noise, mostly within $\pm 3$, so a good threshold removes nearly
;; everything:

(def doppler (mapv (fn [i] (* 10.0 (ts/doppler (/ i 1024.0)))) (range 1024)))

(def noisy-doppler (let [rng (r/rng :mersenne 1)] (mapv (fn [x] (+ x (r/grandom rng))) doppler)))

(def noisy-bands (t/dwt noisy-doppler "sym8" {:level 5}))

(def finest-band (last noisy-bands))

(def threshold-values
  (for [thr [:visu :universal :sure :hybrid :avg :peaksavg :topn :minfdr :minfdr-robust]]
    [thr (dn/threshold finest-band thr)]))

(book/table ["rule" "threshold" "coefficients kept"]
            (for [[thr t] threshold-values]
              [(str "`" thr "`") (format "%.3f" t) (count (filter (fn [c] (>= (abs c) t)) finest-band))]))

;; The same band with the lines $\pm\lambda$ of each rule; the coefficients between the lines are removed:

(charts/arrange (for [[thr t] threshold-values]
                  (charts/stems finest-band {:markers? false :y-domain [-4.0 4.0] :rules [t (- t)] :title (format "%s, λ = %.2f" thr t)
                                             :x "coefficient" :y "value"}))
                {:columns 3 :height 800 :title "Finest detail band of the noisy Doppler signal (sym8) and nine thresholds"})

;; What a threshold does to the signal: the noisy Doppler signal after soft shrinkage (see [Denoising](#denoising)) with
;; each threshold, on the clean signal in grey. A low threshold leaves noise, a high one flattens the fast oscillations at
;; the start:

(def denoised-by-threshold
  (for [[thr t] threshold-values]
    [(str thr) [["clean" doppler] ["denoised" (dn/denoise "sym8" noisy-doppler {:level 5 :method :soft :thr t})]]]))

(charts/overlay-panels denoised-by-threshold {:columns 3 :height 800 :title "Doppler signal denoised by soft shrinkage with nine thresholds"
                                              :x "sample" :y "x"})

;; The functions behind three rules: `sure` expects coefficients of unit noise, which these nearly are ($\sigma = 1$);
;; `top-N-threshold` and `minfdr-threshold` keep a quarter of the coefficients:

[(dn/sure finest-band) (dn/top-N-threshold finest-band 0.25) (dn/minfdr-threshold finest-band 0.25 true)]

(book/examples
 (dn/threshold [1.0 -2.0 3.0 -4.0] :avg)
 (dn/threshold [1.0 -2.0 3.0 -4.0] :peaksavg)
 (dn/threshold [1.0 -2.0 3.0 -4.0] 1.5)
 (dn/top-N-threshold [1.0 -2.0 3.0 -4.0] 0.5)
 (dn/sure [0.1 -0.2 5.0 0.3]))

;; ## Denoising

(book/defined-functions "Denoising" '[dn/denoise])

;; Wavelet shrinkage removes noise from a signal with jumps and peaks, which a low pass filter would blur: transform the
;; signal, shrink the detail coefficients towards zero by a threshold $\lambda$, transform back. The approximation band is
;; kept. The shrinkage rules for a coefficient $x$:
;;
;; * `:hard` - keep or kill:
;;
;; $$\eta(x) = \begin{cases} x & |x| \ge \lambda \\ 0 & |x| < \lambda \end{cases}$$
;;
;; * `:soft` - kill and shrink the rest by $\lambda$:
;;
;; $$\eta(x) = \operatorname{sign}(x) \max(|x| - \lambda, 0)$$
;;
;; * `:garrote` - the non-negative garrote, between the two:
;;
;; $$\eta(x) = \begin{cases} x - \lambda^2/x & |x| > \lambda \\ 0 & |x| \le \lambda \end{cases}$$
;;
;; * `:hyperbole`:
;;
;; $$\eta(x) = \begin{cases} \operatorname{sign}(x) \sqrt{x^2 - \lambda^2} & |x| > \lambda \\ 0 & |x| \le \lambda \end{cases}$$
;;
;; One threshold, estimated from the finest detail band (`:high? true`) or from all detail bands, applies to every detail
;; band.
;;
;; The calls:
;;
;; * `(dn/denoise coeffs)`, `(dn/denoise coeffs options)` - the shrunk bands of `fastmath.transform/dwt` (or flat
;;   coefficients), the metadata kept for `idwt`; returns bands or a vector.
;; * `(dn/denoise wavelet xs options)` - the denoised signal: `dwt` with the wavelet, `:level` and `:mode` of the options,
;;   shrinkage, `idwt`; returns a vector of doubles of the length of `xs`.
;; * `(dn/denoise transformer xs options)` - the same with a transform object of `fastmath.transform/transformer` and its
;;   flat coefficients; returns a vector of doubles.

(book/parameters [{:name "`coeffs`" :meaning "the coefficients to shrink" :values "bands of `dwt` (`[cA cD_n ... cD_1]`), flat coefficients with band lengths (`dwt` with `:flat? true`), or other flat coefficients"}
                  {:name "`wavelet`, `transformer`, `xs`" :meaning "the transform and the signal" :values "a wavelet name or object; a transform object; numbers"}
                  {:name "`:method`" :meaning "the rule $\\eta$" :values "`:hard` (default), `:soft`, `:garrote`, `:hyperbole`"}
                  {:name "`:thr`" :meaning "the threshold $\\lambda$" :values "a rule of `threshold` (default `:sure`) or a number"}
                  {:name "`:top-n-ratio`" :meaning "the fraction of `:topn`, `:minfdr`" :values "default 0.25"}
                  {:name "`:high?`" :meaning "estimate from the finest detail band only (for flat coefficients: the second half)" :values "default `true` for `:visu` and `:universal`, `false` otherwise"}
                  {:name "`:skip`" :meaning "flat coefficients without band lengths: leading coefficients left unchanged" :values "a non-negative integer (default 0)"}
                  {:name "`:level`, `:mode`" :meaning "the signal arity: the options of `dwt`" :values "see [the discrete wavelet transform](transform.wavelets.html#discrete-wavelet-transform)"}])

;; The four rules for $\lambda = 1$:

(def threshold-rules
  {:hard (fn [x] (if (>= (abs x) 1.0) x 0.0))
   :soft (fn [x] (* (m/sgn x) (max (- (abs x) 1.0) 0.0)))
   :garrote (fn [x] (if (> (abs x) 1.0) (- x (/ x)) 0.0))
   :hyperbole (fn [x] (if (> (abs x) 1.0) (* (m/sgn x) (m/sqrt (- (* x x) 1.0))) 0.0))})

;; These are the formulas above, written to draw them; `denoise` applies the same to the coefficients:

(charts/panels (vec (for [k [:hard :soft :garrote :hyperbole]] [(name k) [["η(x)" (threshold-rules k)] ["x" identity]]]))
               {:domain [-3.0 3.0] :n 601 :height 700 :title "Shrinkage rules for the threshold 1" :x "coefficient x" :y "η(x)"})

;; Soft shrinkage of two bands with $\lambda = 1$: the approximation `[0.5 1.5]` stays, the details shrink by 1 or vanish
;; (`-0.0` is a zero with the sign of its coefficient):

(dn/denoise [[0.5 1.5] [-2.0 0.5 3.0 -0.8]] {:thr 1.0 :method :soft})

;; The noisy Doppler signal denoised with `sym8`, five levels, soft shrinkage and the SURE threshold:

(def denoised-doppler (dn/denoise "sym8" noisy-doppler {:level 5 :method :soft :thr :sure}))

(charts/overlay-panels [["noisy" [["clean" doppler] ["result" noisy-doppler]]]
                        ["denoised" [["clean" doppler] ["result" denoised-doppler]]]]
                       {:columns 1 :title "Doppler signal with noise (σ = 1), denoised by soft SURE shrinkage (sym8)" :x "sample" :y "x"})

;; The bands arity keeps the approximation and the metadata, so `idwt` reconstructs the same signal:

(def shrunk-bands (dn/denoise noisy-bands {:method :soft :thr :sure}))

[(= (first shrunk-bands) (first noisy-bands))
 (reduce max (map (fn [a b] (abs (- a b))) (t/idwt shrunk-bands) denoised-doppler))]

;; A transform object works with flat coefficients; `:skip` protects the leading (approximation) coefficients:

(def haar-transformer (t/transformer :dwt "haar"))

(count (dn/denoise haar-transformer noisy-doppler {:method :hard :thr :visu :skip 32}))

(book/examples
 (dn/denoise [[1.0 2.0] [0.5 -3.0]] {:thr 1.0})
 (dn/denoise [[1.0 2.0] [0.5 -3.0]] {:thr 1.0 :method :soft})
 (dn/denoise [[1.0 2.0] [0.5 -3.0]] {:thr 1.0 :method :garrote})
 (dn/denoise [[1.0 2.0] [0.5 -3.0]] {:thr 1.0 :method :hyperbole})
 (dn/denoise [4.0 0.5 -3.0 0.2] {:thr 1.0 :skip 1}))

;; ## Comparison

;; Eight combinations of a rule and a threshold on two signals of 1024 samples with white noise of $\sigma = 1$: the
;; Doppler signal above and the Blocks signal (scaled to the same range), `sym8` with five levels for Doppler and `haar`
;; for Blocks, the wavelet that fits jumps. The error is the RMS distance of the result from the clean signal; the noise
;; alone has an RMS error of about 1.

(def blocks (mapv (fn [i] (* 2.0 (ts/blocks (/ i 1024.0)))) (range 1024)))

(def noisy-blocks (let [rng (r/rng :mersenne 2)] (mapv (fn [x] (+ x (r/grandom rng))) blocks)))

(charts/overlay-panels [["Doppler" [["noisy" noisy-doppler] ["clean" doppler]]] ["Blocks" [["noisy" noisy-blocks] ["clean" blocks]]]]
                       {:title "The two test signals with noise (σ = 1)" :x "sample" :y "x" :height 330})

(defn rms-error
  "The RMS distance between `xs` and `ys`."
  [xs ys]
  (m/sqrt (/ (reduce + (map (fn [a b] (m/sq (- a b))) xs ys)) (count xs))))

(def combinations (for [method [:hard :soft :garrote :hyperbole] thr [:visu :sure]] [method thr]))

(def denoised-signals
  (for [[method thr] combinations]
    [(str (name method) ", " (name thr))
     {:doppler (dn/denoise "sym8" noisy-doppler {:level 5 :method method :thr thr})
      :blocks (dn/denoise "haar" noisy-blocks {:level 5 :method method :thr thr})}]))

;; The eight results for each signal, on the clean signal in grey:

(charts/overlay-panels (for [[nm {d :doppler}] denoised-signals] [nm [["clean" doppler] ["denoised" d]]])
                       {:height 800 :title "Doppler denoised by eight combinations (sym8)" :x "sample" :y "x"})

(charts/overlay-panels (for [[nm {b :blocks}] denoised-signals] [nm [["clean" blocks] ["denoised" b]]])
                       {:height 800 :title "Blocks denoised by eight combinations (haar)" :x "sample" :y "x"})

(charts/error-dots (for [[nm {d :doppler b :blocks}] denoised-signals]
                     [nm {"Doppler" (rms-error d doppler) "Blocks" (rms-error b blocks)}])
                   {:title "RMS error of wavelet denoising (noise σ = 1)" :x "RMS error (log scale)"})

;; The universal threshold with hard shrinkage keeps the jumps of Blocks sharp and does well on both; soft shrinkage needs
;; the smaller SURE threshold, because it also shrinks the large coefficients. No combination wins everywhere: compare on
;; signals like yours.

;; ## Use cases

;; #### A finer spectrum by zero padding

;; Zero padding before the FFT does not add information, but it samples the spectrum more densely, so the shape of a peak
;; between bins becomes visible:
;;
;; 1. Take 64 samples of a tone of 10.3 Hz at 64 Hz.
;; 2. Pad with zeros to 1024 samples on the right.
;; 3. Compare the amplitude spectra, the padded one scaled by $1024/64$ (it divides by the padded length).
;;
;; Step 1:

(def short-tone (s/sample-waveform (s/waveform :sine {:f 10.3}) 64.0))

;; Steps 2 and 3:

(def coarse-spectrum (s/spectrum short-tone {:fs 64.0}))

(def fine-spectrum (s/spectrum (s/pad short-tone 1024 :zero :right) {:fs 64.0}))

(charts/arrange [(charts/stems (:spectrum coarse-spectrum) {:xs (:freqs coarse-spectrum) :title "64 samples" :y-domain [0.0 1.05]
                                                            :x "frequency (Hz)" :y "amplitude"})
                 (charts/stems (map #(* 16.0 %) (:spectrum fine-spectrum)) {:xs (:freqs fine-spectrum) :title "zero padded to 1024 samples"
                                                                            :markers? false :y-domain [0.0 1.05]
                                                                            :x "frequency (Hz)" :y "amplitude"})]
                {:columns 1 :height 660 :title "Amplitude spectrum of a 10.3 Hz tone"})

;; The padded spectrum peaks at 10.3 Hz with the amplitude 1 (up to the resolution); the 64 bins only show its
;; neighbours at 10 and 11 Hz:

(let [[f a] (apply max-key second (map vector (:freqs fine-spectrum) (:spectrum fine-spectrum)))] [f (* 16.0 a)])

;; #### Denoising a measurement

;; Denoise a noisy measurement with an unknown noise level:
;;
;; 1. Take the HeaviSine signal (a wave with two jumps) with noise of $\sigma = 0.5$.
;; 2. Transform with `sym4`, six levels.
;; 3. Estimate the threshold and shrink the bands.
;; 4. Transform back.
;;
;; Step 1:

(def heavisine (mapv (fn [i] (ts/heavisine (/ i 1024.0))) (range 1024)))

(def noisy-heavisine (let [rng (r/rng :mersenne 9)] (mapv (fn [x] (+ x (* 0.5 (r/grandom rng)))) heavisine)))

;; Step 2:

(def heavisine-bands (t/dwt noisy-heavisine "sym4" {:level 6}))

;; Step 3, the threshold estimated by `:visu` from the finest band:

(dn/threshold (last heavisine-bands) :visu)

(def shrunk-heavisine (dn/denoise heavisine-bands {:method :hard :thr :visu}))

;; Step 4:

(def denoised-heavisine (t/idwt shrunk-heavisine))

(charts/overlay-panels [["noisy" [["clean" heavisine] ["result" noisy-heavisine]]]
                        ["denoised" [["clean" heavisine] ["result" denoised-heavisine]]]]
                       {:columns 1 :title "HeaviSine with noise (σ = 0.5), denoised by hard universal shrinkage (sym4)" :x "sample" :y "x"})

;; The RMS error drops from the noise level 0.5 to:

(rms-error denoised-heavisine heavisine)

;; ## Reference

(reference/reference)
