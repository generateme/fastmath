^:kindly/hide-code
(ns transform.cwt
  (:require [fastmath.transform :as t]
            [fastmath.transform.wavelets :as wv]
            [fastmath.signal :as s]
            [fastmath.core :as m]
            [fastmath.complex :as cplx]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.transform 'fastmath.transform.wavelets)

;; # Continuous wavelets {.unnumbered}

;; The continuous wavelet transform (CWT) compares a signal with a wavelet stretched to many scales and shifted to every
;; sample. The result, a scalogram, shows which frequencies the signal has at each moment, with many scales per octave.
;; Use it to follow a changing frequency (chirps, Doppler shifts), to find short events and to read the rhythm of a
;; signal. Unlike the [discrete transform](transform.wavelets.html) it is redundant: $N$ samples give $N$ coefficients
;; per scale, and there is no inverse. The implementation follows `pywt.cwt`. This page covers:
;;
;; * **Continuous wavelets**: `continuous-wavelet-names`, `continuous-wavelet`, `integrate-wavelet`, the families and
;;   their parameters.
;; * **Scales and frequencies**: `central-frequency`, `scale->frequency`, `frequency->scale`.
;; * **Continuous wavelet transform**: `cwt`, the coefficients and the scalogram.
;; * **Cone of influence**: `cone-of-influence`, the coefficients affected by the ends of the signal.
;; * **Comparison**: the scalograms of one signal with four wavelets.
;; * **Use cases**: following the frequency of a chirp and finding a short event.

(require '[fastmath.transform :as t]
         '[fastmath.transform.wavelets :as wv])

;; ## Continuous wavelets

(book/defined-functions "Continuous wavelets" '[wv/continuous-wavelet-names wv/continuous-wavelet wv/integrate-wavelet])

;; A continuous wavelet is a function $\psi(x)$ with zero mean and fast decay: a short oscillation. The families of
;; PyWavelets:
;;
;; * `gaus1`-`gaus8` - the derivatives of the Gaussian, real, support $[-5, 5]$:
;;
;; $$\psi(x) = c_P \frac{d^P}{dx^P} e^{-x^2}$$
;;
;; * `mexh` - the Mexican hat (Ricker), the negated second derivative of $e^{-x^2/2}$, real, support $[-8, 8]$:
;;
;; $$\psi(x) = \frac{2}{\sqrt{3}\,\pi^{1/4}} (1 - x^2) e^{-x^2/2}$$
;;
;; * `morl` - the Morlet wavelet, real, support $[-8, 8]$:
;;
;; $$\psi(x) = \cos(5x)\, e^{-x^2/2}$$
;;
;; * `cgau1`-`cgau8` - the derivatives of the complex Gaussian, support $[-5, 5]$:
;;
;; $$\psi(x) = c_P \frac{d^P}{dx^P} e^{-x^2 - ix}$$
;;
;; * `cmorB-C` - the complex Morlet wavelet with the bandwidth $B$ and the centre frequency $C$, support $[-8, 8]$:
;;
;; $$\psi(x) = \frac{1}{\sqrt{\pi B}} e^{-x^2/B} e^{2\pi i C x}$$
;;
;; * `shanB-C` - the Shannon wavelet, $\operatorname{sinc} t = \sin(\pi t)/(\pi t)$, support $[-20, 20]$:
;;
;; $$\psi(x) = \sqrt{B} \operatorname{sinc}(Bx)\, e^{2\pi i C x}$$
;;
;; * `fbspM-B-C` - the frequency B-spline wavelet of the order $M$, support $[-20, 20]$:
;;
;; $$\psi(x) = \sqrt{B} \operatorname{sinc}^M\!\left(\frac{Bx}{M}\right) e^{2\pi i C x}$$
;;
;; The constant $c_P$ scales the Gaussian derivatives to unit $L^2$ norm. The names `cmor`, `shan`, `fbsp` without
;; parameters are `cmor1.0-0.5`, `shan0.5-1.0` and `fbsp2-1.0-0.5`. A complex wavelet separates amplitude from phase:
;; the magnitude of its coefficients does not oscillate with the signal. The support is the interval PyWavelets samples
;; $\psi$ on.
;;
;; The calls:
;;
;; * `continuous-wavelet-names` - a value: the names of the families.
;; * `(continuous-wavelet name)` - the wavelet object (a record), an object returned as is; returns the object.
;; * `(integrate-wavelet name)`, `(integrate-wavelet name precision)` - the integral of $\psi$ from the lower end of the support, sampled at $2^{precision}$ points; returns a map.
;;
;; `fastmath.transform.wavelets/wavelet-function` ([Wavelets](transform.wavelets.html#wavelets)) returns $\psi$ of a
;; continuous wavelet: a function returning a double, or a `Vec2` for a complex wavelet.

(book/parameters [{:name "`name`" :meaning "the wavelet"
                   :values "a string of the families above: `gaus1`-`gaus8`, `mexh`, `morl`, `cgau1`-`cgau8`, `cmorB-C`, `shanB-C`, `fbspM-B-C` ($B > 0$ and $C \\ge 0$ decimal numbers, $M$ a positive integer, e.g. `\"cmor1.5-1.0\"`), or a wavelet object; a discrete wavelet or invalid parameters throw"}
                  {:name "`precision`" :meaning "the number of samples $2^{precision}$" :values "an integer from 1 to 24, default 12"}])

(book/examples
 wv/continuous-wavelet-names
 (select-keys (wv/continuous-wavelet "cmor1.5-1.0") [:name :family :lower :upper :complex? :efolding])
 ((wv/wavelet-function "morl") 0.0)
 ((wv/wavelet-function "cmor1.5-1.0") 0.25))

;; The record of a wavelet holds:
;;
;; * `:name`, `:family` - the name and the family;
;; * `:lower`, `:upper` - the support;
;; * `:complex?` - whether $\psi$ is complex;
;; * `:efolding` - the e-folding factor of the cone of influence (see below), `nil` for `shan` and `fbsp`;
;; * `:psi` - the function $\psi$.
;;
;; Every family, with the parameters of the gallery below:

(def gallery-names
  (concat (map #(str "gaus" %) (range 1 9)) ["mexh" "morl"] (map #(str "cgau" %) (range 1 9))
          ["cmor0.5-1.0" "cmor1.5-1.0" "cmor5.0-1.0" "shan0.5-1.0" "shan1.5-1.0" "shan1.5-2.0"
           "fbsp1-1.5-1.0" "fbsp2-1.5-1.0" "fbsp3-1.5-1.0"]))

(book/table ["wavelet" "family" "values" "support" "e-folding factor"]
            (for [nm gallery-names
                  :let [{:keys [family lower upper complex? efolding]} (wv/continuous-wavelet nm)]]
              [(str "`" nm "`") family (if complex? "complex" "real") (str "[" lower ", " upper "]")
               (if efolding (format "%.4f" efolding) "none")]))

;; The gallery: $\psi$ of each wavelet, the real part (blue) and the imaginary part of the complex ones (orange), over
;; the part of the support where it is visible. The bandwidth $B$ widens the envelope of `cmor` and narrows the
;; spectrum; $C$ sets the number of oscillations; the order $M$ of `fbsp` smooths the sinc envelope:

(defn psi-curves
  "The panel of the gallery of the wavelet `nm`: ψ, or its real and imaginary parts, at 400 points of `[-r, r]`."
  [nm r]
  (let [f (wv/wavelet-function nm)
        xs (map (fn [i] (+ (- r) (* 2 r (/ i 399.0)))) (range 400))]
    [nm (if (:complex? (wv/continuous-wavelet nm))
          [["Re ψ" (map (fn [x] [x ((f x) 0)]) xs)] ["Im ψ" (map (fn [x] [x ((f x) 1)]) xs)]]
          [["ψ" (map (fn [x] [x (f x)]) xs)]])]))

(defn visible-range
  "Half the width of the plotted part of the support of `nm`."
  [nm]
  (condp re-find nm #"^(gaus|cgau)" 4.0 #"^(mexh|morl)" 6.0 #"^cmor" 6.0 10.0))

(charts/waveform-gallery (map (fn [nm] (psi-curves nm (visible-range nm))) gallery-names)
                         {:width 480 :height 280 :quality 0.8 :legend "real part blue, imaginary part orange"})

;; `psi-curves` samples $\psi$ for a panel, `visible-range` chooses the plotted half-width.

;; `integrate-wavelet` gives the integral of $\psi$ on the grid of PyWavelets, the input of the transform: `cwt`
;; resamples it for every scale and differentiates the convolution, which is the same as correlating with $\psi$. The
;; integral of a zero-mean wavelet returns to 0 at both ends of the support:

(defn integral-curves
  "The panel of `nm`: ψ (or its real part) and its integral (real and imaginary parts), precision 10."
  [nm]
  (let [{:keys [x re im]} (wv/integrate-wavelet nm 10)
        f (wv/wavelet-function nm)
        xs (vec x)]
    (cond-> [["ψ" (map (fn [v] [v (let [y (f v)] (if (number? y) y (y 0)))]) xs)]
             ["∫ψ" (map vector xs re)]]
      im (conj ["Im ∫ψ" (map vector xs im)]))))

(charts/arrange (for [nm ["mexh" "morl" "cmor1.5-1.0"]]
                  (charts/series (integral-curves nm) {:markers? false :title nm :x "x" :y "" :width 330}))
                {:title "ψ and its integral from the lower end of the support"})

;; `integral-curves` samples both curves of a panel. The values at the first points of the grid of `morl`:

(let [{:keys [x re im]} (wv/integrate-wavelet "morl" 4)]
  {:x (vec x) :re (vec re) :im im})

;; Parameters are validated:

(try (wv/continuous-wavelet "cmor0-1.0") (catch clojure.lang.ExceptionInfo e [(ex-message e) (ex-data e)]))

(try (wv/continuous-wavelet "db2") (catch clojure.lang.ExceptionInfo e [(ex-message e) (ex-data e)]))

;; PyWavelets keeps $B$ and $C$ in single precision; for values not exact in single precision (e.g. 0.1) its results
;; differ from these by about $10^{-8}$ relative.

;; ## Scales and frequencies

(book/defined-functions "Scales and frequencies" '[wv/central-frequency wv/scale->frequency wv/frequency->scale])

;; A wavelet stretched to the scale $a$ (in samples) oscillates $a$ times slower. Its frequency is the central frequency
;; $f_c$ of $\psi$ divided by the scale, in cycles per sample, or in Hz with the sampling period $\Delta t$ in seconds:
;;
;; $$f = \frac{f_c}{a\, \Delta t}, \qquad a = \frac{f_c}{f\, \Delta t}$$
;;
;; The central frequency is the position of the largest Fourier coefficient of $\psi$ sampled on its support, as
;; `pywt.central_frequency`. It is quantised to multiples of $1/(\text{upper} - \text{lower})$: `morl` gives 0.8125,
;; not $5/(2\pi) \approx 0.7958$.
;;
;; The calls:
;;
;; * `(central-frequency w)`, `(central-frequency w precision)` - $f_c$ in cycles per unit of $x$; returns a double.
;; * `(scale->frequency w scale)`, `(scale->frequency w scale dt)` - the frequency of a scale; returns a double.
;; * `(frequency->scale w frequency)`, `(frequency->scale w frequency dt)` - the scale of a frequency; returns a double.

(book/parameters [{:name "`w`" :meaning "the wavelet" :values "a name or a continuous wavelet object"}
                  {:name "`precision`" :meaning "$\\psi$ sampled at $2^{precision}$ points" :values "an integer from 1 to 24, default 12 (as `pywt.cwt`; `pywt.central_frequency` uses 8, the same values except for a narrow `shan`)"}
                  {:name "`scale`" :meaning "the scale $a$, in samples" :values "a positive number"}
                  {:name "`frequency`" :meaning "the frequency $f$" :values "a positive number, in cycles per sample (or Hz with `dt` in seconds)"}
                  {:name "`dt`" :meaning "the sampling period $\\Delta t$" :values "a positive number, default 1.0"}])

(book/examples
 (wv/central-frequency "morl")
 (wv/central-frequency "mexh")
 (wv/central-frequency "cmor1.5-1.0")
 (wv/central-frequency "shan0.1-3.0")
 (wv/central-frequency "shan0.1-3.0" 8)
 (wv/scale->frequency "morl" 10.0)
 (wv/scale->frequency "morl" 10.0 0.001)
 (wv/frequency->scale "morl" 81.25 0.001))

;; The central frequencies of the wavelets of the gallery. They grow with the order of the Gaussian derivatives
;; (quantised to steps of 0.1, the FFT grid of the support $[-5, 5]$). `cmor` and the smooth `fbsp` give $C$. The flat
;; spectra of `shan` and `fbsp1` have no single peak: the largest Fourier coefficient is found at the lower edge of the
;; band, $C - B/2$ plus one step of the grid:

(charts/value-bars (for [nm gallery-names] [nm (wv/central-frequency nm)]) {:title "Central frequency of each wavelet" :x "central frequency (cycles per unit of x)"})

;; For audio at 22050 Hz, the scales of 8 voices per octave from 50 Hz to 5000 Hz with `cmor1.5-1.0`
;; ($f_c = 1$):

(def fs 22050.0)

(def frequencies (mapv (fn [k] (* 50.0 (m/pow 2.0 (/ k 8.0)))) (range 54)))

(def scales (mapv (fn [f] (wv/frequency->scale "cmor1.5-1.0" f (/ fs))) frequencies))

[(first scales) (last scales)]

;; Scale and frequency are inversely proportional, a line of slope $-1$ on logarithmic axes. A wavelet with a larger
;; central frequency needs a larger scale for the same frequency; the dots are the scales above:

(charts/series (concat (for [nm ["gaus1" "mexh" "morl" "cmor1.5-1.0" "cgau8"]]
                         [nm (for [k (range 0 41 4)
                                   :let [a (m/pow 2.0 (/ k 4.0))]]
                               [a (wv/scale->frequency nm a (/ fs))])])
                       [["cmor1.5-1.0, scales above" (map vector scales frequencies)]])
               {:log-x? true :log-y? true :title "Frequency of a scale at 22050 Hz" :x "scale (samples)" :y "frequency (Hz)"})

;; ## Continuous wavelet transform

(book/defined-functions "Continuous wavelet transform" '[cwt])

;; The coefficient at the scale $a$ and the sample $b$ is the correlation of the signal with the stretched, shifted and
;; conjugated wavelet:
;;
;; $$C(a, b) = \frac{1}{\sqrt{a}} \sum_{n} x_n\, \overline{\psi\!\left(\frac{n - b}{a}\right)}$$
;;
;; Scales and positions are in samples, so the coefficients do not depend on $\Delta t$. The factor $1/\sqrt{a}$ keeps
;; the energy of every stretched wavelet equal: a sine of amplitude $A$ gives $|C| \approx A \sqrt{a}\,
;; |\hat{\psi}(f_c)|$, growing with the scale. As PyWavelets, `cwt` computes it from the integral of $\psi$ resampled
;; for each scale: a convolution with the signal followed by a difference. Beyond the ends the signal is zero.
;;
;; The calls:
;;
;; * `(cwt xs wavelet scales)`, `(cwt xs wavelet scales options)` - the transform; returns a vector of rows, one per scale, each a vector of the signal length (doubles, or `Vec2` for a complex wavelet), with metadata.

(book/parameters [{:name "`xs`" :meaning "the signal" :values "real numbers, not empty"}
                  {:name "`wavelet`" :meaning "the continuous wavelet" :values "a name or a continuous wavelet object"}
                  {:name "`scales`" :meaning "the scales $a$, in samples" :values "a non-empty sequence of positive finite numbers; a scale so small that the resampled wavelet has fewer than 2 samples throws (morl: below about 0.06)"}
                  {:name "`:dt`" :meaning "the sampling period" :values "a positive number, default 1.0; only for the `:frequencies` of the metadata"}
                  {:name "`:method`" :meaning "the convolution" :values "`:fft` (default, fast for long signals) or `:conv` (direct, the default of `pywt.cwt`); they agree to about $10^{-14}$"}
                  {:name "`:precision`" :meaning "$\\psi$ sampled at $2^{precision}$ points" :values "an integer from 1 to 24, default 12"}])

(book/examples
 (t/cwt [0 0 1 0 0] "mexh" [1.0])
 (t/cwt [0 0 1 0 0] "mexh" [1.0] {:method :conv})
 (t/cwt [0 0 1 0 0] "mexh" [1.0] {:precision 8})
 (count (t/cwt (range 100) "morl" [2.0 4.0 8.0]))
 (first (first (t/cwt [0 0 1 0 0] "cmor1.5-1.0" [1.0]))))

;; The metadata holds the wavelet, the scales, their frequencies (in Hz with `:dt`), $\Delta t$, the signal length
;; and the precision:

(meta (t/cwt [0 0 1 0 0] "morl" [1.0 2.0] {:dt 0.01}))

;; A logarithmic chirp from 100 Hz to 4000 Hz over 2 seconds at 22050 Hz (`fastmath.signal/chirp`, 44100 samples):

(def chirp (s/sample-waveform (s/chirp :logarithmic {:f0 100.0 :f1 4000.0 :time 2.0}) fs 2.0))

(def chirp-cwt (t/cwt chirp "cmor1.5-1.0" scales {:dt (/ fs)}))

;; The scalogram, $|C|$ on a logarithmic frequency axis. The frequency of a logarithmic chirp grows exponentially, a
;; straight line here. Its brightness grows towards the low frequencies by the factor $\sqrt{a}$:

(charts/scalogram chirp-cwt {:title "CWT of a logarithmic chirp, cmor1.5-1.0" :value "|C|" :signal chirp})

;; A complex wavelet gives a smooth magnitude; the real `morl` gives coefficients which oscillate with the signal, so
;; its scalogram is striped. The first 2000 samples (the chirp at about 100 Hz):

(charts/arrange [(charts/scalogram (t/cwt (take 2000 chirp) "morl" (take 24 scales) {:dt (/ fs)}) {:title "morl (real)" :value "|C|" :width 500 :signal (take 2000 chirp)})
                 (charts/scalogram (t/cwt (take 2000 chirp) "cmor1.5-1.0" (take 24 scales) {:dt (/ fs)}) {:title "cmor1.5-1.0 (complex)" :value "|C|" :width 500 :signal (take 2000 chirp)})]
                {:height 600 :title "|C| of a real and a complex wavelet"})

;; Invalid input throws:

(try (t/cwt chirp "morl" [0.0]) (catch clojure.lang.ExceptionInfo e [(ex-message e) (ex-data e)]))

(try (t/cwt [1.0 2.0] "morl" [0.001]) (catch clojure.lang.ExceptionInfo e [(ex-message e) (ex-data e)]))

;; ## Cone of influence

(book/defined-functions "Cone of influence" '[cone-of-influence])

;; Near the ends of the signal the stretched wavelet reaches beyond the samples, where the signal is zero, so the
;; coefficients there are biased. For a spike, the power $|C|^2$ of a wavelet with a Gaussian envelope decays by $e^{-2}$
;; within the e-folding time $\tau\, a$ samples (Torrence and Compo). A coefficient at the sample $i$ is affected when
;; $\tau a$ exceeds the distance $d_i$ to the nearest end:
;;
;; $$d_i = \min\left(i + \tfrac{1}{2},\; N - \tfrac{1}{2} - i\right), \qquad a_{\max}(i) = \frac{d_i}{\tau}$$
;;
;; The factor $\tau$ follows from the envelope: $\sqrt{2}$ for `morl` and `mexh` ($e^{-x^2/2}$), 1 for `gaus` and
;; `cgau` ($e^{-x^2}$), $\sqrt{B}$ for `cmorB-C` ($e^{-x^2/B}$). `shan` and `fbsp` have no Gaussian envelope and need
;; `:factor`. For Morlet the result equals the cone of influence of `pycwt`.
;;
;; The calls:
;;
;; * `(cone-of-influence coeffs)`, `(cone-of-influence coeffs options)` - $a_{\max}(i)$ for every sample; returns a vector of $N$ scales.

(book/parameters [{:name "`coeffs`" :meaning "a result of `cwt`" :values "with its metadata; without it throws"}
                  {:name "`:factor`" :meaning "the e-folding factor $\\tau$" :values "a positive number, default `:efolding` of the wavelet; required for `shan`, `fbsp`"}])

(book/examples
 (t/cone-of-influence (t/cwt [1 1 1 1] "gaus2" [2.0]))
 (t/cone-of-influence (t/cwt [1 1 1 1] "morl" [2.0]))
 (t/cone-of-influence (t/cwt [1 1 1 1] "shan" [2.0]) {:factor 2.0}))

;; The cone is the reach of the wavelet. A single spike in the middle of the signal shows it: its coefficients spread
;; over $\pm \tau a$ samples, wider at larger scales (lower frequencies; also dimmer, by the factor $1/\sqrt{a}$), the
;; same shape as the cone at each end. A slow steady tone shows the bias inside the cone: its magnitude fades towards the
;; ends, where part of the wavelet meets the zeros beyond the signal:

(def spike (assoc (vec (repeat 1024 0.0)) 512 1.0))

(def steady (mapv (fn [n] (m/sin (* m/TWO_PI 0.008 n))) (range 1024)))

(def coi-scales (mapv (fn [k] (m/pow 2.0 (/ k 4.0))) (range 4 33)))

(charts/arrange [(charts/scalogram (t/cwt spike "cmor1.5-1.0" coi-scales) {:title "a spike at sample 512" :value "|C|" :x "sample" :y "frequency (cycles per sample)" :width 500 :signal spike})
                 (charts/scalogram (t/cwt steady "cmor1.5-1.0" coi-scales) {:title "a steady tone, 0.008 cycles per sample" :value "|C|" :x "sample" :y "frequency (cycles per sample)" :width 500 :signal steady})]
                {:height 600 :title "The cone of influence: the reach of the wavelet and the bias at the ends"})

;; The scales convert to frequencies with `scale->frequency`. Below that frequency the coefficients of the sample are
;; affected; the scalogram shades the region:

(def chirp-coi (t/cone-of-influence chirp-cwt))

(mapv (fn [i] (wv/scale->frequency "cmor1.5-1.0" (chirp-coi i) (/ fs))) [0 100 1000 22050])

;; At the first sample every frequency is affected (the limit is above the Nyquist frequency 11025 Hz); in the middle
;; of the signal only the frequencies below about 1.2 Hz.

;; Without a factor `shan` throws:

(try (t/cone-of-influence (t/cwt [1 1 1 1] "shan" [2.0])) (catch clojure.lang.ExceptionInfo e [(ex-message e) (ex-data e)]))

;; ## Comparison

;; One signal, four wavelets: a tone of 300 Hz for the first second, then 1200 Hz, with a click (one sample of 5) at
;; 1.5 s; 2 s at 8000 Hz, 6 voices per octave from 100 Hz to 3200 Hz. Each wavelet uses its own scales for the same
;; frequencies. The Mexican hat and the Gaussian derivative spread each tone over more than an octave, `cmor1.5-1.0`
;; over a few voices, the narrow-band `cmor10.0-1.0` (large $B$) over one or two:

(def fs-2 8000.0)

(def switched (mapv (fn [n] (let [t (/ n fs-2)]
                              (+ (m/sin (* m/TWO_PI (if (< t 1.0) 300.0 1200.0) t))
                                 (if (== n 12000) 5.0 0.0))))
                    (range 16000)))

(def frequencies-2 (mapv (fn [k] (* 100.0 (m/pow 2.0 (/ k 6.0)))) (range 31)))

(defn scalogram-of
  "The scalogram of `switched` with the wavelet `w` at `frequencies-2`."
  [w]
  (charts/scalogram (t/cwt switched w (mapv (fn [f] (wv/frequency->scale w f (/ fs-2))) frequencies-2) {:dt (/ fs-2)})
                    {:title w :value "|C|" :width 500 :height 300}))

(charts/series [["switched" (map-indexed (fn [i x] [(/ i fs-2) x]) switched)]] {:markers? false :title "The analysed signal: 300 Hz, then 1200 Hz, a click at 1.5 s" :x "time (s)" :y "x"})

(charts/arrange (map scalogram-of ["mexh" "gaus4" "cmor1.5-1.0" "cmor10.0-1.0"]) {:columns 2 :height 600 :title "One signal, four wavelets"})

;; `scalogram-of` computes the scales of each wavelet from the shared frequencies. The price of a sharp frequency is a
;; long wavelet. At 2 s the switch looks sharp in all four. The 200 ms around it (the transform of these samples
;; only):

(def around-switch (subvec switched 7200 8800))

(charts/arrange (for [w ["mexh" "cmor10.0-1.0"]]
                  (charts/scalogram (t/cwt around-switch w (mapv (fn [f] (wv/frequency->scale w f (/ fs-2))) frequencies-2) {:dt (/ fs-2)})
                                    {:title w :value "|C|" :x "time from 0.9 s" :width 500 :signal around-switch}))
                {:height 600 :title "The switch at 1 s, 200 ms window"})

;; The Mexican hat switches within a millisecond or two; `cmor10.0-1.0` fades the tones over about 10 ms, and its cone
;; of influence, the reach of the wavelet, is much wider.

;; ## Use cases

;; #### The frequency of a chirp over time

;; Follow a changing frequency:
;;
;; 1. Compute the CWT with a complex wavelet over the frequency range.
;; 2. For each sample take the scale of the largest $|C|$ (the ridge).
;; 3. Convert the scale to a frequency with the metadata.
;;
;; The ridge of the chirp, every 2205th sample (0.1 s). The largest $|C|$ is biased towards the low frequencies by the
;; factor $\sqrt{a}$, so the magnitudes are divided by $\sqrt{a}$ first:

(def ridge
  (let [{:keys [frequencies]} (:fastmath.transform/cwt (meta chirp-cwt))]
    (for [i (range 2205 44100 2205)]
      [(/ i fs) ((vec frequencies) (apply max-key (fn [k] (/ (cplx/abs ((chirp-cwt k) i)) (m/sqrt (scales k)))) (range (count scales))))])))

;; The exact frequency of the logarithmic chirp is $f(t) = f_0 (f_1/f_0)^{t/T}$:

(charts/functions (fn [t] (* 100.0 (m/pow 40.0 (/ t 2.0))))
                  {:domain [0.0 2.0] :points ridge :log-y? true :title "The ridge of the CWT and the frequency of the chirp" :x "time (s)" :y "frequency (Hz)"})

;; The ridge follows the curve within the spacing of the scales, $2^{1/8}$ (9%).

;; #### Finding a short event

;; A click hides in a signal but stands out at the small scales, where the tone is weak:
;;
;; 1. Compute the CWT at a few small scales.
;; 2. Find the sample of the largest $|C|$ at the smallest scale.
;;
;; The click of `switched` is at sample 12000:

(def click-cwt (t/cwt switched "mexh" [1.0 2.0] {:dt (/ fs-2)}))

(apply max-key (fn [i] (abs ((first click-cwt) i))) (range (count switched)))

;; One sample after the click: the alignment of the coefficients of `pywt.cwt`, which `cwt` follows.

;; ## Reference

(reference/reference)
