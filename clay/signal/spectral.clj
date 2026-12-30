^:kindly/hide-code
(ns signal.spectral
  (:require [fastmath.signal :as s]
            [fastmath.transform :as t]
            [fastmath.kernel :as k]
            [fastmath.random :as r]
            [fastmath.core :as m]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.signal)

;; # Spectral analysis {.unnumbered}

;; Spectral analysis tells which frequencies a signal contains and how strong they are: the pitch of a sound, the
;; period of a cycle in a measurement, the level of noise, the frequency of a vibration. This page covers:
;;
;; * **Spectrum**: `spectrum`, the amplitude, power or density of each frequency of a signal, in physical units.
;; * **Spectrum scaling**: `fft-magnitude`, `fft-amplitude`, `fft-energy`, `fft-power`, the same values from Fourier
;;   coefficients.
;; * **Periodogram**: `periodogram`, Welch's averaged spectrum of a long noisy signal.
;; * **Short-time Fourier transform**: `stft`, the spectrum of every segment of a signal, the spectrogram.
;; * **Analytic signal**: `hilbert`, `amplitude-envelope`, `instantaneous-phase`, `instantaneous-frequency`.
;; * **Resampling and zero phase**: `resample` and `zero-phase`, changes made through the spectrum.
;; * **Comparison**: four estimates of the spectral density of a noisy tone.
;; * **Use cases**: a weak tone in noise and the start of a tone.
;;
;; The transform itself, `fastmath.transform/fft`, is on the [Fourier](transform.fourier.html) page; the frequency of
;; each bin and the decibels on the [overview](signal.overview.html).

(require '[fastmath.signal :as s])

;; ## Spectrum

(book/defined-functions "Spectrum" '[spectrum])

;; `spectrum` answers how strong each frequency of a short, clean signal is. It transforms $N$ samples $x_n$ at the
;; sample rate $f_s$ with the FFT,
;;
;; $$X_k = \sum_{n=0}^{N-1} x_n e^{-2\pi i k n / N}$$
;;
;; and scales $|X_k|$ to a physical quantity. On a one-sided spectrum the factor $c_k = 2$ counts the negative frequency
;; of every bin except 0 and, for even $N$, the Nyquist one ($c_k = 1$ there; $c_k = 1$ everywhere on a double-sided
;; spectrum). The methods:
;;
;; * `:magnitude`:
;;
;; $$M_k = c_k |X_k|$$
;;
;; * `:amplitude`, the peak amplitude of a sine at the bin $k$ (the mean at $k = 0$):
;;
;; $$A_k = \frac{c_k |X_k|}{N}$$
;;
;; * `:energy`:
;;
;; $$E_k = c_k |X_k|^2$$
;;
;; * `:power`, the mean square of each component; it sums to the mean square of the signal:
;;
;; $$P_k = \frac{c_k |X_k|^2}{N^2}$$
;;
;; * `:psd`, the power spectral density in power per unit of frequency; it integrates to the mean square:
;;
;; $$S_k = \frac{c_k |X_k|^2}{N f_s}$$
;;
;; * `:asd`, the amplitude spectral density, $\sqrt{S_k}$;
;; * `:phase` - the argument of $X_k$ in radians; `:real`, `:imag`, `:complex` - the parts of $X_k$ or $X_k$ itself.
;;
;; A sine of amplitude $A$ gives $A_k = A$ and $P_k = A^2/2$ at its bin when it fits a whole number of cycles in the
;; signal; otherwise its power leaks into the neighbouring bins. The values follow `scipy.signal.periodogram` with a
;; rectangular window (`scaling='spectrum'` for `:power`, `'density'` for `:psd`), magnitudes and amplitudes doubled.
;;
;; The calls:
;;
;; * `(spectrum xs)` - the one-sided amplitude spectrum with $f_s = 1$; returns a map.
;; * `(spectrum xs options)` - the spectrum with `:method`, `:db?`, `:fs`, `:domain` and the options of `fft`; returns a map.
;;
;; The returned map:
;;
;; * `:N` - the number of samples of the signal;
;; * `:spectrum` - the values per bin, a vector;
;; * `:freqs` - the frequencies of the bins (see [Sample rate and frequencies](signal.overview.html#sample-rate-and-frequencies)).

(book/parameters [{:name "`xs`" :meaning "the signal, or its Fourier coefficients"
                   :values "numbers (`:domain :time`); complex numbers from `fastmath.transform/fft` (`:domain :frequency`); not empty"}
                  {:name "`:method`" :meaning "the quantity per bin"
                   :values "`:amplitude` (default), `:magnitude`, `:energy`, `:power`, `:psd`, `:asd`, `:phase`, `:real`, `:imag`, `:complex` - the formulas above"}
                  {:name "`:db?`" :meaning "convert to decibels"
                   :values "`false` (default); `true` - $10 \\log_{10}$ for `:energy`, `:power`, `:psd`, $20 \\log_{10}$ for `:magnitude`, `:amplitude`, `:asd` (0 gives `-Infinity`), other methods unchanged"}
                  {:name "`:fs`" :meaning "the sample rate $f_s$" :values "a positive number (default 1.0)"}
                  {:name "`:domain`" :meaning "what `xs` is"
                   :values "`:time` (default) - samples, transformed with `fft`; `:frequency` - coefficients of `fft`, used as they are"}
                  {:name "`:spectrum`" :meaning "`:domain :time`: passed to `fft`"
                   :values "`:single-sided` (default) - $\\lfloor N/2 \\rfloor + 1$ bins; `:double-sided` - all $N$ bins, $c_k = 1$"}
                  {:name "`:norm`" :meaning "the normalization of the coefficients" :values "`:backward` (default), `:ortho`, `:forward`; the values are computed for the unnormalized DFT"}
                  {:name "`:kind`, `:n`, `:nyquist?`" :meaning "`:domain :frequency`: the layout of coefficients without `fft` metadata"
                   :values "see [Spectrum scaling](#spectrum-scaling)"}])

;; Tones at 28, 29 and 117 Hz with amplitudes 12, 6 and 8, and a square of amplitude 2 at 50 Hz, one second at 256 Hz:

(def tones (s/sample-waveform (s/add-waveforms (s/waveform :sine {:f 28 :amplitude 12})
                                               (s/waveform :sine {:f 29 :amplitude 6})
                                               (s/waveform :sine {:f 117 :amplitude 8})
                                               (s/waveform :square {:f 50 :amplitude 2}))
                              256.0 1.0))

(def tones-amplitude (s/spectrum tones {:fs 256.0}))

;; The amplitude spectrum reads the amplitudes at 28, 29 and 117 Hz; the square has odd harmonics at 50, 150, 250 Hz
;; of amplitudes $8/\pi \approx 2.55$, $8/(3\pi)$, ... folded back below the Nyquist frequency 128 Hz:

(charts/arrange [(charts/series [["signal" (map-indexed (fn [i x] [(/ i 256.0) x]) tones)]]
                                {:markers? false :title "Signal: three tones and a square (fs = 256 Hz)" :x "time (s)" :y "x"})
                 (charts/stems (:spectrum tones-amplitude) {:xs (:freqs tones-amplitude) :title "Amplitude spectrum"
                                                            :x "frequency (Hz)" :y "amplitude"})]
                {:columns 1 :height 660})

;; #### Methods

;; The value of each method at the 28 Hz bin (rounded to 6 digits): the amplitude 12 is $M_k / N$, the power
;; $12^2/2 = 72$ is also the density because $N = f_s$ here, and the phase $-\pi/2$ says the component is a sine:

(book/table ["method" "value at 28 Hz"]
            (for [method [:magnitude :amplitude :energy :power :psd :asd :phase :real :imag]]
              [(str "`" method "`") (format "%.6g" (nth (:spectrum (s/spectrum tones {:fs 256.0 :method method})) 28))]))

;; The power spectrum in dB shows the weak harmonics of the square next to the tones; the empty bins are below the
;; floor of the chart (-100 dB) because the tones fit whole cycles:

(def tones-power-db (s/spectrum tones {:fs 256.0 :method :power :db? true}))

(charts/stems (:spectrum tones-power-db) {:xs (:freqs tones-power-db) :baseline -100.0
                                          :title "Power spectrum in dB (floor -100 dB)" :x "frequency (Hz)" :y "power (dB)"})

;; #### Leakage

;; A tone between two bins spreads over the whole spectrum: 28.5 Hz in one second is not a whole number of cycles.

(def leaking (s/spectrum (s/sample-waveform (s/waveform :sine {:f 28.5 :amplitude 12}) 256.0 1.0) {:fs 256.0}))

(charts/stems (:spectrum leaking) {:xs (:freqs leaking) :title "Amplitude spectrum of a 28.5 Hz tone (fs = 256 Hz)"
                                   :x "frequency (Hz)" :y "amplitude"})

;; The two nearest bins read about $12 \cdot 2/\pi \approx 7.6$, not 12:

(subvec (:spectrum leaking) 27 31)

;; #### Coefficients and double-sided spectra

;; With `:domain :frequency` the input is the output of `fft`; the result is the same:

(= (:spectrum (s/spectrum (t/fft tones) {:domain :frequency :fs 256.0})) (:spectrum tones-amplitude))

;; A double-sided spectrum has all 256 bins and does not double them: each of the two peaks of a tone has half its
;; amplitude.

(def tones-double (s/spectrum tones {:fs 256.0 :spectrum :double-sided}))

[(count (:spectrum tones-double)) (nth (:spectrum tones-double) 28) (nth (:spectrum tones-double) (- 256 28))]

;; Both peaks are 6 up to the rounding of the transform.

(book/examples
 (:spectrum (s/spectrum [1.0 0.0 -1.0 0.0]))
 (:spectrum (s/spectrum [1.0 0.0 -1.0 0.0] {:method :magnitude}))
 (:spectrum (s/spectrum [1.0 0.0 -1.0 0.0] {:method :power}))
 (:spectrum (s/spectrum [1.0 0.0 -1.0 0.0] {:method :psd :fs 4.0}))
 (:spectrum (s/spectrum [1.0 0.0 -1.0 0.0] {:method :power :db? true}))
 (:freqs (s/spectrum [1.0 0.0 -1.0 0.0] {:fs 4.0}))
 (:spectrum (s/spectrum [1.0 0.0 -1.0 0.0] {:spectrum :double-sided})))

;; ## Spectrum scaling

(book/defined-functions "Spectrum scaling" '[fft-magnitude fft-amplitude fft-energy fft-power])

;; These functions scale Fourier coefficients already computed by `fastmath.transform/fft`: use them when the
;; coefficients are edited (filtered, windowed) or come from elsewhere. They give $M_k$, $A_k$, $E_k$ and $P_k$ of
;; [Spectrum](#spectrum) and read the layout from the `fft` metadata: one-sided (doubled bins) or double-sided, the
;; length $N$, the normalization. Coefficients without metadata need the layout in the options.
;;
;; The calls:
;;
;; * `(fft-magnitude txs)`, `(fft-magnitude txs options)` - $M_k$; returns a vector of doubles.
;; * `(fft-amplitude txs)`, `(fft-amplitude txs options)` - $A_k$; returns a vector of doubles.
;; * `(fft-energy txs)`, `(fft-energy txs options)` - $E_k$; returns a vector of doubles.
;; * `(fft-power txs)`, `(fft-power txs options)` - $P_k$; returns a vector of doubles.

(book/parameters [{:name "`txs`" :meaning "the coefficients $X_k$" :values "complex numbers: `Vec2`, `[re im]` pairs or numbers, usually the result of `fft` with its metadata"}
                  {:name "`:kind`" :meaning "the layout" :values "`:real` - one-sided, $N/2+1$ coefficients of a real signal (doubled bins); `:complex` - double-sided, $N$ coefficients; default from the metadata"}
                  {:name "`:n`" :meaning "the length $N$ of the signal" :values "a positive integer, must match the number of coefficients; default from the metadata"}
                  {:name "`:nyquist?`" :meaning "without `:n` and metadata, the parity of $N$ for `:kind :real`" :values "`true` - even $N = 2(\\text{count} - 1)$; `false` - odd $N = 2\\,\\text{count} - 1$; a one-sided spectrum without metadata, `:n` and `:nyquist?` throws"}
                  {:name "`:norm`" :meaning "the normalization used by `fft`" :values "`:backward` (default), `:ortho`, `:forward`; undone, so the values are those of the unnormalized DFT"}])

;; The coefficients of the tones, scaled: the amplitude at 28 Hz and the power, as with `spectrum`:

(def tones-fft (t/fft tones))

[(nth (s/fft-amplitude tones-fft) 28) (nth (s/fft-power tones-fft) 28)]

;; Both differ from 12 and 72 by about $10^{-14}$, the rounding of the transform. Without the metadata the length is
;; needed; with `:norm :ortho` coefficients the values do not change:

(nth (s/fft-amplitude (vec tones-fft) {:n 256}) 28)

(nth (s/fft-magnitude (t/fft tones {:norm :ortho})) 28)

;; Without metadata, `:n` and `:nyquist?` a one-sided spectrum is ambiguous:

(try (s/fft-amplitude (vec tones-fft)) (catch Exception e (ex-message e)))

;; The energy sums to $N$ times the sum of squares of the signal (Parseval), up to rounding:

[(/ (reduce + (s/fft-energy tones-fft)) 256.0) (reduce + (map #(* % %) tones))]

(book/examples
 (s/fft-magnitude (t/fft [1.0 0.0 -1.0 0.0]))
 (s/fft-amplitude (t/fft [1.0 0.0 -1.0 0.0]))
 (s/fft-energy (t/fft [1.0 0.0 -1.0 0.0]))
 (s/fft-power (t/fft [1.0 0.0 -1.0 0.0]))
 (s/fft-amplitude [[0.0 0.0] [2.0 0.0] [0.0 0.0]] {:kind :real :n 4})
 (s/fft-amplitude [[0.0 0.0] [2.0 0.0] [0.0 0.0]] {:kind :real :nyquist? true})
 (s/fft-amplitude [[0.0 0.0] [2.0 0.0] [0.0 0.0] [2.0 0.0]] {:kind :complex}))

;; ## Periodogram

(book/defined-functions "Periodogram" '[periodogram])

;; The spectrum of a noisy signal fluctuates: the error of each bin is as large as its value, whatever the length of the
;; signal. Welch's method trades frequency resolution for a stable estimate: it splits the signal into overlapping
;; segments of $L$ samples, multiplies each by a window $w$, computes the spectrum of every segment and averages them.
;; The density of a segment $x^{(j)}$:
;;
;; $$S^{(j)}_k = \frac{c_k \left|\sum_{n=0}^{L-1} w_n x^{(j)}_n e^{-2\pi i k n / L}\right|^2}{f_s \sum_n w_n^2}$$
;;
;; and the estimate is the mean (or the median) over the segments. The frequency resolution is $f_s / L$. It equals
;; `scipy.signal.welch` with `detrend=False`. The default window is a Gaussian window of $\min(N, 256)$ samples (scipy
;; uses Hann); pass `:window` from `fastmath.kernel/window`.
;;
;; The calls:
;;
;; * `(periodogram xs)` - the power spectral density, mean of the segments; returns a map.
;; * `(periodogram xs options)` - the estimate with `:method`, `:average` and the options of `stft`; returns a map.
;;
;; The returned map:
;;
;; * `:freqs` - the frequencies of the bins, $L/2 + 1$ values;
;; * `:spectrum` - the averaged values.

(book/parameters [{:name "`xs`" :meaning "the signal" :values "numbers, at least the window length"}
                  {:name "`:method`" :meaning "the quantity of each segment"
                   :values "`:psd` (default), `:power`, `:energy`, `:magnitude`, `:amplitude`, `:asd`, `:phase`, `:real`, `:imag` - as in [STFT](#short-time-fourier-transform); not `:complex`"}
                  {:name "`:average`" :meaning "how the segments are combined"
                   :values "`:mean` (default); `:median` - robust to bursts; `:umedian` - the median divided by its bias for the number of segments (scipy `average='median'`), the level of the mean for noise"}
                  {:name "`:db?`" :meaning "convert the average to decibels" :values "as in `spectrum`"}
                  {:name "`:window`, `:overlap`, `:fs`, `:spectrum`, `:norm`" :meaning "the segments and their transform" :values "as in [STFT](#short-time-fourier-transform)"}])

;; A sine of amplitude 1 at 50 Hz in white noise of standard deviation 1, ten seconds at 1000 Hz. The one-sided density
;; of the noise is $2\sigma^2/f_s = 0.002$:

(def rng (r/rng :mersenne 42))

(def noisy-tone (let [tone (s/waveform :sine {:f 50.0})]
                  (mapv (fn [i] (+ (tone (/ i 1000.0)) (r/grandom rng))) (range 10000))))

(def noisy-spectrum (s/spectrum noisy-tone {:fs 1000.0 :method :psd}))

(def noisy-welch (s/periodogram noisy-tone {:fs 1000.0 :window (k/window :hann 256)}))

;; The density of the whole signal scatters over two decades around 0.002; the periodogram of 77 segments of 256
;; samples is smooth, with the tone at 50 Hz well above the noise:

(charts/arrange [(charts/series [["spectrum :psd" (map vector (:freqs noisy-spectrum) (:spectrum noisy-spectrum))]]
                                {:markers? false :log-y? true :floor 1.0e-7 :y-domain [1.0e-7 10.0]
                                 :title "Density of the whole signal" :x "frequency (Hz)" :y "PSD (log scale)"})
                 (charts/series [["periodogram" (map vector (:freqs noisy-welch) (:spectrum noisy-welch))]]
                                {:markers? false :log-y? true :y-domain [1.0e-7 10.0]
                                 :title "Periodogram, Hann window of 256" :x "frequency (Hz)" :y "PSD (log scale)"})]
                {:height 360})

;; The mean level of the noise bins above 100 Hz is close to 0.002:

(let [noise (keep (fn [[f v]] (when (> f 100.0) v)) (map vector (:freqs noisy-welch) (:spectrum noisy-welch)))]
  (/ (reduce + noise) (count noise)))

;; #### Window, overlap, average

;; A longer window narrows the peak of the tone and raises the scatter; the median ignores short bursts but is lower
;; than the mean for noise, `:umedian` corrects it. Five settings on the same signal, in dB:

(def welch-settings
  [["Gaussian 256 (default)" {}]
   ["Hann 64" {:window (k/window :hann 64)}]
   ["Hann 1024" {:window (k/window :hann 1024)}]
   ["Hann 256, :median" {:window (k/window :hann 256) :average :median}]
   ["Hann 256, :umedian, overlap 0.75" {:window (k/window :hann 256) :average :umedian :overlap 0.75}]])

(charts/series-panels (for [[nm opts] welch-settings]
                        (let [{:keys [freqs spectrum]} (s/periodogram noisy-tone (merge {:fs 1000.0 :db? true} opts))]
                          [nm [["periodogram" (map vector freqs spectrum)]
                               ["noise level" [[0.0 -27.0] [500.0 -27.0]]]]]))
                      {:markers? false :title "Periodograms of the noisy tone with five settings"
                       :x "frequency (Hz)" :y "PSD (dB)"})

;; The line marks the noise level, $10 \log_{10} 0.002 \approx -27$ dB; the plain median lies about 1.5 dB below it.

(book/examples
 (:spectrum (s/periodogram [1.0 0.0 -1.0 0.0 1.0 0.0 -1.0 0.0] {:window [1.0 1.0 1.0 1.0] :method :power}))
 (:freqs (s/periodogram [1.0 0.0 -1.0 0.0 1.0 0.0 -1.0 0.0] {:window [1.0 1.0 1.0 1.0] :fs 4.0}))
 (:spectrum (s/periodogram [1.0 0.0 -1.0 0.0 1.0 0.0 -1.0 0.0] {:window [1.0 1.0 1.0 1.0] :method :amplitude :average :median})))

;; ## Short-time Fourier transform

(book/defined-functions "Short-time Fourier transform" '[stft])

;; The short-time Fourier transform (STFT) shows how the spectrum changes in time: the spectrum of each windowed
;; segment, drawn as a spectrogram (time on x, frequency on y, value as colour). Segments of $L$ samples (the window
;; length) start every $H = \operatorname{round}((1 - o) L)$ samples for the overlap $o$; the last partial segment is
;; dropped. The value of a bin of a segment, with the window $w$:
;;
;; $$Z^{(j)}_k = \sum_{n=0}^{L-1} w_n x_{jH + n} e^{-2\pi i k n / L}$$
;;
;; scaled as in [Spectrum](#spectrum) with the window taken into account: `:power` is $c_k |Z_k|^2 / (\sum w_n)^2$, `:psd`
;; is $c_k |Z_k|^2 / (f_s \sum w_n^2)$, `:amplitude` is $c_k |Z_k| / \sum w_n$. A long window resolves close frequencies
;; and blurs time; a short one the opposite: the time resolution is about $L / f_s$, the frequency resolution
;; $f_s / L$.
;;
;; The calls:
;;
;; * `(stft xs)` - the power of segments of a Gaussian window of $\min(N, 256)$ samples, overlap 0.5; returns a map.
;; * `(stft xs options)` - the STFT with `:window`, `:overlap`, `:fs`, `:method`, `:db?`; returns a map.
;;
;; The returned map:
;;
;; * `:N` - the number of samples of the signal;
;; * `:spectrum` - a vector of spectra, one per segment;
;; * `:freqs` - the frequencies of the bins, $L/2 + 1$ values;
;; * `:times` - the times of the segment centres, $(L/2 + jH)/f_s$.

(book/parameters [{:name "`xs`" :meaning "the signal" :values "numbers, at least the window length"}
                  {:name "`:window`" :meaning "the window $w$, its length is $L$" :values "a sequence of numbers, e.g. `(fastmath.kernel/window :hann 256)`; default a Gaussian window of $\\min(N, 256)$"}
                  {:name "`:overlap`" :meaning "the overlap $o$ of consecutive segments" :values "from 0 (inclusive) to 1 (exclusive), default 0.5"}
                  {:name "`:fs`" :meaning "the sample rate $f_s$" :values "a positive number (default 1.0)"}
                  {:name "`:method`" :meaning "the quantity of each bin"
                   :values "`:power` (default), `:psd`, `:asd`, `:energy`, `:magnitude`, `:amplitude` - scaled as above; `:phase`, `:real`, `:imag`, `:complex` - the coefficients $Z_k$"}
                  {:name "`:db?`" :meaning "convert to decibels" :values "as in `spectrum`"}
                  {:name "`:spectrum`, `:norm`" :meaning "passed to `fft`" :values "as in `spectrum`"}])

;; A linear chirp from 20 Hz to 400 Hz over two seconds, with a 100 Hz tone in the second half, sampled at 1000 Hz:

(def chirp-and-tone
  (let [sweep (s/chirp :linear {:f0 20.0 :f1 400.0 :time 2.0})
        tone (s/waveform :sine {:f 100.0 :amplitude 0.5})]
    (s/sample-waveform (fn [t] (+ (sweep t) (if (>= t 1.0) (tone t) 0.0))) 1000.0 2.0)))

(def chirp-stft (s/stft chirp-and-tone {:fs 1000.0 :window (k/window :hann 128) :overlap 0.75}))

(charts/spectrogram chirp-stft {:db? true :db-range 60.0 :signal chirp-and-tone :fs 1000.0
                                :title "Spectrogram of a chirp and a tone, Hann window of 128 (fs = 1000 Hz)"
                                :x "time (s)" :y "frequency (Hz)"})

;; The map holds 59 segments of 65 bins:

[(count (:spectrum chirp-stft)) (count (:freqs chirp-stft)) (take 3 (:times chirp-stft))]

;; #### Window length

;; A window of 32 samples follows the chirp sharply but smears the tone over 30 Hz; a window of 512 samples resolves the
;; tone and blurs the start of the tone and the slope of the chirp:

(charts/arrange (for [L [32 512]]
                  (charts/spectrogram (s/stft chirp-and-tone {:fs 1000.0 :window (k/window :hann L) :overlap 0.75})
                                      {:db? true :db-range 60.0 :title (str "Hann window of " L) :x "time (s)" :y "frequency (Hz)"
                                       :width 500}))
                {:height 400})

;; #### Methods

;; `:amplitude` reads the amplitude of a stationary tone in each segment: the tone of amplitude 0.5 in the segment
;; centred at 1.5 s, where the chirp is far away at 305 Hz. 100 Hz lies between the bins 12 and 13 (the bin spacing is
;; $1000/128 = 7.8$ Hz), so the nearest bins read less than 0.5:

(def amplitude-stft (s/stft chirp-and-tone {:fs 1000.0 :window (k/window :hann 128) :overlap 0.75 :method :amplitude}))

(def segment-at-1-5 (count (take-while #(< % 1.5) (:times amplitude-stft))))

[(nth (:times amplitude-stft) segment-at-1-5) (subvec (nth (:spectrum amplitude-stft) segment-at-1-5) 11 15)]

(book/examples
 (count (:times (s/stft (range 1000) {:window (k/window :hann 100) :overlap 0.0})))
 (count (:times (s/stft (range 1000) {:window (k/window :hann 100) :overlap 0.5})))
 (count (:freqs (s/stft (range 1000) {:window (k/window :hann 100)})))
 (first (:times (s/stft (range 1000) {:window (k/window :hann 100) :fs 100.0}))))

;; ## Analytic signal

(book/defined-functions "Analytic signal" '[hilbert amplitude-envelope instantaneous-phase instantaneous-frequency])

;; The analytic signal turns a real oscillation into a rotating complex number, whose length is the envelope and whose
;; angle is the phase: use it to demodulate an amplitude-modulated signal, to follow the frequency of one component and
;; to measure the attack and decay of a sound. It is
;;
;; $$z(t) = x(t) + i\, \mathcal{H}[x](t)$$
;;
;; where the Hilbert transform $\mathcal{H}$ shifts every component by $-90°$ ($\cos \to \sin$). It is computed with the
;; FFT: the negative frequencies are removed and the positive ones doubled, as `scipy.signal.hilbert`. Then
;;
;; $$a(t) = |z(t)|, \qquad \phi(t) = \arg z(t), \qquad f(t) = \frac{1}{2\pi} \frac{d\phi}{dt}$$
;;
;; are the amplitude envelope, the instantaneous phase and the instantaneous frequency; the derivative is the difference
;; of consecutive unwrapped phases times $f_s$. They have a meaning for one oscillating component (a narrow band); the
;; FFT treats the signal as periodic, so the ends are disturbed.
;;
;; The calls:
;;
;; * `(hilbert xs)` - the analytic signal; returns a vector of `Vec2`.
;; * `(amplitude-envelope xs)` - $a$; returns a vector of doubles.
;; * `(instantaneous-phase xs)` - $\phi$ unwrapped (continuous); returns a vector of doubles.
;; * `(instantaneous-phase xs unwrap?)` - $\phi$, unwrapped or in $[-\pi, \pi]$; returns a vector of doubles.
;; * `(instantaneous-frequency xs)` - $f$ in cycles per sample; returns a vector of $N - 1$ doubles.
;; * `(instantaneous-frequency xs fs)` - $f$ in the units of `fs`; returns a vector of $N - 1$ doubles.

(book/parameters [{:name "`xs`" :meaning "the real signal $x$" :values "numbers, not empty"}
                  {:name "`unwrap?`" :meaning "remove the jumps of $2\\pi$" :values "`true` (default) - continuous phase; `false` - the argument in $[-\\pi, \\pi]$"}
                  {:name "`fs`" :meaning "the sample rate" :values "a positive number (default 1.0, cycles per sample)"}])

;; A 50 Hz carrier modulated at 2 Hz between the amplitudes 0.5 and 1.5, one second at 1000 Hz; the envelope follows the
;; modulation, apart from the ends:

(def am-signal (s/sample-waveform (s/waveform :sine {:f 50.0 :amplitude (fn [t] (+ 1.0 (* 0.5 (m/sin (* m/TWO_PI 2.0 t)))))})
                                  1000.0 1.0))

(def am-envelope (s/amplitude-envelope am-signal))

(charts/overlay [["signal" am-signal] ["amplitude-envelope" am-envelope]]
                {:fs 1000.0 :title "Amplitude-modulated 50 Hz carrier and its envelope" :x "time (s)" :y "x"})

;; The phase grows by $2\pi \cdot 50$ per second when unwrapped; wrapped, it saws between $-\pi$ and $\pi$:

(charts/series [["unwrapped" (map-indexed (fn [i p] [(/ i 1000.0) p]) (take 100 (s/instantaneous-phase am-signal)))]
                ["wrapped" (map-indexed (fn [i p] [(/ i 1000.0) p]) (take 100 (s/instantaneous-phase am-signal false)))]]
               {:markers? false :title "Instantaneous phase of the carrier, the first 0.1 s" :x "time (s)" :y "phase (rad)"})

;; The instantaneous frequency of a linear chirp from 50 Hz to 150 Hz follows the sweep:

(def chirp-50-150 (s/sample-waveform (s/chirp :linear {:f0 50.0 :f1 150.0}) 1000.0 1.0))

(charts/series [["instantaneous-frequency" (map-indexed (fn [i f] [(/ i 1000.0) f]) (s/instantaneous-frequency chirp-50-150 1000.0))]
                ["50 + 100 t" [[0.0 50.0] [1.0 150.0]]]]
               {:markers? false :title "Instantaneous frequency of a linear chirp" :x "time (s)" :y "frequency (Hz)"})

;; The real part of the analytic signal is the signal, up to the rounding of the transform:

(reduce max (map (fn [z x] (abs (- (first z) x))) (s/hilbert am-signal) am-signal))

(book/examples
 (s/hilbert [1.0 0.0 -1.0 0.0])
 (s/amplitude-envelope [1.0 0.0 -1.0 0.0])
 (s/instantaneous-phase [1.0 0.0 -1.0 0.0])
 (s/instantaneous-phase [1.0 0.0 -1.0 0.0] false)
 (s/instantaneous-frequency [1.0 0.0 -1.0 0.0])
 (s/instantaneous-frequency [1.0 0.0 -1.0 0.0] 4.0))

;; ## Resampling and zero phase

(book/defined-functions "Resampling and zero phase" '[resample zero-phase])

;; Both functions edit the spectrum and transform back. `resample` changes the number of samples of a signal (a new
;; sample rate for the same duration) by padding or truncating its spectrum, the ideal interpolation of a periodic
;; band-limited signal, as `scipy.signal.resample`. `zero-phase` keeps the magnitude of every component and sets its phase
;; to zero: the result is the symmetric signal with the same magnitude spectrum, concentrated at the first sample, for
;; example the autocorrelation-like shape of an impulse response:
;;
;; $$\operatorname{zero-phase}(x)_n = \frac{1}{N} \sum_{k=0}^{N-1} |X_k|\, e^{2\pi i k n / N}$$
;;
;; The calls:
;;
;; * `(resample xs nsize)` - `nsize` samples over the same duration; returns a vector of doubles.
;; * `(zero-phase xs)` - the signal with zero phases; returns a vector of doubles.

(book/parameters [{:name "`xs`" :meaning "the real signal" :values "numbers, not empty"}
                  {:name "`nsize`" :meaning "the number of samples of the result" :values "a positive integer; the length of `xs` returns the signal"}])

;; Eight samples of one period of a sine resampled to 64 lie on the sine; a ramp is not periodic, so its resampled
;; version rings at the jump from its end back to its start:

(def sine-8 (s/sample-waveform (s/waveform :sine) 8.0))

(def ramp-8 [0.0 1.0 2.0 3.0 4.0 5.0 6.0 7.0])

(charts/arrange [(charts/series [["resampled to 64" (map-indexed (fn [i x] [(/ i 64.0) x]) (s/resample sine-8 64))]
                                 ["8 samples" (map-indexed (fn [i x] [(/ i 8.0) x]) sine-8)]]
                                {:title "Sine, 8 samples resampled to 64" :x "time (s)" :y "x"})
                 (charts/series [["resampled to 64" (map-indexed (fn [i x] [(/ i 64.0) x]) (s/resample ramp-8 64))]
                                 ["8 samples" (map-indexed (fn [i x] [(/ i 8.0) x]) ramp-8)]]
                                {:title "Ramp, 8 samples resampled to 64" :x "time (s)" :y "x"})]
                {:height 360})

;; The decaying impulse response $0.7^n$ and its zero-phase version: the same magnitude spectrum, symmetric about the
;; first sample (the sample $n$ equals the sample $N - n$):

(def decay (mapv (fn [n] (m/pow 0.7 n)) (range 32)))

(def decay-zero-phase (s/zero-phase decay))

(charts/arrange [(charts/stems decay {:title "0.7^n" :x "n" :y "x"})
                 (charts/stems decay-zero-phase {:title "zero-phase" :x "n" :y "x"})]
                {:height 330})

;; The magnitudes agree up to rounding:

(reduce max (map (fn [a b] (abs (- a b))) (:spectrum (s/spectrum decay)) (:spectrum (s/spectrum decay-zero-phase))))

(book/examples
 (s/resample [0.0 1.0 0.0 -1.0] 8)
 (s/resample [0.0 1.0 0.0 -1.0] 2)
 (s/zero-phase [1.0 0.0 0.0 0.0])
 (s/zero-phase [0.0 1.0 0.0 0.0]))

;; ## Comparison

;; Four estimates of the spectral density of the noisy tone above (true noise density 0.002): the density of the whole
;; signal (`spectrum :psd`) and three periodograms. The error of an estimate is its distance from the true level in dB
;; over the bins away from the tone (more than 20 Hz from 50 Hz): the RMS and the largest absolute error.

(def psd-estimates
  [["spectrum :psd" (s/spectrum noisy-tone {:fs 1000.0 :method :psd})]
   ["periodogram, Gaussian 256" (s/periodogram noisy-tone {:fs 1000.0})]
   ["periodogram, Hann 256" (s/periodogram noisy-tone {:fs 1000.0 :window (k/window :hann 256)})]
   ["periodogram, Hann 256, :umedian" (s/periodogram noisy-tone {:fs 1000.0 :window (k/window :hann 256) :average :umedian})]])

(charts/series-panels (for [[nm {:keys [freqs spectrum]}] psd-estimates]
                        [nm [["PSD" (map vector freqs spectrum)]]])
                      {:markers? false :log-y? true :floor 1.0e-7 :y-domain [1.0e-7 10.0]
                       :title "Spectral density estimates of a 50 Hz tone in white noise (true noise level 0.002)"
                       :x "frequency (Hz)" :y "PSD (log scale)"})

(defn db-errors
  "RMS and largest absolute difference in dB between the estimate and the level 0.002, over the bins more than 20 Hz
  from 50 Hz (DC and Nyquist excluded)."
  [{:keys [freqs spectrum]}]
  (let [errors (for [[f v] (map vector freqs spectrum)
                     :when (and (> (abs (- f 50.0)) 20.0) (< 0.0 f 500.0))]
                 (abs (* 10.0 (m/log10 (/ v 0.002)))))]
    {"RMS error (dB)" (m/sqrt (/ (reduce + (map #(* % %) errors)) (count errors)))
     "max error (dB)" (reduce max errors)}))

(def psd-errors (for [[nm est] psd-estimates] [nm (db-errors est)]))

(charts/error-dots psd-errors {:title "Errors of the density estimates in dB" :x "absolute error in dB (log scale)"})

;; The density of the whole signal has the finest resolution (0.1 Hz) and an RMS error of about 6 dB; the periodograms
;; stay below 1 dB RMS and about 2 dB at worst. The median is less precise than the mean for pure noise, its gain is
;; robustness to bursts.

;; ## Use cases

;; #### A weak tone in noise

;; Find a tone ten times weaker than the noise:
;;
;; 1. Generate the signal: a sine of amplitude 0.1 at 123 Hz in white noise of standard deviation 1, 20 seconds at
;;    1000 Hz.
;; 2. Compute the periodogram with a long window for a fine resolution.
;; 3. Take the frequency of the highest bin.
;;
;; Step 1:

(def weak-tone (let [tone (s/waveform :sine {:f 123.0 :amplitude 0.1})
                     rng (r/rng :mersenne 7)]
                 (mapv (fn [i] (+ (tone (/ i 1000.0)) (r/grandom rng))) (range 20000))))

;; Step 2, a Hann window of 2048 samples (resolution 0.49 Hz):

(def weak-welch (s/periodogram weak-tone {:fs 1000.0 :window (k/window :hann 2048) :db? true}))

(charts/series [["periodogram" (map vector (:freqs weak-welch) (:spectrum weak-welch))]]
               {:markers? false :title "Periodogram of a 0.1 amplitude tone in unit noise" :x "frequency (Hz)" :y "PSD (dB)"})

;; Step 3, the peak is within one bin of 123 Hz:

(first (apply max-key second (map vector (:freqs weak-welch) (:spectrum weak-welch))))

;; #### When does a tone start?

;; Find the moment a 100 Hz tone enters the chirp signal above:
;;
;; 1. Compute the STFT power with a short window.
;; 2. Follow the power of the bin nearest to 100 Hz over the segments.
;; 3. Take the first segment whose power rises above a threshold.
;;
;; Step 1, a Hann window of 64 samples (64 ms) with overlap 0.875:

(def onset-stft (s/stft chirp-and-tone {:fs 1000.0 :window (k/window :hann 64) :overlap 0.875}))

;; Step 2, the bin of 100 Hz is $100 / (1000/64) = 6.4$, so bin 6:

(def tone-track (map (fn [t spectrum] [t (nth spectrum 6)]) (:times onset-stft) (:spectrum onset-stft)))

(charts/series [["power at 93.75 Hz" tone-track]]
               {:markers? false :title "Power of the bin nearest to 100 Hz" :x "time (s)" :y "power"})

;; The peak near 0.39 s is the chirp passing 94 Hz; the tone raises the bin to about 0.1 from 1 s on. Step 3, the
;; first segment after the chirp (later than 0.6 s) above half of that level:

(first (filter (fn [[t p]] (and (> t 0.6) (> p 0.05))) tone-track))

;; The tone starts at 1 s; the found segment, centred 8 ms later, holds 40 of its first samples.

;; ## Reference

(reference/reference)
