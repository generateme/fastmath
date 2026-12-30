^:kindly/hide-code
(ns signal.filters
  (:require [fastmath.signal :as s]
            [fastmath.signal.fir :as fir]
            [fastmath.signal.iir :as iir]
            [fastmath.signal.biquad :as bq]
            [fastmath.kernel :as k]
            [fastmath.complex :as cplx]
            [fastmath.random :as r]
            [fastmath.core :as m]
            [fastmath.vector :as v]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.signal 'fastmath.signal.fir 'fastmath.signal.iir 'fastmath.signal.biquad)

;; # Filters {.unnumbered}

;; A filter keeps some frequencies of a signal and removes others: it removes noise above the band of interest, a drift
;; below it, a mains hum at one frequency, or splits a sound into bands. A filter is designed first (its coefficients)
;; and then applied to a signal. This page covers:
;;
;; * **A test sound**: the sound every filter of this page is applied to.
;; * **Convolution and correlation**: `convolve`, `correlate` and their FFT versions, the operations behind FIR filters
;;   and delay estimation.
;; * **Applying filters**: `filter-signal`, `filter-filter-signal`, `lfilter`, `filter-signal-1`, `reset-IIR!` and
;;   `unit-impulse`: causal, centred and zero-phase filtering, impulse responses.
;; * **FIR filters**: `firwin`, `firgain`, `gammatone`, `response` and the helpers of `fastmath.signal.fir`.
;; * **IIR filters**: Butterworth, Chebyshev, Bessel and biquad designs of `fastmath.signal.iir`, second order sections,
;;   responses, poles and zeros.
;; * **Biquad coefficients**: the Audio EQ Cookbook filters of `fastmath.signal.biquad` and the conversions of bandwidth,
;;   quality factor and shelf slope.
;; * **Smoothing**: `savgol-filter`, `moving-average-filter`, `kernel-smoothing-filter`.
;; * **Comparison**: six low-pass designs with the same cutoff.
;; * **Use cases**: removing a mains hum, the delay between two signals and smoothing a noisy curve without edge bias.
;;
;; Frequency responses are drawn in dB on a logarithmic frequency axis; the decibels and the frequency of a bin are on
;; the [overview](signal.overview.html). Every filter shown with a player filters the same [test sound](#a-test-sound), so the
;; responses can be compared by ear; the sounds play at 20000 Hz for 2 seconds.

(require '[fastmath.signal :as s]
         '[fastmath.signal.fir :as fir]
         '[fastmath.signal.iir :as iir]
         '[fastmath.signal.biquad :as bq])

;; ## A test sound

;; One second of a 110 Hz sawtooth plucked twice, with harmonics up to the Nyquist frequency, then one second of white
;; noise, which holds all frequencies equally, so a filter colours it with its own response:

(def test-sound
  (let [pluck (s/waveform :saw {:f 110.0 :amplitude (fn [t] (* 0.5 (m/exp (* -4.0 (m/frac (* 2.0 t))))))})
        rng (r/rng :mersenne 21)]
    (into (s/sample-waveform pluck 20000.0 1.0) (repeatedly 20000 #(* 0.12 (r/grandom rng))))))

(charts/series [["test sound" (map-indexed (fn [i x] [(/ i 20000.0) x]) test-sound)]]
               {:markers? false :title "Test sound: a plucked sawtooth, then white noise" :x "time (s)" :y "x"})

(charts/audio test-sound {:fs 20000})

;; ## Convolution and correlation

(book/defined-functions "Convolution and correlation" '[convolve correlate fft-convolve fft-correlate])

;; Convolution slides one signal over the other, reversed, and sums the products: applying an FIR filter $h$ to a
;; signal $x$ is their convolution. Correlation slides without reversing: it measures how similar two signals are at
;; each shift, so its peak gives the delay between them. For signals of lengths $N_1$ and $N_2$, zero outside:
;;
;; $$(x * h)_n = \sum_{m} x_m h_{n - m}, \qquad n = 0, \dots, N_1 + N_2 - 2$$
;;
;; $$(x \star y)_n = \sum_{m} x_{m + n - (N_2 - 1)} y_m$$
;;
;; The correlation of `x` with `y` is the convolution of `x` with the reversed `y`, as `scipy.signal.correlate`. The
;; mode chooses the part of the full result:
;;
;; * `:full` - all $N_1 + N_2 - 1$ values;
;; * `:same` - $N_1$ values centred on the full result, the length of the first signal;
;; * `:valid` - the $|N_1 - N_2| + 1$ values computed without the zeros outside.
;;
;; The direct versions take time proportional to $N_1 N_2$; the FFT versions to $N \log N$ for $N = N_1 + N_2 - 1$, faster
;; for long signals, equal up to rounding.
;;
;; The calls:
;;
;; * `(convolve sig1 sig2)`, `(convolve sig1 sig2 mode)` - the convolution; returns a vector.
;; * `(correlate sig1 sig2)`, `(correlate sig1 sig2 mode)` - the correlation; returns a vector.
;; * `(fft-convolve sig1 sig2)`, `(fft-convolve sig1 sig2 mode)` - the convolution by FFT; returns a vector.
;; * `(fft-correlate sig1 sig2)`, `(fft-correlate sig1 sig2 mode)` - the correlation by FFT; returns a vector.

(book/parameters [{:name "`sig1`, `sig2`" :meaning "the signals $x$ and $h$ (or $y$)" :values "numbers, not empty"}
                  {:name "`mode`" :meaning "the part of the result" :values "`:full` (default, alias `:all`), `:same` (alias `:first`), `:valid` - as above"}])

;; The three modes of the convolution of `[1 2 3]` with `[0 1 0.5]`:

[(s/convolve [1 2 3] [0 1 0.5]) (s/convolve [1 2 3] [0 1 0.5] :same) (s/convolve [1 2 3] [0 1 0.5] :valid)]

;; The correlation does not reverse the second signal:

(s/correlate [1 2 3] [0 1 0.5])

;; The FFT versions agree with the direct ones up to rounding, here on 2000 random samples:

(def random-pair (let [rng (r/rng :mersenne 3)] [(vec (repeatedly 1000 #(r/grandom rng))) (vec (repeatedly 1000 #(r/grandom rng)))]))

[(reduce max (map (fn [a b] (abs (- a b))) (apply s/convolve random-pair) (apply s/fft-convolve random-pair)))
 (reduce max (map (fn [a b] (abs (- a b))) (apply s/correlate random-pair) (apply s/fft-correlate random-pair)))]

;; A rectangular pulse convolved with itself is a triangle; correlated with a copy delayed by 20 samples, the peak sits
;; 20 samples before the centre of the full result:

(def pulse (concat (repeat 10 0.0) (repeat 20 1.0) (repeat 30 0.0)))

(def delayed-pulse (concat (repeat 20 0.0) pulse))

(charts/arrange [(charts/stems (s/convolve pulse pulse) {:title "Pulse convolved with itself" :x "n" :y "x * x"})
                 (charts/stems (s/correlate pulse delayed-pulse) {:title "Pulse correlated with the delayed pulse" :x "n" :y "x ⋆ y"})]
                {:height 330})

(book/examples
 (s/convolve [1 1] [1 1])
 (s/convolve [1 2 3 4] [1 1] :valid)
 (s/fft-convolve [1 1] [1 1])
 (s/correlate [1 2 3] [1 2 3] :same)
 (s/fft-correlate [1 2 3] [1 2 3] :same))

;; ## Applying filters

(book/defined-functions "Applying filters" '[filter-signal filter-filter-signal lfilter filter-signal-1 reset-IIR! unit-impulse])

;; The same filter can be applied in three ways, which differ in the delay of the output:
;;
;; * **Causal** - the output at $n$ uses only the input up to $n$, as a real-time system: `lfilter` (coefficients $b$,
;;   $a$), `filter-signal` and `filter-signal-1` with an IIR filter. The output is delayed (by $(M-1)/2$ samples for a
;;   symmetric FIR filter of $M$ taps).
;; * **Centred** - `filter-signal` with FIR coefficients: the `:same` convolution, no delay for a symmetric filter.
;; * **Zero-phase** - `filter-filter-signal`: the filter forward, then backward, so the phase shifts cancel and the
;;   magnitude response is squared; for offline processing.
;;
;; `lfilter` computes the difference equation of the rational transfer function $B(z)/A(z)$, as `scipy.signal.lfilter`:
;;
;; $$a_0 y_n = \sum_{j=0}^{M} b_j x_{n-j} - \sum_{j=1}^{K} a_j y_{n-j}$$
;;
;; An FIR filter has $a = [1]$. The impulse response, the output for the unit impulse $\delta_n$ (`unit-impulse`),
;; characterizes a filter; the filter coefficients of an FIR filter are its impulse response.
;;
;; IIR filters of `fastmath.signal.iir` are mutable objects: each sample changes their state, which carries over to the
;; next call. Reset them with `reset-IIR!` before filtering another signal. `filter-filter-signal` resets the filter
;; itself, before each pass; `:reset? false` starts the first one from the current state. Without padding, both passes of `filter-filter-signal` start from zero,
;; so the ends of the output show the transient of the filter; `:padlen` extends the signal (scipy pads by
;; $3 \max(\text{len}(a), \text{len}(b))$ with `:odd`) and moves the transient into the extension.
;;
;; The calls:
;;
;; * `(filter-signal FIR-or-IIR xs)` - centred (FIR) or causal (IIR) filtering; returns a vector of the length of `xs`.
;; * `(filter-filter-signal FIR-or-IIR xs)` - zero-phase filtering; returns a vector.
;; * `(filter-filter-signal FIR-or-IIR xs options)` - the same with `:padlen`, `:padtype` and `:reset?`; returns a vector.
;; * `(lfilter b a xs)` - causal filtering with the coefficients $b$, $a$; returns a vector of doubles.
;; * `(filter-signal-1 IIR)` - a function filtering one sample at a time; returns a function of a double.
;; * `(filter-signal-1 IIR x)` - the filtered sample `x`; returns a double.
;; * `(reset-IIR! IIR)` - resets the state; returns the same filter.
;; * `(unit-impulse n)`, `(unit-impulse n idx)` - $n$ samples, 1 at `idx` (default 0), 0 elsewhere; returns a vector of doubles.

(book/parameters [{:name "`FIR-or-IIR`" :meaning "the filter" :values "FIR coefficients (numbers, see [FIR filters](#fir-filters)) or an IIR filter (see [IIR filters](#iir-filters))"}
                  {:name "`IIR`" :meaning "an IIR filter" :values "a `Cascade` of `fastmath.signal.iir`"}
                  {:name "`xs`" :meaning "the signal" :values "numbers"}
                  {:name "`x`" :meaning "one sample" :values "a number"}
                  {:name "`b`" :meaning "the numerator coefficients $b_j$ (feed-forward)" :values "numbers, not empty"}
                  {:name "`a`" :meaning "the denominator coefficients $a_j$ (feedback)" :values "numbers, not empty, $a_0 \\ne 0$; `[1.0]` for an FIR filter"}
                  {:name "`:padlen`" :meaning "samples added at each end, removed after filtering" :values "an integer from 0 (default) to $N - 1$"}
                  {:name "`:padtype`" :meaning "the extension" :values "`:odd` (default) - point reflection around the edge sample (as scipy); `:even` - mirror without the edge sample; `:constant` - the edge value"}
                  {:name "`:reset?`" :meaning "reset an IIR filter before the first pass" :values "`true` (default) - the result does not depend on earlier use; `false` - continue from the current state"}
                  {:name "`n`" :meaning "the number of samples" :values "at least 1"}
                  {:name "`idx`" :meaning "the index of the impulse" :values "from 0 to $n - 1$ (default 0), or `:mid` for $\\lfloor n/2 \\rfloor$"}])

;; A pulse filtered four ways by a low-pass at 50 Hz (fs = 1000 Hz): the causal FIR filter of 41 taps is delayed by 20
;; samples, the centred one is not, the causal 4th order Butterworth filter is delayed and asymmetric, the zero-phase one
;; is symmetric and sharper:

(def lowpass-fir (fir/firwin {:taps 41 :cutoff 50.0 :fs 1000.0}))

(def lowpass-iir (iir/butterworth :lowpass 4 {:cutoff 50.0 :fs 1000.0}))

(def square-pulse (vec (concat (repeat 60 0.0) (repeat 80 1.0) (repeat 60 0.0))))

(def pulse-outputs
  [["pulse" square-pulse]
   ["lfilter, FIR" (s/lfilter lowpass-fir [1.0] square-pulse)]
   ["filter-signal, FIR (centred)" (s/filter-signal lowpass-fir square-pulse)]
   ["filter-signal, IIR (causal)" (s/filter-signal (s/reset-IIR! lowpass-iir) square-pulse)]
   ["filter-filter-signal, IIR" (s/filter-filter-signal lowpass-iir square-pulse)]])

(charts/overlay-panels (for [[nm ys] (rest pulse-outputs)] [nm [["pulse" square-pulse] ["output" ys]]])
                       {:fs 1000.0 :title "A pulse low-pass filtered four ways (fs = 1000 Hz)" :x "time (s)" :y "x"})

;; #### Impulse responses and state

;; The impulse response of the FIR filter is its taps; of the IIR filter a decaying oscillation:

(charts/arrange [(charts/stems (s/lfilter lowpass-fir [1.0] (s/unit-impulse 60)) {:title "FIR, 41 taps" :x "n" :y "h"})
                 (charts/stems (s/filter-signal (s/reset-IIR! lowpass-iir) (s/unit-impulse 60)) {:title "Butterworth, order 4" :x "n" :y "h"})]
                {:height 330})

;; The IIR filter keeps its state: a second impulse without a reset continues from the first call, after `reset-IIR!` it
;; starts again:

(take 3 (s/filter-signal lowpass-iir (s/unit-impulse 5)))

(take 3 (s/filter-signal (s/reset-IIR! lowpass-iir) (s/unit-impulse 5)))

;; `filter-filter-signal` resets the filter first, so the two calls agree; with `:reset? false` the second one starts from
;; the state the first one left:

(let [filtfilt (fn [options] (take 2 (s/filter-filter-signal lowpass-iir (range 1 20) options)))]
  {:first (filtfilt {}) :second (filtfilt {}) :continued (filtfilt {:reset? false})})

;; `filter-signal-1` filters sample by sample, for streams; the result equals `filter-signal`:

(let [f (s/filter-signal-1 (s/reset-IIR! lowpass-iir))]
  (= (mapv f square-pulse) (s/filter-signal (s/reset-IIR! lowpass-iir) square-pulse)))

;; #### Padding of the zero-phase filter

;; Without padding, both passes start from zero at the ends of a signal that does not start at zero, so the ends bend
;; towards zero; padding by 100 samples (`:odd`, `:even`, `:constant`) keeps them:

(def ramp-signal (mapv (fn [i] (+ 1.0 (* 0.01 i))) (range 200)))

(def ramp-outputs
  (for [[nm options] [["no padding" {}] [":odd" {:padlen 100}] [":even" {:padlen 100 :padtype :even}]
                      [":constant" {:padlen 100 :padtype :constant}]]]
    [nm (s/filter-filter-signal lowpass-iir ramp-signal options)]))

(charts/overlay-panels (for [[nm ys] ramp-outputs] [nm [["ramp" ramp-signal] ["output" ys]]])
                       {:title "Zero-phase filtering of a ramp without padding and with :padlen 100" :x "sample" :y "x"})

;; The three paddings differ by about a hundredth, visible in the difference between the output and the ramp: `:odd`
;; continues the slope, so the ramp passes unchanged, `:even` and `:constant` bend it at the ends:

(charts/series-panels (for [[nm ys] (rest ramp-outputs)] [nm [["output - ramp" (map-indexed vector (map - ys ramp-signal))]]])
                      {:markers? false :columns 1 :height 600 :title "Error of the zero-phase filter with three paddings"
                       :x "sample" :y "output - ramp"})

(book/examples
 (s/lfilter [0.5 0.5] [1.0] [1.0 2.0 3.0 4.0])
 (s/lfilter [1.0] [1.0 -0.5] [1.0 0.0 0.0 0.0])
 (s/filter-signal [0.25 0.5 0.25] [1.0 2.0 3.0 4.0])
 (s/filter-filter-signal [0.25 0.5 0.25] [1.0 2.0 3.0 4.0])
 (s/unit-impulse 4)
 (s/unit-impulse 5 :mid)
 (s/unit-impulse 5 3))

;; ## FIR filters

(book/defined-functions "FIR filters" '[fir/firwin fir/firgain fir/gammatone fir/response fir/firwin-cutoff fir/firwin-scale fir/firgain-shift])

;; A finite impulse response (FIR) filter is a vector of $M$ coefficients (taps) $h_n$, its own impulse response. FIR
;; filters are always stable and, when symmetric, have a linear phase (a pure delay): they keep the shape of a pulse.
;; They need more taps than an IIR filter for the same steepness. The frequency response at the frequency $f$ is
;;
;; $$H(f) = \sum_{n=0}^{M-1} h_n e^{-2\pi i f n / f_s}$$
;;
;; Three designs:
;;
;; * `firwin` - the window method, as `scipy.signal.firwin`: the ideal response of the pass bands (sums of sinc
;;   functions) multiplied by a window, for low pass, high pass, band pass and band stop filters. For a low pass with the
;;   cutoff $f_c$ (normalized $\nu_c = 2 f_c / f_s$) and the window $w$:
;;
;; $$h_n = w_n\, \nu_c \operatorname{sinc}\big(\nu_c (n - \tfrac{M-1}{2})\big)$$
;;
;; * `firgain` - the frequency sampling method, as `scipy.signal.firwin2`: a piecewise linear (or other interpolated) gain
;;   given at frequencies from 0 to $f_s/2$, transformed back to taps and windowed.
;; * `gammatone` - the gammatone filter of auditory models, as `scipy.signal.gammatone` with `ftype='fir'`, the sampled
;;   impulse response with the equivalent rectangular bandwidth $b = 1.019\,(24.7 + f_c / 9.26449)$ Hz and the order
;;   $p$, normalized:
;;
;; $$h(t) = t^{p-1} e^{-2\pi b t} \cos(2\pi f_c t)$$
;;
;; `response` evaluates $H$ at $N/2$ frequencies $k f_s / N$, from 0 to below the Nyquist frequency (as
;; `scipy.signal.freqz`). `firwin-cutoff`, `firwin-scale` and `firgain-shift` are the steps of the designs: the band
;; edges normalized to the Nyquist frequency, the scaling to unit gain and the linear phase terms.
;;
;; The calls:
;;
;; * `(fir/firwin opts)` - the filter of the options `:taps`, `:kind`, `:cutoff`, `:fs`, `:window`, `:p`, `:scale?`; returns
;;   a vector of doubles.
;; * `(fir/firwin taps kind opts)` - the same with the number of taps and the kind as arguments; returns a vector of doubles.
;; * `(fir/firgain opts)` - the filter of the options `:taps`, `:freq-gain-pairs`, `:fs`, `:window`, `:antisymmetric?`,
;;   `:interpolator`, `:nfreqs`; returns a vector of doubles.
;; * `(fir/firgain taps freq-gain-pairs opts)` - the same with the taps and the gains as arguments; returns a vector of doubles.
;; * `(fir/gammatone opts)` - the gammatone filter of `:cutoff`, `:fs`, `:order`, `:taps`; returns a vector of doubles.
;; * `(fir/response fir N)` - the response at $\lfloor N/2 \rfloor$ frequencies; returns a vector of `Vec2`.
;; * `(fir/firwin-cutoff kind cutoff fs)` - the pass band edges normalized to $f_s/2$, `[lo1 hi1 lo2 hi2 ...]`; returns a sequence.
;; * `(fir/firwin-scale h m cutoff scale?)` - the taps `h` at the positions `m` scaled to unit gain; returns a vector of doubles.
;; * `(fir/firgain-shift xs nyquist taps ftype)` - the linear phase terms at the frequencies `xs`; returns a sequence of `Vec2`.

(book/parameters [{:name "`taps`, `:taps`" :meaning "the number of coefficients $M$"
                   :values "a positive integer (`firwin` default from `:p`; `firgain` 15; `gammatone` $\\max(15, 0.015 f_s)$); `firwin` increases an even number by one for a filter passing the Nyquist frequency"}
                  {:name "`kind`, `:kind`" :meaning "`firwin`, `firwin-cutoff`: the type"
                   :values "`:lowpass` (default) - below the largest cutoff; `:highpass` - above the smallest cutoff; `:bandpass` - between consecutive cutoffs, starting with a pass band; `:bandstop` - stop bands between consecutive cutoffs, starting with a pass band at 0"}
                  {:name "`cutoff`, `:cutoff`" :meaning "the band edges $f_c$ (`gammatone`: the centre frequency)"
                   :values "a number or a sequence, each in $(0, f_s/2)$; default 0.1 (`gammatone` 1000.0)"}
                  {:name "`fs`, `:fs`" :meaning "the sample rate $f_s$" :values "a positive number (default 1.0; `gammatone` 16000.0, its bandwidth formula is in Hz)"}
                  {:name "`:window`" :meaning "the window $w$" :values "a name of `fastmath.kernel/window` (`:hann` default, `:hamming`, `:blackman`, ...), a window function or a sequence of $M$ coefficients"}
                  {:name "`:p`" :meaning "`firwin`: cycles of the largest cutoff below $f_s/2$ for the automatic number of taps" :values "a positive number (default 4): $M = \\lfloor p f_s / f_c \\rfloor$"}
                  {:name "`:scale?`, `scale?`" :meaning "scaling to unit gain"
                   :values "`true` (default) - at 0 for a pass band starting at 0, at $f_s/2$ for one ending there, else at the centre of the first pass band; `false` - none; a number from 0 to 1 - at that frequency normalized to $f_s/2$"}
                  {:name "`:freq-gain-pairs`, `freq-gain-pairs`" :meaning "`firgain`: the desired gain" :values "`[frequency gain]` pairs from 0 to $f_s/2$, increasing"}
                  {:name "`:antisymmetric?`" :meaning "`firgain`: the symmetry" :values "`false` (default) - types I and II; `true` - types III and IV (0 gain at 0, e.g. differentiators)"}
                  {:name "`:interpolator`" :meaning "`firgain`: the interpolation between the given gains" :values "`:linear` (default) or another method of `fastmath.interpolation`"}
                  {:name "`:nfreqs`" :meaning "`firgain`: the size of the frequency grid" :values "at least $M + 1$; default $1 + 2^{\\lceil \\log_2 1.25 M \\rceil}$ (scipy $1 + 2^{\\lceil \\log_2 M \\rceil}$)"}
                  {:name "`:order`" :meaning "`gammatone`: the order $p$" :values "a positive integer (default 4)"}
                  {:name "`fir`" :meaning "`response`: the taps" :values "numbers, not empty"}
                  {:name "`N`" :meaning "`response`: twice the number of frequencies" :values "a non-negative integer"}
                  {:name "`h`, `m`" :meaning "`firwin-scale`: the taps and their positions centred at 0" :values "sequences of numbers of the same length"}
                  {:name "`xs`, `nyquist`, `ftype`" :meaning "`firgain-shift`: the frequencies, $f_s/2$, the filter type" :values "numbers; a positive number; 1 to 4 (3 and 4 antisymmetric)"}])

;; Low pass filters at 2000 Hz (fs = 20000 Hz) with 15, 31 and 63 taps and the Hann window: more taps, a steeper
;; transition; the dashed lines mark the cutoff and -3 dB:

(def fir-taps (for [taps [15 31 63]] [(str taps " taps") (fir/firwin {:taps taps :cutoff 2000.0 :fs 20000.0})]))

(defn fir-panel
  "The gallery panel of the taps `h` (fs = 20000 Hz): the title, the response and the filtered test sound."
  [[nm h]]
  [nm (fir/response h 2048) (s/filter-signal h test-sound)])

(charts/response-gallery (map fir-panel fir-taps) {:fs 20000.0 :cutoff 2000.0 :y-domain [-100.0 5.0] :columns 3})

;; `fir-panel` computes the response of the taps with `fir/response` and filters the test sound with `filter-signal`.

;; The window trades the width of the transition for the level of the stop band:

(def fir-windows
  (for [w [:rectangular :hann :hamming :blackman]]
    [(name w) (fir/firwin {:taps 31 :cutoff 2000.0 :fs 20000.0 :window w})]))

(charts/response-gallery (map fir-panel fir-windows) {:fs 20000.0 :cutoff 2000.0 :y-domain [-120.0 5.0]})

;; #### Kinds

;; The four kinds with 101 taps: a low pass at 2000 Hz, a high pass at 4000 Hz, a band pass and a band stop between
;; 2000 Hz and 4000 Hz:

(def fir-kinds
  [["lowpass 2000" (fir/firwin {:taps 101 :kind :lowpass :cutoff 2000.0 :fs 20000.0})]
   ["highpass 4000" (fir/firwin {:taps 101 :kind :highpass :cutoff 4000.0 :fs 20000.0})]
   ["bandpass 2000-4000" (fir/firwin {:taps 101 :kind :bandpass :cutoff [2000.0 4000.0] :fs 20000.0})]
   ["bandstop 2000-4000" (fir/firwin {:taps 101 :kind :bandstop :cutoff [2000.0 4000.0] :fs 20000.0})]])

(charts/response-gallery (map fir-panel fir-kinds) {:fs 20000.0 :cutoff [2000.0 4000.0] :y-domain [-100.0 5.0]})

;; Without `:taps`, `:p` sets the length from the cutoff, $\lfloor 4 \cdot 20000 / 2000 \rfloor = 40$, and an even length
;; of a high pass grows by one:

[(count (fir/firwin {:cutoff 2000.0 :fs 20000.0})) (count (fir/firwin {:cutoff 2000.0 :fs 20000.0 :p 8}))
 (count (fir/firwin {:taps 40 :kind :highpass :cutoff 2000.0 :fs 20000.0}))]

;; `:scale?` normalizes the gain at the centre of the first pass band; without it the gain of a short filter is off:

[(cplx/abs (first (fir/response (fir/firwin {:taps 7 :cutoff 0.1}) 8)))
 (cplx/abs (first (fir/response (fir/firwin {:taps 7 :cutoff 0.1 :scale? false}) 8)))]

;; #### Arbitrary gain, gammatone

;; `firgain` follows a gain given by points, here a pass band to 2000 Hz falling linearly to 0 at 4000 Hz and a band
;; from 6000 Hz to 8000 Hz at half gain:

(def gain-points [[0.0 1.0] [2000.0 1.0] [4000.0 0.0] [6000.0 0.0] [6000.001 0.5] [8000.0 0.5] [8000.001 0.0] [10000.0 0.0]])

(def arbitrary-fir (fir/firgain {:taps 101 :freq-gain-pairs gain-points :fs 20000.0}))

(charts/series [["firgain, 101 taps" (map-indexed (fn [k z] [(* k (/ 20000.0 2048)) (cplx/abs z)]) (fir/response arbitrary-fir 2048))]
                ["desired gain" gain-points]]
               {:markers? false :title "firgain: a ramp and a half-gain band (fs = 20000 Hz)" :x "frequency (Hz)" :y "gain"})

(charts/audio (s/filter-signal arbitrary-fir test-sound) {:fs 20000})

;; Gammatone filters at 500, 1000 and 2000 Hz: their bandwidth grows with the frequency, as the bands of hearing:

(def gammatones (for [fc [500.0 1000.0 2000.0]] [(str "gammatone " (long fc) " Hz") (fir/gammatone {:cutoff fc :fs 20000.0})]))

(charts/response-gallery (map fir-panel gammatones) {:fs 20000.0 :y-domain [-60.0 5.0] :columns 3})

;; #### The helpers

;; The band edges of a band stop with three cutoffs, normalized to the Nyquist frequency: a pass band from 0, a stop
;; band, a pass band and a stop band to the Nyquist frequency:

(fir/firwin-cutoff :bandstop [100.0 200.0 300.0] 1000.0)

;; Three equal taps at the positions -1, 0, 1 scaled to unit gain at 0:

(fir/firwin-scale [1.0 1.0 1.0] [-1.0 0.0 1.0] [0.0 0.5] true)

;; The linear phase of a type I filter of 9 taps at three frequencies (Nyquist 0.5):

(fir/firgain-shift [0.0 0.1 0.2] 0.5 9 1)

(book/examples
 (fir/firwin {:taps 5 :cutoff 0.25})
 (fir/firwin 5 :highpass {:cutoff 0.25})
 (count (fir/firgain 9 [[0.0 1.0] [0.25 1.0] [0.3 0.0] [0.5 0.0]] {}))
 (count (fir/gammatone {:cutoff 1000.0 :fs 16000.0}))
 (fir/response [0.5 0.5] 4)
 (fir/firwin-cutoff :lowpass 0.1 1.0)
 (fir/firwin-cutoff :bandpass [0.1 0.2] 1.0))

;; ## IIR filters

(book/defined-functions "IIR filters" '[iir/butterworth iir/chebyshev iir/bessel iir/biquad iir/sos iir/sos-coeffs iir/direct-forms iir/response])

;; An infinite impulse response (IIR) filter feeds its output back, so a few coefficients give a steep response; the
;; price is a non-linear phase and a possible instability. Its transfer function is a ratio of polynomials in $z^{-1}$,
;; computed as a cascade of second order sections (biquads):
;;
;; $$H(z) = \prod_{j} \frac{b_{0j} + b_{1j} z^{-1} + b_{2j} z^{-2}}{1 + a_{1j} z^{-1} + a_{2j} z^{-2}}$$
;;
;; The response at the frequency $f$ is $H(e^{2\pi i f / f_s})$; the filter is stable when its poles (the roots of the
;; denominators) lie inside the unit circle. The classic designs, of the order $n$ ($n/2$ sections):
;;
;; * `butterworth` - maximally flat pass band, -3 dB at the cutoff, as `scipy.signal.butter`:
;;
;; $$|H(f)|^2 = \frac{1}{1 + (f/f_c)^{2n}} \quad \text{(analog prototype)}$$
;;
;; * `chebyshev` type I - a ripple of $r_p$ dB in the pass band, a steeper transition; type II - flat pass band, ripple
;;   in the stop band, at least $r_s$ dB attenuation from the cutoff on (the cutoff is the start of the stop band), as
;;   `cheby1`, `cheby2`;
;; * `bessel` - the most linear phase (a nearly constant delay, pulses keep their shape), a slow transition, as
;;   `bessel` with `norm='phase'`;
;; * `biquad` - one Audio EQ Cookbook section (see [Biquad coefficients](#biquad-coefficients));
;; * `sos` - a cascade from given sections `[b0 b1 b2 a0 a1 a2]` (rows of a scipy `sos` array); `sos-coeffs` returns the
;;   sections of a filter.
;;
;; Band filters are given by the centre `:cutoff` and the `:bandwidth`: the band $f_c \pm \text{bandwidth}/2$.
;; `direct-forms` lists the realizations of the sections. `response` evaluates the filter at $N/2$ frequencies, as
;; `scipy.signal.sosfreqz`.
;;
;; The calls:
;;
;; * `(iir/butterworth opts)`, `(iir/butterworth kind order opts)` - a Butterworth filter; returns a `Cascade`.
;; * `(iir/chebyshev opts)`, `(iir/chebyshev kind order opts)` - a Chebyshev filter; returns a `Cascade`.
;; * `(iir/bessel opts)`, `(iir/bessel kind order opts)` - a Bessel filter; returns a `Cascade`.
;; * `(iir/biquad opts)`, `(iir/biquad kind opts)` - one cookbook section; returns a `Cascade`.
;; * `(iir/sos seq-of-coeffs)`, `(iir/sos seq-of-coeffs df)` - a cascade of the given sections; returns a `Cascade`.
;; * `(iir/sos-coeffs iir)` - the sections normalized to $a_0 = 1$; returns a vector of vectors.
;; * `iir/direct-forms` - a value: the map of the realizations.
;; * `(iir/response iir N)` - the response at $\lfloor N/2 \rfloor$ frequencies $k f_s / N$; returns a vector of `Vec2`.

(book/parameters [{:name "`kind`, `:kind`" :meaning "the type"
                   :values "`:lowpass` (default), `:highpass`, `:bandpass`, `:bandstop`; `biquad` also `:notch`, `:allpass`, `:equalizer` (peaking), `:lowshelf`, `:highshelf`"}
                  {:name "`order`, `:order`" :meaning "the order $n$" :values "a positive integer (default 5)"}
                  {:name "`:cutoff`" :meaning "the corner frequency (low and high pass) or the centre (band filters)" :values "in $(0, f_s/2)$, default 0.1"}
                  {:name "`:bandwidth`" :meaning "band filters: the width of the band in frequency units (`biquad`: in octaves)" :values "positive, the band inside $(0, f_s/2)$; default 0.1 (`biquad` 0.5 octave)"}
                  {:name "`:fs`" :meaning "the sample rate $f_s$" :values "a positive number (default 1.0)"}
                  {:name "`:direct-form`, `df`" :meaning "the realization of the sections" :values "2 (default) - direct form II; 1 - direct form I; the same response"}
                  {:name "`:type`" :meaning "`chebyshev`: the ripple location" :values "`:type-I` (default) - pass band; `:type-II` - stop band"}
                  {:name "`:ripple`" :meaning "`chebyshev`: the ripple in dB" :values "type I: the pass band ripple $r_p$ (default 0.5); type II: the stop band attenuation $r_s$ (default 40)"}
                  {:name "`:gain`" :meaning "`biquad`: the gain in dB of `:equalizer` and the shelves" :values "a number (default 1.0)"}
                  {:name "`:Q`" :meaning "`biquad`: the quality factor, instead of `:bandwidth`" :values "a positive number"}
                  {:name "`seq-of-coeffs`" :meaning "`sos`: the sections" :values "a sequence of `[b0 b1 b2 a0 a1 a2]`, $a_0 \\ne 0$"}
                  {:name "`iir`" :meaning "a filter" :values "a `Cascade`"}
                  {:name "`N`" :meaning "`response`: twice the number of frequencies" :values "a non-negative integer"}])

;; Every design in every kind, the order 4 at fs = 20000 Hz: a low pass at 2000 Hz, a high pass at 4000 Hz, a band pass
;; and a band stop around 3000 Hz with the bandwidth 2000 Hz. The Chebyshev filters have the steepest transitions: type
;; I with a ripple in the pass band, type II with the band edges at the start of its stop band. Bessel is the slowest:

(def iir-kinds
  {:lowpass {:cutoff 2000.0} :highpass {:cutoff 4000.0}
   :bandpass {:cutoff 3000.0 :bandwidth 2000.0} :bandstop {:cutoff 3000.0 :bandwidth 2000.0}})

(def iir-families
  [["Butterworth" iir/butterworth {}]
   ["Chebyshev I" iir/chebyshev {:ripple 0.5}]
   ["Chebyshev II" iir/chebyshev {:type :type-II :ripple 40.0}]
   ["Bessel" iir/bessel {}]])

(defn iir-panel
  "The gallery panel of the filter `f` (fs = 20000 Hz): the title, the response and the filtered test sound."
  [[nm f]]
  [nm (iir/response f 2048) (s/filter-signal (s/reset-IIR! f) test-sound)])

(apply book/tabs 4
       (for [[family design options] iir-families]
         [family (charts/response-gallery
                  (for [kind [:lowpass :highpass :bandpass :bandstop]]
                    (iir-panel [(str family ", " (name kind)) (design kind 4 (merge {:fs 20000.0} options (iir-kinds kind)))]))
                  {:fs 20000.0 :cutoff [2000.0 4000.0]})]))

;; `iir-kinds` holds the band of each kind, `iir-families` the options of each design, `iir-panel` computes the response and
;; filters the test sound from a reset state.

;; The phase of the four low pass filters in the pass band: the straighter the line, the more equal the delay of all
;; frequencies; Bessel is the straightest:

(def iir-designs
  (for [[family design options] iir-families]
    [family (design :lowpass 4 (merge {:cutoff 2000.0 :fs 20000.0} options))]))

(def iir-phases
  (for [[nm f] iir-designs]
    [nm (map-indexed (fn [k phase] [(* k (/ 20000.0 2048)) (m/degrees phase)])
                     (take 205 (v/unwrap (map cplx/arg (iir/response f 2048)) m/TWO_PI)))]))

(charts/series-panels (for [[nm points] iir-phases] [nm [["phase" points] ["straight line" [(first points) (last points)]]]])
                      {:markers? false :title "Phase of the low pass filters below the cutoff of 2000 Hz"
                       :x "frequency (Hz)" :y "phase (degrees)"})

;; The poles of the Butterworth filter lie on a circle inside the unit circle, its zeros at $z = -1$ (the Nyquist
;; frequency); the Chebyshev type II filter has zeros on the unit circle, the notches of its stop band:

(charts/arrange [(charts/pole-zero (second (first iir-designs)) {:title "Butterworth, order 4"})
                 (charts/pole-zero (second (nth iir-designs 2)) {:title "Chebyshev II, order 4"})]
                {:height 480})

;; #### Order

;; A higher order, a steeper transition, here of a Butterworth low pass at 2000 Hz:

(def butterworth-orders
  (for [n [2 4 8]] [(str "order " n) (iir/butterworth :lowpass n {:cutoff 2000.0 :fs 20000.0})]))

(charts/response-gallery (map iir-panel butterworth-orders) {:fs 20000.0 :cutoff 2000.0 :y-domain [-100.0 5.0] :columns 3})

;; #### Sections

;; The sections of the Butterworth filter of the order 4, normalized to $a_0 = 1$; a cascade rebuilt from them with
;; `sos` (and the direct form I) has the same response:

(def butterworth-sections (iir/sos-coeffs (second (first iir-designs))))

butterworth-sections

iir/direct-forms

(reduce max (map (fn [a b] (cplx/abs (cplx/sub a b)))
                 (iir/response (iir/sos butterworth-sections 1) 512)
                 (iir/response (second (first iir-designs)) 512)))

(book/examples
 (count (iir/sos-coeffs (iir/butterworth :lowpass 5 {})))
 (count (iir/sos-coeffs (iir/chebyshev :bandpass 4 {:cutoff 0.2 :bandwidth 0.1})))
 (iir/sos-coeffs (iir/biquad :lowpass {:cutoff 0.25}))
 (cplx/abs (first (iir/response (iir/bessel :lowpass 3 {}) 8)))
 (iir/sos-coeffs (iir/sos [[1.0 0.0 0.0 2.0 0.0 0.0]])))

;; ## Biquad coefficients

(book/defined-functions "Biquad coefficients" '[bq/lowpass bq/highpass bq/bandpass bq/notch bq/allpass bq/equalizer bq/lowshelf bq/highshelf
                                                bq/coeffs bq/bandwidth->Q bq/Q->bandwidth bq/shelf-slope->Q])

;; A biquad is one second order section, the building block of audio equalizers: Robert Bristow-Johnson's Audio EQ
;; Cookbook gives its coefficients for eight responses from a centre or corner frequency $f_c$, a bandwidth in octaves
;; (or a quality factor $Q$) and a gain in dB. The difference equation:
;;
;; $$y_n = b_0 x_n + b_1 x_{n-1} + b_2 x_{n-2} - a_1 y_{n-1} - a_2 y_{n-2}$$
;;
;; The functions return the filter as a `BiquadConf` object; `coeffs` reads its coefficients as the vectors
;; $b = [b_0, b_1, b_2]$ and $a = [1, a_1, a_2]$, divided by $a_0$, the arguments of `lfilter`. `fastmath.signal.iir/biquad` builds the
;; same filter as a cascade, and the `:biquad-*` effects (see [Effects](signal.effects.html)) as an effect.
;;
;; The bandwidth $B$ in octaves and the quality factor are related through the prewarped frequency $\omega_0 = 2\pi f_c /
;; f_s$ of the digital filter (or without the factor $\omega_0 / \sin \omega_0$ for the analog prototype):
;;
;; $$\frac{1}{Q} = 2 \sinh\left(\frac{\ln 2}{2}\, B\, \frac{\omega_0}{\sin \omega_0}\right)$$
;;
;; and the shelf slope $S$ ($S = 1$ the steepest without overshoot) for a shelf of the gain $G$ dB, with $A = 10^{G/40}$:
;;
;; $$\frac{1}{Q} = \sqrt{\left(A + \frac{1}{A}\right)\left(\frac{1}{S} - 1\right) + 2}$$
;;
;; The calls:
;;
;; * `(bq/lowpass fc bw fs)`, `(bq/highpass fc bw fs)`, `(bq/bandpass fc bw fs)`, `(bq/notch fc bw fs)`, `(bq/allpass fc bw fs)` - returns a `BiquadConf`.
;; * `(bq/equalizer fc gain bw fs)` - the peaking equalizer; returns a `BiquadConf`.
;; * `(bq/lowshelf fc gain Q fs)`, `(bq/highshelf fc gain Q fs)` - the shelves; return a `BiquadConf`.
;; * `(bq/coeffs conf)` - the coefficients $[b, a]$ with $a_0 = 1$; returns `[[b0 b1 b2] [1.0 a1 a2]]`.
;; * `(bq/bandwidth->Q bw)`, `(bq/bandwidth->Q bw fc fs)` - $Q$ of the analog or the digital filter; returns a double.
;; * `(bq/Q->bandwidth Q)`, `(bq/Q->bandwidth Q fc fs)` - the inverse; returns a double.
;; * `(bq/shelf-slope->Q gain S)` - $Q$ of a shelf; returns a double.

(book/parameters [{:name "`fc`" :meaning "the centre or corner frequency $f_c$" :values "in $(0, f_s/2)$"}
                  {:name "`bw`" :meaning "the bandwidth $B$ in octaves (between the -3 dB points; for the equalizer between the half-gain points)" :values "positive"}
                  {:name "`gain`" :meaning "the gain $G$ in dB (equalizer, shelves)" :values "a number, negative cuts"}
                  {:name "`Q`" :meaning "the quality factor" :values "positive"}
                  {:name "`conf`" :meaning "`coeffs`: a filter of this section" :values "a `BiquadConf`"}
                  {:name "`S`" :meaning "the shelf slope" :values "positive, at most the value giving a real root for the gain"}
                  {:name "`fs`" :meaning "the sample rate $f_s$" :values "a positive number"}])

;; The coefficients of a low pass at 100 Hz, one octave, fs = 1000 Hz:

(def lowpass-conf (bq/lowpass 100.0 1.0 1000.0))

(bq/coeffs lowpass-conf)

;; Joined, the two vectors are a section of `iir/sos`; `biquad-cascade` builds the IIR filter, so its response can be drawn
;; and it can filter a signal:

(defn biquad-cascade
  "The IIR filter of the biquad coefficients `conf`."
  [conf]
  (let [[b a] (bq/coeffs conf)]
    (iir/sos [(into b a)])))

;; The eight filters at 2000 Hz (fs = 20000 Hz, the bandwidth one octave, the gains 12 dB, the shelf slope 1):

(def shelf-Q (bq/shelf-slope->Q 12.0 1.0))

(def biquad-confs
  [["lowpass" (bq/lowpass 2000.0 1.0 20000.0)]
   ["highpass" (bq/highpass 2000.0 1.0 20000.0)]
   ["bandpass" (bq/bandpass 2000.0 1.0 20000.0)]
   ["notch" (bq/notch 2000.0 1.0 20000.0)]
   ["equalizer +12 dB" (bq/equalizer 2000.0 12.0 1.0 20000.0)]
   ["allpass" (bq/allpass 2000.0 1.0 20000.0)]
   ["lowshelf +12 dB" (bq/lowshelf 2000.0 12.0 shelf-Q 20000.0)]
   ["highshelf +12 dB" (bq/highshelf 2000.0 12.0 shelf-Q 20000.0)]])

(charts/response-gallery (for [[nm c] biquad-confs] (iir-panel [nm (biquad-cascade c)]))
                         {:fs 20000.0 :cutoff 2000.0 :y-domain [-40.0 15.0]})

;; The all pass keeps the magnitude at 0 dB, so it sounds like the input; it turns the phase by 360° around $f_c$:

(charts/frequency-response [["allpass" (iir/response (biquad-cascade (bq/allpass 2000.0 1.0 20000.0)) 4096)]]
                           {:fs 20000.0 :cutoff 2000.0 :rule-db nil :phase? true :y-domain [-1.0 1.0]
                            :title "Biquad all pass at 2000 Hz" :x "frequency (Hz, log scale)"})

;; `lfilter` applies the coefficients directly; it equals the cascade:

(let [xs (vec (take 50 (cycle [1.0 0.0 -1.0 0.5])))
      [b a] (bq/coeffs lowpass-conf)]
  (reduce max (map (fn [a b] (abs (- a b)))
                   (s/lfilter b a xs)
                   (s/filter-signal (biquad-cascade lowpass-conf) xs))))

;; #### Bandwidth, quality factor, slope

;; One octave is $Q = \sqrt{2}$ for the analog prototype; the digital filter near $f_s/2$ needs a smaller $Q$ for the
;; same bandwidth:

[(bq/bandwidth->Q 1.0) (bq/bandwidth->Q 1.0 100.0 1000.0) (bq/bandwidth->Q 1.0 400.0 1000.0)]

;; The inverse returns the bandwidth (up to rounding):

(bq/Q->bandwidth (bq/bandwidth->Q 1.0 100.0 1000.0) 100.0 1000.0)

;; A slope above 1 overshoots; too steep for the gain, the formula has no real value and throws:

[(bq/shelf-slope->Q 6.0 1.0) (bq/shelf-slope->Q 6.0 2.0)]

(try (bq/shelf-slope->Q 6.0 20.0) (catch Exception e (ex-message e)))

(book/examples
 (bq/bandwidth->Q 2.0)
 (bq/Q->bandwidth 1.0)
 (bq/Q->bandwidth 1.0 100.0 1000.0)
 (bq/shelf-slope->Q 0.0 1.0)
 (bq/coeffs (bq/notch 100.0 1.0 1000.0)))

;; ## Smoothing

(book/defined-functions "Smoothing" '[savgol-filter moving-average-filter kernel-smoothing-filter])

;; Smoothing replaces each sample by a weighted average of its neighbours: a low-pass filter described in the time
;; domain, for noisy measurements and series. All three are centred FIR filters of an odd length $L$, returned as
;; functions of a signal; the signal is padded with zeros, so the first and last $\lfloor L/2 \rfloor$ values are biased
;; towards zero (pad the signal first, see [the use case](#smoothing-without-edge-bias)).
;;
;; * `savgol-filter` - Savitzky-Golay: fits a polynomial of the degree $d$ to the $L$ samples around each point by least
;;   squares and takes its value (or its derivative); it keeps peaks and slopes better than a plain average, as
;;   `scipy.signal.savgol_filter` with `mode='constant'`.
;; * `moving-average-filter` - the mean of the $L$ samples, `savgol-filter` of degree 0.
;; * `kernel-smoothing-filter` - the Nadaraya-Watson average with the weights of a kernel $K$ at the distances
;;   $i \cdot \text{step}$, normalized:
;;
;; $$y_n = \sum_{i=-(L-1)/2}^{(L-1)/2} \frac{K(0, i\,\text{step})}{\sum_j K(0, j\,\text{step})}\, x_{n+i}$$
;;
;; The calls:
;;
;; * `(savgol-filter)`, `(savgol-filter length)`, `(savgol-filter length order)`, `(savgol-filter length order derivative)`,
;;   `(savgol-filter length order derivative delta)` - returns a function of a signal returning a vector.
;; * `(moving-average-filter)`, `(moving-average-filter length)` - returns a function of a signal returning a vector.
;; * `(kernel-smoothing-filter kernel)`, `(kernel-smoothing-filter kernel length)`, `(kernel-smoothing-filter kernel
;;   length step)` - returns a function of a signal returning a vector.

(book/parameters [{:name "`length`" :meaning "the window length $L$" :values "an odd positive integer (default 5)"}
                  {:name "`order`" :meaning "`savgol-filter`: the degree $d$ of the polynomial" :values "less than `length` (default 2)"}
                  {:name "`derivative`" :meaning "`savgol-filter`: the order of the derivative" :values "from 0 (default, smoothing) to `order`"}
                  {:name "`delta`" :meaning "`savgol-filter`: the spacing of the samples, scales the derivative" :values "positive (default 1.0)"}
                  {:name "`kernel`" :meaning "the kernel $K$" :values "a function of two numbers, e.g. `(fastmath.kernel/kernel :gaussian)`"}
                  {:name "`step`" :meaning "`kernel-smoothing-filter`: the distance between samples given to the kernel" :values "positive (default 1.0); a larger step narrows the kernel"}])

;; A noisy wave $1.5 + \cos(2\pi t)$ (100 samples per unit of $t$) smoothed by the three filters with $L = 21$: the
;; moving average flattens the peaks, Savitzky-Golay of degree 3 keeps them, the Gaussian kernel with the step 0.2 lies
;; between; all three drop towards zero at the ends:

(def noisy-wave (let [rng (r/rng :mersenne 11)]
                  (mapv (fn [i] (+ 1.5 (m/cos (* m/TWO_PI (/ i 100.0))) (* 0.3 (r/grandom rng)))) (range 200))))

(def smoothing-filters
  [["moving-average-filter 21" (s/moving-average-filter 21)]
   ["savgol-filter 21, 3" (s/savgol-filter 21 3)]
   ["kernel-smoothing-filter, gaussian" (s/kernel-smoothing-filter (k/kernel :gaussian) 21 0.2)]])

(charts/overlay-panels (for [[nm smooth] smoothing-filters] [nm [["noisy" noisy-wave] ["smoothed" (smooth noisy-wave)]]])
                       {:columns 1 :title "A noisy wave smoothed with windows of 21 samples" :x "sample" :y "x"})

;; Smoothing is low pass filtering: the response of each filter (of its output for a unit impulse) and the test sound
;; after it. Savitzky-Golay has the widest pass band, which keeps the peaks, and leaves the most of the high frequencies;
;; the kernel leaves the least:

(charts/response-gallery (for [[nm smooth] smoothing-filters]
                           [nm (fir/response (smooth (s/unit-impulse 101 :mid)) 2048) (smooth test-sound)])
                         {:fs 20000.0 :columns 3})

;; The derivative of the Savitzky-Golay fit (degree 3, `delta` the sample spacing $1/100$) estimates the derivative
;; $-2\pi \sin(2\pi t)$ of the wave, apart from the ends:

(def wave-derivative ((s/savgol-filter 21 3 1 0.01) noisy-wave))

(charts/series [["savgol-filter 21, 3, derivative 1" (map-indexed (fn [i d] [i d]) wave-derivative)]
                ["-2π sin(2π t)" (map (fn [i] [i (* -1.0 m/TWO_PI (m/sin (* m/TWO_PI (/ i 100.0))))]) (range 200))]]
               {:markers? false :title "Derivative of the noisy wave by Savitzky-Golay" :x "sample" :y "dx/dt"})

(book/examples
 ((s/moving-average-filter 3) [3.0 3.0 3.0 3.0])
 ((s/savgol-filter 5 2) [1.0 4.0 9.0 16.0 25.0 36.0 49.0])
 ((s/savgol-filter 5 2 1) [1.0 4.0 9.0 16.0 25.0 36.0 49.0])
 ((s/kernel-smoothing-filter (k/kernel :gaussian) 3) [3.0 3.0 3.0 3.0]))

;; ## Comparison

;; Six low pass filters at 2000 Hz (fs = 20000 Hz): the four IIR designs of the order 4 above, a cookbook biquad with
;; $Q = 1/\sqrt{2}$ and a `firwin` filter of 31 taps. The errors are the largest deviation from 0 dB in the pass band
;; (below 1600 Hz) and the largest gain in the stop band (above 4000 Hz), the outer dashed lines:

(def lowpass-panels
  (concat (map iir-panel iir-designs)
          [(iir-panel ["biquad, Q 0.707" (iir/biquad :lowpass {:cutoff 2000.0 :fs 20000.0 :Q (/ (m/sqrt 2.0))})])
           (fir-panel ["firwin, 31 taps" (fir/firwin {:taps 31 :cutoff 2000.0 :fs 20000.0})])]))

(charts/response-gallery lowpass-panels {:fs 20000.0 :cutoff [1600.0 2000.0 4000.0]})

(defn lowpass-errors
  "The largest |dB| below 1600 Hz and the largest gain above 4000 Hz of the response `h` (fs = 20000 Hz)."
  [h]
  (let [step (/ 20000.0 (* 2.0 (count h)))
        bins (map-indexed (fn [k z] [(* k step) (cplx/abs z)]) h)]
    {"pass band deviation (dB)" (reduce max (for [[f a] bins :when (< f 1600.0)] (abs (s/linear->db a))))
     "stop band gain" (reduce max (for [[f a] bins :when (> f 4000.0)] a))}))

(charts/error-dots (for [[nm h] lowpass-panels] [nm (lowpass-errors h)])
                   {:title "Pass band deviation and stop band gain of six low pass filters" :x "error (log scale)"})

;; Chebyshev type I is flat within its 0.5 dB ripple and attenuates well; Butterworth is close. The Chebyshev type II
;; filter has the cutoff at the start of its stop band, so 2000 Hz cuts its pass band and it fails the first measure. The
;; Bessel filter droops early. The FIR filter attenuates the most far from the cutoff but has the widest transition. The
;; single biquad (order 2) attenuates the least.

;; ## Use cases

;; #### Removing a mains hum

;; Remove a 50 Hz hum from a slow measurement:
;;
;; 1. Build the signal: slow components below 10 Hz and a 50 Hz hum, 2 seconds at 1000 Hz.
;; 2. Design a notch at 50 Hz.
;; 3. Filter forward and backward, so the slow components keep their timing.
;;
;; Step 1:

(def slow-signal (s/sample-waveform (s/add-waveforms (s/waveform :sine {:f 1.0}) (s/waveform :sine {:f 7.0 :amplitude 0.3})) 1000.0 2.0))

(def hummed (mapv + slow-signal (s/sample-waveform (s/waveform :sine {:f 50.0 :amplitude 0.4}) 1000.0 2.0)))

;; Step 2, a biquad notch with the bandwidth of a fifth of an octave:

(def hum-notch (iir/biquad :notch {:cutoff 50.0 :fs 1000.0 :bandwidth 0.2}))

;; Step 3:

(def dehummed (s/filter-filter-signal hum-notch hummed {:padlen 300}))

(charts/overlay-panels [["with hum" [["slow components" slow-signal] ["signal" hummed]]]
                        ["notch, zero-phase" [["slow components" slow-signal] ["signal" dehummed]]]]
                       {:columns 1 :fs 1000.0 :title "Removing a 50 Hz hum with a notch" :x "time (s)" :y "x"})

;; The largest difference from the slow components between 0.1 s and 1.9 s, and at the last sample:

[(reduce max (map (fn [a b] (abs (- a b))) (subvec dehummed 100 1900) (subvec slow-signal 100 1900)))
 (- (peek dehummed) (peek slow-signal))]

;; The point reflection of `:odd` keeps the edge value, hum included: the hum is $0.4 \sin(2\pi \cdot 50 \cdot 1.999)
;; \approx -0.12$ at the last sample, so the end keeps it (`scipy.signal.filtfilt` gives the same). At the first sample
;; the hum is 0 and the start is clean.

;; #### The delay between two signals

;; Find how much later a noisy copy of a signal arrives:
;;
;; 1. Take a random signal and its copy delayed by 37 samples with added noise.
;; 2. Correlate the copy with the original by FFT.
;; 3. The peak of the full correlation at index $j$ means a delay of $j - (N - 1)$ samples.
;;
;; Step 1:

(def original (let [rng (r/rng :mersenne 5)] (vec (repeatedly 1000 #(r/grandom rng)))))

(def received (let [rng (r/rng :mersenne 6)] (mapv (fn [x] (+ x (* 0.5 (r/grandom rng)))) (concat (repeat 37 0.0) (take 963 original)))))

;; Step 2:

(def cross (s/fft-correlate received original))

(charts/series [["correlation" (map-indexed (fn [j c] [(- j 999) c]) cross)]]
               {:markers? false :title "Correlation of the received and the original signal" :x "lag (samples)" :y "correlation"})

;; Step 3:

(- (first (apply max-key second (map-indexed vector cross))) 999)

;; #### Smoothing without edge bias

;; Smooth a noisy curve up to its ends:
;;
;; 1. Extend the signal at both ends by half the window with `pad` ([Padding](signal.padding.html#padding)), here
;;    `:reflect`, the mirror image, which suits ends where the curve is flat.
;; 2. Smooth with Savitzky-Golay.
;; 3. Drop the extension.
;;
;; Step 1, the noisy wave of 200 samples padded to 220:

(def padded-wave (s/pad noisy-wave 220 :reflect))

;; Step 2 and step 3:

(def unbiased (subvec ((s/savgol-filter 21 3) padded-wave) 10 210))

(charts/overlay-panels [["zero padding (default)" [["noisy" noisy-wave] ["smoothed" ((s/savgol-filter 21 3) noisy-wave)]]]
                        ["reflect padding" [["noisy" noisy-wave] ["smoothed" unbiased]]]]
                       {:columns 1 :title "Savitzky-Golay smoothing with and without padding" :x "sample" :y "x"})

;; The point reflection `:antireflect` would return the noisy edge samples themselves: a polynomial fit of data
;; point-symmetric around a sample passes through it.

;; ## Reference

(reference/reference)
