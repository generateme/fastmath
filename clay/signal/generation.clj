^:kindly/hide-code
(ns signal.generation
  (:require [fastmath.signal :as s]
            [fastmath.signal.waveform :as wave]
            [fastmath.signal.chirp :as chirp]
            [fastmath.signal.test-signals :as ts]
            [fastmath.calculus :as calc]
            [fastmath.kernel :as k]
            [fastmath.core :as m]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.signal 'fastmath.signal.waveform 'fastmath.signal.chirp 'fastmath.signal.test-signals)

;; # Generation {.unnumbered}

;; The functions of this page create signals: periodic waveforms, frequency sweeps and the standard test signals of
;; wavelet denoising. Use them to synthesize sounds, to build inputs with known frequencies for testing filters and
;; spectra, and to benchmark denoising. Every generator is a function of time in seconds; `sample-waveform` turns it into
;; samples. The sounds play at 22050 Hz for 2 seconds. This page covers:
;;
;; * **Waveforms**: `waveform`, `sample-waveform` and the oscillators of `fastmath.signal.waveform`: sine, square,
;;   sawtooth, triangle, their rounded and band-limited variants, and the modulation of every parameter.
;; * **Combining waveforms**: `add-waveforms` and `gain-waveform`, sums and scaled copies.
;; * **Chirps**: `chirp` and the phase functions of `fastmath.signal.chirp`, six frequency sweeps.
;; * **Test signals**: `blocks`, `bumps`, `doppler` and `heavisine` of `fastmath.signal.test-signals`.
;; * **Comparison**: the aliasing of four sawtooth oscillators.
;; * **Use cases**: a siren by frequency modulation and a pulse-width modulated square.
;;
;; The 46 PolyBLEP waves, sample generators without aliasing, have [their own page](signal.polyblep.html).

(require '[fastmath.signal :as s]
         '[fastmath.signal.waveform :as wave]
         '[fastmath.signal.chirp :as chirp]
         '[fastmath.signal.test-signals :as ts])

;; ## Waveforms

(book/defined-functions "Waveforms" '[["fastmath.signal" [waveform sample-waveform]]
                                      ["basic" [wave/->sine wave/->square wave/->saw wave/->triangle]]
                                      ["rounded" [wave/->analog-sine wave/->analog-saw wave/->analog-triangle]]
                                      ["band-limited" [wave/->band-limited-square wave/->band-limited-saw wave/->band-limited-triangle]]])

;; An oscillator repeats one shape with a frequency $f$: a pitch of a sound, a carrier, a periodic test input. Every
;; waveform $x(t)$ is a shape $w$ of one cycle, read at the phase $p(t)$ in cycles and scaled by the amplitude $A$:
;;
;; $$x(t) = A\, w(p(t)), \qquad p(t) = \varphi + f t$$
;;
;; The shape is periodic, $w(p + 1) = w(p)$, also for negative time. The phase offset $\varphi$ shifts the wave by a part
;; of the cycle. The basic shapes, with $\{p\} = p - \lfloor p \rfloor$ the position in the cycle:
;;
;; * sine:
;;
;; $$w(p) = \sin(2\pi p)$$
;;
;; * square with the duty cycle $d$:
;;
;; $$w(p) = \begin{cases} 1 & \{p\} < d \\ -1 & \{p\} \ge d \end{cases}$$
;;
;; * sawtooth (rising, `:up? true`; `:up? false` negates it):
;;
;; $$w(p) = \begin{cases} 2\{p\} & \{p\} < \tfrac{1}{2} \\ 2\{p\} - 2 & \{p\} \ge \tfrac{1}{2} \end{cases}$$
;;
;; * triangle, 0 at the start of the cycle, 1 at a quarter, -1 at three quarters:
;;
;; $$w(p) = \begin{cases} 4\{p\} & \{p\} < \tfrac{1}{4} \\ 2 - 4\{p\} & \tfrac{1}{4} \le \{p\} < \tfrac{3}{4} \\ 4\{p\} - 4 & \{p\} \ge \tfrac{3}{4} \end{cases}$$
;;
;; The jumps and corners of the square, sawtooth and triangle have harmonics up to infinite frequency; sampled, the
;; harmonics above $f_s/2$ fold back (alias) to lower frequencies. The band-limited waves keep only the first $B$ terms
;; of the Fourier series, so they have no harmonics above $(2B-1)f$ (square, triangle) or $Bf$ (sawtooth):
;;
;; $$w_{\text{square}}(p) = \frac{4}{\pi} \sum_{k=0}^{B-1} \frac{\sin(2\pi (2k+1) p)}{2k+1}$$
;;
;; $$w_{\text{saw}}(p) = \frac{2}{\pi} \sum_{k=0}^{B-1} (-1)^k \frac{\sin(2\pi (k+1) p)}{k+1}$$
;;
;; $$w_{\text{triangle}}(p) = \frac{8}{\pi^2} \sum_{k=0}^{B-1} (-1)^k \frac{\sin(2\pi (2k+1) p)}{(2k+1)^2}$$
;;
;; The rounded (`analog`) waves are cheap piecewise polynomial and rational approximations of the sine, sawtooth and
;; triangle with rounded corners.
;;
;; `sample-waveform` evaluates a waveform at the times $t_i = i / f_s$ for $0 \le t_i < T$: $\lceil f_s T \rceil$
;; samples, as `numpy.arange(0, T, 1/fs)` (a product $f_s T$ within $10^{-9}$ of an integer counts as that integer).
;;
;; The calls:
;;
;; * `(waveform wave-type)` - the waveform with the default options; returns a function of time `(fn [t])`.
;; * `(waveform wave-type options)` - the waveform with `:f`, `:phase`, `:amplitude` and the options of its shape;
;;   returns a function of time.
;; * `(wave/->sine)`, `(wave/->sine options)` and the same for `->square`, `->saw`, `->triangle`, `->analog-sine`,
;;   `->analog-saw`, `->analog-triangle`, `->band-limited-square`, `->band-limited-saw`, `->band-limited-triangle` - the
;;   oscillator of one shape, what `waveform` returns for the keyword of the same name; returns a function of time.
;; * `(sample-waveform waveform-fn fs)` - one second of samples; returns a vector of doubles.
;; * `(sample-waveform waveform-fn fs time)` - `time` seconds of samples; returns a vector of doubles.

(book/parameters [{:name "`wave-type`" :meaning "the shape"
                   :values "`:sine`, `:square`, `:saw`, `:triangle` - the basic shapes above; `:analog-sine`, `:analog-saw`, `:analog-triangle` - rounded approximations; `:band-limited-square`, `:band-limited-saw`, `:band-limited-triangle` - Fourier sums of `:bands` terms"}
                  {:name "`:f`" :meaning "the frequency $f$ in Hz"
                   :values "a number (default 1.0), or a function `(fn [t])` returning the phase $p(t)$ in cycles, used instead of $f t$ (frequency modulation, e.g. a phase function of `fastmath.signal.chirp`)"}
                  {:name "`:phase`" :meaning "the phase offset $\\varphi$ in cycles" :values "a number (default 0.0) or a function of time"}
                  {:name "`:amplitude`" :meaning "the peak amplitude $A$" :values "a number (default 1.0) or a function of time (amplitude modulation)"}
                  {:name "`:duty`" :meaning "`:square`: the part $d$ of the cycle at 1" :values "from 0 to 1 (default 0.5), or a function of time (pulse-width modulation)"}
                  {:name "`:up?`" :meaning "`:saw`, `:analog-saw`, `:band-limited-saw`: the direction of the ramp" :values "`true` (default) - rising; `false` - falling"}
                  {:name "`:bands`" :meaning "`:band-limited-*`: the number $B$ of Fourier terms" :values "a positive integer (default 5)"}
                  {:name "`waveform-fn`" :meaning "the function to sample" :values "any function of a double, usually a waveform, a chirp or a test signal"}
                  {:name "`fs`" :meaning "the sample rate $f_s$ in Hz" :values "a positive number"}
                  {:name "`time`" :meaning "the duration $T$ in seconds" :values "a non-negative number (default 1.0)"}])

;; Every shape at 2 Hz over one second (sampled at 1000 Hz), each with 2 seconds of sound at 220 Hz and amplitude 0.5.
;; The sine and the band-limited waves sound soft, the square, sawtooth and triangle bright:

(def wave-types [:sine :square :saw :triangle :analog-sine :analog-saw :analog-triangle
                 :band-limited-square :band-limited-saw :band-limited-triangle])

(def wave-panels
  (for [wt wave-types]
    [(name wt)
     (s/sample-waveform (s/waveform wt {:f 2.0}) 1000.0)
     (s/sample-waveform (s/waveform wt {:f 220.0 :amplitude 0.5}) 22050.0 2.0)]))

(charts/waveform-gallery wave-panels {:fs 1000.0 :y-domain [-1.3 1.3]})

;; Each oscillator of `fastmath.signal.waveform` is the waveform of the same name:

(= ((s/waveform :triangle {:f 3.0}) 0.1) ((wave/->triangle {:f 3.0}) 0.1))

;; #### Duty cycle, direction, bands

;; `:duty` sets the part of the cycle the square spends at 1:

(def duty-curves
  (for [d [0.1 0.5 0.8]]
    [(str "duty " d) (map (fn [t] [t ((s/waveform :square {:duty d}) t)]) (range 0.0 2.0 0.002))]))

(charts/series-panels (for [[nm points] duty-curves] [nm [["square" points]]])
                      {:markers? false :columns 1 :y-domain [-1.2 1.2] :height 600
                       :title "Square waves with three duty cycles (f = 1 Hz)" :x "time (s)" :y "x(t)"})

;; `:up? false` turns the rising sawtooth into a falling one:

(def saw-curves
  (for [up? [true false]]
    [(str ":up? " up?) (map (fn [t] [t ((s/waveform :saw {:up? up?}) t)]) (range 0.0 2.0 0.002))]))

(charts/series-panels (for [[nm points] saw-curves] [nm [["sawtooth" points]]])
                      {:markers? false :columns 1 :y-domain [-1.2 1.2] :height 440
                       :title "Rising and falling sawtooth (f = 1 Hz)" :x "time (s)" :y "x(t)"})

;; `:bands` adds Fourier terms; the overshoot at the jumps (the Gibbs phenomenon, about 9% of the jump) stays as the
;; number of terms grows:

(def band-curves
  (for [b [1 3 10]]
    [(str b " bands") (map (fn [t] [t ((s/waveform :band-limited-square {:bands b}) t)]) (range 0.0 1.0 0.001))]))

(charts/series band-curves {:markers? false :title "Band-limited square waves (f = 1 Hz)" :x "time (s)" :y "x(t)"})

;; #### Phase and amplitude

;; A phase offset of a quarter cycle turns the sine into a cosine; a function as `:amplitude` modulates the wave, here a
;; 10 Hz sine under a rising envelope:

(def phase-curves
  [["sine" (map (fn [t] [t ((s/waveform :sine) t)]) (range 0.0 1.0 0.002))]
   [":phase 0.25" (map (fn [t] [t ((s/waveform :sine {:phase 0.25}) t)]) (range 0.0 1.0 0.002))]])

(def envelope-wave (s/waveform :sine {:f 10.0 :amplitude (fn [t] t)}))

(charts/arrange [(charts/series phase-curves {:markers? false :title "Phase offset (f = 1 Hz)" :x "time (s)" :y "x(t)"})
                 (charts/series [["10 Hz, amplitude t" (map (fn [t] [t (envelope-wave t)]) (range 0.0 1.0 0.001))]]
                                {:markers? false :title "Amplitude function" :x "time (s)" :y "x(t)"})]
                {:height 330})

;; A function as `:f` is the phase itself, so the frequency is its derivative. The use case [A
;; siren](#a-siren) builds one; the phase functions of [chirps](#chirps) are ready-made ones.

;; #### Sampling

;; `sample-waveform` takes the samples at $i / f_s$ up to, but without, the end time:

(s/sample-waveform (s/waveform :sine {:f 2.0}) 8.0 0.5)

;; The third value is $\sin(2\pi)$, 0 up to the rounding of $\pi$.

;; At 10 Hz, 0.3 seconds are 3 samples, not 4 (the product $10 \cdot 0.3$ is $3.0000000000000004$ in floating point):

(count (s/sample-waveform (s/waveform :sine) 10.0 0.3))

(book/examples
 ((s/waveform :sine {:f 2.0}) 0.125)
 ((s/waveform :square {:duty 0.25}) 0.3)
 ((s/waveform :saw) 0.25)
 ((s/waveform :saw {:up? false}) 0.25)
 ((s/waveform :triangle {:amplitude 2.0}) 0.25)
 ((wave/->sine {:phase 0.25}) 0.0)
 ((wave/->band-limited-saw {:bands 1}) 0.25)
 (count (s/sample-waveform (s/waveform :sine) 100.0 0.5)))

;; ## Combining waveforms

(book/defined-functions "Combining waveforms" '[add-waveforms gain-waveform])

;; Sums of waveforms build chords, signals with several known frequencies and noisy test inputs; a gain scales one
;; component. Both return waveforms, so the result is sampled once:
;;
;; $$x(t) = \sum_j w_j(t), \qquad x(t) = g\, w(t)$$
;;
;; The calls:
;;
;; * `(add-waveforms w)` - `w` itself; returns the waveform.
;; * `(add-waveforms w1 w2 & ws)` - the sum of the waveforms; returns a function of time.
;; * `(gain-waveform w gain)` - the waveform multiplied by `gain`; returns a function of time.

(book/parameters [{:name "`w`, `w1`, `w2`, ..." :meaning "the waveforms $w_j$" :values "functions of time: waveforms, chirps, test signals or any `(fn [t])`"}
                  {:name "`gain`" :meaning "the factor $g$" :values "a number; negative inverts the waveform"}])

;; An A major chord, A3 (220 Hz), C♯4 (277.18 Hz) and E4 (329.63 Hz), each at amplitude 0.25; the shape repeats only
;; after the beats of the three periods:

(def chord (s/add-waveforms (s/waveform :sine {:f 220.0 :amplitude 0.25})
                            (s/waveform :sine {:f 277.18 :amplitude 0.25})
                            (s/waveform :sine {:f 329.63 :amplitude 0.25})))

(def chord-samples (s/sample-waveform chord 22050.0 2.0))

(charts/series [["chord" (map-indexed (fn [i x] [(/ i 22050.0) x]) (take 1102 chord-samples))]]
               {:markers? false :title "A major chord, the first 50 ms" :x "time (s)" :y "x(t)"})

(charts/audio chord-samples)

;; A negative gain inverts a waveform; adding the inverted copy cancels it:

((s/add-waveforms chord (s/gain-waveform chord -1.0)) 0.123)

(book/examples
 ((s/add-waveforms (s/waveform :sine) (s/waveform :square)) 0.25)
 ((s/gain-waveform (s/waveform :sine) 3.0) 0.25)
 ((s/gain-waveform (s/waveform :sine) -1.0) 0.25))

;; ## Chirps

(book/defined-functions "Chirps" '[["fastmath.signal" [chirp]]
                                   ["fastmath.signal.chirp" [chirp/->linear chirp/->quadratic-up chirp/->quadratic-down
                                                             chirp/->logarithmic chirp/->hyperbolic chirp/->constant]]])

;; A chirp is a sine whose frequency sweeps from $f_0$ at $t = 0$ to $f_1$ at $t = t_1$: the input of radar and sonar,
;; of acoustic measurements and of filter tests, where one signal passes all frequencies of a band. The frequency
;; $f(t)$ of each sweep:
;;
;; * linear:
;;
;; $$f(t) = f_0 + (f_1 - f_0) \frac{t}{t_1}$$
;;
;; * quadratic, vertex at $t = 0$ (`:quadratic-up`):
;;
;; $$f(t) = f_0 + (f_1 - f_0) \frac{t^2}{t_1^2}$$
;;
;; * quadratic, vertex at $t = t_1$ (`:quadratic-down`):
;;
;; $$f(t) = f_1 + (f_0 - f_1) \frac{(t_1 - t)^2}{t_1^2}$$
;;
;; * logarithmic (geometric), $f_0, f_1 > 0$, the same time per octave:
;;
;; $$f(t) = f_0 \left(\frac{f_1}{f_0}\right)^{t / t_1}$$
;;
;; * hyperbolic, $f_0, f_1 > 0$, the period grows linearly:
;;
;; $$f(t) = \frac{f_0 f_1 t_1}{(f_0 - f_1) t + f_1 t_1}$$
;;
;; * constant:
;;
;; $$f(t) = f_0$$
;;
;; The phase in cycles is the integral of the frequency, and the chirp is a sine of it:
;;
;; $$p(t) = \varphi_0 + \int_0^t f(\tau)\, d\tau, \qquad x(t) = A \sin\big(2\pi (p(t) + \varphi)\big)$$
;;
;; The sweeps continue past $t_1$ with the same formula. They equal `scipy.signal.chirp(t, f0, t1, f1, method, phi)`
;; with $\text{phi} = 360 \varphi_0 - 90$ degrees (scipy uses the cosine).
;;
;; The calls:
;;
;; * `(chirp chirp-type)` - the chirp with the default options; returns a function of time.
;; * `(chirp chirp-type options)` - the chirp with `:f0`, `:f1`, `:time`, `:phase0`, `:amplitude`, `:phase`; returns a
;;   function of time.
;; * `(chirp/->linear)`, `(chirp/->linear options)` and the same for `->quadratic-up`, `->quadratic-down`,
;;   `->logarithmic`, `->hyperbolic`, `->constant` - the phase function $p(t)$ of the sweep; returns a function of time
;;   giving the phase in cycles.

(book/parameters [{:name "`chirp-type`" :meaning "the sweep"
                   :values "`:linear`, `:quadratic-up`, `:quadratic-down`, `:logarithmic`, `:hyperbolic`, `:constant` - the formulas above"}
                  {:name "`:f0`" :meaning "the frequency $f_0$ at $t = 0$" :values "a number (default 0.0; $10^{-10}$ for `:logarithmic` and `:hyperbolic`, which need positive frequencies)"}
                  {:name "`:f1`" :meaning "the frequency $f_1$ at $t = t_1$" :values "a number (default 5.0); positive for `:logarithmic`, `:hyperbolic`; not used by `:constant`"}
                  {:name "`:time`" :meaning "the time $t_1$ in seconds" :values "a positive number (default 1.0); not used by `:constant`"}
                  {:name "`:phase0`" :meaning "the phase offset $\\varphi_0$ of the sweep in cycles" :values "a number (default 0.0)"}
                  {:name "`:amplitude`" :meaning "`chirp`: the peak amplitude $A$" :values "a number (default 1.0) or a function of time"}
                  {:name "`:phase`" :meaning "`chirp`: an additional phase offset $\\varphi$ in cycles" :values "a number (default 0.0) or a function of time"}])

;; The frequency of each sweep from 1 Hz to 10 Hz over one second (the constant one at 1 Hz), differentiated
;; numerically from its phase function by `fastmath.calculus/derivative`: the quadratic sweeps stay low or high longer,
;; the logarithmic and hyperbolic ones spend more time at low frequencies:

(def chirp-types [:linear :quadratic-up :quadratic-down :logarithmic :hyperbolic :constant])

(def chirp-phases
  {:linear (chirp/->linear {:f0 1.0 :f1 10.0})
   :quadratic-up (chirp/->quadratic-up {:f0 1.0 :f1 10.0})
   :quadratic-down (chirp/->quadratic-down {:f0 1.0 :f1 10.0})
   :logarithmic (chirp/->logarithmic {:f0 1.0 :f1 10.0})
   :hyperbolic (chirp/->hyperbolic {:f0 1.0 :f1 10.0})
   :constant (chirp/->constant {:f0 1.0})})

(charts/functions (vec (for [ct chirp-types] [(name ct) (calc/derivative (chirp-phases ct))]))
                  {:domain [0.0 1.0] :title "Frequency of the sweeps from 1 Hz to 10 Hz" :x "time (s)" :y "frequency (Hz)"})

;; The chirps of the same sweeps, each with 2 seconds of sound sweeping from 110 Hz to 1760 Hz (four octaves):

(def chirp-panels
  (for [ct chirp-types]
    [(name ct)
     (s/sample-waveform (s/chirp ct {:f0 1.0 :f1 10.0}) 1000.0)
     (s/sample-waveform (s/chirp ct {:f0 110.0 :f1 1760.0 :time 2.0 :amplitude 0.5}) 22050.0 2.0)]))

(charts/waveform-gallery chirp-panels {:fs 1000.0 :y-domain [-1.2 1.2]})

;; The spectrogram (the [short-time Fourier transform](signal.spectral.html#short-time-fourier-transform)) of the
;; logarithmic sweep, sampled at 4000 Hz and analysed with a Hann window of 512 samples (`fastmath.kernel/window`): a
;; straight line would be a linear sweep, the logarithmic one bends up, each octave takes half a second:

(def log-chirp-4000 (s/sample-waveform (s/chirp :logarithmic {:f0 110.0 :f1 1760.0 :time 2.0}) 4000.0 2.0))

(charts/spectrogram (s/stft log-chirp-4000 {:fs 4000.0 :window (k/window :hann 512) :overlap 0.75})
                    {:db? true :signal log-chirp-4000 :fs 4000.0
                     :title "Spectrogram of the logarithmic chirp, 110 Hz to 1760 Hz (fs = 4000 Hz)"
                     :x "time (s)" :y "frequency (Hz)"})

;; #### The phase functions

;; The constructors of `fastmath.signal.chirp` return the phase $p(t)$ in cycles; one cycle has passed when the phase
;; reaches 1. The linear sweep from 1 Hz to 10 Hz has done $5.5$ cycles at $t = 1$ (the mean frequency times the time):

((chirp/->linear {:f0 1.0 :f1 10.0}) 1.0)

;; As `:f` of `waveform` a phase function sweeps any shape, here a square from 1 Hz to 10 Hz:

(def square-chirp (s/waveform :square {:f (chirp/->linear {:f0 1.0 :f1 10.0})}))

(charts/series [["square chirp" (map (fn [t] [t (square-chirp t)]) (range 0.0 1.0 0.0005))]]
               {:markers? false :title "Square wave with a linear sweep, 1 Hz to 10 Hz" :x "time (s)" :y "x(t)"})

;; #### Defaults and phases

;; The logarithmic and hyperbolic sweeps start at $f_0 = 10^{-10}$ Hz by default, almost a constant: pass `:f0`. The
;; default logarithmic chirp has not reached a tenth of a cycle at half its time:

((chirp/->logarithmic) 0.5)

;; `:phase0` and `:phase` both shift the chirp by a part of the cycle; a quarter cycle starts it at its maximum:

((s/chirp :linear {:phase0 0.25}) 0.0)

((s/chirp :linear {:phase 0.25}) 0.0)

(book/examples
 ((s/chirp :linear {:f0 0.0 :f1 10.0}) 0.1)
 ((s/chirp :constant {:f0 2.0}) 0.125)
 ((s/chirp :linear {:amplitude 3.0 :phase0 0.25}) 0.0)
 ((chirp/->quadratic-up {:f1 3.0}) 1.0)
 ((chirp/->quadratic-down {:f1 3.0}) 1.0)
 ((chirp/->hyperbolic {:f0 1.0 :f1 2.0}) 1.0)
 ((chirp/->logarithmic {:f0 1.0 :f1 2.0 :time 2.0}) 2.0)
 ((chirp/->constant {:f0 4.0 :phase0 0.5}) 1.0))

;; ## Test signals

(book/defined-functions "Test signals" '[ts/blocks ts/bumps ts/doppler ts/heavisine ts/blocks-coeffs ts/bumps-coeffs])

;; The Donoho-Johnstone signals are the standard benchmark of wavelet denoising and compression: each has a feature that
;; smooth methods blur, jumps (`blocks`), narrow peaks (`bumps`), a frequency changing from high to low (`doppler`), a
;; smooth wave with two jumps (`heavisine`). They are functions of time with period 1, sampled at $t = i/n$ (WaveLab
;; samples $t = 1/n, \dots, 1$). With the jump positions $p_j$, half heights $h_j$ and widths $w_j$ of
;; `blocks-coeffs` and `bumps-coeffs`:
;;
;; * blocks:
;;
;; $$x(t) = \sum_{j=1}^{11} h_j \big(1 + \operatorname{sign}(t - p_j)\big)$$
;;
;; * bumps:
;;
;; $$x(t) = \sum_{j=1}^{11} \frac{h_j}{\left(1 + |t - p_j| / w_j\right)^4}$$
;;
;; * doppler:
;;
;; $$x(t) = \sqrt{t (1 - t)}\, \sin\left(\frac{2\pi \cdot 1.05}{t + 0.05}\right)$$
;;
;; * heavisine:
;;
;; $$x(t) = 4 \sin(4\pi t) - \operatorname{sign}(t - 0.3) - \operatorname{sign}(0.72 - t)$$
;;
;; The calls:
;;
;; * `(ts/blocks t)`, `(ts/bumps t)`, `(ts/doppler t)`, `(ts/heavisine t)` - the value at `t`; return a double.
;; * `ts/blocks-coeffs` - a value: the pairs $(p_j, h_j)$ as `Vec2`.
;; * `ts/bumps-coeffs` - a value: the triples $(p_j, h_j, w_j)$ as `Vec3`.

(book/parameters [{:name "`t`" :meaning "the time" :values "any number; the value at $t$ is the value at $t - \\lfloor t \\rfloor$"}])

;; The four signals at 2048 points:

(def test-signal-panels
  (for [[nm f] [["blocks" ts/blocks] ["bumps" ts/bumps] ["doppler" ts/doppler] ["heavisine" ts/heavisine]]]
    [nm (s/sample-waveform f 2048.0)]))

(charts/waveform-gallery test-signal-panels {:fs 2048.0 :columns 2})

;; The jumps of `blocks`, position and half height:

(book/table ["position $p_j$" "half height $h_j$"] (map (fn [[p h]] [p h]) ts/blocks-coeffs))

;; The bumps, position, height and width:

(book/table ["position $p_j$" "height $h_j$" "width $w_j$"] (map (fn [[p h w]] [p h w]) ts/bumps-coeffs))

;; The period is 1, so $t = 1.25$ gives the value at $0.25$:

[(ts/doppler 1.25) (ts/doppler 0.25)]

(book/examples
 (ts/blocks 0.12)
 (ts/bumps 0.1)
 (ts/doppler 0.5)
 (ts/heavisine 0.2))

;; ## Comparison

;; A sampled sawtooth at a high pitch aliases: its harmonics above the Nyquist frequency fold back as tones which are not
;; multiples of the pitch. Four oscillators for the same sound, a 1760 Hz sawtooth at 22050 Hz (Nyquist 11025 Hz, so
;; six harmonics fit):
;;
;; * `:saw` - the naive shape;
;; * `:analog-saw` - the rounded approximation;
;; * `:band-limited-saw` with 6 bands - the harmonics below the Nyquist frequency;
;; * `wave/polyblep-saw` - the PolyBLEP sawtooth ([PolyBLEP waves](signal.polyblep.html)), a sequence of samples.
;;
;; Their first 3 ms and 2 seconds of sound; the aliases of the naive and the rounded sawtooth are heard as a rough,
;; inharmonic buzz:

(def saw-fs 22050.0)

(def saw-pitch 1760.0)

(def saw-variants
  [["naive :saw" (s/sample-waveform (s/waveform :saw {:f saw-pitch :amplitude 0.5}) saw-fs 2.0)]
   [":analog-saw" (s/sample-waveform (s/waveform :analog-saw {:f saw-pitch :amplitude 0.5}) saw-fs 2.0)]
   [":band-limited-saw, 6 bands" (s/sample-waveform (s/waveform :band-limited-saw {:f saw-pitch :bands 6 :amplitude 0.5}) saw-fs 2.0)]
   ["polyblep-saw" (vec (take 44100 (wave/polyblep-saw {:f saw-pitch :fs saw-fs :amplitude 0.5})))]])

(charts/waveform-gallery (map (fn [[nm xs]] [nm (take 66 xs) xs]) saw-variants) {:fs saw-fs :columns 2 :y-domain [-0.7 0.7]})

;; The power spectra of one second in dB: the harmonics at multiples of 1760 Hz stand out in each, the aliases fill the
;; gaps of the naive and the rounded sawtooth:

(def saw-spectra
  (for [[nm xs] saw-variants]
    [nm (s/spectrum (take 22050 xs) {:fs saw-fs :method :power :db? true})]))

(charts/arrange (for [[nm {:keys [freqs spectrum]}] saw-spectra]
                  (charts/stems spectrum {:xs freqs :baseline -120.0 :y-domain [-120.0 0.0] :markers? false :title nm
                                          :x "frequency (Hz)" :y "power (dB, floor -120)"}))
                {:columns 2 :height 660 :title "Power spectra of 1760 Hz sawtooth oscillators (fs = 22050 Hz)"})

;; The aliased power is the fraction of the power outside the harmonics; `aliased-fraction` sums the bins which are not
;; multiples of the pitch:

(defn aliased-fraction
  "The fraction of the power of the samples `xs` (one second at `fs`) on bins which are not multiples of `pitch`."
  [xs pitch fs]
  (let [{:keys [freqs spectrum]} (s/spectrum (take (long fs) xs) {:fs fs :method :power})
        harmonic? (fn [f] (and (pos? f) (< (abs (- (/ f pitch) (Math/rint (/ f pitch)))) 1.0e-9)))
        total (reduce + (rest spectrum))
        aliased (reduce + (map (fn [f p] (if (or (zero? f) (harmonic? f)) 0.0 p)) freqs spectrum))]
    (/ aliased total)))

(def saw-aliasing (for [[nm xs] saw-variants] [nm {"aliased power" (aliased-fraction xs saw-pitch saw-fs)}]))

(charts/error-dots saw-aliasing {:title "Aliased power of 1760 Hz sawtooth oscillators" :x "aliased power fraction (log scale)"})

;; The values:

(book/table ["oscillator" "aliased power fraction"] (map (fn [[nm m]] [nm (format "%.3g" (m "aliased power"))]) saw-aliasing))

;; The band-limited sawtooth has no aliases: its value is rounding noise, drawn at the floor of the chart. It is exact
;; only while the bands stay below the Nyquist frequency, so its `:bands` must follow the pitch. The PolyBLEP sawtooth
;; leaves about 40 times less aliased power than the naive one, for a few operations per sample at any pitch.

;; ## Use cases

;; #### A siren

;; A tone whose frequency swings around 600 Hz:
;;
;; 1. Write the frequency $f(t) = 600 + 200 \sin(2\pi t)$ Hz.
;; 2. Integrate it to the phase in cycles, $p(t) = 600\, t - \frac{100}{\pi} \cos(2\pi t)$.
;; 3. Pass the phase as `:f` of a waveform and sample it.
;; 4. Check the frequency with `instantaneous-frequency`.
;;
;; Steps 1 and 2:

(defn siren-phase [t] (- (* 600.0 t) (* (/ 100.0 m/PI) (m/cos (* m/TWO_PI t)))))

;; Step 3, two seconds at 22050 Hz:

(def siren (s/sample-waveform (s/waveform :sine {:f siren-phase :amplitude 0.5}) 22050.0 2.0))

(charts/audio siren)

;; Step 4, the frequency measured from the samples ([Spectral analysis](signal.spectral.html#analytic-signal)) follows
;; $f(t)$ from 400 Hz to 800 Hz (every 50th value drawn):

(def siren-frequency (s/instantaneous-frequency siren 22050.0))

(charts/series [["measured" (map-indexed (fn [i f] [(/ (* 50.0 i) 22050.0) f]) (take-nth 50 siren-frequency))]
                ["f(t)" (map (fn [t] [t (+ 600.0 (* 200.0 (m/sin (* m/TWO_PI t))))]) (range 0.0 2.0 0.01))]]
               {:markers? false :title "Frequency of the siren" :x "time (s)" :y "frequency (Hz)"})

;; #### Pulse-width modulation

;; A square whose duty cycle changes in time, the classic synthesizer sound:
;;
;; 1. Write the duty cycle as a function of time.
;; 2. Pass it as `:duty` and sample the wave.
;;
;; Step 1, from 0.1 to 0.9 over one second:

(defn duty-ramp [t] (+ 0.1 (* 0.8 t)))

;; Step 2, at 10 Hz to see the pulses widen, and at 110 Hz over 2 seconds (the duty cycle from 0.1 to 0.5) to hear the
;; timbre change:

(def pwm-slow (s/waveform :square {:f 10.0 :duty duty-ramp}))

(charts/series [["10 Hz, duty 0.1 to 0.9" (map (fn [t] [t (pwm-slow t)]) (range 0.0 1.0 0.0005))]]
               {:markers? false :title "Pulse-width modulated square" :x "time (s)" :y "x(t)"})

(charts/audio (s/sample-waveform (s/waveform :square {:f 110.0 :amplitude 0.4 :duty (fn [t] (+ 0.1 (* 0.2 t)))}) 22050.0 2.0))

;; ## Reference

(reference/reference)
