^:kindly/hide-code
(ns signal.effects
  (:require [fastmath.signal :as s]
            [fastmath.signal.iir :as iir]
            [fastmath.signal.fir :as fir]
            [fastmath.signal.biquad :as bq]
            [fastmath.complex :as cplx]
            [fastmath.core :as m]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference])
  (:import [fastmath.signal SampleAndState]))

^:kindly/hide-code
(book/chapter! 'fastmath.signal)

;; # Effects {.unnumbered}

;; An effect processes a signal sample by sample and remembers what it has seen: filters, distortions, echoes, flangers
;; and bit crushers of audio software. Use effects to process sound, to build an effects chain, or to run a filter on a
;; stream one sample at a time. Effects are immutable values: processing a sample returns a new effect with the next
;; state. The sounds play at 22050 Hz for 2 seconds. This page covers:
;;
;; * **Effects**: `effect`, `effects-list`, `apply-effects`, `apply-effects-raw`, `single-pass` and `reset-effects`,
;;   creating effects and running them on a signal.
;; * **Composing effects**: `compose-effects`, chains of effects.
;; * **Custom effects**: `effect-node`, an effect from a step function.
;; * **Catalogue**: all 27 effects with their parameters, the shape and the sound of each.
;; * **Comparison**: the frequency responses of five low pass effects.
;; * **Use cases**: a distorted, echoing pluck, a lo-fi voice of a chord and a retriggered resonant filter.
;;
;; The filters designed by their response (FIR, IIR) are on the [Filters](signal.filters.html) page; the `:iir` effect
;; runs them sample by sample.

(require '[fastmath.signal :as s])

;; ## Effects

(book/defined-functions "Effects" '[effect effects-list apply-effects apply-effects-raw single-pass reset-effects])

;; An effect is a function of one sample with a state: given the sample $x_n$ and the state $s_n$, it computes the output
;; $y_n$ and the next state,
;;
;; $$(y_n, s_{n+1}) = F(x_n, s_n)$$
;;
;; so the output depends on the past samples (a filter, an echo) or only on the present one (a gain, a distortion).
;; `effect` creates one by name with parameters (missing ones take their defaults, see [Catalogue](#catalogue)); the
;; sample rate of every effect is `:rate` (also `:fs`, except `:decimator`), 44100 Hz by default. An effect is called
;; as a function: with a sample it returns the effect with the next state (as `single-pass`), without arguments the
;; last output sample. `apply-effects` runs an effect over a whole signal; with `reset` it starts from the initial
;; state every `reset` samples. `reset-effects` returns the effect with its initial state.
;;
;; Effects with a mutable buffer (`:echo`, `:mda-thru-zero`, `:iir`) share it between the values made from them: create
;; a new one for every signal and thread.
;;
;; The calls:
;;
;; * `(effect name)`, `(effect name params)` - the effect with default or given parameters; returns an effect.
;; * `effects-list` - a value: the names of all effects, sorted.
;; * `(apply-effects in effects)`, `(apply-effects in effects reset)` - the processed signal; returns a sequence of doubles.
;; * `(apply-effects-raw in effects)`, `(apply-effects-raw in effects reset)` - the same for a `double` array; returns a new `double` array.
;; * `(single-pass e sample)` - one sample processed; returns the effect with the next state.
;; * `(reset-effects e)` - the effect in its initial state; returns an effect.

(book/parameters [{:name "`name`" :meaning "the effect" :values "a keyword of `effects-list`; an unknown name throws `IllegalArgumentException`"}
                  {:name "`params`" :meaning "the parameters of the effect" :values "a map, see [Catalogue](#catalogue); `:gain` also takes a number, `:iir` an IIR filter; an invalid value (e.g. an unknown `:kind`) throws"}
                  {:name "`in`" :meaning "the input signal" :values "numbers (`apply-effects`) or a `double` array (`apply-effects-raw`)"}
                  {:name "`effects`, `e`" :meaning "the effect" :values "an effect of `effect` or `compose-effects`"}
                  {:name "`reset`" :meaning "reset the state every `reset` samples" :values "a non-negative integer; 0 (default) never"}
                  {:name "`sample`" :meaning "one input sample" :values "a number"}])

;; All effects:

s/effects-list

;; A one pole low pass at 500 Hz and its output for an impulse. The effect prints its name and its last output:

(def lowpass-effect (s/effect :simple-lowpass {:rate 22050.0 :cutoff 500.0}))

lowpass-effect

(take 5 (s/apply-effects (s/unit-impulse 50) lowpass-effect))

;; One sample at a time: the effect called with a sample returns the next effect, which called without arguments gives the
;; output. The original effect does not change:

(def after-one (lowpass-effect 1.0))

[(after-one) (lowpass-effect) ((s/single-pass lowpass-effect 1.0))]

(s/reset-effects after-one)

;; With `reset`, `apply-effects` restarts the effect every 20 samples, so the impulse response repeats on a constant
;; input:

(def restarted (s/apply-effects (repeat 60 1.0) lowpass-effect 20))

(charts/series [["reset every 20 samples" (map-indexed vector restarted)]
                ["no reset" (map-indexed vector (s/apply-effects (repeat 60 1.0) lowpass-effect))]]
               {:title "A low pass effect on a constant input" :x "sample" :y "output"})

;; `apply-effects-raw` takes and returns `double` arrays, the same values:

(= (seq (s/apply-effects-raw (double-array (repeat 60 1.0)) lowpass-effect 20)) restarted)

(book/examples
 (count s/effects-list)
 ((s/effect :gain 2.0) 1.5)
 (((s/effect :gain 2.0) 1.5))
 (((s/effect :clipping {:method :hard}) 3.0))
 (s/apply-effects [1.0 2.0 3.0] (s/effect :gain {:gain -1.0}))
 (seq (s/apply-effects-raw (double-array [1.0 2.0]) (s/effect :gain 0.5)))
 ((s/reset-effects ((s/effect :gain 2.0) 1.0))))

;; ## Composing effects

(book/defined-functions "Composing effects" '[compose-effects])

;; An effects chain passes each sample through several effects in turn, as the pedals of a guitar or the inserts of a
;; mixer. `compose-effects` builds the chain as one effect, ordered as `comp` orders functions: the last argument
;; processes the sample first. Each part keeps its own state; the chain is applied, called and reset as a single effect.
;;
;; The call:
;;
;; * `(compose-effects e & es)` - the chain, `e` last; returns an effect (`e` itself without `es`).

(book/parameters [{:name "`e`, `es`" :meaning "the effects of the chain" :values "effects of `effect` or `compose-effects`"}])

;; A gain of 4 into a hard clipping: the chain prints its parts in processing order:

(def drive-chain (s/compose-effects (s/effect :clipping {:method :hard}) (s/effect :gain 4.0)))

drive-chain

(s/apply-effects [0.1 0.2 0.3 0.4] drive-chain)

;; The order matters: clipping first, then the gain:

(s/apply-effects [0.1 0.2 0.3 0.4] (s/compose-effects (s/effect :gain 4.0) (s/effect :clipping {:method :hard})))

(book/examples
 (s/apply-effects [1.0] (s/compose-effects (s/effect :gain 2.0)))
 (s/apply-effects [1.0] (s/compose-effects (s/effect :gain 2.0) (s/effect :gain 3.0)))
 (str (s/compose-effects (s/effect :gain 2.0) (s/effect :distort))))

;; ## Custom effects

(book/defined-functions "Custom effects" '[effect-node])

;; `effect-node` turns a step function into an effect, for a processing step the catalogue lacks. The step function,
;; called without arguments, returns the initial state; called with a sample and a state, it returns the output and the
;; next state as a `fastmath.signal.SampleAndState`.
;;
;; The call:
;;
;; * `(effect-node effect-name f)` - the effect of the step function `f`; returns an effect.

(book/parameters [{:name "`effect-name`" :meaning "the name shown when the effect prints" :values "a keyword"}
                  {:name "`f`" :meaning "the step function" :values "`([])` - the initial state; `([sample state])` - a `SampleAndState` of the output and the next state"}])

;; The running mean of all samples seen so far, the state a pair of the sum and the count:

(def running-mean
  (s/effect-node :running-mean
                 (fn
                   ([] [0.0 0])
                   ([x [sum n]] (let [sum (+ sum x) n (inc n)]
                                  (SampleAndState. (/ sum n) [sum n]))))))

running-mean

(s/apply-effects [1.0 2.0 3.0 4.0] running-mean)

;; It composes and resets as any effect:

(s/apply-effects [1.0 2.0 3.0 4.0] (s/compose-effects (s/effect :gain 10.0) running-mean) 2)

;; ## Catalogue

;; The 27 effects by kind, with their parameters (the defaults in brackets; frequencies in Hz, gains in dB unless
;; stated). Every rate parameter is `:rate` or `:fs`, default 44100.
;;
;; **Filters:**
;;
;; * `:simple-lowpass`, `:simple-highpass` - one pole RC filters (the high pass is the input minus the low pass):
;;   `:cutoff` (2000).
;; * `:biquad-lp`, `:biquad-hp`, `:biquad-bp` - cookbook low pass, high pass, band pass (see [Biquad
;;   coefficients](signal.filters.html#biquad-coefficients)): `:fc` (1000), `:bw` in octaves (1.0).
;; * `:biquad-eq` - peaking equalizer: `:fc`, `:gain` (0), `:bw`.
;; * `:biquad-ls`, `:biquad-hs` - low and high shelf: `:fc`, `:gain`, `:slope` (1.5, $S = 1$ the steepest monotonic).
;; * `:dj-eq` - a three band equalizer, a high shelf at 10 kHz and peaks at 1 kHz and 100 Hz (scaled by
;;   `rate/44100`): `:hi`, `:mid`, `:low` (0), `:shelf-slope` (1.5), `:peak-bw` (1.0).
;; * `:basstreble` - Audacity Bass and Treble shelves: `:bass`, `:treble` (1.0), `:gain` (0), `:slope` (0.4),
;;   `:bass-freq` (250), `:treble-freq` (4000).
;; * `:svf1` - state variable filter (swh `svf_1214`): `:cutoff` (1000), `:kind` (`:lowpass`, `:highpass`, `:bandpass`,
;;   `:notch`, `:allpass` - here low minus high), `:Q` from 0 to 1.0655 (0.5), `:oversamples` (1), `:resonance` (0.01).
;; * `:svf2` - state variable filter (Mutable Instruments): `:cutoff` (1000), `:Q` (0.5), `:kind` (`:lowpass`,
;;   `:highpass`, `:bandpass`, `:bandpass-normalized` - unit gain at the cutoff, `:notch`), `:tan` (`:exact`, `:dirty`,
;;   `:fast`, `:accurate` - approximations of the tangent of the prewarping).
;; * `:svf3` - linear trapezoidal state variable filter (Cytomic): `:cutoff`, `:Q`, `:kind` (`:lowpass`, `:bandpass`,
;;   `:highpass`, `:notch`, `:peak` - high minus low, `:allpass`, `:bell`, `:lowshelf`, `:highshelf`), `:gaindb` (0, for
;;   the bell and the shelves), `:tan`.
;; * `:vcf303` - a TB-303 style resonant filter with an envelope: `:cutoff`, `:resonance`, `:env-mod`, `:decay` (0 to 1;
;;   0.8, 0.8, 0.5, 1.0), `:gain` (1.0), `:trigger` (`false`; `true` fires the envelope when the effect is created or
;;   reset).
;; * `:iir` - an IIR filter of `fastmath.signal.iir`, `(effect :iir filter)`, reset with the effect.
;; * `:phaser-allpass` - a first order all pass with the coefficient $(1 - d)/(1 + d)$: `:delay` $d$ (0.5).
;;
;; **Distortion and level:**
;;
;; * `:gain` - multiplies by `:gain` (1.0), `(effect :gain g)`.
;; * `:distort` - $(1 + k) x / (k + |x|)$: `:factor` $k$ (1.0), smaller is harder.
;; * `:foverdrive` - fast overdrive (swh): `:drive` (2.0).
;; * `:clipping` - `:method` (`:hard` - clamps to $[-1, 1]$, `:hyperbolic` - $\tanh$, `:soft` - the cubic $x - x^3/3$,
;;   $\pm 2/3$ outside $[-1, 1]$), `:pregain` (1.0).
;; * `:decimator` - sample rate and bit depth reduction: `:bits` (2), `:fs` - the reduced rate (4410), `:rate` - the input rate.
;; * `:bandwidth-limit` - limits the change per sample to `freq/rate` (CMT lofi): `:freq` (1000).
;; * `:slew-limit` - limits the rise and fall per second: `:maxrise`, `:maxfall` (500).
;; * `:fm` - modulates the signal on a cosine carrier, quantizes and demodulates: `:quant` levels (10, 0 none), `:omega`
;;   (0.014), `:phase` (0.00822).
;; * `:divider` - an octave divider (swh): `:denom` (2).
;;
;; **Time:**
;;
;; * `:echo` - Audacity echo: `:delay` in seconds (0.5), `:decay` (0.5).
;; * `:mda-thru-zero` - mda ThruZero flanger: `:speed`, `:depth`, `:mix`, `:depth-mod`, `:feedback` from 0 to 1 (0.3,
;;   0.43, 0.47, 1.0, 0.3).
;;
;; The input of the gallery: a 110 Hz sawtooth plucked twice a second, an amplitude decaying from 0.5:

(def pluck-input
  (s/sample-waveform (s/waveform :saw {:f 110.0 :amplitude (fn [t] (* 0.5 (m/exp (* -6.0 (m/frac (* 2.0 t))))))})
                     22050.0 2.0))

(charts/series [["input" (map-indexed (fn [i x] [(/ i 22050.0) x]) (take 22050 pluck-input))]]
               {:markers? false :title "Gallery input: a plucked 110 Hz sawtooth, the first second" :x "time (s)" :y "x"})

(charts/audio pluck-input)

;; Every effect with the parameters of its panel title (all at `:rate 22050`): the first 30 ms of the input (blue) and
;; the output (orange), and the output sound:

(def gallery-effects
  [["simple-lowpass" {:cutoff 500.0}]
   ["simple-highpass" {:cutoff 2000.0}]
   ["biquad-lp" {:fc 500.0}]
   ["biquad-hp" {:fc 2000.0}]
   ["biquad-bp" {:fc 1000.0 :bw 1.0}]
   ["biquad-eq" {:fc 1000.0 :gain 12.0}]
   ["biquad-ls" {:fc 300.0 :gain 12.0}]
   ["biquad-hs" {:fc 2000.0 :gain -12.0}]
   ["dj-eq" {:hi -12.0 :low 6.0}]
   ["basstreble" {:bass 9.0 :treble -9.0}]
   ["svf1" {:cutoff 800.0 :Q 1.0}]
   ["svf2" {:cutoff 1000.0 :Q 4.0 :kind :bandpass}]
   ["svf3" {:cutoff 1000.0 :Q 2.0 :kind :bell :gaindb 12.0}]
   ["vcf303" {:trigger true}]
   ["iir" nil]
   ["phaser-allpass" {:delay 0.3}]
   ["gain" {:gain 0.5}]
   ["distort" {:factor 0.1}]
   ["foverdrive" {:drive 5.0}]
   ["clipping" {:method :hyperbolic :pregain 4.0}]
   ["decimator" {:bits 4.0 :fs 4000.0}]
   ["bandwidth-limit" {:freq 500.0}]
   ["slew-limit" {:maxrise 50.0 :maxfall 50.0}]
   ["fm" {}]
   ["divider" {:denom 2}]
   ["echo" {:delay 0.25 :decay 0.5}]
   ["mda-thru-zero" {}]])

(defn make-effect
  "A new effect of the gallery entry `[nm params]` at 22050 Hz; `:iir` wraps a 4th order Butterworth low pass at 800 Hz."
  [[nm params]]
  (if (= nm "iir")
    (s/effect :iir (iir/butterworth :lowpass 4 {:cutoff 800.0 :fs 22050.0}))
    (s/effect (keyword nm) (assoc params :rate 22050.0))))

(defn effect-panel
  "The gallery panel of the entry `[nm params]`: its title, the first 30 ms of the input and the output, the output sound."
  [[nm params :as entry]]
  (let [out (vec (s/apply-effects pluck-input (make-effect entry)))
        points (fn [xs] (map-indexed (fn [i x] [(* 1000.0 (/ i 22050.0)) x]) (take 662 xs)))]
    [(str nm " " (if (= nm "iir") "butterworth 800 Hz" (pr-str params)))
     [["input" (points pluck-input)] ["output" (points out)]]
     out]))

(charts/waveform-gallery (map effect-panel gallery-effects) {:width 480 :height 280 :quality 0.8 :legend "input blue, output orange; time in ms"})

;; `make-effect` creates a fresh effect for each panel (the echo and the flanger have mutable buffers), `effect-panel`
;; runs it and cuts the first 30 ms. The echo and the flanger act later than 30 ms: listen to them.

;; ## Comparison

;; Five low pass effects with the cutoff 1000 Hz at 22050 Hz: the one pole filter, the cookbook biquad with $Q =
;; 1/\sqrt{2}$ (as a bandwidth in octaves), the state variable filters `:svf2` and `:svf3` with $Q = 1/\sqrt{2}$ and a
;; 2nd order Butterworth filter. The response of an effect is the Fourier transform of its impulse response, here
;; computed by `fir/response` of 4096 samples of it. Below each response is the plucked sawtooth of the
;; [Catalogue](#catalogue) after the effect:

(def q-bandwidth (bq/Q->bandwidth (/ (m/sqrt 2.0)) 1000.0 22050.0))

(def lowpass-effects
  [["simple-lowpass" (s/effect :simple-lowpass {:rate 22050.0 :cutoff 1000.0})]
   ["biquad-lp" (s/effect :biquad-lp {:rate 22050.0 :fc 1000.0 :bw q-bandwidth})]
   ["svf2" (s/effect :svf2 {:rate 22050.0 :cutoff 1000.0 :Q (/ (m/sqrt 2.0))})]
   ["svf3" (s/effect :svf3 {:rate 22050.0 :cutoff 1000.0 :Q (/ (m/sqrt 2.0))})]
   ["iir butterworth 2" (s/effect :iir (iir/butterworth :lowpass 2 {:cutoff 1000.0 :fs 22050.0}))]])

(def effect-responses
  (for [[nm e] lowpass-effects]
    [nm (fir/response (vec (s/apply-effects (s/unit-impulse 4096) e)) 4096)]))

(charts/response-gallery (map (fn [[nm h] [_ e]] [nm h (vec (s/apply-effects pluck-input e))]) effect-responses lowpass-effects)
                         {:fs 22050.0 :cutoff 1000.0 :y-domain [-60.0 5.0]})

;; The error of each is the distance of its -3 dB frequency from 1000 Hz, relative to 1000 Hz, and its gain at 4000 Hz
;; (two octaves above):

(defn effect-errors
  "The relative error of the -3 dB frequency and the gain at 4000 Hz of the response `h` (fs = 22050 Hz)."
  [h]
  (let [step (/ 22050.0 (* 2.0 (count h)))
        db (mapv (fn [z] (s/linear->db (cplx/abs z))) h)
        k3 (count (take-while (fn [d] (> d -3.0)) db))]
    {"-3 dB frequency error" (abs (- (* k3 step) 1000.0))
     "gain at 4000 Hz" (cplx/abs (h (long (/ 4000.0 step))))}))

(def lowpass-effect-errors (for [[nm h] effect-responses] [nm (update (effect-errors h) "-3 dB frequency error" #(/ % 1000.0))]))

(charts/error-dots lowpass-effect-errors {:title "Cutoff error and attenuation of low pass effects" :x "error (log scale)"})

;; The four second order effects have the same response and sound the same: with $Q = 1/\sqrt{2}$ each is the 2nd order Butterworth
;; filter. Their -3 dB frequency is 1000 Hz within the frequency step of the response, $22050/4096 \approx 5.4$ Hz, and
;; they attenuate about four and a half times as much at 4000 Hz as the one pole filter, which reaches -3 dB at about
;; 880 Hz.

;; ## Use cases

;; #### A distorted, echoing pluck

;; A guitar-like chain:
;;
;; 1. Overdrive the plucked sawtooth.
;; 2. Soften it with a low pass.
;; 3. Add an echo.
;; 4. Compose the three in processing order and apply the chain.
;;
;; Steps 1 to 4, the chain lists the overdrive first:

(def guitar-chain (s/compose-effects (s/effect :echo {:rate 22050.0 :delay 0.18 :decay 0.4})
                                     (s/effect :biquad-lp {:rate 22050.0 :fc 2500.0})
                                     (s/effect :foverdrive {:drive 8.0})))

guitar-chain

(def guitar (vec (s/apply-effects pluck-input guitar-chain)))

(charts/audio guitar)

(charts/series-panels (for [[nm xs] [["input" pluck-input] ["chain" guitar]]]
                        [nm [["signal" (map-indexed (fn [i x] [(/ i 22050.0) x]) xs)]]])
                      {:markers? false :columns 1 :height 440
                       :title "Overdrive, low pass and echo of the plucked sawtooth" :x "time (s)" :y "x"})

;; #### A lo-fi chord

;; A chord through a cheap converter:
;;
;; 1. Sum three sines into a chord.
;; 2. Reduce it to 6 bits at 3000 Hz with `:decimator`.
;; 3. Limit the slope with `:bandwidth-limit`.
;;
;; Step 1:

(def chord (s/sample-waveform (s/add-waveforms (s/waveform :sine {:f 220.0 :amplitude 0.25})
                                               (s/waveform :sine {:f 277.18 :amplitude 0.25})
                                               (s/waveform :sine {:f 329.63 :amplitude 0.25}))
                              22050.0 2.0))

;; Steps 2 and 3:

(def lofi (vec (s/apply-effects chord (s/compose-effects (s/effect :bandwidth-limit {:rate 22050.0 :freq 2000.0})
                                                         (s/effect :decimator {:rate 22050.0 :fs 3000.0 :bits 6.0})))))

(charts/audio lofi)

(charts/overlay [["chord" (take 441 chord)] ["lo-fi" (take 441 lofi)]]
                {:fs 22050.0 :title "A chord reduced to 6 bits at 3000 Hz, the first 20 ms" :x "time (s)" :y "x"})

;; #### A retriggered resonant filter

;; The TB-303 filter fires its envelope when it is created or reset, so a reset every half second makes a rhythm:
;;
;; 1. Take a steady sawtooth.
;; 2. Create `:vcf303` with `:trigger true`.
;; 3. Apply it with a reset every 11025 samples (0.5 s).
;;
;; Step 1:

(def steady-saw (s/sample-waveform (s/waveform :saw {:f 55.0 :amplitude 0.5}) 22050.0 2.0))

;; Steps 2 and 3:

(def acid (vec (s/apply-effects steady-saw (s/effect :vcf303 {:rate 22050.0 :trigger true :cutoff 0.5 :resonance 0.9 :env-mod 0.8 :decay 0.4}) 11025)))

(charts/audio acid)

;; From 0.4 s to 0.65 s: the resonance rings at every edge of the sawtooth; the reset at 0.5 s restarts the envelope,
;; heard as a new note in the sound above:

(charts/series-panels (for [[nm xs] [["sawtooth" steady-saw] ["vcf303, reset every 0.5 s" acid]]]
                        [nm [["signal" (map (fn [i] [(/ i 22050.0) (nth xs i)]) (range 8820 14333))]]])
                      {:markers? false :free-y? true :columns 1 :height 440
                       :title "A retriggered vcf303 on a 55 Hz sawtooth, 0.4 s to 0.65 s" :x "time (s)" :y "x"})

;; ## Reference

(reference/reference)
