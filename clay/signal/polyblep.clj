^:kindly/hide-code
(ns signal.polyblep
  (:require [fastmath.signal :as s]
            [fastmath.signal.waveform :as wave]
            [fastmath.kernel :as k]
            [fastmath.core :as m]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.signal.waveform)

;; # PolyBLEP waves {.unnumbered}

;; A PolyBLEP wave is an oscillator for digital audio: a naive shape with jumps and corners whose samples next to each
;; jump or corner are corrected by a short polynomial, so the wave keeps its bright sound without most of the aliasing
;; of the naive one. Use these waves for synthesizer sounds at any pitch. `fastmath.signal.waveform` holds 46 of them, a
;; port of Tale's `poly_blep.jsfx-inc` (after Kleimola, Lazzarini, Timoney and Välimäki, "Phaseshaping oscillator
;; algorithms for musical sound synthesis"). The sounds play at 22050 Hz for 2 seconds. This page covers:
;;
;; * **PolyBLEP waves**: the `polyblep-*` generators, their options and the pulse width, step and hard sync
;;   parameters.
;; * **Gallery**: the shape and the sound of each of the 46 waves.
;; * **Residuals**: `blep`, `blamp` and `bluh`, the correction polynomials of jumps, corners and curvature changes.
;; * **Defining a wave**: the macro `polyblep`.
;; * **Comparison**: the aliasing of PolyBLEP waves against the naive shapes.
;; * **Use cases**: pulse-width modulation and a hard sync sweep.
;;
;; The basic oscillators (sine, square, sawtooth, triangle, band-limited sums) are on the [Generation](signal.generation.html)
;; page.

(require '[fastmath.signal.waveform :as wave])

;; ## PolyBLEP waves

(book/defined-functions "PolyBLEP waves"
                        '[["sine" [wave/polyblep-sinn wave/polyblep-half wave/polyblep-half2 wave/polyblep-full
                                   wave/polyblep-sinp wave/polyblep-alt wave/polyblep-camel wave/polyblep-camela
                                   wave/polyblep-camel2 wave/polyblep-sin2]]
                          ["curves, triangle" [wave/polyblep-para wave/polyblep-arc wave/polyblep-circ
                                               wave/polyblep-tri wave/polyblep-hyptri wave/polyblep-trin wave/polyblep-tri2
                                               wave/polyblep-trip wave/polyblep-trap wave/polyblep-trap2]]
                          ["square, sawtooth" [wave/polyblep-sqr wave/polyblep-lpsqr2 wave/polyblep-lpsqr3
                                               wave/polyblep-intlpsqr2 wave/polyblep-intlpsqr3 wave/polyblep-bpsqr2
                                               wave/polyblep-sqrm1 wave/polyblep-sqr2 wave/polyblep-rect
                                               wave/polyblep-saw wave/polyblep-ramp wave/polyblep-sawp
                                               wave/polyblep-intsaw wave/polyblep-cubsaw]]
                          ["sawtooth, staircase, sync" [wave/polyblep-sinsaw wave/polyblep-hpsaw6 wave/polyblep-sawm1
                                                        wave/polyblep-sawn wave/polyblep-hwsaw wave/polyblep-logit3
                                                        wave/polyblep-stairs wave/polyblep-stairs3 wave/polyblep-stairs2
                                                        wave/polyblep-hstri wave/polyblep-hssqr wave/polyblep-hssaw]]])

;; A wave is generated sample by sample: the phase $p_i$ in cycles advances by the phase step $\Delta = f / f_s$ per
;; sample and wraps at 1. The sample is the shape $w$ at the phase, scaled by the amplitude $A$ and a fade gain $g$:
;;
;; $$x_i = A\, g(\Delta)\, w(p_i, \Delta), \qquad p_{i+1} = \{p_i + \Delta\}$$
;;
;; where $\{\cdot\}$ is the fractional part and the phase offset $\varphi$ is added to $p_i$. The shape depends on
;; $\Delta$ only near its jumps and corners, where the residuals (see [Residuals](#residuals)) correct it. Above a
;; quarter of the sample rate a wave has too few samples per cycle, so the gain fades it out:
;;
;; $$g(\Delta) = \begin{cases} 1 & \Delta \le 0.2 \\ 1 - \left(20 (\Delta - 0.2)\right)^2 & 0.2 < \Delta < 0.25 \\ 0 & \Delta \ge 0.25 \end{cases}$$
;;
;; The waves are infinite lazy sequences of samples, not functions of time: take as many samples as needed. Every
;; option can change in time (a function of the time $t_i = i / f_s$), so a wave follows an envelope or a modulation.
;;
;; The calls:
;;
;; * `(wave/polyblep-saw)` and the same for every wave without a required parameter - the wave at 1 Hz and 44100 Hz;
;;   returns an infinite lazy sequence of doubles.
;; * `(wave/polyblep-saw opts)` and the same for every wave - the wave with `:f`, `:phase`, `:amplitude`, `:fs` and its
;;   parameter `:pw`, `:n` or `:f2`; returns an infinite lazy sequence of doubles.
;;
;; The hard sync waves `polyblep-hstri`, `polyblep-hssqr`, `polyblep-hssaw` need `:f2`, so they have no useful 0-arity
;; (it throws).

(book/parameters [{:name "`:f`" :meaning "the frequency $f$ in Hz" :values "a number (default 1.0) or a function of time; negative frequencies run the wave backwards without correction"}
                  {:name "`:phase`" :meaning "the phase offset $\\varphi$ in cycles" :values "a number (default 0.0) or a function of time"}
                  {:name "`:amplitude`" :meaning "the amplitude $A$" :values "a number (default 1.0) or a function of time"}
                  {:name "`:fs`" :meaning "the sample rate $f_s$ in Hz" :values "a positive number (default 44100.0)"}
                  {:name "`:pw`" :meaning "`half2`, `tri2`, `trip`, `trap2`, `sqr2`, `rect`, `hwsaw`, `stairs3`, `stairs2`: the pulse width" :values "from 0 to 1 (default 0.5), a number or a function of time"}
                  {:name "`:n`" :meaning "`sinn`, `trin`, `sawn`: the number of steps per half cycle" :values "an integer, at least 1 (default 1)"}
                  {:name "`:f2`" :meaning "`hstri`, `hssqr`, `hssaw`: the frequency of the follower wave in Hz, restarted every cycle of the leader `:f`" :values "required, a number or a function of time"}])

;; A sawtooth at 440 Hz:

(take 5 (wave/polyblep-saw {:f 440.0 :fs 22050.0}))

;; #### Pulse width, steps, hard sync

;; `:pw` sets the width of the pulse part of a cycle. The rectangle `rect` has no DC: its levels are $2(1 - pw)$ and
;; $-2\,pw$, outside $[-1, 1]$ for a pulse width other than 0.5:

(def rect-curves
  (for [pw [0.1 0.25 0.5]]
    [(str ":pw " pw) (map-indexed (fn [i x] [(/ i 1000.0) x]) (take 1000 (wave/polyblep-rect {:f 2.0 :fs 1000.0 :pw pw})))]))

(charts/series-panels (for [[nm points] rect-curves] [nm [["rect" points]]])
                      {:markers? false :columns 1 :height 600
                       :title "polyblep-rect with three pulse widths (f = 2 Hz)" :x "time (s)" :y "x"})

;; `:n` divides each half cycle into steps:

(def stepped-curves
  (for [n [1 2 4]]
    [(str ":n " n) (map-indexed (fn [i x] [(/ i 1000.0) x]) (take 1000 (wave/polyblep-sawn {:f 1.0 :fs 1000.0 :n n})))]))

(charts/series-panels (for [[nm points] stepped-curves] [nm [["sawn" points]]])
                      {:markers? false :columns 1 :height 600
                       :title "polyblep-sawn with 1, 2 and 4 steps (f = 1 Hz)" :x "time (s)" :y "x"})

;; `:f2` is the frequency of a follower wave which restarts at every cycle of the leader `:f`; a ratio $f_2 / f$ that is
;; not an integer cuts the last follower cycle short:

(def sync-curves
  (for [f2 [2.0 3.5]]
    [(str ":f2 " f2) (map-indexed (fn [i x] [(/ i 1000.0) x]) (take 1000 (wave/polyblep-hssaw {:f 1.0 :fs 1000.0 :f2 f2})))]))

(charts/series-panels (for [[nm points] sync-curves] [nm [["hssaw" points]]])
                      {:markers? false :columns 1 :height 440
                       :title "polyblep-hssaw, leader 1 Hz, followers 2 Hz and 3.5 Hz" :x "time (s)" :y "x"})

;; #### The fade

;; The peak of `polyblep-sqr` against the phase step $f / f_s$: full up to 0.2, silent from 0.25:

(def fade-points
  (for [r (range 0.15 0.2801 0.005)]
    [r (reduce max (map abs (take 2000 (wave/polyblep-sqr {:f (* r 1000.0) :fs 1000.0}))))]))

(charts/series [["peak" fade-points]] {:title "Peak of polyblep-sqr against the phase step" :x "f / fs" :y "peak amplitude"})

;; #### The state of `circ`

;; `polyblep-circ` filters a square, so it remembers its past samples; every call starts a new sequence from a fresh
;; state, and two sequences are equal:

(= (take 100 (wave/polyblep-circ {:f 220.0 :fs 22050.0})) (take 100 (wave/polyblep-circ {:f 220.0 :fs 22050.0})))

(book/examples
 (first (wave/polyblep-sqr))
 (nth (wave/polyblep-sqr {:f 1.0 :fs 16.0}) 2)
 (nth (wave/polyblep-tri {:f 1.0 :fs 16.0 :amplitude 2.0}) 4)
 (nth (wave/polyblep-rect {:f 1.0 :fs 16.0 :pw 0.25}) 2)
 (nth (wave/polyblep-rect {:f 1.0 :fs 16.0 :pw 0.25}) 6)
 (nth (wave/polyblep-sawn {:f 1.0 :fs 16.0 :n 2}) 5)
 (first (wave/polyblep-sin2 {:f 1.0 :fs 8.0 :phase 0.25}))
 (count (take 10 (wave/polyblep-hssaw {:f 1.0 :f2 1.5}))))

;; ## Gallery

;; Every wave at 2 Hz over one second (sampled at 1000 Hz, so the corrections are too small to see), with 2 seconds of
;; sound at 220 Hz and amplitude 0.5. The waves with a pulse width use `:pw 0.3`, the stepped ones `:n 3`, the hard
;; sync ones a follower at 2.5 times the leader frequency:

(def wave-groups
  [["sine" ["sinn" "half" "half2" "full" "sinp" "alt" "camel" "camela" "camel2" "sin2"]]
   ["curves" ["para" "arc" "circ"]]
   ["triangle" ["tri" "hyptri" "trin" "tri2" "trip" "trap" "trap2"]]
   ["square" ["sqr" "lpsqr2" "lpsqr3" "intlpsqr2" "intlpsqr3" "bpsqr2" "sqrm1" "sqr2" "rect"]]
   ["sawtooth" ["saw" "ramp" "sawp" "intsaw" "cubsaw" "sinsaw" "hpsaw6" "sawm1" "sawn" "hwsaw" "logit3"]]
   ["staircase" ["stairs" "stairs3" "stairs2"]]
   ["hard sync" ["hstri" "hssqr" "hssaw"]]])

(defn wave-options
  "The options of the gallery panel of the wave `nm` at the frequency `f` and the sample rate `fs`."
  [nm f fs]
  (merge {:f f :fs fs :pw 0.3 :n 3}
         (when (#{"hstri" "hssqr" "hssaw"} nm) {:f2 (* 2.5 f)})))

(defn wave-panel
  "The gallery panel of the wave `nm`: its title, one second at 2 Hz and 2 seconds of sound at 220 Hz."
  [nm]
  (let [generator (ns-resolve 'fastmath.signal.waveform (symbol (str "polyblep-" nm)))]
    [nm
     (take 1000 (generator (wave-options nm 2.0 1000.0)))
     (vec (take 44100 (generator (assoc (wave-options nm 220.0 22050.0) :amplitude 0.5))))]))

(apply book/tabs 3 (for [[group names] wave-groups]
                     [group (charts/waveform-gallery (map wave-panel names) {:fs 1000.0 :width 480 :height 280 :quality 0.8})]))

;; `wave-options` sets the parameters of a panel, `wave-panel` generates its shape and its sound.

;; ## Residuals

(book/defined-functions "Residuals" '[wave/blep wave/blamp wave/bluh])

;; A sampled jump is a step between two samples, and its spectrum decays slowly: most of the aliasing of a naive wave
;; comes from its jumps, then from its corners (jumps of the slope). A residual is the difference between a band-limited
;; step (or corner) and the naive one: a polynomial in the two samples around the event, zero elsewhere. Adding it
;; to the naive shape replaces the hard step with a smooth one. With the phase $t \in [0, 1)$, the event at the wrap
;; from 1 to 0, and the phase step $\Delta$:
;;
;; * the step residual (PolyBLEP), for a jump of height 1:
;;
;; $$\operatorname{blep}(t, \Delta) = \begin{cases} -\left(\frac{t}{\Delta} - 1\right)^2 & t < \Delta \\ \left(\frac{t - 1}{\Delta} + 1\right)^2 & t > 1 - \Delta \\ 0 & \text{otherwise} \end{cases}$$
;;
;; * the ramp residual (PolyBLAMP), the integral of the step one, for a change of the slope by 1 per cycle:
;;
;; $$\operatorname{blamp}(t, \Delta) = \begin{cases} -\frac{1}{3}\left(\frac{t}{\Delta} - 1\right)^3 & t < \Delta \\ \frac{1}{3}\left(\frac{t - 1}{\Delta} + 1\right)^3 & t > 1 - \Delta \\ 0 & \text{otherwise} \end{cases}$$
;;
;; * the curvature residual, a polynomial of the 4th order, for a change of the curvature, with $u = \left(\frac{t}{\Delta} - 1\right)^2$ for $t < \Delta$ and $u = \left(\frac{t - 1}{\Delta} + 1\right)^2$ for $t > 1 - \Delta$:
;;
;; $$\operatorname{bluh}(t, \Delta) = \begin{cases} -4 (u^2 - u) & t < \Delta \\ 4 (u^2 - u) & t > 1 - \Delta \\ 0 & \text{otherwise} \end{cases}$$
;;
;; A wave places them at its events by shifting the phase; the residual of a jump is scaled by the height of the jump
;; (subtracted for a jump down), the one of a corner by the change of the slope times $\Delta$.
;;
;; The calls:
;;
;; * `(wave/blep t dt)` - the step residual; returns a double.
;; * `(wave/blamp t dt)` - the ramp residual; returns a double.
;; * `(wave/bluh t dt)` - the curvature residual; returns a double.

(book/parameters [{:name "`t`" :meaning "the phase $t$ in cycles, the event at 0 (and 1)" :values "from 0 to 1"}
                  {:name "`dt`" :meaning "the phase step $\\Delta = f / f_s$" :values "from 0 to 0.5; the residual is non-zero within $\\Delta$ of the event"}])

;; The three residuals for $\Delta = 0.1$: non-zero only within one phase step of the event at the wrap:

(charts/panels [["blep" (fn [t] (wave/blep t 0.1))]
                ["blamp" (fn [t] (wave/blamp t 0.1))]
                ["bluh" (fn [t] (wave/bluh t 0.1))]]
               {:domain [0.0 0.999] :y-domain [-1.1 1.1] :columns 1 :height 660 :title "Residuals for the phase step 0.1"
                :x "phase t (cycles)" :y "residual"})

;; The samples of a naive sawtooth and of `polyblep-saw` at 2000 Hz and 22050 Hz: the sawtooth jumps at half a
;; cycle, and the two samples next to each jump are moved towards each other:

(def naive-saw (s/sample-waveform (s/waveform :saw {:f 2000.0}) 22050.0 0.0015))

(def corrected-saw (take (count naive-saw) (wave/polyblep-saw {:f 2000.0 :fs 22050.0})))

(charts/series [["naive" (map-indexed (fn [i x] [i x]) naive-saw)]
                ["polyblep-saw" (map-indexed (fn [i x] [i x]) corrected-saw)]]
               {:title "Samples of a 2000 Hz sawtooth at 22050 Hz" :x "sample" :y "x"})

;; Away from the jumps the samples agree, so `polyblep-saw` is the naive sawtooth plus a `blep` at each jump; the
;; differences of the first 8 samples, non-zero at the samples 5 and 6 around the first jump:

(map (fn [a b] (- b a)) (take 8 naive-saw) (take 8 corrected-saw))

(book/examples
 (wave/blep 0.0625 0.125)
 (wave/blep 0.9375 0.125)
 (wave/blep 0.5 0.125)
 (wave/blamp 0.0 0.125)
 (wave/bluh 0.0625 0.125))

;; ## Defining a wave

(book/defined-functions "Defining a wave" '[wave/polyblep])

;; `polyblep` defines a new wave generator from a shape: a function of the phase and the phase step (and the extra
;; parameter) which adds the residuals at its events. It defines the var `polyblep-<wave>` in the current namespace,
;; with the options of the built-in waves.
;;
;; The call:
;;
;; * `(wave/polyblep wave param doc fun)` - defines `polyblep-<wave>`, a function of an optional options map returning an
;;   infinite lazy sequence; returns the var.

(book/parameters [{:name "`wave`" :meaning "the name" :values "a symbol, the var is `polyblep-<wave>`"}
                  {:name "`param`" :meaning "the extra parameter passed to `fun` as its third argument"
                   :values "`nil` - none; `:pw` - the pulse width from 0 to 1 (default 0.5); `:n` - the number of steps (default 1); `:f2` - the ratio of the follower frequency `:f2` to `:f` (`:f2` required); `:state` - none, `fun` is a function without arguments returning a new shape function `(t, dt, p)` for every sequence (a stateful wave)"}
                  {:name "`doc`" :meaning "the docstring of the defined var" :values "a string"}
                  {:name "`fun`" :meaning "the shape $w(t, \\Delta)$ of amplitude 1" :values "a function of the phase `t` in $[0, 1)$, the phase step `dt` (and the parameter), with primitive `double` arguments and result"}])

;; A falling sawtooth: the rising shape negated, the jump up corrected by adding `blep`:

^:kind/hidden
(wave/polyblep downsaw nil "Falling sawtooth."
               (fn ^double [^double t ^double dt]
                 (let [t (m/frac (+ t 0.5))]
                   (+ (- 1.0 (* 2.0 t)) (wave/blep t dt)))))

;; It is the negated `polyblep-saw`:

(def downsaw-samples (take 30 (polyblep-downsaw {:f 2205.0 :fs 22050.0})))

(charts/series [["polyblep-downsaw" (map-indexed vector downsaw-samples)]
                ["polyblep-saw" (map-indexed vector (take 30 (wave/polyblep-saw {:f 2205.0 :fs 22050.0})))]]
               {:title "The defined falling sawtooth and the built-in one (2205 Hz at 22050 Hz)" :x "sample" :y "x"})

(reduce max (map (fn [a b] (abs (+ a b))) downsaw-samples (wave/polyblep-saw {:f 2205.0 :fs 22050.0})))

;; ## Comparison

;; Four shapes, each naive (`fastmath.signal/waveform`) and PolyBLEP, at 1760 Hz and 22050 Hz: the aliased power is
;; the fraction of the power of one second outside the multiples of 1760 Hz (`aliased-fraction` sums those bins of the
;; power spectrum). The rectangle and the square with the duty cycle 0.25 differ only by an offset and a scale:

(def naive-and-polyblep
  [["sawtooth" (s/waveform :saw {:f 1760.0}) wave/polyblep-saw {}]
   ["square" (s/waveform :square {:f 1760.0}) wave/polyblep-sqr {}]
   ["triangle" (s/waveform :triangle {:f 1760.0}) wave/polyblep-tri {}]
   ["rectangle, pw 0.25" (s/waveform :square {:f 1760.0 :duty 0.25}) wave/polyblep-rect {:pw 0.25}]])

(defn aliased-fraction
  "The fraction of the power of one second of samples `xs` at `fs` on bins which are not multiples of `pitch`."
  [xs pitch fs]
  (let [{:keys [freqs spectrum]} (s/spectrum (take (long fs) xs) {:fs fs :method :power})
        harmonic? (fn [f] (and (pos? f) (< (abs (- (/ f pitch) (Math/rint (/ f pitch)))) 1.0e-9)))
        total (reduce + (rest spectrum))
        aliased (reduce + (map (fn [f p] (if (or (zero? f) (harmonic? f)) 0.0 p)) freqs spectrum))]
    (/ aliased total)))

(def shape-aliasing
  (for [[nm naive generator opts] naive-and-polyblep]
    [nm {"naive" (aliased-fraction (s/sample-waveform naive 22050.0) 1760.0 22050.0)
         "PolyBLEP" (aliased-fraction (generator (merge {:f 1760.0 :fs 22050.0} opts)) 1760.0 22050.0)}]))

(charts/error-dots shape-aliasing {:title "Aliased power of naive and PolyBLEP waves at 1760 Hz" :x "aliased power fraction (log scale)"})

;; The values and the ratio naive / PolyBLEP:

(book/table ["wave" "naive" "PolyBLEP" "ratio"]
            (for [[nm m] shape-aliasing]
              [nm (format "%.3g" (m "naive")) (format "%.3g" (m "PolyBLEP")) (format "%.0f" (/ (m "naive") (m "PolyBLEP")))]))

;; The power spectra of the naive and the PolyBLEP square: the aliases between the odd harmonics drop, most near the
;; harmonics:

(def square-spectra
  [["naive square" (s/spectrum (s/sample-waveform (s/waveform :square {:f 1760.0}) 22050.0) {:fs 22050.0 :method :power :db? true})]
   ["polyblep-sqr" (s/spectrum (take 22050 (wave/polyblep-sqr {:f 1760.0 :fs 22050.0})) {:fs 22050.0 :method :power :db? true})]])

(charts/arrange (for [[nm {:keys [freqs spectrum]}] square-spectra]
                  (charts/stems spectrum {:xs freqs :baseline -120.0 :y-domain [-120.0 0.0] :markers? false :title nm
                                          :x "frequency (Hz)" :y "power (dB, floor -120)"}))
                {:height 360 :title "Power spectra of 1760 Hz squares (fs = 22050 Hz)"})

;; The triangle has corners but no jumps, so even its naive version aliases about a hundred times less than the waves
;; with jumps. The correction keeps a part of the aliasing of every wave, because a two-sample polynomial band-limits
;; a step or a corner only approximately.

;; ## Use cases

;; #### Pulse-width modulation

;; A pulse whose width sweeps, the classic analog synthesizer sound:
;;
;; 1. Write the pulse width as a function of time.
;; 2. Generate `polyblep-rect` with it and take 2 seconds.
;; 3. Compare the start and the end.
;;
;; Step 1, from 0.1 to 0.5 over 2 seconds:

(defn pulse-width [t] (+ 0.1 (* 0.2 t)))

;; Step 2, 110 Hz at amplitude 0.4:

(def pwm (vec (take 44100 (wave/polyblep-rect {:f 110.0 :fs 22050.0 :amplitude 0.4 :pw pulse-width}))))

(charts/audio pwm)

;; Step 3, the first and the last 20 ms: the pulse widens and its levels approach $\pm 0.4$:

(charts/series [["start, pw 0.1" (map-indexed (fn [i x] [(/ i 22.05) x]) (subvec pwm 0 441))]
                ["end, pw 0.5" (map-indexed (fn [i x] [(/ i 22.05) x]) (subvec pwm 43659 44100))]]
               {:markers? false :title "Pulse-width modulated rectangle, the first and the last 20 ms" :x "time in the window (ms)" :y "x"})

;; #### A hard sync sweep

;; The sound of a follower oscillator restarted by a leader, with the follower frequency sweeping:
;;
;; 1. Write the follower frequency as a function of time, from 1 to 8 times the leader.
;; 2. Generate `polyblep-hssaw` with it.
;; 3. Read the spectrogram: the pitch stays at the leader frequency while a peak of the spectrum (a formant) moves up.
;;
;; Step 1, the leader at 110 Hz:

(defn follower-frequency [t] (* 110.0 (+ 1.0 (* 3.5 t))))

;; Step 2, 2 seconds at 8000 Hz:

(def sync-sweep (vec (take 16000 (wave/polyblep-hssaw {:f 110.0 :f2 follower-frequency :fs 8000.0 :amplitude 0.5}))))

(charts/audio sync-sweep {:fs 8000})

;; Step 3, the spectrogram with a Hann window of 1024 samples: the harmonics of 110 Hz stay in place while the
;; strongest of them move up with the follower:

(charts/spectrogram (s/stft sync-sweep {:fs 8000.0 :window (k/window :hann 1024) :overlap 0.75})
                    {:db? true :db-range 50.0 :signal sync-sweep :fs 8000.0
                     :title "Spectrogram of a hard sync sweep, leader 110 Hz, follower 110 Hz to 880 Hz"
                     :x "time (s)" :y "frequency (Hz)"})

;; ## Reference

(reference/reference)
