^:kindly/hide-code
(ns kernels.windows
  (:require [fastmath.kernel :as k]
            [fastmath.core :as m]
            [fastmath.complex :as cplx]
            [fastmath.transform :as t]
            [fastmath.interpolation :as interp]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.kernel)

;; # Windows {.unnumbered}

;; A window (taper) is a sequence of $N$ coefficients which fade towards the ends. Multiplying a signal by a window
;; before a Fourier transform reduces the spectral leakage: the spreading of a strong frequency into its neighbours,
;; which hides weak frequencies. Windows also shape FIR filters (the windowed sinc) and smooth the edges of a signal.
;;
;; A window trades two properties of its spectrum:
;;
;; * the width of the main lobe, which limits the resolution of two close frequencies;
;; * the level of the sidelobes, which limits the dynamic range: how weak a frequency can be seen next to a strong
;;   one.

(require '[fastmath.kernel :as k])

;; ## Creating a window

(book/defined-functions "Creating a window" '[window])

;; `window` returns $N$ coefficients of a window chosen by a keyword. Most windows are a continuous function on
;; $[-\tfrac{1}{2}, \tfrac{1}{2}]$ sampled at $N$ evenly spaced points including both ends; the others are defined on
;; the index $n = 0, \dots, N-1$.

(book/parameters [{:name "`window-name`" :meaning "the window" :values "a keyword of `(:window kernel-list)` or a function `(fn [N options])` returning $N$ numbers"}
                  {:name "`N`" :meaning "the number of coefficients" :values "an integer $\\ge 0$, default 256"}
                  {:name "`:symmetric?`" :meaning "a symmetric window (filter design) or a periodic one (spectral analysis)" :values "`true` (default), `false`"}
                  {:name "`:normalize?`" :meaning "the scale of the coefficients" :values "`true` (default for most windows: the value at the middle is 1), `false` (the raw function, integral 1), `:LInf`, `:L1`, `:L2`, `:N`, a non-zero number"}
                  {:name "shape options" :meaning "the parameters of a window (`:alpha`, `:level`, ...)" :values "see the families below"}])

(book/examples
 (k/window :hann 5)
 (k/window :hann 5 {:symmetric? false})
 (k/window :hann 4)
 (k/window :hann 5 {:normalize? false})
 (k/window :hann 5 {:normalize? :L1})
 (k/window :hann 5 {:normalize? :L2})
 (k/window :hann 5 {:normalize? :N})
 (k/window :hann 5 {:normalize? 2.0})
 (k/window :tukey 7 {:alpha 0.5}))

;; The periodic window of $N$ coefficients is the symmetric window of $N + 1$ coefficients without the last one: its
;; DFT has exact zeros at the bins, which suits the FFT. For an even $N$ the middle falls between two samples, so the
;; largest coefficient is below 1 with the default `:normalize?` (`:LInf` makes it exactly 1).

(book/warning "Windows with their own scale"
              "`:rectangular05`, `:kaiser-bessel-derived`, `:vorbis` and `:cosine` keep their own scale by default (`:normalize? false`): `:kaiser-bessel-derived` and `:vorbis` are power complementary (the squares of the two halves sum to 1), as needed by the MDCT.")

;; All registered names:

(:window k/kernel-list)

;; ## The continuous function

(book/defined-functions "The continuous function" '[window-function])

;; `window-function` returns the continuous function of a window, defined on $[-\tfrac{1}{2}, \tfrac{1}{2}]$ with the
;; integral 1. Use it to evaluate the window anywhere, for example at irregular sample positions.

(book/parameters [{:name "`window-name`" :meaning "the window" :values "a keyword of a continuous model window"}
                  {:name "`opts`" :meaning "the shape options of the window" :values "as `window`, `:normalize?` and `:symmetric?` are ignored"}])

;; The Kaiser function and its 9 coefficients, divided by the value at 0 (the default `:normalize?`):

(def kaiser-function (k/window-function :kaiser {:beta 8.0}))

(charts/functions [["function / f(0)" (fn [x] (/ (kaiser-function x) (kaiser-function 0.0)))]]
                  {:domain [-0.6 0.6] :points (map vector (m/slice-range -0.5 0.5 9) (k/window :kaiser 9 {:beta 8.0}))
                   :x "$u$" :y "$w(u)$"})

(book/examples
 (kaiser-function 0.0)
 (kaiser-function 0.25)
 (kaiser-function 0.7)
 ((k/window-function :tukey {:alpha 0.3}) 0.45))

(book/warning "Windows defined on the index"
              "`:dolph-chebyshev`, `:ultraspherical`, `:saramaki`, `:legendre`, `:shayesteh-kashtiban`, `:kaiser-bessel-derived`, `:vorbis`, `:cosine` and `:mottaghi-kashtiban-shayesteh` have no continuous function: `window-function` throws `ex-info`. For `:triangular` and `:parzen` it returns the continuous variant (`:shift 0`, `:discrete? false`).")

(try (k/window-function :dolph-chebyshev)
     (catch clojure.lang.ExceptionInfo e (ex-message e)))

;; ## Custom windows

(book/defined-functions "Custom windows" '[continuous->window-fn discrete->window-fn])

;; A custom window is a function `(fn [N options])` returning $N$ numbers, accepted by `window` in place of a keyword.
;; Two helpers build one with the options `:normalize?` (and, through `window`, `:symmetric?`):
;;
;; * `continuous->window-fn` samples a function of one double on $[-\tfrac{1}{2}, \tfrac{1}{2}]$.
;; * `discrete->window-fn` wraps a function of $N$ returning the coefficients.

(book/parameters [{:name "`continuous-window-fn`" :meaning "a function on $[-\\tfrac{1}{2}, \\tfrac{1}{2}]$" :values "a function of a double"}
                  {:name "`discrete-window-fn`" :meaning "the coefficients of $N$ samples" :values "a function of a long $N \\ge 2$ returning $N$ numbers"}])

(def cosine-squared (k/continuous->window-fn (fn [u] (m/sq (m/cos (* m/PI u))))))
(def ramp (k/discrete->window-fn (fn [n] (map (fn [i] (- (/ n 2.0) (m/abs (- i (/ (dec n) 2.0))))) (range n)))))

(book/examples
 (k/window cosine-squared 5)
 (k/window :hann 5)
 (k/window ramp 5)
 (k/window ramp 5 {:normalize? false})
 (k/window ramp 6 {:symmetric? false})
 (k/window (fn [n _] (repeat n 1.0)) 3))

;; ## Spectral response

;; The spectrum of a window shows the main lobe and the sidelobes. It is the DFT of the window padded with zeros to
;; $M \gg N$ samples, in decibels relative to the value at frequency 0. The frequency is measured in bins, units of
;; $1/N$ of the sampling rate. The procedure:
;;
;; 1. Pad the coefficients with zeros to $M$ samples.
;; 2. Take the magnitude of the FFT.
;; 3. Convert it to decibels, $20 \log_{10}(|W_k|/|W_0|)$, at the frequency $k N / M$ bins.

(defn response [w M]
  (let [n (count w)
        spectrum (t/fft (concat w (repeat (- M n) 0.0)))
        a0 (cplx/abs (first spectrum))]
    (map-indexed (fn [i z] [(/ (* i n) (double M))
                            (max -320.0 (* 20.0 (m/log10 (/ (cplx/abs z) a0))))])
                 spectrum)))

;; Two numbers summarise the response:
;;
;; * The peak sidelobe level (PSL) is the highest point beyond the first null, in dB. A spectrum without nulls has no
;;   sidelobes (`nil`).
;; * The equivalent noise bandwidth (ENBW) is the width of the rectangle with the same power as the main lobe, in
;;   bins: it measures the resolution, 1 for the rectangular window.
;;
;; $$\text{ENBW} = \frac{N \sum_n w_n^2}{\left(\sum_n w_n\right)^2}$$

(defn metrics [w]
  (let [ys (mapv second (response w 65536))
        first-null (first (filter (fn [i] (and (< (ys i) -20.0) (<= (ys i) (ys (inc i)))))
                                  (range 1 (dec (count ys)))))
        n (count w)]
    {:psl (when first-null (apply max (subvec ys first-null)))
     :enbw (/ (* n (reduce + (map * w w))) (m/sq (reduce + w)))}))

^:kindly/hide-code
(defn- psl-cell [psl] (if psl (format "%.1f" psl) "no sidelobes"))

;; The Hann window, 65 coefficients:

(charts/functions (interp/linear (map first (response (k/window :hann 65) 8192))
                                 (map second (response (k/window :hann 65) 8192)))
                  {:domain [0 12] :y-domain [-120 0] :x "frequency (bins)" :y "dB"})

(metrics (k/window :hann 1025))

;; #### Checked against Harris

;; The metrics of 1025 coefficients against the table of Harris (1978). The rows agree within the rounding of the
;; table.

(def harris
  [[:rectangular nil -13 1.00] [:triangular {:shift 0} -27 1.33] [:hann nil -32 1.50] [:hamming nil -43 1.36]
   [:blackman nil -58 1.73] [:blackman-harris-92db nil -92 2.00] [:welch nil -21 1.20] [:bohman nil -46 1.79]
   [:parzen nil -53 1.92] [:sinc nil -26 1.30] [:tukey {:alpha 0.25} -14 1.10] [:tukey {:alpha 0.5} -15 1.22]
   [:tukey {:alpha 0.75} -19 1.36] [:exponential {:alpha 2} -19 1.30] [:kaiser-bessel {:alpha 2} -46 1.50]
   [:kaiser-bessel {:alpha 2.5} -57 1.65] [:kaiser-bessel {:alpha 3} -69 1.80]
   [:kaiser-bessel {:alpha 3.5} -82 1.93] [:dolph-chebyshev {:level -50} -50 1.39]])

(book/table ["window" "options" "PSL (dB)" "Harris PSL" "ENBW (bins)" "Harris ENBW"]
            (for [[nm opts psl enbw] harris
                  :let [mtr (metrics (k/window nm 1025 opts))]]
              [(str "`" nm "`") (if opts (str "`" opts "`") "") (psl-cell (:psl mtr)) psl
               (format "%.2f" (:enbw mtr)) (format "%.2f" enbw)]))

;; ## Families

^:kindly/hide-code
(defn- shape-facets [specs]
  (for [[label nm opts] specs]
    [label (interp/linear (m/slice-range -0.5 0.5 129) (k/window nm 129 opts))]))

^:kindly/hide-code
(defn- response-facets [specs]
  (for [[label nm opts] specs
        :let [r (filter (fn [[b]] (<= b 30.0)) (response (k/window nm 129 opts) 16384))]]
    [label (interp/linear (map first r) (map second r))]))

^:kindly/hide-code
(defn- shapes [specs]
  (charts/panels (shape-facets specs) {:domain [-0.5 0.5] :columns 5 :n 200 :x "$u$" :y "$w$"}))

^:kindly/hide-code
(defn- spectra [specs y-domain]
  (charts/panels (response-facets specs) {:domain [0 30] :columns 5 :n 900 :y-domain y-domain
                                          :x "frequency (bins)" :y "dB"}))

^:kindly/hide-code
(defn- metrics-table [specs]
  (book/table ["window" "options" "PSL (dB)" "ENBW (bins)"]
              (for [[_ nm opts] specs
                    :let [mtr (metrics (k/window nm 1025 opts))]]
                [(str "`" nm "`") (if opts (str "`" opts "`") "") (psl-cell (:psl mtr))
                 (format "%.3f" (:enbw mtr))])))

^:kindly/hide-code
(defn- sweeps [facets]
  (charts/panels (for [[label curves] facets]
                   [label (vec (for [[curve nm opts] curves]
                                 [curve (interp/linear (m/slice-range -0.5 0.5 129) (k/window nm 129 opts))]))])
                 {:domain [-0.5 0.5] :columns 4 :free-y? true :n 200 :x "$u$" :y "$w$"}))

;; Each family below shows the shapes of its windows with the default options (129 coefficients), their spectra in
;; the same order, the metrics of 1025 coefficients and the effect of the shape options. The formulas are written on
;; $u \in [-\tfrac{1}{2}, \tfrac{1}{2}]$ without the normalising constant.

;; ## Rectangular and polynomial windows

;; Piecewise polynomial windows: the rectangle (narrowest main lobe, highest sidelobes), the triangle (Bartlett),
;; the flat top with tapers (trapezoid, Tukey), the parabola (Welch) and the B-splines (the Parzen window is the
;; cubic one):
;;
;; $$1 - |2u| \quad \texttt{:triangular}\ (\text{shift } 0)$$
;; $$1 - (2u)^2 \quad \texttt{:welch}$$
;; $$1 - \gamma |2u|^{u_0} \quad \texttt{:parzen-algebraic}$$
;; $$(1 - (2u)^2)^\alpha \quad \texttt{:connes}$$

(def rectangular-family
  [["rectangular" :rectangular nil] ["rectangular05" :rectangular05 nil] ["triangular" :triangular nil]
   ["trapezoid" :trapezoid nil] ["tukey" :tukey nil] ["welch" :welch nil] ["parzen" :parzen nil]
   ["b-spline" :b-spline nil] ["parzen-algebraic" :parzen-algebraic nil] ["singla-singh" :singla-singh nil]
   ["connes" :connes nil]])

(book/parameters [{:name "`:shift`" :meaning "`:triangular`: 0 is the Bartlett window (zero ends), 2 is scipy `triang`" :values "an integer $\\ge 0$, default 2"}
                  {:name "`:discrete?`" :meaning "`:parzen`: the discrete definition (scipy) or the sampled cubic B-spline" :values "default `true`"}
                  {:name "`:order`" :meaning "`:b-spline`: the order (degree + 1); `:singla-singh`: the order" :values "an integer, default 3 (`:b-spline`), 1"}
                  {:name "`:alpha`" :meaning "`:trapezoid`, `:tukey`: the tapered fraction; `:connes`: the exponent" :values "default 0.25, 0.5, 1"}
                  {:name "`:gamma`, `:u`" :meaning "`:parzen-algebraic`: the depth $\\gamma$ and the exponent $u_0$" :values "$0 < \\gamma \\le 1$, default 1 and 3"}])

(shapes rectangular-family)

(spectra rectangular-family [-120 0])

(metrics-table rectangular-family)

(sweeps [["triangular :shift" [["0" :triangular {:shift 0}] ["2" :triangular nil] ["20" :triangular {:shift 20}]]]
         ["parzen :discrete?" [["true" :parzen nil] ["false" :parzen {:discrete? false}]]]
         ["b-spline :order" [["1" :b-spline {:order 1}] ["2" :b-spline {:order 2}] ["5" :b-spline {:order 5}]]]
         ["singla-singh :order" [["0" :singla-singh {:order 0}] ["1" :singla-singh nil] ["4" :singla-singh {:order 4}]]]
         ["trapezoid :alpha" [["0.1" :trapezoid {:alpha 0.1}] ["0.25" :trapezoid nil] ["0.5" :trapezoid {:alpha 0.5}]]]
         ["tukey :alpha" [["0.2" :tukey {:alpha 0.2}] ["0.5" :tukey nil] ["1" :tukey {:alpha 1}]]]
         ["connes :alpha" [["0.5" :connes {:alpha 0.5}] ["1" :connes nil] ["3" :connes {:alpha 3}]]]
         ["parzen-algebraic" [["gamma 1, u 3" :parzen-algebraic nil] ["gamma 0.5" :parzen-algebraic {:gamma 0.5}]
                              ["u 1" :parzen-algebraic {:u 1}]]]])

;; ## Sinc windows

;; The sinc (Lanczos, Riemann) window is the main lobe of the sinc function, the Fejér window its square, the
;; de la Vallée-Poussin window the square of the triangle convolved; `:lanczos` is the sinc of $L$ lobes:
;;
;; $$\frac{\sin(2\pi u)}{2\pi u} \quad \texttt{:sinc}$$
;; $$\operatorname{sinc}(2uL)\ \text{on its central lobes} \quad \texttt{:lanczos}$$

(def sinc-family
  [["sinc" :sinc nil] ["fejer" :fejer nil] ["de-la-vallee-poussin" :de-la-vallee-poussin nil]
   ["lanczos" :lanczos nil] ["lanczos L 1" :lanczos {:L 1.0}]])

(book/parameters [{:name "`:L`" :meaning "`:lanczos`: the number of lobes; 1 is the Lanczos window of scipy" :values "a double $\\ge 0$, default 3"}])

(shapes sinc-family)

(spectra sinc-family [-120 0])

(metrics-table sinc-family)

(sweeps [["lanczos :L" [["1" :lanczos {:L 1}] ["2" :lanczos {:L 2}] ["3" :lanczos nil]]]])

;; ## Cosine windows

;; Raised cosines and powers of the cosine. The Hann window has zero ends and sidelobes falling fast, the Hamming
;; window lower first sidelobes and a pedestal:
;;
;; $$\cos^2(\pi u) \quad \texttt{:hann}$$
;; $$\alpha + (1 - \alpha)\cos(2\pi u) \quad \texttt{:raised-cosine}\ (\alpha = 0.54 \text{ is Hamming})$$
;; $$\cos^m(\pi u) \quad \texttt{:power-of-cosine}$$
;; $$(1 - |2u|)\cos(2\pi u) + \frac{\sin(2\pi|u|)}{\pi} \quad \texttt{:bohman}$$

(def cosine-family
  [["cosine" :cosine nil] ["hann" :hann nil] ["hamming" :hamming nil] ["hamming-exact" :hamming-exact nil]
   ["raised-cosine" :raised-cosine nil] ["webster-hamming" :webster-hamming nil]
   ["power-of-cosine" :power-of-cosine nil] ["raised-power-of-cosine" :raised-power-of-cosine nil]
   ["parzen-cosine" :parzen-cosine nil] ["bohman" :bohman nil] ["bartlett-hann" :bartlett-hann nil]
   ["vorbis" :vorbis nil]])

(book/parameters [{:name "`:alpha`" :meaning "`:raised-cosine`: the pedestal $\\alpha$; `:raised-power-of-cosine`: the pedestal" :values "$[0.5, 1]$, default 0.5; $[0, 1]$, default 0.05"}
                  {:name "`:v`" :meaning "`:webster-hamming`: the shape" :values "$v > -0.5$, default 1"}
                  {:name "`:m`" :meaning "`:power-of-cosine`, `:raised-power-of-cosine`, `:parzen-cosine`: the exponent" :values "$\\ge 0$, default 1 (2 for `:parzen-cosine`)"}
                  {:name "`:gamma`" :meaning "`:parzen-cosine`: the depth" :values "$[0, 1]$, default 1"}])

(shapes cosine-family)

(spectra cosine-family [-120 0])

(metrics-table cosine-family)

(sweeps [["raised-cosine :alpha" [["0.5" :raised-cosine nil] ["0.54" :raised-cosine {:alpha 0.54}] ["0.8" :raised-cosine {:alpha 0.8}]]]
         ["webster-hamming :v" [["0" :webster-hamming {:v 0}] ["1" :webster-hamming nil] ["4" :webster-hamming {:v 4}]]]
         ["power-of-cosine :m" [["1" :power-of-cosine nil] ["2" :power-of-cosine {:m 2}] ["6" :power-of-cosine {:m 6}]]]
         ["raised-power-of-cosine" [["alpha 0.05, m 1" :raised-power-of-cosine nil]
                                    ["alpha 0.3" :raised-power-of-cosine {:alpha 0.3}]
                                    ["m 4" :raised-power-of-cosine {:m 4}]]]
         ["parzen-cosine" [["gamma 1, m 2" :parzen-cosine nil] ["gamma 0.6" :parzen-cosine {:gamma 0.6}]
                           ["m 4" :parzen-cosine {:m 4}]]]])

;; ## Sums of cosines

;; Sums of cosine terms with coefficients chosen for low sidelobes (Blackman, Harris, Nuttall). More terms give lower
;; sidelobes and a wider main lobe:
;;
;; $$a_0 + a_1 \cos(2\pi u) + a_2 \cos(4\pi u) + a_3 \cos(6\pi u) + \dots$$
;;
;; `:blackman-harris-family` takes the coefficients $a_k$ (scipy `general_cosine`). `:blackman-harris` is the Nuttall
;; three-term minimum sidelobe window; the window called Blackman-Harris by scipy is `:blackman-harris-92db`.

(def cosine-sum-family
  [["blackman" :blackman nil] ["blackman-exact" :blackman-exact nil] ["blackman-harris" :blackman-harris nil]
   ["blackman-harris-61db" :blackman-harris-61db nil] ["blackman-harris-67db" :blackman-harris-67db nil]
   ["blackman-harris-74db" :blackman-harris-74db nil] ["blackman-harris-92db" :blackman-harris-92db nil]
   ["blackman-nutall" :blackman-nutall nil] ["nutall-3-1st" :nutall-3-1st nil] ["nutall-3-3rd" :nutall-3-3rd nil]
   ["nutall-1st" :nutall-1st nil] ["nutall-3rd" :nutall-3rd nil] ["nutall-5th" :nutall-5th nil]
   ["mottaghi-kashtiban-shayesteh" :mottaghi-kashtiban-shayesteh nil]
   ["blackman-harris-family" :blackman-harris-family nil]])

(book/parameters [{:name "`:coeffs`" :meaning "`:blackman-harris-family`: the amplitudes $a_0, a_1, \\dots$" :values "finite numbers, $a_0 > 0$, default `[0.5 0.5]` (Hann)"}])

(shapes cosine-sum-family)

(spectra cosine-sum-family [-160 0])

(metrics-table cosine-sum-family)

(sweeps [["blackman-harris-family :coeffs" [["[0.5 0.5]" :blackman-harris-family nil]
                                             ["[0.42 0.5 0.08]" :blackman-harris-family {:coeffs [0.42 0.5 0.08]}]
                                             ["[0.3 0.5 0.2]" :blackman-harris-family {:coeffs [0.3 0.5 0.2]}]]]])

;; ## Flat-top windows

;; Flat-top windows measure the amplitude of a sinusoid accurately wherever it falls between two bins: their main
;; lobe is flat over a bin, at the price of a wide main lobe. They have negative coefficients. The HFT windows of
;; Heinzel et al. reach very low sidelobes (the number in the name is the level in dB).

(def flat-top-family
  [["flat-top" :flat-top nil] ["flat-top-3" :flat-top-3 nil] ["flat-top-hp" :flat-top-hp nil]
   ["flat-top-srs" :flat-top-srs nil] ["flat-top-bk" :flat-top-bk nil] ["hft70" :hft70 nil] ["hft90d" :hft90d nil]
   ["hft95" :hft95 nil] ["hft116d" :hft116d nil] ["hft144d" :hft144d nil] ["hft169d" :hft169d nil]
   ["hft196d" :hft196d nil] ["hft223d" :hft223d nil] ["hft248d" :hft248d nil]])

;; The flat-top windows have only the common options.

(shapes flat-top-family)

(spectra flat-top-family [-280 0])

(metrics-table flat-top-family)

;; The amplitude error of a sinusoid between two bins, the scalloping loss, is the drop of the response at half a
;; bin:

(book/table ["window" "loss at 0.5 bin (dB)"]
            (for [nm [:rectangular :hann :blackman-harris-92db :flat-top :hft95 :hft248d]
                  :let [r (response (k/window nm 1025) 65536)]]
              [(str "`" nm "`") (format "%.4f" (second (first (filter (fn [[b]] (>= b 0.5)) r))))]))

;; ## Kaiser windows

;; Approximations of the discrete prolate spheroidal sequence, the window with the most energy in the main lobe. The
;; Kaiser window is the standard choice: one parameter sets the trade-off between the main lobe and the sidelobes:
;;
;; $$I_0\left(\beta\sqrt{1 - (2u)^2}\right) \quad \texttt{:kaiser}, \quad \beta = \pi\alpha \ \texttt{:kaiser-bessel}$$
;;
;; `:kaiser-bessel-derived` is the power complementary window of the MDCT (AAC), built from the Kaiser window.

(def kaiser-family
  [["kaiser" :kaiser nil] ["kaiser-bessel" :kaiser-bessel nil] ["kaiser-bessel-derived" :kaiser-bessel-derived nil]
   ["cosh" :cosh nil] ["avci-nacaroglu" :avci-nacaroglu nil] ["knab" :knab nil] ["bessel-I1" :bessel-I1 nil]])

(book/parameters [{:name "`:beta`" :meaning "`:kaiser`: the shape $\\beta$" :values "$\\ge 0$, default $\\pi$ (0 is rectangular)"}
                  {:name "`:alpha`" :meaning "the shape, $\\alpha = \\beta/\\pi$ for `:kaiser-bessel` and `:kaiser-bessel-derived`" :values "$> 0$, default 1 (2 for `:cosh`, `:avci-nacaroglu`, `:knab`, `:bessel-I1`)"}])

(shapes kaiser-family)

(spectra kaiser-family [-120 0])

(metrics-table kaiser-family)

(sweeps [["kaiser :beta" [["2" :kaiser {:beta 2}] ["6" :kaiser {:beta 6}] ["12" :kaiser {:beta 12}]]]
         ["kaiser-bessel :alpha" [["1" :kaiser-bessel nil] ["3" :kaiser-bessel {:alpha 3}]]]
         ["kaiser-bessel-derived :alpha" [["1" :kaiser-bessel-derived nil] ["4" :kaiser-bessel-derived {:alpha 4}]]]
         ["cosh :alpha" [["2" :cosh nil] ["5" :cosh {:alpha 5}]]]
         ["avci-nacaroglu :alpha" [["2" :avci-nacaroglu nil] ["5" :avci-nacaroglu {:alpha 5}]]]
         ["knab :alpha" [["2" :knab nil] ["5" :knab {:alpha 5}]]]
         ["bessel-I1 :alpha" [["2" :bessel-I1 nil] ["5" :bessel-I1 {:alpha 5}]]]])

;; The parameter $\beta$ of the Kaiser window lowers the sidelobes and widens the main lobe:

(book/table ["beta" "PSL (dB)" "ENBW (bins)"]
            (for [beta [0 2 4 6 8 10 12]
                  :let [mtr (metrics (k/window :kaiser 1025 {:beta beta}))]]
              [beta (psl-cell (:psl mtr)) (format "%.3f" (:enbw mtr))]))

;; ## Exponential windows

;; Gaussians and other exponential shapes. The Gaussian window has a Gaussian spectrum apart from the truncation:
;;
;; $$e^{-2\alpha^2 u^2} \quad \texttt{:gaussian}$$
;; $$e^{-\frac{1}{2}|u/\sigma|^{2p}} \quad \texttt{:general-gaussian}$$
;; $$e^{-2\alpha|u|} \quad \texttt{:exponential}$$
;; $$\frac{1}{1 + (2\alpha u)^2} \quad \texttt{:cauchy}$$

(def exponential-family
  [["gaussian" :gaussian nil] ["general-gaussian" :general-gaussian nil] ["exponential" :exponential nil]
   ["hanning-poisson" :hanning-poisson nil] ["cauchy" :cauchy nil] ["parzen-exponential" :parzen-exponential nil]
   ["parzen-geometric" :parzen-geometric nil]])

(book/parameters [{:name "`:alpha`" :meaning "the decay: standard deviations to the end for `:gaussian`" :values "$> 0$, default 1"}
                  {:name "`:p`, `:sig`" :meaning "`:general-gaussian`: the shape $p$ and the standard deviation $\\sigma$ as a fraction of the length" :values "default 1.5 and 0.25"}
                  {:name "`:r`" :meaning "`:parzen-exponential`, `:parzen-geometric`: the exponent" :values "$> 0$, default 1"}])

(shapes exponential-family)

(spectra exponential-family [-120 0])

(metrics-table exponential-family)

(sweeps [["gaussian :alpha" [["1" :gaussian nil] ["2.5" :gaussian {:alpha 2.5}] ["4" :gaussian {:alpha 4}]]]
         ["general-gaussian" [["p 1.5, sig 0.25" :general-gaussian nil] ["p 4" :general-gaussian {:p 4}]
                              ["sig 0.15" :general-gaussian {:sig 0.15}]]]
         ["exponential :alpha" [["1" :exponential nil] ["3" :exponential {:alpha 3}]]]
         ["hanning-poisson :alpha" [["1" :hanning-poisson nil] ["3" :hanning-poisson {:alpha 3}]]]
         ["cauchy :alpha" [["1" :cauchy nil] ["4" :cauchy {:alpha 4}]]]
         ["parzen-exponential" [["alpha 1, r 1" :parzen-exponential nil] ["alpha 3" :parzen-exponential {:alpha 3}]
                                ["r 2" :parzen-exponential {:r 2}]]]
         ["parzen-geometric" [["alpha 1, r 1" :parzen-geometric nil] ["alpha 3" :parzen-geometric {:alpha 3}]
                              ["r 2" :parzen-geometric {:r 2}]]]])

;; ## Sidelobe level design

;; Windows designed for a target sidelobe level. The Dolph-Chebyshev window makes all sidelobes equal to the level
;; (the narrowest main lobe for that level); Taylor keeps the first $n - 1$ sidelobes near the level and lets the rest
;; decay; the ultraspherical, Saramäki and Legendre windows are related designs of Doerry's catalogue.

(def design-family
  [["dolph-chebyshev" :dolph-chebyshev nil] ["ultraspherical" :ultraspherical nil] ["saramaki" :saramaki nil]
   ["legendre" :legendre nil] ["taylor" :taylor nil] ["shayesteh-kashtiban" :shayesteh-kashtiban nil]])

(book/parameters [{:name "`:level`" :meaning "the sidelobe level in dB: achieved by `:dolph-chebyshev`, a design parameter of the others" :values "a finite number, default -50"}
                  {:name "`:n`" :meaning "`:taylor`: the number of nearly constant sidelobes" :values "an integer in [2, 400], default 4"}
                  {:name "`:alpha`" :meaning "`:ultraspherical`: the shape" :values "default 2"}])

(shapes design-family)

(spectra design-family [-120 0])

(metrics-table design-family)

;; The sidelobe level of `:dolph-chebyshev` and the Taylor sidelobes:

(charts/panels (response-facets [["dolph-chebyshev -30" :dolph-chebyshev {:level -30}]
                                 ["dolph-chebyshev -80" :dolph-chebyshev {:level -80}]
                                 ["taylor -60, n 4" :taylor {:level -60}]
                                 ["taylor -60, n 8" :taylor {:level -60 :n 8}]
                                 ["ultraspherical alpha 1" :ultraspherical {:alpha 1}]
                                 ["legendre -70" :legendre {:level -70}]])
               {:domain [0 30] :columns 3 :n 900 :y-domain [-140 0] :x "frequency (bins)" :y "dB"})

;; ## Comparison

;; Every window with the default options, 1025 coefficients: the resolution (ENBW) against the dynamic range (PSL).
;; A good window lies low and to the left; flat-top windows lie to the right.

(def all-metrics
  (for [nm (:window k/kernel-list)] (assoc (metrics (k/window nm 1025)) :window nm)))

(charts/bubbles (keep (fn [{:keys [enbw psl]}] (when psl [enbw psl 1.0])) all-metrics)
                {:iso? false :width 700 :height 450 :x "ENBW (bins)" :y "PSL (dB)" :value ""})

(book/table ["window" "PSL (dB)" "ENBW (bins)"]
            (for [{:keys [window psl enbw]} (sort-by (fn [{:keys [psl]}] (or psl ##-Inf)) all-metrics)]
              [(str "`" window "`") (psl-cell psl) (format "%.3f" enbw)]))

;; ## Use cases

;; #### A weak tone next to a strong one

;; A signal holds a strong sinusoid and a weak one with the amplitude $3 \cdot 10^{-4}$ (about $-70$ dB), 8 bins away. Leakage of the rectangular window
;; buries the weak tone; a low-sidelobe window shows it. The procedure:
;;
;; 1. Make the signal.
;; 2. Multiply it by a periodic window.
;; 3. Take the FFT and convert it to dB.

(def n 512)

(def signal (for [i (range n)]
              (+ (m/sin (* m/TWO_PI 50.3 (/ i n)))
                 (* 3.0e-4 (m/sin (* m/TWO_PI 58.3 (/ i n)))))))

(defn spectrum-db [nm]
  (let [w (k/window nm n {:symmetric? false})
        a (map cplx/abs (t/fft (map * signal w)))
        top (apply max a)]
    (map-indexed (fn [i v] [i (max -160.0 (* 20.0 (m/log10 (/ v top))))]) a)))

(charts/series [["rectangular" (filter (fn [[i]] (<= 30 i 80)) (spectrum-db :rectangular))]
                ["blackman-harris-92db" (filter (fn [[i]] (<= 30 i 80)) (spectrum-db :blackman-harris-92db))]]
               {:markers? false :x "frequency (bins)" :y "dB" :y-domain [-160 0]})

;; The weak tone at bin 58 appears as a peak only with the Blackman-Harris window.

;; #### A low-pass FIR filter

;; The windowed sinc method designs a low-pass filter with the cut-off $f_c$ (a fraction of the sampling rate): the
;; ideal impulse response $2 f_c \operatorname{sinc}(2 f_c (n - M))$, truncated to $2M + 1$ taps and multiplied by a
;; window. The window sets the stopband attenuation.
;;
;; 1. Compute the ideal impulse response.
;; 2. Multiply it by a symmetric window.
;; 3. Check the frequency response.

(defn lowpass [fc taps nm opts]
  (let [half (quot taps 2)
        ideal (for [i (range taps)
                    :let [x (- i half)]]
                (if (zero? x) (* 2.0 fc) (/ (m/sin (* m/TWO_PI fc x)) (* m/PI x))))]
    (map * ideal (k/window nm taps opts))))

(defn frequency-response [h]
  (let [M 4096]
    (map-indexed (fn [i z] [(/ i (double M)) (max -160.0 (* 20.0 (m/log10 (cplx/abs z))))])
                 (t/fft (concat h (repeat (- M (count h)) 0.0))))))

(charts/series [["rectangular" (frequency-response (lowpass 0.1 51 :rectangular nil))]
                ["hamming" (frequency-response (lowpass 0.1 51 :hamming nil))]
                ["kaiser beta 8" (frequency-response (lowpass 0.1 51 :kaiser {:beta 8.0}))]]
               {:markers? false :x "frequency (fraction of the sampling rate)" :y "gain (dB)" :y-domain [-140 10]})

;; The Kaiser window has the lowest stopband and the widest transition. The highest gain of each filter in the
;; stopband, from $0.15$ on, in dB:

(for [[label nm opts] [["rectangular" :rectangular nil] ["hamming" :hamming nil] ["kaiser beta 8" :kaiser {:beta 8.0}]]]
  [label (apply max (map second (filter (fn [[f]] (<= 0.15 f 0.5)) (frequency-response (lowpass 0.1 51 nm opts)))))])

;; ## Reference

(reference/reference)
