^:kindly/hide-code
(ns transform.wavelets
  (:require [fastmath.transform :as t]
            [fastmath.transform.wavelets :as wv]
            [fastmath.signal :as s]
            [fastmath.signal.denoise :as denoise]
            [fastmath.signal.test-signals :as ts]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [clojure.string]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.transform 'fastmath.transform.wavelets)

;; # Discrete wavelets {.unnumbered}

;; A discrete wavelet transform splits a signal into a coarse approximation and details at a sequence of scales
;; (octaves). Each coefficient belongs to a scale and a position, so the transform shows where in the signal each scale
;; is active, and it keeps the total number of coefficients of the signal with an exact inverse. Use it to denoise and
;; compress signals, to find jumps and to separate slow trends from fast changes. The implementation follows PyWavelets:
;; the same filters, boundary modes and band lengths. This page covers:
;;
;; * **Wavelets**: `wavelet-names`, `wavelet`, `->wavelet`, `qmf`, `phi`, `psi`, `coeffs-size`, `wavelet-name`,
;;   `scaling-function`, `wavelet-function`; the filter banks and the functions $\phi$ and $\psi$.
;; * **Boundary modes**: `modes`, `coeffs-length`, `max-level`; how the signal is extended at its ends.
;; * **Discrete wavelet transform**: `dwt`, `idwt`; bands, levels, flat coefficients.
;; * **One level**: `dwt-level`, `idwt-level`, the engine of the transforms.
;; * **Wavelet packets**: `wpt`, `iwpt`, `wpd`; every band split again.
;; * **Multiresolution analysis**: `mra`, components which sum to the signal.
;; * **Comparison**: which wavelet compresses a test signal best.
;; * **Use cases**: finding a jump and denoising.
;;
;; The continuous wavelets (`morl`, `mexh`, ...) are on the page [Continuous wavelets](transform.cwt.html).

(require '[fastmath.transform :as t]
         '[fastmath.transform.wavelets :as wv])

;; ## Wavelets

(book/defined-functions "Wavelets" '[wv/wavelet-names wv/wavelet wv/->wavelet wv/qmf wv/phi wv/psi wv/coeffs-size
                                     wv/wavelet-name wv/scaling-function wv/wavelet-function])

;; A discrete wavelet is a filter bank of four filters of the same length $L$, in the orientation of PyWavelets:
;;
;; * the decomposition low-pass filter `dec-lo` (the scaling filter, $\phi$) and high-pass filter `dec-hi` (the wavelet
;;   filter, $\psi$), used by the forward transform;
;; * the reconstruction filters `rec-lo` and `rec-hi`, used by the inverse.
;;
;; For an orthogonal wavelet the reconstruction filters are the reversed decomposition filters and the high-pass filter
;; is the quadrature mirror of the low-pass one:
;;
;; $$h^{\text{rec}}_n = (-1)^n\, g^{\text{rec}}_{L-1-n}$$
;;
;; A biorthogonal wavelet (`biorX.Y`, `rbioX.Y`) has four different filters: symmetric (linear phase), not orthogonal,
;; still with exact reconstruction.
;;
;; A wavelet is given by its name (a string, or a keyword alias) or as a wavelet object. The families:
;;
;; * `haar` (= `db1`), Daubechies `db1`-`db45` (the shortest filter with a given number of vanishing moments), symlets
;;   `sym2`-`sym45` (nearly symmetric Daubechies), coiflets `coif1`-`coif17` (vanishing moments also of $\phi$);
;; * biorthogonal `bior1.1`-`bior6.8` and their reverses `rbio1.1`-`rbio6.8`;
;; * `dmey` (a finite approximation of the Meyer wavelet), `battle3` (cubic Battle-Lemarié, truncated);
;; * filters from MATLAB with limited precision: `beyl`, `bl7`-`bl10`, `fk4`-`fk22`, `han2.3`-`han5.5`, `mb4.2`-`mb32.3`,
;;   `vaid`;
;; * `la8`-`la20` (least asymmetric) equal to `sym4`-`sym10`, and keywords, the names of the former JWave library
;;   (`:daubechies-4` is `db4`).
;;
;; The calls:
;;
;; * `wavelet-names` - a value: the sorted names (keywords first, then strings).
;; * `(wavelet name)` - the wavelet object of a name, an object returned as is; returns the object.
;; * `(->wavelet name dec-lo)` - an orthogonal wavelet from its decomposition low-pass filter; returns a wavelet object.
;; * `(->wavelet name dec-lo dec-hi)` - an orthogonal wavelet, the reconstruction filters reversed; returns a wavelet object.
;; * `(->wavelet name dec-lo dec-hi rec-lo rec-hi)` - a general filter bank; returns a wavelet object.
;; * `(qmf coeffs)` - the quadrature mirror filter: reversed, every odd element negated; returns a vector.
;; * `(phi w)`, `(phi w kind)` - the low-pass filter, decomposition by default; returns a `double` array.
;; * `(psi w)`, `(psi w kind)` - the high-pass filter, decomposition by default; returns a `double` array.
;; * `(coeffs-size w)` - the filter length $L$; returns a long.
;; * `(wavelet-name w)` - the name of the filter table; returns a string.
;; * `(scaling-function w)`, `(scaling-function w level)`, `(scaling-function w level reconstruction?)` - the function $\phi$; returns a function of `x`.
;; * `(wavelet-function w)`, `(wavelet-function w level)`, `(wavelet-function w level reconstruction?)` - the function $\psi$; returns a function of `x`.

(book/parameters [{:name "`name`" :meaning "the name of a wavelet"
                   :values "a string or keyword of `wavelet-names` (`wavelet`); any value (`->wavelet`, kept as the name)"}
                  {:name "`dec-lo`, `dec-hi`, `rec-lo`, `rec-hi`" :meaning "the filters" :values "sequences of numbers of one length, at least 2"}
                  {:name "`coeffs`" :meaning "a filter" :values "a sequence of numbers"}
                  {:name "`w`" :meaning "a wavelet" :values "a name or a wavelet object"}
                  {:name "`kind`" :meaning "which filter" :values "`:dec` (`:d`, `:de`, `:deconstruction`; default) or `:rec` (`:r`, `:re`, `:reconstruction`)"}
                  {:name "`level`" :meaning "refinement of the cascade algorithm" :values "a positive integer, default 8: $\\phi$, $\\psi$ sampled at $2^{level}$ points per unit and linearly interpolated"}
                  {:name "`reconstruction?`" :meaning "for a biorthogonal wavelet, the function of the reconstruction filters" :values "`false` (default) or `true`; ignored for an orthogonal one"}])

(book/examples
 (take 6 (filter string? wv/wavelet-names))
 (seq (wv/phi "db2"))
 (seq (wv/psi "db2"))
 (seq (wv/phi "db2" :rec))
 (wv/coeffs-size "db4")
 (wv/wavelet-name :daubechies-4)
 (wv/qmf [1 2 3 4])
 ((wv/scaling-function "db2") 1.0))

;; The number of names, strings and keywords:

(count wv/wavelet-names)

;; A wavelet object from the Haar low-pass filter $(1/\sqrt{2}, 1/\sqrt{2})$. `->wavelet` builds the other three filters,
;; and the object transforms as the named `haar`:

(def my-haar (wv/->wavelet "my-haar" [m/SQRT2_2 m/SQRT2_2]))

[(seq (wv/psi my-haar)) (seq (wv/psi my-haar :rec))]

(= (t/dwt [1 2 3 4] my-haar) (t/dwt [1 2 3 4] "haar"))

;; An unknown name throws:

(try (wv/wavelet "db99") (catch clojure.lang.ExceptionInfo e [(ex-message e) (ex-data e)]))

;; The filters themselves are the input of the transform; `scaling-function` and `wavelet-function` give the
;; functions $\phi$ and $\psi$ behind them, computed by the cascade algorithm as `pywt.Wavelet.wavefun`. A longer filter
;; gives smoother functions on a wider support $[0, L-1]$.
;;
;; Every wavelet of the filter table by family, with its filter length $L$ (the aliases `la8`-`la20` and the keywords
;; are left out):

(defn natural-key
  "A sort key of a wavelet name: its letters, then its numbers as numbers (`db2` before `db10`)."
  [nm]
  [(re-find #"^[a-z]+" nm) (mapv parse-double (re-seq #"[0-9]+(?:\.[0-9]+)?" nm))])

(def families
  (let [names (sort-by natural-key (remove #(re-find #"^la[0-9]" %) (filter string? wv/wavelet-names)))
        family-of (fn [nm] (condp re-find nm
                             #"^(haar|db)" "Haar and Daubechies"
                             #"^sym" "Symlets"
                             #"^coif" "Coiflets"
                             #"^bior" "Biorthogonal"
                             #"^rbio" "Reverse biorthogonal"
                             "Other"))]
    (group-by family-of names)))

(def family-order ["Haar and Daubechies" "Symlets" "Coiflets" "Biorthogonal" "Reverse biorthogonal" "Other"])

(book/table ["family" "count" "names (filter length L)"]
            (for [f family-order :let [names (families f)]]
              [f (count names) (clojure.string/join ", " (map (fn [nm] (str "`" nm "` (" (wv/coeffs-size nm) ")")) names))])
            {:widths [2 1 9]})

;; $\phi$ (blue) and $\psi$ (orange) of each wavelet over its support $[0, L-1]$, computed at the cascade level 6; for
;; the biorthogonal families the decomposition functions:

(defn wavelet-curves
  "The panel of the gallery of the wavelet `nm`: φ and ψ sampled at 300 points of the support."
  [nm]
  (let [xs (map (fn [i] (* (dec (wv/coeffs-size nm)) (/ i 299.0))) (range 300))
        phi (wv/scaling-function nm 6)
        psi (wv/wavelet-function nm 6)]
    [nm [["φ" (map (fn [x] [x (phi x)]) xs)] ["ψ" (map (fn [x] [x (psi x)]) xs)]]]))

(apply book/tabs 3 (for [f family-order]
                     [f (charts/waveform-gallery (map wavelet-curves (families f))
                                                 {:width 480 :height 280 :quality 0.8 :legend "φ blue, ψ orange"})]))

;; `natural-key` sorts the names by their numbers, `families` groups them, `wavelet-curves` samples the two functions of
;; a panel.

;; The four filters of `db4`:

(charts/arrange (for [[label f] [["dec-lo" #(wv/phi % :dec)] ["dec-hi" #(wv/psi % :dec)]
                                 ["rec-lo" #(wv/phi % :rec)] ["rec-hi" #(wv/psi % :rec)]]]
                  (charts/stems (seq (f "db4")) {:title label :x "n" :y "" :width 500 :height 250}))
                {:columns 2 :height 500 :title "The filter bank of db4"})

;; Filters with limited precision reconstruct only to their precision (`dmey` about $10^{-2}$, the MATLAB filters between
;; $4 \cdot 10^{-4}$ and $5 \cdot 10^{-10}$), see the docstring of `wavelet-names`; all others to about $10^{-14}$.

;; ## Boundary modes

(book/defined-functions "Boundary modes" '[wv/modes wv/coeffs-length wv/max-level])

;; Convolving a finite signal with a filter needs values beyond its ends. The boundary mode chooses them, as in
;; PyWavelets:
;;
;; * `:symmetric` (default) - mirrored copies with the edge sample repeated;
;; * `:reflect` - mirrored copies without the edge sample;
;; * `:periodic` - periodic copies;
;; * `:zero` - zeros;
;; * `:constant` - the edge value repeated;
;; * `:smooth` - linear extrapolation of the two edge samples;
;; * `:antisymmetric` - mirrored and negated copies;
;; * `:antireflect` - point reflection around the edge sample;
;; * `:periodization` - periodic, with the bands kept at half the length: the total length stays $N$ (an odd $N$ is
;;   extended by its last value).
;;
;; Every mode but `:periodization` gives bands of $\lfloor (N + L - 1)/2 \rfloor$ coefficients, slightly more than half,
;; so the total number of coefficients grows with the level. The useful number of levels is the largest $k$ with
;; $(L - 1) 2^k \le N$ (`pywt.dwt_max_level`): beyond it the filters are longer than the bands.
;;
;; The calls:
;;
;; * `modes` - a value: the set of the mode keywords.
;; * `(coeffs-length n filter-length mode)` - the length of the bands of one level; returns a long.
;; * `(max-level n filter-length)` - the maximum useful level; returns a long.

(book/parameters [{:name "`n`" :meaning "the signal length" :values "a non-negative integer"}
                  {:name "`filter-length`" :meaning "the filter length $L$, see `coeffs-size`" :values "an integer; below 2 gives level 0"}
                  {:name "`mode`" :meaning "the boundary mode" :values "a keyword of `modes`; another value throws"}])

(book/examples
 (sort wv/modes)
 (wv/coeffs-length 10 4 :symmetric)
 (wv/coeffs-length 10 4 :periodization)
 (wv/max-level 1000 8)
 (wv/max-level 7 8))

;; The extensions of the signal $(1, 2, 4, 3, 1.5)$ by six samples at each end. `:smooth` continues the slopes of the
;; edges; `:periodization` extends like `:periodic`:

(def short-signal [1.0 2.0 4.0 3.0 1.5])

(def mode-padding {:zero :zero :constant :edge :symmetric :symmetric :reflect :reflect :periodic :periodic
                   :smooth :linear :antisymmetric :antisymmetric :antireflect :antireflect})

(charts/arrange (for [[mode pad-method] (sort-by key mode-padding)]
                  (charts/stems (seq (s/pad short-signal 17 pad-method)) {:xs (range -6 11) :title (name mode) :x "n" :y "" :width 330 :height 220}))
                {:columns 3 :height 660 :title "Boundary modes: the signal (n = 0..4) extended by 6 samples"})

;; `mode-padding` maps the modes to the methods of `fastmath.signal/pad`, which draws them.
;;
;; The mode matters where the extension differs from the signal. The analysed signal, 512 samples: a rising trend with
;; two chirps, from 0 at the start to 2 at the end. Periodic extension (`:periodic`, `:periodization`) jumps from 2 back
;; to 0, `:zero` drops from 2 to 0 at the end, `:symmetric` only kinks and `:smooth` continues the slope:

(def mode-signal (mapv (fn [n] (let [u (/ n 511.0)]
                                 (+ (* 2.0 u) (* 0.5 (m/sin (* m/TWO_PI 3.0 u u))) (* 0.3 (m/sin (* m/TWO_PI 40.0 u u u))))))
                       (range 512)))

(def mode-transforms (for [mode [:zero :periodization :symmetric :smooth]] [mode (t/dwt mode-signal "db4" {:level 5 :mode mode})]))

;; Each scalogram is scaled to the largest coefficient of every band. Where a jump at an end creates the largest
;; coefficients, the band's interior turns dark; `:symmetric` and `:smooth` keep the structure of the chirps visible:

(charts/series [["trend with two chirps" (map-indexed vector mode-signal)]] {:markers? false :title "The analysed signal" :x "n" :y "x_n"})

(charts/arrange (for [[mode bands] mode-transforms]
                  (charts/dwt-scalogram bands {:title (name mode) :width 500 :height 300}))
                {:columns 2 :height 600 :title "DWT of the signal in four modes, db4, each band scaled to its maximum"})

;; The coefficients of the band `d3` themselves, on a shared axis: `:zero` adds the largest coefficient of the band at
;; the end, `:periodization` spikes at both ends; `:symmetric` and `:smooth` stay flat there:

(charts/series-panels (for [[mode bands] mode-transforms]
                        [(name mode) [["d3" (map-indexed vector (nth bands 3))]]])
                      {:columns 2 :markers? false :title "Band d3 in four modes, db4" :x "coefficient index" :y "c"})

;; The band lengths: `:periodization` halves the signal at every level, the other modes keep
;; $\lfloor (N + L - 1)/2 \rfloor$:

(book/table ["mode" "band lengths [a5 d5 ... d1]" "total"]
            (for [[mode bands] mode-transforms] [(str "`" mode "`") (str (mapv count bands)) (reduce + (map count bands))]))

;; ## Discrete wavelet transform

(book/defined-functions "Discrete wavelet transform" '[dwt idwt])

;; One level of the transform convolves the signal with the decomposition filters and keeps every second value: the
;; approximation $cA$ (low-pass) and the detail $cD$ (high-pass), each about half as long:
;;
;; $$cA_k = \sum_{j=0}^{L-1} g_j\, \tilde{x}_{2k + 1 - j + L - 1}, \qquad cD_k = \sum_{j=0}^{L-1} h_j\, \tilde{x}_{2k + 1 - j + L - 1}$$
;;
;; with $g$ = `dec-lo`, $h$ = `dec-hi` and $\tilde{x}$ the signal extended by $L - 1$ samples at each end by the mode.
;; The multilevel transform repeats the split on the approximation `level` times and returns the bands from the
;; coarsest to the finest:
;;
;; $$[cA_n, cD_n, cD_{n-1}, \dots, cD_1]$$
;;
;; Band $cD_j$ holds the frequencies between $f_s/2^{j+1}$ and $f_s/2^j$ (for the sample rate $f_s$), $cA_n$ those below
;; $f_s/2^{n+1}$. The inverse upsamples the bands, convolves them with the reconstruction filters and adds them, level by
;; level, as `pywt.waverec`.
;;
;; The calls:
;;
;; * `(dwt xs wavelet)`, `(dwt xs wavelet options)` - the multilevel transform; returns a vector of bands (vectors of doubles), or a flat vector, with metadata.
;; * `(idwt coeffs)`, `(idwt coeffs wavelet)`, `(idwt coeffs wavelet options)` - the reconstruction, the wavelet and options from the metadata by default; returns a vector of doubles.

(book/parameters [{:name "`xs`" :meaning "the signal" :values "numbers, not empty"}
                  {:name "`wavelet`" :meaning "the wavelet" :values "a name or a wavelet object; `idwt`: `nil` or absent - from the metadata; another than in the metadata throws"}
                  {:name "`:level`" :meaning "the number of levels" :values "from 0 to `max-level` (default); 0 returns `[xs]`; above the maximum throws (PyWavelets warns)"}
                  {:name "`:mode`" :meaning "the boundary mode" :values "a keyword of `modes`, default `:symmetric`"}
                  {:name "`:flat?`" :meaning "return one concatenated vector" :values "`false` (default) or `true`; the metadata then holds the band `:lengths`"}
                  {:name "`coeffs`" :meaning "the bands" :values "bands `[cA cD_n ... cD_1]`, or flat coefficients with `:lengths`"}
                  {:name "`:n`" :meaning "for `idwt`: the signal length" :values "from the metadata; without it the result can be one sample longer, as in PyWavelets"}
                  {:name "`:lengths`" :meaning "for `idwt`: the band lengths of flat coefficients" :values "from the metadata of a flat `dwt`"}])

(book/examples
 (t/dwt [1 2 3 4 5 6 7 8] "haar")
 (t/dwt [1 2 3 4 5 6 7 8] "haar" {:level 1})
 (t/dwt [1 2 3 4 5 6 7 8] "haar" {:level 1 :mode :zero})
 (t/dwt [1 2 3 4 5 6 7 8] "haar" {:flat? true})
 (t/idwt (t/dwt [1 2 3 4 5 6 7 8] "haar"))
 (t/idwt [7.0 -1.0 -2.0 2.5] "haar" {:lengths [1 1 2]})
 (t/dwt [1 2 3] "db2" {:level 0}))

;; A signal of 20 samples. With `db2` ($L = 4$) the maximum level is 2 and the bands have 7, 7 and 11 coefficients,
;; 25 in total; `:periodization` keeps 20:

(def wave (mapv (fn [n] (m/sin (* 0.3 n))) (range 20)))

(def bands (t/dwt wave "db2"))

(map count bands)

(map count (t/dwt wave "db2" {:mode :periodization}))

;; The metadata records the wavelet, the mode, the level and the length, so `idwt` needs no arguments. The
;; reconstruction error:

(meta bands)

(reduce max (map (fn [a b] (abs (- a b))) wave (t/idwt bands)))

;; Flat coefficients carry the band lengths in the metadata:

(meta (t/dwt wave "db2" {:flat? true}))

;; A level above the maximum throws:

(try (t/dwt wave "db2" {:level 4}) (catch clojure.lang.ExceptionInfo e [(ex-message e) (ex-data e)]))

;; The `blocks` test signal of Donoho and Johnstone (`fastmath.signal.test-signals`), 2048 samples, piecewise constant
;; with 11 jumps:

(def blocks (mapv (fn [n] (ts/blocks (/ (inc n) 2048.0))) (range 2048)))

(def blocks-bands (t/dwt blocks "db2" {:level 6}))

;; The bands as a scalogram, each band scaled to its largest coefficient. The constant pieces give zero details; every
;; jump lights a narrow column in all detail bands, wider in the coarser ones:

(charts/dwt-scalogram blocks-bands {:title "DWT of blocks, db2, 6 levels" :signal blocks})

;; ## One level

(book/defined-functions "One level" '[wv/dwt-level wv/idwt-level])

;; `dwt` and `idwt` repeat one level of the transform, which works on `double` arrays, as `pywt.dwt` and `pywt.idwt`.
;; Use it to build other schemes on the same filters and modes.
;;
;; The calls:
;;
;; * `(dwt-level wavelet signal mode)` - one level; returns `[cA cD]`, two `double` arrays of length `coeffs-length`.
;; * `(idwt-level wavelet ca cd mode)` - the inverse of one level; returns a `double` array of length $2n - L + 2$ ($2n$ for `:periodization`), which the caller trims.

(book/parameters [{:name "`wavelet`" :meaning "the wavelet" :values "a name or a wavelet object"}
                  {:name "`signal`" :meaning "the signal" :values "a `double` array, not empty; more than 1 sample for `:reflect`, `:antireflect`"}
                  {:name "`ca`, `cd`" :meaning "the approximation and the detail" :values "`double` arrays of one length"}
                  {:name "`mode`" :meaning "the boundary mode" :values "a keyword of `modes`"}])

(book/examples
 (map seq (wv/dwt-level "haar" (double-array [1 2 3 4 5]) :symmetric)))

;; The inverse of that level returns 6 samples: the signal and one more, which the caller drops (`idwt` does it with
;; `:n`):

(let [[ca cd] (wv/dwt-level "haar" (double-array [1 2 3 4 5]) :symmetric)]
  (seq (wv/idwt-level "haar" ca cd :symmetric)))

;; ## Wavelet packets

(book/defined-functions "Wavelet packets" '[wpt iwpt wpd])

;; The DWT splits only the approximation. The wavelet packet transform splits every band again, the details too, so
;; level $k$ has $2^k$ nodes of equal length which tile the frequency axis into equal bands. The nodes are in natural
;; order: the paths `a...a`, `a...ad`, ..., `d...d` of the splits, the approximation before the detail at every split,
;; as `pywt.WaveletPacket`. The natural order is not the order of the frequencies: a detail band is mirrored by the
;; downsampling, so the frequency order is the Gray code of the natural one.
;;
;; The calls:
;;
;; * `(wpt xs wavelet)`, `(wpt xs wavelet options)` - the nodes of one level; returns a vector of $2^{level}$ nodes (vectors), or a flat vector, with metadata.
;; * `(iwpt coeffs)`, `(iwpt coeffs wavelet)`, `(iwpt coeffs wavelet options)` - the reconstruction from the nodes of one level; returns a vector of doubles.
;; * `(wpd xs wavelet)`, `(wpd xs wavelet options)` - the nodes of every level from 0 (the signal) to `:level`; returns a vector of levels.

(book/parameters [{:name "`xs`, `wavelet`" :meaning "the signal and the wavelet" :values "as in `dwt`"}
                  {:name "`:level`" :meaning "the level" :values "a non-negative integer, default the maximum useful level"}
                  {:name "`:mode`" :meaning "the boundary mode" :values "a keyword of `modes`, default `:symmetric`"}
                  {:name "`:flat?`" :meaning "concatenated nodes (every level for `wpd`)" :values "`false` (default) or `true`"}
                  {:name "`coeffs`" :meaning "the nodes of one level" :values "$2^k$ nodes of one length, or a flat vector with `:level`"}
                  {:name "`:n`" :meaning "for `iwpt`: the signal length" :values "from the metadata; trims every reconstructed node"}])

(book/examples
 (t/wpt [1 2 3 4 5 6 7 8] "haar" {:level 2})
 (t/iwpt (t/wpt [1 2 3 4 5 6 7 8] "haar" {:level 2}))
 (t/wpt [1 2 3 4 5 6 7 8] "haar" {:level 2 :flat? true})
 (t/iwpt (vec (t/wpt [1 2 3 4 5 6 7] "haar" {:level 1})) "haar" {:n 7})
 (map count (t/wpd [1 2 3 4 5 6 7 8] "haar" {:level 2}))
 (map count (t/wpd [1 2 3 4 5 6 7 8] "haar" {:level 2 :flat? true})))

;; Two tones in the middle of two bands, 3/32 and 9/32 cycles per sample, 256 samples, decomposed to level 3 with
;; `sym8`. Level 3 has 8 nodes, each $1/16$ cycles per sample wide:

(def two-tones (mapv (fn [n] (+ (m/sin (* m/TWO_PI (/ 3.0 32.0) n)) (m/sin (* m/TWO_PI (/ 9.0 32.0) n)))) (range 256)))

(charts/series [["two tones" (map-indexed vector (take 64 two-tones))]] {:markers? false :title "The analysed signal, first 64 samples" :x "n" :y "x_n"})

(def packets (t/wpd two-tones "sym8" {:level 3}))

;; The decomposition as a tree: each node splits into its approximation (`a`) and detail (`d`), coloured by its energy
;; relative to the strongest node of its level. In natural order (above) the bright nodes jump around; placed by frequency (below), every
;; column is one band and the two tones sit in two columns:

(charts/arrange [(charts/packet-tree packets {:title "Natural order" :width 1000})
                 (charts/packet-tree packets {:title "Frequency order" :order :frequency :width 1000})]
                {:columns 1 :height 800 :title "Wavelet packet decomposition of two tones, sym8, 3 levels"})

;; The tone 3/32 lies in band 1, $[1/16, 2/16)$, the tone 9/32 in band 4, $[4/16, 5/16)$. Their nodes are `aad` and
;; `dda`: the natural indices 1 and 6 are the Gray codes of the band indices 1 and 4, the mirroring by the detail
;; splits. The neighbouring nodes get the leakage of the filters.

;; ## Multiresolution analysis

(book/defined-functions "Multiresolution analysis" '[mra])

;; The multiresolution analysis turns the bands back into signals: component $j$ is the reconstruction from band $j$
;; alone, the other bands set to zero. The components have the length of the signal and add up to it:
;;
;; $$x = A_n + D_n + D_{n-1} + \dots + D_1$$
;;
;; $A_n$ is the smooth trend, $D_j$ the detail at the scale $2^j$ samples. It equals `pywt.mra` with `transform='dwt'`;
;; the default mode is `:symmetric`, as in `dwt` (PyWavelets uses `periodization`).
;;
;; The calls:
;;
;; * `(mra xs wavelet)`, `(mra xs wavelet options)` - the components; returns a vector of `level + 1` vectors of doubles, with metadata.

(book/parameters [{:name "`xs`, `wavelet`" :meaning "the signal and the wavelet" :values "as in `dwt`"}
                  {:name "`:level`, `:mode`" :meaning "the levels and the boundary mode" :values "as in `dwt`"}])

(book/examples
 (t/mra [1 2 3 4 5 6 7 8] "haar" {:level 2}))

;; The components of `wave` sum to it up to rounding:

(def components (t/mra wave "db2" {:level 2}))

(reduce max (map (fn [x sum] (abs (- x sum))) wave (apply map + components)))

;; A signal of 1024 samples with events in time: a slow wave over the whole signal (0.003 cycles per sample, band
;; `A5` below $1/64$), a burst of 0.18 cycles per sample in samples 200-400 (band `D2`, $[1/8, 1/4)$) and a burst of
;; 0.045 in samples 600-800 (band `D4`, $[1/32, 1/16)$). The MRA with `sym8` to 5 levels puts each event into its band,
;; at its time; all facets share the y axis, so the amplitude of each component compares with the signal:

(def events (mapv (fn [n] (+ (m/sin (* m/TWO_PI 0.003 n))
                             (if (<= 200 n 400) (* 0.6 (m/sin (* m/TWO_PI 0.18 n))) 0.0)
                             (if (<= 600 n 800) (* 0.6 (m/sin (* m/TWO_PI 0.045 n))) 0.0)))
                  (range 1024)))

(def event-components (t/mra events "sym8" {:level 5}))

(charts/series-panels (map (fn [label c] [label [["x" (map-indexed vector c)]]])
                           ["signal" "A5" "D5" "D4" "D3" "D2" "D1"] (cons events event-components))
                      {:columns 1 :markers? false :height 800 :title "MRA of a signal with two bursts, sym8, 5 levels" :x "n" :y ""})

;; The bursts don't start sharply in their bands: a component spreads an event by the length of the stretched filter,
;; and a little of each burst leaks into the neighbouring band.

;; ## Comparison

;; The `doppler` test signal, 1024 samples, a chirp of falling frequency, and the `blocks` signal above:

(def doppler (mapv (fn [n] (ts/doppler (/ (inc n) 1024.0))) (range 1024)))

(charts/arrange [(charts/series [["doppler" (map-indexed vector doppler)]] {:markers? false :title "doppler" :x "n" :y "" :width 500})
                 (charts/series [["blocks" (map-indexed vector blocks)]] {:markers? false :title "blocks" :x "n" :y "" :width 500})]
                {:title "The compressed signals"})

;; How well does each wavelet compress a signal? Each transform keeps the largest 5% of the coefficients of `doppler`
;; and of `blocks`, the rest set to zero, and reconstructs. Smooth signals favour long, smooth wavelets; piecewise
;; constant ones favour `haar`.

(defn keep-largest
  "Flat coefficients `coeffs` with all but the fraction `ratio` of the largest set to 0, the metadata kept."
  [coeffs ratio]
  (let [k (long (* ratio (count coeffs)))
        limit (nth (sort > (map abs coeffs)) k)]
    (with-meta (mapv (fn [c] (if (> (abs c) limit) c 0.0)) coeffs) (meta coeffs))))

(defn compressed
  "`xs` reconstructed from the largest fraction `ratio` of its `wavelet` coefficients."
  [xs wavelet ratio]
  (t/idwt (keep-largest (t/dwt xs wavelet {:flat? true}) ratio)))

(defn compression-error
  "The RMS error of the `compressed` `xs`."
  [xs wavelet ratio]
  (m/sqrt (/ (reduce + (map (fn [a b] (m/sq (- a b))) xs (compressed xs wavelet ratio))) (count xs))))

(def compared-wavelets ["haar" "db4" "sym8" "coif3" "bior4.4" "dmey"])

;; The reconstructions from 5% of the coefficients, one facet per wavelet:

(charts/series-panels (for [w compared-wavelets]
                        [w [["signal" (map-indexed vector doppler)] ["compressed" (map-indexed vector (compressed doppler w 0.05))]]])
                      {:columns 3 :markers? false :height 520 :title "doppler from 5% of the coefficients" :x "n" :y ""})

(charts/series-panels (for [w compared-wavelets]
                        [w [["signal" (map-indexed vector blocks)] ["compressed" (map-indexed vector (compressed blocks w 0.05))]]])
                      {:columns 3 :markers? false :height 520 :title "blocks from 5% of the coefficients" :x "n" :y ""})

;; `haar` keeps the steps of `blocks` exactly, the other wavelets ring at the jumps; on `doppler` `haar` gives steps and
;; the smooth wavelets follow the oscillations. The errors:

(charts/error-dots (for [w compared-wavelets]
                     [w {"doppler" (compression-error doppler w 0.05) "blocks" (compression-error blocks w 0.05)}])
                   {:title "RMS error, 5% of the coefficients kept"})

;; `keep-largest`, `compressed` and `compression-error` are the steps of the comparison. `haar` represents the constant pieces of
;; `blocks` exactly, the longer wavelets smear every jump; for `doppler` the smooth wavelets need fewer coefficients.

;; ## Use cases

;; #### Finding a jump

;; A jump in a smooth signal gives large details at the finest level, at its position:
;;
;; 1. Transform one level with a short wavelet.
;; 2. Take the index of the largest detail coefficient.
;; 3. Multiply by 2, the downsampling of the level.
;;
;; A sine with a step of 0.5 at sample 300:

(def stepped (mapv (fn [n] (+ (m/sin (* 0.01 n)) (if (>= n 300) 0.5 0.0))) (range 1000)))

(charts/series [["sine with a step" (map-indexed vector stepped)]] {:markers? false :title "The analysed signal" :x "n" :y "x_n"})

(def finest-details (last (t/dwt stepped "db2" {:level 1})))

(* 2 (apply max-key (fn [i] (abs (finest-details i))) (range (count finest-details))))

;; Here it is exactly the jump. In general the position is within a sample or two: a coefficient covers the $L$
;; samples of the filter.

;; #### Denoising

;; Remove white noise from a signal:
;;
;; 1. Transform with `dwt`.
;; 2. Shrink the detail coefficients towards 0 below a threshold estimated from the noise.
;; 3. Reconstruct with `idwt`.
;;
;; `fastmath.signal.denoise/denoise` does the three steps. `doppler` with noise of standard deviation 0.05 (a seeded
;; generator):

(def rng (r/rng :mersenne 7))

(def noisy-doppler (mapv (fn [x] (+ x (r/grandom rng 0.0 0.05))) doppler))

(def denoised (denoise/denoise "sym8" noisy-doppler {:method :soft :thr :visu :level 6}))

(charts/overlay [["noisy" noisy-doppler] ["doppler" doppler] ["denoised" denoised]]
                {:title "Wavelet denoising of doppler: sym8, soft threshold, universal (visu) threshold" :x "n" :y ""})

;; The RMS error falls from the noise level 0.05 to:

(m/sqrt (/ (reduce + (map (fn [a b] (m/sq (- a b))) denoised doppler)) (count doppler)))

;; ## Reference

(reference/reference)
