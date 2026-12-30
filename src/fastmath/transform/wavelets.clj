(ns fastmath.transform.wavelets
  "Wavelet filter banks and the discrete wavelet transform engine used by `fastmath.transform`.

  A wavelet is a filter bank `[dec_lo dec_hi rec_lo rec_hi]` in PyWavelets orientation, see [[wavelet]] and [[wavelet-names]]. The transforms follow PyWavelets: [[dwt-level]] / [[idwt-level]] is one level of `pywt.dwt` / `pywt.idwt` (convolution with the decomposition filters and downsampling), with the signal extended at both ends according to a boundary `mode`:

  * `:symmetric` (default in `fastmath.transform`), `:reflect`, `:periodic`, `:zero`, `:constant`, `:smooth`, `:antisymmetric`, `:antireflect` - output length `floor((N + L - 1) / 2)` for a signal of length `N` and filters of length `L`; the extension is done by `fastmath.signal.pad`
  * `:periodization` - output length `ceil(N / 2)`, an odd-length signal is extended by its last value

  Multi-level transforms, wavelet packets and their inverses are in `fastmath.transform` ([[fastmath.transform/dwt]], [[fastmath.transform/wpt]]).

  [[scaling-function]] and [[wavelet-function]] approximate the functions phi and psi by the cascade algorithm.

  Continuous wavelets (for [[fastmath.transform/cwt]]) are functions, not filter banks: [[continuous-wavelet]], [[continuous-wavelet-names]], [[central-frequency]], [[scale->frequency]], [[frequency->scale]]; [[wavelet-function]] returns their psi.

  Filter values, continuous wavelet definitions and algorithms follow PyWavelets (MIT License; Copyright (c) 2006-2012 Filip Wasilewski, Copyright (c) 2012- The PyWavelets Developers)."
  (:require [clojure.java.io :as io]
            [clojure.edn :as edn]
            [fastmath.core :as m]
            [fastmath.complex :as cplx]
            [fastmath.protocols.wavelets :as prot]
            [fastmath.signal.pad :as pad]
            [fastmath.interpolation.linear :as il])
  (:import [fastmath.java Array]
           [fastmath.vector Vec2]
           [org.jtransforms.fft DoubleFFT_1D]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defrecord Wavelet [name ^long length ^doubles dec-lo ^doubles dec-hi ^doubles rec-lo ^doubles rec-hi]
  prot/WaveletProto
  (phi [_] dec-lo)
  (phi [_ kind] (case kind
                  (:deconstruction :de :dec :d) dec-lo
                  (:reconstruction :re :rec :r) rec-lo
                  (throw (ex-info "Unknown phi kind. Can be :rec or :dec." {:kind kind}))))
  (psi [_] dec-hi)
  (psi [_ kind] (case kind
                  (:deconstruction :de :dec :d) dec-hi
                  (:reconstruction :re :rec :r) rec-hi
                  (throw (ex-info "Unknown psi kind. Can be :rec or :dec." {:kind kind}))))
  (coeffs-size [_] length)
  (wavelet-name [_] name))

(alter-meta! #'->Wavelet assoc :no-doc true)
(alter-meta! #'map->Wavelet assoc :no-doc true)

(defn qmf
  "Quadrature mirror filter of `coeffs`, as `pywt.qmf`: the filter reversed, with every odd element negated.

  For an orthogonal wavelet the reconstruction high-pass filter is `(qmf rec-lo)`."
  [coeffs]
  (vec (map-indexed (fn [^long id ^double x] (if (m/odd? id) (m/- x) x)) (reverse coeffs))))

(defn ->wavelet
  "Creates a wavelet (filter bank) object, PyWavelets orientation.

  * `[name dec-lo]` - orthogonal wavelet from its decomposition low-pass filter: `rec-lo` is `dec-lo` reversed, `rec-hi` is `(qmf rec-lo)`, `dec-hi` is `rec-hi` reversed
  * `[name dec-lo dec-hi]` - orthogonal wavelet, reconstruction filters are the reversed decomposition filters
  * `[name dec-lo dec-hi rec-lo rec-hi]` - general (biorthogonal) filter bank

  All filters must have the same length, at least 2. Throws `ex-info` otherwise."
  ([nm dec-lo] (let [rec-lo (reverse dec-lo)
                     rec-hi (qmf rec-lo)]
                 (->wavelet nm dec-lo (reverse rec-hi) rec-lo rec-hi)))
  ([nm dec-lo dec-hi] (->wavelet nm dec-lo dec-hi (reverse dec-lo) (reverse dec-hi)))
  ([nm dec-lo dec-hi rec-lo rec-hi]
   (let [lengths (map count [dec-lo dec-hi rec-lo rec-hi])]
     (when-not (apply = lengths)
       (throw (ex-info "All filters should have the same length." {:lengths lengths})))
     (when (m/< (long (first lengths)) 2)
       (throw (ex-info "Filters should have at least 2 coefficients." {:lengths lengths})))
     (->Wavelet nm (count dec-lo)
                (m/seq->double-array dec-lo)
                (m/seq->double-array dec-hi)
                (m/seq->double-array rec-lo)
                (m/seq->double-array rec-hi)))))

;; filter table

(def ^:private filter-table
  (delay (into {} (for [[nm [dl dh rl rh]] (edn/read-string (slurp (io/resource "wavelets/coeffs.edn")))]
                    [nm (->wavelet nm dl dh rl rh)]))))

(def ^:private aliases
  "Names resolved to an entry of the filter table."
  (merge {"la8" "sym4" "la10" "sym5" "la12" "sym6" "la14" "sym7" "la16" "sym8" "la18" "sym9" "la20" "sym10"
          :haar "haar" :haar-orthogonal "haar" :legendre-1 "haar"
          :cdf-53 "bior2.2" :cdf-97 "bior4.4" :battle-23 "battle3" :discrete-mayer "dmey"}
         (into {} (for [n (range 2 21)] [(keyword (str "daubechies-" n)) (str "db" n)]))
         (into {} (for [n (range 2 21)] [(keyword (str "symlet-" n)) (str "sym" n)]))
         (into {} (for [n (range 1 6)] [(keyword (str "coiflet-" n)) (str "coif" n)]))
         (into {} (for [nm ["11" "13" "15" "22" "24" "26" "28" "31" "33" "35" "37" "39" "44" "55" "68"]]
                    [(keyword (str "biorthogonal-" nm)) (str "bior" (subs nm 0 1) "." (subs nm 1))]))))

(def ^{:doc "Names of all available wavelets.

  Strings are the filter table, in PyWavelets / MATLAB naming:

  * from PyWavelets (exact copy): `haar`, `db1`-`db38`, `sym2`-`sym20`, `coif1`-`coif17`, `bior1.1`-`bior6.8`, `rbio1.1`-`rbio6.8`, `dmey` (62 taps)
  * computed by spectral factorisation (double precision): `db39`-`db45`, `sym21`-`sym45` (root choice as in MATLAB)
  * `la8`-`la20` - least asymmetric, equal to `sym4`-`sym10`
  * `battle3` - cubic Battle-Lemarie scaling filter truncated to 161 symmetric taps and one zero (162 taps)
  * MATLAB values copied by hand, lower precision: `beyl`, `bl7`, `bl9`, `bl10`, `fk4`, `fk6`, `fk8`, `fk14`, `fk18`, `fk22`, `han2.3`, `han3.3`, `han4.5`, `han5.5`, `mb4.2`, `mb8.2`, `mb8.3`, `mb8.4`, `mb10.3`, `mb12.3`, `mb14.3`, `mb16.3`, `mb18.3`, `mb24.3`, `mb32.3`, `vaid`

  Perfect reconstruction (`idwt` of `dwt`, any mode, default level) holds to about `1e-14` for most filters. Measured maximum errors (signals of length 301 and 512) above `1e-10`: `dmey` 1.3e-1 (truncated filter, about 1e-2 except in `:smooth` mode; the same in PyWavelets), `mb14.3` 3.9e-4, `mb8.2` 7.5e-6, `mb8.4` 5.9e-6, `mb4.2` 4.1e-6, `mb16.3` 2.4e-6, `mb10.3` 2.2e-6, `mb12.3` 1.4e-6, `mb24.3` 9.1e-7, `mb8.3` 5.4e-7, `mb32.3` 5.2e-7, `mb18.3` 3.6e-7, `vaid` 3.6e-8, `fk8` 2.4e-8, `fk22` 1.4e-8, `bl10` 1.4e-8, `bl9` 5.1e-9, `bl7` 4.9e-10, `sym20` 1.6e-10 (PyWavelets table precision). Above the maximum useful level (filters long compared to the signal) reconstruction is not exact, as in PyWavelets.

  Keywords are former JWave names, aliases of the strings: `:haar`, `:daubechies-2`...`:daubechies-20` (`dbN`), `:symlet-2`...`:symlet-20` (`symN`), `:coiflet-1`...`:coiflet-5`, `:biorthogonal-11`...`:biorthogonal-68` (`biorX.Y`), `:discrete-mayer` (`dmey`), `:cdf-53` (`bior2.2`), `:cdf-97` (`bior4.4`), `:battle-23` (`battle3`), `:haar-orthogonal` and `:legendre-1` (`haar`)."}
  wavelet-names (sort-by str (concat (edn/read-string (slurp (io/resource "wavelets/names.edn"))) (keys aliases))))

(defn wavelet
  "Returns a wavelet (filter bank) object for a name from [[wavelet-names]] (string or keyword); a wavelet object is returned as is.

  Throws `ex-info` for an unknown name."
  [wavelet-name]
  (if (instance? Wavelet wavelet-name)
    wavelet-name
    (let [nm (get aliases wavelet-name wavelet-name)]
      (or (@filter-table nm)
          (throw (ex-info "Unknown wavelet." {:wavelet wavelet-name}))))))

(defn coeffs-size
  "Returns the filter length of a wavelet (name or object)."
  ^long [wv] (prot/coeffs-size (wavelet wv)))

(defn wavelet-name
  "Returns the name of a wavelet (name or object): the filter table name, so an alias returns its target (`(wavelet-name :daubechies-4)` is `\"db4\"`)."
  [wv] (prot/wavelet-name (wavelet wv)))

(defn phi
  "Returns the scaling (low-pass) filter of a wavelet (name or object) as a `double-array`, decomposition by default.

  Kind can be:
  
  * `:deconstruction`, `:dec`, `:de` or `:d` - decomposition filter (default)
  * `:reconstruction`, `:rec`, `:re` or `:r` - reconstruction filter"
  ([wv] (prot/phi (wavelet wv)))
  ([wv kind] (prot/phi (wavelet wv) kind)))

(defn psi
  "Returns the wavelet (high-pass) filter of a wavelet (name or object) as a `double-array`, decomposition by default.

  Kind can be:
  
  * `:deconstruction`, `:dec`, `:de` or `:d` - decomposition filter (default)
  * `:reconstruction`, `:rec`, `:re` or `:r` - reconstruction filter"
  ([wv] (prot/psi (wavelet wv)))
  ([wv kind] (prot/psi (wavelet wv) kind)))

;; engine

(def ^:private extension-modes
  {:zero pad/zero :constant pad/edge :symmetric pad/symmetric :reflect pad/reflect
   :periodic pad/periodic :smooth pad/linear :antisymmetric pad/antisymmetric :antireflect pad/antireflect})

(def ^{:doc "Boundary modes accepted by the transforms."} modes (conj (set (keys extension-modes)) :periodization))

(defn- check-mode!
  [mode]
  (when-not (modes mode)
    (throw (ex-info "Unknown wavelet mode." {:mode mode :allowed (sort modes)}))))

(defn coeffs-length
  "Length of the coefficient bands after one level of [[dwt-level]] for a signal of length `n`, filter length `filter-length` and `mode`."
  ^long [^long n ^long filter-length mode]
  (check-mode! mode)
  (if (= mode :periodization)
    (m/long-quot (m/long-inc n) 2)
    (m/long-quot (m/long-add n (m/long-dec filter-length)) 2)))

(defn max-level
  "Maximum useful decomposition level, as `pywt.dwt_max_level`: the largest `k` with `(filter-length - 1) * 2^k <= n`, 0 when `n < filter-length - 1` or `filter-length < 2`."
  ^long [^long n ^long filter-length]
  (let [l- (m/long-dec filter-length)]
    (if (or (m/< l- 1) (m/< n l-))
      0
      (loop [k 0 v l-]
        (if (m/<= (m/long-mult v 2) n) (recur (m/long-inc k) (m/long-mult v 2)) k)))))

(defn- check-signal!
  [^doubles x mode]
  (let [n (alength x)]
    (when (m/zero? n) (throw (ex-info "Signal is empty." {:length 0})))
    (when (and (m/one? n) (#{:reflect :antireflect} mode))
      (throw (ex-info "Signal length must be greater than 1 for :reflect and :antireflect modes." {:mode mode})))))

(defn dwt-level
  "One level of the discrete wavelet transform of `signal` (a `double-array`), as `pywt.dwt`.

  Returns `[cA cD]`, two `double-array`s of length [[coeffs-length]]."
  [wv ^doubles signal mode]
  (check-mode! mode)
  (check-signal! signal mode)
  (let [w (wavelet wv)
        ^doubles lo (phi w)
        ^doubles hi (psi w)
        l (alength lo)
        n (alength signal)
        out-n (coeffs-length n l mode)
        ca (double-array out-n)
        cd (double-array out-n)]
    (if (= mode :periodization)
      (let [np (m/long-mult 2 out-n)
            x (double-array np)
            half (m/long-quot l 2)]
        (System/arraycopy signal 0 x 0 n)
        (when (m/< n np) (Array/aset x n (Array/aget signal (m/long-dec n))))
        (dotimes [i out-n]
          (loop [j 0 a 0.0 d 0.0]
            (if (m/== j l)
              (do (Array/aset ca i a) (Array/aset cd i d))
              (let [v (Array/aget x (m/long-mod (m/long-sub (m/long-add (m/long-mult 2 i) half) j) np))]
                (recur (m/long-inc j) (m/+ a (m/* v (Array/aget lo j))) (m/+ d (m/* v (Array/aget hi j)))))))))
      (let [^doubles x ((extension-modes mode) signal (m/long-add n (m/long-mult 2 (m/long-dec l))) :both)]
        (dotimes [i out-n]
          (let [k (m/long-add l (m/long-mult 2 i))]
            (loop [j 0 a 0.0 d 0.0]
              (if (m/== j l)
                (do (Array/aset ca i a) (Array/aset cd i d))
                (let [v (Array/aget x (m/long-sub k j))]
                  (recur (m/long-inc j) (m/+ a (m/* v (Array/aget lo j))) (m/+ d (m/* v (Array/aget hi j)))))))))))
    [ca cd]))

(defn idwt-level
  "One level of the inverse discrete wavelet transform, as `pywt.idwt`: reconstructs a signal from bands `ca` and `cd` (`double-array`s of the same length `n`).

  Returns a `double-array` of length `2n - L + 2` (`2n` for `:periodization`), which can be one longer than the original signal; the caller trims it."
  [wv ^doubles ca ^doubles cd mode]
  (check-mode! mode)
  (let [w (wavelet wv)
        ^doubles lo (phi w :rec)
        ^doubles hi (psi w :rec)
        l (alength lo)
        n (alength ca)]
    (when-not (m/== n (alength cd))
      (throw (ex-info "Approximation and detail bands should have the same length." {:approximation n :detail (alength cd)})))
    (if (= mode :periodization)
      (let [m (m/long-mult 2 n)
            out (double-array m)
            shift (m/long-dec (m/long-quot l 2))]
        (dotimes [i n]
          (let [a (Array/aget ca i)
                d (Array/aget cd i)]
            (dotimes [j l]
              (let [k (m/long-mod (m/long-sub (m/long-add (m/long-mult 2 i) j) shift) m)]
                (Array/aset out k (m/+ (Array/aget out k) (m/* a (Array/aget lo j)) (m/* d (Array/aget hi j))))))))
        out)
      (let [m (m/long-add (m/long-sub (m/long-mult 2 n) l) 2)]
        (when-not (m/pos? m)
          (throw (ex-info "Bands are too short for this wavelet." {:length n :filter-length l})))
        (let [out (double-array m)]
          (dotimes [k m]
            ;; only the coefficients whose filter covers the sample k: 0 <= offset - 2i < l
            (let [offset (m/long-add k (m/long-sub l 2))
                  end (m/>> offset 1)]
              (loop [i (m/>> k 1) s 0.0]
                (if (m/> i end)
                  (Array/aset out k s)
                  (let [idx (m/long-sub offset (m/long-mult 2 i))]
                    (recur (m/long-inc i)
                           (m/+ s (m/* (Array/aget ca i) (Array/aget lo idx)) (m/* (Array/aget cd i) (Array/aget hi idx)))))))))
          out)))))

;; continuous wavelets, as pywt.ContinuousWavelet

(defrecord ContinuousWavelet [name family ^double lower ^double upper complex? efolding psi])

(alter-meta! #'->ContinuousWavelet assoc :no-doc true)
(alter-meta! #'map->ContinuousWavelet assoc :no-doc true)

(defn- hermite
  "Physicists' Hermite polynomial `H_p` at `x + iy`."
  ^Vec2 [^long p ^double x ^double y]
  (if (m/zero? p)
    (Vec2. 1.0 0.0)
    (loop [k 1 r0 1.0 i0 0.0 r1 (m/* 2.0 x) i1 (m/* 2.0 y)]
      (if (m/== k p)
        (Vec2. r1 i1)
        (recur (m/inc k) r1 i1
               (m/- (m/* 2.0 (m/- (m/* x r1) (m/* y i1))) (m/* 2.0 k r0))
               (m/- (m/* 2.0 (m/+ (m/* x i1) (m/* y r1))) (m/* 2.0 k i0)))))))

(defn- l2-norm
  "L2 norm of a function returning `Vec2`, negligible outside [-10, 10] (trapezoid rule, exact to double precision for Gaussian envelopes)."
  ^double [f]
  (let [h 0.005]
    (m/sqrt (m/* h (double (reduce (fn [^double acc ^long i] (m/+ acc (m/sq (cplx/abs (f (m/+ -10.0 (m/* h i)))))))
                                   0.0 (range 4001)))))))

(defn- gaussian-derivative
  "`d^p/dx^p exp(-x^2)` (`gausP`, sign as PyWavelets) or `d^p/dx^p exp(-x^2 - ix)` (`cgauP`), unit L2 norm."
  [^long p complex?]
  (let [f (if complex?
            (fn [^double x] (cplx/mult (cplx/scale (hermite p x 0.5) (if (m/even? p) 1.0 -1.0))
                                       (cplx/scale (Vec2. (m/cos x) (m/- (m/sin x))) (m/exp (m/- (m/* x x))))))
            (fn [^double x] (let [^Vec2 h (hermite p x 0.0)]
                              (Vec2. (m/* (if (m/even? (m/long-add p (m/long-quot p 2))) 1.0 -1.0)
                                          (.x h) (m/exp (m/- (m/* x x))))
                                     0.0))))
        c (m// (l2-norm f))]
    (if complex?
      (fn [^double x] (cplx/scale (f x) c))
      (fn ^double [^double x] (m/* c (.x ^Vec2 (f x)))))))

(defn- carrier
  "`amplitude * exp(2 pi i c x)`."
  ^Vec2 [^double amplitude ^double c ^double x]
  (let [a (m/* m/TWO_PI c x)]
    (Vec2. (m/* amplitude (m/cos a)) (m/* amplitude (m/sin a)))))

(def ^:private continuous-name-patterns
  "Name patterns: family and its parameters (bandwidth `B`, centre frequency `C`, order `M`)."
  (let [num "([0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)"]
    {:gaussian (re-pattern "(gaus|cgau)([1-8])")
     :cmor-shan (re-pattern (str "(cmor|shan)(?:" num "-" num ")?"))
     :fbsp (re-pattern (str "fbsp(?:([0-9]+)-" num "-" num ")?"))}))

(defn- positive-bandwidth!
  ^double [nm ^double b]
  (when-not (m/pos? b) (throw (ex-info "Bandwidth B of a continuous wavelet should be positive." {:wavelet nm})))
  b)

(defn- make-continuous-wavelet
  "Continuous wavelet for a name, `nil` when the name is not a continuous wavelet."
  [nm]
  (when (string? nm)
    (let [{:keys [gaussian cmor-shan fbsp]} continuous-name-patterns]
      (if-let [[_ family p] (re-matches gaussian nm)]
        (let [complex? (= family "cgau")]
          (->ContinuousWavelet nm family -5.0 5.0 complex? 1.0 (gaussian-derivative (Long/parseLong p) complex?)))
        (if-let [[_ family b c] (re-matches cmor-shan nm)]
          (let [cmor? (= family "cmor")
                b (positive-bandwidth! nm (if b (Double/parseDouble b) (if cmor? 1.0 0.5)))
                c (if c (Double/parseDouble c) (if cmor? 0.5 1.0))]
            (if cmor?
              (let [amp (m// (m/sqrt (m/* m/PI b)))]
                (->ContinuousWavelet nm family -8.0 8.0 true (m/sqrt b)
                                     (fn [^double x] (carrier (m/* amp (m/exp (m// (m/- (m/* x x)) b))) c x))))
              (let [amp (m/sqrt b)]
                (->ContinuousWavelet nm family -20.0 20.0 true nil
                                     (fn [^double x] (carrier (m/* amp (m/sinc (m/* b x))) c x))))))
          (if-let [[_ o b c] (re-matches fbsp nm)]
            (let [o (if o (Long/parseLong o) 2)
                  _ (when-not (m/pos? o) (throw (ex-info "Order M of fbsp should be positive." {:wavelet nm})))
                  o (double o)
                  b (positive-bandwidth! nm (if b (Double/parseDouble b) 1.0))
                  c (if c (Double/parseDouble c) 0.5)
                  amp (m/sqrt b)]
              (->ContinuousWavelet nm "fbsp" -20.0 20.0 true nil
                                   (fn [^double x] (carrier (m/* amp (m/pow (m/sinc (m// (m/* b x) o)) o)) c x))))
            (case nm
              "mexh" (let [c (m// 2.0 (m/* (m/sqrt 3.0) (m/pow m/PI 0.25)))]
                       (->ContinuousWavelet nm nm -8.0 8.0 false m/SQRT2
                                            (fn ^double [^double x] (m/* c (m/- 1.0 (m/* x x)) (m/exp (m/* -0.5 x x))))))
              "morl" (->ContinuousWavelet nm nm -8.0 8.0 false m/SQRT2
                                          (fn ^double [^double x] (m/* (m/cos (m/* 5.0 x)) (m/exp (m/* -0.5 x x)))))
              nil)))))))

(def ^{:doc "Names of the continuous wavelets, as in PyWavelets.

  * `gaus1`-`gaus8` - derivatives of the Gaussian `exp(-x^2)`, real, support [-5, 5]
  * `mexh` - Mexican hat (Ricker), `(1 - x^2) exp(-x^2/2)`, real, support [-8, 8]
  * `morl` - Morlet, `cos(5x) exp(-x^2/2)`, real, support [-8, 8]
  * `cgau1`-`cgau8` - derivatives of the complex Gaussian `exp(-x^2 - ix)`, complex, support [-5, 5]
  * `cmorB-C` - complex Morlet, `exp(-x^2/B) exp(2 pi i C x) / sqrt(pi B)`, support [-8, 8]; bare `cmor` is `cmor1.0-0.5`
  * `shanB-C` - Shannon, `sqrt(B) sinc(B x) exp(2 pi i C x)`, support [-20, 20]; bare `shan` is `shan0.5-1.0`
  * `fbspM-B-C` - frequency B-spline, `sqrt(B) sinc(B x / M)^M exp(2 pi i C x)`, support [-20, 20]; bare `fbsp` is `fbsp2-1.0-0.5`

  Gaussian derivatives are scaled to unit L2 norm. `B` (bandwidth, positive) and `C` (centre frequency) are decimal numbers, `M` (order) a positive integer, e.g. `\"cmor1.5-1.0\"`, `\"fbsp3-0.5-2.0\"`. PyWavelets rounds `B` and `C` to single precision, so for values not exact in single precision (e.g. 0.1) the results differ by about `1e-8` relative."}
  continuous-wavelet-names
  (vec (concat (map #(str "gaus" %) (range 1 9)) ["mexh" "morl"] (map #(str "cgau" %) (range 1 9)) ["cmor" "shan" "fbsp"])))

(defn continuous-wavelet
  "Returns a continuous wavelet for a name from [[continuous-wavelet-names]]; a continuous wavelet object is returned as is.

  The object is a record with keys:

  * `:name` - the name
  * `:family` - `gaus`, `cgau`, `mexh`, `morl`, `cmor`, `shan` or `fbsp`
  * `:lower`, `:upper` - support used for sampling, as PyWavelets
  * `:complex?` - `true` when psi is complex valued
  * `:efolding` - e-folding time of the wavelet power at scale `s` in units of `s` (Torrence and Compo), used by [[fastmath.transform/cone-of-influence]]: `sqrt(2)` for `morl` and `mexh`, 1 for `gaus` and `cgau`, `sqrt(B)` for `cmor`, `nil` for `shan` and `fbsp` (no Gaussian envelope)
  * `:psi` - the wavelet function of `x`, returning a double or, when complex, a `Vec2`

  Throws `ex-info` for a name which is not a continuous wavelet (discrete wavelets included) or invalid parameters."
  [wavelet]
  (if (instance? ContinuousWavelet wavelet)
    wavelet
    (or (make-continuous-wavelet wavelet)
        (throw (ex-info "Unknown continuous wavelet." {:wavelet wavelet})))))

(defn- continuous-wavelet-or-nil
  [wavelet]
  (if (instance? ContinuousWavelet wavelet) wavelet (make-continuous-wavelet wavelet)))

(defn- precision!
  ^long [precision]
  (when-not (and (integer? precision) (m/<= 1 (long precision) 24))
    (throw (ex-info "Precision should be an integer from 1 to 24." {:precision precision})))
  (long precision))

(defn- psi-samples
  "Sample points of the support (as `numpy.linspace`) and psi at them, real and imaginary parts (`nil` for a real wavelet)."
  [^ContinuousWavelet w ^long precision]
  (let [n (m/<< 1 precision)
        lo (.lower w)
        hi (.upper w)
        grid-step (m// (m/- hi lo) (m/long-dec n))
        xs (double-array n)
        re (double-array n)
        im (when (.complex? w) (double-array n))
        psi (.psi w)]
    (dotimes [i n]
      (let [x (if (m/== i (m/dec n)) hi (m/+ (m/* (double i) grid-step) lo))]
        (Array/aset xs i x)
        (if im
          (let [^Vec2 z (psi x)]
            (Array/aset re i (.x z))
            (Array/aset ^doubles im i (.y z)))
          (Array/aset re i (double (psi x))))))
    [xs re im]))

(defn- cumulative-sum!
  ^doubles [^doubles arr ^double step]
  (loop [i 0 s 0.0]
    (when (m/< i (alength arr))
      (let [s (m/+ s (Array/aget arr i))]
        (Array/aset arr i (m/* s step))
        (recur (m/inc i) s))))
  arr)

(defn integrate-wavelet
  "Integral of psi from the lower end of the support, as `pywt.integrate_wavelet`: psi is sampled at `2^precision` points of the support (as `numpy.linspace`) and summed (rectangle rule).

  * `wavelet` - continuous wavelet name or object, see [[continuous-wavelet]]
  * `precision` - default 12, an integer from 1 to 24

  Returns a map: `:x` the sample points, `:re` the integral (real part for a complex wavelet) and `:im` its imaginary part (`nil` for a real wavelet), all `double-array`s.

  Throws `ex-info` for an unknown wavelet or an invalid precision."
  ([wavelet] (integrate-wavelet wavelet 12))
  ([wavelet precision]
   (let [[^doubles xs re im] (psi-samples (continuous-wavelet wavelet) (precision! precision))
         step (m/- (Array/aget xs 1) (Array/aget xs 0))]
     {:x xs :re (cumulative-sum! re step) :im (when im (cumulative-sum! im step))})))

(defn- central-frequency*
  ^double [^ContinuousWavelet w ^long precision]
  (let [[_ ^doubles re ^doubles im] (psi-samples w precision)
        n (alength re)
        arr (double-array (m/* 2 n))]
    (dotimes [i n]
      (Array/aset arr (m/* 2 i) (Array/aget re i))
      (when im (Array/aset arr (m/inc (m/* 2 i)) (Array/aget im i))))
    (.complexForward (DoubleFFT_1D. n) arr)
    (let [best (loop [k 1 best 1 mx -1.0]
                 (if (m/< k n)
                   (let [a (m/hypot (Array/aget arr (m/* 2 k)) (Array/aget arr (m/inc (m/* 2 k))))]
                     (if (m/> a mx) (recur (m/inc k) k a) (recur (m/inc k) best mx)))
                   best))
          index (m/long-inc best)
          index (if (m/> index (m// n 2.0)) (m/long-add (m/long-sub n index) 2) index)]
      (m// 1.0 (m// (m/- (.upper w) (.lower w)) (m/long-dec index))))))

(def ^{:private true :const true :tag 'long} max-cached-frequencies 256)

(def ^:private cached-frequencies (atom {}))

(defn- named-central-frequency
  "Central frequency of the wavelet `nm`, cached; the cache is emptied when full, because the parameters in a name (`cmorB-C`) are unlimited."
  [nm ^long precision]
  (let [k [nm precision]]
    (or (@cached-frequencies k)
        (let [frequency (central-frequency* (continuous-wavelet nm) precision)]
          (swap! cached-frequencies (fn [cached] (assoc (if (m/< (count cached) max-cached-frequencies) cached {}) k frequency)))
          frequency))))

(defn central-frequency
  "Central frequency of a continuous wavelet, as `pywt.central_frequency`: the frequency (in cycles per unit of `x`) of the largest Fourier coefficient of psi sampled at `2^precision` points of its support.

  * `wavelet` - continuous wavelet name or object, see [[continuous-wavelet]]
  * `precision` - default 12 (as `pywt.cwt`; `pywt.central_frequency` defaults to 8, which gives the same value for all wavelets except a narrow-band `shan`)

  The value is quantised to multiples of `1 / (upper - lower)`, e.g. `morl` gives 0.8125, not the 0.7958 of `5 / (2 pi)`.

  Throws `ex-info` for an unknown wavelet or an invalid precision."
  (^double [wavelet] (central-frequency wavelet 12))
  (^double [wavelet precision]
   (let [p (precision! precision)]
     (if (string? wavelet)
       (double (named-central-frequency wavelet p))
       (central-frequency* (continuous-wavelet wavelet) p)))))

(defn ^:no-doc positive-finite!
  "The number `x` as a double; throws `ex-info` naming the parameter `k` when it is not positive and finite."
  ^double [k x]
  (when-not (and (number? x) (m/pos? (double x)) (m/valid-double? (double x)))
    (throw (ex-info (str (name k) " should be a positive finite number.") {k x})))
  (double x))

(defn scale->frequency
  "Frequency of a continuous wavelet scale, as `pywt.scale2frequency`: `central-frequency / scale / dt`.

  * `wavelet` - continuous wavelet name or object
  * `scale` - positive scale, in samples
  * `dt` - sampling period, default 1.0 (frequency in cycles per sample); with `dt` in seconds the frequency is in Hz

  Throws `ex-info` for a `scale` or `dt` not positive and finite. Inverse of [[frequency->scale]]. See [[central-frequency]]."
  (^double [wavelet ^double scale] (scale->frequency wavelet scale 1.0))
  (^double [wavelet ^double scale ^double dt] (m// (m// (central-frequency wavelet) (positive-finite! :scale scale)) (positive-finite! :dt dt))))

(defn frequency->scale
  "Scale of a continuous wavelet for a frequency, as `pywt.frequency2scale`: `central-frequency / frequency / dt`.

  * `wavelet` - continuous wavelet name or object
  * `frequency` - positive frequency, in cycles per sample, or in Hz when `dt` is given in seconds
  * `dt` - sampling period, default 1.0

  Throws `ex-info` for a `frequency` or `dt` not positive and finite. Inverse of [[scale->frequency]]."
  (^double [wavelet ^double frequency] (frequency->scale wavelet frequency 1.0))
  (^double [wavelet ^double frequency ^double dt] (m// (m// (central-frequency wavelet) (positive-finite! :frequency frequency)) (positive-finite! :dt dt))))

;; scaling and wavelet functions, as pywt.Wavelet.wavefun

(defn- upsample-convolve
  "One full reconstruction step: `c` upsampled by 2 and convolved with `filt`, length `2n + L - 2`."
  ^doubles [^doubles c ^doubles filt]
  (let [n (alength c)
        l (alength filt)
        out (double-array (m/long-sub (m/long-add (m/long-mult 2 n) l) 2))]
    (dotimes [i n]
      (let [v (Array/aget c i)
            base (m/long-mult 2 i)]
        (dotimes [j l]
          (let [k (m/long-add base j)]
            (when (m/< k (alength out))
              (Array/aset out k (m/+ (Array/aget out k) (m/* v (Array/aget filt j)))))))))
    out))

(defn- upcoef
  "`pywt.upcoef` of a single coefficient `c` at `level`: the first step uses the reconstruction low-pass (`approximation?`) or high-pass filter, the others the low-pass one."
  ^doubles [[^doubles rec-lo ^doubles rec-hi] approximation? ^double c ^long level]
  (loop [i 0 coeffs (double-array [c])]
    (if (m/== i level)
      coeffs
      (recur (m/long-inc i) (upsample-convolve coeffs (if (or approximation? (m/pos? i)) rec-lo rec-hi))))))

(defn- biorthogonal-name?
  [nm]
  (and (string? nm) (or (.startsWith ^String nm "bior") (.startsWith ^String nm "rbio"))))

(defn- psi-sign
  "PyWavelets negates psi of a biorthogonal wavelet when the number of vanishing moments of psi (the first digit of `biorX.Y` / `rbioX.Y`) modulo 4 is not 1."
  ^double [nm]
  (if (and (biorthogonal-name? nm)
           (not (m/== 1 (m/long-mod (Long/parseLong (subs nm 4 5)) 4))))
    -1.0 1.0))

(defn- orthogonal?
  [^Wavelet w]
  (and (not (biorthogonal-name? (.name w)))
       (let [^doubles dl (.dec-lo w) ^doubles rl (.rec-lo w)
             ^doubles dh (.dec-hi w) ^doubles rh (.rec-hi w)
             l (alength dl)]
         (every? (fn [^long i] (and (m/== (Array/aget dl i) (Array/aget rl (m/long-sub (m/long-dec l) i)))
                                    (m/== (Array/aget dh i) (Array/aget rh (m/long-sub (m/long-dec l) i)))))
                 (range l)))))

(defn- reversed
  ^doubles [^doubles a]
  (let [l (alength a) out (double-array l)]
    (dotimes [i l] (Array/aset out i (Array/aget a (m/long-sub (m/long-dec l) i))))
    out))

(defn- wavefun-samples
  "Samples `[xs ys]` of phi (`scaling?`) or psi as computed by `pywt.Wavelet.wavefun(level)`."
  [wv ^long level scaling? reconstruction?]
  (when-not (m/pos? level)
    (throw (ex-info "Level must be positive." {:level level})))
  (let [^Wavelet w (wavelet wv)
        orthogonal (orthogonal? w)
        [^doubles lo ^doubles hi] (if (or orthogonal reconstruction?)
                                    [(.rec-lo w) (.rec-hi w)]
                                    [(reversed (.dec-lo w)) (reversed (.dec-hi w))])
        l (alength lo)
        p (m/<< 1 level)
        c (m/* (m/pow m/SQRT2 level) (if (or scaling? orthogonal) 1.0 (psi-sign (.name w))))
        keep-length (loop [i 0 k 1] (if (m/== i level) k (recur (m/long-inc i) (m/long-add (m/long-mult 2 k) (m/long-sub l 2)))))
        output-length (m/long-max (m/long-add keep-length 2)
                             (if orthogonal
                               (m/long-inc (m/long-mult (m/long-dec l) p))
                               (m/long-mult (m/long-dec l) p)))
        ^doubles rec (upcoef [lo hi] scaling? c level)
        left (m/long-quot (m/long-sub (alength rec) keep-length) 2)
        ys (double-array output-length)]
    (System/arraycopy rec (m/long-max 0 left) ys 1 (m/long-min keep-length (alength rec)))
    [(m/slice-range 0.0 (m// (double (m/long-dec output-length)) p) output-length) (vec ys)]))

(defn- samples->function
  [[xs ys]]
  (let [x0 (double (first xs))
        x1 (double (last xs))
        f (il/linear xs ys)]
    (fn ^double [^double x] (if (m/<= x0 x x1) (f x) 0.0))))

(defn scaling-function
  "Returns the scaling function phi of a wavelet, as a function of `x`, computed as `pywt.Wavelet.wavefun(level)`.

  * `wv` - wavelet name or object
  * `level` - refinement level (default 8): phi is sampled at `2^level` points per unit by `level` reconstruction steps of a single coefficient `2^(level/2)` and linearly interpolated
  * `reconstruction?` - for biorthogonal wavelets the reconstruction (`true`) or decomposition (`false`, default) function; ignored for orthogonal wavelets

  The function is 0 outside the PyWavelets grid `[0, (M-1)/2^level]`, `M = max((L-1) 2^level, K + 2)` for biorthogonal and `M = max((L-1) 2^level + 1, K + 2)` for orthogonal wavelets (`L` the filter length, `K` the length of the reconstructed part, `K_0 = 1`, `K_i = 2 K_(i-1) + L - 2`). For `L >= 4` (biorthogonal) or `L >= 3` (orthogonal) the first term wins: `[0, L-1-1/2^level]`, `[0, L-1]`; for shorter filters the grid is `[0, (K+1)/2^level]` (haar: `[0, 1 + 1/2^level]`). Wavelets named `biorX.Y` / `rbioX.Y` are biorthogonal; another wavelet is orthogonal when its reconstruction filters are its reversed decomposition filters.

  Throws `ex-info` for a level smaller than 1."
  ([wv] (scaling-function wv 8))
  ([wv ^long level] (scaling-function wv level false))
  ([wv ^long level reconstruction?]
   (samples->function (wavefun-samples wv level true reconstruction?))))

(defn wavelet-function
  "Returns the wavelet function psi of a wavelet, as a function of `x`, computed as `pywt.Wavelet.wavefun(level)`.

  Arguments as in [[scaling-function]]. Like PyWavelets, psi of a biorthogonal wavelet is negated when the number of vanishing moments of psi (`X` in `biorX.Y`) modulo 4 is not 1.

  For a continuous wavelet (see [[continuous-wavelet-names]]) returns its exact psi, `level` and `reconstruction?` are ignored; a complex psi returns `Vec2`."
  ([wv] (wavelet-function wv 8))
  ([wv ^long level] (wavelet-function wv level false))
  ([wv ^long level reconstruction?]
   (if-let [^ContinuousWavelet cw (continuous-wavelet-or-nil wv)]
     (.psi cw)
     (samples->function (wavefun-samples wv level false reconstruction?)))))
