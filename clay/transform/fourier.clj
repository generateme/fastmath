^:kindly/hide-code
(ns transform.fourier
  (:require [fastmath.transform :as t]
            [fastmath.signal :as s]
            [fastmath.core :as m]
            [fastmath.complex :as cplx]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.transform)

;; # Fourier and related transforms {.unnumbered}

;; The transforms of this page write a signal of $N$ samples as a sum of $N$ periodic basis functions and return the
;; $N$ weights. Use them to find the frequencies in a signal, to filter it by editing the weights, and to compress it by
;; keeping the large weights. This page covers:
;;
;; * **Fourier transform**: `fft`, `ifft` and `ensure-complex-vec-with-meta`; real and complex signals, one-sided and
;;   double-sided spectra, normalizations.
;; * **Frequency order**: `fftshift` and `ifftshift`, the zero frequency in the middle of a spectrum.
;; * **Cosine and sine transforms**: `dct`, `idct`, `dst`, `idst`, types I-III, real coefficients.
;; * **Hartley transform**: `dht`, `idht`, the real transform with the information of the Fourier one.
;; * **Walsh-Hadamard transform**: `hadamard`, `ihadamard`, square-wave basis functions.
;; * **Transform objects**: `transformer`, `forward-1d`, `reverse-1d`, `forward-2d`, `reverse-2d`, the raw layouts of the
;;   underlying libraries and 2d transforms.
;; * **Comparison**: how well each basis compresses a smooth signal.
;; * **Use cases**: the frequency of a periodic signal and a low-pass filter.
;;
;; The conventions shared with the wavelet transforms (metadata, inverses, `:norm`) are on the
;; [overview](transform.overview.html#conventions).

(require '[fastmath.transform :as t])

;; ## Fourier transform

(book/defined-functions "Fourier transform" '[fft ifft ensure-complex-vec-with-meta])

;; The discrete Fourier transform (DFT) measures how much of each frequency $k$ cycles per $N$ samples is in the
;; signal $x_0, \dots, x_{N-1}$. The coefficient $X_k$ is a complex number: its magnitude is the amplitude of the
;; frequency, its argument the phase.
;;
;; $$X_k = s \sum_{n=0}^{N-1} x_n e^{-2\pi i k n / N}, \qquad k = 0, \dots, N-1$$
;;
;; The inverse transform recovers the signal:
;;
;; $$x_n = s' \sum_{k=0}^{N-1} X_k e^{2\pi i k n / N}$$
;;
;; The scales $s$, $s'$ depend on `:norm`, their product is always $1/N$:
;;
;; * `:backward` (default): $s = 1$, $s' = 1/N$.
;; * `:ortho`: $s = s' = 1/\sqrt{N}$, the transform keeps the energy $\sum |x_n|^2 = \sum |X_k|^2$.
;; * `:forward`: $s = 1/N$, $s' = 1$, the coefficients are averages.
;;
;; For a real signal $X_{N-k}$ is the complex conjugate of $X_k$, so the $N/2+1$ coefficients $X_0, \dots,
;; X_{\lfloor N/2 \rfloor}$ hold all the information: the one-sided spectrum, the default of `fft` for real signals.
;; The transform is computed by JTransforms with $O(N \log N)$ operations for any $N$.
;;
;; The calls:
;;
;; * `(fft xs)` - the DFT of `xs`, one-sided for a real signal; returns a vector of `Vec2` with metadata.
;; * `(fft xs options)` - the same with `:spectrum` and `:norm`; returns a vector of `Vec2` with metadata.
;; * `(ifft xs)` - the inverse of a result of `fft`, read from its metadata; returns a vector of doubles (real signal) or of `Vec2`.
;; * `(ifft xs options)` - the inverse with `:kind`, `:n`, `:real?`, `:norm` given or overriding the metadata; returns a vector of doubles or of `Vec2`.
;; * `(ensure-complex-vec-with-meta xs)` - the elements of `xs` as `Vec2`, the metadata kept; returns a vector of `Vec2`.

(book/parameters [{:name "`xs`" :meaning "the signal (`fft`) or the coefficients (`ifft`)"
                   :values "`fft`: numbers (a real signal) or complex numbers (`Vec2`, `[re im]` pairs, ...), not empty; the first element decides; `ifft`: complex numbers or numbers"}
                  {:name "`:spectrum`" :meaning "the coefficients returned for a real signal"
                   :values "`:single-sided` (default) - $X_0, \\dots, X_{\\lfloor N/2 \\rfloor}$; `:double-sided` - all $N$; ignored for complex input"}
                  {:name "`:norm`" :meaning "the scales $s$ and $s'$"
                   :values "`:backward` (default), `:ortho`, `:forward`"}
                  {:name "`:kind`" :meaning "how `ifft` reads the coefficients"
                   :values "`:real` - a one-sided spectrum of a real signal; `:complex` - a full spectrum"}
                  {:name "`:n`" :meaning "the length of the signal"
                   :values "required for `:kind :real` (a one-sided spectrum fits two lengths); for `:complex` the number of coefficients"}
                  {:name "`:real?`" :meaning "for `:kind :complex`, return only the real parts"
                   :values "`true` or `false` (default); `true` in the metadata of a double-sided spectrum of a real signal"}])

(book/examples
 (t/fft [1 2 3 4])
 (t/fft [1 2 3 4] {:spectrum :double-sided})
 (t/fft [1 2 3 4] {:norm :ortho})
 (t/fft [[1 0] [0 1]])
 (t/ifft (t/fft [1 2 3 4]))
 (t/ifft [[10 0] [-2 2] [-2 0]] {:kind :real :n 4})
 (t/ensure-complex-vec-with-meta [1 [2 3]]))

;; A signal of 64 samples, a sine of 5 cycles plus a cosine of 12 cycles with half the amplitude:

(def N 64)

(def two-tones (mapv (fn [n] (+ (m/sin (* m/TWO_PI 5 (/ n N)))
                                (* 0.5 (m/cos (* m/TWO_PI 12 (/ n N))))))
                     (range N)))

(def spectrum (t/fft two-tones))

;; The one-sided spectrum has $N/2 + 1 = 33$ coefficients. Two of them are not zero: $X_5$ and $X_{12}$. A sine of
;; amplitude $a$ gives $|X_k| = aN/2$, so the magnitudes are 32 and 16:

(count spectrum)

(charts/arrange [(charts/stems two-tones {:title "The signal: two tones" :x "n" :y "x_n" :width 500})
                 (charts/stems (map cplx/abs spectrum) {:title "Magnitudes of the one-sided spectrum" :x "k (cycles per 64 samples)" :y "|X_k|" :width 500})]
                {:title "Two tones and their spectrum"})

;; The basis functions of the DFT are the complex exponentials $e^{2\pi i k n / N}$: a cosine (the real part) and a
;; sine (the imaginary part) of $k$ cycles. `ifft` of a unit coefficient gives them (divided by $N$), as `dft-basis`
;; does:

(defn dft-basis
  "The basis function `k` of the DFT of `n` samples as `[re im]` series: `ifft` of the unit coefficient `k`, times `n`."
  [k n]
  (let [z (t/ifft (assoc (vec (repeat n [0.0 0.0])) k [1.0 0.0]) {:kind :complex})]
    [["Re" (map-indexed (fn [i v] [i (* n (v 0))]) z)] ["Im" (map-indexed (fn [i v] [i (* n (v 1))]) z)]]))

(charts/arrange (for [k [0 1 2 3]] (charts/series (dft-basis k 16) {:title (str "k = " k) :x "n" :y "" :width 500 :height 250}))
                {:columns 2 :height 500 :title "DFT basis functions, N = 16: real and imaginary parts"})

;; The phase tells the sine from the cosine. $X_5$ is purely imaginary, $-32i$ (a sine), $X_{12}$ is real, $16$ (a
;; cosine). The other parts are not exactly 0: they are rounding errors of about $10^{-14}$, small against the
;; magnitude 32:

[(spectrum 5) (spectrum 12)]

;; The metadata keeps what `ifft` needs: the kind of the spectrum, the length and the normalization:

(meta spectrum)

;; A one-sided spectrum fits two lengths: $N = 4$ and $N = 5$ both have 3 coefficients. Without the metadata `ifft`
;; needs `:n`, and another `:n` gives another signal:

(t/ifft [[10 0] [-2 2] [-2 0]] {:kind :real :n 5})

;; A double-sided spectrum of a real signal has the conjugate pairs; its metadata has `:real? true`, so `ifft` returns
;; doubles:

(t/ifft (t/fft [1 2 3 4] {:spectrum :double-sided}))

;; A complex signal gives a full spectrum and `ifft` returns complex numbers. Complex numbers can be given as
;; `Vec2`, `[re im]` pairs and other forms of `fastmath.complex/ensure-complex`; a flat `[re im]` is a real signal of
;; two samples, one complex sample is written `[[re im]]`:

(t/fft [[1 0] [0 1] [-1 0] [0 -1]])

(t/fft [[1 2]])

;; `ensure-complex-vec-with-meta` converts the coefficients and keeps the metadata, so coefficients edited as pairs
;; still invert. It is the conversion `ifft` and the spectra of `fastmath.signal` use:

(def as-pairs (with-meta (mapv (fn [z] [(z 0) (z 1)]) (t/fft [1 2 3 4])) (meta (t/fft [1 2 3 4]))))

(t/ifft (t/ensure-complex-vec-with-meta as-pairs))

;; Invalid input throws `ex-info`: an empty signal, a number inside a complex signal, a one-sided spectrum without
;; `:n`:

(try (t/fft []) (catch clojure.lang.ExceptionInfo e [(ex-message e) (ex-data e)]))

(try (t/fft [[1 0] 2]) (catch clojure.lang.ExceptionInfo e [(ex-message e) (ex-data e)]))

(try (t/ifft [[10 0] [-2 2] [-2 0]] {:kind :real}) (catch clojure.lang.ExceptionInfo e (ex-message e)))

;; ## Frequency order

(book/defined-functions "Frequency order" '[fftshift ifftshift])

;; In a double-sided spectrum the coefficient $X_k$ for $k > N/2$ stands for the negative frequency $k - N$. `fftshift`
;; rotates the spectrum so that it runs from the most negative frequency through 0 to the most positive one, as
;; `numpy.fft.fftshift`; `ifftshift` undoes it. Both work on any sequence: shift the frequencies of
;; `fastmath.signal/fft-frequencies` with `{:negative? true}` the same way to label the shifted spectrum.
;;
;; The calls:
;;
;; * `(fftshift xs)` - `xs` rotated right by $\lfloor N/2 \rfloor$; returns a vector.
;; * `(ifftshift xs)` - `xs` rotated left by $\lfloor N/2 \rfloor$; returns a vector.

(book/parameters [{:name "`xs`" :meaning "a spectrum, frequencies or any sequence" :values "any sequence; empty gives `[]`"}])

(book/examples
 (t/fftshift [0 1 2 3 4 5])
 (t/fftshift [0 1 2 3 4])
 (t/ifftshift [3 4 0 1 2])
 (s/fft-frequencies 6.0 6 {:negative? true}))

;; The double-sided spectrum of 6 samples and its frequencies (sample rate 6), shifted together. The zero frequency, the
;; sum 21 of the samples, moves to index 3:

(def six [1 2 3 4 5 6])

(mapv vector
      (t/fftshift (s/fft-frequencies 6.0 6 {:negative? true}))
      (t/fftshift (t/fft six {:spectrum :double-sided})))

;; The result has no metadata, so it is not an input of `ifft`: shift it back with `ifftshift` and pass the kind:

(t/ifft (t/ifftshift (t/fftshift (t/fft six {:spectrum :double-sided}))) {:kind :complex :real? true})

;; `1.9999999999999996` is 2 up to the rounding of the transforms.

;; ## Cosine and sine transforms

(book/defined-functions "Cosine and sine transforms" '[dct idct dst idst])

;; The discrete cosine transform (DCT) uses cosines only and gives real coefficients for a real signal. It treats the
;; signal as extended symmetrically at its ends, not periodically like the DFT, so a signal with different values at its
;; ends has no jump at the boundary: most of its energy goes into the first few coefficients. JPEG, MP3 and video codecs
;; compress with it. The discrete sine transform (DST) uses sines and suits signals which are 0 beyond their ends.
;;
;; The three types differ in where the symmetry sits. Type II, the default ("the DCT"):
;;
;; $$X_k = 2 s_k \sum_{n=0}^{N-1} x_n \cos\frac{\pi k (2n + 1)}{2N}$$
;;
;; Type I ($N \ge 2$) and type III (the inverse of type II):
;;
;; $$X_k = s_k \left(x_0 + (-1)^k x_{N-1} + 2\sum_{n=1}^{N-2} x_n \cos\frac{\pi k n}{N-1}\right)$$
;;
;; $$X_k = s_k \left(x_0 + 2\sum_{n=1}^{N-1} x_n \cos\frac{\pi (2k + 1) n}{2N}\right)$$
;;
;; The sine transforms of types I-III replace the cosines by the sines with the same arguments shifted by one:
;;
;; $$X_k = 2 s_k \sum_{n=0}^{N-1} x_n \sin\frac{\pi (k + 1)(2n + 1)}{2N} \qquad \text{(type II)}$$
;;
;; The scale $s_k$ depends on `:norm` as in `scipy.fft`: `:backward` gives $s_k = 1$, `:forward` divides by the
;; normalization length $M$ ($2N$ for types II and III, $2(N-1)$ for DCT-I, $2(N+1)$ for DST-I) and `:ortho` makes the
;; transform orthonormal (extra factors for $k = 0$, or for the first and last sample in type I). The results equal
;; `scipy.fft.dct` and `dst` with the same `type` and `norm`. Unlike scipy, the default `:norm` is `:ortho`.
;;
;; The calls:
;;
;; * `(dct xs)`, `(dct xs options)` - the DCT of `xs`; returns a vector of doubles with metadata.
;; * `(idct xs)`, `(idct xs options)` - the inverse DCT, type and norm from the metadata or `options`; returns a vector of doubles.
;; * `(dst xs)`, `(dst xs options)` - the DST of `xs`; returns a vector of doubles with metadata.
;; * `(idst xs)`, `(idst xs options)` - the inverse DST; returns a vector of doubles.

(book/parameters [{:name "`xs`" :meaning "the signal or the coefficients" :values "numbers, not empty; at least 2 for `:DCT-I`"}
                  {:name "`:method`" :meaning "the type"
                   :values "`:DCT-I`, `:DCT-II` (default), `:DCT-III` for `dct`, `idct`; `:DST-I`, `:DST-II` (default), `:DST-III` for `dst`, `idst`"}
                  {:name "`:norm`" :meaning "the scale $s_k$"
                   :values "`:ortho` (default, orthonormal), `:backward` (not scaled), `:forward` (divided by $M$)"}])

(book/examples
 (t/dct [1 2 3 4])
 (t/dct [1 2 3 4] {:method :DCT-I})
 (t/dct [1 2 3 4] {:norm :backward})
 (t/idct (t/dct [1 2 3 4]))
 (t/dst [1 2 3 4])
 (t/idst (t/dst [1 2 3 4] {:method :DST-III})))

;; The metadata holds the type and the norm, so `idct` and `idst` invert any variant without options:

(meta (t/dct [1 2 3 4] {:method :DCT-I :norm :forward}))

(t/idct (t/dct [1 2 3 4] {:method :DCT-I :norm :forward}))

;; Without metadata the inverse assumes type II and `:ortho`. Another type gives another signal:

(t/idct [5.0 -2.23 0.0 -0.16])

(t/idct [5.0 -2.23 0.0 -0.16] {:method :DCT-I})

;; The basis functions of the type II transforms, the inverse transforms of unit coefficients (`basis-series`):
;; half-integer numbers of cycles, cosines symmetric at the ends, sines vanishing beyond them:

(defn basis-series
  "The basis functions `ks` of the inverse transform `inverse` over `n` samples, as `[label points]` series."
  [inverse ks n]
  (for [k ks] [(str "k = " k) (map-indexed vector (inverse (assoc (vec (repeat n 0.0)) k 1.0)))]))

(charts/arrange [(charts/series (basis-series t/idct [0 1 2 3] 16) {:title "DCT-II basis" :x "n" :y "" :width 500})
                 (charts/series (basis-series t/idst [0 1 2 3] 16) {:title "DST-II basis" :x "n" :y "" :width 500})]
                {:title "Cosine and sine basis functions, N = 16 (orthonormal)"})

;; The energy compaction of the DCT. A ramp from 0 to 1 over 64 samples has very different ends: its DFT treats it as a
;; saw with a jump, its DCT as a triangle without one. The DCT puts almost all the energy into a few coefficients, the
;; DFT spreads it:

(def ramp (mapv (fn [n] (/ n 63.0)) (range 64)))

(charts/arrange [(charts/stems ramp {:title "The signal: a ramp" :x "n" :y "x_n" :width 330})
                 (charts/stems (take 16 (t/dct ramp)) {:title "DCT-II, first 16" :x "k" :y "X_k" :width 330})
                 (charts/stems (take 16 (map cplx/abs (t/fft ramp {:norm :ortho}))) {:title "|DFT| (ortho), first 16" :x "k" :y "|X_k|" :width 330})]
                {:title "The DCT concentrates the energy of a non-periodic signal"})

;; The DST of the same ramp: the sine basis vanishes beyond the ends, so the jump of the ramp at its end (from 1 to 0)
;; spreads its coefficients like the DFT's:

(charts/stems (take 16 (t/dst ramp)) {:title "DST-II of the ramp, first 16" :x "k" :y "X_k"})

;; ## Hartley transform

(book/defined-functions "Hartley transform" '[dht idht])

;; The discrete Hartley transform (DHT) is a real transform of a real signal with the same information as the DFT. Its
;; kernel is $\operatorname{cas} x = \cos x + \sin x$:
;;
;; $$H_k = s \sum_{n=0}^{N-1} x_n \left(\cos\frac{2\pi k n}{N} + \sin\frac{2\pi k n}{N}\right)$$
;;
;; It is its own inverse up to the scale: applying it twice gives $N x$. The DFT follows from it,
;; $\operatorname{Re} X_k = (H_k + H_{N-k})/2$ and $\operatorname{Im} X_k = -(H_k - H_{N-k})/2$, so $H_k =
;; \operatorname{Re} X_k - \operatorname{Im} X_k$. `:norm` has the meaning of the DFT.
;;
;; The calls:
;;
;; * `(dht xs)`, `(dht xs options)` - the DHT of `xs`; returns a vector of doubles with metadata.
;; * `(idht xs)`, `(idht xs options)` - the inverse DHT, the norm from the metadata or `options`; returns a vector of doubles.

(book/parameters [{:name "`xs`" :meaning "the signal or the coefficients" :values "numbers, not empty"}
                  {:name "`:norm`" :meaning "the scale $s$" :values "`:backward` (default, $s = 1$, the inverse divides by $N$), `:ortho`, `:forward`"}])

(book/examples
 (t/dht [1 2 3 4])
 (t/idht (t/dht [1 2 3 4]))
 (t/dht [1 2 3 4] {:norm :ortho}))

;; The DHT equals $\operatorname{Re} X_k - \operatorname{Im} X_k$ of the double-sided DFT:

(mapv (fn [z] (- (z 0) (z 1))) (t/fft [1 2 3 4] {:spectrum :double-sided}))

;; With `:ortho` the transform is its own inverse:

(t/dht (t/dht [1 2 3 4] {:norm :ortho}) {:norm :ortho})

;; The basis functions $\operatorname{cas}(2\pi k n/N)$, a cosine shifted by an eighth of a period, and the DHT of the
;; two tones: real coefficients, the sine of 5 cycles at $k = 5$ and $k = 59$ with opposite signs, the cosine of 12 cycles
;; at $k = 12$ and $k = 52$ with equal ones:

(charts/arrange [(charts/series (basis-series t/idht [0 1 2 3] 16) {:title "DHT basis (cas), N = 16" :x "n" :y "" :width 500})
                 (charts/stems (t/dht two-tones) {:title "DHT of the two tones" :x "k" :y "H_k" :width 500})]
                {:title "Hartley transform"})

;; ## Walsh-Hadamard transform

(book/defined-functions "Walsh-Hadamard transform" '[hadamard ihadamard])

;; The Walsh-Hadamard transform writes the signal in a basis of square waves of values $\pm 1$. It needs only additions
;; and subtractions, so it is fast and exact for integers; use it for binary or step-like data, in coding and in
;; spectroscopy. The length must be a power of two, $N = 2^m$. The matrix of the transform is built by the Sylvester
;; recursion (natural order):
;;
;; $$H_1 = \begin{pmatrix} 1 \end{pmatrix}, \qquad H_{2n} = \begin{pmatrix} H_n & H_n \\ H_n & -H_n \end{pmatrix}$$
;;
;; The transform is $X = H_N x$, not scaled; since $H_N H_N = N I$, the inverse is $x = H_N X / N$.
;;
;; The calls:
;;
;; * `(hadamard xs)` - the Walsh-Hadamard transform; returns a vector of doubles.
;; * `(ihadamard xs)` - the inverse, the transform divided by $N$; returns a vector of doubles.

(book/parameters [{:name "`xs`" :meaning "the signal or the coefficients" :values "numbers, the length a power of two"}])

(book/examples
 (t/hadamard [1 2 3 4])
 (t/ihadamard (t/hadamard [1 2 3 4]))
 (t/hadamard [1 1 1 1 0 0 0 0]))

;; Another length throws:

(try (t/hadamard [1 2 3]) (catch clojure.lang.ExceptionInfo e [(ex-message e) (ex-data e)]))

;; The rows of $H_8$ are the basis functions, the transforms of the unit impulses:

(charts/arrange (for [k (range 8)]
                  (charts/stems (t/hadamard (assoc (vec (repeat 8 0)) k 1)) {:title (str "row " k) :x "n" :y "" :width 500 :height 200}))
                {:columns 2 :height 800 :title "Rows of the Walsh-Hadamard matrix H_8 (natural order)"})

;; ## Transform objects

(book/defined-functions "Transform objects" '[transformer forward-1d reverse-1d forward-2d reverse-2d])

;; The functions above return vectors and keep metadata. Transform objects work on `double` arrays in the raw layout of
;; the underlying library (JTransforms, Apache Commons Math) and also transform 2d data (a sequence of rows). Use them
;; when the raw layout is needed or for 2d transforms.
;;
;; The calls:
;;
;; * `(transformer family variant)` - a transform object; returns the object.
;; * `(forward-1d t xs)`, `(forward-1d t xs options)` - the forward transform; returns a `double` array.
;; * `(reverse-1d t xs)`, `(reverse-1d t xs options)` - the inverse transform; returns a `double` array.
;; * `(forward-2d t xss)`, `(forward-2d t xss options)` - the forward 2d transform of rows; returns an array of `double` arrays.
;; * `(reverse-2d t xss)`, `(reverse-2d t xss options)` - the inverse 2d transform; returns an array of `double` arrays.

(book/parameters [{:name "`family`, `variant`" :meaning "the transform"
                   :values "`:real` with `:fft` (packed layout), `:dct` (DCT-II forward, DCT-III reverse), `:dst`, `:dht`, `:sine`, `:cosine` (DST-I, DCT-I), `:hadamard`; `:complex` with `:fft` (interleaved data), `:fftr` / `:rfft` (full spectrum of real data); `:sine`, `:cosine` with `:standard` or `:orthogonal`; `:dwt`, `:wpt` with a wavelet name (see [Discrete wavelets](transform.wavelets.html))"}
                  {:name "`t`" :meaning "a transform object" :values "a result of `transformer`"}
                  {:name "`xs`, `xss`" :meaning "the data" :values "numbers (1d) or rows of numbers (2d, more than one row and column); sizes required by the family below"}
                  {:name "`:scale?`" :meaning "for JTransforms objects: scaling of the reverse transform"
                   :values "`true` (default) - the reverse FFT and DHT divided by $N$, DCT and DST orthonormal; `false` - the raw JTransforms scaling"}
                  {:name "`:normalization`" :meaning "for `:real` `:sine`, `:cosine`"
                   :values "`:orthogonal` (default) or `:standard`"}
                  {:name "`:level`, `:mode`, `:n`" :meaning "for `:dwt`, `:wpt`: as in `dwt`" :values "the reverse transform needs the signal length `:n`"}])

(book/examples
 (seq (t/forward-1d (t/transformer :real :fft) [1 2 3 4]))
 (seq (t/forward-1d (t/transformer :complex :fftr) [1 2 3 4]))
 (seq (t/reverse-1d (t/transformer :real :fft) (t/forward-1d (t/transformer :real :fft) [1 2 3 4])))
 (seq (t/forward-1d (t/transformer :real :hadamard) [1 2 3 4]))
 (seq (t/reverse-1d (t/transformer :real :fft) [10 -2 -2 2] {:scale? false}))
 (seq (t/forward-1d (t/transformer :real :cosine) [1 2 3 4 5]))
 (seq (t/forward-1d (t/transformer :real :cosine) [1 2 3 4 5] {:normalization :standard}))
 (seq (t/forward-1d (t/transformer :dwt "haar") [1 2 3 4 5 6 7 8] {:level 1}))
 (seq (t/reverse-1d (t/transformer :dwt "haar") [7.0 -1.0 -2.0 2.5] {:level 2 :n 4})))

;; The packed layout of the real FFT keeps the $N$ independent numbers of the one-sided spectrum in an array of $N$
;; doubles. For $N = 4$ the array is $[\operatorname{Re} X_0, \operatorname{Re} X_2, \operatorname{Re} X_1,
;; \operatorname{Im} X_1]$: the real values at the zero and the Nyquist frequency first, then the pairs. For odd $N$
;; there is no Nyquist value; the second element is the imaginary part of the last pair, whose real part ends the array.
;; For $N = 5$: $[\operatorname{Re} X_0, \operatorname{Im} X_2, \operatorname{Re} X_1, \operatorname{Im} X_1,
;; \operatorname{Re} X_2]$, compare with `fft`:

(seq (t/forward-1d (t/transformer :real :fft) [1 2 3 4 5]))

(t/fft [1 2 3 4 5])

;; The 2d DCT of a $2 \times 2$ block, orthonormal by default and raw with `:scale? false`:

(map seq (t/forward-2d (t/transformer :real :dct) [[1 2] [3 4]]))

(map seq (t/forward-2d (t/transformer :real :dct) [[1 2] [3 4]] {:scale? false}))

;; The orthonormal $X_{00} = 4.999999999999999$ is the exact 5 up to rounding. The raw values differ from the
;; orthonormal ones by a factor per coefficient, here 2 and $\sqrt{2}$.

;; An unknown family throws `ex-info`:

(try (t/transformer :real :wavelet) (catch clojure.lang.ExceptionInfo e (ex-message e)))

;; ## Comparison

;; Which basis compresses a smooth, non-periodic signal best? Each transform keeps the 8 largest of its 64 numbers and
;; sets the rest to 0; the inverse gives the approximation. A complex DFT coefficient counts as two numbers, so the DFT
;; keeps its 4 largest coefficients of the one-sided spectrum.

(def smooth (mapv (fn [n] (let [x (/ n 63.0)] (+ x (* 0.3 (m/sin (* 7.0 x))) (m/exp (- (m/sq (/ (- x 0.6) 0.1))))))) (range 64)))

(defn keep-largest
  "`coeffs` with all but the `k` largest by `magnitude` set to `zero`, the metadata kept."
  [coeffs k magnitude zero]
  (let [limit (nth (sort > (map magnitude coeffs)) (dec k))]
    (with-meta (mapv (fn [c] (if (>= (magnitude c) limit) c zero)) coeffs) (meta coeffs))))

(def approximations
  [["DFT" (t/ifft (keep-largest (t/fft smooth) 4 cplx/abs cplx/ZERO))]
   ["DCT-II" (t/idct (keep-largest (t/dct smooth) 8 abs 0.0))]
   ["DHT" (t/idht (keep-largest (t/dht smooth) 8 abs 0.0))]
   ["Walsh-Hadamard" (t/ihadamard (keep-largest (t/hadamard smooth) 8 abs 0.0))]])

;; `keep-largest` zeroes the small coefficients and keeps the metadata for the inverse. The approximations over the
;; signal, one facet per transform:

(charts/series-panels (for [[label approx] approximations]
                        [label [["signal" (map-indexed vector smooth)] ["approximation" (map-indexed vector approx)]]])
                      {:columns 2 :markers? false :title "8 of 64 numbers kept" :x "n" :y "x_n"})

;; The DCT follows the signal closely; the DFT and the DHT ring near the ends, where the periodic extension jumps; the
;; Walsh-Hadamard basis gives steps. The errors:

(charts/error-dots (for [[label approx] approximations
                         :let [d (map - approx smooth)]]
                     [label {"RMS" (m/sqrt (/ (reduce + (map m/sq d)) 64.0)) "max" (reduce max (map abs d))}])
                   {:title "Approximation error, 8 of 64 numbers kept"})

;; ## Use cases

;; #### The frequency of a periodic signal

;; Find the main frequency of a sampled signal:
;;
;; 1. Compute the one-sided spectrum with `fft`.
;; 2. Take the index of the largest magnitude, skipping $X_0$ (the mean).
;; 3. Convert the index to Hz with the frequencies of `fastmath.signal/rfft-frequencies`.
;;
;; A tone of 440 Hz with noise, 4096 samples at 8000 Hz (a seeded generator):

(def fs 8000.0)

(def rng (r/rng :mersenne 1))

(def tone (mapv (fn [n] (+ (m/sin (* m/TWO_PI 440.0 (/ n fs))) (r/grandom rng 0.0 0.5))) (range 4096)))

;; The first 20 ms of the signal: the tone is barely visible in the noise:

(charts/series [["tone with noise" (map-indexed (fn [i x] [(/ i fs) x]) (take 160 tone))]]
               {:markers? false :title "A 440 Hz tone with noise, first 20 ms" :x "time (s)" :y "x"})

;; The spectrum:

(def tone-spectrum (t/fft tone))

;; The index of the largest magnitude:

(def peak (apply max-key (fn [k] (cplx/abs (tone-spectrum k))) (range 1 (count tone-spectrum))))

;; Its frequency:

((s/rfft-frequencies fs 4096) peak)

;; The bins are $f_s/N \approx 1.95$ Hz apart, so the answer is the bin nearest to 440 Hz. A longer signal gives finer
;; bins.

;; #### A low-pass filter

;; Remove the high frequencies of a signal:
;;
;; 1. Compute the one-sided spectrum.
;; 2. Set the coefficients above the cutoff to 0, keep the metadata.
;; 3. Invert.
;;
;; The two tones of the first section plus a fast tone of 28 cycles:

(def three-tones (mapv + two-tones (map (fn [n] (* 0.4 (m/sin (* m/TWO_PI 28 (/ n N))))) (range N))))

(def low-passed (let [X (t/fft three-tones)]
                  (t/ifft (with-meta (vec (map-indexed (fn [k z] (if (> k 20) cplx/ZERO z)) X)) (meta X)))))

(charts/overlay [["three tones" three-tones] ["low-passed, k ≤ 20" low-passed]]
                {:title "Low-pass by zeroing the coefficients above 20" :x "n" :y "x_n"})

;; The fast tone is gone. The result equals the two tones of the first section up to rounding:

(reduce max (map (fn [a b] (abs (- a b))) low-passed two-tones))

;; Zeroing coefficients is exact here because every tone has a whole number of cycles in the signal. Other signals leak
;; into all coefficients and the sharp cut rings; the filters of `fastmath.signal` (FIR, IIR) avoid that.

;; ## Reference

(reference/reference)
