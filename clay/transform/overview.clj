^:kindly/hide-code
(ns transform.overview
  (:require [fastmath.transform :as t]
            [fastmath.transform.wavelets :as wv]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.transform 'fastmath.transform.wavelets)

;; # Transforms {.unnumbered}

;; `fastmath.transform` turns a signal, a sequence of numbers, into coefficients of another basis and back: sines and
;; cosines (Fourier, cosine, sine, Hartley), square waves (Walsh-Hadamard) and wavelets. Use the coefficients to see the
;; frequencies of a signal, to compress it, to filter or denoise it, and to find where in time a frequency appears.
;; `fastmath.transform.wavelets` holds the wavelets themselves. This page chooses a transform for a task and states the
;; conventions shared by all of them. The pages of this part:
;;
;; * [Fourier and related transforms](transform.fourier.html): `fft`, `dct`, `dst`, `dht`, `hadamard`, their
;;   inverses and normalizations, `fftshift`, and the transform objects with raw layouts.
;; * [Discrete wavelets](transform.wavelets.html): the wavelet filter banks, boundary modes, the discrete wavelet
;;   transform, wavelet packets and the multiresolution analysis.
;; * [Continuous wavelets](transform.cwt.html): the continuous wavelets, the continuous wavelet transform, scales and
;;   frequencies, the cone of influence.
;;
;; This page holds the namespace descriptions in its Reference.

(require '[fastmath.transform :as t]
         '[fastmath.transform.wavelets :as wv])

;; ## Choosing a transform

;; The question about the signal decides the transform:
;;
;; * **Which frequencies, over the whole signal?** `fft` ([Fourier](transform.fourier.html#fourier-transform)): complex
;;   coefficients, amplitude and phase of each frequency.
;; * **Which frequencies, real coefficients, energy in few of them?** `dct` ([cosine and sine
;;   transforms](transform.fourier.html#cosine-and-sine-transforms)): the basis of JPEG and MP3 compression; `dst` for
;;   signals which vanish at the ends; `dht` ([Hartley](transform.fourier.html#hartley-transform)) for a real transform
;;   with the information of the Fourier one.
;; * **Steps and binary patterns?** `hadamard` ([Walsh-Hadamard](transform.fourier.html#walsh-hadamard-transform)):
;;   square waves, only additions.
;; * **Which frequencies, and where?** The discrete wavelet transform `dwt` ([Discrete
;;   wavelets](transform.wavelets.html#discrete-wavelet-transform)): coefficients by scale (octaves) and position, about
;;   as many as samples (exactly as many with `:periodization`), an exact inverse. Use it for denoising and compression.
;; * **Which frequencies, where, at a fine frequency resolution?** The continuous wavelet transform `cwt` ([Continuous
;;   wavelets](transform.cwt.html#continuous-wavelet-transform)): a scalogram, many scales per octave, no inverse.
;;
;; Spectra of signals in physical units (Hz, power, dB), periodograms and the short-time Fourier transform are built on
;; `fft` in `fastmath.signal`.

;; ## Conventions

;; Every transform follows the same conventions:
;;
;; * The input is a sequence of numbers (or a `double` array). `fft` also takes a sequence of complex numbers.
;; * The result is a vector: of doubles, of complex numbers (`Vec2`), or of bands for the wavelet transforms.
;; * The result carries metadata under a key of the transform (`:fastmath.transform/fft`, `.../dwt`, ...) with what its
;;   inverse needs: the signal length, the normalization, the wavelet, the boundary mode. The inverse reads it, so
;;   `(ifft (fft xs))` and `(idwt (dwt xs "db4"))` need no options. Options passed to an inverse override the metadata.
;; * Fourier, cosine, sine and Hartley transforms take `:norm` with the meaning of `scipy.fft`: `:backward` (the
;;   forward transform not scaled, the inverse by $1/N$), `:ortho` (both by $1/\sqrt{N}$) or `:forward` (the forward by
;;   $1/N$).
;; * The wavelet transforms follow PyWavelets: the same filters, boundary modes and band lengths.
;; * Invalid input (an empty signal, an unknown option value) throws `ex-info` with the offending value in its data.

;; A round trip through the Fourier transform. The spectrum keeps the length of the signal in its metadata:

(def signal [1.0 2.0 0.5 -1.0 3.0])

(t/fft signal)

(meta (t/fft signal))

(t/ifft (t/fft signal))

;; The same through the discrete wavelet transform, the metadata names the wavelet and the mode:

(meta (t/dwt signal "haar"))

(t/idwt (t/dwt signal "haar"))

;; Values like `2.0000000000000004` above differ from the input by the rounding of the transform, about $10^{-16}$
;; relative.

;; ## Reference

(reference/reference)
