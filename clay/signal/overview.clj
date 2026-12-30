^:kindly/hide-code
(ns signal.overview
  (:require [fastmath.signal :as s]
            [fastmath.transform :as t]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.signal 'fastmath.signal.waveform 'fastmath.signal.chirp 'fastmath.signal.test-signals
               'fastmath.signal.fir 'fastmath.signal.iir 'fastmath.signal.biquad 'fastmath.signal.pad
               'fastmath.signal.denoise)

;; # Signal {.unnumbered}

;; `fastmath.signal` generates, analyses and changes signals: sequences of numbers sampled at equal time steps. Use it to
;; synthesize test sounds and waveforms, to read the frequencies of a measurement, to filter noise or hum, to smooth a
;; series, to process audio with effects and to denoise with wavelets. Its sub-namespaces hold the building blocks:
;; oscillators (`fastmath.signal.waveform`, `.chirp`), test signals (`.test-signals`), filter design (`.fir`, `.iir`,
;; `.biquad`), padding (`.pad`) and wavelet shrinkage (`.denoise`). This page chooses a tool for a task, states the
;; conventions of all signal functions and covers:
;;
;; * **Sample rate and frequencies**: `fft-frequencies` and `rfft-frequencies`, the frequency of each spectrum bin.
;; * **Decibels**: `db->linear` and `linear->db`.
;; * **Signal files**: `save-signal` and `load-signal`, raw 16-bit samples.
;; * **Use cases**: the frequency of the strongest component and the round trip through a file.
;;
;; The pages of this part:
;;
;; * [Generation](signal.generation.html): oscillators, sums of waveforms, chirps and the Donoho-Johnstone test signals,
;;   with audio.
;; * [PolyBLEP waves](signal.polyblep.html): 46 quasi band-limited waves for audio synthesis, with audio.
;; * [Spectral analysis](signal.spectral.html): spectra, periodograms, the short-time Fourier transform, the analytic
;;   signal and resampling.
;; * [Filters](signal.filters.html): convolution and correlation, FIR and IIR design, biquads, frequency responses and
;;   smoothing.
;; * [Effects](signal.effects.html): stateful audio effects (filters, distortion, echo, flanger) and their chains, with
;;   audio.
;; * [Padding and denoising](signal.padding.html): boundary extension of a signal and wavelet shrinkage.
;;
;; The transforms behind the spectra and the wavelets are in the [Transforms](transform.overview.html) part. This page
;; holds the namespace descriptions in its Reference.

(require '[fastmath.signal :as s])

;; ## Choosing a tool

;; The task decides the function:
;;
;; * **Make a test signal or a sound.** `waveform`, `chirp`, `add-waveforms`, `sample-waveform` and the test signals
;;   ([Generation](signal.generation.html)); `polyblep-*` for audio without aliasing ([PolyBLEP
;;   waves](signal.polyblep.html)).
;; * **Which frequencies, how strong?** `spectrum` for a short clean signal, `periodogram` for a long noisy one
;;   ([Spectral analysis](signal.spectral.html#spectrum)).
;; * **How do the frequencies change in time?** `stft`, the spectrogram ([Spectral
;;   analysis](signal.spectral.html#short-time-fourier-transform)), or the continuous wavelet transform
;;   ([Continuous wavelets](transform.cwt.html)).
;; * **Envelope and instantaneous frequency of one component.** `amplitude-envelope`, `instantaneous-frequency`
;;   ([Spectral analysis](signal.spectral.html#analytic-signal)).
;; * **Remove a frequency band.** Design a filter in `fastmath.signal.fir` or `.iir` and apply it with `filter-signal`,
;;   `filter-filter-signal` or `lfilter` ([Filters](signal.filters.html)).
;; * **Smooth a series.** `savgol-filter`, `moving-average-filter`, `kernel-smoothing-filter`
;;   ([Filters](signal.filters.html#smoothing)).
;; * **Process audio sample by sample.** `effect`, `compose-effects`, `apply-effects` ([Effects](signal.effects.html)).
;; * **Remove noise, keep jumps.** `denoise` with a wavelet ([Padding and denoising](signal.padding.html#denoising)).
;; * **Extend a signal at its ends.** `pad` ([Padding and denoising](signal.padding.html#padding)).

;; ## Conventions

;; Every signal function follows the same conventions:
;;
;; * A signal is a sequence of numbers or a `double` array. The sample $i$ is taken at the time $t_i = i / f_s$, where
;;   $f_s$ is the sample rate.
;; * Frequencies are in the units of the sample rate option (`:fs`, also `:rate` for effects): in Hz with $f_s$ in Hz,
;;   in cycles per sample with the default $f_s = 1$. The highest representable frequency is the Nyquist frequency
;;   $f_s/2$.
;; * Results are vectors of doubles (or of complex numbers, `Vec2`), analyses return maps (`:spectrum`, `:freqs`, ...).
;;   The exceptions: `apply-effects` returns a sequence, `apply-effects-raw`, `pad` and `load-signal` return `double`
;;   arrays, the `polyblep-*` waves are infinite lazy sequences.
;; * Oscillators (`waveform`, `chirp`, test signals) are functions of time in seconds, sampled with `sample-waveform`.
;; * Amplitudes in decibels are $20 \log_{10}$ of the ratio, powers $10 \log_{10}$.
;; * One-sided magnitude and amplitude spectra are doubled on the bins standing for two frequencies, so the peak of a sine
;;   reads its amplitude (`scipy.signal` does not double magnitudes).
;; * IIR filters (`fastmath.signal.iir`) are mutable and keep their state between calls; effects are immutable values
;;   with a state.
;; * Invalid input (an empty signal, an unknown option value) throws `ex-info` with the offending value in its data.
;;
;; A sine of amplitude 0.8 at 50 Hz, one second sampled at 1000 Hz, and its amplitude spectrum: the bin at 50 Hz reads
;; the amplitude.

(def sine-50 (s/sample-waveform (s/waveform :sine {:f 50 :amplitude 0.8}) 1000.0 1.0))

(def sine-50-spectrum (s/spectrum sine-50 {:fs 1000.0}))

(apply max-key second (map vector (:freqs sine-50-spectrum) (:spectrum sine-50-spectrum)))

;; The peak is 0.8 up to the rounding of the transform, about $10^{-16}$.

;; ## Sample rate and frequencies

(book/defined-functions "Sample rate and frequencies" '[fft-frequencies rfft-frequencies])

;; A spectrum is a vector of values per bin; these functions give the frequency of each bin, the x axis of every
;; spectrum chart. The discrete Fourier transform of $N$ samples at the sample rate $f_s$ has $N$ bins at the
;; frequencies
;;
;; $$f_k = \frac{k f_s}{N}, \qquad k = 0, \dots, N-1$$
;;
;; The bins above $N/2$ stand for the negative frequencies
;;
;; $$f_k = \frac{(k - N) f_s}{N}$$
;;
;; A real signal has a symmetric spectrum, so the one-sided spectrum of the bins $k = 0, \dots, \lfloor N/2 \rfloor$
;; holds all of its information (the default of `fastmath.transform/fft` and `spectrum`).
;;
;; The calls:
;;
;; * `(fft-frequencies fs N)` - the frequencies of all $N$ bins, from 0 up to $f_s - f_s/N$; returns a vector of doubles.
;; * `(fft-frequencies fs N options)` - the same, with `:negative?` the frequencies of the upper bins negative, as
;;   `numpy.fft.fftfreq`; returns a vector of doubles.
;; * `(rfft-frequencies fs N)` - the frequencies of the one-sided spectrum, $\lfloor N/2 \rfloor + 1$ values, as
;;   `numpy.fft.rfftfreq`; returns a vector of doubles.

(book/parameters [{:name "`fs`" :meaning "the sample rate $f_s$" :values "a positive number"}
                  {:name "`N`" :meaning "the number of samples of the signal" :values "`fft-frequencies`: a non-negative integer (0 gives an empty vector); `rfft-frequencies`: at least 1"}
                  {:name "`:negative?`" :meaning "the frequencies of the bins from $\\lceil N/2 \\rceil$ on" :values "`false` (default) - $k f_s/N$, up to $f_s - f_s/N$; `true` - negative, $(k - N) f_s / N$"}])

;; Eight samples at 8 Hz: one bin per Hz. Without `:negative?` the upper bins read 4 to 7 Hz, with it -4 to -1 Hz; the
;; one-sided spectrum has the five bins from 0 to the Nyquist frequency 4 Hz:

(s/fft-frequencies 8.0 8)

(s/fft-frequencies 8.0 8 {:negative? true})

(s/rfft-frequencies 8.0 8)

;; An odd number of samples has no bin at the Nyquist frequency, the last one-sided bin lies below it:

(s/rfft-frequencies 8.0 7)

;; `fastmath.transform/fftshift` ([Fourier](transform.fourier.html#frequency-order)) puts the negative frequencies
;; first, so a double-sided spectrum reads from $-f_s/2$ to $f_s/2$. A cosine of 3 Hz at 16 Hz has two peaks of half
;; its amplitude, at -3 and 3 Hz:

(def cosine-3 (s/sample-waveform (s/waveform :sine {:f 3 :phase 0.25}) 16.0 1.0))

(def cosine-3-double-sided
  {:freqs (t/fftshift (s/fft-frequencies 16.0 16 {:negative? true}))
   :amplitudes (t/fftshift (:spectrum (s/spectrum cosine-3 {:fs 16.0 :spectrum :double-sided})))})

(charts/stems (:amplitudes cosine-3-double-sided)
              {:xs (:freqs cosine-3-double-sided) :title "Double-sided amplitude spectrum of a 3 Hz cosine (fs = 16 Hz)"
               :x "frequency (Hz)" :y "amplitude"})

(book/examples
 (s/fft-frequencies 4.0 4)
 (s/fft-frequencies 4.0 4 {:negative? true})
 (s/rfft-frequencies 4.0 4)
 (s/rfft-frequencies 4.0 5))

;; ## Decibels

(book/defined-functions "Decibels" '[db->linear linear->db])

;; A decibel scale shows ratios spanning many orders of magnitude, the gain of a filter or the dynamic range of a
;; spectrum, as differences. For amplitudes (voltages, sample values) the ratio $r$ is
;;
;; $$L = 20 \log_{10} r \text{ dB}, \qquad r = 10^{L/20}$$
;;
;; For powers (squared amplitudes) the factor is 10 instead of 20, so both give the same level in dB. 6 dB is about a
;; doubling of the amplitude, -20 dB a tenth.
;;
;; The calls:
;;
;; * `(db->linear x)` - the amplitude ratio $10^{x/20}$ of $x$ dB; returns a double.
;; * `(linear->db x)` - the level $20 \log_{10} x$ of the amplitude ratio $x$; returns a double.

(book/parameters [{:name "`x`" :meaning "a level in dB (`db->linear`) or an amplitude ratio (`linear->db`)"
                   :values "any number; `linear->db` gives `-Infinity` for 0 and `NaN` for a negative ratio"}])

;; The two functions over a range of ratios: the level grows by 20 dB per decade.

(charts/functions s/linear->db {:domain [0.01 10.0] :log-x? true :title "Level of an amplitude ratio"
                                :x "amplitude ratio (log scale)" :y "level (dB)"})

;; A ratio of 0 has no level; `spectrum` and `stft` with `:db?` give `-Infinity` for empty bins:

(s/linear->db 0.0)

;; For a power ratio divide the level by 2: a power ratio of 100 is 20 dB.

(/ (s/linear->db 100.0) 2.0)

(book/examples
 (s/db->linear 0.0)
 (s/db->linear 20.0)
 (s/db->linear -6.0)
 (s/linear->db 2.0)
 (s/linear->db 0.1))

;; ## Signal files

(book/defined-functions "Signal files" '[save-signal load-signal])

;; Save a signal to process it in an audio editor and load a recording back. The file holds raw 16-bit signed
;; samples, big endian, without a header; Audacity (import or export raw data) or SoX convert it to and from WAV. The
;; values $[-1, 1]$ are mapped linearly onto the integers $[-32768, 32767]$:
;;
;; $$q = \operatorname{trunc}\left(\frac{(x + 1)\, 65535}{2} - 32768\right)$$
;;
;; where $\operatorname{trunc}$ drops the fractional part. Values outside $[-1, 1]$ are clipped. Loading maps the
;; integers back linearly, so a value is restored up to one step $2/65535 \approx 3 \cdot 10^{-5}$.
;;
;; The calls:
;;
;; * `(save-signal sig filename)` - writes `sig`, creating missing directories, overwriting an existing file; returns the
;;   signal as a `double` array (not clipped).
;; * `(load-signal filename)` - reads a file; returns a `double` array of half the file length in bytes.

(book/parameters [{:name "`sig`" :meaning "the signal to save" :values "a sequence of numbers; values outside $[-1, 1]$ are clipped in the file"}
                  {:name "`filename`" :meaning "the path of the file" :values "a string or a `java.io.File`; `load-signal` throws `FileNotFoundException` for a missing file"}])

;; Five values through a temporary file: 0 reads back as about $1.5 \cdot 10^{-5}$ (the 16-bit grid has no 0), 0.5 as
;; 0.4999924, and 2 is clipped to 1:

(def signal-file (java.io.File/createTempFile "signal" ".raw"))

(s/save-signal [0.0 0.5 -1.0 2.0 1.0] signal-file)

(seq (s/load-signal signal-file))

;; Two bytes per sample:

(.length signal-file)

;; ## Use cases

;; #### The frequency of the strongest component

;; Find the dominant frequency of a sampled signal:
;;
;; 1. Compute the one-sided amplitude spectrum with the sample rate.
;; 2. Pair each value with the frequency of its bin and take the largest.
;;
;; A sum of tones at 28, 29 and 117 Hz with amplitudes 12, 6 and 8, a second at 256 Hz:

(def tones (s/sample-waveform (s/add-waveforms (s/waveform :sine {:f 28 :amplitude 12})
                                               (s/waveform :sine {:f 29 :amplitude 6})
                                               (s/waveform :sine {:f 117 :amplitude 8}))
                              256.0 1.0))

;; Step 1, the spectrum with `:fs`:

(def tones-spectrum (s/spectrum tones {:fs 256.0}))

;; Step 2, the strongest bin is at 28 Hz with amplitude 12 (up to rounding):

(apply max-key second (map vector (:freqs tones-spectrum) (:spectrum tones-spectrum)))

(charts/stems (:spectrum tones-spectrum) {:xs (:freqs tones-spectrum) :title "Amplitude spectrum of three tones (fs = 256 Hz)"
                                          :x "frequency (Hz)" :y "amplitude"})

;; #### A round trip through a file

;; Check how much a signal changes when saved for an audio editor:
;;
;; 1. Scale the signal into $[-1, 1]$.
;; 2. Save and load it.
;; 3. Measure the largest difference.
;;
;; Step 1, the tones above divided by their largest absolute value:

(def tones-scaled (let [peak (reduce max (map abs tones))] (mapv #(/ % peak) tones)))

;; Step 2:

(def tones-file (java.io.File/createTempFile "tones" ".raw"))

(s/save-signal tones-scaled tones-file)

(def tones-loaded (s/load-signal tones-file))

;; Step 3, the error stays below one step of the 16-bit grid, $2/65535 \approx 3 \cdot 10^{-5}$:

(reduce max (map (fn [a b] (abs (- a b))) tones-scaled tones-loaded))

;; ## Reference

(reference/reference)
