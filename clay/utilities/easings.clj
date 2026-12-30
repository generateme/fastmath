^:kindly/hide-code
(ns utilities.easings
  (:require [fastmath.easings :as e]
            [fastmath.core :as m]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.easings)

;; # Easings {.unnumbered}

;; An easing reshapes the progress of a transition: an animation, a camera move, a colour gradient. It maps the
;; time $t \in [0, 1]$ to the progress $e(t)$, with $e(0) = 0$ and $e(1) = 1$; between them it starts slowly,
;; overshoots or bounces. This page covers:
;;
;; * **Easing families**: the nine families in three variants each, and `linear`.
;; * **Parameters**: the overshoot of `back`, the amplitude and period of `elastic`, the exponent of `poly`.
;; * **Building easings**: `out`, `in-out` and `reflect` make variants of any easing.
;; * A **Comparison** of the families, and **Use cases**: animating a value and a custom easing.
;;
;; The formulas are those of the d3-ease library (version 3).

(require '[fastmath.easings :as e])

;; ## Easing families

(book/defined-functions "Easing families"
                        [["linear, quad, cubic" '[linear quad-in quad-out quad-in-out cubic-in cubic-out cubic-in-out]]
                         ["poly, sin, exp, circle" '[poly-in poly-out poly-in-out sin-in sin-out sin-in-out exp-in exp-out exp-in-out circle-in circle-out circle-in-out]]
                         ["back, elastic, bounce" '[back-in back-out back-in-out elastic-in elastic-out elastic-in-out bounce-in bounce-out bounce-in-out]]
                         ["registry" '[easings-list]]])

;; Each family has three variants:
;;
;; * `-in` starts slowly and ends fast. It is the function $e(t)$ of the family.
;; * `-out` starts fast and ends slowly. It is the mirror image of `-in`.
;; * `-in-out` is slow at both ends. It runs $e$ on the first half of the time and $e_{out}$ on the second.
;;
;; The `-out` variant:
;;
;; $$e_{out}(t) = 1 - e(1 - t)$$
;;
;; The `-in-out` variant:
;;
;; $$e_{in\text{-}out}(t) = \begin{cases} \tfrac{1}{2} e(2t) & t < \tfrac12 \\ \tfrac12 + \tfrac12 e_{out}(2t - 1) & t \ge \tfrac12 \end{cases}$$
;;
;; The `exp` and `elastic` families use the exponential $2^{-10x}$ rescaled to be exactly 1 at $x = 0$ and 0 at $x = 1$:
;;
;; $$\tau(x) = \frac{2^{-10x} - 2^{-10}}{1 - 2^{-10}}$$
;;
;; The `-in` functions $e(t)$ of the families (`poly`, `back` and `elastic` take the parameters of the next section):

(book/table ["family" "$e(t)$ of `-in`"]
            [["`quad`" "$t^2$"]
             ["`cubic`" "$t^3$"]
             ["`poly`" "$t^{e}$, the exponent $e$"]
             ["`sin`" "$1 - \\cos(t\\pi/2)$"]
             ["`circle`" "$1 - \\sqrt{1 - t^2}$"]
             ["`exp`" "$\\tau(1 - t)$"]
             ["`back`" "$t^2\\,(t + s(t - 1))$, the overshoot $s$"]
             ["`elastic`" "a sine oscillation with an exponentially growing amplitude (see [Parameters](#parameters))"]
             ["`bounce`" "four parabolic arcs, defined as `-out`: a ball dropped on the floor"]])

;; The call lines of the functions without parameters, each a function of the time `t`:
;;
;; * `(linear t)` - the identity; returns `t` as a double.
;; * `(quad-in t)` - quadratic, slow start; returns a double.
;; * `(quad-out t)` - quadratic, slow end; returns a double.
;; * `(quad-in-out t)` - quadratic, slow start and end; returns a double.
;; * `(cubic-in t)` - cubic, slow start; returns a double.
;; * `(cubic-out t)` - cubic, slow end; returns a double.
;; * `(cubic-in-out t)` - cubic, slow start and end; returns a double.
;; * `(sin-in t)` - sine, slow start; returns a double.
;; * `(sin-out t)` - sine, slow end; returns a double.
;; * `(sin-in-out t)` - sine, slow start and end; returns a double.
;; * `(circle-in t)` - quarter circle, slow start; returns a double.
;; * `(circle-out t)` - quarter circle, slow end; returns a double.
;; * `(circle-in-out t)` - quarter circles, slow start and end; returns a double.
;; * `(exp-in t)` - exponential, slow start; returns a double.
;; * `(exp-out t)` - exponential, slow end; returns a double.
;; * `(exp-in-out t)` - exponential, slow start and end; returns a double.
;; * `(bounce-in t)` - bounces at the start; returns a double.
;; * `(bounce-out t)` - bounces at the end; returns a double.
;; * `(bounce-in-out t)` - bounces at both ends; returns a double.
;; * `(easings-list k)` - the easing named by the keyword `k`, with the default parameters; returns a function of `t`.
;;
;; The functions of `poly`, `back` and `elastic` also take `t` alone, with the default parameters (call lines in
;; [Parameters](#parameters)).

(book/parameters [{:name "`t`" :meaning "the time, the progress of the transition" :values "$[0, 1]$; outside, the formulas extrapolate (see below)"}
                  {:name "`k`" :meaning "the name of an easing in `easings-list`" :values "a keyword, the function name, e.g. `:cubic-in`"}])

;; The chart draws every family of the vector `families`, its three variants looked up in `easings-list` by name:

(def families ["quad" "cubic" "poly" "sin" "circle" "exp" "back" "elastic" "bounce"])

(charts/panels (for [family families]
                 [family (vec (for [variant ["in" "out" "in-out"]]
                                [variant (e/easings-list (keyword (str family "-" variant)))]))])
               {:domain [0 1] :columns 3 :x "t" :y "e(t)" :title "The easing families, three variants each"})

(book/examples
 (e/linear 0.3)
 (e/quad-in 0.5)
 (e/quad-out 0.5)
 (e/quad-in-out 0.25)
 (e/sin-in 0.5)
 (e/circle-out 0.5)
 (e/exp-in-out 0.25)
 (e/back-in 0.2)
 (e/elastic-out 0.3)
 (e/bounce-out 0.5)
 ((e/easings-list :sin-in-out) 0.25)
 (count e/easings-list))

;; `back-in` first goes below 0, e.g. at $t = 0.2$:

(e/back-in 0.2)

;; Outside $[0, 1]$ the formulas extrapolate, e.g. `quad-in` and `cubic-out`:

[(e/quad-in 1.5) (e/cubic-out -0.5)]

;; `circle` takes a square root, which is `##NaN` for a negative argument. The variants are finite on different intervals:
;;
;; * `circle-in` on $[-1, 1]$,
;; * `circle-out` on $[0, 2]$,
;; * `circle-in-out` on $[-0.5, 1.5]$.

{:circle-in (map e/circle-in [-1.2 -1.0 1.0 1.2])
 :circle-out (map e/circle-out [-0.1 0.0 2.0 2.1])
 :circle-in-out (map e/circle-in-out [-0.6 -0.5 1.5 1.6])}

;; ## Parameters

;; Three families take parameters:
;;
;; * `back`: the overshoot `s`, default 1.70158.
;; * `poly`: the exponent `e`, default 3.
;; * `elastic`: the amplitude `a` and the period `p` of the oscillation, default 1 and 0.3.
;;
;; The `elastic-in` with the shift $\varphi$:
;;
;; $$e(t) = a\, \tau(1 - t) \sin\left(\frac{2\pi}{p}(\varphi - (t - 1))\right)$$
;;
;; $$\varphi = \frac{p}{2\pi}\arcsin\frac1a$$
;;
;; The exponential $\tau$ is the rescaled one of `exp` (see [Easing families](#easing-families)), so the value is
;; exactly 0 at $t = 0$. The amplitude $a$ scales the envelope $a\,\tau(1 - t)$ of the oscillation, which reaches $a$ at
;; $t = 1$, where the sine equals $1/a$.
;;
;; The call lines, one bullet per function with its arities, each returning a double:
;;
;; * `(back-in t)`, `(back-in s t)` - back, slow start.
;; * `(back-out t)`, `(back-out s t)` - back, slow end.
;; * `(back-in-out t)`, `(back-in-out s t)` - back, slow start and end.
;; * `(poly-in t)`, `(poly-in e t)` - power, slow start.
;; * `(poly-out t)`, `(poly-out e t)` - power, slow end.
;; * `(poly-in-out t)`, `(poly-in-out e t)` - power, slow start and end.
;; * `(elastic-in t)`, `(elastic-in a p t)`, `(elastic-in a p)` - elastic, slow start.
;; * `(elastic-out t)`, `(elastic-out a p t)`, `(elastic-out a p)` - elastic, slow end.
;; * `(elastic-in-out t)`, `(elastic-in-out a p t)`, `(elastic-in-out a p)` - elastic, slow start and end.

(book/parameters [{:name "`s`" :meaning "the overshoot of `back`" :values "non-negative, default 1.70158; 0 is `cubic`"}
                  {:name "`e`" :meaning "the exponent of `poly`" :values "positive, default 3; 1 is `linear`, 2 `quad`"}
                  {:name "`a`" :meaning "the amplitude of `elastic`" :values "at least 1 (smaller values act as 1), default 1"}
                  {:name "`p`" :meaning "the period of `elastic`, in units of $t$" :values "positive (otherwise an exception), default 0.3"}
                  {:name "`t`" :meaning "the time" :values "$[0, 1]$, see [Easing families](#easing-families)"}])

(charts/arrange [(charts/functions (vec (for [s [0.0 1.70158 3.0 5.0]] [(str "s = " s) (partial e/back-out s)]))
                                   {:domain [0 1] :x "t" :y "e(t)" :title "back-out, overshoot s" :width 330 :height 330})
                 (charts/functions (vec (for [[a p] [[1.0 0.3] [1.0 0.15] [1.5 0.3] [1.5 0.6]]]
                                          [(str "a = " a ", p = " p) (partial e/elastic-out a p)]))
                                   {:domain [0 1] :y-domain [-0.4 1.9] :x "t" :y "e(t)" :title "elastic-out, a and p" :width 330 :height 330})
                 (charts/functions (vec (for [ex [0.5 1.0 2.0 5.0]] [(str "e = " ex) (partial e/poly-in-out ex)]))
                                   {:domain [0 1] :x "t" :y "e(t)" :title "poly-in-out, exponent e" :width 330 :height 330})]
                {:columns 3 :title "Parameters of back, elastic and poly"})

(book/examples
 (e/back-out 3.0 0.5)
 (e/back-in-out 3.0 0.25)
 (e/poly-in 2.0 0.5)
 (e/poly-out 2.0 0.5)
 (e/poly-in-out 2.0 0.25)
 (e/elastic-in 1.5 0.6 0.5)
 (e/elastic-out 1.5 0.6 0.5)
 (e/elastic-in-out 1.5 0.6 0.25))

;; The function `extremes` gives the smallest and the largest value of an easing on a grid of $[0, 1]$ with the step
;; 0.0001:

(defn extremes [f] (let [vs (map (fn [i] (f (/ i 10000.0))) (range 10001))]
                     [(m/approx (reduce min vs) 4) (m/approx (reduce max vs) 4)]))

;; With the default overshoot `back-in` goes 10% below 0, `back-out` 10% above 1, and `back-in-out` 5% on each side:

{:back-in (extremes e/back-in) :back-out (extremes e/back-out) :back-in-out (extremes e/back-in-out)}

;; The overshoot 0 gives `cubic`, the exponents 1 and 2 give `linear` and `quad`:

[(e/back-in 0.0 0.3) (e/cubic-in 0.3) (e/poly-in 1.0 0.3) (e/poly-in 2.0 0.3) (e/quad-in 0.3)]

;; A larger amplitude gives larger swings of `elastic-out`, here the smallest and the largest value for $a$ = 1, 2
;; and 3. The swings stay well below the envelope: with $a = 1$ the largest value is not 2. From $a = 2$ the first
;; swing also goes below 0.

(map (fn [a] (extremes (partial e/elastic-out a 0.3))) [1.0 2.0 3.0])

;; Amplitudes smaller than 1 are raised to 1, so 0.5 gives the same values as 1:

[(e/elastic-in 0.5 0.3 0.7) (e/elastic-in 1.0 0.3 0.7)]

;; The parameters come first, so `partial` gives an easing function of `t`:

((partial e/elastic-out 1.5 0.6) 0.5)

;; `elastic` called with the parameters alone returns the easing function of `t` with the parameters computed once:

((e/elastic-out 1.5 0.6) 0.5)

;; ## Building easings

(book/defined-functions "Building easings" '[out in-out reflect])

;; `out` and `in-out` turn an `-in` easing, also one of your own, into its other variants with the formulas of
;; the families. `reflect` generalises `in-out`: the easing runs on $[0, c]$ and its point reflection on $[c, 1]$, so
;; the result passes through $(c, c)$:
;;
;; $$e_c(t) = \begin{cases} c\, e(t/c) & t < c \\ 1 - (1 - c)\, e\left(\frac{1 - t}{1 - c}\right) & t \ge c \end{cases}$$
;;
;; * `(out easing)` - the `-out` variant of `easing`; returns a function of `t`.
;; * `(in-out easing)` - the `-in-out` variant of `easing`; returns a function of `t`.
;; * `(reflect easing c)` - `easing` on $[0, c]$ and its reflection on $[c, 1]$; returns a function of `t`.

(book/parameters [{:name "`easing`" :meaning "an `-in` easing $e$, a function of `t`" :values "a function from $[0, 1]$ to numbers, with $e(0) = 0$ and $e(1) = 1$"}
                  {:name "`c`" :meaning "the point $(c, c)$ where `reflect` switches to the reflection" :values "the open interval $(0, 1)$, 0.5 is `in-out`; other values throw `ex-info`"}])

(charts/functions [["cubic-in" e/cubic-in] ["out" (e/out e/cubic-in)] ["in-out" (e/in-out e/cubic-in)]
                   ["reflect, c = 0.25" (e/reflect e/cubic-in 0.25)] ["reflect, c = 0.75" (e/reflect e/cubic-in 0.75)]]
                  {:domain [0 1] :x "t" :y "e(t)" :title "Variants of cubic-in"})

(book/examples
 ((e/out e/cubic-in) 0.3)
 ((e/in-out e/cubic-in) 0.3)
 ((e/reflect e/cubic-in 0.25) 0.4))

;; `out` and `in-out` of `cubic-in` give `cubic-out` and `cubic-in-out`:

[((e/out e/cubic-in) 0.3) (e/cubic-out 0.3) ((e/in-out e/cubic-in) 0.3) (e/cubic-in-out 0.3)]

;; `reflect` passes through $(c, c)$, and with $c = 0.5$ it is `in-out`:

[((e/reflect e/cubic-in 0.25) 0.25) ((e/reflect e/cubic-in 0.5) 0.3) ((e/in-out e/cubic-in) 0.3)]

;; A `c` outside $(0, 1)$ throws:

(try (e/reflect e/cubic-in 1.0)
     (catch clojure.lang.ExceptionInfo ex [(ex-message ex) (ex-data ex)]))

;; ## Comparison

;; The `-out` variants together, and how they move: the time at which they reach 90% of the way, and their largest
;; value (above 1: an overshoot). `compared` holds the families without `poly`: `poly-out` with the default exponent 3
;; is `cubic-out`.

(def compared (remove #{"poly"} families))

(charts/functions (vec (for [family compared] [family (e/easings-list (keyword (str family "-out")))]))
                  {:domain [0 1] :x "t" :y "e(t)" :title "The -out variants of the families"})

;; `first-time` finds the first time on a grid with the step 0.001 at which an easing reaches a level:

(defn first-time [f level] (first (filter (fn [t] (>= (f t) level)) (map #(/ % 1000.0) (range 1001)))))

(book/table ["easing" "t at 90%" "largest value"]
            (sort-by second
                     (for [family (cons "linear" compared)
                           :let [f (e/easings-list (keyword (if (= family "linear") family (str family "-out"))))]]
                       [(if (= family "linear") family (str family "-out"))
                        (first-time f 0.9)
                        (m/approx (reduce max (map #(f (/ % 1000.0)) (range 1001))) 4)])))

;; ## Use cases

;; #### Animating a value

;; Move a value from `a` to `b` in `n` frames with an easing, here from 100 to 300 in 9 frames with `cubic-in-out`:
;;
;; 1. Compute the time $t = i / (n - 1)$ of each frame $i$.
;; 2. Ease the times.
;; 3. Interpolate between `a` and `b` at the eased times with `m/lerp`.

;; The times of the 9 frames:

(def times (map (fn [i] (/ i 8.0)) (range 9)))

;; The eased times:

(def eased (map e/cubic-in-out times))

;; The values, rounded to two decimals:

(map (fn [u] (m/approx (m/lerp 100.0 300.0 u) 2)) eased)

;; The steps together as the function `frames`, here for three easings and 25 frames:

(defn frames [easing a b n] (for [i (range n)] (m/lerp a b (easing (/ i (dec n) 1.0)))))

(charts/series (vec (for [[label f] [["linear" e/linear] ["cubic-in-out" e/cubic-in-out] ["back-out" e/back-out]]]
                      [label (map-indexed vector (frames f 100.0 300.0 25))]))
               {:x "frame" :y "value" :title "A value moved from 100 to 300 in 25 frames"})

;; #### A custom easing

;; Ease with a function of your own, e.g. an exponential growth $g$ with the rate $k = 4$, scaled to end at 0 and 1:
;;
;; $$g(t) = \frac{\exp(kt) - 1}{\exp(k) - 1}$$
;;
;; 1. Write the `-in` function, with $g(0) = 0$ and $g(1) = 1$.
;; 2. Build the other variants with `out` and `in-out`.

;; The `-in` function, with `m/expm1` for $\exp(x) - 1$:

(defn growth-in [t] (/ (m/expm1 (* 4.0 t)) (m/expm1 4.0)))

;; The `-out` and `-in-out` variants:

(def growth-out (e/out growth-in))

(def growth-in-out (e/in-out growth-in))

;; The three at $t = 0.25$:

[(growth-in 0.25) (growth-out 0.25) (growth-in-out 0.25)]

(charts/functions [["growth-in" growth-in] ["growth-out" growth-out] ["growth-in-out" growth-in-out]]
                  {:domain [0 1] :x "t" :y "e(t)" :title "A custom easing and its variants"})

;; ## Reference

(reference/reference)
