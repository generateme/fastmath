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
;; * `-in` starts slowly and ends fast: the function $e(t)$ of the family,
;; * `-out` starts fast and ends slowly, the mirror image:
;;
;; $$e_{out}(t) = 1 - e(1 - t)$$
;;
;; * `-in-out` is slow at both ends: $e$ on the first half of the time, $e_{out}$ on the second:
;;
;; $$e_{in\text{-}out}(t) = \begin{cases} \tfrac{1}{2} e(2t) & t < \tfrac12 \\ \tfrac12 + \tfrac12 e_{out}(2t - 1) & t \ge \tfrac12 \end{cases}$$
;;
;; The `-in` functions of the families:
;;
;; * `quad` $t^2$, `cubic` $t^3$, `poly` $t^e$,
;; * `sin` $1 - \cos(t\pi/2)$, `circle` $1 - \sqrt{1 - t^2}$,
;; * `exp` $2^{10(t - 1)}$, rescaled to end exactly at 0 and 1,
;; * `back` $t^2\,(t + s(t - 1))$, which first goes below 0,
;; * `elastic`, a sine oscillation with an exponentially growing amplitude,
;; * `bounce`, four parabolic arcs (defined as `-out`: a ball dropped on the floor).
;;
;; Every function takes `t` and returns a double; `easings-list` maps the keyword names to the functions.

(def families ["quad" "cubic" "poly" "sin" "circle" "exp" "back" "elastic" "bounce"])

(charts/panels (for [family families]
                 [family (vec (for [variant ["in" "out" "in-out"]]
                                [variant (e/easings-list (keyword (str family "-" variant)))]))])
               {:domain [0 1] :columns 3 :x "t" :y "e(t)" :title "The easing families, three variants each"})

(book/examples
 (e/quad-in 0.5)
 (e/quad-out 0.5)
 (e/quad-in-out 0.25)
 (e/back-in 0.2)
 (e/elastic-out 0.3)
 (e/bounce-out 0.5)
 ((e/easings-list :sin-in-out) 0.5)
 (count e/easings-list))

;; Outside $[0, 1]$ the formulas extrapolate; `circle` is `##NaN` there.

;; ## Parameters

;; Three families take parameters:
;;
;; * `back`: the overshoot `s`, default 1.70158 (10% for `back-in` and `back-out`, about 5% on each side for
;;   `back-in-out`). `(back-in s t)` returns the value.
;; * `poly`: the exponent `e`, default 3. `(poly-in e t)` returns the value.
;; * `elastic`: the amplitude $a$ (at least 1, smaller values are raised to 1) and the period $p$ of the oscillation,
;;   default 1 and 0.3. `(elastic-in a p t)` returns the value.
;;
;; The `elastic-in` with the shift $s = \frac{p}{2\pi}\arcsin\frac1a$:
;;
;; $$e(t) = a\, 2^{10(t - 1)} \sin\left(\frac{2\pi}{p}(s - (t - 1))\right)$$

(book/parameters [{:name "`s`" :meaning "the overshoot of `back`" :values "non-negative, default 1.70158; 0 is `cubic`"}
                  {:name "`e`" :meaning "the exponent of `poly`" :values "positive, default 3; 1 is `linear`, 2 `quad`"}
                  {:name "`a`" :meaning "the amplitude of `elastic`" :values "at least 1 (smaller values act as 1), default 1"}
                  {:name "`p`" :meaning "the period of `elastic`, in units of $t$" :values "positive, default 0.3"}])

(charts/arrange [(charts/functions (vec (for [s [0.0 1.70158 3.0 5.0]] [(str "s = " s) (partial e/back-out s)]))
                                   {:domain [0 1] :title "back-out, overshoot s" :width 330 :height 330})
                 (charts/functions (vec (for [[a p] [[1.0 0.3] [1.0 0.15] [1.5 0.3] [1.5 0.6]]]
                                          [(str "a = " a ", p = " p) (partial e/elastic-out a p)]))
                                   {:domain [0 1] :y-domain [-0.4 1.9] :title "elastic-out, a and p" :width 330 :height 330})
                 (charts/functions (vec (for [ex [0.5 1.0 2.0 5.0]] [(str "e = " ex) (partial e/poly-in-out ex)]))
                                   {:domain [0 1] :title "poly-in-out, exponent e" :width 330 :height 330})]
                {:columns 3 :title "Parameters of back, elastic and poly"})

(book/examples
 (e/back-out 3.0 0.5)
 (e/poly-in 2.0 0.5)
 (e/elastic-out 1.5 0.6 0.5)
 (= (e/elastic-in 0.5 0.3 0.7) (e/elastic-in 1.0 0.3 0.7)))

;; The parameters come first, so `partial` gives an easing function, e.g. `(partial e/elastic-out 1.5 0.6)`.

;; ## Building easings

(book/defined-functions "Building easings" '[out in-out reflect])

;; `out` and `in-out` turn an `-in` easing, also one of your own, into its other variants with the formulas of
;; the families. `reflect` generalises `in-out`: the easing runs on $[0, c]$ and its point reflection on $[c, 1]$, so
;; the result passes through $(c, c)$:
;;
;; $$e_c(t) = \begin{cases} c\, e(t/c) & t < c \\ 1 - (1 - c)\, e\left(\frac{1 - t}{1 - c}\right) & t \ge c \end{cases}$$
;;
;; The calls `(out easing)`, `(in-out easing)` and `(reflect easing c)` return easing functions; `c` lies in
;; $(0, 1)$, other values throw `ex-info`.

(charts/functions [["cubic-in" e/cubic-in] ["out" (e/out e/cubic-in)] ["in-out" (e/in-out e/cubic-in)]
                   ["reflect, c = 0.25" (e/reflect e/cubic-in 0.25)] ["reflect, c = 0.75" (e/reflect e/cubic-in 0.75)]]
                  {:domain [0 1] :x "t" :y "e(t)" :title "Variants of cubic-in"})

(book/examples
 ((e/out e/cubic-in) 0.3)
 (e/cubic-out 0.3)
 ((e/in-out e/cubic-in) 0.3)
 ((e/reflect e/cubic-in 0.25) 0.25))

;; ## Comparison

;; The `-out` variants together, and how they move: the time at which they reach 90% of the way, and their largest
;; value (above 1: an overshoot). `poly-out` with the default exponent 3 is `cubic-out` and is left out.

(def compared (remove #{"poly"} families))

(charts/functions (vec (for [family compared] [family (e/easings-list (keyword (str family "-out")))]))
                  {:domain [0 1] :x "t" :y "e(t)" :title "The -out variants of the families"})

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

;; Move a value from `a` to `b` in `n` frames with an easing:
;;
;; 1. Compute the time $t = i / (n - 1)$ of each frame.
;; 2. Ease it and interpolate: `(m/lerp a b (easing t))`.

(defn frames [easing a b n] (for [i (range n)] (m/lerp a b (easing (/ i (dec n) 1.0)))))

(map #(m/approx % 2) (frames e/cubic-in-out 100.0 300.0 9))

(charts/series (vec (for [[label f] [["linear" e/linear] ["cubic-in-out" e/cubic-in-out] ["back-out" e/back-out]]]
                      [label (map-indexed vector (frames f 100.0 300.0 25))]))
               {:x "frame" :y "value" :title "A value moved from 100 to 300 in 25 frames"})

;; #### A custom easing

;; Ease with a function of your own, e.g. an exponential growth with the rate $k = 4$, scaled to end at 0 and 1:
;;
;; $$e(t) = \frac{e^{kt} - 1}{e^k - 1}$$
;;
;; 1. Write the `-in` function, with $e(0) = 0$ and $e(1) = 1$.
;; 2. Build the other variants with `out` and `in-out`.

(defn growth-in [t] (/ (m/expm1 (* 4.0 t)) (m/expm1 4.0)))

(def growth-out (e/out growth-in))

(def growth-in-out (e/in-out growth-in))

[(growth-in 0.25) (growth-out 0.25) (growth-in-out 0.25)]

(charts/functions [["growth-in" growth-in] ["growth-out" growth-out] ["growth-in-out" growth-in-out]]
                  {:domain [0 1] :x "t" :y "e(t)" :title "A custom easing and its variants"})

;; ## Reference

(reference/reference)
