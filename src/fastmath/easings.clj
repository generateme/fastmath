(ns fastmath.easings
  "Easing functions: maps of the unit interval onto itself which shape a transition in time, as in animations and gradients.

  An easing takes the progress `t` in `[0,1]` and returns the eased progress, `0` at `t = 0` and `1` at `t = 1`. Each family comes in three variants: `-in` (slow start), `-out` (slow end, `out(t) = 1 - in(1 - t)`) and `-in-out` (slow start and end, the in variant on the first half and the out variant on the second). The formulas are those of d3-ease (version 3); `back`, `elastic` and `poly` take parameters.

  Families: [[linear]], `back` (overshoot), `bounce`, `circle`, `cubic`, `elastic` (oscillation), `exp`, `poly` (any power), `quad`, `sin`. [[easings-list]] maps their keyword names to the functions. [[out]], [[in-out]] and [[reflect]] build new easings from an in easing.

  Values outside `[0,1]` extrapolate the formulas, some of them to `NaN`: `circle`, and `poly` with a non-integer exponent (`t < 0` for `poly-in`, `t > 1` for `poly-out`, both for `poly-in-out`)."
  (:require [fastmath.core :as m]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

;;

;; collect easings names and functions
(defonce ^:private easings-list-atom (atom {}))
(defmacro ^:private add-name [s] `(swap! easings-list-atom assoc ~(keyword s) ~s))

(reset! easings-list-atom {})

;;

(defn linear
  "Linear easing, the identity: `t`."
  ^double [^double t] t)
(add-name linear)

;; back

(def ^{:const true :private true :tag 'double} ease-back-s 1.70158)

(defn back-in
  "Back-in easing: goes below `0` before rising to `1`, `t^2 (t + s (t - 1))`.

  - `[t]`: overshoot `s` = 1.70158 (a 10% undershoot).
  - `[s t]`: the overshoot `s` (non-negative, `0` is cubic).

  Returns the eased value, exactly `0` and `1` at the ends."
  (^double [^double t] (back-in ease-back-s t))
  (^double [^double s ^double t]
   (m/* t t (m/+ t (m/* s (m/dec t))))))
(add-name back-in)

(defn back-out
  "Back-out easing: overshoots `1` before settling, `1 - back-in(1 - t)`.

  - `[t]`: overshoot `s` = 1.70158 (a 10% overshoot).
  - `[s t]`: the overshoot `s`.

  Returns the eased value, exactly `0` and `1` at the ends."
  (^double [^double t] (back-out ease-back-s t))
  (^double [^double s ^double t]
   (let [u (m/dec t)]
     (m/inc (m/* u u (m/+ u (m/* s (m/inc u))))))))
(add-name back-out)

(defn back-in-out
  "Back-in-out easing: [[back-in]] on the first half, [[back-out]] on the second.

  - `[t]`: overshoot `s` = 1.70158 (about 5% on each side, d3 convention; Penner scales `s` by 1.525 for 10%).
  - `[s t]`: the overshoot `s`.

  Returns the eased value, exactly `0` and `1` at the ends."
  (^double [^double t] (back-in-out ease-back-s t))
  (^double [^double s ^double t]
   (let [t2 (m/+ t t)]
     (if (m/< t2 1.0)
       (m/* 0.5 t2 t2 (m/+ t2 (m/* s (m/dec t2))))
       (let [u (m/- t2 2.0)]
         (m/* 0.5 (m/+ 2.0 (m/* u u (m/+ u (m/* s (m/inc u)))))))))))
(add-name back-in-out)

;; bounce

(def ^{:const true :private true :tag 'double} b1 (m// 4.0 11.0))
(def ^{:const true :private true :tag 'double} b2 (m// 6.0 11.0))
(def ^{:const true :private true :tag 'double} b3 (m// 8.0 11.0))
(def ^{:const true :private true :tag 'double} b4 (m// 3.0 4.0))
(def ^{:const true :private true :tag 'double} b5 (m// 9.0 11.0))
(def ^{:const true :private true :tag 'double} b6 (m// 10.0 11.0))
(def ^{:const true :private true :tag 'double} b7 (m// 15.0 16.0))
(def ^{:const true :private true :tag 'double} b8 (m// 21.0 22.0))
(def ^{:const true :private true :tag 'double} b9 (m// 63.0 64.0))
(def ^{:const true :private true :tag 'double} b0 (m// (m// b1) b1))

(defn bounce-out
  "Bounce-out easing: rises to `1` and bounces three times with decreasing height, like a dropped ball (four parabolic arcs)."
  ^double [^double t]
  (cond
    (m/< t b1) (m/* b0 t t)
    (m/< t b3) (let [t- (m/- t b2)] (m/+ b4 (m/* b0 t- t-)))
    (m/< t b6) (let [t- (m/- t b5)] (m/+ b7 (m/* b0 t- t-)))
    :else (let [t- (m/- t b8)] (m/+ b9 (m/* b0 t- t-)))))
(add-name bounce-out)

(defn bounce-in
  "Bounce-in easing: the bounces of [[bounce-out]] at the start, `1 - bounce-out(1 - t)`."
  ^double [^double t]
  (m/- 1.0 (bounce-out (m/- 1.0 t))))
(add-name bounce-in)

(defn bounce-in-out
  "Bounce-in-out easing: [[bounce-in]] on the first half, [[bounce-out]] on the second."
  ^double [^double t]
  (let [t2 (m/+ t t)]
    (m/* 0.5 (if (m/< t 0.5)
               (m/- 1.0 (bounce-out (m/- 1.0 t2)))
               (m/inc (bounce-out (m/dec t2)))))))
(add-name bounce-in-out)

;; circle

(defn circle-in
  "Circle-in easing: a quarter circle, `1 - sqrt(1 - t^2)`. `NaN` for `|t| > 1`."
  ^double [^double t]
  (m/- 1.0 (m/sqrt (m/- 1.0 (m/* t t)))))
(add-name circle-in)

(defn circle-out
  "Circle-out easing: a quarter circle, `sqrt(1 - (t - 1)^2)`. `NaN` outside `[0,2]`."
  ^double [^double t]
  (let [t- (m/dec t)]
    (m/sqrt (m/- 1.0 (m/* t- t-)))))
(add-name circle-out)

(defn circle-in-out
  "Circle-in-out easing: [[circle-in]] on the first half, [[circle-out]] on the second."
  ^double [^double t]
  (let [t2 (m/+ t t)]
    (m/* 0.5 (if (m/< t 0.5)
               (m/- 1.0 (m/sqrt (m/- 1.0 (m/* t2 t2))))
               (let [t- (m/- t2 2.0)]
                 (m/inc (m/sqrt (m/- 1.0 (m/* t- t-)))))))))
(add-name circle-in-out)

;; cubic

(defn cubic-in
  "Cubic-in easing: `t^3`."
  ^double [^double t]
  (m/* t t t))
(add-name cubic-in)

(defn cubic-out
  "Cubic-out easing: `1 + (t - 1)^3`."
  ^double [^double t]
  (let [t- (m/dec t)]
    (m/inc (m/* t- t- t-))))
(add-name cubic-out)

(defn cubic-in-out
  "Cubic-in-out easing: [[cubic-in]] on the first half, [[cubic-out]] on the second."
  ^double [^double t]
  (let [t2 (m/+ t t)]
    (m/* 0.5 (if (m/< t 0.5)
               (m/* t2 t2 t2)
               (let [t- (m/- t2 2.0)]
                 (m/+ 2.0 (m/* t- t- t-)))))))
(add-name cubic-in-out)

;; exponential decay rescaled to [0,1], d3-ease `tpmt`

(def ^{:const true :private true :tag 'double} tpmt-scale (m// 1024.0 1023.0))

(defn- tpmt
  "`2^(-10 x)` rescaled so that it is exactly `1` at `x = 0` and `0` at `x = 1`."
  ^double [^double x]
  (m/* (m/- (m/pow 2.0 (m/* -10.0 x)) 0.0009765625) tpmt-scale))

;; elastic

(def ^{:const true :private true :tag 'double} elastic-default-period (m// 0.3 m/TWO_PI))
(def ^{:const true :private true :tag 'double} elastic-default-shift (m/* (m/asin 1.0) elastic-default-period))

(defn- elastic-amplitude
  "Amplitude of an elastic easing, at least `1`."
  ^double [^double amplitude]
  (m/max 1.0 amplitude))

(defn- elastic-period
  "Period of an elastic easing divided by 2π; throws `ex-info` for a non-positive or `NaN` period."
  ^double [^double period]
  (if (m/pos? period)
    (m// period m/TWO_PI)
    (throw (ex-info "The period of an elastic easing must be positive." {:period period}))))

(defn- elastic-shift
  "Phase shift of an elastic easing from the amplitude `a` and the period divided by 2π `p`."
  ^double [^double a ^double p]
  (m/* (m/asin (m// a)) p))

(defn- elastic-in*
  "[[elastic-in]] with the amplitude `a`, the period divided by 2π `p` and the shift `s`."
  ^double [^double a ^double p ^double s ^double t]
  (let [t- (m/dec t)]
    (m/* a (tpmt (m/- t-)) (m/sin (m// (m/- s t-) p)))))

(defn- elastic-out*
  "[[elastic-out]] with the amplitude `a`, the period divided by 2π `p` and the shift `s`."
  ^double [^double a ^double p ^double s ^double t]
  (m/- 1.0 (m/* a (tpmt t) (m/sin (m// (m/+ s t) p)))))

(defn- elastic-in-out*
  "[[elastic-in-out]] with the amplitude `a`, the period divided by 2π `p` and the shift `s`."
  ^double [^double a ^double p ^double s ^double t]
  (let [t2 (m/dec (m/+ t t))]
    (m/* 0.5 (if (m/neg? t2)
               (m/* a (tpmt (m/- t2)) (m/sin (m// (m/- s t2) p)))
               (m/- 2.0 (m/* a (tpmt t2) (m/sin (m// (m/+ s t2) p))))))))

(defn elastic-in
  "Elastic-in easing: an oscillation growing exponentially toward `1`, like a stretched spring.

  - `[t]`: amplitude `1` and period `0.3`.
  - `[amplitude period t]`: `amplitude` (raised to `1` when smaller) scales the exponentially growing envelope of the oscillation, which reaches `amplitude` at `t = 1`. The swings stay below the envelope: with amplitude `1` the largest one goes about `0.37` below `0`. `period` is the length of one oscillation in units of `t`, positive.
  - `[amplitude period]`: returns the easing function of `t` with these parameters, computed once (faster than the 3-arity when called repeatedly).

  Returns the eased value, exactly `0` and `1` at the ends (exponential rescaled as in d3-ease 3). Throws `ex-info` (ex-data `{:period period}`) when `period` is not positive."
  (^double [^double t]
   (let [t- (m/dec t)]
     (m/* (tpmt (m/- t-)) (m/sin (m// (m/- elastic-default-shift t-) elastic-default-period)))))
  ([^double amplitude ^double period]
   (let [a (elastic-amplitude amplitude)
         p (elastic-period period)
         s (elastic-shift a p)]
     (fn ^double [^double t] (elastic-in* a p s t))))
  (^double [^double amplitude ^double period ^double t]
   (let [a (elastic-amplitude amplitude)
         p (elastic-period period)]
     (elastic-in* a p (elastic-shift a p) t))))
(add-name elastic-in)

(defn elastic-out
  "Elastic-out easing: overshoots and oscillates around `1` with decaying swings, `1 - elastic-in(1 - t)`.

  - `[t]`: amplitude `1` and period `0.3`.
  - `[amplitude period t]`: `amplitude` (raised to `1` when smaller) scales the decaying envelope of the swings around `1`, which equals `amplitude` at `t = 0`. The swings stay below the envelope: with amplitude `1` the largest one goes about `0.37` above `1`. `period` is the length of one oscillation in units of `t`, positive, as in [[elastic-in]].
  - `[amplitude period]`: returns the easing function of `t` with these parameters, computed once.

  Returns the eased value, exactly `0` and `1` at the ends. Throws `ex-info` (ex-data `{:period period}`) when `period` is not positive."
  (^double [^double t]
   (m/- 1.0 (m/* (tpmt t) (m/sin (m// (m/+ elastic-default-shift t) elastic-default-period)))))
  ([^double amplitude ^double period]
   (let [a (elastic-amplitude amplitude)
         p (elastic-period period)
         s (elastic-shift a p)]
     (fn ^double [^double t] (elastic-out* a p s t))))
  (^double [^double amplitude ^double period ^double t]
   (let [a (elastic-amplitude amplitude)
         p (elastic-period period)]
     (elastic-out* a p (elastic-shift a p) t))))
(add-name elastic-out)

(defn elastic-in-out
  "Elastic-in-out easing: [[elastic-in]] on the first half, [[elastic-out]] on the second.

  - `[t]`: amplitude `1` and period `0.3` (d3 convention; Penner uses `0.45` here).
  - `[amplitude period t]`: `amplitude` (raised to `1` when smaller) scales the envelope of the oscillation, as in [[elastic-in]] and [[elastic-out]], each compressed to half of the time and height. With amplitude `1` the largest swings go about `0.19` below `0` and above `1`. `period` (positive) is the period of [[elastic-in]] before the compression, so one oscillation lasts `period / 2` in units of `t`.
  - `[amplitude period]`: returns the easing function of `t` with these parameters, computed once.

  Returns the eased value, exactly `0` and `1` at the ends. Throws `ex-info` (ex-data `{:period period}`) when `period` is not positive."
  (^double [^double t]
   (let [t2 (m/dec (m/+ t t))]
     (m/* 0.5 (if (m/neg? t2)
                (m/* (tpmt (m/- t2)) (m/sin (m// (m/- elastic-default-shift t2) elastic-default-period)))
                (m/- 2.0 (m/* (tpmt t2) (m/sin (m// (m/+ elastic-default-shift t2) elastic-default-period))))))))
  ([^double amplitude ^double period]
   (let [a (elastic-amplitude amplitude)
         p (elastic-period period)
         s (elastic-shift a p)]
     (fn ^double [^double t] (elastic-in-out* a p s t))))
  (^double [^double amplitude ^double period ^double t]
   (let [a (elastic-amplitude amplitude)
         p (elastic-period period)]
     (elastic-in-out* a p (elastic-shift a p) t))))
(add-name elastic-in-out)

;; exp

(defn exp-in
  "Exponential-in easing: `2^(10 (t - 1))`, rescaled to be exactly `0` at `t = 0` and `1` at `t = 1` (d3-ease 3)."
  ^double [^double t]
  (tpmt (m/- 1.0 t)))
(add-name exp-in)

(defn exp-out
  "Exponential-out easing: `1 - 2^(-10 t)`, rescaled to be exactly `0` at `t = 0` and `1` at `t = 1` (d3-ease 3)."
  ^double [^double t]
  (m/- 1.0 (tpmt t)))
(add-name exp-out)

(defn exp-in-out
  "Exponential-in-out easing: [[exp-in]] on the first half, [[exp-out]] on the second."
  ^double [^double t]
  (let [t2 (m/+ t t)]
    (m/* 0.5 (if (m/< t 0.5)
               (tpmt (m/- 1.0 t2))
               (m/- 2.0 (tpmt (m/dec t2)))))))
(add-name exp-in-out)

;; poly

(defn poly-in
  "Polynomial-in easing: `t^e`.

  - `[t]`: exponent `e` = 3 (cubic).
  - `[e t]`: the exponent `e`, positive; `1` is linear, `2` quadratic."
  (^double [^double t] (m/pow t 3.0))
  (^double [^double e ^double t] (m/pow t e)))
(add-name poly-in)

(defn poly-out
  "Polynomial-out easing: `1 - (1 - t)^e`.

  - `[t]`: exponent `e` = 3.
  - `[e t]`: the exponent `e`, positive."
  (^double [^double t] (m/- 1.0 (m/pow (m/- 1.0 t) 3.0)))
  (^double [^double e ^double t] (m/- 1.0 (m/pow (m/- 1.0 t) e))))
(add-name poly-out)

(defn poly-in-out
  "Polynomial-in-out easing: [[poly-in]] on the first half, [[poly-out]] on the second.

  - `[t]`: exponent `e` = 3.
  - `[e t]`: the exponent `e`, positive."
  (^double [^double t]
   (let [t2 (m/+ t t)]
     (m/* 0.5 (if (m/< t 0.5)
                (m/pow t2 3.0)
                (m/- 2.0 (m/pow (m/- 2.0 t2) 3.0))))))
  (^double [^double e ^double t]
   (let [t2 (m/+ t t)]
     (m/* 0.5 (if (m/< t 0.5)
                (m/pow t2 e)
                (m/- 2.0 (m/pow (m/- 2.0 t2) e)))))))
(add-name poly-in-out)

;; quad

(defn quad-in
  "Quadratic-in easing: `t^2`."
  ^double [^double t]
  (m/* t t))
(add-name quad-in)

(defn quad-out
  "Quadratic-out easing: `t (2 - t)`."
  ^double [^double t]
  (m/* t (m/- 2.0 t)))
(add-name quad-out)

(defn quad-in-out
  "Quadratic-in-out easing: [[quad-in]] on the first half, [[quad-out]] on the second."
  ^double [^double t]
  (let [t2 (m/+ t t)]
    (m/* 0.5 (if (m/< t 0.5)
               (m/* t2 t2)
               (let [t- (m/dec t2)]
                 (m/inc (m/* t- (m/- 2.0 t-))))))))
(add-name quad-in-out)

;; sin

(defn sin-in
  "Sine-in easing: `1 - cos(t π/2)`, exactly `1` at `t = 1`."
  ^double [^double t]
  (if (m/== t 1.0) 1.0 (m/- 1.0 (m/cos (m/* t m/HALF_PI)))))
(add-name sin-in)

(defn sin-out
  "Sine-out easing: `sin(t π/2)`."
  ^double [^double t]
  (m/sin (m/* t m/HALF_PI)))
(add-name sin-out)

(defn sin-in-out
  "Sine-in-out easing: `(1 - cos(t π)) / 2`."
  ^double [^double t]
  (m/* 0.5 (m/- 1.0 (m/cos (m/* t m/PI)))))
(add-name sin-in-out)

;; combinators

(defn out
  "Out version of an `easing` function: `1 - easing(1 - t)`, e.g. [[cubic-out]] from [[cubic-in]].

  Returns an easing function of `t`."
  [easing]
  (fn ^double [^double t]
    (m/- 1.0 ^double (easing (m/- 1.0 t)))))

(defn in-out
  "In-out version of an `easing` function: `easing` compressed to the first half and its [[out]] version to the second, e.g. [[cubic-in-out]] from [[cubic-in]].

  Returns an easing function of `t`."
  [easing]
  (fn ^double [^double t]
    (m/* 0.5 (if (m/< t 0.5)
               ^double (easing (m/* 2.0 t))
               (m/- 2.0 ^double (easing (m/* 2.0 (m/- 1.0 t))))))))

(defn reflect
  "Reflected version of an `easing` function around `center`: `easing` scaled to `[0, center]` and its point reflection to `[center, 1]`, so the result passes through `(center, center)`. With `center` `0.5` it is the [[in-out]] version.

  - `center`: in the open interval `(0,1)`, otherwise `ex-info` is thrown.

  Returns an easing function of `t`."
  [easing ^double center]
  (when-not (m/< 0.0 center 1.0)
    (throw (ex-info (str "Center of reflect should be in (0,1), got " center ".") {:center center})))
  (fn ^double [^double t]
    (if (m/< t center)
      (m/* center ^double (easing (m// t center)))
      (let [center- (m/- 1.0 center)]
        (m/- 1.0 (m/* center- ^double (easing (m// (m/- 1.0 t) center-))))))))

;;

(def ^{:doc "Map of the easing names (keywords, e.g. `:cubic-in`) to the easing functions of `t`, with the default parameters. The combinators [[out]], [[in-out]] and [[reflect]] are not included."}
  easings-list @easings-list-atom)
