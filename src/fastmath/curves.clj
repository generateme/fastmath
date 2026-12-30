(ns fastmath.curves
  "Parametric plane curves: functions of the parameter `t` returning a point `Vec2`.

  A curve is created by [[curve]] from its name and parameters; [[parametrization]] completes a partial map of parameters with defaults, random for the shape parameters. [[curves-list]] lists the names. [[add]] and [[mult]] combine two curves.

  Curves: `:archimedean-spiral`, `:astroid`, `:astroid-pedal-curve`, `:butterfly`, `:cardioid-pedal-curve`, `:cycloid`, `:epitrochoid`, `:hypotrochoid`, `:lemniscate`, `:limacon`, `:lissajous`, `:logarithmic-spiral`, `:piriform`, `:rose`, `:superellipse`, `:superellipse-general` (Lamé curves), `:superformula`, `:superformula-general` (Gielis). Each curve's parameters are listed in the docstring of [[curve]].

  Random parameters come from the `:rng` of the parameter map; without it a fresh generator is created, so pass a seeded `:rng` to reproduce them."
  (:require [fastmath.core :as m]
            [fastmath.vector :as v]
            [fastmath.random :as r])
  (:import [fastmath.vector Vec2]
           [clojure.lang IFn$DD]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

;; random parameters

(defn- uniform
  "A double from `[mn, mx)`."
  ^double [rng ^double mn ^double mx]
  (r/drandom rng mn mx))

(defn- signed
  "A double from `[mn, mx)` with a random sign."
  ^double [rng ^double mn ^double mx]
  (let [x (r/drandom rng mn mx)]
    (if (r/brandom rng) x (m/- x))))

(defn- maybe-integer
  "A double from `[mn, mx)`, rounded up to an integer with probability `p`."
  ^double [rng ^double p ^double mn ^double mx]
  (let [x (r/drandom rng mn mx)]
    (if (r/brandom rng p) (m/ceil x) x)))

;; curves: a function of the completed parameters returning a function of t

(defn- astroid
  [{:keys [^double a]}]
  (fn [^double t]
    (Vec2. (m/* a (m/cb (m/cos t)))
           (m/* a (m/cb (m/sin t))))))

(defn- astroid-pedal-curve
  [{:keys [^double a ^double x0 ^double y0]}]
  (let [x02 (m/+ x0 x0)
        y02 (m/+ y0 y0)]
    (fn [^double t]
      (let [sint (m/sin t)
            cost (m/cos t)]
        (Vec2. (m/* cost (m/+ (m/* sint (m/- (m/* a sint) y0))
                              (m/* x0 cost)))
               (m/* 0.5 sint (m/- (m/+ (m/* a (m/cos (m/+ t t)))
                                       a
                                       (m/* y02 sint))
                                  (m/* x02 cost))))))))

(defn- cardioid-pedal-curve
  [{:keys [^double a ^double x0 ^double y0]}]
  (let [x02 (m/+ x0 x0)
        y02 (m/+ y0 y0)
        a3 (m/* 3.0 a)]
    (fn [^double t]
      (let [t2 (m/+ t t)
            t3 (m/+ t2 t)]
        (Vec2. (m/* 0.25 (m/- (m/+ (m/* (m/+ a x02) (m/cos t3))
                                   (m/* a3 (m/cos t))
                                   (m/* y02 (m/sin t3))
                                   x02)
                              (m/* a3 (m/cos t2))
                              a))
               (m/* 0.25 (m/- (m/+ (m/* (m/+ a x02) (m/sin t3))
                                   (m/* a3 (m/sin t))
                                   y02)
                              (m/* a3 (m/sin t2))
                              (m/* y02 (m/cos t3)))))))))

(defn- lissajous
  [{:keys [^double a ^double b ^double kx ^double ky ^double delta]}]
  (fn [^double t]
    (Vec2. (m/* a (m/cos (m/+ (m/* kx t) delta)))
           (m/* b (m/sin (m/* ky t))))))

(defn- piriform
  [{:keys [^double a ^double b]}]
  (fn [^double t]
    (let [sint+1 (m/inc (m/sin t))]
      (Vec2. (m/* a sint+1)
             (m/* b sint+1 (m/cos t))))))

(defn- signed-power
  "`sgn(x) |x|^e`."
  ^double [^double x ^double e]
  (m/copy-sign (m/pow (m/abs x) e) x))

(defn- superellipse-general
  [{:keys [^double a ^double b ^double nx ^double ny]}]
  (let [ex (m// 2.0 nx)
        ey (m// 2.0 ny)]
    (fn [^double t]
      (Vec2. (m/* a (signed-power (m/cos t) ex))
             (m/* b (signed-power (m/sin t) ey))))))

(defn- superellipse
  [{:keys [n] :as params}]
  (superellipse-general (assoc params :nx n :ny n)))

(defn- superformula-general
  [{:keys [^double a ^double b ^double y ^double z ^double n1 ^double n2 ^double n3]}]
  (let [ra (m// a)
        rb (m// b)
        -rn1 (m// -1.0 n1)]
    (fn [^double t]
      (v/from-polar (Vec2. (m/pow (m/+ (m/pow (m/abs (m/* ra (m/cos (m/* 0.25 y t)))) n2)
                                       (m/pow (m/abs (m/* rb (m/sin (m/* 0.25 z t)))) n3)) -rn1)
                           t)))))

(defn- superformula
  [{:keys [m] :as params}]
  (superformula-general (assoc params :y m :z m)))

(defn- epitrochoid
  [{:keys [^double R ^double r ^double d]}]
  (fn [^double t]
    (let [sum (m/+ R r)
          ratio (m/* t (m// sum r))]
      (Vec2. (m/- (m/* sum (m/cos t))
                  (m/* d (m/cos ratio)))
             (m/- (m/* sum (m/sin t))
                  (m/* d (m/sin ratio)))))))

(defn- polar-curve
  "A curve of the radius `r(t)` at the angle `t`; `radius` is a primitive `double -> double` function."
  [^IFn$DD radius]
  (fn [^double t]
    (let [r (.invokePrim radius t)]
      (Vec2. (m/* r (m/cos t)) (m/* r (m/sin t))))))

(defn- rose
  [{:keys [^double a ^double k]}]
  (polar-curve (fn ^double [^double t] (m/* a (m/cos (m/* k t))))))

(defn- archimedean-spiral
  [{:keys [^double a ^double b]}]
  (polar-curve (fn ^double [^double t] (m/+ a (m/* b t)))))

(defn- logarithmic-spiral
  [{:keys [^double a ^double b]}]
  (polar-curve (fn ^double [^double t] (m/* a (m/exp (m/* b t))))))

(defn- limacon
  [{:keys [^double a ^double b]}]
  (polar-curve (fn ^double [^double t] (m/+ b (m/* a (m/cos t))))))

(defn- lemniscate
  [{:keys [^double a]}]
  (fn [^double t]
    (let [s (m/sin t)
          c (m/cos t)
          scale (m// a (m/inc (m/* s s)))]
      (Vec2. (m/* scale c) (m/* scale s c)))))

(defn- butterfly
  [{:keys [^double a]}]
  (fn [^double t]
    (let [r (m/* a (m/- (m/exp (m/cos t))
                        (m/* 2.0 (m/cos (m/* 4.0 t)))
                        (m/pow (m/sin (m// t 12.0)) 5.0)))]
      (Vec2. (m/* r (m/sin t)) (m/* r (m/cos t))))))

(defn- cycloid
  [{:keys [^double r]}]
  (fn [^double t]
    (Vec2. (m/* r (m/- t (m/sin t))) (m/* r (m/- 1.0 (m/cos t))))))

(defn- hypotrochoid
  [{:keys [^double R ^double r ^double d]}]
  (fn [^double t]
    (let [diff (m/- R r)
          ratio (m/* t (m// diff r))]
      (Vec2. (m/+ (m/* diff (m/cos t))
                  (m/* d (m/cos ratio)))
             (m/- (m/* diff (m/sin t))
                  (m/* d (m/sin ratio)))))))

(def ^:private registry
  "Curve name -> `{:make f :defaults (fn [rng] parameter-map)}`; every default is drawn, random or fixed."
  {:astroid {:make astroid :defaults (fn [_] {:a 1.0})}
   :astroid-pedal-curve {:make astroid-pedal-curve
                         :defaults (fn [rng] {:a 1.0 :x0 (maybe-integer rng 0.5 -4.0 4.0) :y0 (maybe-integer rng 0.5 -4.0 4.0)})}
   :cardioid-pedal-curve {:make cardioid-pedal-curve
                          :defaults (fn [rng] {:a 1.0 :x0 (maybe-integer rng 0.5 -4.0 4.0) :y0 (maybe-integer rng 0.5 -4.0 4.0)})}
   :lissajous {:make lissajous
               :defaults (fn [rng] {:a 1.0 :b 1.0 :kx (maybe-integer rng 0.7 0.1 8.0) :ky (maybe-integer rng 0.7 0.1 8.0) :delta 0.0})}
   :piriform {:make piriform :defaults (fn [rng] {:a (signed rng 0.5 1.5) :b (signed rng 0.5 1.5)})}
   :superellipse {:make superellipse :defaults (fn [rng] {:a 1.0 :b 1.0 :n (uniform rng 0.2 5.0)})}
   :superellipse-general {:make superellipse-general
                          :defaults (fn [rng] {:a 1.0 :b 1.0 :nx (uniform rng 0.2 5.0) :ny (uniform rng 0.2 5.0)})}
   :superformula {:make superformula
                  :defaults (fn [rng] {:a 1.0 :b 1.0 :m (signed rng 0.01 m/TWO_PI)
                                       :n1 (uniform rng 0.5 5.0) :n2 (uniform rng -5.0 5.0) :n3 (uniform rng -5.0 5.0)})}
   :superformula-general {:make superformula-general
                          :defaults (fn [rng] {:a 1.0 :b 1.0 :y (signed rng 0.01 m/TWO_PI) :z (signed rng 0.01 m/TWO_PI)
                                               ;; n3 < 0 keeps the sine term at least 1, the radius at most 1
                                               :n1 (uniform rng 0.5 5.0) :n2 (uniform rng -5.0 5.0) :n3 (uniform rng -5.0 -0.2)})}
   :hypotrochoid {:make hypotrochoid
                  :defaults (fn [rng] {:R (uniform rng 0.5 2.0) :r (uniform rng 0.1 2.0) :d (uniform rng 0.1 2.0)})}
   :epitrochoid {:make epitrochoid
                 :defaults (fn [rng] {:R (uniform rng 0.5 2.0) :r (uniform rng 0.1 2.0) :d (uniform rng 0.1 2.0)})}
   :rose {:make rose :defaults (fn [rng] {:a 1.0 :k (maybe-integer rng 0.7 0.5 8.0)})}
   :archimedean-spiral {:make archimedean-spiral :defaults (fn [rng] {:a (uniform rng 0.0 1.0) :b (uniform rng 0.05 0.5)})}
   :logarithmic-spiral {:make logarithmic-spiral :defaults (fn [rng] {:a 1.0 :b (signed rng 0.05 0.3)})}
   :lemniscate {:make lemniscate :defaults (fn [_] {:a 1.0})}
   :limacon {:make limacon :defaults (fn [rng] {:a 1.0 :b (uniform rng 0.0 2.0)})}
   :butterfly {:make butterfly :defaults (fn [_] {:a 1.0})}
   :cycloid {:make cycloid :defaults (fn [_] {:r 1.0})}})

(def curves-list
  "Sorted list of the curve names (keywords) accepted by [[curve]] and [[parametrization]]."
  (sort (keys registry)))

(defn- entry
  [k]
  (or (registry k)
      (throw (ex-info (str "Unknown curve: " k ".") {:curve k}))))

(defn parametrization
  "Returns the complete parameter map of the curve `k`: the given `params` with the missing keys filled with defaults.

  - `k`: a curve name, one of [[curves-list]].
  - `params` (optional map): parameters to keep; a key with `nil` counts as missing. `:rng` (a generator, see [[fastmath.random/rng]]) draws the random defaults; without it a fresh, unseeded generator is created.

  Defaults are fixed for most sizes (e.g. `:a`, `:b` = 1) and random for the shape parameters and for a few sizes (`:a` of `:archimedean-spiral`, `:a`, `:b` of `:piriform`, `:R`, `:r`, `:d` of the trochoids); see [[curve]] for the parameters and their defaults. Every call draws all random defaults of the curve, also for the given keys, which then override the drawn values: the defaults of the missing keys depend on the generator only, not on which keys are given. Returns a map without `:rng`.

  Throws `ex-info` for an unknown curve name."
  ([k] (parametrization k nil))
  ([k params]
   (let [{:keys [defaults]} (entry k)
         rng (r/ensure-rng (:rng params))
         given (into {} (remove (comp nil? val)) (dissoc params :rng))]
     (merge (defaults rng) given))))

(defn curve
  "Returns the curve `k` as a function of the parameter `t` (radians for the periodic curves) returning a `Vec2`.

  - `k`: a curve name, one of [[curves-list]].
  - `params` (optional map): parameters of the curve, completed by [[parametrization]] (also its `:rng`).

  Curves and parameters (random defaults in brackets):

  - `:archimedean-spiral` - `r(t) = a + b t` in polar form; `:a` [0, 1], `:b` [0.05, 0.5]. Not closed.
  - `:astroid` - `(a cos^3 t, a sin^3 t)`; `:a` = 1.
  - `:astroid-pedal-curve`, `:cardioid-pedal-curve` - pedal curves of the astroid and of the cardioid `r(t) = a (1 - cos t)` (polar form) with respect to the point `(x0, y0)`; `:a` = 1, `:x0`, `:y0` [-4, 4], half of the time integers.
  - `:butterfly` - Fay's butterfly, `r(t) = a (e^cos t - 2 cos 4t - sin^5(t/12))`, drawn as `(r sin t, r cos t)`; `:a` = 1. Closed over `[0, 24π]`.
  - `:cycloid` - the path of a point on a rolling wheel, `(r (t - sin t), r (1 - cos t))`; `:r` = 1. Not closed.
  - `:epitrochoid` - the point at distance `d` from the centre of a circle of radius `r` rolling outside a circle of radius `R`; `:R` [0.5, 2], `:r` [0.1, 2], `:d` [0.1, 2]. `d = r` gives an epicycloid (`R = r`: the cardioid). Closed when `R/r` is rational.
  - `:hypotrochoid` - the point at distance `d` from the centre of a circle of radius `r` rolling inside a circle of radius `R`; `:R` [0.5, 2], `:r` [0.1, 2], `:d` [0.1, 2]. Closed when `R/r` is rational.
  - `:lemniscate` - the lemniscate of Bernoulli, a figure eight, `(a cos t, a sin t cos t) / (1 + sin^2 t)`; `:a` = 1.
  - `:limacon` - `r(t) = b + a cos t` in polar form; `:a` = 1, `:b` [0, 2]. `b = a` gives the cardioid, `b < a` an inner loop.
  - `:lissajous` - `(a cos(kx t + delta), b sin(ky t))`; `:a`, `:b` = 1, `:kx`, `:ky` [0.1, 8], mostly integers, `:delta` = 0.
  - `:logarithmic-spiral` - `r(t) = a e^(b t)` in polar form; `:a` = 1, `:b` ±[0.05, 0.3]. Not closed.
  - `:piriform` - the pear curve `(a (1 + sin t), b (1 + sin t) cos t)`; `:a`, `:b` ±[0.5, 1.5].
  - `:rose` - the rhodonea `r(t) = a cos(k t)` in polar form; `:a` = 1, `:k` [0.5, 8], mostly integers (an integer `k` gives `k` petals when odd, `2k` when even).
  - `:superellipse` - the Lamé curve `|x/a|^n + |y/b|^n = 1`, as `(a sgn(cos t) |cos t|^(2/n), b sgn(sin t) |sin t|^(2/n))`; `:a`, `:b` = 1, `:n` [0.2, 5] (2 is the ellipse, below 1 a star, large a rectangle).
  - `:superellipse-general` - `|x/a|^nx + |y/b|^ny = 1`; `:nx`, `:ny` [0.2, 5].
  - `:superformula` - the Gielis curve in polar form `r(t) = (|cos(m t/4)/a|^n2 + |sin(m t/4)/b|^n3)^(-1/n1)`; `:a`, `:b` = 1, `:m` ±[0.01, 2π], `:n1` [0.5, 5], `:n2`, `:n3` [-5, 5].
  - `:superformula-general` - the same with separate `:y` and `:z` instead of `m` in the cosine and the sine terms; `:y`, `:z` ±[0.01, 2π], `:n1` [0.5, 5], `:n2` [-5, 5], `:n3` [-5, -0.2].

  The random ranges keep the periodic curves bounded; other values of the superformula exponents can make the radius infinite. A negative `n2` (`n3`) makes the radius `0` where the cosine (sine) term vanishes, so the curve passes through the origin; with the random defaults of `:superformula-general` (`n3 < 0`) it always does, at `t = 0` among others.

  Throws `ex-info` for an unknown curve name."
  ([k] (curve k nil))
  ([k params]
   ((:make (entry k)) (parametrization k params))))

(defn mult
  "Elementwise product of the points of curves `c1` and `c2`: a curve `t -> c1(t) * c2(t)`."
  [c1 c2]
  (fn [^double t]
    (v/emult (c1 t) (c2 t))))

(defn add
  "Sum of the points of curves `c1` and `c2`: a curve `t -> c1(t) + c2(t)`."
  [c1 c2]
  (fn [^double t]
    (v/add (c1 t) (c2 t))))
