(ns fastmath.efloat
  "Floating point numbers with a guaranteed enclosure of the rounding error (interval arithmetic).

  An `EFloat` carries the value `v` computed in ordinary floating point and an interval `[low, high]` that contains the exact real result of the same computation on the exact inputs. Every operation computes its bounds in round-to-nearest and moves them outward by its maximal rounding error (one ulp for the arithmetic, more for the functions of `java.lang.Math`, by their documented accuracy), so the enclosure holds for any chain of operations, at the price of a few ulps of excess width per operation. When a variable appears more than once in an expression, the interval does not know that both copies are equal (`(sub x x)` is not zero), so the bounds can be much wider than the actual error.

  The design follows `EFloat` from pbrt-v3 (the separate value `v`) and `Interval` from pbrt-v4 (the operations), where it makes ray-shape intersection tests robust.

  - Construction and access: [[efloat]], [[->double]], [[lower-bound]], [[upper-bound]], [[mid-point]], [[width]], [[absolute-error]], [[relative-error]], [[equals?]], [[in-range?]].
  - Arithmetic: [[add]], [[sub]], [[mul]], [[div]], [[neg]], [[addf]], [[subf]], [[mulf]], [[divf]], [[fma]], [[difference-of-products]], [[sum-of-products]].
  - Powers and logarithms: [[sq]], [[sqrt]], [[cbrt]], [[fpow]], [[pow]], [[exp]], [[expm1]], [[log]], [[log1p]], [[hypot]], [[abs]].
  - Trigonometric and hyperbolic: [[sin]], [[cos]], [[tan]], [[asin]], [[acos]], [[atan]], [[sinh]], [[cosh]], [[tanh]], [[asinh]], [[acosh]], [[atanh]].
  - Order: [[min]], [[max]], [[floor]], [[ceil]].
  - Equations: [[quadratic]]."
  (:refer-clojure :exclude [min max abs])
  (:require [fastmath.core :as m]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defrecord EFloat [^double v ^double low ^double high])

(alter-meta! #'->EFloat assoc :no-doc true :doc
             "Positional constructor of `EFloat`: the value `v` and the bounds `low`, `high`, taken as given (no ordering, no check). Use [[efloat]] instead.")

(alter-meta! #'map->EFloat assoc :no-doc true :arglists '([m]) :doc
             "Map constructor of `EFloat` with keys `:v`, `:low`, `:high` (all required). Use [[efloat]] instead.")

(defrecord Pair [a b])

(alter-meta! #'->Pair assoc :no-doc true :doc
             "Positional constructor of `Pair`, the result of [[quadratic]]: `a` is the smaller root, `b` the larger one.")

(alter-meta! #'map->Pair assoc :no-doc true :arglists '([m]) :doc
             "Map constructor of `Pair`, the result of [[quadratic]], with keys `:a` (smaller root) and `:b` (larger root).")

;; helpers: operation in round-to-nearest, then one ulp outward

(defn- add+ ^double [^double a ^double b] (m/next-double (m/+ a b)))
(defn- add- ^double [^double a ^double b] (m/prev-double (m/+ a b)))
(defn- sub+ ^double [^double a ^double b] (m/next-double (m/- a b)))
(defn- sub- ^double [^double a ^double b] (m/prev-double (m/- a b)))
(defn- mul+ ^double [^double a ^double b] (m/next-double (m/* a b)))
(defn- mul- ^double [^double a ^double b] (m/prev-double (m/* a b)))
(defn- div+ ^double [^double a ^double b] (m/next-double (m// a b)))
(defn- div- ^double [^double a ^double b] (m/prev-double (m// a b)))
(defn- sqrt+ ^double [^double a] (m/next-double (m/sqrt a)))
(defn- sqrt- ^double [^double a] (m/prev-double (m/sqrt a)))
(defn- fma+ ^double [^double a ^double b ^double c] (m/next-double (if (or (m/zero? a) (m/zero? b)) c (m/fma a b c))))
(defn- fma- ^double [^double a ^double b ^double c] (m/prev-double (if (or (m/zero? a) (m/zero? b)) c (m/fma a b c))))

;; bounds of products and quotients with infinite bounds: 0 * inf is 0 (the zero bound is attained),
;; inf / inf is the end of its range (0 or inf with the sign of the quotient), a NaN bound is unbounded

(defn- bound* ^double [^double a ^double b] (if (or (m/zero? a) (m/zero? b)) 0.0 (m/* a b)))

(defn- same-sign? [^double a ^double b] (m/pos? (m/* (m/signum a) (m/signum b))))

(defn- bound-div-low ^double [^double a ^double b]
  (let [q (m// a b)] (if (m/nan? q) (if (same-sign? a b) 0.0 ##-Inf) q)))

(defn- bound-div-high ^double [^double a ^double b]
  (let [q (m// a b)] (if (m/nan? q) (if (same-sign? a b) ##Inf 0.0) q)))

(defn- low-or-unbounded ^double [^double x] (if (m/nan? x) ##-Inf x))
(defn- high-or-unbounded ^double [^double x] (if (m/nan? x) ##Inf x))

;; java.lang.Math functions: the documented error (at most 1 ulp, 2.5 ulps for sinh, cosh, tanh) is covered by
;; moving the bound 2 (3) ulps outward; one step is not enough below a power of two, where the next ulp is half.

(def ^{:private true :const true :tag 'long} math-steps 2)
(def ^{:private true :const true :tag 'long} hyperbolic-steps 3)

(defn- step-down
  "`x` moved `n` ulps down."
  ^double [^double x ^long n]
  (loop [x x n n] (if (m/zero? n) x (recur (m/prev-double x) (m/dec n)))))

(defn- step-up
  "`x` moved `n` ulps up."
  ^double [^double x ^long n]
  (loop [x x n n] (if (m/zero? n) x (recur (m/next-double x) (m/dec n)))))

(defn efloat
  "Creates an `EFloat` from a value, a value with an absolute error, or a value with bounds.

  Parameters:

  - `v` (double): the value; alone it gives the exact interval `[v, v]`.
  - `err` (double): the absolute error of `v`; the interval is `[v - |err|, v + |err|]` rounded outward. Zero gives the exact interval.
  - `low`, `high` (doubles): the bounds, ordered if given in reverse. `v` is not checked against them.

  Returns an `EFloat` record with fields `:v`, `:low`, `:high`.

  See also [[->double]], [[lower-bound]], [[upper-bound]]."
  (^EFloat [^double v] (EFloat. v v v))
  (^EFloat [^double v ^double err]
   (if (m/zero? err)
     (EFloat. v v v)
     (let [err (m/abs err)]
       (EFloat. v (sub- v err) (add+ v err)))))
  (^EFloat [^double v ^double low ^double high]
   (EFloat. v (m/min low high) (m/max low high))))

(defn upper-bound
  "Returns the upper bound `high` of `ev`.

  See also [[lower-bound]], [[width]]."
  ^double [^EFloat ev] (.high ev))

(defn lower-bound
  "Returns the lower bound `low` of `ev`.

  See also [[upper-bound]], [[width]]."
  ^double [^EFloat ev] (.low ev))

(defn mid-point
  "Returns the middle of the interval `[low, high]` of `ev`, which may differ from the value `v`.

  See also [[->double]], [[width]]."
  ^double [^EFloat ev] (m/+ (m/* 0.5 (.low ev)) (m/* 0.5 (.high ev))))

(defn width
  "Returns the width `high - low` of `ev`, rounded to nearest. Infinite for an unbounded interval.

  See also [[absolute-error]], [[mid-point]]."
  ^double [^EFloat ev] (m/- (.high ev) (.low ev)))

(defn ->double
  "Returns the value `v` of `ev`, the result of the computation in ordinary floating point.

  See also [[mid-point]], [[efloat]]."
  ^double [^EFloat ev] (.v ev))

(defn absolute-error
  "Returns a bound on the absolute error of the value `v`: the larger distance from `v` to a bound, rounded up.

  See also [[relative-error]], [[width]]."
  ^double [^EFloat ev]
  (m/next-double (m/max (m/abs (m/- (.high ev) (.v ev)))
                        (m/abs (m/- (.v ev) (.low ev))))))

(defn relative-error
  "Returns a bound on the relative error of the value `v`: [[absolute-error]] divided by `|v|`.

  When `v` is zero the result is `##Inf`, or `NaN` for an exact zero.

  See also [[absolute-error]]."
  ^double [^EFloat ev]
  (m/next-double (m// (m/max (m/abs (m/- (.high ev) (.v ev)))
                             (m/abs (m/- (.v ev) (.low ev))))
                      (m/abs (.v ev)))))

(defn equals?
  "Returns true when `ev` is exactly the number `v`: both bounds equal `v`.

  See also [[in-range?]]."
  [^EFloat ev ^double v]
  (and (m/== v (.low ev))
       (m/== v (.high ev))))

(defn in-range?
  "Returns true when the number `v` lies in `[low, high]` of `ev` (bounds included).

  See also [[equals?]]."
  [^EFloat ev ^double v]
  (and (m/>= v (.low ev))
       (m/<= v (.high ev))))

(defn neg
  "Negates `ev`; exact.

  See also [[sub]], [[abs]]."
  ^EFloat [^EFloat ev] (EFloat. (m/- (.v ev)) (m/- (.high ev)) (m/- (.low ev))))

(defn add
  "Adds two `EFloat`s.

  See also [[addf]], [[sub]], [[sum-of-products]]."
  ^EFloat [^EFloat ev1 ^EFloat ev2]
  (EFloat. (m/+ (.v ev1) (.v ev2)) (add- (.low ev1) (.low ev2)) (add+ (.high ev1) (.high ev2))))

(defn sub
  "Subtracts `ev2` from `ev1`.

  The bounds are `[low1 - high2, high1 - low2]`, so `(sub x x)` contains zero but is as wide as twice `x`.

  See also [[subf]], [[add]], [[difference-of-products]]."
  ^EFloat [^EFloat ev1 ^EFloat ev2]
  (EFloat. (m/- (.v ev1) (.v ev2)) (sub- (.low ev1) (.high ev2)) (sub+ (.high ev1) (.low ev2))))

(defn mul
  "Multiplies two `EFloat`s.

  The bounds are the smallest and the largest product of the bounds. `(mul x x)` is wider than [[sq]] when `x` contains zero.

  See also [[mulf]], [[sq]], [[fma]]."
  ^EFloat [^EFloat ev1 ^EFloat ev2]
  (let [m1 (bound* (.low ev1) (.low ev2))
        m2 (bound* (.high ev1) (.low ev2))
        m3 (bound* (.low ev1) (.high ev2))
        m4 (bound* (.high ev1) (.high ev2))]
    (EFloat. (m/* (.v ev1) (.v ev2))
             (m/prev-double (m/min m1 m2 m3 m4))
             (m/next-double (m/max m1 m2 m3 m4)))))

(defn div
  "Divides `ev1` by `ev2`.

  When `ev2` contains zero (bounds included) the bounds are `[##-Inf, ##Inf]`; the value is still `v1 / v2`.

  See also [[divf]], [[mul]]."
  ^EFloat [^EFloat ev1 ^EFloat ev2]
  (let [v (m// (.v ev1) (.v ev2))]
    (if (in-range? ev2 0.0)
      (EFloat. v ##-Inf ##Inf)
      (let [l1 (bound-div-low (.low ev1) (.low ev2))
            l2 (bound-div-low (.high ev1) (.low ev2))
            l3 (bound-div-low (.low ev1) (.high ev2))
            l4 (bound-div-low (.high ev1) (.high ev2))
            h1 (bound-div-high (.low ev1) (.low ev2))
            h2 (bound-div-high (.high ev1) (.low ev2))
            h3 (bound-div-high (.low ev1) (.high ev2))
            h4 (bound-div-high (.high ev1) (.high ev2))]
        (EFloat. v
                 (m/prev-double (m/min l1 l2 l3 l4))
                 (m/next-double (m/max h1 h2 h3 h4)))))))

(defn sq
  "Squares `ev`. The lower bound is zero when `ev` contains zero, which makes it tighter than `(mul ev ev)`.

  See also [[mul]], [[sqrt]]."
  ^EFloat [^EFloat ev]
  (let [alow (m/abs (.low ev))
        ahigh (m/abs (.high ev))
        amin (m/min alow ahigh)
        amax (m/max alow ahigh)
        v (m/* (.v ev) (.v ev))]
    (if (in-range? ev 0.0)
      (EFloat. v 0.0 (mul+ amax amax))
      (EFloat. v (mul- amin amin) (mul+ amax amax)))))

(defn sqrt
  "Square root of `ev`.

  The negative part of the interval is ignored: the lower bound is at least zero. An interval entirely below zero gives `NaN` bounds.

  See also [[sq]], [[cbrt]], [[pow]]."
  ^EFloat [^EFloat ev]
  (let [v (Math/sqrt (.v ev))]
    (if (m/neg? (.high ev))
      (EFloat. v ##NaN ##NaN)
      (EFloat. v (m/max 0.0 (sqrt- (m/max 0.0 (.low ev)))) (sqrt+ (.high ev))))))

(defn fma
  "Fused multiply-add `ev1 * ev2 + ev3`, each bound computed with a single rounding.

  See also [[mul]], [[add]], [[difference-of-products]]."
  ^EFloat [^EFloat ev1 ^EFloat ev2 ^EFloat ev3]
  (let [low (m/min (fma- (.low ev1) (.low ev2) (.low ev3))
                   (fma- (.high ev1) (.low ev2) (.low ev3))
                   (fma- (.low ev1) (.high ev2) (.low ev3))
                   (fma- (.high ev1) (.high ev2) (.low ev3)))
        high (m/max (fma+ (.low ev1) (.low ev2) (.high ev3))
                    (fma+ (.high ev1) (.low ev2) (.high ev3))
                    (fma+ (.low ev1) (.high ev2) (.high ev3))
                    (fma+ (.high ev1) (.high ev2) (.high ev3)))]
    (EFloat. (m/fma (.v ev1) (.v ev2) (.v ev3)) (low-or-unbounded low) (high-or-unbounded high))))

;; corner i of the product box x*y: x bound i&1, y bound i>>1 (as pbrt-v4)

(defn- x-corner ^double [^EFloat x ^long i] (if (m/even? i) (.low x) (.high x)))
(defn- y-corner ^double [^EFloat y ^long i] (if (m/< i 2) (.low y) (.high y)))

(defn- extreme-corner
  "Index of the corner with the smallest (`sign` 1.0) or the largest (`sign` -1.0) exact product; ties of the rounded products are resolved exactly."
  ^long [^EFloat x ^EFloat y ^double sign]
  (loop [i 1 best 0 best-p (m/* sign (m/* (x-corner x 0) (y-corner y 0)))]
    (if (m/== i 4)
      best
      (let [p (m/* sign (m/* (x-corner x i) (y-corner y i)))]
        (if (or (m/< p best-p)
                (and (m/== p best-p)
                     (m/neg? (m/* sign (m/difference-of-products (x-corner x i) (y-corner y i)
                                                                 (x-corner x best) (y-corner y best))))))
          (recur (m/inc i) i p)
          (recur (m/inc i) best best-p))))))

(defn difference-of-products
  "Computes `a * b - c * d` with each bound accurate to a few ulps, also when the two products nearly cancel.

  Tighter than `(sub (mul a b) (mul c d))`, whose width is driven by the size of the products rather than by their difference.

  See also [[sum-of-products]], [[fma]], [[quadratic]]."
  ^EFloat [^EFloat a ^EFloat b ^EFloat c ^EFloat d]
  (let [ab-low (extreme-corner a b 1.0)
        ab-high (extreme-corner a b -1.0)
        cd-low (extreme-corner c d 1.0)
        cd-high (extreme-corner c d -1.0)
        low (m/difference-of-products (x-corner a ab-low) (y-corner b ab-low)
                                      (x-corner c cd-high) (y-corner d cd-high))
        high (m/difference-of-products (x-corner a ab-high) (y-corner b ab-high)
                                       (x-corner c cd-low) (y-corner d cd-low))]
    (EFloat. (m/difference-of-products (.v a) (.v b) (.v c) (.v d))
             (low-or-unbounded (m/prev-double (m/prev-double low)))
             (high-or-unbounded (m/next-double (m/next-double high))))))

(defn sum-of-products
  "Computes `a * b + c * d` with each bound accurate to a few ulps, also when the two products nearly cancel.

  See also [[difference-of-products]], [[fma]]."
  ^EFloat [^EFloat a ^EFloat b ^EFloat c ^EFloat d]
  (difference-of-products a b (neg c) d))

(defn abs
  "Absolute value of `ev`. The lower bound is zero when `ev` contains zero.

  See also [[neg]], [[sq]]."
  ^EFloat [^EFloat ev]
  (cond
    (m/>= (.low ev) 0.0) ev
    (m/<= (.high ev) 0.0) (neg ev)
    :else (EFloat. (m/abs (.v ev)) 0.0 (m/max (m/- (.low ev)) (.high ev)))))

(defn acos
  "Arc cosine of `ev`, in `[0, π]`.

  The interval is clipped to `[-1, 1]`; an interval entirely outside gives `NaN` bounds.

  See also [[cos]], [[asin]]."
  ^EFloat [^EFloat ev]
  (let [v (Math/acos (.v ev))]
    (if (or (m/< (.high ev) -1.0) (m/> (.low ev) 1.0))
      (EFloat. v ##NaN ##NaN)
      (EFloat. v
               (m/max 0.0 (step-down (Math/acos (m/min 1.0 (.high ev))) math-steps))
               (step-up (Math/acos (m/max -1.0 (.low ev))) math-steps)))))

(defn asin
  "Arc sine of `ev`, in `[-π/2, π/2]`.

  The interval is clipped to `[-1, 1]`; an interval entirely outside gives `NaN` bounds.

  See also [[sin]], [[acos]]."
  ^EFloat [^EFloat ev]
  (let [v (Math/asin (.v ev))]
    (if (or (m/< (.high ev) -1.0) (m/> (.low ev) 1.0))
      (EFloat. v ##NaN ##NaN)
      (EFloat. v
               (step-down (Math/asin (m/max -1.0 (.low ev))) math-steps)
               (step-up (Math/asin (m/min 1.0 (.high ev))) math-steps)))))

(defn atan
  "Arc tangent of `ev`, in `(-π/2, π/2)`.

  See also [[tan]]."
  ^EFloat [^EFloat ev]
  (EFloat. (Math/atan (.v ev))
           (step-down (Math/atan (.low ev)) math-steps)
           (step-up (Math/atan (.high ev)) math-steps)))

(defn- contains-period-point?
  "Conservative test whether `[l, h]` may contain `x0 + k period` for an integer `k`."
  [^double l ^double h ^double x0 ^double period]
  (let [u (m// (m/- l x0) period)
        w (m// (m/- h x0) period)
        e (m/* 1.0e-15 (m/+ 1.0 (m/+ (m/abs u) (m/abs w))))]
    (m/>= (m/floor (m/+ w e)) (m/- u e))))

(defn- periodic-low
  "Lower bound of `sin` or `cos` over `[l, h]` from the smaller end value `f` and the position `x-min` of the minimum within a period."
  ^double [^double l ^double h ^double f ^double x-min]
  (let [d (m/- h l)]
    (cond
      (m/nan? d) ##NaN
      (or (m/>= d m/TWO_PI)
          (and (m/pos? d) (contains-period-point? l h x-min m/TWO_PI))) -1.0
      :else (m/max -1.0 (step-down f math-steps)))))

(defn- periodic-high
  "Upper bound of `sin` or `cos` over `[l, h]` from the larger end value `f` and the position `x-max` of the maximum within a period."
  ^double [^double l ^double h ^double f ^double x-max]
  (let [d (m/- h l)]
    (cond
      (m/nan? d) ##NaN
      (or (m/>= d m/TWO_PI)
          (and (m/pos? d) (contains-period-point? l h x-max m/TWO_PI))) 1.0
      :else (m/min 1.0 (step-up f math-steps)))))

(defn sin
  "Sine of `ev`, for any interval on the real line.

  An interval of width `2π` or more, or an unbounded one, gives `[-1, 1]`.

  See also [[cos]]."
  ^EFloat [^EFloat ev]
  (let [l (.low ev) h (.high ev) fl (Math/sin l) fh (Math/sin h)]
    (EFloat. (Math/sin (.v ev))
             (periodic-low l h (m/min fl fh) m/-HALF_PI)
             (periodic-high l h (m/max fl fh) m/HALF_PI))))

(defn cos
  "Cosine of `ev`, for any interval on the real line.

  An interval of width `2π` or more, or an unbounded one, gives `[-1, 1]`.

  See also [[sin]], [[acos]]."
  ^EFloat [^EFloat ev]
  (let [l (.low ev) h (.high ev) fl (Math/cos l) fh (Math/cos h)]
    (EFloat. (Math/cos (.v ev))
             (periodic-low l h (m/min fl fh) m/PI)
             (periodic-high l h (m/max fl fh) 0.0))))

(defn tan
  "Tangent of `ev`, for any interval on the real line.

  An interval that may contain a pole (`π/2 + kπ`), or of width `π` or more, gives `[##-Inf, ##Inf]`.

  See also [[atan]], [[sin]], [[cos]]."
  ^EFloat [^EFloat ev]
  (let [l (.low ev) h (.high ev) v (Math/tan (.v ev)) d (m/- h l)]
    (cond
      (m/nan? d) (EFloat. v ##NaN ##NaN)
      (or (m/>= d m/PI)
          (and (m/pos? d) (contains-period-point? l h m/HALF_PI m/PI))) (EFloat. v ##-Inf ##Inf)
      :else (EFloat. v (step-down (Math/tan l) math-steps) (step-up (Math/tan h) math-steps)))))

(defn addf
  "Adds the number `v` to `ev`.

  See also [[add]]."
  ^EFloat [^EFloat ev ^double v] (add ev (EFloat. v v v)))

(defn subf
  "Subtracts the number `v` from `ev`.

  See also [[sub]]."
  ^EFloat [^EFloat ev ^double v] (sub ev (EFloat. v v v)))

(defn mulf
  "Multiplies `ev` by the number `v`.

  See also [[mul]]."
  ^EFloat [^EFloat ev ^double v]
  (cond
    (m/zero? v) (EFloat. (m/* (.v ev) v) 0.0 0.0)
    (m/pos? v) (EFloat. (m/* (.v ev) v) (mul- (.low ev) v) (mul+ (.high ev) v))
    :else (EFloat. (m/* (.v ev) v) (mul- (.high ev) v) (mul+ (.low ev) v))))

(defn divf
  "Divides `ev` by the number `v`. Division by zero gives the bounds `[##-Inf, ##Inf]`.

  See also [[div]]."
  ^EFloat [^EFloat ev ^double v]
  (cond
    (m/zero? v) (EFloat. (m// (.v ev) v) ##-Inf ##Inf)
    (m/pos? v) (EFloat. (m// (.v ev) v) (div- (.low ev) v) (div+ (.high ev) v))
    :else (EFloat. (m// (.v ev) v) (div- (.high ev) v) (div+ (.low ev) v))))

;; exponential, logarithmic and power functions

(defn exp
  "Exponential `e^x` of `ev`.

  See also [[expm1]], [[log]], [[pow]]."
  ^EFloat [^EFloat ev]
  (EFloat. (Math/exp (.v ev))
           (m/max 0.0 (step-down (Math/exp (.low ev)) math-steps))
           (step-up (Math/exp (.high ev)) math-steps)))

(defn expm1
  "`e^x - 1` of `ev`, accurate for `x` near zero.

  See also [[exp]], [[log1p]]."
  ^EFloat [^EFloat ev]
  (EFloat. (Math/expm1 (.v ev))
           (m/max -1.0 (step-down (Math/expm1 (.low ev)) math-steps))
           (step-up (Math/expm1 (.high ev)) math-steps)))

(defn log
  "Natural logarithm of `ev`.

  The negative part of the interval is ignored; an interval reaching zero has the lower bound `##-Inf`, one entirely below zero gives `NaN` bounds.

  See also [[log1p]], [[exp]]."
  ^EFloat [^EFloat ev]
  (let [v (Math/log (.v ev))]
    (if (m/neg? (.high ev))
      (EFloat. v ##NaN ##NaN)
      (EFloat. v
               (step-down (Math/log (m/max 0.0 (.low ev))) math-steps)
               (step-up (Math/log (m/max 0.0 (.high ev))) math-steps)))))

(defn log1p
  "`ln(1 + x)` of `ev`, accurate for `x` near zero.

  The part of the interval below `-1` is ignored; an interval reaching `-1` has the lower bound `##-Inf`, one entirely below `-1` gives `NaN` bounds.

  See also [[log]], [[expm1]]."
  ^EFloat [^EFloat ev]
  (let [v (Math/log1p (.v ev))]
    (if (m/< (.high ev) -1.0)
      (EFloat. v ##NaN ##NaN)
      (EFloat. v
               (step-down (Math/log1p (m/max -1.0 (.low ev))) math-steps)
               (step-up (Math/log1p (.high ev)) math-steps)))))

(defn- magnitude-low
  "Smallest `|x|` over `ev`: zero when `ev` contains zero."
  ^double [^EFloat ev]
  (if (in-range? ev 0.0) 0.0 (m/min (m/abs (.low ev)) (m/abs (.high ev)))))

(defn- magnitude-high
  "Largest `|x|` over `ev`."
  ^double [^EFloat ev]
  (m/max (m/abs (.low ev)) (m/abs (.high ev))))

(defn- math-pow ^double [^double x ^double y] (Math/pow x y))

;; |n| > 2^53 is not a double: x^n lies between the powers at the neighbouring doubles of n

(def ^{:private true :const true :tag 'long} exact-exponent-limit (bit-shift-left 1 53))

(defn- magnitude-pow-low
  "Lower bound of `|x|^n` before the outward step."
  ^double [^double x ^long n]
  (let [a (m/abs x) y (double n)]
    (if (m/<= (m/abs n) exact-exponent-limit)
      (math-pow a y)
      (m/min (math-pow a (m/prev-double y)) (math-pow a (m/next-double y))))))

(defn- magnitude-pow-high
  "Upper bound of `|x|^n` before the outward step."
  ^double [^double x ^long n]
  (let [a (m/abs x) y (double n)]
    (if (m/<= (m/abs n) exact-exponent-limit)
      (math-pow a y)
      (m/max (math-pow a (m/prev-double y)) (math-pow a (m/next-double y))))))

(defn- negative-odd-power? [^double x ^long n] (and (m/neg? x) (m/odd? n)))

(defn- int-pow-low
  "Lower bound of `x^n` before the outward step."
  ^double [^double x ^long n]
  (if (negative-odd-power? x n) (m/- (magnitude-pow-high x n)) (magnitude-pow-low x n)))

(defn- int-pow-high
  "Upper bound of `x^n` before the outward step."
  ^double [^double x ^long n]
  (if (negative-odd-power? x n) (m/- (magnitude-pow-low x n)) (magnitude-pow-high x n)))

(defn fpow
  "Integer power `x^n` of `ev`, for any `long` exponent.

  Tighter than repeated [[mul]]: an even power of an interval containing zero starts at zero, as [[sq]]. A negative odd power of an interval containing zero gives `[##-Inf, ##Inf]`; `n = 0` gives exactly 1.

  Parameters:

  - `ev` (EFloat): the base.
  - `n` (long): the exponent.

  See also [[pow]], [[sq]], `fastmath.core/fpow`."
  ^EFloat [^EFloat ev ^long n]
  (let [v (let [x (.v ev) p (math-pow (m/abs x) (double n))] (if (negative-odd-power? x n) (m/- p) p))]
    (cond
      (m/zero? n) (EFloat. v 1.0 1.0)
      (m/even? n) (let [lo (magnitude-low ev) hi (magnitude-high ev)]
                    (EFloat. v
                             (m/max 0.0 (step-down (m/min (magnitude-pow-low lo n) (magnitude-pow-low hi n)) math-steps))
                             (step-up (m/max (magnitude-pow-high lo n) (magnitude-pow-high hi n)) math-steps)))
      (m/pos? n) (EFloat. v
                          (step-down (int-pow-low (.low ev) n) math-steps)
                          (step-up (int-pow-high (.high ev) n) math-steps))
      (in-range? ev 0.0) (EFloat. v ##-Inf ##Inf)
      :else (EFloat. v
                     (step-down (int-pow-low (.high ev) n) math-steps)
                     (step-up (int-pow-high (.low ev) n) math-steps)))))

(defn- corner-pow
  "`x^y` at a corner of the bounds, `1` for `x = 1` (also with an infinite `y`)."
  ^double [^double x ^double y]
  (if (m/== x 1.0) 1.0 (math-pow x y)))

(defn pow
  "Real power `x^y` of two `EFloat`s.

  The negative part of the base is ignored; a base entirely below zero gives `NaN` bounds. A base reaching zero with an exponent reaching below zero has the upper bound `##Inf`.

  Parameters:

  - `base` (EFloat): `x`.
  - `exponent` (EFloat): `y`.

  See also [[fpow]], [[exp]], [[sqrt]]."
  ^EFloat [^EFloat base ^EFloat exponent]
  (let [v (math-pow (.v base) (.v exponent))]
    (if (m/neg? (.high base))
      (EFloat. v ##NaN ##NaN)
      (let [xl (m/+ 0.0 (m/max 0.0 (.low base))) xh (m/+ 0.0 (m/max 0.0 (.high base))) ;; + 0.0 turns -0.0 into 0.0
            yl (.low exponent) yh (.high exponent)
            p1 (corner-pow xl yl) p2 (corner-pow xh yl) p3 (corner-pow xl yh) p4 (corner-pow xh yh)]
        (EFloat. v
                 (m/max 0.0 (step-down (m/min p1 p2 p3 p4) math-steps))
                 (step-up (m/max p1 p2 p3 p4) math-steps))))))

(defn cbrt
  "Cube root of `ev`, defined for negative values too.

  See also [[sqrt]], [[fpow]]."
  ^EFloat [^EFloat ev]
  (EFloat. (Math/cbrt (.v ev))
           (step-down (Math/cbrt (.low ev)) math-steps)
           (step-up (Math/cbrt (.high ev)) math-steps)))

(defn hypot
  "`sqrt(x² + y²)` of two `EFloat`s, without overflow or underflow of the squares.

  See also [[sq]], [[sqrt]]."
  ^EFloat [^EFloat ev1 ^EFloat ev2]
  (EFloat. (Math/hypot (.v ev1) (.v ev2))
           (m/max 0.0 (step-down (Math/hypot (magnitude-low ev1) (magnitude-low ev2)) math-steps))
           (step-up (Math/hypot (magnitude-high ev1) (magnitude-high ev2)) math-steps)))

;; hyperbolic functions

(defn sinh
  "Hyperbolic sine of `ev`.

  See also [[cosh]], [[tanh]], [[asinh]]."
  ^EFloat [^EFloat ev]
  (EFloat. (Math/sinh (.v ev))
           (step-down (Math/sinh (.low ev)) hyperbolic-steps)
           (step-up (Math/sinh (.high ev)) hyperbolic-steps)))

(defn cosh
  "Hyperbolic cosine of `ev`, at least 1; the lower bound is 1 when `ev` contains zero.

  See also [[sinh]], [[acosh]]."
  ^EFloat [^EFloat ev]
  (EFloat. (Math/cosh (.v ev))
           (m/max 1.0 (step-down (Math/cosh (magnitude-low ev)) hyperbolic-steps))
           (step-up (Math/cosh (magnitude-high ev)) hyperbolic-steps)))

(defn tanh
  "Hyperbolic tangent of `ev`, in `[-1, 1]`.

  See also [[sinh]], [[atanh]]."
  ^EFloat [^EFloat ev]
  (EFloat. (Math/tanh (.v ev))
           (m/max -1.0 (step-down (Math/tanh (.low ev)) hyperbolic-steps))
           (m/min 1.0 (step-up (Math/tanh (.high ev)) hyperbolic-steps))))

;; inverse hyperbolic functions: java.lang.Math has none, the value at a bound is an EFloat expression without
;; overflow or cancellation, evaluated at the exact bound

(defn- asinh-nonneg
  "`asinh(x)` for an exact `x >= 0`."
  ^EFloat [^double x]
  (let [ex (efloat x)]
    (if (m/< x 1.0)
      (log1p (add ex (div (sq ex) (addf (sqrt (addf (sq ex) 1.0)) 1.0))))
      (add (log ex) (log1p (sqrt (addf (sq (div (efloat 1.0) ex)) 1.0)))))))

(defn- asinh-low ^double [^double x]
  (if (m/neg? x) (m/- (upper-bound (asinh-nonneg (m/- x)))) (lower-bound (asinh-nonneg x))))

(defn- asinh-high ^double [^double x]
  (if (m/neg? x) (m/- (lower-bound (asinh-nonneg (m/- x)))) (upper-bound (asinh-nonneg x))))

(defn asinh
  "Inverse hyperbolic sine of `ev`.

  See also [[sinh]]."
  ^EFloat [^EFloat ev]
  (EFloat. (m/asinh (.v ev)) (asinh-low (.low ev)) (asinh-high (.high ev))))

(defn- acosh-from-one
  "`acosh(x)` for an exact `x >= 1`."
  ^EFloat [^double x]
  (if (m/< x 2.0)
    (let [t (efloat (m/- x 1.0))] ;; exact for x in [1, 2]
      (log1p (add t (sqrt (mul t (addf t 2.0))))))
    (let [ex (efloat x)]
      (add (log ex) (log1p (sqrt (sub (efloat 1.0) (sq (div (efloat 1.0) ex)))))))))

(defn acosh
  "Inverse hyperbolic cosine of `ev`, at least 0.

  The part of the interval below 1 is ignored; an interval entirely below 1 gives `NaN` bounds.

  See also [[cosh]]."
  ^EFloat [^EFloat ev]
  (let [v (m/acosh (.v ev))]
    (if (m/< (.high ev) 1.0)
      (EFloat. v ##NaN ##NaN)
      (EFloat. v
               (m/max 0.0 (lower-bound (acosh-from-one (m/max 1.0 (.low ev)))))
               (upper-bound (acosh-from-one (.high ev)))))))

(defn- atanh-nonneg
  "`atanh(x)` for an exact `x` in `[0, 1]`."
  ^EFloat [^double x]
  (if (m/>= x 1.0)
    (efloat ##Inf)
    (mulf (log1p (div (efloat (m/* 2.0 x)) (sub (efloat 1.0) (efloat x)))) 0.5)))

(defn- atanh-low ^double [^double x]
  (if (m/neg? x) (m/- (upper-bound (atanh-nonneg (m/- x)))) (lower-bound (atanh-nonneg x))))

(defn- atanh-high ^double [^double x]
  (if (m/neg? x) (m/- (lower-bound (atanh-nonneg (m/- x)))) (upper-bound (atanh-nonneg x))))

(defn atanh
  "Inverse hyperbolic tangent of `ev`.

  The interval is clipped to `[-1, 1]` (`±1` give `±##Inf`); an interval entirely outside gives `NaN` bounds.

  See also [[tanh]]."
  ^EFloat [^EFloat ev]
  (let [v (m/atanh (.v ev))]
    (if (or (m/< (.high ev) -1.0) (m/> (.low ev) 1.0))
      (EFloat. v ##NaN ##NaN)
      (EFloat. v (atanh-low (m/max -1.0 (.low ev))) (atanh-high (m/min 1.0 (.high ev)))))))

(defn floor
  "Returns the floor of the lower bound of `ev`, a double.

  See also [[ceil]]."
  ^double [^EFloat ev] (m/floor (.low ev)))

(defn ceil
  "Returns the ceiling of the upper bound of `ev`, a double.

  See also [[floor]]."
  ^double [^EFloat ev] (m/ceil (.high ev)))

(defn min
  "Minimum of two `EFloat`s: the value and each bound are the minimum of the corresponding fields.

  See also [[max]]."
  ^EFloat [^EFloat ev1 ^EFloat ev2]
  (EFloat. (m/min (.v ev1) (.v ev2)) (m/min (.low ev1) (.low ev2)) (m/min (.high ev1) (.high ev2))))

(defn max
  "Maximum of two `EFloat`s: the value and each bound are the maximum of the corresponding fields.

  See also [[min]]."
  ^EFloat [^EFloat ev1 ^EFloat ev2]
  (EFloat. (m/max (.v ev1) (.v ev2)) (m/max (.low ev1) (.low ev2)) (m/max (.high ev1) (.high ev2))))

;;

(defn- mulpow2
  ^EFloat [^EFloat ev ^double s]
  (let [low (m/* s (.low ev))
        high (m/* s (.high ev))]
    (EFloat. (m/* s (.v ev)) (m/prev-double (m/min low high)) (m/next-double (m/max low high)))))

(defn quadratic
  "Solves `a t² + b t + c = 0`, returning both roots as `EFloat`s.

  Parameters:

  - `a`, `b`, `c` (EFloat): the coefficients.

  Returns a `Pair` record with the smaller root in `:a` and the larger in `:b` (ordered by lower bound), or `nil` when the lower bound of the discriminant `b² - 4ac` is negative, that is when real roots are not guaranteed. The roots are computed in the stable form `q = -(b ± sqrt(b² - 4ac)) / 2`, `t0 = q / a`, `t1 = c / q`. A root whose divisor contains zero, as when `a` contains zero, is `[##-Inf, ##Inf]`.

  See also [[difference-of-products]], `fastmath.solver/quadratic`."
  ^Pair [^EFloat a ^EFloat b ^EFloat c]
  (let [discrim (difference-of-products b b (mulpow2 a 4.0) c)]
    (when-not (m/neg? (.low discrim))
      (let [root-discrim (sqrt discrim)
            q (if (m/neg? (.v b))
                (mulpow2 (sub b root-discrim) -0.5)
                (mulpow2 (add b root-discrim) -0.5))
            t0 (div q a)
            t1 (div c q)]
        (if (m/> (.low t0) (.low t1))
          (Pair. t1 t0) (Pair. t0 t1))))))

;; https://github.com/mmp/pbrt-v3/blob/master/src/core/efloat.h

;; pbrt source code is Copyright(c) 1998-2016
;; Matt Pharr, Greg Humphreys, and Wenzel Jakob.
;; This file is part of pbrt.
;; Redistribution and use in source and binary forms, with or without
;; modification, are permitted provided that the following conditions are
;; met:
;; - Redistributions of source code must retain the above copyright
;; notice, this list of conditions and the following disclaimer.
;; - Redistributions in binary form must reproduce the above copyright
;; notice, this list of conditions and the following disclaimer in the
;; documentation and/or other materials provided with the distribution.
;; THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
;;     IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
;; TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
;; PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
;; HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
;; SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
;; LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
;; DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
;; THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
;; (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
;; OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

;; https://github.com/mmp/pbrt-v4/blob/master/src/pbrt/util/math.h

;; pbrt is Copyright(c) 1998-2020 Matt Pharr, Wenzel Jakob, and Greg Humphreys.
;; The pbrt source code is licensed under the Apache License, Version 2.0.
;; SPDX: Apache-2.0
