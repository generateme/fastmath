^:kindly/hide-code
(ns utilities.efloat
  (:require [fastmath.efloat :as efloat]
            [fastmath.core :as m]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.efloat)

;; # EFloat {.unnumbered}

;; Every floating point operation rounds its result. An `EFloat` carries, next to the value computed in ordinary
;; floating point, an interval that is guaranteed to contain the exact real result of the same computation. When
;; the interval excludes zero, the sign of the result is certain; when it is narrow, the digits are. This page covers:
;;
;; * [Creating an EFloat](#creating-an-efloat): the three ways to create one, and reading its value, bounds and error.
;; * [Arithmetic](#arithmetic): the four operations and `fma`, how the error grows over a long sum, and why a variable used twice widens the interval.
;; * [Products](#products): `difference-of-products` and `sum-of-products` for terms that nearly cancel, as in $b^2 - 4ac$.
;; * [Powers and logarithms](#powers-and-logarithms): powers, roots, `hypot`, exponentials and logarithms.
;; * [Trigonometric and hyperbolic functions](#trigonometric-and-hyperbolic-functions), with their inverses.
;; * [Minimum, maximum and rounding](#minimum-maximum-and-rounding).
;; * [Quadratic equations](#quadratic-equations): roots with guaranteed bounds, or no roots when they are not guaranteed.
;; * [Limits](#limits) of the method, with the widening of an iterated map.
;; * [Comparison](#comparison) of EFloat, double and exact evaluation of a polynomial near its root.
;; * [Use cases](#use-cases): a ray hitting a sphere and the orientation of three points.
;;
;; The design follows `EFloat` of pbrt-v3 and `Interval` of pbrt-v4, where it makes ray-shape intersections robust.

(require '[fastmath.efloat :as efloat])

;; ## Creating an EFloat

(book/defined-functions "Creating an EFloat"
                        [["create" '[efloat]]
                         ["read" '[->double lower-bound upper-bound mid-point width absolute-error relative-error]]
                         ["test" '[equals? in-range?]]])

;; An `EFloat` is a record of three doubles: the value $v$, the lower bound $l$ and the upper bound $h$. The exact
;; result $x$ of the computation lies in the interval:
;;
;; $$l \le x \le h$$
;;
;; Create it from:
;;
;; * `(efloat v)` - an exact number, the interval $[v, v]$; returns an `EFloat`.
;; * `(efloat v err)` - a number known up to an absolute error, the interval $[v - |err|, v + |err|]$ rounded outward; returns an `EFloat`.
;; * `(efloat v low high)` - a value and explicit bounds; returns an `EFloat`.
;;
;; Read it with:
;;
;; * `(->double ev)` - the value $v$; returns a double.
;; * `(lower-bound ev)`, `(upper-bound ev)` - $l$ and $h$; return doubles.
;; * `(mid-point ev)` - the middle of the interval, $(l + h)/2$; returns a double.
;; * `(width ev)` - $h - l$; returns a double.
;; * `(absolute-error ev)` - the larger distance from $v$ to a bound, rounded up; returns a double.
;; * `(relative-error ev)` - the absolute error divided by $|v|$; returns a double.
;; * `(equals? ev v)` - true when both bounds are the number `v`.
;; * `(in-range? ev v)` - true when $l \le v \le h$.

(book/parameters [{:name "`v`" :meaning "the value" :values "a double"}
                  {:name "`err`" :meaning "the absolute error of `v`" :values "a double, its sign is ignored; zero gives an exact number"}
                  {:name "`low`, `high`" :meaning "the bounds" :values "doubles, swapped when given in reverse; `v` is not checked against them"}
                  {:name "`ev`" :meaning "an EFloat" :values "a record created by `efloat` or returned by an operation"}])

;; A measured length of 2.5 with an error of 0.01:

(def len (efloat/efloat 2.5 0.01))

len

(book/examples
 (efloat/->double len)
 (efloat/lower-bound len)
 (efloat/upper-bound len)
 (efloat/width len)
 (efloat/absolute-error len)
 (efloat/relative-error len)
 (efloat/in-range? len 2.505)
 (efloat/equals? (efloat/efloat 3.0) 3.0))

;; The bounds of `(efloat v low high)` are ordered:

(efloat/efloat 1.0 2.0 0.0)

;; The value `v` is not checked against the bounds, so it may lie outside them:

(efloat/efloat 5.0 0.0 1.0)

;; The sign of `err` is ignored, and a zero error gives an exact number:

[(efloat/efloat 1.0 -0.1) (efloat/efloat 1.0 0.1) (efloat/efloat 1.0 0.0)]

;; The value $v$ is the result in ordinary floating point; it differs from the middle of the interval as soon as the
;; error is uneven:

(def skewed (efloat/efloat 1.0 0.0 3.0))

[(efloat/->double skewed) (efloat/mid-point skewed)]

;; ## Arithmetic

(book/defined-functions "Arithmetic"
                        [["EFloat operands" '[add sub mul div neg fma]]
                         ["a double operand" '[addf subf mulf divf]]])

;; Each operation computes the bounds of the result from the bounds of the operands, then moves each bound one ulp
;; outward to cover its own rounding. For $x \in [l_1, h_1]$ and $y \in [l_2, h_2]$:
;;
;; $$x + y \in [l_1 + l_2,\ h_1 + h_2]$$
;;
;; $$x - y \in [l_1 - h_2,\ h_1 - l_2]$$
;;
;; $$x y \in [\min P,\ \max P], \quad P = \{l_1 l_2,\ l_1 h_2,\ h_1 l_2,\ h_1 h_2\}$$
;;
;; Division uses the quotients of the bounds in the same way. The value is the plain floating point result of the
;; values.
;;
;; * `(add ev1 ev2)`, `(sub ev1 ev2)`, `(mul ev1 ev2)`, `(div ev1 ev2)` - returns an `EFloat`.
;; * `(neg ev)` - $-x$, exact; returns an `EFloat`.
;; * `(fma ev1 ev2 ev3)` - $x y + z$, each bound with a single rounding; returns an `EFloat`.
;; * `(addf ev v)`, `(subf ev v)`, `(mulf ev v)`, `(divf ev v)` - the same with the exact double `v` as the second operand; return an `EFloat`.

(book/parameters [{:name "`ev`, `ev1`, `ev2`, `ev3`" :meaning "the operands $x$, $y$, $z$" :values "EFloats"}
                  {:name "`v`" :meaning "an exact second operand" :values "a double"}])

(def x (efloat/efloat 1.0 0.1))
(def y (efloat/efloat 3.0 0.2))

(book/examples
 (efloat/add x y)
 (efloat/sub x y)
 (efloat/mul x y)
 (efloat/div x y)
 (efloat/neg x)
 (efloat/fma x y x)
 (efloat/mulf x 2.0)
 (efloat/divf y 4.0))

;; Division by an interval that contains zero gives the whole real line; the value is still the quotient of the values:

(efloat/div y (efloat/efloat 0.5 -0.5 1.0))

;; `fma` rounds each bound once. For $a = 1 + 2^{-30}$, $b = 1 - 2^{-30}$ and $c = -1$ the exact $ab + c$ is
;; $-2^{-60}$. `fma` gives a tight interval around it, while `mul` followed by `add` rounds the product to 1 first:

(def fma-a (efloat/efloat (+ 1.0 (m/pow 2.0 -30))))
(def fma-b (efloat/efloat (- 1.0 (m/pow 2.0 -30))))
(def fma-c (efloat/efloat -1.0))

[(efloat/fma fma-a fma-b fma-c) (efloat/add (efloat/mul fma-a fma-b) fma-c) (- (m/pow 2.0 -60))]

;; #### Error growth

;; Adding the double `0.1` a million times accumulates rounding errors. The EFloat interval follows the worst case
;; of every addition and always contains the exact sum.
;; The exact sum of $n$ copies of the double nearest to 0.1 comes from `BigDecimal` arithmetic, and `exact-inside?`
;; compares that exact value, not its rounding to a double, with the bounds:

(defn exact-inside?
  "True when the exact `BigDecimal` value lies between the bounds of `ev`."
  [ev ^BigDecimal exact]
  (and (<= (.compareTo (BigDecimal. (efloat/lower-bound ev)) exact) 0)
       (>= (.compareTo (BigDecimal. (efloat/upper-bound ev)) exact) 0)))

(defn sum-of-tenths
  "The EFloat sum of `n` doubles 0.1, its exact value and the actual error of the floating point sum."
  [n]
  (let [s (reduce (fn [acc _] (efloat/addf acc 0.1)) (efloat/efloat 0.0) (range n))
        exact (.multiply (BigDecimal. 0.1) (BigDecimal. (long n)))]
    {:n n :sum s :exact exact :actual-error (m/abs (- (efloat/->double s) (.doubleValue exact)))}))

(def sums (mapv sum-of-tenths [10 100 1000 10000 100000 1000000]))

(book/table ["n" "value" "width" "actual error" "width / actual error" "exact inside"]
            (for [{:keys [n sum exact actual-error]} sums]
              [n (efloat/->double sum) (format "%.2e" (efloat/width sum)) (format "%.2e" actual-error)
               (format "%.1f" (/ (efloat/width sum) actual-error)) (exact-inside? sum exact)]))

^:kindly/hide-code
(charts/series [["width of the interval" (mapv (fn [{:keys [n sum]}] [n (efloat/width sum)]) sums)]
                ["actual error" (mapv (fn [{:keys [n actual-error]}] [n actual-error]) sums)]]
               {:log-x? true :log-y? true :x "number of terms n" :y "error"
                :title "Sum of n doubles 0.1: interval width and actual error"})

;; The two lines are parallel: the width grows at the same rate as the actual error. At every $n$ the width is
;; between these multiples of the actual error:

(let [ratios (map (fn [{:keys [sum actual-error]}] (/ (efloat/width sum) actual-error)) sums)]
  [(format "%.1f" (apply min ratios)) (format "%.1f" (apply max ratios))])

;; #### The dependency problem

;; The interval of a result knows the bounds of the operands, not where they come from. When a variable appears
;; twice, both copies are treated as independent, so $x - x$ is not zero and $x \cdot x$ can be negative:

(def z (efloat/efloat 0.5 -1.0 2.0))

(efloat/sub z z)

(efloat/mul z z)

;; `sq` knows that both factors are the same number, so its interval is the exact range of $x^2$:

(efloat/sq z)

;; Rewrite expressions so that each variable appears once where possible: `(sq x)` instead of `(mul x x)`,
;; $x(1 - x)$ as $\frac14 - (x - \frac12)^2$ (the effect on an iterated map is shown in [Limits](#limits)).

;; ## Products

(book/defined-functions "Products" '[difference-of-products sum-of-products])

;; A difference of two nearly equal products loses its leading digits. With intervals, the width of
;; `(sub (mul a b) (mul c d))` is set by the size of the products, not by the size of their difference.
;; `difference-of-products` computes each bound to a few ulps of the result, so its width follows the difference:
;;
;; $$a b - c d \qquad a b + c d$$
;;
;; * `(difference-of-products a b c d)` - $ab - cd$; returns an `EFloat`.
;; * `(sum-of-products a b c d)` - $ab + cd$; returns an `EFloat`.

(book/parameters [{:name "`a`, `b`, `c`, `d`" :meaning "the factors" :values "EFloats"}])

(book/examples
 (efloat/difference-of-products x y y x)
 (efloat/sum-of-products x y y x))

;; The discriminant $b^2 - 4ac$ of $t^2 + 2.000001\,t + 1.000001$ is close to $10^{-12}$ while $b^2$ is close to 4.
;; With the coefficients taken as exact doubles and $4a$ as one exact number:

(def b (efloat/efloat 2.000001))
(def four-a (efloat/efloat 4.0))
(def c (efloat/efloat 1.000001))

(def naive-discriminant (efloat/sub (efloat/mul b b) (efloat/mul four-a c)))
(def discriminant (efloat/difference-of-products b b four-a c))

(book/table ["expression" "lower bound" "upper bound" "width"]
            (for [[label d] [["(sub (mul b b) (mul four-a c))" naive-discriminant]
                             ["(difference-of-products b b four-a c)" discriminant]]]
              [(str "`" label "`") (efloat/lower-bound d) (efloat/upper-bound d) (format "%.1e" (efloat/width d))]))

;; The tight interval excludes $10^{-12}$. It encloses the discriminant of the doubles nearest to 2.000001 and
;; 1.000001, which are not these decimals. That exact discriminant, computed in `BigDecimal`, lies inside the
;; interval:

(def exact-discriminant
  (.subtract (.multiply (BigDecimal. 2.000001) (BigDecimal. 2.000001))
             (.multiply (BigDecimal. 4.0) (BigDecimal. 1.000001))))

(.doubleValue exact-discriminant)

[(exact-inside? discriminant exact-discriminant) (efloat/in-range? discriminant 1.0e-12)]

;; ## Powers and logarithms

(book/defined-functions "Powers and logarithms"
                        [["powers" '[sq sqrt cbrt pown pow hypot abs]]
                         ["exponential" '[exp expm1 log log1p]]])

;; The bounds of a function come from its values at the ends of the interval, or at the extreme magnitudes for the
;; even functions. Then each bound moves outward to cover the rounding of the function:
;;
;; * `sq` and `sqrt` - 1 ulp, as the arithmetic (a product and a square root are correctly rounded).
;; * `abs` - no move: it is exact.
;; * the other functions of this section - 2 ulps, as they are computed by `java.lang.Math`, accurate to 1 ulp.
;;
;; A part of the interval outside the domain is ignored. An interval entirely outside the domain gives `NaN` bounds.
;;
;; * `(sq ev)` - $x^2$, the lower bound is 0 when the interval contains zero; returns an `EFloat`.
;; * `(sqrt ev)` - $\sqrt{x}$, for $x \ge 0$; returns an `EFloat`.
;; * `(cbrt ev)` - $\sqrt[3]{x}$, for any $x$; returns an `EFloat`.
;; * `(pown ev n)` - $x^n$ for an integer $n$, even powers like `sq`; returns an `EFloat`.
;; * `(pow base exponent)` - $x^y$ for $x \ge 0$; returns an `EFloat`.
;; * `(hypot ev1 ev2)` - $\sqrt{x^2 + y^2}$ without overflow of the squares; returns an `EFloat`.
;; * `(abs ev)` - $|x|$; returns an `EFloat`.
;; * `(exp ev)`, `(expm1 ev)` - $e^x$ and $e^x - 1$, the second accurate near zero; return an `EFloat`.
;; * `(log ev)`, `(log1p ev)` - $\ln x$ for $x \ge 0$ and $\ln(1 + x)$ for $x \ge -1$, the second accurate near zero; return an `EFloat`.

(book/parameters [{:name "`ev`, `ev1`, `ev2`, `base`, `exponent`" :meaning "the arguments $x$, $y$" :values "EFloats"}
                  {:name "`n`" :meaning "the integer exponent" :values "a long; `0` gives exactly 1"}])

(book/examples
 (efloat/sq x)
 (efloat/sqrt y)
 (efloat/cbrt (efloat/efloat -8.0))
 (efloat/pown y 3)
 (efloat/pow y x)
 (efloat/hypot x y)
 (efloat/abs z)
 (efloat/exp x)
 (efloat/expm1 (efloat/efloat 1.0e-10))
 (efloat/log y)
 (efloat/log1p (efloat/efloat 1.0e-10)))

;; `pown` treats the base as one variable, like `sq`. The cube of $[-1, 2]$ by `pown` and by repeated `mul`:

[(efloat/pown z 3) (efloat/mul z (efloat/mul z z))]

;; The parts outside the domain are ignored: the logarithm of $[-1, 2]$ is the logarithm of $[0, 2]$:

(efloat/log z)

;; One ulp for `sqrt` and two for `cbrt`, around the exact results 2:

[(efloat/sqrt (efloat/efloat 4.0)) (efloat/cbrt (efloat/efloat 8.0))]

;; An interval entirely outside the domain, here $[-3, -1]$, gives `NaN` bounds:

[(efloat/sqrt (efloat/efloat -2.0 -3.0 -1.0)) (efloat/log (efloat/efloat -2.0 -3.0 -1.0))]

;; `hypot` of two numbers $10^{200}$ is finite, while the squares in $\sqrt{x^2 + y^2}$ overflow:

[(efloat/hypot (efloat/efloat 1.0e200) (efloat/efloat 1.0e200))
 (efloat/sqrt (efloat/add (efloat/sq (efloat/efloat 1.0e200)) (efloat/sq (efloat/efloat 1.0e200))))]

;; Near zero, `expm1` and `log1p` keep the digits that $e^x - 1$ and $\ln(1 + x)$ lose. For $x = 10^{-10}$ the
;; plain forms are wrong from the 8th digit and their intervals are wide:

(def tiny (efloat/efloat 1.0e-10))

[(efloat/expm1 tiny) (efloat/subf (efloat/exp tiny) 1.0)]

[(efloat/log1p tiny) (efloat/log (efloat/addf tiny 1.0))]

;; `pown` with $n = 0$ gives exactly 1, for any base:

(efloat/pown z 0)

;; ## Trigonometric and hyperbolic functions

(book/defined-functions "Trigonometric and hyperbolic functions"
                        [["trigonometric" '[sin cos tan asin acos atan]]
                         ["hyperbolic" '[sinh cosh tanh asinh acosh atanh]]])

;; * `(sin ev)`, `(cos ev)` - for any interval on the real line, including the extrema it contains; return an `EFloat`.
;; * `(tan ev)` - for any interval; one that may contain a pole gives $[-\infty, \infty]$; returns an `EFloat`.
;; * `(asin ev)`, `(acos ev)` - for $x \in [-1, 1]$; return an `EFloat`.
;; * `(atan ev)` - returns an `EFloat` in $(-\pi/2, \pi/2)$.
;; * `(sinh ev)`, `(cosh ev)`, `(tanh ev)` - accurate to 2.5 ulps in `java.lang.Math`, so the bounds move 3 ulps outward; return an `EFloat`.
;; * `(asinh ev)`, `(acosh ev)`, `(atanh ev)` - `acosh` for $x \ge 1$, `atanh` for $x \in [-1, 1]$; return an `EFloat`.

(book/parameters [{:name "`ev`" :meaning "the argument $x$" :values "an EFloat"}])

(book/examples
 (efloat/sin x)
 (efloat/cos y)
 (efloat/tan x)
 (efloat/asin (efloat/efloat 0.5 0.01))
 (efloat/acos (efloat/efloat 0.5 0.01))
 (efloat/atan y)
 (efloat/sinh x)
 (efloat/cosh z)
 (efloat/tanh y)
 (efloat/asinh y)
 (efloat/acosh y)
 (efloat/atanh (efloat/efloat 0.5 0.01)))

;; An interval that contains a maximum or a minimum of the sine reaches 1 or -1. The sine of $x \pm 0.5$ along the
;; real line:

(defn sin-band
  "The bounds of the sine of the interval [x - 0.5, x + 0.5]."
  [x]
  (let [s (efloat/sin (efloat/efloat x (- x 0.5) (+ x 0.5)))]
    [(efloat/lower-bound s) (efloat/upper-bound s)]))

^:kindly/hide-code
(charts/band [["sin of x ± 0.5" m/sin sin-band]]
             {:domain [-10 10] :n 400 :x "$x$" :y "$\\sin$" :title "The sine of the interval x ± 0.5"})

;; An interval that may contain a pole of the tangent has unbounded bounds:

(efloat/tan (efloat/efloat 1.5 1.0 2.0))

;; ## Minimum, maximum and rounding

(book/defined-functions "Minimum, maximum and rounding" '[min max floor ceil])

;; * `(min ev1 ev2)`, `(max ev1 ev2)` - the range of $\min(x, y)$ and $\max(x, y)$: each field is the minimum (maximum) of the fields; return an `EFloat`.
;; * `(floor ev)`, `(ceil ev)` - the floor of the lower bound and the ceiling of the upper bound; return doubles.

(book/parameters [{:name "`ev`, `ev1`, `ev2`" :meaning "the arguments $x$, $y$" :values "EFloats"}])

(book/examples
 (efloat/min x y)
 (efloat/max x y)
 (efloat/floor y)
 (efloat/ceil y))

;; ## Quadratic equations

(book/defined-functions "Quadratic equations" '[quadratic])

;; `quadratic` solves
;;
;; $$a t^2 + b t + c = 0$$
;;
;; with EFloat coefficients and returns both roots as EFloats, or `nil` when the lower bound of the discriminant
;; $b^2 - 4ac$ is negative, that is when real roots are not guaranteed. The roots come from the stable form
;;
;; $$q = -\tfrac12\left(b + \operatorname{sgn}(b)\sqrt{b^2 - 4ac}\right), \quad t_0 = \frac{q}{a}, \quad t_1 = \frac{c}{q}$$
;;
;; where $\operatorname{sgn}(b)$ is the sign of the value of $b$ ($1$ for $b \ge 0$). Both terms in the parentheses
;; have the same sign, so nearly equal numbers are never subtracted.
;;
;; * `(quadratic a b c)` - returns a `Pair` record or `nil`.
;;
;; The `Pair` has two keys:
;;
;; * `:a` - the smaller root, an `EFloat`,
;; * `:b` - the larger root, an `EFloat`.

(book/parameters [{:name "`a`, `b`, `c`" :meaning "the coefficients" :values "EFloats; when `a` contains zero a root is $[-\\infty, \\infty]$"}])

;; The roots of $t^2 - 3t + 2$:

(efloat/quadratic (efloat/efloat 1.0) (efloat/efloat -3.0) (efloat/efloat 2.0))

;; A coefficient known only to $\pm 0.1$ makes the discriminant possibly negative, so no roots are returned:

(efloat/quadratic (efloat/efloat 1.0) (efloat/efloat 0.0 0.1) (efloat/efloat 0.001))

;; ## Limits

;; The interval is a guarantee, not an estimate:
;;
;; * it grows with every operation, by the worst case of each rounding (see [Error growth](#error-growth)),
;; * a variable used twice widens it more than needed (see [The dependency problem](#the-dependency-problem)),
;; * a division by an interval containing zero gives $[-\infty, \infty]$,
;; * `sin` and `cos` of an interval of width $2\pi$ or more give $[-1, 1]$,
;; * `tan` of an interval that may contain a pole gives $[-\infty, \infty]$,
;; * `NaN` and infinite values propagate as in ordinary floating point.

;; An interval of width $2\pi$ contains both extrema, so its sine and cosine are $[-1, 1]$:

(def full-turn (efloat/efloat 0.3 0.3 (+ 0.3 m/TWO_PI)))

[(efloat/sin full-turn) (efloat/cos full-turn)]

;; A `NaN` operand gives a `NaN` value and bounds. An infinite operand gives an infinite value and an infinite
;; upper bound (the lower bound is the largest double, one ulp below infinity):

[(efloat/add (efloat/efloat ##NaN) x) (efloat/add (efloat/efloat ##Inf) x)]

(book/possible-issue
 "iterated maps"
 "The logistic map $x_{n+1} = 3.7\\,x_n (1 - x_n)$ uses $x_n$ twice per step, and its sensitivity to the initial value amplifies every widening. Its values lie in $[0, 0.925]$, but the width of the interval is far beyond that range at step 30 and infinite at step 40, although each double iterate is a fine approximation of some nearby orbit. Written as $3.7\\left(\\frac14 - (x_n - \\frac12)^2\\right)$ with `sq`, the map uses $x_n$ once and the interval stays narrow much longer. The width after $n$ steps from the exact $x_0 = 0.3$, in both forms:"
 (book/table ["steps n" "width, $x_n (1 - x_n)$" "width, $\\frac14 - (x_n - \\frac12)^2$"]
             (let [step (fn [ev] (efloat/mulf (efloat/mul ev (efloat/sub (efloat/efloat 1.0) ev)) 3.7))
                   step-sq (fn [ev] (efloat/mulf (efloat/sub (efloat/efloat 0.25) (efloat/sq (efloat/subf ev 0.5))) 3.7))
                   orbit (vec (take 61 (iterate step (efloat/efloat 0.3))))
                   orbit-sq (vec (take 61 (iterate step-sq (efloat/efloat 0.3))))]
               (for [n [10 20 30 40 50 60]]
                 [n (format "%.2e" (efloat/width (orbit n))) (format "%.2e" (efloat/width (orbit-sq n)))]))))

;; ## Comparison

;; The polynomial $(x - 1)^7$ expanded and evaluated by Horner's rule near $x = 1$ is a classic case of cancellation.
;; Three evaluations of
;;
;; $$p(x) = x^7 - 7x^6 + 21x^5 - 35x^4 + 35x^3 - 21x^2 + 7x - 1$$
;;
;; are compared:
;;
;; * double: Horner's rule in floating point,
;; * EFloat: the same steps with EFloats, giving the value and the interval (the value equals the double result),
;; * exact: $(x - 1)^7$ in `BigDecimal` (`exact-p-bd`), rounded to a double for the chart (`exact-p`, the curve "truth").

(def coeffs [1.0 -7.0 21.0 -35.0 35.0 -21.0 7.0 -1.0])

(defn horner-double [x] (reduce (fn [acc c] (+ (* acc x) c)) coeffs))

(defn horner-efloat
  [x]
  (let [ex (efloat/efloat x)]
    (reduce (fn [acc c] (efloat/addf (efloat/mul acc ex) c)) (efloat/efloat (first coeffs)) (rest coeffs))))

(defn exact-p-bd ^BigDecimal [x] (.pow (.subtract (BigDecimal. (double x)) BigDecimal/ONE) 7))

(defn exact-p [x] (.doubleValue (exact-p-bd x)))

;; The EFloat value is the double result, so one curve shows both, with the EFloat interval as a band:

^:kindly/hide-code
(charts/band [["double = EFloat value, EFloat interval" horner-double
               (fn [x] (let [r (horner-efloat x)] [(efloat/lower-bound r) (efloat/upper-bound r)]))]]
             {:domain [0.99 1.01] :n 201 :truth exact-p :x "$x$" :y "$p(x)$"
              :title "Horner's rule for (x - 1)^7 near x = 1: double, EFloat interval, exact"})

;; `comparison-point` evaluates $p$ at one $x$ in the three ways and records the errors and the signs. Over 201
;; points of $[0.99, 1.01]$, where the curve is drawn, and of the wider $[0.95, 1.05]$:

(defn comparison-point
  [x]
  (let [r (horner-efloat x)
        d (double (horner-double x))
        e (exact-p-bd x)
        sign-of (fn [^double v] (long (m/signum v)))]
    {:x x
     :double-error (m/abs (- d (.doubleValue e)))
     :half-width (* 0.5 (efloat/width r))
     :inside (exact-inside? r e)
     :zero? (efloat/in-range? r 0.0)
     :wrong-sign (not= (sign-of d) (.signum e))
     :certain-wrong (and (not (efloat/in-range? r 0.0)) (not= (sign-of (efloat/lower-bound r)) (.signum e)))}))

(defn comparison-points [lo hi] (mapv (fn [i] (comparison-point (+ lo (* i (/ (- hi lo) 200.0))))) (range 201)))

(def near-root (comparison-points 0.99 1.01))
(def wider (comparison-points 0.95 1.05))

(book/table ["quantity" "$[0.99, 1.01]$" "$[0.95, 1.05]$"]
            (let [largest (fn [k rows] (format "%.2e" (apply max (map k rows))))
                  cnt (fn [k rows] (count (filter k rows)))
                  closest (fn [rows] (let [xs (map (fn [r] (m/abs (- (:x r) 1.0))) (remove :zero? rows))]
                                       (if (seq xs) (format "%.4f" (apply min xs)) "none")))]
              [["largest error of the double evaluation" (largest :double-error near-root) (largest :double-error wider)]
               ["largest half width of the EFloat interval" (largest :half-width near-root) (largest :half-width wider)]
               ["points with the exact value inside the interval" (cnt :inside near-root) (cnt :inside wider)]
               ["points with a double of the wrong sign" (cnt :wrong-sign near-root) (cnt :wrong-sign wider)]
               ["points where the interval contains zero" (cnt :zero? near-root) (cnt :zero? wider)]
               ["points with a certain sign" (count (remove :zero? near-root)) (count (remove :zero? wider))]
               ["points with a certain sign that is wrong" (cnt :certain-wrong near-root) (cnt :certain-wrong wider)]
               ["smallest $|x - 1|$ with a certain sign" (closest near-root) (closest wider)]]))

;; On $[0.99, 1.01]$ the interval contains zero at every point, so it certifies no sign there, while the double has
;; the wrong sign at the points counted in the table. The interval is honest but pessimistic: its largest half width is this multiple of
;; the largest actual error of the double:

(/ (apply max (map :half-width near-root)) (apply max (map :double-error near-root)))

;; On $[0.95, 1.05]$ the sign is certain away from the root (the last row gives the closest such point), and a
;; certain sign is never wrong. Closer to the root only exact arithmetic gives the sign.

;; The actual error of the double (which is also the error of the EFloat value) against the bound the EFloat
;; guarantees (the half width of the interval), over the 201 points of $[0.99, 1.01]$:

(def comparison-errors
  (let [rms (fn [k] (m/sqrt (/ (reduce + (map (fn [r] (m/sq (k r))) near-root)) (count near-root))))
        mx (fn [k] (apply max (map k near-root)))]
    [["double (= EFloat value): actual error" {"max" (mx :double-error) "RMS" (rms :double-error)}]
     ["EFloat: half width of the interval" {"max" (mx :half-width) "RMS" (rms :half-width)}]]))

^:kindly/hide-code
(charts/error-dots comparison-errors {:title "Evaluation of (x - 1)^7 on [0.99, 1.01]: actual error and EFloat bound"})

;; ## Use cases

;; #### A ray hitting a sphere

;; A ray $o + t\,d$ meets the sphere of radius $r$ around the origin where
;;
;; $$(d \cdot d)\,t^2 + 2 (o \cdot d)\,t + (o \cdot o - r^2) = 0$$
;;
;; A renderer accepts a hit only when it is certainly in front of the origin of the ray, $t > 0$. With EFloats:
;;
;; 1. Turn the coordinates into EFloats, with their errors if they come from earlier computations.
;; 2. Compute the coefficients with EFloat operations. The helper `dot` is the dot product of two vectors of EFloats.
;; 3. Solve with `quadratic` (`ray-sphere-roots` does steps 1 to 3). `nil` means no certain hit.
;; 4. Accept the nearest root whose lower bound is positive (`ray-sphere-hit`).

(defn dot [u v] (reduce efloat/add (map efloat/mul u v)))

(defn ray-sphere-roots
  "Both roots `t` of the ray `o + t d` against the sphere of radius `r`, or nil."
  [o d r]
  (let [o (mapv efloat/efloat o)
        d (mapv efloat/efloat d)]
    (efloat/quadratic (dot d d)
                      (efloat/mulf (dot o d) 2.0)
                      (efloat/sub (dot o o) (efloat/sq (efloat/efloat r))))))

(defn ray-sphere-hit
  "The nearest root `t` certainly in front of the origin, or nil."
  [o d r]
  (when-let [roots (ray-sphere-roots o d r)]
    (first (filter (fn [t] (pos? (efloat/lower-bound t))) [(:a roots) (:b roots)]))))

;; A ray from $(0, 0, -5)$ along the $z$ axis hits the unit sphere at $t = 4$:

(ray-sphere-hit [0.0 0.0 -5.0] [0.0 0.0 1.0] 1.0)

;; A ray starting on the surface, as a reflected ray does, must not hit the surface at its own origin. Sent from
;; $(0.6, 0, 0.8)$ into the sphere, its first root is $t = 0$ in exact arithmetic. Both roots:

(def surface-point [0.6 0.0 0.8])

(ray-sphere-roots surface-point [0.0 0.0 -1.0] 1.0)

;; The interval of the first root contains zero, so only the far side, $t = 1.6$, is accepted:

(ray-sphere-hit surface-point [0.0 0.0 -1.0] 1.0)

;; #### The orientation of three points

;; The sign of
;;
;; $$(b_x - a_x)(c_y - a_y) - (b_y - a_y)(c_x - a_x)$$
;;
;; tells whether $c$ lies to the left of the line from $a$ to $b$ (positive), to the right (negative) or on it
;; (zero). Geometric algorithms break when this sign is wrong. With EFloats:
;;
;; 1. Compute the differences with `sub`.
;; 2. Combine them with `difference-of-products` (`orientation` does steps 1 and 2).
;; 3. Trust the sign when the interval excludes zero (`certain-sign`).
;; 4. Otherwise fall back to exact arithmetic (`exact-orientation`). `robust-orientation` does steps 1 to 4.

(defn orientation
  [[ax ay] [bx by] [cx cy]]
  (let [ef efloat/efloat]
    (efloat/difference-of-products (efloat/sub (ef bx) (ef ax)) (efloat/sub (ef cy) (ef ay))
                                   (efloat/sub (ef by) (ef ay)) (efloat/sub (ef cx) (ef ax)))))

(defn certain-sign
  [ev]
  (cond (pos? (efloat/lower-bound ev)) "left"
        (neg? (efloat/upper-bound ev)) "right"
        :else "uncertain"))

;; The exact sign comes from `BigDecimal` arithmetic:

(defn exact-orientation
  [[ax ay] [bx by] [cx cy]]
  (let [bd (fn [v] (BigDecimal. (double v)))]
    (.signum (.subtract (.multiply (.subtract (bd bx) (bd ax)) (.subtract (bd cy) (bd ay)))
                        (.multiply (.subtract (bd by) (bd ay)) (.subtract (bd cx) (bd ax)))))))

;; The certain sign when the interval gives one, the exact sign otherwise:

(defn robust-orientation
  [a b c]
  (let [s (certain-sign (orientation a b c))]
    (if (not= s "uncertain")
      s
      (case (long (exact-orientation a b c))
        1 "left (exact)"
        -1 "right (exact)"
        0 "on the line (exact)"))))

;; Points $c$ near the line $y = x$ through $a = (12, 12)$ and $b = (24, 24)$:

(def orientation-cases
  [["(0.5, 0.5)" [0.5 0.5]]
   ["(0.5, next(0.5))" [0.5 (m/next-double 0.5)]]
   ["(next(0.5), 0.5)" [(m/next-double 0.5) 0.5]]
   ["(0.5, 0.5 + 1e-12)" [0.5 (+ 0.5 1.0e-12)]]
   ["(0.4, 0.6)" [0.4 0.6]]])

(book/table ["point c" "exact sign" "double result" "lower bound" "upper bound" "width" "certain sign" "robust orientation"]
            (for [[label c] orientation-cases
                  :let [[[ax ay] [bx by] [cx cy]] [[12.0 12.0] [24.0 24.0] c]
                        plain (- (* (- bx ax) (- cy ay)) (* (- by ay) (- cx ax)))
                        r (orientation [12.0 12.0] [24.0 24.0] c)]]
              [label (exact-orientation [12.0 12.0] [24.0 24.0] c) plain
               (efloat/lower-bound r) (efloat/upper-bound r) (format "%.1e" (efloat/width r))
               (certain-sign r) (robust-orientation [12.0 12.0] [24.0 24.0] c)]))

;; The double result is zero for the first three points, although two of them lie one ulp off the line and have a
;; definite sign. The interval contains zero for these three, so the sign is uncertain and `robust-orientation` takes
;; the exact sign. For the two other points the interval alone decides.

;; ## Reference

(reference/reference)
