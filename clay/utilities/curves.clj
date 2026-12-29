^:kindly/hide-code
(ns utilities.curves
  (:require [fastmath.curves :as c]
            [fastmath.core :as m]
            [fastmath.vector :as v]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.curves)

;; # Curves {.unnumbered}

;; `fastmath.curves` holds classical plane curves as functions of a parameter $t$: astroids, roses, spirals,
;; Lissajous figures, trochoids, Lamé curves and Gielis' superformula. Use them as paths for animation and drawing, as shapes in
;; generative graphics, or as test shapes. This page covers:
;;
;; * **Curves and parameters**: `curve`, `parametrization`, `curves-list`, with every curve drawn.
;; * **Shape parameters**: the exponent of the superellipse and the symmetry of the superformula.
;; * **Combining curves**: `add` and `mult`.
;; * **Use cases**: a reproducible random curve and the length of a curve.

(require '[fastmath.curves :as c])

;; ## Curves and parameters

(book/defined-functions "Curves and parameters" '[curve parametrization curves-list])

;; A curve is a function of $t$ (an angle, in radians, for the periodic curves) returning a point `Vec2`. `curve`
;; creates it from a name and a map of parameters. Missing parameters get defaults. Some defaults are fixed (e.g. the
;; size `:a` = 1 of the astroid), the others are random, drawn from the `:rng` of the map (a fresh generator when it is
;; missing). The table of the curves below lists every parameter with its default. `parametrization` returns the
;; completed map without creating the curve.
;;
;; The calls:
;;
;; * `(curve k)` - the curve `k` with default parameters; returns a function of `t` returning a `Vec2`.
;; * `(curve k params)` - the curve `k` with the parameters `params`, completed with defaults; returns a function of `t` returning a `Vec2`.
;; * `(parametrization k)` - the default parameters of the curve `k`; returns a map.
;; * `(parametrization k params)` - the parameters `params` completed with the defaults of the curve `k`; returns a map.
;; * `curves-list` - a value, not a function: the sorted list of the curve names (keywords).

(book/parameters [{:name "`k`" :meaning "the name of the curve" :values "a keyword of `curves-list`; another value throws `ex-info`"}
                  {:name "`params`" :meaning "parameters of the curve" :values "a map; a key with `nil` gets its default; `:rng` - the generator of the random defaults"}])

(book/examples
 c/curves-list
 ((c/curve :astroid) 0.5)
 ((c/curve :astroid {:a 2.0}) 0.5)
 (c/parametrization :astroid))

;; `parametrization` keeps the given parameters and fills the others. A Lissajous figure with a given $k_x$ and a
;; seeded generator:

(c/parametrization :lissajous {:kx 3.0 :rng (r/rng :mersenne 1)})

;; The map holds every parameter of the curve and no `:rng`:
;;
;; * `:kx` - the given value,
;; * `:a`, `:b`, `:delta` - fixed defaults,
;; * `:ky` - a random default from the generator.
;;
;; A key with `nil` gets its default. Here `:n` of the superellipse is drawn and `:a` is kept:

(c/parametrization :superellipse {:n nil :a 2.0 :rng (r/rng :mersenne 1)})

;; An unknown name throws `ex-info` with the name in its data:

(try (c/curve :heart)
     (catch clojure.lang.ExceptionInfo e [(ex-message e) (ex-data e)]))

;; The curves with fixed parameters. A closed curve is drawn over the range of $t$ which closes it, a spiral over a few
;; turns and the cycloid over one arch:

(def gallery
  [;; spirals, roses and loops
   [:archimedean-spiral {:a 0.0 :b 0.2} [0 (* 3 m/TWO_PI)] "archimedean spiral, b = 0.2, 3 turns"]
   [:logarithmic-spiral {:a 1.0 :b 0.15} [(* -2 m/TWO_PI) (* 2 m/TWO_PI)] "logarithmic spiral, b = 0.15, 4 turns"]
   [:rose {:a 1.0 :k 4.0} [0 m/TWO_PI] "rose, k = 4"]
   [:rose {:a 1.0 :k 2.5} [0 (* 2 m/TWO_PI)] "rose, k = 2.5"]
   [:lemniscate {:a 1.0} [0 m/TWO_PI] "lemniscate of Bernoulli"]
   [:limacon {:a 1.0 :b 0.5} [0 m/TWO_PI] "limaçon, b = 0.5"]
   ;; rolling circles
   [:hypotrochoid {:R 5.0 :r 3.0 :d 5.0} [0 (* 3 m/TWO_PI)] "hypotrochoid, R = 5, r = 3, d = 5"]
   [:epitrochoid {:R 3.0 :r 1.0 :d 0.5} [0 m/TWO_PI] "epitrochoid, R = 3, r = 1, d = 0.5"]
   [:epitrochoid {:R 1.0 :r 1.0 :d 1.0} [0 m/TWO_PI] "epicycloid R = r: cardioid"]
   [:cycloid {:r 1.0} [0 m/TWO_PI] "cycloid, one arch"]
   [:butterfly {:a 1.0} [0 (* 12 m/TWO_PI)] "butterfly (Fay)" 6000]
   [:piriform {:a 1.0 :b 1.0} [0 m/TWO_PI] "piriform, a = b = 1"]
   ;; astroid, pedal curves, Lissajous figures
   [:astroid {:a 1.0} [0 m/TWO_PI] "astroid, a = 1"]
   [:astroid-pedal-curve {:a 1.0 :x0 0.5 :y0 0.25} [0 m/TWO_PI] "astroid pedal, point (0.5, 0.25)"]
   [:cardioid-pedal-curve {:a 1.0 :x0 0.5 :y0 0.0} [0 m/TWO_PI] "cardioid pedal, point (0.5, 0)"]
   [:lissajous {:a 1.0 :b 1.0 :kx 3.0 :ky 2.0} [0 m/TWO_PI] "lissajous, kx = 3, ky = 2"]
   [:lissajous {:a 1.0 :b 1.0 :kx 1.0 :ky 2.0 :delta m/HALF_PI} [0 m/TWO_PI] "lissajous 1:2, delta = π/2"]
   [:superellipse {:a 1.0 :b 1.0 :n 4.0} [0 m/TWO_PI] "superellipse, n = 4"]
   ;; Lamé curves and the superformula
   [:superellipse-general {:a 1.0 :b 1.0 :nx 0.7 :ny 3.0} [0 m/TWO_PI] "superellipse-gen., nx 0.7, ny 3"]
   [:superformula {:a 1.0 :b 1.0 :m 6.0 :n1 1.0 :n2 7.0 :n3 8.0} [0 (* 2 m/TWO_PI)] "superformula, m = 6, n = (1, 7, 8)"]
   [:superformula-general {:a 1.0 :b 1.0 :y 3.0 :z 5.0 :n1 2.0 :n2 4.0 :n3 4.0} [0 (* 4 m/TWO_PI)] "superformula-gen., y 3, z 5"]])

^:kindly/hide-code
(defn gallery-image
  [entries title]
  (charts/arrange (for [[k params t label samples] entries]
                    (charts/curve (c/curve k params) {:t t :samples samples :title label :x "x" :y "y" :width 330 :height 330}))
                  {:columns 3 :height (* 330 (quot (+ (count entries) 2) 3)) :title title}))

(gallery-image (subvec gallery 0 6) "Spirals, roses and loops")

(gallery-image (subvec gallery 6 12) "Rolling circles and other classics")

(gallery-image (subvec gallery 12 18) "Astroid, pedal curves, Lissajous figures, superellipse")

(gallery-image (subvec gallery 18) "Lamé curves and the superformula")

;; The formulas, with the sizes $a$ and $b$. The astroid, `:astroid`:
;;
;; $$\left(a\cos^3 t,\; a\sin^3 t\right)$$
;;
;; The piriform, or pear curve, `:piriform`:
;;
;; $$\left(a(1 + \sin t),\; b(1 + \sin t)\cos t\right)$$
;;
;; The Lissajous figure, `:lissajous`, closed for a rational $k_x / k_y$:
;;
;; $$\left(a\cos(k_x t + \delta),\; b\sin k_y t\right)$$
;;
;; The rose, `:rose`, in polar form. An integer $k$ gives $k$ petals when it is odd and $2k$ when it is even.
;;
;; $$r = a\cos k t$$
;;
;; The Archimedean spiral, `:archimedean-spiral`, and the logarithmic spiral, `:logarithmic-spiral`, in polar form:
;;
;; $$r = a + bt$$
;;
;; $$r = a e^{bt}$$
;;
;; The limaçon, `:limacon`, in polar form. With $b = a$ it is the cardioid, with $b < a$ it has an inner loop.
;;
;; $$r = b + a\cos t$$
;;
;; The lemniscate of Bernoulli, `:lemniscate`:
;;
;; $$\left(\frac{a\cos t}{1 + \sin^2 t},\; \frac{a\sin t\cos t}{1 + \sin^2 t}\right)$$
;;
;; The butterfly of Fay, `:butterfly`, the radius drawn as $(r\sin t, r\cos t)$:
;;
;; $$r = a\left(e^{\cos t} - 2\cos 4t - \sin^5\frac{t}{12}\right)$$
;;
;; The cycloid, `:cycloid`, the path of a point on a wheel of radius $r$:
;;
;; $$\left(r(t - \sin t),\; r(1 - \cos t)\right)$$
;;
;; The hypotrochoid, `:hypotrochoid`, a point at the distance $d$ from the centre of a circle of radius $r$ rolling
;; inside a circle of radius $R$:
;;
;; $$\left((R - r)\cos t + d\cos\tfrac{R - r}{r}t,\; (R - r)\sin t - d\sin\tfrac{R - r}{r}t\right)$$
;;
;; The epitrochoid, `:epitrochoid`, the same point with the small circle rolling outside:
;;
;; $$\left((R + r)\cos t - d\cos\tfrac{R + r}{r}t,\; (R + r)\sin t - d\sin\tfrac{R + r}{r}t\right)$$
;;
;; The pedal curves `:astroid-pedal-curve` and `:cardioid-pedal-curve` are the feet of the perpendiculars from the
;; pedal point $(x_0, y_0)$ to the tangents of the astroid and of the cardioid. The cardioid is the polar curve:
;;
;; $$r = a(1 - \cos t)$$
;;
;; The superellipse (Lamé curve), `:superellipse`, the points with $|x/a|^n + |y/b|^n = 1$:
;;
;; $$\left(a\,\operatorname{sgn}(\cos t)|\cos t|^{2/n},\; b\,\operatorname{sgn}(\sin t)|\sin t|^{2/n}\right)$$
;;
;; The general superellipse, `:superellipse-general`, has separate exponents $n_x$ and $n_y$ for the two coordinates.
;; The superformula of Gielis, `:superformula`, gives the radius at the angle $t$:
;;
;; $$r(t) = \left(\left|\frac{\cos(m t / 4)}{a}\right|^{n_2} + \left|\frac{\sin(m t / 4)}{b}\right|^{n_3}\right)^{-1/n_1}$$
;;
;; The general superformula, `:superformula-general`, has the separate frequencies $y$ in the cosine term and $z$ in
;; the sine term instead of $m$.
;;
;; The parameters of every curve and their defaults (a random default is drawn uniformly from the range, "±" gives a
;; random sign, "integer with probability p" rounds the drawn value up):

(book/table ["curve" "parameter" "meaning" "default"]
            [["`:archimedean-spiral`" "`:a`" "the radius at $t = 0$" "random, [0, 1]"]
             ["" "`:b`" "the growth of the radius per radian" "random, [0.05, 0.5]"]
             ["`:astroid`" "`:a`" "the size, the largest distance from the centre" "1"]
             ["`:astroid-pedal-curve`, `:cardioid-pedal-curve`" "`:a`" "the size of the astroid or of the cardioid" "1"]
             ["" "`:x0`, `:y0`" "the coordinates of the pedal point" "random, [-4, 4], integer with probability 0.5"]
             ["`:butterfly`" "`:a`" "the scale" "1"]
             ["`:cycloid`" "`:r`" "the radius of the wheel" "1"]
             ["`:epitrochoid`, `:hypotrochoid`" "`:R`" "the radius of the fixed circle" "random, [0.5, 2]"]
             ["" "`:r`" "the radius of the rolling circle" "random, [0.1, 2]"]
             ["" "`:d`" "the distance of the point from the centre of the rolling circle" "random, [0.1, 2]"]
             ["`:lemniscate`" "`:a`" "the half-width, the largest distance from the centre" "1"]
             ["`:limacon`" "`:a`" "the amplitude of the cosine" "1"]
             ["" "`:b`" "the constant term of the radius" "random, [0, 2]"]
             ["`:lissajous`" "`:a`, `:b`" "the amplitudes of $x$ and $y$" "1"]
             ["" "`:kx`, `:ky`" "the frequencies of $x$ and $y$" "random, [0.1, 8], integer with probability 0.7"]
             ["" "`:delta`" "the phase of $x$" "0"]
             ["`:logarithmic-spiral`" "`:a`" "the radius at $t = 0$" "1"]
             ["" "`:b`" "the growth rate of the radius" "random, ±[0.05, 0.3]"]
             ["`:piriform`" "`:a`, `:b`" "the scales of $x$ (the length) and of $y$ (the width)" "random, ±[0.5, 1.5]"]
             ["`:rose`" "`:a`" "the length of a petal" "1"]
             ["" "`:k`" "the angular frequency" "random, [0.5, 8], integer with probability 0.7"]
             ["`:superellipse`" "`:a`, `:b`" "the semi-axes" "1"]
             ["" "`:n`" "the exponent" "random, [0.2, 5]"]
             ["`:superellipse-general`" "`:a`, `:b`" "the semi-axes" "1"]
             ["" "`:nx`, `:ny`" "the exponents of $x$ and $y$" "random, [0.2, 5]"]
             ["`:superformula`" "`:a`, `:b`" "the scales of the cosine and the sine terms" "1"]
             ["" "`:m`" "the symmetry, the frequency of both terms" "random, ±[0.01, 2π]"]
             ["" "`:n1`" "the outer exponent" "random, [0.5, 5]"]
             ["" "`:n2`, `:n3`" "the exponents of the cosine and the sine terms" "random, [-5, 5]"]
             ["`:superformula-general`" "`:a`, `:b`" "the scales of the cosine and the sine terms" "1"]
             ["" "`:y`, `:z`" "the frequencies of the cosine and the sine terms" "random, ±[0.01, 2π]"]
             ["" "`:n1`" "the outer exponent" "random, [0.5, 5]"]
             ["" "`:n2`" "the exponent of the cosine term" "random, [-5, 5]"]
             ["" "`:n3`" "the exponent of the sine term" "random, [-5, -0.2]"]]
            {:widths [3 2 4 3]})

;; The random ranges keep every periodic curve bounded. The spirals and the cycloid grow with $t$. Outside the random
;; ranges the radius of the superformula can be infinite in two cases:
;;
;; * $n_1 < 0$ and a term with the base 0 and a negative exponent, which makes the sum infinite.
;; * $n_1 > 0$ and both terms 0 at once, which makes the sum 0. In `:superformula` the cosine and the sine of one angle
;;   never vanish together, so this happens only in `:superformula-general` with $y \ne z$ and positive $n_2$, $n_3$.
;;
;; At $t = 0$ the sine term is 0. With $n_3 = -1$ it is infinite, so the radius is infinite for $n_1 = -1$ (the point
;; has an infinite $x$ and $y = \infty \cdot \sin 0$, NaN) and 0 for $n_1 = 1$:

((c/curve :superformula {:a 1.0 :b 1.0 :m 4.0 :n1 -1.0 :n2 1.0 :n3 -1.0}) 0.0)

((c/curve :superformula {:a 1.0 :b 1.0 :m 4.0 :n1 1.0 :n2 1.0 :n3 -1.0}) 0.0)

;; With $y = 2$ and $z = 4$ both terms vanish at $t = \pi$. In floating point $\cos(\pi/2)$ and $\sin \pi$ are only
;; close to 0, so the radius is finite but huge:

((c/curve :superformula-general {:a 1.0 :b 1.0 :y 2.0 :z 4.0 :n1 1.0 :n2 1.0 :n3 1.0}) m/PI)

;; ## Shape parameters

;; Two families change their shape the most with their parameters: the superellipse and the superformula.

;; #### Superellipse

;; The exponent $n$ of the superellipse moves it from a star ($n < 1$) through the diamond ($n = 1$) and the ellipse
;; ($n = 2$) to a rectangle (large $n$):

(charts/arrange (for [n [0.5 1.0 1.5 2.0 4.0 10.0]]
                  (charts/curve (c/curve :superellipse {:a 1.0 :b 1.0 :n n}) {:t [0 m/TWO_PI] :title (str "n = " n) :x "x" :y "y" :width 330 :height 330}))
                {:columns 3 :height 660 :title "Superellipse by the exponent n"})

;; #### Superformula

;; The parameter $m$ of the superformula sets the number of lobes; $n_1$, $n_2$, $n_3$ shape them:

(charts/arrange (for [[mm n1 n2 n3] [[3 1 1 1] [4 1 1 1] [5 2 7 7] [6 1 7 8] [8 0.5 0.5 8] [16 0.5 0.5 16]]]
                  (charts/curve (c/curve :superformula {:a 1.0 :b 1.0 :m (double mm) :n1 (double n1) :n2 (double n2) :n3 (double n3)})
                                {:t [0 (* 4 m/TWO_PI)] :title (str "m = " mm ", n = (" n1 ", " n2 ", " n3 ")") :x "x" :y "y" :width 330 :height 330}))
                {:columns 3 :height 660 :title "Superformula by m and n1, n2, n3"})

;; ## Combining curves

(book/defined-functions "Combining curves" '[add mult])

;; `add` sums the points of two curves at the same $t$. `mult` multiplies them coordinate by coordinate. The calls:
;;
;; * `(add c1 c2)` - the sum $c_1(t) + c_2(t)$; returns a curve, a function of `t` returning a `Vec2`.
;; * `(mult c1 c2)` - the product of the coordinates of $c_1(t)$ and $c_2(t)$; returns a curve, a function of `t` returning a `Vec2`.

(book/parameters [{:name "`c1`, `c2`" :meaning "the curves to combine" :values "functions of a double returning a `Vec2`, e.g. made by `curve`"}])

;; The unit circle plus a circle of radius 0.15 run 12 times faster gives a circle with 12 small loops. The product of
;; the astroid and the ellipse $(1.5\cos t, \sin t)$ has the coordinates $(1.5\cos^4 t, \sin^4 t)$, both non-negative,
;; so it stays in the first quadrant:

(def wobbly (c/add (c/curve :superellipse {:n 2.0})
                   (c/curve :lissajous {:a 0.15 :b 0.15 :kx 12.0 :ky 12.0})))

(def scaled (c/mult (c/curve :astroid {:a 1.0})
                    (c/curve :lissajous {:a 1.5 :b 1.0 :kx 1.0 :ky 1.0})))

(charts/arrange [(charts/curve wobbly {:t [0 m/TWO_PI] :title "circle + small fast circle" :x "x" :y "y" :width 330 :height 330})
                 (charts/curve scaled {:t [0 m/TWO_PI] :title "astroid × ellipse" :x "x" :y "y" :width 330 :height 330})]
                {:columns 2 :title "add and mult"})

(book/examples
 (wobbly 0.0)
 (scaled 0.5))

;; ## Use cases

;; #### A reproducible random curve

;; Draw a random shape and get the same one again:
;;
;; 1. Create a seeded generator.
;; 2. Complete the parameters with `parametrization` and keep the map.
;; 3. Check that the same seed gives the same map.
;; 4. Create the curve from the map. The map alone recreates it.
;;
;; A seeded generator:

(def rng (r/rng :mersenne 42))

;; The parameters of a superformula of size 1, the shape parameters drawn from the generator:

(def shape-params (c/parametrization :superformula {:a 1.0 :b 1.0 :rng rng}))

shape-params

;; A new generator with the same seed gives the same map:

(= shape-params (c/parametrization :superformula {:a 1.0 :b 1.0 :rng (r/rng :mersenne 42)}))

;; The curve from the map:

(def shape (c/curve :superformula shape-params))

(charts/curve shape {:t [0 (* 2 m/TWO_PI)] :title "A random superformula, seed 42" :x "x" :y "y"})

;; #### The length of a curve

;; The length of a curve over $[t_0, t_1]$ is the integral of its speed:
;;
;; $$L = \int_{t_0}^{t_1} \sqrt{x'(t)^2 + y'(t)^2}\, dt$$
;;
;; Two ways to compute it:
;;
;; 1. A polygon: sample the curve at `n` equally spaced values of $t$ and sum the distances of consecutive points.
;; 2. The integral: differentiate each coordinate with `fastmath.calculus/derivative`
;;    ([finite differences](calculus.derivatives.html#finite-differences)) and integrate the speed with
;;    [`fastmath.calculus/integrate`](calculus.integration.html#integrate). Give the cusps, where the speed has a kink,
;;    as `:points`.

(require '[fastmath.calculus :as calc])

(defn polygon-length
  [f [t0 t1] n]
  (let [pts (map (fn [i] (f (m/lerp t0 t1 (/ i (double n))))) (range (inc n)))]
    (reduce + (map v/dist pts (rest pts)))))

(defn integral-length
  ([f t0 t1] (integral-length f t0 t1 nil))
  ([f t0 t1 options]
   (let [dx (calc/derivative (fn [t] ((f t) 0)))
         dy (calc/derivative (fn [t] ((f t) 1)))]
     (calc/integrate (fn [t] (m/hypot (dx t) (dy t))) t0 t1 options))))

;; The ellipse with the semi-axes $a = 2$, $b = 1$ (the superellipse with $n = 2$) has the length $4aE(1 - b^2/a^2)$,
;; with the complete elliptic integral $E$ of `fastmath.special` ([Elliptic E](special.html#elliptic-e)). The astroid of size 1 has the length 6 and cusps at
;; the multiples of $\pi/2$:

(require '[fastmath.special :as special])

(def ellipse (c/curve :superellipse {:a 2.0 :b 1.0 :n 2.0}))

(def lengths
  [["ellipse a = 2, b = 1"
    (polygon-length ellipse [0 m/TWO_PI] 1000)
    (integral-length ellipse 0 m/TWO_PI)
    (* 4.0 2.0 (special/elliptic-E 0.75))]
   ["astroid a = 1"
    (polygon-length (c/curve :astroid) [0 m/TWO_PI] 1000)
    (integral-length (c/curve :astroid) 0 m/TWO_PI {:points [m/HALF_PI m/PI (* 3 m/HALF_PI)]})
    6.0]])

(book/table ["curve" "exact length" "polygon error" "integral error"]
            (for [[label p i exact] lengths]
              [label exact (format "%.1e" (m/abs (- p exact))) (format "%.1e" (m/abs (- i exact)))]))

;; The polygon is always shorter than the curve. The integral is limited by the finite differences and the tolerance
;; of the quadrature. The error of the polygon falls as $1/n^2$: from $n = 100$ on, ten times more points give a
;; hundred times smaller error.

(book/table ["n" "ellipse error" "astroid error"]
            (for [n [10 100 1000 10000]]
              [n
               (format "%.2e" (- (* 4.0 2.0 (special/elliptic-E 0.75)) (polygon-length ellipse [0 m/TWO_PI] n)))
               (format "%.2e" (- 6.0 (polygon-length (c/curve :astroid) [0 m/TWO_PI] n)))]))

;; ## Reference

(reference/reference)
