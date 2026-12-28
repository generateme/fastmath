^:kindly/hide-code
(ns calculus.autodiff-functions
  (:require [fastmath.calculus.autodiff :as ad]
            [fastmath.core :as m]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.calculus.autodiff)

;; # AutoDiff functions {.unnumbered}

;; The functions of `fastmath.calculus.autodiff` which accept numbers and dual numbers, so that a function built from
;; them can be differentiated with `derivative`, `gradient` and the others of
;; [Automatic differentiation](calculus.autodiff.html). Their values are those of `fastmath.core` and
;; `fastmath.special`, their derivatives follow DiffRules.jl. Called with numbers they return doubles.
;;
;; The groups: elementary functions, reciprocal and inverse trigonometric and hyperbolic functions, pi-scaled
;; functions, exponential and logarithmic variants, sigmoid and log-sum-exp, piecewise functions, powers and convenience
;; functions, gamma and beta functions, error functions and Lambert W, exponential, logarithmic and trigonometric
;; integrals, Bessel functions, spherical Bessel functions, Airy functions, Jacobi elliptic functions, incomplete
;; elliptic integrals. Each section lists the calls, a few values and derivatives, and a chart of functions with their
;; first derivatives.
;;
;; Arguments without a derivative (orders, shape parameters, the elliptic parameter $m$) accept constants only: a
;; variable there throws. Where a function is not defined (`NaN`) its derivatives are `NaN`.

(require '[fastmath.calculus.autodiff :as ad])

^:kindly/hide-code
(defn with-derivatives
  "`[label f]` pairs followed by their derivatives labelled with a prime."
  [pairs]
  (vec (concat pairs (map (fn [[label f]] [(str label "'") (ad/derivative f)]) pairs))))

;; ## Elementary functions

(book/defined-functions "Elementary functions" '[sin cos tan asin acos atan atan2 sinh cosh tanh asinh acosh atanh
                                                  exp expm1 log log1p log2 log10 pow sqrt cbrt sq hypot])

;; * `(sin x)`, `(cos x)`, `(tan x)`, their inverses `asin`, `acos`, `atan`, the hyperbolic `sinh`, `cosh`, `tanh` and
;;   their inverses `asinh`, `acosh`, `atanh`.
;; * `(atan2 y x)` - the angle of the point $(x, y)$, the first argument is $y$.
;; * `(exp x)`, `(expm1 x)` ($e^x - 1$), `(log x)` and `(log base x)`, `(log1p x)` ($\ln(1 + x)$), `log2`, `log10`.
;; * `(pow x y)` - $x^y$, `(sqrt x)`, `(cbrt x)`, `(sq x)` ($x^2$).
;; * `(hypot x y)`, `(hypot x y z)` - the Euclidean norm without overflow.

(book/examples
 (ad/sin 1.0)
 ((ad/derivative ad/sin) 0.0)
 ((ad/derivative (fn [x] (ad/log 2.0 x))) 1.0)
 ((ad/gradient (fn [[x y]] (ad/atan2 y x))) [1.0 1.0])
 ((ad/derivative (fn [x] (ad/pow x x))) 2.0)
 ((ad/gradient (fn [[x y]] (ad/hypot x y))) [3.0 4.0]))

(charts/functions (with-derivatives [["tanh" ad/tanh] ["asinh" ad/asinh]])
                  {:domain [-3.0 3.0] :title "tanh, asinh and their derivatives" :x "$x$" :y "$y$"})

;; ## Reciprocal and inverse trigonometric and hyperbolic functions

(book/defined-functions "Reciprocal and inverse trigonometric and hyperbolic functions"
                        '[sec csc cot sech csch coth asec acsc acot asech acsch acoth])

;; `(sec x)` $= 1/\cos x$, `(csc x)` $= 1/\sin x$, `(cot x)` $= 1/\tan x$, the hyperbolic `sech`, `csch`, `coth`,
;; and the inverses of all six: `asec`, `acsc`, `acot`, `asech`, `acsch`, `acoth`.

(book/examples
 (ad/sec 0.0)
 ((ad/derivative ad/sec) 0.5)
 ((ad/derivative ad/acot) 1.0)
 ((ad/derivative ad/sech) 1.0))

(charts/functions (with-derivatives [["sech" ad/sech] ["acot" ad/acot]])
                  {:domain [-3.0 3.0] :title "sech, acot and their derivatives" :x "$x$" :y "$y$"})

;; ## Pi-scaled functions

(book/defined-functions "Pi-scaled functions" '[sinpi cospi tanpi cotpi secpi cscpi sinc])

;; `(sinpi x)` $= \sin \pi x$ and `cospi`, `tanpi`, `cotpi`, `secpi`, `cscpi`, exact at integers and halves.
;; `(sinc x)` $= \sin(\pi x)/(\pi x)$, 1 at 0.

(book/examples
 (ad/sinpi 1.0)
 (m/sin m/PI)
 ((ad/derivative ad/sinpi) 1.0)
 ((ad/derivative ad/sinc) 0.0)
 ((ad/derivative ad/sinc 2) 0.0))

(charts/functions (with-derivatives [["sinc" ad/sinc]])
                  {:domain [-4.0 4.0] :title "sinc and its derivative" :x "$x$" :y "$y$"})

;; ## Exponential and logarithmic variants

(book/defined-functions "Exponential and logarithmic variants"
                        '[exp2 exp10 logb ln xlogx xlogy xlog1py log1pexp logexpm1 log1mexp log1pmx log1psq logcosh
                          exprel expexp cexpexp cloglog loglog])

;; * `(exp2 x)` $= 2^x$, `(exp10 x)` $= 10^x$, `(ln x)` $= \ln x$, `(logb b x)` $= \ln x / \ln b$.
;; * `(xlogx x)` $= x \ln x$, `(xlogy x y)` $= x \ln y$, `(xlog1py x y)` $= x\ln(1 + y)$, all 0 at $x = 0$.
;; * `(log1pexp x)` $= \ln(1 + e^x)$ (softplus), `(logexpm1 x)` $= \ln(e^x - 1)$, `(log1mexp x)` $= \ln(1 - e^x)$,
;;   `(log1pmx x)` $= \ln(1 + x) - x$, `(log1psq x)` $= \ln(1 + x^2)$, `(logcosh x)` $= \ln\cosh x$, without overflow
;;   or cancellation.
;; * `(exprel x)` $= (e^x - 1)/x$, 1 at 0.
;; * `(expexp x)` $= e^{-e^{-x}}$ (the Gumbel distribution function), `(cexpexp x)` $= 1 - e^{-e^x}$,
;;   `(cloglog x)` $= \ln(-\ln(1 - x))$, `(loglog x)` $= -\ln(-\ln x)$.

(book/examples
 ((ad/derivative ad/xlogx) 1.0)
 ((ad/derivative ad/log1pexp) 0.0)
 ((ad/derivative ad/log1pexp) 800.0)
 ((ad/derivative ad/exprel) 0.0)
 ((ad/gradient (fn [[x y]] (ad/xlogy x y))) [2.0 3.0]))

(charts/functions (with-derivatives [["log1pexp" ad/log1pexp] ["expexp" ad/expexp]])
                  {:domain [-4.0 4.0] :title "softplus, the Gumbel distribution function and their derivatives"
                   :x "$x$" :y "$y$"})

;; ## Sigmoid and log-sum-exp

(book/defined-functions "Sigmoid and log-sum-exp" '[sigmoid logit logaddexp logsubexp logsumexp smooth-max])

;; * `(sigmoid x)` $= 1/(1 + e^{-x})$ and its inverse `(logit p)` $= \ln(p/(1-p))$.
;; * `(logaddexp x y)` $= \ln(e^x + e^y)$, `(logsubexp x y)` $= \ln|e^x - e^y|$, `(logsumexp xs)` $= \ln\sum e^{x_i}$ of
;;   a sequence, without overflow.
;; * `(smooth-max xs)`, `(smooth-max xs alpha)`, `(smooth-max xs alpha family)` - a smooth maximum of a sequence with
;;   the sharpness `alpha` (default 2, no derivative) and the `family` of `fastmath.core/smooth-max` (default `:lse`);
;;   derivatives exist for `:lse`, `:mellowmax`, `:boltzmann`, `:p-norm` and `:smu`, the piecewise families throw.

(book/examples
 ((ad/derivative ad/sigmoid) 0.0)
 ((ad/gradient ad/logsumexp) [1.0 2.0 3.0])
 ((ad/gradient (fn [xs] (ad/smooth-max xs 10.0))) [1.0 2.0 3.0]))

(charts/functions (with-derivatives [["sigmoid" ad/sigmoid]])
                  {:domain [-6.0 6.0] :title "sigmoid and its derivative" :x "$x$" :y "$y$"})

;; ## Piecewise functions

(book/defined-functions "Piecewise functions" '[abs min max signum floor ceil trunc rint round sgn frac sfrac mod rem
                                                 copy-sign])

;; * `(abs x)`, `(min x ...)`, `(max x ...)` - kinks: the derivative at the kink is one-sided, as in ForwardDiff.jl.
;; * `(signum x)` ($-1$, 0, 1), `(sgn x)` ($-1$ or 1), `floor`, `ceil`, `trunc`, `(rint x)` (half to even),
;;   `(round x)` (half up) - steps: the derivative is 0 between the jumps.
;; * `(frac x)` $= |x - \operatorname{trunc} x|$ (unsigned, derivative $\pm 1$ by the sign of $x$),
;;   `(sfrac x)` $= x - \operatorname{trunc} x$ (signed), `(mod x y)` (sign of the divisor), `(rem x y)` (sign of the
;;   dividend) - the derivative is `NaN` at the jumps (the nonzero integers for `frac` and `sfrac`).
;; * `(copy-sign magnitude sign)` - the magnitude with the sign of the second argument.

(book/examples
 ((ad/derivative ad/abs) -2.0)
 ((ad/derivative ad/abs) 0.0)
 ((ad/derivative ad/floor) 1.5)
 ((ad/derivative ad/frac) 1.5)
 ((ad/derivative ad/frac) 1.0)
 ((ad/gradient (fn [[x y]] (ad/max x y))) [1.0 2.0]))

(charts/functions (with-derivatives [["frac" ad/frac]])
                  {:domain [-2.0 2.0] :title "frac and its derivative (NaN at the jumps)" :x "$x$" :y "$y$"})

;; ## Powers and convenience functions

(book/defined-functions "Powers and convenience functions" '[cb pow2 pow3 pow10 spow safe-sqrt fma muladd lerp
                                                              smoothstep norm])

;; * `(cb x)` $= x^3$, `(pow2 x)` $= x^2$, `(pow3 x)` $= x^3$, `(pow10 x)` $= x^{10}$, `(spow x e)`
;;   $= \operatorname{sgn}(x)|x|^e$ (defined for a negative base), `(safe-sqrt x)` ($\sqrt{x}$, 0 for a negative $x$).
;; * `(fma x y z)` and `(muladd x y z)` $= xy + z$.
;; * `(lerp start stop t)` $=$ start $+ t\,($stop $-$ start$)$, `(smoothstep edge0 edge1 x)` - the Hermite step
;;   $3t^2 - 2t^3$ between the edges.
;; * `(norm v start stop)` maps $v$ from $[$start, stop$]$ to $[0, 1]$, `(norm v start1 stop1 start2 stop2)` to
;;   $[$start2, stop2$]$.

(book/examples
 ((ad/derivative (fn [x] (ad/spow x 0.5))) -4.0)
 ((ad/derivative (fn [t] (ad/lerp 2.0 5.0 t))) 0.3)
 ((ad/derivative (fn [x] (ad/smoothstep 0.0 1.0 x))) 0.5)
 ((ad/derivative (fn [v] (ad/norm v 0.0 10.0 -1.0 1.0))) 3.0))

(charts/functions (with-derivatives [["smoothstep" (fn [x] (ad/smoothstep 0.0 1.0 x))]])
                  {:domain [-0.5 1.5] :title "smoothstep on [0, 1] and its derivative" :x "$x$" :y "$y$"})

;; ## Gamma and beta functions

(book/defined-functions "Gamma and beta functions" '[gamma log-gamma log-gamma-1p inv-gamma-1pm1 digamma trigamma
                                                      polygamma beta log-beta lower-incomplete-gamma
                                                      upper-incomplete-gamma regularized-gamma-p regularized-gamma-q
                                                      incomplete-beta regularized-beta])

;; * `(gamma x)`, `(log-gamma x)`, `(log-gamma-1p x)` $= \ln\Gamma(1 + x)$, `(inv-gamma-1pm1 x)` $= 1/\Gamma(1+x) - 1$.
;; * `(digamma x)`, `(trigamma x)`, `(polygamma m x)` - the derivatives of $\ln\Gamma$; the order $m$ has no
;;   derivative.
;; * `(beta p q)`, `(log-beta p q)`.
;; * `(lower-incomplete-gamma s x)`, `(upper-incomplete-gamma s x)`, `(regularized-gamma-p a x)`,
;;   `(regularized-gamma-q a x)` - derivatives in $x$ only.
;; * `(incomplete-beta x a b)`, `(regularized-beta x a b)` - the first argument is $x$, derivatives in $x$ only.

(book/examples
 ((ad/derivative ad/log-gamma) 3.0)
 (ad/digamma 3.0)
 ((ad/derivative ad/gamma 3) 2.0)
 ((ad/gradient (fn [[p q]] (ad/beta p q))) [2.0 3.0])
 ((ad/derivative (fn [x] (ad/regularized-gamma-p 2.0 x))) 1.0)
 (try ((ad/derivative (fn [a] (ad/regularized-gamma-p a 1.0))) 2.0) (catch Exception e (ex-message e))))

(charts/functions (with-derivatives [["log-gamma" ad/log-gamma]])
                  {:domain [0.2 5.0] :title "log-gamma and its derivative (digamma)" :x "$x$" :y "$y$"})

;; ## Error functions and Lambert W

(book/defined-functions "Error functions and Lambert W" '[erf erfc inv-erf inv-erfc lambert-W lambert-W-1])

;; * `(erf x)`, `(erf x1 x2)` $= \operatorname{erf}(x_2) - \operatorname{erf}(x_1)$ (accurate for close arguments),
;;   `(erfc x)`, the inverses `(inv-erf x)`, `(inv-erfc x)`.
;; * `(lambert-W x)` - the principal branch $W_0$, the inverse of $w e^w$ for $w \ge -1$; `(lambert-W-1 x)` - the
;;   branch $W_{-1}$ for $w \le -1$.

(book/examples
 ((ad/derivative ad/erf) 0.0)
 (/ 2.0 (m/sqrt m/PI))
 ((ad/derivative ad/inv-erf) 0.5)
 ((ad/derivative ad/lambert-W) 1.0))

(charts/functions (with-derivatives [["lambert-W" ad/lambert-W]])
                  {:domain [-0.3 3.0] :title "lambert-W and its derivative" :x "$x$" :y "$y$"})

;; ## Exponential, logarithmic and trigonometric integrals

(book/defined-functions "Exponential, logarithmic and trigonometric integrals" '[E0 E1 En Ei Ein Si si Ci Cin li Li])

;; * `(E0 x)` $= e^{-x}/x$, `(E1 x)`, `(En n x)` $= \int_1^\infty e^{-xt}/t^n\,dt$ (the order $n$ has no derivative),
;;   `(Ei x)`, `(Ein x)` (the entire form).
;; * `(Si x)`, `(si x)` $= \operatorname{Si}(x) - \pi/2$, `(Ci x)`, `(Cin x)` $= \int_0^x (1 - \cos t)/t\,dt$.
;; * `(li x)` $= \int_0^x dt/\ln t$, `(Li x)` $= \operatorname{li}(x) - \operatorname{li}(2)$.

(book/examples
 ((ad/derivative ad/Si) 1.0)
 (m/sinc (/ 1.0 m/PI))
 ((ad/derivative ad/li) m/E)
 ((ad/derivative (fn [x] (ad/En 2 x))) 1.0))

(charts/functions (with-derivatives [["Si" ad/Si] ["Ci" ad/Ci]])
                  {:domain [0.2 12.0] :title "Si, Ci and their derivatives" :x "$x$" :y "$y$"})

;; ## Bessel functions

(book/defined-functions "Bessel functions" '[bessel-J bessel-J0 bessel-J1 bessel-Y bessel-Y0 bessel-Y1 bessel-I
                                              bessel-I0 bessel-I1 bessel-K bessel-K0 bessel-K1 bessel-K-half-odd
                                              bessel-K-half-odd-scaled])

;; * `(bessel-J order x)`, `(bessel-Y order x)` - the first and the second kind of a real order, and the orders 0 and 1
;;   `bessel-J0`, `bessel-J1`, `bessel-Y0`, `bessel-Y1` of `x`.
;; * `(bessel-I order x)`, `(bessel-K order x)` - the modified functions, and `bessel-I0`, `bessel-I1`, `bessel-K0`,
;;   `bessel-K1`.
;; * `(bessel-K-half-odd order x)` $= K_{order/2}(x)$ for an odd integer `order`, `(bessel-K-half-odd-scaled order x)`
;;   $= e^x K_{order/2}(x)$.
;;
;; The order has no derivative.

(book/examples
 ((ad/derivative ad/bessel-J0) 1.0)
 (- (ad/bessel-J1 1.0))
 ((ad/derivative (fn [x] (ad/bessel-J 2.0 x))) 1.0)
 ((ad/derivative (fn [x] (ad/bessel-K-half-odd 1 x))) 1.0))

(charts/functions (with-derivatives [["J0" ad/bessel-J0]])
                  {:domain [0.0 15.0] :title "bessel-J0 and its derivative" :x "$x$" :y "$y$"})

;; ## Spherical Bessel functions

(book/defined-functions "Spherical Bessel functions" '[spherical-bessel-j spherical-bessel-j0 spherical-bessel-j1
                                                        spherical-bessel-j2 spherical-bessel-y spherical-bessel-y0
                                                        spherical-bessel-y1 spherical-bessel-y2 spherical-bessel-1-i
                                                        spherical-bessel-1-i0 spherical-bessel-1-i1 spherical-bessel-1-i2
                                                        spherical-bessel-2-i spherical-bessel-2-i0 spherical-bessel-2-i1
                                                        spherical-bessel-2-i2 spherical-bessel-k spherical-bessel-k0
                                                        spherical-bessel-k1 spherical-bessel-k2])

;; Each kind has a real-order form `(spherical-bessel-j order x)` and the orders 0, 1, 2 of `x`:
;;
;; * `spherical-bessel-j`, `-y` - the first and the second kind,
;; * `spherical-bessel-1-i`, `-2-i` - the first and the second modified functions of the first kind,
;; * `spherical-bessel-k` - the modified function of the second kind.
;;
;; The order has no derivative.

(book/examples
 ((ad/derivative ad/spherical-bessel-j0) 1.0)
 (- (ad/spherical-bessel-j1 1.0))
 ((ad/derivative (fn [x] (ad/spherical-bessel-k 1.5 x))) 1.0))

(charts/functions (with-derivatives [["j0" ad/spherical-bessel-j0]])
                  {:domain [0.0 12.0] :title "spherical-bessel-j0 and its derivative" :x "$x$" :y "$y$"})

;; ## Airy functions

(book/defined-functions "Airy functions" '[airy-Ai airy-Ai' airy-Bi airy-Bi'])

;; `(airy-Ai x)`, `(airy-Bi x)` and their derivatives `airy-Ai'`, `airy-Bi'`, the solutions of $y'' = x y$. The
;; first derivative equals `airy-Ai'`, the second one equals $x \operatorname{Ai}(x)$, here at $x = 1$:

(book/examples
 ((ad/derivative ad/airy-Ai) 1.0)
 (ad/airy-Ai' 1.0)
 ((ad/derivative ad/airy-Ai 2) 1.0)
 (ad/airy-Ai 1.0))

(charts/functions (with-derivatives [["Ai" ad/airy-Ai]])
                  {:domain [-8.0 2.0] :title "airy-Ai and its derivative" :x "$x$" :y "$y$"})

;; ## Jacobi elliptic functions

(book/defined-functions "Jacobi elliptic functions"
                        '[["functions" [jacobi-sn jacobi-cn jacobi-dn jacobi-sc jacobi-sd jacobi-cs jacobi-cd jacobi-ds
                                         jacobi-dc jacobi-ns jacobi-nc jacobi-nd jacobi-am]]
                           ["inverses" [jacobi-asn jacobi-acn jacobi-adn jacobi-asc jacobi-asd jacobi-acs jacobi-acd
                                        jacobi-ads jacobi-adc jacobi-ans jacobi-anc jacobi-and]]])

;; * `(jacobi-sn u m)`, `(jacobi-cn u m)`, `(jacobi-dn u m)` and their ratios `sc`, `sd`, `cs`, `cd`, `ds`, `dc`,
;;   `ns`, `nc`, `nd`; `(jacobi-am u m)` - the amplitude.
;; * `(jacobi-asn x m)` and the other inverses: $u$ in the principal range with $\operatorname{sn}(u|m) = x$.
;;
;; The parameter $m$ has no derivative.

(book/examples
 ((ad/derivative (fn [u] (ad/jacobi-sn u 0.5))) 0.3)
 (* (ad/jacobi-cn 0.3 0.5) (ad/jacobi-dn 0.3 0.5))
 ((ad/derivative (fn [x] (ad/jacobi-asn x 0.5))) 0.3))

(charts/functions (with-derivatives [["sn" (fn [u] (ad/jacobi-sn u 0.8))]])
                  {:domain [-6.0 6.0] :title "jacobi-sn with m = 0.8 and its derivative" :x "$u$" :y "$y$"})

;; ## Incomplete elliptic integrals

(book/defined-functions "Incomplete elliptic integrals" '[elliptic-F elliptic-E elliptic-D elliptic-PI])

;; `(elliptic-F phi m)`, `(elliptic-E phi m)`, `(elliptic-D phi m)` $= (F - E)/m$ and `(elliptic-PI n phi m)`, with
;; derivatives in the amplitude $\phi$ only.

(book/examples
 ((ad/derivative (fn [phi] (ad/elliptic-F phi 0.5))) 1.0)
 (/ (m/sqrt (- 1.0 (* 0.5 (m/sq (m/sin 1.0)))))))

(charts/functions (with-derivatives [["F" (fn [phi] (ad/elliptic-F phi 0.8))]])
                  {:domain [0.0 3.0] :title "elliptic-F with m = 0.8 and its derivative" :x "$\\phi$" :y "$y$"})

;; ## Reference

(reference/reference)
