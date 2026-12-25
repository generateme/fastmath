^:kindly/hide-code
(ns polynomials
  (:require [fastmath.polynomials :as poly]
            [fastmath.core :as m]
            [fastmath.complex :as cplx]
            [fastmath.solver :as solver]
            [fastmath.calculus :as calc]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.polynomials)

;; # Polynomials {.unnumbered}

;; `fastmath.polynomials` evaluates polynomials, computes with them and provides the classical polynomial families:
;;
;; * **Evaluating polynomials by coefficients**: the value of $c_0 + c_1 x + \dots + c_n x^n$ at a real or a complex point, from coefficients given as arguments, as a sequence, or written in the code (macros).
;; * **Polynomial objects**: polynomials of a real variable with double or exact rational coefficients, created from coefficients or interpolated through points. They are evaluated, added, multiplied, differentiated, integrated, composed and divided, and their complex roots are found.
;; * **Orthogonal polynomials**: Chebyshev (four kinds), Legendre, Gegenbauer, Jacobi, Laguerre, Hermite (two conventions) and Meixner-Pollaczek. Each family gives values at a point and polynomial objects.
;; * **Non-orthogonal families**: the Bernstein basis and the Bessel polynomials.
;; * **Ince polynomials**: the trigonometric solutions of Ince's equation, used for Ince-Gaussian laser beams.
;; * *[Comparison](#comparison)*: the accuracy of the three ways to get the value of an orthogonal polynomial.
;; * *[Use cases](#use-cases)*: Ince-Gaussian beams, the quantum harmonic oscillator, a check of orthogonality, Bézier curves.

(require '[fastmath.polynomials :as poly])

;; ## Evaluating polynomials by coefficients

;; Use these functions to get the value of a polynomial known by its coefficients $c_0, c_1, \dots, c_n$, without creating an object. The value is computed with Horner's scheme:

;; $$p(x) = \sum_{k=0}^{n} c_k x^k = c_0 + x\,(c_1 + x\,(c_2 + \dots + x\,c_n))$$

(book/warning "Ascending order"
              "Coefficients go from the constant term up: `c0` first. NumPy's `polyval`, MATLAB's `polyval` and Octave expect the highest power first.")

;; ### Real coefficients

(book/defined-functions "Real coefficients" '[evalpoly makepoly mevalpoly])

;; The three functions give the value of a polynomial with real coefficients at a real point:
;;
;; * `(evalpoly x & coeffs)` returns $p(x)$, a double.
;; * `(makepoly coeffs)` returns the function $x \mapsto p(x)$.
;; * `(mevalpoly x & coeffs)` is a macro returning $p(x)$. It expands into nested multiply-adds, the fastest form for coefficients written in the code.

(book/parameters [{:name "`x`" :meaning "the point of evaluation" :values "any double"}
                  {:name "`coeffs`" :meaning "the coefficients $c_0, c_1, \\dots$, constant term first: separate arguments of `evalpoly` and `mevalpoly`, a sequence for `makepoly`" :values "numbers, a ratio is converted to a double"}])

(book/examples
 (poly/evalpoly 2.0 1 2 3)
 (poly/mevalpoly 2.0 1 2 3)
 ((poly/makepoly [1 2 3]) 2.0))

;; $p(x) = 1 - x + \tfrac12 x^2$ at the points 0, 1 and 2:

(map (poly/makepoly [1 -1 0.5]) [0.0 1.0 2.0])

;; ### Complex argument

(book/defined-functions "Complex argument" [["Complex coefficients" '[evalpoly-complex makepoly-complex mevalpoly-complex]]
                                            ["Real coefficients, complex argument" '[evalpoly-scalar-complex makepoly-scalar-complex mevalpoly-scalar-complex]]])

;; These functions give the value of a polynomial at a complex point $z$. The result is a complex number, a `Vec2` of `fastmath.complex`.
;;
;; * `(evalpoly-complex z & coeffs)` returns $p(z)$ for complex coefficients.
;; * `(makepoly-complex coeffs)` returns the function $z \mapsto p(z)$ for complex coefficients.
;; * `(mevalpoly-complex z & coeffs)` is the macro form of `evalpoly-complex`.
;; * `(evalpoly-scalar-complex z & coeffs)` returns $p(z)$ for real coefficients.
;; * `(makepoly-scalar-complex coeffs)` returns the function $z \mapsto p(z)$ for real coefficients.
;; * `(mevalpoly-scalar-complex z & coeffs)` is the macro form of `evalpoly-scalar-complex`.
;;
;; Use the `-scalar-complex` forms when the coefficients are real, for example to evaluate a real polynomial off the real line.

(book/parameters [{:name "`z`" :meaning "the point of evaluation" :values "a complex number (`Vec2` or `[re im]`) or a real number"}
                  {:name "`coeffs`" :meaning "the coefficients, constant term first: separate arguments of `eval...` and `meval...`, a sequence for `make...`" :values "complex numbers (`-complex`) or real numbers (`-scalar-complex`)"}])

(book/examples
 (poly/evalpoly-complex (cplx/complex 0 1) [1 0] [0 1] [1 0])
 (poly/evalpoly-scalar-complex (cplx/complex 0 1) 1 0 1)
 ((poly/makepoly-scalar-complex [1 2 3]) (cplx/complex 1 1)))

;; A real `z` is accepted and the result is still complex:

(poly/evalpoly-scalar-complex 2.0 1 0 1)

;; #### Domain colouring of $z^5 - 1$

;; The polynomial $z^5 - 1$ as a function of a complex $z$:

(def z5-minus-1 (poly/makepoly-scalar-complex [-1 0 0 0 0 1]))

;; Its value at the fifth root of unity $e^{2\pi i/5}$ is zero up to rounding:

(z5-minus-1 (cplx/complex (m/cos (/ m/TWO_PI 5)) (m/sin (/ m/TWO_PI 5))))

;; The domain colouring below draws `z5-minus-1`:
;;
;; * the hue is the argument of the value,
;; * the brightness is its magnitude.
;;
;; The five zeros are the points where all hues meet.

(charts/domain-colouring z5-minus-1 {:domain {:x [-1.6 1.6] :y [-1.6 1.6]} :title "$z^5 - 1$"})

;; ## Polynomial objects

;; Use a polynomial object to compute with a polynomial: add, multiply, differentiate, integrate, compose, divide, find its roots. The object holds its coefficients and is a function of a real $x$. There are two kinds:
;;
;; * `Polynomial` with double coefficients,
;; * `PolynomialR` with exact rational coefficients (integers and fractions of any size).
;;
;; Both are functions $\mathbb{R} \to \mathbb{R}$: a complex argument throws `ClassCastException`. For a complex $z$ pass the coefficients to the `-scalar-complex` functions (see [Roots](#roots)).

;; ### Creating

(book/defined-functions "Creating" [["Double coefficients" '[polynomial coeffs->polynomial]]
                                    ["Exact coefficients" '[ratio-polynomial coeffs->ratio-polynomial]]])

;; A polynomial is created from its coefficients or as the polynomial through given points:
;;
;; * `(polynomial coeffs)` returns a `Polynomial` with the coefficients `coeffs`.
;; * `(coeffs->polynomial & coeffs)` returns a `Polynomial` with the coefficients given as arguments.
;; * `(polynomial xs ys)` returns the `Polynomial` interpolating the points.
;; * `(ratio-polynomial coeffs)`, `(coeffs->ratio-polynomial & coeffs)` and `(ratio-polynomial xs ys)` return a `PolynomialR` in the same three ways.

(book/parameters [{:name "`coeffs`" :meaning "the coefficients, constant term first" :values "numbers, an empty sequence gives the zero polynomial"}
                  {:name "`xs`, `ys`" :meaning "the points $(x_i, y_i)$ to interpolate" :values "sequences of the same length $n \\ge 2$, distinct `xs`"}])

(book/examples
 (poly/polynomial [1 2 3])
 (poly/coeffs->polynomial 1 2 3)
 (poly/ratio-polynomial [1/2 0 -1/3])
 (poly/coeffs (poly/ratio-polynomial [1/2 0 -1/3])))

;; #### The interpolating polynomial

;; Through $n$ points with distinct $x_i$ passes exactly one polynomial of degree at most $n - 1$. Four points give a cubic:

(def xs [0 1 2 3])
(def ys [1 3 2 5])

(def interpolant (poly/polynomial xs ys))

interpolant

;; It takes the values `ys` at `xs`:

(map interpolant xs)

;; The cubic and the points:

(charts/functions interpolant {:domain [-0.5 3.5] :points (map vector xs ys) :x "$x$" :y "$p(x)$" :title "The cubic through four points"})

;; #### Exact coefficients from doubles

;; A `PolynomialR` reads a double as the decimal number it prints as. `0.1` becomes $1/10$:

(poly/coeffs (poly/ratio-polynomial [0.1]))

;; The double `0.1` is not exactly $1/10$: its stored binary value is the fraction below. `polynomial->ratio-polynomial` keeps that stored value (see [Describing and converting](#describing-and-converting)):

(poly/coeffs (poly/polynomial->ratio-polynomial (poly/polynomial [0.1])))

;; The interpolating form `(ratio-polynomial xs ys)` computes its coefficients in doubles and then reads them as decimals. For the points above the coefficient of $x$ is $35/6$, but the result is a long decimal fraction close to it:

(poly/coeffs (poly/ratio-polynomial xs ys))

;; #### Nominal degree

;; The degree is the number of coefficients minus one. Zero leading coefficients are kept. A polynomial minus itself keeps the degree 2:

(def quadratic (poly/polynomial [1 2 3]))

(poly/sub quadratic quadratic)

;; Differentiating more times than the degree gives the zero polynomial of degree 0:

(poly/derivative quadratic 5)

;; ### Evaluating

(book/defined-functions "Evaluating" '[evaluate])

;; A polynomial object is a function, so it is evaluated by calling it:
;;
;; * `(poly x)` for a `Polynomial` returns $p(x)$, a double.
;; * `(poly x)` for a `PolynomialR` returns the exact value, a ratio. A double `x` is read as the decimal it prints as.
;; * `(evaluate poly x)` returns $p(x)$ as a double for both kinds. For a `PolynomialR` it is the exact value rounded once.

(book/parameters [{:name "`poly`" :meaning "the polynomial" :values "a polynomial object"}
                  {:name "`x`" :meaning "the point of evaluation" :values "a real number"}])

(def exact-poly (poly/ratio-polynomial [1/3 1]))

;; $p(x) = \tfrac13 + x$ at $x = \tfrac12$, exactly and as a double:

(exact-poly 1/2)

(poly/evaluate exact-poly 0.5)

;; The double `0.1` is taken as $1/10$:

(exact-poly 0.1)

;; A polynomial maps over points like any function:

(map (poly/polynomial [0 0 1]) [1.0 2.0 3.0])

;; ### Arithmetic

(book/defined-functions "Arithmetic" '[add sub scale mult])

;; Use these to combine polynomials of the same kind:
;;
;; * `(add poly1 poly2)` returns $p_1 + p_2$, `(add poly)` returns `poly`.
;; * `(sub poly1 poly2)` returns $p_1 - p_2$, `(sub poly)` returns $-p$.
;; * `(scale poly v)` returns $v\,p$.
;; * `(mult poly1 poly2)` returns $p_1\,p_2$, `(mult poly)` returns `poly`.
;;
;; The sum and the difference have the larger of the two degrees. The product has the sum of the degrees.

(book/parameters [{:name "`poly`, `poly1`, `poly2`" :meaning "the polynomials" :values "polynomial objects of the same kind"}
                  {:name "`v`" :meaning "the factor of `scale`" :values "a number, finite for a `PolynomialR`"}])

(book/examples
 (poly/add (poly/polynomial [1 2]))
 (poly/sub (poly/polynomial [1 2]))
 (poly/mult (poly/polynomial [1 2]))
 (poly/scale (poly/polynomial [1 2]) 0.5))

;; #### Sum

;; $$(1 + 2x) + 3x^2 = 1 + 2x + 3x^2$$

(poly/add (poly/polynomial [1 2]) (poly/polynomial [0 0 3]))

;; #### Difference

;; $$(1 + 2x + 3x^2) - (1 + x) = x + 3x^2$$

(poly/sub (poly/polynomial [1 2 3]) (poly/polynomial [1 1]))

;; #### Scaling

;; $$\tfrac13\,(1 + 2x) = \tfrac13 + \tfrac23 x$$

(poly/coeffs (poly/scale (poly/ratio-polynomial [1 2]) 1/3))

;; #### Product

;; $$(x - 1)(x + 1) = x^2 - 1$$

(poly/mult (poly/ratio-polynomial [-1 1]) (poly/ratio-polynomial [1 1]))

(book/warning "One kind at a time"
              "`add`, `sub`, `mult`, `compose` and `divide` need two polynomials of the same kind. A `Polynomial` with a `PolynomialR` throws `IllegalArgumentException`. Convert one of them first (see [Describing and converting](#describing-and-converting)).")

;; ### Calculus

(book/defined-functions "Calculus" '[derivative integrate])

;; Use these to differentiate and integrate a polynomial exactly:
;;
;; * `(derivative poly)` returns $p'$, `(derivative poly order)` the derivative of the given order.
;; * `(integrate poly)` returns the antiderivative $P$ with the constant term 0, `(integrate poly order)` integrates `order` times.
;; * `(integrate poly a b)` returns the definite integral from `a` to `b`, a number.
;;
;; For $p(x) = \sum_{k=0}^{n} c_k x^k$ the derivative and the antiderivative are

;; $$p'(x) = \sum_{k=1}^{n} k\,c_k\,x^{k-1}$$

;; $$P(x) = \sum_{k=0}^{n} \frac{c_k}{k+1} x^{k+1}$$

;; and the definite integral is

;; $$\int_a^b p(x)\,dx = P(b) - P(a)$$

;; Each derivative lowers the degree by one (down to 0), each integration raises it by one.

(book/parameters [{:name "`poly`" :meaning "the polynomial $p$" :values "a polynomial object"}
                  {:name "`order`" :meaning "how many times to differentiate or integrate" :values "non-negative integer, default 1, 0 returns `poly`"}
                  {:name "`a`, `b`" :meaning "the bounds of the definite integral" :values "numbers, `b < a` gives the negated integral"}])

;; The cubic used in this section and in [Roots](#roots):
;;
;; $$p(x) = x^3 - 2x + 1$$

(def cubic (poly/polynomial [1 -2 0 1]))

(book/examples
 (poly/derivative cubic)
 (poly/derivative cubic 2)
 (poly/integrate cubic)
 (poly/integrate (poly/ratio-polynomial [1 -2 0 1]) 2)
 (poly/integrate cubic 0 2)
 (poly/integrate (poly/ratio-polynomial [1 -2 0 1]) 0 2))

;; #### Degree after differentiation and integration

;; The degree of $p$, of $p'$, of $p''$ and of $P$:

(map poly/degree [cubic (poly/derivative cubic) (poly/derivative cubic 2) (poly/integrate cubic)])

;; #### $p$ with its derivative and antiderivative

;; The derivative and the antiderivative of $p(x) = x^3 - 2x + 1$ are
;;
;; $$p'(x) = 3x^2 - 2, \qquad P(x) = x - x^2 + \tfrac14 x^4$$
;;
;; $p'$ is zero where $p$ has its extrema, and $P$ has its extrema where $p$ crosses zero:

(def cubic-derivative (poly/derivative cubic))
(def cubic-antiderivative (poly/integrate cubic))

(charts/functions [["$p(x)$" cubic]
                   ["$p'(x)$" cubic-derivative]
                   ["$P(x)$" cubic-antiderivative]]
                  {:domain [-2 2] :y-domain [-4 6] :x "$x$" :y "$y$" :title "$p(x) = x^3 - 2x + 1$, its derivative and antiderivative"})

;; ### Composition and division

(book/defined-functions "Composition and division" '[compose divide])

;; Use these to substitute one polynomial into another and to divide polynomials:
;;
;; * `(compose p q)` returns the polynomial $p(q(x))$.
;; * `(divide p d)` returns the vector `[quotient remainder]` of the long division of $p$ by $d$:

;; $$p = \text{quotient} \cdot d + \text{remainder}, \qquad \deg(\text{remainder}) < \deg d$$

(book/parameters [{:name "`p`, `q`" :meaning "`compose`: the outer polynomial $p$ and the inner polynomial $q$" :values "polynomial objects of the same kind"}
                  {:name "`p`, `d`" :meaning "`divide`: the dividend $p$ and the divisor $d$" :values "polynomial objects of the same kind, `d` not zero"}])

(book/examples
 (poly/compose (poly/polynomial [1 0 1]) (poly/polynomial [0 1 1]))
 (poly/divide (poly/polynomial [1 2 3 4]) (poly/polynomial [1 0 2]))
 (poly/divide (poly/polynomial [1 2 3]) (poly/polynomial [2])))

;; #### Composition

;; With $p(x) = 1 + x^2$ and $q(x) = x + x^2$:
;;
;; $$p(q(x)) = 1 + (x + x^2)^2 = 1 + x^2 + 2x^3 + x^4$$

(poly/compose (poly/ratio-polynomial [1 0 1]) (poly/ratio-polynomial [0 1 1]))

;; #### Division without a remainder

;; $$x^3 - 1 = (x^2 + x + 1)(x - 1) + 0$$

(poly/divide (poly/ratio-polynomial [-1 0 0 1]) (poly/ratio-polynomial [-1 1]))

;; #### Division with a remainder

;; $$4x^3 + 3x^2 + 2x + 1 = \left(2x + \tfrac32\right)(2x^2 + 1) - \tfrac12$$

(map poly/coeffs (poly/divide (poly/ratio-polynomial [1 2 3 4]) (poly/ratio-polynomial [1 0 2])))

(book/warning "Divisor"
              "Zero leading coefficients of the divisor are dropped first. Dividing by the zero polynomial throws `IllegalArgumentException`. Dividing by a constant gives the zero remainder.")

;; ### Describing and converting

(book/defined-functions "Describing and converting" [["Describing" '[coeffs degree]]
                                                     ["Converting" '[polynomial->ratio-polynomial ratio-polynomial->polynomial]]])

;; Use these to read a polynomial and to switch between the two kinds:
;;
;; * `(coeffs poly)` returns the coefficients, constant term first: doubles for a `Polynomial`, ratios for a `PolynomialR`.
;; * `(degree poly)` returns the nominal degree, the number of coefficients minus one.
;; * `(polynomial->ratio-polynomial poly)` returns a `PolynomialR` with the exact stored values of the doubles.
;; * `(ratio-polynomial->polynomial poly)` returns a `Polynomial` with the nearest doubles.
;;
;; A printed polynomial shows at most 11 terms with 4 decimal places. `coeffs` gives the exact values.

(book/parameters [{:name "`poly`" :meaning "the polynomial" :values "a polynomial object; a conversion returns a polynomial of the target kind unchanged"}])

(book/examples
 (poly/coeffs (poly/polynomial [1 2 3]))
 (poly/degree (poly/polynomial [1 2 0]))
 (poly/coeffs (poly/polynomial->ratio-polynomial (poly/polynomial [0.5 1])))
 (poly/ratio-polynomial->polynomial (poly/ratio-polynomial [1/3 1])))

;; ### Roots

;; `fastmath.solver/polyroot` finds all roots of a polynomial object or of a coefficient sequence (see [Root finding](root_finding.html)). The roots are complex numbers (`Vec2`), also the real ones. The roots of $p(x) = x^3 - 2x + 1$:

(book/margin "`fastmath.solver/polyroot` with `{:info? true}` also returns the backward errors and the condition numbers of the roots.")

(solver/polyroot cubic)

;; A polynomial object takes only a real $x$. To see $p$ on the complex plane, evaluate its coefficients with `makepoly-scalar-complex`:

(def cubic-complex (poly/makepoly-scalar-complex (poly/coeffs cubic)))

;; The domain colouring of `cubic-complex` with the roots as dots: all three roots lie on the real axis.

(charts/domain-colouring cubic-complex
                         {:domain {:x [-2.2 2.2] :y [-2.2 2.2]} :points (solver/polyroot cubic)
                          :title "$x^3 - 2x + 1$ and its roots"})

;; ## Orthogonal polynomials

;; Use these families for series expansions, approximation, quadrature and the special functions of physics. Polynomials $p_0, p_1, \dots$ of degrees $0, 1, \dots$ are *orthogonal* on an interval $(a, b)$ with a weight $w(x) > 0$ when
;;
;; $$\int_a^b p_m(x)\,p_n(x)\,w(x)\,dx = 0 \quad \text{for } m \neq n$$
;;
;; Every such family satisfies a three-term recurrence, which the `eval-*` functions run:
;;
;; $$p_{n+1}(x) = (a_n x + b_n)\,p_n(x) - c_n\,p_{n-1}(x)$$

;; | Family | Polynomial | Interval | Weight $w(x)$ | Constraints |
;; |:--|:--|:--|:--|:--|
;; | Chebyshev, 1st kind | $T_n(x)$ | $[-1, 1]$ | $(1-x^2)^{-1/2}$ | |
;; | Chebyshev, 2nd kind | $U_n(x)$ | $[-1, 1]$ | $(1-x^2)^{1/2}$ | |
;; | Chebyshev, 3rd kind | $V_n(x)$ | $[-1, 1]$ | $(1+x)^{1/2}(1-x)^{-1/2}$ | |
;; | Chebyshev, 4th kind | $W_n(x)$ | $[-1, 1]$ | $(1-x)^{1/2}(1+x)^{-1/2}$ | |
;; | Legendre | $P_n(x)$ | $[-1, 1]$ | $1$ | |
;; | Gegenbauer | $C_n^{(\alpha)}(x)$ | $[-1, 1]$ | $(1-x^2)^{\alpha-1/2}$ | $\alpha > -\tfrac12$, $\alpha \neq 0$ |
;; | Jacobi | $P_n^{(\alpha,\beta)}(x)$ | $[-1, 1]$ | $(1-x)^{\alpha}(1+x)^{\beta}$ | $\alpha, \beta > -1$ |
;; | Laguerre | $L_n^{(\alpha)}(x)$ | $[0, \infty)$ | $x^{\alpha} e^{-x}$ | $\alpha > -1$ |
;; | Hermite (physicists') | $H_n(x)$ | $(-\infty, \infty)$ | $e^{-x^2}$ | |
;; | Hermite (probabilists') | $He_n(x)$ | $(-\infty, \infty)$ | $e^{-x^2/2}$ | |
;; | Meixner-Pollaczek | $P_n^{(\lambda)}(x; \phi)$ | $(-\infty, \infty)$ | $e^{(2\phi-\pi)x}\,\lvert\Gamma(\lambda + ix)\rvert^2$ | $\lambda > 0$, $0 < \phi < \pi$ |

(book/margin "Definitions, weights and recurrences:\n\n- [DLMF 18.3](https://dlmf.nist.gov/18.3), Table 18.3.1\n- [DLMF 18.9](https://dlmf.nist.gov/18.9)\n- Meixner-Pollaczek: [DLMF 18.19](https://dlmf.nist.gov/18.19)")

;; Each family comes in three forms:
;;
;; * `eval-*` returns the value at a point,
;; * `*-ratio` returns a `PolynomialR` with exact coefficients,
;; * the function without a suffix returns a `Polynomial`.
;;
;; The letter in the function name is the symbol of the polynomial: `eval-chebyshev-T` is $T_n$, `eval-laguerre-L` is $L_n^{(\alpha)}$.

;; | Family | Value | Exact polynomial | Double polynomial |
;; |:--|:--|:--|:--|
;; | Chebyshev $T_n, U_n, V_n, W_n$ | `eval-chebyshev-T` ... | `chebyshev-T-ratio` ... | `chebyshev-T` ... |
;; | Legendre $P_n$ | `eval-legendre-P` | `legendre-P-ratio` | `legendre-P` |
;; | Gegenbauer $C_n^{(\alpha)}$ | `eval-gegenbauer-C` | `gegenbauer-C-ratio` | `gegenbauer-C` |
;; | Jacobi $P_n^{(\alpha,\beta)}$ | `eval-jacobi-P` | `jacobi-P-ratio` | `jacobi-P` |
;; | Laguerre $L_n^{(\alpha)}$ | `eval-laguerre-L` | `laguerre-L-ratio` | `laguerre-L` |
;; | Hermite $H_n$, $He_n$ | `eval-hermite-H`, `eval-hermite-He` | `hermite-H-ratio`, `hermite-He-ratio` | `hermite-H`, `hermite-He` |
;; | Meixner-Pollaczek $P_n^{(\lambda)}$ | `eval-meixner-pollaczek-P` | `meixner-pollaczek-P-ratio` | `meixner-pollaczek-P` |

;; All families share two arguments:

(book/parameters [{:name "`degree`" :meaning "the degree $n$ of the polynomial" :values "integer $0 \\le n <$ `Integer/MAX_VALUE`, a non-integer is truncated"}
                  {:name "`x`" :meaning "the point of evaluation (`eval-*` only)" :values "any double; the polynomial is defined on the whole real line, not only on the interval of orthogonality"}])

;; #### Value, object and exact object

;; The three forms of $T_5$ at $x = 0.3$: `eval-chebyshev-T` runs the recurrence, the `Polynomial` evaluates its power-basis coefficients, the `PolynomialR` gives the exact value at $3/10$.

(poly/eval-chebyshev-T 5 0.3)

((poly/chebyshev-T 5) 0.3)

((poly/chebyshev-T-ratio 5) 3/10)

(book/warning "Values: use `eval-*`"
              "The `eval-*` functions run the recurrence and stay accurate at any degree. The polynomial objects store the coefficients in the power basis, which are large and alternate in sign, so evaluating them loses digits as the degree grows (see [Comparison](#comparison)). Use the objects for algebra (derivatives, products, exact coefficients) and `eval-*` for values.")

(book/possible-issue
 "the power basis at a high degree"
 "At degree 100 the `Polynomial` gives $T_{100}(1)$ far from its true value 1, which `eval-chebyshev-T` returns:"
 (book/examples
  ((poly/chebyshev-T 100) 1.0)
  (poly/eval-chebyshev-T 100 1.0)))

;; ### Chebyshev

(book/defined-functions "Chebyshev" [["First kind $T_n$" '[eval-chebyshev-T chebyshev-T-ratio chebyshev-T]]
                                     ["Second kind $U_n$" '[eval-chebyshev-U chebyshev-U-ratio chebyshev-U]]
                                     ["Third kind $V_n$" '[eval-chebyshev-V chebyshev-V-ratio chebyshev-V]]
                                     ["Fourth kind $W_n$" '[eval-chebyshev-W chebyshev-W-ratio chebyshev-W]]])

;; Chebyshev polynomials are the basis of near-best polynomial approximation on $[-1, 1]$. The four kinds share the recurrence
;;
;; $$p_{n+1} = 2x\,p_n - p_{n-1}$$
;;
;; and differ in $p_1$. With $x = \cos\theta$ they are trigonometric. For each kind $X$ in `T`, `U`, `V`, `W`:
;;
;; * `(eval-chebyshev-X degree x)` returns the value, a double,
;; * `(chebyshev-X-ratio degree)` returns a `PolynomialR`,
;; * `(chebyshev-X degree)` returns a `Polynomial`.

^:kindly/hide-code
(def chebyshev-options {:domain [-1 1] :y-domain [-4 4] :x "$x$"})

(book/tabs 4
           ["First kind $T_n$"
            "$$T_n(\\cos\\theta) = \\cos(n\\theta), \\qquad T_0 = 1,\\ T_1 = x$$"
            (charts/functions (charts/family "$T_%d$" poly/eval-chebyshev-T (range 6)) (assoc chebyshev-options :title "Chebyshev $T_n$, first kind" :y "$T_n(x)$"))]
           ["Second kind $U_n$"
            "$$U_n(\\cos\\theta) = \\frac{\\sin((n+1)\\theta)}{\\sin\\theta}, \\qquad U_0 = 1,\\ U_1 = 2x$$"
            (charts/functions (charts/family "$U_%d$" poly/eval-chebyshev-U (range 6)) (assoc chebyshev-options :title "Chebyshev $U_n$, second kind" :y "$U_n(x)$"))]
           ["Third kind $V_n$"
            "$$V_n(\\cos\\theta) = \\frac{\\cos((n+\\frac12)\\theta)}{\\cos(\\theta/2)}, \\qquad V_0 = 1,\\ V_1 = 2x - 1$$"
            (charts/functions (charts/family "$V_%d$" poly/eval-chebyshev-V (range 6)) (assoc chebyshev-options :title "Chebyshev $V_n$, third kind" :y "$V_n(x)$"))]
           ["Fourth kind $W_n$"
            "$$W_n(\\cos\\theta) = \\frac{\\sin((n+\\frac12)\\theta)}{\\sin(\\theta/2)}, \\qquad W_0 = 1,\\ W_1 = 2x + 1$$"
            (charts/functions (charts/family "$W_%d$" poly/eval-chebyshev-W (range 6)) (assoc chebyshev-options :title "Chebyshev $W_n$, fourth kind" :y "$W_n(x)$"))])

(book/examples
 (poly/eval-chebyshev-T 3 0.5)
 (poly/chebyshev-T-ratio 4)
 (poly/eval-chebyshev-U 3 0.5)
 (poly/eval-chebyshev-V 2 2.0)
 (poly/chebyshev-W 3))

(book/warning "Third and fourth kind conventions"
              "The third and fourth kinds follow [DLMF 18.3](https://dlmf.nist.gov/18.3). Some older sources swap the two names.")

;; #### Outside $[-1, 1]$

;; All four kinds extend outside $[-1, 1]$ by the same recurrence. There they grow like $x^n$ instead of oscillating. $T_n$ on $[-1.5, 1.5]$:

(charts/functions (charts/family "$T_%d$" poly/eval-chebyshev-T (range 6))
                  {:domain [-1.5 1.5] :y-domain [-6 6] :x "$x$" :y "$T_n(x)$" :title "Chebyshev $T_n$ outside $[-1, 1]$"})

;; ### Legendre, Gegenbauer, Jacobi

(book/defined-functions "Legendre, Gegenbauer, Jacobi" [["Legendre $P_n$" '[eval-legendre-P legendre-P-ratio legendre-P]]
                                                        ["Gegenbauer $C_n^{(\\alpha)}$" '[eval-gegenbauer-C gegenbauer-C-ratio gegenbauer-C]]
                                                        ["Jacobi $P_n^{(\\alpha,\\beta)}$" '[eval-jacobi-P jacobi-P-ratio jacobi-P]]])

;; These are the families of $[-1, 1]$ with polynomial weights: Legendre for the constant weight (Gauss quadrature, multipole expansions), Gegenbauer and Jacobi for weights vanishing at the ends. The three families are nested:
;;
;; * Legendre polynomials $P_n$ (`*-legendre-P`) are the Gegenbauer polynomials of order $\tfrac12$,
;; * Gegenbauer polynomials $C_n^{(\alpha)}$ (`*-gegenbauer-C`) are Jacobi polynomials with both exponents equal to $\alpha - \tfrac12$, up to a factor,
;; * Jacobi polynomials $P_n^{(\alpha,\beta)}$ (`*-jacobi-P`) are the general case.
;;
;; The Legendre recurrence:
;;
;; $$n P_n = (2n-1)\,x\,P_{n-1} - (n-1)\,P_{n-2}, \qquad P_0 = 1,\ P_1 = x$$
;;
;; The Gegenbauer recurrence:
;;
;; $$n\,C_n^{(\alpha)} = 2x\,(n+\alpha-1)\,C_{n-1}^{(\alpha)} - (n+2\alpha-2)\,C_{n-2}^{(\alpha)}, \qquad C_0^{(\alpha)} = 1,\ C_1^{(\alpha)} = 2\alpha x$$
;;
;; The Jacobi polynomials as a sum:
;;
;; $$P_n^{(\alpha,\beta)}(x) = \sum_{k=0}^{n} \binom{n+\alpha}{n-k}\binom{n+\beta}{k} \left(\frac{x-1}{2}\right)^k \left(\frac{x+1}{2}\right)^{n-k}$$
;;
;; The calls follow the order of the formulas:
;;
;; * `(eval-legendre-P degree x)` is $P_n(x)$; `(legendre-P-ratio degree)` and `(legendre-P degree)` return the polynomial.
;; * `(eval-gegenbauer-C degree order x)` is $C_n^{(\alpha)}(x)$ and `(eval-gegenbauer-C degree x)` is $C_n^{(1)}(x)$; `(gegenbauer-C-ratio degree order)`, `(gegenbauer-C degree order)` and `(gegenbauer-C degree)` return the polynomial.
;; * `(eval-jacobi-P degree alpha beta x)` is $P_n^{(\alpha,\beta)}(x)$; `(jacobi-P-ratio degree alpha beta)` and `(jacobi-P degree alpha beta)` return the polynomial.

(book/parameters [{:name "`degree`, `x`" :meaning "$n$ and $x$, as for all families" :values "see above"}
                  {:name "`order`" :meaning "Gegenbauer $\\alpha$, the weight is $(1-x^2)^{\\alpha-1/2}$. 1 gives $U_n$, $\\tfrac12$ gives $P_n$" :values "any real, default 1 (`eval-gegenbauer-C` and `gegenbauer-C` without `order`)" :orthogonal "$\\alpha > -\\tfrac12$, $\\alpha \\neq 0$"}
                  {:name "`alpha`, `beta`" :meaning "Jacobi $\\alpha$, $\\beta$, the exponents of the weight at $x = 1$ and $x = -1$" :values "any real" :orthogonal "$\\alpha, \\beta > -1$"}])

(charts/arrange [(charts/functions (charts/family "$P_%d$" poly/eval-legendre-P (range 6))
                                   {:domain [-1 1] :title "Legendre $P_n$" :x "$x$" :y "$P_n(x)$"})
                 (charts/functions (vec (for [a [0.5 1.0 2.0 3.0]]
                                          [(str "$\\alpha = " a "$") (fn [x] (poly/eval-gegenbauer-C 4 a x))]))
                                   {:domain [-1 1] :title "Gegenbauer $C_4^{(\\alpha)}$" :x "$x$" :y "$C_4^{(\\alpha)}(x)$"})]
                {:columns 2 :title "Legendre and Gegenbauer polynomials"})

(charts/functions (vec (for [[a b] [[0 0] [1 0] [0 1] [2 2] [-0.5 -0.5]]]
                         [(str "$\\alpha=" a ", \\beta=" b "$") (fn [x] (poly/eval-jacobi-P 4 a b x))]))
                  {:domain [-1 1] :y-domain [-3 6] :title "Jacobi $P_4^{(\\alpha,\\beta)}$" :x "$x$" :y "$P_4^{(\\alpha,\\beta)}(x)$"})

(book/examples
 (poly/eval-legendre-P 3 0.5)
 (poly/legendre-P-ratio 3)
 (poly/eval-gegenbauer-C 3 2.0 0.5)
 (poly/eval-gegenbauer-C 3 0.5)
 (poly/eval-jacobi-P 3 1.0 2.0 0.5)
 (poly/jacobi-P-ratio 2 1 1))

(book/warning "Gegenbauer of order 0"
              "For $\\alpha = 0$ the polynomials $C_n^{(0)}$ are 0 for $n \\geq 1$ (the convention of SciPy and mpmath), not the limit $\\frac{2}{n} T_n$.")

;; ### Laguerre

(book/defined-functions "Laguerre" '[eval-laguerre-L laguerre-L-ratio laguerre-L])

;; The generalized Laguerre polynomials $L_n^{(\alpha)}$ (`*-laguerre-L`) are orthogonal on $[0, \infty)$; they give the radial part of the hydrogen atom's wave functions and Gauss-Laguerre quadrature. As a sum:
;;
;; $$L_n^{(\alpha)}(x) = \sum_{k=0}^{n} (-1)^k \binom{n+\alpha}{n-k} \frac{x^k}{k!}$$
;;
;; and their recurrence:
;;
;; $$n L_n^{(\alpha)} = (2n-1+\alpha-x)\,L_{n-1}^{(\alpha)} - (n-1+\alpha)\,L_{n-2}^{(\alpha)}$$
;;
;; The calls:
;;
;; * `(eval-laguerre-L degree order x)` is $L_n^{(\alpha)}(x)$ and `(eval-laguerre-L degree x)` is $L_n^{(0)}(x)$.
;; * `(laguerre-L-ratio degree order)` returns a `PolynomialR`.
;; * `(laguerre-L degree order)` and `(laguerre-L degree)` return a `Polynomial`.

(book/parameters [{:name "`degree`, `x`" :meaning "$n$ and $x$, as for all families" :values "see above"}
                  {:name "`order`" :meaning "$\\alpha$, the exponent of the weight $x^{\\alpha} e^{-x}$. 0 gives the Laguerre polynomials" :values "any real, default 0 (`eval-laguerre-L` and `laguerre-L` without `order`)" :orthogonal "$\\alpha > -1$"}])

(charts/arrange [(charts/functions (charts/family "$L_%d$" (fn [n x] (poly/eval-laguerre-L n x)) (range 6))
                                   {:domain [0 15] :y-domain [-10 20] :title "$L_n$" :x "$x$" :y "$L_n(x)$"})
                 (charts/functions (vec (for [a (range 5)]
                                          [(str "$\\alpha = " a "$") (fn [x] (poly/eval-laguerre-L 3 a x))]))
                                   {:domain [-1 10] :y-domain [-8 12] :title "$L_3^{(\\alpha)}$" :x "$x$" :y "$L_3^{(\\alpha)}(x)$"})]
                {:columns 2 :title "Laguerre polynomials"})

(book/examples
 (poly/eval-laguerre-L 3 1.5)
 (poly/eval-laguerre-L 3 0.5 1.5)
 (poly/laguerre-L-ratio 3 0))

;; ### Hermite

(book/defined-functions "Hermite" [["Physicists' $H_n$" '[eval-hermite-H hermite-H-ratio hermite-H]]
                                   ["Probabilists' $He_n$" '[eval-hermite-He hermite-He-ratio hermite-He]]])

;; Hermite polynomials are orthogonal on the whole real line with a Gaussian weight; they give the states of the quantum harmonic oscillator (see [Use cases](#use-cases)) and the Gram-Charlier and Edgeworth expansions of densities. Two conventions are in use:
;;
;; * the physicists' $H_n$ (`*-hermite-H`) with the weight $e^{-x^2}$,
;; * the probabilists' $He_n$ (`*-hermite-He`) with the weight $e^{-x^2/2}$, the density of the standard normal distribution up to a constant.
;;
;; They are related by
;;
;; $$H_n(x) = 2^{n/2}\,He_n(\sqrt{2}\,x)$$
;;
;; For each convention $X$ in `H`, `He`:
;;
;; * `(eval-hermite-X degree x)` returns the value, a double,
;; * `(hermite-X-ratio degree)` returns a `PolynomialR`,
;; * `(hermite-X degree)` returns a `Polynomial`.
;;
;; The values grow fast, so the chart of $H_n$ scales it by $2^{-n}$ to make the leading coefficients 1.

(book/tabs 4
           ["Physicists' $H_n$"
            "$$H_0 = 1,\\quad H_1 = 2x,\\quad H_n = 2x\\,H_{n-1} - 2(n-1)\\,H_{n-2}$$"
            (charts/functions (charts/family "$2^{-%1$d}H_%1$d$" (fn [n x] (m// (poly/eval-hermite-H n x) (m/pow 2.0 n))) (range 6))
                              {:domain [-3 3] :y-domain [-6 6] :x "$x$" :y "$2^{-n}H_n(x)$" :title "Physicists' Hermite $H_n$, scaled by $2^{-n}$"})]
           ["Probabilists' $He_n$"
            "$$He_0 = 1,\\quad He_1 = x,\\quad He_n = x\\,He_{n-1} - (n-1)\\,He_{n-2}$$"
            (charts/functions (charts/family "$He_%d$" poly/eval-hermite-He (range 6))
                              {:domain [-4 4] :y-domain [-10 10] :x "$x$" :y "$He_n(x)$" :title "Probabilists' Hermite $He_n$"})])

(book/examples
 (poly/eval-hermite-H 3 0.5)
 (poly/eval-hermite-He 3 0.5)
 (poly/hermite-H-ratio 4)
 (poly/hermite-He 4))

;; ### Meixner-Pollaczek

(book/defined-functions "Meixner-Pollaczek" '[eval-meixner-pollaczek-P meixner-pollaczek-P-ratio meixner-pollaczek-P])

;; The Meixner-Pollaczek polynomials $P_n^{(\lambda)}(x; \phi)$ (`*-meixner-pollaczek-P`) are orthogonal on the whole real line with a skewed weight; they appear in the representation theory of $SU(1,1)$ and in quantum models with a Gamma-function weight. They start with
;;
;; $$P_0^{(\lambda)} = 1, \qquad P_1^{(\lambda)}(x; \phi) = 2(\lambda\cos\phi + x\sin\phi)$$
;;
;; and satisfy the recurrence
;;
;; $$n P_n^{(\lambda)} = 2\left(x \sin\phi + (n-1+\lambda)\cos\phi\right) P_{n-1}^{(\lambda)} - (n-2+2\lambda)\,P_{n-2}^{(\lambda)}$$
;;
;; The calls:
;;
;; * `(eval-meixner-pollaczek-P degree lambda phi x)` is $P_n^{(\lambda)}(x; \phi)$.
;; * `(meixner-pollaczek-P-ratio degree lambda phi)` returns a `PolynomialR`.
;; * `(meixner-pollaczek-P degree lambda phi)` returns a `Polynomial`.

(book/parameters [{:name "`degree`, `x`" :meaning "$n$ and $x$, as for all families" :values "see above"}
                  {:name "`lambda`" :meaning "$\\lambda$, the shape of the weight $\\lvert\\Gamma(\\lambda + ix)\\rvert^2$" :values "any real" :orthogonal "$\\lambda > 0$"}
                  {:name "`phi`" :meaning "$\\phi$, the skew of the weight $e^{(2\\phi - \\pi)x}$. $\\phi = \\pi/2$ gives an even weight" :values "any real" :orthogonal "$0 < \\phi < \\pi$"}])

(charts/functions (charts/family "$P_%d^{(1)}(x;\\pi/3)$" (fn [n x] (poly/eval-meixner-pollaczek-P n 1.0 (/ m/PI 3) x)) (range 5))
                  {:domain [-4 2] :y-domain [-6 6] :x "$x$" :y "$P_n^{(1)}(x; \\pi/3)$" :title "Meixner-Pollaczek $P_n^{(1)}(x; \\pi/3)$"})

;; $\lambda$ scales the polynomial and its zeros, $\phi$ skews it (degree 3):

(charts/arrange [(charts/functions (vec (for [l [0.5 1.0 2.0]]
                                          [(str "$\\lambda = " l "$") (fn [x] (poly/eval-meixner-pollaczek-P 3 l (/ m/PI 2) x))]))
                                   {:domain [-3 3] :y-domain [-6 6] :title "$P_3^{(\\lambda)}(x; \\pi/2)$" :x "$x$" :y "$P_3$"})
                 (charts/functions (vec (for [[label phi] [["\\pi/4" (/ m/PI 4)] ["\\pi/2" (/ m/PI 2)] ["3\\pi/4" (* 0.75 m/PI)]]]
                                          [(str "$\\phi = " label "$") (fn [x] (poly/eval-meixner-pollaczek-P 3 1.0 phi x))]))
                                   {:domain [-3 3] :y-domain [-6 6] :title "$P_3^{(1)}(x; \\phi)$" :x "$x$" :y "$P_3$"})]
                {:columns 2 :title "Meixner-Pollaczek $P_3$ by $\\lambda$ and $\\phi$"})

(book/examples
 (poly/eval-meixner-pollaczek-P 3 1.0 (/ m/PI 3) 0.5)
 (poly/meixner-pollaczek-P 2 1.0 (/ m/PI 2)))

;; ## Non-orthogonal families

;; These families are not orthogonal on the real line, but each has its own use: the Bernstein basis for curves and shape-preserving approximation, the Bessel polynomials for filters. They take the shared arguments `degree` and `x` of the orthogonal families.

;; ### Bernstein

(book/defined-functions "Bernstein" '[eval-bernstein bernstein])

;; The Bernstein basis polynomials $b_{k,n}$ (`eval-bernstein`, `bernstein`) weight the control points of Bézier curves (see [Use cases](#use-cases)) and build polynomial approximations that keep the shape of the data:
;;
;; $$b_{k,n}(x) = \binom{n}{k} x^k (1-x)^{n-k}, \qquad 0 \le k \le n$$
;;
;; * The $n+1$ polynomials of degree $n$ are non-negative on $[0, 1]$.
;; * $b_{k,n}(x)$ is the probability of $k$ successes in $n$ trials with the success probability $x$.
;; * They are a basis, not an orthogonal family, and have no `-ratio` form.
;;
;; The calls:
;;
;; * `(eval-bernstein degree order x)` is $b_{k,n}(x)$ with $n$ = `degree` and $k$ = `order`.
;; * `(bernstein degree order)` returns $b_{k,n}$ as a `Polynomial`.

(book/parameters [{:name "`degree`" :meaning "$n$, the degree" :values "non-negative integer"}
                  {:name "`order`" :meaning "$k$, the index of the basis polynomial" :values "integer, the polynomial is 0 outside $0 \\le k \\le n$"}
                  {:name "`x`" :meaning "the point of evaluation (`eval-bernstein` only)" :values "any double"}])

(charts/functions (charts/family "$b_{%d,5}$" (fn [k x] (poly/eval-bernstein 5 k x)) (range 6))
                  {:domain [0 1] :x "$x$" :y "$b_{k,5}(x)$" :title "Bernstein basis of degree 5"})

(book/examples
 (poly/eval-bernstein 5 2 0.3)
 (poly/bernstein 3 1))

;; #### Partition of unity

;; The basis polynomials of a given degree sum to 1 at every $x$:
;;
;; $$\sum_{k=0}^{n} b_{k,n}(x) = 1$$
;;
;; For $n = 5$ at $x = 0.3$:

(reduce + (map (fn [k] (poly/eval-bernstein 5 k 0.3)) (range 6)))

;; ### Bessel

(book/defined-functions "Bessel" [["Bessel $y_n$" '[eval-bessel-y bessel-y-ratio bessel-y]]
                                  ["Reverse Bessel $\\theta_n$" '[eval-bessel-t bessel-t-ratio bessel-t]]])

;; The reverse Bessel polynomials are the denominators of the transfer functions of Bessel filters, the filters with the flattest group delay. There are two families:
;;
;; * the Bessel polynomials $y_n$ (`*-bessel-y`),
;; * the reverse Bessel polynomials $\theta_n$ (`*-bessel-t`, `t` for $\theta$).
;;
;; The polynomials $y_n$ as a sum:
;;
;; $$y_n(x) = \sum_{k=0}^{n} \frac{(n+k)!}{(n-k)!\,k!} \left(\frac{x}{2}\right)^k$$
;;
;; and their recurrence:
;;
;; $$y_n = (2n-1)\,x\,y_{n-1} + y_{n-2}$$
;;
;; The reverse polynomials have the same coefficients in the reverse order:
;;
;; $$\theta_n(x) = x^n\,y_n(1/x) = \sum_{k=0}^{n} \frac{(n+k)!}{(n-k)!\,k!} \frac{x^{n-k}}{2^k}$$
;;
;; For each family $X$ in `y`, `t`:
;;
;; * `(eval-bessel-X degree x)` returns the value, a double,
;; * `(bessel-X-ratio degree)` returns a `PolynomialR`,
;; * `(bessel-X degree)` returns a `Polynomial`.

(charts/arrange [(charts/functions (charts/family "$y_%d$" poly/eval-bessel-y (range 5))
                                   {:domain [-1.5 1] :y-domain [-3 6] :title "$y_n$" :x "$x$" :y "$y_n(x)$"})
                 (charts/functions (charts/family "$\\theta_%d$" poly/eval-bessel-t (range 5))
                                   {:domain [-6 2] :y-domain [-30 60] :title "$\\theta_n$" :x "$x$" :y "$\\theta_n(x)$"})]
                {:columns 2 :title "Bessel and reverse Bessel polynomials"})

(book/examples
 (poly/eval-bessel-y 3 0.5)
 (poly/bessel-y-ratio 3)
 (poly/eval-bessel-t 3 0.5)
 (poly/bessel-t-ratio 3))

(book/warning "Not orthogonal on the real line"
              "Bessel polynomials are orthogonal only on a contour in the complex plane (the unit circle, with the weight $e^{-2/z}$, [DLMF 18.34](https://dlmf.nist.gov/18.34)).")

;; ## Ince polynomials

(book/defined-functions "Ince polynomials" [["Angular" '[ince-C ince-S]]
                                            ["Radial" '[ince-C-radial ince-S-radial]]
                                            ["Coefficients" '[ince-C-coeffs ince-S-coeffs]]])

;; Ince polynomials describe Ince-Gaussian laser beams, the modes of a resonator in elliptic coordinates (see [Use cases](#use-cases)). They are the periodic solutions of Ince's equation that are finite trigonometric series:
;;
;; $$w'' + \varepsilon \sin(2x)\,w' + (a - p\,\varepsilon\cos(2x))\,w = 0$$
;;
;; * $C_p^m$ (`ince-C`) is the even solution, a series of cosines, for the $m$-th eigenvalue $a$.
;; * $S_p^m$ (`ince-S`) is the odd solution, a series of sines.
;; * The radial forms are $C_p^m$ and $S_p^m$ at the imaginary argument $i\xi$, functions of the radial elliptic coordinate $\xi$ with `cosh` and `sinh` in place of `cos` and `sin`.
;;
;; For $\varepsilon = 0$ they are $\cos(mx)$ and $\sin(mx)$. The calls:
;;
;; * `(ince-C p m e)` and `(ince-C p m e normalization)` return the function $x \mapsto C_p^m(x; \varepsilon)$; `ince-S` the same for $S_p^m$.
;; * `(ince-C-radial p m e)` and `(ince-C-radial p m e normalization)` return the function $\xi \mapsto C_p^m(i\xi; \varepsilon)$; `ince-S-radial` the same for $S_p^m$.
;; * `(ince-C-coeffs p m e normalization)` and `(ince-S-coeffs p m e normalization)` return the coefficients of the trigonometric series, a double array.

(book/parameters [{:name "`p`" :meaning "$p$, the order, the degree of the trigonometric series" :values "non-negative integer for $C$, positive for $S$"}
                  {:name "`m`" :meaning "$m$, the degree, selects the eigenvalue" :values "$0 \\le m \\le p$ for $C$, $1 \\le m \\le p$ for $S$, the same parity as $p$"}
                  {:name "`e`" :meaning "$\\varepsilon$, the ellipticity parameter" :values "any finite real"}
                  {:name "`normalization`" :meaning "the scale of the coefficients: `:none` (unit coefficient vector), `:trigonometric` (unit mean square over a period), `:millers` (Ince-Gaussian modes)" :values "keyword, default `:none` (required by `ince-C-coeffs`, `ince-S-coeffs`)"}])

(charts/arrange [(charts/functions (vec (for [mm [0 2 4 6]]
                                          [(str "$C_6^" mm "$") (poly/ince-C 6 mm 2.0 :trigonometric)]))
                                   {:domain [0 m/TWO_PI] :title "$C_6^m(x; 2)$" :x "$x$" :y "$C_6^m$"})
                 (charts/functions (vec (for [mm [2 4 6]]
                                          [(str "$S_6^" mm "$") (poly/ince-S 6 mm 2.0 :trigonometric)]))
                                   {:domain [0 m/TWO_PI] :title "$S_6^m(x; 2)$" :x "$x$" :y "$S_6^m$"})]
                {:columns 2 :title "Ince polynomials of order 6, trigonometric normalisation"})

(book/examples
 ((poly/ince-C 4 2 1.5) 0.3)
 ((poly/ince-S 3 1 1.5 :trigonometric) 0.3)
 ((poly/ince-C-radial 4 2 1.5) 0.3)
 (seq (poly/ince-C-coeffs 4 2 1.5 :none)))

;; #### Ellipticity

;; The ellipticity $\varepsilon$ deforms the cosine $\cos(mx)$ of $\varepsilon = 0$:

(charts/functions (vec (for [e [0.0 1.0 5.0 20.0]]
                         [(str "$\\varepsilon = " e "$") (poly/ince-C 4 2 e :trigonometric)]))
                  {:domain [0 m/TWO_PI] :title "$C_4^2(x; \\varepsilon)$" :x "$x$" :y "$C_4^2$"})

;; #### Normalisations

;; The three normalisations scale the same coefficients of $C_4^2(x; 1.5)$ by different factors:

(book/table ["normalization" "coefficients"]
            (for [nm [:none :trigonometric :millers]]
              [(str "`" nm "`") (apply str (interpose ", " (map #(format "%.4f" %) (poly/ince-C-coeffs 4 2 1.5 nm))))]))

;; ## Comparison

;; The value of an orthogonal polynomial can be computed in three ways:
;;
;; * `eval-*` runs the three-term recurrence in doubles,
;; * the `Polynomial` evaluates its power-basis coefficients in doubles,
;; * the `PolynomialR` evaluates its exact coefficients at an exact point, the truth.
;;
;; The test problem is $T_n$ on $[-1, 1]$, where $|T_n| \le 1$:

(charts/functions (charts/family "$T_{%d}$" poly/eval-chebyshev-T [10 30 50])
                  {:domain [-1 1] :x "$x$" :y "$T_n(x)$" :title "The test problem: $T_{10}$, $T_{30}$, $T_{50}$"})

;; The truth at a double $x$ is the exact polynomial at the exact value of that double:

(defn double->ratio
  "The exact value of the double `x` as a ratio."
  [x]
  (clojure.lang.Numbers/toRatio (java.math.BigDecimal. (double x))))

(defn chebyshev-T-exact
  "The function `x -> T_n(x)` computed exactly and rounded once."
  [n]
  (let [t (poly/chebyshev-T-ratio n)]
    (fn [x] (double (t (double->ratio x))))))

;; The errors of both double forms against the truth for $n = 30$:

(charts/error-chart [["eval-chebyshev-T" (fn [x] (poly/eval-chebyshev-T 30 x)) (chebyshev-T-exact 30)]
                     ["chebyshev-T object" (poly/chebyshev-T 30) (chebyshev-T-exact 30)]]
                    {:domain [-1 1] :x "$x$" :title "Errors of the double forms of $T_{30}$"})

;; The largest error on 101 equally spaced points against the degree:

(def comparison-points (map #(- (* 0.02 %) 1.0) (range 101)))

(def chebyshev-errors
  (vec (for [n [10 20 30 40 50 60]]
         (let [truth (chebyshev-T-exact n)
               max-error (fn [f] (reduce max (map (fn [x] (m/abs (- (f x) (truth x)))) comparison-points)))]
           {:degree n
            :eval (max-error (fn [x] (poly/eval-chebyshev-T n x)))
            :object (max-error (poly/chebyshev-T n))}))))

(charts/series [["eval-chebyshev-T" (mapv (juxt :degree :eval) chebyshev-errors)]
                ["chebyshev-T object" (mapv (juxt :degree :object) chebyshev-errors)]]
               {:log-y? true :x "degree $n$" :y "largest absolute error" :title "Largest error of $T_n$ on $[-1, 1]$ by degree"})

(book/table ["degree" "`eval-chebyshev-T`" "`chebyshev-T` object"]
            (for [{:keys [degree eval object]} chebyshev-errors]
              [degree (format "%.1e" eval) (format "%.1e" object)]))

;; The recurrence stays at the level of rounding at every degree. The power basis loses digits with every degree, and where its error passes 1 its values are meaningless: use `eval-*` for values and the objects for algebra.

;; ## Use cases

;; #### Ince-Gaussian beams

;; An Ince-Gaussian beam solves the paraxial wave equation in elliptic coordinates $(\xi, \eta)$. At the waist ($z = 0$) the field of the even mode is
;;
;; $$IG^e_{p,m}(x, y) = C_p^m(i\xi; \varepsilon)\, C_p^m(\eta; \varepsilon)\, \exp\left(-\frac{x^2 + y^2}{w_0^2}\right)$$
;;
;; where the elliptic coordinates come from
;;
;; $$x + iy = f \cosh(\xi + i\eta), \qquad f = w_0 \sqrt{\varepsilon/2}$$
;;
;; The procedure:
;;
;; 1. Create the radial factor with `ince-C-radial` and the angular factor with `ince-C`.
;; 2. Map a point $(x, y)$ to $(\xi, \eta)$ with the complex `acosh` of $(x + iy)/f$.
;; 3. Multiply the two factors and the Gaussian envelope: the field.
;; 4. Square the field and divide by its peak on a grid: the normalised intensity.

(defn ince-gaussian-intensity
  "Peak-normalised intensity of the even Ince-Gaussian mode at the waist."
  [p mm e waist]
  (let [radial (poly/ince-C-radial p mm e)
        angular (poly/ince-C p mm e)
        f (* waist (m/sqrt (* 0.5 e)))
        field (fn [[x y]]
                (let [[xi eta] (cplx/acosh (cplx/scale (cplx/complex x y) (/ f)))]
                  (* (radial xi) (angular eta) (m/exp (- (/ (+ (* x x) (* y y)) (* waist waist)))))))
        extent (* 2.5 waist)
        peak (reduce max (for [x (range (- extent) extent (/ extent 50))
                               y (range (- extent) extent (/ extent 50))]
                           (m/sq (field [x y]))))]
    (fn [xy] (/ (m/sq (field xy)) peak))))

;; Six modes with $\varepsilon = 4$ and the waist $w_0 = 10$:

(charts/field-panels (for [[p mm] [[2 2] [4 2] [6 4] [7 3] [9 5] [11 5]]]
                       [(format "p = %d, m = %d" p mm) (ince-gaussian-intensity p mm 4.0 10.0)])
                     {:domain {:x [-25 25] :y [-25 25]} :n 120 :value "intensity" :x "$x$" :y "$y$"
                      :title "Even Ince-Gaussian modes $IG^e_{p,m}$, $\\varepsilon = 4$"})

;; #### Quantum harmonic oscillator

;; The stationary states of the quantum harmonic oscillator (in units $\hbar = m = \omega = 1$) are Hermite functions with the energies $E_n = n + \tfrac12$:
;;
;; $$\psi_n(x) = \frac{1}{\sqrt{2^n\, n!\, \sqrt{\pi}}}\, H_n(x)\, e^{-x^2/2}$$
;;
;; The procedure:
;;
;; 1. Compute the normalising constant of $\psi_n$.
;; 2. Multiply it by `eval-hermite-H` and the Gaussian factor.
;; 3. Draw each density $|\psi_n|^2$ at the height of its energy level, inside the potential $V(x) = x^2/2$.

(defn psi
  "The wave function `psi_n` of the quantum harmonic oscillator."
  [n]
  (let [c (/ (m/sqrt (* (m/pow 2.0 n) (m/factorial n) (m/sqrt m/PI))))]
    (fn [x] (* c (poly/eval-hermite-H n x) (m/exp (* -0.5 x x))))))

(charts/functions (into [["$V(x) = x^2/2$" (fn [x] (* 0.5 x x))]]
                        (for [n (range 6)]
                          [(format "$|\\psi_%d|^2 + E_%d$" n n) (let [f (psi n)] (fn [x] (+ (m/sq (f x)) n 0.5)))]))
                  {:domain [-4.5 4.5] :y-domain [0 6.5] :x "$x$" :y "energy, density" :height 480
                   :title "Densities of the oscillator states at their energy levels"})

;; #### Checking orthogonality

;; The inner products of the Legendre polynomials are
;;
;; $$\int_{-1}^{1} P_m(x)\,P_n(x)\,dx = \begin{cases} 0 & m \neq n \\ \frac{2}{2n+1} & m = n \end{cases}$$
;;
;; The procedure:
;;
;; 1. Integrate $P_m P_n$ over $[-1, 1]$ with `fastmath.calculus/integrate` for $m, n = 0, \dots, 5$.
;; 2. Show the matrix of the inner products.
;; 3. Check that the off-diagonal values vanish.

(def gram
  (vec (for [i (range 6)]
         (vec (for [j (range 6)]
                (calc/integrate (fn [x] (* (poly/eval-legendre-P i x) (poly/eval-legendre-P j x))) -1.0 1.0))))))

(book/table (cons "" (map #(str "$P_" % "$") (range 6)))
            (map-indexed (fn [i row] (cons (str "$P_" i "$") (map #(format "%.3g" %) row))) gram))

;; The largest off-diagonal value:

(reduce max (for [i (range 6) j (range 6) :when (not= i j)] (m/abs (get-in gram [i j]))))

;; #### Bézier curves

;; A Bézier curve with the control points $\mathbf{P}_0, \dots, \mathbf{P}_n$ is the combination of the points with the Bernstein polynomials (see [Bernstein](#bernstein)) as weights:
;;
;; $$\mathbf{B}(t) = \sum_{k=0}^{n} b_{k,n}(t)\, \mathbf{P}_k, \qquad t \in [0, 1]$$
;;
;; The procedure:
;;
;; 1. Choose the control points; their number minus one is the degree $n$.
;; 2. For a given $t$ weight each point by $b_{k,n}(t)$ from `eval-bernstein` and sum.
;; 3. Draw the curve for $t \in [0, 1]$ with its control polygon.

(def control-points [[0 0] [1 3] [3 3.5] [4 0.5] [6 2] [6.5 4]])

(defn bezier
  "The Bézier curve of `points` as a function of `t`."
  [points]
  (let [n (dec (count points))]
    (fn [t]
      (reduce (fn [[bx by] [k [x y]]]
                (let [b (poly/eval-bernstein n k t)]
                  [(+ bx (* b x)) (+ by (* b y))]))
              [0.0 0.0]
              (map-indexed vector points)))))

(charts/curve (bezier control-points) {:t [0 1] :points control-points :x "$x$" :y "$y$" :title "Bézier curve of six control points"})

;; ## Reference

(reference/reference)
