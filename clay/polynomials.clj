^:kindly/hide-code
(ns polynomials
  (:require [fastmath.polynomials :as poly]
            [fastmath.core :as m]
            [fastmath.complex :as cplx]
            [fastmath.solver :as solver]
            [fastmath.calculus :as calc]
            [scicloj.kindly.v4.kind :as kind]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.polynomials)

;; # Polynomials {.unnumbered}

;; `fastmath.polynomials` provides:
;;
;; * evaluation of polynomials given by their coefficients,
;; * polynomial objects with exact or double coefficients, and an algebra on them,
;; * the classical orthogonal polynomials,
;; * the Ince polynomials.

(require '[fastmath.polynomials :as poly])

;; ## Evaluating coefficients

;; A polynomial given by its coefficients $c_0, c_1, \dots, c_n$ is evaluated with Horner's scheme:

;; $$p(x) = \sum_{k=0}^{n} c_k x^k = c_0 + x\,(c_1 + x\,(c_2 + \dots + x\,c_n))$$

(book/warning "Ascending order"
              "Coefficients go from the constant term up: `c0` first. NumPy's `polyval`, MATLAB's `polyval` and Octave expect the highest power first.")

;; ### Real coefficients

(book/defined-functions "Real coefficients" '[evalpoly makepoly mevalpoly])

;; * `evalpoly` returns $p(x)$ for the point `x` followed by the coefficients `c0 c1 ...`.
;; * `makepoly` takes a sequence of coefficients and returns the function $x \mapsto p(x)$.
;; * `mevalpoly` is a macro taking the same arguments as `evalpoly`. It expands into nested multiply-adds, which is the fastest form for coefficients written in the code. As a macro it can't be passed to `map` or `apply`.

(book/parameters [{:name "`x`" :meaning "the point of evaluation" :values "any double"}
                  {:name "`c0 c1 ...`, `coeffs`" :meaning "the coefficients $c_0, c_1, \\dots$, constant term first" :values "numbers, a ratio is converted to a double"}])

(book/examples
 (poly/evalpoly 2.0 1 2 3)
 (poly/mevalpoly 2.0 1 2 3)
 ((poly/makepoly [1 2 3]) 2.0))

;; A function from `makepoly` can be mapped over points:

(map (poly/makepoly [1 -1 0.5]) [0.0 1.0 2.0])

;; ### Complex argument

(book/defined-functions "Complex argument" [["Complex coefficients" '[evalpoly-complex makepoly-complex mevalpoly-complex]]
                                            ["Real coefficients" '[evalpoly-scalar-complex makepoly-scalar-complex mevalpoly-scalar-complex]]])

;; These functions evaluate a polynomial at a complex point $z$:
;;
;; * the `-complex` functions take complex coefficients,
;; * the `-scalar-complex` functions take real coefficients and do less work.
;;
;; Each comes in the three forms of the real case:
;;
;; * `eval...` takes the point and the coefficients,
;; * `make...` takes the coefficients and returns a function of $z$,
;; * the macro `meval...` takes the same arguments as `eval...`.
;;
;; The result is a complex number, a `Vec2` of `fastmath.complex`.

(book/parameters [{:name "`z`" :meaning "the point of evaluation" :values "a complex number (`Vec2` or `[re im]`) or a real number"}
                  {:name "`c0 c1 ...`, `coeffs`" :meaning "the coefficients, constant term first" :values "complex numbers (`-complex`) or real numbers (`-scalar-complex`)"}])

(book/examples
 (poly/evalpoly-complex (cplx/complex 0 1) [1 0] [0 1] [1 0])
 (poly/evalpoly-scalar-complex (cplx/complex 0 1) 1 0 1)
 ((poly/makepoly-scalar-complex [1 2 3]) (cplx/complex 1 1)))

;; The domain colouring below shows $z^5 - 1$ made with `makepoly-scalar-complex`:
;;
;; * the hue is the argument of the value,
;; * the brightness is its magnitude.
;;
;; The five zeros are the points where all hues meet.

(charts/domain-colouring (poly/makepoly-scalar-complex [-1 0 0 0 0 1])
                         {:domain {:x [-1.6 1.6] :y [-1.6 1.6]} :title "$z^5 - 1$"})

;; ## Polynomial objects

;; A polynomial object holds its coefficients. It supports arithmetic, calculus, composition and division, and it is a function of $x$. There are two kinds:
;;
;; * `Polynomial` with double coefficients,
;; * `PolynomialR` with exact rational coefficients (integers and fractions of any size).

;; ### Creating

(book/defined-functions "Creating" [["Double coefficients" '[polynomial coeffs->polynomial ->Polynomial]]
                                    ["Exact coefficients" '[ratio-polynomial coeffs->ratio-polynomial ->PolynomialR]]])

;; A polynomial is created:
;;
;; * from a sequence of coefficients: `polynomial`, `ratio-polynomial`,
;; * from coefficients given as separate arguments: `coeffs->polynomial`, `coeffs->ratio-polynomial`,
;; * from points `xs`, `ys`: `polynomial` and `ratio-polynomial` with two arguments return the interpolating polynomial of degree $n-1$ through the $n$ points.
;;
;; The record constructors `->Polynomial` and `->PolynomialR` take the coefficients and the degree without validation. Prefer the functions above.

(book/parameters [{:name "`coeffs`" :meaning "the coefficients, constant term first" :values "numbers, an empty sequence gives the zero polynomial"}
                  {:name "`xs`, `ys`" :meaning "the points to interpolate" :values "sequences of the same length, at least 2, distinct `xs`"}
                  {:name "`cfs`, `d`" :meaning "record constructors: the coefficients (a double array or a vector of ratios) and the degree" :values "`d` equal to the number of coefficients minus 1, not checked"}])

(book/examples
 (poly/polynomial [1 2 3])
 (poly/coeffs->polynomial 1 2 3)
 (poly/ratio-polynomial [1/2 0 -1/3])
 (poly/coeffs (poly/ratio-polynomial [1/2 0 -1/3]))
 ((poly/polynomial [1 2 3]) 2.0)
 ((poly/ratio-polynomial [1/2 0 -1/3]) 3)
 (poly/polynomial [0 1 2] [1 3 7]))

(book/warning "Exact coefficients from doubles"
              "`ratio-polynomial` turns a double into the decimal number it prints as: `0.1` becomes `1/10`, not the binary value of the double. The interpolating form computes the coefficients in doubles first, so only the operations on its result are exact.")

(book/warning "Nominal degree"
              "The degree is the number of coefficients minus one. Zero leading coefficients are kept: `(poly/polynomial [1 2 0])` has degree 2, and subtracting a polynomial from itself keeps its degree.")

;; ### Arithmetic

(book/defined-functions "Arithmetic" '[add sub scale mult])

;; * `add` returns the sum of two polynomials.
;; * `sub` returns the difference of two polynomials, or the negated polynomial for one argument.
;; * `scale` multiplies the coefficients by the number `v`.
;; * `mult` returns the product of two polynomials.
;;
;; With one argument `add` and `mult` return the polynomial itself. The result of `add` and `sub` has the larger of the two degrees, the result of `mult` the sum of the degrees.

(book/parameters [{:name "`poly`, `poly1`, `poly2`" :meaning "the polynomials" :values "polynomial objects of the same kind"}
                  {:name "`v`" :meaning "the factor of `scale`" :values "a number, finite for a `PolynomialR`"}])

(book/examples
 (poly/add (poly/polynomial [1 2]) (poly/polynomial [0 0 3]))
 (poly/sub (poly/polynomial [1 2]))
 (poly/scale (poly/ratio-polynomial [1 2]) 1/3)
 (poly/mult (poly/ratio-polynomial [-1 1]) (poly/ratio-polynomial [1 1])))

(book/warning "One kind at a time"
              "`add`, `sub`, `mult`, `compose` and `divide` need two polynomials of the same kind. A `Polynomial` with a `PolynomialR` throws `IllegalArgumentException`. Convert one of them first (see *Describing and converting*).")

;; ### Calculus

(book/defined-functions "Calculus" '[derivative integrate])

;; * `derivative` returns $p'$, or the derivative of a higher order.
;; * `integrate` returns the antiderivative $P$ with the constant term 0, or the antiderivative of a higher order, or the definite integral from `a` to `b`.
;;
;; The order is the number of times the operation is applied: `(derivative p 2)` is $p''$ and `(integrate p 2)` integrates twice. The antiderivative of $p(x) = \sum_k c_k x^k$ and the definite integral are
;;
;; $$P(x) = \sum_{k=0}^{n} \frac{c_k}{k+1} x^{k+1}$$
;;
;; $$\int_a^b p(x)\,dx = P(b) - P(a)$$

(book/parameters [{:name "`poly`" :meaning "the polynomial $p$" :values "a polynomial object"}
                  {:name "`order`" :meaning "how many times to differentiate or integrate" :values "non-negative integer, default 1, 0 returns `poly`"}
                  {:name "`a`, `b`" :meaning "the bounds of the definite integral" :values "numbers, `b < a` gives the negated integral"}])

(def p (poly/polynomial [1 -2 0 1]))

(book/examples
 p
 (poly/derivative p)
 (poly/derivative p 2)
 (poly/integrate p)
 (poly/integrate (poly/ratio-polynomial [1 -2 0 1]) 2)
 (poly/integrate p 0 2)
 (poly/integrate (poly/ratio-polynomial [1 -2 0 1]) 0 2))

(charts/functions [["$p(x) = x^3 - 2x + 1$" p]
                   ["$p'(x)$" (poly/derivative p)]
                   ["$\\int p\\,dx$" (poly/integrate p)]]
                  {:domain [-2 2] :y-domain [-4 6] :x "$x$"})

;; ### Composition and division

(book/defined-functions "Composition and division" '[compose divide])

;; * `compose` returns $p(q(x))$.
;; * `divide` returns the vector `[q r]` of the quotient and the remainder of the long division of $p$ by $d$:
;;
;; $$p = q\,d + r, \qquad \deg r < \deg d$$

(book/parameters [{:name "`p`, `q`" :meaning "`compose`: the outer and the inner polynomial" :values "polynomial objects of the same kind"}
                  {:name "`p`, `d`" :meaning "`divide`: the dividend and the divisor" :values "polynomial objects of the same kind, `d` not zero"}])

(book/examples
 (poly/compose (poly/polynomial [1 0 1]) (poly/polynomial [0 1 1]))
 (poly/divide (poly/ratio-polynomial [-1 0 0 1]) (poly/ratio-polynomial [-1 1]))
 (poly/divide (poly/polynomial [1 2 3 4]) (poly/polynomial [1 0 2])))

(book/warning "Divisor"
              "Zero leading coefficients of the divisor are dropped first. Dividing by the zero polynomial throws `IllegalArgumentException`. Dividing by a constant gives the zero remainder.")

;; ### Describing and converting

(book/defined-functions "Describing and converting" [["Describing" '[coeffs degree evaluate]]
                                                     ["Converting" '[polynomial->ratio-polynomial ratio-polynomial->polynomial]]])

;; * `coeffs` returns the coefficients, constant term first: doubles for a `Polynomial`, ratios for a `PolynomialR`.
;; * `degree` returns the nominal degree, the number of coefficients minus one.
;; * `evaluate` returns $p(x)$ as a double. For a `PolynomialR` it is the exact value rounded once. Calling a `PolynomialR` directly returns the exact ratio.
;; * `polynomial->ratio-polynomial` turns a `Polynomial` into a `PolynomialR` with the exact binary values of its doubles.
;; * `ratio-polynomial->polynomial` turns a `PolynomialR` into a `Polynomial` with the nearest doubles.
;;
;; A printed polynomial shows at most 11 terms with 4 decimal places. `coeffs` gives the exact values.

(book/parameters [{:name "`poly`" :meaning "the polynomial" :values "a polynomial object (the conversions return one of the target kind as it is)"}
                  {:name "`x`" :meaning "the point of evaluation" :values "a number"}])

(book/examples
 (poly/coeffs (poly/polynomial [1 2 3]))
 (poly/degree (poly/polynomial [1 2 0]))
 (poly/evaluate (poly/ratio-polynomial [1/3 1]) 1)
 (poly/coeffs (poly/polynomial->ratio-polynomial (poly/polynomial [0.1 1])))
 (poly/ratio-polynomial->polynomial (poly/ratio-polynomial [1/3 1])))

;; ### Roots

;; `fastmath.solver/polyroot` finds the roots of a polynomial object or of a coefficient sequence. Below are the roots of $p(x) = x^3 - 2x + 1$ from above, drawn over its domain colouring.

(book/margin "See also `fastmath.solver/polyroot` with `{:info? true}`: the backward errors and the condition numbers of the roots.")

(book/examples
 (solver/polyroot p))

(charts/domain-colouring (fn [z] (poly/evalpoly-scalar-complex z 1 -2 0 1))
                         {:domain {:x [-2.2 2.2] :y [-2.2 2.2]} :points (solver/polyroot p)
                          :title "$x^3 - 2x + 1$ and its roots"})

;; ## Orthogonal polynomials

;; Polynomials $p_0, p_1, \dots$ of degrees $0, 1, \dots$ are *orthogonal* on an interval $(a, b)$ with a weight $w(x) > 0$ when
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
;; | Bessel | $y_n(x)$, $\theta_n(x)$ | unit circle (complex) | $e^{-2/z}$ | |

(book/margin "Definitions, weights and recurrences:\n\n- [DLMF 18.3](https://dlmf.nist.gov/18.3), Table 18.3.1\n- [DLMF 18.9](https://dlmf.nist.gov/18.9)\n- Meixner-Pollaczek: [DLMF 18.19](https://dlmf.nist.gov/18.19)\n- Bessel: [DLMF 18.34](https://dlmf.nist.gov/18.34)")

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
;; | Bessel $y_n$, $\theta_n$ | `eval-bessel-y`, `eval-bessel-t` | `bessel-y-ratio`, `bessel-t-ratio` | `bessel-y`, `bessel-t` |
;; | Bernstein $b_{k,n}$ | `eval-bernstein` | | `bernstein` |

;; All families share two arguments:

(book/parameters [{:name "`degree`" :meaning "the degree $n$ of the polynomial" :values "integer $0 \\le n <$ `Integer/MAX_VALUE`, a non-integer is truncated"}
                  {:name "`x`" :meaning "the point of evaluation (`eval-*` only)" :values "any double, outside the interval of orthogonality the value of the polynomial"}])

(book/warning "Values: use `eval-*`"
              "The `eval-*` functions run the recurrence and stay accurate at any degree. The polynomial objects store the coefficients in the power basis, which are large and alternate in sign, so evaluating them loses digits as the degree grows. Use the objects for algebra (derivatives, products, exact coefficients) and `eval-*` for values.")

(book/possible-issue
 "the power basis at a high degree"
 "The coefficients of $T_n$ grow like $2^{n-1}$ and alternate in sign, so evaluating `(poly/chebyshev-T n)` cancels them. The chart shows the absolute error against `eval-chebyshev-T` on $[-1, 1]$, where $|T_n| \\le 1$. It grows about $10^4$ times per 10 degrees. At degree 100 the object gives $T_{100}(1) \\approx 1.7 \\cdot 10^{20}$ instead of 1."
 (charts/error-chart (vec (for [n [10 20 30 40 50]]
                            [(str "$n = " n "$") (poly/chebyshev-T n) (fn [x] (poly/eval-chebyshev-T n x))]))
                     {:domain [-1 1] :x "$x$"}))

;; ### Chebyshev

(book/defined-functions "Chebyshev" [["First kind $T_n$" '[eval-chebyshev-T chebyshev-T-ratio chebyshev-T]]
                                     ["Second kind $U_n$" '[eval-chebyshev-U chebyshev-U-ratio chebyshev-U]]
                                     ["Third kind $V_n$" '[eval-chebyshev-V chebyshev-V-ratio chebyshev-V]]
                                     ["Fourth kind $W_n$" '[eval-chebyshev-W chebyshev-W-ratio chebyshev-W]]])

;; The four kinds share the recurrence
;;
;; $$p_{n+1} = 2x\,p_n - p_{n-1}$$
;;
;; and differ in $p_1$. With $x = \cos\theta$ they are trigonometric. The functions take `degree` and `x` only.

^:kindly/hide-code
(def chebyshev-options {:domain [-1 1] :y-domain [-4 4] :x "$x$"})

(book/tabs 4
           ["First kind $T_n$"
            "$$T_n(\\cos\\theta) = \\cos(n\\theta), \\qquad T_0 = 1,\\ T_1 = x$$"
            (charts/functions (charts/family "$T_%d$" poly/eval-chebyshev-T (range 6)) chebyshev-options)]
           ["Second kind $U_n$"
            "$$U_n(\\cos\\theta) = \\frac{\\sin((n+1)\\theta)}{\\sin\\theta}, \\qquad U_0 = 1,\\ U_1 = 2x$$"
            (charts/functions (charts/family "$U_%d$" poly/eval-chebyshev-U (range 6)) chebyshev-options)]
           ["Third kind $V_n$"
            "$$V_n(\\cos\\theta) = \\frac{\\cos((n+\\frac12)\\theta)}{\\cos(\\theta/2)}, \\qquad V_0 = 1,\\ V_1 = 2x - 1$$"
            (charts/functions (charts/family "$V_%d$" poly/eval-chebyshev-V (range 6)) chebyshev-options)]
           ["Fourth kind $W_n$"
            "$$W_n(\\cos\\theta) = \\frac{\\sin((n+\\frac12)\\theta)}{\\sin(\\theta/2)}, \\qquad W_0 = 1,\\ W_1 = 2x + 1$$"
            (charts/functions (charts/family "$W_%d$" poly/eval-chebyshev-W (range 6)) chebyshev-options)])

(book/examples
 (poly/eval-chebyshev-T 3 0.5)
 (poly/chebyshev-T-ratio 4)
 (poly/eval-chebyshev-U 3 0.5)
 (poly/eval-chebyshev-V 2 2.0)
 (poly/chebyshev-W 3))

(book/warning "Third and fourth kind conventions"
              "$V_n$ is orthogonal with the weight $\\sqrt{(1+x)/(1-x)}$ and $W_n$ with $\\sqrt{(1-x)/(1+x)}$, as in DLMF since version 1.0.28. Some older sources swap the two names. `(poly/eval-chebyshev-V 1 x)` is $2x - 1$.")

;; Outside $[-1, 1]$ the values are those of the polynomials, for example $T_n(x) = \cosh(n \operatorname{arcosh} x)$ for $x > 1$.

;; ### Legendre, Gegenbauer, Jacobi

(book/defined-functions "Legendre, Gegenbauer, Jacobi" [["Legendre $P_n$" '[eval-legendre-P legendre-P-ratio legendre-P]]
                                                        ["Gegenbauer $C_n^{(\\alpha)}$" '[eval-gegenbauer-C gegenbauer-C-ratio gegenbauer-C]]
                                                        ["Jacobi $P_n^{(\\alpha,\\beta)}$" '[eval-jacobi-P jacobi-P-ratio jacobi-P]]])

;; The three families are nested:
;;
;; * Legendre polynomials $P_n$ (`*-legendre-P`) are the Gegenbauer polynomials of order $\tfrac12$,
;; * Gegenbauer polynomials $C_n^{(\alpha)}$ (`*-gegenbauer-C`) are Jacobi polynomials with both exponents equal to $\alpha - \tfrac12$, up to a factor,
;; * Jacobi polynomials $P_n^{(\alpha,\beta)}$ (`*-jacobi-P`) are the general case.
;;
;; The Legendre recurrence:
;;
;; $$n P_n = (2n-1)\,x\,P_{n-1} - (n-1)\,P_{n-2}$$
;;
;; The Gegenbauer generating function:
;;
;; $$(1 - 2xt + t^2)^{-\alpha} = \sum_{n=0}^{\infty} C_n^{(\alpha)}(x)\,t^n$$
;;
;; The Jacobi polynomials as a sum:
;;
;; $$P_n^{(\alpha,\beta)}(x) = \sum_{k=0}^{n} \binom{n+\alpha}{n-k}\binom{n+\beta}{k} \left(\frac{x-1}{2}\right)^k \left(\frac{x+1}{2}\right)^{n-k}$$
;;
;; The arguments come in the order of the formulas: `(eval-gegenbauer-C degree order x)` is $C_n^{(\alpha)}(x)$ and `(eval-jacobi-P degree alpha beta x)` is $P_n^{(\alpha,\beta)}(x)$.

(book/parameters [{:name "`degree`, `x`" :meaning "$n$ and $x$, as for all families" :values "see above"}
                  {:name "`order`" :meaning "Gegenbauer $\\alpha$, the weight is $(1-x^2)^{\\alpha-1/2}$. 1 gives $U_n$, $\\tfrac12$ gives $P_n$" :values "any real, default 1" :orthogonal "$\\alpha > -\\tfrac12$, $\\alpha \\neq 0$"}
                  {:name "`alpha`, `beta`" :meaning "Jacobi $\\alpha$, $\\beta$, the exponents of the weight at $x = 1$ and $x = -1$" :values "any real" :orthogonal "$\\alpha, \\beta > -1$"}])

(charts/arrange [(charts/functions (charts/family "$P_%d$" poly/eval-legendre-P (range 6))
                                 {:domain [-1 1] :title "Legendre $P_n$"})
               (charts/functions (vec (for [a [0.5 1.0 2.0 3.0]]
                                        [(str "$\\alpha = " a "$") (fn [x] (poly/eval-gegenbauer-C 4 a x))]))
                                 {:domain [-1 1] :title "Gegenbauer $C_4^{(\\alpha)}$"})] {:columns 2})

(charts/functions (vec (for [[a b] [[0 0] [1 0] [0 1] [2 2] [-0.5 -0.5]]]
                         [(str "$\\alpha=" a ", \\beta=" b "$") (fn [x] (poly/eval-jacobi-P 4 a b x))]))
                  {:domain [-1 1] :y-domain [-3 6] :title "Jacobi $P_4^{(\\alpha,\\beta)}$" :x "$x$"})

(book/examples
 (poly/eval-legendre-P 3 0.5)
 (poly/legendre-P-ratio 3)
 (poly/eval-gegenbauer-C 3 2.0 0.5)
 (poly/eval-gegenbauer-C 3 0.5)
 (poly/eval-jacobi-P 3 1.0 2.0 0.5)
 (poly/jacobi-P-ratio 2 1 1))

(book/warning "Gegenbauer of order 0"
              "For $\\alpha = 0$ the polynomials $C_n^{(0)}$ are 0 for $n \\geq 1$ (the convention of SciPy and mpmath), not the limit $\\frac{2}{n} T_n$. The two-argument `eval-gegenbauer-C` uses the order 1.")

;; ### Laguerre

(book/defined-functions "Laguerre" '[eval-laguerre-L laguerre-L-ratio laguerre-L])

;; The generalized Laguerre polynomials $L_n^{(\alpha)}$ (`*-laguerre-L`) as a sum:
;;
;; $$L_n^{(\alpha)}(x) = \sum_{k=0}^{n} (-1)^k \binom{n+\alpha}{n-k} \frac{x^k}{k!}$$
;;
;; and their recurrence:
;;
;; $$n L_n^{(\alpha)} = (2n-1+\alpha-x)\,L_{n-1}^{(\alpha)} - (n-1+\alpha)\,L_{n-2}^{(\alpha)}$$
;;
;; `(eval-laguerre-L degree order x)` is $L_n^{(\alpha)}(x)$, and `(eval-laguerre-L degree x)` is $L_n^{(0)}(x)$.

(book/parameters [{:name "`degree`, `x`" :meaning "$n$ and $x$, as for all families" :values "see above"}
                  {:name "`order`" :meaning "$\\alpha$, the exponent of the weight $x^{\\alpha} e^{-x}$. 0 gives the Laguerre polynomials" :values "any real, default 0" :orthogonal "$\\alpha > -1$"}])

(charts/arrange [(charts/functions (charts/family "$L_%d$" (fn [n x] (poly/eval-laguerre-L n x)) (range 6))
                                 {:domain [0 15] :y-domain [-10 20] :title "$L_n$"})
               (charts/functions (vec (for [a (range 5)]
                                        [(str "$\\alpha = " a "$") (fn [x] (poly/eval-laguerre-L 3 a x))]))
                                 {:domain [-1 10] :y-domain [-8 12] :title "$L_3^{(\\alpha)}$"})] {:columns 2})

(book/examples
 (poly/eval-laguerre-L 3 1.5)
 (poly/eval-laguerre-L 3 0.5 1.5)
 (poly/laguerre-L-ratio 3 0))

;; ### Hermite

(book/defined-functions "Hermite" [["Physicists' $H_n$" '[eval-hermite-H hermite-H-ratio hermite-H]]
                                   ["Probabilists' $He_n$" '[eval-hermite-He hermite-He-ratio hermite-He]]])

;; Two conventions are in use:
;;
;; * the physicists' $H_n$ (`*-hermite-H`) with the weight $e^{-x^2}$,
;; * the probabilists' $He_n$ (`*-hermite-He`) with the weight $e^{-x^2/2}$, the density of the standard normal distribution up to a constant.
;;
;; They are related by
;;
;; $$H_n(x) = 2^{n/2}\,He_n(\sqrt{2}\,x)$$
;;
;; The functions take `degree` and `x` only. The values grow fast, so the chart of $H_n$ scales it by $2^{-n}$ to make the leading coefficients 1.

(book/tabs 4
           ["Physicists' $H_n$"
            "$$H_0 = 1,\\quad H_1 = 2x,\\quad H_n = 2x\\,H_{n-1} - 2(n-1)\\,H_{n-2}$$"
            (charts/functions (charts/family "$2^{-%1$d}H_%1$d$" (fn [n x] (m// (poly/eval-hermite-H n x) (m/pow 2.0 n))) (range 6))
                              {:domain [-3 3] :y-domain [-6 6] :x "$x$"})]
           ["Probabilists' $He_n$"
            "$$He_0 = 1,\\quad He_1 = x,\\quad He_n = x\\,He_{n-1} - (n-1)\\,He_{n-2}$$"
            (charts/functions (charts/family "$He_%d$" poly/eval-hermite-He (range 6))
                              {:domain [-4 4] :y-domain [-10 10] :x "$x$"})])

(book/examples
 (poly/eval-hermite-H 3 0.5)
 (poly/eval-hermite-He 3 0.5)
 (poly/hermite-H-ratio 4)
 (poly/hermite-He 4))

;; ### Bernstein

(book/defined-functions "Bernstein" '[eval-bernstein bernstein])

;; The Bernstein basis polynomials $b_{k,n}$ (`eval-bernstein`, `bernstein`):
;;
;; $$b_{k,n}(x) = \binom{n}{k} x^k (1-x)^{n-k}, \qquad 0 \le k \le n$$
;;
;; * the $n+1$ polynomials of degree $n$ are non-negative on $[0, 1]$ and sum to 1,
;; * $b_{k,n}(x)$ is the probability of $k$ successes in $n$ trials with the success probability $x$,
;; * they are a basis, not an orthogonal family, and have no `-ratio` form.
;;
;; `(eval-bernstein degree order x)` is $b_{k,n}(x)$ with $n$ = `degree` and $k$ = `order`.

(book/parameters [{:name "`degree`" :meaning "$n$, the degree" :values "non-negative integer"}
                  {:name "`order`" :meaning "$k$, the index of the basis polynomial" :values "integer, the polynomial is 0 outside $0 \\le k \\le n$"}
                  {:name "`x`" :meaning "the point of evaluation (`eval-bernstein` only)" :values "any double"}])

(charts/functions (charts/family "$b_{%d,5}$" (fn [k x] (poly/eval-bernstein 5 k x)) (range 6))
                  {:domain [0 1] :x "$x$"})

(book/examples
 (poly/eval-bernstein 5 2 0.3)
 (poly/bernstein 3 1))

;; The basis polynomials of one degree sum to 1:

(reduce + (map (fn [k] (poly/eval-bernstein 5 k 0.3)) (range 6)))

;; ### Bessel

(book/defined-functions "Bessel" [["Bessel $y_n$" '[eval-bessel-y bessel-y-ratio bessel-y]]
                                  ["Reverse Bessel $\\theta_n$" '[eval-bessel-t bessel-t-ratio bessel-t]]])

;; There are two families:
;;
;; * the Bessel polynomials $y_n$ (`*-bessel-y`),
;; * the reverse Bessel polynomials $\theta_n(x) = x^n y_n(1/x)$ (`*-bessel-t`, `t` for $\theta$). They are the denominators of the transfer functions of Bessel filters.
;;
;; The polynomials $y_n$ as a sum:
;;
;; $$y_n(x) = \sum_{k=0}^{n} \frac{(n+k)!}{(n-k)!\,k!} \left(\frac{x}{2}\right)^k$$
;;
;; and their recurrence:
;;
;; $$y_n = (2n-1)\,x\,y_{n-1} + y_{n-2}$$
;;
;; The functions take `degree` and `x` only.

(charts/arrange [(charts/functions (charts/family "$y_%d$" poly/eval-bessel-y (range 5))
                                 {:domain [-1.5 1] :y-domain [-3 6] :title "$y_n$"})
               (charts/functions (charts/family "$\\theta_%d$" poly/eval-bessel-t (range 5))
                                 {:domain [-6 2] :y-domain [-30 60] :title "$\\theta_n$"})] {:columns 2})

(book/examples
 (poly/eval-bessel-y 3 0.5)
 (poly/bessel-y-ratio 3)
 (poly/eval-bessel-t 3 0.5)
 (poly/bessel-t-ratio 3))

(book/warning "Not orthogonal on the real line"
              "Bessel polynomials are orthogonal only on a contour in the complex plane (the unit circle, with the weight $e^{-2/z}$). For $x < 0$ the terms alternate in sign. `eval-bessel-y` and `eval-bessel-t` then sum them in decimal arithmetic, which is slower (milliseconds at degree 1000) but accurate.")

;; ### Meixner-Pollaczek

(book/defined-functions "Meixner-Pollaczek" '[eval-meixner-pollaczek-P meixner-pollaczek-P-ratio meixner-pollaczek-P])

;; The Meixner-Pollaczek polynomials $P_n^{(\lambda)}(x; \phi)$ (`*-meixner-pollaczek-P`) start with
;;
;; $$P_0^{(\lambda)} = 1, \qquad P_1^{(\lambda)}(x; \phi) = 2(\lambda\cos\phi + x\sin\phi)$$
;;
;; and satisfy the recurrence
;;
;; $$n P_n^{(\lambda)} = 2\left(x \sin\phi + (n-1+\lambda)\cos\phi\right) P_{n-1}^{(\lambda)} - (n-2+2\lambda)\,P_{n-2}^{(\lambda)}$$
;;
;; `(eval-meixner-pollaczek-P degree lambda phi x)` is $P_n^{(\lambda)}(x; \phi)$.

(book/parameters [{:name "`degree`, `x`" :meaning "$n$ and $x$, as for all families" :values "see above"}
                  {:name "`lambda`" :meaning "$\\lambda$, the shape of the weight $\\lvert\\Gamma(\\lambda + ix)\\rvert^2$" :values "any real" :orthogonal "$\\lambda > 0$"}
                  {:name "`phi`" :meaning "$\\phi$, the skew of the weight $e^{(2\\phi - \\pi)x}$. $\\phi = \\pi/2$ gives an even weight" :values "any real" :orthogonal "$0 < \\phi < \\pi$"}])

(charts/functions (charts/family "$P_%d^{(1)}(x;\\pi/3)$" (fn [n x] (poly/eval-meixner-pollaczek-P n 1.0 (/ m/PI 3) x)) (range 5))
                  {:domain [-4 2] :y-domain [-6 6] :x "$x$"})

;; $\lambda$ scales the polynomial and its zeros, $\phi$ skews it (degree 3):

(charts/arrange [(charts/functions (vec (for [l [0.5 1.0 2.0]]
                                          [(str "$\\lambda = " l "$") (fn [x] (poly/eval-meixner-pollaczek-P 3 l (/ m/PI 2) x))]))
                                   {:domain [-3 3] :y-domain [-6 6] :title "$P_3^{(\\lambda)}(x; \\pi/2)$"})
                 (charts/functions (vec (for [[label phi] [["\\pi/4" (/ m/PI 4)] ["\\pi/2" (/ m/PI 2)] ["3\\pi/4" (* 0.75 m/PI)]]]
                                          [(str "$\\phi = " label "$") (fn [x] (poly/eval-meixner-pollaczek-P 3 1.0 phi x))]))
                                   {:domain [-3 3] :y-domain [-6 6] :title "$P_3^{(1)}(x; \\phi)$"})]
                {:columns 2})

(book/examples
 (poly/eval-meixner-pollaczek-P 3 1.0 (/ m/PI 3) 0.5)
 (poly/meixner-pollaczek-P 2 1.0 (/ m/PI 2)))

;; ## Ince polynomials

(book/defined-functions "Ince polynomials" [["Angular" '[ince-C ince-S]]
                                            ["Radial" '[ince-C-radial ince-S-radial]]
                                            ["Coefficients" '[ince-C-coeffs ince-S-coeffs]]])

;; The Ince polynomials are the periodic solutions of Ince's equation that are finite trigonometric series:
;;
;; $$w'' + \varepsilon \sin(2x)\,w' + (a - p\,\varepsilon\cos(2x))\,w = 0$$
;;
;; * $C_p^m$ (`ince-C`) is the even solution, a series of cosines, for the $m$-th eigenvalue $a$,
;; * $S_p^m$ (`ince-S`) is the odd solution, a series of sines,
;; * the radial forms `ince-C-radial` and `ince-S-radial` are $C_p^m(i\xi)$ and $S_p^m(i\xi)$, functions of the radial coordinate $\xi$ with `cosh` and `sinh` in place of `cos` and `sin`,
;; * `ince-C-coeffs` and `ince-S-coeffs` return the coefficients of the series.
;;
;; For $\varepsilon = 0$ they are $\cos(mx)$ and $\sin(mx)$. They describe the angular part of Ince-Gaussian laser beams in elliptic coordinates. `(ince-C p m e)` returns the function $x \mapsto C_p^m(x; \varepsilon)$.

(book/parameters [{:name "`p`" :meaning "$p$, the order, the degree of the trigonometric series" :values "non-negative integer for $C$, positive for $S$"}
                  {:name "`m`" :meaning "$m$, the degree, selects the eigenvalue" :values "$0 \\le m \\le p$ for $C$, $1 \\le m \\le p$ for $S$, the same parity as $p$"}
                  {:name "`e`" :meaning "$\\varepsilon$, the ellipticity parameter" :values "any finite real"}
                  {:name "`normalization`" :meaning "the scale of the coefficients: `:none` (unit coefficient vector), `:trigonometric` (unit mean square over a period), `:millers` (Ince-Gaussian modes)" :values "keyword, default `:none`"}])

(charts/arrange [(charts/functions (vec (for [mm [0 2 4 6]]
                                        [(str "$C_6^" mm "$") (poly/ince-C 6 mm 2.0 :trigonometric)]))
                                 {:domain [0 m/TWO_PI] :title "$C_6^m(x; 2)$"})
               (charts/functions (vec (for [mm [2 4 6]]
                                        [(str "$S_6^" mm "$") (poly/ince-S 6 mm 2.0 :trigonometric)]))
                                 {:domain [0 m/TWO_PI] :title "$S_6^m(x; 2)$"})] {:columns 2})

;; The ellipticity $\varepsilon$ deforms the cosine $\cos(mx)$ of $\varepsilon = 0$:

(charts/functions (vec (for [e [0.0 1.0 5.0 20.0]]
                         [(str "$\\varepsilon = " e "$") (poly/ince-C 4 2 e :trigonometric)]))
                  {:domain [0 m/TWO_PI] :title "$C_4^2(x; \\varepsilon)$" :x "$x$"})

;; The normalisations scale the same coefficients differently:

(book/examples
 ((poly/ince-C 4 2 1.5) 0.3)
 ((poly/ince-S 3 1 1.5 :trigonometric) 0.3)
 ((poly/ince-C-radial 4 2 1.5) 0.3)
 (seq (poly/ince-C-coeffs 4 2 1.5 :none))
 (seq (poly/ince-C-coeffs 4 2 1.5 :trigonometric))
 (seq (poly/ince-C-coeffs 4 2 1.5 :millers)))

;; ## Use cases

;; ### Ince-Gaussian beams

;; An Ince-Gaussian beam solves the paraxial wave equation in elliptic coordinates $(\xi, \eta)$. Its field is the product of:
;;
;; * a radial Ince polynomial,
;; * an angular Ince polynomial,
;; * a Gaussian envelope.
;;
;; At the waist ($z = 0$) the field of the even mode is
;;
;; $$IG^e_{p,m}(x, y) = C_p^m(i\xi; \varepsilon)\, C_p^m(\eta; \varepsilon)\, \exp\left(-\frac{x^2 + y^2}{w_0^2}\right)$$
;;
;; where the elliptic coordinates come from
;;
;; $$x + iy = f \cosh(\xi + i\eta), \qquad f = w_0 \sqrt{\varepsilon/2}$$
;;
;; The intensity is the square of the field, normalised to its peak.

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

(charts/field-panels (for [[p mm] [[2 2] [4 2] [6 4] [7 3] [9 5] [11 5]]]
                       [(format "p = %d, m = %d" p mm) (ince-gaussian-intensity p mm 4.0 10.0)])
                     {:domain {:x [-25 25] :y [-25 25]} :n 120 :value "intensity"
                      :title "Even Ince-Gaussian modes $IG^e_{p,m}$, $\\varepsilon = 4$"})

;; ### Quantum harmonic oscillator

;; The stationary states of the quantum harmonic oscillator (in units $\hbar = m = \omega = 1$) are Hermite functions with the energies $E_n = n + \tfrac12$:
;;
;; $$\psi_n(x) = \frac{1}{\sqrt{2^n\, n!\, \sqrt{\pi}}}\, H_n(x)\, e^{-x^2/2}$$

(defn psi
  [n]
  (let [c (/ (m/sqrt (* (m/pow 2.0 n) (m/factorial n) (m/sqrt m/PI))))]
    (fn [x] (* c (poly/eval-hermite-H n x) (m/exp (* -0.5 x x))))))

;; Each probability density $|\psi_n|^2$ is drawn at the height of its energy level, inside the potential $V(x) = x^2/2$:

(charts/functions (into [["$V(x) = x^2/2$" (fn [x] (* 0.5 x x))]]
                        (for [n (range 6)]
                          [(format "$|\\psi_%d|^2 + E_%d$" n n) (let [f (psi n)] (fn [x] (+ (m/sq (f x)) n 0.5)))]))
                  {:domain [-4.5 4.5] :y-domain [0 6.5] :x "$x$" :height 480})

;; ### Checking orthogonality

;; The inner products of the Legendre polynomials, computed with `fastmath.calculus/integrate`, are
;;
;; $$\int_{-1}^{1} P_m(x)\,P_n(x)\,dx = \begin{cases} 0 & m \neq n \\ \frac{2}{2n+1} & m = n \end{cases}$$

(def gram
  (vec (for [i (range 6)]
         (vec (for [j (range 6)]
                (calc/integrate (fn [x] (* (poly/eval-legendre-P i x) (poly/eval-legendre-P j x))) -1.0 1.0))))))

(kind/table {:column-names (cons "" (map #(str "P" %) (range 6)))
             :row-vectors (map-indexed (fn [i row] (cons (str "P" i) (map #(format "%.3g" %) row))) gram)})

;; The largest off-diagonal value:

(reduce max (for [i (range 6) j (range 6) :when (not= i j)] (m/abs (get-in gram [i j]))))

;; The differences between the diagonal and $\frac{2}{2n+1}$:

(map (fn [n] (- (get-in gram [n n]) (/ 2.0 (inc (* 2 n))))) (range 6))

;; ### Bézier curves

;; A Bézier curve with the control points $\mathbf{P}_0, \dots, \mathbf{P}_n$ is the combination of the points with the Bernstein polynomials as weights:
;;
;; $$\mathbf{B}(t) = \sum_{k=0}^{n} b_{k,n}(t)\, \mathbf{P}_k, \qquad t \in [0, 1]$$

(def control-points [[0 0] [1 3] [3 3.5] [4 0.5] [6 2] [6.5 4]])

(defn bezier
  [points]
  (let [n (dec (count points))]
    (fn [t]
      (reduce (fn [[bx by] [k [x y]]]
                (let [b (poly/eval-bernstein n k t)]
                  [(+ bx (* b x)) (+ by (* b y))]))
              [0.0 0.0]
              (map-indexed vector points)))))

(charts/curve (bezier control-points) {:t [0 1] :points control-points})

;; ## Reference

(reference/reference)
