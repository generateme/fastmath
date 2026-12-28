^:kindly/hide-code
(ns calculus.autodiff
  (:require [fastmath.calculus.autodiff :as ad]
            [fastmath.calculus :as calc]
            [fastmath.core :as m]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.calculus.autodiff)

;; # Automatic differentiation {.unnumbered}

;; `fastmath.calculus.autodiff` computes exact derivatives (up to the floating point rounding) of functions written with
;; its own operations. Use it instead of the finite differences of [Derivatives](calculus.derivatives.html) when you
;; can write the function yourself: Newton's method, gradients for optimisation, Hessians for standard errors,
;; sensitivities. The page covers:
;;
;; * **Dual numbers**: how the derivatives are carried, `dual`, `primal`, `scalar`.
;; * **Derivative**: derivatives of any order of a function of one variable, scalar or vector valued, nesting.
;; * **Several variables**: `gradient`, `jacobian`, `hessian`.
;; * **Derivative products**: `jvp` and `hvp`, directional derivatives without the full matrices.
;; * **Arithmetic and comparisons**: the operations replacing `clojure.core`, branches on duals.
;; * **User rules**: `rule`, a function with a derivative given by hand.
;; * **Limitations**, **Comparison** with finite differences and **Use cases**.
;;
;; The differentiable functions (elementary, special, piecewise) are listed in
;; [AutoDiff functions](calculus.autodiff_functions.html).

(require '[fastmath.calculus.autodiff :as ad])

;; ## Dual numbers

(book/defined-functions "Dual numbers" '[dual primal scalar])

;; A dual number $a + b\varepsilon$ with $\varepsilon^2 = 0$ carries a value $a$ and a derivative $b$. Every operation
;; follows the chain rule:
;;
;; $$f(a + b\varepsilon) = f(a) + f'(a)\,b\,\varepsilon$$
;;
;; A derivative call seeds its variable with $b = 1$, evaluates the function on the dual and reads $f'$ from the
;; result. A dual holds one partial per variable differentiated at once, and a tag: every derivative call creates a new
;; tag, so the derivatives of nested calls never mix (no perturbation confusion). A newer tag is the outer layer: its
;; value and partials can be duals with older tags.
;;
;; * `(dual tag value partials)` creates a dual, for experiments and tests. A dual created by hand with the tag of a
;;   running derivative call corrupts it, so derivative calls create their own.
;; * `(primal x)` returns the value without the outermost perturbation (a dual with an older tag for nested duals).
;; * `(scalar x)` returns the value as a double, all perturbations removed.

(book/parameters [{:name "`tag`" :meaning "the tag of the perturbation" :values "integer $\\ge 0$, larger than the tags of the duals inside"}
                  {:name "`value`" :meaning "the value $a$" :values "number or dual"}
                  {:name "`partials`" :meaning "the partial derivatives $b$" :values "non-empty sequence of numbers or duals"}
                  {:name "`x`" :meaning "`primal`, `scalar`: the argument" :values "number or dual"}])

;; $\sin$ of the dual $2 + \varepsilon$ carries $\sin 2$ and $\cos 2$:

(def two (ad/dual 1 2.0 [1.0]))

(ad/sin two)

(book/examples
 (ad/primal (ad/sin two))
 (ad/scalar (ad/* two two))
 (ad/primal 3))

;; ## Derivative

(book/defined-functions "Derivative" '[derivative])

;; `derivative` returns the $n$-th derivative of a function of one variable. The order $n$ is computed by $n$ nested
;; dual evaluations, so the cost grows about three times per order.
;;
;; * `(derivative f)` and `(derivative f n)` return a function of `x`: the derivative, a double (a dual when `x` is a
;;   dual of an enclosing derivative).
;; * A vector valued `f` gives the vector of the derivatives of its elements.

(book/parameters [{:name "`f`" :meaning "the function" :values "number or dual -> number or dual, or a sequential of them; built from the operations of `ad/`"}
                  {:name "`n`" :meaning "the order" :values "integer $\\ge 0$, default 1; 0 returns `f`"}])

(defn xsinx [x] (ad/* x (ad/sin x)))

(book/examples
 ((ad/derivative xsinx) 1.0)
 ((ad/derivative xsinx 2) 1.0)
 ((ad/derivative xsinx 0) 1.0)
 ((ad/derivative (fn [x] 3.0)) 1.0)
 ((ad/derivative (fn [x] [(ad/sin x) (ad/cos x)])) 0.0))

;; $x \sin x$ and its first three derivatives, all from the same function:

(charts/functions (vec (for [n [0 1 2 3]] [(str "order " n) (ad/derivative xsinx n)]))
                  {:domain [-6.0 6.0] :title "$x \\sin x$ and its derivatives" :x "$x$" :y "$f^{(n)}(x)$"})

;; #### Nesting

;; A function can call a derivative itself. $\frac{d}{dx}\left[x \cdot \frac{d}{dy}(x y)\right] = \frac{d}{dx} x^2 = 2x$,
;; equal to 2 at $x = 1$:

((ad/derivative (fn [x] (ad/* x ((ad/derivative (fn [y] (ad/* x y))) 2.0)))) 1.0)

;; ## Several variables

(book/defined-functions "Several variables" '[gradient jacobian hessian])

;; Each returns a function of a point (any sequence of numbers or a `double[]`):
;;
;; * `(gradient f)`, `(gradient f options)` - the vector $\nabla f$ of a scalar function,
;; * `(jacobian f)`, `(jacobian f options)` - the matrix $J_{ji} = \partial f_j / \partial x_i$ of a vector function, a
;;   vector of rows,
;; * `(hessian f)`, `(hessian f options)` - the matrix $H_{ij} = \partial^2 f / \partial x_i \partial x_j$, the
;;   Jacobian of the gradient.
;;
;; The inputs are differentiated in passes: each pass calls `f` once with a chunk of inputs replaced by duals. The
;; result does not depend on the chunk size, the speed does: small chunks suit functions in which each operation uses
;; few inputs.

(book/parameters [{:name "`f`" :meaning "the function of a point" :values "vector of numbers or duals -> number or dual (a sequential of them for `jacobian`)"}
                  {:name "`:chunk-size`" :meaning "inputs per pass" :values "integer $\\ge 1$, default: $n$ inputs split evenly into chunks of at most 8"}])

;; $f(x, y) = x^2 \sin y$ has $\nabla f = (2x\sin y,\ x^2\cos y)$ and
;; $H = \begin{pmatrix} 2\sin y & 2x\cos y \\ 2x\cos y & -x^2\sin y \end{pmatrix}$. At $(1, 2)$:

(defn x2siny [[x y]] (ad/* x x (ad/sin y)))

(book/examples
 ((ad/gradient x2siny) [1.0 2.0])
 ((ad/gradient x2siny {:chunk-size 1}) [1.0 2.0])
 ((ad/hessian x2siny) [1.0 2.0])
 ((ad/jacobian (fn [[x y]] [(ad/* x y) (ad/+ x y) (ad/sin x)])) [1.0 2.0])
 [(* 2.0 (m/sin 2.0)) (m/cos 2.0)])

;; ## Derivative products

(book/defined-functions "Derivative products" '[jvp hvp])

;; Products of a derivative matrix with a direction $v$, without the matrix:
;;
;; * `(jvp f)` returns a function of a point `x` and a direction `v`: $J v$ for a vector function, the directional
;;   derivative $\nabla f \cdot v$ for a scalar one. One pass of `f`, whatever the number of inputs.
;; * `(hvp f)`, `(hvp f options)` return a function of `x` and `v`: $H v$, the `jvp` of the gradient. Its cost is about
;;   one gradient, the full Hessian costs $n$/`:chunk-size` of them.

(book/parameters [{:name "`f`" :meaning "the function of a point" :values "as `gradient` (`hvp`), or scalar or vector valued (`jvp`)"}
                  {:name "`:chunk-size`" :meaning "`hvp`: chunk size of the inner gradient" :values "as `gradient`"}])

(book/examples
 ((ad/jvp x2siny) [1.0 2.0] [1.0 1.0])
 ((ad/hvp x2siny) [1.0 2.0] [1.0 0.0])
 (reduce + (map * ((ad/gradient x2siny) [1.0 2.0]) [1.0 1.0])))

;; ## Arithmetic and comparisons

(book/defined-functions "Arithmetic and comparisons" '[["arithmetic" [+ - * / sum prod]]
                                                        ["comparisons" [< <= > >= ==]]])

;; A function to differentiate uses these operations instead of `clojure.core` or `fastmath.core`: they accept numbers
;; and duals, a number is a constant. A `Dual` is not a `java.lang.Number`, so a primitive function such as `m/sin`
;; throws instead of silently dropping the derivative:

(try ((ad/derivative m/sin) 1.0) (catch Exception e (ex-message e)))

;; * `(+ ...)`, `(- ...)`, `(* ...)`, `(/ ...)` take any number of arguments (`-` and `/` at least one), `(sum xs)` and
;;   `(prod xs)` a sequence.
;; * `(< x ...)`, `(<= x ...)`, `(> x ...)`, `(>= x ...)`, `(== x ...)` compare the values first, then, at equal
;;   values, the partials of the newest tag. A branch taken at a tie follows the direction of the perturbation: the
;;   derivative is one-sided.
;; * `clojure.core/=` compares duals structurally (tag, value, partials), so duals work in sets and as map keys;
;;   `scalar` compares values only.

(book/examples
 (ad/+ 1 2 3)
 (ad/sum [1 2 3])
 (ad/== 2.0 (ad/dual 1 2.0 [0.0]))
 (ad/== 2.0 (ad/dual 1 2.0 [1.0]))
 (= (ad/dual 1 2.0 [1.0]) (ad/dual 1 2.0 [1.0])))

;; The branch `x < 0` of $|x|$ written by hand, at the tie $x = 0$: the perturbation is positive, so the branch
;; $x$ is taken and the derivative is the right one, 1:

((ad/derivative (fn [x] (if (ad/< x 0.0) (ad/- x) x))) 0.0)

;; ## User rules

(book/defined-functions "User rules" '[rule])

;; `rule` turns a function that is not built from `ad/` operations (a Java method, a library call) into a
;; differentiable one, given its derivative.
;;
;; * `(rule f df)` - a function of one argument with the derivative `df`,
;; * `(rule f dfx dfy)` - a function of two arguments with the partial derivatives `dfx` and `dfy`.
;;
;; The derivative is first order only: the function works in `derivative` of order 1, `gradient`, `jacobian` and `jvp`,
;; and throws in `hessian`, `hvp` and higher orders. A `nil` derivative marks an argument without one: a constant is
;; accepted there, a variable throws.

(book/parameters [{:name "`f`" :meaning "the value" :values "a function of one or two doubles returning a number"}
                  {:name "`df`" :meaning "the derivative" :values "a function of a double, or `nil`"}
                  {:name "`dfx`, `dfy`" :meaning "the partial derivatives" :values "functions of two doubles, or `nil`"}])

(def hypot-rule (ad/rule (fn [x y] (Math/hypot x y))
                         (fn [x y] (/ x (Math/hypot x y)))
                         (fn [x y] (/ y (Math/hypot x y)))))

(book/examples
 ((ad/gradient (fn [[x y]] (hypot-rule x y))) [3.0 4.0])
 (hypot-rule 3.0 4.0))

;; A second derivative of a rule throws:

(try ((ad/derivative (ad/rule (fn [x] (* x x)) (fn [x] (* 2.0 x))) 2) 3.0) (catch Exception e (ex-message e)))

;; ## Limitations

;; * A function returning a function can not be differentiated (it throws).
;; * The orders of Bessel functions, `polygamma` and `En`, the shape parameters of the incomplete gamma and beta
;;   functions, the elliptic parameter and the sharpness of `smooth-max` have no derivative: a variable there throws.
;; * Where a function is not defined (`NaN` value) all its derivatives are `NaN`. At the jumps of `frac`, `sfrac`,
;;   `mod`, `rem` they are `NaN`, at the kinks of `abs`, `min`, `max` one-sided.
;; * A dual which escapes its derivative call (an atom, a cache, a lazy sequence realised later) is detected only when it
;;   reaches the result of an enclosing derivative. Used only in a comparison it silently gives a wrong derivative.

(book/examples
 (try ((ad/derivative (fn [x] (fn [y] x))) 1.0) (catch Exception e (ex-message e)))
 (try ((ad/derivative (fn [n] (ad/bessel-J n 1.0))) 2.0) (catch Exception e (ex-message e)))
 ((ad/derivative ad/acosh) 0.5)
 ((ad/derivative ad/frac) 1.0))

;; ## Comparison

;; The first derivative of $x \sin x$ over $[-6, 6]$, exact against finite differences of
;; [Derivatives](calculus.derivatives.html) at their default steps:

^:kindly/hide-code
(def xsinx-prime (fn [x] (+ (m/sin x) (* x (m/cos x)))))

^:kindly/hide-code
(def derivative-methods
  [["autodiff" (ad/derivative xsinx)]
   ["central, :acc 2" (calc/derivative (fn [x] (* x (m/sin x))))]
   ["central, :acc 6" (calc/derivative (fn [x] (* x (m/sin x))) 1 {:acc 6})]
   ["central, extrapolated" (calc/derivative (fn [x] (* x (m/sin x))) 1 {:extrapolate? true})]
   ["forward, :acc 1" (calc/derivative (fn [x] (* x (m/sin x))) 1 {:method :forward :acc 1})]])

(charts/error-dots (data/error-measures-1d derivative-methods xsinx-prime [-6.0 6.0])
                   {:title "Errors of the first derivative of x sin x on [-6, 6]"})

;; The results:
;;
;; * automatic differentiation agrees with the closed form $\sin x + x\cos x$ to the last bit here (error 0, drawn at
;;   $10^{-17}$),
;; * the extrapolated central difference reaches $10^{-13}$, the default central difference $10^{-10}$, the forward
;;   difference of accuracy 1 $10^{-7}$,
;; * the price of exactness: the function has to be written with `ad/` operations, and every operation carries its
;;   partials.

;; ## Use cases

;; #### Newton's method

;; Newton's iteration $x_{k+1} = x_k - f(x_k)/f'(x_k)$ needs the derivative. The root of $f(x) = x^3 - 2x - 5$
;; (Wallis' equation, $2.0945514815\dots$). The procedure:
;;
;; 1. Write $f$ with `ad/` operations.
;; 2. Create $f'$ with `derivative`.
;; 3. Iterate until the step is below the tolerance.

(defn wallis [x] (ad/- (ad/* x x x) (ad/* 2.0 x) 5.0))

(def wallis' (ad/derivative wallis))

(defn newton [f df x0]
  (loop [x (double x0) k 0]
    (let [step (/ (double (f x)) (double (df x)))]
      (if (or (< (m/abs step) 1.0e-15) (== k 50)) [x k] (recur (- x step) (inc k))))))

(newton wallis wallis' 2.0)

;; #### Standard errors of estimates

;; The standard errors of maximum likelihood estimates are the square roots of the diagonal of the inverse Hessian of
;; the negative log-likelihood. For normal data the estimates are the mean and the standard deviation $\sigma$
;; (divided by $n$), with the standard errors $\sigma/\sqrt{n}$ and $\sigma/\sqrt{2n}$. The procedure:
;;
;; 1. Write the negative log-likelihood of the parameters $(\mu, \sigma)$ with `ad/` operations.
;; 2. Take its Hessian at the estimates with `hessian`.
;; 3. Invert it and take the square roots of the diagonal.

(def sample [4.2 5.1 3.9 6.0 5.5 4.8 5.2 4.4])

(defn neg-log-likelihood [[mu sigma]]
  (ad/sum (map (fn [x] (ad/+ (ad/log sigma) (ad/* 0.5 (ad/sq (ad// (ad/- x mu) sigma))))) sample)))

(def n (count sample))
(def mu-hat (/ (reduce + sample) n))
(def sigma-hat (m/sqrt (/ (reduce + (map #(m/sq (- % mu-hat)) sample)) n)))

(def H ((ad/hessian neg-log-likelihood) [mu-hat sigma-hat]))

H

;; The Hessian is diagonal up to the rounding ($\partial^2/\partial\mu\,\partial\sigma = 0$ at the estimates), so
;; the inverse is the reciprocal of the diagonal. The standard errors and their closed forms:

[(m/sqrt (/ (get-in H [0 0]))) (m/sqrt (/ (get-in H [1 1])))]

[(/ sigma-hat (m/sqrt n)) (/ sigma-hat (m/sqrt (* 2 n)))]

;; ## Reference

(reference/reference)
