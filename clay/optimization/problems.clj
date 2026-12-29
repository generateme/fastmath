^:kindly/hide-code
(ns optimization.problems
  (:require [fastmath.optimization :as opt]
            [fastmath.optimization.problems :as p]
            [fastmath.core :as m]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.optimization.problems)

;; # Test problems {.unnumbered}

;; `fastmath.optimization.problems` collects functions with known minima for testing and comparing optimization
;; methods. This page covers:
;;
;; * **Univariate problems**: the one dimensional problems of Gavana's collection, with their derivatives.
;; * **Two dimensional problems**, **problems in any dimension** and **problems of fixed dimension** of the virtual
;;   library of Surjanovic and Bingham.
;; * **Constructors**: problems with parameters.
;; * **Gradients**: exact gradients of four problems.
;; * A **Use case**: a method checked against a known minimum.
;;
;; Sources: [Gavana, one dimensional test functions](https://infinity77.net/global_optimization/test_functions_1d.html)
;; and [Surjanovic and Bingham, virtual library of simulation experiments](https://www.sfu.ca/~ssurjano/optimization.html).
;; Every function has a `-bounds` function with its usual domain, in the form of `:bounds` of
;; [Minimizing and maximizing](optimization.overview.html#minimizing-and-maximizing). The maps below colour
;; $\log_{10}(1 + f - f^*)$, where $f^*$ is the minimum: the logarithm shows the shape near the minimum and far from
;; it, the shift keeps the minimum at 0.

(require '[fastmath.optimization.problems :as p])

^:kindly/hide-code
(defn problem-map
  "A map of a two dimensional problem over its bounds, log colour scale."
  [title f bounds f-min]
  (let [[[x0 x1] [y0 y1]] bounds]
    (charts/field (fn [pt] (m/log10 (+ 1.0 (max 0.0 (- (f pt) f-min)))))
                  {:domain {:x [x0 x1] :y [y0 y1]} :iso? false :x "$x_1$" :y "$x_2$" :value "$\\log_{10}(1 + f - f^*)$"
                   :title title})))

;; ## Univariate problems

(book/defined-functions "Univariate problems"
                        [["functions" '[p/problem02 p/problem03 p/problem04 p/problem05 p/problem06 p/problem07 p/problem08 p/problem09 p/problem10 p/problem11 p/problem12 p/problem13 p/problem14 p/problem15 p/problem18 p/problem20 p/problem21 p/problem22]]
                         ["bounds" '[p/problem02-bounds p/problem03-bounds p/problem04-bounds p/problem05-bounds p/problem06-bounds p/problem07-bounds p/problem08-bounds p/problem09-bounds p/problem10-bounds p/problem11-bounds p/problem12-bounds p/problem13-bounds p/problem14-bounds p/problem15-bounds p/problem18-bounds p/problem20-bounds p/problem21-bounds p/problem22-bounds]]
                         ["derivatives" '[p/dproblem02 p/dproblem03 p/dproblem04 p/dproblem05 p/dproblem06 p/dproblem07 p/dproblem08 p/dproblem09 p/dproblem10 p/dproblem11 p/dproblem12 p/dproblem13 p/dproblem14 p/dproblem15 p/dproblem18 p/dproblem20 p/dproblem21 p/dproblem22]]])

;; Eighteen functions of one variable, numbered as in Gavana's collection (some numbers are missing). Use them with
;; `:brent`, the one dimensional methods and `bayesian-optimization`.
;;
;; The calls, for each number `NN`:
;;
;; * `(problemNN x)` returns the value at the number `x`,
;; * `(problemNN-bounds)` returns the domain `[[lo hi]]`,
;; * `(dproblemNN [x])` returns the derivative as a vector with one number; the argument is a sequence, the form a
;;   gradient takes in `:gradient`.

(book/parameters [{:name "`x`" :meaning "the point" :values "a number (a sequence with one number for `dproblemNN`)"}])

(book/examples
 (p/problem02 5.145735)
 (p/problem02-bounds)
 (p/dproblem02 [5.145735]))

;; The minima of the docstrings and the values there:

(def univariate-minima
  [["02" p/problem02 p/problem02-bounds 5.145735] ["03" p/problem03 p/problem03-bounds -6.774576]
   ["04" p/problem04 p/problem04-bounds 2.868034] ["05" p/problem05 p/problem05-bounds 0.966090]
   ["06" p/problem06 p/problem06-bounds 0.679560] ["07" p/problem07 p/problem07-bounds 5.199780]
   ["08" p/problem08 p/problem08-bounds -7.083506] ["09" p/problem09 p/problem09-bounds 17.039199]
   ["10" p/problem10 p/problem10-bounds 7.978666] ["11" p/problem11 p/problem11-bounds (/ (* 2.0 m/PI) 3.0)]
   ["12" p/problem12 p/problem12-bounds m/PI] ["13" p/problem13 p/problem13-bounds 0.707107]
   ["14" p/problem14 p/problem14-bounds 0.224885] ["15" p/problem15 p/problem15-bounds 2.414214]
   ["18" p/problem18 p/problem18-bounds 2.0] ["20" p/problem20 p/problem20-bounds 1.195137]
   ["21" p/problem21 p/problem21-bounds 4.795400] ["22" p/problem22 p/problem22-bounds (/ (* 5.0 m/PI) 2.0)]])

(book/table ["problem" "domain" "$x^*$" "$f(x^*)$"]
            (for [[n f bounds x] univariate-minima] [(str "`problem" n "`") (first (bounds)) x (f x)]))

^:kindly/hide-code
(defn univariate-panels [part]
  (charts/panels (mapv (fn [[n f]] [(str "problem" n) f]) part)
                 {:domains (into {} (map (fn [[n _ bounds]] [(str "problem" n) (first (bounds))]) part))
                  :facet-points (into {} (map (fn [[n f _ x]] [(str "problem" n) [[x (f x)]]]) part))
                  :columns 3 :x "$x$" :y "$f(x)$"
                  :title (str "Univariate problems " (ffirst part) "-" (first (last part)) " and their minima")}))

(univariate-panels (take 9 univariate-minima))

(univariate-panels (drop 9 univariate-minima))

;; ## Two dimensional problems

(book/defined-functions "Two dimensional problems"
                        [["functions" '[p/beale p/bohachevsky-1 p/bohachevsky-2 p/bohachevsky-3 p/booth p/branin p/bukin-no-6 p/cross-in-tray p/de-jong-5 p/drop-wave p/easom p/egg-holder p/goldstein-price p/himmelblau p/holder-table p/langerman p/levy-13 p/matyas p/mccormick p/schaffer-2 p/schaffer-4 p/shubert p/six-hump-camel p/three-hump-camel]]
                         ["bounds" '[p/beale-bounds p/bohachevsky-bounds p/booth-bounds p/branin-bounds p/bukin-no-6-bounds p/cross-in-tray-bounds p/de-jong-5-bounds p/drop-wave-bounds p/easom-bounds p/egg-holder-bounds p/goldstein-price-bounds p/himmelblau-bounds p/holder-table-bounds p/langerman-bounds p/levy-13-bounds p/matyas-bounds p/mccormick-bounds p/schaffer-2-bounds p/schaffer-4-bounds p/shubert-bounds p/six-hump-camel-bounds p/three-hump-camel-bounds]]])

;; The calls, for each function `f`:
;;
;; * `(f [x1 x2])` returns the value at the point, a sequence of two numbers (a vector, an array or a list),
;; * `(f-bounds)` returns the domain `[[lo1 hi1] [lo2 hi2]]`; the three Bohachevsky functions share
;;   `bohachevsky-bounds`, and `langerman-bounds` takes the number of dimensions `N`.

(book/parameters [{:name "`[x1 x2]`" :meaning "the point" :values "a sequence of two numbers"}
                  {:name "`N`" :meaning "the number of dimensions (`langerman-bounds`)" :values "a positive integer, 2 for `langerman`"}])

(book/examples
 (p/himmelblau [3.0 2.0])
 (p/himmelblau-bounds)
 (p/bohachevsky-bounds)
 (p/langerman-bounds 2)
 (p/egg-holder (double-array [512.0 404.2319])))

(def two-dimensional
  [["beale" p/beale (p/beale-bounds) [3.0 0.5]] ["bohachevsky-1" p/bohachevsky-1 (p/bohachevsky-bounds) [0.0 0.0]]
   ["bohachevsky-2" p/bohachevsky-2 (p/bohachevsky-bounds) [0.0 0.0]] ["bohachevsky-3" p/bohachevsky-3 (p/bohachevsky-bounds) [0.0 0.0]]
   ["booth" p/booth (p/booth-bounds) [1.0 3.0]] ["branin" p/branin (p/branin-bounds) [m/PI 2.275]]
   ["bukin-no-6" p/bukin-no-6 (p/bukin-no-6-bounds) [-10.0 1.0]] ["cross-in-tray" p/cross-in-tray (p/cross-in-tray-bounds) [1.34941 1.34941]]
   ["de-jong-5" p/de-jong-5 (p/de-jong-5-bounds) [-32.0 -32.0]] ["drop-wave" p/drop-wave (p/drop-wave-bounds) [0.0 0.0]]
   ["easom" p/easom (p/easom-bounds) [m/PI m/PI]] ["egg-holder" p/egg-holder (p/egg-holder-bounds) [512.0 404.2319]]
   ["goldstein-price" p/goldstein-price (p/goldstein-price-bounds) [0.0 -1.0]] ["himmelblau" p/himmelblau (p/himmelblau-bounds) [3.0 2.0]]
   ["holder-table" p/holder-table (p/holder-table-bounds) [8.05502 9.66459]] ["langerman" p/langerman (p/langerman-bounds 2) [2.793353 1.597290]]
   ["levy-13" p/levy-13 (p/levy-13-bounds) [1.0 1.0]] ["matyas" p/matyas (p/matyas-bounds) [0.0 0.0]]
   ["mccormick" p/mccormick (p/mccormick-bounds) [-0.547198 -1.547198]] ["schaffer-2" p/schaffer-2 (p/schaffer-2-bounds) [0.0 0.0]]
   ["schaffer-4" p/schaffer-4 (p/schaffer-4-bounds) [0.0 1.25313]] ["shubert" p/shubert (p/shubert-bounds) [-0.8003 4.8580]]
   ["six-hump-camel" p/six-hump-camel (p/six-hump-camel-bounds) [0.0898 -0.7126]] ["three-hump-camel" p/three-hump-camel (p/three-hump-camel-bounds) [0.0 0.0]]])

;; A minimizer of each function (from the docstrings) and the value there; functions with several global minima
;; list one:

(book/table ["function" "domain" "$x^*$" "$f(x^*)$"]
            (for [[nm f bounds x] two-dimensional] [(str "`" nm "`") bounds x (f x)]))

^:kindly/hide-code
(defn problem-maps [title problems]
  (charts/arrange (for [[nm f bounds x] problems] (problem-map nm f bounds (f x)))
                  {:columns 3 :height (if (< (count problems) 4) 360 690) :title (str title ", log colour scale")}))

(problem-maps "Two dimensional problems" (subvec two-dimensional 0 6))

(problem-maps "Two dimensional problems" (subvec two-dimensional 6 12))

(problem-maps "Two dimensional problems" (subvec two-dimensional 12 18))

(problem-maps "Two dimensional problems" (subvec two-dimensional 18 24))

;; ## Problems in any dimension

(book/defined-functions "Problems in any dimension"
                        [["functions" '[p/->ackley p/dixon-price p/griewank p/levy p/michalewicz p/rastrigin p/rosenbrock p/rotated-hyper-ellipsoid p/schwefel p/sphere p/styblinski-tang p/sum-of-different-powers p/sum-squares p/trid p/zakharov]]
                         ["bounds" '[p/ackley-bounds p/dixon-price-bounds p/griewank-bounds p/levy-bounds p/michalewicz-bounds p/rastrigin-bounds p/rosenbrock-bounds p/rotated-hyper-ellipsoid-bounds p/schwefel-bounds p/sphere-bounds p/styblinski-tang-bounds p/sum-of-different-powers-bounds p/sum-squares-bounds p/trid-bounds p/zakharov-bounds]]])

;; The calls, for each function `f`:
;;
;; * `(f v)` returns the value at the point `v`, a sequence of any length,
;; * `(f-bounds N)` returns the domain in `N` dimensions, a sequence of `N` pairs `[lo hi]`,
;; * `(->ackley)` and `(->ackley opts)` return the Ackley function, a function of `v`.

(book/parameters [{:name "`v`" :meaning "the point" :values "a sequence of numbers, any length"}
                  {:name "`N`" :meaning "the number of dimensions" :values "a positive integer"}
                  {:name "`opts` of `->ackley`" :meaning "the parameters" :values "`:a` (default 20), `:b` (default 0.2), `:c` (default $2\\pi$)"}])

(book/examples
 (p/rosenbrock [1.0 1.0 1.0 1.0])
 (p/rosenbrock-bounds 3)
 ((p/->ackley) [0.0 0.0 0.0])
 ((p/->ackley {:a 20.0 :b 0.2 :c 1.0}) [1.0 1.0])
 (p/trid [6.0 10.0 12.0 12.0 10.0 6.0]))

(def any-dimension
  [["ackley" (p/->ackley) (p/ackley-bounds 2) [0.0 0.0]] ["dixon-price" p/dixon-price (p/dixon-price-bounds 2) [1.0 (m/pow 2.0 -0.5)]]
   ["griewank" p/griewank (p/griewank-bounds 2) [0.0 0.0]] ["levy" p/levy (p/levy-bounds 2) [1.0 1.0]]
   ["michalewicz" p/michalewicz (p/michalewicz-bounds 2) [2.20290552 1.57079633]] ["rastrigin" p/rastrigin (p/rastrigin-bounds 2) [0.0 0.0]]
   ["rosenbrock" p/rosenbrock (p/rosenbrock-bounds 2) [1.0 1.0]] ["rotated-hyper-ellipsoid" p/rotated-hyper-ellipsoid (p/rotated-hyper-ellipsoid-bounds 2) [0.0 0.0]]
   ["schwefel" p/schwefel (p/schwefel-bounds 2) [420.9687 420.9687]] ["sphere" p/sphere (p/sphere-bounds 2) [0.0 0.0]]
   ["styblinski-tang" p/styblinski-tang (p/styblinski-tang-bounds 2) [-2.903534 -2.903534]]
   ["sum-of-different-powers" p/sum-of-different-powers (p/sum-of-different-powers-bounds 2) [0.0 0.0]]
   ["sum-squares" p/sum-squares (p/sum-squares-bounds 2) [0.0 0.0]] ["trid" p/trid (p/trid-bounds 2) [2.0 2.0]]
   ["zakharov" p/zakharov (p/zakharov-bounds 2) [0.0 0.0]]])

;; In two dimensions:

(book/table ["function" "domain" "$x^*$" "$f(x^*)$"]
            (for [[nm f bounds x] any-dimension] [(str "`" nm "`") (vec bounds) x (f x)]))

(problem-maps "Problems in any dimension, two dimensions" (subvec any-dimension 0 6))

(problem-maps "Problems in any dimension, two dimensions" (subvec any-dimension 6 12))

(problem-maps "Problems in any dimension, two dimensions" (subvec any-dimension 12 15))

;; ## Problems of fixed dimension

(book/defined-functions "Problems of fixed dimension"
                        '[p/colville p/colville-bounds p/power-sum-4 p/power-sum-4-bounds p/forrester-2018 p/forrester-2018-bounds p/gramacy-lee-2012 p/gramacy-lee-2012-bounds])

;; The calls:
;;
;; * `(colville [x1 x2 x3 x4])` and `(power-sum-4 [x1 x2 x3 x4])` return the value at a point of four numbers,
;; * `(forrester-2018 [x])` returns the value at a sequence with one number,
;; * `(gramacy-lee-2012 x)` returns the value at the number `x`,
;; * `(colville-bounds)`, `(power-sum-4-bounds)`, `(forrester-2018-bounds)` and `(gramacy-lee-2012-bounds)` return the
;;   domains.

(book/parameters [{:name "`[x1 x2 x3 x4]`, `[x]`, `x`" :meaning "the point" :values "four numbers, a sequence with one number, a number"}])

(book/examples
 (p/colville [1.0 1.0 1.0 1.0])
 (p/colville-bounds)
 (p/power-sum-4 [1.0 2.0 2.0 3.0])
 (p/power-sum-4-bounds)
 (p/forrester-2018 [0.757249])
 (p/forrester-2018-bounds)
 (p/gramacy-lee-2012 0.548563)
 (p/gramacy-lee-2012-bounds))

(charts/arrange [(charts/functions (fn [x] (p/forrester-2018 [x])) {:domain [0.0 1.0] :points [[0.757249 (p/forrester-2018 [0.757249])]]
                                                                     :x "$x$" :y "$f(x)$" :title "forrester-2018 and its minimum"})
                 (charts/functions p/gramacy-lee-2012 {:domain [0.5 2.5] :points [[0.548563 (p/gramacy-lee-2012 0.548563)]]
                                                       :x "$x$" :y "$f(x)$" :title "gramacy-lee-2012 and its minimum"})]
                {:height 330})

;; ## Constructors

(book/defined-functions "Constructors"
                        '[p/->branin p/->langerman p/->langerman-general p/->michalewicz p/->perm-0db p/perm-0db-bounds p/->perm-db p/perm-db-bounds p/->power-sum p/power-sum-bounds])

;; A constructor takes the parameters of a problem and returns the function of the point. `branin`, `langerman`,
;; `michalewicz` and `power-sum-4` are made by them with the usual parameters.
;;
;; The calls:
;;
;; * `(->branin [a b c r s t])` returns the Branin function with these parameters,
;; * `(->langerman N m)` returns the Langerman function of Adorio in `N` dimensions with `m` centres,
;; * `(->langerman-general c A-rows)` returns the Langerman function with the weights `c` and the centres `A-rows`,
;; * `(->michalewicz m)` returns the Michalewicz function with the steepness `m`,
;; * `(->perm-0db beta)` and `(->perm-db beta)` return the two Perm functions,
;; * `(->power-sum b)` returns the Power sum function with the targets `b`,
;; * `(perm-0db-bounds N)`, `(perm-db-bounds N)` and `(power-sum-bounds N)` return the domains in `N` dimensions.

(book/parameters [{:name "`[a b c r s t]`" :meaning "the parameters of Branin's function" :values "six numbers; `branin` uses $1$, $5.1/(4\\pi^2)$, $5/\\pi$, $6$, $10$, $1/(8\\pi)$"}
                  {:name "`N`, `m`" :meaning "dimensions and centres of `->langerman`" :values "$1 \\le N \\le 10$, $1 \\le m \\le 30$"}
                  {:name "`c`, `A-rows`" :meaning "weights and centres" :values "sequences of equal length; each centre a point"}
                  {:name "`m` of `->michalewicz`" :meaning "the steepness" :values "a number, `michalewicz` uses 10"}
                  {:name "`beta`" :meaning "the parameter of the Perm functions" :values "a number"}
                  {:name "`b`" :meaning "the targets of the power sums" :values "a sequence of numbers, `power-sum-4` uses `[8 18 44 114]`"}])

(book/examples
 ((p/->branin [1.0 (/ 5.1 (* 4.0 m/PI m/PI)) (/ 5.0 m/PI) 6.0 10.0 (/ 1.0 (* 8.0 m/PI))]) [m/PI 2.275])
 ((p/->langerman 2 5) [2.0 3.0])
 ((p/->langerman-general [1.0 2.0] [[0.0 0.0] [1.0 1.0]]) [0.5 0.5])
 ((p/->michalewicz 5.0) [2.2 1.57])
 ((p/->perm-0db 10.0) [1.0 0.5 (/ 1.0 3.0)])
 (p/perm-0db-bounds 3)
 ((p/->perm-db 0.5) [1.0 2.0 3.0])
 (p/perm-db-bounds 3)
 ((p/->power-sum [8.0 18.0 44.0 114.0]) [1.0 2.0 2.0 3.0])
 (p/power-sum-bounds 4))

;; ## Gradients

(book/defined-functions "Gradients" '[p/rosenbrock-gradient p/himmelblau-gradient p/beale-gradient p/sphere-gradient])

;; Exact gradients for `:gradient` of `:lbfgsb` and `:conjugate-gradient` (see
;; [Gradients](optimization.local.html#gradients)).
;;
;; The calls:
;;
;; * `(rosenbrock-gradient v)` returns the gradient of `rosenbrock` at a point of any length, a vector,
;; * `(himmelblau-gradient [x1 x2])` and `(beale-gradient [x1 x2])` return the gradient, a vector of two numbers,
;; * `(sphere-gradient v)` returns the gradient in the form of `v` (a vector or an array).

(book/parameters [{:name "`v`, `[x1 x2]`" :meaning "the point" :values "a sequence of numbers (two for Himmelblau and Beale)"}])

(book/examples
 (p/rosenbrock-gradient [1.0 1.0])
 (p/rosenbrock-gradient [0.0 0.0 0.0])
 (p/himmelblau-gradient [3.0 2.0])
 (p/beale-gradient [3.0 0.5])
 (p/sphere-gradient [1.0 2.0]))

;; ## Use cases

;; #### A method checked against a known minimum
;;
;; 1. Take a problem and its domain.
;; 2. Minimize it.
;; 3. Compare the result with the minimum of the docstring.

;; Styblinski-Tang in five dimensions, minimum $-39.16617\,d$ at $x_i = -2.903534$:

(def styblinski-5 (opt/minimize :lbfgsb p/styblinski-tang {:bounds (p/styblinski-tang-bounds 5)}))

styblinski-5

(- (second styblinski-5) (* 5 (p/styblinski-tang [-2.903534])))

;; The middle of the box leads L-BFGS-B to the global minimum here; a start in another valley ends in a local one:

(opt/minimize :lbfgsb p/styblinski-tang {:bounds (p/styblinski-tang-bounds 5) :initial [3.0 3.0 3.0 3.0 3.0]})

;; ## Reference

(reference/reference)
