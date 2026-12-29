(ns fastmath.dev.clay.problems
  "Problems with known answers for the Comparison topics of the book: integrals, roots, densities.

  Closed forms are written here; [[check-truths]] compares them with the values of `clay/data/truths.edn`, computed at
  40 digits by `utils/fastmath/dev/generate_book_truths.py` (mpmath), where every closed form is also checked against a
  numerical quadrature or root search. Answers without a closed form come from that file ([[truth]]).

  Sources:

  - Genz families: A. Genz, Testing multidimensional integration routines, in Tools, Methods and Languages for
    Scientific and Engineering Computation (1984); list at https://www.sfu.ca/~ssurjano/integration.html
  - univariate integrals: D. H. Bailey, K. Jeyabalan, X. S. Li, A comparison of three high-precision quadrature
    schemes, Experimental Mathematics 14 (2005), and classical integrals with closed forms.
  - roots: G. E. Alefeld, F. A. Potra, Y. Shi, Algorithm 748: enclosing zeros of continuous functions, ACM TOMS 21
    (1995), Table 1, as transcribed in Roots.jl (MIT License, Copyright (c) 2013 John C. Travers).
  - the random walk integral: the GSL manual, Monte Carlo integration, examples.
  - densities: J. S. Marron, M. P. Wand, Exact mean integrated squared error, The Annals of Statistics 20(2) (1992),
    Table 1, normal mixtures #1-#15 (a subset)."
  (:require [clojure.edn :as edn]
            [fastmath.core :as m]
            [fastmath.complex :as cplx]
            [fastmath.random :as r]
            [fastmath.special :as special]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(def ^:private truths
  (delay (update-vals (edn/read-string (slurp "clay/data/truths.edn")) parse-double)))

(defn truth
  "The value of the problem `id` (a keyword of `clay/data/truths.edn`) as the nearest double."
  ^double [id]
  (or (@truths id) (throw (ex-info (str "No truth " id) {:id id}))))

;; Genz families on [0,1]^d

(def genz-families
  "The six Genz families in their usual order."
  [:oscillatory :product-peak :corner-peak :gaussian :continuous :discontinuous])

(def genz-parameters
  "Difficulty `a` and offset `u` of the Genz problems by dimension."
  {1 {:a [5.0] :u [0.3]}
   2 {:a [5.0 5.0] :u [0.3 0.6]}
   3 {:a [3.0 3.0 3.0] :u [0.3 0.6 0.45]}})

(defn- dot ^double [a x] (reduce m/+ 0.0 (map m/* a x)))

(defn- genz-f
  [family a u]
  (let [d (count a)
        u1 (double (first u))]
    (case family
      :oscillatory (fn ^double [x] (m/cos (m/+ (m/* m/TWO_PI u1) (dot a x))))
      :product-peak (fn ^double [x] (reduce m/* 1.0 (map (fn [^double ai ^double xi ^double ui]
                                                          (m// (m/+ (m// (m/sq ai)) (m/sq (m/- xi ui)))))
                                                        a x u)))
      :corner-peak (fn ^double [x] (m/pow (m/inc (dot a x)) (double (- (inc (long d))))))
      :gaussian (fn ^double [x] (m/exp (m/- (double (reduce m/+ 0.0 (map (fn [^double ai ^double xi ^double ui]
                                                                 (m/* (m/sq ai) (m/sq (m/- xi ui))))
                                                               a x u))))))
      :continuous (fn ^double [x] (m/exp (m/- (double (reduce m/+ 0.0 (map (fn [^double ai ^double xi ^double ui]
                                                                   (m/* ai (m/abs (m/- xi ui))))
                                                                 a x u))))))
      :discontinuous (fn ^double [x] (if (some true? (map (fn [^double xi ^double ui] (m/> xi ui)) (take 2 x) (take 2 u)))
                                       0.0
                                       (m/exp (dot a x)))))))

(defn- genz-closed-form
  ^double [family a u]
  (let [d (count a)]
    (case family
      :oscillatory (cplx/re (reduce cplx/mult
                                    (cplx/exp (cplx/complex 0.0 (m/* m/TWO_PI (double (first u)))))
                                    (map (fn [^double ai] (cplx/complex (m// (m/sin ai) ai) (m// (m/- 1.0 (m/cos ai)) ai))) a)))
      :product-peak (reduce m/* 1.0 (map (fn [^double ai ^double ui] (m/* ai (m/+ (m/atan (m/* ai (m/- 1.0 ui)))
                                                                                   (m/atan (m/* ai ui)))))
                                         a u))
      :corner-peak (m// (double (reduce m/+ 0.0 (for [v (range (bit-shift-left 1 d))
                                                      :let [bits (map (fn [k] (bit-and (bit-shift-right (long v) (long k)) 1)) (range d))]]
                                                  (m// (if (even? (reduce + bits)) 1.0 -1.0) (m/inc (dot a bits))))))
                        (m/* (m/factorial d) (double (reduce m/* 1.0 a))))
      :gaussian (reduce m/* 1.0 (map (fn [^double ai ^double ui] (m/* (m// m/SQRTPI (m/* 2.0 ai))
                                                                      (m/+ (special/erf (m/* ai (m/- 1.0 ui)))
                                                                           (special/erf (m/* ai ui)))))
                                     a u))
      :continuous (reduce m/* 1.0 (map (fn [^double ai ^double ui] (m// (m/- 2.0 (m/exp (m/* (- ai) ui))
                                                                             (m/exp (m/* (- ai) (m/- 1.0 ui))))
                                                                        ai))
                                       a u))
      :discontinuous (reduce m/* 1.0 (map-indexed (fn [k [^double ai ^double ui]]
                                                    (m// (m/dec (m/exp (m/* ai (if (< (long k) 2) ui 1.0)))) ai))
                                                  (map vector a u))))))

(defn genz
  "The Genz problem of `family` (one of [[genz-families]]) in dimension `d` (1, 2 or 3, parameters
  [[genz-parameters]]): `{:id :label :f :lower :upper :truth}`; `:f` takes a double in 1D, a sequence of `d` numbers
  otherwise."
  [family d]
  (let [{:keys [a u]} (genz-parameters d)
        f (genz-f family a u)]
    {:id (keyword (str "genz-" (name family) "-" d "d"))
     :label (name family)
     :f (if (== 1 (long d)) (fn ^double [^double x] (f [x])) f)
     :lower (if (== 1 (long d)) 0.0 (vec (repeat d 0.0)))
     :upper (if (== 1 (long d)) 1.0 (vec (repeat d 1.0)))
     :truth (genz-closed-form family a u)}))

;; univariate integrals

(def integrals-1d
  "Univariate integrals with closed forms, `{:id :label :f :lower :upper :truth :kind :display}`; `:label` - the
  integral in LaTeX, `:kind` - `:smooth`, `:endpoint` (a singularity or a singular derivative at an end), `:infinite`
  or `:oscillatory`, `:display` - the interval of a plot of the integrand (finite, inside the singular ends)."
  [{:id :t-log1p :display [0.0 1.0] :label "$\\int_0^1 t\\log(1+t)\\,dt = \\frac{1}{4}$" :kind :smooth
    :f (fn ^double [^double t] (m/* t (m/log1p t))) :lower 0.0 :upper 1.0 :truth 0.25}
   {:id :t2-atan :display [0.0 1.0] :label "$\\int_0^1 t^2\\arctan t\\,dt = \\frac{\\pi - 2 + 2\\log 2}{12}$" :kind :smooth
    :f (fn ^double [^double t] (m/* t t (m/atan t))) :lower 0.0 :upper 1.0
    :truth (m// (m/+ (m/- m/PI 2.0) (m/* 2.0 m/LN2)) 12.0)}
   {:id :exp-cos :display [0.0 1.5707963] :label "$\\int_0^{\\pi/2} e^t\\cos t\\,dt = \\frac{e^{\\pi/2} - 1}{2}$" :kind :smooth
    :f (fn ^double [^double t] (m/* (m/exp t) (m/cos t))) :lower 0.0 :upper m/HALF_PI
    :truth (m// (m/dec (m/exp m/HALF_PI)) 2.0)}
   {:id :atan-sqrt :display [0.0 1.0] :label "$\\int_0^1 \\frac{\\arctan\\sqrt{2+t^2}}{(1+t^2)\\sqrt{2+t^2}}\\,dt = \\frac{5\\pi^2}{96}$"
    :kind :smooth :lower 0.0 :upper 1.0
    :f (fn ^double [^double t] (let [s (m/sqrt (m/+ 2.0 (m/* t t)))] (m// (m/atan s) (m/* (m/inc (m/* t t)) s))))
    :truth (m// (m/* 5.0 m/PI m/PI) 96.0)}
   {:id :sqrt-log :display [0.001 1.0] :label "$\\int_0^1 \\sqrt{t}\\log t\\,dt = -\\frac{4}{9}$" :kind :endpoint
    :f (fn ^double [^double t] (m/* (m/sqrt t) (m/log t))) :lower 0.0 :upper 1.0 :truth (m// -4.0 9.0)}
   {:id :quarter-circle :display [0.0 1.0] :label "$\\int_0^1 \\sqrt{1-t^2}\\,dt = \\frac{\\pi}{4}$" :kind :endpoint
    :f (fn ^double [^double t] (m/sqrt (m/- 1.0 (m/* t t)))) :lower 0.0 :upper 1.0 :truth m/QUARTER_PI}
   {:id :sqrt-ratio :display [0.0 0.999] :label "$\\int_0^1 \\frac{\\sqrt{t}}{\\sqrt{1-t^2}}\\,dt = \\frac{2\\sqrt{\\pi}\\,\\Gamma(3/4)}{\\Gamma(1/4)}$"
    :kind :endpoint :lower 0.0 :upper 1.0
    :f (fn ^double [^double t] (m// (m/sqrt t) (m/sqrt (m/- 1.0 (m/* t t)))))
    :truth (m// (m/* 2.0 m/SQRTPI (special/gamma 0.75)) (special/gamma 0.25))}
   {:id :log-squared :display [0.001 1.0] :label "$\\int_0^1 \\log^2 t\\,dt = 2$" :kind :endpoint
    :f (fn ^double [^double t] (m/sq (m/log t))) :lower 0.0 :upper 1.0 :truth 2.0}
   {:id :log-cos :display [0.0 1.57] :label "$\\int_0^{\\pi/2} \\log\\cos t\\,dt = -\\frac{\\pi\\log 2}{2}$" :kind :endpoint
    :f (fn ^double [^double t] (m/log (m/cos t))) :lower 0.0 :upper m/HALF_PI :truth (m// (m/* (- m/PI) m/LN2) 2.0)}
   {:id :sqrt-tan :display [0.0 1.5] :label "$\\int_0^{\\pi/2} \\sqrt{\\tan t}\\,dt = \\frac{\\pi\\sqrt{2}}{2}$" :kind :endpoint
    :f (fn ^double [^double t] (m/sqrt (m/tan t))) :lower 0.0 :upper m/HALF_PI :truth (m// (m/* m/PI m/SQRT2) 2.0)}
   {:id :log1m-over-x :display [0.001 0.999] :label "$\\int_0^1 \\frac{\\log(1-x)}{x}\\,dx = -\\frac{\\pi^2}{6}$" :kind :endpoint
    :f (fn ^double [^double x] (m// (m/log1p (- x)) x)) :lower 0.0 :upper 1.0 :truth (m// (m/* m/PI m/PI) -6.0)}
   {:id :lorentz :display [0.0 10.0] :label "$\\int_0^\\infty \\frac{dt}{1+t^2} = \\frac{\\pi}{2}$" :kind :infinite
    :f (fn ^double [^double t] (m// (m/inc (m/* t t)))) :lower 0.0 :upper ##Inf :truth m/HALF_PI}
   {:id :exp-over-sqrt :display [0.001 5.0] :label "$\\int_0^\\infty \\frac{e^{-t}}{\\sqrt{t}}\\,dt = \\sqrt{\\pi}$" :kind :infinite
    :f (fn ^double [^double t] (m// (m/exp (- t)) (m/sqrt t))) :lower 0.0 :upper ##Inf :truth m/SQRTPI}
   {:id :half-gaussian :display [0.0 5.0] :label "$\\int_0^\\infty e^{-t^2/2}\\,dt = \\sqrt{\\pi/2}$" :kind :infinite
    :f (fn ^double [^double t] (m/exp (m/* -0.5 t t))) :lower 0.0 :upper ##Inf :truth (m/sqrt m/HALF_PI)}
   {:id :damped-cos :display [0.0 8.0] :label "$\\int_0^\\infty e^{-t}\\cos t\\,dt = \\frac{1}{2}$" :kind :infinite
    :f (fn ^double [^double t] (m/* (m/exp (- t)) (m/cos t))) :lower 0.0 :upper ##Inf :truth 0.5}
   {:id :exp-difference :display [0.001 5.0] :label "$\\int_0^\\infty \\frac{e^{-x^2} - e^{-x}}{x}\\,dx = \\frac{\\gamma}{2}$" :kind :infinite
    :f (fn ^double [^double x] (m// (m/- (m/exp (- (m/* x x))) (m/exp (- x))) x)) :lower 0.0 :upper ##Inf
    :truth (m// m/GAMMA 2.0)}
   {:id :cos-200 :display [0.0 1.0] :label "$\\int_0^1 \\cos 200x\\,dx = \\frac{\\sin 200}{200}$" :kind :oscillatory
    :f (fn ^double [^double x] (m/cos (m/* 200.0 x))) :lower 0.0 :upper 1.0 :truth (m// (m/sin 200.0) 200.0)}
   {:id :runge :display [-1.0 1.0] :label "$\\int_{-1}^1 \\frac{dx}{1+25x^2} = \\frac{2\\arctan 5}{5}$" :kind :smooth
    :f (fn ^double [^double x] (m// (m/inc (m/* 25.0 x x)))) :lower -1.0 :upper 1.0 :truth (m// (m/* 2.0 (m/atan 5.0)) 5.0)}])

;; multivariate integrals

(def exp-norm-1d
  "$\\int_{-1}^3 e^{-x^2}\\,dx = \\frac{\\sqrt{\\pi}}{2}(\\operatorname{erf} 1 + \\operatorname{erf} 3)$, the factor of
  the integral of $e^{-\\|v\\|^2}$ over $[-1,3]^n$."
  (m/* (m// m/SQRTPI 2.0) (m/+ (special/erf 1.0) (special/erf 3.0))))

(defn exp-norm
  "$e^{-\\|v\\|^2}$ for a sequence `v`."
  ^double [v]
  (m/exp (m/- (double (reduce m/+ 0.0 (map m/sq v))))))

(defn gsl-walk
  "The integrand of the random walk integral of the GSL manual over $[0,\\pi]^3$:
  $\\frac{1}{\\pi^3}\\frac{1}{1 - \\cos x\\cos y\\cos z}$, the integral $\\Gamma(1/4)^4/(4\\pi^3)$."
  ^double [[^double x ^double y ^double z]]
  (m// (m/* m/PI m/PI m/PI (m/- 1.0 (m/* (m/cos x) (m/cos y) (m/cos z))))))

(def gsl-walk-truth
  "$\\Gamma(1/4)^4/(4\\pi^3)$."
  (m// (m/pow (special/gamma 0.25) 4.0) (m/* 4.0 m/PI m/PI m/PI)))

(defn crescent-2d
  "A crescent-shaped test function, $e^{-2(\\cos y - x^2/2)^2 - \\cos(x+1)}$; its integral over $[-\\pi,\\pi]^2$ is
  `(truth :crescent-2d)` (no closed form)."
  ^double [[^double x ^double y]]
  (m/exp (m/- (m/* -2.0 (m/sq (m/- (m/cos y) (m// (m/sq x) 2.0)))) (m/cos (m/inc x)))))

;; roots

(defn- aps-2 [^double x]
  (m/* -2.0 (double (reduce m/+ 0.0 (map (fn [^long i] (m// (m/sq (double (- (* 2 i) 5))) (m/cb (m/- x (double (* i i))))))
                                         (range 1 21))))))

(def roots
  "Root problems of the Alefeld-Potra-Shi set, `{:id :label :f :bracket :root}`; `:label` - the function in LaTeX."
  (vec
   (concat
    [{:id :aps-1 :label "$\\sin x - x/2$" :f (fn ^double [^double x] (m/- (m/sin x) (m// x 2.0)))
      :bracket [m/HALF_PI m/PI] :root (truth :aps-1)}]
    (for [n [1 5 10] :let [n (long n)]]
      {:id (keyword (str "aps-2-" n)) :label (str "$-2\\sum_{i=1}^{20}\\frac{(2i-5)^2}{(x-i^2)^3}$, $n=" n "$") :f aps-2
       :bracket [(m/+ (* n n) 1.0e-9) (m/- (* (inc n) (inc n)) 1.0e-9)] :root (truth (keyword (str "aps-2-" n)))})
    [{:id :aps-3 :label "$-40x e^{-x}$" :f (fn ^double [^double x] (m/* -40.0 x (m/exp (- x)))) :bracket [-9.0 31.0] :root 0.0}]
    (for [[a n bracket] [[0.2 4 [0.0 5.0]] [1.0 12 [0.0 5.0]] [1.0 8 [-0.95 4.05]]] :let [a (double a) n (long n)]]
      {:id (keyword (str "aps-4-" n)) :label (str "$x^{" n "} - " a "$")
       :f (fn ^double [^double x] (m/- (m/pow x (double n)) (double a))) :bracket bracket
       :root (m/pow a (m// 1.0 n))})
    [{:id :aps-5 :label "$\\sin x - 1/2$" :f (fn ^double [^double x] (m/- (m/sin x) 0.5)) :bracket [0.0 1.5] :root (m// m/PI 6.0)}]
    (for [n [1 20 100] :let [n (long n)]]
      {:id (keyword (str "aps-6-" n)) :label (str "$2xe^{-" n "} - 2e^{-" n "x} + 1$")
       :f (fn ^double [^double x] (m/inc (m/- (m/* 2.0 x (m/exp (- n))) (m/* 2.0 (m/exp (m/* (- n) x))))))
       :bracket [0.0 1.0] :root (truth (keyword (str "aps-6-" n)))})
    (for [n [5 20] :let [n (long n)]]
      {:id (keyword (str "aps-7-" n)) :label (str "$(1+(1-" n ")^2)x - (1-" n "x)^2$")
       :f (fn ^double [^double x] (m/- (m/* (m/inc (m/sq (m/- 1.0 n))) x) (m/sq (m/- 1.0 (m/* n x)))))
       :bracket [0.0 1.0]
       :root (let [b (m/+ (m/inc (* 2.0 n)) (m/sq (m/- 1.0 n)))]
               (m// (m/- b (m/sqrt (m/- (m/sq b) (m/* 4.0 n n)))) (m/* 2.0 n n)))})
    (for [n [2 20] :let [n (long n)]]
      {:id (keyword (str "aps-8-" n)) :label (str "$x^2 - (1-x)^{" n "}$")
       :f (fn ^double [^double x] (m/- (m/sq x) (m/pow (m/- 1.0 x) (double n)))) :bracket [0.0 1.0]
       :root (truth (keyword (str "aps-8-" n)))})
    (for [n [1 20] :let [n (long n)]]
      {:id (keyword (str "aps-9-" n)) :label (str "$(1+(1-" n ")^4)x - (1-" n "x)^4$")
       :f (fn ^double [^double x] (m/- (m/* (m/inc (m/pow (m/- 1.0 n) 4.0)) x) (m/pow (m/- 1.0 (m/* n x)) 4.0)))
       :bracket [0.0 1.0] :root (truth (keyword (str "aps-9-" n)))})
    (for [n [1 20] :let [n (long n)]]
      {:id (keyword (str "aps-10-" n)) :label (str "$e^{-" n "x}(x-1) + x^{" n "}$")
       :f (fn ^double [^double x] (m/+ (m/* (m/exp (m/* (- n) x)) (m/dec x)) (m/pow x (double n))))
       :bracket [0.0 1.0] :root (truth (keyword (str "aps-10-" n)))})
    (for [n [2 20] :let [n (long n)]]
      {:id (keyword (str "aps-11-" n)) :label (str "$\\frac{" n "x - 1}{" (dec n) "x}$")
       :f (fn ^double [^double x] (m// (m/dec (m/* n x)) (m/* (dec n) x))) :bracket [0.01 1.0] :root (m// 1.0 n)})
    (for [n [2 33] :let [n (long n)]]
      {:id (keyword (str "aps-12-" n)) :label (str "$x^{1/" n "} - " n "^{1/" n "}$")
       :f (fn ^double [^double x] (m/- (m/pow x (m// 1.0 n)) (m/pow n (m// 1.0 n)))) :bracket [1.0 100.0] :root (double n)})
    [{:id :aps-13 :label "$x e^{-1/x^2}$" :f (fn ^double [^double x] (if (zero? x) 0.0 (m// x (m/exp (m// (m/* x x))))))
      :bracket [-1.0 4.0] :root 0.0}]
    (for [n [1 40] :let [n (long n)]]
      {:id (keyword (str "aps-14-" n)) :label (str "$\\frac{" n "}{20}(x/1.5 + \\sin x - 1)$ for $x \\ge 0$, $-\\frac{" n "}{20}$ otherwise")
       :f (fn ^double [^double x] (if (m/>= x 0.0) (m/* (m// n 20.0) (m/dec (m/+ (m// x 1.5) (m/sin x)))) (m// (- n) 20.0)))
       :bracket [-1.0e4 m/HALF_PI] :root (truth :aps-14)})
    (for [n [20 1000] :let [n (long n)]]
      {:id (keyword (str "aps-15-" n)) :label (str "a step to $e^{500(" n "+1)x} - 1.859$ near 0")
       :f (fn ^double [^double x] (cond (m/> x (m// 2.0e-3 (inc n))) (m/- m/E 1.859)
                                        (m/< x 0.0) -0.859
                                        :else (m/- (m/exp (m/* 500.0 (inc n) x)) 1.859)))
       :bracket [-1.0e4 1.0e-4] :root (m// (m/log 1.859) (m/* 500.0 (inc n)))}))))

;; checks

(declare marron-wand-ids marron-wand-pdf)

(def marron-wand-check-points
  "The points where `utils/fastmath/dev/generate_book_truths.py` evaluates the Marron-Wand densities (truths
  `:mw-<id>-<i>`), the same list as `MW_POINTS` there."
  [-2.5 -1.5 -1.0 -0.5 -0.25 0.0 0.25 0.5 1.0 1.5 2.5])

(defn check-truths
  "The closed forms of this namespace against `clay/data/truths.edn`: rows `[id closed mpmath relative-difference]`
  whose difference exceeds 1e-14 (none when all agree). The Marron-Wand densities are compared at
  [[marron-wand-check-points]] with an independent transcription of the paper in the mpmath script."
  []
  (let [pairs (concat
               (for [id marron-wand-ids
                     [i x] (map-indexed vector marron-wand-check-points)]
                 [(keyword (str "mw-" (name id) "-" i)) ((marron-wand-pdf id) x)]) (for [d [1 2 3] family genz-families :let [{:keys [id truth]} (genz family d)]] [id truth])
                      (map (juxt :id :truth) integrals-1d)
                      [[:exp-norm-1d exp-norm-1d] [:exp-norm-2d (m/sq exp-norm-1d)] [:exp-norm-16d (m/pow exp-norm-1d 16.0)]
                       [:gsl-walk gsl-walk-truth] [:ball-volume (m/* (m// 4.0 3.0) m/PI)]]
                      (for [n [5 20] :let [id (keyword (str "aps-7-" n))]] [id (:root (first (filter #(= id (:id %)) roots)))]))]
    (vec (for [[id closed] pairs
               :let [t (truth id) diff (m// (m/abs (m/- (double closed) t)) (m/max 1.0e-300 (m/abs t)))]
               :when (m/> diff 1.0e-14)]
           [id closed t diff]))))

;; Marron-Wand normal mixtures

(def ^:private marron-wand-components
  "Components `[weight mu sd]` of the Marron-Wand densities."
  {:gaussian [[1.0 0.0 1.0]]
   :skewed [[0.2 0.0 1.0] [0.2 0.5 (m// 2.0 3.0)] [0.6 (m// 13.0 12.0) (m// 5.0 9.0)]]
   :strongly-skewed (vec (for [l (range 8) :let [l (long l)]]
                           [0.125 (m/* 3.0 (m/dec (m/pow (m// 2.0 3.0) l))) (m/pow (m// 2.0 3.0) l)]))
   :kurtotic [[(m// 2.0 3.0) 0.0 1.0] [(m// 1.0 3.0) 0.0 0.1]]
   :bimodal [[0.5 -1.0 (m// 2.0 3.0)] [0.5 1.0 (m// 2.0 3.0)]]
   :asymmetric-bimodal [[0.75 0.0 1.0] [0.25 1.5 (m// 1.0 3.0)]]
   :claw (vec (cons [0.5 0.0 1.0] (for [l (range 5) :let [l (long l)]] [0.1 (m/dec (m/* 0.5 l)) 0.1])))})

(def marron-wand-ids
  "The Marron-Wand densities of the book in the order of the paper: #1, #2, #3, #4, #6, #8, #10."
  [:gaussian :skewed :strongly-skewed :kurtotic :bimodal :asymmetric-bimodal :claw])

(def marron-wand-labels
  {:gaussian "#1 gaussian" :skewed "#2 skewed" :strongly-skewed "#3 strongly skewed" :kurtotic "#4 kurtotic"
   :bimodal "#6 bimodal" :asymmetric-bimodal "#8 asymmetric bimodal" :claw "#10 claw"})

(defn marron-wand
  "The Marron-Wand density `id` (see [[marron-wand-ids]]) as a `fastmath.random` mixture of normal distributions; the
  random generators are seeded with `seed` (default 1), so samples are reproducible."
  ([id] (marron-wand id 1))
  ([id seed]
   (let [cs (or (marron-wand-components id) (throw (ex-info (str "No Marron-Wand density " id) {:id id})))
         rng (r/rng :mersenne seed)]
     (r/distribution :mixture {:distrs (mapv (fn [[_ mu sd]] (r/distribution :normal {:mu mu :sd sd :rng rng})) cs)
                               :weights (mapv first cs)
                               :rng rng}))))

(defn marron-wand-pdf
  "The density function of the Marron-Wand density `id`, the closed form sum of the normal densities."
  [id]
  (let [cs (marron-wand-components id)]
    (fn ^double [^double x]
      (reduce (fn [^double acc [w mu sd]]
                (let [z (m// (m/- x (double mu)) (double sd))]
                  (m/+ acc (m// (m/* (double w) (m/exp (m/* -0.5 z z))) (m/* (double sd) m/SQRT2PI)))))
              0.0 cs))))

(defn marron-wand-sample
  "`n` points drawn from the Marron-Wand density `id` with the generator seeded by `seed`."
  [id ^long n seed]
  (vec (r/->seq (marron-wand id seed) n)))
