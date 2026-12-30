(ns fastmath.efloat-test
  "EFloat soundness and tightness against exact images in mpmath (`utils/fastmath/dev/generate_efloat_reference.py`),
  the audit reproducers and the API contracts."
  (:require [clojure.test :refer [deftest is testing]]
            [clojure.edn :as edn]
            [fastmath.core :as m]
            [fastmath.efloat :as e]))

(def ^:private reference (edn/read-string (slurp "test/resources/efloat/efloat_reference.edn")))

(defn- ef
  "Input interval `[l, h]` with its midpoint as the value."
  [l h]
  (let [l (double l) h (double h)]
    (e/efloat (m/+ (m/* 0.5 l) (m/* 0.5 h)) l h)))

(defn- excess-ulps
  "Width above the exact image, in ulps of the largest exact bound."
  ^double [res ^double tlo ^double thi]
  (let [scale (m/ulp (m/max (m/abs tlo) (m/abs thi)))]
    (m// (m/- (e/width res) (m/- thi tlo)) scale)))

(defn- defect
  "Nil when `res` encloses `[tlo, thi]`, contains its value and is at most `k` ulps wider; otherwise a description."
  [res tlo thi ^double k]
  (let [tlo (double tlo) thi (double thi)
        low (e/lower-bound res) high (e/upper-bound res) v (e/->double res)]
    (cond
      (m/nan? thi) (when-not (m/nan? high) [:expected-nan res])
      (not (and (m/<= low tlo) (m/>= high thi))) [:unsound res tlo thi]
      (and (m/valid-double? v) (not (e/in-range? res v))) [:value-outside res]
      (and (m/valid-double? tlo) (m/valid-double? thi) (m/> (excess-ulps res tlo thi) k))
      [:too-wide (excess-ulps res tlo thi) res tlo thi])))

(defn- defects
  "Defects of `op` over `rows`: `inputs` picks the operands from a row, `[tlo thi]` sit at `offset`."
  [rows op inputs offset k]
  (keep (fn [row]
          (let [offset (long offset)
                d (defect (apply op (inputs row)) (row offset) (row (m/inc offset)) k)]
            (when d (conj d row))))
        rows))

(defn- interval-at [row ^long i] (ef (row i) (row (m/inc i))))

;; single operations: 4 ulps (1 outward per bound plus the rounding of the bounds), products: 6 ulps
;; (2 outward per bound plus the error of the fma based difference of products)

(deftest binary-reference-test
  (let [rows (:binary reference)
        xy (fn [r] [(interval-at r 0) (interval-at r 2)])
        xf (fn [r] [(interval-at r 0) (r 2)])]
    (is (= 4000 (count rows)))
    (doseq [[nm op inputs offset] [["add" e/add xy 4] ["sub" e/sub xy 6] ["mul" e/mul xy 8] ["div" e/div xy 10]
                                   ["addf" e/addf xf 12] ["subf" e/subf xf 14] ["mulf" e/mulf xf 16]
                                   ["divf" e/divf xf 18]]]
      (testing nm (is (empty? (take 3 (defects rows op inputs offset 4.0))))))))

(deftest unary-reference-test
  (let [rows (:unary reference)
        x (fn [r] [(interval-at r 0)])]
    (doseq [[nm op offset] [["sq" e/sq 2] ["sqrt" e/sqrt 4] ["abs" e/abs 6] ["neg" e/neg 8]]]
      (testing nm (is (empty? (take 3 (defects rows op x offset 4.0))))))))

;; functions of java.lang.Math: bounds moved 2 ulps outward (3 for sinh, cosh, tanh) after an error of at most
;; 1 (2.5) ulps, so up to 6 (8) ulps wider (observed 4, 8); inverse hyperbolic functions: EFloat expressions of
;; 5-7 operations, 16 ulps (observed 12)

(deftest functions-reference-test
  (let [x (fn [r] [(interval-at r 0)])]
    (doseq [[nm op section offset k] [["sin" e/sin :trig 2 6.0] ["cos" e/cos :trig 4 6.0] ["tan" e/tan :trig 6 6.0]
                                      ["acos" e/acos :unit 2 6.0] ["asin" e/asin :unit 4 6.0] ["atanh" e/atanh :unit 6 16.0]
                                      ["exp" e/exp :expo 2 6.0] ["expm1" e/expm1 :expo 4 6.0]
                                      ["sinh" e/sinh :expo 6 8.0] ["cosh" e/cosh :expo 8 8.0] ["tanh" e/tanh :expo 10 8.0]
                                      ["asinh" e/asinh :expo 12 16.0] ["cbrt" e/cbrt :expo 14 6.0] ["atan" e/atan :expo 16 6.0]
                                      ["log" e/log :loga 2 6.0] ["log1p" e/log1p :loga 4 6.0] ["acosh" e/acosh :loga 6 16.0]]]
      (testing nm (is (empty? (take 3 (defects (reference section) op x offset k))))))
    (testing "fpow" (is (empty? (take 3 (defects (:fpow reference) e/fpow (fn [r] [(interval-at r 0) (long (r 2))]) 3 6.0)))))
    (testing "pow" (is (empty? (take 3 (defects (:pow reference) e/pow (fn [r] [(interval-at r 0) (interval-at r 2)]) 4 6.0)))))
    (testing "hypot" (is (empty? (take 3 (defects (:hypot reference) e/hypot (fn [r] [(interval-at r 0) (interval-at r 2)]) 4 6.0)))))))

(deftest products-reference-test
  (let [rows (:products reference)
        abc (fn [r] [(interval-at r 0) (interval-at r 2) (interval-at r 4)])
        abcd (fn [r] [(interval-at r 0) (interval-at r 2) (interval-at r 4) (interval-at r 6)])]
    (testing "fma" (is (empty? (take 3 (defects rows e/fma abc 8 4.0)))))
    (testing "difference-of-products" (is (empty? (take 3 (defects rows e/difference-of-products abcd 10 6.0)))))
    (testing "sum-of-products" (is (empty? (take 3 (defects rows e/sum-of-products abcd 12 6.0)))))))

(deftest quadratic-reference-test
  (doseq [[a b c sign t1 t2 :as row] (:quadratic reference)
          :let [res (e/quadratic (e/efloat a) (e/efloat b) (e/efloat c))]]
    (if (m/neg? (double sign))
      (is (nil? res) (str row))
      (when res ;; nil is allowed when the discriminant cannot be told from zero
        (is (and (e/in-range? (:a res) t1) (e/in-range? (:b res) t2)) (str row)))))
  (testing "a clear positive discriminant gives roots"
    (is (every? some? (for [[a b c sign] (:quadratic reference)
                            :let [a (double a) b (double b) c (double c)]
                            :when (and (m/pos? (double sign)) (m/> (m/* b b) (m/* 4.1 (m/abs (m/* a c)))))]
                        (e/quadratic (e/efloat a) (e/efloat b) (e/efloat c)))))))

(deftest audit-reproducers-test
  (testing "sub: low1 - high2, high1 - low2"
    (let [r (e/sub (e/efloat 1.0 0.0 2.0) (e/efloat 1.0 0.0 2.0))]
      (is (and (m/<= (e/lower-bound r) -2.0) (m/>= (e/upper-bound r) 2.0)))))
  (testing "difference-of-products: every corner, ties of a = b straddling zero"
    (let [r (e/difference-of-products (e/efloat -1.0 -2.0 -1.0) (e/efloat 1.0 1.0 3.0) (e/efloat 0.0) (e/efloat 0.0))]
      (is (and (m/<= (e/lower-bound r) -6.0) (m/>= (e/upper-bound r) -1.0))))
    (let [x (e/efloat 0.5 -1.0 2.0)
          r (e/difference-of-products x x (e/efloat 0.0) (e/efloat 0.0))]
      (is (and (m/<= (e/lower-bound r) -2.0) (m/>= (e/upper-bound r) 4.0)))))
  (testing "difference-of-products: rounded products tie, exact ones differ"
    ;; 1.5 * y and next(1.5) * y round to the same double; the smaller exact product is the second one
    (let [y -1.4029999999999998
          a (e/efloat 1.5 1.5 (m/next-double 1.5))
          c (e/efloat (m/* 1.5 y))
          exact-low (m/difference-of-products (m/next-double 1.5) y (m/* 1.5 y) 1.0)]
      (is (= (m/* 1.5 y) (m/* (m/next-double 1.5) y)))
      (is (m/<= (e/lower-bound (e/difference-of-products a (e/efloat y) c (e/efloat 1.0))) exact-low))))
  (testing "quadratic: a possibly negative discriminant gives nil"
    (is (nil? (e/quadratic (e/efloat 1.0) (e/efloat 0.0 -0.1 0.1) (e/efloat 0.001)))))
  (testing "sin and cos: ends swapped, both extrema"
    (let [r (e/sin (e/efloat 2.5 2.0 3.0))]
      (is (and (e/in-range? r (m/sin 2.0)) (e/in-range? r (m/sin 3.0)) (e/in-range? r (e/->double r)))))
    (let [r (e/cos (e/efloat 0.75 0.5 1.0))]
      (is (and (e/in-range? r (m/cos 0.5)) (e/in-range? r (m/cos 1.0)))))
    (let [r (e/sin (e/efloat 3.0 1.0 5.0))]
      (is (and (= -1.0 (e/lower-bound r)) (= 1.0 (e/upper-bound r))))))
  (testing "sin and cos outside [0, 2π]"
    (is (= 1.0 (e/upper-bound (e/sin (e/efloat 7.5 7.0 8.0)))))
    (is (= -1.0 (e/lower-bound (e/cos (e/efloat -3.0 -3.5 -2.5)))))
    (let [r (e/sin (e/efloat -1.0))]
      (is (m/<= (e/width r) (m/* 4.0 (m/ulp 0.8414709848078965))))))
  (testing "div keeps v1 / v2"
    (is (= 2.0 (e/->double (e/div (e/efloat 1.0) (e/efloat 0.5 -0.5 2.0))))))
  (testing "max of upper bounds"
    (is (= 6.0 (e/upper-bound (e/max (e/efloat 1.0 0.0 2.0) (e/efloat 5.0 4.0 6.0)))))))

(deftest contracts-test
  (testing "efloat"
    (is (= (e/efloat 1.0 0.0 2.0) (e/efloat 1.0 2.0 0.0)))
    (is (= (e/efloat 1.0 0.5) (e/efloat 1.0 -0.5)))
    (is (e/equals? (e/efloat 3.0) 3.0))
    (is (e/equals? (e/efloat 3.0 0.0) 3.0))
    (let [r (e/efloat 1.0 0.25)]
      (is (and (m/< (e/lower-bound r) 0.75) (m/> (e/upper-bound r) 1.25)))))
  (testing "accessors"
    (let [r (e/efloat 1.0 0.0 4.0)]
      (is (= [1.0 0.0 4.0 2.0 4.0] [(e/->double r) (e/lower-bound r) (e/upper-bound r) (e/mid-point r) (e/width r)]))
      (is (= (m/next-double 3.0) (e/absolute-error r)))
      (is (= (m/next-double 3.0) (e/relative-error r)))
      (is (e/in-range? r 0.0))
      (is (not (e/in-range? r 4.5)))))
  (testing "mid-point does not overflow"
    (is (m/valid-double? (e/mid-point (e/efloat 1.7e308 1.7e308 1.75e308)))))
  (testing "relative-error at zero"
    (is (= ##Inf (e/relative-error (e/efloat 0.0 1.0))))
    (is (m/nan? (e/relative-error (e/efloat 0.0)))))
  (testing "min and max return EFloat"
    (let [x (e/efloat 1.0 0.0 2.0) y (e/efloat 1.5 1.0 3.0)]
      (is (= (e/efloat 1.0 0.0 2.0) (e/min x y)))
      (is (= (e/efloat 1.5 1.0 3.0) (e/max x y)))))
  (testing "sqrt clamps at zero"
    (is (= 0.0 (e/lower-bound (e/sqrt (e/efloat 0.0)))))
    (is (= 0.0 (e/lower-bound (e/sqrt (e/efloat 0.5 -1.0 1.0)))))
    (is (m/nan? (e/upper-bound (e/sqrt (e/efloat -2.0 -3.0 -1.0))))))
  (testing "division by an interval containing zero"
    (is (= [##-Inf ##Inf] ((juxt e/lower-bound e/upper-bound) (e/div (e/efloat 1.0) (e/efloat 0.0 0.0 1.0)))))
    (is (= [##-Inf ##Inf] ((juxt e/lower-bound e/upper-bound) (e/divf (e/efloat 1.0) 0.0)))))
  (testing "sin and cos: wide and unbounded"
    (is (= [-1.0 1.0] ((juxt e/lower-bound e/upper-bound) (e/sin (e/efloat 0.0 0.0 7.0)))))
    (is (= [-1.0 1.0] ((juxt e/lower-bound e/upper-bound) (e/cos (e/efloat 0.0 0.0 ##Inf)))))
    (is (m/nan? (e/lower-bound (e/sin (e/efloat ##NaN))))))
  (testing "neg is exact, sq is tighter than mul"
    (let [x (e/efloat 0.5 -1.0 2.0)]
      (is (= x (e/neg (e/neg x))))
      (is (= 0.0 (e/lower-bound (e/sq x))))
      (is (m/< (e/lower-bound (e/mul x x)) -1.0))))
  (testing "floor and ceil of the bounds"
    (is (= [1.0 3.0] ((juxt e/floor e/ceil) (e/efloat 2.0 1.5 2.5)))))
  (testing "quadratic"
    (let [{:keys [a b]} (e/quadratic (e/efloat 1.0) (e/efloat -3.0) (e/efloat 2.0))]
      (is (and (e/in-range? a 1.0) (e/in-range? b 2.0))))
    (is (nil? (e/quadratic (e/efloat 1.0) (e/efloat 0.0) (e/efloat 1.0))))))

(deftest functions-contracts-test
  (let [bounds (juxt e/lower-bound e/upper-bound)]
    (testing "fpow"
      (is (= [1.0 1.0] (bounds (e/fpow (e/efloat 0.5 -1.0 2.0) 0))))
      (is (= 0.0 (e/lower-bound (e/fpow (e/efloat 0.5 -1.0 2.0) 2))))
      (is (= [##-Inf ##Inf] (bounds (e/fpow (e/efloat 0.5 -1.0 2.0) -3))))
      (is (= ##Inf (e/upper-bound (e/fpow (e/efloat 0.5 -1.0 2.0) -2))))
      (is (e/in-range? (e/fpow (e/efloat -2.0) 3) -8.0))
      (testing "odd exponent above 2^53 keeps the sign"
        (let [n (inc (bit-shift-left 1 53))]
          (is (= -1.0 (e/->double (e/fpow (e/efloat -1.0) n))))
          (is (e/in-range? (e/fpow (e/efloat -1.0) n) -1.0))
          (is (m/neg? (e/upper-bound (e/fpow (e/efloat -1.0000000000000002) n)))))))
    (testing "pow: the negative part of the base is ignored"
      (is (every? m/nan? (bounds (e/pow (e/efloat -2.0 -3.0 -1.0) (e/efloat 2.0)))))
      (is (= 0.0 (e/lower-bound (e/pow (e/efloat 1.0 -1.0 4.0) (e/efloat 0.5)))))
      (is (= ##Inf (e/upper-bound (e/pow (e/efloat 1.0 0.0 4.0) (e/efloat -1.0)))))
      (is (e/in-range? (e/pow (e/efloat 2.0) (e/efloat 10.0)) 1024.0))
      (let [r (e/pow (e/efloat 0.5 -0.0 1.0) (e/efloat -1.0))] ;; exact [1, inf]
        (is (and (e/in-range? r 1.0) (m/> (e/lower-bound r) 0.99) (m/pos-inf? (e/upper-bound r)))))
      (let [r (e/pow (e/efloat 1.0) (e/efloat 1.0 0.0 ##Inf))] ;; 1^y = 1, also for infinite y
        (is (and (e/in-range? r 1.0) (m/< (e/width r) 1.0e-15)))))
    (testing "bounds with infinities instead of NaN"
      (is (= [0.0 ##Inf] (map #(m/max 0.0 %) (bounds (e/mul (e/efloat 0.0 0.0 1.0) (e/efloat 1.0 1.0 ##Inf))))))
      (is (= [0.0 ##Inf] (map #(m/max 0.0 %) (bounds (e/div (e/efloat 2.0 1.0 ##Inf) (e/efloat 2.0 1.0 ##Inf))))))
      (is (= [0.0 0.0] (bounds (e/mulf (e/efloat 1.0 0.0 ##Inf) 0.0))))
      (is (not-any? m/nan? (bounds (e/fma (e/efloat 0.0 0.0 1.0) (e/efloat 1.0 1.0 ##Inf) (e/efloat 1.0)))))
      (let [big (e/efloat 1.0e200)]
        (is (= [##-Inf ##Inf] (bounds (e/difference-of-products big big big big))))
        (is (nil? (e/quadratic big big big)) "real roots not guaranteed")))
    (testing "log, log1p, acosh, atanh at the domain ends"
      (is (= ##-Inf (e/lower-bound (e/log (e/efloat 1.0 -1.0 2.0)))))
      (is (every? m/nan? (bounds (e/log (e/efloat -1.0)))))
      (is (= ##-Inf (e/lower-bound (e/log1p (e/efloat 0.0 -2.0 1.0)))))
      (is (= 0.0 (e/lower-bound (e/acosh (e/efloat 1.0 0.0 2.0)))))
      (is (every? m/nan? (bounds (e/acosh (e/efloat 0.5)))))
      (is (= [##-Inf ##Inf] (bounds (e/atanh (e/efloat 0.0 -1.0 1.0)))))
      (is (every? m/nan? (bounds (e/asin (e/efloat 2.0))))))
    (testing "tan: poles"
      (is (= [##-Inf ##Inf] (bounds (e/tan (e/efloat 1.5 1.0 2.0)))))
      (is (= [##-Inf ##Inf] (bounds (e/tan (e/efloat 0.0 -2.0 2.0)))))
      (is (e/in-range? (e/tan (e/efloat 4.0 3.5 4.5)) (m/tan 4.2))))
    (testing "hyperbolic ranges"
      (is (= 1.0 (e/lower-bound (e/cosh (e/efloat 0.0 -1.0 1.0)))))
      (is (= [-1.0 1.0] (bounds (e/tanh (e/efloat 0.0 -100.0 100.0)))))
      (is (e/in-range? (e/asinh (e/efloat -1.0e300)) (m/asinh -1.0e300)))
      (is (e/in-range? (e/acosh (e/efloat 1.0e300)) (m/acosh 1.0e300))))
    (testing "hypot without overflow"
      (is (e/in-range? (e/hypot (e/efloat 3.0e300) (e/efloat 4.0e300)) 5.0e300)))
    (testing "exp and expm1 ranges"
      (is (= 0.0 (e/lower-bound (e/exp (e/efloat -800.0)))))
      (is (= -1.0 (e/lower-bound (e/expm1 (e/efloat -800.0))))))))
