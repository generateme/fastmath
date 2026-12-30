(ns fastmath.curves-test
  "Curves against closed forms and the pedal construction in mpmath (`utils/fastmath/dev/generate_curves_reference.py`),
  parametrization rules and argument checks."
  (:require [clojure.test :refer [deftest is testing]]
            [clojure.edn :as edn]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.curves :as c]))

(def ^:private reference (edn/read-string (slurp "test/resources/curves/curves_reference.edn")))

(deftest closed-forms-test
  (is (= (set c/curves-list) (set (map :curve (:curves reference)))))
  (doseq [{:keys [curve params points]} (:curves reference)
          :let [f (c/curve curve params)]]
    (testing (str curve)
      ;; 1e-12 relative and absolute: the formulas are evaluated in a different order than in mpmath, and powers with
      ;; exponents up to 3.3 and pedal feet near the cusps amplify the rounding
      (is (every? true? (map (fn [t [x y]]
                               (let [p (f t)]
                                 (and (m/delta-eq x (p 0) 1.0e-12 1.0e-12)
                                      (m/delta-eq y (p 1) 1.0e-12 1.0e-12))))
                             (:ts reference) points))))))

(deftest superellipse-test
  (testing "the points of a superellipse lie on |x/a|^n + |y/b|^n = 1"
    (let [f (c/curve :superellipse {:a 2.0 :b 0.5 :n 3.0})]
      (is (every? (fn [t] (let [p (f t)]
                            (m/delta-eq 1.0 (+ (m/pow (m/abs (/ (p 0) 2.0)) 3.0) (m/pow (m/abs (/ (p 1) 0.5)) 3.0)) 1.0e-12)))
                  (range 0.0 6.3 0.1))))))

(deftest parametrization-test
  (testing "given keys are kept, nil keys and missing keys get defaults, :rng is not returned"
    (let [p (c/parametrization :hypotrochoid {:R 1.5 :r nil :rng (r/rng :mersenne 3)})]
      (is (= 1.5 (:R p)))
      (is (number? (:r p)))
      (is (number? (:d p)))
      (is (not (contains? p :rng)))))
  (testing "the same seeded generator gives the same parameters"
    (doseq [k c/curves-list]
      (is (= (c/parametrization k {:rng (r/rng :mersenne 11)}) (c/parametrization k {:rng (r/rng :mersenne 11)})) (str k))))
  (testing "a complete map keeps all given values, whatever the generator"
    (let [p (c/parametrization :superformula {:rng (r/rng :mersenne 5)})]
      (is (= p (c/parametrization :superformula (assoc p :rng (r/rng :mersenne 99)))))))
  (testing "all random defaults are drawn, given keys override them: the missing keys do not depend on the given ones"
    (let [p (c/parametrization :superformula {:rng (r/rng :mersenne 7)})
          q (c/parametrization :superformula {:m 3.0 :n1 2.0 :rng (r/rng :mersenne 7)})]
      (is (= (dissoc p :m :n1) (dissoc q :m :n1)))
      (is (= [3.0 2.0] [(:m q) (:n1 q)]))))
  (testing "random defaults are not degenerate: bounded points (below 1000) over t in [0, 50], in [0, 4π] for the curves which are not closed"
    (doseq [k c/curves-list
            seed (range 200)
            :let [f (c/curve k {:rng (r/rng :mersenne seed)})
                  t-max (if (#{:archimedean-spiral :logarithmic-spiral :cycloid} k) (* 4.0 m/PI) 50.0)]]
      (is (every? (fn [t] (let [p (f t)] (< (m/hypot (p 0) (p 1)) 1000.0)))
                  (range 0.0 t-max 0.05))
          (str k " " seed))))
  (testing "without :rng each call uses a fresh generator"
    (is (not= (c/parametrization :superformula) (c/parametrization :superformula)))))

(deftest argument-checks-test
  (is (= {:curve :nope} (try (c/curve :nope) nil (catch clojure.lang.ExceptionInfo e (ex-data e)))))
  (is (thrown? clojure.lang.ExceptionInfo (c/parametrization :default)))
  (is (not-any? #{:default} c/curves-list)))

(deftest combinators-test
  (let [f (c/add (c/curve :astroid {:a 1.0}) (c/curve :lissajous {:kx 1.0 :ky 1.0}))
        g (c/mult (c/curve :astroid {:a 1.0}) (c/curve :lissajous {:kx 1.0 :ky 1.0}))]
    (is (m/delta-eq (+ (m/cb (m/cos 0.3)) (m/cos 0.3)) ((f 0.3) 0) 1.0e-15))
    (is (m/delta-eq (* (m/cb (m/sin 0.3)) (m/sin 0.3)) ((g 0.3) 1) 1.0e-15))))
