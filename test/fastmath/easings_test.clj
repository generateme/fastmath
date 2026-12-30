(ns fastmath.easings-test
  "Easings against the d3-ease 3 formulas in mpmath (`utils/fastmath/dev/generate_easings_reference.py`), exact ends,
  symmetries and the combinators."
  (:require [clojure.test :refer [deftest is testing]]
            [clojure.edn :as edn]
            [fastmath.core :as m]
            [fastmath.easings :as e]))

(def ^:private reference (edn/read-string (slurp "test/resources/easings/easings_reference.edn")))

(def ^:private functions
  (merge (into {} (for [k (keys e/easings-list)] [k (e/easings-list k)]))
         {:back-in-s2.5 (partial e/back-in 2.5) :back-out-s2.5 (partial e/back-out 2.5)
          :back-in-out-s2.5 (partial e/back-in-out 2.5)
          :elastic-in-a1.5-p0.45 (partial e/elastic-in 1.5 0.45) :elastic-out-a1.5-p0.45 (partial e/elastic-out 1.5 0.45)
          :elastic-in-out-a1.5-p0.45 (partial e/elastic-in-out 1.5 0.45)
          :elastic-in-a0.5-p0.3 (partial e/elastic-in 0.5 0.3) :elastic-out-a0.5-p0.3 (partial e/elastic-out 0.5 0.3)
          :elastic-in-out-a0.5-p0.3 (partial e/elastic-in-out 0.5 0.3)
          :poly-in-e2.5 (partial e/poly-in 2.5) :poly-out-e2.5 (partial e/poly-out 2.5)
          :poly-in-out-e2.5 (partial e/poly-in-out 2.5)}))

(deftest d3-reference-test
  (is (= (set (keys functions)) (disj (set (keys reference)) :ts)))
  (doseq [[k f] functions]
    (testing (str k)
      ;; 2e-15 absolute: values in [-0.4, 1.4]; the elastic sine argument divides by the period / 2π (about 0.05),
      ;; which amplifies the rounding of t (observed max 1.1e-15 for elastic-in, at most 6.7e-16 for the others)
      (is (every? true? (map (fn [t v] (m/delta-eq v (f t) 2.0e-15)) (:ts reference) (reference k)))))))

(deftest exact-ends-test
  (doseq [[k f] functions]
    (is (== 0.0 (f 0.0)) (str k " at 0"))
    (is (== 1.0 (f 1.0)) (str k " at 1"))))

(deftest symmetry-test
  (let [ts (map #(/ % 100.0) (range 101))]
    (doseq [family ["back" "bounce" "circle" "cubic" "elastic" "exp" "poly" "quad" "sin"]
            :let [fin (e/easings-list (keyword (str family "-in")))
                  fout (e/easings-list (keyword (str family "-out")))
                  fio (e/easings-list (keyword (str family "-in-out")))]]
      (testing family
        ;; 1e-15: out(t) = 1 - in(1 - t) holds to a few roundings
        (is (every? #(m/delta-eq (fout %) ((e/out fin) %) 1.0e-15) ts))
        (is (every? #(m/delta-eq (fio %) ((e/in-out fin) %) 1.0e-15) ts))
        (is (m/delta-eq 0.5 (fio 0.5) 1.0e-15))))))

(deftest list-test
  (is (contains? e/easings-list :linear))
  (is (not-any? e/easings-list [:out :in-out :reflect]))
  (is (every? (fn [[_ f]] (number? (f 0.5))) e/easings-list)))

(deftest elastic-amplitude-test
  (testing "an amplitude below 1 is clamped to 1 in the swing and in the phase"
    (is (== 1.0 (e/elastic-in 0.5 0.3 1.0)))
    (is (m/delta-eq (e/elastic-in 1.0 0.3 0.7) (e/elastic-in 0.5 0.3 0.7) 1.0e-15))))

(deftest elastic-curried-test
  (testing "the [amplitude period] arity returns the same easing as the 3-arity"
    (let [ts (map #(/ % 100.0) (range -10 111))]
      (doseq [[f3 a p] [[e/elastic-in 1.5 0.45] [e/elastic-out 0.5 0.3] [e/elastic-in-out 2.0 0.2]]
              :let [f1 (f3 a p)]]
        (is (every? #(== (f3 a p %) (f1 %)) ts))))))

(deftest elastic-period-test
  (testing "a non-positive or NaN period throws, in both parametrized arities"
    (doseq [f [e/elastic-in e/elastic-out e/elastic-in-out]
            p [0.0 -0.3 ##NaN]]
      (is (thrown-with-msg? clojure.lang.ExceptionInfo #"period" (f 1.0 p 0.5)))
      (is (thrown-with-msg? clojure.lang.ExceptionInfo #"period" (f 1.0 p))))
    (is (= {:period -0.3} (try (e/elastic-out 1.0 -0.3) (catch clojure.lang.ExceptionInfo e (ex-data e)))))))

(deftest reflect-test
  (is (m/delta-eq ((e/in-out e/cubic-in) 0.3) ((e/reflect e/cubic-in 0.5) 0.3) 1.0e-15))
  (is (m/delta-eq 0.3 ((e/reflect e/cubic-in 0.3) 0.3) 1.0e-15))
  (doseq [c [0.0 1.0 -0.5 ##NaN]]
    (is (contains? (try (e/reflect e/cubic-in c) nil (catch clojure.lang.ExceptionInfo ex (ex-data ex))) :center)
        (str c))))
