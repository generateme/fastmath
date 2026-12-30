(ns fastmath.stats.hypothesis.normality-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.stats.fixtures :refer [norm-xs normals py-reference r-reference rejection-rate rel-eq]]))

(t/deftest skewness-kurtosis-normality-tests-test
  (t/testing "skewness-test vs R moments::agostino.test"
    (let [{:keys [Z p-value]} (sut/skewness-test norm-xs)]
      (t/is (m/delta-eq 1.6558087948 Z))
      (t/is (m/delta-eq 0.0977605462 p-value))))
  (t/testing "kurtosis-test vs R moments::anscombe.test"
    (let [{:keys [Z p-value]} (sut/kurtosis-test norm-xs)]
      (t/is (m/delta-eq 0.1687582795 Z))
      (t/is (m/delta-eq 0.8659867757 p-value))))
  (t/testing "normality-test (K^2 omnibus): composed from the verified skew-Z/kurt-Z above,
cross-checked against an independent R pchisq(Z1^2+Z2^2, df=2) call"
    (let [{:keys [Z p-value]} (sut/normality-test norm-xs)]
      (t/is (m/delta-eq 2.7701821217 Z))
      (t/is (m/delta-eq 0.2503010061 p-value))))
  (t/testing "jarque-bera-test vs R moments::jarque.test / tseries::jarque.bera.test"
    (let [{:keys [Z p-value]} (sut/jarque-bera-test norm-xs)]
      (t/is (m/delta-eq 2.4522418247 Z))
      (t/is (m/delta-eq 0.2934286082 p-value))))
  (t/testing "bonett-seier-test: formula verified via independent R reimplementation, given
fastmath's own :geary kurtosis estimator as input"
    (t/are [res sides] (m/delta-eq res (:p-value (sut/bonett-seier-test norm-xs {:sides sides})))
      0.3594890055 :two-sided
      0.8202554972 :one-sided-greater
      0.1797445028 :one-sided-less)
    (t/is (m/delta-eq -0.9163392158 (:Z (sut/bonett-seier-test norm-xs))))))

(t/deftest kurtosis-test-types-test
  (doseq [{:keys [x results] :as reference} (:kurtosis @py-reference)
          {:keys [sides stat p]} results
          kurtosis-type [:kurt :g2 :excess :G2 :b2 nil :typo]
          :let [res (sut/kurtosis-test x {:type kurtosis-type :sides sides})
                given (reference kurtosis-type)]]
    (t/testing (str kurtosis-type sides)
      (t/is (m/delta-eq stat (:stat res)))
      (t/is (m/delta-eq p (:p-value res)))
      (when given
        (t/is (m/delta-eq given (:kurtosis res)) "reported in the requested type")
        (t/is (m/delta-eq p (:p-value (sut/kurtosis-test x given {:type kurtosis-type :sides sides}))) "provided kurtosis"))))
  (t/testing "rejection of normal data"
    (let [d (r/distribution :normal {:rng (r/rng :mersenne 6)})
          samples (doall (repeatedly 2000 #(r/->seq d 30)))]
      (doseq [kurtosis-type [:kurt :g2 :G2]
              :let [rejected (count (filter #(< (:p-value (sut/kurtosis-test % {:type kurtosis-type})) 0.05) samples))]]
        (t/is (< 0.035 (/ rejected 2000.0) 0.065))))))

;; normality, correlation
(t/deftest shapiro-wilk-reference-test
  (doseq [{:keys [x W p]} (:shapiro @r-reference)
          :let [res (sut/shapiro-wilk-test (shuffle x))]]
    (t/is (rel-eq W (:W res)))
    (t/is (= (:W res) (:stat res)))
    (t/is (rel-eq p (:p-value res) 1.0e-6)))
  (t/testing "outside of the domain"
    (doseq [xs [[] [1] [1 2] [3 3 3 3] (range 5001) [1 2 ##NaN] [1 2 ##Inf]]
            :let [res (sut/shapiro-wilk-test xs)]]
      (t/is (and (m/nan? (:W res)) (m/nan? (:p-value res))))
      (t/is (= (count xs) (:n res)))))
  (t/testing "limits of the formulas and the scale"
    (doseq [n [3 4 5 6 7 11 12 5000]
            :let [res (sut/shapiro-wilk-test (range n))]]
      (t/is (<= 0.0 (:p-value res) 1.0) (str n))
      (t/is (m/delta-eq (:W res) (:W (sut/shapiro-wilk-test (map #(+ 1.0e6 (* 1.0e-3 %)) (range n)))))))
    (t/is (= 1.0 (:p-value (sut/shapiro-wilk-test [1 2 3])))))
  (t/is (< 0.035 (rejection-rate 8 #(sut/shapiro-wilk-test (normals % 30))) 0.065)))
