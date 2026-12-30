(ns fastmath.stats.hypothesis.multiple-comparisons-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.stats.noncentral :as nc]
            [fastmath.stats.fixtures :refer [normals r-reference rel-eq sample-1 sample-2 vec-rel-eq]]))

;; multiple comparisons
(t/deftest tukey-hsd-reference-test
  (doseq [{:keys [groups pairs difference lower upper p]} (:tukey @r-reference)
          :let [res (sut/tukey-hsd-test groups)]]
    (t/is (= (map #(map long %) pairs) (map :groups res)))
    (t/is (vec-rel-eq difference (map :estimate res) 1.0e-8))
    (t/is (vec-rel-eq (concat lower upper) (concat (map (comp first :confidence-interval) res) (map (comp second :confidence-interval) res)) 1.0e-6))
    (t/is (vec-rel-eq p (map :p-value res) 1.0e-6)))
  (t/testing "studentized range against Gauss-Legendre quadrature, R is off by 3e-7 in the third case and by 200% in the first"
    (doseq [[q k df p] [[30 3 20 1.0317927044573165e-14] [3.5 10 1 0.6086558685401644] [3.5 100 1.0e6 0.9990000177583337]]]
      (t/is (rel-eq p (nc/studentized-range-upper-tail q k df)))))
  (t/testing "two groups are the t-test"
    (let [t-test (sut/t-test-two-samples sample-1 sample-2 {:equal-variances? true})
          [res] (sut/tukey-hsd-test [sample-2 sample-1])]
      (t/is (rel-eq (:p-value t-test) (:p-value res)))
      (t/is (vec-rel-eq (:confidence-interval t-test) (:confidence-interval res) 1.0e-8))))
  (t/testing "one group, one value in every group"
    (t/is (empty? (sut/tukey-hsd-test [[1 2 3]])))
    (t/is (m/nan? (:p-value (first (sut/tukey-hsd-test [[1] [2]]))))))
  (let [rng (r/rng :mersenne 10)
        samples (doall (repeatedly 2000 (fn [] (vec (repeatedly 3 #(normals rng 10))))))
        lowest (doall (pmap #(apply min (map :p-value (sut/tukey-hsd-test %))) samples))]
    (t/is (< 0.035 (/ (count (filter #(<= % 0.05) lowest)) 2000.0) 0.065) "family-wise")))

(t/deftest adjust-p-values-reference-test
  (doseq [{:keys [p bonferroni holm hochberg BH BY]} (:adjust @r-reference)]
    (doseq [[method expected] {:bonferroni bonferroni :holm holm :hochberg hochberg :bh BH :by BY}]
      (t/is (vec-rel-eq expected (sut/adjust-p-values p method) 1.0e-14) (str method p)))
    (t/is (= (sut/adjust-p-values p) (sut/adjust-p-values p :holm))))
  (t/is (= [] (sut/adjust-p-values [])))
  (let [[a b c] (sut/adjust-p-values [0.01 ##NaN 0.5])]
    (t/is (and (= [0.02 0.5] [a c]) (m/nan? b))))
  (t/is (= :method (:option (try (sut/adjust-p-values [0.1] :typo) (catch clojure.lang.ExceptionInfo e (ex-data e)))))))

(t/deftest invalid-p-values-test
  (doseq [p [-0.1 1.5 ##Inf]]
    (t/is (= {:option :ps :value p :expected "numbers between 0 and 1"}
             (try (sut/adjust-p-values [0.1 p]) (catch clojure.lang.ExceptionInfo e (ex-data e))))))
  (t/is (= [0.0 1.0] (sut/adjust-p-values [0 1])))
  (t/is (= (sut/adjust-p-values [0.1 0.02]) (sut/adjust-p-values [0.1 0.02] nil))))
