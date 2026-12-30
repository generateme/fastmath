(ns fastmath.stats.hypothesis.association-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.stats.fixtures :refer [normals r-reference rejection-rate rel-eq vec-rel-eq]]))

(t/deftest correlation-test-reference-test
  (doseq [{:keys [x y methods]} (:correlation @r-reference)
          {:keys [method results]} methods
          {:keys [sides estimate stat p df ci stat-name]} results
          :let [res (sut/correlation-test x y {:method method :sides sides})]]
    (t/testing (str (count x) method sides)
      (t/is (m/delta-eq estimate (:estimate res)))
      (t/is (rel-eq p (:p-value res)))
      (t/is (or (m/inf? stat) (> (abs stat) 1.0e7) (m/delta-eq stat (:stat res) 1.0e-8 1.0e-8)))
      (when (= method :kendall) (t/is (= (= "T" stat-name) (:exact? res))))
      (when df (t/is (= df (:df res))))
      (when ci (t/is (vec-rel-eq ci (:confidence-interval res) 1.0e-8)))))
  (t/testing "perfect correlation"
    (doseq [method [:pearson :spearman :kendall]
            :let [f #(:p-value (sut/correlation-test (range 5) %1 {:method method :sides %2}))]]
      (t/is (< (f (range 5) :greater) 0.01))
      (t/is (< (f (range 5 0 -1) :less) 0.01))
      (t/is (< (f (range 5) :two-sided) 0.02))
      (t/is (m/delta-eq 1.0 (f (range 5) :less)))))
  (t/testing "limits of the exact distributions"
    (t/is (= [true false true false]
             (map (fn [[n method]] (:exact? (sut/correlation-test (range n) (shuffle (range n)) {:method method})))
                  [[9 :spearman] [10 :spearman] [49 :kendall] [50 :kendall]])))
    (doseq [[n method] [[1290 :spearman] [1291 :spearman]]]
      (t/is (<= 0.0 (:p-value (sut/correlation-test (range n) (shuffle (range n)) {:method method})) 1.0))))
  (t/testing "few pairs, constant data, NaN, invalid arguments"
    (t/is (= [-1.0 1.0] (:confidence-interval (sut/correlation-test [1 2 3] [1 3 2]))))
    (doseq [method [:pearson :spearman :kendall]
            [xs ys] [[[] []] [[1 2] [3 4]] [[1 1 1 1] [1 2 3 4]] [[1 2 3 ##NaN] [1 2 3 4]]]
            :let [res (sut/correlation-test xs ys {:method method})]]
      (t/is (and (m/nan? (:p-value res)) (m/nan? (:estimate res))) (str method xs)))
    (t/is (= :method (:option (try (sut/correlation-test [1 2 3] [1 2 3] {:method :typo}) (catch clojure.lang.ExceptionInfo e (ex-data e))))))
    (t/is (= {:sizes [3 2]} (try (sut/correlation-test [1 2 3] [1 2]) (catch clojure.lang.ExceptionInfo e (ex-data e))))))
  (doseq [method [:pearson :spearman :kendall]]
    (t/is (< 0.035 (rejection-rate 9 #(sut/correlation-test (normals % 20) (normals % 20) {:method method})) 0.065) (str method))))
