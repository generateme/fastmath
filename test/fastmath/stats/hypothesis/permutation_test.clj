(ns fastmath.stats.hypothesis.permutation-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.stats.fixtures :refer [normals py-reference rejection-rate rel-eq sample-1 sample-2]]))

;; resampling
(t/deftest permutation-test-reference-test
  (let [mean-difference (fn [[xs ys]] (- (sut/mean xs) (sut/mean ys)))]
    (doseq [{:keys [x y paired stat results]} (:permutation @py-reference)
            {:keys [sides p]} results
            :let [res (sut/permutation-test [x y] mean-difference {:sides sides :paired? paired})]]
      (t/is (m/delta-eq stat (:stat res)))
      (t/is (rel-eq p (:p-value res)))
      (t/is (:exact? res)))
    (t/testing "number of permutations"
      (t/is (= [20 8 90 216] [(:permutations (sut/permutation-test [[1 2 3] [4 5 6]] mean-difference))
                              (:permutations (sut/permutation-test [[1 2 3] [4 5 6]] mean-difference {:paired? true}))
                              (:permutations (sut/permutation-test [[1 2] [3 4] [5 6]] sut/anova-eta-sq))
                              (:permutations (sut/permutation-test [[1 2 3] [4 5 6] [7 8 9]] sut/anova-eta-sq {:paired? true}))]))
      (t/is (= [true false] (map #(:exact? (sut/permutation-test [[1 2 3] [4 5 6]] mean-difference {:samples %})) [20 19]))))
    (t/testing "random permutations"
      (let [run #(sut/permutation-test [sample-1 sample-2] mean-difference {:rng (r/rng :mersenne 1) :paired? % :samples 500})]
        (t/is (= (run false) (run false)))
        (t/is (= [500 false] ((juxt :permutations :exact?) (run false)))))
      (t/is (m/delta-eq (:p-value (sut/permutation-test [sample-1 sample-2] mean-difference {:rng (r/rng :mersenne 2) :samples 50000}))
                        (:p-value (sut/permutation-test [sample-1 sample-2] mean-difference {:rng (r/rng :mersenne 1)})) 0.02)
            "4 standard errors of 9999 permutations")
      (t/is (= (/ 1 100.0) (:p-value (sut/permutation-test [(range 20) (range 100 120)] mean-difference {:sides :less :samples 99}))) "never 0"))
    (t/testing "empty groups, NaN, invalid arguments"
      (t/is (= [1.0 1] ((juxt :p-value :permutations) (sut/permutation-test [[] []] (constantly 1.0)))))
      (t/is (= [1.0 1] ((juxt :p-value :permutations) (sut/permutation-test [[] []] (constantly 1.0) {:paired? true}))))
      (t/is (m/nan? (:p-value (sut/permutation-test [[1 2] [3 4]] (constantly ##NaN)))))
      (t/is (= :samples (:option (try (sut/permutation-test [[1] [2]] mean-difference {:samples 0}) (catch clojure.lang.ExceptionInfo e (ex-data e))))))
      (t/is (= {:sizes [1 2]} (try (sut/permutation-test [[1] [2 3]] mean-difference {:paired? true}) (catch clojure.lang.ExceptionInfo e (ex-data e))))))
    (t/is (< 0.035 (rejection-rate 12 #(sut/permutation-test [(normals % 8) (normals % 8)] mean-difference {:samples 99 :rng %})) 0.065))))
