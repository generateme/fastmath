(ns fastmath.stats.ranks-test
  (:require [fastmath.stats.ranks :as sut]
            [fastmath.core :as m]
            [fastmath.vector :as v]
            [clojure.math.combinatorics :as combo]
            [clojure.test :as t]))

(defn- enumerated-rank-sum
  "Probabilities of the U statistic counted over all the choices of the ranks of `nx` observations."
  [nx ny]
  (let [counts (frequencies (map #(- (reduce + %) (quot (* nx (inc nx)) 2)) (combo/combinations (range 1 (+ nx ny 1)) nx)))
        total (reduce + (vals counts))]
    (map #(double (/ (get counts % 0) total)) (range (inc (* nx ny))))))

(t/deftest rank-sum-probabilities
  (doseq [[nx ny] [[1 1] [1 5] [5 1] [2 2] [3 4] [4 3] [6 7]]]
    (t/is (v/delta-eq (enumerated-rank-sum nx ny) (sut/rank-sum-probabilities nx ny)) (str nx " " ny)))
  (t/is (= [1.0] (seq (sut/rank-sum-probabilities 0 3)) (seq (sut/rank-sum-probabilities 3 0))))
  (let [ps (sut/rank-sum-probabilities 60 90)]
    (t/is (= 5401 (count ps)))
    (t/is (m/delta-eq 1.0 (reduce + ps)))
    (t/is (= (seq ps) (reverse ps)) "symmetric")
    ;; the lowest probability is 1/choose(150, 60)
    (t/is (m/delta-eq (- (m/log-combinations 150 60)) (m/log (first ps)) 1.0e-9))))

(t/deftest ties
  (t/is (= [2 3] (sort (sut/tie-sizes [1 2 2 3 3 3]))))
  (t/is (= 30.0 (sut/cubed-ties [1 2 2 3 3 3])))
  (t/is (= 0.0 (sut/cubed-ties []) (sut/cubed-ties [1 2])))
  (t/is (= 6.0 (sut/cubed-ties (sut/unify-zeros [0.0 -0.0])))))
