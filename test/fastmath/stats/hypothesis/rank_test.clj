(ns fastmath.stats.hypothesis.rank-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.stats.fixtures :refer [normals r-reference rejection-rate rel-eq sample-1 sample-2 seq-delta-eq]]))

;; chatgpt :)
(t/deftest kruskal-wallis-test
  (t/testing "Basic Kruskal-Wallis test with distinct groups"
    (let [result (sut/kruskal-test [[1 2 3 4] [2 3 4 5] [6 7 8 9]])]
      (t/is (map? result))
      (t/is (contains? result :stat))
      (t/is (contains? result :p-value))
      (t/is (contains? result :df))
      (t/is (= (:df result) 2))
      (t/is (= (:k result) 3))
      (t/is (= (:sides result) :right))
      (t/is (< (:p-value result) 0.05) "Should detect significant difference")))

  (t/testing "Kruskal-Wallis test with identical groups (no difference expected)"
    (let [result (sut/kruskal-test [[5 5 5 5] [5 5 5 5] [5 5 5 1]])]
      (t/is (map? result))
      (t/is (contains? result :stat))
      (t/is (contains? result :p-value))
      (t/is (contains? result :df))
      (t/is (= (:df result) 2))
      (t/is (= (:k result) 3))
      (t/is (> (:p-value result) 0.05) "Should not detect significant difference"))))

(defn- check-rank-test
  "Compares with R. R solves for the estimate and the interval of the approximate method with the tolerance 1e-4."
  [stat-key f {:keys [x y mu variants]}]
  (doseq [{:keys [exact correct results]} variants
          {:keys [sides stat p estimate ci method]} results
          :let [exact? (some? (re-find #"exact" method))
                res (f x y {:sides sides :mu mu :method (if exact :exact :approximate) :correct? correct})]]
    (t/testing (str method sides mu exact correct)
      (t/is (= (if exact? :exact :approximate) (:method res)))
      (t/is (m/delta-eq stat (:stat res)))
      (t/is (= (:stat res) (stat-key res)))
      (t/is (rel-eq p (:p-value res)))
      (t/is (seq-delta-eq ci (:confidence-interval res) 1.0e-3))
      (when exact? (t/is (m/delta-eq estimate (:estimate res)))))))

(t/deftest mann-whitney-reference-test
  (doseq [reference (:mann-whitney @r-reference)]
    (check-rank-test :U sut/mann-whitney-test reference))
  (t/testing "default method"
    (t/is (= [:exact :approximate :approximate]
             (map :method [(sut/mann-whitney-test (range 49) (range 100 149)) (sut/mann-whitney-test (range 50) [100])
                           (sut/mann-whitney-test [1 2] [2 3])])))
    (t/is (= :approximate (:method (sut/mann-whitney-test [1 2] [2 3] {:method :exact}))) "ties"))
  (t/testing "swapped samples, integers mixed with doubles, signed zero"
    (let [a (sut/mann-whitney-test sample-1 sample-2 {:sides :greater}) b (sut/mann-whitney-test sample-2 sample-1 {:sides :less})]
      (t/is (= (:p-value a) (:p-value b)))
      (t/is (m/delta-eq (:estimate a) (- (:estimate b)))))
    (t/is (= 2.0 (:U (sut/mann-whitney-test [1 2] [1.0 2.0]))))
    (t/is (= 0.5 (:U (sut/mann-whitney-test [0.0] [-0.0])))))
  (t/testing "estimate and interval are order statistics of all the differences"
    (let [xs (normals (r/rng :mersenne 1) 60) ys (normals (r/rng :mersenne 2) 41)
          differences (sort (for [x xs y ys] (- x y)))
          {:keys [estimate confidence-interval]} (sut/mann-whitney-test xs ys)]
      (t/is (m/delta-eq (sut/median differences) estimate))
      (t/is (every? (set differences) confidence-interval))))
  (t/testing "empty, one value, equal values, NaN, unknown method"
    (doseq [[xs ys] [[[] []] [[1] []] [[] [1]] [[1 ##NaN] [2 3]]]
            :let [{:keys [stat p-value estimate confidence-interval]} (sut/mann-whitney-test xs ys)]]
      (t/is (every? m/nan? (list* stat p-value estimate confidence-interval)) (str xs ys)))
    (t/is (= [0.0 1.0 -1.0 [-1.0 -1.0]] ((juxt :U :p-value :estimate :confidence-interval) (sut/mann-whitney-test [1] [2]))))
    (t/is (m/nan? (:p-value (sut/mann-whitney-test [1 1] [1 1 1]))))
    (t/is (= {:option :method :value :typo :expected "one of :exact, :approximate"}
             (try (sut/mann-whitney-test [1] [2] {:method :typo}) (catch clojure.lang.ExceptionInfo e (ex-data e))))))
  (t/testing "rejection of equal distributions"
    (t/is (< 0.035 (rejection-rate 1 #(sut/mann-whitney-test (normals % 15) (normals % 20))) 0.065))
    (t/is (< 0.035 (rejection-rate 2 #(sut/mann-whitney-test (normals % 15) (normals % 20) {:method :approximate})) 0.065))))

(t/deftest wilcoxon-reference-test
  (doseq [reference (:wilcoxon @r-reference)]
    (check-rank-test :W (fn [x y opts] (if y (sut/wilcoxon-test x y opts) (sut/wilcoxon-test x opts))) reference))
  (t/testing "default method"
    (t/is (= [:exact :approximate :approximate :approximate]
             (map (comp :method sut/wilcoxon-test) [(range 1 50) (range 1 51) [0 1 2] [1 -1 2]]))))
  (t/testing "values equal to mu are dropped"
    (t/is (= 2 (:n (sut/wilcoxon-test [1 2 3] {:mu 2})))))
  (t/testing "nil options"
    (t/is (= (sut/wilcoxon-test sample-1 sample-2) (sut/wilcoxon-test sample-1 sample-2 nil) (sut/wilcoxon-test sample-1 sample-2 {}))))
  (t/testing "estimate is the median of the pairwise averages"
    (let [xs (normals (r/rng :mersenne 3) 60)
          averages (sort (for [i (range 60) j (range i 60)] (* 0.5 (+ (xs i) (xs j)))))]
      (t/is (m/delta-eq (sut/median averages) (:estimate (sut/wilcoxon-test xs))))))
  (t/testing "empty, zeros, one value, NaN, unequal lengths"
    (doseq [xs [[] [0 0] [1 ##NaN]]
            :let [{:keys [stat p-value estimate confidence-interval]} (sut/wilcoxon-test xs)]]
      (t/is (every? m/nan? (list* stat p-value estimate confidence-interval)) (str xs)))
    (t/is (= [1.0 1.0 3.0 [3.0 3.0]] ((juxt :W :p-value :estimate :confidence-interval) (sut/wilcoxon-test [3]))))
    (t/is (= {:sizes [2 1]} (try (sut/wilcoxon-test [1 2] [1]) (catch clojure.lang.ExceptionInfo e (ex-data e))))))
  (t/testing "rejection of symmetric data"
    (t/is (< 0.035 (rejection-rate 3 #(sut/wilcoxon-test (normals % 20))) 0.065))
    (t/is (< 0.035 (rejection-rate 4 #(sut/wilcoxon-test (normals % 20) (normals % 20) {:method :approximate})) 0.065))))

(t/deftest friedman-reference-test
  (doseq [{:keys [groups stat df p]} (:friedman @r-reference)
          :let [res (sut/friedman-test groups)]]
    (t/is (rel-eq stat (:stat res)))
    (t/is (rel-eq p (:p-value res)))
    (t/is (= [df (count groups) (count (first groups)) :right] ((juxt :df :k :n :sides) res))))
  (t/is (m/nan? (:p-value (sut/friedman-test [[1 2] [1 2]]))) "equal treatments")
  (t/is (m/nan? (:p-value (sut/friedman-test [[1 ##NaN] [3 2]]))))
  (t/is (m/nan? (:p-value (sut/friedman-test [[] []]))))
  (t/is (= {:sizes [1 2]} (try (sut/friedman-test [[1] [1 2]]) (catch clojure.lang.ExceptionInfo e (ex-data e)))))
  (t/is (< 0.035 (rejection-rate 5 #(sut/friedman-test (repeatedly 4 (fn [] (normals % 20))))) 0.065)))

(t/deftest kruskal-corner-cases-test
  (doseq [groups [[[1 ##NaN] [3 2]] [[1 1] [1 1]] [[] []]]
          :let [res (sut/kruskal-test groups)]]
    (t/is (and (m/nan? (:stat res)) (m/nan? (:p-value res))) (str groups)))
  (t/is (= (sut/kruskal-test [[0.0 1 2] [0.0 3 4]]) (sut/kruskal-test [[0.0 1 2] [-0.0 3 4]])
           (sut/kruskal-test [(double-array [0 1 2]) (double-array [0 3 4])]))))

(t/deftest equal-values-and-large-samples-test
  (t/is (m/nan? (:p-value (sut/mann-whitney-test [1 1] [1 1 1]))))
  ;; Rscript wilcox.test(c(1, 1), c(1, 1, 1), alternative = "greater") gives 1
  (t/is (= [1.0 1.0] (map #(:p-value (sut/mann-whitney-test [1 1] [1 1 1] {:sides %})) [:greater :less])))
  (let [rng (r/rng :mersenne 5) xs (normals rng 250) ys (normals rng 200)
        [exact approximate] (map #(:p-value (sut/mann-whitney-test xs ys {:method %})) [:exact :approximate])]
    (t/is (m/delta-eq exact approximate 1.0e-3)))
  (t/is (= (sut/wilcoxon-test sample-1) (sut/wilcoxon-test sample-1 nil))))
