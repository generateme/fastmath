(ns fastmath.stats.hypothesis.anova-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.stats.fixtures :refer [anova-groups normals r-reference rejection-rate rel-eq sample-1 sample-2 sample-groups vec-rel-eq]]))

(t/deftest anova-variance-homogeneity-test
  (t/testing "one-way-anova-test vs R oneway.test(y~g, var.equal=TRUE)"
    (let [{:keys [F df p-value]} (sut/one-way-anova-test anova-groups)]
      (t/is (m/delta-eq 2.8234530556 F))
      (t/is (= [2 42] df))
      (t/is (m/delta-eq 0.0707141429 p-value)))
    (t/is (m/delta-eq 0.1414282858 (:p-value (sut/one-way-anova-test anova-groups {:sides :two-sided}))))
    (t/is (m/delta-eq 0.9292858571 (:p-value (sut/one-way-anova-test anova-groups {:sides :one-sided-less})))))
  (t/testing "levene-test vs R car::leveneTest(y, g, center=mean)"
    (let [{:keys [W p-value]} (sut/levene-test anova-groups)]
      (t/is (m/delta-eq 0.0812630690 W))
      (t/is (m/delta-eq 0.9220957202 p-value))))
  (t/testing "brown-forsythe-test vs R car::leveneTest(y, g) (default center=median)"
    (let [{:keys [W p-value]} (sut/brown-forsythe-test anova-groups)]
      (t/is (m/delta-eq 0.0062233907 W))
      (t/is (m/delta-eq 0.9937968507 p-value))))
  (t/testing "fligner-killeen-test vs R base fligner.test(y, g)"
    (let [{:keys [chi2 df p-value]} (sut/fligner-killeen-test anova-groups)]
      (t/is (m/delta-eq 0.0454724155 chi2))
      (t/is (= 2 df))
      (t/is (m/delta-eq 0.9775203121 p-value)))))

(t/deftest one-way-anova-reference-test
  (doseq [{:keys [groups classic]} (:anova @r-reference)
          :let [res (sut/one-way-anova-test groups)]]
    (t/is (m/delta-eq (:stat classic) (:stat res)))
    (t/is (m/delta-eq (:p classic) (:p-value res)))
    (t/is (= (map long (:df classic)) (:df res)))))

(t/deftest welch-anova-reference-test
  (doseq [{:keys [groups welch]} (:anova @r-reference)
          :let [res (sut/one-way-anova-test groups {:equal-variances? false})]]
    (t/is (rel-eq (:stat welch) (:stat res)))
    (t/is (rel-eq (:p welch) (:p-value res)))
    (t/is (vec-rel-eq (:df welch) (:df res) 1.0e-8))
    (t/is (= [false (map count groups)] ((juxt :equal-variances? :n) res))))
  (t/is (= (sut/one-way-anova-test sample-groups) (sut/one-way-anova-test sample-groups {:equal-variances? true})))
  (let [t-test (sut/t-test-two-samples sample-1 sample-2) res (sut/one-way-anova-test [sample-1 sample-2] {:equal-variances? false})]
    (t/is (rel-eq (:p-value t-test) (:p-value res)) "two groups are Welch's t-test"))
  (t/is (m/nan? (:p-value (sut/one-way-anova-test [[1] [2 3]] {:equal-variances? false}))))
  (t/is (< 0.035 (rejection-rate 11 (fn [rng] (sut/one-way-anova-test [(normals rng 10) (map #(* 5.0 %) (normals rng 20)) (map #(* 2.0 %) (normals rng 15))]
                                                                     {:equal-variances? false}))) 0.065) "unequal variances"))
