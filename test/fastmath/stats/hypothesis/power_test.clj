(ns fastmath.stats.hypothesis.power-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.stats.fixtures :refer [py-reference r-reference rel-eq]]))

(t/deftest power-analysis-reference-test
  (doseq [{:keys [test power] :as reference} (concat (:power @py-reference) (map #(assoc % :test :correlation) (:power-correlation @r-reference)))
          :let [params (dissoc reference :test)]]
    (t/testing (str reference)
      (t/is (m/delta-eq power (:power (sut/power-analysis test (dissoc params :power))) 1.0e-6))
      (doseq [option [:n :effect-size :alpha :power]
              :let [res (sut/power-analysis test (assoc params option nil))
                    value (if (= option :power) (option res) (params option))]
              :when (not= option :alpha)]
        (t/is (rel-eq value (option res) 1.0e-5) option))
      (let [full (sut/power-analysis test (dissoc params :power))]
        (doseq [option [:n :effect-size :alpha :power]]
          (t/is (rel-eq (full option) (option (sut/power-analysis test (assoc full option nil))) 1.0e-6) (str "recovered " option))))))
  (t/testing "returned options"
    (t/is (= #{:test :sides :n :effect-size :alpha :power} (set (keys (sut/power-analysis :t-paired {:n 10 :effect-size 0.5})))))
    (t/is (= #{:test :k :n :effect-size :alpha :power} (set (keys (sut/power-analysis :anova {:n 10 :effect-size 0.5 :k 3})))))
    (t/is (= 0.05 (:alpha (sut/power-analysis :t-paired {:n 10 :effect-size 0.5})))))
  (t/testing "effect size 0 gives alpha, a wrong sign almost nothing"
    (doseq [[test params] {:t-one-sample {} :t-two-samples {} :anova {:k 3} :chisq {:df 2} :correlation {}}]
      ;; the approximation for the correlation gives 0.0493
      (t/is (m/delta-eq 0.05 (:power (sut/power-analysis test (assoc params :n 20 :effect-size 0))) (if (= test :correlation) 1.0e-3 1.0e-9)) (str test))
      (t/is (m/nan? (:n (sut/power-analysis test (assoc params :power 0.8 :effect-size 0)))) (str test)))
    (t/is (< (:power (sut/power-analysis :t-one-sample {:n 20 :effect-size 1 :sides :less})) 1.0e-6))
    (t/is (m/nan? (:n (sut/power-analysis :t-one-sample {:power 0.8 :effect-size 1 :sides :less}))))
    (t/is (m/nan? (:effect-size (sut/power-analysis :t-one-sample {:power 0.01 :n 10})))))
  (t/testing "lowest and large sizes, small effects"
    (t/is (= [2.0 2.0 1.0 4.0] (map (fn [[test params]] (:n (sut/power-analysis test (merge {:effect-size 50 :power 0.5} params))))
                                    [[:t-one-sample {}] [:anova {:k 3}] [:chisq {:df 1}] [:correlation {:effect-size 0.9999999}]])))
    (t/is (m/delta-eq 1.0 (:power (sut/power-analysis :t-two-samples {:n 1000000 :effect-size 0.5}))))
    ;; statsmodels TTestIndPower.solve_power(0.01, power=0.8, alpha=0.05)
    (t/is (rel-eq 156978.23478 (:n (sut/power-analysis :t-two-samples {:power 0.8 :effect-size 0.01})) 1.0e-6)))
  (t/testing "invalid options"
    (doseq [[option test params] [[:test :typo {:n 10 :effect-size 1}] [:params :t-paired {:n 10}] [:params :t-paired {:n 10 :effect-size 1 :alpha 0.05 :power 0.8}]
                                  [:n :t-paired {:n 1 :effect-size 1}] [:n :correlation {:n 3 :effect-size 0.5}] [:alpha :t-paired {:n 10 :effect-size 1 :alpha 0}]
                                  [:power :t-paired {:n 10 :power 1}] [:effect-size :correlation {:n 10 :effect-size 1}] [:effect-size :t-paired {:n 10 :effect-size ##NaN}]
                                  [:k :anova {:n 10 :effect-size 1}] [:k :anova {:n 10 :effect-size 1 :k 1}] [:df :chisq {:n 10 :effect-size 1}]]]
      (t/is (= option (:option (try (sut/power-analysis test params) (catch clojure.lang.ExceptionInfo e (ex-data e))))) (str test params))))
  (t/testing "a power below alpha is not reachable, the effect 0 and the wrong sign neither"
    (doseq [[k params] [[:n {:effect-size 0.5 :power 0.01}] [:effect-size {:n 20 :power 0.01}] [:n {:effect-size 0 :power 0.8}]
                        [:n {:effect-size -0.5 :power 0.8 :sides :one-sided-greater}]]]
      (t/is (m/nan? (k (sut/power-analysis :t-two-samples params))) (str params)))))
