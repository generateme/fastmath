(ns fastmath.stats.noncentral-test
  (:require [fastmath.stats.noncentral :as sut]
            [fastmath.core :as m]
            [fastmath.stats.fixtures :refer [rel-eq]]
            [clojure.test :as t]))

;; mpmath, 40 digits: Poisson mixtures of the central tails (chi-squared, F), quadrature over the chi scale (t)
(t/deftest upper-tails
  (t/testing "chi-squared"
    (doseq [[x df ncp p] [[4 3 0.5 0.33155567455001042] [400 3 10 4.094896544884179e-63]
                          [900 10 40 3.4365976063395118e-121] [30 5 30 0.64324523867762814]]]
      (t/is (rel-eq p (sut/chi-squared-upper-tail x df ncp) 1.0e-12) (str x))))
  (t/testing "F"
    (doseq [[x df1 df2 ncp p] [[3 2 20 1 0.16066485579518871] [60 3 30 5 1.1432993045976652e-9]
                               [500 2 200 20 4.1930601999327236e-57] [4 5 10 12.5 0.42169040613209901]]]
      (t/is (rel-eq p (sut/f-upper-tail x df1 df2 ncp) 1.0e-12) (str x))))
  (t/testing "t"
    (doseq [[x df ncp p] [[2 10 1 0.19238843746962474] [12 5 1 0.00028140111440724555] [25 30 2 1.1035066079650359e-17]
                          [-1 8 1.5 0.99182066890402082] [3 40 8 0.99999896668545681]]]
      (t/is (rel-eq p (sut/t-upper-tail x df ncp) 1.0e-11) (str x)))))

(t/deftest edges
  (doseq [tail [#(sut/chi-squared-upper-tail % 3 2) #(sut/f-upper-tail % 3 5 2) #(sut/studentized-range-upper-tail % 3 5)]]
    (t/is (= [1.0 1.0 0.0] (map tail [-1.0 0.0 ##Inf])))
    (t/is (m/nan? (tail ##NaN))))
  (t/is (= [1.0 0.0] (map #(sut/t-upper-tail % 3 1) [##-Inf ##Inf])))
  (t/is (m/nan? (sut/t-upper-tail 1 0 1)))
  (t/is (zero? (sut/chi-squared-upper-tail 1.0e5 3 1.0)) "underflow")
  (t/is (m/delta-eq 1.0 (sut/chi-squared-upper-tail 1.0 3 1.0e6)) "large noncentrality"))

(t/deftest studentized-range-far-tail
  ;; proportional to q^-df
  (let [[a b] (map #(sut/studentized-range-upper-tail % 3 5) [1.0e10 1.0e20])]
    (t/is (rel-eq 1.0e50 (/ a b) 1.0e-6)))
  (t/is (zero? (sut/studentized-range-upper-tail 200 3 1.0e6)) "underflow"))
