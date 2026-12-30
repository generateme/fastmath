(ns fastmath.stats.hypothesis.common-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.random :as r]))

;; p-value: reference is manual R pnorm() (continuous, standard normal) and manual R ppois()
;; (discrete, Poisson lambda=5, exercising the k-1 continuity correction for CCDF-based sides).
(t/deftest p-value-test
  (t/testing "continuous (default normal distribution): two-sided/greater/less and their aliases"
    (t/are [res sides] (m/delta-eq res (sut/p-value r/default-normal 1.5 sides))
      0.1336144025 :two-sided
      0.1336144025 :both
      0.0668072013 :one-sided-greater
      0.0668072013 :right
      0.9331927987 :one-sided-less
      0.9331927987 :left
      0.9331927987 :one-sided)
    (t/is (m/delta-eq 0.1336144025 (sut/p-value 1.5)) "1-arity defaults to :two-sided vs default-normal")
    (t/is (m/delta-eq 0.1336144025 (sut/p-value r/default-normal 1.5)) "2-arity defaults to :two-sided"))
  (t/testing "discrete (Poisson, lambda=5): CCDF-based sides apply the k-1 continuity correction"
    (let [pois (r/distribution :poisson {:p 5.0})]
      (t/are [res sides] (m/delta-eq res (sut/p-value pois 8.0 sides))
        0.2667433481 :two-sided
        0.1333716741 :one-sided-greater
        0.9319063653 :one-sided-less))))
