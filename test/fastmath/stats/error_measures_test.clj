(ns fastmath.stats.error-measures-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.stats.fixtures :refer [py-reference]]))

;; regression error metrics: me/mae/mape/rss/r2/mse/rmse/count=/L1/L2sq/L2/LInf/psnr
;; reference values: manual R computation of each metric's standard formula
(t/deftest regression-error-metrics-test
  (let [v1 [3.0 5 2 8 10 1 7]
        v2 [2.5 5.5 1.0 9.0 8.0 1.5 7.5]
        w [1.0 2 0.5 1.5 1 3 2]]
    (t/is (m/delta= 0.1428571429 (sut/me v1 v2)))
    (t/is (= (sut/me v1 v2) (sut/me [v1 v2])) "2-seq-wrapped arity")
    (t/is (m/delta= 0.8571428571 (sut/mae v1 v2)))
    (t/is (m/delta= 0.2375850340 (sut/mape v1 v2)))
    (t/is (m/delta= 7.0 (sut/rss v1 v2)))
    (t/is (m/delta= 1.0 (sut/mse v1 v2)))
    (t/is (m/delta= 1.0 (sut/rmse v1 v2)))
    (t/is (m/delta= 0.8952991453 (sut/r2 v1 v2)))
    (t/is (m/delta= 0.8429487179 (sut/r2 v1 v2 2.0)) "adjusted R^2, p=2")
    (t/is (= 0 (sut/count= v1 v2)))
    (t/is (= 2 (sut/count= [1.0 2.0 3.0] [1.0 5.0 3.0])))
    (t/is (m/delta= 6.0 (sut/L1 v1 v2)))
    (t/is (m/delta= 7.0 (sut/L2sq v1 v2)))
    (t/is (m/delta= 2.6457513111 (sut/L2 v1 v2)))
    (t/is (m/delta= 2.0 (sut/LInf v1 v2)))
    (t/testing "weighted arities"
      ;; bug fixed this session: mse's weighted arity called (sum (weights)) -- invoking
      ;; `weights` (a vector) as a 0-argument function -- instead of (sum weights), throwing
      ;; an ArityException on every call; also affects rmse's weighted arity, built on mse
      (t/is (m/delta= -0.1818181818 (sut/me v1 v2 w)))
      (t/is (m/delta= 0.7272727273 (sut/mae v1 v2 w)))
      (t/is (m/delta= 0.7272727273 (sut/mse v1 v2 w)) "previously threw ArityException")
      (t/is (m/delta= 0.8528028654 (sut/rmse v1 v2 w)) "previously threw ArityException (via mse)")
      (t/is (m/delta-eq 0.24063852813852812 (sut/mape v1 v2 w)) "sum(w |(a-b)/a|) / sum(w)"))
    (t/testing "scalar (vs2-or-val) broadcast arity"
      (t/is (m/delta= 0.1428571429 (sut/me v1 5.0)))
      (t/is (m/delta= 2.7142857143 (sut/mae v1 5.0))))
    (t/testing "psnr"
      (t/is (m/delta= 20.0 (sut/psnr v1 v2)) "auto max-value == max(v1,v2) == 10.0")
      (t/is (m/delta= 48.1308036087 (sut/psnr v1 v2 255.0))))))

(t/deftest mape-weights-test
  (doseq [{:keys [actual predicted weights mape weighted-mape]} (:errors @py-reference)]
    (t/is (m/delta-eq mape (sut/mape actual predicted)))
    (t/is (m/delta-eq mape (sut/mape actual predicted (repeat (count actual) 1.0))))
    (t/is (m/delta-eq weighted-mape (sut/mape actual predicted weights)))))

(t/deftest different-lengths-test
  (doseq [f [sut/me sut/mae sut/mape sut/rss sut/r2 sut/mse sut/rmse sut/count= sut/L0 sut/L1 sut/L2sq sut/L2 sut/LInf sut/psnr]
          [xs ys] [[[1 2 3] [1 2]] [[1 2] [1 2 3]] [[1 2] (repeat 1.0)] [[1 2] []]]]
    (t/is (thrown? clojure.lang.ExceptionInfo (f xs ys))))
  (doseq [f [sut/me sut/mae sut/mape sut/mse sut/rmse]
          weights [[1] [1 1 1]]]
    (t/is (thrown? clojure.lang.ExceptionInfo (f [1 2] [1 2] weights)))
    (t/is (thrown? clojure.lang.ExceptionInfo (f [1 2] 1.0 weights)))))
