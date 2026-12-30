(ns fastmath.stats.logmean-test
  (:require [fastmath.stats.logmean :as sut]
            [fastmath.stats :as stats]
            [clojure.test :as t]
            [clojure.edn :as edn]
            [clojure.java.io :as io]
            [fastmath.core :as m]))

(t/deftest logmean
  (t/testing "single value"
    (t/is (m/delta-eq 3.22 (sut/logmean-integral [3.22])))
    (t/is (m/delta-eq 3.22 (sut/logmean-mean-value [3.22]))))
  (t/testing "two values"
    (t/is (m/delta-eq (sut/logmean2 1 10) (sut/logmean2 [1 10])))
    (t/is (m/delta-eq (sut/logmean-mean-value [1 10]) (sut/logmean2 1 10)))
    (t/is (m/delta-eq (sut/logmean-integral [1 10]) (sut/logmean2 1 10)))
    (t/is (m/delta-eq (sut/logmean-mean-value [0.1 100.5]) (sut/logmean2 0.1 100.5)))
    (t/is (m/delta-eq (sut/logmean-integral [0.1 100.5]) (sut/logmean2 0.1 100.5)))
    (t/is (m/delta-eq (sut/logmean-mean-value [0.1 0.10001]) (sut/logmean2 0.1 0.10001)))
    (t/is (m/delta-eq (sut/logmean-integral [0.1 0.10001]) (sut/logmean2 0.1 0.10001)))
    (t/testing "same values"
      (t/is (m/delta-eq 3.22 (sut/logmean2 3.22 3.22)))
      (t/is (m/delta-eq 3.22 (sut/logmean-integral [3.22 3.22])))))
  (t/testing "three values"
    (t/is (m/delta-eq (sut/logmean3-mean-value 1 10 100) (sut/logmean3-mean-value [1 10 100])))
    (t/is (m/delta-eq (sut/logmean3-integral 1 10 100) (sut/logmean3-integral [1 10 100])))
    (t/is (m/delta-eq (sut/logmean-mean-value [1 10 100]) (sut/logmean3-mean-value 1 10 100)))
    (t/is (m/delta-eq (sut/logmean-integral [1 10 100]) (sut/logmean3-integral 1 10 100)))
    (t/is (m/delta-eq (sut/logmean-mean-value [0.1 100.5 1.0e6]) (sut/logmean3-mean-value 0.1 100.5 1.0e6)))
    (t/is (m/delta-eq (sut/logmean-integral [0.1 100.5 1.0e6]) (sut/logmean3-integral 0.1 100.5 1.0e6)))
    (t/is (m/delta-eq (sut/logmean-mean-value [0.1 0.10001 0.10002]) (sut/logmean3-mean-value 0.1 0.10001 0.10002)))
    (t/is (m/delta-eq (sut/logmean-integral [0.1 0.10001 0.10002]) (sut/logmean3-integral 0.1 0.10001 0.10002)))
    (t/testing "same values"
      (t/is (m/delta-eq 3.22 (sut/logmean3-mean-value 3.22 3.22 3.22)))
      (t/is (m/delta-eq 3.22 (sut/logmean3-integral 3.22 3.22 3.22)))
      (t/is (m/delta-eq 3.22 (sut/logmean-integral [3.22 3.22 3.22])))))
  (t/testing "paper example"
    (t/is (m/delta-eq 73578.65538616560 (sut/logmean-integral (range 1 200001))))))

(t/deftest tied-values
  (doseq [{:keys [xs integral mean-value]} (:logmean (edn/read-string (slurp (io/resource "stats/tests_py_reference.edn"))))]
    (t/testing (str xs)
      (t/is (m/delta-eq integral (stats/logmean xs) 1.0e-12 1.0e-12))
      (t/is (m/delta-eq mean-value (stats/logmean xs {:method :mean-value}) 1.0e-12 1.0e-12))))
  (t/testing "limit of nearly tied values, any order"
    (doseq [f [sut/logmean3-integral sut/logmean3-mean-value]
            [x y z] [[1.0 1.0 2.0] [2.0 1.0 1.0] [1.0 2.0 1.0] [1.0 2.0 2.0]]]
      (t/is (m/delta-eq (f x y z) (f (* x (+ 1.0 1.0e-10)) y z) 1.0e-9))
      (t/is (= (f x y z) (f z y x) (f y x z)))))
  (t/testing "wide range"
    (t/is (m/valid-double? (sut/logmean3-integral 1.0e-300 1.0 1.0e300)))))
