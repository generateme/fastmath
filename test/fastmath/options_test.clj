(ns fastmath.options-test
  (:require [fastmath.options :as sut]
            [clojure.test :as t]))

(t/deftest drop-nil-options
  (t/is (= {} (sut/drop-nil-options nil)))
  (t/is (= {} (sut/drop-nil-options {})))
  (t/is (= {:a false :b 0 :c ##Inf} (sut/drop-nil-options {:a false :b 0 :c ##Inf :d nil :e nil})) "false is not nil"))

(t/deftest invalid-option
  (t/is (= {:option :a :value 1 :expected "2"} (try (sut/invalid-option! :a 1 "2") (catch clojure.lang.ExceptionInfo e (ex-data e))))))

(t/deftest significance-level
  (t/is (= 0.05 (sut/significance-level nil) (sut/significance-level 1/20) (sut/significance-level 0.05M)))
  (t/is (= [Double/MIN_VALUE 0.9999999999999999] (map sut/significance-level [Double/MIN_VALUE 0.9999999999999999])))
  (doseq [alpha [0 1 0.0 1.0 -0.1 2 ##NaN ##Inf "0.05" :a]]
    (t/is (= :alpha (:option (try (sut/significance-level alpha) (catch clojure.lang.ExceptionInfo e (ex-data e))))) (str alpha))))

(t/deftest require-equal-sizes
  (doseq [groups [nil [] [nil] [nil []] [[1]] [[1 2] [3 4]] [(double-array 2) (range 2) '(1 2)]]]
    (t/is (nil? (sut/require-equal-sizes groups)) (pr-str groups)))
  (doseq [[groups sizes] [[[[1] []] [1 0]] [[[] [1]] [0 1]] [[[1 2] [3 4] [5]] [2 2 1]]
                          [[[1 2] (repeat 1)] [2 3]]]]
    (t/is (= {:sizes sizes} (try (sut/require-equal-sizes groups) (catch clojure.lang.ExceptionInfo e (ex-data e)))))))
