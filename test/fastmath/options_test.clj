(ns fastmath.options-test
  (:require [fastmath.options :as sut]
            [clojure.test :as t]))

(t/deftest drop-nil-options
  (t/is (= {} (sut/drop-nil-options nil)))
  (t/is (= {} (sut/drop-nil-options {})))
  (t/is (= {:a false :b 0 :c ##Inf} (sut/drop-nil-options {:a false :b 0 :c ##Inf :d nil :e nil})) "false is not nil"))

(t/deftest invalid-option
  (t/is (= {:option :a :value 1 :expected "2"} (try (sut/invalid-option! :a 1 "2") (catch clojure.lang.ExceptionInfo e (ex-data e))))))
