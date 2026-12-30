(ns fastmath.facade-test
  (:require [fastmath.facade :as sut]
            [fastmath.stats.descriptive :as descriptive]
            [fastmath.solver.brent :as brent]
            [clojure.test :as t]))

(sut/export descriptive/mean descriptive/second-moment descriptive/estimation-strategies-list brent/brent)

(t/deftest exported-vars
  (doseq [[exported original] {#'mean #'descriptive/mean #'second-moment #'descriptive/second-moment
                               #'estimation-strategies-list #'descriptive/estimation-strategies-list #'brent #'brent/brent}
          :let [properties (juxt :name :doc :deprecated :arglists :file :line :column)]]
    (t/is (identical? @exported @original))
    (t/is (= (properties (meta exported)) (properties (meta original)))))
  (t/is (= 'double (:tag (meta (first (:arglists (meta #'mean)))))) "primitive hints")
  (t/is (= 'fastmath.facade-test (ns-name (:ns (meta #'mean))))))
