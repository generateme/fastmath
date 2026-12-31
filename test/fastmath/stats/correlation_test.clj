(ns fastmath.stats.correlation-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.vector :as v]
            [fastmath.stats.fixtures :refer [mtcars]]))

;; covariance/correlation family, incl. matrix forms
;; reference values from R on mtcars$mpg vs $cyl (pairwise) and mpg/cyl/hp (matrix forms):
;; cov(), cor(method="pearson"/"spearman"/"kendall"); kendall confirmed to match R's default
;; tau-b convention (ties present in cyl)
(t/deftest correlation-covariance-test
  (let [mpg (mtcars :mpg) cyl (mtcars :cyl) hp (mtcars :hp)]
    (t/is (m/delta= -9.1723790323 (sut/covariance mpg cyl)))
    (t/is (= (sut/covariance mpg cyl) (sut/covariance [mpg cyl])) "2-seq-wrapped arity")
    (t/is (m/delta= -0.8521619594 (sut/correlation mpg cyl)))
    (t/is (m/delta= -0.8521619594 (sut/pearson-correlation mpg cyl)))
    (t/is (m/delta= -0.9108013109 (sut/spearman-correlation mpg cyl)))
    (t/is (m/delta= -0.7953134086 (sut/kendall-correlation mpg cyl)) "R's default tau-b, ties present in cyl")
    (t/testing "matrix forms (mpg, cyl, hp)"
      (let [vss [mpg cyl hp]]
        (t/is (v/delta-eq [36.32410282 -9.17237903 -320.73205645] (first (sut/covariance-matrix vss))))
        (t/is (v/delta-eq [-9.17237903 3.18951613 101.93145161] (second (sut/covariance-matrix vss))))
        (t/is (v/delta-eq [1.0 -0.85216196 -0.77616837] (first (sut/correlation-matrix vss))))
        (t/is (v/delta-eq [-0.85216196 1.0 0.83244745] (second (sut/correlation-matrix vss))))
        (t/is (v/delta-eq [1.0 -0.79531341 -0.74281251] (first (sut/correlation-matrix vss :kendall))))
        (t/is (every? true? (map v/delta-eq (sut/correlation-matrix vss) (sut/coefficient-matrix vss)))
              "coefficient-matrix defaults to pearson-correlation (symmetric?=true caches/mirrors one
               computed value per pair, symmetric?=false computes each direction independently --
               both correct, differing only in the last ULP for a non-perfectly-symmetric measure-fn)")))))

(t/deftest different-lengths-test
  (doseq [f [sut/covariance sut/correlation]
          [xs ys] [[[1 2] [1 2 3]] [[1 2 3] [1 2]] [[1] []] [[1 2 3] (range)]]]
    (t/is (thrown? clojure.lang.ExceptionInfo (f xs ys)))
    (t/is (thrown? clojure.lang.ExceptionInfo (f [xs ys])))))
