(ns fastmath.stats.hypothesis.location-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.stats.fixtures :refer [norm-xs seq-delta-eq]]))

;; t-test-one-sample / z-test-one-sample: reference R t.test(x, mu=5) (one-sample) for the
;; t-test, and a manual R z-test reimplementation (same stderr formula, qnorm/pnorm instead of
;; qt/pt) for the z-test, since R has no built-in one/two-sample z-test.
(t/deftest one-sample-t-z-test-test
  (t/testing "t-test-one-sample vs R t.test(x, mu=5)"
    (t/are [res k sides] (m/delta-eq res (get (sut/t-test-one-sample norm-xs {:mu 5.0 :sides sides}) k))
      1.1551049817 :t :two-sided
      0.2536493753 :p-value :two-sided
      0.1268246876 :p-value :one-sided-greater
      0.8731753124 :p-value :one-sided-less)
    (t/is (= 49 (:df (sut/t-test-one-sample norm-xs {:mu 5.0}))))
    (t/is (seq-delta-eq (:confidence-interval (sut/t-test-one-sample norm-xs {:mu 5.0}))
                         [4.6108999948 6.4411000052] 1.0e-6)))
  (t/testing "z-test-one-sample vs manual R (same stderr, qnorm/pnorm)"
    (let [{:keys [z p-value confidence-interval]} (sut/z-test-one-sample norm-xs {:mu 5.0})]
      (t/is (m/delta-eq 1.1551049817 z))
      (t/is (m/delta-eq 0.2480474384 p-value))
      (t/is (seq-delta-eq confidence-interval [4.6334914642 6.4185085358] 1.0e-6)))))

;; t-test-two-samples / z-test-two-samples / f-test: unequal-n groups (nx=40, ny=25), to
;; distinguish the pooled (:equal-variances? true) vs Welch/Satterthwaite (default) standard
;; error formulas (which happen to coincide algebraically when nx=ny, so an nx=ny fixture
;; wouldn't actually exercise the difference). Reference: R t.test(x,y)/t.test(x,y,var.equal=T)/
;; t.test(x,y,paired=T)/var.test(x,y) for the t/F tests; manual R z-test reimplementation
;; (same stderr formulas as the t-tests, qnorm/pnorm) for the z-tests.
(def two-sample-x [3.9 1.7 2.6 2.7 1.7 2.5 3.9 0.0 4.9 2.5 11.0 7.3 1.6 9.4 5.9 10.1 2.9 5.0 5.1 14.3
                   6.1 6.7 7.4 12.6 3.6 3.7 6.4 1.7 9.7 9.3 5.8 7.9 7.4 5.8 2.8 10.5 3.6 2.2 2.7 0.0])

(def two-sample-y [5.1 3.2 4.0 6.1 2.9 3.5 7.2 1.1 6.8 4.4 10.3 8.1 2.0 8.9 6.4 9.2 3.5 5.8 6.0 13.1
                   6.9 7.5 8.0 11.8 4.1])

;; n=50, paired 1:1 with norm-xs, for the paired-test / f-test cases below (which need equal-n
;; samples).
(def ph-y [5.1 3.2 4.0 6.1 2.9 3.5 7.2 1.1 6.8 4.4 10.3 8.1 2.0 8.9 6.4 9.2 3.5 5.8 6.0 13.1
           6.9 7.5 8.0 11.8 4.1 4.5 6.9 2.4 8.9 9.9 6.2 8.5 7.9 6.3 3.4 9.8 4.2 2.9 3.3 1.4
           7.8 3.9 8.3 4.2 7.1 5.9 7.7 8.6 5.0 8.7])

(t/deftest two-sample-t-z-f-test-test
  (t/testing "t-test-two-samples: Welch (default) vs R t.test(x,y)"
    (let [{:keys [t df p-value confidence-interval]} (sut/t-test-two-samples two-sample-x two-sample-y)]
      (t/is (m/delta-eq -1.0625991202 t))
      (t/is (m/delta-eq 56.8024865621 df))
      (t/is (m/delta-eq 0.2924606052 p-value))
      (t/is (seq-delta-eq confidence-interval [-2.4908862895 0.7638862895] 1.0e-6))))
  (t/testing "t-test-two-samples: Student (:equal-variances? true) vs R t.test(x,y,var.equal=TRUE)"
    (let [{:keys [t df p-value confidence-interval]} (sut/t-test-two-samples two-sample-x two-sample-y
                                                                              {:equal-variances? true})]
      (t/is (m/delta-eq -1.0256630948 t))
      (t/is (m/delta-eq 63.0 df))
      (t/is (m/delta-eq 0.3089725590 p-value))
      (t/is (seq-delta-eq confidence-interval [-2.5458916812 0.8188916812] 1.0e-6))))
  (t/testing "t-test-two-samples: paired vs R t.test(x,y,paired=TRUE) (nx=ny=50 fixture)"
    (let [{:keys [t df p-value confidence-interval]} (sut/t-test-two-samples norm-xs ph-y {:paired? true})]
      (t/is (m/delta-eq -5.4948149937 t))
      (t/is (= 49 df))
      (t/is (m/delta-eq 1.3903E-6 p-value 1.0e-9))
      (t/is (seq-delta-eq confidence-interval [-0.9095709136 -0.4224290864] 1.0e-6))))
  (t/testing "z-test-two-samples: Welch-stderr vs manual R z-test"
    (let [{:keys [z p-value confidence-interval]} (sut/z-test-two-samples two-sample-x two-sample-y)]
      (t/is (m/delta-eq -1.0625991202 z))
      (t/is (m/delta-eq 0.2879637862 p-value))
      (t/is (seq-delta-eq confidence-interval [-2.4562256747 0.7292256747] 1.0e-6))))
  (t/testing "z-test-two-samples: pooled-stderr (:equal-variances? true) vs manual R z-test"
    (let [{:keys [z p-value confidence-interval]} (sut/z-test-two-samples two-sample-x two-sample-y
                                                                           {:equal-variances? true})]
      (t/is (m/delta-eq -1.0256630948 z))
      (t/is (m/delta-eq 0.3050504157 p-value))
      (t/is (seq-delta-eq confidence-interval [-2.5135826725 0.7865826725] 1.0e-6))))
  (t/testing "f-test vs R var.test(x,y) (nx=ny=50 fixture)"
    (t/are [res k sides] (m/delta-eq res (get (sut/f-test norm-xs ph-y {:sides sides}) k))
      1.4052907085 :F :two-sided
      0.2372174573 :p-value :two-sided
      0.1186087286 :p-value :one-sided-greater)
    (t/is (seq-delta-eq (:confidence-interval (sut/f-test norm-xs ph-y))
                         [0.7974689881 2.4763871751] 1.0e-6))
    (t/is (seq-delta-eq (:confidence-interval (sut/f-test norm-xs ph-y {:sides :one-sided-greater}))
                         [0.8743233506 ##Inf] 1.0e-6))))

;; reference: the formulas in R, pnorm and qnorm, digits = 15
(t/deftest z-test-known-sd-test
  (let [xs [5.1 4.9 5.6 5.4] ys [4.2 4.8 5.0]
        error (fn [f] (:option (try (f) nil (catch clojure.lang.ExceptionInfo e (ex-data e)))))]
    (t/testing "one sample"
      (let [{:keys [z stat p-value confidence-interval stderr sd]} (sut/z-test-one-sample xs {:mu 5 :sd 0.5})]
        (t/is (m/delta-eq 1.0 z))
        (t/is (= z stat))
        (t/is (m/delta-eq 0.317310507862914 p-value))
        (t/is (seq-delta-eq confidence-interval [4.76000900386499 5.73999099613501] 1.0e-13))
        (t/is (= [0.25 0.5] [stderr sd])))
      (t/is (m/delta-eq 0.158655253931457 (:p-value (sut/z-test-one-sample xs {:mu 5 :sd 0.5 :sides :greater}))))
      (t/is (= (sut/z-test-one-sample xs) (sut/z-test-one-sample xs {:sd nil})))
      (t/is (not (contains? (sut/z-test-one-sample xs) :sd))))
    (t/testing "a single value and constant data"
      (t/is (= 2.0 (:z (sut/z-test-one-sample [3] {:mu 1 :sd 1})) (:z (sut/z-test-one-sample [2 2 2 2] {:mu 1 :sd 1}))))
      (t/is (thrown? clojure.lang.ExceptionInfo (sut/z-test-one-sample [2 2 2 2])))
      (t/is (= 0.0 (:z (sut/z-test-one-sample [1.0e17] {:mu 1.0e17 :sd 1.0}))) "the spread is small against the mean"))
    (t/testing "two samples"
      (let [{:keys [z p-value confidence-interval stderr sd] :as res} (sut/z-test-two-samples xs ys {:mu 0.1 :sd [0.5 0.8]})]
        (t/is (m/delta-eq 0.525198375219624 stderr))
        (t/is (m/delta-eq 0.920287183164296 z))
        (t/is (m/delta-eq 0.357422705000921 p-value))
        (t/is (seq-delta-eq confidence-interval [-0.446036566836084 1.61270323350275] 1.0e-13))
        (t/is (= [0.5 0.8] sd))
        (t/is (not (contains? res :equal-variances?))))
      (doseq [sd [0.5 [0.5 0.5]] equal-variances? [true false nil]]
        (t/is (m/delta-eq 0.126630457947617 (:p-value (sut/z-test-two-samples xs ys {:sd sd :equal-variances? equal-variances?})))))
      (t/is (= 2.0 (:z (sut/z-test-two-samples [3] [1] {:sd (m/sqrt 0.5)}))) "single values")
      (t/is (thrown? clojure.lang.ExceptionInfo (sut/z-test-two-samples [3] [1])))
      (t/is (thrown? clojure.lang.ExceptionInfo (sut/z-test-two-samples [] [1] {:sd 1}))))
    (t/testing "paired: the standard deviation of the differences"
      (t/is (= (:z (sut/z-test-one-sample (map - [5 6 8] [4 4 5]) {:sd 2}))
               (:z (sut/z-test-two-samples [5 6 8] [4 4 5] {:paired? true :sd 2}))))
      (t/is (= :sd (error #(sut/z-test-two-samples [5 6 8] [4 4 5] {:paired? true :sd [1 2]})))))
    (t/testing "invalid values"
      (doseq [sd [0 -1 ##NaN ##Inf "1" :a [1 1]]]
        (t/is (= :sd (error #(sut/z-test-one-sample xs {:sd sd}))) (pr-str sd)))
      (doseq [sd [0 -1 ##NaN ##Inf "1" [1] [1 2 3] [] [1 0] [1 nil]]]
        (t/is (= :sd (error #(sut/z-test-two-samples xs ys {:sd sd}))) (pr-str sd))))))
