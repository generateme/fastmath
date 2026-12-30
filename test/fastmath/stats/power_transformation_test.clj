(ns fastmath.stats.power-transformation-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.vector :as v]
            [fastmath.stats.fixtures :refer [seq-delta-eq]]))

;; box-cox-transformation / yeo-johnson-transformation / power-transformation /
;; modified-power-transformation. Reference: R car::bcPower/yjPower for the not-scaled forms.
;; :scaled? verified via a manual R reproduction of the documented Jacobian-rescaling formula
;; (Ecfun::BoxCox's own reference source). :negative? verified against the *original*
;; Bickel & Doksum (1981) formula sign(x)*|x|^lambda-1)/lambda (Pengfei Li's "Box-Cox
;; Transformation: An Overview", which explicitly attributes this exact formula to Bickel &
;; Doksum 1981) -- an initial manual R attempt used a different, superficially similar formula
;; (sign(x)*(|x|^lambda-1)/lambda, the convention some forecasting packages also label
;; "Bickel-Doksum"), which is a *different* named transformation, not what fastmath implements
;; or documents; confirmed fastmath matches the original 1981 paper's own formula, not a bug.
(def pt-x [0.5 1.2 2.3 3.1 4.8 5.5 6.2 7.9 8.1 9.3])

(def pt-xn [-3.2 -1.5 0.0 0.5 1.2 2.3 3.1 4.8 5.5 6.2])

(def pt-xn2 [-3.2 -1.5 0.5 1.2 2.3 3.1])

(t/deftest power-transformation-test
  (t/testing "box-cox-transformation, not-scaled (default) vs R car::bcPower"
    (t/is (seq-delta-eq (sut/box-cox-transformation pt-x 0.5)
                         [-0.5857864376 0.1908902300 1.0331501776 1.5213633723 2.3817804600
                          2.6904157598 2.9799598392 3.6213877290 3.6920997883 4.0991802728] 1.0e-6))
    (t/is (seq-delta-eq (sut/box-cox-transformation pt-x 0.0)
                         [-0.6931471806 0.1823215568 0.8329091229 1.1314021115 1.5686159179
                          1.7047480922 1.8245492921 2.0668627595 2.0918640617 2.2300144002] 1.0e-6)))
  (t/testing "box-cox-transformation, :scaled? true, vs manual R (Jacobian-rescaled) formula"
    (t/is (seq-delta-eq (sut/box-cox-transformation pt-x 0.5 {:scaled? true})
                         [-1.1187444279 0.3645652536 1.9731269456 2.9055244135 4.5487629058
                          5.1381996010 5.6911755742 6.9161849489 7.0512319852 7.8286808889] 1.0e-6))
    (t/is (seq-delta-eq (sut/box-cox-transformation pt-x 0.0 {:scaled? true})
                         [-2.5281835813 0.6649992661 3.0379509986 4.1266737027 5.7213664288
                          6.2178946376 6.6548572840 7.5386709199 7.6298606175 8.1337498740] 1.0e-6)))
  (t/testing "box-cox-transformation, :negative? true, vs the original Bickel & Doksum (1981) formula"
    (t/is (seq-delta-eq (sut/box-cox-transformation pt-xn2 0.5 {:negative? true})
                         [-5.5777087640 -4.4494897428 -0.5857864376 0.1908902300 1.0331501776 1.5213633723] 1.0e-6))
    (t/is (seq-delta-eq (sut/box-cox-transformation pt-xn2 0.0 {:negative? true})
                         [-1.4350845253 -0.9162907319 0.4054651081 0.7884573604 1.1939224685 1.4109869737] 1.0e-6)))
  (t/testing "yeo-johnson-transformation vs R car::yjPower"
    (t/is (seq-delta-eq (sut/yeo-johnson-transformation pt-xn 0.5)
                         [-5.0716257623 -1.9685647168 0.0 0.4494897428 0.9664793948 1.6331804249
                          2.0496913463 2.8166378315 3.0990195136 3.3665631460] 1.0e-6))
    (t/is (seq-delta-eq (sut/yeo-johnson-transformation pt-xn 2.0)
                         [-1.4350845253 -0.9162907319 0.0 0.6250000000 1.9200000000 4.9450000000
                          7.9050000000 16.3200000000 20.6250000000 25.4200000000] 1.0e-6))
    (t/is (seq-delta-eq (sut/yeo-johnson-transformation pt-xn 0.0)
                         [-8.3200000000 -2.6250000000 0.0 0.4054651081 0.7884573604 1.1939224685
                          1.4109869737 1.7578579176 1.8718021769 1.9740810260] 1.0e-6)))
  (t/testing "inverse round-trips (forward then :inverse? true recovers the original data)"
    (t/is (v/delta-eq pt-x (sut/box-cox-transformation (sut/box-cox-transformation pt-x 0.5) 0.5 {:inverse? true})))
    (let [gm (sut/geomean pt-x)]
      (t/is (v/delta-eq pt-x (sut/box-cox-transformation
                              (sut/box-cox-transformation pt-x 0.5 {:scaled? true})
                              0.5 {:scaled? gm :inverse? true}))))
    (t/is (v/delta-eq pt-xn2 (sut/box-cox-transformation
                              (sut/box-cox-transformation pt-xn2 0.5 {:negative? true})
                              0.5 {:negative? true :inverse? true})))
    (t/is (v/delta-eq pt-xn (sut/yeo-johnson-transformation
                             (sut/yeo-johnson-transformation pt-xn 0.5) 0.5 {:inverse? true}))))
  (t/testing "scaled inverse validation"
    ;; bug fixed this session (blame: implementation bug): inverting a :scaled? true (the
    ;; auto-compute-geometric-mean sentinel used by the forward transform) transformation threw
    ;; a raw ClassCastException ("Boolean cannot be cast to Number") instead of a clear error --
    ;; the geometric mean genuinely can't be recovered from already-transformed data, so the
    ;; caller must supply the actual numeric gm used forward; now throws an informative ex-info.
    (t/is (thrown-with-msg? clojure.lang.ExceptionInfo #"requires the actual numeric geometric mean"
                             (sut/box-cox-transformation [1.0] 0.5 {:scaled? true :inverse? true}))))
  (t/testing "power-transformation / modified-power-transformation (deprecated) delegate correctly"
    (t/is (= (sut/box-cox-transformation pt-x 0.5 {:scaled? true}) (sut/power-transformation pt-x 0.5)))
    (t/is (= (sut/box-cox-transformation pt-xn2 0.5 {:negative? true}) (sut/modified-power-transformation pt-xn2 0.5)))))

(t/deftest transformations
  (let [ys [0.24 0.61 1 1.88 11.86 29.46 84.07 164.82 247.68]
        ys- [-1 0.24 0.61 1 1.88 11.86 29.46 84.07 164.82 247.68]]
    (t/is (v/delta-eq (sut/box-cox-transformation ys 0.65)
                      [-0.9300129 -0.4227523  0.0000000  0.7804770  6.1394250 12.3319046 25.8838035
                       40.9374869 53.8112999]))
    (t/is (v/delta-eq (sut/box-cox-transformation ys- 0.65 {:alpha 2.0})
                      [0 1.06018885 1.331677747 1.603605588 2.175413313 6.95789528 12.93691302
                       26.30609562 41.27180377 54.10140563]))
    (t/is (v/delta-eq (sut/box-cox-transformation ys 0.65 {:scaled? true})
                      [-1.9941886  -0.9064904   0.0000000   1.6735450  13.1645181  26.4427989
                       55.5015817  87.7805795 115.3853705]))
    (t/is (v/delta-eq (sut/box-cox-transformation ys- 0.65 {:scaled? true :alpha 2.0})
                      [0 2.578237269 3.238461899 3.899753984 5.290313778 16.9206693 31.46083955
                       63.97290082 100.3674984 131.5673715]))
    (t/is (v/delta-eq (sut/box-cox-transformation ys- 0.65 {:negative? true})
                      [-3.0769230769230766 -0.9300128623708235 -0.4227522822458623 0.0 0.7804770384569027
                       6.139425022491503 12.33190461964338 25.883803510261142 40.937486879512214
                       53.8112999422251]))
    (t/is (v/delta-eq (sut/yeo-johnson-transformation ys- 0.65)
                      [-1.147497226 0.2308761917 0.5581765097 0.8756433781 1.521329444 6.554235326
                       12.63614713 26.09538393 41.10482174 53.95645486]))
    ;; same as Julia BoxCoxTrans
    (t/is (m/delta-eq (sut/box-cox-infer-lambda ys) 0.01235497))
    ;; same as Python Scipy
    (t/is (m/delta-eq (sut/yeo-johnson-infer-lambda ys-) -0.004272723))))

(t/deftest box-cox-negative-values-test
  (t/testing "a negative value without :negative? is NaN"
    (doseq [lambda [-1.0 0.0 1.0 2.0]
            :let [[x & xs] (sut/box-cox-transformation [-1 2 3] lambda)]]
      (t/is (m/nan? x))
      (t/is (= (sut/box-cox-transformation [2 3] lambda) xs))))
  (t/testing "inferred lambda and geometric mean"
    (t/is (m/nan? (sut/box-cox-infer-lambda [-1 2 3])))
    (t/is (every? m/nan? (sut/box-cox-transformation [-1 2 3])))
    (t/is (every? m/nan? (sut/box-cox-transformation [-1 2 3] 2.0 {:scaled? true}))))
  (t/testing "zero is a boundary, a shift and :negative? work"
    (t/is (= ##-Inf (first (sut/box-cox-transformation [0 2 3] 0.0))))
    (t/is (= [-1.0 1.0 2.0] (sut/box-cox-transformation [0 2 3] 1.0) (sut/box-cox-transformation [-1 1 2] 1.0 {:alpha 1.0})))
    (t/is (= [-2.0 1.0 2.0] (sut/box-cox-transformation [-1 2 3] 1.0 {:negative? true})))
    (t/is (m/valid-double? (sut/box-cox-infer-lambda [-1 2 3] nil {:negative? true})))))
