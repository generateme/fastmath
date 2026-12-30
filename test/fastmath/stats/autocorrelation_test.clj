(ns fastmath.stats.autocorrelation-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.stats.fixtures :refer [py-reference seq-delta-eq]]))

;; acf / pacf / acf-ci / pacf-ci: reference R base acf()/pacf() (type="correlation"), and a
;; manual R reproduction of the CI formulas -- flat white-noise band qnorm(0.975)/sqrt(n), and
;; acf-ci's :cis cumulative Bartlett band qnorm(0.975)/sqrt(n) * sqrt(2*cumsum(r^2)-1) one lag later.
(def ts-data [2.0 4.0 3.0 6.0 5.0 8.0 7.0 9.0 10.0 8.0 7.0 9.0 11.0 10.0 12.0 13.0 11.0 14.0 13.0 15.0])

(t/deftest acf-pacf-test
  (t/testing "acf matches R acf(x, type=\"correlation\")"
    (t/is (seq-delta-eq (sut/acf ts-data 10)
                         [1.0 0.70425843 0.61510427 0.40121809 0.33545118 0.16385695
                          0.09243812 0.02667121 -0.06423699 -0.06101150 -0.09052816]
                         1.0e-6)))
  (t/testing "acf: sequence-of-lags arity picks the same values out of the full sequence"
    (t/is (= [1.0 0.6151042681738454 0.16385694796336 -0.09052816215162739]
             (sut/acf ts-data [0 2 5 10]))))
  (t/testing "acf: 1-arity form defaults to lags 0..(dec (count data))"
    (t/is (= 20 (count (sut/acf ts-data)))))
  (t/testing "pacf matches R pacf(x) (lag 0 is always 0.0, R's pacf omits it)"
    (t/is (seq-delta-eq (sut/pacf ts-data 10)
                         [0.0 0.704258429 0.236348394 -0.201822500 0.066873071 -0.143192059
                          -0.041601440 0.060101533 -0.164169657 0.104372101 -0.002817981]
                         1.0e-6)))
  (t/testing "acf-ci / pacf-ci: :ci matches the flat white-noise band qnorm(0.975)/sqrt(n)"
    (t/is (m/delta-eq 0.43826127028829076 (:ci (sut/acf-ci ts-data 10))))
    (t/is (m/delta-eq 0.43826127028829076 (:ci (sut/pacf-ci ts-data 10)))))
  (t/testing "acf-ci: :cis matches the cumulative Bartlett formula, the band at lag k uses the lags below k"
    (t/is (seq-delta-eq (:cis (sut/acf-ci ts-data 10))
                         [0.0 0.4382613 0.6185480 0.7265979 0.7679731 0.7956190 0.8020746
                          0.8041182 0.8042881 0.8052729 0.8061603]
                         1.0e-6))))

;; durbin-watson: reference computed two independent ways in R -- the manual formula
;; sum(diff(rs)^2)/sum(rs^2), and the car::durbinWatsonTest(rs) package function.
(t/deftest durbin-watson-test
  (t/is (m/delta-eq 2.666486486486486
                     (sut/durbin-watson [2.1 -0.5 1.3 -1.8 0.2 0.9 -1.1 2.4 -0.3 1.0]))))

(t/deftest acf-ci-bartlett-test
  (doseq [{:keys [x lags acf band]} (:bartlett @py-reference)
          :let [res (sut/acf-ci x lags)]]
    (t/is (seq-delta-eq acf (:acf res) 1.0e-12))
    (t/is (seq-delta-eq band (:cis res) 1.0e-12))
    (t/is (m/delta-eq (:ci res) (second (:cis res))) "the band at lag 1 is the white noise band"))
  (let [x [1 3 2 5 4 6 5 8 7 9]
        res (sut/acf-ci x 5)]
    (t/testing "lags as a sequence: any order, repeated, none"
      (doseq [lags [[3 1 0] [2 2] [5] [] '(1 4)]
              :let [selected (sut/acf-ci x lags)]]
        (t/is (= (map #(nth (:acf res) %) lags) (:acf selected)))
        (t/is (= (map #(nth (:cis res) %) lags) (:cis selected)))))
    (t/is (= [[1.0] [0.0]] (map (sut/acf-ci x 0) [:acf :cis])))
    (t/is (= [0.0] (sut/pacf x 0) (:pacf (sut/pacf-ci x 0))))
    (t/is (= (take 2 (sut/pacf x 3)) (sut/pacf x 1)))))
