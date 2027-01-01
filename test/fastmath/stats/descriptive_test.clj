(ns fastmath.stats.descriptive-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.vector :as v]
            [fastmath.grid :as grid]
            [fastmath.stats.bins :as bins]
            [fastmath.random :as r]
            [fastmath.stats.fixtures :refer [mtcars seq-delta-eq]]))

;; basic
;; reference values from R: min(mtcars$mpg), max(mtcars$mpg), sum(mtcars$mpg)
(t/deftest basic-test
  (t/are [f res] (m/delta= res (f (mtcars :mpg)))
    sut/minimum 10.4
    sut/maximum 33.9
    sut/sum 642.9)
  (t/testing "sum compensation methods"
    (t/testing "cancellation-then-regrowth: classic Kahan does not recover, Neumaier/Klein do"
      ;; true sum = 2.0, confirmed via Python's math.fsum([1e16, 1.0, -1e16, 1.0])
      (let [xs [1e16 1.0 -1e16 1.0]]
        (t/is (m/delta-eq 1.0 (sut/sum xs)) "plain summation loses both +1.0 terms")
        (t/is (m/delta-eq 1.0 (sut/sum xs :kahan))
              "classic Kahan's compensation term is itself swallowed by the -1e16 cancellation step (textbook limitation motivating Neumaier's variant), not a fastmath bug")
        (t/is (m/delta-eq 2.0 (sut/sum xs :neumayer)))
        (t/is (m/delta-eq 2.0 (sut/sum xs :klein)))))
    (t/testing "many sub-ulp increments: all three compensated methods recover, plain does not"
      ;; true sum = 1.000000000001, confirmed via Python's math.fsum([1.0] + [1e-16]*10000)
      (let [ys (into [1.0] (repeat 10000 1e-16))]
        (t/is (m/delta-eq 1.0 (sut/sum ys)) "plain summation: each 1e-16 increment is below 1.0's ulp")
        (t/is (m/delta-eq 1.000000000001 (sut/sum ys :kahan)))
        (t/is (m/delta-eq 1.000000000001 (sut/sum ys :neumayer)))
        (t/is (m/delta-eq 1.000000000001 (sut/sum ys :klein)))))))

;; percentiles / quantiles
;; reference values from R: quantile(mtcars$mpg, probs, type=1:9), one per Hyndman-Fan
;; estimation strategy (fastmath's :r1..:r9); weighted-quantile reference values from R:
;; spatstat.geom::weighted.quantile(vs, w=ws, probs, type=4) for :linear, type=1 for :step
(def qprobs [10.0 25.0 50.0 75.0 90.0])

(t/deftest percentiles-quantiles-test
  (t/testing "percentile matches R's quantile() for all 9 Hyndman-Fan types, :legacy == :r6"
    (t/are [strategy res] (v/delta-eq res (mapv #(sut/percentile (mtcars :mpg) % strategy) qprobs))
      :r1     [14.3 15.2 19.2 22.8 30.4]
      :r2     [14.3 15.35 19.2 22.8 30.4]
      :r3     [13.3 15.2 19.2 22.8 30.4]
      :r4     [13.5 15.2 19.2 22.8 29.78]
      :r5     [14.0 15.35 19.2 22.8 30.4]
      :r6     [13.6 15.275 19.2 22.8 30.4]
      :r7     [14.34 15.425 19.2 22.8 30.09]
      :r8     [13.866666666666667 15.325 19.2 22.8 30.4]
      :r9     [13.9 15.331249999999999 19.2 22.8 30.4]
      :legacy [13.6 15.275 19.2 22.8 30.4]))
  (t/testing "boundary: p=0/p=100 equal minimum/maximum regardless of strategy"
    (t/is (m/delta= 10.4 (sut/percentile (mtcars :mpg) 0.0)))
    (t/is (m/delta= 33.9 (sut/percentile (mtcars :mpg) 100.0)))
    (t/is (m/delta= 33.9 (sut/percentile (mtcars :mpg) 100.0 :r7))))
  (t/testing "quantile (0.0-1.0 scale) agrees with percentile (0-100 scale)"
    (t/are [q] (m/delta= (sut/percentile (mtcars :mpg) (* q 100.0) :r7)
                         (sut/quantile (mtcars :mpg) q :r7))
      0.1 0.25 0.5 0.75 0.9))
  (t/testing "percentiles/quantiles (vector forms) agree with repeated single-value calls"
    (t/is (= (mapv #(sut/percentile (mtcars :mpg) % :r7) qprobs)
             (sut/percentiles (mtcars :mpg) qprobs :r7)))
    (t/is (= (mapv #(sut/quantile (mtcars :mpg) % :r7) [0.1 0.25 0.5 0.75 0.9])
             (sut/quantiles (mtcars :mpg) [0.1 0.25 0.5 0.75 0.9] :r7)))
    (t/is (= (sut/percentiles (mtcars :mpg)) (sut/percentiles (mtcars :mpg) [25 50 75 100]))
          "default probs")
    (t/is (= (sut/quantiles (mtcars :mpg)) (sut/quantiles (mtcars :mpg) [0.25 0.5 0.75 1.0]))
          "default quantiles"))
  (t/testing "median"
    (t/is (m/delta= 19.2 (sut/median (mtcars :mpg))) "R: median(mtcars$mpg)")
    (t/is (m/delta= 19.2 (sut/median (mtcars :mpg) :r7))
          "default (:legacy) agrees with R's type=7 default here")
    (t/is (m/delta= (sut/percentile (mtcars :mpg) 50.0) (sut/median (mtcars :mpg)))))
  (t/testing "median-3"
    (t/are [a b c res] (m/delta= res (sut/median-3 a b c))
      1.0 2.0 3.0 2.0
      3.0 1.0 2.0 2.0
      2.0 3.0 1.0 2.0
      5.0 5.0 1.0 5.0
      -1.0 -5.0 -3.0 -3.0))
  (t/testing "weighted quantiles, R: spatstat.univar::weighted.quantile types 4, 1, 2"
    (let [vs [2.0 5.0 3.0 8.0 1.0 9.0 4.0]
          ws [1.0 2.0 0.5 1.5 3.0 1.0 2.0]]
      (t/are [method res] (v/delta-eq res (sut/wquantiles vs ws [0.1 0.25 0.5 0.75 0.9] method))
        :linear [1.0 1.0 3.5 4.875 7.8]
        :step   [1.0 1.0 4.0 5.0 8.0]
        :average [1.0 1.0 4.0 5.0 8.0])
      (t/is (m/delta= 3.5 (sut/wmedian vs ws)) "0.5 quantile, :linear")
      (t/is (= (sut/wquantiles vs ws) (sut/wquantiles vs ws [0.25 0.5 0.75 1.0]))
            "default probs")
      (t/is (= (sut/wquantiles vs ws [0.1 0.25 0.5 0.75 0.9])
               (mapv #(sut/wquantile vs ws %) [0.1 0.25 0.5 0.75 0.9]))
            "vector form agrees with repeated single-value calls"))))

;; means
;; reference values from R: mean(carb), exp(mean(log(carb))), 1/mean(1/carb), mean(carb^p)^(1/p)
(def wts [1.0 3 0.5 1.5 1 2 2.5 1 1 3 4 2 1 1 2 3 1 1 2 1 1 2 1 1 1 2 1 1 1 1 1 2])

(t/deftest means-test
  (t/are [f res] (m/delta= res (f (mtcars :carb)))
    sut/mean 2.8125
    sut/geomean 2.395987
    sut/harmean 2.026385)
  (t/are [power res] (m/delta= res (sut/powmean (mtcars :carb) power))
    -10.0 1.163977
    -1.0 2.026385
    0.0 2.395987
    0.1 2.43644
    0.5 2.60179
    1.0 2.8125
    2.0 3.230712
    10.0 5.69326)
  (t/testing "weighted mean and power mean"
    ;; reference: R weighted.mean(mtcars$mpg, wts), weighted.mean(mtcars$mpg^p, wts)^(1/p)
    (t/is (m/delta= 19.3484848485 (sut/mean (mtcars :mpg) wts)))
    (t/is (m/delta= 20.1893136049 (sut/powmean (mtcars :mpg) wts 2.0)))
    (t/is (m/delta= 17.7101894299 (sut/powmean (mtcars :mpg) wts -1.0))))
  (t/testing "wmean (deprecated, delegates to mean)"
    (t/is (= (sut/mean (mtcars :mpg)) (sut/wmean (mtcars :mpg))))
    (t/is (= (sut/mean (mtcars :mpg) wts) (sut/wmean (mtcars :mpg) wts))))
  (t/testing "logmean"
    ;; 2-value case is the classical closed form L(x,y)=(x-y)/(ln x - ln y);
    ;; reference: R (30-20)/(log(30)-log(20))
    (t/is (m/delta-eq 24.663034623 (sut/logmean [30 20])))
    ;; paper (n=200000 case; algorithm-internal-consistency coverage lives in
    ;; test/fastmath/stats/logmean_test.clj, out of this audit's scope)
    (t/is (m/delta-eq 73578.65538616560 (sut/logmean (range 1 200001))))
    (t/is (m/nan? (sut/logmean nil)))
    (t/is (m/== 1.0123 (sut/logmean [1.0123])))
    (t/is (m/== (sut/logmean [4 2]) (m// 2.0 m/M_LN2)))))

;; deviations
;; reference values from R: var/sd (+ n/(n-1) rescale for population variant),
;; sd(x)/mean(x), mad(x, constant=1), mean(abs(x-center)), sd(x)/sqrt(n)
(t/deftest deviations-test
  (t/are [f res] (m/delta= res (f (mtcars :drat)))
    sut/population-variance 0.2769476
    sut/variance 0.2858814
    sut/population-stddev 0.5262581
    sut/stddev 0.5346787
    sut/variation 0.1486638
    sut/mean-absolute-deviation 0.4532422
    sut/median-absolute-deviation 0.475
    sut/sem 0.09451874)
  (let [d (mtcars :drat)]
    (t/is (m/delta= 0.4459375 (sut/mean-absolute-deviation d (sut/median d))))
    (t/is (m/delta= 3.5965625 (sut/mean-absolute-deviation d 0.0)))
    (t/is (m/delta= 0.465 (sut/median-absolute-deviation d (sut/mean d))))
    (t/is (m/delta= 0.46 (sut/median-absolute-deviation d nil :r1)))
    (t/is (m/delta= 3.695 (sut/median-absolute-deviation d 0))))
  (t/testing "weighted variance/stddev, population (biased) and sample (unbiased)"
    ;; reference values from R Hmisc::wtd.var(x, w, method="ML") (population) and
    ;; method="unbiased" (sample), cross-checked against the manual formula
    ;; sum(w*(x-mu)^2)/sum(w) resp. /(sum(w)-1)
    (let [wx [21.0 22.8 18.7 24.4 14.3 19.2 17.8]
          ww [2.0 1 3 0.5 2.5 1 1]]
      (t/is (m/delta= 8.462995867768592 (sut/population-wvariance wx ww)))
      (t/is (m/delta= 9.309295454545452 (sut/wvariance wx ww)))
      (t/is (m/delta= 2.9091228691426205 (sut/population-wstddev wx ww)))
      (t/is (m/delta= 3.0511138055709184 (sut/wstddev wx ww))))))

;; extent family (mean/median +/- dispersion, percentile/quantile pairs, Tukey fences, HPDI)
;; reference values from R on mtcars$mpg: mean(x)+/-sd(x), median(x)+/-mad(x,constant=1),
;; mean(x)+/-sd(x)/sqrt(n), quantile(x, type=6) (== :legacy, see Percentiles & Quantiles group),
;; Tukey fences/adjacent-values from Q1/Q3 (type=6) +/- 1.5*IQR / 3*IQR, and a from-scratch R
;; reimplementation of the HPDI sliding-window-of-width-`gap`-order-statistics algorithm
(t/deftest extent-family-test
  (let [mpg (mtcars :mpg)]
    (t/is (v/delta-eq [14.0636769479 26.1175730521 20.090625] (sut/stddev-extent mpg)))
    (t/is (v/delta-eq [15.55 22.85 19.2] (sut/mad-extent mpg)))
    (t/is (v/delta-eq [19.0252010406 21.1560489594 20.090625] (sut/sem-extent mpg)))
    (t/is (v/delta-eq [15.275 22.8 19.2] (sut/percentile-extent mpg)))
    (t/is (v/delta-eq [15.275 22.8 19.2] (sut/quantile-extent mpg)))
    (t/is (= {25.0 15.274999999999999 75.0 22.8} (sut/pi mpg)))
    (t/is (v/delta-eq [15.275 22.8 19.2] (sut/pi-extent mpg)))
    (t/is (v/delta-eq [10.4 32.4 19.2] (sut/hpdi-extent mpg)) "size=0.95, gap=30 order statistics")
    (t/is (m/delta= 7.525 (sut/iqr mpg)))
    (t/is (v/delta-eq [3.9875 34.0875 19.2] (sut/inner-fence-extent mpg)))
    (t/is (v/delta-eq [-7.3 45.375 19.2] (sut/outer-fence-extent mpg)))
    (t/is (m/delta= 23.5 (sut/span mpg)))
    (t/is (v/delta-eq [10.4 33.9 20.090625] (sut/extent mpg)))
    (t/is (= [10.4 33.9] (sut/extent mpg false)) "mean? = false")
    (t/testing "adjacent-values clips to nearest in-fence data value, distinct from the fence thresholds"
      ;; mtcars$mpg has no outliers beyond the inner fence, so adjacent-values == min/max there
      ;; (already checked above); this dataset has a real outlier (50) to exercise the clip
      (t/is (v/delta-eq [10.4 33.9 19.2] (sut/adjacent-values mpg))
            "no outliers here: LAV/UAV == min/max")
      (t/is (= [2.0 8.0 5.0] (sut/adjacent-values [2.0 3 4 4 5 5 5 6 6 7 8 50]))
            "outlier (50) correctly excluded from UAV"))))

;; outliers
;; same inner-fence definition and reference values as adjacent-values, above (Extent Range group)
(t/deftest outliers-test
  (let [xout [2.0 3 4 4 5 5 5 6 6 7 8 50]]
    (t/is (= '(50.0) (sut/outliers xout)) "fence [-0.125, 10.875] (type=6/:legacy Q1,Q3)")
    (t/is (= '(2.0 3.0 4.0 4.0 5.0 5.0 5.0 6.0 6.0 7.0 8.0) (sut/remove-outliers xout)))
    (t/is (= (count xout) (+ (count (sut/outliers xout)) (count (sut/remove-outliers xout))))
          "outliers and remove-outliers partition vs"))
  (t/testing "mtcars$mpg has no outliers beyond its inner fence (see Extent Range group)"
    (t/is (empty? (sut/outliers (mtcars :mpg))))
    (t/is (= 32 (count (sut/remove-outliers (mtcars :mpg)))))))

;; ci, stats-map, bootstrap, bootstrap-ci
;; reference values from R on mtcars$mpg: ci <-> t.test(mpg)$conf.int (mean +/- qt(1-alpha/2,
;; n-1)*sd/sqrt(n)); stats-map's 24 keys cross-checked against the already-R-verified
;; primitives from earlier groups (Core Extremes & Sum, Percentiles & Quantiles, Variance &
;; Dispersion, Extent Range Family, Outliers, Mode), plus fresh e1071::skewness/kurtosis
;; (type=2) and DescTools::Mode values; bootstrap (deprecated, stochastic) checked
;; structurally, not by value; bootstrap-ci (deprecated, stochastic) checked for statistical
;; consistency against an independent R replication of the same basic/pivotal-bootstrap
;; procedure at N=20000 resamples -- exact agreement isn't expected (two independently-seeded
;; Monte Carlo runs), a tolerance of ~1% of the mean is used, and the deterministic `mean`
;; component (the third vector element) is checked exactly
(t/deftest ci-bootstrap-stats-map-test
  (t/testing "ci: Student's t-distribution CI for the mean"
    (t/is (v/delta-eq [17.917678508746246 22.263571491253753 20.090625] (sut/ci (mtcars :mpg))))
    (t/is (= (sut/ci (mtcars :mpg)) (sut/ci (mtcars :mpg) 0.05)) "default alpha == 0.05"))
  (t/testing "stats-map: all 24 keys, cross-checked against already-verified primitives + R"
    (let [m (sut/stats-map (mtcars :mpg))]
      (t/are [k v] (m/delta= v (k m))
        :Size 32
        :Min 10.4
        :Max 33.9
        :Range 23.5
        :Mean 20.090625
        :Median 19.2
        :Mode 10.4
        :Q1 15.275
        :Q3 22.8
        :Total 642.9
        :SD 6.026948052089105
        :Variance 36.32410282258065
        :MAD 3.65
        :SEM 1.0654239593728148
        :LAV 10.4
        :UAV 33.9
        :IQR 7.525
        :LOF -7.3
        :UOF 45.375
        :LIF 3.9875
        :UIF 34.0875
        :Kurtosis -0.0220062914
        :Skewness 0.6723771376)
      (t/is (empty? (:Outliers m)))))
  (t/testing "bootstrap (deprecated): structural properties, not exact values (stochastic)"
    (let [mpg-set-d (set (map double (mtcars :mpg)))
          samples (sut/bootstrap (mtcars :mpg) 50)]
      (t/is (= 50 (count samples)))
      (t/is (every? #(= 32 (count %)) samples) "default size == input count")
      (t/is (every? (fn [s] (every? mpg-set-d s)) samples)
            "every resampled value is drawn from the original data")
      (t/is (every? #(= 5 (count %)) (sut/bootstrap (mtcars :mpg) 10 5)) "explicit size")))
  (t/testing "bootstrap-ci (deprecated): statistical consistency vs. an independent R
              replication of the same basic-bootstrap procedure at N=20000, not exact match"
    (let [[lo hi mn] (sut/bootstrap-ci (mtcars :mpg) 0.98 20000)]
      (t/is (m/delta= 20.090625 mn) "the deterministic mean component matches exactly")
      (t/is (m/delta-eq 17.94375 lo 0.2) "R replication: 17.94375, generous MC tolerance")
      (t/is (m/delta-eq 22.1875 hi 0.2) "R replication: 22.1875, generous MC tolerance"))))

;; standardize/robust-standardize/demean/rescale
;; reference values from R on mtcars$mpg: standardize <-> scale(x); robust-standardize <->
;; (x-median)/mad(x,constant=1), and with q: (x-median)/abs(quantile(1-q)-quantile(q)),
;; type=6; demean <-> x-mean(x); rescale <-> linear map from [min,max] to [low,high]
(t/deftest scaling-standardization-test
  (let [mpg (mtcars :mpg)
        first5 (fn [s] (take 5 s))]
    (t/is (v/delta-eq [0.15088482 0.15088482 0.44954345 0.21725341 -0.23073453] (first5 (sut/standardize mpg))))
    (t/is (m/delta-eq 0.0 (sut/sum (sut/standardize mpg)) 1.0e-10))
    (t/is (m/delta-eq 1.0 (sut/stddev (sut/standardize mpg))))
    (t/is (v/delta-eq [0.49315068 0.49315068 0.98630137 0.60273973 -0.13698630] (first5 (sut/robust-standardize mpg))))
    (t/is (v/delta-eq [0.23920266 0.23920266 0.47840532 0.29235880 -0.06644518] (first5 (sut/robust-standardize mpg 0.25))))
    (t/is (v/delta-eq [0.90937500 0.90937500 2.70937500 1.30937500 -1.39062500] (first5 (sut/demean mpg))))
    (t/is (m/delta-eq 0.0 (sut/sum (sut/demean mpg)) 1.0e-10))
    (t/is (v/delta-eq [0.45106383 0.45106383 0.52765957 0.46808511 0.35319149] (first5 (sut/rescale mpg))))
    (t/is (v/delta-eq [3.53191489 3.53191489 5.82978723 4.04255319 0.59574468] (first5 (sut/rescale mpg -10.0 20.0))))))

;; robust-stddev
;; reference values (15 digits) on mtcars$mpg (n=32), mpg without the last value (n=31, odd), mtcars$hp
;; and mpg with the value 1000 appended (n=33), from R and astropy:
;; :mad <-> mad(x, constant=1/qnorm(0.75)); :iqr <-> IQR(x, type=6)/(2 qnorm(0.75));
;; p <-> (quantile(x, 1-p, type=6) - quantile(x, p, type=6))/(2 qnorm(1-p));
;; :sn <-> robustbase::Sn(x, 1.1926, finite.corr=TRUE) for odd n; for even n (different medians) the same formula in R:
;; 1.1926 c_n median(apply(abs(outer(x, x, "-")), 1, median)), c_n = 1 for even n > 9, see `robust-stddev-sn-test`;
;; :qn <-> robustbase::Qn(x, 2.21914, finite.corr=FALSE); :gini <-> Hmisc::GiniMd(x) sqrt(pi)/2;
;; :stddev <-> sd(x); :meanad <-> mean(abs(x-mean(x))) sqrt(pi/2);
;; :tukey <-> astropy.stats.biweight_scale(x, c=9)
(def ^:private robust-stddev-reference
  {:mpg {:mad 5.41149809754545 :iqr 5.57829084712733 :sn 5.72448 :qn 6.65742 :gini 6.02294827219496
         :tukey 5.95860976064845 :stddev 6.0269480520891 :meanad 5.90869075127374
         0.1 6.55455482700798 0.05 6.8471138194063}
   :mpg31 {:mad 5.48562820847073 :iqr 5.63388843032129 :sn 6.14129568106312 :qn 6.435506 :gini 6.12392334809635
           :tukey 6.07149312339969 :stddev 6.12175742564949 :meanad 6.03781803341919
           0.1 6.5935700343116 0.05 6.86991220060299}
   :hp {:mad 77.0953153622913 :iqr 62.6399437318617 :sn 68.5745 :qn 71.01248 :gini 68.2752082165338
        :tukey 69.3295100403308 :stddev 68.5628684893206 :meanad 70.7877699665813
        0.1 70.1103275246032 0.05 70.021428115438}
   :mpg-outlier {:mad 5.48562820847073 :iqr 6.11573415133561 :sn 6.13018691588785 :qn 6.65742 :gini 58.2895618695518
                 :tukey 6.05112920097106 :stddev 170.683440763179 :meanad 72.1768535082018
                 0.1 6.98372210734779 0.05 95.2455570714565}})

(defn- robust-stddev-data
  [k]
  (case k
    :mpg (mtcars :mpg)
    :mpg31 (butlast (mtcars :mpg))
    :hp (mtcars :hp)
    :mpg-outlier (concat (mtcars :mpg) [1000.0])))

(def ^:private robust-stddev-types [:mad :iqr :sn :qn :gini :tukey :stddev :meanad 0.1 0.05])

(t/deftest robust-stddev-reference-test
  (doseq [[k expected] robust-stddev-reference
          [typ ref] expected
          :let [vs (robust-stddev-data k)]]
    ;; agreement to 1e-14 relative measured, the references are printed with 15 digits
    (t/is (m/delta-eq ref (sut/robust-stddev vs typ) (* 1.0e-10 (Math/abs (double ref)))) (str k " " typ)))
  (t/testing "the default is :mad, p=0.25 is :iqr, p and 1-p are the same"
    (t/is (= (sut/robust-stddev (mtcars :mpg) :mad) (sut/robust-stddev (mtcars :mpg))))
    (t/is (m/delta= (sut/robust-stddev (mtcars :mpg) :iqr) (sut/robust-stddev (mtcars :mpg) 0.25)))
    (t/is (m/delta= (sut/robust-stddev (mtcars :hp) 0.1) (sut/robust-stddev (mtcars :hp) 0.9)))
    (t/is (m/delta= (sut/robust-stddev (mtcars :hp) 0.05) (sut/robust-stddev (mtcars :hp) 0.95))))
  (t/testing ":biweight is an alias of :tukey"
    (t/is (= (sut/robust-stddev (mtcars :mpg) :tukey) (sut/robust-stddev (mtcars :mpg) :biweight)))))

;; :sn
;; odd n: robustbase::Sn(x, constant=1.1926, finite.corr=TRUE) (the small n factors and n/(n-0.9) included);
;; even n: robustbase takes the low median of the high medians and gives different values
;; (mpg 5.963, c(1,4) 2.6583054, c(1,2,7,20) 6.8264424, c(1,2,4,8,16,3,5,7,11,30) 5.963), here both medians are
;; averages, reference is the R formula 1.1926 c_n median(apply(abs(outer(x, x, "-")), 1, median))
(t/deftest robust-stddev-sn-test
  (t/testing "odd n, equal to robustbase"
    (doseq [[vs ref] {[1.0 2.0 7.0] 2.2075026
                      [3.0 1.0 4.0 1.0 5.5] 3.2224052
                      [1.0 2.0 4.0 8.0 16.0 3.0 5.0 7.0 11.0] 5.3953224
                      [1.0 2.0 4.0 8.0 16.0 3.0 5.0 7.0 11.0 30.0 6.0] 5.19548514851485}]
      (t/is (m/delta-eq ref (sut/robust-stddev vs :sn) 1.0e-9) (str (count vs))))
    (t/is (m/delta-eq 6.14129568106312 (sut/robust-stddev (butlast (mtcars :mpg)) :sn) 1.0e-9) "n=31, factor 31/30.1")
    (t/is (m/delta-eq 6.13018691588785 (sut/robust-stddev (concat (mtcars :mpg) [1000.0]) :sn) 1.0e-9) "n=33"))
  (t/testing "even n, the R formula with the averaged medians"
    (doseq [[vs ref] {[1.0 4.0] 1.3291527
                      [1.0 2.0 7.0 20.0] 5.1198318
                      [1.0 2.0 7.0 20.0 3.0 50.0] 5.62519605
                      [1.0 2.0 7.0 20.0 3.0 50.0 4.0 9.0] 5.3935335
                      [1.0 2.0 4.0 8.0 16.0 3.0 5.0 7.0 11.0 30.0] 5.06855
                      [1.0 2.0 4.0 8.0 16.0 3.0 5.0 7.0 11.0 30.0 6.0 0.5] 5.06855}]
      (t/is (m/delta-eq ref (sut/robust-stddev vs :sn) 1.0e-9) (str (count vs))))))

(t/deftest robust-stddev-hand-computed-test
  ;; [1 2 7]: |xi-xj| = 1 6 5; MAD = median(1 0 5) = 1; biweight scale from astropy
  (let [vs [1.0 2.0 7.0]]
    (t/is (m/delta= (/ 1.0 0.6744897501960816) (sut/robust-stddev vs :mad)))
    (t/is (m/delta= (* 2.21914 1.0) (sut/robust-stddev vs :qn)) "n=3: h=2, k=1, the smallest distance")
    (t/is (m/delta= (* 4.0 (/ (Math/sqrt Math/PI) 2.0)) (sut/robust-stddev vs :gini)) "mean distance (1+6+5)/3")
    (t/is (m/delta= 2.88235444723954 (sut/robust-stddev vs :tukey)))
    (t/is (m/delta= 2.2075026 (sut/robust-stddev vs :sn)) "1.1926 * 1.851 (n=3) * 1, row medians of |xi-xj| are 1 1 5"))
  (t/is (m/delta= (* 3.0 (/ (Math/sqrt Math/PI) 2.0)) (sut/robust-stddev [1.0 4.0] :gini)))
  (t/is (m/delta= (* 3.0 2.21914) (sut/robust-stddev [1.0 4.0] :qn)) "n=2: the only distance")
  (t/is (m/delta= 1.5789473684210527 (sut/robust-stddev [1.0 4.0] :tukey))))

(t/deftest robust-stddev-properties-test
  (let [rel-close? (fn [a b] (<= (Math/abs (- a b)) (* 1.0e-9 (max 1.0 (Math/abs a)))))
        vs (vec (mtcars :hp))]
    (t/testing "equivariant to scale and shift, invariant to the order and the type of the input"
      (doseq [typ robust-stddev-types
              :let [base (sut/robust-stddev vs typ)]]
        (doseq [[c b] [[2.5 0.0] [-3.0 0.0] [1.0 100.0] [0.5 -7.0]]]
          (t/is (rel-close? (* (Math/abs c) base)
                            (sut/robust-stddev (map #(+ b (* c %)) vs) typ))
                (str typ " x -> " c " x + " b)))
        (t/is (rel-close? base (sut/robust-stddev (reverse vs) typ)) (str typ " reversed"))
        (t/is (rel-close? base (sut/robust-stddev (shuffle vs) typ)) (str typ " shuffled"))
        (t/is (= base (sut/robust-stddev (double-array vs) typ) (sut/robust-stddev (apply list vs) typ)) (str typ " array, list"))))
    (t/testing "the input array is not changed"
      (doseq [typ [:qn :gini :tukey :sn :mad]
              :let [a (double-array [3.0 1.0 2.0 9.0 5.0])]]
        (sut/robust-stddev a typ)
        (t/is (= [3.0 1.0 2.0 9.0 5.0] (vec a)) (str typ))))
    (t/testing "an outlier moves the robust estimators by less than 10% and :stddev by more than 20 times"
      (let [mpg (mtcars :mpg)
            out (concat mpg [1000.0])]
        (doseq [typ [:mad :sn :qn :tukey 0.1]]
          (let [clean (sut/robust-stddev mpg typ)]
            (t/is (< (/ (Math/abs (- (sut/robust-stddev out typ) clean)) clean) 0.1) (str typ))))
        (t/is (> (sut/robust-stddev out :stddev) (* 20.0 (sut/robust-stddev mpg :stddev))))))
    (t/testing "consistent with sigma of a normal sample (seeded N(5, 2), n=2000)"
      ;; measured relative errors: 0.7% (:iqr, :qn) at most
      (let [d (r/distribution :normal {:mu 5.0 :sd 2.0 :rng (r/rng :isaac 42)})
            xs (vec (r/->seq d 2000))]
        (doseq [typ (conj robust-stddev-types 0.25)]
          (t/is (m/delta-eq 2.0 (sut/robust-stddev xs typ) 0.06) (str typ)))))))

(t/deftest robust-stddev-corner-cases-test
  (doseq [typ (conj robust-stddev-types 0.25)]
    (t/is (m/nan? (sut/robust-stddev [] typ)) (str typ " empty"))
    (t/is (= 0.0 (sut/robust-stddev [3.0] typ)) (str typ " one value"))
    (t/is (= 0.0 (sut/robust-stddev [2.0 2.0 2.0 2.0] typ)) (str typ " constant"))
    (t/is (= 0.0 (sut/robust-stddev [0.0 0.0] typ)) (str typ " zeros")))
  (t/testing "more than half of the values equal: zero MAD, so zero :mad, :tukey and :qn"
    (doseq [typ [:mad :tukey :qn]]
      (t/is (= 0.0 (sut/robust-stddev [1.0 1.0 1.0 1.0 5.0 9.0] typ)) (str typ))
      (t/is (= 0.0 (sut/robust-stddev [1.0 1.0 1.0 5.0 9.0] typ)) (str typ " odd")))
    (t/is (pos? (sut/robust-stddev [1.0 1.0 1.0 1.0 5.0 9.0] :gini)))
    (t/is (pos? (sut/robust-stddev [1.0 1.0 1.0 1.0 5.0 9.0] :stddev))))
  (t/testing "quantile estimators"
    (t/is (m/nan? (sut/robust-stddev (mtcars :mpg) 0.5)) "p = 0.5 is 0/0")
    (t/is (= 0.0 (sut/robust-stddev (mtcars :mpg) 0.0)) "range / infinity")
    (t/is (= 0.0 (sut/robust-stddev (mtcars :mpg) 1.0)))
    ;; fastmath.random/icdf rejects p outside [0,1] with ex-info (Random Audit WP 5.3), it was a Commons OutOfRangeException
    (t/is (thrown? clojure.lang.ExceptionInfo (sut/robust-stddev (mtcars :mpg) 1.5)))
    (t/is (thrown? clojure.lang.ExceptionInfo (sut/robust-stddev (mtcars :mpg) -0.1))))
  (t/testing "unknown method"
    (t/is (thrown? IllegalArgumentException (sut/robust-stddev (mtcars :mpg) :foo)))
    (t/is (thrown? IllegalArgumentException (sut/robust-stddev (mtcars :mpg) nil)))
    (t/is (thrown? IllegalArgumentException (sut/robust-stddev (mtcars :mpg) "mad")))))

;; percentile-bca-extent / percentile-bc-extent: reference is an independent R reimplementation
;; of the documented BCa/BC algorithm (Efron & Tibshirani), NOT a third-party R package (coxed,
;; the package the docstring cites for :r7 parity, is unavailable for this R version). BC (no
;; acceleration, accel=0.0) needs no external input and matches exactly. BCa additionally needs
;; an acceleration value derived from skewness; fastmath's own `:skew` estimator (a distinct,
;; already-verified BCa-specific skewness variant, see [[Skewness & Kurtosis]]) is taken as a
;; given input to isolate what this group is responsible for: the BCa mechanics themselves
;; (bias-correction z0, the accelerated-quantile formula, and the final quantile lookup).
(def bca-data [3.928902 -1.728267 -2.623711 -2.700109 -1.711872 2.502012 3.924331 -0.041672
               4.873639 2.502897 -11.008574 -7.343458 1.626829 9.413745 5.920651 -10.092515
               2.872223 -4.960665 -5.12469 14.326941 -6.075085 -6.681371 7.410476 12.560565
               3.556289 3.668704 -6.397729 1.74468 -9.703922 9.338795 -5.756261 -7.942128
               7.399011 5.800307 2.796319 -10.523582 3.610312 -2.200884 -2.671818 0.027861
               -7.317924 3.338304 -7.83735 -3.56692 6.369877 5.29273 -7.177113 7.996789
               4.410622 8.149898 11.373292 -7.1747 3.417676 12.670954 -8.840221 -3.873605
               3.541493 -0.302805 -0.282437 -8.060906])

(t/deftest pi-keys-test
  (let [xs (range 1 101)]
    (t/testing "keys are the exact percentages"
      (t/are [size ks] (= ks (keys (sut/pi xs size)))
        0.05 [47.5 52.5]
        0.1 [45.0 55.0]
        0.683 [15.85 84.15]
        0.9 [5.0 95.0]
        0.95 [2.5 97.5]
        0.9999999 [5.0e-6 99.999995]
        1.0 [0.0 100.0]))
    (t/testing "values are the ends of `pi-extent`"
      (doseq [size [0.05 0.5 0.9 0.95 1.0]]
        (t/is (= (butlast (sut/pi-extent xs size)) (vals (sut/pi xs size))))))
    (t/testing "zero size, both bounds are the median"
      (t/is (= {50.0 50.5} (sut/pi xs 0.0))))))

(t/deftest precomputed-mean-is-not-a-center-test
  (doseq [f [sut/variance sut/population-variance sut/stddev sut/population-stddev]]
    (t/is (m/delta-eq (f [1 2 3 10]) (f [1 2 3 10] 100.0)))))

(t/deftest hogg-skewness-of-symmetric-data-test
  (t/is (m/delta-eq 1.0 (sut/skewness (range 1 11) :hogg))))

(t/deftest percentile-bca-bc-extent-test
  (t/testing "percentile-bc-extent (accel=0.0, no skewness dependency): default (:legacy/type-6)
and :r7 (type-7) estimation strategies"
    (t/is (seq-delta-eq (sut/percentile-bc-extent bca-data)
                         [-10.753952938566199 13.45754787543103 0.2774138335000996] 1.0e-6))
    (t/is (seq-delta-eq (sut/percentile-bc-extent bca-data 2.5 97.5 :r7)
                         [-10.31882528877211 12.618518997218853 0.2774138335000996] 1.0e-6)))
  (t/testing "percentile-bca-extent: with fastmath's own :skew estimator as the (separately
verified) acceleration input"
    (t/is (seq-delta-eq (sut/percentile-bca-extent bca-data)
                         [-10.768583157145699 13.407193188901768 0.2774138335000996] 1.0e-6))
    (t/is (seq-delta-eq (sut/percentile-bca-extent bca-data 2.5 97.5 :r7)
                         [-10.331402455977047 12.615272367305515 0.2774138335000996] 1.0e-6))))

;; histogram
(def one {:size 1, :step 0.0, :samples 1, :min 1.0, :max 1.0, :bins '([1.0 1])
        :bins-maps '({:min 1.0, :max 1.0, :mid 1.0, :count 1, :step 0.0, :avg 1.0 :probability 1.0})
        :frequencies {1.0 1} :intervals '(1.0 1.0)})

(def one2 {:size 1, :step 1.0, :samples 2, :min 1.0, :max 2.0, :bins '([1.0 2])
         :bins-maps '({:min 1.0, :mid 1.5, :max 2.0, :count 2, :step 1.0, :avg 1.5 :probability 1.0})
         :frequencies {1.5 2} :intervals '(1.0 2.0)})

(def two {:size 2, :step 0.5, :samples 2, :min 1.0, :max 2.0, :bins '([1.0 1] [1.5 1])
        :bins-maps '({:min 1.0, :mid 1.25, :max 1.5, :count 1, :step 0.5, :avg 1.0 :probability 0.5}
                     {:min 1.5, :mid 1.75, :max 2.0, :count 1, :step 0.5, :avg 2.0 :probability 0.5})
        :frequencies {1.0 1, 2.0 1} :intervals '(1.0 1.5 2.0)})

(t/deftest histogram-tests
  (t/are [in method res] (= res (sut/histogram in method))
    [1 1 1 1] :sqrt  {:size 1, :step 0.0, :samples 4, :min 1.0, :max 1.0, :bins '([1.0 4])
                      :bins-maps '({:min 1.0, :max 1.0, :mid 1.0, :count 4, :step 0.0, :avg 1.0
                                    :probability 1.0}),
                      :frequencies {1.0 4} :intervals '(1.0 1.0)}
    [1 1] :sturges {:size 1, :step 0.0, :samples 2, :min 1.0, :max 1.0, :bins '([1.0 2])
                    :bins-maps '({:min 1.0, :max 1.0, :mid 1.0, :count 2, :step 0.0, :avg 1.0 :probability 1.0}),
                    :frequencies {1.0 2} :intervals '(1.0 1.0)}
    [1] :rice one
    [1] :doane one
    [1 2] :sqrt two ;; ceil(sqrt(2))=2 (fixed post-Bins-Audit: was truncating, gave 1)
    [1 2] :sturges two
    [1 2] :rice two
    [1 2] :doane one2
    [1 2] :scott one2
    [1 2] :freedman-diaconis one2))

;; estimate-bins (all 6 original methods) and a full histogram on real data (mtcars$mpg)
;; reference values from R: nclass.Sturges/nclass.scott (sturges/scott match R's exact
;; convention); rice/freedman-diaconis instead verified against fastmath's own documented
;; formula (ceil(2*cbrt(n)) resp. ceil(range/(2*IQR(type=6)/cbrt(n)))) computed in R -- these
;; deliberately differ from R's own nclass.Sturges-family rounding/IQR-type conventions (the
;; same ceiling-rounding and :legacy/type-6-percentile patterns already established elsewhere
;; in this file, e.g. Percentiles & Quantiles, Mode groups), not bugs; doane verified against
;; R's e1071::skewness(type=1)-based formula: raw value ceil(7.390837)=8 (Fastmath Stats Bins
;; Audit, 2026-09-23 -- corrected from a previously-recorded 7, which reflected a real
;; fastmath.stats.bins/doane bug (truncating instead of ceiling the raw formula value,
;; unlike its sibling bin-count estimators), independently confirmed via numpy's
;; histogram_bin_edges(bins='doane'); now fixed in fastmath.stats.bins/doane, see CHANGELOG).
;; :sqrt corrected the same way post-audit (was 5, truncating; ceil(sqrt(32))=6, matching
;; numpy's histogram_bin_edges(bins='sqrt')), once estimate-bins started delegating to the
;; new fastmath.stats.bins/sqrt instead of its own inline (non-ceiling) computation.
;; :terrell-scott added post-audit, verified against its closed form ceil(cbrt(2n)).
(t/deftest estimate-bins-and-full-histogram-test
  (let [mpg (mtcars :mpg)]
    (t/are [method n] (= n (sut/estimate-bins mpg method))
      :sqrt 6
      :sturges 6
      :rice 7
      :terrell-scott 4
      :scott 4
      :freedman-diaconis 5
      :doane 8)
    (t/is (= 5 (sut/estimate-bins mpg 5)) "explicit long bypasses estimation")
    (t/is (= (sut/estimate-bins mpg) (sut/estimate-bins mpg :freedman-diaconis)) "default method")
    (t/testing "full histogram (:sturges, 6 bins) against manual R binning"
      (let [h (sut/histogram mpg :sturges)]
        (t/is (= 6 (:size h)))
        (t/is (m/delta-eq 3.9166666667 (:step h)))
        (t/is (= 32 (:samples h)))
        (t/is (= [4 10 9 4 1 4] (mapv second (:bins h))))
        (t/is (v/delta-eq [12.1 16.1 20.344444444 24.0 27.3 31.775] (mapv :avg (:bins-maps h))))
        (t/is (= 32 (reduce + (map second (:bins h)))) "counts partition all samples")))))

;; estimate-grid-size: multivariate Scott's normal-reference rule (Scott 1992, p.82),
;; b_x=c*stddev(xs)*n^-1/4, b_y=c*stddev(ys)*n^-1/4, c=(48*pi)^(1/4), area=b_x*b_y, size=area->size(type,area).
;; Hand-computed independently against the same formula (not against fastmath's own output)
;; for a fixed synthetic dataset; cross-type consistency checked via fastmath.grid/area
;; (same target area recoverable from every cell type's estimated size, since that's the
;; whole point of routing the estimate through fastmath.grid/area->size).
(def ^:private grid-2d-points
  [[1.0 2.0] [2.0 3.0] [3.0 1.0] [4.0 5.0] [5.0 2.0] [1.5 4.0] [2.5 0.5] [3.5 3.5]])

(t/deftest estimate-grid-size-scott-formula-test
  (let [xs (map first grid-2d-points)
        ys (map second grid-2d-points)
        n (double (count grid-2d-points))
        c (m/pow (* 48.0 m/PI) 0.25)
        bx (* c (sut/stddev xs) (m/pow n -0.25))
        by (* c (sut/stddev ys) (m/pow n -0.25))
        expected-area (* bx by)
        expected-size (grid/area->size :square expected-area)]
    (t/is (m/delta-eq expected-size (sut/estimate-grid-size grid-2d-points :scott)))
    (t/is (m/delta-eq expected-size (sut/estimate-grid-size grid-2d-points :scott {:grid :square}))
          "explicit :square matches the default cell type")))

(t/deftest estimate-grid-size-cross-type-consistency-test
  ;; the estimator targets one area; size differs by type, but that area must be recoverable
  ;; from every type's (grid type size) via fastmath.grid/area — confirming the area-based
  ;; unification (added specifically for this estimator) holds end-to-end
  (doseq [method [:scott :scott-correlated :freedman-diaconis]]
    (let [areas (into #{} (for [type grid/cell-names
                                :let [size (sut/estimate-grid-size grid-2d-points method {:grid type})]]
                            (m/approx (grid/area (grid/grid type size)) 10)))]
      (t/is (= 1 (count areas)) (str method ": expected one shared target area, got " areas)))))

(t/deftest estimate-grid-size-degenerate-inputs-test
  ;; MUST NOT crash for n<2, zero-variance axes or perfectly correlated axes; falls back to a usable 1.0
  (doseq [method [:scott :scott-correlated :freedman-diaconis :cross-validation :shimazaki-shinomoto]
          type grid/cell-names]
    (let [est (fn [vs] (sut/estimate-grid-size vs method {:grid type}))
          label (str method " " type)]
      (t/is (= 1.0 (est [])) label)
      (t/is (= 1.0 (est [[1.0 2.0]])) label)
      (t/is (= 1.0 (est [[1.0 1.0] [1.0 1.0] [1.0 1.0]])) (str label " fully constant data"))
      (t/is (not= 1.0 (est [[1.0 1.0] [1.0 2.0] [1.0 3.0] [1.0 4.0]])) (str label " a line parallel to an axis has a size"))))
  (t/is (m/delta-eq (grid/area->size :square (bins/scott-correlated (m/seq->double-array [1.0 2.0 3.0 4.0])
                                                                    (m/seq->double-array [1.0 2.0 3.0 4.0])))
                    (sut/estimate-grid-size [[1.0 1.0] [2.0 2.0] [3.0 3.0] [4.0 4.0]] :scott-correlated))
        "perfectly correlated axes: the line rule")
  (t/is (= :shifts (try (sut/estimate-grid-size [[1.0 1.0] [2.0 3.0] [3.0 2.0]] :cross-validation {:shifts 0})
                        (catch clojure.lang.ExceptionInfo e (:option (ex-data e))))))
  (t/is (= :candidates (try (sut/estimate-bins [1.0 2.0 5.0] :shimazaki-shinomoto {:candidates -1})
                            (catch clojure.lang.ExceptionInfo e (:option (ex-data e)))))))

;; histogram2d: hand-verified against a small, manually-binned point set for :square
;; (size=10, no translation): (0,0)/(1,1)/(5,5) -> cell [0 0]; (12,3) -> cell [1 0];
;; (-1,-1) -> cell [-1 -1] (floor-based cell boundary convention, per fastmath.grid).
(def ^:private histogram2d-points
  [[0.0 0.0] [1.0 1.0] [5.0 5.0] [12.0 3.0] [-1.0 -1.0]])

(t/deftest histogram2d-hand-verified-test
  (let [h (sut/histogram2d histogram2d-points 10.0)]
    (t/is (= 3 (:size h)))
    (t/is (= 10.0 (:step h)))
    (t/is (= 5 (:samples h)))
    (t/is (= [-1.0 -1.0] (:min h)))
    (t/is (= [12.0 5.0] (:max h)))
    (t/is (= {[0.0 0.0] 3 [1.0 0.0] 1 [-1.0 -1.0] 1}
             (into {} (map (fn [[cell cnt]] [[(nth cell 0) (nth cell 1)] cnt]) (:bins h)))))
    (t/is (= (:bins h) (map (juxt :cell :count) (:bins-maps h))) "bins derived from bins-maps")
    (t/is (= (into {} (:bins h)) (:frequencies h)) "frequencies == bins as a map")
    (let [origin-bin (first (filter #(= [0.0 0.0] [(nth (:cell %) 0) (nth (:cell %) 1)]) (:bins-maps h)))]
      (t/is (v/delta-eq (v/vec2 2.0 2.0) (:avg origin-bin)) "avg = centroid of actual points (0,0)(1,1)(5,5)")
      (t/is (v/delta-eq (v/vec2 5.0 5.0) (:mid origin-bin)) "mid = geometric cell->mid, distinct from avg")
      (t/is (m/delta-eq 0.6 (:probability origin-bin))))))

(t/deftest histogram2d-grid-usable-test
  (let [h (sut/histogram2d histogram2d-points 10.0)
        cell (:cell (first (:bins-maps h)))]
    (t/is (= 4 (count (grid/corners (:grid h) (grid/cell->anchor (:grid h) cell)))))
    (t/is (= :square (grid/grid-type (:grid h))))))

(t/deftest histogram2d-defaults-test
  (let [h (sut/histogram2d histogram2d-points)]
    (t/is (= :square (grid/grid-type (:grid h))) "default type is :square")
    (t/is (= (:step h) (sut/estimate-grid-size histogram2d-points :scott-correlated)) "default size-or-method is :scott-correlated")
    (t/is (= (dissoc h :grid) (dissoc (sut/histogram2d histogram2d-points nil {:grid :square}) :grid))
          "nil method and :grid are defaults")))

(t/deftest histogram2d-translating-vector-test
  ;; sv shifts the whole grid; cell assignment/binning must shift with it accordingly
  (let [pts [[0.0 0.0] [1.0 1.0]]
        h0 (sut/histogram2d pts 10.0)
        hs (sut/histogram2d pts 10.0 {:sv [5.0 5.0]})]
    (t/is (v/delta-eq (v/vec2 5.0 5.0) (grid/cell->anchor (:grid hs) 0 0)))
    (t/is (= (:size h0) (:size hs)) "same point set, one bin regardless of translation")
    (t/is (not= (map first (:bins h0)) (map first (:bins hs))) "cell coords differ once translated")))

(t/deftest histogram2d-cross-type-self-consistency-test
  (let [pts (vec (for [x (range -20 21 3) y (range -20 21 3)] [(double x) (double y)]))]
    (doseq [type grid/cell-names]
      (let [h (sut/histogram2d pts 5.0 {:grid type})]
        (t/is (= (:size h) (count (:frequencies h)) (count (:bins-maps h))) (str type))
        (t/is (= (count pts) (reduce + (map second (:bins h))) (reduce + (vals (:frequencies h))))
              (str type " counts partition all samples"))))))

(t/deftest histogram2d-sparse-test
  ;; a single, isolated point in an otherwise-large bounding region must not pull in empty cells
  (let [h (sut/histogram2d [[0.0 0.0] [1000.0 1000.0]] 10.0)]
    (t/is (= 2 (:size h)) "only occupied cells, not every cell spanning the bbox")))

(t/deftest histogram2d-boundary-test
  (t/testing "empty input: well-formed, no crash"
    (let [h (sut/histogram2d [])]
      (t/is (= 0 (:size h)))
      (t/is (= 0 (:samples h)))
      (t/is (nil? (:min h)))
      (t/is (nil? (:max h)))
      (t/is (= () (:bins h)))
      (t/is (= () (:bins-maps h)))
      (t/is (= {} (:frequencies h)))))
  (t/testing "single point"
    (let [h (sut/histogram2d [[1.0 2.0]] 5.0)]
      (t/is (= 1 (:size h)))
      (t/is (= 1 (:count (first (:bins-maps h)))))))
  (t/testing "two points, same cell"
    (let [h (sut/histogram2d [[1.0 1.0] [2.0 2.0]] 10.0)]
      (t/is (= 1 (:size h)))
      (t/is (= [2] (map second (:bins h))))))
  (t/testing "all-identical points"
    (let [h (sut/histogram2d (repeat 5 [3.0 3.0]) 10.0)]
      (t/is (= 1 (:size h)))
      (t/is (= [5] (map second (:bins h))))))
  (t/testing "large n"
    (let [pts (vec (for [i (range 5000)] [(double (mod i 37)) (double (mod (* i 7) 41))]))
          h (sut/histogram2d pts 3.0 {:grid :pointy-hex})]
      (t/is (= 5000 (:samples h)))
      (t/is (= 5000 (reduce + (map second (:bins h))))))))

;; estimate-grid-size methods and the histogram2d options
(def ^:private mixture-2d-points
  (let [g (r/rng :mersenne 11)]
    (vec (concat (repeatedly 150 #(vector (r/grandom g -2.0 0.5) (r/grandom g 0.0 0.5)))
                 (repeatedly 150 #(vector (r/grandom g 2.0 0.7) (r/grandom g 1.0 0.7)))))))

;; estimate-bins: the data-driven methods through histogram
(t/deftest estimate-bins-data-driven-test
  (let [xs (map first mixture-2d-points)
        avs (m/seq->double-array xs)]
    (t/is (= (bins/cross-validation-bins avs) (sut/estimate-bins xs :cross-validation)
             (:size (sut/histogram xs :cross-validation))))
    (t/is (= (bins/shimazaki-shinomoto-bins avs) (sut/estimate-bins xs :shimazaki-shinomoto)
             (:size (sut/histogram xs :shimazaki-shinomoto))))
    (t/is (= (bins/cross-validation-bins avs {:shifts 4 :candidates 50})
             (sut/estimate-bins xs :cross-validation {:shifts 4 :candidates 50})))
    (t/is (= (sut/estimate-bins xs :scott) (sut/estimate-bins xs :scott {:shifts 4})) "options ignored by the rules of thumb")
    (t/is (= 1 (sut/estimate-bins [5.0] :cross-validation)))
    (t/is (= 0 (sut/estimate-bins [] :shimazaki-shinomoto)) "capped at the number of samples, as the other methods")))

(t/deftest estimate-grid-size-methods-test
  (let [xs (m/seq->double-array (map first mixture-2d-points))
        ys (m/seq->double-array (map second mixture-2d-points))]
    (t/is (= (sut/estimate-grid-size mixture-2d-points)
             (sut/estimate-grid-size mixture-2d-points nil)
             (sut/estimate-grid-size mixture-2d-points :scott-correlated {:grid :square}))
          "the default method is :scott-correlated on :square cells")
    (doseq [[method area] [[:scott (bins/scott-2d xs ys)]
                           [:scott-correlated (bins/scott-correlated xs ys)]
                           [:freedman-diaconis (bins/freedman-diaconis-2d xs ys)]
                           [:cross-validation (bins/cross-validation-2d xs ys :pointy-hex {:sv [0.3 0.7]})]
                           [:shimazaki-shinomoto (bins/shimazaki-shinomoto-2d xs ys :pointy-hex {:sv [0.3 0.7]})]]]
      (t/is (m/delta-eq (grid/area->size :pointy-hex area)
                        (sut/estimate-grid-size mixture-2d-points method {:grid :pointy-hex :sv [0.3 0.7]}))
            (str method)))))

(t/deftest histogram2d-estimates-on-its-own-grid-test
  (let [opts {:grid :pointy-hex :sv [0.3 0.7]}
        h (sut/histogram2d mixture-2d-points :cross-validation opts)]
    (t/is (= (:step h) (sut/estimate-grid-size mixture-2d-points :cross-validation opts)))
    (t/is (= :pointy-hex (grid/grid-type (:grid h))))
    (t/is (v/delta-eq (v/vec2 0.3 0.7) (grid/cell->anchor (:grid h) 0 0))))
  (t/testing "a number is the size"
    (t/is (= 2.5 (:step (sut/histogram2d mixture-2d-points 2.5 {:grid :triangle}))))))

(t/deftest histogram2d-data-driven-minimum-test
  ;; the chosen size of the data-driven methods has the lowest cost among the candidates, with the
  ;; cost recomputed from histogram2d counts (no external oracle for the non-square cells)
  (let [pts (vec (take 120 mixture-2d-points))
        n (double (count pts))
        candidates 25]
    (doseq [type grid/cell-names
            [method cost] [[:cross-validation (fn [h a] (/ (- 2.0 (/ (* (inc n) (reduce + (map #(* % %) (vals (:frequencies h))))) (* n n))) a))]
                           [:shimazaki-shinomoto (fn [h a] (let [cells (map first (:bins h))
                                                                 qs (map first cells) rs (map second cells)
                                                                 mc (* (inc (- (apply max qs) (apply min qs))) (inc (- (apply max rs) (apply min rs))))
                                                                 kbar (/ n mc)
                                                                 v (- (/ (reduce + (map #(* % %) (vals (:frequencies h)))) mc) (* kbar kbar))]
                                                             (/ (- (* 2.0 kbar) v) (* a a))))]]]
      (let [xs (m/seq->double-array (map first pts))
            ys (m/seq->double-array (map second pts))
            sizes (#'bins/grid-candidates xs ys type candidates)
            chosen (sut/estimate-grid-size pts method {:grid type :candidates candidates})
            costs (map (fn [size] (cost (sut/histogram2d pts size {:grid type}) (grid/area (grid/grid type size)))) sizes)
            best (apply min costs)]
        (t/is (some #(m/delta-eq chosen %) sizes) (str type " " method " chosen size is a candidate"))
        (t/is (m/delta-eq best (cost (sut/histogram2d pts chosen {:grid type}) (grid/area (grid/grid type chosen))))
              (str type " " method " chosen size has the lowest cost"))))))

;; reference values (all 46 assertions below): untrimmed L-moments/ratios/L-variation from R
;; lmom::samlmu(ys, nmom=8, ratios=FALSE/TRUE); trimmed (TL-moment) variants from R
;; lmomco::TLmoms(ys, nmom=8, trim=1 / leftrim=1,rightrim=0 / leftrim=0,rightrim=1)
(t/deftest l-moments
  (let [ys (sort [-1.7728323 , -1.34577139, -0.06550838, -3.06360177,  0.28895007,
                  1.36727242, -2.39761596, -0.63039948,  0.86878218,  0.68354586,
                  2.82116707,  1.04778304, -0.17578999, -2.32261317,  2.91884183,
                  0.59641717, -0.53668897, -1.09227543,  0.51320672, -4.122064  ,
                  0.20198867,  0.70337326, -0.09336329,  0.21434579,  0.06893888,
                  1.69565577,  2.27596985,  0.60637383,  0.27447569,  0.18262615,
                  -0.24239664, -0.47757852, -4.22660875,  0.92345263,  1.58138485,
                  -1.68156114,  0.0093263 , -0.5041279 ,  3.81543149, -0.82702232,
                  -0.43378152, -2.02045542, -1.07154893, -2.3172839 ,  0.96072838,
                  -0.18502813,  0.526105  ,  0.404828  , -0.18582972, -2.65091393,
                  -0.31282541, -0.19424187, -0.19954772, -0.16113933,  0.42566295,
                  1.44705338, -0.09691397,  0.28710832,  1.28102335,  0.09519895,
                  -1.61865923,  1.12958884,  0.06267352,  0.07283967, -0.66745461,
                  -0.48761821,  2.66665185, -0.27096777,  0.28232669,  0.72006836,
                  -1.39375443, -4.38246225,  7.93752809,  2.78756317, -2.2537608 ,
                  -4.89626616,  0.64561325, -2.4040938 ,  0.02983087, -1.28748567,
                  -0.74376858, -0.16892732, -0.03936628, -0.80297845,  0.69381382,
                  -0.22758131,  1.96957425,  0.29550671,  0.30425838,  3.40986819,
                  0.43560846,  1.83062494,  0.47820415, -2.35097606, -0.06590768,
                  -1.17337123,  0.39161468,  0.48678179,  3.5270126 ])]
    (t/testing "First 8 L-moments"
      (t/are [order r] (m/delta-eq r (sut/l-moment ys order {:sorted? true}))
        0 1.0
        1 -0.01412282
        2 0.94063132
        3 -0.00167452
        4 0.27196273
        5 0.04125875
        6 0.0800777
        7 0.02874381
        8 0.04678928))
    (t/testing "L-moment ratios"
      (t/are [order r] (m/delta-eq r (sut/l-moment ys order {:sorted? true :ratio? true}))
        3 -0.0017802
        4 0.28912787
        5 0.04386283
        6 0.08513187
        7 0.030558
        8 0.04974242))
    (t/testing "First 8 L-moments, trimmed=1"
      (t/are [order r] (m/delta-eq r (sut/l-moment ys order {:sorted? true :s 1 :t 1}) 1.0e-8)
        0 1.00000000e+00
        1 -1.24483014e-02
        2 4.01201153e-01
        3 -2.04444131e-02,
        4 7.99520964e-02
        5 4.77843216e-03
        6 1.19496896e-02
        7 4.17554371e-03,
        8 -2.80236176e-04))
    (t/testing "First 8 L-moments, left trimmed=1"
      (t/are [order r] (m/delta-eq r (sut/l-moment ys order {:sorted? true :s 1 :t 0}))
        0 1.0
        1 0.9265085
        2 0.7042176
        3 0.18019214
        4 0.19576343,
        5 0.07280187
        6 0.06347921
        7 0.04316176
        8 0.03563686))
    (t/testing "First 8 L-moments, right trimmed=1"
      (t/are [order r] (m/delta-eq r (sut/l-moment ys order {:sorted? true :s 0 :t 1}))
        0 1.0
        1 -0.95475414
        2 0.70672938
        3 -0.18242483
        4 0.14418999,
        5 -0.02329137
        6 0.02994477
        7 -0.0103117
        8 0.01700108))
    (t/testing "L-variation"
      (t/is (m/delta-eq -66.603658638321 (sut/l-variation ys) 1.0e-5)))))

;; reference values from R: uniroot() applied to the expectile-defining equation
;; tau*sum(max(x-t,0)) == (1-tau)*sum(max(t-x,0))
(t/deftest expectile
  (let [ys [-1 0.24 0.61 1 1.88 11.86 29.46 84.07 164.82 247.68]]
    (t/is (m/delta-eq (sut/expectile ys 0.5) (sut/mean ys)))
    (t/is (m/delta-eq 25.9 (sut/expectile ys 0.25)))
    (t/is (m/delta-eq 97.54428571428572 (sut/expectile ys 0.75)))
    (t/is (m/delta-eq 11.2492 (sut/expectile ys 0.1)))
    (t/is (m/delta-eq 147.71615385 (sut/expectile ys 0.9) 1.0e-5)
          "R uniroot() tol vs. fastmath's own solver differ past ~1e-6, both converging to the same root")))

;; positive homogeneity: expectile(s x) = s expectile(x). The solver used to stop at the absolute tolerance 1e-6,
;; which gave a relative error of 3.1% for data of the size 1e-10.
(t/deftest expectile-scale
  (let [ys [-1 0.24 0.61 1 1.88 11.86 29.46 84.07 164.82 247.68]]
    (doseq [tau [0.1 0.25 0.75 0.9]
            s [1.0e-10 1.0e-8 1.0e-6 1.0e-3 1.0 1.0e3 1.0e6]
            :let [e0 (sut/expectile ys tau)
                  e (sut/expectile (map #(* s %) ys) tau)]]
      ;; observed maximum relative difference 3.1e-16
      (t/is (<= (m/abs (- e (* s e0))) (* 1.0e-14 s (m/abs e0))) (str "tau " tau " scale " s)))
    ;; the solution of the defining equation, tau * sum(max(x - t, 0)) = (1 - tau) * sum(max(t - x, 0))
    (doseq [tau [0.1 0.25 0.75 0.9]
            :let [t (sut/expectile ys tau)
                  up (reduce + (map #(max (- % t) 0.0) ys))
                  down (reduce + (map #(max (- t %) 0.0) ys))]]
      (t/is (<= (m/abs (- (* tau up) (* (- 1.0 tau) down))) (* 1.0e-12 (+ up down))) (str "tau " tau)))))

;; moment
;; reference values from R on mtcars$drat: order=2 default == population variance (already
;; verified, see Variance & Dispersion group); order=2 normalized == 1.0 (self-consistency:
;; a moment normalized by its own scale); order=3/4 normalized == the classical "g1"/"g2"
;; population-moment skewness/kurtosis coefficients mean((x-mu)^3)/popvar^1.5,
;; mean((x-mu)^4)/popvar^2; :absolute?/:center/:mean?=false == sum(abs(x-center)^order)
(t/deftest moment-test
  (let [d (mtcars :drat)]
    (t/is (m/delta= (sut/population-variance d) (sut/moment d)) "order=2.0 default")
    (t/is (m/delta= (sut/population-variance d) (sut/moment d 2.0)))
    ;; bug fixed this session: :normalize? was dividing by the sample (n-1) variance instead
    ;; of the population variance used everywhere else in this function, silently biasing
    ;; every :normalize? result by a hidden (n-1)/n factor
    (t/is (m/delta-eq 1.0 (sut/moment d 2.0 {:normalize? true}))
          "a moment normalized by its own scale is ~1.0")
    (t/is (m/delta-eq 0.2788734320 (sut/moment d 3.0 {:normalize? true})) "g1, population-moment skewness")
    (t/is (m/delta-eq 2.4351160973 (sut/moment d 4.0 {:normalize? true})) "g2, population-moment kurtosis (non-excess)")
    (t/is (m/delta-eq 220.0094882255 (sut/moment d 1.5 {:absolute? true :center 0.0 :mean? false})))))

;; winsor/trim/trim-lower/trim-upper
;; reference values from R on mtcars$mpg: quantile(mpg, c(0.2,0.5,0.8), type=6) = q20/q50/q80,
;; then pmin/pmax (winsor) or direct filtering (trim*) against those bounds; NaN case verified
;; via R's ifelse(is.na(x), median, x) + filtering on the non-NaN quantile bounds
(t/deftest trimming-winsorizing-test
  (let [mpg (mtcars :mpg)]
    (t/is (m/delta= 625.36 (sut/sum (sut/winsor mpg))))
    (t/is (= 32 (count (sut/winsor mpg))) "winsor never changes length")
    (t/is (m/delta= 384.4 (sut/sum (sut/trim mpg))))
    (t/is (= 20 (count (sut/trim mpg))))
    (t/is (m/delta= 564.8 (sut/sum (sut/trim-lower mpg))))
    (t/is (= 26 (count (sut/trim-lower mpg))))
    ;; bug fixed this session: trim-upper used the `quantile`-th percentile as its cutoff
    ;; instead of the documented `(1.0-quantile)`-th, making it discard the bottom N% and
    ;; keep the top (1-N)%, the exact opposite of "discard values above the 80th percentile"
    (t/is (m/delta= 462.5 (sut/sum (sut/trim-upper mpg))))
    (t/is (= 26 (count (sut/trim-upper mpg)))))
  (t/testing "NaN handling: kept, replaced by median of the non-NaN values"
    (let [x [1.0 2 3 ##NaN 5 100]]
      (t/is (v/delta-eq [1.2 2.0 3.0 3.0 5.0 81.0] (sut/winsor x)))
      (t/is (= [2.0 3.0 3.0 5.0] (sut/trim x))))))

;; skewness/kurtosis, all estimator variants
;; reference values from R on mtcars$drat:
;; - :G1/:g1/:pearson/:b1  <-> e1071::skewness(x, type=2/1/1/3)
;; - :G2/:g2/:excess/:kurt/:b2 <-> e1071::kurtosis(x, type=2/1/1) with :kurt = type1+3
;; - :skew (BCa) <-> e1071::skewness(type=2) * (n-2)/(n*sqrt(n-1))
;; - :bowley/:yule/[:yule u] <-> (q(1-u)-2*q(0.5)+q(u))/(q(1-u)-q(u)), quantile(type=6)
;; - :B3 <-> (mean-median)/mean(abs(x-median))
;; - :mode <-> (mean-DescTools::Mode(x))/sd(x); :median <-> 3*(mean-median)/sd(x)
;; - :moors <-> classical octile formula, quantile(type=6)
;; - :crow <-> Crow-Siddiqui formula, quantile(type=6) + qnorm(alpha)/qnorm(beta)
;; - :geary <-> mean(abs(x-mean(x)))/sqrt(mean((x-mean(x))^2)) (mad/popstddev, both
;;   already-verified primitives, see Variance & Dispersion group)
;; - :l-skewness/:l-kurtosis <-> l-moment(x,3/4,{:ratio? true}) (already R-verified, see
;;   Moments & L-moments group) -- checked here for correct delegation only
;; - :hogg (both fns) <-> depends on trim-lower/trim-upper (see Trimming & Winsorizing group);
;;   **bug found and fixed this session**: hogg-skewness/hogg-kurtosis were calling
;;   trim-upper with the wrong quantile parameter (alpha/beta instead of 1.0-alpha/1.0-beta) --
;;   this was previously masked by trim-upper's own now-fixed bug (the two bugs cancelled
;;   out); fixing trim-upper alone (Trimming & Winsorizing group) broke :hogg here as a
;;   direct side effect, caught and fixed in this same pass
(t/deftest skewness-kurtosis-test
  (let [d (mtcars :drat)]
    (t/testing "skewness"
      (t/are [typ res] (m/delta-eq res (sut/skewness d typ))
        :G1 0.2927802132
        :g1 0.2788734320
        :pearson 0.2788734320
        :b1 0.2659039046
        :skew 0.0492983237
        :bowley -0.4642857143
        :B3 -0.2207428171
        :hogg 1.6607629428
        :mode 0.9848203500
        :median -0.5523176444
        :l-skewness 0.0452120451)
      (t/is (m/delta-eq 0.2927802132 (sut/skewness d)) "default == :G1")
      (t/is (m/delta-eq -0.4642857143 (sut/skewness d [:yule 0.25])))
      (t/is (m/delta-eq -0.1725768322 (sut/skewness d [:yule 0.1])))
      (t/is (m/delta-eq 0.0452120451 (sut/skewness d :l-skewness) 1.0e-8)
            "delegates to l-moment order 3 ratio")
      (t/is (= (sut/l-moment d 3 {:ratio? true}) (sut/skewness d :l-skewness))))
    (t/testing "kurtosis"
      (t/are [typ res] (m/delta-eq res (sut/kurtosis d typ))
        :G2 -0.4504324511
        :g2 -0.5648839027
        :excess -0.5648839027
        :b2 -0.7147006157
        :kurt 2.4351160973
        :geary 0.8612546038
        :moors -0.5975833333
        :crow -0.3225136183
        :hogg -0.1519236160
        :l-kurtosis 0.0352669499)
      (t/is (m/delta-eq -0.4504324511 (sut/kurtosis d)) "default == :G2")
      (t/is (m/delta-eq -0.3225136183 (sut/kurtosis d [:crow 0.025 0.25])))
      (t/is (= (sut/l-moment d 4 {:ratio? true}) (sut/kurtosis d :l-kurtosis))))))

;; wmode(s)/mode(s): default (:default) method
;; reference values from R: DescTools::Mode(c(4,1,4,2,4,2)) == 4; weighted totals via
;; aggregate(ws, by=list(ys), FUN=sum) -> value 2 has the highest total weight (3.5)
(t/deftest wmode
  (let [ys [4 1 4 2 4 2]
        ys2 [:a :b :a :c :a :c]
        ws [1, 3, 0.5, 1.5, 1, 2]]
    (t/is (== 4 (sut/wmode ys)))
    (t/is (== 4 (sut/mode ys)))
    (t/is (== 2 (sut/wmode ys ws)))
    (t/is (= :a (sut/wmode ys2)))
    (t/is (= :c (sut/wmode ys2 ws)))
    (t/is (= '(4) (sut/wmodes ys)))
    (t/is (= '(2) (sut/wmodes ys ws)))
    (t/is (= [1.0 2.0] (sut/modes [1 1 2 2 3])) "tie: R DescTools::Mode(c(1,1,2,2,3)) == c(1,2)")))

;; mode(s): :pearson, :histogram, :kde estimation methods
;; reference values from R on y = c(2,3,3,4,4,4,5,5,6,20):
;; :pearson  -> 3*median(y)-2*mean(y)
;; :histogram -> rice-rule bins (k=ceiling(2*n^(1/3))=5) + the classical grouped-data mode
;;   formula L+h*(fm-f1)/(2fm-f1-f2), matching fastmath's own histogram bin edges/counts
;; :kde -> fastmath's :nrd bandwidth (1.06 * min(sd, IQR/1.34) * n^-0.2) uses the IQR of type 7 as R's
;;   bw.nrd(): 0.8734521448 both ways. Before the kernel density audit the type-6 IQR of Apache Commons
;;   gave 1.1230099004. The mode is the same (4.0) for both bandwidths: the KDE argmax-among-data-points
;;   logic is verified independently via R's density(y, bw=0.8734521448, kernel="gaussian").
(t/deftest mode-estimation-methods-test
  (let [y [2.0 3 3 4 4 4 5 5 6 20]]
    (t/is (m/delta-eq 0.8 (sut/mode y :pearson)))
    (t/is (= [0.8000000000000007] (sut/modes y :pearson)))
    (t/is (m/delta-eq 3.92 (sut/mode y :histogram)))
    (t/is (m/delta-eq 4.0 (sut/mode y :kde)))))

;; an equal split of the weights is the mean of both sides, also when the weights are not exact binary numbers
(t/deftest wmedian-equals-median-test
  (doseq [n (range 1 101)
          w [1 0.1 0.3 (m// 1.0 (double n))]
          :let [vs (range n) ws (repeat n w)]]
    (t/is (== (sut/median vs) (sut/wmedian vs ws :average)) (str n " values, weight " w))
    (t/is (== (sut/median vs :r1) (sut/wmedian vs ws :step)) (str n " values, weight " w)))
  (t/testing "counts as weights are repeated values"
    (t/are [vs ws] (== (sut/median (mapcat repeat ws vs)) (sut/wmedian vs ws :average))
      [20 30 90] [5 4 1]
      [1 2 3 6] [1 3 1 1]
      [6 1 3 2] [1 1 1 3]
      [1 2] [0 3])))

(t/deftest wquantile-boundaries-test
  (doseq [method [:linear :average :step]]
    (t/testing (str method)
      (t/is (= [1.0 1.0 6.0 6.0] (sut/wquantiles [2 1 6 3] [3 1 1 1] [-1.0 0.0 1.0 2.0] method)) "levels outside are clamped")
      (t/is (= [7.0 7.0 7.0] (sut/wquantiles [7] [0.3] [0.0 0.5 1.0] method)) "one value")
      (t/is (m/nan? (sut/wquantile [1 2] [1 1] ##NaN method)) "level NaN")
      (t/is (every? m/nan? [(sut/wmedian [] [] method) (sut/wmedian nil nil method) (sut/wmedian [1 2] [0 0] method)]) "no weight")))
  (t/is (thrown? IllegalArgumentException (sut/wmedian [1 2] [1 1] :unknown))))

(t/deftest minimum-maximum-empty-test
  (doseq [f [sut/minimum sut/maximum]
          vs [[] nil () (double-array 0)]]
    (t/is (m/nan? (f vs))))
  (t/is (every? m/nan? (sut/quantiles [] [0.0 0.5 1.0])))
  (t/is (m/nan? (sut/quantile [] 0.0)))
  (t/is (= [3.0 3.0 3.0 3.0] (for [f [sut/minimum sut/maximum] vs [[3] (double-array [3])]] (f vs)))))

;; weighted quantiles with zero weights: the cumulative weights must stay distinct
(t/deftest wquantile-zero-weights
  (let [vs [5.0 1.0 3.0 2.0 4.0]
        ws [1.0 0.0 1.0 0.0 1.0]
        vs+ [3.0 4.0 5.0]
        ws+ [1.0 1.0 1.0]]
    (doseq [method [:linear :average :step]]
      (t/testing (str method)
        (t/is (v/delta-eq (sut/wquantiles vs+ ws+ [0.1 0.25 0.5 0.75 0.9] method)
                          (sut/wquantiles vs ws [0.1 0.25 0.5 0.75 0.9] method)
                          1.0e-12))))))

(t/deftest double-array-unchanged-test
  (let [data [5.0 1.0 40.0 3.0 2.0 4.0 2.5]]
    (doseq [[label f] {"stats-map" sut/stats-map "hpdi-extent" sut/hpdi-extent "adjacent-values" sut/adjacent-values
                       "adjacent-values, given quartiles" #(sut/adjacent-values % 1.0 4.0 2.0) "l-variation" sut/l-variation
                       "l-moment" #(sut/l-moment % 2) "median" sut/median "robust-stddev" #(sut/robust-stddev % :gini)}
            :let [array (double-array data)]]
      (t/is (= (f data) (f array)) label)
      (t/is (= data (seq array)) label)))
  (t/is (= [40.0 -30.0] (:Outliers (sut/stats-map [40.0 1.0 2.0 3.0 -30.0 2.0 3.0 2.0]))) "outliers in the order of the data"))

(t/deftest bootstrap-ci-statistic-test
  (let [xs [1.0 2.0 3.0 4.0 5.0 9.0]
        [lower upper estimate] (sut/bootstrap-ci xs 0.98 2000 sut/stddev)]
    (t/is (m/delta-eq (sut/stddev xs) estimate))
    ;; the replicates of a standard deviation lie between 0 and 4.4, those of a mean would shift the interval below 0
    (t/is (< 0.0 lower upper (* 2.0 estimate)))))

(t/deftest percentile-bca-constant-test
  (doseq [f [sut/percentile-bca-extent sut/percentile-bc-extent]]
    (t/is (= [5.0 5.0 5.0] (f [5 5 5 5])))))
