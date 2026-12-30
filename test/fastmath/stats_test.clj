(ns fastmath.stats-test
  (:require [fastmath.stats :as sut]
            [fastmath.stats.binary :as bm]
            [clojure.test :as t]
            [clojure.edn :as edn]
            [fastmath.core :as m]
            [clojure.data.csv :as csv]
            [clojure.java.io :as io]
            [fastmath.vector :as v]
            [fastmath.grid :as grid]
            [fastmath.stats.bins :as bins]
            [fastmath.random :as r]
            [fastmath.stats.contingency :as contingency]
            [fastmath.stats.noncentral :as nc]))

(defn transform [spec data]
  (if (sequential? spec)
    (let [[nm f] spec] [nm (f data)])
    [spec (read-string data)]))
(defn zip [header row] (into {} (map transform header row)))
(defn parse-rows  [header rows]  (map (partial zip header) rows))
(defn read-csv
  [fname header]
  (->> (io/resource fname)
       (slurp)
       (csv/read-csv)
       (rest)
       (parse-rows header)))

(defn data->fn
  [data]
  (memoize (fn
             ([] data)
             ([selector] (map selector data))
             ([selector filter-pred] (map selector (filter filter-pred data))))))

(defn by
  ([data f]
   (mapv second (sort-by first (group-by f (data)))))
  ([data f selector]
   (vec (for [group (by data f)]
          (map selector group)))))

(def iris (data->fn (read-csv "iris.csv"
                            [:sepal-length :sepal-width :petal-length :petal-width [:species keyword]])))
(def mtcars (data->fn (read-csv "mtcars.csv"
                              [[:name identity] :mpg :cyl :disp :hp :drat :wt :qsec :vs :am :gear :carb])))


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
  (t/testing "weighted quantiles: :linear and :step methods"
    (let [vs [2.0 5.0 3.0 8.0 1.0 9.0 4.0]
          ws [1.0 2.0 0.5 1.5 3.0 1.0 2.0]]
      (t/are [method res] (v/delta-eq res (sut/wquantiles vs ws [0.1 0.25 0.5 0.75 0.9] method))
        :linear [1.0 1.0 3.5 4.875 7.8]
        :step   [1.0 1.0 4.0 5.0 8.0])
      (t/is (m/delta= 3.5 (sut/wmedian vs ws)) "0.5 quantile, :linear")
      (t/is (= (sut/wquantiles vs ws) (sut/wquantiles vs ws [0.25 0.5 0.75 1.0]))
            "default probs")
      (t/is (= (sut/wquantiles vs ws [0.1 0.25 0.5 0.75 0.9])
               (mapv #(sut/wquantile vs ws %) [0.1 0.25 0.5 0.75 0.9]))
            "vector form agrees with repeated single-value calls")
      ;; :average ("midpoint of step-before/step-after") intentionally left untested here:
      ;; no equivalent found in R's spatstat.geom::weighted.quantile type options (1-4 tried,
      ;; none matched); see the audit note for this group.
      )))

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

;; kullback-leibler-divergence / jensen-shannon-divergence (deprecated)
;; reference values: manual R computation of sum(p*log(p/q)) (p=0 terms skipped by convention)

(t/deftest divergence-deprecated-test
  (let [p1 [0.2 0.3 0.5] q1 [0.1 0.4 0.5]
        p2 [0.0 0.5 0.5] q2 [0.2 0.3 0.5]]
    (t/is (m/delta-eq 0.0523248144 (sut/kullback-leibler-divergence p1 q1)))
    (t/is (= (sut/kullback-leibler-divergence p1 q1) (sut/kullback-leibler-divergence [p1 q1]))
          "2-seq-wrapped arity")
    (t/is (m/delta-eq 0.2554128119 (sut/kullback-leibler-divergence p2 q2)) "p=0 term skipped by convention")
    (t/is (m/delta-eq 0.0120786284 (sut/jensen-shannon-divergence p1 q1)))
    ;; bug fixed this session: when q=0 but p>0, the term was silently dropped instead of
    ;; making the whole divergence +Inf, producing a mathematically impossible negative KL
    ;; divergence (KL >= 0 always, by Gibbs' inequality) -- confirmed pre-fix: -0.3466 for
    ;; p=[0.5 0.5] q=[0.0 1.0]; post-fix: correctly +Inf
    (t/is (m/pos-inf? (sut/kullback-leibler-divergence [0.5 0.5] [0.0 1.0]))
          "q=0 with p>0 forces +Inf, per the standard KL-divergence definition")
    (t/is (m/delta= 0.0 (sut/kullback-leibler-divergence [0.0 0.0] [0.5 0.5]))
          "degenerate all-p-zero case is 0.0 (was the incorrect +Inf fallback pre-fix)")))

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

;; effect size
;; reference values: R, group1=mtcars$mpg[am==0] (n=19), group2=mtcars$mpg[am==1] (n=13).
;; cohens-d/-corrected: manual pooled-sd formulas, `:unbiased` cross-checked vs the
;; pooled-variance group's ANOVA-MSE identity. hedges-g/-corrected/*: same formulas plus
;; the exact J = exp(lgamma(df/2) - log(sqrt(df/2)) - lgamma((df-1)/2)) correction.
;; glass-delta: (mean1-mean2)/sd(group2). means-ratio(-corrected): mean1/mean2, Bickel-Doksum
;; J-adjusted variant. cliffs-delta/ameasure/wmw-odds: manual sign-sum / rank-sum formulas.
;; cohens-u3: proportion of group2 below median(group1).
;; cohens-u2/-u1: see the dedicated cohens-u2-global-minimum-test below (bug fixed this
;; session: Brent's method converged to a non-global local minimum of this non-unimodal,
;; piecewise-constant objective; replaced with an exact finite-breakpoint search).

(def mpgs (by mtcars :am :mpg))

(t/deftest effect-size-test
  (t/are [res f attr] (m/delta= res (apply f (mpgs 0) (mpgs 1) attr))
    -1.477947 sut/cohens-d nil
    -1.477947 sut/cohens-d [:unbiased]
    -1.526417 sut/cohens-d [:biased]
    -1.411046 sut/cohens-d [:avg]
    -1.440688 sut/cohens-d-corrected nil
    -1.440688 sut/cohens-d-corrected [:unbiased]
    -1.490360 sut/cohens-d-corrected [:biased]
    -1.4779470958015888 sut/hedges-g nil
    -1.4406879253191958 sut/hedges-g-corrected nil
    -1.4406354024018648 sut/hedges-g* nil
    -1.174886 sut/glass-delta nil
    0.7029826 sut/means-ratio nil
    0.7021799 sut/means-ratio-corrected nil
    -0.659919 sut/cliffs-delta nil
    0.1700405 sut/ameasure nil
    0.204878 sut/wmw-odds nil
    0.1538462 sut/cohens-u3 nil))

;; cohens-u1-normal/u2-normal/u3-normal: R pnorm() applied to fastmath's own cohens-d
;; (-1.4779470958015888, full double precision, :unbiased); d=-1.4779470958015888 =>
;; p=pnorm(0.5*abs(d))=0.77003847002150, u1=(2p-1)/p, u2=p, u3=pnorm(d).
(t/deftest cohens-u-normal-test
  (let [g1 (mpgs 0) g2 (mpgs 1)]
    (t/is (m/delta-eq 0.70136358255960 (sut/cohens-u1-normal g1 g2)))
    (t/is (m/delta-eq 0.77003847002150 (sut/cohens-u2-normal g1 g2)))
    (t/is (m/delta-eq 0.06971096959831 (sut/cohens-u3-normal g1 g2)))))

;; cohens-u2/cohens-u1: bug fixed this session (blame: implementation bug). cohens-u2's
;; objective -- min(|icdf1(p)-icdf2(1-p)|, |icdf1(1-p)-icdf2(p)|) over p in [0.5,1], where
;; icdf1/icdf2 are empirical (real-discrete-distribution) step-function quantiles -- is
;; piecewise-constant and generally non-unimodal, so the old `opt/minimize :brent` search
;; could (and did, on the mtcars case below) converge to a non-global local minimum.
;; Fixed by replacing it with an exact search over the finite set of breakpoints where the
;; objective can change value (each sample's empirical cumulative-probability breakpoints
;; and their 1-p reflections): each resulting shelf is sampled at its *midpoint* (never
;; exactly on a jump boundary, avoiding floating-point ambiguity about which side of a jump
;; a boundary value falls on) to find the minimal shelf, but its *left edge* is reported
;; (so two identical/fully-overlapping samples, whose minimal shelf always starts exactly at
;; p=0.5, canonically report u2=0.5). Every edge is *also* evaluated directly: two of the
;; objective's four icdf lookups are taken at `1-p`, which is non-increasing in p, so whenever
;; a direct breakpoint of one sample coincides with 1 minus a breakpoint of either sample, the
;; objective has an isolated single point (invisible to shelf-midpoint sampling) that can be
;; the true global minimum -- see the "isolated single-point minimum" case below. Ties are
;; broken toward the smallest p. All reference values below are cross-checked against a
;; brute-force grid search (100k-5M points) over [0.5,1] confirming the reported p attains the
;; true global minimum of the objective -- not against R, whose default (continuous,
;; interpolated) quantile convention differs from fastmath's step-function empirical icdf, so
;; an exact numeric match to R is not expected (this was the pre-existing disabled assertion's
;; root cause, now correctly characterized rather than just flagged).
(t/deftest cohens-u2-global-minimum-test
  (t/testing "mtcars case: old Brent-based value (0.7977457514062631) was NOT the true minimum"
    (let [g1 (mpgs 0) g2 (mpgs 1)]
      (t/is (m/delta-eq 0.7692307692307692 (sut/cohens-u2 g1 g2)))
      (t/is (m/delta-eq 0.7692307692307692 (sut/cohens-u2 g2 g1)) "symmetric")
      (t/is (m/delta-eq 0.6999999999999998 (sut/cohens-u1 g1 g2)))))
  (t/testing "isolated single-point minimum: group1's breakpoint 11/16=0.6875 exactly equals
1 minus group2's breakpoint 5/16=0.3125, so p=0.6875 alone attains distance 0 while both
0.68749999 and 0.68750001 attain distance 1 -- no shelf-midpoint sees this point"
    (let [g1 [9.0 7.0 5.0 5.0 6.0 5.0 6.0 6.0 10.0 5.0 6.0 9.0 9.0 1.0 2.0 6.0]
          g2 [8.0 7.0 6.0 9.0 7.0 9.0 8.0 7.0 7.0 9.0 2.0 10.0 1.0 3.0 9.0 1.0]]
      (t/is (m/delta-eq 0.6875 (sut/cohens-u2 g1 g2)))
      (t/is (m/delta-eq 0.6875 (sut/cohens-u2 g2 g1)) "symmetric")))
  (t/testing "identical groups: complete overlap, minimal distance is 0 on a shelf starting at 0.5"
    (t/is (m/delta-eq 0.5 (sut/cohens-u2 [1.0 2.0 3.0] [1.0 2.0 3.0])))
    (t/is (m/delta-eq 0.5 (sut/cohens-u2 [1.0 2.0 3.0 4.0 5.0] [1.0 2.0 3.0 4.0 5.0])))
    (t/is (m/delta-eq 0.0 (sut/cohens-u1 [1.0 2.0 3.0] [1.0 2.0 3.0]))))
  (t/testing "fully separated groups: minimal shelf is not the first one tried"
    (t/is (m/delta-eq 0.6666666666666666 (sut/cohens-u2 [1.0 2.0 3.0] [10.0 11.0 12.0])))
    (t/is (m/delta-eq 0.4999999999999999 (sut/cohens-u1 [1.0 2.0 3.0] [10.0 11.0 12.0])))))

;; p-overlap: group1=[0..4], group2=[2..6], explicit gaussian bandwidth h=1.0 (fixed, to make
;; the reference reproducible independent of fastmath's own bandwidth-estimation rule).
;; Reference: independent R re-implementation of the exact same Gaussian-KDE formula
;; (f(x) = mean(dnorm((x-data)/h))/h), pointwise min of f1,f2, Simpson-integrated over the
;; matching widened domain -> 0.60964001. fastmath's own integration approximates
;; integral(min(f1,f2)) by summing, over `:steps` partition pieces, min(integral(f1 over
;; piece), integral(f2 over piece)) -- exact only in the limit of fine partitioning (an
;; approximation of the true value, not a bug); verified by observing monotonic convergence
;; toward the R reference as `:steps` increases (500 -> 0.60965834, 20000 -> 0.60964002).
(t/deftest p-overlap-test
  (t/is (m/delta-eq 0.60964001 (sut/p-overlap [0.0 1.0 2.0 3.0 4.0] [2.0 3.0 4.0 5.0 6.0]
                                               {:bandwidth 1.0 :steps 20000}))))

;; effect size - correlations

(t/deftest effect-size-correlation-test
  (t/are [res f] (m/delta= res (f (mtcars :cyl) (mtcars :mpg)))
    -0.852162 sut/pearson-r
    0.72618 sut/r2-determination
    0.72618 sut/eta-sq
    0.7105671 sut/omega-sq
    0.7170527 sut/epsilon-sq)
  (t/are [method res] (m/delta= res (sut/cohens-f2 (mtcars :cyl) (mtcars :mpg) method))
    :eta 2.652034
    :omega 2.455032
    :epsilon 2.534227)
  (t/are [method res] (m/delta= res (sut/cohens-f (mtcars :cyl) (mtcars :mpg) method))
    :eta 1.628507
    :omega 1.566854
    :epsilon 1.5919255)
  (t/is (m/delta= 2.0921305 (sut/cohens-q (sut/pearson-correlation
                                           (iris :petal-width) (iris :petal-length))
                                          (sut/pearson-correlation
                                           (iris :sepal-width) (iris :sepal-length)))))
  (t/is (m/delta= 2.0921305 (sut/cohens-q (iris :petal-width) (iris :petal-length)
                                          (iris :sepal-width) (iris :sepal-length))))
  (t/is (m/delta= -1.9568811 (sut/cohens-q (mtcars :mpg)
                                           (mtcars :cyl) (mtcars :am)))))

;; contingency-table builders and marginals
;; reference values are manually-counted expected frequencies/sums (pure data-munging functions,
;; independently hand-counted from the fixtures rather than via an external statistics package)

(t/deftest contingency-table-builders-test
  (t/is (= {:a 3 :b 2 :c 1} (sut/contingency-table [:a :b :a :c :a :b])))
  (t/is (= {[:x 1] 3, [:y 2] 2, [:y 1] 1, [:x 2] 1}
           (sut/contingency-table [:x :x :y :y :x :y :x] [1 1 2 1 2 2 1])))
  (let [rows [[10 5 0] [3 12 7]]]
    (t/is (= {[0 0] 10 [0 1] 5 [1 0] 3 [1 1] 12 [1 2] 7}
             (sut/rows->contingency-table rows)))
    (let [{:keys [rows cols n diag]} (sut/contingency-table->marginals rows)]
      (t/is (= [[0 15.0] [1 22.0]] rows))
      (t/is (= [[0 13.0] [1 17.0] [2 7.0]] cols))
      (t/is (m/delta= 37.0 n))
      (t/is (= [[[0 0] 10] [[1 1] 12]] diag)))))

;; mcc (Matthews Correlation Coefficient)
;; reference: 2x2 classic formula (a*d-b*c)/sqrt((a+b)(a+c)(b+d)(c+d)); RxC multiclass generalization
;; cross-checked against Python sklearn.metrics.matthews_corrcoef on a 3-class confusion matrix,
;; verified both via a pre-built confusion matrix and via the raw-label 2-sequence arity

(t/deftest mcc-test
  (t/is (m/delta= 0.6847367880 (sut/mcc [[30 10] [5 55]])))
  (let [cm [[3 2 0] [0 2 2] [1 0 4]]
        y-true [0 0 0 1 1 1 2 2 2 2 0 1 2 0]
        y-pred [0 0 1 1 1 2 2 2 0 2 0 2 2 1]]
    (t/is (m/delta= 0.4651302547 (sut/mcc cm)))
    (t/is (m/delta= 0.4651302547 (sut/mcc y-true y-pred)))))

;; nominal association (chi-squared based)
;; reference values from R: DescTools::{CramerV,ContCoef,TschuprowT}(mtcars$cyl, mtcars$am),
;; cross-checked against Python's dython.nominal.cramers_v(bias_correction=False) (dython's default
;; bias_correction=True additionally applies scipy's Yates continuity correction for 2x2 tables,
;; which is not applicable here since cyl has 3 levels)

(t/deftest nominal-association-test
  (t/are [f res] (m/delta= res (f (mtcars :cyl) (mtcars :am)))
    sut/cramers-v           0.5226355372
    sut/cramers-v-corrected 0.4643125760
    sut/cramers-c           0.4631903544
    sut/tschuprows-t        0.4394823497
    sut/cohens-w            0.5226355372))

;; power divergence tests, incl. Yates' continuity correction for 2x2 tables
;; reference values from R: chisq.test(matrix(c(70,4,2,40), nrow=2, byrow=TRUE), correct=TRUE/FALSE)
;; and Python: scipy.stats.chi2_contingency(tab, correction=TRUE/FALSE, lambda_='log-likelihood')

(def t2x2 [[70 2] [4 40]])

(t/deftest power-divergence-test-yates
  (let [res (sut/chisq-test t2x2)]
    (t/is (m/delta= 91.8380458380 (:stat res)))
    (t/is (= 1 (:df res)))
    (t/is (m/delta= 88.0620571871 (:yates res)) "Yates-corrected statistic, matches R's chisq.test(correct=TRUE)")
    (t/is (contains? res :yates-p-value)))
  (let [res (sut/multinomial-likelihood-ratio-test t2x2)]
    (t/is (m/delta= 106.7810675108 (:stat res)))
    (t/is (m/delta= 101.1087556019 (:yates res)) "Yates correction generalizes to other lambda values (here: G-test)"))
  (t/testing "Yates' correction only applies to 2x2 tables (df = 1)"
    (let [res (sut/chisq-test [[3 8] [4 3] [12 2]])]
      (t/is (= 2 (:df res)))
      (t/is (not (contains? res :yates)))
      (t/is (not (contains? res :yates-p-value))))))

;; remaining power-divergence lambda variants (lambda=-2,-1,-0.5,2/3), incl. the base
;; power-divergence-test fn called directly (goodness-of-fit and independence dispatch branches)
;; reference: independent Cressie-Read formula reimplementation in R:
;;   lambda=0:  2*sum(obs*log(obs/exp))
;;   lambda=-1: 2*sum(exp*log(exp/obs))
;;   else:      (2/(lambda*(lambda+1))) * sum(obs*((obs/exp)^lambda - 1))
;; applied manually to both a goodness-of-fit fixture (observed counts vs custom :p probabilities)
;; and an independence (3x3 contingency table) fixture; also spot-checks Yates' correction
;; generalizes correctly to lambda=-1 on a 2x2 table.

(t/deftest power-divergence-remaining-lambdas-test
  (let [obs [10 20 30 25 15]
        p [0.15 0.25 0.30 0.20 0.10]]
    (t/are [f stat] (let [res (f obs {:p p})]
                      (and (m/delta= stat (:stat res)) (= 4 (:df res))))
      sut/minimum-discrimination-information-test 6.2860865942
      sut/neyman-modified-chisq-test              6.4166666667
      sut/freeman-tukey-test                      6.2699441774
      sut/cressie-read-test                       6.3583136471)
    (t/is (m/delta= 6.2860865942 (:stat (sut/power-divergence-test obs {:p p :lambda -1.0}))))
    (t/is (= 4 (:df (sut/power-divergence-test obs {:p p :lambda -1.0})))
          "power-divergence-test's own goodness-of-fit dispatch branch"))
  (let [tab [[20 15 30] [10 25 5] [8 12 22]]]
    (t/are [f stat] (let [res (f tab)]
                      (and (m/delta= stat (:stat res)) (= 4 (:df res)) (m/delta= 147.0 (:n res))))
      sut/minimum-discrimination-information-test 27.8910368298
      sut/neyman-modified-chisq-test              35.5357903623
      sut/freeman-tukey-test                      25.7249037347
      sut/cressie-read-test                       23.2659726491)
    (t/is (m/delta= 27.8910368298 (:stat (sut/power-divergence-test tab {:lambda -1.0})))
          "power-divergence-test's own independence dispatch branch"))
  (t/testing "Yates' correction generalizes to lambda=-1 (minimum-discrimination-information-test)"
    (let [res (sut/minimum-discrimination-information-test [[18 7] [5 20]])]
      (t/is (m/delta= 15.9732388129 (:stat res)))
      (t/is (m/delta= 13.2498081331 (:yates res))))))

;; power-divergence-test's third dispatch branch: raw data + a distribution object + :bins
;; (goodness-of-fit against a distribution's binned probability mass, via the private
;; quantize-distribution helper). No independent R replication of the binning/RNG state is
;; feasible here, so this is a composition check: the same expected counts are recomputed from
;; scratch using fastmath's own already-independently-verified `histogram` (group 16) and
;; `fastmath.random/cdf` (distribution namespace's own test suite), fed through the same
;; Cressie-Read formula verified above, and compared against power-divergence-test's own result.

(t/deftest power-divergence-distribution-gof-test
  (let [distr (r/distribution :normal {:mu 0.0 :sd 1.0})
        data (vec (r/->seq distr 200))
        res (sut/power-divergence-test data {:p distr :bins 5 :lambda -1.0})
        {:keys [step bins]} (sut/histogram data 5)
        last-idx (dec (count bins))
        counts (map second bins)
        n (double (reduce + counts))
        probs (map-indexed (fn [id [^double s]]
                             (cond
                               (= id 0) (r/cdf distr (+ s step))
                               (= id last-idx) (- 1.0 (r/cdf distr s))
                               :else (- (r/cdf distr (+ s step)) (r/cdf distr s))))
                           bins)
        expected (map #(* n %) probs)
        manual-stat (* 2.0 (reduce + (map (fn [^double e ^double o] (* e (- (Math/log e) (Math/log o))))
                                          expected counts)))]
    (t/is (m/delta= manual-stat (:stat res)))
    (t/is (= 4 (:df res)))
    (t/is (m/delta= 200.0 (:n res)))))

;; the bootstrap confidence interval of power-divergence-test resamples counts from a multinomial distribution
;; with n trials (Random Audit 8.1: the option was passed as `:trials`, which the constructor ignores, so every
;; resample had the default 10 trials and the interval did not shrink like 1/sqrt(n)).
;; For p = 0.5 the width of the interval of a proportion is about 2 * 1.96 * sqrt(0.25 / n): 0.196 for n = 100,
;; 0.062 for n = 1000, ratio sqrt(10) = 3.16. Before the fix the measured ratio was 10.0 (widths 0.06 and 0.006:
;; the 10 trial counts divided by n). power-divergence-test has no rng option, so the multinomial gets a seeded rng.

(defn- pdt-ci-widths
  "Widths of the bootstrap confidence intervals (2000 resamples, seeded) of the categories for `counts` and p = 0.5."
  [counts]
  (let [distribution r/distribution]
    (with-redefs [r/distribution (fn [k opts] (distribution k (assoc opts :rng (r/rng :mersenne 2024))))]
      (->> (sut/power-divergence-test counts {:p [0.5 0.5] :bootstrap-samples 2000})
           :confidence-interval
           (mapv (fn [[^double lo ^double hi]] (- hi lo)))))))

(t/deftest power-divergence-bootstrap-ci-scales-with-n-test
  (let [small (pdt-ci-widths [60 40])
        large (pdt-ci-widths [600 400])]
    (t/is (= small (pdt-ci-widths [60 40])) "seeded: reproducible")
    (doseq [[s l] (map vector small large)]
      (t/is (<= 2.4 (/ s l) 4.0) "width ratio of n = 100 and n = 1000 is about sqrt(10)"))
    (t/is (every? #(m/delta= 0.196 % 0.03) small) "n = 100: 2 * 1.96 * sqrt(0.25 / 100)")
    (t/is (every? #(m/delta= 0.062 % 0.01) large) "n = 1000: 2 * 1.96 * sqrt(0.25 / 1000)")))

;; pairwise-regression correlation-based effect sizes
;; reference values from R: lm(g1 ~ g2); manual SSreg/SStot/MSE formulas for omega2/epsilon2;
;; cor(g1,g2) for pearson-r/r2-determination

(t/deftest effect-size-pairwise-regression-test
  (let [g1 [2.3 4.5 3.1 5.6 6.2 4.8 3.9 5.1 4.4 6.0]
        g2 [1.1 2.5 1.8 3.2 3.9 2.7 2.1 3.0 2.4 3.5]]
    (t/is (m/delta= 0.9914320117 (sut/pearson-r g1 g2)))
    (t/is (m/delta= 0.9829374338 (sut/r2-determination g1 g2)))
    (t/is (m/delta= 0.9829374338 (sut/eta-sq g1 g2)) "eta-sq equals r2-determination by construction")
    (t/is (m/delta= 0.9787171847 (sut/omega-sq g1 g2)))
    (t/is (m/delta= 0.9808046130 (sut/epsilon-sq g1 g2)))
    (t/are [type f2 f] (and (m/delta= f2 (sut/cohens-f2 g1 g2 type))
                           (m/delta= f (sut/cohens-f g1 g2 type)))
      :eta     57.6078312108 7.5899822932
      :omega   45.9862649686 6.7813173476
      :epsilon 51.0958499652 7.1481361183)))

;; cohens-q: difference of Fisher z-transformed correlations
;; reference: R atanh(r1)-atanh(r2); 3-/4-arity checked structurally against fastmath's own
;; already-verified pearson-correlation composed with atanh (R's RNG can't be reproduced in Clojure,
;; so the composition itself, not a specific dataset, is the thing under test)

(t/deftest cohens-q-test
  (t/is (m/delta= 0.2397865401 (sut/cohens-q 0.5 0.3)))
  (let [gg1 [1.2 3.4 2.1 5.6 4.4 3.3 6.1 2.8 4.9 3.7 5.2 1.9 4.1 3.0 5.8]
        gg2a [2.1 4.0 1.8 5.2 4.9 2.7 6.5 3.1 4.2 3.9 5.5 2.2 3.8 2.9 6.0]
        gg2b [6.0 1.1 5.5 2.0 1.9 4.8 0.9 5.1 2.5 3.6 1.2 5.9 3.0 4.5 0.8]
        gg1b [3.1 2.2 4.5 1.8 5.0 2.9 3.6 4.1 2.0 5.3 1.5 3.8 2.6 4.9 3.3]
        gg2bb [1.9 4.2 2.1 5.5 1.2 4.8 2.7 3.0 5.1 1.6 4.4 2.3 5.0 1.8 3.5]
        ra (sut/pearson-correlation gg1 gg2a)
        rb (sut/pearson-correlation gg1 gg2b)
        rd (sut/pearson-correlation gg1b gg2bb)]
    (t/is (m/delta= (m/- (m/atanh ra) (m/atanh rb)) (sut/cohens-q gg1 gg2a gg2b)))
    (t/is (m/delta= (m/- (m/atanh ra) (m/atanh rd)) (sut/cohens-q gg1 gg2a gg1b gg2bb)))))

;; kruskal effect size

(t/deftest effect-size-kruskal
  (t/is (m/delta= 0.8305211 (sut/rank-epsilon-sq (by mtcars :cyl :mpg))))
  (t/is (m/delta= 0.818833 (sut/rank-eta-sq (by mtcars :cyl :mpg))))
  (t/testing "manual small fixture cross-checked against R kruskal.test(H) formulas"
    (let [xss [[1 2 3 4 5] [6 7 8 9] [2.5 10 11 12]]]
      (t/is (m/delta= 0.4398901099 (sut/rank-eta-sq xss)))
      (t/is (m/delta= 0.5332417582 (sut/rank-epsilon-sq xss))))))

;; one-way ANOVA (correlation ratio) effect size
;; reference values from R: aov(mpg ~ factor(cyl), data = mtcars); effectsize::{eta,omega,epsilon}_squared, cohens_f

(t/deftest effect-size-anova
  (let [xss (by mtcars :cyl :mpg)]
    (t/is (m/delta= 0.7324600596 (sut/anova-eta-sq xss)))
    (t/is (m/delta= 0.7074821420 (sut/anova-omega-sq xss)))
    (t/is (m/delta= 0.7140090293 (sut/anova-epsilon-sq xss)))
    (t/are [type f2 f] (and (m/delta= f2 (sut/anova-cohens-f2 xss type))
                           (m/delta= f (sut/anova-cohens-f xss type)))
      :eta     2.7377596728 1.6546176818
      :omega   2.4185947035 1.5551831736
      :epsilon 2.4966138875 1.5800676845))
  (let [xss [[45 70 29 15 21] [40 20 30 42] [65 95 80 70 85 73]]]
    (t/is (m/delta= 0.7033195021 (sut/anova-eta-sq xss)))
    (t/is (m/delta= 0.6380968449 (sut/anova-omega-sq xss)))
    (t/is (m/delta= 0.6538727524 (sut/anova-epsilon-sq xss)))
    (t/is (m/delta= 2.3706293706 (sut/anova-cohens-f2 xss)))
    (t/is (m/delta= 1.5396848283 (sut/anova-cohens-f xss))))
  (t/testing "omega/epsilon are clamped at zero for a near-null effect"
    (let [xss [[5 5 5 6] [5 4 5 5] [6 5 5 4]]]
      (t/is (m/delta= 0.125 (sut/anova-eta-sq xss)))
      (t/is (m/delta= 0.0 (sut/anova-omega-sq xss)))
      (t/is (m/delta= 0.0 (sut/anova-epsilon-sq xss))))))

;; entropy, mutual information and Theil's U (uncertainty coefficient)
;; reference values from R: DescTools::UncertCoef(mtcars$cyl, mtcars$am) (fully populated 3x2 table);
;; for the sparse cyl x gear table (which has empty cells) reference values were computed by summing
;; -sum(p*log(p)) over the observed (non-zero) cells only, matching this implementation, since
;; DescTools's own zero-cell correction perturbs the result by a tiny, cell-count-dependent amount.

(t/deftest entropy-and-theils-u-test
  (t/is (m/delta= 1.0612039760 (sut/entropy (mtcars :cyl))))
  (t/is (m/delta= 0.6754645825 (sut/entropy (mtcars :am))))
  (t/is (m/delta= 1.5914372257 (sut/joint-entropy (mtcars :cyl) (mtcars :am))))
  (t/is (m/delta= 0.1452313328 (sut/mutual-information (mtcars :cyl) (mtcars :am))))
  (t/is (m/delta= 1.5309937135 (sut/entropy (mtcars :cyl) 2.0)) "entropy in bits")
  (t/is (m/delta= 0.6931471806 (sut/entropy {:a 0.5 :b 0.5})) "accepts a probability/frequency map")
  (t/is (m/delta= 0.1672527922 (sut/theils-u (mtcars :cyl) (mtcars :am))) "defaults to :symmetric")
  (t/are [dir res] (m/delta= res (sut/theils-u (mtcars :cyl) (mtcars :am) dir))
    :symmetric 0.1672527922
    :group1    0.1368552475
    :group2    0.2150095453)
  (t/testing "sparse contingency table (some cyl x gear combinations do not occur)"
    (t/are [dir res] (m/delta= res (sut/theils-u (mtcars :cyl) (mtcars :gear) dir))
      :symmetric 0.3504371541
      :group1    0.3424817995
      :group2    0.3587708805))
  (t/testing "a constant sequence has zero entropy, and normalizing by it gives NaN"
    (t/is (m/delta= 0.0 (sut/entropy (repeat 10 :a))))
    (t/is (m/nan? (sut/theils-u (repeat 10 :a) (mtcars :am) :group1)))))

;; 2x2 contingency

(def c2x2 (sut/contingency-2x2-measures-all 70 2 4 40))
(def c2x2p (sut/contingency-2x2-measures-all 70 40 40 40))
(def c2x2rr (sut/contingency-2x2-measures-all 15 135 100 150))
(def c2x2ri (sut/contingency-2x2-measures-all 75 75 100 150))

(defn seq-delta-eq
  ([a b] (seq-delta-eq a b 1.0e-6))
  ([a b ^double acc] (every? identity (map #(m/delta-eq %1 %2 acc) a b))))

(defn map-delta-eq
  ([keys a b] (map-delta-eq keys a b 1.0e-6))
  ([keys a b acc]
   (let [f (apply juxt keys)]
     (seq-delta-eq (f a) (f b) acc))))

;; source: wiki, https://statpages.info/ctab2x2.html, https://arxiv.org/pdf/2203.09628.pdf --
;; re-verified 2026-09-21 by independently reproducing every :measures/:p-values formula from
;; standard textbook definitions in R (not by reading fastmath's implementation) and comparing;
;; :p-values tightened from the pre-existing 1e-3 literals to exact R pchisq() values.
(t/deftest contingency-2x2-measures-test
  (t/is (map-delta-eq [:chi2 :yates :cochran-mantel-haenszel]
                      (:p-values c2x2p)
                      {:chi2 0.06015674717006436 :yates 0.08348067296735406
                       :cochran-mantel-haenszel 0.06083537556771568}))
  (t/are [ks vs] (seq-delta-eq ((juxt :a :b :c :d) (get-in c2x2 ks)) vs 1.0e-3)
    [:expected] [45.931 26.069 28.069 15.931]
    [:proportions :table] [0.603 0.017 0.034 0.345]
    [:proportions :rows]  [0.972 0.028 0.091 0.909]
    [:proportions :cols]  [0.946 0.048 0.054 0.952])
  (t/is (map-delta-eq [:row1 :row2 :col1 :col2]
                      (:marginals (:proportions c2x2))
                      {:row1 0.621 :row2 0.379 :col1 0.638 :col2 0.362} 1.0e-3))
  (t/is (= (:table c2x2) {:a 70 :b 2 :c 4 :d 40}))
  (t/is (= (:marginals c2x2) {:row1 72 :row2 44 :col1 74 :col2 42 :total 116}))
  (t/are [v k] (m/delta= v (c2x2 k))
    350.0 :OR
    (m/log 350.0) :lOR
    116 :n
    10.6944444 :RR
    (m/sqrt (+ (/ 70.0) (/ 2.0) (/ 4.0) (/ 40.0))) :SE)
  (t/are [v k] (m/delta= v (get-in c2x2 [:measures k]))
    0.889172 :cohens-kappa
    0.994302 :yules-q
    0.8897794 :phi
    0.8891367 :scotts-pi
    0.9589041 :F1
    0.9030371 :gwets-ac1
    0.8965517 :holley-guilfords-g
    0.6666667 :mcnemars-chi2
    0.987322 :TCC
    0.664735 :PCC
    0.940078 :PCC-adjusted
    0.9589041 :F1
    0.8985198 :yules-y
    0.9030371 :gwets-ac1
    0.8813131 :youdens-j
    0.803805 :huberts-gamma
    0.9057971 :bangdiwalas-b
    91.838046 :chi2
    88.062057 :yates
    91.046338 :cochran-mantel-haenszel
    (m/sqrt (/ 91.838046 116.0)) :cramers-v
    2.1941417568110757 :cohens-h)
  (t/are [v k] (m/delta= v (get-in c2x2rr [:risk k]))
    150 :ES
    250 :CS
    0.1 :EER
    0.4 :CER
    0.3 :ARR
    3.333333 :NNT
    0.25 :RR
    0.75 :RRR
    0.75 :PFu
    (- (/ 15.0 150.0)
       (/ 100.0 250.0)) :RD)
  (t/are [v k] (m/delta= v (get-in c2x2ri [:risk k]))
    150 :ES
    250 :CS
    0.5 :EER
    0.4 :CER
    0.1 :ARI
    10.0 :NNH
    1.25 :RR
    0.25 :RRI
    0.2 :AFe
    (- (/ 75.0 150.0)
       (/ 100.0 250.0)) :RD))

;; contingency-2x2-measures-all / contingency-2x2-measures: all 4 documented input formats
;; (4 args; flat 4-seq; nested rows [[a b] [c d]]; map) must agree.
(t/deftest contingency-2x2-input-formats-test
  (t/testing "contingency-2x2-measures-all: all input formats agree"
    (t/is (= c2x2 (sut/contingency-2x2-measures-all [70 2 4 40])))
    (t/is (= c2x2 (sut/contingency-2x2-measures-all {:a 70 :b 2 :c 4 :d 40})))
    ;; bug fixed this session (blame: implementation bug): the single-argument nested-rows
    ;; form documented in the docstring -- (contingency-2x2-measures-all [[a b] [c d]]) --
    ;; threw an ArityException; only the *separate*-arguments 2-arity form
    ;; (contingency-2x2-measures-all [a b] [c d]) actually worked. Fixed by disambiguating
    ;; the single-arg case (mirroring fastmath.stats.binary/infer-confusion-matrix's existing
    ;; "pair of pairs" vs "flat sequence" pattern) so both forms now agree.
    (t/is (= c2x2 (sut/contingency-2x2-measures-all [[70 2] [4 40]])) "previously threw ArityException")
    (t/is (= c2x2 (sut/contingency-2x2-measures-all [70 2] [4 40]))))
  (t/testing "contingency-2x2-measures: subset matches contingency-2x2-measures-all, all input formats agree"
    (let [expected (assoc (:measures c2x2) :OR (:OR c2x2))]
      (t/is (= expected (sut/contingency-2x2-measures 70 2 4 40)))
      (t/is (= expected (sut/contingency-2x2-measures [70 2 4 40])))
      (t/is (= expected (sut/contingency-2x2-measures {:a 70 :b 2 :c 4 :d 40})))
      (t/is (= expected (sut/contingency-2x2-measures [[70 2] [4 40]])) "previously threw ArityException")
      (t/is (= expected (sut/contingency-2x2-measures [70 2] [4 40]))))))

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

;; binomial-ci: reference R binom::binom.confint(x, n, methods=c(8 shared methods)) for 8 of the
;; 9 methods; :arcsine (not in that package) verified via its standard closed-form manual R
;; formula (sin(asin(sqrt(p)) +- z/(2*sqrt(n)))^2). x=23, n=50.
(t/deftest binomial-ci-test
  (let [res (sut/binomial-ci 23 50 :all)]
    (t/are [k lo hi] (and (m/delta-eq lo (first (res k)))
                           (m/delta-eq hi (second (res k))))
      :asymptotic     0.3218538187 0.5981461813
      :agresti-coull  0.3296681238 0.5960396842
      :clopper-pearson 0.3181491786 0.6067580239
      :wilson         0.3296965219 0.5960112860
      :prop.test      0.3206340998 0.6054718510
      :cloglog        0.3188005138 0.5900967075
      :logit          0.3281671048 0.5976784840
      :probit         0.3269085628 0.5977773762
      :arcsine        0.3251427495 0.5979107922)
    (t/is (every? #(m/delta-eq 0.46 (nth (res %) 2)) (keys res)) "estimated p is x/n for every method")))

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

;; p-value: reference is manual R pnorm() (continuous, standard normal) and manual R ppois()
;; (discrete, Poisson lambda=5, exercising the k-1 continuity correction for CCDF-based sides).
(t/deftest p-value-test
  (t/testing "continuous (default normal distribution): two-sided/greater/less and their aliases"
    (t/are [res sides] (m/delta-eq res (sut/p-value r/default-normal 1.5 sides))
      0.1336144025 :two-sided
      0.1336144025 :both
      0.0668072013 :one-sided-greater
      0.0668072013 :right
      0.9331927987 :one-sided-less
      0.9331927987 :left
      0.9331927987 :one-sided)
    (t/is (m/delta-eq 0.1336144025 (sut/p-value 1.5)) "1-arity defaults to :two-sided vs default-normal")
    (t/is (m/delta-eq 0.1336144025 (sut/p-value r/default-normal 1.5)) "2-arity defaults to :two-sided"))
  (t/testing "discrete (Poisson, lambda=5): CCDF-based sides apply the k-1 continuity correction"
    (let [pois (r/distribution :poisson {:p 5.0})]
      (t/are [res sides] (m/delta-eq res (sut/p-value pois 8.0 sides))
        0.2667433481 :two-sided
        0.1333716741 :one-sided-greater
        0.9319063653 :one-sided-less))))

;; skewness-test / kurtosis-test / normality-test / jarque-bera-test / bonett-seier-test /
;; binomial-test. Reference: R packages moments (agostino.test, anscombe.test, jarque.test) and
;; tseries (jarque.bera.test) for the first/second/fourth; normality-test (K^2 omnibus)
;; cross-checked by composing the already-verified skew-Z/kurt-Z into K^2=Z1^2+Z2^2 and an
;; independent R pchisq(K2,2) call; bonett-seier-test's omega/Z/p-value transform verified via
;; a from-scratch R reimplementation of the formula, using fastmath's own (separately verified
;; in Skewness & Kurtosis) `:geary` kurtosis estimator as the given input; binomial-test vs R
;; base binom.test. n=50 dataset.
(def norm-xs [3.9 1.7 2.6 2.7 1.7 2.5 3.9 0.0 4.9 2.5 11.0 7.3 1.6 9.4 5.9 10.1 2.9 5.0 5.1 14.3
              6.1 6.7 7.4 12.6 3.6 3.7 6.4 1.7 9.7 9.3 5.8 7.9 7.4 5.8 2.8 10.5 3.6 2.2 2.7 0.0
              7.3 3.3 7.8 3.6 6.4 5.3 7.2 8.0 4.4 8.1])

(t/deftest skewness-kurtosis-normality-tests-test
  (t/testing "skewness-test vs R moments::agostino.test"
    (let [{:keys [Z p-value]} (sut/skewness-test norm-xs)]
      (t/is (m/delta-eq 1.6558087948 Z))
      (t/is (m/delta-eq 0.0977605462 p-value))))
  (t/testing "kurtosis-test vs R moments::anscombe.test"
    (let [{:keys [Z p-value]} (sut/kurtosis-test norm-xs)]
      (t/is (m/delta-eq 0.1687582795 Z))
      (t/is (m/delta-eq 0.8659867757 p-value))))
  (t/testing "normality-test (K^2 omnibus): composed from the verified skew-Z/kurt-Z above,
cross-checked against an independent R pchisq(Z1^2+Z2^2, df=2) call"
    (let [{:keys [Z p-value]} (sut/normality-test norm-xs)]
      (t/is (m/delta-eq 2.7701821217 Z))
      (t/is (m/delta-eq 0.2503010061 p-value))))
  (t/testing "jarque-bera-test vs R moments::jarque.test / tseries::jarque.bera.test"
    (let [{:keys [Z p-value]} (sut/jarque-bera-test norm-xs)]
      (t/is (m/delta-eq 2.4522418247 Z))
      (t/is (m/delta-eq 0.2934286082 p-value))))
  (t/testing "bonett-seier-test: formula verified via independent R reimplementation, given
fastmath's own :geary kurtosis estimator as input"
    (t/are [res sides] (m/delta-eq res (:p-value (sut/bonett-seier-test norm-xs {:sides sides})))
      0.3594890055 :two-sided
      0.8202554972 :one-sided-greater
      0.1797445028 :one-sided-less)
    (t/is (m/delta-eq -0.9163392158 (:Z (sut/bonett-seier-test norm-xs))))))

;; binomial-test: reference R base binom.test(37, 50, p=0.5). p-value is independent of
;; :ci-method; :confidence-interval is checked with :ci-method :clopper-pearson (R's own
;; default) and with fastmath's default :asymptotic (verified against a manual Wald-interval
;; R computation).
(t/deftest binomial-test-test
  (t/testing "p-value (independent of :ci-method) vs R binom.test"
    (t/are [res sides] (m/delta-eq res (:p-value (sut/binomial-test 37 50 {:sides sides})))
      0.0009362229 :two-sided
      0.0004681115 :one-sided-greater
      0.9998470680 :one-sided-less))
  (t/testing "confidence-interval, :clopper-pearson (matches R binom.test's default exact CI)"
    ;; bug fixed this session (blame: implementation bug): the confidence-interval computation
    ;; passed (1.0 - alpha) -- a confidence *level* -- into binomial-ci's `alpha` parameter,
    ;; which expects a significance level directly (binomial-ci's own docstring: "confidence
    ;; level is 1 - alpha"). This inverted alpha=0.05 into effectively alpha=0.95, producing a
    ;; drastically too-narrow interval (e.g. two-sided [0.7245,0.7521] instead of the correct
    ;; [0.5966,0.8537]). Fixed by passing alpha (and 2*alpha for the one-sided cases) directly.
    (t/is (seq-delta-eq (:confidence-interval (sut/binomial-test 37 50 {:ci-method :clopper-pearson}))
                         [0.5965523213 0.8536994156] 1.0e-6)
          "previously [0.7245230438471877 0.7521353831707929]")
    (t/is (seq-delta-eq (:confidence-interval (sut/binomial-test 37 50 {:ci-method :clopper-pearson
                                                                         :sides :one-sided-greater}))
                         [0.6187364440 1.0] 1.0e-6))
    (t/is (seq-delta-eq (:confidence-interval (sut/binomial-test 37 50 {:ci-method :clopper-pearson
                                                                         :sides :one-sided-less}))
                         [0.0 0.8388254035] 1.0e-6)))
  (t/testing "confidence-interval, default :asymptotic (Wald interval, manual R computation)"
    (t/is (seq-delta-eq (:confidence-interval (sut/binomial-test 37 50))
                         [0.6184190248 0.8615809752] 1.0e-6))))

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

;; one-way-anova-test / levene-test / brown-forsythe-test / fligner-killeen-test: reference R
;; oneway.test(y~g, var.equal=TRUE), car::leveneTest(y, g, center=mean/median), and base R
;; fligner.test(y, g). 3 unequal-size groups.
(def anova-g1 [3.9 1.7 2.6 2.7 1.7 2.5 3.9 0.0 4.9 2.5 11.0 7.3 1.6 9.4 5.9])
(def anova-g2 [5.1 3.2 4.0 6.1 2.9 3.5 7.2 1.1 6.8 4.4 10.3 8.1 2.0 8.9 6.4 9.2 3.5 5.8])
(def anova-g3 [6.1 6.7 7.4 12.6 3.6 3.7 6.4 1.7 9.7 9.3 5.8 7.9])
(def anova-groups [anova-g1 anova-g2 anova-g3])

(t/deftest anova-variance-homogeneity-test
  (t/testing "one-way-anova-test vs R oneway.test(y~g, var.equal=TRUE)"
    (let [{:keys [F df p-value]} (sut/one-way-anova-test anova-groups)]
      (t/is (m/delta-eq 2.8234530556 F))
      (t/is (= [2 42] df))
      (t/is (m/delta-eq 0.0707141429 p-value)))
    (t/is (m/delta-eq 0.1414282858 (:p-value (sut/one-way-anova-test anova-groups {:sides :two-sided}))))
    (t/is (m/delta-eq 0.9292858571 (:p-value (sut/one-way-anova-test anova-groups {:sides :one-sided-less})))))
  (t/testing "levene-test vs R car::leveneTest(y, g, center=mean)"
    (let [{:keys [W p-value]} (sut/levene-test anova-groups)]
      (t/is (m/delta-eq 0.0812630690 W))
      (t/is (m/delta-eq 0.9220957202 p-value))))
  (t/testing "brown-forsythe-test vs R car::leveneTest(y, g) (default center=median)"
    (let [{:keys [W p-value]} (sut/brown-forsythe-test anova-groups)]
      (t/is (m/delta-eq 0.0062233907 W))
      (t/is (m/delta-eq 0.9937968507 p-value))))
  (t/testing "fligner-killeen-test vs R base fligner.test(y, g)"
    (let [{:keys [chi2 df p-value]} (sut/fligner-killeen-test anova-groups)]
      (t/is (m/delta-eq 0.0454724155 chi2))
      (t/is (= 2 df))
      (t/is (m/delta-eq 0.9775203121 p-value)))))

;; ad-test-one-sample / ks-test-one-sample: reference R goftest::ad.test(x, "pnorm", 0, 1)
;; (fixed, not estimated, parameters -- matches fastmath's convention of testing against the
;; distribution object directly) and base R ks.test(x, "pnorm", 0, 1). Tie-free n=30 sample
;; (KS test warns/is inaccurate with ties, and fastmath's default :distinct? true silently
;; dedupes, so a tie-free fixture avoids an apples-to-oranges comparison).
(def rank-x [1.9452 -0.3776 0.7358 1.0594 0.7851 0.1727 2.1138 0.1864 2.7221 0.2247 1.8658 3.044
             -1.3666 -0.0345 0.14 1.0631 -0.0411 -2.8877 -2.6286 1.8841 -0.068 -1.8376 0.0937
             1.7576 2.5742 -0.2166 -0.0087 -1.8158 0.8521 -0.468])

(t/deftest ad-ks-one-sample-test
  (t/testing "ad-test-one-sample vs R goftest::ad.test (fixed N(0,1) parameters)"
    (let [{:keys [A2 p-value]} (sut/ad-test-one-sample rank-x)]
      (t/is (m/delta-eq 4.6172523880 A2))
      (t/is (m/delta-eq 0.0044597241 p-value))))
  (t/testing "ks-test-one-sample vs R ks.test(x, \"pnorm\", 0, 1)"
    (t/is (m/delta-eq 0.2272588700 (:d (sut/ks-test-one-sample rank-x))))
    (t/is (m/delta-eq 0.0763805103 (:p-value (sut/ks-test-one-sample rank-x))))
    (let [greater (sut/ks-test-one-sample rank-x r/default-normal {:sides :right})
          less (sut/ks-test-one-sample rank-x r/default-normal {:sides :left})]
      (t/is (m/delta-eq 0.0986328047 (:stat greater)))
      (t/is (m/delta-eq 0.5239632376 (:p-value greater)))
      (t/is (m/delta-eq 0.2272588700 (:stat less)))
      (t/is (m/delta-eq 0.0381915796 (:p-value less))))))

;; ks-statistic / cvm-statistic / ad-statistic: reference R (stats::ks.test, goftest::cvm.test,
;; goftest::ad.test) and the objectives of fitdistrplus::mgedist (variants), generated by
;; utils/fastmath/dev/generate_gof_statistics_reference.R. The fourth dataset has ties.
(def ^:private gof-reference
  (delay (edn/read-string (slurp (io/resource "stats/gof_statistics_reference.edn")))))

(defn- gof-distribution
  [{:keys [distribution params]}]
  (r/distribution distribution params))

(t/deftest gof-statistics-test
  (t/testing "edge cases"
    (t/is (thrown? clojure.lang.ExceptionInfo (sut/ks-statistic [] r/default-normal)))
    (t/is (thrown? clojure.lang.ExceptionInfo (sut/cvm-statistic [] r/default-normal)))
    (t/is (thrown? clojure.lang.ExceptionInfo (sut/ad-statistic [] r/default-normal)))
    (t/is (thrown? clojure.lang.ExceptionInfo (sut/ad-statistic [0.1 0.2] r/default-normal {:variant :ad3})))
    ;; one observation at the median: F = 0.5
    (t/is (m/delta-eq 0.5 (sut/ks-statistic [0.0] r/default-normal)))
    (t/is (m/delta-eq (+ (/ 1.0 12.0) 0.0) (sut/cvm-statistic [0.0] r/default-normal)))
    ;; cdf of 0 and 1 at the observations: a minimized statistic must not be NaN
    (t/is (= ##Inf (sut/ad-statistic [0.0 1.0 2.0] (r/distribution :uniform-real {:lower 0.0 :upper 1.0})))))
  (t/testing "against R"
    (doseq [{:keys [data ks cvm ad adr adl ad2r ad2l ad2] :as c} @gof-reference
            :let [d (gof-distribution c)]]
      (t/is (m/delta-eq ks (sut/ks-statistic data d)))
      (t/is (m/delta-eq cvm (sut/cvm-statistic data d)))
      (t/is (m/delta-eq ad (sut/ad-statistic data d)))
      (t/is (m/delta-eq ad (sut/ad-statistic data d {:variant :ad})))
      (t/is (m/delta-eq adr (sut/ad-statistic data d {:variant :adr})))
      (t/is (m/delta-eq adl (sut/ad-statistic data d {:variant :adl})))
      (t/is (m/delta-eq ad2r (sut/ad-statistic data d {:variant :ad2r})))
      (t/is (m/delta-eq ad2l (sut/ad-statistic data d {:variant :ad2l})))
      (t/is (m/delta-eq ad2 (sut/ad-statistic data d {:variant :ad2})))))
  (t/testing "order of the data and the :sorted? option"
    (let [{:keys [data ks cvm ad] :as c} (first @gof-reference)
          d (gof-distribution c)
          sorted (sort data)]
      (t/is (m/delta-eq ks (sut/ks-statistic (reverse data) d)))
      (t/is (m/delta-eq ks (sut/ks-statistic sorted d {:sorted? true})))
      (t/is (m/delta-eq cvm (sut/cvm-statistic sorted d {:sorted? true})))
      (t/is (m/delta-eq ad (sut/ad-statistic (double-array sorted) d {:sorted? true})))))
  (t/testing "consistency with the tests"
    (t/is (m/delta-eq (:A2 (sut/ad-test-one-sample rank-x)) (sut/ad-statistic rank-x r/default-normal)))
    (t/is (m/delta-eq (:d (sut/ks-test-one-sample rank-x)) (sut/ks-statistic rank-x r/default-normal))))
  (t/testing "discrete distribution: computed from the cdf"
    (let [d (r/distribution :poisson {:p 3.0})
          xs [1 2 2 3 3 3 4 5 7]]
      (t/is (<= 0.0 (sut/ks-statistic xs d) 1.0))
      (t/is (pos? (sut/cvm-statistic xs d)))
      (t/is (Double/isFinite (sut/ad-statistic xs d))))))

(t/deftest cvm-test-one-sample-test
  ;; reference R goftest::cvm.test(x, "pnorm"): statistic and p-value (finite n)
  ;; observed difference of the p-value: 1.4e-5 at n=30, 1.1e-3 at n=5 (two approximations of the finite-n distribution)
  (let [res (sut/cvm-test-one-sample rank-x)]
    (t/is (m/delta-eq 0.486651414185 (:W2 res)))
    (t/is (= (:W2 res) (:stat res)))
    (t/is (= 30 (:n res)))
    (t/is (m/delta-eq 0.042363271073 (:p-value res) 1.0e-4)))
  (let [res (sut/cvm-test-one-sample [0.1 -0.2 0.3 0.05 0.4])]
    (t/is (m/delta-eq 0.236057394675 (:W2 res)))
    (t/is (m/delta-eq 0.209033618955 (:p-value res) 2.0e-3)))
  (t/testing "sides and the distribution argument"
    (let [right (sut/cvm-test-one-sample rank-x r/default-normal)
          left (sut/cvm-test-one-sample rank-x r/default-normal {:sides :left})]
      (t/is (m/delta-eq 1.0 (+ (:p-value right) (:p-value left)) 1.0e-9))
      (t/is (= :right (:sides right)))
      (t/is (= :left (:sides left))))
    (t/is (= (:W2 (sut/cvm-test-one-sample rank-x))
             (sut/cvm-statistic rank-x r/default-normal)))))

;; ks-test-two-samples / kruskal-test: reference base R ks.test(x,y) (:exact, nx*ny=600<10000
;; matches fastmath's default) and ks.test(x,y,exact=FALSE) (:approximate), and
;; kruskal.test(list(g1,g2,g3)) (reuses group 33's anova-groups fixture). kruskal-test's
;; pre-existing reference values had an LLM-sourced provenance flag (elevated re-verification
;; priority); both the H statistic and R's default one-tailed p-value convention (fastmath's
;; :sides :right default, "as in R" per the source comment) are confirmed exact here.
(def rank-y [0.4 1.1 -0.9 0.3 2.2 -1.5 0.8 1.7 -0.2 0.05 1.3 -0.6 0.95 2.6 -1.1 0.15 1.9 -2.0 0.65 3.1])

(t/deftest ks-two-sample-kruskal-test-test
  (t/testing "ks-test-two-samples, :exact method (default, nx*ny=600<10000) vs R ks.test(x,y)"
    (let [two-sided (sut/ks-test-two-samples rank-x rank-y)
          greater (sut/ks-test-two-samples rank-x rank-y {:sides :right})
          less (sut/ks-test-two-samples rank-x rank-y {:sides :left})]
      (t/is (= :exact (:method two-sided)))
      (t/is (m/delta-eq 0.1666666667 (:d two-sided)))
      (t/is (m/delta-eq 0.8602250677 (:p-value two-sided)))
      (t/is (m/delta-eq 0.4801172711 (:p-value greater)))
      (t/is (m/delta-eq 0.0833333333 (:stat less)))
      (t/is (m/delta-eq 0.8097102703 (:p-value less)))))
  (t/testing "ks-test-two-samples, :approximate method vs R ks.test(x,y,exact=FALSE)"
    (t/is (m/delta-eq 0.8927783373 (:p-value (sut/ks-test-two-samples rank-x rank-y {:method :approximate})))))
  (t/testing "kruskal-test vs R kruskal.test(list(g1,g2,g3)) -- previously LLM-sourced reference
values, now confirmed exact via genuine R computation"
    (let [{:keys [stat df p-value]} (sut/kruskal-test anova-groups)]
      (t/is (m/delta-eq 5.6919380356 stat))
      (t/is (= 2 df))
      (t/is (m/delta-eq 0.0580779609 p-value)))))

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

;; cohens-kappa / weighted-kappa: general (3x3, ordinal) contingency table, not just the 2x2
;; special case exercised above. Reference: R irr::kappa2(df, weight=...) -- "unweighted",
;; "equal" (fastmath's :equal-spacing), "squared" (fastmath's :fleiss-cohen).
(def agreement-r1 [1 1 1 1 2 2 2 2 2 3 3 3 1 2 3 1 2 3 2 1])
(def agreement-r2 [1 1 2 1 2 2 1 3 2 3 3 2 1 2 3 2 2 3 3 1])

(t/deftest agreement-test
  (let [ct (sut/contingency-table agreement-r1 agreement-r2)]
    (t/testing "cohens-kappa"
      (t/is (m/delta-eq 0.5454545454545454 (sut/cohens-kappa agreement-r1 agreement-r2)))
      (t/is (m/delta-eq 0.5454545454545454 (sut/cohens-kappa ct))))
    (t/testing "weighted-kappa"
      ;; bug fixed this session (blame: implementation bug): weighted-kappa-equal-spacing's
      ;; `1 - |id1-id2|/R` used integer division (all its arguments are longs), truncating
      ;; every fractional weight to 0 and leaving every off-diagonal weight at 1.0 -- silently
      ;; degenerating :equal-spacing (the *default* weighting scheme) toward unweighted
      ;; behavior, and producing ##NaN outright whenever that made pe reach exactly 1.0
      ;; (as happened on this fixture, category indices 1..3 with R=3: |id1-id2| never
      ;; reaches R, so integer division truncated *every* off-diagonal weight to 0).
      (t/is (m/delta-eq 0.6428571428571433 (sut/weighted-kappa ct)) "default is :equal-spacing")
      (t/is (m/delta-eq 0.6428571428571433 (sut/weighted-kappa ct :equal-spacing)))
      (t/is (m/delta-eq 0.7500000000000009 (sut/weighted-kappa ct :fleiss-cohen)))
      (t/testing "custom weight sources agree with the equivalent built-in keyword"
        (t/is (m/delta-eq 0.7500000000000009 (sut/weighted-kappa ct (var-get #'contingency/weighted-kappa-fleiss-cohen))))
        (let [equal-spacing-map (into {} (for [i [1 2 3] j [1 2 3]]
                                            [[i j] (- 1.0 (/ (double (Math/abs (- i j))) 3.0))]))]
          (t/is (m/delta-eq 0.6428571428571433 (sut/weighted-kappa ct equal-spacing-map))))))))

;; durbin-watson: reference computed two independent ways in R -- the manual formula
;; sum(diff(rs)^2)/sum(rs^2), and the car::durbinWatsonTest(rs) package function.
(t/deftest durbin-watson-test
  (t/is (m/delta-eq 2.666486486486486
                     (sut/durbin-watson [2.1 -0.5 1.3 -1.8 0.2 0.9 -1.1 2.4 -0.3 1.0]))))

;; classification: confusion-matrix / binary-measures(-all) / multiclass-measure / auc /
;; auc-roc / binary-measures-thr / multiclass-auc. Reference: Python sklearn.metrics
;; (confusion_matrix, accuracy_score/precision_score/recall_score/f1_score,
;; matthews_corrcoef, balanced_accuracy_score, roc_auc_score, roc_curve, precision_recall_curve).
;; The individual metric formulas inside binary-measures-all live in fastmath.stats.binary
;; (out of this audit's scope, has its own test suite); what's verified here is that these
;; fastmath.stats wrapper functions dispatch correctly across their input-format arities and
;; produce values matching an independent reference implementation.
(def cls-actual [1 1 1 0 0 1 0 0 1 0 1 0 0 1 0])
(def cls-pred   [1 0 1 0 1 1 0 0 1 0 0 0 1 1 0])

(t/deftest confusion-matrix-and-binary-measures-test
  (t/testing "confusion-matrix: all input formats agree, and match sklearn.metrics.confusion_matrix"
    (let [cm (sut/confusion-matrix cls-actual cls-pred)]
      (t/is (= {:tp 5 :fn 2 :fp 2 :tn 6} cm))
      (t/is (= cm (sut/confusion-matrix (:tp cm) (:fn cm) (:fp cm) (:tn cm))))
      (t/is (= cm (sut/confusion-matrix [(:tp cm) (:fn cm) (:fp cm) (:tn cm)])))
      (t/is (= cm (sut/confusion-matrix [[(:tp cm) (:fp cm)] [(:fn cm) (:tn cm)]])))))
  (t/testing "binary-measures / binary-measures-all: headline metrics vs sklearn"
    (let [bm (sut/binary-measures cls-actual cls-pred)
          bma (sut/binary-measures-all cls-actual cls-pred)]
      (t/is (m/delta-eq 0.7333333333333333 (:accuracy bm)))
      (t/is (m/delta-eq 0.7142857142857143 (:precision bm)))
      (t/is (m/delta-eq 0.7142857142857143 (:recall bm)))
      (t/is (m/delta-eq 0.7142857142857143 (:f-measure bm)))
      (t/is (m/delta-eq 0.4642857142857143 (:mcc bma)) "matthews_corrcoef")
      (t/is (m/delta-eq 0.7321428571428572 (:ba bma)) "balanced_accuracy_score"))))

;; multiclass-measure: 3-class macro/micro/weighted averages of f1/precision/recall vs
;; sklearn.metrics.{f1,precision,recall}_score(average=...).
(def mc-actual ["a" "a" "a" "b" "b" "b" "c" "c" "c" "c" "a" "b" "c" "a" "b"])
(def mc-pred   ["a" "b" "a" "b" "b" "c" "c" "a" "c" "c" "a" "b" "b" "a" "b"])

(t/deftest multiclass-measure-test
  (t/are [res metric average weighted?] (m/delta-eq res (sut/multiclass-measure
                                                           mc-actual mc-pred
                                                           {:metric metric :average average :weighted? weighted?}))
    0.7313131313131312 :f1-score sut/mean false
    0.7333333333333333 :f1-score :micro false
    0.7313131313131312 :f1-score sut/mean true
    0.7388888888888889 :precision sut/mean false
    0.7333333333333333 :precision :micro false
    0.7388888888888888 :precision sut/mean true
    0.7333333333333334 :recall sut/mean false
    0.7333333333333333 :recall :micro false
    0.7333333333333333 :recall sut/mean true))

;; binary-measures-thr / auc / auc-roc: reference via sklearn.metrics.roc_curve/
;; precision_recall_curve/roc_auc_score. Uses a tie-free score sequence: fastmath's
;; documented linear tie-interpolation in binary-measures-thr produces a (correctly)
;; different, finer polyline than sklearn's one-point-per-tied-group convention when scores
;; are tied, verified separately below by comparing AUC convergence as ties are removed.
(def roc-labels [1 0 1 1 0 0 1 0 1 0 0 1 0 1 0 1 0 0 1 0])
(def roc-scores [0.91 0.41 0.31 0.65 0.81 0.51 0.71 0.61 0.21 0.45 0.55 0.35 0.15 0.75 0.25 0.85 0.11 0.95 0.605 0.305])

(t/deftest binary-measures-thr-and-auc-test
  (t/testing "binary-measures-thr: fpr/tpr at every threshold match sklearn.metrics.roc_curve
(sklearn additionally drops non-corner intermediate points; every threshold sklearn does keep
matches exactly)"
    (let [perf (sut/binary-measures-thr roc-labels roc-scores)
          by-thr (zipmap (:thr perf) (map vector (:fpr perf) (:tpr perf)))]
      (t/are [thr fpr tpr] (let [[afpr atpr] (by-thr thr)]
                             (and (m/delta-eq fpr afpr) (m/delta-eq tpr atpr)))
        0.95  0.09090909090909091 0.0
        0.85  0.09090909090909091 0.2222222222222222
        0.81  0.18181818181818182 0.2222222222222222
        0.65  0.18181818181818182 0.5555555555555556
        0.61  0.2727272727272727  0.5555555555555556
        0.605 0.2727272727272727  0.6666666666666666
        0.41  0.6363636363636364  0.6666666666666666
        0.31  0.6363636363636364  0.8888888888888888
        0.25  0.8181818181818182  0.8888888888888888
        0.21  0.8181818181818182  1.0
        0.11  1.0                 1.0)))
  (t/testing "auc-roc (direct U-statistic) matches sklearn.metrics.roc_auc_score"
    (t/is (m/delta-eq 0.6565656565656566 (sut/auc-roc roc-labels roc-scores))))
  (t/testing "auc (trapezoidal, via binary-measures-thr curve) matches roc_auc_score and
matches auc-roc"
    (let [perf (sut/binary-measures-thr roc-labels roc-scores)]
      (t/is (m/delta-eq 0.6565656565656566 (sut/auc perf)) "default is ROC (:fpr :tpr)")
      (t/is (m/delta-eq 0.5373006895065718 (sut/auc perf :recall :precision))
            "matches sklearn.metrics.auc(*precision_recall_curve(...))"))))

;; multiclass-auc: 3-class one-vs-rest AUC, macro/weighted/micro, vs
;; sklearn.metrics.roc_auc_score(y_true_bin, scores, multi_class="ovr", average=...).
(def auc-classes ["a" "a" "a" "b" "b" "b" "c" "c" "c" "c" "a" "b" "c" "a" "b"])
(def auc-scores {"a" [0.7 0.3 0.6 0.2 0.3 0.1 0.2 0.5 0.1 0.2 0.6 0.2 0.3 0.5 0.2]
                  "b" [0.2 0.5 0.3 0.6 0.4 0.2 0.2 0.3 0.1 0.1 0.3 0.7 0.3 0.4 0.6]
                  "c" [0.1 0.2 0.1 0.2 0.3 0.7 0.6 0.2 0.8 0.7 0.1 0.1 0.4 0.1 0.2]})

(t/deftest multiclass-auc-test
  (t/is (m/delta-eq 0.8866666666666667 (sut/multiclass-auc auc-classes auc-scores {:average sut/mean})))
  (t/is (m/delta-eq 0.8866666666666667 (sut/multiclass-auc auc-classes auc-scores {:average sut/mean :weighted? true})))
  (t/is (m/delta-eq 0.8777777777777779 (sut/multiclass-auc auc-classes auc-scores {:average :micro}))))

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

;; dissimilarity (40 methods) / similarity (12 methods)
;; reference values: independent from-scratch Python re-implementation of every formula listed
;; in dissimilarity's/similarity's own docstrings (Cha's survey); P=[0.1 0.2 0.3 0.4],
;; Q=[0.4 0.3 0.2 0.1], :probabilities? false (already sum to 1). Edge cases (epsilon
;; substitution, :remove-zeros?, :bins raw-data-to-histogram path, distribution-object Q)
;; verified separately below by hand/R computation.

(def diss-P [0.1 0.2 0.3 0.4])
(def diss-Q [0.4 0.3 0.2 0.1])

(t/deftest dissimilarity-similarity-test
  (t/testing "dissimilarity, all 40 methods"
    (t/are [method res] (m/delta-eq res (sut/dissimilarity method diss-P diss-Q {:probabilities? false}))
      :euclidean 0.447213595500
      :city-block 0.800000000000
      :manhattan 0.800000000000
      :chebyshev 0.300000000000
      :minkowski 0.447213595500
      :sorensen 0.400000000000
      :gower 0.200000000000
      :soergel 0.571428571429
      :kulczynski 1.333333333333
      :canberra 1.600000000000
      :lorentzian 0.715348888544
      :non-intersection 0.400000000000
      :wave-hedges 2.166666666667
      :czekanowski 0.400000000000
      :motyka 0.700000000000
      :tanimoto 0.571428571429
      :jaccard 0.500000000000
      :dice 0.333333333333
      :bhattacharyya 0.116648487374
      :hellinger 0.663632583418
      :matusita 0.469259099951
      :squared-chord 0.220204102887
      :euclidean-sq 0.200000000000
      :squared-euclidean 0.200000000000
      :pearson-chisq 1.208333333333
      :chisq 1.208333333333
      :neyman-chisq 1.208333333333
      :squared-chisq 0.400000000000
      :symmetric-chisq 0.800000000000
      :divergence 1.600000000000
      :clark 0.894427191000
      :additive-symmetric-chisq 2.416666666667
      :kullback-leibler 0.456434819147
      :jeffreys 0.912869638294
      :k-divergence 0.106440135286
      :topsoe 0.212880270572
      :jensen-shannon 0.106440135286
      :jensen-difference 0.106440135286
      :taneja 0.121777274287
      :kumar-johnson 2.982603454360
      :avg 0.550000000000))
  (t/testing "similarity, all 12 methods"
    (t/are [method res] (m/delta-eq res (sut/similarity method diss-P diss-Q {:probabilities? false}))
      :intersection 0.600000000000
      :czekanowski 0.600000000000
      :motyka 0.300000000000
      :kulczynski 0.750000000000
      :ruzicka 0.428571428571
      :inner-product 0.200000000000
      :harmonic-mean 0.800000000000
      :cosine 0.666666666667
      :jaccard 0.500000000000
      :dice 0.666666666667
      :fidelity 0.889897948557
      :squared-chord 0.779795897113))
  (t/testing "edge cases"
    (let [Pz [0.2 0.3 0.5] Qz [0.2 0.0 0.8]]
      (t/is (m/delta= 90000.1125 (sut/dissimilarity :chisq Pz Qz {:probabilities? false}))
            "epsilon (1e-6) substituted for the zero denominator")
      (t/is (m/delta= 0.1125 (sut/dissimilarity :chisq Pz Qz {:probabilities? false :remove-zeros? true}))
            "the q=0 pair is dropped entirely instead"))
    (t/testing ":bins raw-data-to-histogram path"
      ;; hand-verified: both sequences binned into 4 shared-edge bins -> counts [2 2 3 1] and
      ;; [1 2 3 2], normalized to probabilities, then euclidean distance = sqrt(2*0.125^2)
      (t/is (m/delta-eq 0.1767766953
                        (sut/dissimilarity :euclidean [1.0 1 2 2 3 3 3 4] [1.0 2 2 3 3 3 4 4] {:bins 4}))))
    (t/testing "distribution-object Q-expected path"
      ;; reference: R pnorm() quantization of Normal(20,6) over the mtcars$mpg :sturges bin
      ;; edges (already R-verified in the Histogram group), euclidean vs. the mpg histogram
      (t/is (m/delta-eq 0.1757709379
                        (sut/dissimilarity :euclidean (mtcars :mpg)
                                           (r/distribution :normal {:mu 20 :sd 6}) {:bins 6}))))))

;; chatgpt :)
(t/deftest kruskal-wallis-test
  (t/testing "Basic Kruskal-Wallis test with distinct groups"
    (let [result (sut/kruskal-test [[1 2 3 4] [2 3 4 5] [6 7 8 9]])]
      (t/is (map? result))
      (t/is (contains? result :stat))
      (t/is (contains? result :p-value))
      (t/is (contains? result :df))
      (t/is (= (:df result) 2))
      (t/is (= (:k result) 3))
      (t/is (= (:sides result) :right))
      (t/is (< (:p-value result) 0.05) "Should detect significant difference")))

  (t/testing "Kruskal-Wallis test with identical groups (no difference expected)"
    (let [result (sut/kruskal-test [[5 5 5 5] [5 5 5 5] [5 5 5 1]])]
      (t/is (map? result))
      (t/is (contains? result :stat))
      (t/is (contains? result :p-value))
      (t/is (contains? result :df))
      (t/is (= (:df result) 2))
      (t/is (= (:k result) 3))
      (t/is (> (:p-value result) 0.05) "Should not detect significant difference"))))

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

;; comparison with R test
(t/deftest ks-two-samples
  (t/testing "distinct values"
    (let [x (range -100 101)
          y [21.125 22.925 21.525 18.825 18.225 14.425 24.525 19.325 17.925 16.525 17.425 15.325 10.525 14.825 32.525 30.525 34.025 21.625 15.625 13.425 27.425 26.125 15.925 19.825 15.125]]
      (t/testing "exact method"
        (let [res (sut/ks-test-two-samples x y)
              res+ (sut/ks-test-two-samples x y {:sides :right})
              res- (sut/ks-test-two-samples x y {:sides :left})]
          (t/is (m/delta-eq (:p-value res) 6.675949e-07 1.0e-12 1.0e-12))
          (t/is (m/delta-eq (:stat res) 0.5522388))
          (t/is (m/delta-eq (:p-value res+) 3.337974e-07 1.0e-12 1.0e-12))
          (t/is (m/delta-eq (:stat res+) 0.5522388))
          (t/is (m/delta-eq (:p-value res-) 0.005897501))
          (t/is (m/delta-eq (:stat res-) 0.3283582))))
      (t/testing "approximate method"
        (let [res (sut/ks-test-two-samples x y {:method :approximate})
              res+ (sut/ks-test-two-samples x y {:sides :right :method :approximate})
              res- (sut/ks-test-two-samples x y {:sides :left :method :approximate})]
          (t/is (m/delta-eq (:p-value res) 2.57807e-06 1.0e-12 1.0e-12))
          (t/is (m/delta-eq (:d res) 0.5522388))
          (t/is (m/delta-eq (:p-value res+)  1.289035e-06 1.0e-12 1.0e-12))
          (t/is (m/delta-eq (:dp res+) 0.5522388))
          (t/is (m/delta-eq (:p-value res-) 0.008274217))
          (t/is (m/delta-eq (:dn res-) 0.3283582))))))
  (t/testing "ties"
    (let [{:keys [p-value stat]} (sut/ks-test-two-samples [1 1 1 1 1 20] [1 1 1 -1])]
      (t/is (m/delta-eq 0.6666667 p-value))
      (t/is (m/delta-eq 0.25 stat)))
    (let [{:keys [p-value stat]} (sut/ks-test-two-samples [1 1 1 -1] [1 1 1 1 1 20])]
      (t/is (m/delta-eq 0.6666667 p-value))
      (t/is (m/delta-eq 0.25 stat)))))

(t/deftest ks-one-sample
  (t/testing "normality"
    (t/are [side distr s pv]
        (let [{:keys [stat p-value]} (sut/ks-test-one-sample (iris :petal-width)
                                                             (r/distribution distr)
                                                             {:sides side})]
          (and (m/delta-eq stat s)
               (m/delta-eq p-value pv 1.0e-6 1.0e-14)))
      :both :normal 0.5686175 2.981394e-07
      :left :normal 0.5686175 1.490697e-07
      :right :normal 0.006209665 0.9929283))
  (t/testing "cauchy"
    (t/are [side distr s pv]
        (let [{:keys [stat p-value]} (sut/ks-test-one-sample (iris :petal-width)
                                                             (r/distribution distr)
                                                             {:sides side})]
          (and (m/delta-eq stat s)
               (m/delta-eq p-value pv 1.0e-6 1.0e-14)))
      :both :cauchy 0.5317255 2.469265e-06
      :left :cauchy 0.5317255  1.234632e-06
      :right :cauchy 0.1211189 0.4858579)))

(t/deftest auc
  (let [labels [0 1 0 1 1]
        scores [0 1 1 2 3]
        m (sut/binary-measures-thr labels scores)]
    (t/is (m/delta-eq 0.9166666667 (sut/auc m) 1.0e-10))
    (t/is (m/delta-eq 0.9513888889 (sut/auc m :recall :precision) 1.0e-10))
    (t/is (m/delta-eq 0.3585624955 (sut/auc m (bm/->f-beta 2) :recall) 1.0e-10))
    (t/is (m/delta-eq 2.25 (sut/auc m :tp [1 1 0.5 0.5 0.5]) 1.0e-10))
    (t/testing "U based auc-roc"
      (t/is (m/delta-eq 0.9166666667 (sut/auc-roc labels scores) 1.0e-10)))))

(t/deftest multiclass-measures
  (t/are [res m] (= res (sut/multiclass-measure [0, 1, 2, 1, 1, 2] [0, 1, 1, 0, 0, 2] m))
    {0 0.5, 1 0.4, 2 0.6666666666666666} {:average nil}
    {0 0.6666666666666666, 1 0.5, 2 0.8333333333333334} {:metric :accuracy :average nil}
    {0 2.6632016632016633, 1 2.1683991683991684, 2 1.1683991683991684} {:metric :f-inv-beta :beta 0.45 :average nil})
  (t/are [res m] (m/delta-eq res (sut/multiclass-measure [0, 1, 2, 1, 1, 2] [0, 1, 1, 0, 0, 2] m) 1.0e-10)
    0.5222222222222223 {}
    0.5 {:average sut/harmean}
    0.5108729549290354 {:average sut/geomean}
    0.5055555555555555 {:weighted? true}
    0.6111111111111112 {:metric :recall}
    0.3777777777777777 {:metric :mk}
    0.25 {:metric :mk :average :micro}
    0.5641764963265006 {:metric (bm/->f-beta 0.45)}
    0.5641764963265006 {:metric :f-beta :beta 0.45}
    2.0 {:metric :f-inv-beta :beta 0.45}
    0.5 {:average :micro}
    1.0 {:metric :tp}))

;; python

(t/deftest multiclass-auc
  (let [cls [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
             0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
             0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
             1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
             1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2,
             2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2,
             2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2]
        probs (zipmap [0 1 2] (apply map vector [[9.81571915e-01, 1.84280700e-02, 1.45178280e-08],
                                                 [9.71303935e-01, 2.86960349e-02, 3.02480322e-08],
                                                 [9.85256375e-01, 1.47436122e-02, 1.23637595e-08],
                                                 [9.76035540e-01, 2.39644199e-02, 3.97833127e-08],
                                                 [9.85224691e-01, 1.47752968e-02, 1.20202360e-08],
                                                 [9.70237188e-01, 2.97627377e-02, 7.39922282e-08],
                                                 [9.86761074e-01, 1.32389059e-02, 2.00173574e-08],
                                                 [9.76132059e-01, 2.38679136e-02, 2.77705876e-08],
                                                 [9.79594414e-01, 2.04055553e-02, 3.06806396e-08],
                                                 [9.68730674e-01, 3.12692937e-02, 3.17879211e-08],
                                                 [9.76228194e-01, 2.37717864e-02, 1.93851435e-08],
                                                 [9.75192202e-01, 2.48077541e-02, 4.40211987e-08],
                                                 [9.74194503e-01, 2.58054754e-02, 2.15639157e-08],
                                                 [9.91855741e-01, 8.14425510e-03, 3.90224543e-09],
                                                 [9.88016494e-01, 1.19835030e-02, 2.84388421e-09],
                                                 [9.86664404e-01, 1.33355827e-02, 1.29289141e-08],
                                                 [9.87967825e-01, 1.20321655e-02, 9.26622416e-09],
                                                 [9.81326796e-01, 1.86731838e-02, 1.97939406e-08],
                                                 [9.56133678e-01, 4.38662530e-02, 6.89813101e-08],
                                                 [9.83979353e-01, 1.60206265e-02, 2.06537553e-08],
                                                 [9.46162653e-01, 5.38372604e-02, 8.69361054e-08],
                                                 [9.81572481e-01, 1.84274864e-02, 3.30183499e-08],
                                                 [9.95955798e-01, 4.04420107e-03, 1.31942828e-09],
                                                 [9.51852640e-01, 4.81471223e-02, 2.37432063e-07],
                                                 [9.51599615e-01, 4.84001781e-02, 2.06841197e-07],
                                                 [9.50935312e-01, 4.90646012e-02, 8.71140079e-08],
                                                 [9.69326068e-01, 3.06738459e-02, 8.66087146e-08],
                                                 [9.74634012e-01, 2.53659631e-02, 2.51118716e-08],
                                                 [9.77037142e-01, 2.29628404e-02, 1.75183184e-08],
                                                 [9.70949888e-01, 2.90500534e-02, 5.86690765e-08],
                                                 [9.63897392e-01, 3.61025375e-02, 7.06065611e-08],
                                                 [9.64477230e-01, 3.55227119e-02, 5.78003442e-08],
                                                 [9.88293432e-01, 1.17065609e-02, 7.09086352e-09],
                                                 [9.88961024e-01, 1.10389705e-02, 5.35397576e-09],
                                                 [9.68320259e-01, 3.16796972e-02, 4.33328420e-08],
                                                 [9.84418938e-01, 1.55810539e-02, 8.03169211e-09],
                                                 [9.78616140e-01, 2.13838501e-02, 9.70819839e-09],
                                                 [9.86732169e-01, 1.32678227e-02, 8.55691000e-09],
                                                 [9.85673700e-01, 1.43262842e-02, 1.55572690e-08],
                                                 [9.73798331e-01, 2.62016402e-02, 2.85802792e-08],
                                                 [9.86459575e-01, 1.35404140e-02, 1.14219407e-08],
                                                 [9.61558525e-01, 3.84414086e-02, 6.60696542e-08],
                                                 [9.88894343e-01, 1.11056459e-02, 1.13028599e-08],
                                                 [9.72218536e-01, 2.77813260e-02, 1.37484231e-07],
                                                 [9.60092902e-01, 3.99068746e-02, 2.23467087e-07],
                                                 [9.73508856e-01, 2.64911043e-02, 4.00774441e-08],
                                                 [9.80164438e-01, 1.98355369e-02, 2.54747511e-08],
                                                 [9.83156866e-01, 1.68431138e-02, 2.01948304e-08],
                                                 [9.78350311e-01, 2.16496704e-02, 1.88317688e-08],
                                                 [9.78396413e-01, 2.16035675e-02, 1.93702474e-08],
                                                 [2.13987432e-03, 8.73951959e-01, 1.23908167e-01],
                                                 [5.85216912e-03, 8.59695656e-01, 1.34452175e-01],
                                                 [1.06758790e-03, 7.25097759e-01, 2.73834653e-01],
                                                 [1.54552953e-02, 9.39649064e-01, 4.48956405e-02],
                                                 [2.38989912e-03, 8.15215488e-01, 1.82394613e-01],
                                                 [7.01568413e-03, 8.60085940e-01, 1.32898376e-01],
                                                 [3.79562357e-03, 7.16470249e-01, 2.79734128e-01],
                                                 [1.47908548e-01, 8.49036974e-01, 3.05447806e-03],
                                                 [2.79169950e-03, 8.96639557e-01, 1.00568743e-01],
                                                 [4.16030884e-02, 9.11777354e-01, 4.66195574e-02],
                                                 [5.58421379e-02, 9.37689054e-01, 6.46880852e-03],
                                                 [1.52500349e-02, 8.98756062e-01, 8.59939028e-02],
                                                 [9.11131071e-03, 9.76561002e-01, 1.43276872e-02],
                                                 [3.06586048e-03, 7.79254339e-01, 2.17679800e-01],
                                                 [7.46682507e-02, 9.14880929e-01, 1.04508203e-02],
                                                 [5.31148888e-03, 9.26323353e-01, 6.83651586e-02],
                                                 [8.75944810e-03, 7.74608924e-01, 2.16631628e-01],
                                                 [1.64929247e-02, 9.65142381e-01, 1.83646947e-02],
                                                 [1.81849807e-03, 8.01061537e-01, 1.97119965e-01],
                                                 [2.40187127e-02, 9.59384631e-01, 1.65966560e-02],
                                                 [2.32188990e-03, 4.40086504e-01, 5.57591606e-01],
                                                 [1.68885300e-02, 9.56721430e-01, 2.63900402e-02],
                                                 [7.19118786e-04, 5.96336663e-01, 4.02944218e-01],
                                                 [3.05498792e-03, 8.59895356e-01, 1.37049656e-01],
                                                 [7.10773506e-03, 9.42926499e-01, 4.99657660e-02],
                                                 [5.10304023e-03, 9.20078724e-01, 7.48182358e-02],
                                                 [1.12624118e-03, 8.01558033e-01, 1.97315726e-01],
                                                 [5.82649343e-04, 4.81159124e-01, 5.18258227e-01],
                                                 [5.51186421e-03, 8.13058474e-01, 1.81429662e-01],
                                                 [6.17716388e-02, 9.34849170e-01, 3.37919145e-03],
                                                 [2.92013412e-02, 9.57187455e-01, 1.36112039e-02],
                                                 [3.72110271e-02, 9.55257338e-01, 7.53163510e-03],
                                                 [2.52496079e-02, 9.56412697e-01, 1.83376948e-02],
                                                 [4.52127608e-04, 3.49726620e-01, 6.49821253e-01],
                                                 [1.02808960e-02, 7.50809181e-01, 2.38909923e-01],
                                                 [1.00508595e-02, 7.88600958e-01, 2.01348183e-01],
                                                 [2.27821616e-03, 8.05162838e-01, 1.92558946e-01],
                                                 [2.77362712e-03, 9.13185469e-01, 8.40409035e-02],
                                                 [2.71657101e-02, 9.28408022e-01, 4.44262680e-02],
                                                 [1.99679531e-02, 9.38027271e-01, 4.20047761e-02],
                                                 [8.74954409e-03, 8.97865098e-01, 9.33853579e-02],
                                                 [4.67010088e-03, 8.28230808e-01, 1.67099091e-01],
                                                 [1.76280668e-02, 9.56967313e-01, 2.54046202e-02],
                                                 [1.21786612e-01, 8.75164475e-01, 3.04891349e-03],
                                                 [1.45196867e-02, 9.20414079e-01, 6.50662344e-02],
                                                 [2.00671541e-02, 9.38012634e-01, 4.19202121e-02],
                                                 [1.71686071e-02, 9.25354578e-01, 5.74768153e-02],
                                                 [8.53517335e-03, 9.35086554e-01, 5.63782730e-02],
                                                 [2.43745722e-01, 7.54963149e-01, 1.29112920e-03],
                                                 [1.92301930e-02, 9.35969076e-01, 4.48007311e-02],
                                                 [9.12432594e-07, 3.91398404e-03, 9.96085104e-01],
                                                 [2.44409256e-04, 1.62562032e-01, 8.37193559e-01],
                                                 [2.50456633e-06, 2.55801238e-02, 9.74417372e-01],
                                                 [3.14684752e-05, 8.16928482e-02, 9.18275683e-01],
                                                 [3.76935037e-06, 1.74447068e-02, 9.82551524e-01],
                                                 [5.59246256e-08, 4.64120216e-03, 9.95358742e-01],
                                                 [5.79752413e-03, 5.13669097e-01, 4.80533378e-01],
                                                 [6.27420734e-07, 2.13546452e-02, 9.78644727e-01],
                                                 [5.26779981e-06, 5.33042449e-02, 9.46690487e-01],
                                                 [6.61332577e-07, 5.74260730e-03, 9.94256731e-01],
                                                 [3.04457419e-04, 2.10442697e-01, 7.89252845e-01],
                                                 [7.32666069e-05, 1.37317523e-01, 8.62609210e-01],
                                                 [2.14474813e-05, 6.52667101e-02, 9.34711842e-01],
                                                 [2.30768730e-04, 1.45237851e-01, 8.54531380e-01],
                                                 [6.95555419e-05, 4.34975598e-02, 9.56432885e-01],
                                                 [5.20470570e-05, 5.40241368e-02, 9.45923816e-01],
                                                 [5.60392603e-05, 1.22915359e-01, 8.77028602e-01],
                                                 [8.56887541e-08, 3.56143008e-03, 9.96438484e-01],
                                                 [3.18606600e-09, 1.00100928e-03, 9.98998988e-01],
                                                 [3.91566006e-04, 4.52005093e-01, 5.47603341e-01],
                                                 [5.65329877e-06, 2.38481898e-02, 9.76146157e-01],
                                                 [6.17556478e-04, 1.90422288e-01, 8.08960156e-01],
                                                 [3.17040922e-08, 4.65751504e-03, 9.95342453e-01],
                                                 [5.89152668e-04, 3.93054898e-01, 6.06355950e-01],
                                                 [1.29504371e-05, 3.86041120e-02, 9.61382938e-01],
                                                 [4.90165820e-06, 5.15012509e-02, 9.48493847e-01],
                                                 [1.07899404e-03, 4.56445696e-01, 5.42475310e-01],
                                                 [1.02969477e-03, 3.85315989e-01, 6.13654316e-01],
                                                 [1.07399358e-05, 3.63419125e-02, 9.63647348e-01],
                                                 [1.70281075e-05, 1.42022336e-01, 8.57960636e-01],
                                                 [1.07347467e-06, 2.92100364e-02, 9.70788890e-01],
                                                 [7.11029023e-07, 1.74223056e-02, 9.82576983e-01],
                                                 [7.94942894e-06, 2.72639644e-02, 9.72728086e-01],
                                                 [5.32052441e-04, 4.75589879e-01, 5.23878068e-01],
                                                 [6.30714650e-05, 1.88649594e-01, 8.11287335e-01],
                                                 [3.97353603e-07, 1.17478837e-02, 9.88251719e-01],
                                                 [1.17294484e-05, 1.73241394e-02, 9.82664131e-01],
                                                 [6.81993651e-05, 1.19491575e-01, 8.80440225e-01],
                                                 [1.63122392e-03, 4.40321653e-01, 5.58047123e-01],
                                                 [4.00086159e-05, 9.34804514e-02, 9.06479540e-01],
                                                 [6.36270339e-06, 2.02880236e-02, 9.79705614e-01],
                                                 [1.00474356e-04, 1.20620465e-01, 8.79279060e-01],
                                                 [2.44409256e-04, 1.62562032e-01, 8.37193559e-01],
                                                 [2.06886328e-06, 1.25871870e-02, 9.87410744e-01],
                                                 [3.84717412e-06, 1.21026066e-02, 9.87893546e-01],
                                                 [5.63724539e-05, 8.00990354e-02, 9.19844592e-01],
                                                 [2.28496543e-04, 2.51916686e-01, 7.47854818e-01],
                                                 [1.39414414e-04, 1.57115825e-01, 8.42744760e-01],
                                                 [4.60438469e-05, 3.84191847e-02, 9.61534771e-01],
                                                 [4.78871489e-04, 2.34864482e-01, 7.64656646e-01]]))]
    (t/are [res m] (m/delta-eq res (sut/multiclass-auc cls probs m) 1.0e-10)
      0.9991777777777777 {:average :micro}
      0.9983333333333334 {}
      0.0016666666666666 {:metric :det}
      0.9967842720318594 {:metric :pr}
      0.1778127938399307 {:metric [(bm/->f-beta 2) :recall]})))

;; pooled-variance / pooled-stddev / pooled-mad
;; reference: 3 unequal-size groups (n=5,7,4), R manual formulas; `:unbiased` cross-checked
;; against `summary(aov(y~g))$"Mean Sq"[2]` (ANOVA within-group mean square == classic
;; pooled variance). `pooled-mad`'s default constant (1.4826022185056023 = 1/qnorm(0.75))
;; cross-checked against R `mad(resid, constant=1/qnorm(0.75))`; R's own `mad()` default
;; constant 1.4826 is a rounded approximation, so `mad(resid)` alone differs in the 5th decimal
;; (not a bug).
(def pooled-g1 [2.0 4.0 6.0 8.0 10.0])
(def pooled-g2 [1.0 3.0 3.0 5.0 7.0 9.0 11.0])
(def pooled-g3 [10.0 20.0 15.0 25.0])
(def pooled-groups [pooled-g1 pooled-g2 pooled-g3])

(t/deftest pooled-statistics-test
  (t/testing "pooled-variance"
    (t/is (m/delta-eq 18.67032967032967 (sut/pooled-variance pooled-groups)))
    (t/is (m/delta-eq 18.67032967032967 (sut/pooled-variance pooled-groups :unbiased)))
    (t/is (m/delta-eq 15.169642857142858 (sut/pooled-variance pooled-groups :biased)))
    (t/is (m/delta-eq 21.53968253968254 (sut/pooled-variance pooled-groups :avg))))
  (t/testing "pooled-stddev"
    (t/is (m/delta-eq 4.32091768844648 (sut/pooled-stddev pooled-groups)))
    (t/is (m/delta-eq 3.8948225706882793 (sut/pooled-stddev pooled-groups :biased)))
    (t/is (m/delta-eq 4.641086353396426 (sut/pooled-stddev pooled-groups :avg))))
  (t/testing "pooled-mad"
    (t/is (m/delta-eq 3.7065055462640055 (sut/pooled-mad pooled-groups)))
    (t/is (m/delta-eq 2.5 (sut/pooled-mad pooled-groups 1.0)))))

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

;; reference values: utils/fastmath/dev/generate_stats_tests_reference.{R,py}

(def ^:private r-reference (delay (edn/read-string (slurp (io/resource "stats/tests_r_reference.edn")))))
(def ^:private py-reference (delay (edn/read-string (slurp (io/resource "stats/tests_py_reference.edn")))))

;; sides: every test accepts all the names, an unknown name or nil selects its default

(def ^:private sample-1 [1.83 0.50 1.62 2.48 1.68 1.88 1.55 3.06 1.30])
(def ^:private sample-2 [0.878 0.647 0.598 2.05 1.06 1.29 1.06001 3.14 1.29002])
(def ^:private sample-groups [sample-1 sample-2 [2.0 2.5 1.5 3.5 4.0]])

(def ^:private tests-with-sides
  "name -> [default side, function of the options map]"
  {:skewness [:two-sided #(sut/skewness-test sample-1 %)]
   :kurtosis [:two-sided #(sut/kurtosis-test sample-1 %)]
   :normality [:one-sided-greater #(sut/normality-test sample-1 %)]
   :jarque-bera [:one-sided-greater #(sut/jarque-bera-test sample-1 %)]
   :bonett-seier [:two-sided #(sut/bonett-seier-test sample-1 %)]
   :binomial [:two-sided #(sut/binomial-test 3 10 %)]
   :t-one-sample [:two-sided #(sut/t-test-one-sample sample-1 (assoc % :mu 1.5))]
   :z-one-sample [:two-sided #(sut/z-test-one-sample sample-1 (assoc % :mu 1.5))]
   :t-two-samples [:two-sided #(sut/t-test-two-samples sample-1 sample-2 %)]
   :t-equal-variances [:two-sided #(sut/t-test-two-samples sample-1 sample-2 (assoc % :equal-variances? true))]
   :t-paired [:two-sided #(sut/t-test-two-samples sample-1 sample-2 (assoc % :paired? true))]
   :z-two-samples [:two-sided #(sut/z-test-two-samples sample-1 sample-2 %)]
   :z-paired [:two-sided #(sut/z-test-two-samples sample-1 sample-2 (assoc % :paired? true))]
   :f [:two-sided #(sut/f-test sample-1 sample-2 %)]
   :power-divergence [:one-sided-greater #(sut/power-divergence-test [[10 5] [3 12]] (assoc % :bootstrap-samples 1))]
   :chisq [:one-sided-greater #(sut/chisq-test [10 5 12] (assoc % :bootstrap-samples 1))]
   :anova [:one-sided-greater #(sut/one-way-anova-test sample-groups %)]
   :levene [:one-sided-greater #(sut/levene-test sample-groups %)]
   :brown-forsythe [:one-sided-greater #(sut/brown-forsythe-test sample-groups %)]
   :fligner-killeen [:one-sided-greater #(sut/fligner-killeen-test sample-groups %)]
   :ad [:right #(sut/ad-test-one-sample sample-1 r/default-normal %)]
   :cvm [:right #(sut/cvm-test-one-sample sample-1 r/default-normal %)]
   :ks-one-sample [:two-sided #(sut/ks-test-one-sample sample-1 r/default-normal %)]
   :ks-exact [:two-sided #(sut/ks-test-two-samples sample-1 sample-2 (assoc % :method :exact))]
   :ks-approximate [:two-sided #(sut/ks-test-two-samples sample-1 sample-2 (assoc % :method :approximate))]
   :kruskal [:right #(sut/kruskal-test sample-groups %)]})

(t/deftest sides-names-test
  (doseq [[test-name [default f]] tests-with-sides
          :let [result (fn [sides] (dissoc (f {:sides sides}) :sides :test-type :confidence-interval))
                interval (fn [sides] (:confidence-interval (f {:sides sides})))
                random-interval? (#{:power-divergence :chisq} test-name)]]
    (t/testing (name test-name)
      (doseq [aliases [[:two-sided :both] [:one-sided-greater :greater :right] [:one-sided-less :less :left :one-sided]]]
        (t/is (apply = (map result aliases)) (str aliases))
        (when-not random-interval? (t/is (apply = (map interval aliases)) (str aliases))))
      (doseq [sides [:typo nil "right"]]
        (t/is (= default (:sides (f {:sides sides}))) (pr-str sides))
        (t/is (= (result default) (result sides) (dissoc (f {}) :sides :test-type :confidence-interval)) (pr-str sides)))
      (t/is (not= (:p-value (result :greater)) (:p-value (result :less))) "the sides differ"))))

(t/deftest sides-of-p-value-and-ci-sides-test
  (t/are [sides expected] (m/delta-eq expected (sut/p-value r/default-normal 1.5 sides))
    :two-sided 0.13361440253771617 :both 0.13361440253771617 :typo 0.13361440253771617 nil 0.13361440253771617
    :greater 0.06680720126885809 :right 0.06680720126885809 :less 0.9331927987311419 :left 0.9331927987311419)
  (let [intervals (fn [ci-sides] (:confidence-interval (sut/chisq-test [10 5 12] {:ci-sides ci-sides})))]
    (t/is (every? (fn [[_ hi]] (== 1.0 hi)) (intervals :greater)))
    (t/is (every? (fn [[lo _]] (== 0.0 lo)) (intervals :less)))
    (doseq [ci-sides [:two-sided :typo nil]]
      (t/is (every? (fn [[lo hi]] (< 0.0 lo hi 1.0)) (intervals ci-sides)) (pr-str ci-sides)))))

(t/deftest test-keys-test
  (doseq [[test-name [_ f]] tests-with-sides
          :let [res (f {})]]
    (t/testing (name test-name)
      (t/is (every? #(some? (res %)) [:stat :p-value :sides]))
      (when (contains? res :confidence-interval)
        (t/is (every? #(some? (res %)) [:estimate :alpha :level])))))
  (t/testing "the statistic under its own name"
    (doseq [[test-name k] {:skewness :Z :kurtosis :Z :normality :Z :jarque-bera :Z :bonett-seier :Z :t-one-sample :t :t-paired :t
                           :t-two-samples :t :z-one-sample :z :z-paired :z :z-two-samples :z :f :F :chisq :chi2 :anova :F :levene :W
                           :brown-forsythe :W :fligner-killeen :chi2 :ad :A2 :cvm :W2 :ks-exact :KS}
            :let [res ((second (tests-with-sides test-name)) {})]]
      (t/is (= (:stat res) (res k)) (name test-name))))
  (t/testing "the estimate does not depend on the hypothesized difference"
    (let [observed (- (sut/mean sample-1) (sut/mean sample-2))]
      (doseq [f [sut/t-test-two-samples sut/z-test-two-samples] paired? [true false]
              :let [res (f sample-1 sample-2 {:mu 0.5 :paired? paired?})]]
        (t/is (m/delta-eq observed (:estimate res)))
        (t/is (m/delta-eq (:stat res) (/ (- observed 0.5) (:stderr res))))
        (t/is (v/delta-eq (:confidence-interval (f sample-1 sample-2 {:paired? paired?})) (:confidence-interval res)))))))

(t/deftest ks-two-samples-direction-test
  (doseq [{:keys [x y results]} (:ks-two-samples @r-reference)
          {:keys [sides stat p]} results
          :let [res (sut/ks-test-two-samples x y {:sides sides})]]
    (t/is (m/delta-eq stat (:stat res)))
    (t/is (m/delta-eq p (:p-value res))))
  (t/testing ":right - xs smaller, its ECDF is above"
    (let [xs [1 2 3 4] ys [11 12 13 14]]
      (t/is (< (:p-value (sut/ks-test-two-samples xs ys {:sides :right})) 0.05))
      (t/is (> (:p-value (sut/ks-test-two-samples xs ys {:sides :left})) 0.95))
      (let [d (r/distribution :uniform-real {:lower 10 :upper 15})]
        (t/is (< (:p-value (sut/ks-test-one-sample xs d {:sides :right})) 0.05))
        (t/is (> (:p-value (sut/ks-test-one-sample xs d {:sides :left})) 0.95))))))

(t/deftest one-way-anova-reference-test
  (doseq [{:keys [groups classic]} (:anova @r-reference)
          :let [res (sut/one-way-anova-test groups)]]
    (t/is (m/delta-eq (:stat classic) (:stat res)))
    (t/is (m/delta-eq (:p classic) (:p-value res)))
    (t/is (= (map long (:df classic)) (:df res)))))

(t/deftest kurtosis-test-types-test
  (doseq [{:keys [x results] :as reference} (:kurtosis @py-reference)
          {:keys [sides stat p]} results
          kurtosis-type [:kurt :g2 :excess :G2 :b2 nil :typo]
          :let [res (sut/kurtosis-test x {:type kurtosis-type :sides sides})
                given (reference kurtosis-type)]]
    (t/testing (str kurtosis-type sides)
      (t/is (m/delta-eq stat (:stat res)))
      (t/is (m/delta-eq p (:p-value res)))
      (when given
        (t/is (m/delta-eq given (:kurtosis res)) "reported in the requested type")
        (t/is (m/delta-eq p (:p-value (sut/kurtosis-test x given {:type kurtosis-type :sides sides}))) "provided kurtosis"))))
  (t/testing "rejection of normal data"
    (let [d (r/distribution :normal {:rng (r/rng :mersenne 6)})
          samples (doall (repeatedly 2000 #(r/->seq d 30)))]
      (doseq [kurtosis-type [:kurt :g2 :G2]
              :let [rejected (count (filter #(< (:p-value (sut/kurtosis-test % {:type kurtosis-type})) 0.05) samples))]]
        (t/is (< 0.035 (/ rejected 2000.0) 0.065))))))

(t/deftest power-divergence-reference-test
  (doseq [[data-key ->data] {:goodness-of-fit :counts :tables :table}
          {:keys [results] :as reference} (data-key @py-reference)
          {:keys [lambda stat p]} results
          :let [data (->data reference)
                res (sut/power-divergence-test data {:lambda lambda :bootstrap-samples 1})]]
    (t/testing (str data lambda)
      (t/is (or (= stat (:stat res)) (m/delta-eq stat (:stat res) 1.0e-9 1.0e-9)))
      (t/is (m/delta-eq p (:p-value res) 1.0e-9))))
  (t/testing "continuous at the poles"
    (doseq [[pole ds] {0.0 [1.0e-16 -1.0e-16 1.0e-12 -1.0e-12] -1.0 [2.0e-16 -2.0e-16 1.0e-12 -1.0e-12]}
            d ds
            :let [p (fn [lambda] (:p-value (sut/power-divergence-test [20 30 25 12 8] {:lambda lambda :bootstrap-samples 1})))]]
      (t/is (m/delta-eq (p pole) (p (+ pole d)) 1.0e-9))))
  (t/testing "an impossible cell"
    (t/is (= [##Inf 0.0] ((juxt :stat :p-value) (sut/chisq-test [1 2] {:p [1 0]}))))
    (t/is (zero? (:stat (sut/chisq-test [2 0] {:p [1 0]}))))))

(t/deftest agreement-missing-categories-test
  (doseq [{:keys [actual predicted kappa mcc linear quadratic]} (:agreement @py-reference)
          [label ->label] {"strings" identity "keywords" keyword "symbols" symbol "numbers" (zipmap ["a" "b" "c" "d"] (range))}
          :let [xs (map ->label actual) ys (map ->label predicted)]]
    (t/testing (str label actual predicted)
      (t/is (m/delta-eq kappa (sut/cohens-kappa xs ys)))
      (t/is (m/delta-eq mcc (sut/mcc xs ys)))
      (t/is (m/delta-eq linear (sut/weighted-kappa xs ys)))
      (t/is (m/delta-eq linear (sut/weighted-kappa xs ys :equal-spacing)))
      (t/is (m/delta-eq quadratic (sut/weighted-kappa xs ys :fleiss-cohen)))
      (t/is (m/delta-eq linear (sut/weighted-kappa (sut/contingency-table xs ys) :equal-spacing)) "a table with categories as keys")))
  (t/testing "one category"
    (t/is (m/nan? (sut/mcc [1 1] [1 1])))
    (t/is (m/nan? (sut/cohens-kappa [1 1] [1 1])))
    (t/is (m/nan? (sut/weighted-kappa [1 1] [1 1]))))
  (t/testing "integer categories: positions for sequences, values for a table"
    (t/is (m/delta-eq (sut/weighted-kappa [:a :b :c :a] [:a :c :c :b]) (sut/weighted-kappa [1 5 9 1] [1 9 9 5])))
    (t/is (m/delta-eq (sut/weighted-kappa [1 2 3 1] [1 3 3 2]) (sut/weighted-kappa (sut/contingency-table [-3 -2 -1 -3] [-3 -1 -1 -2]))) "negative categories")
    (t/is (m/delta-eq (sut/weighted-kappa [1 2 3 1] [1 3 3 2]) (sut/weighted-kappa [-3 -2 -1 -3] [-3 -1 -1 -2]))))
  (t/testing "custom weights"
    (t/is (m/delta-eq (sut/cohens-kappa [:a :b :c :a] [:a :c :c :b]) (sut/weighted-kappa [:a :b :c :a] [:a :c :c :b] {[0 0] 1.0 [1 1] 1.0 [2 2] 1.0})))
    (t/is (m/delta-eq (sut/cohens-kappa [:a :b :c :a] [:a :c :c :b]) (sut/weighted-kappa [:a :b :c :a] [:a :c :c :b] (fn [_ i j] (if (== i j) 1.0 0.0)))))))

(t/deftest classification-labels-test
  (let [{:keys [classes predicted scores auc f1-weighted f1-macro]} (:classification @py-reference)]
    (doseq [[label ->label] {"strings" identity "keywords" keyword "symbols" symbol "numbers" (zipmap ["a" "b" "c" "d"] (range))
                             "nil and false" {"a" false "b" nil "c" :c "d" :d} "collections" {"a" [1] "b" #{1} "c" {:x 1} "d" [2]}}
            :let [cs (map ->label classes) ps (map ->label predicted)]]
      (t/testing label
        (t/is (m/delta-eq f1-macro (sut/multiclass-measure cs ps)))
        (t/is (m/delta-eq f1-weighted (sut/multiclass-measure cs ps {:weighted? true})) "class d only in the predictions")
        (when (#{"strings" "keywords" "symbols" "numbers"} label)
          (let [res (sut/multiclass-auc cs scores {:average nil})]
            (t/is (every? (fn [[cl v]] (m/delta-eq v (res (->label cl)))) auc)))
          (t/is (= (sut/multiclass-auc cs scores)
                   (sut/multiclass-auc cs (zipmap (map ->label ["a" "b" "c"]) (apply map vector scores)))) "same as a map from class to scores"))))
    (t/testing "shared scores and a wrong number of scores"
      (t/is (m/delta-eq 0.5 (sut/multiclass-auc [:a :b] [1.0 2.0])))
      (t/is (= {:option :scores :value 3 :expected 2}
               (try (sut/multiclass-auc [:a :b] [[1 2 3] [1 2 3]]) (catch clojure.lang.ExceptionInfo e (ex-data e))))))))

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

(t/deftest double-array-unchanged-test
  (let [data [5.0 1.0 40.0 3.0 2.0 4.0 2.5]]
    (doseq [[label f] {"stats-map" sut/stats-map "hpdi-extent" sut/hpdi-extent "adjacent-values" sut/adjacent-values
                       "adjacent-values, given quartiles" #(sut/adjacent-values % 1.0 4.0 2.0) "l-variation" sut/l-variation
                       "l-moment" #(sut/l-moment % 2) "median" sut/median "robust-stddev" #(sut/robust-stddev % :gini)}
            :let [array (double-array data)]]
      (t/is (= (f data) (f array)) label)
      (t/is (= data (seq array)) label)))
  (t/is (= [40.0 -30.0] (:Outliers (sut/stats-map [40.0 1.0 2.0 3.0 -30.0 2.0 3.0 2.0]))) "outliers in the order of the data"))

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

(t/deftest square-root-distances-test
  (doseq [method [:hellinger :matusita]
          xs [[2 7 1] [1 1 1] [0 3 0 9] (range 1 50)]]
    (t/is (zero? (sut/dissimilarity method xs xs)) (str method xs)))
  (t/is (m/delta-eq 2.0 (sut/dissimilarity :hellinger [1 0] [0 1])))
  (t/is (m/delta-eq m/SQRT2 (sut/dissimilarity :matusita [1 0] [0 1])))
  (t/is (= (sut/dissimilarity :hellinger [1 2 0] [2 1 3]) (sut/dissimilarity :hellinger [1 2 0] [2 1 3] {:remove-zeros? true}))))

(t/deftest histogram-against-distribution-test
  (doseq [{:keys [x bins lower upper city-block hellinger chisq]} (:histogram @py-reference)
          :let [d (r/distribution :uniform-real {:lower lower :upper upper})]]
    (t/is (m/delta-eq city-block (sut/dissimilarity :city-block x d {:bins bins})))
    (t/is (m/delta-eq hellinger (sut/dissimilarity :hellinger x d {:bins bins})))
    (when (< 2 (count bins))
      (t/is (m/delta-eq chisq (:stat (sut/chisq-test x {:p d :bins bins})))))))

(t/deftest mape-weights-test
  (doseq [{:keys [actual predicted weights mape weighted-mape]} (:errors @py-reference)]
    (t/is (m/delta-eq mape (sut/mape actual predicted)))
    (t/is (m/delta-eq mape (sut/mape actual predicted (repeat (count actual) 1.0))))
    (t/is (m/delta-eq weighted-mape (sut/mape actual predicted weights)))))

(t/deftest chisq-effect-sizes-test
  (let [table (for [i (range 10)] (for [j (range 10)] (inc (mod (* i j) 7))))]
    (doseq [ct [table [[10 5] [3 12]] [[5 0 7] [0 9 4]]]
            :let [{:keys [^double chi2 ^double n ^long k ^long r]} (sut/chisq-test ct {:bootstrap-samples 1})
                  smaller (dec (min k r))]]
      (t/is (m/delta-eq (m/sqrt (/ chi2 (+ chi2 n))) (sut/cramers-c ct)))
      (t/is (m/delta-eq (m/sqrt (/ chi2 n smaller)) (sut/cramers-v ct)))
      (t/is (m/delta-eq (m/sqrt (/ chi2 n)) (sut/cohens-w ct)))
      (t/is (m/delta-eq (m/sqrt (/ chi2 n (m/sqrt (* (dec k) (dec r))))) (sut/tschuprows-t ct))))
    (t/testing "no bootstrap: the random generator is not used"
      (with-redefs [r/->seq (fn [& _] (throw (ex-info "sampled" {})))]
        (doseq [f [sut/cramers-c sut/cramers-v sut/cramers-v-corrected sut/cohens-w sut/tschuprows-t]]
          (t/is (m/valid-double? (f table))))))))

(t/deftest binomial-test-all-intervals-test
  (doseq [sides [:two-sided :one-sided-greater :one-sided-less]
          :let [interval #(:confidence-interval (sut/binomial-test 3 10 {:ci-method % :sides sides}))]]
    (t/is (= (zipmap sut/binomial-ci-methods (map interval sut/binomial-ci-methods)) (interval :all)))))

(t/deftest bootstrap-ci-statistic-test
  (let [xs [1.0 2.0 3.0 4.0 5.0 9.0]
        [lower upper estimate] (sut/bootstrap-ci xs 0.98 2000 sut/stddev)]
    (t/is (m/delta-eq (sut/stddev xs) estimate))
    ;; the replicates of a standard deviation lie between 0 and 4.4, those of a mean would shift the interval below 0
    (t/is (< 0.0 lower upper (* 2.0 estimate)))))

(t/deftest percentile-bca-constant-test
  (doseq [f [sut/percentile-bca-extent sut/percentile-bc-extent]]
    (t/is (= [5.0 5.0 5.0] (f [5 5 5 5])))))

(t/deftest documented-ranges-test
  (let [same (range 10) separated (range 100 110)]
    (t/is (= [0.0 0.5 0.0] [(sut/cohens-u1-normal 0.0) (sut/cohens-u2 same same) (sut/cohens-u1 same same)]))
    (t/is (m/delta-eq 0.9 (sut/cohens-u2 same separated)) "1 - 1/n")
    (t/is (m/delta-eq (/ 8.0 9.0) (sut/cohens-u1 same separated)) "(n-2)/(n-1)"))
  (t/is (= ##Inf (sut/psnr [1 2] [1 2])))
  (t/is (m/nan? (sut/auc-roc [1 1] [1 2])))
  (t/is (= {:tp 1 :fn 2 :fp 3 :tn 4} (sut/confusion-matrix [[1 2] [3 4]])))
  (t/is (= {:tp 1 :fn 1 :fp 0 :tn 1} (sut/confusion-matrix [1 1 0] [1 0 0])) "actual values first")
  (t/is (= (sut/box-cox-transformation [1 2 9]) (sut/box-cox-transformation [1 2 9] nil)))
  (t/is (not= (sut/box-cox-transformation [1 2 9]) (sut/box-cox-transformation [1 2 9] 0.0)))
  (t/is (= [##Inf 2 1 1] (:thr (sut/binary-measures-thr [1 0 1] [1 1 2])))))

;; rank tests

(defn- rel-eq
  ([a b] (rel-eq a b 1.0e-8))
  ([a b tolerance] (or (= (double a) (double b)) (m/delta-eq a b 1.0e-300 tolerance))))

(defn- vec-rel-eq [xs ys tolerance] (and (= (count xs) (count ys)) (every? true? (map #(rel-eq %1 %2 tolerance) xs ys))))

(defn- rejection-rate
  "Rejections at the level 0.05 for 2000 samples, `->result` receives a generator."
  [seed ->result]
  (let [rng (r/rng :mersenne seed)]
    (/ (count (filter #(<= (double (:p-value %)) 0.05) (repeatedly 2000 #(->result rng)))) 2000.0)))

(defn- normals [rng n] (vec (repeatedly n #(r/grandom rng))))

(defn- check-rank-test
  "Compares with R. R solves for the estimate and the interval of the approximate method with the tolerance 1e-4."
  [stat-key f {:keys [x y mu variants]}]
  (doseq [{:keys [exact correct results]} variants
          {:keys [sides stat p estimate ci method]} results
          :let [exact? (some? (re-find #"exact" method))
                res (f x y {:sides sides :mu mu :method (if exact :exact :approximate) :correct? correct})]]
    (t/testing (str method sides mu exact correct)
      (t/is (= (if exact? :exact :approximate) (:method res)))
      (t/is (m/delta-eq stat (:stat res)))
      (t/is (= (:stat res) (stat-key res)))
      (t/is (rel-eq p (:p-value res)))
      (t/is (seq-delta-eq ci (:confidence-interval res) 1.0e-3))
      (when exact? (t/is (m/delta-eq estimate (:estimate res)))))))

(t/deftest mann-whitney-reference-test
  (doseq [reference (:mann-whitney @r-reference)]
    (check-rank-test :U sut/mann-whitney-test reference))
  (t/testing "default method"
    (t/is (= [:exact :approximate :approximate]
             (map :method [(sut/mann-whitney-test (range 49) (range 100 149)) (sut/mann-whitney-test (range 50) [100])
                           (sut/mann-whitney-test [1 2] [2 3])])))
    (t/is (= :approximate (:method (sut/mann-whitney-test [1 2] [2 3] {:method :exact}))) "ties"))
  (t/testing "swapped samples, integers mixed with doubles, signed zero"
    (let [a (sut/mann-whitney-test sample-1 sample-2 {:sides :greater}) b (sut/mann-whitney-test sample-2 sample-1 {:sides :less})]
      (t/is (= (:p-value a) (:p-value b)))
      (t/is (m/delta-eq (:estimate a) (- (:estimate b)))))
    (t/is (= 2.0 (:U (sut/mann-whitney-test [1 2] [1.0 2.0]))))
    (t/is (= 0.5 (:U (sut/mann-whitney-test [0.0] [-0.0])))))
  (t/testing "estimate and interval are order statistics of all the differences"
    (let [xs (normals (r/rng :mersenne 1) 60) ys (normals (r/rng :mersenne 2) 41)
          differences (sort (for [x xs y ys] (- x y)))
          {:keys [estimate confidence-interval]} (sut/mann-whitney-test xs ys)]
      (t/is (m/delta-eq (sut/median differences) estimate))
      (t/is (every? (set differences) confidence-interval))))
  (t/testing "empty, one value, equal values, NaN, unknown method"
    (doseq [[xs ys] [[[] []] [[1] []] [[] [1]] [[1 ##NaN] [2 3]]]
            :let [{:keys [stat p-value estimate confidence-interval]} (sut/mann-whitney-test xs ys)]]
      (t/is (every? m/nan? (list* stat p-value estimate confidence-interval)) (str xs ys)))
    (t/is (= [0.0 1.0 -1.0 [-1.0 -1.0]] ((juxt :U :p-value :estimate :confidence-interval) (sut/mann-whitney-test [1] [2]))))
    (t/is (m/nan? (:p-value (sut/mann-whitney-test [1 1] [1 1 1]))))
    (t/is (= {:option :method :value :typo :expected "one of :exact, :approximate"}
             (try (sut/mann-whitney-test [1] [2] {:method :typo}) (catch clojure.lang.ExceptionInfo e (ex-data e))))))
  (t/testing "rejection of equal distributions"
    (t/is (< 0.035 (rejection-rate 1 #(sut/mann-whitney-test (normals % 15) (normals % 20))) 0.065))
    (t/is (< 0.035 (rejection-rate 2 #(sut/mann-whitney-test (normals % 15) (normals % 20) {:method :approximate})) 0.065))))

(t/deftest wilcoxon-reference-test
  (doseq [reference (:wilcoxon @r-reference)]
    (check-rank-test :W (fn [x y opts] (if y (sut/wilcoxon-test x y opts) (sut/wilcoxon-test x opts))) reference))
  (t/testing "default method"
    (t/is (= [:exact :approximate :approximate :approximate]
             (map (comp :method sut/wilcoxon-test) [(range 1 50) (range 1 51) [0 1 2] [1 -1 2]]))))
  (t/testing "values equal to mu are dropped"
    (t/is (= 2 (:n (sut/wilcoxon-test [1 2 3] {:mu 2})))))
  (t/testing "nil options"
    (t/is (= (sut/wilcoxon-test sample-1 sample-2) (sut/wilcoxon-test sample-1 sample-2 nil) (sut/wilcoxon-test sample-1 sample-2 {}))))
  (t/testing "estimate is the median of the pairwise averages"
    (let [xs (normals (r/rng :mersenne 3) 60)
          averages (sort (for [i (range 60) j (range i 60)] (* 0.5 (+ (xs i) (xs j)))))]
      (t/is (m/delta-eq (sut/median averages) (:estimate (sut/wilcoxon-test xs))))))
  (t/testing "empty, zeros, one value, NaN, unequal lengths"
    (doseq [xs [[] [0 0] [1 ##NaN]]
            :let [{:keys [stat p-value estimate confidence-interval]} (sut/wilcoxon-test xs)]]
      (t/is (every? m/nan? (list* stat p-value estimate confidence-interval)) (str xs)))
    (t/is (= [1.0 1.0 3.0 [3.0 3.0]] ((juxt :W :p-value :estimate :confidence-interval) (sut/wilcoxon-test [3]))))
    (t/is (= {:sizes [2 1]} (try (sut/wilcoxon-test [1 2] [1]) (catch clojure.lang.ExceptionInfo e (ex-data e))))))
  (t/testing "rejection of symmetric data"
    (t/is (< 0.035 (rejection-rate 3 #(sut/wilcoxon-test (normals % 20))) 0.065))
    (t/is (< 0.035 (rejection-rate 4 #(sut/wilcoxon-test (normals % 20) (normals % 20) {:method :approximate})) 0.065))))

(t/deftest friedman-reference-test
  (doseq [{:keys [groups stat df p]} (:friedman @r-reference)
          :let [res (sut/friedman-test groups)]]
    (t/is (rel-eq stat (:stat res)))
    (t/is (rel-eq p (:p-value res)))
    (t/is (= [df (count groups) (count (first groups)) :right] ((juxt :df :k :n :sides) res))))
  (t/is (m/nan? (:p-value (sut/friedman-test [[1 2] [1 2]]))) "equal treatments")
  (t/is (m/nan? (:p-value (sut/friedman-test [[1 ##NaN] [3 2]]))))
  (t/is (m/nan? (:p-value (sut/friedman-test [[] []]))))
  (t/is (= {:sizes [1 2]} (try (sut/friedman-test [[1] [1 2]]) (catch clojure.lang.ExceptionInfo e (ex-data e)))))
  (t/is (< 0.035 (rejection-rate 5 #(sut/friedman-test (repeatedly 4 (fn [] (normals % 20))))) 0.065)))

;; tables

(t/deftest fisher-exact-reference-test
  (doseq [{:keys [table odds-ratio results]} (:odds-ratio @py-reference)
          {:keys [sides p ci]} results
          :let [res (sut/fisher-exact-test table {:sides sides})]]
    (t/testing (str table sides)
      (t/is (rel-eq p (:p-value res)))
      (t/is (rel-eq odds-ratio (:odds-ratio res)))
      (t/is (vec-rel-eq ci (:confidence-interval res) 1.0e-8))
      (t/is (= (ffirst table) (:stat res)))))
  (doseq [{:keys [table results]} (:fisher @r-reference)
          {:keys [sides p odds-ratio ci]} results
          :let [res (sut/fisher-exact-test table {:sides sides})]]
    (t/is (rel-eq p (:p-value res)))
    ;; R solves for the reciprocal of a ratio above 1 with the absolute tolerance 1.2e-4, observed 0.9% at 1050
    (t/is (vec-rel-eq (cons odds-ratio ci) (cons (:odds-ratio res) (:confidence-interval res)) 2.0e-2)))
  (t/testing "formats of the table"
    (t/is (= (sut/fisher-exact-test [[2 1] [0 3]])
             (sut/fisher-exact-test (sut/contingency-table [:a :a :a :b :b :b] [:x :x :y :y :y :y]))
             (sut/fisher-exact-test {[:a :x] 2 [:a :y] 1 [:b :y] 3}))))
  (t/testing "one possible table, invalid tables"
    (doseq [table [[[0 0] [0 0]] [[3 2] [0 0]] [[0 2] [0 3]] {[:a :x] 3}]
            :let [res (sut/fisher-exact-test table)]]
      (t/is (= [1.0 [0.0 ##Inf]] ((juxt :p-value :confidence-interval) res)) (str table))
      (t/is (m/nan? (:odds-ratio res))))
    (doseq [table [[[1 2 3] [1 2 3]] [[1 2] [3 4] [5 6]] [[1 -2] [3 4]] [[1.5 2] [3 4]] {:a 1 :b 2}]]
      (t/is (= :contingency-table (:option (try (sut/fisher-exact-test table) (catch clojure.lang.ExceptionInfo e (ex-data e))))) (str table))))
  (t/testing "large counts"
    (t/is (m/valid-double? (:odds-ratio (sut/fisher-exact-test [[10000 20000] [15000 25000]])))))
  (t/testing "rejection is not higher than the level"
    (t/is (<= (rejection-rate 6 (fn [rng] (let [a (count (filter #(r/brandom rng %) (repeat 25 0.4))) c (count (filter #(r/brandom rng %) (repeat 25 0.4)))]
                                           (sut/fisher-exact-test [[a (- 25 a)] [c (- 25 c)]])))) 0.065))))

(t/deftest mcnemar-reference-test
  (doseq [{:keys [table corrected uncorrected exact]} (:mcnemar @r-reference)
          [{:keys [stat p]} params] [[corrected {}] [uncorrected {:correct? false}] [exact {:exact? true}]]
          :let [res (sut/mcnemar-test table params)]]
    (t/is (rel-eq p (:p-value res)))
    (when stat (t/is (rel-eq stat (:stat res)))))
  (t/is (= (sut/mcnemar-test [[1 2] [1 0]]) (sut/mcnemar-test (sut/contingency-table [:a :a :a :b] [:a :b :b :a]))))
  (t/is (= (sut/mcnemar-test [[0 3] [0 0]]) (sut/mcnemar-test {[:a :b] 3})) "categories used once")
  (t/is (= 1.0 (:p-value (sut/mcnemar-test [[5 0] [0 5]] {:exact? true}))))
  (t/is (m/nan? (:p-value (sut/mcnemar-test [[5 0] [0 5]]))))
  (let [discordant (fn [rng] (let [b (count (filter #(r/brandom rng %) (repeat 40 0.5)))] [[10 b] [(- 40 b) 10]]))]
    (t/is (<= (rejection-rate 7 #(sut/mcnemar-test (discordant %))) 0.065) "the correction makes it conservative")
    (t/is (< 0.03 (rejection-rate 7 #(sut/mcnemar-test (discordant %) {:correct? false})) 0.05) "the size is 0.0385, the sum of the binomial probabilities")
    (t/is (<= (rejection-rate 7 #(sut/mcnemar-test (discordant %) {:exact? true})) 0.065))))

;; normality, correlation

(t/deftest shapiro-wilk-reference-test
  (doseq [{:keys [x W p]} (:shapiro @r-reference)
          :let [res (sut/shapiro-wilk-test (shuffle x))]]
    (t/is (rel-eq W (:W res)))
    (t/is (= (:W res) (:stat res)))
    (t/is (rel-eq p (:p-value res) 1.0e-6)))
  (t/testing "outside of the domain"
    (doseq [xs [[] [1] [1 2] [3 3 3 3] (range 5001) [1 2 ##NaN] [1 2 ##Inf]]
            :let [res (sut/shapiro-wilk-test xs)]]
      (t/is (and (m/nan? (:W res)) (m/nan? (:p-value res))))
      (t/is (= (count xs) (:n res)))))
  (t/testing "limits of the formulas and the scale"
    (doseq [n [3 4 5 6 7 11 12 5000]
            :let [res (sut/shapiro-wilk-test (range n))]]
      (t/is (<= 0.0 (:p-value res) 1.0) (str n))
      (t/is (m/delta-eq (:W res) (:W (sut/shapiro-wilk-test (map #(+ 1.0e6 (* 1.0e-3 %)) (range n)))))))
    (t/is (= 1.0 (:p-value (sut/shapiro-wilk-test [1 2 3])))))
  (t/is (< 0.035 (rejection-rate 8 #(sut/shapiro-wilk-test (normals % 30))) 0.065)))

(t/deftest correlation-test-reference-test
  (doseq [{:keys [x y methods]} (:correlation @r-reference)
          {:keys [method results]} methods
          {:keys [sides estimate stat p df ci stat-name]} results
          :let [res (sut/correlation-test x y {:method method :sides sides})]]
    (t/testing (str (count x) method sides)
      (t/is (m/delta-eq estimate (:estimate res)))
      (t/is (rel-eq p (:p-value res)))
      (t/is (or (m/inf? stat) (> (abs stat) 1.0e7) (m/delta-eq stat (:stat res) 1.0e-8 1.0e-8)))
      (when (= method :kendall) (t/is (= (= "T" stat-name) (:exact? res))))
      (when df (t/is (= df (:df res))))
      (when ci (t/is (vec-rel-eq ci (:confidence-interval res) 1.0e-8)))))
  (t/testing "perfect correlation"
    (doseq [method [:pearson :spearman :kendall]
            :let [f #(:p-value (sut/correlation-test (range 5) %1 {:method method :sides %2}))]]
      (t/is (< (f (range 5) :greater) 0.01))
      (t/is (< (f (range 5 0 -1) :less) 0.01))
      (t/is (< (f (range 5) :two-sided) 0.02))
      (t/is (m/delta-eq 1.0 (f (range 5) :less)))))
  (t/testing "limits of the exact distributions"
    (t/is (= [true false true false]
             (map (fn [[n method]] (:exact? (sut/correlation-test (range n) (shuffle (range n)) {:method method})))
                  [[9 :spearman] [10 :spearman] [49 :kendall] [50 :kendall]])))
    (doseq [[n method] [[1290 :spearman] [1291 :spearman]]]
      (t/is (<= 0.0 (:p-value (sut/correlation-test (range n) (shuffle (range n)) {:method method})) 1.0))))
  (t/testing "few pairs, constant data, NaN, invalid arguments"
    (t/is (= [-1.0 1.0] (:confidence-interval (sut/correlation-test [1 2 3] [1 3 2]))))
    (doseq [method [:pearson :spearman :kendall]
            [xs ys] [[[] []] [[1 2] [3 4]] [[1 1 1 1] [1 2 3 4]] [[1 2 3 ##NaN] [1 2 3 4]]]
            :let [res (sut/correlation-test xs ys {:method method})]]
      (t/is (and (m/nan? (:p-value res)) (m/nan? (:estimate res))) (str method xs)))
    (t/is (= :method (:option (try (sut/correlation-test [1 2 3] [1 2 3] {:method :typo}) (catch clojure.lang.ExceptionInfo e (ex-data e))))))
    (t/is (= {:sizes [3 2]} (try (sut/correlation-test [1 2 3] [1 2]) (catch clojure.lang.ExceptionInfo e (ex-data e))))))
  (doseq [method [:pearson :spearman :kendall]]
    (t/is (< 0.035 (rejection-rate 9 #(sut/correlation-test (normals % 20) (normals % 20) {:method method})) 0.065) (str method))))

;; multiple comparisons

(t/deftest tukey-hsd-reference-test
  (doseq [{:keys [groups pairs difference lower upper p]} (:tukey @r-reference)
          :let [res (sut/tukey-hsd-test groups)]]
    (t/is (= (map #(map long %) pairs) (map :groups res)))
    (t/is (vec-rel-eq difference (map :estimate res) 1.0e-8))
    (t/is (vec-rel-eq (concat lower upper) (concat (map (comp first :confidence-interval) res) (map (comp second :confidence-interval) res)) 1.0e-6))
    (t/is (vec-rel-eq p (map :p-value res) 1.0e-6)))
  (t/testing "studentized range against Gauss-Legendre quadrature, R is off by 3e-7 in the third case and by 200% in the first"
    (doseq [[q k df p] [[30 3 20 1.0317927044573165e-14] [3.5 10 1 0.6086558685401644] [3.5 100 1.0e6 0.9990000177583337]]]
      (t/is (rel-eq p (nc/studentized-range-upper-tail q k df)))))
  (t/testing "two groups are the t-test"
    (let [t-test (sut/t-test-two-samples sample-1 sample-2 {:equal-variances? true})
          [res] (sut/tukey-hsd-test [sample-2 sample-1])]
      (t/is (rel-eq (:p-value t-test) (:p-value res)))
      (t/is (vec-rel-eq (:confidence-interval t-test) (:confidence-interval res) 1.0e-8))))
  (t/testing "one group, one value in every group"
    (t/is (empty? (sut/tukey-hsd-test [[1 2 3]])))
    (t/is (m/nan? (:p-value (first (sut/tukey-hsd-test [[1] [2]]))))))
  (let [rng (r/rng :mersenne 10)
        samples (doall (repeatedly 2000 (fn [] (vec (repeatedly 3 #(normals rng 10))))))
        lowest (doall (pmap #(apply min (map :p-value (sut/tukey-hsd-test %))) samples))]
    (t/is (< 0.035 (/ (count (filter #(<= % 0.05) lowest)) 2000.0) 0.065) "family-wise")))

(t/deftest welch-anova-reference-test
  (doseq [{:keys [groups welch]} (:anova @r-reference)
          :let [res (sut/one-way-anova-test groups {:equal-variances? false})]]
    (t/is (rel-eq (:stat welch) (:stat res)))
    (t/is (rel-eq (:p welch) (:p-value res)))
    (t/is (vec-rel-eq (:df welch) (:df res) 1.0e-8))
    (t/is (= [false (map count groups)] ((juxt :equal-variances? :n) res))))
  (t/is (= (sut/one-way-anova-test sample-groups) (sut/one-way-anova-test sample-groups {:equal-variances? true})))
  (let [t-test (sut/t-test-two-samples sample-1 sample-2) res (sut/one-way-anova-test [sample-1 sample-2] {:equal-variances? false})]
    (t/is (rel-eq (:p-value t-test) (:p-value res)) "two groups are Welch's t-test"))
  (t/is (m/nan? (:p-value (sut/one-way-anova-test [[1] [2 3]] {:equal-variances? false}))))
  (t/is (< 0.035 (rejection-rate 11 (fn [rng] (sut/one-way-anova-test [(normals rng 10) (map #(* 5.0 %) (normals rng 20)) (map #(* 2.0 %) (normals rng 15))]
                                                                     {:equal-variances? false}))) 0.065) "unequal variances"))

(t/deftest adjust-p-values-reference-test
  (doseq [{:keys [p bonferroni holm hochberg BH BY]} (:adjust @r-reference)]
    (doseq [[method expected] {:bonferroni bonferroni :holm holm :hochberg hochberg :bh BH :by BY}]
      (t/is (vec-rel-eq expected (sut/adjust-p-values p method) 1.0e-14) (str method p)))
    (t/is (= (sut/adjust-p-values p) (sut/adjust-p-values p :holm))))
  (t/is (= [] (sut/adjust-p-values [])))
  (let [[a b c] (sut/adjust-p-values [0.01 ##NaN 0.5])]
    (t/is (and (= [0.02 0.5] [a c]) (m/nan? b))))
  (t/is (= :method (:option (try (sut/adjust-p-values [0.1] :typo) (catch clojure.lang.ExceptionInfo e (ex-data e)))))))

;; resampling

(t/deftest permutation-test-reference-test
  (let [mean-difference (fn [[xs ys]] (- (sut/mean xs) (sut/mean ys)))]
    (doseq [{:keys [x y paired stat results]} (:permutation @py-reference)
            {:keys [sides p]} results
            :let [res (sut/permutation-test [x y] mean-difference {:sides sides :paired? paired})]]
      (t/is (m/delta-eq stat (:stat res)))
      (t/is (rel-eq p (:p-value res)))
      (t/is (:exact? res)))
    (t/testing "number of permutations"
      (t/is (= [20 8 90 216] [(:permutations (sut/permutation-test [[1 2 3] [4 5 6]] mean-difference))
                              (:permutations (sut/permutation-test [[1 2 3] [4 5 6]] mean-difference {:paired? true}))
                              (:permutations (sut/permutation-test [[1 2] [3 4] [5 6]] sut/anova-eta-sq))
                              (:permutations (sut/permutation-test [[1 2 3] [4 5 6] [7 8 9]] sut/anova-eta-sq {:paired? true}))]))
      (t/is (= [true false] (map #(:exact? (sut/permutation-test [[1 2 3] [4 5 6]] mean-difference {:samples %})) [20 19]))))
    (t/testing "random permutations"
      (let [run #(sut/permutation-test [sample-1 sample-2] mean-difference {:rng (r/rng :mersenne 1) :paired? % :samples 500})]
        (t/is (= (run false) (run false)))
        (t/is (= [500 false] ((juxt :permutations :exact?) (run false)))))
      (t/is (m/delta-eq (:p-value (sut/permutation-test [sample-1 sample-2] mean-difference {:samples 50000}))
                        (:p-value (sut/permutation-test [sample-1 sample-2] mean-difference {:rng (r/rng :mersenne 1)})) 0.02)
            "4 standard errors of 9999 permutations")
      (t/is (= (/ 1 100.0) (:p-value (sut/permutation-test [(range 20) (range 100 120)] mean-difference {:sides :less :samples 99}))) "never 0"))
    (t/testing "empty groups, NaN, invalid arguments"
      (t/is (= [1.0 1] ((juxt :p-value :permutations) (sut/permutation-test [[] []] (constantly 1.0)))))
      (t/is (= [1.0 1] ((juxt :p-value :permutations) (sut/permutation-test [[] []] (constantly 1.0) {:paired? true}))))
      (t/is (m/nan? (:p-value (sut/permutation-test [[1 2] [3 4]] (constantly ##NaN)))))
      (t/is (= :samples (:option (try (sut/permutation-test [[1] [2]] mean-difference {:samples 0}) (catch clojure.lang.ExceptionInfo e (ex-data e))))))
      (t/is (= {:sizes [1 2]} (try (sut/permutation-test [[1] [2 3]] mean-difference {:paired? true}) (catch clojure.lang.ExceptionInfo e (ex-data e))))))
    (t/is (< 0.035 (rejection-rate 12 #(sut/permutation-test [(normals % 8) (normals % 8)] mean-difference {:samples 99 :rng %})) 0.065))))

(t/deftest chisq-seeded-intervals-test
  (doseq [f [sut/chisq-test sut/power-divergence-test sut/cressie-read-test]
          data [[10 5 12] [[10 5] [3 12]]]
          :let [run #(:confidence-interval (f data {:rng (r/rng :mersenne %)}))]]
    (t/is (= (run 1) (run 1)))
    (t/is (not= (run 1) (run 2)))
    (t/is (= (keys (f data)) (keys (f data {:rng nil}))))))

;; effect sizes and power

(t/deftest effect-size-intervals-reference-test
  (doseq [[tolerance reference] {1.0e-6 (:cohens-d-ci @py-reference)
                                 ;; R finds the noncentrality with a numerical optimizer, observed 3e-5
                                 1.0e-3 (:cohens-d-ci @r-reference)}
          {:keys [x y alpha d ci]} reference
          :let [[lower upper estimate :as res] (sut/cohens-d-ci x y {:alpha alpha})]]
    (t/is (m/delta-eq d estimate))
    (t/is (seq-delta-eq ci [lower upper] tolerance))
    (t/is (= 3 (count res))))
  (doseq [[tolerance reference] {1.0e-6 (:anova-eta-sq-ci @py-reference)
                                 1.0e-3 (:anova-eta-sq-ci @r-reference)}
          {:keys [groups alpha eta-sq ci]} reference
          :let [[lower upper estimate] (sut/anova-eta-sq-ci groups {:alpha alpha})]]
    (t/is (m/delta-eq eta-sq estimate))
    (t/is (seq-delta-eq ci [lower upper] tolerance)))
  (t/testing "calls"
    (t/is (= (sut/cohens-d-ci sample-1 sample-2) (sut/cohens-d-ci [sample-1 sample-2]) (sut/cohens-d-ci sample-1 sample-2 {})))
    (t/is (= (sut/anova-eta-sq-ci sample-groups) (sut/anova-eta-sq-ci sample-groups {:alpha 0.05}))))
  (t/testing "0 is outside of the interval when the test is significant"
    (let [{:keys [p-value]} (sut/t-test-two-samples sample-1 (map #(- % 0.7) sample-1) {:equal-variances? true})
          bound #(first (sut/cohens-d-ci sample-1 (map (fn [x] (- x 0.7)) sample-1) {:alpha %}))]
      (t/is (pos? (bound (* 1.01 p-value))))
      (t/is (neg? (bound (* 0.99 p-value))))))
  (t/testing "constant data and equal groups"
    (t/is (every? m/nan? (take 2 (sut/cohens-d-ci [1 1] [2 2]))))
    (t/is (every? m/nan? (take 2 (sut/anova-eta-sq-ci [[1 1] [2 2]]))))
    (t/is (= [0.0 0.0] (take 2 (sut/anova-eta-sq-ci [[1 2 3] [1 2 3]]))))))

(t/deftest power-analysis-reference-test
  (doseq [{:keys [test power] :as reference} (concat (:power @py-reference) (map #(assoc % :test :correlation) (:power-correlation @r-reference)))
          :let [params (dissoc reference :test)]]
    (t/testing (str reference)
      (t/is (m/delta-eq power (:power (sut/power-analysis test (dissoc params :power))) 1.0e-6))
      (doseq [option [:n :effect-size :alpha :power]
              :let [res (sut/power-analysis test (assoc params option nil))
                    value (if (= option :power) (option res) (params option))]
              :when (not= option :alpha)]
        (t/is (rel-eq value (option res) 1.0e-5) option))
      (let [full (sut/power-analysis test (dissoc params :power))]
        (doseq [option [:n :effect-size :alpha :power]]
          (t/is (rel-eq (full option) (option (sut/power-analysis test (assoc full option nil))) 1.0e-6) (str "recovered " option))))))
  (t/testing "returned options"
    (t/is (= #{:test :sides :n :effect-size :alpha :power} (set (keys (sut/power-analysis :t-paired {:n 10 :effect-size 0.5})))))
    (t/is (= #{:test :k :n :effect-size :alpha :power} (set (keys (sut/power-analysis :anova {:n 10 :effect-size 0.5 :k 3})))))
    (t/is (= 0.05 (:alpha (sut/power-analysis :t-paired {:n 10 :effect-size 0.5})))))
  (t/testing "effect size 0 gives alpha, a wrong sign almost nothing"
    (doseq [[test params] {:t-one-sample {} :t-two-samples {} :anova {:k 3} :chisq {:df 2} :correlation {}}]
      ;; the approximation for the correlation gives 0.0493
      (t/is (m/delta-eq 0.05 (:power (sut/power-analysis test (assoc params :n 20 :effect-size 0))) (if (= test :correlation) 1.0e-3 1.0e-9)) (str test))
      (t/is (m/nan? (:n (sut/power-analysis test (assoc params :power 0.8 :effect-size 0)))) (str test)))
    (t/is (< (:power (sut/power-analysis :t-one-sample {:n 20 :effect-size 1 :sides :less})) 1.0e-6))
    (t/is (m/nan? (:n (sut/power-analysis :t-one-sample {:power 0.8 :effect-size 1 :sides :less}))))
    (t/is (m/nan? (:effect-size (sut/power-analysis :t-one-sample {:power 0.01 :n 10})))))
  (t/testing "lowest and large sizes, small effects"
    (t/is (= [2.0 2.0 1.0 4.0] (map (fn [[test params]] (:n (sut/power-analysis test (merge {:effect-size 50 :power 0.5} params))))
                                    [[:t-one-sample {}] [:anova {:k 3}] [:chisq {:df 1}] [:correlation {:effect-size 0.9999999}]])))
    (t/is (m/delta-eq 1.0 (:power (sut/power-analysis :t-two-samples {:n 1000000 :effect-size 0.5}))))
    ;; statsmodels TTestIndPower.solve_power(0.01, power=0.8, alpha=0.05)
    (t/is (rel-eq 156978.23478 (:n (sut/power-analysis :t-two-samples {:power 0.8 :effect-size 0.01})) 1.0e-6)))
  (t/testing "invalid options"
    (doseq [[option test params] [[:test :typo {:n 10 :effect-size 1}] [:params :t-paired {:n 10}] [:params :t-paired {:n 10 :effect-size 1 :alpha 0.05 :power 0.8}]
                                  [:n :t-paired {:n 1 :effect-size 1}] [:n :correlation {:n 3 :effect-size 0.5}] [:alpha :t-paired {:n 10 :effect-size 1 :alpha 0}]
                                  [:power :t-paired {:n 10 :power 1}] [:effect-size :correlation {:n 10 :effect-size 1}] [:effect-size :t-paired {:n 10 :effect-size ##NaN}]
                                  [:k :anova {:n 10 :effect-size 1}] [:k :anova {:n 10 :effect-size 1 :k 1}] [:df :chisq {:n 10 :effect-size 1}]]]
      (t/is (= option (:option (try (sut/power-analysis test params) (catch clojure.lang.ExceptionInfo e (ex-data e))))) (str test params))))
  (t/testing "a power below alpha is not reachable, the effect 0 and the wrong sign neither"
    (doseq [[k params] [[:n {:effect-size 0.5 :power 0.01}] [:effect-size {:n 20 :power 0.01}] [:n {:effect-size 0 :power 0.8}]
                        [:n {:effect-size -0.5 :power 0.8 :sides :one-sided-greater}]]]
      (t/is (m/nan? (k (sut/power-analysis :t-two-samples params))) (str params)))))

(t/deftest sides-of-added-tests-test
  (doseq [[test-name f] {:mann-whitney #(sut/mann-whitney-test sample-1 sample-2 %) :wilcoxon #(sut/wilcoxon-test sample-1 sample-2 %)
                         :fisher #(sut/fisher-exact-test [[3 1] [1 4]] %) :correlation #(sut/correlation-test sample-1 sample-2 %)
                         :friedman #(sut/friedman-test [sample-1 sample-2 (reverse sample-1)] %)
                         :permutation #(sut/permutation-test [[1 2 3] [2 5 6]] sut/cohens-d %)}
          :let [result #(dissoc (f {:sides %}) :sides)]]
    (t/testing (name test-name)
      (t/is (every? #(some? ((f {}) %)) [:stat :p-value :sides]))
      (doseq [aliases [[:two-sided :both] [:one-sided-greater :greater :right] [:one-sided-less :less :left :one-sided]]]
        (t/is (apply = (map result aliases)) (str aliases)))
      (doseq [sides [nil :typo]] (t/is (= (f {}) (f {:sides sides})) (str sides)))
      (t/is (not= (:p-value (result :greater)) (:p-value (result :less)))))))
