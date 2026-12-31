(ns fastmath.stats-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.stats.bootstrap :as boot]
            [fastmath.core :as m]
            [fastmath.vector :as v]
            [fastmath.random :as r]
            [fastmath.stats.fixtures :refer [sample-1 sample-2 sample-groups]]))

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

(def ^:private alpha-tests
  {:t-1 #(sut/t-test-one-sample sample-1 %) :z-1 #(sut/z-test-one-sample sample-1 %)
   :t-2 #(sut/t-test-two-samples sample-1 sample-2 %) :z-2 #(sut/z-test-two-samples sample-1 sample-2 %)
   :f #(sut/f-test sample-1 sample-2 %) :binomial #(sut/binomial-test 3 10 %)
   :power-divergence #(dissoc (sut/power-divergence-test [10 5 12] %) :confidence-interval)
   :mann-whitney #(sut/mann-whitney-test sample-1 sample-2 %) :wilcoxon #(sut/wilcoxon-test sample-1 %)
   :fisher #(sut/fisher-exact-test [[3 1] [1 4]] %) :correlation #(sut/correlation-test sample-1 sample-2 %)
   :tukey #(sut/tukey-hsd-test sample-groups %) :cohens-d-ci #(sut/cohens-d-ci sample-1 sample-2 %)
   :anova-eta-sq-ci #(sut/anova-eta-sq-ci sample-groups %)})

(def ^:private other-option-functions
  {:mcnemar #(sut/mcnemar-test [[3 1] [5 4]] %) :kruskal #(sut/kruskal-test sample-groups %) :friedman #(sut/friedman-test [sample-1 sample-2] %)
   :anova #(sut/one-way-anova-test sample-groups %) :levene #(sut/levene-test sample-groups %)
   :brown-forsythe #(sut/brown-forsythe-test sample-groups %) :fligner #(sut/fligner-killeen-test sample-groups %)
   :skewness #(sut/skewness-test sample-1 %) :kurtosis #(sut/kurtosis-test sample-1 %) :normality #(sut/normality-test sample-1 %)
   :jarque-bera #(sut/jarque-bera-test sample-1 %) :bonett-seier #(sut/bonett-seier-test sample-1 %)
   :ad #(sut/ad-test-one-sample sample-1 r/default-normal %) :cvm #(sut/cvm-test-one-sample sample-1 r/default-normal %)
   :ks-1 #(sut/ks-test-one-sample sample-1 r/default-normal %) :ks-2 #(sut/ks-test-two-samples sample-1 sample-2 %)
   :ad-statistic #(sut/ad-statistic sample-1 r/default-normal %) :permutation #(sut/permutation-test [[1 2 3] [2 5 6]] sut/cohens-d %)
   :p-overlap #(sut/p-overlap sample-1 sample-2 %) :moment #(sut/moment sample-1 2.0 %) :l-moment #(sut/l-moment sample-1 2 %)
   :logmean #(sut/logmean sample-1 %) :mode #(sut/mode sample-1 :histogram %)
   :dissimilarity #(sut/dissimilarity :minkowski [0.2 0.8] [0.5 0.5] %) :similarity #(sut/similarity :cosine [0.2 0.8] [0.5 0.5] %)
   :box-cox #(sut/box-cox-transformation sample-1 0.5 %) :box-cox-inverse #(sut/box-cox-transformation sample-1 0.5 (assoc % :inverse? true))
   :box-cox-lambda #(sut/box-cox-infer-lambda sample-1 nil %)
   :yeo-johnson #(sut/yeo-johnson-transformation sample-1 0.5 %) :yeo-johnson-lambda #(sut/yeo-johnson-infer-lambda sample-1 nil %)
   :bootstrap #(count (:samples (boot/bootstrap sample-1 %)))})

(t/deftest nil-options-test
  (let [nils (zipmap [:sides :alpha :mu :paired? :equal-variances? :p :ci-method :lambda :ci-sides :bootstrap-samples :ddof :bins :method :correct? :exact?
                      :statistic :scorediff :type :kernel :bandwidth :distinct? :variant :sorted? :samples :kde :min-iterations :steps :mean? :center
                      :absolute? :normalize? :s :t :ratio? :tol :max-iters :probabilities? :epsilon :log-base :power :remove-zeros? :negative? :scaled?
                      :distribution :smoothing :size] (repeat nil))]
    (doseq [[test-name f] (merge alpha-tests other-option-functions)]
      (t/is (= (f {}) (f nils)) (name test-name)))))

(t/deftest invalid-alpha-test
  (doseq [[test-name f] alpha-tests
          alpha [0 1 -0.1 2 ##NaN "0.05"]]
    (t/is (= :alpha (:option (try (f {:alpha alpha}) (catch clojure.lang.ExceptionInfo e (ex-data e))))) (str test-name alpha))))

(def ^:private positional-alpha-intervals
  (let [replicates (delay (boot/bootstrap sample-1 sut/mean {:samples 100 :rng (r/rng :jdk 1)}))]
    (into {:ci #(sut/ci sample-1 %) :binomial-ci #(sut/binomial-ci 3 10 :wilson %) :binomial-ci-all #(sut/binomial-ci 3 10 :all %)
           :acf-ci #(sut/acf-ci sample-1 3 %) :pacf-ci #(sut/pacf-ci sample-1 3 %)}
          (for [[k f] {:normal boot/ci-normal :basic boot/ci-basic :percentile boot/ci-percentile :bc boot/ci-bc :bca boot/ci-bca
                       :studentized boot/ci-studentized :t boot/ci-t}]
            [k #(f @replicates %)]))))

(t/deftest positional-alpha-test
  (doseq [[interval-name f] positional-alpha-intervals]
    (t/is (= (f nil) (f 0.05)) (name interval-name))
    (t/is (not= (f 0.3) (f 0.05)) (name interval-name))
    (doseq [alpha [0 1 -0.1 2 ##NaN "0.05"]]
      (t/is (= :alpha (:option (try (f alpha) (catch clojure.lang.ExceptionInfo e (ex-data e))))) (str interval-name alpha)))))

(t/deftest extreme-alpha-test
  (doseq [[test-name f] alpha-tests
          alpha [1.0e-300 1.0e-60 1.0e-17 0.6 0.999999]
          sides [:two-sided :greater]]
    (t/is (not= ::timeout (deref (future (doall (f {:alpha alpha :sides sides}))) 10000 ::timeout)) (str test-name alpha sides)))
  (t/testing "a lower level gives an interval which is not narrower"
    (doseq [f [#(sut/mann-whitney-test sample-1 (conj sample-2 1.83) %) #(first (sut/tukey-hsd-test sample-groups %))]
            :let [widths (map #(let [[a b] (:confidence-interval (f {:alpha %}))] (- b a)) [0.9 0.5 0.05 1.0e-3 1.0e-17 1.0e-60 1.0e-300])]]
      (t/is (apply <= widths))))
  ;; (0.3 - qnorm(0.4) * sqrt(0.3 * 0.7 / 10)) is above the estimate
  (t/is (m/delta-eq 0.33671348319096583 (first (:confidence-interval (sut/binomial-test 3 10 {:sides :greater :alpha 0.6})))) "one-sided bound for alpha above 0.5"))

(t/deftest exports-test
  (doseq [[_ v] (ns-publics 'fastmath.stats)
          :let [{:keys [file line]} (meta v)]]
    (t/is (and line (re-find #"^fastmath/stats/" file)) (str v " points at its implementation"))))
