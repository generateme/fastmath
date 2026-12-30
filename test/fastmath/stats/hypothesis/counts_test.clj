(ns fastmath.stats.hypothesis.counts-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.stats.fixtures :refer [py-reference r-reference rejection-rate rel-eq seq-delta-eq vec-rel-eq]]))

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

(t/deftest binomial-test-all-intervals-test
  (doseq [sides [:two-sided :one-sided-greater :one-sided-less]
          :let [interval #(:confidence-interval (sut/binomial-test 3 10 {:ci-method % :sides sides}))]]
    (t/is (= (zipmap sut/binomial-ci-methods (map interval sut/binomial-ci-methods)) (interval :all)))))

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

(t/deftest chisq-seeded-intervals-test
  (doseq [f [sut/chisq-test sut/power-divergence-test sut/cressie-read-test]
          data [[10 5 12] [[10 5] [3 12]]]
          :let [run #(:confidence-interval (f data {:rng (r/rng :mersenne %)}))]]
    (t/is (= (run 1) (run 1)))
    (t/is (not= (run 1) (run 2)))
    (t/is (= (keys (f data)) (keys (f data {:rng nil}))))))

(t/deftest incomparable-categories-test
  (doseq [f [sut/fisher-exact-test sut/mcnemar-test]]
    (t/is (= :contingency-table (:option (try (f {[:a :a] 3 ["b" :a] 4}) (catch clojure.lang.ExceptionInfo e (ex-data e)))))))
  (t/is (= (sut/fisher-exact-test [[3 1] [4 2]]) (sut/fisher-exact-test {[:a 0] 3 [:a 1] 1 [:b 0] 4 [:b 1] 2})) "rows and columns of different types"))
