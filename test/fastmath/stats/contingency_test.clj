(ns fastmath.stats.contingency-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.stats.contingency :as contingency]
            [fastmath.stats.fixtures :refer [mtcars py-reference seq-delta-eq]]))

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

(t/deftest entropy-of-table-test
  (let [table (sut/contingency-table (mtcars :cyl) (mtcars :gear))
        rows (for [cyl [4 6 8]] (for [gear [3 4 5]] (get table [cyl gear] 0)))]
    (t/testing "the map and the rows, with an empty cell, give the values of the sequences"
      (doseq [ct [table rows (assoc table [8 4] 0)]]
        (t/is (m/delta= (sut/joint-entropy (mtcars :cyl) (mtcars :gear)) (sut/joint-entropy ct)))
        (t/is (m/delta= (sut/joint-entropy (mtcars :cyl) (mtcars :gear) 2) (sut/joint-entropy ct 2)))
        (t/is (m/delta= (sut/mutual-information (mtcars :cyl) (mtcars :gear)) (sut/mutual-information ct)))
        (t/is (m/delta= (sut/mutual-information (mtcars :cyl) (mtcars :gear) 2) (sut/mutual-information ct 2)))
        (t/is (m/delta= 0.3504371541 (sut/theils-u ct)))
        (t/are [dir res] (m/delta= res (sut/theils-u ct dir))
          :symmetric 0.3504371541
          :group1    0.3424817995
          :group2    0.3587708805))))
  (t/testing "independent, identical and constant variables"
    (t/is (m/delta= 0.0 (sut/mutual-information [[10 20] [20 40]])))
    (t/is (m/delta= 1.0 (sut/theils-u [[10 0] [0 20]])))
    (t/is (m/delta= 1.0 (sut/mutual-information [[10 0] [0 10]] 2)))
    (t/is (m/nan? (sut/theils-u [[10 20]] :group1)))
    (t/is (m/delta= 0.0 (sut/theils-u [[10 20]] :group2)))
    (t/is (m/nan? (sut/theils-u [[10]]))))
  (t/testing "a count of zero adds nothing"
    (t/is (m/delta= 0.0 (sut/entropy {:a 5 :b 0})))))

;; 2x2 contingency
(def c2x2 (sut/contingency-2x2-measures-all 70 2 4 40))

(def c2x2p (sut/contingency-2x2-measures-all 70 40 40 40))

(def c2x2rr (sut/contingency-2x2-measures-all 15 135 100 150))

(def c2x2ri (sut/contingency-2x2-measures-all 75 75 100 150))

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

(t/deftest yules-q-with-zero-cells-test
  (let [q (fn [a b c d] (:yules-q (sut/contingency-2x2-measures a b c d)))]
    (t/is (= 1.0 (q 5 0 3 4) (q 5 3 0 4) (q 5 0 0 4)))
    (t/is (= -1.0 (q 0 3 5 4) (q 5 3 4 0) (q 0 3 5 0)))
    (t/is (= 0.0 (q 2 2 2 2)))
    (t/is (m/delta-eq (/ (dec 21.0) (inc 21.0)) (q 7 1 1 3)) "(OR - 1) / (OR + 1)")
    (t/is (m/nan? (q 0 0 5 4)) "the odds ratio 0/0")
    (t/is (m/nan? (q 0 5 0 4)))))
