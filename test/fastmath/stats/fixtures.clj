(ns fastmath.stats.fixtures
  "Data, reference values and comparisons shared by the tests of `fastmath.stats`."
  (:require [clojure.edn :as edn]
            [fastmath.core :as m]
            [clojure.data.csv :as csv]
            [clojure.java.io :as io]
            [fastmath.random :as r]))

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

(defn seq-delta-eq
  ([a b] (seq-delta-eq a b 1.0e-6))
  ([a b ^double acc] (every? identity (map #(m/delta-eq %1 %2 acc) a b))))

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

;; one-way-anova-test / levene-test / brown-forsythe-test / fligner-killeen-test: reference R
;; oneway.test(y~g, var.equal=TRUE), car::leveneTest(y, g, center=mean/median), and base R
;; fligner.test(y, g). 3 unequal-size groups.
(def anova-g1 [3.9 1.7 2.6 2.7 1.7 2.5 3.9 0.0 4.9 2.5 11.0 7.3 1.6 9.4 5.9])

(def anova-g2 [5.1 3.2 4.0 6.1 2.9 3.5 7.2 1.1 6.8 4.4 10.3 8.1 2.0 8.9 6.4 9.2 3.5 5.8])

(def anova-g3 [6.1 6.7 7.4 12.6 3.6 3.7 6.4 1.7 9.7 9.3 5.8 7.9])

(def anova-groups [anova-g1 anova-g2 anova-g3])

;; reference values: utils/fastmath/dev/generate_stats_tests_reference.{R,py}
(def r-reference (delay (edn/read-string (slurp (io/resource "stats/tests_r_reference.edn")))))

(def py-reference (delay (edn/read-string (slurp (io/resource "stats/tests_py_reference.edn")))))

;; sides: every test accepts all the names, an unknown name or nil selects its default
(def sample-1 [1.83 0.50 1.62 2.48 1.68 1.88 1.55 3.06 1.30])

(def sample-2 [0.878 0.647 0.598 2.05 1.06 1.29 1.06001 3.14 1.29002])

(def sample-groups [sample-1 sample-2 [2.0 2.5 1.5 3.5 4.0]])

;; rank tests
(defn rel-eq
  ([a b] (rel-eq a b 1.0e-8))
  ([a b tolerance] (or (= (double a) (double b)) (m/delta-eq a b 1.0e-300 tolerance))))

(defn vec-rel-eq [xs ys tolerance] (and (= (count xs) (count ys)) (every? true? (map #(rel-eq %1 %2 tolerance) xs ys))))

(defn rejection-rate
  "Rejections at the level 0.05 for 2000 samples, `->result` receives a generator."
  [seed ->result]
  (let [rng (r/rng :mersenne seed)]
    (/ (count (filter #(<= (double (:p-value %)) 0.05) (repeatedly 2000 #(->result rng)))) 2000.0)))

(defn normals [rng n] (vec (repeatedly n #(r/grandom rng))))
