(ns fastmath.distance-test
  "Distances against scipy/numpy/mpmath references (`utils/fastmath/dev/generate_distance_reference.py`), metric
  properties, argument checks and the fixes of book round 4."
  (:require [clojure.test :refer [deftest is testing]]
            [clojure.edn :as edn]
            [fastmath.core :as m]
            [fastmath.vector :as v]
            [fastmath.random :as r]
            [fastmath.distance :as d]))

(def ^:private reference (edn/read-string (slurp "test/resources/distance/distance_reference.edn")))

(defn- close?
  "Relative 1e-12, absolute 1e-14 (references are exact to the last bit or computed in 50 digits); NaN equals NaN."
  [^double expected ^double actual]
  (or (and (m/nan? expected) (m/nan? actual))
      (m/delta-eq expected actual 1.0e-14 1.0e-12)))

(deftest scipy-reference-test
  (doseq [{:keys [v1 v2 weights cov] :as row} (:random reference)]
    (testing (str v1 " " v2)
      (is (close? (:euclidean row) (d/euclidean v1 v2)))
      (is (close? (:euclidean-sq row) (d/euclidean-sq v1 v2)))
      (is (close? (:manhattan row) (d/manhattan v1 v2)))
      (is (close? (:chebyshev row) (d/chebyshev v1 v2)))
      (is (close? (:canberra row) (d/canberra v1 v2)))
      (is (close? (:cosine row) (d/cosine v1 v2)))
      (is (close? (:cosine-distance row) (d/cosine-distance v1 v2)))
      (is (close? (:minkowski-0.5 row) (d/minkowski v1 v2 0.5)))
      (is (close? (:minkowski-3 row) (d/minkowski v1 v2 3.0)))
      (is (close? (:minkowski-3 row) ((d/minkowski 3.0) v1 v2)))
      (is (close? (:minkowski-3-weighted row) (d/minkowski v1 v2 3.0 weights)))
      (is (close? (:minkowski-3-weighted row) ((d/minkowski 3.0 weights) v1 v2)))
      (is (close? (:mahalanobis row) (d/mahalanobis v1 v2 cov)))
      (is (close? (:mahalanobis row) ((d/mahalanobis cov) v1 v2)))
      (is (close? (:earth-movers row) (d/earth-movers v1 v2)))
      (is (close? (:angular row) (d/angular v1 v2)))
      (is (close? (:weierstrass row) (d/weierstrass v1 v2)))
      (is (close? (:periodic-3 row) (d/periodic-euclidean v1 v2 3.0))))))

(deftest edge-cases-test
  (testing "parallel, identical, far from the origin, huge and tiny points against mpmath"
    (doseq [{:keys [v1 v2] :as row} (:edges reference)]
      (is (close? (:euclidean row) (d/euclidean v1 v2)) (str "euclidean " v1 v2))
      ;; 1e-15: the angle of parallel points is one rounding of the unit vectors away from 0 (observed 1.1e-16)
      (is (or (close? (:angular row) (d/angular v1 v2))
              (m/delta-eq (:angular row) (d/angular v1 v2) 1.0e-15)) (str "angular " v1 v2))
      (is (or (close? (:cosine row) (d/cosine v1 v2))
              (m/delta-eq (:cosine row) (d/cosine v1 v2) 1.0e-15)) (str "cosine " v1 v2))
      (when-let [w (:weierstrass row)]
        ;; 1e-15 absolute: equal points give 0 against mpmath's 3e-25
        (is (m/delta-eq w (d/weierstrass v1 v2) 1.0e-15 1.0e-12) (str "weierstrass " v1 v2))))))

(deftest haversine-test
  (doseq [{:keys [p q value]} (:haversine reference)]
    (is (close? value (d/haversine p q)))))

(deftest fixes-test
  (testing "earth mover's adds the mass difference (Apache Commons Math EarthMoversDistance)"
    (is (m/delta-eq 14.0 (d/earth-movers [1 2 4 4] [-1 3 4 -5])))
    (is (m/delta-eq 1.0 (d/earth-movers [0 0 1] [0 0 0])))
    (is (m/delta-eq 6.0 (v/dist-emd (v/vec2 -1 4) (v/vec2 3 2)))))
  (testing "angular and weierstrass are 0 for equal and (for angular) parallel points"
    (let [rng (r/rng :mersenne 1)
          xs (repeatedly 1000 #(v/generate-vec3 (fn [] (r/drandom rng -10.0 10.0))))]
      (is (every? #(zero? (d/angular % %)) xs))
      ;; 1e-15: v and 3v have unit vectors one rounding apart (observed max 1.1e-16)
      (is (every? #(m/delta-eq 0.0 (d/angular % (v/mult % 3.0)) 1.0e-15) xs))
      (is (every? #(zero? (d/weierstrass % %)) xs))))
  (testing "minkowski orders"
    (is (m/delta-eq 8.0 (d/minkowski [1 2 3] [4 -6 3] ##Inf)))
    (is (m/delta-eq 3.0 (d/minkowski [1 2 3] [4 -6 3] ##Inf [1.0 0.0 1.0])))
    (is (m/delta-eq (d/manhattan [1 2 3] [4 -6 3]) (d/minkowski [1 2 3] [4 -6 3] 1.0)))
    (is (thrown-with-msg? clojure.lang.ExceptionInfo #"positive" (d/minkowski [1 2] [3 4] 0.0)))
    (is (thrown-with-msg? clojure.lang.ExceptionInfo #"positive" (d/minkowski -1.0))))
  (testing "canberra-1d of two zeros is 0, as canberra"
    (is (zero? (d/canberra-1d 0.0 0.0)))
    (is (zero? (d/canberra [0 1] [0 1]))))
  (testing "discrete counts two NaNs and two equal infinities as equal"
    (is (zero? (d/discrete [1 ##NaN ##Inf] [1 ##NaN ##Inf])))
    (is (m/delta-eq 2.0 (d/discrete [1 2 3] [1 0 4]))))
  (testing "overflow and underflow are rescaled"
    (is (m/delta-eq 1.0 (/ (d/euclidean [1e200 1e200] [0 0]) (* (m/sqrt 2.0) 1e200)) 1.0e-15))
    (is (m/delta-eq 1.0 (/ (d/euclidean [1e-200 1e-200] [0 0]) (* (m/sqrt 2.0) 1e-200)) 1.0e-15))
    (is (m/delta-eq 1.0 (d/cosine [1e200 1e200] [1e200 1e200]) 1.0e-15))
    (is (m/delta-eq 0.25 (d/angular [1e-200 0] [1e-200 1e-200]) 1.0e-15))
    (is (m/delta-eq m/SQRT2_2 (d/cosine [1.3e200 0] [1e108 1e108])) "partial overflow")
    (is (m/delta-eq m/SQRT2_2 (d/cosine [3e-160 0] [1e-160 1e-160])) "subnormal products"))
  (testing "weierstrass without cancellation (mpmath, 60 digits)"
    (doseq [[a b expected] [[[1e8] [100000001.0] 9.9999999499999998333e-9]
                            [[1e8 1e8] [1e8 1.0000000001e8] 0.007071056873572946968]
                            [[3.0 -2.0] [-1.0 4.0] 3.9839790293060937107]
                            [[0.0 0.0] [1e-9 0.0] 1.0000000000000000621e-9]
                            [[1e6 -1e6 5.0] [1e6 -1e6 5.5] 0.49493292309118446181]
                            [[1.0 2.0] [-1.0 -2.0] 3.0889699048446030179]
                            [[0.0] [2.5] 1.6472311463710957106]
                            [[1e100 0] [0 1e100] 461.21016577936908214]]]
      (is (m/delta-eq expected (d/weierstrass a b)) (str a b))))
  (testing "vector distances without rescaling"
    (is (m/delta-eq 0.25 (v/dist-ang (v/vec2 1 0) (v/vec2 1 1))))
    (is (m/delta-eq -1.0 (v/sim-cos (v/vec2 1 2) (v/vec2 -2 -4))))
    (is (zero? (v/dist-discrete [1 ##NaN ##Inf] [1 ##NaN ##Inf]))))
  (testing "minkowski skips zero weights, also with infinite differences"
    (is (m/delta-eq 3.0 (d/minkowski [1 ##Inf] [4 0] 2.0 [1.0 0.0]))))
  (testing "cosine is clamped to [-1,1], cosine-distance to [0,2]"
    (let [rng (r/rng :mersenne 2)
          xs (repeatedly 1000 #(v/generate-vec3 (fn [] (r/drandom rng -10.0 10.0))))]
      (is (every? #(<= (d/cosine % (v/mult % 7.0)) 1.0) xs))
      (is (every? #(>= (d/cosine-distance % (v/mult % 7.0)) 0.0) xs))))
  (testing "bound of an infinite distance is the diameter"
    (is (m/delta-eq 2.0 ((d/bound d/euclidean 2.0) [##Inf] [0.0]))))
  (testing "->acm-distance works with apply and as DistanceMeasure"
    (let [acm (d/->acm-distance d/euclidean)]
      (is (m/delta-eq 5.0 (apply acm [[0 0] [3 4]])))
      (is (m/delta-eq 5.0 (.compute ^org.apache.commons.math3.ml.distance.DistanceMeasure acm
                                    (double-array [0 0]) (double-array [3 4])))))))

(deftest argument-checks-test
  (testing "points of different sizes throw ex-info with the sizes"
    (doseq [f [d/euclidean d/manhattan d/chebyshev d/canberra d/earth-movers d/euclidean-sq d/discrete
               d/cosine d/cosine-distance d/angular d/weierstrass d/haversine #(d/minkowski %1 %2 3.0)]]
      (let [e (try (f [1 2 3] [1 2]) nil (catch clojure.lang.ExceptionInfo e e))]
        (is (= {:sizes [3 2]} (ex-data e)))))
    (is (thrown? clojure.lang.ExceptionInfo (d/mahalanobis [1 2 3] [0 0] [[1 0] [0 1]])))
    (is (thrown? clojure.lang.ExceptionInfo (d/minkowski [1 2] [3 4] 2.0 [1.0])))
    (is (thrown? clojure.lang.ExceptionInfo (d/periodic-euclidean [1 1] [9 9] [10])))
    (is (= {:period 0.0} (try (d/periodic-euclidean [1 1] [9 9] [10 0.0]) (catch clojure.lang.ExceptionInfo e (ex-data e)))))
    (is (= {:size 3} (try (d/haversine [1 2 3] [1 2 3]) (catch clojure.lang.ExceptionInfo e (ex-data e)))))
    (is (thrown-with-msg? clojure.lang.ExceptionInfo #"numbers" (d/manhattan 1.0 [1.0])))
    (is (thrown? clojure.lang.ArityException ((d/->acm-distance d/euclidean) [1 2]))))
  (testing "Vec2, double arrays, sequences and numbers"
    (is (m/delta-eq 5.0 (d/euclidean (v/vec2 0 0) (v/vec2 3 4))))
    (is (m/delta-eq 5.0 (d/euclidean (double-array [0 0]) (double-array [3 4]))))
    (is (m/delta-eq 2.0 (d/euclidean 1.0 3.0)))
    (is (m/delta-eq 2.8284271247461903 (d/periodic-euclidean [1 1] [9 9] 10)))))

(deftest metric-properties-test
  (testing "triangle inequality for the metrics, its failure for euclidean-sq"
    (let [rng (r/rng :mersenne 3)
          pts (vec (repeatedly 12 #(vec (repeatedly 3 (fn [] (r/drandom rng -5.0 5.0))))))
          triples (for [a pts b pts c pts] [a b c])
          holds? (fn [dist] (every? (fn [[a b c]] (<= (dist a c) (+ (dist a b) (dist b c) 1.0e-12))) triples))]
      (doseq [[nm dist] [[:euclidean d/euclidean] [:manhattan d/manhattan] [:chebyshev d/chebyshev]
                         [:canberra d/canberra] [:earth-movers d/earth-movers] [:angular d/angular]
                         [:weierstrass d/weierstrass] [:minkowski-3 (d/minkowski 3.0)]
                         [:bound (d/bound d/euclidean)] [:schoenberg (d/schoenberg-transform d/euclidean)]]]
        (is (holds? dist) (str nm)))
      (is (not (holds? d/euclidean-sq)))
      (is (not (holds? (d/minkowski 0.5)))))))
