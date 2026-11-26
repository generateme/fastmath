(ns fastmath.vector-test
  (:require [fastmath.vector :as sut]
            [fastmath.core :as m]
            [clojure.test :as t]))

;; test protocol

(def cv-in1 [-1.0 4.0])
(def cv-in2 [3.0 2.0])

(t/deftest clojure-vector-test
  (t/is (= [-1.0 4.0] (sut/to-vec cv-in1)))
  (t/is (= [0.0 5.0] (sut/fmap cv-in1 inc)))
  (t/is (m/approx-eq 17.0 (sut/magsq cv-in1)))
  (t/is (m/approx-eq (m/sqrt 17.0) (sut/mag cv-in1)))
  (t/is (m/approx-eq 5.0 (sut/dot cv-in1 cv-in2)))
  (t/is (= cv-in1 (sut/add cv-in1)))
  (t/is (= [2.0 6.0] (sut/add cv-in1 cv-in2)))
  (t/is (= [1.0 -4.0] (sut/sub cv-in1)))
  (t/is (= [-4.0 2.0] (sut/sub cv-in1 cv-in2)))
  (t/is (= [-2.0 8.0] (sut/mult cv-in1 2.0)))
  (t/is (= [-3.0 8.0] (sut/emult cv-in1 cv-in2)))
  (t/is (= [-0.5 2.0] (sut/div cv-in1 2.0)))
  (t/is (= [1.0 4.0] (sut/abs cv-in1)))
  (t/is (== 4.0 (sut/mx cv-in1)))
  (t/is (== -1.0 (sut/mn cv-in1)))
  (t/is (= [3.0 4.0] (sut/emx cv-in1 cv-in2)))
  (t/is (= [-1.0 2.0] (sut/emn cv-in2 cv-in1)))
  (t/is (== 1 (sut/maxdim cv-in1)))
  (t/is (== 0 (sut/mindim cv-in1)))
  (t/is (== 3.0 (sut/sum cv-in1)))
  (t/is (= [4.0 -1.0] (sut/permute cv-in1 [1 0])))
  (t/is (= [-1.0 0.25] (sut/reciprocal cv-in1)))
  (t/is (= [1.0 3.0] (sut/interpolate cv-in1 cv-in2 0.5)))
  (t/is (= [1.0 3.0] (sut/einterpolate cv-in1 cv-in2 [0.5 0.5])))
  (t/is (= [0.0 2.0] (sut/econstrain cv-in1 0.0 2.0)))
  (t/is (not (sut/is-zero? cv-in1)))
  (t/is (sut/is-zero? [0.0 0.0]))
  (t/is (not (sut/is-near-zero? cv-in1)))
  (t/is (sut/is-near-zero? [-0.0000001 0.0])))

(def av-in1 (sut/array-vec cv-in1))
(def av-in2 (sut/array-vec cv-in2))

(t/deftest array-vec-test
  (t/is (== 2 (count av-in1)))
  (t/is (== 4.0 (av-in1 1)))
  (t/is (= [-1.0 4.0] (sut/to-vec av-in1)))
  (t/is (= (sut/array-vec [0.0 5.0]) (sut/fmap av-in1 inc)))
  (t/is (m/approx-eq 17.0 (sut/magsq av-in1)))
  (t/is (m/approx-eq (m/sqrt 17.0) (sut/mag av-in1)))
  (t/is (m/approx-eq 5.0 (sut/dot av-in1 av-in2)))
  (t/is (= av-in1 (sut/add av-in1)))
  (t/is (= (sut/array-vec [2.0 6.0])  (sut/add av-in1 av-in2)))
  (t/is (= (sut/array-vec [1.0 -4.0]) (sut/sub av-in1)))
  (t/is (= (sut/array-vec [-4.0 2.0]) (sut/sub av-in1 av-in2)))
  (t/is (= (sut/array-vec [-2.0 8.0]) (sut/mult av-in1 2.0)))
  (t/is (= (sut/array-vec [-3.0 8.0]) (sut/emult av-in1 av-in2)))
  (t/is (= (sut/array-vec [-0.5 2.0]) (sut/div av-in1 2.0)))
  (t/is (= (sut/array-vec [1.0 4.0])  (sut/abs av-in1)))
  (t/is (== 4.0 (sut/mx av-in1)))
  (t/is (== -1.0 (sut/mn av-in1)))
  (t/is (= (sut/array-vec [3.0 4.0])  (sut/emx av-in1 av-in2)))
  (t/is (= (sut/array-vec [-1.0 2.0]) (sut/emn av-in2 av-in1)))
  (t/is (== 3.0 (sut/sum av-in1)))
  (t/is (= (sut/array-vec [-1.0 0.25]) (sut/reciprocal av-in1)))
  (t/is (= (sut/array-vec [1.0 3.0])   (sut/interpolate av-in1 av-in2 0.5)))
  (t/is (= (sut/array-vec [1.0 3.0])   (sut/einterpolate av-in1 av-in2 (sut/array-vec [0.5 0.5]))))
  (t/is (= (sut/array-vec [0.0 2.0])   (sut/econstrain av-in1 0.0 2.0)))
  (t/is (not (sut/is-zero? av-in1)))
  (t/is (sut/is-zero? (sut/array-vec [0.0 0.0])))
  (t/is (not (sut/is-near-zero? av-in1)))
  (t/is (sut/is-near-zero? (sut/array-vec [-0.0000001 0.0]))))

;; vec2

(def v2-in1 (sut/vec2 -1.0 4.0))
(def v2-in2 (sut/vec2 3.0 2.0))

(t/deftest vec2-test
  (t/is (== 2 (count v2-in1)))
  (t/is (== 4.0 (v2-in1 1)))
  (t/is (seqable? v2-in1))
  (t/is (== -1.0 (first v2-in1)))
  (t/is (== 4.0 (second v2-in1)))
  (t/is (= [-1.0 4.0] (sut/to-vec v2-in1)))
  (t/is (= (sut/vec2 0.0 5.0) (sut/fmap v2-in1 inc)))
  (t/is (m/approx-eq 17.0 (sut/magsq v2-in1)))
  (t/is (m/approx-eq (m/sqrt 17.0) (sut/mag v2-in1)))
  (t/is (m/approx-eq 5.0 (sut/dot v2-in1 v2-in2)))
  (t/is (= v2-in1 (sut/add v2-in1)))
  (t/is (= (sut/vec2 2.0 6.0)  (sut/add v2-in1 v2-in2)))
  (t/is (= (sut/vec2 1.0 -4.0) (sut/sub v2-in1)))
  (t/is (= (sut/vec2 -4.0 2.0) (sut/sub v2-in1 v2-in2)))
  (t/is (= (sut/vec2 -2.0 8.0) (sut/mult v2-in1 2.0)))
  (t/is (= (sut/vec2 -3.0 8.0) (sut/emult v2-in1 v2-in2)))
  (t/is (= (sut/vec2 -0.5 2.0) (sut/div v2-in1 2.0)))
  (t/is (= (sut/vec2 1.0 4.0)  (sut/abs v2-in1)))
  (t/is (== 4.0 (sut/mx v2-in1)))
  (t/is (== -1.0 (sut/mn v2-in1)))
  (t/is (= (sut/vec2 3.0 4.0)  (sut/emx v2-in1 v2-in2)))
  (t/is (= (sut/vec2 -1.0 2.0) (sut/emn v2-in2 v2-in1)))
  (t/is (== 1 (sut/maxdim v2-in1)))
  (t/is (== 0 (sut/mindim v2-in1)))
  (t/is (== 3.0 (sut/sum v2-in1)))
  (t/is (= (sut/vec2 4.0 -1.0)  (sut/permute v2-in1 [1 0])))
  (t/is (= (sut/vec2 -1.0 0.25) (sut/reciprocal v2-in1)))
  (t/is (= (sut/vec2 1.0 3.0) (sut/interpolate v2-in1 v2-in2 0.5)))
  (t/is (= (sut/vec2 1.0 3.0) (sut/einterpolate v2-in1 v2-in2 (sut/vec2 0.5 0.5))))
  (t/is (= (sut/vec2 0.0 2.0) (sut/econstrain v2-in1 0.0 2.0)))
  (t/is (not (sut/is-zero? v2-in1)))
  (t/is (sut/is-zero? (sut/vec2 0.0 0.0)))
  (t/is (not(sut/is-near-zero? v2-in1)))
  (t/is (sut/is-near-zero? (sut/vec2 -0.0000001 0.0)))
  (t/is (m/approx-eq 1.815775 (sut/heading v2-in1)))
  (t/is (m/approx-eq -14.0 (sut/cross v2-in1 v2-in2)))
  (t/is (sut/delta-eq (sut/vec2 1.0 -4.0) (sut/rotate v2-in1 m/PI)))
  (t/is (sut/delta-eq (sut/normalize (sut/vec2 -4.0 -1.0)) (sut/perpendicular v2-in1)))
  (t/is (sut/delta-eq (sut/vec2 2.0 -3.0) (sut/transform v2-in1 (sut/vec2 1 1) (sut/vec2 -1 0) (sut/vec2 0 -1))))
  (t/is (= (sut/vec2 1.0 0.0) (sut/to-polar (sut/vec2 1.0 0.0))))
  (t/is (sut/delta-eq (sut/vec2 1.0 0.0) (sut/from-polar (sut/vec2 1.0 0.0)))))

;; vec3

(def v3-in1 (sut/vec3 v2-in1 0.0))
(def v3-in2 (sut/vec3 v2-in2 0.0))

(t/deftest vec3-test
  (t/is (== 3 (count v3-in1)))
  (t/is (== 4.0 (v3-in1 1)))
  (t/is (seqable? v3-in1))
  (t/is (== -1.0 (first v3-in1)))
  (t/is (== 4.0 (second v3-in1)))
  (t/is (= [-1.0 4.0 0.0] (sut/to-vec v3-in1)))
  (t/is (= (sut/vec3 0.0 5.0 1.0) (sut/fmap v3-in1 inc)))
  (t/is (m/approx-eq 17.0 (sut/magsq v3-in1)))
  (t/is (m/approx-eq (m/sqrt 17.0) (sut/mag v3-in1)))
  (t/is (m/approx-eq 5.0 (sut/dot v3-in1 v3-in2)))
  (t/is (= v3-in1 (sut/add v3-in1)))
  (t/is (= (sut/vec3 2.0 6.0 0.0)  (sut/add v3-in1 v3-in2)))
  (t/is (= (sut/vec3 1.0 -4.0 0.0) (sut/sub v3-in1)))
  (t/is (= (sut/vec3 -4.0 2.0 0.0) (sut/sub v3-in1 v3-in2)))
  (t/is (= (sut/vec3 -2.0 8.0 0.0) (sut/mult v3-in1 2.0)))
  (t/is (= (sut/vec3 -3.0 8.0 0.0) (sut/emult v3-in1 v3-in2)))
  (t/is (= (sut/vec3 -0.5 2.0 0.0) (sut/div v3-in1 2.0)))
  (t/is (= (sut/vec3 1.0 4.0 0.0)  (sut/abs v3-in1)))
  (t/is (== 4.0 (sut/mx v3-in1)))
  (t/is (== -1.0 (sut/mn v3-in1)))
  (t/is (= (sut/vec3 3.0 4.0 0.0)  (sut/emx v3-in1 v3-in2)))
  (t/is (= (sut/vec3 -1.0 2.0 0.0) (sut/emn v3-in2 v3-in1)))
  (t/is (== 1 (sut/maxdim v3-in1)))
  (t/is (== 0 (sut/mindim v3-in1)))
  (t/is (== 3.0 (sut/sum v3-in1)))
  (t/is (= (sut/vec3 4.0 -1.0 0.0) (sut/permute v3-in1 [1 0 2])))
  (t/is (= (sut/vec3 -1.0 0.25 1.0) (sut/reciprocal (sut/vec3 v2-in1 1.0))))
  (t/is (= (sut/vec3 1.0 3.0 0.0) (sut/interpolate v3-in1 v3-in2 0.5)))
  (t/is (= (sut/vec3 1.0 3.0 0.0) (sut/einterpolate v3-in1 v3-in2 (sut/vec3 0.5 0.5 0.5))))
  (t/is (= (sut/vec3 0.0 2.0 0.0) (sut/econstrain v3-in1 0.0 2.0)))
  (t/is (not (sut/is-zero? v3-in1)))
  (t/is (sut/is-zero? (sut/vec3 0.0 0.0 0.0)))
  (t/is (not (sut/is-near-zero? v3-in1)))
  (t/is (sut/is-near-zero? (sut/vec3 -0.0000001 0.0 0.0)))
  (t/is (m/approx-eq 1.815775 (sut/heading v3-in1)))
  (t/is (sut/delta-eq (sut/vec3 0.0 0.0 -14.0) (sut/cross v3-in1 v3-in2)))
  (t/is (sut/delta-eq (sut/vec3 0.0 0.0 -1.0) (sut/perpendicular v3-in1 v3-in2)))
  (t/is (sut/delta-eq (sut/vec3 2.0 -3.0 0.0) (sut/transform v3-in1 (sut/vec3 1 1 0) (sut/vec3 -1 0 0) (sut/vec3 0 -1 0) (sut/vec3 0 0 -1.0)))))

;; rotations
;; from/to-polar


(t/deftest global-fns-test
  (t/is (sut/delta-eq (sut/vec2 -0.3333333333 2.0) (sut/ediv v2-in1 v2-in2)))
  (t/is (= (sut/vec2 1.0 3.0) (sut/average-vectors [v2-in1 v2-in2])))

  (t/is (m/approx-eq (m/sqrt 20.0) (sut/dist v2-in1 v2-in2)))
  (t/is (m/approx-eq 20.0 (sut/dist-sq v2-in1 v2-in2)))
  (t/is (m/approx-eq 6.0 (sut/dist-abs v2-in1 v2-in2)))
  (t/is (m/approx-eq 4.0 (sut/dist-cheb v2-in1 v2-in2)))
  (t/is (m/approx-eq 2.0 (sut/dist-discrete v2-in1 v2-in2)))
  (t/is (m/approx-eq 4.0 (sut/dist-emd v2-in1 v2-in2)))
  (t/is (m/approx-eq 1.3333333 (sut/dist-canberra v2-in1 v2-in2)))
  (t/is (m/approx-eq 0.390812 (sut/dist-ang v2-in1 v2-in2)))

  (t/is (sut/delta-eq (sut/vec2 -0.242535 0.9701425) (sut/normalize v2-in1)))
  (t/is (sut/edelta-eq (sut/vec2 -0.242535 0.9701425) (sut/normalize v2-in1)))
  (t/is (m/approx-eq 0.70710678 (first (sut/set-mag (sut/vec2 1 1) 1))))
  (t/is (== 1.0 (sut/mag (sut/limit v2-in1 1.0))))
  (t/is (m/approx-eq (sut/angle-between v2-in1 v2-in2) (- (sut/relative-angle-between v2-in1 v2-in2))))
  (t/is (not (sut/aligned? v2-in1 v2-in2)))
  (t/is (sut/aligned? v2-in1 (sut/add (sut/vec2 0.0000001 -0.0000001) (sut/mult v2-in1 0.555))))
  (t/is (= v2-in1 (sut/faceforward v2-in1 v2-in2))))

;; clojure contract tests

(defmacro exception?
  [& forms]
  `(try
     ~@forms
     (catch IllegalArgumentException iae# :iae)
     (catch IndexOutOfBoundsException ioobe# :ioobe)))

(defn clojure-contract-vec-tests
  [vfn in]
  (let [v (vfn in)
        cnt (count in)
        lst (dec cnt)
        lin (last in)]
    (t/is (= cnt (count v)))
    (t/is (= in v))
    (t/is (= in (seq v)))
    (t/is (= (reverse in) (rseq v)))
    (t/is (= 2.0 (nth v 1)))
    (t/is (= lin (nth v lst)))
    (t/is (= :ioobe (exception? (nth v cnt))))
    (t/is (= 2.0 (nth v 1 :not-found)))
    (t/is (= :not-found (nth v cnt :not-found)))
    (t/is (= 2.0 (get v 1)))
    (t/is (= lin (get v lst)))
    (t/is (nil? (get v cnt)))
    (t/is (= :not-found (get v cnt :not-found)))
    (t/is (= 2.0 (get v 1 :not-found)))
    (t/is (contains? v 1))
    (t/is (not (contains? v 11)))
    (t/is (= -11.0 (second (assoc v 1 -11.0))))
    (t/is (= :iae (exception? (assoc v :a -11.0))))
    (t/is (= :ioobe (exception? (assoc v cnt -11.0))))
    (t/is (= 2.0 (v 1)))
    (t/is (= lin (v lst)))
    (t/is (= :iae (exception? (v :a))))
    (t/is (= :ioobe (exception? (v cnt))))))

(t/deftest clojure-contract-vecs
  (clojure-contract-vec-tests sut/array-vec [1.0 2.0 3.0 4.0 5.0 6.0])
  (clojure-contract-vec-tests (partial apply sut/vec2) [1.0 2.0])
  (clojure-contract-vec-tests (partial apply sut/vec3) [1.0 2.0 3.0])
  (clojure-contract-vec-tests (partial apply sut/vec4) [1.0 2.0 3.0 4.0]))

;;

(t/deftest similarity
  (t/is (sut/delta-eq [1 2 3 4 5] [1 2 3 4 5]))
  (t/is (not (sut/delta-eq [1 2 3 4 5] [1 2 3 4 5.01])))
  (t/is (sut/delta-eq [1 2 3 4 5] [1 2 3 4 5.01] 1.0e-2))
  (t/is (sut/edelta-eq [1 2 3 4 5] [1 2 3 4 5]))
  (t/is (not (sut/edelta-eq [1 2 3 4 5] [1 2 3 4 5.01])))
  (t/is (sut/edelta-eq [1 2 3 4 5] [1 2 3 4 5.01] 1.0e-2)))

;;

(t/deftest unwrapping
  (t/testing "Python numpy examples"
    (t/is (sut/edelta-eq [0.0 0.78539816 1.57079633 -0.78539816 0.0]
                         (sut/unwrap [0.0 0.78539816 1.57079633 5.49778714 6.28318531] m/TWO_PI)))
    (t/is (sut/edelta-eq [0, 1, 2, 3, 4] (sut/unwrap [0, 1, 2, -1, 0] 4)))
    (t/is (sut/edelta-eq [1, 2, 3, 4, 5, 6, 7, 8, 9] (sut/unwrap [1, 2, 3, 4, 5, 6, 1, 2, 3] 6)))
    (t/is (sut/edelta-eq [2, 3, 4, 5, 6, 7, 8, 9] (sut/unwrap [2, 3, 4, 5, 2, 3, 4, 5] 4)))
    (t/is (sut/edelta-eq [-180., -140., -100.,  -60.,  -20.,   20.,   60.,  100.,  140.,
                          180.,  220.,  260.,  300.,  340.,  380.,  420.,  460.,  500.,
                          540.]
                         (sut/unwrap [-180., -140., -100.,  -60.,  -20.,   20.,   60.,  100.,  140.,
                                      -180., -140., -100.,  -60.,  -20.,   20.,   60.,  100.,  140.,
                                      -180.] 360)))))

;; ==== Fastmath Vector Audit — Group 2.1: Constructors & conversions ====
;; Reference: structural/round-trip checks (constructors/converters, not formulas);
;; behavior confirmed against fastmath.vector source via REPL exploration, 2026-09-23.

(t/deftest vec2-vec3-vec4-constructors
  (t/is (= (sut/vec2 1.0 2.0) (sut/vec2 [1.0 2.0])))
  (t/is (= (sut/vec2 0.0 0.0) (sut/vec2)))
  (t/is (= (sut/vec3 1.0 2.0 3.0) (sut/vec3 (sut/vec2 1.0 2.0) 3.0)))
  (t/is (= (sut/vec3 1.0 2.0 3.0) (sut/vec3 [1.0 2.0 3.0])))
  (t/is (= (sut/vec3 0.0 0.0 0.0) (sut/vec3)))
  (t/is (= (sut/vec4 1.0 2.0 3.0 4.0) (sut/vec4 (sut/vec3 1.0 2.0 3.0) 4.0)))
  (t/is (= (sut/vec4 1.0 2.0 3.0 4.0) (sut/vec4 (sut/vec2 1.0 2.0) 3.0 4.0)))
  (t/is (= (sut/vec4 1.0 2.0 3.0 4.0) (sut/vec4 [1.0 2.0 3.0 4.0])))
  (t/is (= (sut/vec4 0.0 0.0 0.0 0.0) (sut/vec4))))

(t/deftest make-vector-test
  (t/is (nil? (sut/make-vector 0)))
  (t/is (nil? (sut/make-vector -1)))
  (t/is (== 0.0 (sut/make-vector 1)))
  (t/is (= (sut/vec2 0.0 0.0) (sut/make-vector 2)))
  (t/is (= (sut/vec3 0.0 0.0 0.0) (sut/make-vector 3)))
  (t/is (= (sut/vec4 0.0 0.0 0.0 0.0) (sut/make-vector 4)))
  (t/is (= [0.0 0.0 0.0 0.0 0.0] (vec (sut/make-vector 5))))
  (t/is (= (sut/vec4 1.0 2.0 3.0 4.0) (sut/make-vector 4 [1 2 3 4])))
  (t/is (== 7.0 (sut/make-vector 1 [7])))
  (t/is (= [1.0 2.0 3.0 4.0 5.0] (vec (sut/make-vector 5 [1 2 3 4 5 6])))))

(t/deftest generate-vec-test
  (t/is (= (sut/vec2 5.0 5.0) (sut/generate-vec2 (constantly 5.0))))
  (let [ctr (atom 0)]
    (t/is (= (sut/vec2 1.0 2.0) (sut/generate-vec2 (fn [] (double (swap! ctr inc)))
                                                     (fn [] (double (swap! ctr inc)))))))
  (t/is (= (sut/vec3 5.0 5.0 5.0) (sut/generate-vec3 (constantly 5.0))))
  (t/is (= (sut/vec4 1.0 2.0 3.0 4.0) (sut/generate-vec4 (constantly 1.0) (constantly 2.0)
                                                           (constantly 3.0) (constantly 4.0)))))

(t/deftest array-seq-vec-conversion-test
  (t/is (= (sut/vec2 1.0 2.0) (sut/array->vec2 (double-array [1.0 2.0]))))
  (t/is (= (sut/vec3 1.0 2.0 3.0) (sut/array->vec3 (double-array [1.0 2.0 3.0]))))
  (t/is (= (sut/vec4 1.0 2.0 3.0 4.0) (sut/array->vec4 (double-array [1.0 2.0 3.0 4.0]))))
  (t/is (thrown? ArrayIndexOutOfBoundsException (sut/array->vec3 (double-array [1.0 2.0]))))

  (t/is (= (sut/vec2 1.0 0.0) (sut/seq->vec2 [1.0])))
  (t/is (= (sut/vec2 1.0 2.0) (sut/seq->vec2 [1.0 2.0 3.0])))
  (t/is (= (sut/vec3 0.0 0.0 0.0) (sut/seq->vec3 [])))
  (t/is (= (sut/vec4 1.0 2.0 0.0 0.0) (sut/seq->vec4 [1 2]))))

(t/deftest vec-conversion-helpers-test
  (t/is (= [1.0 2.0] (vec (sut/vec->array (sut/vec2 1.0 2.0)))))
  (t/is (= "[D" (.getName (class (sut/vec->array (sut/vec2 1.0 2.0))))))
  (t/is (= '(1.0 2.0) (sut/vec->seq (sut/vec2 1.0 2.0))))
  (t/is (= '(5.0) (sut/vec->seq 5.0)))
  (t/is (= '(1.0 2.0 3.0) (sut/vec->seq (sut/vec->RealVector [1.0 2.0 3.0]))))
  (t/is (= [1.0 2.0] (sut/vec->vector (sut/vec2 1.0 2.0))))
  (t/is (= [1.0 2.0 3.0] (sut/vec->vector (sut/array-vec [1.0 2.0 3.0]))))
  (t/is (= (sut/vec->RealVector (sut/vec2 1.0 2.0)) (sut/real-vector (sut/vec2 1.0 2.0))))
  (t/is (= org.apache.commons.math3.linear.ArrayRealVector (class (sut/vec->RealVector (sut/vec2 1.0 2.0)))))
  (t/is (= [1.0 2.0] (vec (sut/vec->Vec (sut/vec2 1.0 2.0)))))
  (t/is (= clojure.core.Vec (class (sut/vec->Vec (sut/vec2 1.0 2.0))))))

(t/deftest as-vec-test
  (t/is (= (sut/vec2 9.0 8.0) (sut/as-vec (sut/vec2 1.0 2.0) [9.0 8.0])))
  (t/is (= (sut/vec2 9.0 0.0) (sut/as-vec (sut/vec2 1.0 2.0) [9.0])))
  (t/is (= (sut/vec2 0.0 0.0) (sut/as-vec (sut/vec2 1.0 2.0))))
  (t/is (= (sut/array-vec [9.0 8.0 0.0]) (sut/as-vec (sut/array-vec [1.0 2.0 3.0]) [9.0 8.0])))
  (t/is (= [9.0 8.0 0.0] (sut/as-vec [1.0 2.0 3.0] [9.0 8.0])))
  (t/is (== 9.0 (sut/as-vec 5.0 [9.0 8.0])))
  (t/is (== 0.0 (sut/as-vec 5.0)))
  (t/is (= [9.0 0.0] (vec (sut/as-vec (double-array [1.0 2.0]) [9.0])))))

(t/deftest size-test
  (t/is (== 2 (sut/size (sut/vec2 1.0 2.0))))
  (t/is (== 3 (sut/size (sut/vec3 1.0 2.0 3.0))))
  (t/is (== 4 (sut/size (sut/vec4 1.0 2.0 3.0 4.0))))
  (t/is (== 3 (sut/size (sut/array-vec [1.0 2.0 3.0]))))
  (t/is (== 3 (sut/size [1.0 2.0 3.0])))
  (t/is (== 2 (sut/size (double-array [1.0 2.0]))))
  (t/is (== 1 (sut/size 5.0)))
  (t/is (== 3 (sut/size (sut/vec->RealVector [1.0 2.0 3.0])))))

;; ==== Fastmath Vector Audit — Group 2.2: Shared VectorProto ops ====
;; Reference: structural checks (arithmetic identities on fixture values, cross-checked
;; by hand and via REPL against fastmath.vector source, 2026-09-23); covers the
;; double[], ArrayRealVector, Vec4, Number and true-Seqable (lazy seq) representations
;; not exercised by the original 2.1-era fixtures, plus gap-fill (shift/prod/approx/
;; zero?/near-zero?) for the already-covered representations.

(def da1 (double-array [-1.0 4.0]))
(def da2 (double-array [3.0 2.0]))
(def rv1 (sut/vec->RealVector [-1.0 4.0]))
(def rv2 (sut/vec->RealVector [3.0 2.0]))
(def v4a (sut/vec4 -1.0 4.0 0.0 2.0))
(def v4b (sut/vec4 3.0 2.0 1.0 -1.0))

(t/deftest double-array-vectorproto-test
  (t/is (m/approx-eq 17.0 (sut/magsq da1)))
  (t/is (m/approx-eq (m/sqrt 17.0) (sut/mag da1)))
  (t/is (m/approx-eq 5.0 (sut/dot da1 da2)))
  (t/is (= [2.0 6.0] (seq (sut/add da1 da2))))
  (t/is (= [-4.0 2.0] (seq (sut/sub da1 da2))))
  (t/is (= [1.0 6.0] (seq (sut/shift da1 2.0))))
  (t/is (= [-2.0 8.0] (seq (sut/mult da1 2.0))))
  (t/is (= [-3.0 8.0] (seq (sut/emult da1 da2))))
  (t/is (= [1.0 4.0] (seq (sut/abs da1))))
  (t/is (= [-1.0 0.25] (seq (sut/reciprocal da1))))
  (t/is (== 4.0 (sut/mx da1)))
  (t/is (== -1.0 (sut/mn da1)))
  (t/is (= [3.0 4.0] (seq (sut/emx da1 da2))))
  (t/is (= [-1.0 2.0] (seq (sut/emn da1 da2))))
  (t/is (== 1 (sut/maxdim da1)))
  (t/is (== 0 (sut/mindim da1)))
  (t/is (== 3.0 (sut/sum da1)))
  (t/is (== -4.0 (sut/prod da1)))
  (t/is (= [-1.2 4.6] (seq (sut/approx (double-array [-1.234 4.567]) 1))))
  (t/is (= [0.0 5.0] (seq (sut/fmap da1 inc))))
  (t/is (not (sut/is-zero? da1)))
  (t/is (sut/is-zero? (double-array [0.0 0.0])))
  (t/is (not (sut/zero? da1)))
  (t/is (sut/near-zero? (double-array [0.0000001])))
  (t/is (= [1.0 3.0] (seq (sut/interpolate da1 da2 0.5))))
  (t/is (= [1.0 3.0] (seq (sut/einterpolate da1 da2 (double-array [0.5 0.5])))))
  (t/is (= [0.0 2.0] (seq (sut/econstrain da1 0.0 2.0)))))

(t/deftest array-real-vector-vectorproto-test
  (t/is (m/approx-eq 17.0 (sut/magsq rv1)))
  (t/is (m/approx-eq (m/sqrt 17.0) (sut/mag rv1)))
  (t/is (m/approx-eq 5.0 (sut/dot rv1 rv2)))
  (t/is (= (sut/vec->RealVector [2.0 6.0]) (sut/add rv1 rv2)))
  (t/is (= (sut/vec->RealVector [-4.0 2.0]) (sut/sub rv1 rv2)))
  (t/is (= (sut/vec->RealVector [1.0 6.0]) (sut/shift rv1 2.0)))
  (t/is (= (sut/vec->RealVector [-2.0 8.0]) (sut/mult rv1 2.0)))
  (t/is (= (sut/vec->RealVector [-3.0 8.0]) (sut/emult rv1 rv2)))
  (t/is (= (sut/vec->RealVector [1.0 4.0]) (sut/abs rv1)))
  (t/is (= (sut/vec->RealVector [-1.0 0.25]) (sut/reciprocal rv1)))
  (t/is (== 4.0 (sut/mx rv1)))
  (t/is (== -1.0 (sut/mn rv1)))
  (t/is (= (sut/vec->RealVector [3.0 4.0]) (sut/emx rv1 rv2)))
  (t/is (= (sut/vec->RealVector [-1.0 2.0]) (sut/emn rv1 rv2)))
  (t/is (== 1 (sut/maxdim rv1)))
  (t/is (== 0 (sut/mindim rv1)))
  (t/is (== 3.0 (sut/sum rv1)))
  (t/is (== -4.0 (sut/prod rv1)))
  (t/is (= (sut/vec->RealVector [-1.23 4.57]) (sut/approx (sut/vec->RealVector [-1.234 4.567]) 2)))
  (t/is (= (sut/vec->RealVector [0.0 5.0]) (sut/fmap rv1 inc)))
  (t/is (not (sut/is-zero? rv1)))
  (t/is (sut/is-zero? (sut/vec->RealVector [0.0 0.0])))
  (t/is (not (sut/zero? rv1)))
  (t/is (= (sut/vec->RealVector [1.0 3.0]) (sut/interpolate rv1 rv2 0.5)))
  (t/is (= (sut/vec->RealVector [1.0 3.0]) (sut/einterpolate rv1 rv2 (sut/vec->RealVector [0.5 0.5]))))
  (t/testing "econstrain preserves dimension (regression for the ArrayRealVector concatenating-constructor bug)"
    (let [c (sut/econstrain rv1 0.0 2.0)]
      (t/is (= (sut/vec->RealVector [0.0 2.0]) c))
      (t/is (== 2 (sut/size c))))))

(t/deftest vec4-vectorproto-test
  (t/is (m/approx-eq 21.0 (sut/magsq v4a)))
  (t/is (m/approx-eq (m/sqrt 21.0) (sut/mag v4a)))
  (t/is (m/approx-eq 3.0 (sut/dot v4a v4b)))
  (t/is (= (sut/vec4 2.0 6.0 1.0 1.0) (sut/add v4a v4b)))
  (t/is (= (sut/vec4 -4.0 2.0 -1.0 3.0) (sut/sub v4a v4b)))
  (t/is (= (sut/vec4 1.0 6.0 2.0 4.0) (sut/shift v4a 2.0)))
  (t/is (= (sut/vec4 -2.0 8.0 0.0 4.0) (sut/mult v4a 2.0)))
  (t/is (= (sut/vec4 -3.0 8.0 0.0 -2.0) (sut/emult v4a v4b)))
  (t/is (= (sut/vec4 1.0 4.0 0.0 2.0) (sut/abs v4a)))
  (t/is (= (sut/vec4 -1.0 0.25 ##Inf 0.5) (sut/reciprocal v4a)))
  (t/is (== 4.0 (sut/mx v4a)))
  (t/is (== -1.0 (sut/mn v4a)))
  (t/is (= (sut/vec4 3.0 4.0 1.0 2.0) (sut/emx v4a v4b)))
  (t/is (= (sut/vec4 -1.0 2.0 0.0 -1.0) (sut/emn v4a v4b)))
  (t/is (== 1 (sut/maxdim v4a)))
  (t/is (== 0 (sut/mindim v4a)))
  (t/is (== 5.0 (sut/sum v4a)))
  (t/is (== -0.0 (sut/prod v4a)))
  (t/is (= (sut/vec4 -1.23 4.57 0.0 2.0) (sut/approx (sut/vec4 -1.234 4.567 0.0 2.0) 2)))
  (t/is (= (sut/vec4 0.0 5.0 1.0 3.0) (sut/fmap v4a inc)))
  (t/is (not (sut/is-zero? v4a)))
  (t/is (sut/is-zero? (sut/vec4)))
  (t/is (not (sut/zero? v4a)))
  (t/is (= (sut/vec4 4.0 -1.0 2.0 0.0) (sut/permute v4a [1 0 3 2])))
  (t/is (= (sut/vec4 1.0 3.0 0.5 0.5) (sut/interpolate v4a v4b 0.5)))
  (t/is (= (sut/vec4 1.0 3.0 0.5 0.5) (sut/einterpolate v4a v4b (sut/vec4 0.5 0.5 0.5 0.5))))
  (t/is (= (sut/vec4 0.0 2.0 0.0 2.0) (sut/econstrain v4a 0.0 2.0))))

(t/deftest number-vectorproto-test
  (t/is (m/approx-eq 25.0 (sut/magsq 5.0)))
  (t/is (m/approx-eq 5.0 (sut/mag -5.0)))
  (t/is (m/approx-eq 12.0 (sut/dot 3.0 4.0)))
  (t/is (== 7.0 (sut/add 3.0 4.0)))
  (t/is (== -1.0 (sut/sub 3.0 4.0)))
  (t/is (== 7.0 (sut/shift 3.0 4.0)))
  (t/is (== 12.0 (sut/mult 3.0 4.0)))
  (t/is (== 12.0 (sut/emult 3.0 4.0)))
  (t/is (== 5.0 (sut/abs -5.0)))
  (t/is (== 0.25 (sut/reciprocal 4.0)))
  (t/is (== 5.0 (sut/mx 5.0)))
  (t/is (== 5.0 (sut/mn 5.0)))
  (t/is (== 4.0 (sut/emx 3.0 4.0)))
  (t/is (== 3.0 (sut/emn 3.0 4.0)))
  (t/is (== 0 (sut/maxdim 5.0)))
  (t/is (== 0 (sut/mindim 5.0)))
  (t/is (== 5.0 (sut/sum 5.0)))
  (t/is (== 5.0 (sut/prod 5.0)))
  (t/is (== 1.23 (sut/approx 1.23456 2)))
  (t/is (== 6.0 (sut/fmap 5.0 inc)))
  (t/is (sut/is-zero? 0.0))
  (t/is (not (sut/is-zero? 5.0)))
  (t/is (sut/zero? 0.0))
  (t/is (sut/near-zero? 0.0000001))
  (t/is (== 2.0 (sut/interpolate 1.0 3.0 0.5)))
  (t/is (== 2.0 (sut/econstrain 5.0 0.0 2.0)))
  (t/testing "permute is not implemented for scalars (no notion of element order)"
    (t/is (thrown? IllegalArgumentException (sut/permute 5.0 [0])))))

(t/deftest seqable-lazy-seq-vectorproto-test
  (let [sq1 (map identity [-1.0 4.0])]
    (t/is (not (instance? clojure.lang.IPersistentVector sq1)))
    (t/is (m/approx-eq 17.0 (sut/magsq sq1)))
    (t/is (m/approx-eq (m/sqrt 17.0) (sut/mag sq1)))
    (t/is (= [1.0 6.0] (seq (sut/shift sq1 2.0))))
    (t/is (== -4.0 (sut/prod sq1)))
    (t/is (= [-1.2 4.6] (seq (sut/approx (map identity [-1.234 4.567]) 1))))
    (t/is (not (sut/zero? sq1)))
    (t/is (sut/near-zero? (map identity [0.0000001])))))

(t/deftest gap-fill-shift-prod-approx-zero-test
  (t/is (= (sut/array-vec [1.0 6.0]) (sut/shift av-in1 2.0)))
  (t/is (== -4.0 (sut/prod av-in1)))
  (t/is (= av-in1 (sut/approx av-in1 1)))
  (t/is (not (sut/zero? av-in1)))
  (t/is (sut/near-zero? (sut/array-vec [0.0000001 0.0])))

  (t/is (= (sut/vec2 1.0 6.0) (sut/shift v2-in1 2.0)))
  (t/is (== -4.0 (sut/prod v2-in1)))
  (t/is (= v2-in1 (sut/approx v2-in1 1)))
  (t/is (not (sut/zero? v2-in1)))
  (t/is (sut/near-zero? (sut/vec2 0.0000001 0.0)))

  (t/is (= (sut/vec3 1.0 6.0 2.0) (sut/shift v3-in1 2.0)))
  (t/is (== -0.0 (sut/prod v3-in1)))
  (t/is (= v3-in1 (sut/approx v3-in1 1)))
  (t/is (not (sut/zero? v3-in1)))
  (t/is (sut/near-zero? (sut/vec3 0.0000001 0.0 0.0))))

(t/deftest heading-semantics-test
  (t/testing "Vec2: signed, full-circle atan2"
    (t/is (m/approx-eq 1.8157749899217608 (sut/heading (sut/vec2 -1.0 4.0))))
    (t/is (m/approx-eq -1.8157749899217608 (sut/heading (sut/vec2 -1.0 -4.0)))))
  (t/testing "Vec3/n-dim: unsigned angle-from-primary-axis, degenerate for dim >= 3"
    (t/is (m/approx-eq 1.8157749899217608 (sut/heading (sut/vec3 -1.0 4.0 0.0))))
    (t/is (= (sut/heading (sut/vec3 -1.0 4.0 0.0)) (sut/heading (sut/vec3 -1.0 -4.0 0.0))))
    (t/is (m/approx-eq 0.0 (sut/heading [1.0 0.0 0.0 0.0])))
    (t/is (= (sut/heading [-1 4 0]) (sut/heading [-1 -4 0])) "persistent vector")
    (t/is (= (sut/heading (double-array [-1 4 0])) (sut/heading (double-array [-1 -4 0]))) "double array"))
  (t/testing "any 2d representation: signed atan2 as Vec2"
    (doseq [[x y] [[0.0 -1.0] [1.0 -1.0] [-1.0 4.0] [-1.0 -4.0] [-1.0 0.0] [-0.0 0.0] [0.0 0.0] [0.0 1.0]]
            :let [expected (sut/heading (sut/vec2 x y))]]
      (t/is (= expected (sut/heading [x y])) (str "vector " [x y]))
      (t/is (= expected (sut/heading (list x y))) (str "list " [x y]))
      (t/is (= expected (sut/heading (map identity [x y]))) (str "lazy sequence " [x y]))
      (t/is (= expected (sut/heading (double-array [x y]))) (str "double array " [x y]))
      (t/is (= expected (sut/heading (org.apache.commons.math3.linear.ArrayRealVector. (double-array [x y])))) (str "RealVector " [x y])))
    (t/is (m/approx-eq (- m/HALF_PI) (sut/heading [0 -1])) "integers")
    (t/is (m/approx-eq (- m/QUARTER_PI) (sut/heading [1/2 -1/2])) "ratios")
    (t/is (m/approx-eq m/PI (sut/relative-angle-between [1 0] [-1 0])))
    (t/is (= (sut/relative-angle-between (sut/vec2 1 2) (sut/vec2 3 -4))
             (sut/relative-angle-between [1 2] [3 -4])) "relative angle as Vec2"))
  (t/testing "one element: angle to the axis"
    (t/is (= 0.0 (sut/heading [2.0])))
    (t/is (m/approx-eq m/PI (sut/heading [-2.0])))))

;; ==== Fastmath Vector Audit — Group 2.3: Type-exclusive geometric ops ====
;; Reference: structural/identity checks (orthogonality via dot products, rotate/axis-rotate
;; agreement, to-polar/from-polar round-trip and known-pole values), confirmed via REPL
;; against fastmath.vector source, 2026-09-23. Vec4 implements none of cross/rotate/
;; axis-rotate/perpendicular/transform/to-polar/from-polar/base-from (confirmed by source
;; inspection and editor diagnostics) — out of scope for this group (WONT, not applicable).

(t/deftest base-from-test
  (t/is (= [v2-in1 (sut/perpendicular v2-in1)] (sut/base-from v2-in1)))
  (let [[a b c] (sut/base-from v3-in1)]
    (t/is (= v3-in1 a))
    (t/is (sut/delta-eq (sut/vec3 0.0 0.0 -1.0) b))
    (t/is (m/approx-eq 1.0 (sut/mag b)))
    (t/is (sut/delta-eq (sut/cross v3-in1 b) c))
    (t/is (m/approx-eq 0.0 (sut/dot a b)))
    (t/is (m/approx-eq 0.0 (sut/dot a c)))
    (t/is (m/approx-eq 0.0 (sut/dot b c)))))

(t/deftest axis-rotate-test
  (t/is (sut/delta-eq (sut/rotate v3-in1 0.0 0.0 m/HALF_PI)
                      (sut/axis-rotate v3-in1 m/HALF_PI (sut/vec3 0.0 0.0 1.0))))
  (let [pivot (sut/vec3 1.0 1.0 0.0)]
    (t/is (sut/delta-eq (sut/add (sut/axis-rotate (sut/sub v3-in1 pivot) m/HALF_PI (sut/vec3 0.0 0.0 1.0)) pivot)
                        (sut/axis-rotate v3-in1 m/HALF_PI (sut/vec3 0.0 0.0 1.0) pivot)))))

(t/deftest vec3-polar-test
  (t/is (sut/delta-eq v3-in1 (sut/from-polar (sut/to-polar v3-in1))))
  (t/is (sut/delta-eq (sut/vec3 1.0 0.0 0.0) (sut/to-polar (sut/vec3 0.0 0.0 1.0))))
  (t/is (sut/delta-eq (sut/vec3 1.0 m/PI 0.0) (sut/to-polar (sut/vec3 0.0 0.0 -1.0))))
  (t/is (sut/delta-eq (sut/vec3 1.0 m/HALF_PI 0.0) (sut/to-polar (sut/vec3 1.0 0.0 0.0)))))

;; ==== Fastmath Vector Audit — Group 2.4: Distance & similarity ====
;; Reference: hand-computed formulas, cross-checked via REPL against the running source,
;; 2026-09-23. `dist`/`dist-sq`/`dist-abs`/`dist-cheb`/`dist-discrete`(2-arity)/`dist-emd`/
;; `dist-canberra`/`dist-ang` already had single-case coverage in `global-fns-test`; this
;; block adds `sim-cos`, the `distance` dispatch table (all 11 `distances` keys), the
;; `dist-discrete` 3-arity (eps tolerance), and an n>2-dimensional `dist-cheb` case
;; (its docstring incorrectly claimed "2d vectors only" — fixed).

(def v3c (sut/vec3 -1.0 4.0 2.0))
(def v3d (sut/vec3 3.0 2.0 -5.0))

(t/deftest sim-cos-test
  (t/is (m/approx-eq (/ (sut/dot v2-in1 v2-in2) (* (sut/mag v2-in1) (sut/mag v2-in2)))
                     (sut/sim-cos v2-in1 v2-in2))))

(t/deftest dist-cheb-ndim-test
  (t/is (m/approx-eq 7.0 (sut/dist-cheb v3c v3d))))

(t/deftest dist-discrete-eps-test
  (t/is (== 1.0 (sut/dist-discrete (sut/vec2 1.0 2.0) (sut/vec2 1.05 2.2) 0.1)))
  (t/is (== 2.0 (sut/dist-discrete (sut/vec2 1.0 2.0) (sut/vec2 1.05 2.2)))))

(t/deftest dist-canberra-zero-handling-test
  (t/testing "matching-zero elements contribute 0, not NaN"
    (t/is (m/approx-eq 0.5 (sut/dist-canberra (sut/vec2 0.0 3.0) (sut/vec2 0.0 1.0))))))

(t/deftest distance-dispatch-test
  (t/is (== (sut/distance v2-in1 v2-in2) (sut/distance :euclidean v2-in1 v2-in2)))
  (t/is (m/approx-eq (sut/dist v2-in1 v2-in2) (sut/distance :euclidean v2-in1 v2-in2)))
  (t/is (m/approx-eq (sut/dist v2-in1 v2-in2) (sut/distance :euclide v2-in1 v2-in2)))
  (t/is (m/approx-eq (sut/dist-sq v2-in1 v2-in2) (sut/distance :euclid-sq v2-in1 v2-in2)))
  (t/is (m/approx-eq (sut/dist-sq v2-in1 v2-in2) (sut/distance :euclidean-sq v2-in1 v2-in2)))
  (t/is (m/approx-eq (sut/dist-abs v2-in1 v2-in2) (sut/distance :abs v2-in1 v2-in2)))
  (t/is (m/approx-eq (sut/dist-cheb v2-in1 v2-in2) (sut/distance :cheb v2-in1 v2-in2)))
  (t/is (m/approx-eq (sut/dist-cheb v2-in1 v2-in2) (sut/distance :chebyshev v2-in1 v2-in2)))
  (t/is (m/approx-eq (sut/dist-canberra v2-in1 v2-in2) (sut/distance :canberra v2-in1 v2-in2)))
  (t/is (m/approx-eq (sut/dist-emd v2-in1 v2-in2) (sut/distance :emd v2-in1 v2-in2)))
  (t/is (m/approx-eq (sut/dist-ang v2-in1 v2-in2) (sut/distance :angular v2-in1 v2-in2)))
  (t/is (m/approx-eq (sut/dist-discrete v2-in1 v2-in2) (sut/distance :discrete v2-in1 v2-in2)))
  (t/is (== 11 (count sut/distances))))

;; ==== Fastmath Vector Audit — Group 2.5: Normalization & magnitude-limiting ====
;; Reference: structural checks (resulting norm under each metric; zero-vector and
;; boundary behavior), confirmed via REPL against fastmath.vector source, 2026-09-23.
;; Finding: normalize-L2sq does NOT produce a unit-L2-norm vector (mag 1/mag(v) instead
;; of 1.0), unlike its normalize/-L1/-LInf siblings — a naming/semantics gap, documented
;; below and in the docstring rather than changed (structurally correct per its own
;; "divide by squared L2 norm" definition, e.g. useful in reflection formulas).

(def zero-v2 (sut/vec2 0.0 0.0))

(t/deftest normalize-family-test
  (t/is (m/approx-eq 1.0 (sut/mag (sut/normalize v2-in1))))
  (t/is (sut/delta-eq (sut/normalize v2-in1) (sut/normalize-L2 v2-in1)))
  (t/is (m/approx-eq (/ 1.0 (sut/mag v2-in1)) (sut/mag (sut/normalize-L2sq v2-in1))))
  (t/is (m/approx-eq 1.0 (sut/sum (sut/abs (sut/normalize-L1 v2-in1)))))
  (t/is (m/approx-eq 1.0 (sut/mx (sut/abs (sut/normalize-LInf v2-in1)))))
  (t/testing "zero vector: returns a zero vector of the same type, not NaN/exception"
    (t/is (= zero-v2 (sut/normalize zero-v2)))
    (t/is (= zero-v2 (sut/normalize-L2 zero-v2)))
    (t/is (= zero-v2 (sut/normalize-L2sq zero-v2)))
    (t/is (= zero-v2 (sut/normalize-L1 zero-v2)))
    (t/is (= zero-v2 (sut/normalize-LInf zero-v2)))))

(t/deftest mag-range-test
  ;; the plain sqrt of the sum of squares overflowed above 1e154 and underflowed below 1e-154 (audit of complex/quaternion, CX-10)
  (t/testing "no overflow"
    (t/is (= 1.414213562373095E200 (sut/mag (sut/vec2 1.0e200 1.0e200))))
    (t/is (= 1.7320508075688772E200 (sut/mag (sut/vec3 1.0e200 1.0e200 1.0e200))))
    (t/is (= 2.0e200 (sut/mag (sut/vec4 1.0e200 1.0e200 1.0e200 1.0e200))))
    (t/is (= 3.0e300 (sut/mag (sut/vec2 -1.8e300 2.4e300)))))
  (t/testing "no underflow"
    (t/is (= 1.414213562373095E-200 (sut/mag (sut/vec2 1.0e-200 1.0e-200))))
    (t/is (= 1.7320508075688772E-200 (sut/mag (sut/vec3 1.0e-200 1.0e-200 1.0e-200))))
    (t/is (= 2.0e-200 (sut/mag (sut/vec4 1.0e-200 1.0e-200 1.0e-200 1.0e-200)))))
  (t/testing "normalize"
    (t/is (sut/delta-eq (sut/vec2 0.7071067811865475 0.7071067811865475) (sut/normalize (sut/vec2 1.0e200 1.0e200)) 1.0e-15))
    (t/is (sut/delta-eq (sut/vec2 0.7071067811865475 0.7071067811865475) (sut/normalize (sut/vec2 1.0e-200 1.0e-200)) 1.0e-15))
    (t/is (sut/delta-eq (sut/vec3 0.5773502691896258 0.5773502691896258 0.5773502691896258) (sut/normalize (sut/vec3 1.0e300 1.0e300 1.0e300)) 1.0e-15)))
  (t/testing "special values"
    (t/is (= 0.0 (sut/mag (sut/vec2 0.0 0.0))))
    (t/is (= 0.0 (sut/mag (sut/vec4 -0.0 0.0 0.0 0.0))))
    (t/is (= ##Inf (sut/mag (sut/vec2 ##Inf ##NaN))))
    (t/is (= ##Inf (sut/mag (sut/vec3 ##-Inf 1.0 2.0))))
    (t/is (m/nan? (sut/mag (sut/vec4 ##NaN 1.0 2.0 3.0))))
    (t/is (= 5.0 (sut/mag (sut/vec2 3.0 4.0))) "the unchanged path in the normal range")
    (t/is (= (m/sqrt 14.0) (sut/mag (sut/vec3 1.0 2.0 3.0))))
    (t/is (= (m/sqrt 30.0) (sut/mag (sut/vec4 1.0 2.0 3.0 4.0))))))

(t/deftest normalize-longer-than-max-test
  ;; the length is not representable (it overflows to Infinity), the direction is (RV-17)
  (t/testing "finite elements"
    (t/is (sut/delta-eq (sut/vec2 0.7071067811865475 0.7071067811865475) (sut/normalize (sut/vec2 1.7e308 1.7e308)) 1.0e-15))
    (t/is (sut/delta-eq (sut/vec2 -0.7071067811865475 0.7071067811865475) (sut/normalize (sut/vec2 -1.7e308 1.7e308)) 1.0e-15))
    (t/is (sut/delta-eq (sut/vec3 0.5773502691896258 0.5773502691896258 0.5773502691896258) (sut/normalize (sut/vec3 1.7e308 1.7e308 1.7e308)) 1.0e-15))
    (t/is (sut/delta-eq (sut/vec4 0.5 -0.5 0.5 0.5) (sut/normalize (sut/vec4 1.7e308 -1.7e308 1.7e308 1.7e308)) 1.0e-15))
    (t/is (sut/delta-eq (sut/vec2 1.0 5.58659217877095e-9) (sut/normalize (sut/vec2 1.79e308 1.0e300)) 1.0e-15) "one dominant element")
    (t/is (m/approx-eq 1.0 (sut/mag (sut/normalize (sut/vec3 1.7e308 1.0e308 -1.7e308))))))
  (t/testing "the length is representable: as before"
    (t/is (sut/delta-eq (sut/vec2 0.6 0.8) (sut/normalize (sut/vec2 3.0 4.0)) 1.0e-15))
    (t/is (= 1.0 (sut/mag (sut/normalize (sut/vec2 1.7e308 0.0))))))
  (t/testing "an infinite or NaN element: no finite direction"
    (t/is (some #(or (m/nan? %) (m/inf? %)) (seq (sut/normalize (sut/vec2 ##Inf 1.0)))))
    (t/is (some #(or (m/nan? %) (m/inf? %)) (seq (sut/normalize (sut/vec2 ##NaN 1.0)))))
    (t/is (= (sut/vec2 0.0 0.0) (sut/normalize (sut/vec2 0.0 0.0))))))

(t/deftest perpendicular-range-test
  ;; the cross product overflowed (and underflowed) before it was normalized (BR-14)
  (t/testing "long vectors"
    (t/is (sut/delta-eq (sut/vec3 0.5773502691896258 -0.5773502691896258 0.5773502691896258)
                        (sut/perpendicular (sut/vec3 1.7e308 1.7e308 0.0) (sut/vec3 0.0 1.7e308 1.7e308)) 1.0e-15))
    (t/is (sut/delta-eq (sut/vec3 0.0 0.0 1.0) (sut/perpendicular (sut/vec3 1.0e200 0.0 0.0) (sut/vec3 0.0 1.0e200 0.0)) 1.0e-15)))
  (t/testing "short vectors"
    (t/is (sut/delta-eq (sut/vec3 0.0 0.0 1.0) (sut/perpendicular (sut/vec3 1.0e-200 0.0 0.0) (sut/vec3 0.0 1.0e-200 0.0)) 1.0e-15) "was the zero vector")
    (t/is (sut/delta-eq (sut/vec3 0.0 0.0 -1.0) (sut/perpendicular (sut/vec3 0.0 3.0e-300 0.0) (sut/vec3 5.0e-300 0.0 0.0)) 1.0e-15)))
  (t/testing "mixed sizes"
    (t/is (sut/delta-eq (sut/vec3 0.0 0.0 1.0) (sut/perpendicular (sut/vec3 1.0e200 0.0 0.0) (sut/vec3 0.0 1.0e-200 0.0)) 1.0e-15)))
  (t/testing "the common range: as before"
    (t/is (sut/delta-eq (sut/vec3 0.0 0.0 1.0) (sut/perpendicular (sut/vec3 1.0 0.0 0.0) (sut/vec3 0.0 2.0 0.0)) 1.0e-15))
    (t/is (= (sut/normalize (sut/cross (sut/vec3 1.0 2.0 3.0) (sut/vec3 -2.0 0.5 4.0)))
             (sut/perpendicular (sut/vec3 1.0 2.0 3.0) (sut/vec3 -2.0 0.5 4.0)))))
  (t/testing "parallel vectors: no direction, a zero vector"
    (t/is (= (sut/vec3 0.0 0.0 0.0) (sut/perpendicular (sut/vec3 1.0 2.0 3.0) (sut/vec3 2.0 4.0 6.0))))
    (t/is (= (sut/vec3 0.0 0.0 0.0) (sut/perpendicular (sut/vec3 1.0e200 0.0 0.0) (sut/vec3 2.0e200 0.0 0.0)))))
  (t/testing "an infinite element: no finite direction"
    (t/is (some #(or (m/nan? %) (m/inf? %)) (seq (sut/perpendicular (sut/vec3 ##Inf 1.0 0.0) (sut/vec3 0.0 1.0 0.0)))))))

(t/deftest set-mag-test
  (t/is (sut/delta-eq (sut/vec2 -0.48507125007266594 1.9402850002906638) (sut/set-mag v2-in1 2.0)))
  (t/is (m/approx-eq 2.0 (sut/mag (sut/set-mag v2-in1 2.0))))
  (t/testing "negative length flips direction; reported magnitude is still non-negative"
    (t/is (sut/delta-eq (sut/mult (sut/normalize v2-in1) -2.0) (sut/set-mag v2-in1 -2.0)))
    (t/is (m/approx-eq 2.0 (sut/mag (sut/set-mag v2-in1 -2.0))))))

(t/deftest limit-test
  (let [v (sut/vec2 3.0 4.0)] ;; mag 5.0
    (t/testing "under limit: unchanged (identical)"
      (t/is (identical? v (sut/limit v 10.0))))
    (t/testing "exactly at limit: unchanged (identical), not a recomputed equal copy"
      (t/is (identical? v (sut/limit v 5.0))))
    (t/testing "over limit: scaled down to the given length"
      (t/is (m/approx-eq 3.0 (sut/mag (sut/limit v 3.0))))
      (t/is (sut/delta-eq (sut/vec2 1.8 2.4) (sut/limit v 3.0))))))

;; ==== Fastmath Vector Audit — Group 2.6: Angle/alignment ====
;; Reference: hand-computed formulas (acos(dot/(|v1||v2|)) for angle-between; mult(v2,
;; dot(v1,v2)/magsq(v2)) for project; dot(a,(cross b c)) for triple-product), confirmed
;; via REPL against the running source, 2026-09-23. Note: the pre-existing test asserting
;; `angle-between v1 v2 == -(relative-angle-between v1 v2)` is a coincidental identity for
;; that specific fixture pair (holds only when v2's heading trails v1's within a half-turn),
;; not a general mathematical law — angle-between is independently hand-verified below.

(t/deftest angle-between-test
  (t/is (m/approx-eq (m/acos (/ (sut/dot v2-in1 v2-in2) (* (sut/mag v2-in1) (sut/mag v2-in2))))
                     (sut/angle-between v2-in1 v2-in2)))
  (t/is (m/approx-eq 0.0 (sut/angle-between v2-in1 v2-in1)))
  (t/is (m/approx-eq m/PI (sut/angle-between v2-in1 (sut/mult v2-in1 -1.0))))
  (t/testing "zero vector: defined as 0, not NaN/exception"
    (t/is (m/approx-eq 0.0 (sut/angle-between v2-in1 (sut/vec2 0.0 0.0))))))

(t/deftest faceforward-flip-test
  (t/testing "dot(n,v) negative: n is flipped"
    (t/is (= (sut/sub v2-in1) (sut/faceforward v2-in1 (sut/mult v2-in1 -1.0))))))

(t/deftest project-test
  (t/is (sut/delta-eq (sut/mult v2-in2 (/ (sut/dot v2-in1 v2-in2) (sut/magsq v2-in2)))
                      (sut/project v2-in1 v2-in2)))
  (t/testing "result is parallel to the vector projected onto (2d cross product is 0)"
    (t/is (m/approx-eq 0.0 (sut/cross (sut/project v2-in1 v2-in2) v2-in2)))))

(t/deftest triple-product-test
  (let [x (sut/vec3 1.0 0.0 0.0) y (sut/vec3 0.0 1.0 0.0) z (sut/vec3 0.0 0.0 1.0)]
    (t/is (m/approx-eq 1.0 (sut/triple-product x y z)))
    (t/testing "antisymmetric under swapping two arguments"
      (t/is (m/approx-eq -1.0 (sut/triple-product y x z)))))
  (t/is (m/approx-eq (sut/dot v3-in1 (sut/cross v3-in2 (sut/vec3 0.0 1.0 1.0)))
                     (sut/triple-product v3-in1 v3-in2 (sut/vec3 0.0 1.0 1.0)))))

;; ==== Fastmath Vector Audit — Group 2.7: Aggregate/statistical helpers ====
;; Reference: hand-computed formulas, confirmed via REPL against the running source,
;; 2026-09-23. `average-vectors`' 1-arity was already tested (single case); its 2-arity
;; (explicit init) is cross-checked here against direct add/div, confirming no off-by-one
;; in the denominator (init + N additional vectors -> divide by N+1).

(def v2e (sut/vec2 0.0 -6.0))

(t/deftest average-test
  (t/is (m/approx-eq 1.5 (sut/average v2-in1)))
  (t/is (m/approx-eq 2.75 (sut/average v2-in1 (sut/vec2 1.0 3.0)))))

(t/deftest average-vectors-explicit-init-test
  (t/is (sut/delta-eq (sut/div (sut/add (sut/add v2-in1 v2-in2) v2e) 3.0)
                      (sut/average-vectors v2-in1 [v2-in2 v2e])))
  (t/is (= (sut/average-vectors [v2-in1 v2-in2 v2e])
           (sut/average-vectors v2-in1 [v2-in2 v2e]))))

(t/deftest zero-nonzero-count-test
  (let [v (sut/vec3 0.0 4.0 0.0)]
    (t/is (== 2 (sut/zero-count v)))
    (t/is (== 1 (sut/nonzero-count v)))))

(t/deftest clamp-test
  (t/is (= (sut/vec2 0.0 2.0) (sut/clamp (sut/vec2 -3.0 5.0) 0.0 2.0)))
  (t/testing "1-arity: default range [0.0, Double/MAX_VALUE] (clips negatives to 0)"
    (t/is (= (sut/vec2 0.0 5.0) (sut/clamp (sut/vec2 -3.0 5.0))))))

(t/deftest differences-test
  (t/is (= [2.0 3.0 4.0] (seq (sut/differences [1.0 3.0 6.0 10.0]))))
  (t/testing "2-arity: diffs > 1 applies the operation repeatedly"
    (t/is (= [1.0 1.0] (seq (sut/differences [1.0 3.0 6.0 10.0] 2)))))
  (t/testing "3-arity: lag controls the spacing between differenced elements"
    (t/is (= [5.0 7.0] (seq (sut/differences [1.0 3.0 6.0 10.0] 1 2)))))
  (t/testing "diffs = 0: returns the input unchanged"
    (t/is (= [1.0 2.0 4.0 7.0 11.0] (seq (sut/differences [1.0 2.0 4.0 7.0 11.0] 0))))))

;; ==== Fastmath Vector Audit — Group 2.8: Elementwise math wrappers ====
;; Reference: the underlying scalar functions (fastmath.core) and `fmap` (fastmath.vector,
;; Group 2.2) are both already independently audited/verified elsewhere. What this group
;; specifically verifies is that each `primitive-ops`-generated wrapper is wired to the
;; CORRECT underlying scalar function (a plausible bug shape given ~58 near-identical
;; generated defns: a copy-paste/symbol-list error would silently produce a working
;; function computing the wrong thing). Data-driven: for each [vector-fn core-fn x] triple,
;; asserts (vector-fn [x, 0.7x]) == [core-fn(x), core-fn(0.7x)]; `x` chosen within the
;; mathematical domain of each `core-fn` (confirmed via REPL, 2026-09-23).

(def elementwise-fn-cases
  [[sut/sin m/sin 0.5] [sut/cos m/cos 0.5] [sut/tan m/tan 0.5]
   [sut/asin m/asin 0.5] [sut/acos m/acos 0.5] [sut/atan m/atan 0.5]
   [sut/sinh m/sinh 0.5] [sut/cosh m/cosh 0.5] [sut/tanh m/tanh 0.5]
   [sut/asinh m/asinh 0.5] [sut/acosh m/acosh 1.5] [sut/atanh m/atanh 0.5]
   [sut/cot m/cot 0.5] [sut/sec m/sec 0.5] [sut/csc m/csc 0.5]
   [sut/acot m/acot 0.5] [sut/asec m/asec 1.5] [sut/acsc m/acsc 1.5]
   [sut/coth m/coth 0.5] [sut/sech m/sech 0.5] [sut/csch m/csch 0.5]
   [sut/acoth m/acoth 1.5] [sut/asech m/asech 0.5] [sut/acsch m/acsch 0.5]
   [sut/sq m/sq 0.5] [sut/cb m/cb 0.5] [sut/safe-sqrt m/safe-sqrt -0.5]
   [sut/sqrt m/sqrt 0.5] [sut/cbrt m/cbrt 0.5] [sut/exp m/exp 0.5]
   [sut/log m/log 0.5] [sut/log10 m/log10 0.5] [sut/log2 m/log2 0.5]
   [sut/ln m/ln 0.5] [sut/log1p m/log1p 0.5] [sut/expm1 m/expm1 0.5]
   [sut/log1pexp m/log1pexp 0.5] [sut/log1mexp m/log1mexp -0.5] [sut/log1psq m/log1psq 0.5]
   [sut/log1pmx m/log1pmx 0.5] [sut/logmxp1 m/logmxp1 0.5] [sut/logexpm1 m/logexpm1 0.5]
   [sut/pow10 m/pow10 0.5]
   [sut/radians m/radians 0.5] [sut/degrees m/degrees 0.5] [sut/sinc m/sinc 0.5]
   [sut/sigmoid m/sigmoid 0.5] [sut/logit m/logit 0.5] [sut/xlogx m/xlogx 0.5]
   [sut/floor m/floor 0.5] [sut/ceil m/ceil 0.5] [sut/round m/round 0.5]
   [sut/rint m/rint 0.5] [sut/trunc m/trunc 0.5] [sut/frac m/frac 0.5]
   [sut/sfrac m/sfrac 0.5] [sut/signum m/signum 0.5] [sut/sgn m/sgn 0.5]])

(t/deftest elementwise-primitive-ops-test
  (t/is (== 58 (count elementwise-fn-cases)))
  (doseq [[vfn cfn ^double x] elementwise-fn-cases]
    (let [y (* 0.7 x)
          expected (sut/vec2 (double (cfn x)) (double (cfn y)))
          actual (vfn (sut/vec2 x y))]
      (t/is (sut/delta-eq expected actual) (str "mismatch for " vfn)))))

(t/deftest pow-test
  (t/is (= (sut/vec2 (m/pow 2.0 3.0) (m/pow 3.0 3.0)) (sut/pow (sut/vec2 2.0 3.0) 3.0))))

;; ==== Fastmath Vector Audit — Group 2.9: Softmax family ====
;; Reference: cross-checked identities (softmax sums to 1 and matches the naive
;; exp(vi)/sum(exp) formula for safe-magnitude inputs; logsoftmax == log(softmax);
;; logsumexp == log(sum(exp(v))); logmeanexp == logsumexp - log(size(v))), confirmed
;; via REPL against the running source, 2026-09-23.

(def v3s (sut/vec3 1.0 2.0 3.0))

(t/deftest softmax-test
  (t/is (m/approx-eq 1.0 (sut/sum (sut/softmax v3s))))
  (t/is (sut/delta-eq (sut/fmap v3s (fn [^double x] (m// (m/exp x) (sut/sum (sut/fmap v3s m/exp)))))
                      (sut/softmax v3s)))
  (t/testing "temperature: low t sharpens toward one-hot, high t softens toward uniform"
    (t/is (m/> (sut/mx (sut/softmax v3s 0.1)) 0.99))
    (t/is (m/< (m/- (sut/mx (sut/softmax v3s 10.0)) (sut/mn (sut/softmax v3s 10.0))) 0.1))))

(t/deftest logsoftmax-test
  (t/is (sut/delta-eq (sut/fmap (sut/softmax v3s) m/log) (sut/logsoftmax v3s)))
  (t/is (sut/delta-eq (sut/fmap (sut/softmax v3s 2.0) m/log) (sut/logsoftmax v3s 2.0))))

(t/deftest logsumexp-test
  (t/is (m/approx-eq (m/log (sut/sum (sut/fmap v3s m/exp))) (sut/logsumexp v3s))))

(t/deftest logmeanexp-test
  (t/is (m/approx-eq (m/- (sut/logsumexp v3s) (m/log (sut/size v3s))) (sut/logmeanexp v3s))))

;; Infinite elements (upstream group 1, N8): the shift by an infinite maximum gave Inf - Inf. The limits exist for
;; logsumexp and logmeanexp, and for softmax only with exactly one element at the maximum (one-hot, or [1] for a
;; single element); Julia LogExpFunctions returns NaN for every softmax with an infinite element.

(defn- as-types
  "The elements `xs` as a double array, a Clojure vector and, for 2-4 elements, a VecN."
  [xs]
  (cond-> [(double-array xs) (vec xs)]
    (<= 2 (count xs) 4) (conj (apply (case (count xs) 2 sut/vec2 3 sut/vec3 4 sut/vec4) xs))))

(defn- same-elements?
  [expected actual]
  (and (= (count expected) (count (seq actual)))
       (every? true? (map (fn [^double e ^double a] (or (m/== e a) (and (m/nan? e) (m/nan? a)))) expected (seq actual)))))

(t/deftest softmax-family-infinities-test
  (t/testing "logsumexp and logmeanexp"
    (doseq [[xs expected] [[[##-Inf] ##-Inf] [[##-Inf ##-Inf] ##-Inf] [[##Inf] ##Inf] [[##Inf 1.0] ##Inf]
                           [[1.0 ##Inf ##Inf] ##Inf] [[##Inf ##-Inf] ##Inf] [[##-Inf 1.0] 1.0]]
            v (as-types xs)]
      (t/is (m/== expected (sut/logsumexp v)) (str "logsumexp " xs " " (type v)))
      (when (m/inf? expected)
        (t/is (m/== expected (sut/logmeanexp v)) (str "logmeanexp " xs " " (type v)))))
    (doseq [xs [[##NaN ##Inf] [##Inf ##NaN] [##NaN ##-Inf] [##-Inf ##NaN]]
            v (as-types xs)]
      (t/is (m/nan? (sut/logsumexp v)) (str "logsumexp " xs " " (type v)))
      (t/is (m/nan? (sut/logmeanexp v)) (str "logmeanexp " xs " " (type v)))))
  (t/testing "empty input of any type"
    (doseq [v [(double-array 0) [] '() (map identity [])]]
      (t/is (m/== ##-Inf (sut/logsumexp v)) (str (type v)))
      (t/is (m/nan? (sut/logmeanexp v)) (str (type v)))
      (doseq [f [sut/softmax #(sut/softmax % 2.0) sut/logsoftmax #(sut/logsoftmax % 2.0)]]
        (t/is (empty? (seq (f v))) (str (type v))))))
  (t/testing "softmax and logsoftmax, both arities"
    (doseq [[xs sm lsm] [[[##Inf] [1.0] [0.0]]
                         [[##-Inf] [1.0] [0.0]]
                         [[##Inf 1.0] [1.0 0.0] [0.0 ##-Inf]]
                         [[1.0 ##Inf ##-Inf] [0.0 1.0 0.0] [##-Inf 0.0 ##-Inf]]
                         [[##Inf ##-Inf] [1.0 0.0] [0.0 ##-Inf]]
                         [[##Inf ##Inf] [##NaN ##NaN] [##NaN ##NaN]]
                         [[##-Inf ##-Inf] [##NaN ##NaN] [##NaN ##NaN]]
                         [[##NaN ##Inf] [##NaN ##NaN] [##NaN ##NaN]]
                         [[##-Inf ##NaN] [##NaN ##NaN] [##NaN ##NaN]]]
            v (as-types xs)]
      (t/is (same-elements? sm (sut/softmax v)) (str "softmax " xs " " (type v)))
      (t/is (same-elements? sm (sut/softmax v 2.0)) (str "softmax t " xs " " (type v)))
      (t/is (same-elements? lsm (sut/logsoftmax v)) (str "logsoftmax " xs " " (type v)))
      (t/is (same-elements? lsm (sut/logsoftmax v 2.0)) (str "logsoftmax t " xs " " (type v)))))
  (t/testing "sequences, Vec4 and temperatures"
    (doseq [v ['(##Inf 1.0) (map identity [##Inf 1.0])]]
      (t/is (m/== ##Inf (sut/logsumexp v)))
      (t/is (same-elements? [1.0 0.0] (sut/softmax v)))
      (t/is (same-elements? [0.0 ##-Inf] (sut/logsoftmax v 0.5))))
    (t/is (same-elements? [0.0 1.0 0.0 0.0] (sut/softmax (sut/vec4 1.0 ##Inf 2.0 3.0))))
    (t/is (instance? fastmath.vector.Vec4 (sut/softmax (sut/vec4 1.0 ##Inf 2.0 3.0))))
    (t/is (same-elements? [##NaN ##NaN ##NaN ##NaN] (sut/softmax (sut/vec4 ##Inf ##Inf 2.0 3.0))))
    (t/is (m/nan? (sut/logsumexp (sut/vec2 ##NaN ##Inf))))
    (t/is (same-elements? [1.0 0.0] (sut/softmax [##Inf 1.0] ##Inf)))
    (t/is (same-elements? [0.0 ##-Inf] (sut/logsoftmax [1.0e308 -1.0e308]))))
  (t/testing "finite input keeps the shifted computation"
    (t/is (same-elements? [1.0 0.0] (sut/softmax (sut/vec2 800.0 1.0))))
    (t/is (m/== -799.6867383124818 (sut/logsumexp (double-array [-800.0 -801.0]))))))

;; ==== Fastmath Vector Audit — Group 2.10: Orthogonal polynomials ====
;; Reference: R `poly(1:5, degree=4)` (base R's discrete orthogonal polynomial basis via
;; the same three-term-recurrence construction), 2026-09-23:
;;   Rscript -e 'options(digits=10); print(poly(1:5, degree=4))'
;; Orthonormal-polynomials output matches R's poly() columns exactly, including sign.

(def op-xs [1.0 2.0 3.0 4.0 5.0])

(t/deftest orthogonal-polynomials-test
  (let [op (sut/orthogonal-polynomials op-xs)]
    (t/is (== 4 (count op))) ;; degree 1..(count xs - 1)
    (t/testing "pairwise orthogonality (discrete inner product over xs)"
      (doseq [i (range (count op)) j (range (count op)) :when (< i j)]
        (t/is (m/approx-eq 0.0 (sut/dot (nth op i) (nth op j)))
              (str "not orthogonal: degrees " i " " j))))))

(t/deftest orthonormal-polynomials-test
  (let [onp (sut/orthonormal-polynomials op-xs)]
    (t/is (== 4 (count onp)))
    (t/testing "unit L2 norm"
      (doseq [v onp] (t/is (m/approx-eq 1.0 (sut/mag v)))))
    (t/testing "matches R poly(1:5, degree=4) exactly, including sign"
      (t/is (sut/delta-eq [-0.6324555320 -0.3162277660 0.0 0.3162277660 0.6324555320] (nth onp 0)))
      (t/is (sut/delta-eq [0.5345224838 -0.2672612419 -0.5345224838 -0.2672612419 0.5345224838] (nth onp 1)))
      (t/is (sut/delta-eq [-0.3162277660 0.6324555320 0.0 -0.6324555320 0.3162277660] (nth onp 2)))
      (t/is (sut/delta-eq [0.1195228609 -0.4780914437 0.7171371656 -0.4780914437 0.1195228609] (nth onp 3))))))

;; ==== Fastmath Vector Audit — Group 2.11: Equality & hashing utilities ====
;; Reference: structural checks, confirmed via REPL against the running source, 2026-09-23.
;; `delta-eq`'s 4-arity (rel-tol) form is a regression test for the bug fixed this group:
;; rel-tol was scaled by the difference vector's own magnitude (a near-total no-op for any
;; realistic rel-tol), now scaled by max(mag(v1), mag(v2)), matching `edelta-eq`.

(t/deftest delta-eq-gaps-test
  (t/testing "different-length vectors are never equal (documented rationale, previously untested)"
    (t/is (not (sut/delta-eq [1.0 2.0 3.0] [1.0 2.0])))
    (t/is (not (sut/delta-eq [1.0 2.0] [1.0 2.0 3.0]))))
  (t/testing "4-arity rel-tol (regression: was a near-total no-op before the fix)"
    (t/is (sut/delta-eq [100.0] [100.5] 0.1 0.01))
    (t/is (not (sut/delta-eq [100.0] [100.5] 0.1 0.001)))))

(t/deftest edelta-eq-gaps-test
  (t/is (sut/edelta-eq [100.0] [100.5] 0.1 0.01))
  (t/is (not (sut/edelta-eq [100.0] [100.5] 0.1 0.001))))

(t/deftest dhash-code-test
  (t/testing "1-arity: deterministic, differs for different inputs"
    (t/is (== (sut/dhash-code 5.0) (sut/dhash-code 5.0)))
    (t/is (not (== (sut/dhash-code 5.0) (sut/dhash-code 7.0)))))
  (t/testing "2-arity: accumulator folds a running state in, differs from the 1-arity (fixed-seed) form"
    (t/is (== (sut/dhash-code 100 5.0) (sut/dhash-code 100 5.0)))
    (t/is (not (== (sut/dhash-code 5.0) (sut/dhash-code 100 5.0)))))
  (t/testing "backs Vec2/Vec3/Vec4's hashCode: equal vectors hash equal, consistently"
    (t/is (== (.hashCode (sut/vec2 1.0 2.0)) (.hashCode (sut/vec2 1.0 2.0))))))

;; persistent vectors: operations on two or three collections

(def ^:private previous-multi-collection-ops
  "The previous implementations of the operations on persistent vectors with more than one collection: `mapv` (a lazy `map`
  poured into a vector) and `reduce` over a lazy `map`, the oracle for the counted loop. [new op, previous op]."
  {:add [sut/add (fn [a b] (mapv m/+ a b))]
   :sub [sut/sub (fn [a b] (mapv m/- a b))]
   :emult [sut/emult (fn [a b] (mapv m/* a b))]
   :emx [sut/emx (fn [a b] (mapv m/max a b))]
   :emn [sut/emn (fn [a b] (mapv m/min a b))]
   :dot [sut/dot (fn [a b] (double (reduce m/+ (map m/* a b))))]
   :interpolate [#(sut/interpolate %1 %2 0.3) (fn [a b] (mapv (fn [^double x1 ^double x2] (m/lerp x1 x2 0.3)) a b))]
   :interpolate-with-function [#(sut/interpolate %1 %2 0.3 (fn [^double x1 ^double x2 ^double t] (- x2 (* t x1)))) (fn [a b] (mapv (fn [^double x1 ^double x2] (- x2 (* 0.3 x1))) a b))]})

(defn- outcome
  "The printed value of `thunk` (it tells `-0.0` from `0.0` and equals `NaN` to `NaN`) and the classes of its elements, or the class of the exception it throws."
  [thunk]
  (try (let [r (thunk)] [(pr-str r) (when (sequential? r) (mapv class r)) (class r)])
       (catch Throwable e [(class e)])))

(defn- second-collections
  "Collections of the numbers `xs` of the types a second argument can have."
  [xs]
  (let [xs (vec xs)]
    {:vector xs
     :subvec (subvec (vec (concat [0.5] xs [0.5])) 1 (inc (count xs)))
     :vector-of-double (apply vector-of :double (map double xs))
     :double-array (double-array (map double xs))
     :object-array (object-array xs)
     :list (apply list xs)
     :lazy-seq (map identity xs)
     :seq (seq xs)}))

(t/deftest multi-collection-ops-oracle
  (let [firsts [[] [1] [1 2 3] [1.5 2.5 3.5] [1/2 2 3.0] [-0.0 0.0 1.0] [1 2 3 4 5 6 7 8 9 10] (vec (range 100))
                (subvec [9 8 7 6 5] 1) (apply vector-of :double [1.0 2.0 3.0]) (first {1 2.5})]
        seconds [[] [4] [4.5 5.5 6.5] [1 2] [1 2 3 4 5] [4 5.5 6/7 8] [-0.0 -0.0 0.0] (vec (range 50 150)) [##NaN 1.0 ##Inf]]]
    (doseq [[op-name [op previous]] previous-multi-collection-ops
            a firsts
            b seconds
            [kind second-arg] (second-collections b)
            :let [label (str op-name " " (pr-str a) " " kind " " (pr-str (vec b)))]]
      (t/is (= (outcome #(previous a (vec b))) (outcome #(op a second-arg))) label))
    (t/testing "nil and non-numbers: the same result or the same kind of exception"
      (doseq [[op-name [op previous]] previous-multi-collection-ops
              [a b] [[[1 2] nil] [[1 nil] [1 2]] [[1 2] [1 :a]] [[:a] [1]] [[1 2] "ab"]]]
        (t/is (= (outcome #(previous a b)) (outcome #(op a b))) (str op-name " " (pr-str a) " " (pr-str b))))))
  (t/testing "random vectors of 1 to 200 elements, any combination of the second argument types"
    (let [rng (java.util.Random. 5)
          random-numbers (fn [n] (vec (repeatedly n #(* 100.0 (- (.nextDouble rng) 0.5)))))]
      (doseq [n (concat (range 1 20) [50 100 200])
              [op-name [op previous]] previous-multi-collection-ops
              :let [a (random-numbers n)
                    b (random-numbers (max 1 (+ n (- (rand-int 5) 2))))]
              [kind second-arg] (second-collections b)]
        (t/is (= (outcome #(previous a b)) (outcome #(op a second-arg))) (str op-name " " n " " kind)))))
  (t/testing "three collections: einterpolate"
    (doseq [a [[] [1 2 3] [1.5 2.5 3.5 4.5]]
            b [[] [4 5 6] [1 2]]
            t [[] [0.0 0.5 1.0] [0.25]]
            [kind ts] (second-collections t)
            :let [previous (mapv (fn [^double x1 ^double x2 ^double t] (m/lerp x1 x2 t)) a b t)]]
      (t/is (= previous (sut/einterpolate a b ts)) (str (pr-str a) (pr-str b) kind))
      (t/is (= (mapv class previous) (mapv class (sut/einterpolate a b ts))) (str (pr-str a) (pr-str b) kind))))
  (t/testing "results are persistent vectors of doubles"
    (let [r (sut/add [1 2 3] [4 5 6])]
      (t/is (vector? r))
      (t/is (= [5.0 7.0 9.0] r))
      (t/is (every? double? r)))))

;; ==== Orthonormal polynomials: stability for a large number of points ====
;; Reference: R `poly(1:n, n - 1)`, `crossprod()` equals the identity up to 6e-16 for n = 60.
;; The previous recurrence of monic polynomials lost orthonormality: 1e-9 for 30 points, 0.4 for 60 points.

(defn- orthonormality-error
  [cols]
  (let [cols (mapv double-array cols)
        dot (fn [^doubles a ^doubles b] (areduce a i s 0.0 (+ s (* (aget a i) (aget b i)))))]
    (apply max (for [i (range (count cols)) j (range i (count cols))]
                 (Math/abs (- (if (== i j) 1.0 0.0) (dot (cols i) (cols j))))))))

(t/deftest orthonormal-polynomials-stability
  (doseq [n [2 3 10 30 60 100 300]]
    (let [cols (vec (sut/orthonormal-polynomials (range n)))]
      (t/is (= (dec n) (count cols)))
      (t/is (every? #(= n (count %)) cols))
      (t/is (< (orthonormality-error cols) 1.0e-13) (str n " points"))))
  (t/testing "not equally spaced and negative points"
    (doseq [xs [[0.5 1.5 4.0 9.0 10.0] [-3.0 -1.0 0.0 0.5 7.0 20.0] (map #(Math/pow 1.1 %) (range 40))]]
      (t/is (< (orthonormality-error (sut/orthonormal-polynomials xs)) 1.0e-9) (str (count xs)))))
  (t/testing "the same vectors as the normalized orthogonal polynomials, including the sign"
    (doseq [xs [[0.5 1.5 4.0 9.0 10.0] [1 2 3 4 5 6 7] [-2.0 -1.0 0.3 5.0]]]
      (doseq [[o p] (map vector (sut/orthogonal-polynomials xs) (sut/orthonormal-polynomials xs))]
        (t/is (sut/delta-eq (sut/normalize o) p 1.0e-10)))))
  (t/testing "the order of points does not change the vectors, they follow the points"
    (let [xs [3.0 1.0 4.0 1.5 9.0 2.6]
          a (sut/orthonormal-polynomials xs)
          b (sut/orthonormal-polynomials (reverse xs))]
      (doseq [[p q] (map vector a b)]
        (t/is (sut/delta-eq p (reverse q) 1.0e-12)))))
  (t/testing "the linear vector is the centered and normalized points"
    (let [xs [1.0 4.0 6.0 10.0]
          centered (sut/shift xs (- (/ (reduce + xs) 4.0)))]
      (t/is (sut/delta-eq (sut/normalize centered) (first (sut/orthonormal-polynomials xs)) 1.0e-12))))
  (t/testing "boundaries: no points, one point, two points"
    (t/is (empty? (sut/orthonormal-polynomials [])))
    (t/is (empty? (sut/orthonormal-polynomials [5.0])))
    (t/is (sut/delta-eq [-0.7071067811865476 0.7071067811865476] (first (sut/orthonormal-polynomials [1 2])) 1.0e-12))
    (t/is (sut/delta-eq [0.7071067811865476 -0.7071067811865476] (first (sut/orthonormal-polynomials [2 1])) 1.0e-12)))
  (t/testing "repeated points: fewer than requested orthogonal vectors, the others are NaN"
    (let [cols (sut/orthonormal-polynomials [1 1 2])]
      (t/is (= 2 (count cols)))
      (t/is (every? #(Double/isNaN %) (second cols)))))
  (t/testing "points far from zero (the polynomials are centered by the recurrence)"
    (t/is (< (orthonormality-error (sut/orthonormal-polynomials (range 1.0e6 (+ 1.0e6 40)))) 1.0e-9))))

(t/deftest div-by-subnormal-test
  ;; the vector was multiplied by 1/d, which is infinite for d below 2.2e-308 (found in the test phase, BR-1)
  (t/testing "div"
    (t/is (= (sut/vec2 1.0 0.0) (sut/div (sut/vec2 1.0e-320 0.0) 1.0e-320)))
    (t/is (= (sut/vec3 1.0 2.0 0.0) (sut/div (sut/vec3 1.0e-320 2.0e-320 0.0) 1.0e-320)))
    (t/is (= (sut/vec4 1.0 -1.0 0.0 2.0) (sut/div (sut/vec4 4.9e-324 -4.9e-324 0.0 9.9e-324) 4.9e-324)))
    (t/is (= (sut/vec2 ##Inf ##Inf) (sut/div (sut/vec2 1.0 1.0) 4.9e-324)) "a quotient which is not representable is infinite")
    (t/is (= (sut/vec2 -1024.0 0.0) (sut/div (sut/vec2 (* -1024.0 Double/MIN_VALUE) 0.0) Double/MIN_VALUE)) "a representable quotient")
    (t/is (= (sut/vec2 6.0 4.0) (sut/div (sut/vec2 3.0 2.0) 0.5)) "the common path")
    (t/is (= (sut/vec2 0.0 0.0) (sut/div (sut/vec2 3.0 2.0) ##Inf)))
    (t/is (= ##Inf (.x ^fastmath.vector.Vec2 (sut/div (sut/vec2 3.0 2.0) 0.0))) "division by zero as before"))
  (t/testing "a huge divisor: 1/v is subnormal and loses bits"
    (t/is (= (sut/vec2 1.0 0.0) (sut/div (sut/vec2 1.7e308 0.0) 1.7e308)))
    (t/is (= (sut/vec3 1.0 -1.0 0.0) (sut/div (sut/vec3 1.0e308 -1.0e308 0.0) 1.0e308)))
    (t/is (= 1.0 (sut/mag (sut/normalize (sut/vec2 1.7e308 0.0)))) "was 1.0000000000000002")
    (t/is (= (sut/vec2 0.0 0.0) (sut/div (sut/vec2 3.0 2.0) ##-Inf)) "an infinite divisor: zero as before"))
  (t/testing "the threshold: the reciprocal of 5.6e-309 is finite, of 5.5e-309 it is not"
    (t/is (= (sut/vec2 1.0 0.0) (sut/div (sut/vec2 5.6e-309 0.0) 5.6e-309)))
    (t/is (= (sut/vec2 1.0 0.0) (sut/div (sut/vec2 5.5e-309 0.0) 5.5e-309)))
    (t/is (= (sut/vec2 1.0 0.0) (sut/div (sut/vec2 4.6e307 0.0) 4.6e307))))
  (t/testing "normalize of a subnormal vector"
    (t/is (sut/delta-eq (sut/vec2 1.0 0.0) (sut/normalize (sut/vec2 1.0e-320 0.0)) 1.0e-15))
    (t/is (sut/delta-eq (sut/vec3 0.6 0.8 0.0) (sut/normalize (sut/vec3 3.0e-320 4.0e-320 0.0)) 1.0e-3) "few significant bits")
    (t/is (sut/delta-eq (sut/vec4 1.0 0.0 0.0 0.0) (sut/normalize (sut/vec4 4.9e-324 0.0 0.0 0.0)) 1.0e-15))))
