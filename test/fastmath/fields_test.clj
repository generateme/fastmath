(ns fastmath.fields-test
  "Vector fields: registry, parametrization and seeding, the derived fields and the combinations (the variation
  formulas are not checked, see the namespace docstring)."
  (:require [clojure.test :refer [deftest is testing]]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.vector :as v]
            [fastmath.fields :as f]))

(deftest registry-test
  (is (= 386 (count f/fields-list)))
  (is (= (set f/fields-list) (set (mapcat val f/fields-map))))
  (is (= (count f/fields-list) (count (set f/fields-list))))
  (is (= (concat f/fields-list-random f/fields-list-not-random) f/fields-list))
  (testing "every field maps a Vec2 to a Vec2"
    (is (every? (fn [k] (instance? fastmath.vector.Vec2 ((f/field k 1.0 {:rng (r/rng :mersenne 1)}) (v/vec2 0.3 -0.2))))
                f/fields-list)))
  (testing "unknown names"
    (is (= {:field :no-such-field} (try (f/field :no-such-field) (catch clojure.lang.ExceptionInfo e (ex-data e)))))
    (is (= {:field :no-such-field} (try (f/parametrization :no-such-field) (catch clojure.lang.ExceptionInfo e (ex-data e)))))))

(deftest parametrization-test
  (testing "the same seed gives the same parameters for every field"
    (is (every? (fn [k] (= (f/parametrization k {:rng (r/rng :mersenne 7)})
                           (f/parametrization k {:rng (r/rng :mersenne 7)})))
                f/fields-list)))
  (testing "the drawn keys do not depend on the seed"
    (is (every? (fn [k] (apply = (map (fn [s] (set (keys (f/parametrization k {:rng (r/rng :mersenne s)})))) (range 10))))
                f/fields-list)))
  (testing "given parameters are kept, nil counts as missing, :rng is removed"
    (let [p (f/parametrization :julian {:power 3 :dist nil :rng (r/rng :mersenne 1)})]
      (is (= 3 (:power p)))
      (is (number? (:dist p)))
      (is (not (contains? p :rng)))))
  (testing "a field without parameters"
    (is (= {} (f/parametrization :sinusoidal)))
    (is (= {} (f/parametrization :sinusoidal {:rng (r/rng :mersenne 1)}))))
  (testing "full parameters draw nothing from the shared generator"
    (let [full (f/parametrization :arctruchet {:rng (r/rng :mersenne 1)})
          next-draw (fn [g] (r/set-seed! 5) (g) (r/drand))]
      (is (= (next-draw (fn [])) (next-draw (fn [] (f/field :arctruchet 1.0 full)))))
      (is (= (next-draw (fn [])) (next-draw (fn [] (f/parametrization :arctruchet full)))))))
  (testing "a missing :rng gives a fresh generator, the shared one is untouched"
    (let [next-draw (fn [g] (r/set-seed! 5) (g) (r/drand))]
      (is (= (next-draw (fn [])) (next-draw (fn [] (f/parametrization :julian)))))))
  (testing "arctruchet draws valid tile counts"
    (is (every? (fn [s] (f/field :arctruchet 1.0 {:rng (r/rng :mersenne s)})) (range 1000)))))

(defn- run-all-random [run] (doseq [k f/fields-list-random] (run k)))

(deftest seeded-random-fields-test
  (let [run (fn [k] (let [fld (f/field k 1.0 {:rng (r/rng :mersenne 9)})]
                      (mapv #(fld (v/vec2 (* 0.07 %) (- 0.3 (* 0.05 %)))) (range 30))))]
    (testing "the same seeded :rng gives the same results for every field (str: NaN results compare equal)"
      (is (every? (fn [k] (= (str (run k)) (str (run k)))) f/fields-list)))
    (testing "random fields draw from the field generator, the shared one is untouched"
      (let [next-draw (fn [g] (r/set-seed! 3) (g) (r/drand))]
        (is (= (next-draw (fn [])) (next-draw (fn [] (run-all-random run)))))))
    (testing "combinations with a seeded rng are reproducible"
      (is (= ((f/random-field 2 (r/rng :mersenne 5)) (v/vec2 0.3 0.2))
             ((f/random-field 2 (r/rng :mersenne 5)) (v/vec2 0.3 0.2)))))))

(defn- rotation [v] (v/vec2 (m/- (v 1)) (v 0)))

(deftest derived-fields-test
  (let [p (v/vec2 0.3 0.2)]
    (testing "curl of a counterclockwise rotation is 2, its divergence 0"
      (is (m/delta-eq 2.0 ((f/curl rotation) p) 1.0e-6))
      (is (m/delta-eq 0.0 ((f/divergence rotation) p) 1.0e-6)))
    (testing "identity: divergence 2, Jacobian 1, derivative along [1, 1]"
      (is (m/delta-eq 2.0 ((f/divergence identity) p) 1.0e-6))
      (is (m/delta-eq 1.0 ((f/jacobian identity) p) 1.0e-6))
      (is (v/delta-eq (v/vec2 1.0 1.0) ((f/derivative identity) p) 1.0e-6))
      (is (v/delta-eq (v/vec2 1.0 0.0) ((f/grad-x identity) p) 1.0e-6))
      (is (v/delta-eq (v/vec2 0.0 1.0) ((f/grad-y identity) p) 1.0e-6)))
    (testing "scalar fields"
      (is (m/delta-eq (v/mag (rotation p)) ((f/magnitude rotation) p)))
      (is (m/delta-eq (v/heading (rotation p)) ((f/heading rotation) p)))
      (is (m/delta-eq 0.0 ((f/dot rotation) p)))
      (is (m/delta-eq (v/cross (rotation p) p) ((f/cross rotation) p)))
      (is (m/delta-eq m/HALF_PI (m/abs ((f/angle-between rotation) p)))))
    (testing "combinators"
      (is (v/delta-eq (v/mult (v/add (rotation p) p) 2.0) ((f/sum rotation identity 2.0) p)))
      (is (v/delta-eq (v/emult (rotation p) p) ((f/multiplication rotation identity) p)))
      (is (v/delta-eq (rotation (rotation p)) ((f/composition rotation rotation) p)))
      (is (v/delta-eq (v/vec2 (v/heading (rotation p)) (v/heading p)) ((f/scalar->vector-field v/heading rotation) p))))))

(deftest combine-test
  (let [leaf {:type :variation :name :sinusoidal :amount 1.0 :config {}}
        p (v/vec2 0.1 0.2)]
    (testing ":derivative and :deriv"
      (is (= ((f/combine {:type :operation :name :deriv :amount 1.0 :step 0.01 :var leaf}) p)
             ((f/combine {:type :operation :name :derivative :amount 1.0 :step 0.01 :var leaf}) p))))
    (testing "operations"
      (is (v/delta-eq (v/mult (v/add (v/sin p) (v/sin p)) 0.5)
                      ((f/combine {:type :operation :name :add :amount 0.5 :var1 leaf :var2 leaf}) p))))
    (testing "unknown operation"
      (is (= {:operation :nope}
             (try (f/combine {:type :operation :name :nope :amount 1.0 :var1 leaf :var2 leaf})
                  (catch clojure.lang.ExceptionInfo e (ex-data e))))))
    (testing "seeded random configurations"
      (is (= (f/random-configuration 3 nil (r/rng :mersenne 3)) (f/random-configuration 3 nil (r/rng :mersenne 3))))
      (is (= (f/randomize-configuration leaf (r/rng :mersenne 4)) (f/randomize-configuration leaf (r/rng :mersenne 4))))
      (is (= 0 (count (filter #(= :operation (:type %)) [(f/random-configuration 0 nil (r/rng :mersenne 1))])))))
    (testing "*skip-random-fields*"
      (binding [f/*skip-random-fields* true]
        (let [variations (fn variations [node] (if (= :variation (:type node))
                                                  [(:name node)]
                                                  (mapcat variations (keep node [:var :var1 :var2]))))]
          (is (every? (set f/fields-list-not-random)
                      (mapcat #(variations (f/random-configuration 4 nil (r/rng :mersenne %))) (range 50)))))))
    (testing "combine passes rng to the variations"
      (let [noise {:type :variation :name :noise :amount 1.0 :config {}}
            tree {:type :operation :name :add :amount 1.0 :var1 noise :var2 leaf}
            run (fn [seed] (mapv (f/combine tree (r/rng :mersenne seed)) (repeat 5 p)))]
        (is (= (run 7) (run 7)))
        (is (not= (run 7) (run 8)))))
    (testing "random fields work"
      (is (instance? fastmath.vector.Vec2 ((f/random-field 2 (r/rng :mersenne 5)) p))))))
