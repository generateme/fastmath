(ns fastmath.optimization.bayesian-test
  (:require [fastmath.optimization :as sut]
            [fastmath.interpolation.gp :as gp]
            [fastmath.kernel :as k]
            [fastmath.random :as r]
            [fastmath.core :as m]
            [clojure.edn :as edn]
            [clojure.java.io :as io]
            [clojure.string :as str]
            [clojure.test :as t]))

;; Audit of `bayesian-optimization` (book round 3, Spec 4.6).
;; Oracle: test/resources/optimization/bayesian_optimization_reference.edn, written by
;; utils/fastmath/dev/generate_bayesian_optimization_reference.py (scikit-learn GaussianProcessRegressor with fixed
;; hyperparameters and normalize_y=False; bayes_opt 3.4.0 acquisition functions on the scikit-learn mean and sd).
;; The reproducibility of `:rng` is tested in `fastmath.optimization-test/bayesian-optimization-rng`.

(def ^:private reference
  (edn/read-string (slurp (io/file "test/resources/optimization/bayesian_optimization_reference.edn"))))

(def ^:private utility-function @#'sut/utility-function)

(defn- rel-eq
  "Relative 1e-10 (absolute 1e-12 near zero): the observed differences to scikit-learn are below 1e-13."
  [a b]
  (m/delta-eq a b 1.0e-12 1.0e-10))

(defn- reference-gp [{:keys [kernel kscale noise xs ys]}]
  (gp/gaussian-process xs ys {:kernel (k/kernel kernel) :kscale kscale :noise noise :normalize? false}))

(t/deftest gp-posterior-against-scikit-learn
  (doseq [{:keys [name test mean sd] :as c} reference
          :let [g (reference-gp c)]
          [x mu s] (map vector test mean sd)
          :let [[pm ps] (gp/predict g x true)]]
    (t/is (rel-eq mu pm) (str name " mean at " x))
    ;; at a training point the variance cancels to ~noise: there the variances are compared absolutely
    ;; (observed |s^2 - ps^2| ~3e-16, the sd then differs by ~1e-8 relative)
    (t/is (if (< s 1.0e-3) (m/delta-eq (* s s) (* ps ps) 1.0e-14) (rel-eq s ps)) (str name " sd at " x))))

(defn- parse-acquisition [key]
  (let [[t p] (str/split key #"-")]
    [(keyword t) (parse-double p)]))

(t/deftest acquisition-against-bayes-opt
  (doseq [{:keys [name test y-best acquisition] :as c} reference
          :let [g (reference-gp c)]
          [key expected] acquisition
          :let [[t p] (parse-acquisition key)
                u (utility-function t p)]
          [x e] (map vector test expected)]
    (t/is (rel-eq e (u g x y-best 0.0 1.0)) (str name " " key " at " x))))

;; option contract

(def ^:private bounds [[-3.0 3.0]])
(defn- f1 [[x]] (- (m/sq (- x 1.0))))
(defn- ex-data-of [thunk]
  (try (thunk) nil (catch clojure.lang.ExceptionInfo e (ex-data e))))
(defn- bo [opts] (sut/bayesian-optimization f1 (merge {:bounds bounds :warm-up 50 :rng (r/rng :jdk 1)} opts)))
(defn- steps [opts n] (mapv #(select-keys % [:x :y :xs :ys]) (take n (bo opts))))

(t/deftest invalid-options-throw-at-the-call
  ;; nothing is realized: the call alone throws
  (doseq [v [0 -1 [] () 1.5 "3"]]
    (t/is (= {:init-points v} (ex-data-of #(bo {:init-points v}))) (pr-str v)))
  (doseq [v [0 -5 1.5 "10"]]
    (t/is (= {:warm-up v} (ex-data-of #(bo {:warm-up v}))) (pr-str v)))
  (t/is (= :foo (:kernel (ex-data-of #(bo {:kernel :foo})))))
  (t/is (contains? (:allowed (ex-data-of #(bo {:kernel :foo}))) :matern-52))
  (t/is (= :noise (:property (ex-data-of #(bo {:noise -1.0})))))
  (t/is (= :noise (:property (ex-data-of #(bo {:noise ##NaN})))))
  (doseq [v [0.0 -1.0]]
    (t/is (= :kscale (:property (ex-data-of #(bo {:kscale v})))) (str v))))

(t/deftest boundary-values-are-valid
  (t/is (= 2 (count (:xs (first (bo {:init-points 1}))))) "one initial point")
  (t/is (= 2 (count (:xs (first (bo {:init-points [[0.5]]}))))) "one given point")
  (t/is (map? (first (bo {:warm-up 1}))) "the smallest warm-up")
  (t/is (map? (first (bo {:noise 0.0}))) "no noise")
  (t/is (map? (first (bo {:kernel (k/kernel :gaussian {:sigma 0.5})}))) "a kernel function"))

(t/deftest optimizer-params-cannot-override-the-scan
  ;; :N, :bounds, :parallel?, :vector-arg?, :stats?, :take-last-n and :rng are set by the function
  (t/is (= (steps {} 3)
           (steps {:optimizer-params {:N 3 :bounds [[0.0 0.1]] :parallel? true :stats? true :take-last-n 5
                                      :vector-arg? false :rng (r/rng :jdk 7)}} 3))))

(t/deftest zero-posterior-sd
  ;; without noise the posterior sd at a training point is exactly 0
  (let [g (gp/gaussian-process [[0.0] [1.0] [2.0]] [1.0 3.0 2.0] {:kernel (k/kernel :matern-52) :noise 0.0})
        at (fn [t p x y-best] ((utility-function t p) g x y-best 0.0 1.0))]
    (t/is (zero? (second (gp/predict g [1.0] true))))
    (doseq [xi [0.0 0.001 -0.5]]
      (t/is (= (m/max (- 3.0 3.0 xi) 0.0) (at :ei xi [1.0] 3.0)) (str "ei, xi " xi))
      (t/is (= (if (pos? (- xi)) 1.0 0.0) (at :poi xi [1.0] 3.0)) (str "poi, xi " xi))
      (t/is (m/valid-double? (at :log-ei xi [1.0] 3.0)))
      (t/is (m/valid-double? (at :log-poi xi [1.0] 3.0))))
    ;; below the best value
    (t/is (= 1.0 (at :ei 0.0 [1.0] 2.0)))
    (t/is (= 1.0 (at :poi 0.0 [1.0] 2.0)))))

(t/deftest default-utility-param
  ;; xi = 0.001 for the log versions of ei and poi, kappa = 2.576 for ucb and log-ucb
  (doseq [[t p] [[:ei 0.001] [:poi 0.001] [:log-ei 0.001] [:log-poi 0.001] [:ucb 2.576] [:log-ucb 2.576]]]
    (t/is (= (steps {:utility-function-type t} 3)
             (steps {:utility-function-type t :utility-param p} 3))
          (str t))))

;; :log-ucb (Spec 4.6.6)

(t/deftest log-ucb-finite-for-negative-values
  (let [xs [[-2.0] [-0.5] [0.7] [1.9]]
        ys (mapv (fn [[x]] (- -100.0 (m/sq x))) xs)
        g (gp/gaussian-process xs ys {:kernel (k/kernel :matern-52) :normalize? true})
        [mean sd] (@#'sut/mean-and-sd ys)
        log-ucb (utility-function :log-ucb 2.576)
        ucb (utility-function :ucb 2.576)
        grid (map (fn [i] [(m/mlerp -3.0 3.0 (/ i 600.0))]) (range 601))
        lu (map #(log-ucb g % 0.0 mean sd) grid)]
    (t/is (every? m/valid-double? lu) "finite where the upper bound is negative")
    (t/is (= (apply max-key #(ucb g % 0.0 0.0 1.0) grid)
             (apply max-key #(log-ucb g % 0.0 mean sd) grid))
          "the same maximum as :ucb")
    ;; far below the visited values the value keeps changing (non-zero gradient)
    (t/is (> (log-ucb g [0.0] 0.0 0.0 1.0) (log-ucb g [0.0] 0.0 1000.0 1.0) (log-ucb g [0.0] 0.0 2000.0 1.0))))
  (let [run (sut/bayesian-optimization (fn [[x]] (- -100.0 (m/sq (- x 1.0))))
                                       {:bounds bounds :warm-up 50 :utility-function-type :log-ucb :rng (r/rng :jdk 2)})
        s (nth run 3)]
    (t/is (= 7 (count (:ys s))))
    (t/is (> (:y s) -101.0) "close to the maximum -100")))

(t/deftest mean-and-sd-of-visited-values
  (let [mean-and-sd @#'sut/mean-and-sd]
    (t/is (= [2.0 1.0] (mean-and-sd [1.0 2.0 3.0])))
    (t/is (= [5.0 1.0] (mean-and-sd [5.0])) "one value")
    (t/is (= [-4.0 1.0] (mean-and-sd [-4.0 -4.0])) "constant values")
    (t/is (m/delta-eq (m/sqrt 2.0) (second (mean-and-sd [0.0 2.0])) 1.0e-15))))

;; checks of the inputs (code review 7.3)

(t/deftest values-of-f-are-finite-numbers
  ;; at an initial point: thrown at the call
  (doseq [bad [nil ##NaN ##Inf "1" :a]]
    (let [f (fn [[x]] (if (> x 0.5) bad (- x)))
          {:keys [point value]} (ex-data-of #(sut/bayesian-optimization f {:bounds bounds :init-points [[0.0] [1.0]] :warm-up 50}))]
      (t/is (= [1.0] point) (pr-str bad))
      (t/is (if (and (number? bad) (m/nan? bad)) (m/nan? value) (= bad value)) (pr-str bad))))
  ;; in a step: the evaluated point and its value
  (let [f (fn [[x]] (if (< (m/abs (- x 1.0)) 0.5) ##NaN (- (m/sq (- x 1.0)))))
        data (ex-data-of #(doall (take 5 (sut/bayesian-optimization f {:bounds bounds :init-points [[-3.0] [3.0]] :warm-up 50
                                                                       :rng (r/rng :jdk 1)}))))]
    (t/is (vector? (:point data)))
    (t/is (m/nan? (:value data)))))

(t/deftest initial-points-inside-the-bounds
  (doseq [pts [[[10.0] [20.0]] [[0.0] [-3.5]] [[0.0 1.0]] [[:a]] [nil]]]
    (t/is (some? (ex-data-of #(bo {:init-points pts}))) (pr-str pts)))
  ;; the ends of the bounds and other sequence types are accepted, the points become vectors, the values doubles
  (let [s (first (sut/bayesian-optimization (fn [[x]] (long (- x))) {:bounds bounds :warm-up 50 :rng (r/rng :jdk 1)
                                                                    :init-points [(double-array [-3.0]) (list 3.0)]}))]
    (t/is (= [[-3.0] [3.0]] (pop (:xs s))))
    (t/is (every? double? (:ys s)))))

(t/deftest nil-options-are-defaults
  (t/is (= (steps {} 2)
           (steps {:kernel nil :kscale nil :init-points nil :utility-function-type nil :jitter nil :noise nil
                   :normalize? nil :optimizer nil :utility-param nil} 2)))
  ;; :warm-up nil is the default 1000 per dimension, not the 50 of the helper
  (t/is (= (mapv #(select-keys % [:xs]) (take 1 (sut/bayesian-optimization f1 {:bounds bounds :rng (r/rng :jdk 1)})))
           (mapv #(select-keys % [:xs]) (take 1 (sut/bayesian-optimization f1 {:bounds bounds :rng (r/rng :jdk 1) :warm-up nil}))))))

(t/deftest invalid-kernel-and-utility-param
  (doseq [v ["matern" 5 [1 2]]]
    (t/is (= {:kernel v} (ex-data-of #(bo {:kernel v}))) (pr-str v)))
  (doseq [v ["0.1" :a ##NaN]]
    (t/is (= v (:utility-param (ex-data-of #(bo {:utility-param v})))) (pr-str v))))

