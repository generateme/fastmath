;; Spec 4.6.4 (SHOULD): fastmath side of the statistical check, see bayesian_optimization_statistical_check.py
;; Run: clojure -M:clay:clay-dev -i utils/fastmath/dev/bayesian_optimization_statistical_check.clj
(require '[fastmath.optimization :as opt] '[fastmath.random :as r] '[fastmath.stats :as stats] '[fastmath.core :as m])

(defn branin [[x y]]
  (- (+ (m/sq (+ (- y (* (/ 5.1 (* 4 m/PI m/PI)) x x)) (* (/ 5 m/PI) x) -6))
        (* 10 (- 1 (/ 1 (* 8 m/PI))) (m/cos x)) 10)))
(defn gavana2 [[x]] (- (+ (m/sin x) (m/sin (/ (* 10.0 x) 3.0)))))

(doseq [[nm f bounds best] [["branin" branin [[-5 10] [0 15]] -0.39788735772973816]
                            ["problem02" gavana2 [[2.7 7.5]] 1.899599349152113]]]
  (let [gaps (for [seed (range 20)]
               (- best (:y (nth (opt/bayesian-optimization f {:bounds bounds :init-points 3 :utility-function-type :ei
                                                              :utility-param 0.001 :kernel :matern-52 :noise 1.0e-8
                                                              :normalize? true :warm-up 500 :rng (r/rng :jdk seed)})
                                14))))]
    (println nm {:median (stats/median gaps) :max (apply max gaps)})))
