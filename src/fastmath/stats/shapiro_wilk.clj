(ns ^:no-doc fastmath.stats.shapiro-wilk
  "Shapiro-Wilk W statistic and its p-value, a port of the algorithm AS R94 (Royston 1995) as in R."
  (:require [fastmath.core :as m]
            [fastmath.polynomials :as poly]
            [fastmath.random :as r]
            [fastmath.vector :as v])
  (:import [fastmath.java Array]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defn- upper-half-weights
  "Weights of the largest, the second largest, ... observation; the weights of the smallest ones are opposite."
  [^long n]
  (if (m/== n 3)
    [m/INV_SQRT_2]
    (let [scores (mapv (fn [^long i] (m/- (double (r/icdf r/default-normal (m// (m/- i 0.375) (m/+ n 0.25))))))
                       (range 1 (m/inc (m// n 2))))
          norm2 (m/* 2.0 (v/magsq scores))
          norm (m/sqrt norm2)
          u (m// 1.0 (m/sqrt n))
          m1 (double (scores 0))
          a1 (m/+ (m// m1 norm) (poly/mevalpoly u 0.0 0.221157 -0.147981 -2.07119 4.434685 -2.706056))]
      (if (m/> n 5)
        (let [m2 (double (scores 1))
              a2 (m/+ (m// m2 norm) (poly/mevalpoly u 0.0 0.042981 -0.293762 -1.752461 5.682633 -3.582633))
              scale (m/sqrt (m// (m/- norm2 (m/* 2.0 m1 m1) (m/* 2.0 m2 m2))
                                 (m/- 1.0 (m/* 2.0 a1 a1) (m/* 2.0 a2 a2))))]
          (into [a1 a2] (map (fn [^double s] (m// s scale))) (subvec scores 2)))
        (let [scale (m/sqrt (m// (m/- norm2 (m/* 2.0 m1 m1)) (m/- 1.0 (m/* 2.0 a1 a1))))]
          (into [a1] (map (fn [^double s] (m// s scale))) (subvec scores 1)))))))

(defn w-complement
  "`1 - W` for the ascending `xs` of at least 3 values. Computed directly, because W is close to 1 for normal data."
  ^double [^doubles xs]
  (let [n (alength xs)
        weights (double-array n)
        width (m/- (Array/aget xs (m/dec n)) (Array/aget xs 0))
        _ (doseq [[^long i ^double a] (map-indexed vector (upper-half-weights n))]
            (Array/aset weights i (m/- a))
            (Array/aset weights (m/- n 1 i) a))
        scaled (v/div xs width)
        centered (v/shift scaled (m/- (v/average scaled)))
        ssa (v/magsq weights)
        ssx (v/magsq centered)
        sax (v/dot weights centered)
        product (m/sqrt (m/* ssa ssx))]
    (m// (m/* (m/- product sax) (m/+ product sax)) (m/* ssa ssx))))

(defn p-value
  "P-value of the W statistic given as `complement`, `1 - W`, for `n` observations."
  ^double [^double complement ^long n]
  (if (m/== n 3)
    (m/constrain (m/* (m// 6.0 m/PI) (m/- (m/asin (m/sqrt (m/- 1.0 complement))) m/THIRD_PI)) 0.0 1.0)
    (let [y (m/log complement)
          an (double n)
          l (m/log an)
          [^double y ^double mean ^double stddev]
          (if (m/<= n 11)
            (let [limit (m/- (m/* 0.459 an) 2.273)]
              [(if (m/>= y limit) ##Inf (m/- (m/log (m/- limit y))))
               (poly/mevalpoly an 0.544 -0.39978 0.025054 -6.714e-4)
               (m/exp (poly/mevalpoly an 1.3822 -0.77857 0.062767 -0.0020322))])
            [y
             (poly/mevalpoly l -1.5861 -0.31082 -0.083751 0.0038915)
             (m/exp (poly/mevalpoly l -0.4803 -0.082676 0.0030302))])]
      (r/ccdf r/default-normal (m// (m/- y mean) stddev)))))
