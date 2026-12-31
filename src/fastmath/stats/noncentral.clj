(ns ^:no-doc fastmath.stats.noncentral
  "Upper tails of the noncentral t, F and chi-squared distributions and of the studentized range.

  They are sums of positive terms, so small probabilities keep their relative accuracy. The noncentral distributions of `fastmath.random` serve sampling and moderate noncentralities, these serve confidence intervals of effect sizes and power."
  (:require [fastmath.core :as m]
            [fastmath.special :as special])
  (:import [fastmath.java Array]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defn- normal-cdf
  ^double [^double z]
  (m/* 0.5 (special/erfc (m/* -1.0 z m/INV_SQRT_2))))

(defn- log-density-cut
  "The argument on the side of `start` at which `t - (e^2t - 1) / 2` falls to `level`, by Newton's method. The function is concave, so the steps are monotone from an argument beyond."
  ^double [^double start ^double level]
  (loop [t start i (long 0)]
    (if (m/== i 8)
      t
      (let [slope (m/- (m/expm1 (m/* 2.0 t)))]
        (recur (m/- t (m// (m/- t (m/* 0.5 (m/expm1 (m/* 2.0 t))) level) slope)) (m/inc i))))))

(defn- chi-scale-mean
  "Mean of `f(s)` for `s = chi(df) / sqrt(df)`, the ratio of an estimated standard deviation to the true one.

  `decay` is the rate of a tail of `f` like `exp(-decay s^2)`: the range is extended to the region which dominates then. `resolution` is the largest step of `log s` which resolves `f`."
  ^double [f ^double df ^double decay ^double resolution]
  ;; the trapezoidal rule in t = log s, exponentially convergent for a smooth integrand vanishing at both ends;
  ;; the density of t is proportional to exp(df (t - (e^2t - 1) / 2)) with the standard deviation about 1/sqrt(2df)
  (let [step (m/min resolution (m// 0.4 (m/sqrt (m/* 2.0 df))))
        level (m// -40.0 df)
        lower (m/+ (log-density-cut (m/- level 0.5) level) (m/* -0.5 (m/log1p (m// (m/* 2.0 decay) df))))
        upper (log-density-cut (m/sqrt (m/- level)) level)
        n (m/long-inc (long (m/ceil (m// (m/- upper lower) step))))]
    (loop [i (long 0) total 0.0 weights 0.0]
      (if (m/== i n)
        (m// total weights)
        (let [t (m/+ lower (m/* i step))
              w (m/exp (m/* df (m/- t (m/* 0.5 (m/expm1 (m/* 2.0 t))))))]
          (recur (m/inc i)
                 (if (m/zero? w) total (m/+ total (m/* w (double (f (m/exp t))))))
                 (m/+ weights w)))))))

(defn t-upper-tail
  "`P(T > t)` for the noncentral t distribution with `df` degrees of freedom and the noncentrality `ncp`."
  ^double [^double t ^double df ^double ncp]
  (cond
    (or (m/nan? t) (m/nan? ncp) (m/not-pos? df)) ##NaN
    (m/inf? t) (if (m/pos? t) 0.0 1.0)
    :else (chi-scale-mean (fn [^double s] (normal-cdf (m/- ncp (m/* t s)))) df
                          (if (m/pos? t) (m/* 0.5 t t) 0.0)
                          (m// 0.25 (m/inc (m/abs ncp))))))

(defn- poisson-mean
  "Mean of `f(j)` for `j` from the Poisson distribution, summed from the mode outwards. `f` has values in [0, 1]."
  ^double [f ^double lambda]
  (let [mode (long (m/floor lambda))
        p-mode (if (m/zero? lambda) 1.0
                   (m/exp (m/- (m/* mode (m/log lambda)) lambda (special/log-gamma (m/inc (double mode))))))
        ;; a term is not greater than its probability, which has to be negligible relatively to the sum: `f` may grow faster than the probability falls
        negligible? (fn [^double p ^double total] (m/<= p (m/* 1.0e-18 total)))
        upwards (loop [j mode p p-mode total 0.0]
                  (if (negligible? p total) total
                      (recur (m/inc j) (m/* p (m// lambda (m/inc j))) (m/+ total (m/* p (double (f j)))))))]
    (loop [j (m/dec mode) p (m/* p-mode (m// mode lambda)) total (double upwards)]
      (if (or (m/neg? j) (negligible? p total)) total
          (recur (m/dec j) (m/* p (m// j lambda)) (m/+ total (m/* p (double (f j)))))))))

(defn f-upper-tail
  "`P(F > x)` for the noncentral F distribution with `df1` and `df2` degrees of freedom and the noncentrality `ncp`."
  ^double [^double x ^double df1 ^double df2 ^double ncp]
  (cond
    (or (m/nan? x) (m/nan? ncp) (m/not-pos? df1) (m/not-pos? df2)) ##NaN
    (m/not-pos? x) 1.0
    (m/inf? x) 0.0
    :else (let [y (m// df2 (m/+ df2 (m/* df1 x)))]
            (poisson-mean (fn [^long j] (special/regularized-beta y (m/* 0.5 df2) (m/+ (m/* 0.5 df1) j))) (m/* 0.5 ncp)))))

(defn chi-squared-upper-tail
  "`P(X > x)` for the noncentral chi-squared distribution with `df` degrees of freedom and the noncentrality `ncp`."
  ^double [^double x ^double df ^double ncp]
  (cond
    (or (m/nan? x) (m/nan? ncp) (m/not-pos? df)) ##NaN
    (m/not-pos? x) 1.0
    (m/inf? x) 0.0
    :else (poisson-mean (fn [^long j] (special/regularized-gamma-q (m/+ (m/* 0.5 df) j) (m/* 0.5 x))) (m/* 0.5 ncp))))

(defn- normal-range-upper-tail
  "Function of `w` returning `P(range > w)` for `k` standard normal variables."
  [^long k]
  ;; z is the largest value: k phi(z) (Phi(z)^(k-1) - (Phi(z) - Phi(z-w))^(k-1)), the trapezoidal rule
  (let [step 0.2
        lower -9.0
        k- (m/dec k)
        position (fn ^double [^long i] (m/+ lower (m/* i step)))
        size 91 ;; up to 9, the values above serve large ranges only
        below (double-array (map (fn [i] (normal-cdf (position i))) (range size)))
        weights (double-array (map (fn [^long i] (m/* k step m/INV_SQRT2PI (m/exp (m/* -0.5 (m/sq (position i)))) (m/pow (Array/aget below i) k-))) (range size)))]
    (fn [^double w]
      ;; at most k^2 P(z > w / sqrt(2)), which underflows
      (if (m/> w 55.0)
        0.0
        (let [n (m/max size (m/long-inc (long (m/ceil (m// (m/+ 18.0 (m/* 0.5 w)) step)))))]
          (loop [i (long 0) total 0.0]
            (if (m/== i n)
              (m/min 1.0 total)
              (let [z (m/+ lower (m/* i step))
                    tabulated? (m/< i size)
                    p (if tabulated? (Array/aget below i) 1.0)
                    weight (if tabulated? (Array/aget weights i) (m/* k step m/INV_SQRT2PI (m/exp (m/* -0.5 z z))))
                    outside (m/min 1.0 (if (m/< (m/- z w) -38.0) 0.0 (m// (normal-cdf (m/- z w)) p)))]
                (recur (m/inc i) (m/- total (m/* weight (m/expm1 (m/* k- (m/log1p (m/- outside)))))))))))))))

(defn studentized-range-upper-tail
  "`P(Q > q)` for the studentized range of `k` means with `df` degrees of freedom."
  ^double [^double q ^long k ^double df]
  (cond
    (or (m/nan? q) (m/not-pos? df)) ##NaN
    (m/not-pos? q) 1.0
    (m/inf? q) 0.0
    :else (let [range-tail (normal-range-upper-tail k)]
            (m/min 1.0 (chi-scale-mean (fn [^double s] (range-tail (m/* q s))) df (m/* 0.25 q q) 0.125)))))
