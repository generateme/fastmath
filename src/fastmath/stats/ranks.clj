(ns ^:no-doc fastmath.stats.ranks
  "Null distributions of rank statistics and order statistics of pairwise differences.

  A distribution is a `double` array of the probabilities of the statistic values `0, 1, ...`. It is built from a recursion over the sample size, either with probabilities instead of counts and positive terms only, or with exact integers, so it neither overflows nor loses the accuracy of the tails."
  (:require [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.vector :as v])
  (:import [fastmath.java Array]
           [java.math BigDecimal BigInteger MathContext]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

;; ties

(defn tie-sizes
  "Sizes of the groups of equal values, without single values."
  [xs]
  (filter (fn [^long t] (m/> t 1)) (vals (frequencies xs))))

(defn cubed-ties
  "Sum of `t^3 - t` over the sizes `t` of the groups of ties."
  ^double [xs]
  (v/sum (map (fn [^long t] (m/- (m/cb (double t)) t)) (tie-sizes xs))))

(defn unify-zeros
  "Numbers as doubles, `-0.0` becomes `0.0` (they are ties)."
  [xs]
  (map (fn [^double x] (m/+ x 0.0)) xs))

;; null distributions

(defn- mirrored
  "Array of `size` elements given by its first half, the second one is symmetric."
  ^objects [^objects half ^long size]
  (let [target (object-array size)]
    (dotimes [u size] (aset target u (aget half (m/long-min u (m/long-sub size 1 u)))))
    target))

(defn- rank-sum-counts
  "Numbers of orderings (`BigInteger`) with the Mann-Whitney U statistic equal to `0, 1, ...`, the coefficients of the Gaussian binomial."
  ^objects [^long nx ^long ny]
  (reduce (fn [^objects counts ^long i]
            ;; from i-1 to i observations: multiplication by (1 - q^(ny+i)) / (1 - q^i), exact in integers only
            (let [size (m/long-inc (m/long-mult i ny))
                  half (m/long-inc (m/>> (m/long-dec size) 1))
                  shift (m/long-add ny i)
                  target (object-array half)]
              (dotimes [u half]
                (let [c (if (m/< u (alength counts)) (aget counts u) BigInteger/ZERO)]
                  (aset target u (if (m/< u i) c (.add ^BigInteger c ^BigInteger (aget target (m/long-sub u i)))))))
              ;; downwards, the elements subtracted are still unchanged
              (dotimes [i (m/long-sub half shift)]
                (let [u (m/long-sub (m/long-dec half) i)]
                  (aset target u (.subtract ^BigInteger (aget target u) ^BigInteger (aget target (m/long-sub u shift))))))
              (mirrored target size)))
          (object-array [BigInteger/ONE]) (range 1 (m/inc nx))))

(defn rank-sum-probabilities
  "Distribution of the Mann-Whitney U statistic for samples of sizes `nx` and `ny` without ties."
  ^doubles [^long nx ^long ny]
  (let [counts (rank-sum-counts (m/long-min nx ny) (m/long-max nx ny))
        total (BigDecimal. ^BigInteger (reduce (fn [^BigInteger a ^BigInteger b] (.add a b)) counts))]
    (double-array (map (fn [c] (.doubleValue (.divide (BigDecimal. ^BigInteger c) total MathContext/DECIMAL64))) counts))))

(defn signed-rank-probabilities
  "Distribution of the Wilcoxon signed rank statistic (the sum of positive ranks) for `n` differences without ties and zeros."
  ^doubles [^long n]
  (let [target (double-array (m/inc (m// (m/* n (m/inc n)) 2)))]
    (Array/aset target 0 1.0)
    (doseq [^long i (range 1 (m/inc n))]
      (loop [w (m// (m/* i (m/inc i)) 2)]
        (when-not (m/neg? w)
          (Array/aset target w (m/* 0.5 (m/+ (Array/aget target w)
                                             (if (m/< w i) 0.0 (Array/aget target (m/- w i))))))
          (recur (m/dec w)))))
    target))

(defn concordant-pairs-probabilities
  "Distribution of the number of concordant pairs (Kendall) for `n` pairs of observations without ties."
  ^doubles [^long n]
  (reduce (fn [^doubles probabilities ^long i]
            (let [size (alength probabilities)
                  target (double-array (m/+ size (m/dec i)))
                  p (m// 1.0 i)]
              (dotimes [t size]
                (let [v (m/* p (Array/aget probabilities t))]
                  (dotimes [j i]
                    (Array/aset target (m/+ t j) (m/+ v (Array/aget target (m/+ t j)))))))
              target))
          (double-array [1.0]) (range 2 (m/inc n))))

(defn squared-rank-differences-probabilities
  "Distribution of the sum of squared rank differences (Spearman) for `n` pairs of observations without ties. The time grows as `2^n`, `n` should be small."
  ^doubles [^long n]
  (let [size (m/inc (m// (m/* n (m/dec (m/* n n))) 3))
        step (fn [by-used ^long i]
               (reduce (fn [m [[^long used ^long s] ^double p]]
                         (reduce (fn [m ^long j]
                                   (update m [(m/bit-or used (m/<< 1 j)) (m/+ s (m/* (m/- i j) (m/- i j)))]
                                           (fn [v] (m/+ (double (or v 0.0)) p))))
                                 m (remove (fn [^long j] (m/bit-test used j)) (range n))))
                       {} by-used))
        target (double-array size)
        permutations (m/factorial n)]
    (doseq [[[_ ^long s] ^double c] (reduce step {[0 0] 1.0} (range n))]
      (Array/aset target s (m// c permutations)))
    target))

(defn spearman-tail
  "Edgeworth series approximation of the tail probability of the sum of squared rank differences `s` for `n` pairs of observations, the algorithm AS 89 (as R).

  Returns `P(S <= s)` when `lower?` is truthy and `P(S >= s)` otherwise."
  ^double [^double s ^long n lower?]
  (let [s (m/+ (m/rint s) (if lower? 2.0 0.0)) ;; S is even
        smax (m// (m/* n (m/dec (m/* (double n) n))) 3.0)]
    (cond
      (m/not-pos? s) (if lower? 0.0 1.0)
      (m/> s smax) (if lower? 1.0 0.0)
      :else (let [b (m// 1.0 n)
                  x (m/* (m/dec (m// (m/* 6.0 (m/dec s) b) (m/dec (m/* (double n) n)))) (m/sqrt (m/dec (double n))))
                  y (m/* x x)
                  u (m/* x b (m/+ 0.2274 (m/* b (m/+ 0.2531 (m/* 0.1745 b)))
                                  (m/* y (m/+ -0.0758 (m/* b (m/+ 0.1033 (m/* 0.3932 b)))
                                              (m/- (m/* y b (m/+ 0.0879 (m/* 0.0151 b)
                                                                 (m/- (m/* y (m/+ (m/- 0.0072 (m/* 0.0831 b))
                                                                                  (m/* y b (m/- 0.0131 (m/* 4.6e-4 y)))))))))))))
                  correction (m// u (m/exp (m/* 0.5 y)))]
              (m/constrain (if lower?
                             (m/- (r/cdf r/default-normal x) correction)
                             (m/+ (r/ccdf r/default-normal x) correction)) 0.0 1.0)))))

(defn lower-tail
  "`P(S <= s)` for the array of `probabilities`."
  ^double [^doubles probabilities ^long s]
  (loop [i (long 0) p 0.0]
    (if (or (m/> i s) (m/>= i (alength probabilities)))
      (m/min 1.0 p)
      (recur (m/inc i) (m/+ p (Array/aget probabilities i))))))

(defn upper-tail
  "`P(S >= s)` for the array of `probabilities`."
  ^double [^doubles probabilities ^long s]
  (loop [i (m/dec (alength probabilities)) p 0.0]
    (if (or (m/< i s) (m/neg? i))
      (m/min 1.0 p)
      (recur (m/dec i) (m/+ p (Array/aget probabilities i))))))

(defn quantile
  "The lowest `s` with `P(S <= s) >= p` for the array of `probabilities`."
  ^long [^doubles probabilities ^double p]
  (let [p (m/- p (m/* 10.0 m/MACHINE-EPSILON))
        size (alength probabilities)]
    (loop [i (long 0) cumulative (Array/aget probabilities 0)]
      (if (or (m/>= cumulative p) (m/== i (m/dec size)))
        i
        (let [i (m/inc i)]
          (recur i (m/+ cumulative (Array/aget probabilities i))))))))

;; order statistics of pairwise differences

(defn- count-differences
  "Number of pairs with `x - y <= v`, `xs` and `ys` ascending."
  ^long [^doubles xs ^doubles ys ^double v]
  (let [nx (alength xs) ny (alength ys)]
    (loop [i (long 0) j (long 0) total (long 0)]
      (cond
        (or (m/== i nx) (m/== j ny)) total
        (m/<= (m/- (Array/aget xs i) (Array/aget ys j)) v) (recur (m/inc i) j (m/+ total (m/- ny j)))
        :else (recur i (m/inc j) total)))))

(defn- double->position
  "Position of a double in the ascending order of all doubles, and back (an involution on the bits)."
  ^long [^double x]
  (let [b (m/double-bits (m/+ 0.0 x))]
    (if (m/neg? b) (m/- Long/MIN_VALUE b) b)))

(defn- position->double
  ^double [^long p]
  (m/bits->double (if (m/neg? p) (m/- Long/MIN_VALUE p) p)))

(defn- lowest-reaching
  "The lowest double in `[lower, upper]` for which the nondecreasing `counter` is at least `k`, found by bisection of the positions of doubles."
  ^double [counter ^double lower ^double upper ^long k]
  (if (m/>= (long (counter lower)) k)
    lower
    (loop [lo (double->position lower) hi (double->position upper)]
      (let [mid (m/long-add (m/>> lo 1) (m/>> hi 1) (m/bit-and lo hi 1))]
        (cond
          (or (m/<= mid lo) (m/>= mid hi)) (position->double hi)
          (m/>= (long (counter (position->double mid))) k) (recur lo mid)
          :else (recur mid hi))))))

(defn kth-difference
  "The `k`-th lowest (from 1) of all the differences `x - y`, `xs` and `ys` ascending. Takes linear memory."
  ^double [^doubles xs ^doubles ys ^long k]
  (lowest-reaching (fn [v] (count-differences xs ys v))
                   (m/- (Array/aget xs 0) (Array/aget ys (m/dec (alength ys))))
                   (m/- (Array/aget xs (m/dec (alength xs))) (Array/aget ys 0))
                   k))

(defn kth-walsh-average
  "The `k`-th lowest (from 1) of the averages `(x_i + x_j) / 2`, `i <= j`, `xs` ascending. Takes linear memory."
  ^double [^doubles xs ^long k]
  (let [n (alength xs)
        negated (double-array (map (fn [^double x] (m/- x)) (reverse xs)))
        ;; ordered pairs count twice except for the n pairs of an element with itself
        counter (fn [^double v]
                  (m// (m/+ (count-differences xs negated v)
                            (long (areduce xs i c (long 0) (if (m/<= (m/* 2.0 (Array/aget xs i)) v) (m/inc c) c)))) 2))]
    (m/* 0.5 (lowest-reaching counter (m/* 2.0 (Array/aget xs 0)) (m/* 2.0 (Array/aget xs (m/dec n))) k))))
