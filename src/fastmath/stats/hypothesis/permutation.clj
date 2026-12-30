(ns ^:no-doc fastmath.stats.hypothesis.permutation
  "Permutation tests."
  (:require [clojure.math.combinatorics :as combo]
            [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.random :as r]
            [fastmath.stats.hypothesis.common :refer [known-sides require-equal-sizes sides-case]]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

;; permutation test

(defn- shuffle-items
  [items rng]
  (let [target (object-array items)]
    (loop [i (m/dec (alength target))]
      (when (m/pos? i)
        (let [j (long (r/irandom rng (m/inc i)))
              item (aget target i)]
          (aset target i (aget target j))
          (aset target j item)
          (recur (m/dec i)))))
    (vec target)))

(defn- split-by-sizes
  [items sizes]
  (mapv (fn [^long start ^long size] (subvec items start (m/long-add start size))) (reductions m/+ 0 (butlast sizes)) sizes))

(defn- all-splits
  "All the assignments of `items` to groups of given `sizes`."
  [items sizes]
  (let [no-groups (vec (repeat (count sizes) []))]
    (map (fn [groups] (reduce (fn [split [group item]] (update split group conj item)) no-groups (map vector groups items)))
         (combo/permutations (mapcat repeat sizes (range))))))

(defn- all-block-orders
  "All the combinations of orders of values within `blocks`."
  [blocks]
  (->> (map (fn [block] (map (partial mapv block) (combo/permutations (range (count block))))) blocks)
       (apply combo/cartesian-product)))

(defn permutation-test
  "Performs a permutation test for any statistic of two or more groups.

  The null hypothesis is that the group does not matter: the values are exchangeable between the groups. The statistic is compared with its values for permuted data, no distribution is assumed.

  Parameters:

  - `groups` (sequence of sequences): The groups.
  - `statistic` (function): Called with a vector of groups, returns a number, e.g. [[cohens-d]] or `(fn [[xs ys]] (- (mean xs) (mean ys)))`.
  - `params` (map, optional):
    - `:sides` (keyword, default `:two-sided`): Which values of the statistic are extreme: `:two-sided`, `:one-sided-greater` or `:one-sided-less`. Use `:one-sided-greater` for a statistic which grows with any difference, such as F. See [[p-value]] for other names.
    - `:samples` (long, default `9999`): Maximal number of permutations. When all the different permutations do not exceed it, each of them is used once and the test is exact. Otherwise `:samples` random ones are drawn.
    - `:paired?` (boolean, default `false`): Values at the same position belong to one subject and are permuted within the subject only. Throws `ex-info` for groups of different sizes.
    - `:rng` (random number generator, optional): A seeded one makes the result reproducible. Defaults to a new generator.

  Returns a map containing:

  - `:stat`: Value of the statistic for `groups`.
  - `:p-value`: Proportion of the permutations at least as extreme as the data, for `:two-sided` twice the smaller of both one-sided proportions. The data count as one of the permutations, so the p-value is never 0.
  - `:permutations`: Number of permutations used.
  - `:exact?`: Tells if all the permutations were used.
  - `:paired?`, `:sides`: Options used.

  The p-value is `NaN` when the statistic is `NaN` for the data or for any permutation.

  It is not a test of correlation: values are moved between the groups, not paired in a new way.

  See also [[mann-whitney-test]], [[wilcoxon-test]], [[t-test-two-samples]]."
  ([groups statistic] (permutation-test groups statistic {}))
  ([groups statistic params]
   (let [{:keys [sides ^long samples paired? rng]
          :or {sides :two-sided samples 9999 paired? false}} (opts/drop-nil-options params)
         sides (known-sides sides :two-sided)
         groups (mapv vec groups)
         sizes (mapv count groups)
         _ (when (m/not-pos? samples) (opts/invalid-option! :samples samples "a positive integer"))
         _ (when paired? (require-equal-sizes groups))
         rng (r/ensure-rng rng)
         items (into [] cat groups)
         blocks (when paired? (apply mapv vector groups))
         unblock (fn [blocks] (if (seq blocks) (apply mapv vector blocks) groups))
         different (double (if paired?
                             (m/pow (m/factorial (count groups)) (count blocks))
                             (reduce m/* 1.0 (map (fn [^long total ^long size] (m/combinations total size))
                                                  (reductions m/+ sizes) sizes))))
         exact? (m/<= different samples)
         permuted (cond
                    (and exact? paired?) (map unblock (all-block-orders blocks))
                    exact? (all-splits items sizes)
                    paired? (repeatedly samples (fn [] (unblock (mapv (fn [block] (shuffle-items block rng)) blocks))))
                    :else (repeatedly samples (fn [] (split-by-sizes (shuffle-items items rng) sizes))))
         stat (double (statistic groups))
         tolerance (m/* 100.0 m/MACHINE-EPSILON (m/abs stat)) ;; equal statistics differ by rounding, as in scipy
         [^long below ^long above ^long total undefined?]
         (reduce (fn [[^long below ^long above ^long total] permutation]
                   (let [s (double (statistic permutation))]
                     (if (m/nan? s)
                       (reduced [0 0 1 true])
                       [(if (m/<= s (m/+ stat tolerance)) (m/inc below) below)
                        (if (m/>= s (m/- stat tolerance)) (m/inc above) above)
                        (m/inc total) false])))
                 [0 0 0 false] permuted)
         proportion (fn ^double [^long c] (if exact? (m// c (double total)) (m// (m/inc c) (m/inc (double total)))))]
     {:stat stat
      :p-value (if (or undefined? (m/nan? stat))
                 ##NaN
                 (sides-case sides
                             (m/min 1.0 (m/* 2.0 (double (proportion (m/min below above)))))
                             (proportion above)
                             (proportion below)))
      :permutations (if exact? (long different) samples)
      :exact? exact?
      :paired? (boolean paired?)
      :sides sides})))
