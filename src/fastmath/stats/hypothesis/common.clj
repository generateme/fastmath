(ns ^:no-doc fastmath.stats.hypothesis.common
  "Sides, p-values and helpers shared by the hypothesis tests."
  (:require [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.random :as r]
            [fastmath.solver :as solver]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(def ^{:doc "Every accepted name of a side, mapped to its canonical name."} canonical-sides
  {:two-sided :two-sided :both :two-sided
   :one-sided-greater :one-sided-greater :greater :one-sided-greater :right :one-sided-greater
   :one-sided-less :one-sided-less :less :one-sided-less :left :one-sided-less :one-sided :one-sided-less})

(defn known-sides
  "Returns `sides` when it is an accepted name, `default` otherwise (also for `nil`)."
  [sides default]
  (if (contains? canonical-sides sides) sides default))

(defmacro sides-case
  "Selects the form for `sides`, a name accepted by `known-sides`."
  [sides both right left]
  `(case (canonical-sides ~sides)
     :two-sided ~both
     :one-sided-greater ~right
     :one-sided-less ~left))

(defn p-value
  "Calculates the p-value for a given test statistic based on a reference probability distribution.

  The p-value represents the probability of observing a test statistic as extreme as,
  or more extreme than, the provided `stat`, assuming the null hypothesis is true
  (where the null hypothesis implies `stat` follows the given `distribution`).

  Parameters:

  - `distribution` (distribution object, optional): The probability distribution object
    (from `fastmath.random`) that the test statistic follows under the null
    hypothesis. Defaults to the standard normal distribution (`fastmath.random/default-normal`)
    if omitted.
  - `stat` (double): The observed value of the test statistic.
  - `sides` (keyword, optional): Specifies the type of alternative hypothesis and
    how 'extremeness' is defined. Defaults to `:two-sided`.
    - `:two-sided` or `:both`: Alternative hypothesis is that the true parameter is
      different from the null value (tests for extremeness in either tail).
      Calculates `2 * min(CDF(stat), CCDF(stat))` (adjusted for discrete).
    - `:one-sided-greater`, `:greater` or `:right`: Alternative hypothesis is that the true
      parameter is greater than the null value (tests for extremeness in the right tail).
      Calculates `CCDF(stat)` (adjusted for discrete).
    - `:one-sided-less`, `:less`, `:left`, or `:one-sided`: Alternative hypothesis is that the true
      parameter is less than the null value (tests for extremeness in the left tail).
      Calculates `CDF(stat)`.

  All the tests accept the same names of sides. An unknown name or `nil` selects the default of the given test.

  Note: For discrete distributions, a continuity correction (`stat - 1` for CCDF calculations)
  is applied when calculating right-tail or two-tail probabilities involving the
  upper tail. This ensures the probability mass *at* the statistic value is correctly
  accounted for.

  Returns the calculated p-value (a double between 0.0 and 1.0)."
  ([^double stat] (p-value r/default-normal stat))
  ([distribution ^double stat] (p-value distribution stat :two-sided))
  ([distribution ^double stat sides]
   (let [sides (known-sides sides :two-sided)
         stat2 (if (r/continuous? distribution) stat (m/dec stat))]
     (sides-case sides
                 (m/min 1.0 (m/* 2.0 (m/min (r/cdf distribution stat)
                                            (r/ccdf distribution stat2))))
                 (r/ccdf distribution stat2)
                 (r/cdf distribution stat)))))

;; helpers of the tests

(defn test-options
  "Options of a test or a confidence interval, a `nil` option is a missing one. Throws `ex-info` for `:alpha` which is not between 0 and 1."
  [params]
  (let [{:keys [alpha] :as options} (opts/drop-nil-options params)]
    (when-not (or (nil? alpha) (and (number? alpha) (m/< 0.0 (double alpha) 1.0)))
      (opts/invalid-option! :alpha alpha "a number between 0 and 1"))
    options))

(defn root-around
  "The argument at which monotone `f` equals `target`, searched from `x0` in both directions."
  ^double [f ^double x0 ^double target]
  (let [g (fn [^double x] (m/- (double (f x)) target))
        [a b] (solver/find-bracket g x0 {:step (m/max 1.0 (m/* 0.1 (m/abs x0)))})]
    (solver/find-root g a b {:absolute-accuracy 1.0e-12})))

(defn require-equal-sizes
  "Throws `ex-info` when the sizes of `groups` differ."
  [groups]
  (let [sizes (map count groups)]
    (when (some (fn [^long size] (m/not== size (long (first sizes)))) sizes)
      (throw (ex-info "All the groups should have the same length." {:sizes (vec sizes)})))))

(defn two-sided-tails
  "Probabilities left by an interval below and above it."
  [sides ^double alpha]
  (sides-case sides [(m/* 0.5 alpha) (m/* 0.5 alpha)] [alpha 0.0] [0.0 alpha]))
