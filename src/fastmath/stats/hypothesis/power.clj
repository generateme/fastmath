(ns ^:no-doc fastmath.stats.hypothesis.power
  "Power analysis."
  (:require [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.random :as r]
            [fastmath.solver :as solver]
            [fastmath.stats.noncentral :as noncentral]
            [fastmath.stats.hypothesis.common :refer [known-sides sides-case]]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

;; power

(defn- t-power
  ^double [sides ^double alpha ^double df ^double ncp]
  (let [critical (fn ^double [^double tail] (r/icdf (r/distribution :t {:degrees-of-freedom df}) (m/- 1.0 tail)))]
    (sides-case sides
                (let [c (double (critical (m/* 0.5 alpha)))]
                  (m/+ (noncentral/t-upper-tail c df ncp) (noncentral/t-upper-tail c df (m/- ncp))))
                (noncentral/t-upper-tail (critical alpha) df ncp)
                (noncentral/t-upper-tail (critical alpha) df (m/- ncp)))))

(defn- correlation-power
  "Power by the Fisher transformation with a bias correction, as in the R package pwr."
  ^double [sides ^double alpha ^double n ^double r]
  (let [d (r/distribution :t {:degrees-of-freedom (m/- n 2.0)})
        z (m/+ (m/atanh r) (m// r (m/* 2.0 (m/dec n))))
        tail (fn ^double [^double alpha ^double z]
               (let [t (double (r/icdf d (m/- 1.0 alpha)))
                     critical (if (m/inf? t) (m/signum t) (m// t (m/hypot-sqrt t (m/sqrt (m/- n 2.0)))))]
                 (r/cdf r/default-normal (m/* (m/- z (m/atanh critical)) (m/sqrt (m/- n 3.0))))))]
    (sides-case sides
                (m/+ (double (tail (m/* 0.5 alpha) z)) (double (tail (m/* 0.5 alpha) (m/- z))))
                (tail alpha z)
                (tail alpha (m/- z)))))

(def ^{:private true :doc "Test -> `:power` as a function of the options, the sides and `[n effect-size alpha]`, the lowest `:n`, the highest `:effect-size`, a `:required` option; `:sides?` tells if the sides apply."}
  power-functions
  (let [one-sample {:lowest-n 2.0 :highest-effect-size ##Inf :sides? true
                    :power (fn [_ sides [^double n ^double d alpha]] (t-power sides alpha (m/dec n) (m/* d (m/sqrt n))))}]
    {:t-one-sample one-sample
     :t-paired one-sample
     :t-two-samples {:lowest-n 2.0 :highest-effect-size ##Inf :sides? true
                     :power (fn [_ sides [^double n ^double d alpha]]
                              (t-power sides alpha (m/* 2.0 (m/dec n)) (m/* d (m/sqrt (m/* 0.5 n)))))}
     :correlation {:lowest-n 4.0 :highest-effect-size 1.0 :sides? true
                   :power (fn [_ sides [n r alpha]] (correlation-power sides alpha n r))}
     :anova {:lowest-n 2.0 :highest-effect-size ##Inf :required :k
             :power (fn [{:keys [^double k]} _ [^double n ^double f ^double alpha]]
                      (let [df1 (m/dec k)
                            df2 (m/* k (m/dec n))
                            d (r/distribution :f {:numerator-degrees-of-freedom df1 :denominator-degrees-of-freedom df2})]
                        (noncentral/f-upper-tail (r/icdf d (m/- 1.0 alpha)) df1 df2 (m/* n k f f))))}
     :chisq {:lowest-n 1.0 :highest-effect-size ##Inf :required :df
             :power (fn [{:keys [^double df]} _ [^double n ^double w ^double alpha]]
                      (let [d (r/distribution :chi-squared {:degrees-of-freedom df})]
                        (noncentral/chi-squared-upper-tail (r/icdf d (m/- 1.0 alpha)) df (m/* n w w))))}}))

(defn- solve-increasing
  "The lowest argument from `lower` at which nondecreasing `f` reaches `target`, `NaN` when it is not reached up to `upper`. The search starts with the interval of the width `step`."
  ^double [f ^double target [^double lower ^double upper] ^double step]
  (let [g (fn [^double x] (m/- (double (f x)) target))]
    (if (m/not-neg? (double (g lower)))
      lower
      (loop [a lower step step]
        (let [b (m/min upper (m/+ lower step))]
          (cond
            (m/not-neg? (double (g b))) (solver/find-root g a b {:absolute-accuracy 1.0e-14})
            (m/>= b upper) ##NaN
            :else (recur b (m/* 2.0 step))))))))

(defn power-analysis
  "Finds the sample size, the effect size, the significance level or the power of a test, given the other three.

  Parameters:

  - `test` (keyword): The test and its effect size:
    - `:t-one-sample`, `:t-paired`: One-sample and paired t-test, Cohen's d (of the differences).
    - `:t-two-samples`: Two-sample t-test with equal variances and equal sizes, Cohen's d.
    - `:anova`: One-way ANOVA with `:k` groups of equal sizes, Cohen's f.
    - `:chisq`: Chi-squared test with `:df` degrees of freedom, Cohen's w.
    - `:correlation`: Test of the Pearson correlation, r (approximation based on the Fisher transformation).
  - `params` (map): Three of the following four options, the missing (or `nil`) one is found:
    - `:n`: Sample size: observations for `:t-one-sample` and `:chisq`, pairs for `:t-paired` and `:correlation`, observations in one group for `:t-two-samples` and `:anova`. At least 2, 4 for `:correlation`, 1 for `:chisq`.
    - `:effect-size`: The effect size, see above.
    - `:power`: Probability of rejecting the null hypothesis for this effect size, between 0 and 1.
    - `:alpha`: Significance level, between 0 and 1. It is `0.05` when another option is missing too.
    - `:sides` (keyword, default `:two-sided`): The alternative hypothesis of the t and correlation tests: `:two-sided`, `:one-sided-greater` or `:one-sided-less`. See [[p-value]] for other names.
    - `:k` (number of groups) is required by `:anova`, `:df` by `:chisq`.

  Returns a map with all the options, including the found one, and `:test`.

  - `:n` is not rounded, round it up to reach the power. It is the lowest allowed size when that one is enough.
  - `:effect-size` is nonnegative, for `:one-sided-less` nonpositive.
  - The value is `NaN` when no value gives the requested power, for example for a power below `alpha`, for the effect size 0 or for one of the wrong sign.

  Throws `ex-info` for an unknown test, for an invalid or a missing option and when nothing is missing.

  See also [[cohens-d]], [[anova-cohens-f]], [[cohens-w]], [[t-test-two-samples]], [[one-way-anova-test]], [[chisq-test]], [[correlation-test]]."
  [test {:keys [n effect-size alpha power sides] :as params}]
  (let [{:keys [^double lowest-n ^double highest-effect-size sides? required] power-of :power}
        (or (power-functions test) (opts/invalid-option! :test test (str "one of " (sort (keys power-functions)))))
        alpha (if (some nil? [n effect-size power]) (or alpha 0.05) alpha)
        missing (filter (fn [[_ v]] (nil? v)) {:n n :effect-size effect-size :alpha alpha :power power})
        sides (known-sides sides :two-sided)
        check (fn [option v valid? expected]
                (when-not (or (nil? v) (and (number? v) (valid? (double v)))) (opts/invalid-option! option v expected)))
        inside? (fn [^double v] (m/< 0.0 v 1.0))]
    (when (m/not== 1 (count missing))
      (opts/invalid-option! :params (select-keys params [:n :effect-size :alpha :power]) "exactly one missing option"))
    (check :n n (fn [^double v] (and (m/>= v lowest-n) (m/valid-double? v))) (str "a number not lower than " (long lowest-n)))
    (check :alpha alpha inside? "a number between 0 and 1")
    (check :power power inside? "a number between 0 and 1")
    (check :effect-size effect-size (fn [^double v] (and (m/valid-double? v) (or (m/inf? highest-effect-size) (m/< (m/abs v) highest-effect-size))))
           "a finite number, between -1 and 1 for a correlation")
    (when required
      (when-not (params required) (opts/invalid-option! required nil "a number"))
      (check required (params required) (fn [^double v] (and (m/valid-double? v) (m/>= v (if (= required :k) 2.0 1.0))))
             (if (= required :k) "at least 2 groups" "a number not lower than 1")))
    (let [f (fn [n effect-size alpha] (power-of params sides [n effect-size alpha]))
          unreachable? (and power alpha (m/< (double power) (double alpha)))
          found (case (ffirst missing)
                  :power {:power (f n effect-size alpha)}
                  :n {:n (if unreachable? ##NaN
                             (solve-increasing (fn [n] (f n effect-size alpha)) power [lowest-n 1.0e10] 4.0))}
                  :alpha {:alpha (solve-increasing (fn [alpha] (f n effect-size alpha)) power [0.0 1.0] 1.0)}
                  :effect-size {:effect-size (let [direction (sides-case sides 1.0 1.0 -1.0)]
                                               (if unreachable? ##NaN
                                                   (m/* direction (solve-increasing (fn [^double es] (f n (m/* direction es) alpha)) power
                                                                                    [0.0 (m/min 1.0e10 (m/prev-double highest-effect-size))]
                                                                                    (m// 0.5 (m/sqrt (double n)))))))})]
      (merge {:test test}
             (when sides? {:sides sides})
             (when required {required (params required)})
             {:n n :effect-size effect-size :alpha alpha :power power}
             found))))
