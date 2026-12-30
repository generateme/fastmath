(ns ^:no-doc fastmath.stats.hypothesis.anova
  "One-way analysis of variance."
  (:require [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.random :as r]
            [fastmath.vector :as v]
            [fastmath.stats.descriptive :refer [mean sum variance]]
            [fastmath.stats.hypothesis.common :refer [known-sides p-value]]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defn anova
  "Sums and means of squares of the one-way analysis of variance."
  [xss]
  (let [Ni (map count xss)
        Zi (map mean xss)
        Z (m// (sum (mapcat identity xss)) (sum Ni))
        SSt (sum (map (fn [^double n ^double z]
                        (m/* n (m/sq (m/- z Z)))) Ni Zi))
        SSe (sum (map (fn [xs ^double zi]
                        (v/magsq (map (fn [^double v]
                                        (m/- v zi)) xs))) xss Zi))
        k (count Ni)
        DFt (m/dec k)
        DFe (m/- (sum Ni) k)
        MSe (m// SSe DFe)]
    {:n Ni :SSt SSt :SSe SSe :DFt DFt :DFe (long DFe) :MSt (m// SSt DFt) :MSe MSe}))

;;

(defn update-f-p-value
  "Adds the F statistic of the analysis of variance `aov` and its p-value."
  [{:keys [DFt DFe ^double MSt ^double MSe] :as aov} sides]
  (let [sides (known-sides sides :one-sided-greater)
        F (m// MSt MSe)
        distr (r/distribution :f {:numerator-degrees-of-freedom DFt
                                  :denominator-degrees-of-freedom DFe})]
    (assoc aov
           :F F :df [DFt DFe] :stat F
           :sides sides
           :p-value (p-value distr F sides))))

(defn- welch-anova
  "F statistic of Welch's test as the ratio of `:MSt` and `:MSe`, together with its degrees of freedom."
  [xss]
  (let [n (map count xss)
        k (count xss)
        k- (m/dec k)
        means (map mean xss)
        weights (map (fn [^long n xs] (if (m/> n 1) (m// n (variance xs)) ##NaN)) n xss)
        total (sum weights)
        center (mean means weights)
        imbalance (m// (sum (map (fn [^double w ^long n] (m// (m/sq (m/- 1.0 (m// w total))) (m/dec n))) weights n))
                       (m/dec (m/* (double k) k)))]
    {:n n
     :DFt k-
     :DFe (m// (m/* 3.0 imbalance))
     :MSt (m// (sum (map (fn [^double w ^double mn] (m/* w (m/sq (m/- mn center)))) weights means)) k-)
     :MSe (m/inc (m/* 2.0 (m/- k 2) imbalance))}))

(defn one-way-anova-test
  "Performs a one-way analysis of variance (ANOVA) test.

  ANOVA tests the null hypothesis that the means of two or more independent groups
  are equal. It assumes that the data within each group are normally distributed
  and have equal variances.

  Parameters:

  - `xss` (sequence of sequences): A collection where each element is a sequence
    representing a group of observations.
  - `params` (map, optional): Options map with the following key:
    - `:sides` (keyword, default `:one-sided-greater`): Alternative hypothesis side for the F-test.
      Possible values: `:one-sided-greater`, `:one-sided-less`, `:two-sided`.
    - `:equal-variances?` (boolean, default `true`): When `false`, Welch's test is performed. It does not assume equal variances and needs at least two different values in each group (the result is `NaN` otherwise).

  Returns a map containing:

  - `:F`: The F-statistic for the test.
  - `:stat`: Alias for `:F`.
  - `:p-value`: The p-value for the test.
  - `:df`: Degrees of freedom for the F-statistic ([DFt, DFe]).
  - `:n`: Sequence of sample sizes for each group.
  - `:SSt`: Sum of squares between groups (treatment).
  - `:SSe`: Sum of squares within groups (error).
  - `:DFt`: Degrees of freedom between groups.
  - `:DFe`: Degrees of freedom within groups.
  - `:MSt`: Mean square between groups.
  - `:MSe`: Mean square within groups.
  - `:sides`: Test side used.
  - `:equal-variances?`: The variance assumption used.

  Welch's test returns no sums and means of squares (`:SSt`, `:SSe`, `:MSt`, `:MSe`) and its `:DFe` is a fraction.

  See also [[tukey-hsd-test]], [[anova-eta-sq-ci]], [[kruskal-test]]."
  ([xss] (one-way-anova-test xss {}))
  ([xss params]
   (let [{:keys [sides equal-variances?]
          :or {sides :one-sided-greater equal-variances? true}} (opts/drop-nil-options params)]
     (assoc (if equal-variances?
              (update-f-p-value (anova xss) sides)
              (-> (welch-anova xss) (update-f-p-value sides) (dissoc :MSt :MSe)))
            :equal-variances? (boolean equal-variances?)))))
