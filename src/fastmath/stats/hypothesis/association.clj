(ns ^:no-doc fastmath.stats.hypothesis.association
  "Tests of correlation."
  (:require [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.random :as r]
            [fastmath.stats.descriptive :refer [sum]]
            [fastmath.stats.correlation :refer [kendall-correlation pearson-correlation spearman-correlation]]
            [fastmath.stats.ranks :as ranks :refer [tie-sizes unify-zeros]]
            [fastmath.stats.hypothesis.common :refer [known-sides p-value require-equal-sizes sides-case test-options two-sided-tails]]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defn- pearson-test
  [^double r ^long n sides ^double alpha]
  (let [df (m/- n 2)
        t (m// (m/* r (m/sqrt df)) (m/sqrt (m/* (m/- 1.0 r) (m/inc r))))
        [below above] (two-sided-tails sides alpha)
        bound (fn [^double tail ^double sign]
                (if (m/zero? tail) sign
                    (m/tanh (m/+ (m/atanh r) (m// (m/* sign (double (r/icdf r/default-normal (m/- 1.0 tail))))
                                                  (m/sqrt (m/- n 3)))))))]
    {:stat t :t t :df df
     :p-value (if (or (m/< n 3) (m/nan? t)) ##NaN (p-value (r/distribution :t {:degrees-of-freedom df}) t sides))
     :confidence-interval (cond (or (m/< n 3) (m/nan? r)) [##NaN ##NaN]
                                (m/== n 3) [-1.0 1.0]
                                :else [(bound below -1.0) (bound above 1.0)])
     :alpha alpha :level (m/- 1.0 alpha)}))

(defn- spearman-test
  [^double rho ^long n sides ties?]
  (let [cubes (m/- (m/cb (double n)) n)
        s (m// (m/* cubes (m/- 1.0 rho)) 6.0)
        exact? (and (not ties?) (m/< n 10))
        tail (cond
               exact? (let [probabilities (ranks/squared-rank-differences-probabilities n)
                            s (long (m/rint s))]
                        (fn [lower?] (if lower? (ranks/lower-tail probabilities s) (ranks/upper-tail probabilities s))))
               (and (not ties?) (m/<= n 1290)) (fn [lower?] (ranks/spearman-tail s n lower?))
               :else (let [d (r/distribution :t {:degrees-of-freedom (m/- n 2)})
                           t (m// rho (m/sqrt (m// (m/* (m/- 1.0 rho) (m/inc rho)) (m/- n 2))))]
                       (fn [lower?] (if lower? (r/ccdf d t) (r/cdf d t)))))]
    ;; a small sum of squared differences is a positive correlation
    {:stat s :exact? exact?
     :p-value (sides-case sides
                          (m/min 1.0 (m/* 2.0 (double (tail (m/not-neg? rho)))))
                          (tail true)
                          (tail false))}))

(defn- kendall-test
  [^double tau ^long n sides [xs ys ties?]]
  (let [pairs (m/* 0.5 n (m/dec n))]
    (if (and (not ties?) (m/< n 50))
      (let [probabilities (ranks/concordant-pairs-probabilities n)
            concordant (long (m/rint (m/* 0.5 (m/inc tau) pairs)))
            lower (ranks/lower-tail probabilities concordant)
            upper (ranks/upper-tail probabilities concordant)]
        {:stat concordant :exact? true
         :p-value (sides-case sides (m/min 1.0 (m/* 2.0 (m/min lower upper))) upper lower)})
      (let [total (fn [xs f] (sum (map (comp f double) (tie-sizes xs))))
            product (fn ^double [f] (m/* (double (total xs f)) (double (total ys f))))
            ordered-pairs (fn ^double [^double t] (m/* t (m/dec t)))
            triples (fn ^double [^double t] (m/* t (m/dec t) (m/- t 2.0)))
            weighted (fn ^double [^double t] (m/* t (m/dec t) (m/+ 5.0 (m/* 2.0 t))))
            s (m/* tau (m/sqrt (m/* (m/- pairs (m/* 0.5 (double (total xs ordered-pairs))))
                                    (m/- pairs (m/* 0.5 (double (total ys ordered-pairs)))))))
            variance (m/+ (m// (m/- (double (weighted n)) (double (total xs weighted)) (double (total ys weighted))) 18.0)
                          (m// (double (product ordered-pairs)) (m/* 2.0 (double (ordered-pairs n))))
                          (m// (double (product triples)) (m/* 9.0 (double (triples n)))))
            z (m// s (m/sqrt variance))]
        {:stat z :exact? false :p-value (p-value r/default-normal z sides)}))))

(defn correlation-test
  "Performs a test of association between two paired sequences.

  The null hypothesis is that the correlation coefficient is 0.

  Parameters:

  - `xs`, `ys` (sequences of numbers): Paired observations, at least 3 pairs. Throws `ex-info` for sequences of different sizes.
  - `params` (map, optional):
    - `:method` (keyword, default `:pearson`): The coefficient: `:pearson`, `:spearman` or `:kendall`. Throws `ex-info` for other values.
    - `:sides` (keyword, default `:two-sided`): The alternative hypothesis: `:two-sided`, `:one-sided-greater` (positive correlation) or `:one-sided-less`. See [[p-value]] for other names.
    - `:alpha` (double, default `0.05`): Significance level of the confidence interval (`:pearson` only). Throws `ex-info` unless it is between 0 and 1.

  Returns a map containing:

  - `:estimate`: The correlation coefficient.
  - `:p-value`: The p-value, the same as in R.
  - `:stat`: The test statistic:
    - `:pearson`: t with `:df` degrees of freedom, also under `:t`.
    - `:spearman`: The sum of the squared differences of ranks.
    - `:kendall`: The number of concordant pairs when `:exact?`, the standardized value (z) otherwise.
  - `:exact?`: Tells if the exact null distribution is used: without ties, below 10 pairs for `:spearman` and below 50 for `:kendall` (not present for `:pearson`). Otherwise `:spearman` uses the Edgeworth series up to 1290 pairs without ties and the t distribution, `:kendall` the normal distribution with a variance corrected for ties.
  - `:df`, `:confidence-interval`, `:alpha`, `:level`: Only for `:pearson`. The interval is based on the Fisher transformation and is `[-1.0 1.0]` for 3 pairs.
  - `:n`: Number of pairs.
  - `:method`, `:sides`: Options used.

  The estimate and the p-value are `NaN` for less than 3 pairs, for a constant sequence and for data with `NaN`.

  See also [[correlation]], [[pearson-correlation]], [[spearman-correlation]], [[kendall-correlation]]."
  ([xs ys] (correlation-test xs ys {}))
  ([xs ys params]
   (let [{:keys [method sides ^double alpha]
          :or {method :pearson sides :two-sided}} (test-options params)
         n (count xs)
         sides (known-sides sides :two-sided)
         method (or method :pearson)
         xs (unify-zeros xs)
         ys (unify-zeros ys)]
     (when-not (#{:pearson :spearman :kendall} method)
       (opts/invalid-option! :method method "one of :pearson, :spearman, :kendall"))
     (require-equal-sizes [xs ys])
     (let [undefined? (or (m/< n 3) (some m/nan? xs) (some m/nan? ys))
           estimate (if undefined? ##NaN
                        (double (case method
                                  :pearson (m/constrain (pearson-correlation xs ys) -1.0 1.0)
                                  :spearman (m/constrain (spearman-correlation xs ys) -1.0 1.0)
                                  :kendall (kendall-correlation xs ys))))
           ties? (boolean (or (seq (tie-sizes xs)) (seq (tie-sizes ys))))]
       (merge (cond
                (= method :pearson) (pearson-test estimate n sides alpha)
                (m/nan? estimate) {:stat ##NaN :exact? false :p-value ##NaN}
                (= method :spearman) (spearman-test estimate n sides ties?)
                :else (kendall-test estimate n sides [xs ys ties?]))
              {:estimate estimate :n n :method method :sides sides})))))
