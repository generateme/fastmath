(ns ^:no-doc fastmath.stats.contingency
  "Contingency tables, measures of association and agreement."
  (:require [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.vector :as v]
            [fastmath.stats.descriptive :refer [sum]]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

;;

(defn contingency-table
  "Creates a frequency map (contingency table) from one or more sequences.

  If one sequence `xs` is provided, it returns a simple frequency map of the values
  in `xs`.

  If multiple sequences `s1, s2, ..., sn` are provided, it creates a contingency table
  of the tuples formed by the corresponding elements `[s1_i, s2_i, ..., sn_i]` at
  each index `i`. The returned map keys are these tuples, and values are their
  frequencies.

  Parameters:

  - `seqs` (one or more sequences): The input sequences. All sequences should ideally
    have the same length, as elements are paired by index.

  Returns a map where keys represent unique combinations of values (or single values
  if only one sequence is input) and values are the counts of these combinations.

  See also [[rows->contingency-table]], [[contingency-table->marginals]]."
  [& seqs]
  (if (= 1 (count seqs))
    (frequencies (first seqs))
    (frequencies (apply map vector seqs))))

(defn rows->contingency-table
  "Converts a sequence of sequences (representing rows of counts) into a map-based contingency table.

  This function takes a collection where each inner sequence is treated as a row
  of counts in a grid or matrix. It transforms this matrix representation into a
  map where keys are `[row-index, column-index]` tuples and values are the
  non-zero counts at that intersection.

  This is particularly useful for converting structured count data, like the
  output of some grouping or tabulation processes, into a format suitable for
  functions expecting a contingency table map (like `contingency-table->marginals`
  or chi-squared tests).

  Parameters:

  - `xss` (sequence of sequences of numbers): A collection where each inner
    sequence `xs_i` contains counts for row `i`. Values within `xs_i` are
    interpreted as counts for columns `0, 1, ...`.

  Returns a map where keys are `[row-index, column-index]` vectors and values
  are the corresponding non-zero counts from the input matrix. Zero counts are
  omitted from the output map.

  See also [[contingency-table]] (for building tables from raw data), [[contingency-table->marginals]]."
  [xss]
  (->> (for [[row-id row] (map-indexed vector xss)
             [col-id ^long val] (map-indexed vector row)
             :when (not (m/zero? val))]
         [[row-id col-id] val])
       (into {})))

(defn- ct-marginals-sum
  [m]
  (->> (map (fn [[k v]]
              [k (sum (map second v))]) m)
       (sort-by first)))

(defn infer-ct
  "Contingency table as a map, given as a map or rows."
  [ct]
  (if (map? ct) ct (rows->contingency-table ct)))

(defn contingency-table->marginals
  "Calculates marginal sums (row and column totals) and the grand total from a contingency table.

  A contingency table represents the frequency distribution of observations for two or
  more categorical variables. This function summarizes these frequencies along the
  rows and columns.

  The function accepts two main input formats for the contingency table:

  1.  A map where keys are `[row-index, column-index]` tuples and values are counts (e.g., `{[0 0] 10, [0 1] 5, [1 0] 3, [1 1] 12}`). This format is produced by [[contingency-table]] when given multiple sequences or by [[rows->contingency-table]].
  2.  A sequence of sequences representing the rows of the table, where each inner sequence contains counts for the columns in that row (e.g., `[[10 5] [3 12]]`). The function internally converts this format to the map format.

  Parameters:

  - `ct` (map or sequence of sequences): The contingency table input.

  Returns a map containing:

  - `:rows`: A sequence of `[row-index, row-total]` pairs.
  - `:cols`: A sequence of `[column-index, column-total]` pairs.
  - `:n`: The grand total of all counts in the table.
  - `:diag`: A sequence of `[[index, index], count]` pairs for cells on the diagonal
    (where row index equals column index). This is useful for square tables like
    confusion matrices.

  See also [[contingency-table]], [[rows->contingency-table]]."
  [ct]
  (let [ct (infer-ct ct)
        rows (ct-marginals-sum (group-by ffirst ct))
        cols (ct-marginals-sum (group-by (comp second first) ct))
        n (sum (vals ct))
        diag (filter (fn [[[a b]]] (= a b)) ct)]
    {:rows rows :cols cols :n n :diag diag}))

(defn- aligned-marginals
  "Marginal totals of a table of two ratings of the same items, over the categories of both ratings.

  `:rows` and `:cols` hold one total per category in the same order, `0` for a category used by one rating only."
  [ct]
  (let [{:keys [rows cols n diag]} (contingency-table->marginals ct)
        row-totals (into {} rows)
        col-totals (into {} cols)
        categories (distinct (concat (map first rows) (map first cols)))
        totals (fn [m] (map #(double (get m % 0.0)) categories))]
    {:rows (totals row-totals) :cols (totals col-totals) :n n :agreed (sum (map second diag))}))

(defn power-divergence
  "Power divergence statistic of the pairs of `observed` and `expected` counts with equal totals.

  The textbook form `2 / (lambda (lambda + 1)) sum(o ((o / e)^lambda - 1))` is `0/0` at `lambda` equal to 0 and -1. Because the totals are equal it can be written with only one of the two factors in the denominator, `(x^p - 1) / p` being `log(x)` at `p = 0`; the form weighted by the observed counts is used above -0.5, the one weighted by the expected counts below."
  ^double [observed expected ^double lambda]
  (let [observed-weights? (m/> lambda -0.5)
        p (double (if observed-weights? lambda (m/inc lambda)))
        cell (fn ^double [^double o ^double e]
               (let [w (double (if observed-weights? o e))]
                 (if (m/zero? w)
                   0.0
                   (let [l (m/log (m// o e))]
                     (m/* w (double (if (m/zero? p) l (m// (m/expm1 (m/* p l)) p))))))))]
    (m/* (m// 2.0 (double (if observed-weights? (m/inc lambda) lambda)))
         (sum (map cell observed expected)))))

(defn- pdt-yates-stat
  "Continuity-corrected (Yates) power divergence statistic for a 2x2 contingency table.

  Shifts each cell's observed count towards its expected count by `min(0.5, |observed-expected|)`
  (the standard continuity correction, matching R's `chisq.test` and SciPy's `chi2_contingency`),
  then recomputes the same `lambda`-family statistic on the adjusted counts. Correctly handles
  cells absent from `xs` (i.e. with a true observed count of `0.0`)."
  ^double [xhat xs ^double lambda]
  (power-divergence (map (fn [[k ^double e]]
                           (let [o (double (get xs k 0.0))
                                 diff (m/- e o)]
                             (m/+ o (m/* (m/min 0.5 (m/abs diff)) (m/signum diff))))) xhat)
                    (vals xhat) lambda))

(defn pdt-multi
  "Power divergence statistic of independence of a contingency table, with its degrees of freedom, expected counts and the Yates correction of a 2x2 table."
  [ct ^double lambda]
  (let [xs (infer-ct ct)
        {:keys [^long n cols rows]} (contingency-table->marginals xs)
        n (double n)
        xhat (->> (for [[k1 ^long v1] rows
                        [k2 ^long v2] cols]
                    [[k1 k2] (m// (m/* v1 v2) n)])
                  (into {}))
        n1 (count (map first rows))
        n2 (count (map second cols))
        df (m/* (m/dec n1) (m/dec n2))
        stat (power-divergence (map (fn [k] (get xs k 0.0)) (keys xhat)) (vals xhat) lambda)
        res {:stat stat :df df :n n :k n1 :r n2
             :expected xhat
             :estimate (into {} (map (fn [[k ^long v]] [k (m// v n)]) xs))}]
    (if (m/== df 1)
      (assoc res :yates (pdt-yates-stat xhat xs lambda))
      res)))

(defn mcc
  "Calculates the Matthews Correlation Coefficient (MCC), also known as the Phi coefficient,
  for a 2x2 contingency table or binary classification outcomes.

  MCC is a measure of the quality of binary classifications. It is a balanced
  measure which can be used even if the classes are of very different sizes.
  Its value ranges from -1 to +1.

  - A coefficient of +1 represents a perfect prediction.
  - 0 represents a prediction no better than random.
  - -1 represents a perfect inverse prediction.

  The function can be called in two ways:

  1.  With two sequences `group1` and `group2`:
      The function will automatically construct a 2x2 contingency table from
      the unique values in the sequences (assuming they represent two binary
      variables). The mapping of values to table cells (e.g., what corresponds
      to TP, TN, FP, FN) depends on how `contingency-table` orders the unique values.
      For direct control over which cell is which, use the contingency table input.

  2.  With a contingency table:
      The contingency table can be provided as:
      - A map where keys are `[row-index, column-index]` tuples and values are counts
        (e.g., `{[0 0] TP, [0 1] FN, [1 0] FP, [1 1] TN}`). This is the output format
        of [[contingency-table]] with two inputs.
      - A sequence of sequences representing the rows of the table
        (e.g., `[[TP FN] [FP TN]]`). This is equivalent to `rows->contingency-table`.

  Parameters:

  - `group1` (sequence): The first sequence of binary outcomes/categories.
  - `group2` (sequence): The second sequence of binary outcomes/categories.
    Must have the same length as `group1`.
  - `contingency-table` (map or sequence of sequences): A pre-computed 2x2 contingency table.

  Returns the calculated Matthews Correlation Coefficient as a double.

  Tables with more than two categories are accepted too, a category used in one sequence only counts as a row (or a column) of zeros.
  The result is `NaN` when all the values of one of the sequences are the same.

  See also [[contingency-table]], [[contingency-2x2-measures]], [[binary-measures-all]]."
  ([group1 group2] (mcc (contingency-table group1 group2)))
  ([ct]
   (let [{:keys [rows cols ^double n ^double agreed]} (aligned-marginals ct)
         s2 (m/* n n)]
     (m// (m/- (m/* n agreed) (v/dot rows cols))
          (m/* (m/sqrt (m/- s2 (v/dot cols cols)))
               (m/sqrt (m/- s2 (v/dot rows rows))))))))

(defn cramers-c
  "Calculates Cramer's C, a measure of association (effect size) between two
  nominal variables represented in a contingency table.

  Its value ranges from 0 to 1, where 0 indicates no association and 1 indicates
  a perfect association. It is particularly useful for tables larger than 2x2.

  The function can be called in two ways:

  1.  With two sequences `group1` and `group2`:
      The function will automatically construct a contingency table from
      the unique values in the sequences.
  2.  With a contingency table:
      The contingency table can be provided as:
      - A map where keys are `[row-index, column-index]` tuples and values are counts
        (e.g., `{[0 0] 10, [0 1] 5, [1 0] 3, [1 1] 12}`). This is the output format
        of [[contingency-table]] with two inputs.
      - A sequence of sequences representing the rows of the table
        (e.g., `[[10 5] [3 12]]`). This is equivalent to `rows->contingency-table`.

  Parameters:

  - `group1` (sequence): The first sequence of categorical data.
  - `group2` (sequence): The second sequence of categorical data. Must have the same length as `group1`.
  - `contingency-table` (map or sequence of sequences): A pre-computed contingency table.

  Returns the calculated Cramer's C coefficient as a double.

  See also [[chisq-test]], [[cramers-v]], [[cohens-w]], [[tschuprows-t]], [[contingency-table]]."
  (^double [group1 group2] (cramers-c (contingency-table group1 group2)))
  (^double [contingency-table]
   (let [{:keys [^double stat ^long n]} (pdt-multi contingency-table 1.0)]
     (m/sqrt (m// stat (m/+ n stat))))))

(defn cramers-v
  "Calculates Cramer's V, a measure of association (effect size) between two
  nominal variables represented in a contingency table.

  Its value ranges from 0 to 1, where 0 indicates no association and 1 indicates
  a perfect association. It is related to the Pearson's Chi-squared statistic
  and is useful for tables of any size.

  The function can be called in two ways:

  1.  With two sequences `group1` and `group2`:
      The function will automatically construct a contingency table from
      the unique values in the sequences.
  2.  With a contingency table:
      The contingency table can be provided as:
      - A map where keys are `[row-index, column-index]` tuples and values are counts
        (e.g., `{[0 0] 10, [0 1] 5, [1 0] 3, [1 1] 12}`). This is the output format
        of [[contingency-table]] with two inputs.
      - A sequence of sequences representing the rows of the table
        (e.g., `[[10 5] [3 12]]`). This is equivalent to `rows->contingency-table`.

  Parameters:

  - `group1` (sequence): The first sequence of categorical data.
  - `group2` (sequence): The second sequence of categorical data. Must have the same length as `group1`.
  - `contingency-table` (map or sequence of sequences): A pre-computed contingency table.

  Returns the calculated Cramer's V coefficient as a double.

  See also [[chisq-test]], [[cramers-c]], [[cohens-w]], [[tschuprows-t]], [[contingency-table]]."
  (^double [group1 group2] (cramers-v (contingency-table group1 group2)))
  (^double [contingency-table]
   (let [{:keys [^double stat ^long k ^long r ^long n]} (pdt-multi contingency-table 1.0)]
     (m/sqrt (m// (m// stat n)
                  (m/min (m/dec k) (m/dec r)))))))

(defn cramers-v-corrected
  "Calculates the **corrected Cramer's V**, a measure of association (effect size)
  between two nominal variables represented in a contingency table, with a correction
  to reduce bias, particularly for small sample sizes or tables with many cells
  having small expected counts.

  Like the uncorrected Cramer's V ([[cramers-v]]), its value ranges from 0 to 1,
  where 0 indicates no association and 1 indicates a perfect association. The
  correction tends to yield a value closer to the true population value in
  biased situations.

  The function can be called in two ways:

  1.  With two sequences `group1` and `group2`:
      The function will automatically construct a contingency table from
      the unique values in the sequences.
  2.  With a contingency table:
      The contingency table can be provided as:
      - A map where keys are `[row-index, column-index]` tuples and values are counts
        (e.g., `{[0 0] 10, [0 1] 5, [1 0] 3, [1 1] 12}`). This is the output format
        of [[contingency-table]] with two inputs.
      - A sequence of sequences representing the rows of the table
        (e.g., `[[10 5] [3 12]]`). This is equivalent to [[rows->contingency-table]].

  Parameters:

  - `group1` (sequence): The first sequence of categorical data.
  - `group2` (sequence): The second sequence of categorical data. Must have the same length as `group1`.
  - `contingency-table` (map or sequence of sequences): A pre-computed contingency table.

  Returns the calculated corrected Cramer's V coefficient as a double.

  See also [[chisq-test]], [[cramers-v]] (uncorrected), [[cramers-c]], [[cohens-w]],
  [[tschuprows-t]], [[contingency-table]]."
  (^double [group1 group2] (cramers-v-corrected (contingency-table group1 group2)))
  (^double [contingency-table]
   (let [{:keys [^double stat ^long k ^long r ^long n]} (pdt-multi contingency-table 1.0)
         dk (double k) dr (double r) dn (double n)
         k1 (m/dec dk)
         r1 (m/dec dr)
         n1 (m/dec dn)
         phi2_ (m/max 0.0 (m/- (m// stat dn) (m// (m/* k1 r1) n1)))
         k_ (m/- dk (m// (m/* k1 k1) n1))
         r_ (m/- dr (m// (m/* r1 r1) n1))]
     (m/sqrt (m// phi2_
                  (m/min (m/dec k_) (m/dec r_)))))))

(defn cohens-w
  "Calculates Cohen's W effect size for the association between two nominal
  variables represented in a contingency table.

  Cohen's W is a measure of association derived from the Pearson's Chi-squared
  statistic. It quantifies the magnitude of the difference between the observed
  frequencies and the frequencies expected under the assumption of independence
  between the variables.

  Its value ranges from 0 upwards:
  - A value of 0 indicates no association between the variables.
  - Larger values indicate a stronger association.

  The function can be called in two ways:

  1.  With two sequences `group1` and `group2`:
      The function will automatically construct a contingency table from
      the unique values in the sequences.
  2.  With a contingency table:
      The contingency table can be provided as:
      - A map where keys are `[row-index, column-index]` tuples and values are counts
        (e.g., `{[0 0] 10, [0 1] 5, [1 0] 3, [1 1] 12}`). This is the output format
        of [[contingency-table]] with two inputs.
      - A sequence of sequences representing the rows of the table
        (e.g., `[[10 5] [3 12]]`). This is equivalent to [[rows->contingency-table]].

  Parameters:

  - `group1` (sequence): The first sequence of categorical data.
  - `group2` (sequence): The second sequence of categorical data. Must have the same length as `group1`.
  - `contingency-table` (map or sequence of sequences): A pre-computed contingency table.

  Returns the calculated Cohen's W coefficient as a double.

  See also [[chisq-test]], [[cramers-v]], [[cramers-c]], [[tschuprows-t]], [[contingency-table]]."
  (^double [group1 group2] (cohens-w (contingency-table group1 group2)))
  (^double [contingency-table]
   (let [{:keys [^double stat ^long n]} (pdt-multi contingency-table 1.0)]
     (m/sqrt (m// stat n)))))

(defn tschuprows-t
  "Calculates Tschuprow's T, a measure of association between two nominal variables
  represented in a contingency table.

  Tschuprow's T is derived from the Pearson's Chi-squared statistic and measures
  the strength of the association. Its value ranges from 0 to 1.

  - A value of 0 indicates no association between the variables.
  - A value of 1 indicates perfect association, but only when the number of rows
    (`r`) equals the number of columns (`k`) in the contingency table. If `r != k`,
    Tschuprow's T cannot reach 1, making Cramer's V ([[cramers-v]]) often preferred
    as it can reach 1 for any table size.

  The function can be called in two ways:

  1.  With two sequences `group1` and `group2`:
      The function will automatically construct a contingency table from
      the unique values in the sequences.
  2.  With a contingency table:
      The contingency table can be provided as:
      - A map where keys are `[row-index, column-index]` tuples and values are counts
        (e.g., `{[0 0] 10, [0 1] 5, [1 0] 3, [1 1] 12}`). This is the output format
        of [[contingency-table]] with two inputs.
      - A sequence of sequences representing the rows of the table
        (e.g., `[[10 5] [3 12]]`). This is equivalent to [[rows->contingency-table]].

  Parameters:

  - `group1` (sequence): The first sequence of categorical data.
  - `group2` (sequence): The second sequence of categorical data. Must have the same length as `group1`.
  - `contingency-table` (map or sequence of sequences): A pre-computed contingency table.

  Returns the calculated Tschuprow's T coefficient as a double.

  See also [[chisq-test]], [[cramers-c]], [[cramers-v]], [[cohens-w]], [[contingency-table]]."
  (^double [group1 group2] (tschuprows-t (contingency-table group1 group2)))
  (^double [contingency-table]
   (let [{:keys [^double stat ^long k ^long r ^long n]} (pdt-multi contingency-table 1.0)]
     (m/sqrt (m// (m// stat n)
                (m/sqrt (m/* (m/dec k) (m/dec r))))))))

(defn- entropy-log-fn
  [^double base]
  (cond
    (m/== base m/E) m/log
    (m/== base 2.0) m/log2
    (m/== base 10.0) m/log10
    :else (partial m/logb base)))

(defn entropy
  "Calculates the Shannon entropy H(X) of the empirical distribution of a sequence of values.

  Entropy quantifies the average amount of information, surprise, or uncertainty inherent in the possible outcomes of `xs`. It is maximal when all observed categories are equally frequent, and `0.0` when only a single category occurs.

  Parameters:

  - `xs` (sequence, or map): A sequence of (typically categorical, but any hashable) observations, or a pre-computed frequency/probability map from value to count or probability (such as the output of [[contingency-table]] applied to a single sequence).
  - `log-base` (double, optional): The logarithm base used. Defaults to `e` (Euler's number), giving entropy in nats. Use `2.0` for entropy in bits, or `10.0` for hartleys/dits.

  Returns the calculated Shannon entropy as a double, always `>= 0.0`.

  See also [[joint-entropy]], [[mutual-information]], [[theils-u]], [[contingency-table]]."
  (^double [xs] (entropy xs m/E))
  (^double [xs log-base]
   (let [freqs (vals (if (map? xs) xs (frequencies xs)))
         log-fn (entropy-log-fn log-base)
         n (sum freqs)]
     (m/- (sum (map (fn [^double c]
                      (let [p (m// c n)]
                        (if (m/zero? p) 0.0 (m/* p (double (log-fn p))))))
                    freqs))))))

(defn joint-entropy
  "Calculates the joint Shannon entropy H(X,Y) of the empirical joint distribution of two sequences or of a contingency table.

  The joint entropy quantifies the total uncertainty contained in the pair of variables `(group1, group2)` considered together.

  Parameters:

  - `group1`, `group2` (sequences): Two sequences of (typically categorical) observations of the same length, paired by index.
  - `contingency-table` (map or sequence of sequences): A table of counts, as returned by [[contingency-table]] for two sequences or the rows of counts, instead of `group1` and `group2`.
  - `log-base` (double, optional): The logarithm base used, see [[entropy]]. Defaults to `e`.

  Returns the calculated joint Shannon entropy as a double, always `>= 0.0`. Always `>= max(H(group1), H(group2))` and `<= H(group1) + H(group2)`.

  See also [[entropy]], [[mutual-information]], [[theils-u]], [[contingency-table]]."
  (^double [contingency-table] (entropy (infer-ct contingency-table)))
  (^double [contingency-table-or-group1 log-base-or-group2]
   (if (number? log-base-or-group2)
     (entropy (infer-ct contingency-table-or-group1) log-base-or-group2)
     (joint-entropy contingency-table-or-group1 log-base-or-group2 m/E)))
  (^double [group1 group2 log-base]
   (entropy (contingency-table group1 group2) log-base)))

(defn- table-entropies
  "Entropy of the rows, of the columns and of the cells of a contingency table."
  [ct log-base]
  (let [ct (infer-ct ct)
        {:keys [rows cols]} (contingency-table->marginals ct)]
    [(entropy (into {} rows) log-base) (entropy (into {} cols) log-base) (entropy ct log-base)]))

(defn- shared-information
  "Mutual information from the entropies of both variables and of the pairs."
  ^double [[^double hx ^double hy ^double hxy]]
  (m/- (m/+ hx hy) hxy))

(defn mutual-information
  "Calculates the mutual information I(X;Y) between two sequences or the rows and the columns of a contingency table.

  Mutual information quantifies the amount of information (in nats, by default) obtained about one variable through observing the other. It is `0.0` when the two variables are (empirically) independent, and is defined as `H(group1) + H(group2) - H(group1, group2)`.

  Parameters:

  - `group1`, `group2` (sequences): Two sequences of (typically categorical) observations of the same length, paired by index.
  - `contingency-table` (map or sequence of sequences): A table of counts, as returned by [[contingency-table]] for two sequences or the rows of counts, instead of `group1` and `group2`.
  - `log-base` (double, optional): The logarithm base used, see [[entropy]]. Defaults to `e`.

  Returns the calculated mutual information as a double. Always `>= 0.0`, and `<= min(H(group1), H(group2))`.

  See also [[entropy]], [[joint-entropy]], [[theils-u]] (a normalized version of mutual information)."
  (^double [contingency-table] (shared-information (table-entropies contingency-table m/E)))
  (^double [contingency-table-or-group1 log-base-or-group2]
   (if (number? log-base-or-group2)
     (shared-information (table-entropies contingency-table-or-group1 log-base-or-group2))
     (mutual-information contingency-table-or-group1 log-base-or-group2 m/E)))
  (^double [group1 group2 log-base]
   (shared-information (table-entropies (contingency-table group1 group2) log-base))))

(defn theils-u
  "Calculates Theil's U, the uncertainty coefficient, an entropy-based measure of association between two categorical sequences or the rows and the columns of a contingency table.

  Theil's U normalizes the mutual information ([[mutual-information]]) between `group1` and `group2` by an entropy term, so that (unlike raw mutual information) it always lies within `[0.0, 1.0]`, making it comparable across different pairs of variables. It answers the question: what proportion of one variable's uncertainty is resolved by knowing the other?

  Parameters:

  - `group1`, `group2` (sequences): Two sequences of categorical observations of the same length, paired by index.
  - `contingency-table` (map or sequence of sequences): A table of counts, as returned by [[contingency-table]] for two sequences or the rows of counts, instead of `group1` (the rows) and `group2` (the columns).
  - `direction` (keyword, optional): Which entropy to normalize by. Defaults to `:symmetric`.
    - `:symmetric` (default): `2 * I(group1;group2) / (H(group1) + H(group2))`. A symmetric coefficient, `U(group1,group2) = U(group2,group1)`.
    - `:group1`: `I(group1;group2) / H(group1)`. The proportion of `group1`'s uncertainty explained by `group2` (asymmetric).
    - `:group2`: `I(group1;group2) / H(group2)`. The proportion of `group2`'s uncertainty explained by `group1` (asymmetric).

  Returns the calculated coefficient as a double, within `[0.0, 1.0]`.

  Interpretation:

  - `0.0` indicates no association: the variables are (empirically) independent.
  - `1.0` indicates perfect association: the normalizing variable(s) fully determine (or are fully determined by) the other.

  Corner case: if the entropy used for normalization (`H(group1)` for `:group1`, `H(group2)` for `:group2`, or both for `:symmetric`) is `0.0` (i.e. the corresponding sequence has only a single distinct value), the result is `NaN` (division by zero), matching common implementations (e.g. R's `DescTools::UncertCoef`).

  See also [[mutual-information]], [[entropy]], [[cramers-v]], [[tschuprows-t]], [[cohens-w]] (chi-squared-based association measures for comparison)."
  (^double [contingency-table] (theils-u contingency-table :symmetric))
  (^double [contingency-table-or-group1 direction-or-group2]
   (if (keyword? direction-or-group2)
     (let [[^double hx ^double hy :as entropies] (table-entropies contingency-table-or-group1 m/E)
           mi (shared-information entropies)]
       (case direction-or-group2
         :group1 (if (m/zero? hx) ##NaN (m// mi hx))
         :group2 (if (m/zero? hy) ##NaN (m// mi hy))
         (if (m/zero? (m/+ hx hy)) ##NaN (m// (m/* 2.0 mi) (m/+ hx hy)))))
     (theils-u contingency-table-or-group1 direction-or-group2 :symmetric)))
  (^double [group1 group2 direction]
   (theils-u (contingency-table group1 group2) (or direction :symmetric))))

(defn cohens-kappa
  "Calculates Cohen's Kappa coefficient (κ), a statistic that measures inter-rater
  agreement for categorical items, while correcting for chance agreement.

  It is often used to assess the consistency of agreement between two raters or
  methods. Its value typically ranges from -1 to +1:

  - `κ = 1`: Perfect agreement.
  - `κ = 0`: Agreement is no better than chance.
  - `κ < 0`: Agreement is worse than chance.

  The function can be called in two ways:

  1.  With two sequences `group1` and `group2`:
      The function will automatically construct a 2x2 contingency table from
      the unique values in the sequences (assuming they represent two binary
      variables). The mapping of values to table cells (e.g., what corresponds
      to TP, TN, FP, FN) depends on how `contingency-table` orders the unique values.
      For direct control over which cell is which, use the contingency table input.

  2.  With a contingency table:
      The contingency table can be provided as:
      - A map where keys are `[row-index, column-index]` tuples and values are counts
        (e.g., `{[0 0] TP, [0 1] FN, [1 0] FP, [1 1] TN}`). This is the output format
        of [[contingency-table]] with two inputs. The mapping of indices to TP/TN/FP/FN
        depends on the order of unique values in the original data if generated by
        [[contingency-table]], or the explicit structure if created manually or via
        [[rows->contingency-table]]. With the actual values as `group1`, `[0 0]` is TP, `[0 1]` is FN,
        `[1 0]` is FP, and `[1 1]` is TN for binary outcomes.
      - A sequence of sequences representing the rows of the table
        (e.g., `[[TP FN] [FP TN]]`). This is equivalent to [[rows->contingency-table]].

  Parameters:

  - `group1` (sequence): The first sequence of binary outcomes/categories.
  - `group2` (sequence): The second sequence of binary outcomes/categories.
    Must have the same length as `group1`.
  - `contingency-table` (map or sequence of sequences): A pre-computed 2x2 contingency table.
    The cell values should represent counts (e.g., TP, FN, FP, TN).

  Returns the calculated Cohen's Kappa coefficient as a double.

  See also [[weighted-kappa]] (for ordinal data with partial agreement), [[contingency-table]], [[contingency-2x2-measures]], [[binary-measures-all]]."
  (^double [group1 group2] (cohens-kappa (contingency-table group1 group2)))
  (^double [contingency-table]
   (let [{:keys [rows cols ^double n ^double agreed]} (aligned-marginals contingency-table)
         pe (m// (v/dot rows cols) (m/* n n))
         p0 (m// agreed n)]
     (m// (m/- p0 pe) (m/- 1.0 pe)))))

(defn- weighted-kappa-equal-spacing
  ^double [^long R ^long id1 ^long id2]
  (m/- 1.0 (m// (double (m/abs (m/- id1 id2))) R)))

(defn- weighted-kappa-fleiss-cohen
  ^double [^long R ^long id1 ^long id2]
  (m/- 1.0 (m// (m/sq (m/- id1 id2)) (m/sq R))))

(defn- ranked-categories
  "Replaces the categories of a table by their positions among the sorted categories of both ratings."
  [ct]
  (let [positions (zipmap (sort (distinct (mapcat key ct))) (range))]
    (into {} (map (fn [[[row col] n]] [[(positions row) (positions col)] n])) ct)))

(defn- weighted-kappa-table
  ^double [contingency-table weights]
  (let [ct (infer-ct contingency-table)
        ct (if (every? integer? (mapcat key ct)) ct (ranked-categories ct))
        R (long (reduce (fn [^long c [^long a ^long b]]
                          (m/max c (m/abs a) (m/abs b))) 0 (keys ct)))
        {:keys [^long n rows cols]} (contingency-table->marginals ct)
        wfn (cond
              (= weights :equal-spacing) weighted-kappa-equal-spacing
              (= weights :fleiss-cohen) weighted-kappa-fleiss-cohen
              (fn? weights) weights
              :else (fn [_ id1 id2] (get weights [id1 id2] 0.0)))
        n2 (m/* n n)
        pe (m// (sum (for [[^long idr ^long r] rows
                           [^long idc ^long c] cols]
                       (m/* (double (wfn R idr idc)) r c))) n2)
        p0 (m// (sum (map (fn [[[^long idr ^long idc] ^long v]]
                            (m/* (double (wfn R idr idc)) v)) ct)) n)]
    (m// (m/- p0 pe) (m/- 1.0 pe))))

(defn weighted-kappa
  "Calculates Cohen's weighted Kappa coefficient (κ) for a contingency table,
  allowing for partial agreement between categories, typically used for ordinal data.

  Weighted Kappa measures inter-rater agreement, similar to [[cohens-kappa]],
  but assigns different penalties to disagreements based on their magnitude.
  Disagreements between closely related categories are penalized less than
  disagreements between distantly related categories.

  The function can be called in two ways:

  1.  With two sequences `group1` and `group2`:
      The function will automatically construct a contingency table from
      the unique values in the sequences. These values are assumed to be ordinal
      and their position in the sorted list of the unique values of both sequences determines their index.

  2.  With a contingency table:
      The contingency table can be provided as:
      - A map where keys are `[row-index, column-index]` tuples and values are counts
        (e.g., `{[0 0] 10, [0 1] 5, [1 0] 3, [1 1] 12}`). This is the output format
        of [[contingency-table]] with two inputs. Indices are assumed to represent
        the ordered categories.
      - A sequence of sequences representing the rows of the table
        (e.g., `[[10 5] [3 12]]`). This is equivalent to [[rows->contingency-table]].
      The row and column indices are assumed to correspond to the ordered categories.
      When the keys of the map are not integers, the positions of the sorted categories are used instead.

  Parameters:

  - `group1` (sequence): The first sequence of ordinal outcomes/categories.
  - `group2` (sequence): The second sequence of ordinal outcomes/categories.
    Must have the same length as `group1`.
  - `contingency-table` (map or sequence of sequences): A pre-computed contingency table
    where row and column indices correspond to ordered categories.
  - `weights` (keyword, function, or map, optional): Specifies the weighting scheme
    to quantify the difference between categories. Defaults to `:equal-spacing`.
    - `:equal-spacing` (default, linear weights): Penalizes disagreements linearly
      with the distance between categories. Weight is `1 - |i-j|/R`, where `i` is
      row index, `j` is column index, and `R` is the maximum dimension of the table (max(max_row_index, max_col_index)).
    - `:fleiss-cohen` (quadratic weights): Penalizes disagreements quadratically
      with the distance. Weight is `1 - (|i-j|/R)^2`.
    - (function `(fn [R id1 id2])`): A custom function that takes the maximum
      dimension `R`, row index `id1`, and column index `id2` and returns the weight
      (typically between 0 and 1, where 1 is perfect agreement).
    - (map `{[id1 id2] weight}`): A custom map providing weights for specific
      `[row-index, column-index]` pairs. Missing pairs default to a weight of 0.0.

  Returns the calculated weighted Cohen's Kappa coefficient as a double.

  Interpretation:

  - `κ_w = 1`: Perfect agreement.
  - `κ_w = 0`: Agreement is no better than chance.
  - `κ_w < 0`: Agreement is worse than chance.

  See also [[cohens-kappa]] (unweighted Kappa)."
  (^double [contingency-table] (weighted-kappa contingency-table :equal-spacing))
  (^double [group1 group2 weights]
   (weighted-kappa (ranked-categories (contingency-table group1 group2)) weights))
  (^double [contingency-table-or-group1 weights-or-group2]
   (if (sequential? weights-or-group2)
     (weighted-kappa contingency-table-or-group1 weights-or-group2 :equal-spacing)
     (weighted-kappa-table contingency-table-or-group1 weights-or-group2))))

;; contingency 2x2

(defn- contingency-2x2-measures-calc
  [^long a ^long b ^long c ^long d]
  (let [fields [:a :b :c :d]
        a (or a 0) b (or b 0) c (or c 0) d (or d 0)
        table [a b c d]
        r1 (m/long-add a b) r2 (m/long-add c d)
        c1 (m/long-add a c) c2 (m/long-add b d)
        n (m/long-add a b c d)
        dr1 (double r1) dr2 (double r2)
        dc1 (double c1) dc2 (double c2)
        dn (double n)
        expected [(m// (m/* r1 c1) dn) (m// (m/* r1 c2) dn) (m// (m/* r2 c1) dn) (m// (m/* r2 c2) dn)]
        proportions (v/div table n)
        chi2distr (r/distribution :chi-squared {:degrees-of-freedom 1})
        chi2 (let [diff (v/sub table expected)]
               (v/sum (v/ediv (v/emult diff diff) expected)))
        yates (let [diff (v/shift (v/abs (v/sub table expected)) -0.5)]
                (v/sum (v/ediv (v/emult diff diff) expected)))
        cmh (let [nmt (m// (m/* r1 c1) dn)]
              (m// (m/sq (m/- a nmt))
                   (m/* nmt (m// (m/* r2 c2) (m/* dn (m/dec dn))))))
        phi (m// (m/- (m/* a d) (m/* b c))
                 (m/sqrt (m/* r1 r2 c1 c2)))
        kappa (m// (m/* 2.0 (m/- (m/* a d) (m/* b c)))
                   (m/+ (m/* c1 r2) (m/* r1 c2)))
        G (m// (m/- (m/+ a d) (m/+ b c)) dn)
        OR (m// (m/* a d) (double (m/long-mult b c)))
        RD (m/- (m// a dr1) (m// c dr2))
        EER (m// a dr1) CER (m// c dr2) ARR (m/- CER EER)
        NNT (if (m/zero? ARR) ##Inf (m// ARR))
        RR (m// (m// a dr1) (m// c dr2))
        ad2 (m/+ (m/sq a) (m/sq d))
        hbc (m/* 0.5 (m/+ b c))
        pcc (m/sqrt (m// chi2 (m/+ chi2 dn)))]
    {:n n
     :table (zipmap fields table)
     :expected (zipmap fields expected)
     :marginals {:row1 (m/+ a b) :row2 (m/+ c d)
                 :col1 (m/+ a c) :col2 (m/+ b d)
                 :total n}
     :proportions {:table (zipmap fields proportions)
                   :rows (zipmap fields [(m// a dr1) (m// b dr1) (m// c dr2) (m// d dr2)])
                   :cols (zipmap fields [(m// a dc1) (m// b dc2) (m// c dc1) (m// d dc2)])
                   :marginals (merge (zipmap [:row1 :row2] (v/div [r1 r2] n))
                                     (zipmap [:col1 :col2] (v/div [c1 c2] n)))}
     :p-values {:chi2 (r/ccdf chi2distr chi2)
                :yates (r/ccdf chi2distr yates)
                :cochran-mantel-haenszel (r/ccdf chi2distr cmh)}
     :OR OR :lOR (m/log OR) :RR RR
     :risk {:RR RR :RRR (m/- 1.0 RR)
            :RD RD :ES r1 :CS r2
            :EER EER :CER CER :ARR ARR :NNT NNT
            :ARI (m/- ARR) :NNH (m/- NNT) :RRI (m/dec RR)
            :AFe (m// (m/dec RR) RR) :PFu (m/- 1.0 RR)}
     :SE (m/sqrt (v/sum (v/reciprocal table)))
     :measures {:chi2 chi2
                :yates yates
                :cochran-mantel-haenszel cmh
                :cohens-kappa kappa
                :yules-q (let [ad (m/* a d)
                                bc (m/* b c)]
                            (m// (m/- ad bc) (double (m/+ ad bc))))
                :holley-guilfords-g G
                :huberts-gamma (m/sq G)
                :youdens-j (m// (m/- (m/* a d) (m/* b c))
                                (m/* dr1 dr2))
                :yules-y (let [sad (m/sqrt (m/* a d))
                               sbc (m/sqrt (m/* b c))]
                           (m// (m/- sad sbc) (m/+ sad sbc)))
                :cramers-v (m/abs phi)
                :phi phi
                :scotts-pi (m// (m/- (m/* a d) (m/* hbc hbc))
                                (m/* (m/+ a hbc) (m/+ d hbc)))
                :cohens-h (m/* 2.0 (m/- (m/asin (m/sqrt (m// a dr1)))
                                        (m/asin (m/sqrt (m// c dr2)))))
                :PCC pcc
                :PCC-adjusted (m/* m/SQRT2 pcc)
                :TCC (m/cos (m// m/PI (m/inc (m/sqrt OR))))                
                :F1 (m// (m/+ a a)
                         (double (m/long-add a a b c)))
                :bangdiwalas-b (m// ad2 (m/+ (m/* dr1 dc1) (m/* dr2 dc2)))
                :mcnemars-chi2 (m// (m/sq (m/- b c)) (m/+ b c))
                :gwets-ac1 (let [bc (m/+ b c)
                                 hbc2 (m/* bc hbc)]
                             (m// (m/- ad2 hbc2)
                                  (m/+ ad2 hbc2 (m/* (m/+ a d) (m/+ b c)))))}}))

(defn contingency-2x2-measures-all
  "Calculates a comprehensive set of statistics and measures for a 2x2 contingency table.

  A 2x2 contingency table cross-tabulates two categorical variables, each with two levels.
  The table counts are typically represented as:

  +---+---+
  | a | b |
  +---+---+
  | c | d |
  +---+---+

  Where `a, b, c, d` are the counts in the respective cells. 

  This function calculates numerous measures, including:

  *   Chi-squared statistics (Pearson, Yates' corrected, CMH) and their p-values.
  *   Measures of association (Phi, Yule's Q, Holley-Guilford's G, Hubert's Gamma, Yule's Y, Cramer's V, Scott's Pi, Cohen's H, Pearson's CC, tetrachoric CC).
  *   Measures of agreement (Cohen's Kappa).
  *   Risk and effect size measures (Odds Ratio (OR), Relative Risk (RR), Risk Difference (RD), NNT, etc.).
  *   Table marginals and proportions.

  The function can be called with the four counts directly or with a representation
  of the contingency table:

  1.  `(contingency-2x2-measures-all a b c d)`: Takes the four counts as arguments.
  2.  `(contingency-2x2-measures-all [a b c d])`: Takes a sequence of the four counts.
  3.  `(contingency-2x2-measures-all [[a b] [c d]])`: Takes a sequence of sequences representing the rows.
  4.  `(contingency-2x2-measures-all {:a a :b b :c c :d d})`: Takes a map of counts (accepts `:a/:b/:c/:d` keys).

  Parameters:

  - `a` (long): Count in the top-left cell.
  - `b` (long): Count in the top-right cell.
  - `c` (long): Count in the bottom-left cell.
  - `d` (long): Count in the bottom-right cell.
  - `map-or-seq` (map or sequence): A representation of the 2x2 table as described above.

  Returns a map containing a wide range of calculated statistics. Keys include:
  `:n`, `:table`, `:expected`, `:marginals`, `:proportions`, `:p-values` (map), `:OR`, `:lOR`, `:RR`, `:risk` (map), `:SE`, `:measures` (map).

  See also [[contingency-2x2-measures]] for a selected subset of these measures,
  [[mcc]] for the Matthews Correlation Coefficient (Phi), and [[binary-measures-all]]
  for metrics derived from a confusion matrix (often a 2x2 table in binary classification)."
  ([^long a ^long b ^long c ^long d] (contingency-2x2-measures-calc a b c d))
  ([map-or-seq]
   (cond
     (map? map-or-seq)
     (let [{:keys [a b c d] :or {a 0 b 0 c 0 d 0}} map-or-seq]
       (contingency-2x2-measures-all a b c d))
     (and (m/== 2 (count map-or-seq)) (every? sequential? map-or-seq))
     (apply contingency-2x2-measures-calc (apply concat map-or-seq))
     :else (apply contingency-2x2-measures-calc map-or-seq)))
  ([[^long a ^long b] [^long c ^long d]] (contingency-2x2-measures-all a b c d)))

(defn contingency-2x2-measures
  "Calculates a subset of common statistics and measures for a 2x2 contingency table.

  This function provides a selection of the most frequently used measures from the
  more comprehensive [[contingency-2x2-measures-all]].

  The function accepts the same input formats as [[contingency-2x2-measures-all]]:

  1.  `(contingency-2x2-measures a b c d)`: Takes the four counts as arguments.
  2.  `(contingency-2x2-measures [a b c d])`: Takes a sequence of the four counts.
  3.  `(contingency-2x2-measures [[a b] [c d]])`: Takes a sequence of sequences representing the rows.
  4.  `(contingency-2x2-measures {:a a :b b :c c :d d})`: Takes a map of counts (accepts `:a/:b/:c/:d` keys).

  Parameters:

  - `a, b, c, d` (long): Counts in the 2x2 table cells.
  - `map-or-seq` (map or sequence): A representation of the 2x2 table.

  Returns a map containing a selection of measures:

  - `:OR`: Odds Ratio (Odds Ratio)
  - `:chi2`: Pearson's Chi-squared statistic
  - `:yates`: Yates' continuity corrected Chi-squared statistic
  - `:cochran-mantel-haenszel`: Cochran-Mantel-Haenszel statistic
  - `:cohens-kappa`: Cohen's Kappa coefficient
  - `:yules-q`: Yule's Q measure of association
  - `:holley-guilfords-g`: Holley-Guilford's G measure
  - `:huberts-gamma`: Hubert's Gamma measure
  - `:yules-y`: Yule's Y measure of association
  - `:cramers-v`: Cramer's V measure of association
  - `:phi`: Phi coefficient (Matthews Correlation Coefficient)
  - `:scotts-pi`: Scott's Pi measure of agreement
  - `:cohens-h`: Cohen's H measure
  - `:PCC`: Pearson's Contingency Coefficient
  - `:PCC-adjusted`: Adjusted Pearson's Contingency Coefficient
  - `:TCC`: Tetrachoric correlation coefficient, the approximation `cos(pi / (1 + sqrt(OR)))`
  - `:F1`: F1 Score
  - `:bangdiwalas-b`: Bangdiwala's B statistic
  - `:mcnemars-chi2`: McNemar's Chi-squared test statistic
  - `:gwets-ac1`: Gwet's AC1 measure

  For a more comprehensive set of 2x2 measures and their detailed descriptions, see [[contingency-2x2-measures-all]]."
  [& args]
  (let [m (apply contingency-2x2-measures-all args)]
    (-> (:measures m)
        (assoc :OR (:OR m)))))
