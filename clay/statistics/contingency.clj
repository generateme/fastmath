^:kindly/hide-code
(ns statistics.contingency
  (:require [fastmath.stats :as s]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats)

;; # Contingency tables {.unnumbered}

;; A contingency table counts how often the values of two categorical variables occur together. This page covers:
;;
;; * **Tables**: `contingency-table` and `rows->contingency-table` build a table from data or from rows,
;;   `contingency-table->marginals` adds the totals.
;; * **Tables 2×2**: `contingency-2x2-measures`, risks, odds and about 20 measures of the smallest table.
;; * **Association**: `cramers-v` and related measures, how strongly two variables depend on each other.
;; * **Entropy**: `entropy`, `mutual-information` and `theils-u`, the same question in units of information, and which
;;   variable tells more about the other.
;; * **Agreement**: `cohens-kappa` and `weighted-kappa`, how well two raters agree.
;; * **Comparison**: the measures of association from independence to a perfect relation, and in small samples.
;; * **Use cases**: the colours of hair and eyes, and the number of cylinders guessed from other features of a car.
;;
;; Whether an association can be a result of chance is a question for the tests of the page [Tests of distribution and
;; counts](statistics.tests_distribution.html).

(require '[fastmath.stats :as s]
         '[fastmath.core :as m]
         '[fastmath.random :as r])

;; ## Tables

(book/defined-functions "Tables" '[contingency-table rows->contingency-table contingency-table->marginals])

;; A table is a map from a pair `[row column]` to a count. The measures of association, entropy and agreement of this
;; page accept it in this form, as rows of counts, or as two sequences of paired observations.
;;
;; The calls:
;;
;; * `(contingency-table & seqs)` - counts the pairs (or longer tuples) of the values at the same positions, for one
;;   sequence the values themselves; returns a map.
;; * `(rows->contingency-table xss)` - a table from rows of counts, with the row and column numbers from 0 as the
;;   keys; returns a map without the zero counts.
;; * `(contingency-table->marginals ct)` - the totals; returns a map.
;;
;; The returned map of `contingency-table->marginals`:
;;
;; * `:rows`, `:cols` - the total of each row and column, pairs `[category total]` in sorted order;
;; * `:n` - the total of the table;
;; * `:diag` - the cells with the same category in the row and in the column.

(book/parameters [{:name "`seqs`" :meaning "paired observations" :values "one or more sequences of any values; the longer ones are cut to the shortest"}
                  {:name "`xss`" :meaning "rows of counts" :values "a sequence of sequences of integers"}
                  {:name "`ct`" :meaning "a table" :values "a map or rows of counts"}])

;; #### From observations

;; The numbers of cylinders and of forward gears of 32 cars:

(def cars (data/dataset :mtcars))

(data/data-table cars)

(data/source-note :mtcars)

(def cylinders (map (comp long :cyl) cars))

(def gears (map (comp long :gear) cars))

(def cylinders-gears (s/contingency-table cylinders gears))

cylinders-gears

(s/contingency-table->marginals cylinders-gears)

(charts/heat-table cylinders-gears {:title "Cylinders and gears of 32 cars" :color "cars" :x "gears" :y "cylinders"})

;; Most of the 8-cylinder cars have 3 gears. The cell of 8 cylinders and 4 gears is empty: such a pair is not in the
;; map.

;; #### Three forms of a table

;; The same table as rows of counts, a row for 4, 6 and 8 cylinders, a column for 3, 4 and 5 gears:

(def cylinders-gears-rows [[1 8 2] [2 4 1] [12 0 2]])

(s/rows->contingency-table cylinders-gears-rows)

;; The keys are now the numbers of the rows and the columns. A measure, here `cramers-v` from
;; [Association](#association), gives the same value for the two sequences, the map and the rows:

(s/cramers-v cylinders gears)

(s/cramers-v cylinders-gears)

(s/cramers-v cylinders-gears-rows)

;; #### From counts

;; The hair and eye colours of 592 students come already counted, also by sex. Add up both sexes:

(def students (data/dataset :HairEyeColor))

(data/data-table students)

(data/source-note :HairEyeColor)

(def hair-eyes
  (reduce (fn [table {:keys [Hair Eye Freq]}] (update table [Hair Eye] (fnil + 0) (long Freq))) {} students))

hair-eyes

(charts/heat-table hair-eyes {:title "Hair and eye colours of 592 students" :color "students" :x "eyes" :y "hair"})

(book/examples
 (s/contingency-table [:a :b :a :a])
 (s/contingency-table [:a :b :a] [1 2 1])
 (s/contingency-table [:a :b :a] [1 2 1] ["x" "x" "y"])
 (s/rows->contingency-table [[10 5] [0 12]])
 (s/contingency-table->marginals [[10 5] [3 12]]))

;; ## Tables 2×2

(book/defined-functions "Tables 2×2" '[contingency-2x2-measures contingency-2x2-measures-all])

;; The smallest table compares two groups by a yes or no outcome: treated and not treated, ill and healthy. The four
;; counts are called:

(book/table ["" "event" "no event" "total"]
            [["exposed or treated" "$a$" "$b$" "$r_1 = a + b$"]
             ["control" "$c$" "$d$" "$r_2 = c + d$"]
             ["total" "$c_1 = a + c$" "$c_2 = b + d$" "$n$"]])

;; The order of the rows and the columns matters for the risks and the odds ratio.
;;
;; The calls, both functions accept the same arguments and return a map:
;;
;; * `(contingency-2x2-measures-all a b c d)`, `(contingency-2x2-measures a b c d)` - four counts.
;; * `(contingency-2x2-measures-all [a b] [c d])`, `(contingency-2x2-measures [a b] [c d])` - two rows.
;; * `(contingency-2x2-measures-all map-or-seq)`, `(contingency-2x2-measures map-or-seq)` - one representation of the
;;   table.
;;
;; The first returns everything, the second only the measures of association and agreement with `:OR`.

(book/parameters [{:name "`a`, `b`, `c`, `d`" :meaning "the counts of the table" :values "non-negative integers"}
                  {:name "`map-or-seq`" :meaning "the table in one argument" :values "`[a b c d]`, `[[a b] [c d]]` or `{:a a :b b :c c :d d}`, where a missing key is 0"}])

;; The returned map of `contingency-2x2-measures-all`:
;;
;; * `:n`, `:table`, `:marginals` - the total, the four counts, the totals of rows and columns;
;; * `:expected` - the counts expected for independent variables;
;; * `:proportions` - the shares in the whole `:table`, in the `:rows`, in the `:cols`, and the `:marginals`;
;; * `:OR`, `:lOR`, `:SE` - the odds ratio, its logarithm, and the standard error of the **logarithm**;
;; * `:RR` - the relative risk;
;; * `:risk` - the risks, see the table below;
;; * `:measures` - the measures of association and agreement, see the tables below;
;; * `:p-values` - the p-values of `:chi2`, `:yates` and `:cochran-mantel-haenszel`.

(s/contingency-2x2-measures-all 30 10 5 55)

;; #### Risks

;; The share of events is the risk: $\text{EER} = a / r_1$ in the exposed group and $\text{CER} = c / r_2$ in the
;; control group. The keys of `:risk` compare them:

(book/table ["key" "meaning" "formula"]
            [["`:EER`, `:CER`" "risk of the exposed and of the control group" "$a/r_1$, $c/r_2$"]
             ["`:ES`, `:CS`" "sizes of both groups" "$r_1$, $r_2$"]
             ["`:RR`" "relative risk" "$\\text{EER}/\\text{CER}$"]
             ["`:RD`, `:ARI`" "risk difference, absolute risk increase" "$\\text{EER} - \\text{CER}$"]
             ["`:ARR`" "absolute risk reduction" "$\\text{CER} - \\text{EER}$"]
             ["`:RRR`, `:PFu`" "relative risk reduction, preventable fraction" "$1 - \\text{RR}$"]
             ["`:RRI`" "relative risk increase" "$\\text{RR} - 1$"]
             ["`:AFe`" "share of the events of the exposed caused by the exposure" "$(\\text{RR} - 1)/\\text{RR}$"]
             ["`:NNT`" "number needed to treat, how many treatments prevent one event" "$1/\\text{ARR}$"]
             ["`:NNH`" "number needed to harm" "$-\\text{NNT}$"]]
            {:widths [2 5 3]})

;; In the Physicians' Health Study (preliminary report, 1988) 11037 physicians took aspirin and 11034 a placebo. 104 and
;; 189 of them had a heart attack:

(def aspirin (s/contingency-2x2-measures-all 104 10933 189 10845))

(let [{:keys [n] {:keys [a b c d]} :table {:keys [row1 row2 col1 col2]} :marginals} aspirin]
  (book/table ["" "heart attack" "no heart attack" "total"]
              (for [[label & counts] [["aspirin" a b row1] ["placebo" c d row2] ["total" col1 col2 n]]]
                (into [label] (map (fn [count] (format "%.0f" (double count))) counts)))))

(select-keys (:risk aspirin) [:EER :CER :RR :RRR :ARR :NNT])

;; Aspirin reduced the risk by 45%, from 1.7% to 0.9%. In absolute terms it is a small change: about 130 people take
;; aspirin for one heart attack less. Both numbers belong in a report.
;;
;; The odds ratio compares the odds, events to non-events. For rare events it is close to the relative risk:
;;
;; $$\text{OR} = \frac{a / b}{c / d} = \frac{a d}{b c}$$
;;
;; Its confidence interval is computed for the logarithm, with the standard error `:SE`, and transformed back:
;;
;; $$\exp\left(\ln \text{OR} \pm z_{1-\alpha/2}\, \text{SE}\right), \quad \text{SE} = \sqrt{\frac1a + \frac1b + \frac1c + \frac1d}$$

(def odds-ratio-interval
  (let [{:keys [OR lOR SE]} aspirin]
    [(m/exp (- lOR (* 1.96 SE))) (m/exp (+ lOR (* 1.96 SE))) OR]))

(charts/intervals [["odds ratio" odds-ratio-interval]] {:reference 1.0 :title "Odds ratio of a heart attack, aspirin against placebo" :x "odds ratio"})

odds-ratio-interval

;; The interval lies below 1, the value of no effect.

;; #### Measures of association

;; All are 0 for independent variables. The signed ones are positive when the exposed group has more events:

(book/table ["key" "name" "formula"]
            [["`:chi2`" "Pearson's χ² statistic" "$n(ad - bc)^2 / (r_1 r_2 c_1 c_2)$"]
             ["`:yates`" "χ² with the continuity correction" "each $\\lvert \\text{observed} - \\text{expected} \\rvert$ smaller by 0.5"]
             ["`:cochran-mantel-haenszel`" "Mantel-Haenszel statistic" "$\\chi^2 (n - 1)/n$"]
             ["`:phi`" "φ, correlation of the two variables, equal to `mcc`" "$(ad - bc)/\\sqrt{r_1 r_2 c_1 c_2}$"]
             ["`:cramers-v`" "Cramér's V" "$\\lvert\\varphi\\rvert$"]
             ["`:PCC`" "Pearson's contingency coefficient, at most 0.707" "$\\sqrt{\\chi^2/(\\chi^2 + n)}$"]
             ["`:PCC-adjusted`" "the same scaled to at most 1" "$\\sqrt 2\\, \\text{PCC}$"]
             ["`:yules-q`" "Yule's Q" "$(ad - bc)/(ad + bc)$"]
             ["`:yules-y`" "Yule's Y" "$(\\sqrt{ad} - \\sqrt{bc})/(\\sqrt{ad} + \\sqrt{bc})$"]
             ["`:TCC`" "tetrachoric correlation, approximated" "$\\cos\\left(\\pi/(1 + \\sqrt{\\text{OR}})\\right)$"]
             ["`:youdens-j`" "Youden's J, equal to the risk difference" "$a/r_1 - c/r_2$"]
             ["`:cohens-h`" "Cohen's h, difference of two proportions" "$2\\arcsin\\sqrt{a/r_1} - 2\\arcsin\\sqrt{c/r_2}$"]]
            {:widths [3 4 4]})

;; #### Measures of agreement

;; When the rows and the columns are two raters who say yes or no, $a$ and $d$ are the agreements. With
;; $h = (b + c)/2$:

(book/table ["key" "name" "formula"]
            [["`:cohens-kappa`" "Cohen's κ" (str "see " (book/see "statistics/contingency.clj" "Agreement"))]
             ["`:scotts-pi`" "Scott's π, one common distribution of both raters" "$(ad - h^2)/((a + h)(d + h))$"]
             ["`:gwets-ac1`" "Gwet's AC1, stable for rare categories" "$\\frac{a^2 + d^2 - 2h^2}{a^2 + d^2 + 2h^2 + 2h(a + d)}$"]
             ["`:bangdiwalas-b`" "Bangdiwala's B" "$(a^2 + d^2)/(r_1 c_1 + r_2 c_2)$"]
             ["`:holley-guilfords-g`" "Holley and Guilford's G" "$((a + d) - (b + c))/n$"]
             ["`:huberts-gamma`" "Hubert's Γ" "$G^2$"]
             ["`:F1`" "F1 score, ignores $d$" "$2a/(2a + b + c)$"]
             ["`:mcnemars-chi2`" "McNemar's statistic of the disagreements" "$(b - c)^2/(b + c)$"]]
            {:widths [3 4 4]})

(s/contingency-2x2-measures 30 10 5 55)

(book/possible-issue "Zero cells"
                     "With $b$ or $c$ equal to 0 the odds ratio is infinite, or `NaN` when $a$ or $d$ is 0 too. Yule's Q and Y are then at their limit 1, however small the counts are. Add 0.5 to each cell in your own formula, or use a measure without the odds ratio:"
                     (book/examples
                      (:OR (s/contingency-2x2-measures 5 0 3 4))
                      (:yules-q (s/contingency-2x2-measures 5 0 3 4))
                      (:phi (s/contingency-2x2-measures 5 0 3 4))
                      (/ (* 5.5 4.5) (* 0.5 3.5))))

(book/examples
 (:OR (s/contingency-2x2-measures [[30 10] [5 55]]))
 (:OR (s/contingency-2x2-measures [30 10] [5 55]))
 (:OR (s/contingency-2x2-measures {:a 30 :b 10 :c 5 :d 55}))
 (:RR (s/contingency-2x2-measures-all [30 10 5 55]))
 (:expected (s/contingency-2x2-measures-all 30 10 5 55))
 (:p-values (s/contingency-2x2-measures-all 30 10 5 55)))

;; ## Association

(book/defined-functions "Association" '[cramers-c cramers-v cramers-v-corrected cohens-w tschuprows-t mcc])

;; These measures tell how far a table of any size is from independence. 0 means that one variable says nothing about
;; the other.
;;
;; They start from the χ² statistic, which compares the counts $O_{ij}$ with the counts $E_{ij}$ expected for
;; independent variables with the same totals $r_i$ and $c_j$:
;;
;; $$E_{ij} = \frac{r_i c_j}{n}, \quad \chi^2 = \sum_{ij} \frac{(O_{ij} - E_{ij})^2}{E_{ij}}$$
;;
;; χ² grows with the number of observations $n$, so each measure divides it by $n$. For a table of $k$ rows and $l$
;; columns:
;;
;; * `cohens-w` - without an upper limit common for all the tables. It is the effect size of `power-analysis`:
;;
;; $$w = \sqrt{\frac{\chi^2}{n}}$$
;;
;; * `cramers-v` - between 0 and 1 for every table, the usual choice:
;;
;; $$V = \sqrt{\frac{\chi^2 / n}{\min(k - 1,\ l - 1)}}$$
;;
;; * `cramers-v-corrected` - with a correction for small samples, in which V is too large even for independent
;;   variables:
;;
;; $$\tilde{V} = \sqrt{\frac{\max\left(0,\ \frac{\chi^2}{n} - \frac{(k-1)(l-1)}{n-1}\right)}{\min(\tilde{k} - 1,\ \tilde{l} - 1)}}, \quad \tilde{k} = k - \frac{(k-1)^2}{n-1}, \quad \tilde{l} = l - \frac{(l-1)^2}{n-1}$$
;;
;; * `tschuprows-t` - equal to V for square tables, smaller for others:
;;
;; $$T = \sqrt{\frac{\chi^2 / n}{\sqrt{(k - 1)(l - 1)}}}$$
;;
;; * `cramers-c` - better known as Pearson's contingency coefficient. Its largest value depends on the table: 0.707 for
;;   2×2, 0.816 for 3×3, always below 1:
;;
;; $$C = \sqrt{\frac{\chi^2}{n + \chi^2}}$$
;;
;; * `mcc` - Matthews correlation coefficient for a square table of the **same** categories, e.g. true and predicted
;;   classes. It is signed: 1 for equal, negative for opposite labels. With $a$ observations on the diagonal:
;;
;; $$\text{MCC} = \frac{n a - \sum_i r_i c_i}{\sqrt{\left(n^2 - \sum_i r_i^2\right)\left(n^2 - \sum_i c_i^2\right)}}$$
;;
;; The calls, all return a double:
;;
;; * `(cohens-w group1 group2)`, `(cohens-w contingency-table)` - Cohen's w.
;; * `(cramers-v group1 group2)`, `(cramers-v contingency-table)` - Cramér's V.
;; * `(cramers-v-corrected group1 group2)`, `(cramers-v-corrected contingency-table)` - corrected V.
;; * `(tschuprows-t group1 group2)`, `(tschuprows-t contingency-table)` - Tschuprow's T.
;; * `(cramers-c group1 group2)`, `(cramers-c contingency-table)` - contingency coefficient.
;; * `(mcc group1 group2)`, `(mcc ct)` - Matthews correlation coefficient.

(book/parameters [{:name "`group1`, `group2`" :meaning "paired observations" :values "sequences of any values, of the same length"}
                  {:name "`contingency-table`, `ct`" :meaning "a table" :values "a map or rows of integer counts, at least two rows and two columns"}])

(def association-measures
  [["`cohens-w`" s/cohens-w] ["`cramers-v`" s/cramers-v] ["`cramers-v-corrected`" s/cramers-v-corrected] ["`tschuprows-t`" s/tschuprows-t] ["`cramers-c`" s/cramers-c]])

(book/table ["measure" "cylinders and gears" "hair and eyes"]
            (for [[label f] association-measures]
              [label (format "%.3f" (f cylinders gears)) (format "%.3f" (f hair-eyes))]))

;; The number of gears is related to the number of cylinders more strongly than the colour of eyes to the colour of
;; hair. The order of the categories does not matter for any of them except `mcc`:

[(s/cramers-v [[20 5] [5 20]]) (s/cramers-v [[5 20] [20 5]])]

[(s/mcc [[20 5] [5 20]]) (s/mcc [[5 20] [20 5]])]

(book/examples
 (s/cohens-w [[30 10] [5 55]])
 (s/cramers-v [[30 10] [5 55]])
 (s/cramers-v [:a :a :b :b] [1 1 2 1])
 (s/cramers-v-corrected [[3 1] [1 5]])
 (s/tschuprows-t [[10 5 2] [3 12 9]])
 (s/cramers-c [[10 0] [0 10]])
 (s/mcc [:yes :no :yes :no] [:yes :no :no :no])
 (s/mcc [1 1 1] [1 0 1]))

;; ## Entropy

(book/defined-functions "Entropy" '[entropy joint-entropy mutual-information theils-u])

;; Entropy measures how unpredictable a variable is. It answers the question about association in another way: how much
;; does the uncertainty of one variable drop when the other is known?
;;
;; * `entropy` - 0 for a constant, the largest, $\log K$, for $K$ equally frequent values. $p_x$ is the share of the
;;   value $x$:
;;
;; $$H(X) = -\sum_x p_x \log p_x$$
;;
;; * `joint-entropy` - the entropy of pairs:
;;
;; $$H(X, Y) = -\sum_{x,y} p_{xy} \log p_{xy}$$
;;
;; * `mutual-information` - the information shared by both, 0 for independent variables:
;;
;; $$I(X; Y) = H(X) + H(Y) - H(X, Y)$$
;;
;; * `theils-u` - the mutual information as a share of an entropy, between 0 and 1. It has a direction: which part of
;;   the uncertainty of $X$ does $Y$ remove?
;;
;; $$U(X \mid Y) = \frac{I(X; Y)}{H(X)}, \quad U = \frac{2\, I(X; Y)}{H(X) + H(Y)}$$
;;
;; The calls, all return a double:
;;
;; * `(entropy xs)`, `(entropy xs log-base)` - entropy.
;; * `(joint-entropy group1 group2)`, `(joint-entropy group1 group2 log-base)`, `(joint-entropy contingency-table)`,
;;   `(joint-entropy contingency-table log-base)` - entropy of pairs.
;; * `(mutual-information group1 group2)`, `(mutual-information group1 group2 log-base)`, `(mutual-information
;;   contingency-table)`, `(mutual-information contingency-table log-base)` - shared information.
;; * `(theils-u group1 group2)`, `(theils-u group1 group2 direction)`, `(theils-u contingency-table)`,
;;   `(theils-u contingency-table direction)` - shared information as a share.

(book/parameters [{:name "`xs`" :meaning "the observations" :values "a sequence of any values, or a map from a value to its count"}
                  {:name "`group1`, `group2`" :meaning "paired observations of $X$ and $Y$" :values "sequences of any values, of the same length"}
                  {:name "`contingency-table`" :meaning "a table, $X$ in the rows and $Y$ in the columns" :values "a map or rows of counts"}
                  {:name "`log-base`" :meaning "the unit" :values "a number above 1; default $e$, nats; 2, bits; 10, digits"}
                  {:name "`direction`" :meaning "whose uncertainty" :values "`:symmetric` (default) - the average of both; `:group1` - $U(X \\mid Y)$; `:group2` - $U(Y \\mid X)$"}])

;; #### A coin

;; In bits, the entropy of a fair coin is 1, one yes or no question. A loaded coin is easier to predict:

(charts/functions [["entropy" (fn [p] (s/entropy {:heads p :tails (- 1.0 p)} 2))]]
                  {:domain [0.001 0.999] :title "Entropy of a coin" :x "probability of heads" :y "entropy (bits)"})

;; #### The direction

;; The month determines the season, the season only narrows the month to three:

(def months (range 1 13))

(def seasons (map (fn [month] (nth [:winter :spring :summer :autumn] (quot (mod month 12) 3))) months))

(map vector months seasons)

(map (fn [direction] [direction (m/approx (s/theils-u months seasons direction) 4)]) [:group1 :group2 :symmetric])

;; `:group2` is 1, because the months tell everything about the seasons. The shared information is 2 bits, the choice of
;; one of four seasons:

(s/mutual-information months seasons 2)

(book/warning "Many categories"
              "A variable with a different value in each observation, such as an identifier, determines everything: `theils-u` in its direction is 1 without any real relation. Use variables with many observations per category.")

(book/examples
 (s/entropy [:a :b :c :d] 2)
 (s/entropy {:a 10 :b 10})
 (s/entropy [1 1 1 2] 10)
 (s/joint-entropy [1 1 2 2] [1 2 1 2] 2)
 (s/mutual-information [1 1 2 2] [1 2 1 2])
 (s/mutual-information [1 1 2 2] [:a :a :b :b])
 (s/theils-u [1 1 2 2] [:a :a :b :b])
 (s/joint-entropy [[1 1] [1 1]] 2)
 (s/mutual-information {[:a :x] 10 [:b :y] 10})
 (s/theils-u [[10 5] [0 15]] :group2)
 (s/theils-u [1 1 1] [1 2 3] :group1))

;; ## Agreement

(book/defined-functions "Agreement" '[cohens-kappa weighted-kappa])

;; Two raters put the same items into the same categories: two doctors, two annotators of texts, a person and a
;; program. The share of equal ratings is misleading, because a part of the agreement comes from chance. Kappa removes
;; it: 1 is a full agreement, 0 the agreement of two random raters, negative is worse than random.
;;
;; With the observed agreement $p_o$ and the agreement $p_e$ expected from the frequencies of the categories:
;;
;; $$p_o = \frac{1}{n}\sum_i O_{ii}, \quad p_e = \frac{1}{n^2}\sum_i r_i c_i, \quad \kappa = \frac{p_o - p_e}{1 - p_e}$$
;;
;; `weighted-kappa` is for **ordered** categories. A cell $(i, j)$ counts with the weight $w_{ij}$, so a small
;; difference is a partial agreement:
;;
;; $$p_o = \frac{1}{n}\sum_{ij} w_{ij} O_{ij}, \quad p_e = \frac{1}{n^2}\sum_{ij} w_{ij} r_i c_j$$
;;
;; $R$ is the largest category number. The ready weights are linear and quadratic:
;;
;; $$w_{ij} = 1 - \frac{|i - j|}{R}, \quad w_{ij} = 1 - \left(\frac{i - j}{R}\right)^2$$
;;
;; The calls, all return a double:
;;
;; * `(cohens-kappa group1 group2)`, `(cohens-kappa contingency-table)` - every disagreement counts the same.
;; * `(weighted-kappa contingency-table)`, `(weighted-kappa contingency-table-or-group1 weights-or-group2)`,
;;   `(weighted-kappa group1 group2 weights)` - with weights. The second argument is a sequence of ratings or the
;;   weights.

(book/parameters [{:name "`group1`, `group2`" :meaning "the ratings of both raters" :values "sequences of the same length; for `weighted-kappa` sorted values are the order of the categories"}
                  {:name "`contingency-table`" :meaning "a table of the ratings" :values "a map or rows of counts, the same order of categories in rows and columns"}
                  {:name "`weights`" :meaning "the weights $w_{ij}$"
                   :values "`:equal-spacing` (default) - linear; `:fleiss-cohen` - quadratic, large differences count much more; a function of $R$, $i$, $j$; a map `[i j]` to a weight, 0 for a missing pair"}])

;; #### Small and large disagreements

;; Two pairs of raters graded 100 reports as bad, average or good. The first pair disagrees by one grade, the second
;; confuses bad with good:

(def close-raters [[30 8 0] [7 30 5] [0 5 15]])

(def distant-raters [[30 0 8] [5 30 0] [7 5 15]])

(def grades ["bad" "average" "good"])

(defn graded-table [rows]
  (into {} (for [[grade1 row] (map vector grades rows) [grade2 n] (map vector grades row)] [[grade1 grade2] n])))

(graded-table close-raters)

(charts/arrange (for [[label rows] [["disagree by one grade" close-raters] ["confuse bad with good" distant-raters]]]
                  (charts/heat-table (graded-table rows) {:rows grades :columns grades :title label :color "reports" :x "rater 2" :y "rater 1"}))
                {:columns 2})

(book/table ["measure" "disagree by one grade" "confuse bad with good"]
            (for [[label f] [["`cohens-kappa`" s/cohens-kappa]
                             ["`weighted-kappa`" s/weighted-kappa]
                             ["`weighted-kappa`, `:fleiss-cohen`" (fn [rows] (s/weighted-kappa rows :fleiss-cohen))]]]
              [label (format "%.3f" (f close-raters)) (format "%.3f" (f distant-raters))]))

;; Both pairs agree on 75 reports, so `cohens-kappa` hardly sees a difference. The weighted versions do.

;; #### Own weights

;; An error by one grade is half an agreement, and confusing average with good is acceptable:

(def tolerant-weights {[0 0] 1.0 [1 1] 1.0 [2 2] 1.0 [0 1] 0.5 [1 0] 0.5 [1 2] 1.0 [2 1] 1.0})

(s/weighted-kappa close-raters tolerant-weights)

(book/possible-issue "Rare categories"
                     "When almost all the items belong to one category, chance alone gives a high agreement and kappa is low, even negative, for raters who agree on 90% of items. Gwet's AC1 doesn't have this effect. Report the share of equal ratings too:"
                     (book/examples
                      (s/cohens-kappa [[90 5] [5 0]])
                      (:gwets-ac1 (s/contingency-2x2-measures [[90 5] [5 0]]))
                      (s/cohens-kappa [[45 5] [5 45]])))

(book/examples
 (s/cohens-kappa [[20 5] [10 15]])
 (s/cohens-kappa [:yes :no :yes :no] [:yes :no :no :no])
 (s/weighted-kappa [[20 5] [10 15]])
 (s/weighted-kappa [1 2 3 3] [1 2 2 3])
 (s/weighted-kappa [1 2 3 3] [1 2 2 3] :fleiss-cohen)
 (s/weighted-kappa [[20 5] [10 15]] (fn [_R i j] (if (= i j) 1.0 0.0))))

;; ## Comparison

;; #### From independence to a perfect relation

;; Tables of 1600 observations change step by step from independent variables to a perfect relation, a square table of
;; 4×4 and a wide one of 2×4. $t$ is the share of the perfect relation:

(defn square-table [t]
  (for [i (range 4)] (for [j (range 4)] (long (+ (* 100 (- 10 t) 0.1) (if (= i j) (* 40 t) 0))))))

(defn wide-table [t]
  (for [i (range 2)] (for [j (range 4)] (long (+ (* 200 (- 10 t) 0.1) (if (= i (quot j 2)) (* 40 t) 0))))))

(charts/arrange (for [[label table-of] [["4×4" square-table] ["2×4" wide-table]]
                      t [0 5 10]]
                  (charts/heat-table (s/rows->contingency-table (table-of t))
                                     {:colour-domain [0 400] :title (str label ", t = " (/ t 10.0)) :color "count" :x "column" :y "row"}))
                {:columns 3 :height 620 :title "Independent variables, half of a relation, a perfect relation"})

(defn association-curves [table-of]
  (for [[label f] [["cohens-w" s/cohens-w] ["cramers-v" s/cramers-v] ["tschuprows-t" s/tschuprows-t]
                   ["cramers-c" s/cramers-c] ["theils-u" s/theils-u]]]
    [label (for [t (range 11)] [(/ t 10.0) (f (table-of t))])]))

(charts/series-panels [["table 4×4" (association-curves square-table)] ["table 2×4" (association-curves wide-table)]]
                      {:title "Measures of the same relation in two tables" :x "t" :y "measure" :height 420})

;; * Cramér's V grows from 0 to 1 in proportion to $t$ in both tables. In samples of this size the corrected version is
;;   almost the same.
;; * T equals V in the 4×4 table, where its line covers that of V, and does not reach 1 in the 2×4 one.
;; * w equals V in the 2×4 table, because the smaller dimension minus one is 1. There its line is covered by that of V.
;; * C stays below 1, w exceeds 1 in the 4×4 table.
;; * Theil's U is small for weak relations. Its values can't be compared with those of V.

;; #### Independent variables in small samples

;; Two independent variables with four equally likely values. The mean of 300 random samples for each size:

(defn mean-of-samples [f n]
  (let [rng (r/rng :mersenne n)
        sample (fn [] (doall (repeatedly n (fn [] (r/irandom rng 4)))))]
    (s/mean (remove m/nan? (repeatedly 300 (fn [] (f (sample) (sample))))))))

(charts/series (for [[label f] [["cramers-v" s/cramers-v] ["cramers-v-corrected" s/cramers-v-corrected] ["theils-u" s/theils-u]]]
                 [label (for [n [20 40 80 160 320 640]] [n (mean-of-samples f n)])])
               {:log-x? true :title "Measures of independent variables, the true value is 0" :x "observations" :y "mean value"})

;; With 40 observations V is about 0.27 without any relation. The corrected version is much closer to 0, so use it for
;; small samples and tables with many cells.

;; ## Use cases

;; #### Hair and eyes

;; Are the colours of hair and eyes related, and which combinations are unusual?
;;
;; 1. Draw the table. The largest cells only reflect the most frequent colours.
;; 2. Compute the counts expected for independent colours.
;; 3. Colour the cells by the Pearson residuals, the differences in units of their approximate standard deviation:
;;
;; $$e_{ij} = \frac{O_{ij} - E_{ij}}{\sqrt{E_{ij}}}$$
;;
;; 4. Measure the strength of the relation.

;; Step 1 is the second chart of [Tables](#tables). Step 2:

(def expected-colours
  (let [{:keys [rows cols n]} (s/contingency-table->marginals hair-eyes)]
    (into {} (for [[hair row-total] rows [eyes column-total] cols]
               [[hair eyes] (/ (* row-total column-total) n)]))))

;; Step 3:

(def colour-residuals
  (into {} (for [[cell expected] expected-colours]
             [cell (/ (- (hair-eyes cell) expected) (m/sqrt expected))])))

(charts/heat-table hair-eyes {:colours colour-residuals :diverging? true :title "Counts coloured by residuals" :color "residual" :x "eyes" :y "hair"})

;; Red cells have more students than expected, blue ones fewer. Blond hair goes with blue eyes and rarely with brown
;; ones, black hair the other way round. χ² is the sum of the squared residuals:

(s/sum (map m/sq (vals colour-residuals)))

;; Step 4. The relation is clear and far from perfect:

(s/cramers-v-corrected hair-eyes)

;; #### Which feature tells most about the engine?

;; Guess the number of cylinders of a car from its other features:
;;
;; 1. Choose the categorical features. Cut the numeric weight into four groups of equal size by its quartiles.
;; 2. For each feature compute the share of the uncertainty of the cylinders which it removes.
;; 3. Sort them.

;; Step 1:

(def weight-quartiles (s/quantiles (map :wt cars) [0.25 0.5 0.75]))

(def weight-group (map (fn [{:keys [wt]}] (count (filter (fn [q] (> wt q)) weight-quartiles))) cars))

(def features {"gears" (map :gear cars) "carburettors" (map :carb cars) "transmission" (map :am cars)
               "engine shape" (map :vs cars) "weight group" weight-group})

;; Step 2:

(def explained (update-vals features (fn [feature] (s/theils-u cylinders feature :group1))))

;; Step 3:

(charts/value-bars (sort-by (comp - val) explained)
                   {:title "Share of the uncertainty of cylinders removed by a feature" :x "Theil's U"})

;; The weight group tells most, more than half of the uncertainty. The type of transmission tells least.

;; ## Reference

(reference/reference)
