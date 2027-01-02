^:kindly/hide-code
(ns statistics.effect-size
  (:require [fastmath.stats :as s]
            [fastmath.random :as r]
            [fastmath.kernel :as k]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats)

;; # Effect size {.unnumbered}

;; A p-value tells whether an effect can be chance, an effect size tells **how large** it is. With enough data every
;; tiny difference is significant, so report both. This page covers:
;;
;; * **Small, medium, large**: what the usual labels mean and where they come from.
;; * **Pooled spread**: `pooled-stddev`, `pooled-variance` and `pooled-mad`, the common unit of several groups.
;; * **Difference of means**: `cohens-d`, `hedges-g*`, `glass-delta`, and `cohens-d-ci` with an interval.
;; * **Ratio of means**: `means-ratio`, how many times larger.
;; * **Order of values**: `cliffs-delta`, `ameasure` and `wmw-odds`, how often a value of one group exceeds the other.
;; * **Overlap**: `p-overlap` and Cohen's U, how much two distributions have in common.
;; * **Variance explained by a variable**: `r2-determination`, `omega-sq`, `cohens-f` for pairs of numbers, and
;;   `cohens-q` for two correlations.
;; * **Variance explained by groups**: `anova-eta-sq` and its relatives, `rank-epsilon-sq` for ranks.
;; * **Comparison**: the bias in small samples and the influence of an outlier.
;; * **Use cases**: reports of a comparison of two groups and of an experiment with three.
;;
;; Effect sizes of tables of counts, such as Cramér's V and the odds ratio, are on the page
;; [Contingency tables](statistics.contingency.html).

(require '[fastmath.stats :as s]
         '[fastmath.random :as r]
         '[fastmath.kernel :as k])

;; ## Small, medium, large

;; Cohen proposed values for effects called small, medium and large. They are conventions, **not rules**, and he
;; recommended them only when nothing better is known. Compare an effect with others from the same field first: a small
;; effect of a cheap drug on a frequent illness can be important.

(book/table ["function" "small" "medium" "large"]
            [["`cohens-d`, `hedges-g`" "0.2" "0.5" "0.8"]
             ["`cliffs-delta`" "0.147" "0.33" "0.474"]
             ["`pearson-r`" "0.1" "0.3" "0.5"]
             ["`cohens-q`" "0.1" "0.3" "0.5"]
             ["`cohens-f`, `anova-cohens-f`" "0.1" "0.25" "0.4"]
             ["`cohens-f2` in regression" "0.02" "0.15" "0.35"]
             ["`anova-eta-sq`" "0.01" "0.06" "0.14"]
             ["`cohens-w`" "0.1" "0.3" "0.5"]])

;; The thresholds of Cliff's δ are credited to Romano et al. (2006).
;;
;; Cohen's f and η² describe the same effect, the differences of several groups, on two scales. η² (`anova-eta-sq`) is
;; the share of the variance explained by the groups, and $f^2$ is the ratio of the explained variance to the rest. One
;; can be computed from the other:
;;
;; $$f^2 = \frac{\eta^2}{1 - \eta^2}, \quad \eta^2 = \frac{f^2}{1 + f^2}$$
;;
;; So the thresholds 0.1, 0.25 and 0.4 of f give those of η², rounded in the table to 0.01, 0.06 and 0.14:

(map (fn [f] (/ (* f f) (inc (* f f)))) [0.1 0.25 0.4])

;; ## Pooled spread

(book/defined-functions "Pooled spread" '[pooled-variance pooled-stddev pooled-mad])

;; Several groups with different centres can share one spread. The pooled spread estimates it from all the groups, each
;; around its own centre. It is the unit of `cohens-d`.
;;
;; For $k$ groups of the sizes $n_j$ with the variances $s_j^2$, and $n = \sum_j n_j$:
;;
;; * `:unbiased` (default):
;;
;; $$s_p^2 = \frac{\sum_j (n_j - 1) s_j^2}{n - k}$$
;;
;; * `:biased`:
;;
;; $$s_p^2 = \frac{\sum_j (n_j - 1) s_j^2}{n}$$
;;
;; * `:avg`, each group counts the same:
;;
;; $$s_p^2 = \frac{1}{k} \sum_j s_j^2$$
;;
;; `pooled-stddev` is the root of `pooled-variance`. `pooled-mad` resists outliers: it is the median of the distances of
;; all the values from the medians of their own groups, multiplied by a constant $c$:
;;
;; $$c \cdot \underset{i,\,j}{\text{median}}\ \lvert x_{ij} - \text{median}(x_j) \rvert$$
;;
;; where $x_j$ is the group $j$ and $x_{ij}$ its value $i$.
;;
;; The calls, all return a double:
;;
;; * `(pooled-variance groups)`, `(pooled-variance groups method)` - pooled variance.
;; * `(pooled-stddev groups)`, `(pooled-stddev groups method)` - pooled standard deviation.
;; * `(pooled-mad groups)`, `(pooled-mad groups const)` - pooled robust spread.

(book/parameters [{:name "`groups`" :meaning "the samples" :values "a sequence of sequences of numbers"}
                  {:name "`method`" :meaning "how to combine the variances" :values "`:unbiased` (default), `:biased`, `:avg`"}
                  {:name "`const`" :meaning "the constant $c$" :values "a number, default 1.4826, which gives the standard deviation of normal data"}])

;; The spread of all the values together is larger, because it includes the distance of the centres:

(def two-levels [[1 2 3] [11 12 13]])

[(s/pooled-stddev two-levels) (s/stddev (flatten two-levels))]

(book/examples
 (s/pooled-variance [[1 2 3] [2 4 6 8]])
 (s/pooled-variance [[1 2 3] [2 4 6 8]] :biased)
 (s/pooled-variance [[1 2 3] [2 4 6 8]] :avg)
 (s/pooled-stddev [[1 2 3] [2 4 6 8]])
 (s/pooled-stddev [[1 2 3] [2 4 6 8]] :avg)
 (s/pooled-mad [[1 2 3] [2 4 6 800]])
 (s/pooled-mad [[1 2 3] [2 4 6 800]] 1.0))

;; ## Difference of means

(book/defined-functions "Difference of means" '[cohens-d cohens-d-corrected hedges-g hedges-g-corrected hedges-g* glass-delta cohens-d-ci])

;; How many standard deviations lie between the means of two independent groups? The answer has no unit, so it can be
;; compared between studies which measured different things. It is positive when the first group has the larger mean.
;;
;; * `cohens-d` divides by the pooled standard deviation $s_p$. `hedges-g` is the same with the `:unbiased` method:
;;
;; $$d = \frac{\bar{x}_1 - \bar{x}_2}{s_p}$$
;;
;; * `glass-delta` divides by the standard deviation of the second group, the control. Use it when the treatment can
;;   change the spread too:
;;
;; $$\Delta = \frac{\bar{x}_1 - \bar{x}_2}{s_2}$$
;;
;; * `hedges-g*` corrects $d$, which is too large in small samples. With $\nu = n_1 + n_2 - 2$:
;;
;; $$g^* = d\, \frac{\Gamma(\nu/2)}{\sqrt{\nu/2}\ \Gamma((\nu-1)/2)}$$
;;
;; * `cohens-d-corrected` and `hedges-g-corrected` use the approximation of the correction (for the method `:biased`,
;;   $\nu = n_1 + n_2$):
;;
;; $$d_{corr} = d \left(1 - \frac{3}{4\nu - 1}\right)$$
;;
;; `cohens-d-ci` adds a confidence interval, from the noncentral t distribution. It assumes normal data with equal
;; variances.
;;
;; The calls. Each function also accepts one pair `[group1 group2]`:
;;
;; * `(cohens-d group1 group2)`, `(cohens-d group1 group2 method)`, `(cohens-d [group1 group2])` - return a double.
;; * `(cohens-d-corrected group1 group2)`, `(cohens-d-corrected group1 group2 method)`,
;;   `(cohens-d-corrected [group1 group2])` - return a double.
;; * `(hedges-g group1 group2)`, `(hedges-g [group1 group2])` - return a double.
;; * `(hedges-g-corrected group1 group2)`, `(hedges-g-corrected [group1 group2])` - return a double.
;; * `(hedges-g* group1 group2)`, `(hedges-g* [group1 group2])` - return a double.
;; * `(glass-delta group1 group2)`, `(glass-delta [group1 group2])` - return a double.
;; * `(cohens-d-ci group1 group2)`, `(cohens-d-ci group1 group2 params)`, `(cohens-d-ci [group1 group2])` - return a
;;   vector of the lower end, the upper end and $d$.

(book/parameters [{:name "`group1`, `group2`" :meaning "two independent samples, for `glass-delta` the second one is the control" :values "numbers, at least two in each"}
                  {:name "`method`" :meaning "the pooled spread" :values "`:unbiased` (default), `:biased`, `:avg`, see [Pooled spread](#pooled-spread)"}
                  {:name "`:alpha`" :meaning "1 minus the level of the interval" :values "between 0 and 1, default 0.05"}])

;; #### How d looks

;; Two normal distributions with the standard deviation 1, shifted by $d$:

(def standard-density (fn [x] (r/pdf r/default-normal x)))

(defn shifted-density [d] (fn [x] (standard-density (- x d))))

(charts/panels (for [d [0.2 0.5 0.8 2.0]] [(str "d = " d) [["control" standard-density] ["shifted" (shifted-density d)]]])
               {:domain [-4 6] :title "Shift by d standard deviations" :x "x" :y "density"})

;; Even a "large" effect of 0.8 leaves most of both distributions in common.

;; #### Two transmissions

;; The fuel consumption of 32 cars with automatic and manual transmission:

(def cars (data/dataset :mtcars))

(data/data-table cars)

(data/source-note :mtcars)

(def automatic (map :mpg (filter (fn [car] (zero? (:am car))) cars)))

(def manual (map :mpg (remove (fn [car] (zero? (:am car))) cars)))

(charts/groups [["automatic" automatic] ["manual" manual]] {:title "Fuel consumption by transmission" :y "mpg"})

(book/table ["function" "value"]
            (for [[label f] [["`cohens-d`" s/cohens-d] ["`cohens-d` with `:avg`" (fn [a b] (s/cohens-d a b :avg))]
                             ["`cohens-d-corrected`" s/cohens-d-corrected] ["`hedges-g*`" s/hedges-g*] ["`glass-delta`" s/glass-delta]]]
              [label (format "%.3f" (f manual automatic))]))

;; The manual cars go further by about 1.5 pooled standard deviations. Glass's Δ is larger, because the cars with
;; automatic transmission vary less:

[(s/stddev manual) (s/stddev automatic)]

;; The 95% interval of $d$ is wide, as usual for small samples:

(s/cohens-d-ci manual automatic)

(book/warning "Paired samples"
              "These functions assume independent groups. For two measurements of the same subjects divide the mean of the differences by their standard deviation.")

(book/examples
 (s/cohens-d [2 4 6 8] [1 2 3 4])
 (s/cohens-d [2 4 6 8] [1 2 3 4] :avg)
 (s/cohens-d [2 4 6 8] [1 2 3 4] :biased)
 (s/cohens-d [[1 2 3 4] [2 4 6 8]])
 (s/hedges-g [2 4 6 8] [1 2 3 4])
 (s/hedges-g-corrected [2 4 6 8] [1 2 3 4])
 (s/hedges-g* [2 4 6 8] [1 2 3 4])
 (s/glass-delta [2 4 6 8] [1 2 3 4])
 (s/cohens-d-ci [2 4 6 8] [1 2 3 4])
 (s/cohens-d-ci [2 4 6 8] [1 2 3 4] {:alpha 0.32})
 (s/cohens-d [1 1] [2 2]))

;; ## Ratio of means

(book/defined-functions "Ratio of means" '[means-ratio means-ratio-corrected])

;; For positive quantities with a natural zero, such as time, mass or price, a ratio is easier to explain than a
;; difference: "30% longer".
;;
;; $$R = \frac{\bar{x}_1}{\bar{x}_2}$$
;;
;; The corrected version removes a part of the bias in small samples:
;;
;; $$R_{corr} = R \exp\left(\frac12 \left(\frac{s_1^2}{n_1 \bar{x}_1^2} - \frac{s_2^2}{n_2 \bar{x}_2^2}\right)\right)$$
;;
;; The calls, all return a double:
;;
;; * `(means-ratio group1 group2)`, `(means-ratio [group1 group2])` - the ratio.
;; * `(means-ratio group1 group2 adjusted?)` - corrected when `adjusted?` is true.
;; * `(means-ratio-corrected group1 group2)`, `(means-ratio-corrected [group1 group2])` - the corrected ratio.

(book/parameters [{:name "`group1`, `group2`" :meaning "two independent samples" :values "positive numbers"}
                  {:name "`adjusted?`" :meaning "correct for the size of the samples" :values "`false` (default), `true`"}])

;; Manual cars go 42% further on a gallon:

[(s/means-ratio manual automatic) (s/means-ratio-corrected manual automatic)]

(book/examples
 (s/means-ratio [2 4 6] [1 2 3])
 (s/means-ratio [2 4 6] [1 2 9] true)
 (s/means-ratio-corrected [2 4 6] [1 2 9]))

;; ## Order of values

(book/defined-functions "Order of values" '[cliffs-delta ameasure wmw-odds])

;; Take a random value of each group. How often is the first one larger? The answer uses only the order of the values,
;; so it does not depend on the shape of the distributions or on outliers, and works for grades and ranks.
;;
;; * `ameasure`, Vargha and Delaney's $A$, the probability itself, ties count as a half. 0.5 means no tendency:
;;
;; $$A = P(X_1 > X_2) + \tfrac12 P(X_1 = X_2)$$
;;
;; * `cliffs-delta` - the same on a scale from -1 (all the values of the first group are smaller) to 1:
;;
;; $$\delta = P(X_1 > X_2) - P(X_1 < X_2) = 2A - 1$$
;;
;; * `wmw-odds` - the same as odds, from 0 to infinity, 1 means no tendency:
;;
;; $$\psi = \frac{A}{1 - A} = \frac{1 + \delta}{1 - \delta}$$
;;
;; The test for these effects is `mann-whitney-test` on the page
;; [Tests of location and variance](statistics.tests_location.html).
;;
;; The calls, all return a double:
;;
;; * `(ameasure group1 group2)`, `(ameasure [group1 group2])` - the probability.
;; * `(cliffs-delta group1 group2)`, `(cliffs-delta [group1 group2])` - the difference of probabilities.
;; * `(wmw-odds group1 group2)`, `(wmw-odds [group1 group2])` - the odds.

(book/parameters [{:name "`group1`, `group2`" :meaning "two independent samples" :values "numbers"}])

[(s/ameasure manual automatic) (s/cliffs-delta manual automatic) (s/wmw-odds manual automatic)]

;; A random manual car goes further than a random automatic one with the probability 0.83.

(book/warning "No tendency is not the same distribution"
              "The values 0.5, 0 and 1 of these measures mean only that neither group tends to be larger. The distributions can still differ, for example in the spread.")

;; Two samples with the same centre and a different spread:

(s/cliffs-delta [4 5 6] [0 5 10])

(book/examples
 (s/ameasure [3 4 5] [1 2 3])
 (s/cliffs-delta [3 4 5] [1 2 3])
 (s/cliffs-delta [[1 2 3] [3 4 5]])
 (s/wmw-odds [1 3] [1 2])
 (s/wmw-odds [3 4 5] [0 1 2])
 (s/ameasure [1 2 3] [1 2 3]))

;; ## Overlap

(book/defined-functions "Overlap" '[p-overlap cohens-u1-normal cohens-u2-normal cohens-u3-normal cohens-u1 cohens-u2 cohens-u3])

;; How much do two distributions have in common?
;;
;; `p-overlap` estimates both densities with a kernel and computes the area under the lower of them, 1 for identical
;; samples, 0 for separate ones:
;;
;; $$\text{overlap} = \int \min\left(\hat{f}_1(x), \hat{f}_2(x)\right) dx$$
;;
;; Cohen's U are three ways to express the difference of two normal distributions with the same variance, from
;; `cohens-d`. $\Phi$ is the distribution function of the normal distribution:
;;
;; * `cohens-u1-normal` - the share of the area of both distributions together which they do **not** share. 0 means
;;   identical ones:
;;
;; $$U_1 = \frac{2\Phi(|d|/2) - 1}{\Phi(|d|/2)}$$
;;
;; * `cohens-u2-normal` - the share $p$ such that the upper $p$ of the higher group exceeds the lower $p$ of the other
;;   one. From 0.5 for identical ones to 1:
;;
;; $$U_2 = \Phi(|d|/2)$$
;;
;; * `cohens-u3-normal` - the share of the second group below the mean of the first one. 0.5 for equal means, it
;;   depends on the order of the groups:
;;
;; $$U_3 = \Phi(d)$$
;;
;; `cohens-u1`, `cohens-u2` and `cohens-u3` estimate them from the values, without the normal distribution. `cohens-u3`
;; uses the median of the first group.
;;
;; The calls, all return a double:
;;
;; * `(p-overlap group1 group2)`, `(p-overlap group1 group2 params)`, `(p-overlap [group1 group2])` - the common area.
;; * `(cohens-u1-normal group1 group2)`, `(cohens-u1-normal group1 group2 method)`, `(cohens-u1-normal d)` - normal
;;   $U_1$.
;; * `(cohens-u2-normal group1 group2)`, `(cohens-u2-normal group1 group2 method)`, `(cohens-u2-normal d)` - normal
;;   $U_2$.
;; * `(cohens-u3-normal group1 group2)`, `(cohens-u3-normal group1 group2 method)`, `(cohens-u3-normal d)` - normal
;;   $U_3$.
;; * `(cohens-u1 group1 group2)`, `(cohens-u1 [group1 group2])` - $U_1$ from the values.
;; * `(cohens-u2 group1 group2)`, `(cohens-u2 [group1 group2])` - $U_2$ from the values.
;; * `(cohens-u3 group1 group2)`, `(cohens-u3 group1 group2 estimation-strategy)`, `(cohens-u3 [group1 group2])` - $U_3$
;;   from the values.

(book/parameters [{:name "`group1`, `group2`" :meaning "two independent samples" :values "numbers"}
                  {:name "`d`" :meaning "Cohen's $d$ computed before" :values "a number"}
                  {:name "`method`" :meaning "the method of `cohens-d`" :values "`:unbiased` (default), `:biased`, `:avg`"}
                  {:name "`estimation-strategy`" :meaning "the definition of the median" :values (str "`:legacy` (default) or `:r1` to `:r9`, see " (book/see "statistics/location_spread.clj" "Quantiles"))}
                  {:name "`:kde`" :meaning "the kernel of `p-overlap`" :values (str "a keyword, default `:gaussian`, see " (book/see "kernels/density.clj" nil "Kernel density"))}
                  {:name "`:bandwidth`" :meaning "the width of the kernel" :values "a positive number; default chosen from each sample"}
                  {:name "`:steps`" :meaning "the number of intervals of the integration" :values "a positive integer, default 500"}
                  {:name "`:min-iterations`" :meaning "iterations of the integration in each interval" :values "an integer, at least 2, default 3"}])

(def manual-density (k/kernel-density :gaussian manual))

(def automatic-density (k/kernel-density :gaussian automatic))

(def lower-density (fn [x] (min (manual-density x) (automatic-density x))))

(charts/area [["automatic" automatic-density] ["manual" manual-density]]
             {:domain [0 45] :region lower-density :shade "common area" :title "Densities of the fuel consumption" :x "mpg" :y "density"})

(s/p-overlap manual automatic)

;; About half of the area is common. The integration is numerical, so identical samples give almost 1.

(book/table ["measure" "assuming normal distributions" "from the values"]
            [["U1" (format "%.3f" (s/cohens-u1-normal manual automatic)) (format "%.3f" (s/cohens-u1 manual automatic))]
             ["U2" (format "%.3f" (s/cohens-u2-normal manual automatic)) (format "%.3f" (s/cohens-u2 manual automatic))]
             ["U3" (format "%.3f" (s/cohens-u3-normal manual automatic)) (format "%.3f" (s/cohens-u3 manual automatic))]])

;; U3: about nine of ten automatic cars use more fuel than a typical manual one.

(charts/functions [["U1" (fn [d] (s/cohens-u1-normal d))] ["U2" (fn [d] (s/cohens-u2-normal d))] ["U3" (fn [d] (s/cohens-u3-normal d))]]
                  {:domain [-3 3] :title "Cohen's U of normal distributions" :x "d" :y "U"})

(book/possible-issue "U1 and U2 of small samples"
                     "Computed from the values, U1 and U2 do not reach 1 even for separate samples, with $n$ values in each group they are at most $(n-2)/(n-1)$ and $1 - 1/n$. They change in steps:"
                     (book/examples
                      (s/cohens-u2 [1 2 3 4] [11 12 13 14])
                      (s/cohens-u2 (range 100) (range 200 300))
                      (s/cohens-u1 (range 101) (range 200 301))))

(book/examples
 (s/p-overlap [1 2 3 4] [1 2 3 4])
 (s/p-overlap [1 2 3 4] [3 4 5 6])
 (s/p-overlap [1 2 3 4] [3 4 5 6] {:kde :epanechnikov :steps 1000})
 (s/p-overlap [1 2 3 4] [3 4 5 6] {:bandwidth 0.2 :min-iterations 5})
 (s/cohens-u1-normal 0.8)
 (s/cohens-u2-normal 0.8)
 (s/cohens-u3-normal 0.8)
 (s/cohens-u3-normal -0.8)
 (s/cohens-u3-normal [2 4 6 8] [1 2 3 4] :avg)
 (s/cohens-u3 [2 4 6 8] [1 2 3 4])
 (s/cohens-u3 [2 4 6 8] [1 2 3 4] :r1))

;; ## Variance explained by a variable

(book/defined-functions "Variance explained by a variable" '[pearson-r r2-determination eta-sq omega-sq epsilon-sq cohens-f2 cohens-f cohens-q])

;; Which part of the variance of one numeric variable is explained by a straight line in another one? 0 is nothing, 1 is
;; everything.
;;
;; With the sum of squares explained by the line $SS_{reg}$, the total one $SS_{tot}$, and the mean squared residual
;; $MS_{res} = SS_{res}/(n - 2)$:
;;
;; * `r2-determination` - the share in the sample, the square of Pearson's r. `eta-sq` is the same value computed by a
;;   regression, `pearson-r` is `pearson-correlation`:
;;
;; $$R^2 = \frac{SS_{reg}}{SS_{tot}} = r^2$$
;;
;; * `omega-sq` and `epsilon-sq` - estimates of the share in the population, a bit smaller, because a line explains
;;   something by chance even in random data:
;;
;; $$\omega^2 = \frac{SS_{reg} - p\, MS_{res}}{SS_{tot} + MS_{res}}, \quad \varepsilon^2 = \frac{SS_{reg} - MS_{res}}{SS_{tot}}$$
;;
;; * `cohens-f2` and its root `cohens-f` - the ratio of the explained and the unexplained variance, for $R^2$ or another
;;   share $v$:
;;
;; $$f^2 = \frac{v}{1 - v}, \quad f = \sqrt{f^2}$$
;;
;; * `cohens-q` - the difference of two **correlations** after Fisher's transformation. A difference near 1 is harder to
;;   get than the same difference near 0:
;;
;; $$q = \text{artanh}(r_1) - \text{artanh}(r_2)$$
;;
;; The calls, all return a double. The functions of two groups, except `cohens-q`, also accept one pair
;; `[group1 group2]`:
;;
;; * `(pearson-r group1 group2)`, `(pearson-r [group1 group2])` - the correlation.
;; * `(r2-determination group1 group2)`, `(r2-determination [group1 group2])` - $R^2$.
;; * `(eta-sq group1 group2)`, `(eta-sq [group1 group2])` - $R^2$.
;; * `(omega-sq group1 group2)`, `(omega-sq group1 group2 degrees-of-freedom)`, `(omega-sq [group1 group2])` -
;;   $\omega^2$.
;; * `(epsilon-sq group1 group2)`, `(epsilon-sq [group1 group2])` - $\varepsilon^2$.
;; * `(cohens-f2 group1 group2)`, `(cohens-f2 group1 group2 type)`, `(cohens-f2 [group1 group2])` - $f^2$.
;; * `(cohens-f group1 group2)`, `(cohens-f group1 group2 type)`, `(cohens-f [group1 group2])` - $f$.
;; * `(cohens-q r1 r2)` - from two correlations.
;; * `(cohens-q group1 group2a group2b)` - correlations of `group1` with the other two.
;; * `(cohens-q group1a group2a group1b group2b)` - correlations of two separate pairs.

(book/parameters [{:name "`group1`" :meaning "the explained variable" :values "numbers"}
                  {:name "`group2`" :meaning "the explaining variable" :values "numbers, as many as in `group1`"}
                  {:name "`degrees-of-freedom`" :meaning "the number $p$ in $\\omega^2$" :values "a number, default 1"}
                  {:name "`type`" :meaning "the share $v$" :values "`:eta` (default) - $R^2$; `:omega` - $\\omega^2$; `:epsilon` - $\\varepsilon^2$; or a function of both groups"}
                  {:name "`r1`, `r2`" :meaning "correlations" :values "numbers between -1 and 1"}
                  {:name "`group2a`, `group2b`, `group1a`, `group1b`" :meaning "the variables of the compared correlations" :values "numbers"}])

;; The weight of a car explains about 75% of the variance of its fuel consumption:

(def mpg (map :mpg cars))

(def weight (map :wt cars))

(book/table ["function" "value"]
            (for [[label f] [["`r2-determination`" s/r2-determination] ["`omega-sq`" s/omega-sq] ["`epsilon-sq`" s/epsilon-sq]
                             ["`cohens-f2`" s/cohens-f2] ["`cohens-f`" s/cohens-f]]]
              [label (format "%.3f" (f mpg weight))]))

;; Does the weight describe the fuel consumption better than the time of a quarter mile? The correlations have opposite
;; signs, so compare their absolute values:

(s/cohens-q (abs (s/pearson-r mpg weight)) (abs (s/pearson-r mpg (map :qsec cars))))

;; #### The same difference of correlations

;; From 0.1 to 0.2 is a small step, from 0.89 to 0.99 a large one:

[(s/cohens-q 0.2 0.1) (s/cohens-q 0.99 0.89)]

(book/examples
 (s/pearson-r [1 2 3 4] [1 3 2 4])
 (s/r2-determination [1 2 3 4] [1 3 2 4])
 (s/eta-sq [1 2 3 4] [1 3 2 4])
 (s/omega-sq [1 2 3 4] [1 3 2 4])
 (s/omega-sq [1 2 3 4 5 7] [1 3 2 4 6 5] 2)
 (s/epsilon-sq [1 2 3 4] [1 3 2 4])
 (s/cohens-f2 [1 2 3 4] [1 3 2 4])
 (s/cohens-f2 [1 2 3 4] [1 3 2 4] :omega)
 (s/cohens-f [1 2 3 4] [1 3 2 4] :epsilon)
 (s/cohens-q [1 2 3 4] [1 3 2 4] [2 1 3 4]))

;; ## Variance explained by groups

(book/defined-functions "Variance explained by groups" '[anova-eta-sq anova-omega-sq anova-epsilon-sq anova-cohens-f2 anova-cohens-f anova-eta-sq-ci rank-eta-sq rank-epsilon-sq])

;; Which part of the variance of a numeric variable is explained by the division into two or more groups? These
;; functions belong to the analysis of variance, see [Tests of location and variance](statistics.tests_location.html).
;;
;; The total sum of squares splits into the part between the groups and the part within them. For $k$ groups of $n_j$
;; values with the means $\bar{x}_j$, and the mean $\bar{x}$ of all $n$ values:
;;
;; $$SS_{between} = \sum_j n_j (\bar{x}_j - \bar{x})^2, \quad SS_{within} = \sum_j \sum_i (x_{ij} - \bar{x}_j)^2, \quad MS_{within} = \frac{SS_{within}}{n - k}$$
;;
;; * `anova-eta-sq` - the share in the sample, larger than in the population:
;;
;; $$\eta^2 = \frac{SS_{between}}{SS_{between} + SS_{within}}$$
;;
;; * `anova-epsilon-sq` and `anova-omega-sq` - estimates of the share in the population. Negative results are replaced
;;   by 0:
;;
;; $$\varepsilon^2 = \frac{SS_{between} - (k-1)\, MS_{within}}{SS_{between} + SS_{within}}, \quad \omega^2 = \frac{SS_{between} - (k-1)\, MS_{within}}{SS_{between} + SS_{within} + MS_{within}}$$
;;
;; * `anova-cohens-f2` and `anova-cohens-f` - the ratio of the explained and the unexplained variance and its root. $f$
;;   is the effect size of ANOVA in `power-analysis`.
;; * `anova-eta-sq-ci` - $\eta^2$ with a confidence interval, from the noncentral F distribution.
;; * `rank-eta-sq` and `rank-epsilon-sq` - for ranks, from the statistic $H$ of `kruskal-test`:
;;
;; $$\eta^2_H = \max\left(0, \frac{H - k + 1}{n - k}\right), \quad \varepsilon^2_H = \frac{H}{n - 1}$$
;;
;; The calls:
;;
;; * `(anova-eta-sq xss)`, `(anova-omega-sq xss)`, `(anova-epsilon-sq xss)` - return a double.
;; * `(anova-cohens-f2 xss)`, `(anova-cohens-f2 xss type)` - return a double.
;; * `(anova-cohens-f xss)`, `(anova-cohens-f xss type)` - return a double.
;; * `(anova-eta-sq-ci xss)`, `(anova-eta-sq-ci xss params)` - return a vector of the lower end, the upper end and
;;   $\eta^2$.
;; * `(rank-eta-sq xss)`, `(rank-epsilon-sq xss)` - return a double.

(book/parameters [{:name "`xss`" :meaning "the groups" :values "a sequence of sequences of numbers, two or more"}
                  {:name "`type`" :meaning "the share used by $f^2$" :values "`:eta` (default), `:omega`, `:epsilon`, or a function of `xss`"}
                  {:name "`:alpha`" :meaning "1 minus the level of the interval" :values "between 0 and 1, default 0.05"}])

;; The weight of plants in three groups, a control and two treatments:

(def plants (data/dataset :PlantGrowth))

(data/data-table plants)

(data/source-note :PlantGrowth)

(def plant-groups (map (fn [group] (map :weight (filter (fn [row] (= group (:group row))) plants))) ["ctrl" "trt1" "trt2"]))

(charts/groups (map vector ["control" "treatment 1" "treatment 2"] plant-groups) {:title "Weight of plants" :y "dried weight"})

(book/table ["function" "value"]
            (for [[label f] [["`anova-eta-sq`" s/anova-eta-sq] ["`anova-epsilon-sq`" s/anova-epsilon-sq] ["`anova-omega-sq`" s/anova-omega-sq]
                             ["`rank-eta-sq`" s/rank-eta-sq] ["`rank-epsilon-sq`" s/rank-epsilon-sq] ["`anova-cohens-f`" s/anova-cohens-f]]]
              [label (format "%.3f" (f plant-groups))]))

;; The groups explain about a quarter of the variance of this sample, and about a fifth of that of the population. The
;; interval is wide:

(s/anova-eta-sq-ci plant-groups)

(book/warning "`eta-sq` and `anova-eta-sq`"
              (str "Use the functions with `anova` for groups. `eta-sq`, `omega-sq`, `epsilon-sq`, `cohens-f2` and `cohens-f` of the section above fit a straight line to "
                   "**pairs** of numbers. With two groups as the arguments they would pair unrelated values."))

(book/examples
 (s/anova-eta-sq [[1 2 3] [2 3 4] [5 6 7]])
 (s/anova-omega-sq [[1 2 3] [2 3 4] [5 6 7]])
 (s/anova-epsilon-sq [[1 2 3] [2 3 4] [5 6 7]])
 (s/anova-epsilon-sq [[1 2 3] [1 2 3]])
 (s/anova-cohens-f2 [[1 2 3] [2 3 4] [5 6 7]])
 (s/anova-cohens-f [[1 2 3] [2 3 4] [5 6 7]] :omega)
 (s/anova-eta-sq-ci [[1 2 3] [2 3 4] [5 6 7]] {:alpha 0.1})
 (s/rank-eta-sq [[1 2 3] [2 3 4] [5 6 7]])
 (s/rank-epsilon-sq [[1 2 3] [2 3 4] [5 6 7]]))

;; ## Comparison

;; #### Small samples

;; Four thousand pairs of normal samples whose means differ by 0.8 standard deviations. The mean value of each measure
;; for groups of $n$ values:

(defn mean-effects [n]
  (let [rng (r/rng :mersenne n)
        sample (fn [shift] (doall (repeatedly n (fn [] (r/grandom rng shift 1.0)))))
        pairs (doall (repeatedly 4000 (fn [] [(sample 0.8) (sample 0.0)])))]
    {:cohens-d (s/mean (map s/cohens-d pairs)) :hedges-g* (s/mean (map s/hedges-g* pairs)) :glass-delta (s/mean (map s/glass-delta pairs))}))

(def effects-by-size (for [n [4 6 10 20 40]] [n (mean-effects n)]))

(charts/series (for [measure [:cohens-d :hedges-g* :glass-delta]] [(name measure) (for [[n effects] effects-by-size] [n (measure effects)])])
               {:title "Mean of the measures, the true value is 0.8" :x "values in a group" :y "effect size"})

;; Cohen's $d$ and Glass's Δ exaggerate the effect in small groups, the corrected $g^*$ stays near 0.8. From 20 values
;; in a group the difference does not matter.

;; #### An outlier

;; Two groups of ten values, and the same with the largest value of the first group replaced by 60:

(def treated [21 22 22 23 24 24 25 26 27 28])

(def untreated [18 19 20 20 21 21 22 23 23 24])

(def treated-with-outlier (conj (vec (butlast treated)) 60))

(book/table ["function" "without the outlier" "with the outlier"]
            (for [[label f] [["`cohens-d`" s/cohens-d] ["`glass-delta`" s/glass-delta] ["`means-ratio`" s/means-ratio] ["`cliffs-delta`" s/cliffs-delta]
                             ["`ameasure`" s/ameasure] ["`p-overlap`" s/p-overlap] ["`cohens-u3`" s/cohens-u3]]]
              [label (format "%.3f" (f treated untreated)) (format "%.3f" (f treated-with-outlier untreated))]))

;; The outlier increases the difference of the means and the pooled spread even more, so Cohen's $d$ drops by half,
;; although one value of the treated group became larger. Glass's Δ uses the spread of the control only and doubles.
;; The measures of order and U3 don't change.

;; ## Use cases

;; #### Report a comparison of two groups

;; How much further do cars with manual transmission go on a gallon?
;;
;; 1. Compute the difference of the means in the original unit with its interval. It is the easiest to understand.
;; 2. Compute the standardised effect with its interval, for a comparison with other studies.
;; 3. Add a measure of order, which needs no assumptions.

;; Step 1. The Welch test does not assume equal variances. Its interval is that of the difference:

(def transmission-test (s/t-test-two-samples manual automatic {:equal-variances? false}))

(select-keys transmission-test [:estimate :confidence-interval :p-value])

;; Step 2:

(def transmission-d (s/cohens-d-ci manual automatic))

(charts/intervals [["Cohen's d" transmission-d]] {:reference 0.0 :title "Effect of the transmission with the 95% interval" :x "d (standard deviations)"})

transmission-d

;; Step 3:

(s/ameasure manual automatic)

;; The report: manual cars go further by 7.2 mpg (95% interval from 3.2 to 11.3), d = 1.48 (from 0.67 to 2.27), and in
;; 83% of random pairs the manual car goes further. This is not an effect of the transmission alone, because the manual
;; cars of this data are also lighter:

(map (fn [transmission] (s/mean (map :wt (filter (fn [car] (== transmission (:am car))) cars)))) [0 1])

;; #### Which treatment made the difference?

;; The groups explain about a quarter of the variance of the weight of plants. Which pairs differ, and by how much?
;;
;; 1. Take all the pairs of groups.
;; 2. Compute the interval of $d$ for each.
;; 3. Compare them with 0.

(def group-pairs {"treatment 1 - control" [1 0] "treatment 2 - control" [2 0] "treatment 2 - treatment 1" [2 1]})

(def pair-effects (update-vals group-pairs (fn [pair] (s/cohens-d-ci (map (fn [i] (nth plant-groups i)) pair)))))

(charts/intervals pair-effects {:reference 0.0 :title "Differences of the groups of plants with 95% intervals" :x "d (standard deviations)"})

pair-effects

;; The largest effect is between the treatments, 1.35: one of them lowered and the other raised the weight. With ten
;; plants in a group even this interval reaches from 0.35 to 2.31. Each interval stands for itself: for a joint
;; conclusion about the three pairs use `tukey-hsd-test`.

;; ## Reference

(reference/reference)
