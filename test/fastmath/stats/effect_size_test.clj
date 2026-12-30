(ns fastmath.stats.effect-size-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.stats.fixtures :refer [by iris mtcars py-reference r-reference sample-1 sample-2 sample-groups seq-delta-eq]]))

;; effect size
;; reference values: R, group1=mtcars$mpg[am==0] (n=19), group2=mtcars$mpg[am==1] (n=13).
;; cohens-d/-corrected: manual pooled-sd formulas, `:unbiased` cross-checked vs the
;; pooled-variance group's ANOVA-MSE identity. hedges-g/-corrected/*: same formulas plus
;; the exact J = exp(lgamma(df/2) - log(sqrt(df/2)) - lgamma((df-1)/2)) correction.
;; glass-delta: (mean1-mean2)/sd(group2). means-ratio(-corrected): mean1/mean2, Bickel-Doksum
;; J-adjusted variant. cliffs-delta/ameasure/wmw-odds: manual sign-sum / rank-sum formulas.
;; cohens-u3: proportion of group2 below median(group1).
;; cohens-u2/-u1: see the dedicated cohens-u2-global-minimum-test below (bug fixed this
;; session: Brent's method converged to a non-global local minimum of this non-unimodal,
;; piecewise-constant objective; replaced with an exact finite-breakpoint search).
(def mpgs (by mtcars :am :mpg))

(t/deftest effect-size-test
  (t/are [res f attr] (m/delta= res (apply f (mpgs 0) (mpgs 1) attr))
    -1.477947 sut/cohens-d nil
    -1.477947 sut/cohens-d [:unbiased]
    -1.526417 sut/cohens-d [:biased]
    -1.411046 sut/cohens-d [:avg]
    -1.440688 sut/cohens-d-corrected nil
    -1.440688 sut/cohens-d-corrected [:unbiased]
    -1.490360 sut/cohens-d-corrected [:biased]
    -1.4779470958015888 sut/hedges-g nil
    -1.4406879253191958 sut/hedges-g-corrected nil
    -1.4406354024018648 sut/hedges-g* nil
    -1.174886 sut/glass-delta nil
    0.7029826 sut/means-ratio nil
    0.7021799 sut/means-ratio-corrected nil
    -0.659919 sut/cliffs-delta nil
    0.1700405 sut/ameasure nil
    0.204878 sut/wmw-odds nil
    0.1538462 sut/cohens-u3 nil))

;; cohens-u1-normal/u2-normal/u3-normal: R pnorm() applied to fastmath's own cohens-d
;; (-1.4779470958015888, full double precision, :unbiased); d=-1.4779470958015888 =>
;; p=pnorm(0.5*abs(d))=0.77003847002150, u1=(2p-1)/p, u2=p, u3=pnorm(d).
(t/deftest cohens-u-normal-test
  (let [g1 (mpgs 0) g2 (mpgs 1)]
    (t/is (m/delta-eq 0.70136358255960 (sut/cohens-u1-normal g1 g2)))
    (t/is (m/delta-eq 0.77003847002150 (sut/cohens-u2-normal g1 g2)))
    (t/is (m/delta-eq 0.06971096959831 (sut/cohens-u3-normal g1 g2)))))

;; cohens-u2/cohens-u1: bug fixed this session (blame: implementation bug). cohens-u2's
;; objective -- min(|icdf1(p)-icdf2(1-p)|, |icdf1(1-p)-icdf2(p)|) over p in [0.5,1], where
;; icdf1/icdf2 are empirical (real-discrete-distribution) step-function quantiles -- is
;; piecewise-constant and generally non-unimodal, so the old `opt/minimize :brent` search
;; could (and did, on the mtcars case below) converge to a non-global local minimum.
;; Fixed by replacing it with an exact search over the finite set of breakpoints where the
;; objective can change value (each sample's empirical cumulative-probability breakpoints
;; and their 1-p reflections): each resulting shelf is sampled at its *midpoint* (never
;; exactly on a jump boundary, avoiding floating-point ambiguity about which side of a jump
;; a boundary value falls on) to find the minimal shelf, but its *left edge* is reported
;; (so two identical/fully-overlapping samples, whose minimal shelf always starts exactly at
;; p=0.5, canonically report u2=0.5). Every edge is *also* evaluated directly: two of the
;; objective's four icdf lookups are taken at `1-p`, which is non-increasing in p, so whenever
;; a direct breakpoint of one sample coincides with 1 minus a breakpoint of either sample, the
;; objective has an isolated single point (invisible to shelf-midpoint sampling) that can be
;; the true global minimum -- see the "isolated single-point minimum" case below. Ties are
;; broken toward the smallest p. All reference values below are cross-checked against a
;; brute-force grid search (100k-5M points) over [0.5,1] confirming the reported p attains the
;; true global minimum of the objective -- not against R, whose default (continuous,
;; interpolated) quantile convention differs from fastmath's step-function empirical icdf, so
;; an exact numeric match to R is not expected (this was the pre-existing disabled assertion's
;; root cause, now correctly characterized rather than just flagged).
(t/deftest cohens-u2-global-minimum-test
  (t/testing "mtcars case: old Brent-based value (0.7977457514062631) was NOT the true minimum"
    (let [g1 (mpgs 0) g2 (mpgs 1)]
      (t/is (m/delta-eq 0.7692307692307692 (sut/cohens-u2 g1 g2)))
      (t/is (m/delta-eq 0.7692307692307692 (sut/cohens-u2 g2 g1)) "symmetric")
      (t/is (m/delta-eq 0.6999999999999998 (sut/cohens-u1 g1 g2)))))
  (t/testing "isolated single-point minimum: group1's breakpoint 11/16=0.6875 exactly equals
1 minus group2's breakpoint 5/16=0.3125, so p=0.6875 alone attains distance 0 while both
0.68749999 and 0.68750001 attain distance 1 -- no shelf-midpoint sees this point"
    (let [g1 [9.0 7.0 5.0 5.0 6.0 5.0 6.0 6.0 10.0 5.0 6.0 9.0 9.0 1.0 2.0 6.0]
          g2 [8.0 7.0 6.0 9.0 7.0 9.0 8.0 7.0 7.0 9.0 2.0 10.0 1.0 3.0 9.0 1.0]]
      (t/is (m/delta-eq 0.6875 (sut/cohens-u2 g1 g2)))
      (t/is (m/delta-eq 0.6875 (sut/cohens-u2 g2 g1)) "symmetric")))
  (t/testing "identical groups: complete overlap, minimal distance is 0 on a shelf starting at 0.5"
    (t/is (m/delta-eq 0.5 (sut/cohens-u2 [1.0 2.0 3.0] [1.0 2.0 3.0])))
    (t/is (m/delta-eq 0.5 (sut/cohens-u2 [1.0 2.0 3.0 4.0 5.0] [1.0 2.0 3.0 4.0 5.0])))
    (t/is (m/delta-eq 0.0 (sut/cohens-u1 [1.0 2.0 3.0] [1.0 2.0 3.0]))))
  (t/testing "fully separated groups: minimal shelf is not the first one tried"
    (t/is (m/delta-eq 0.6666666666666666 (sut/cohens-u2 [1.0 2.0 3.0] [10.0 11.0 12.0])))
    (t/is (m/delta-eq 0.4999999999999999 (sut/cohens-u1 [1.0 2.0 3.0] [10.0 11.0 12.0])))))

;; p-overlap: group1=[0..4], group2=[2..6], explicit gaussian bandwidth h=1.0 (fixed, to make
;; the reference reproducible independent of fastmath's own bandwidth-estimation rule).
;; Reference: independent R re-implementation of the exact same Gaussian-KDE formula
;; (f(x) = mean(dnorm((x-data)/h))/h), pointwise min of f1,f2, Simpson-integrated over the
;; matching widened domain -> 0.60964001. fastmath's own integration approximates
;; integral(min(f1,f2)) by summing, over `:steps` partition pieces, min(integral(f1 over
;; piece), integral(f2 over piece)) -- exact only in the limit of fine partitioning (an
;; approximation of the true value, not a bug); verified by observing monotonic convergence
;; toward the R reference as `:steps` increases (500 -> 0.60965834, 20000 -> 0.60964002).
(t/deftest p-overlap-test
  (t/is (m/delta-eq 0.60964001 (sut/p-overlap [0.0 1.0 2.0 3.0 4.0] [2.0 3.0 4.0 5.0 6.0]
                                               {:bandwidth 1.0 :steps 20000}))))

;; effect size - correlations
(t/deftest effect-size-correlation-test
  (t/are [res f] (m/delta= res (f (mtcars :cyl) (mtcars :mpg)))
    -0.852162 sut/pearson-r
    0.72618 sut/r2-determination
    0.72618 sut/eta-sq
    0.7105671 sut/omega-sq
    0.7170527 sut/epsilon-sq)
  (t/are [method res] (m/delta= res (sut/cohens-f2 (mtcars :cyl) (mtcars :mpg) method))
    :eta 2.652034
    :omega 2.455032
    :epsilon 2.534227)
  (t/are [method res] (m/delta= res (sut/cohens-f (mtcars :cyl) (mtcars :mpg) method))
    :eta 1.628507
    :omega 1.566854
    :epsilon 1.5919255)
  (t/is (m/delta= 2.0921305 (sut/cohens-q (sut/pearson-correlation
                                           (iris :petal-width) (iris :petal-length))
                                          (sut/pearson-correlation
                                           (iris :sepal-width) (iris :sepal-length)))))
  (t/is (m/delta= 2.0921305 (sut/cohens-q (iris :petal-width) (iris :petal-length)
                                          (iris :sepal-width) (iris :sepal-length))))
  (t/is (m/delta= -1.9568811 (sut/cohens-q (mtcars :mpg)
                                           (mtcars :cyl) (mtcars :am)))))

;; pairwise-regression correlation-based effect sizes
;; reference values from R: lm(g1 ~ g2); manual SSreg/SStot/MSE formulas for omega2/epsilon2;
;; cor(g1,g2) for pearson-r/r2-determination
(t/deftest effect-size-pairwise-regression-test
  (let [g1 [2.3 4.5 3.1 5.6 6.2 4.8 3.9 5.1 4.4 6.0]
        g2 [1.1 2.5 1.8 3.2 3.9 2.7 2.1 3.0 2.4 3.5]]
    (t/is (m/delta= 0.9914320117 (sut/pearson-r g1 g2)))
    (t/is (m/delta= 0.9829374338 (sut/r2-determination g1 g2)))
    (t/is (m/delta= 0.9829374338 (sut/eta-sq g1 g2)) "eta-sq equals r2-determination by construction")
    (t/is (m/delta= 0.9787171847 (sut/omega-sq g1 g2)))
    (t/is (m/delta= 0.9808046130 (sut/epsilon-sq g1 g2)))
    (t/are [type f2 f] (and (m/delta= f2 (sut/cohens-f2 g1 g2 type))
                           (m/delta= f (sut/cohens-f g1 g2 type)))
      :eta     57.6078312108 7.5899822932
      :omega   45.9862649686 6.7813173476
      :epsilon 51.0958499652 7.1481361183)))

;; cohens-q: difference of Fisher z-transformed correlations
;; reference: R atanh(r1)-atanh(r2); 3-/4-arity checked structurally against fastmath's own
;; already-verified pearson-correlation composed with atanh (R's RNG can't be reproduced in Clojure,
;; so the composition itself, not a specific dataset, is the thing under test)
(t/deftest cohens-q-test
  (t/is (m/delta= 0.2397865401 (sut/cohens-q 0.5 0.3)))
  (let [gg1 [1.2 3.4 2.1 5.6 4.4 3.3 6.1 2.8 4.9 3.7 5.2 1.9 4.1 3.0 5.8]
        gg2a [2.1 4.0 1.8 5.2 4.9 2.7 6.5 3.1 4.2 3.9 5.5 2.2 3.8 2.9 6.0]
        gg2b [6.0 1.1 5.5 2.0 1.9 4.8 0.9 5.1 2.5 3.6 1.2 5.9 3.0 4.5 0.8]
        gg1b [3.1 2.2 4.5 1.8 5.0 2.9 3.6 4.1 2.0 5.3 1.5 3.8 2.6 4.9 3.3]
        gg2bb [1.9 4.2 2.1 5.5 1.2 4.8 2.7 3.0 5.1 1.6 4.4 2.3 5.0 1.8 3.5]
        ra (sut/pearson-correlation gg1 gg2a)
        rb (sut/pearson-correlation gg1 gg2b)
        rd (sut/pearson-correlation gg1b gg2bb)]
    (t/is (m/delta= (m/- (m/atanh ra) (m/atanh rb)) (sut/cohens-q gg1 gg2a gg2b)))
    (t/is (m/delta= (m/- (m/atanh ra) (m/atanh rd)) (sut/cohens-q gg1 gg2a gg1b gg2bb)))))

;; kruskal effect size
(t/deftest effect-size-kruskal
  (t/is (m/delta= 0.8305211 (sut/rank-epsilon-sq (by mtcars :cyl :mpg))))
  (t/is (m/delta= 0.818833 (sut/rank-eta-sq (by mtcars :cyl :mpg))))
  (t/testing "manual small fixture cross-checked against R kruskal.test(H) formulas"
    (let [xss [[1 2 3 4 5] [6 7 8 9] [2.5 10 11 12]]]
      (t/is (m/delta= 0.4398901099 (sut/rank-eta-sq xss)))
      (t/is (m/delta= 0.5332417582 (sut/rank-epsilon-sq xss))))))

;; one-way ANOVA (correlation ratio) effect size
;; reference values from R: aov(mpg ~ factor(cyl), data = mtcars); effectsize::{eta,omega,epsilon}_squared, cohens_f
(t/deftest effect-size-anova
  (let [xss (by mtcars :cyl :mpg)]
    (t/is (m/delta= 0.7324600596 (sut/anova-eta-sq xss)))
    (t/is (m/delta= 0.7074821420 (sut/anova-omega-sq xss)))
    (t/is (m/delta= 0.7140090293 (sut/anova-epsilon-sq xss)))
    (t/are [type f2 f] (and (m/delta= f2 (sut/anova-cohens-f2 xss type))
                           (m/delta= f (sut/anova-cohens-f xss type)))
      :eta     2.7377596728 1.6546176818
      :omega   2.4185947035 1.5551831736
      :epsilon 2.4966138875 1.5800676845))
  (let [xss [[45 70 29 15 21] [40 20 30 42] [65 95 80 70 85 73]]]
    (t/is (m/delta= 0.7033195021 (sut/anova-eta-sq xss)))
    (t/is (m/delta= 0.6380968449 (sut/anova-omega-sq xss)))
    (t/is (m/delta= 0.6538727524 (sut/anova-epsilon-sq xss)))
    (t/is (m/delta= 2.3706293706 (sut/anova-cohens-f2 xss)))
    (t/is (m/delta= 1.5396848283 (sut/anova-cohens-f xss))))
  (t/testing "omega/epsilon are clamped at zero for a near-null effect"
    (let [xss [[5 5 5 6] [5 4 5 5] [6 5 5 4]]]
      (t/is (m/delta= 0.125 (sut/anova-eta-sq xss)))
      (t/is (m/delta= 0.0 (sut/anova-omega-sq xss)))
      (t/is (m/delta= 0.0 (sut/anova-epsilon-sq xss))))))

;; pooled-variance / pooled-stddev / pooled-mad
;; reference: 3 unequal-size groups (n=5,7,4), R manual formulas; `:unbiased` cross-checked
;; against `summary(aov(y~g))$"Mean Sq"[2]` (ANOVA within-group mean square == classic
;; pooled variance). `pooled-mad`'s default constant (1.4826022185056023 = 1/qnorm(0.75))
;; cross-checked against R `mad(resid, constant=1/qnorm(0.75))`; R's own `mad()` default
;; constant 1.4826 is a rounded approximation, so `mad(resid)` alone differs in the 5th decimal
;; (not a bug).
(def pooled-g1 [2.0 4.0 6.0 8.0 10.0])

(def pooled-g2 [1.0 3.0 3.0 5.0 7.0 9.0 11.0])

(def pooled-g3 [10.0 20.0 15.0 25.0])

(def pooled-groups [pooled-g1 pooled-g2 pooled-g3])

(t/deftest pooled-statistics-test
  (t/testing "pooled-variance"
    (t/is (m/delta-eq 18.67032967032967 (sut/pooled-variance pooled-groups)))
    (t/is (m/delta-eq 18.67032967032967 (sut/pooled-variance pooled-groups :unbiased)))
    (t/is (m/delta-eq 15.169642857142858 (sut/pooled-variance pooled-groups :biased)))
    (t/is (m/delta-eq 21.53968253968254 (sut/pooled-variance pooled-groups :avg))))
  (t/testing "pooled-stddev"
    (t/is (m/delta-eq 4.32091768844648 (sut/pooled-stddev pooled-groups)))
    (t/is (m/delta-eq 3.8948225706882793 (sut/pooled-stddev pooled-groups :biased)))
    (t/is (m/delta-eq 4.641086353396426 (sut/pooled-stddev pooled-groups :avg))))
  (t/testing "pooled-mad"
    (t/is (m/delta-eq 3.7065055462640055 (sut/pooled-mad pooled-groups)))
    (t/is (m/delta-eq 2.5 (sut/pooled-mad pooled-groups 1.0)))))

;; effect sizes and power
(t/deftest effect-size-intervals-reference-test
  (doseq [[tolerance reference] {1.0e-6 (:cohens-d-ci @py-reference)
                                 ;; R finds the noncentrality with a numerical optimizer, observed 3e-5
                                 1.0e-3 (:cohens-d-ci @r-reference)}
          {:keys [x y alpha d ci]} reference
          :let [[lower upper estimate :as res] (sut/cohens-d-ci x y {:alpha alpha})]]
    (t/is (m/delta-eq d estimate))
    (t/is (seq-delta-eq ci [lower upper] tolerance))
    (t/is (= 3 (count res))))
  (doseq [[tolerance reference] {1.0e-6 (:anova-eta-sq-ci @py-reference)
                                 1.0e-3 (:anova-eta-sq-ci @r-reference)}
          {:keys [groups alpha eta-sq ci]} reference
          :let [[lower upper estimate] (sut/anova-eta-sq-ci groups {:alpha alpha})]]
    (t/is (m/delta-eq eta-sq estimate))
    (t/is (seq-delta-eq ci [lower upper] tolerance)))
  (t/testing "calls"
    (t/is (= (sut/cohens-d-ci sample-1 sample-2) (sut/cohens-d-ci [sample-1 sample-2]) (sut/cohens-d-ci sample-1 sample-2 {})))
    (t/is (= (sut/anova-eta-sq-ci sample-groups) (sut/anova-eta-sq-ci sample-groups {:alpha 0.05}))))
  (t/testing "0 is outside of the interval when the test is significant"
    (let [{:keys [p-value]} (sut/t-test-two-samples sample-1 (map #(- % 0.7) sample-1) {:equal-variances? true})
          bound #(first (sut/cohens-d-ci sample-1 (map (fn [x] (- x 0.7)) sample-1) {:alpha %}))]
      (t/is (pos? (bound (* 1.01 p-value))))
      (t/is (neg? (bound (* 0.99 p-value))))))
  (t/testing "constant data and equal groups"
    (t/is (every? m/nan? (take 2 (sut/cohens-d-ci [1 1] [2 2]))))
    (t/is (every? m/nan? (take 2 (sut/anova-eta-sq-ci [[1 1] [2 2]]))))
    (t/is (= [0.0 0.0] (take 2 (sut/anova-eta-sq-ci [[1 2 3] [1 2 3]]))))))
