^:kindly/hide-code
(ns statistics.effect-size
  (:require [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats)

;; # Effect size {.unnumbered}

;; This page will cover the size of a difference or an association, with confidence intervals. It is not written yet: it lists its functions with their reference.

;; ## Pooled spread

(book/defined-functions "Pooled spread" '[pooled-variance pooled-stddev pooled-mad])

;; ## Difference of means

(book/defined-functions "Difference of means" '[cohens-d cohens-d-corrected hedges-g hedges-g-corrected hedges-g* glass-delta cohens-d-ci means-ratio means-ratio-corrected])

;; ## Ordinal and overlap

(book/defined-functions "Ordinal and overlap" '[cliffs-delta ameasure wmw-odds p-overlap cohens-u1-normal cohens-u2-normal cohens-u3-normal cohens-u1 cohens-u2 cohens-u3])

;; ## Explained variance

(book/defined-functions "Explained variance" '[pearson-r r2-determination eta-sq omega-sq epsilon-sq cohens-f2 cohens-f cohens-q anova-eta-sq anova-omega-sq anova-epsilon-sq anova-cohens-f2 anova-cohens-f anova-eta-sq-ci rank-eta-sq rank-epsilon-sq])

;; ## Reference

(reference/reference)
