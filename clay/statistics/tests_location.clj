^:kindly/hide-code
(ns statistics.tests-location
  (:require [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats)

;; # Tests of location and variance {.unnumbered}

;; This page will cover tests which compare means, ranks and variances of samples. It is not written yet: it lists its functions with their reference.

;; ## Means

(book/defined-functions "Means" '[t-test-one-sample t-test-two-samples z-test-one-sample z-test-two-samples one-way-anova-test tukey-hsd-test])

;; ## Ranks

(book/defined-functions "Ranks" '[mann-whitney-test wilcoxon-test kruskal-test friedman-test])

;; ## Variances

(book/defined-functions "Variances" '[f-test levene-test brown-forsythe-test fligner-killeen-test])

;; ## Reference

;; Deprecated functions, each entry names its replacement:

(book/defined-functions "Deprecated" '[ttest-one-sample ttest-two-samples])

(reference/reference)
