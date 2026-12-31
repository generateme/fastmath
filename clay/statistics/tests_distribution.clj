^:kindly/hide-code
(ns statistics.tests-distribution
  (:require [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats)

;; # Tests of distribution and counts {.unnumbered}

;; This page will cover tests of normality, of a given distribution, of counts and proportions. It is not written yet: it lists its functions with their reference.

;; ## Normality

(book/defined-functions "Normality" '[skewness-test kurtosis-test normality-test jarque-bera-test bonett-seier-test shapiro-wilk-test])

;; ## Goodness of fit

(book/defined-functions "Goodness of fit" '[ks-test-one-sample ks-test-two-samples ad-test-one-sample cvm-test-one-sample ks-statistic ad-statistic cvm-statistic])

;; ## Counts

(book/defined-functions "Counts" '[chisq-test power-divergence-test multinomial-likelihood-ratio-test minimum-discrimination-information-test neyman-modified-chisq-test freeman-tukey-test cressie-read-test fisher-exact-test mcnemar-test])

;; ## Proportions

(book/defined-functions "Proportions" '[binomial-test binomial-ci binomial-ci-methods])

;; ## Reference

(reference/reference)
