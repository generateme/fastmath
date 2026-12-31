^:kindly/hide-code
(ns statistics.resampling
  (:require [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats 'fastmath.stats.bootstrap)

;; # Resampling, power and multiple testing {.unnumbered}

;; This page will cover bootstrap intervals, permutation tests, the power of a test and the adjustment of p-values. It is not written yet: it lists its functions with their reference.

;; ## Bootstrap

(book/defined-functions "Bootstrap" '[fastmath.stats.bootstrap/bootstrap-stats fastmath.stats.bootstrap/jackknife fastmath.stats.bootstrap/jackknife+ fastmath.stats.bootstrap/bootstrap fastmath.stats.bootstrap/ci-normal fastmath.stats.bootstrap/ci-basic fastmath.stats.bootstrap/ci-percentile fastmath.stats.bootstrap/ci-mad-median fastmath.stats.bootstrap/ci-bc fastmath.stats.bootstrap/ci-bca fastmath.stats.bootstrap/ci-studentized fastmath.stats.bootstrap/ci-t percentile-bca-extent percentile-bc-extent])

;; ## Permutation test

(book/defined-functions "Permutation test" '[permutation-test])

;; ## Power analysis

(book/defined-functions "Power analysis" '[power-analysis])

;; ## Multiple testing

(book/defined-functions "Multiple testing" '[adjust-p-values])

;; ## Reference

;; Deprecated functions, each entry names its replacement:

(book/defined-functions "Deprecated" '[bootstrap bootstrap-ci])

(reference/reference)
