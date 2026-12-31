^:kindly/hide-code
(ns statistics.time-series
  (:require [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats)

;; # Time series {.unnumbered}

;; This page will cover the dependence of a series on its own past: autocorrelation and partial autocorrelation. It is not written yet: it lists its functions with their reference.

;; ## Autocorrelation

(book/defined-functions "Autocorrelation" '[acf acf-ci pacf pacf-ci durbin-watson])

;; ## Reference

(reference/reference)
