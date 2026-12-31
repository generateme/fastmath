^:kindly/hide-code
(ns statistics.correlation-distance
  (:require [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats)

;; # Correlation and distance {.unnumbered}

;; This page will cover correlation and covariance, errors of a prediction, and distances between samples or distributions. It is not written yet: it lists its functions with their reference.

;; ## Correlation

(book/defined-functions "Correlation" '[covariance correlation pearson-correlation spearman-correlation kendall-correlation correlation-matrix covariance-matrix coefficient-matrix correlation-test])

;; ## Errors and norms

(book/defined-functions "Errors and norms" '[me mae mape rss mse rmse r2 psnr count= L0 L1 L2sq L2 LInf])

;; ## Dissimilarity and similarity

(book/defined-functions "Dissimilarity and similarity" '[dissimilarity similarity])

;; ## Reference

;; Deprecated functions, each entry names its replacement:

(book/defined-functions "Deprecated" '[kullback-leibler-divergence jensen-shannon-divergence])

(reference/reference)
