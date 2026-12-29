^:kindly/hide-code
(ns utilities.overview
  (:require [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.distance)

;; # Utilities {.unnumbered}

;; Small namespaces used across fastmath and in generative graphics: distances between points, plane tessellations,
;; easing functions, plane curves and floating point numbers with error bounds. Each has its own page:
;;
;; * [Distances](utilities.distance.html): `fastmath.distance`, metrics between numbers, vectors and sequences, and
;;   transformations of metrics.
;;
;; This page holds the namespace descriptions in its Reference.

;; ## Reference

(reference/reference)
