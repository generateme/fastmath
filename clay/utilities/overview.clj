^:kindly/hide-code
(ns utilities.overview
  (:require [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.distance 'fastmath.grid 'fastmath.easings 'fastmath.curves 'fastmath.efloat)

;; # Utilities {.unnumbered}

;; Small namespaces used across fastmath and in generative graphics: distances between points, plane tessellations,
;; easing functions, plane curves and floating point numbers with error bounds. Each has its own page:
;;
;; * [Distances](utilities.distance.html): `fastmath.distance`, metrics between numbers, vectors and sequences, and
;;   transformations of metrics.
;; * [Grids](utilities.grid.html): `fastmath.grid`, square, triangle, rhombus and hexagonal cells, from points to
;;   cells and back.
;; * [Easings](utilities.easings.html): `fastmath.easings`, shapes of transitions in time for animations and gradients.
;; * [Curves](utilities.curves.html): `fastmath.curves`, parametric plane curves: astroids, Lissajous figures, trochoids,
;;   superellipses, the superformula.
;; * [EFloat](utilities.efloat.html): `fastmath.efloat`, floating point numbers with guaranteed bounds of the rounding
;;   error.
;;
;; This page holds the namespace descriptions in its Reference.

;; ## Reference

(reference/reference)
