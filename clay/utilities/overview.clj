^:kindly/hide-code
(ns utilities.overview
  (:require [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.distance 'fastmath.grid 'fastmath.easings 'fastmath.curves 'fastmath.efloat)

;; # Utilities {.unnumbered}

;; Small namespaces used across fastmath and in generative graphics. Each has its own page:
;;
;; * [Distances](utilities.distance.html): `fastmath.distance`, the distances between points.
;;     * Metrics between numbers, vectors and sequences.
;;     * Transformations of metrics.
;; * [Grids](utilities.grid.html): `fastmath.grid`, tessellations of the plane.
;;     * Square, triangle, rhombus and hexagonal cells.
;;     * The cell of a point, and the points of a cell.
;; * [Easings](utilities.easings.html): `fastmath.easings`, shapes of transitions in time for animations and gradients.
;; * [Curves](utilities.curves.html): `fastmath.curves`, parametric plane curves. Among their families:
;;     * astroids
;;     * Lissajous figures
;;     * trochoids
;;     * superellipses
;;     * the superformula
;; * [EFloat](utilities.efloat.html): `fastmath.efloat`, floating point numbers with guaranteed bounds of the rounding
;;   error.
;;
;; This page holds the namespace descriptions in its Reference.

;; ## Reference

(reference/reference)
