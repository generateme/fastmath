^:kindly/hide-code
(ns index
  (:require [scicloj.kindly.v4.kind :as kind]))

;; # Preface {.unnumbered}

;; Documentation work in progress

;; ## Status

;; Each namespace has two states.
;;
;; Audit - the namespace validated against independent references, bugs fixed, tests written and every docstring filled:
;;
;; * ✓ - audited,
;; * \+ - partially audited,
;; * new - a namespace written with its tests and docstrings.
;;
;; Book page:
;;
;; * new - written for this book,
;; * old - from the earlier documentation, to be replaced,
;; * missing - no page yet.

(kind/table
 {:column-names ["namespace" "audit" "book page" "notes"]
  :row-vectors [["fastmath.core" "✓" "old" ""]
                ["fastmath.vector" "✓" "old" ""]
                ["fastmath.matrix" "✓" "old" ""]
                ["fastmath.complex" "✓" "old" ""]
                ["fastmath.quaternion" "✓" "old" ""]
                ["fastmath.random" "✓" "old" ""]
                ["fastmath.fitdistr" "new" "missing" ""]
                ["fastmath.stats" "✓" "new" "in progress: the pages from Correlation and distance on list the functions only"]
                ["fastmath.stats.bootstrap" "✓" "old" ""]
                ["fastmath.special" "✓" "old" ""]
                ["fastmath.polynomials" "✓" "new" ""]
                ["fastmath.calculus" "✓" "new" ""]
                ["fastmath.calculus.autodiff" "new" "new" ""]
                ["fastmath.solver" "✓" "new" ""]
                ["fastmath.kernel" "✓" "new" ""]
                ["fastmath.interpolation" "✓" "new" ""]
                ["fastmath.kernel.variogram" "✓" "new" ""]
                ["fastmath.optimization" "✓" "new" ""]
                ["fastmath.signal" "✓" "new" ""]
                ["fastmath.transform" "✓" "new" ""]
                ["fastmath.ml.regression" "✓" "old" ""]
                ["fastmath.ml.regression.contrast" "✓" "missing" ""]
                ["fastmath.ml.clustering" "✓" "old" ""]
                ["fastmath.distance" "✓" "new" ""]
                ["fastmath.grid" "✓" "new" ""]
                ["fastmath.easings" "✓" "new" ""]
                ["fastmath.curves" "✓" "new" ""]
                ["fastmath.efloat" "✓" "new" ""]
                ["fastmath.fields" "+" "new" "random generators and API only, the variations are not audited"]]})
