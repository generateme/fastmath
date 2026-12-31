^:kindly/hide-code
(ns statistics.contingency
  (:require [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats)

;; # Contingency tables {.unnumbered}

;; This page will cover tables of counts, the association of categorical variables, entropy and the agreement of raters. It is not written yet: it lists its functions with their reference.

;; ## Tables

(book/defined-functions "Tables" '[contingency-table rows->contingency-table contingency-table->marginals contingency-2x2-measures contingency-2x2-measures-all])

;; ## Association

(book/defined-functions "Association" '[cramers-c cramers-v cramers-v-corrected cohens-w tschuprows-t mcc])

;; ## Entropy

(book/defined-functions "Entropy" '[entropy joint-entropy mutual-information theils-u])

;; ## Agreement

(book/defined-functions "Agreement" '[cohens-kappa weighted-kappa])

;; ## Reference

(reference/reference)
