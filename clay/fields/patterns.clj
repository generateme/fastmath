^:kindly/hide-code
(ns fields.patterns
  (:require [fastmath.fields :as f]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.field-gallery :as gallery]))

^:kindly/hide-code
(book/chapter! 'fastmath.fields)

;; # Gallery: patterns {.unnumbered}

;; The pattern fields: generators of shapes. Most of them ignore the input point and return a random point of the
;; shape, so the image is the shape itself. Each image pushes points drawn uniformly over the square $[-3, 3]^2$
;; through the field and shows the density of the results on a logarithmic scale (see
;; [Vector fields](fields.overview.html)). A panel shows `(f/field k 1.0 {:rng (r/rng :mersenne 42)})`: the seeded
;; generator fixes its parameters and its random values. The names and formulas follow JWildfire and flam3; the output may differ
;; from JWildfire for some variations.

^:kindly/hide-code
(charts/field-gallery (gallery/panels (:pattern f/fields-map)) {:seed gallery/seed})
