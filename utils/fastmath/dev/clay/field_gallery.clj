(ns fastmath.dev.clay.field-gallery
  "Panels of the vector field gallery pages: the fields of a letter range or the patterns, each with seeded parameters
  and a title naming the field and marking random ones."
  (:require [fastmath.fields :as f]
            [fastmath.random :as r]))

(def seed
  "The seed of the parameters of every gallery panel: `(f/field k 1.0 {:rng (r/rng :mersenne seed)})` recreates one."
  42)

(def ^:private aliases #{:asinh :atanh})

(def page-size
  "Panels per gallery page."
  28)

(def pages
  "The regular and random fields, aliases left out, sorted by name and split into pages of [[page-size]]."
  (vec (partition-all page-size (sort (remove aliases (concat (:regular f/fields-map) (:random f/fields-map)))))))

(defn panel-title
  "The title of the panel of `k`: its name, and `random` for a random field."
  [k]
  (str (name k) (when (some #{k} (:random f/fields-map)) " · random")))

(defn panels
  "`[title field]` pairs of the fields `ks`, sorted by name, parameters drawn with [[seed]]."
  [ks]
  (for [k (sort ks)] [(panel-title k) (f/field k 1.0 {:rng (r/rng :mersenne seed)})]))
