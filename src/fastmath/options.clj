(ns ^:no-doc fastmath.options
  "Options and arguments: missing values, checks and errors."
  (:require [fastmath.core :as m]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defn invalid-option!
  "Throws `ex-info` for an invalid option or argument, with `{:option :value :expected}` in the ex-data; `expected` is a text describing the valid values."
  [option value expected]
  (throw (ex-info (str "Invalid option " option ": " (pr-str value) ", expected " expected)
                  {:option option :value value :expected expected})))

(defn drop-nil-options
  "Returns the `options` map without the keys having a `nil` value, so a `nil` option is a missing option and takes its default. `nil` options give `{}`."
  [options]
  (into {} (remove (comp nil? val)) options))

(defn significance-level
  "Returns `alpha` as a double, `0.05` for `nil`. Throws `ex-info` unless it is a number between 0 and 1, both excluded."
  ^double [alpha]
  (cond
    (nil? alpha) 0.05
    (and (number? alpha) (m/< 0.0 (double alpha) 1.0)) (double alpha)
    :else (invalid-option! :alpha alpha "a number between 0 and 1")))
