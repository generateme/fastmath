^:kindly/hide-code
(ns interpolation.extrapolation
  (:require [fastmath.interpolation :as interp]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.interpolation)

;; # Extrapolation {.unnumbered}

;; Outside the data an interpolator has no information, but it still returns a value: each method continues in its own
;; way, often far from anything plausible. The page:
;;
;; * **Continuation of the methods**: what each 1D method returns outside its data.
;; * **Extrapolation policies**: `extrapolation`, which wraps a 1D interpolator with a chosen behaviour outside the data.

(require '[fastmath.interpolation :as interp])

;; The examples use the 1D target `data/target-1d` at its nodes `data/target-1d-xs` in $[0.5, 6.5]$ (see
;; [Shared data](interpolation.overview.html#shared-data)):

(def xs data/target-1d-xs)
(def ys (map data/target-1d xs))
(def nodes (map vector xs ys))

;; ## Continuation of the methods

;; Each method continues outside `[(first xs), (last xs)]` by its own construction:
;;
;; * `linear` continues the end segments,
;; * the steps hold the first and the last value,
;; * `cubic` and the other splines continue the end cubics,
;; * `polynomial` and `barycentric` continue the global function, which grows fast.

(charts/panels [["linear" (interp/linear xs ys)]
                ["step-after" (interp/step-after xs ys)]
                ["cubic" (interp/cubic xs ys)]
                ["pchip" (interp/pchip xs ys)]
                ["barycentric" (interp/barycentric xs ys)]
                ["polynomial" (interp/polynomial xs ys)]]
               {:domain [-1 8] :y-domain [-3 3] :points nodes :truth data/target-1d :x "$x$" :y "$y$"
                :title "1D methods outside the data [0.5, 6.5]"})

;; The values at $x = 8$:

(for [[label f] [["linear" (interp/linear xs ys)] ["cubic" (interp/cubic xs ys)] ["polynomial" (interp/polynomial xs ys)]]]
  [label (f 8.0)])

;; ## Extrapolation policies

(book/defined-functions "Extrapolation" '[extrapolation])

;; Use `extrapolation` to bound the values of a 1D interpolator outside the data, or to make a query outside the data
;; an error. Inside `[start, end]` the wrapped function is the interpolator. The 2D and scattered methods have no
;; `extrapolation`.
;;
;; * `(extrapolation interpolator start end)` returns the interpolator itself (the policy `:skip`).
;; * `(extrapolation interpolator method start end)` returns a function of `x` with the policy `method` outside `[start, end]`.

(book/parameters [{:name "`interpolator`" :meaning "a 1D function of `x`" :values "any 1D interpolator"}
                  {:name "`method`" :meaning "the policy outside `[start, end]`" :values "see the list below, default `:skip`"}
                  {:name "`start`, `end`" :meaning "the interval of the data" :values "doubles, `start < end`"}])

;; The policies:
;;
;; * `:skip` returns the interpolator itself (its own continuation),
;; * `:constant` holds the values at `start` and `end`,
;; * `:zero` returns 0,
;; * `:error` throws `IndexOutOfBoundsException`,
;; * a number returns it on both sides,
;; * `[left right]` or `{:left left :right right}` return `left` below `start` and `right` above `end`.

(def cubic-target (interp/cubic xs ys))

(charts/panels [[":skip" cubic-target]
                [":constant" (interp/extrapolation cubic-target :constant 0.5 6.5)]
                [":zero" (interp/extrapolation cubic-target :zero 0.5 6.5)]
                ["[-1 1]" (interp/extrapolation cubic-target [-1 1] 0.5 6.5)]]
               {:domain [-1 8] :y-domain [-1.5 3] :points nodes :x "$x$" :y "$y$"
                :title "The cubic spline of the 1D target by extrapolation policy"})

(book/examples
 ((interp/extrapolation cubic-target :constant 0.5 6.5) 10.0)
 ((interp/extrapolation cubic-target :zero 0.5 6.5) 10.0)
 ((interp/extrapolation cubic-target 0.25 0.5 6.5) 10.0)
 ((interp/extrapolation cubic-target {:left -1 :right 1} 0.5 6.5) 0.0)
 ((interp/extrapolation cubic-target :constant 0.5 6.5) ##NaN))

;; #### The default

;; With three arguments the policy is `:skip`: the interpolator is returned unchanged, so pass a policy to bound the
;; values:

(identical? cubic-target (interp/extrapolation cubic-target 0.5 6.5))

;; #### Errors outside the data

;; `:error` throws outside the interval:

(try ((interp/extrapolation cubic-target :error 0.5 6.5) 7.0)
     (catch IndexOutOfBoundsException e (ex-message e)))

;; An unknown policy throws `ex-info`:

(try (interp/extrapolation cubic-target :mirror 0.5 6.5)
     (catch clojure.lang.ExceptionInfo e (ex-message e)))

;; ## Reference

(reference/reference)
