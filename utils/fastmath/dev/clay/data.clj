(ns fastmath.dev.clay.data
  "Data of the fastmath book: the datasets of `clay/data` (manifest `clay/data/datasets.edn`, synced to the published
  book), their source notes and data tables, and the shared synthetic targets of the interpolation pages (all random
  samples seeded). Style Contract rule 9: every dataset or sample a page defines is followed by its data table, every
  dataset by its source note."
  (:require [clojure.data.csv :as csv]
            [clojure.edn :as edn]
            [clojure.java.io :as io]
            [clojure.string :as str]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.calculus :as calc]
            [scicloj.kindly.v4.kind :as kind]
            [scicloj.kindly.v4.api :as kindly]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(def ^:private data-folder "clay/data")

(defn datasets
  "The dataset manifest: key -> `{:file :format :title :source :licence :via :notes}`."
  []
  (edn/read-string (slurp (io/file data-folder "datasets.edn"))))

(defn- manifest-entry
  [k]
  (let [manifest (datasets)]
    (or (manifest k)
        (throw (ex-info (str "Unknown dataset " (pr-str k) ", known: " (str/join ", " (sort (keys manifest))))
                        {:dataset k})))))

(defn- column-key
  [^long i header]
  (if (str/blank? header) (keyword (str "column-" (inc i))) (keyword (str/replace header " " "-"))))

(defn dataset
  "Rows of the dataset `k` as maps with keyword keys in the file's column order (an empty header is `:column-<i>`, spaces become hyphens);
  columns where every value is a number are doubles."
  [k]
  (let [{:keys [file]} (manifest-entry k)
        [header & rows] (with-open [r (io/reader (io/file data-folder file))] (doall (csv/read-csv r)))
        ks (vec (map-indexed column-key header))
        numeric (set (filter (fn [^long i] (every? #(parse-double (nth % i)) rows)) (range (count ks))))]
    (mapv (fn [row] (apply array-map (interleave ks (map-indexed (fn [i v] (if (numeric i) (parse-double v) v)) row))))
          rows)))

(defn source-note
  "The source note of the datasets `ks` (keys of the manifest): title, original source and licence, code hidden."
  [& ks]
  (kindly/hide-code
   (kind/md (str/join " " (for [k ks :let [{:keys [title source licence file]} (manifest-entry k)]]
                            (str "Data: " title ", " source "; licence: " licence ". [CSV](clay/data/" file ")."))))))

(def ^:private ^:const table-rows 100)

(defn- cell
  [v]
  (if (double? v)
    (let [d (double v)]
      (if (and (m/== (m/floor d) d) (m/< (m/abs d) 1.0e15)) (str (long d)) (format "%.6g" d)))
    (str v)))

(defn data-table
  "The first 100 rows of `data` - rows (maps) or columns (a map of equal-length sequences) - in a scroll box (class
  `data-table`, `clay/custom.scss`), code hidden; longer data ends with a row of `...`."
  [data]
  (let [rows (if (map? data)
               (let [ks (keys data)] (apply map (fn [& vs] (apply array-map (interleave ks vs))) (map data ks)))
               data)
        ks (vec (keys (first rows)))
        shown (take (inc table-rows) rows)
        truncated? (< table-rows (count shown))
        cells (mapv (fn [row] (mapv #(cell (get row %)) ks)) (take table-rows shown))]
    (kindly/hide-code
     (kind/hiccup
      [:div {:class "data-table"}
       (kind/table {:column-names (mapv name ks)
                    :row-vectors (cond-> cells truncated? (conj (vec (repeat (count ks) "..."))))})]))))

;; shared targets of the interpolation pages

(defn runge
  "Runge's function $1/(1+25x^2)$."
  ^double [^double x]
  (m// 1.0 (m/inc (m/* 25.0 x x))))

(def runge-xs
  "11 equally spaced nodes on $[-1,1]$."
  (mapv (fn [^long i] (m/dec (m// i 5.0))) (range 11)))

(defn target-1d
  "The 1D target $\\sin(x\\cos(x+1)/2)$."
  ^double [^double x]
  (m/sin (m/* 0.5 x (m/cos (m/inc x)))))

(def target-1d-xs
  "14 irregular nodes on $[0.5, 6.5]$."
  [0.5 0.69 1.73 2.0 2.28 3.46 3.5 4.18 4.84 5.18 5.53 5.87 6.22 6.5])

(defn noisy-target
  "The trend of the noisy sample: $\\sin(x) + x/5$."
  ^double [^double x]
  (m/+ (m/sin x) (m// x 5.0)))

(def noisy-sample
  "80 points `{:x :y}`, `x` uniform on $[0,10]$ (sorted), `y` - [[noisy-target]] plus normal noise with sd 0.3, seed 42."
  (let [rng (r/rng :mersenne 42)
        xs (sort (repeatedly 80 #(r/drandom rng 0.0 10.0)))]
    (mapv (fn [^double x] {:x x :y (m/+ (noisy-target x) (m/* 0.3 (r/grandom rng)))}) xs)))

(def outlier-sample
  "The [[noisy-sample]] with 8 of its points (every 10th, from the 5th) raised by 2.5: outliers above the trend."
  (vec (map-indexed (fn [^long i p] (if (m/== 5 (m/mod i 10)) (update p :y + 2.5) p)) noisy-sample)))

(defn isotonic-target
  "The trend of the isotonic sample: $50\\log(1+x)$."
  ^double [^double x]
  (m/* 50.0 (m/log1p x)))

(def isotonic-sample
  "30 points `{:x :y}`: `x` = 0, 3, ..., 87, `y` = [[isotonic-target]] plus normal noise with sd 15, seed 7."
  (let [rng (r/rng :mersenne 7)]
    (mapv (fn [^long x] {:x (double x) :y (m/+ (isotonic-target x) (m/* 15.0 (r/grandom rng)))}) (range 0 90 3))))

(defn franke
  "Franke's test function on $[0,1]^2$, of a point `[x y]`."
  ^double [[^double x ^double y]]
  (let [a (m/* 9.0 x) b (m/* 9.0 y)]
    (m/+ (m/* 0.75 (m/exp (m/- (m/* -0.25 (m/sq (m/- a 2.0))) (m/* 0.25 (m/sq (m/- b 2.0))))))
         (m/* 0.75 (m/exp (m/- (m// (m/sq (m/inc a)) -49.0) (m// (m/inc b) 10.0))))
         (m/* 0.5 (m/exp (m/- (m/* -0.25 (m/sq (m/- a 7.0))) (m/* 0.25 (m/sq (m/- b 3.0))))))
         (m/* -0.2 (m/exp (m/- (m/- (m/sq (m/- a 4.0))) (m/sq (m/- b 7.0))))))))

(def franke-sample
  "100 points `{:x :y :z}` uniform on $[0,1]^2$, `z` - [[franke]], seed 11."
  (let [rng (r/rng :mersenne 11)]
    (vec (repeatedly 100 (fn [] (let [x (r/drandom rng) y (r/drandom rng)] {:x x :y y :z (franke [x y])}))))))

(def ^{:arglists '([])} volcano-grid
  "The full volcano grid `{:xs :ys :vss}`: 87 x values, 61 y values (m), `(get-in vss [i j])` - the height at
  `(xs[i], ys[j])`. Read once, on the first call."
  (memoize (fn [] (let [rows (dataset :volcano)
               xs (vec (distinct (map :x rows)))
               ys (vec (distinct (map :y rows)))
               height (into {} (map (juxt (juxt :x :y) :height)) rows)]
           {:xs xs :ys ys :vss (mapv (fn [x] (mapv (fn [y] (height [x y])) ys)) xs)}))))

(defn- take-every
  [^long step v]
  (vec (take-nth step v)))

(def ^{:arglists '([])} volcano-thinned
  "Every 6th node of [[volcano-grid]] along both axes, `{:xs :ys :vss}`: 15 x 11 nodes covering $[10,850]\\times[10,610]$."
  (memoize (fn [] (let [{:keys [xs ys vss]} (volcano-grid)]
                    {:xs (take-every 6 xs) :ys (take-every 6 ys) :vss (mapv #(take-every 6 %) (take-every 6 vss))}))))

(def ^{:arglists '([])} volcano-sample
  "200 nodes `{:x :y :height}` of [[volcano-grid]] drawn without repetition, seed 3."
  (memoize (fn [] (let [rows (dataset :volcano)
               rng (r/rng :mersenne 3)]
           (->> (repeatedly #(rows (r/irandom rng (count rows))))
                distinct
                (take 200)
                vec)))))

;; errors against a truth (Comparison topics)

(defn l2-error
  "The L2 distance $\\sqrt{\\int_a^b (f-g)^2\\,dx}$ of the functions `f` and `g` of one double over `[a b]`
  (`fastmath.calculus/integrate`)."
  ^double [f g [a b]]
  (m/sqrt (double (calc/integrate (fn ^double [^double x] (m/sq (m/- (double (f x)) (double (g x))))) a b
                                  {:subdivisions 200}))))

(defn max-error
  "The largest $|f-g|$ of the functions `f` and `g` of one double over 2001 equally spaced points of `[a b]`."
  ^double [f g [a b]]
  (let [a (double a) b (double b)]
    (reduce (fn [^double acc ^long i]
              (let [x (m/+ a (m/* (m/- b a) (m// (double i) 2000.0)))]
                (m/max acc (m/abs (m/- (double (f x)) (double (g x)))))))
            0.0 (range 2001))))

(defn grid-errors
  "Errors of a 2D interpolant `f` of a point `[x y]` against the values of `grid` (`{:xs :ys :vss}`) at its nodes inside
  the rectangle `domain` (`{:x [lo hi] :y [lo hi]}`, default all nodes): `{:rms :max}`."
  ([f grid] (grid-errors f grid nil))
  ([f {:keys [xs ys vss]} {[x0 x1] :x [y0 y1] :y}]
   (let [inside? (fn [lo hi v] (or (nil? lo) (<= (double lo) (double v) (double hi))))
         es (for [[x vs] (map vector xs vss) :when (inside? x0 x1 x)
                  [y v] (map vector ys vs) :when (inside? y0 y1 y)]
              (m/- (double (f [x y])) (double v)))]
     {:rms (m/sqrt (m// (double (reduce + (map m/sq es))) (count es)))
      :max (double (reduce max (map m/abs es)))})))

(defn error-grid
  "The grid `{:xs :ys :vss}` of the errors `f(x, y) - v` of a 2D interpolant `f` against the values of `grid` at its
  nodes inside the rectangle `domain` (as [[grid-errors]]), for an error map."
  [f {:keys [xs ys vss]} {[x0 x1] :x [y0 y1] :y}]
  (let [ix (keep-indexed (fn [i x] (when (<= (double x0) (double x) (double x1)) i)) xs)
        iy (keep-indexed (fn [j y] (when (<= (double y0) (double y) (double y1)) j)) ys)]
    {:xs (mapv xs ix)
     :ys (mapv ys iy)
     :vss (mapv (fn [i] (mapv (fn [j] (m/- (double (f [(xs i) (ys j)])) (double (get-in vss [i j])))) iy)) ix)}))

(defn error-measures-1d
  "The errors of the `[label f]` methods against `truth` over `[a b]`: `[label {\"L2\" l2 \"max\" max}]` pairs
  ([[l2-error]], [[max-error]]) in the order of `methods`, for [[error-rows]] and `fastmath.dev.clay.charts/error-dots`."
  [methods truth domain]
  (mapv (fn [[label f]] [label {"L2" (l2-error f truth domain) "max" (max-error f truth domain)}]) methods))

(defn error-measures-2d
  "The errors of the `[label f]` interpolants against `grid` ([[grid-errors]], optionally inside `domain`):
  `[label {\"RMS\" rms \"max\" max}]` pairs in the order of `methods`."
  ([methods grid] (error-measures-2d methods grid nil))
  ([methods grid domain]
   (mapv (fn [[label f]] (let [{:keys [rms max]} (grid-errors f grid domain)] [label {"RMS" rms "max" max}])) methods)))

(defn error-rows
  "Rows `[label e1 e2 ...]` of error measures (`[label {kind value}]` pairs) in the order of `kinds`, formatted with
  `fmt` (default `%.3e`), sorted from the smallest error of the first kind, for `fastmath.dev.clay.book/table`."
  ([measures kinds] (error-rows measures kinds "%.3e"))
  ([measures kinds fmt]
   (->> measures
        (sort-by (fn [[_ m]] (double (m (first kinds)))))
        (mapv (fn [[label m]] (into [label] (map #(format fmt (double (m %))) kinds)))))))

(defn errors-1d
  "Rows `[label l2 max]` of the errors of the `[label f]` methods against `truth` over `[a b]` ([[l2-error]],
  [[max-error]], formatted `%.3e`), sorted from the smallest L2 error, for `fastmath.dev.clay.book/table`."
  [methods truth domain]
  (error-rows (error-measures-1d methods truth domain) ["L2" "max"]))

(defn errors-2d
  "Rows `[label rms max]` of the errors of the `[label f]` interpolants against `grid` ([[grid-errors]], optionally
  inside `domain`), formatted with `fmt` (default `%.2f`), sorted from the smallest RMS error."
  ([methods grid] (errors-2d methods grid nil "%.2f"))
  ([methods grid domain fmt]
   (error-rows (error-measures-2d methods grid domain) ["RMS" "max"] fmt)))

(defn- sci ^String [v] (if (number? v) (format "%.3e" (double v)) (str v)))

(defn- scalar-error
  "The absolute error of `value` against `truth`, `##Inf` for a missing or non-finite value (a failure)."
  ^double [value ^double truth]
  (if (and (number? value) (m/valid-double? (double value))) (m/abs (m/- (double value) truth)) ##Inf))

(defn errors-scalar
  "Rows `[method problem value error evaluations]` of results against scalar truths (an integral, a root, a minimum),
  sorted by the absolute error, then by the evaluations, for `fastmath.dev.clay.book/table`. `results` - maps
  `{:method :problem :value :truth :evaluations}`; a `nil` or non-finite `:value` is a failure (error `Inf`, shown as
  \"failed\"); `:problem` may be omitted (an empty cell)."
  [results]
  (->> results
       (map (fn [{:keys [value truth] :as r}] (assoc r :error (scalar-error value (double truth)))))
       (sort-by (juxt :error #(or (:evaluations %) Long/MAX_VALUE)))
       (mapv (fn [{:keys [method problem value error evaluations]}]
               [method (or problem "") (if (m/inf? error) "failed" (format "%.12g" (double value)))
                (if (m/inf? error) "" (sci error)) (if evaluations (str evaluations) "")]))))

(defn errors-summary
  "Rows `[method solved max-error total-evaluations]` of [[errors-scalar]] results grouped by `:method`: the number of
  problems with an error at most `tolerance` (of all), the largest error of the solved ones and the evaluations of all
  runs, sorted by the solved count (most first), then by the evaluations."
  [results tolerance]
  (->> (group-by :method results)
       (map (fn [[method rs]]
              (let [errors (map (fn [{:keys [value truth]}] (scalar-error value (double truth))) rs)
                    solved (filter #(m/<= (double %) (double tolerance)) errors)]
                {:method method :solved (count solved) :n (count rs)
                 :max (if (seq solved) (reduce max solved) ##NaN)
                 :evaluations (reduce + (keep :evaluations rs))})))
       (sort-by (juxt (comp - :solved) :evaluations))
       (mapv (fn [{:keys [method solved n max evaluations]}]
               [method (str solved " / " n) (if (m/nan? max) "" (sci max)) (str evaluations)]))))

(defn error-measures-scalar
  "The largest absolute error of each method per group of problems: `[method {group error}]` pairs for
  `fastmath.dev.clay.charts/error-dots`, methods in the order of `results`, groups in the order of their first
  appearance. `results` - maps as in [[errors-scalar]]; `group-fn` - a function of a result map returning its group
  (e.g. the kind of the integral). Errors are capped at 1, so a failure (a `nil` or non-finite value) is drawn at 1."
  [results group-fn]
  (let [groups (distinct (map group-fn results))
        methods (distinct (map :method results))
        by-method (group-by :method results)]
    (mapv (fn [method]
            (let [rs (by-method method)]
              [method (apply array-map
                            (mapcat identity
                                    (for [g groups
                                  :let [errors (for [r rs :when (= g (group-fn r))]
                                                 (m/min 1.0 (scalar-error (:value r) (double (:truth r)))))]
                                          :when (seq errors)]
                                      [g (reduce max errors)])))]))
          methods)))

(defn error-quantiles-scalar
  "The median and the largest absolute error of each method over all its problems: `[method {\"median\" e
  \"largest\" e}]` pairs for `fastmath.dev.clay.charts/error-dots`, methods in the order of `results` (maps as in
  [[errors-scalar]]). Errors are capped at 1, so a failure counts as 1."
  [results]
  (let [by-method (group-by :method results)]
    (mapv (fn [method]
            (let [errors (vec (sort (map (fn [r] (m/min 1.0 (scalar-error (:value r) (double (:truth r)))))
                                         (by-method method))))
                  n (count errors)
                  median (if (odd? n)
                           (errors (quot n 2))
                           (m/* 0.5 (m/+ (double (errors (dec (quot n 2)))) (double (errors (quot n 2))))))]
              [method (array-map "median" median "largest" (peek errors))]))
          (distinct (map :method results)))))

(defn recording
  "A function calling `f` that records each call: `[g calls]`, `g` - the recording function of one argument, `calls`
  - an atom with the vector of `[x (f x)]` pairs in call order."
  [f]
  (let [calls (atom [])]
    [(fn [x] (let [y (f x)] (swap! calls conj [x y]) y)) calls]))

