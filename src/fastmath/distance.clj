(ns fastmath.distance
  "Distance functions between numbers, vectors and sequences, and transformations of distances.

  A distance takes two points and returns a non-negative double. Points are anything [[fastmath.vector]] accepts: `Vec2`, `Vec3`, `Vec4`, `double[]`, Clojure sequences of numbers. Both points must have the same number of elements, otherwise `ex-info` is thrown.

  True metrics (non-negative, symmetric, `d(x,y) = 0` only for `x = y`, triangle inequality): [[euclidean]], [[manhattan]], [[chebyshev]], [[minkowski]] with `p >= 1`, [[canberra]], [[discrete]], [[angular]] (on directions), [[weierstrass]], [[periodic-euclidean]], [[mahalanobis]] with a positive definite covariance, [[haversine]] and [[earth-movers]]. Not metrics: [[euclidean-sq]], [[minkowski]] with `p < 1`, [[cosine-distance]] (no triangle inequality). [[cosine]] is a similarity, not a distance.

  Transformations: [[bound]] and [[schoenberg-transform]] map a metric into a bounded metric. [[->acm-distance]] wraps a function as an Apache Commons Math `DistanceMeasure`.

  Most vector distances delegate to [[fastmath.vector]] (`dist`, `dist-abs`, ...), which skips the length check; [[euclidean]], [[cosine]], [[cosine-distance]] and [[angular]] also handle points whose plain computation overflows or underflows."
  (:require [fastmath.core :as m]
            [fastmath.vector :as v]
            [fastmath.matrix :as mat])
  (:import [clojure.lang IFn AFn ArityException]
           [fastmath.vector Vec2 Vec3 Vec4]
           [org.apache.commons.math3.ml.distance DistanceMeasure]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defn- fixed-size-pair?
  "True for two `Vec2`s, `Vec3`s or `Vec4`s, whose sizes need no check."
  [v1 v2]
  (and (identical? (class v1) (class v2))
       (or (instance? Vec2 v1) (instance? Vec3 v1) (instance? Vec4 v1))))

(defn- check-sizes!
  "Throws `ex-info` when the points `v1` and `v2` differ in size, or when only one of them is a number."
  [v1 v2]
  (when-not (fixed-size-pair? v1 v2)
    (when-not (= (number? v1) (number? v2))
      (throw (ex-info "Points should be both numbers or both vectors." {:numbers [(number? v1) (number? v2)]})))
    (let [s1 (v/size v1)
          s2 (v/size v2)]
      (when-not (m/== s1 s2)
        (throw (ex-info (str "Points should have the same number of elements, got " s1 " and " s2 ".")
                        {:sizes [s1 s2]}))))))

(defn- rescaled
  "`v` divided by its largest absolute element (unchanged when that is zero or not finite)."
  [v]
  (let [s (v/mx (v/abs v))]
    (if (and (m/pos? s) (m/valid-double? s)) (v/div v s) v)))

;; static distances

(defn euclidean-1d
  "Euclidean distance between two numbers, `|v1 - v2|`."
  ^double [^double v1 ^double v2] (m/abs (m/- v1 v2)))

(defn euclidean-sq-1d
  "Squared Euclidean distance between two numbers, `(v1 - v2)^2`. Not a metric."
  ^double [^double v1 ^double v2] (m/sq (m/- v1 v2)))

(defn canberra-1d
  "Canberra distance between two numbers, `|v1 - v2| / (|v1| + |v2|)`, in `[0,1]`; `0.0` when both are zero.

  See also [[canberra]]."
  ^double [^double v1 ^double v2]
  (let [denom (m/+ (m/abs v1) (m/abs v2))]
    (if (m/zero? denom) 0.0 (m// (m/abs (m/- v1 v2)) denom))))

(defn euclidean
  "Euclidean distance between points `v1` and `v2`, `sqrt(sum (v1_i - v2_i)^2)`.

  Points whose plain computation overflows (`##Inf`) or underflows (below `1e-150`) are rescaled by their largest absolute difference, so `[1e200 1e200]` and `[0 0]` are `1.414e200` apart. Throws `ex-info` for points of different sizes.

  See also [[euclidean-sq]], [[minkowski]]."
  ^double [v1 v2]
  (check-sizes! v1 v2)
  (let [d (v/dist v1 v2)]
    (if (or (m/inf? d) (m/< d 1.0e-150))
      (let [diff (v/sub v1 v2)
            s (v/mx (v/abs diff))]
        (if (and (m/pos? s) (m/valid-double? s)) (m/* s (v/mag (v/div diff s))) d))
      d)))

(defn manhattan
  "Manhattan (city block, L1) distance between points `v1` and `v2`, `sum |v1_i - v2_i|`. Throws `ex-info` for points of different sizes."
  ^double [v1 v2] (check-sizes! v1 v2) (v/dist-abs v1 v2))

(defn chebyshev
  "Chebyshev (L-infinity) distance between points `v1` and `v2`, `max |v1_i - v2_i|`. Throws `ex-info` for points of different sizes."
  ^double [v1 v2] (check-sizes! v1 v2) (v/dist-cheb v1 v2))

(defn canberra
  "Canberra distance between points `v1` and `v2`, `sum |v1_i - v2_i| / (|v1_i| + |v2_i|)`; a pair of zeros contributes `0.0`. Throws `ex-info` for points of different sizes.

  See also [[canberra-1d]]."
  ^double [v1 v2] (check-sizes! v1 v2) (v/dist-canberra v1 v2))

(defn earth-movers
  "Earth mover's distance (1d) between points `v1` and `v2` seen as masses over the same ordered positions: `sum_i |sum_{j<=i} (v1_j - v2_j)|`.

  The last term is the total mass difference, so points of unequal mass have a positive distance (as Apache Commons Math `EarthMoversDistance`). Throws `ex-info` for points of different sizes."
  ^double [v1 v2] (check-sizes! v1 v2) (v/dist-emd v1 v2))

(defn euclidean-sq
  "Squared Euclidean distance between points `v1` and `v2`, `sum (v1_i - v2_i)^2`. Not a metric (no triangle inequality). Throws `ex-info` for points of different sizes."
  ^double [v1 v2] (check-sizes! v1 v2) (v/dist-sq v1 v2))

(defn discrete
  "Discrete (Hamming) distance between points `v1` and `v2`: the number of positions with different values. Two `##NaN`s at a position count as equal. Throws `ex-info` for points of different sizes."
  ^double [v1 v2] (check-sizes! v1 v2) (v/dist-discrete v1 v2))

(defn cosine
  "Cosine similarity of points `v1` and `v2`, `(v1 . v2) / (|v1| |v2|)`, in `[-1,1]`: `1` for the same direction, `0` for perpendicular, `-1` for opposite. A similarity, not a distance.

  Returns `##NaN` when either point is zero. A point whose squared length is outside `[1e-290, 1e290]` is rescaled by its largest absolute element first, so huge and tiny points work. Throws `ex-info` for points of different sizes.

  See also [[cosine-distance]], [[angular]]."
  ^double [v1 v2]
  (check-sizes! v1 v2)
  (let [safe? (fn [^double s] (and (m/>= s 1.0e-290) (m/<= s 1.0e290)))]
    (v/sim-cos (if (safe? (v/magsq v1)) v1 (rescaled v1))
               (if (safe? (v/magsq v2)) v2 (rescaled v2)))))

(defn cosine-distance
  "Cosine distance of points `v1` and `v2`, `1 - cosine`, in `[0,2]`. Not a metric (no triangle inequality); [[angular]] is the metric on directions.

  Returns `##NaN` when either point is zero. Throws `ex-info` for points of different sizes.

  See also [[cosine]]."
  ^double [v1 v2] (m/- 1.0 (cosine v1 v2)))

(defn angular
  "Angular distance of points `v1` and `v2`: the angle between them divided by π, in `[0,1]`. A metric on directions: `0.0` for `v` and `3v`.

  Returns `##NaN` when either point is zero. Points are rescaled by their largest absolute element first, so huge and tiny points work. Throws `ex-info` for points of different sizes.

  See also [[cosine]]."
  ^double [v1 v2]
  (check-sizes! v1 v2)
  (v/dist-ang (rescaled v1) (rescaled v2)))

(defn- sin-half-angle-2
  "`|a - b|` of unit vectors `a`, `b`: twice the sine of half the angle between them."
  ^double [a b] (v/mag (v/sub a b)))

(defn- sine-between
  "Sine of the angle between unit vectors `a` and `b`, `|a - b| |a + b| / 2`, accurate for nearly (anti)parallel vectors."
  ^double [a b] (m/* 0.5 (v/mag (v/sub a b)) (v/mag (v/add a b))))

(defn weierstrass
  "Weierstrass metric of points `v1` and `v2`, `acosh(sqrt(1 + |v1|^2) sqrt(1 + |v2|^2) - v1 . v2)`: the hyperbolic distance in the Weierstrass (hyperboloid) model.

  Computed as `2 asinh(c / 2)` from the chord `c` between the points on the hyperboloid, in a form without cancellation: accurate also for near points far from the origin (`[1e8]` and `[100000001]` are `1e-8` apart) and `0.0` for equal points. Points with elements above about `1e150` overflow. Throws `ex-info` for points of different sizes."
  ^double [v1 v2]
  (check-sizes! v1 v2)
  (let [delta (v/sub v1 v2)
        dm (v/mag delta)]
    (if (m/zero? dm)
      0.0
      (let [m1 (v/mag v1) m2 (v/mag v2)
            n1 (m/sqrt (m/inc (m/sq m1))) n2 (m/sqrt (m/inc (m/sq m2)))
            s (v/add v1 v2) ms (v/mag s)
            nn (m/+ n1 n2)
            ;; nn - ms as a sum of non-negative terms: (n1 - m1) + (n2 - m2) + (m1 + m2 - ms)
            spread (if (or (m/zero? m1) (m/zero? m2))
                     0.0
                     (m/* m1 (m// m2 (m/+ m1 m2 ms)) (m/sq (sin-half-angle-2 (v/div v1 m1) (v/div v2 m2)))))
            gap (m/+ (m// (m/+ n1 m1)) (m// (m/+ n2 m2)) spread)
            one-minus-r2 (m/* (m// gap nn) (m// (m/+ nn ms) nn))
            r-sin (if (m/zero? ms) 0.0 (m/* (m// ms nn) (sine-between (v/div delta dm) (v/div s ms))))
            chord (m/* dm (m/sqrt (m/+ one-minus-r2 (m/sq r-sin))))]
        (m/* 2.0 (m/asinh (m/* 0.5 chord)))))))

(defn haversine
  "Great-circle distance between two `[latitude longitude]` points (radians) on the unit sphere, by the haversine formula. Multiply by the radius for other spheres. A metric on the sphere. Throws `ex-info` for points of a size other than 2."
  ^double [lat-lon1 lat-lon2]
  (check-sizes! lat-lon1 lat-lon2)
  (when-not (m/== 2 (v/size lat-lon1))
    (throw (ex-info (str "Points should be [latitude longitude], got " (v/size lat-lon1) " elements.") {:size (v/size lat-lon1)})))
  (m/haversine-dist lat-lon1 lat-lon2))

(defn periodic-euclidean
  "Euclidean distance between points `v1` and `v2` with periodic boundaries (on a torus): each difference is taken modulo its period, the shorter way around.

  - `w`: the period, a positive number for all dimensions or a sequence with one positive period per dimension.

  Throws `ex-info` for points of different sizes, a period sequence of another size or a period that is not positive and finite."
  ^double [v1 v2 w]
  (check-sizes! v1 v2)
  (let [ws (vec (if (number? w) (repeat (v/size v1) w) w))
        _ (check-sizes! v1 ws)
        _ (doseq [^double p ws]
            (when-not (and (m/pos? p) (m/valid-double? p))
              (throw (ex-info (str "Period should be positive and finite, got " p ".") {:period p}))))
        a1 (mapv (fn [^double x ^double m] (m/mod x m)) (v/abs (v/sub v1 v2)) ws)
        a2 (v/sub ws a1)]
    (v/mag (v/emn a1 a2))))

(defn- covariance->inverse-matrix [cov] (-> (mat/mat->RealMatrix (m/seq->double-double-array cov))
                                            (mat/inverse)))

(def ^:private last-inverse
  "The last covariance of the 3-arity [[mahalanobis-sq]] and its inverse, `[cov inverse]`."
  (atom nil))

(defn- cached-inverse
  "The inverse of `cov`, reused while the 3-arity [[mahalanobis-sq]] gets the same covariance."
  [cov]
  (let [[c inv] @last-inverse]
    (if (= c cov)
      inv
      (let [inv (covariance->inverse-matrix cov)]
        (reset! last-inverse [cov inv])
        inv))))

(defn- mahalanobis-sq-with
  ^double [S-1 x mean]
  (check-sizes! x mean)
  (let [diff (m/seq->double-array (v/sub x mean))]
    (v/dot diff (mat/mulv S-1 diff))))

(defn mahalanobis-sq
  "Squared Mahalanobis distance of point `x` from `mean` for covariance matrix `cov` (sequence of rows): `(x - mean)^T cov^-1 (x - mean)`.

  - `[cov]`: returns a function of `x` and `mean`, with the inverse computed once.
  - `[x mean cov]`: the value; the inverse of the last covariance is reused.

  `cov` should be symmetric positive definite; an indefinite one can give a negative value, a singular one throws. Throws `ex-info` when `x` and `mean` differ in size.

  See also [[mahalanobis]]."
  ([cov] (let [S-1 (covariance->inverse-matrix cov)]
           (fn ^double [x mean] (mahalanobis-sq-with S-1 x mean))))
  (^double [x mean cov] (mahalanobis-sq-with (cached-inverse cov) x mean)))

(defn mahalanobis
  "Mahalanobis distance of point `x` from `mean` for covariance matrix `cov`, the square root of [[mahalanobis-sq]]. A metric for a symmetric positive definite `cov`.

  - `[cov]`: returns a function of `x` and `mean`.
  - `[x mean cov]`: the value."
  ([cov] (let [m (mahalanobis-sq cov)]
           (fn ^double [x mean] (m/sqrt (m x mean)))))
  (^double [x mean cov] (m/sqrt (mahalanobis-sq x mean cov))))

(defn- check-order!
  [^double p]
  (when-not (m/pos? p)
    (throw (ex-info (str "Minkowski order p should be positive, got " p ".") {:p p}))))

(defn- minkowski-value
  ^double [v1 v2 ^double p weights]
  (check-sizes! v1 v2)
  (when weights (check-sizes! v1 weights))
  (let [diffs (v/vec->seq (v/abs (v/sub v1 v2)))]
    (cond
      (and (nil? weights) (m/inf? p)) (reduce m/max 0.0 diffs)
      (nil? weights) (m/pow (reduce (fn [^double acc ^double d] (m/+ acc (m/pow d p))) 0.0 diffs) (m// p))
      (m/inf? p) (reduce m/max 0.0 (map (fn [^double w ^double d] (if (m/pos? w) d 0.0)) weights diffs))
      :else (m/pow (reduce m/+ 0.0 (map (fn [^double w ^double d] (if (m/zero? w) 0.0 (m/* w (m/pow d p)))) weights diffs))
                   (m// p)))))

(defn minkowski
  "Minkowski distance of order `p` between points `v1` and `v2`, `(sum w_i |v1_i - v2_i|^p)^(1/p)`, with optional `weights` `w_i` (default `1`).

  - `p`: positive order; `1` is [[manhattan]], `2` is [[euclidean]], `##Inf` is [[chebyshev]] (over positions with a positive weight). For `p < 1` the result is not a metric (no triangle inequality). A position with zero weight is skipped, also when its difference is infinite.
  - `[v1 v2 p]`, `[v1 v2 p weights]`: the value.
  - `[p]`, `[p weights]`: a function of `v1` and `v2`.

  Throws `ex-info` for `p <= 0`, points of different sizes or weights of another size."
  (^double [v1 v2 ^double p] (check-order! p) (minkowski-value v1 v2 p nil))
  (^double [v1 v2 ^double p weights] (check-order! p) (minkowski-value v1 v2 p weights))
  ([^double p weights] (check-order! p) (fn ^double [v1 v2] (minkowski-value v1 v2 p weights)))
  ([^double p] (check-order! p) (fn ^double [v1 v2] (minkowski-value v1 v2 p nil))))

;;

(defn bound
  "Bounded version of a `distance` function: `diameter * d / (1 + d)`, in `[0, diameter)`; `diameter` for an infinite distance.

  - `diameter`: the bound, default `1.0`.

  A metric stays a metric. Returns a function of two points.

  See also [[schoenberg-transform]]."
  ([distance] (bound distance 1.0))
  ([distance ^double diameter]
   (fn ^double [v1 v2] (let [d (double (distance v1 v2))]
                         (if (m/pos-inf? d) diameter (m// (m/* diameter d) (m/inc d)))))))

(defn schoenberg-transform
  "Schoenberg transform of a `distance` function: `1 - exp(-lambda * d)`, in `[0,1)`.

  - `lambda`: positive scale, default `1.0`.

  A metric stays a metric. Returns a function of two points.

  See also [[bound]]."
  ([distance] (schoenberg-transform distance 1.0))
  ([distance ^double lambda]
   (fn ^double [v1 v2] (m/- 1.0 (m/exp (m/* -1.0 lambda ^double (distance v1 v2)))))))

(defn ->acm-distance
  "Wraps a `distance` function as an Apache Commons Math `DistanceMeasure`, also callable as a Clojure function of two points.

  A `DistanceMeasure` given as `distance` is wrapped so that it accepts any points [[fastmath.vector]] converts to `double[]`. Calling the result with other than two arguments throws `clojure.lang.ArityException`."
  [distance]
  (let [d (if (instance? DistanceMeasure distance)
            (fn [x y] (.compute ^DistanceMeasure distance (v/vec->array x) (v/vec->array y)))
            distance)]
    (reify
      DistanceMeasure
      (compute [_ x y] (d x y))

      IFn
      (invoke [_] (throw (ArityException. 0 "->acm-distance")))
      (invoke [_ _] (throw (ArityException. 1 "->acm-distance")))
      (invoke [_ x y] (d x y))
      (invoke [_ _ _ _] (throw (ArityException. 3 "->acm-distance")))
      (applyTo [this args] (AFn/applyToHelper this args)))))
