^:kindly/hide-code
(ns utilities.distance
  (:require [fastmath.distance :as d]
            [fastmath.vector :as v]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.stats :as stats]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.distance)

;; # Distances {.unnumbered}

;; A distance tells how far apart two points are. Nearest-neighbour search, clustering, scattered data interpolation,
;; kriging and kernels all start from one, and the choice changes their results. `fastmath.distance` collects the
;; common metrics as functions of two points, and transformations which build new distances from them. This page
;; covers:
;;
;; * **Points and metrics**: what a point is, what a metric is, the size check.
;; * **Minkowski distances**: `euclidean`, `manhattan`, `chebyshev`, `minkowski` and `euclidean-sq`.
;; * **Distances of counts and masses**: `canberra`, `earth-movers`, `discrete`.
;; * **Directions**: `cosine`, `cosine-distance`, `angular`.
;; * **Curved spaces and correlated data**: `haversine`, `periodic-euclidean`, `weierstrass`, `mahalanobis`.
;; * **Transformations**: `bound`, `schoenberg-transform`, and `->acm-distance` for Apache Commons Math.
;; * A **Comparison** of the metrics around one point, and **Use cases**: distances between cities, histograms and
;;   outliers.
;;
;; Distances of numbers (one-dimensional points) have their own functions: `euclidean-1d`, `euclidean-sq-1d`,
;; `canberra-1d`.

(require '[fastmath.distance :as d])

;; ## Points and metrics

;; A point is anything `fastmath.vector` accepts: `Vec2`, `Vec3`, `Vec4`, a `double` array, a sequence of numbers or a
;; number. Both points of a distance have the same number of elements.
;;
;; A metric $d$ is a distance with four properties, for all points $x$, $y$, $z$:
;;
;; * non-negative: $d(x, y) \ge 0$,
;; * zero only for equal points: $d(x, y) = 0$ exactly when $x = y$,
;; * symmetric: $d(x, y) = d(y, x)$,
;; * the triangle inequality:
;;
;; $$d(x, z) \le d(x, y) + d(y, z)$$
;;
;; Algorithms which prune a search by the triangle inequality (metric trees, some clustering methods) need a metric.
;; The section of each function says whether it is one; the Comparison counts the violations.

(book/examples
 (d/euclidean [0 0] [3 4])
 (d/euclidean (v/vec2 0 0) (v/vec2 3 4))
 (d/euclidean (double-array [0 0]) (double-array [3 4]))
 (d/euclidean 1.0 4.0))

(book/warning "Points of different sizes throw"
              "Every distance of two points throws `ex-info` with `{:sizes [n1 n2]}` when the points differ in size. The functions of `fastmath.vector` (`v/dist`, `v/dist-abs`, ...) skip the check, for speed.")

;; ## Minkowski distances

(book/defined-functions "Minkowski distances" '[euclidean manhattan chebyshev minkowski euclidean-sq euclidean-1d euclidean-sq-1d])

;; The Minkowski distances measure the coordinate differences of two points together. The order $p$ decides how
;; much the largest difference dominates:
;;
;; $$d_p(x, y) = \left(\sum_{i=1}^n w_i |x_i - y_i|^p\right)^{1/p}$$
;;
;; with weights $w_i$, all $1$ by default. Three orders have their own functions:
;;
;; * `manhattan`, $p = 1$: the sum of the differences, a walk along a street grid.
;; * `euclidean`, $p = 2$: the length of the straight segment.
;; * `chebyshev`, $p = \infty$: the largest difference, the moves of a chess king.
;;
;; The calls:
;;
;; * `(euclidean v1 v2)`, `(manhattan v1 v2)`, `(chebyshev v1 v2)` return the distance,
;; * `(minkowski v1 v2 p)`, `(minkowski v1 v2 p weights)` return the distance,
;; * `(minkowski p)`, `(minkowski p weights)` return a function of two points,
;; * `(euclidean-sq v1 v2)` returns the squared Euclidean distance.

(book/parameters [{:name "`v1`, `v2`" :meaning "the points" :values "of the same size"}
                  {:name "`p`" :meaning "the order" :values "positive, `##Inf` for the Chebyshev distance; zero or negative throws"}
                  {:name "`weights`" :meaning "the weight $w_i$ of each coordinate" :values "a sequence of non-negative numbers of the size of the points"}])

;; Every Minkowski distance with $p \ge 1$ is a metric. For $p < 1$ the triangle inequality fails: a detour through
;; a point on the axes is shorter than the diagonal. `euclidean-sq` is not a metric either; it skips the square root
;; where only the order of distances matters.
;;
;; The unit ball of a distance is the set of points at distance at most $1$ from the origin. The maps show the
;; distance from the origin for six orders; the unit ball is the region inside the middle colour.

(charts/field-panels (for [[label p] [["p = 0.5" 0.5] ["p = 1 (manhattan)" 1.0] ["p = 1.5" 1.5]
                                      ["p = 2 (euclidean)" 2.0] ["p = 4" 4.0] ["p = ∞ (chebyshev)" ##Inf]]]
                       [label (fn [xy] (d/minkowski [0 0] xy p))])
                     {:domain {:x [-2 2] :y [-2 2]} :colour-domain [0 2] :value "distance"
                      :title "Minkowski distance from the origin, display clipped at 2"})

(book/examples
 (d/manhattan [0 0] [3 4])
 (d/chebyshev [0 0] [3 4])
 (d/minkowski [0 0] [3 4] 3.0)
 (d/minkowski [0 0] [3 4] ##Inf)
 (d/minkowski [0 0] [3 4] 2.0 [1.0 0.25])
 ((d/minkowski 0.5) [0 0] [3 4])
 (d/euclidean-sq [0 0] [3 4])
 (d/euclidean-1d 1.0 4.0)
 (d/euclidean-sq-1d 1.0 4.0))

;; `euclidean` rescales points whose squared differences overflow or underflow a double:

(book/examples
 (d/euclidean [1e200 1e200] [0 0])
 (v/dist [1e200 1e200] [0 0]))

;; ## Distances of counts and masses

(book/defined-functions "Distances of counts and masses" '[canberra earth-movers discrete canberra-1d])

;; These distances compare points whose coordinates are counts, frequencies or categories.
;;
;; `canberra` divides each difference by the size of the values, so small counts weigh as much as large ones:
;;
;; $$d(x, y) = \sum_{i=1}^n \frac{|x_i - y_i|}{|x_i| + |y_i|}$$
;;
;; A pair of zeros adds $0$. Each term is at most $1$.
;;
;; `earth-movers` treats the points as masses over ordered positions, e.g. the bins of two histograms. It is the
;; mass moved between neighbouring positions to turn one into the other:
;;
;; $$d(x, y) = \sum_{i=1}^n \left|\sum_{j=1}^i (x_j - y_j)\right|$$
;;
;; The last inner sum is the difference of the total masses, so masses of different totals have a positive
;; distance.
;;
;; `discrete` (the Hamming distance) counts the positions with different values. Two `##NaN` at a position count as
;; equal.
;;
;; The calls `(canberra v1 v2)`, `(earth-movers v1 v2)`, `(discrete v1 v2)` and `(canberra-1d x y)` return the
;; distance. All four are metrics.

(book/examples
 (d/canberra [1 10 100] [2 20 200])
 (d/canberra [0 1] [0 3])
 (d/earth-movers [1 0 0 0] [0 0 0 1])
 (d/earth-movers [1 0 0 0] [0 1 0 0])
 (d/earth-movers [1 1 0] [1 0 0])
 (d/discrete [1 2 3 4] [1 0 3 0])
 (d/canberra-1d 1.0 3.0))

;; `earth-movers` grows with how far the mass moves, `euclidean` only sees that the bins differ: the Use cases compare
;; them on shifted histograms.

;; ## Directions

(book/defined-functions "Directions" '[cosine cosine-distance angular])

;; Text vectors, embeddings and profiles are often compared by direction, not length: a document repeated twice
;; points the same way. `cosine` is the cosine of the angle between two points:
;;
;; $$\cos(x, y) = \frac{x \cdot y}{\lVert x\rVert \, \lVert y\rVert}$$
;;
;; `cosine-distance` is $1 - \cos(x, y)$, in $[0, 2]$. `angular` is the angle itself divided by $\pi$, in $[0, 1]$:
;;
;; $$d(x, y) = \frac{1}{\pi}\arccos \cos(x, y)$$
;;
;; Only `angular` is a metric (on directions: $x$ and $3x$ are at distance $0$). `cosine-distance` breaks the
;; triangle inequality. All three return `##NaN` when a point is zero.
;;
;; The calls `(cosine v1 v2)`, `(cosine-distance v1 v2)` and `(angular v1 v2)` return the value.

(book/warning "`cosine` is a similarity"
              "`cosine` grows as the points get closer: `1` for the same direction, `-1` for opposite. Use `cosine-distance` or `angular` where a distance is expected (clustering, nearest neighbours).")

(book/examples
 (d/cosine [1 0] [1 1])
 (d/cosine-distance [1 0] [1 1])
 (d/angular [1 0] [1 1])
 (d/angular [1 2 3] [3 6 9])
 (d/angular [1 0] [-1 0])
 (d/cosine [0 0] [1 1]))

;; ## Curved spaces and correlated data

(book/defined-functions "Curved spaces and correlated data" '[haversine periodic-euclidean weierstrass mahalanobis mahalanobis-sq])

;; Some points do not live in a flat space with independent coordinates.
;;
;; #### Sphere

;; `haversine` is the great-circle distance of two points `[latitude longitude]`, in radians, on the unit sphere.
;; Multiply it by the radius for the distance on Earth (see the Use cases):
;;
;; $$d = 2 \arcsin\sqrt{\sin^2\frac{\varphi_2 - \varphi_1}{2} + \cos\varphi_1 \cos\varphi_2 \sin^2\frac{\lambda_2 - \lambda_1}{2}}$$
;;
;; where $\varphi$ is the latitude and $\lambda$ the longitude.

(book/examples
 (d/haversine [0 0] [0 m/PI])
 (d/haversine [0 0] [m/HALF_PI 0]))

;; #### Torus

;; `periodic-euclidean` is the Euclidean distance with periodic boundaries: each coordinate wraps around after its
;; period `w`, as in a simulation box or on the hours of a clock. Each difference is taken the shorter way around.
;;
;; The call `(periodic-euclidean v1 v2 w)` returns the distance; `w` is a number for every coordinate, or a sequence
;; with one period per coordinate.

(book/examples
 (d/periodic-euclidean [1 1] [9 9] 10)
 (d/periodic-euclidean [1 1] [9 9] [10 100])
 (d/periodic-euclidean [23] [1] 24))

;; #### Hyperbolic space

;; `weierstrass` is the distance of the hyperbolic plane (and its higher dimensional versions) in the Weierstrass
;; coordinates: a point $x$ stands for $(x, \sqrt{1 + \lVert x\rVert^2})$ on a hyperboloid:
;;
;; $$d(x, y) = \operatorname{arcosh}\left(\sqrt{1 + \lVert x\rVert^2}\sqrt{1 + \lVert y\rVert^2} - x \cdot y\right)$$
;;
;; Near the origin it is close to the Euclidean distance; far from it, points spread out exponentially.

(book/examples
 (d/weierstrass [0 0] [0.1 0])
 (d/weierstrass [10 0] [10.1 0])
 (d/weierstrass [1e8 0] [1e8 1]))

;; #### Correlated coordinates

;; `mahalanobis` measures the distance of a point $x$ from a centre $\mu$ in units of the spread of the data, given
;; by the covariance matrix $\Sigma$:
;;
;; $$d(x, \mu) = \sqrt{(x - \mu)^T \Sigma^{-1} (x - \mu)}$$
;;
;; Along a direction of large variance the distance grows slowly. With the identity covariance it is the Euclidean
;; distance. `mahalanobis-sq` is the square.
;;
;; The calls:
;;
;; * `(mahalanobis x mean cov)` returns the distance (the inverse of the last covariance is reused),
;; * `(mahalanobis cov)` returns a function of `x` and `mean`, with the inverse computed once,
;; * `(mahalanobis-sq x mean cov)`, `(mahalanobis-sq cov)` - the same for the square.

(book/parameters [{:name "`x`, `mean`" :meaning "the point and the centre" :values "of the same size"}
                  {:name "`cov`" :meaning "the covariance matrix $\\Sigma$" :values "a sequence of rows, symmetric positive definite; a singular matrix throws"}])

(book/examples
 (d/mahalanobis [1 1] [0 0] [[1 0] [0 1]])
 (d/mahalanobis [1 1] [0 0] [[1 0.9] [0.9 1]])
 (d/mahalanobis [1 -1] [0 0] [[1 0.9] [0.9 1]])
 (d/mahalanobis-sq [1 -1] [0 0] [[1 0.9] [0.9 1]]))

;; ## Transformations

(book/defined-functions "Transformations" '[bound schoenberg-transform ->acm-distance])

;; `bound` and `schoenberg-transform` turn a distance $d$ into a bounded one, keeping the order of distances. A metric
;; stays a metric:
;;
;; $$\operatorname{bound}(d) = \frac{D\, d}{1 + d}, \qquad \operatorname{schoenberg}(d) = 1 - e^{-\lambda d}$$
;;
;; with the bound $D$ (`diameter`, default $1$) and the scale $\lambda$ (`lambda`, default $1$). The Schoenberg
;; transform of a Euclidean distance is the distance used by Gaussian kernels.
;;
;; `->acm-distance` wraps a distance function as an Apache Commons Math `DistanceMeasure`, for the clustering
;; algorithms of that library; the result is also a Clojure function.
;;
;; The calls `(bound distance)`, `(bound distance diameter)`, `(schoenberg-transform distance)`,
;; `(schoenberg-transform distance lambda)` and `(->acm-distance distance)` return functions of two points.

(book/examples
 ((d/bound d/euclidean) [0 0] [3 4])
 ((d/bound d/euclidean 10.0) [0 0] [3 4])
 ((d/schoenberg-transform d/euclidean) [0 0] [3 4])
 ((d/schoenberg-transform d/euclidean 0.1) [0 0] [3 4])
 ((d/->acm-distance d/manhattan) [0 0] [3 4]))

;; ## Comparison

;; The metrics disagree about which points are near. The maps show the distance from the point $(1, 0.5)$ (the dot)
;; for the metrics whose shape is not a Minkowski ball, each with its own colour scale.

(def centre [1.0 0.5])

(charts/arrange (for [[label f] [["canberra" d/canberra] ["earth-movers" d/earth-movers] ["angular" d/angular]
                                 ["cosine-distance" d/cosine-distance] ["weierstrass" d/weierstrass]
                                 ["mahalanobis, cov [[1 0.8] [0.8 1]]" (d/mahalanobis [[1 0.8] [0.8 1]])]]]
                  (charts/field (fn [xy] (f xy centre)) {:domain {:x [-2 2] :y [-2 2]} :points [centre]
                                                        :title label :value "" :width 330 :height 330}))
                {:columns 3 :height 700 :title "Distance from the point (1, 0.5)"})

;; The triangle inequality, checked on all triples of 15 random points in three dimensions (3375 triples): the
;; number of triples where it fails.

(def triangle-points
  (let [rng (r/rng :mersenne 1)]
    (vec (repeatedly 15 (fn [] (vec (repeatedly 3 #(r/drandom rng -5.0 5.0))))))))

(defn violations
  [dist]
  (count (for [a triangle-points b triangle-points c triangle-points
               :when (> (dist a c) (+ (dist a b) (dist b c) 1.0e-12))]
           true)))

(book/table ["distance" "triangle violations"]
            (for [[label f] [["euclidean" d/euclidean] ["manhattan" d/manhattan] ["chebyshev" d/chebyshev]
                             ["minkowski p = 3" (d/minkowski 3.0)] ["minkowski p = 0.5" (d/minkowski 0.5)]
                             ["euclidean-sq" d/euclidean-sq] ["canberra" d/canberra] ["earth-movers" d/earth-movers]
                             ["angular" d/angular] ["cosine-distance" d/cosine-distance] ["weierstrass" d/weierstrass]
                             ["bound of euclidean" (d/bound d/euclidean)]]]
              [label (violations f)]))

;; ## Use cases

;; #### Distances between cities

;; The great-circle distance on Earth:
;;
;; 1. Convert the latitudes and longitudes from degrees to radians.
;; 2. Compute `haversine` and multiply by the mean radius of the Earth, 6371 km.

(def cities {"Warsaw" [52.2297 21.0122] "Paris" [48.8566 2.3522] "New York" [40.7128 -74.0060]
             "Tokyo" [35.6762 139.6503]})

(defn km [a b] (* 6371.0 (d/haversine (map m/radians (cities a)) (map m/radians (cities b)))))

(book/table ["from" "to" "km"]
            (for [[a b] [["Warsaw" "Paris"] ["Warsaw" "New York"] ["Paris" "Tokyo"] ["New York" "Tokyo"]]]
              [a b (m/round (km a b))]))

;; #### Comparing histograms

;; Two histograms of the same shape, one moved by `k` bins. `euclidean` stops growing once the bars no longer
;; overlap; `earth-movers` keeps growing with the shift:
;;
;; 1. Build the histograms as vectors of bin heights over the same bins.
;; 2. Compute both distances for each shift.

(defn shifted [k] (vec (concat (repeat k 0.0) [1.0 3.0 1.0] (repeat (- 12 k) 0.0))))

(charts/series [["euclidean" (for [k (range 13)] [k (d/euclidean (shifted 0) (shifted k))])]
                ["earth-movers" (for [k (range 13)] [k (d/earth-movers (shifted 0) (shifted k))])]]
               {:title "Distance of a histogram from its shifted copy" :x "shift (bins)" :y "distance"})

;; #### Outliers of correlated data

;; A point far from the cloud of correlated data in the Mahalanobis distance is an outlier, even when it is near in
;; the Euclidean distance:
;;
;; 1. Estimate the mean and the covariance matrix of the sample.
;; 2. Compute the Mahalanobis distance of every point from the mean.
;; 3. For normal data the squared distance follows the chi-squared distribution with as many degrees of freedom as
;;    coordinates: mark the points above its 0.99 quantile.

(def sample (r/->seq (r/distribution :multi-normal {:means [0 0] :covariances [[1 0.8] [0.8 1]]
                                                     :rng (r/rng :mersenne 7)})
                     300))

(def sample-mean [(stats/mean (map first sample)) (stats/mean (map second sample))])

(def sample-cov (stats/covariance-matrix [(map first sample) (map second sample)]))

(def threshold (m/sqrt (r/icdf (r/distribution :chi-squared {:degrees-of-freedom 2}) 0.99)))

(def outliers (filter (fn [x] (> (d/mahalanobis x sample-mean sample-cov) threshold)) sample))

[threshold (count outliers)]

;; The distance from the mean with the sample (the outliers lie outside the threshold contour of the colour scale):

(charts/field (fn [xy] (d/mahalanobis xy sample-mean sample-cov))
              {:domain {:x [-4 4] :y [-4 4]} :points outliers :colour-domain [0 6]
               :title "Mahalanobis distance from the mean, outliers as dots" :value "distance"})

;; ## Reference

(reference/reference)
