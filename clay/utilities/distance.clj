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
;; * **Comparison**: maps of the distance from one point for the metrics whose shape is not a Minkowski ball, and a
;;   table of triangle inequality violations for every distance.
;; * **Use cases**: distances between cities, histograms and outliers.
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
;; The section of each function says whether it is one, and the Comparison counts the violations.

(book/examples
 (d/euclidean [0 0] [3 4])
 (d/euclidean (v/vec2 0 0) (v/vec2 3 4))
 (d/euclidean (double-array [0 0]) (double-array [3 4]))
 (d/euclidean 1.0 4.0))

(book/warning "Points of different sizes throw"
              "Every distance of two points throws `ex-info` with `{:sizes [n1 n2]}` when the points differ in size. The functions of `fastmath.vector` (`v/dist`, `v/dist-abs`, ...) skip the check, for speed.")

;; A point of two elements against a point of three:

(try (d/euclidean [0 0] [1 2 3])
     (catch clojure.lang.ExceptionInfo e (ex-data e)))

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
;; * `(euclidean v1 v2)` - the Euclidean distance, returns a double.
;; * `(manhattan v1 v2)` - the Manhattan distance, returns a double.
;; * `(chebyshev v1 v2)` - the Chebyshev distance, returns a double.
;; * `(minkowski v1 v2 p)` - the Minkowski distance of order `p`, returns a double.
;; * `(minkowski v1 v2 p weights)` - the weighted Minkowski distance, returns a double.
;; * `(minkowski p)` - returns a function of two points, the Minkowski distance of order `p`.
;; * `(minkowski p weights)` - returns a function of two points, the weighted Minkowski distance.
;; * `(euclidean-sq v1 v2)` - the squared Euclidean distance, returns a double.
;; * `(euclidean-1d v1 v2)` - the distance $|v_1 - v_2|$ of two numbers, returns a double.
;; * `(euclidean-sq-1d v1 v2)` - the squared distance $(v_1 - v_2)^2$ of two numbers, returns a double.

(book/parameters [{:name "`v1`, `v2`" :meaning "the points (numbers for the `-1d` functions)" :values "of the same size"}
                  {:name "`p`" :meaning "the order" :values "positive, `##Inf` for the Chebyshev distance, zero or negative throws"}
                  {:name "`weights`" :meaning "the weight $w_i$ of each coordinate" :values "a sequence of non-negative numbers of the size of the points, with `##Inf` only positions of positive weight count"}])

;; With `p` equal to `##Inf` and weights, the largest difference is taken over the positions with a positive weight
;; (the weight itself doesn't scale it). The weight $0$ drops the second coordinate:

(d/minkowski [0 0] [3 4] ##Inf [1 0])

;; An order of zero or below throws `ex-info` with the order:

(try (d/minkowski [0 0] [3 4] 0.0)
     (catch clojure.lang.ExceptionInfo e (ex-data e)))

;; Every Minkowski distance with $p \ge 1$ is a metric. For $p < 1$ the triangle inequality fails: a detour through
;; a point on the axes is shorter than the diagonal. `euclidean-sq` is not a metric either. It skips the square root
;; where only the order of distances matters. The Comparison counts the violations of both.
;;
;; The unit ball of a distance is the set of points at distance at most $1$ from the origin. The maps show the
;; distance from the origin for six orders; the unit ball is the region inside the middle colour.

(charts/field-panels (for [[label p] [["p = 0.5" 0.5] ["p = 1 (manhattan)" 1.0] ["p = 1.5" 1.5]
                                      ["p = 2 (euclidean)" 2.0] ["p = 4" 4.0] ["p = ∞ (chebyshev)" ##Inf]]]
                       [label (fn [xy] (d/minkowski [0 0] xy p))])
                     {:domain {:x [-2 2] :y [-2 2]} :colour-domain [0 2] :value "distance" :x "$x_1$" :y "$x_2$"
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

;; `euclidean` rescales points whose squared differences overflow or underflow a double. `v/dist` (no rescaling)
;; overflows to `##Inf` on the same points:

[(d/euclidean [1e200 1e200] [0 0]) (v/dist [1e200 1e200] [0 0])]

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
;; equal, so only the last position differs here:

(d/discrete [1 ##NaN 3] [1 ##NaN 4])

;; The calls:
;;
;; * `(canberra v1 v2)` - the Canberra distance, returns a double.
;; * `(earth-movers v1 v2)` - the earth mover's distance, returns a double.
;; * `(discrete v1 v2)` - the number of different positions, returns a double.
;; * `(canberra-1d v1 v2)` - the Canberra distance of two numbers, $|v_1 - v_2| / (|v_1| + |v_2|)$, returns a double.

(book/parameters [{:name "`v1`, `v2`" :meaning "the points: counts, masses over ordered positions (`earth-movers`) or categories (`discrete`), numbers for `canberra-1d`" :values "of the same size"}])

;; All four are metrics.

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
;; triangle inequality (see the Comparison).
;;
;; The calls:
;;
;; * `(cosine v1 v2)` - the cosine similarity, returns a double in $[-1, 1]$.
;; * `(cosine-distance v1 v2)` - one minus the cosine similarity, returns a double in $[0, 2]$.
;; * `(angular v1 v2)` - the angle divided by $\pi$, returns a double in $[0, 1]$.

(book/parameters [{:name "`v1`, `v2`" :meaning "the points, seen as directions" :values "of the same size, non-zero"}])

;; All three return `##NaN` when a point is zero (`cosine`, `cosine-distance`, `angular` in order):

(map (fn [f] (f [0 0] [1 1])) [d/cosine d/cosine-distance d/angular])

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
;; It is a metric on the sphere. Multiply it by the radius for the distance on Earth (see the Use cases):
;;
;; $$d = 2 \arcsin\sqrt{\sin^2\frac{\varphi_2 - \varphi_1}{2} + \cos\varphi_1 \cos\varphi_2 \sin^2\frac{\lambda_2 - \lambda_1}{2}}$$
;;
;; where $\varphi$ is the latitude and $\lambda$ the longitude.
;;
;; * `(haversine lat-lon1 lat-lon2)` - the great-circle distance on the unit sphere, returns a double in $[0, \pi]$.

(book/parameters [{:name "`lat-lon1`, `lat-lon2`" :meaning "the points $(\\varphi, \\lambda)$" :values "`[latitude longitude]` in radians"}])

;; From the equator to the pole is a quarter of the great circle, $\pi/2$ (the last digit of the result differs from
;; `m/HALF_PI` by floating point rounding):

[(d/haversine [0 0] [m/HALF_PI 0]) m/HALF_PI]

(book/examples
 (d/haversine [0 0] [0 m/PI])
 (d/haversine [0 0] [m/HALF_PI 0]))

;; #### Torus

;; `periodic-euclidean` is the Euclidean distance with periodic boundaries: each coordinate wraps around after its
;; period `w`, as in a simulation box or on the hours of a clock. Each difference is taken the shorter way around. It
;; is a metric on the torus.
;;
;; * `(periodic-euclidean v1 v2 w)` - the Euclidean distance with periods `w`, returns a double.

(book/parameters [{:name "`v1`, `v2`" :meaning "the points" :values "of the same size"}
                  {:name "`w`" :meaning "the period of each coordinate" :values "a positive number for every coordinate, or a sequence of one period per coordinate"}])

(book/examples
 (d/periodic-euclidean [1 1] [9 9] 10)
 (d/periodic-euclidean [1 1] [9 9] [10 100])
 (d/periodic-euclidean [23] [1] 24))

;; #### Hyperbolic space

;; `weierstrass` is the distance of the hyperbolic plane (and its higher dimensional versions) in the Weierstrass
;; coordinates: a point $x$ stands for $(x, \sqrt{1 + \lVert x\rVert^2})$ on a hyperboloid. It is a metric:
;;
;; $$d(x, y) = \operatorname{arcosh}\left(\sqrt{1 + \lVert x\rVert^2}\sqrt{1 + \lVert y\rVert^2} - x \cdot y\right)$$
;;
;; * `(weierstrass v1 v2)` - the hyperbolic distance, returns a double.

(book/parameters [{:name "`v1`, `v2`" :meaning "the points in Weierstrass coordinates" :values "of the same size, any dimension"}])

;; Near the origin it is close to the Euclidean distance:

(d/weierstrass [0 0] [0.1 0])

;; The coordinates keep the directions from the origin and compress the distances along them: a point of Euclidean
;; norm $r$ is at the hyperbolic distance $\operatorname{arsinh} r$ from the origin. For $r = 10$:

[(d/weierstrass [0 0] [10 0]) (m/asinh 10.0)]

;; So far from the origin a radial step is much shorter than in the Euclidean distance, while a short step across
;; (along the circle around the origin) keeps nearly its Euclidean length $0.1$:

[(d/weierstrass [10 0] [10.1 0]) (d/weierstrass [10 0] [10 0.1])]

;; The circle at the hyperbolic distance $\rho$ from the origin has the Euclidean radius $\sinh \rho$, so its length is
;; $2\pi \sinh \rho$: it grows exponentially with $\rho$, the mark of the hyperbolic plane. `circle-3` is the circle
;; at $\rho = 3$ as a polygon of 1000 sides. Its length, its distance from the origin and $2\pi\sinh 3$:

(def circle-3
  (let [r (m/sinh 3.0)]
    (for [i (range 1001)]
      (let [t (* m/TWO_PI (/ i 1000.0))] [(* r (m/cos t)) (* r (m/sin t))]))))

[(reduce + (map d/weierstrass circle-3 (rest circle-3)))
 (d/weierstrass [0 0] (first circle-3))
 (* m/TWO_PI (m/sinh 3.0))]

(book/examples
 (d/weierstrass [0 0] [0.1 0])
 (d/weierstrass [1 1] [2 3]))

;; #### Correlated coordinates

;; `mahalanobis` measures the distance of a point $x$ from a centre $\mu$ in units of the spread of the data, given
;; by the covariance matrix $\Sigma$:
;;
;; $$d(x, \mu) = \sqrt{(x - \mu)^T \Sigma^{-1} (x - \mu)}$$
;;
;; `mahalanobis-sq` is the square. With a symmetric positive definite covariance `mahalanobis` is a metric.
;;
;; The calls:
;;
;; * `(mahalanobis x mean cov)` - the distance, returns a double (the inverse of the last covariance is reused).
;; * `(mahalanobis cov)` - returns a function of `x` and `mean`, with the inverse computed once.
;; * `(mahalanobis-sq x mean cov)` - the squared distance, returns a double.
;; * `(mahalanobis-sq cov)` - returns a function of `x` and `mean`, the squared distance.

(book/parameters [{:name "`x`, `mean`" :meaning "the point and the centre" :values "of the same size"}
                  {:name "`cov`" :meaning "the covariance matrix $\\Sigma$" :values "a sequence of rows, symmetric positive definite, a singular matrix throws"}])

;; Along a direction of large variance the distance grows slowly. With the correlation $0.9$ the direction $(1, 1)$
;; has a large variance and $(1, -1)$ a small one. Both points are at the Euclidean distance $\sqrt 2$ from the centre:

[(d/mahalanobis [1 1] [0 0] [[1 0.9] [0.9 1]]) (d/mahalanobis [1 -1] [0 0] [[1 0.9] [0.9 1]])]

;; With the identity covariance it is the Euclidean distance:

[(d/mahalanobis [2 -1] [0 0] [[1 0] [0 1]]) (d/euclidean [2 -1] [0 0])]

;; The exact value of the last example below is $20$ (the square of $\sqrt{20} = 4.472...$), the last digits are
;; floating point rounding.

(book/examples
 (d/mahalanobis [1 1] [0 0] [[1 0] [0 1]])
 (d/mahalanobis [1 1] [0 0] [[1 0.9] [0.9 1]])
 (d/mahalanobis [1 -1] [0 0] [[1 0.9] [0.9 1]])
 (d/mahalanobis-sq [1 -1] [0 0] [[1 0.9] [0.9 1]]))

;; ## Transformations

(book/defined-functions "Transformations" '[bound schoenberg-transform ->acm-distance])

;; `bound` and `schoenberg-transform` turn a distance $d$ into a bounded one, keeping the order of distances. A metric
;; stays a metric (the Comparison checks both on `euclidean`):
;;
;; $$\operatorname{bound}(d) = \frac{D\, d}{1 + d}$$
;;
;; $$\operatorname{schoenberg}(d) = 1 - e^{-\lambda d}$$
;;
;; with the bound $D$ (`diameter`, default $1$) and the scale $\lambda$ (`lambda`, default $1$). The Schoenberg
;; transform is one minus a kernel: of `euclidean` it gives one minus the exponential kernel $e^{-\lambda \lVert x -
;; y\rVert}$, of `euclidean-sq` one minus the Gaussian kernel $e^{-\lambda \lVert x - y\rVert^2}$. For the points
;; $(0, 0)$, $(1, 1)$ and $\lambda = 0.5$, the transform of `euclidean-sq` against $1 - e^{-0.5 \cdot 2}$:

[((d/schoenberg-transform d/euclidean-sq 0.5) [0 0] [1 1]) (- 1.0 (m/exp (* -0.5 2.0)))]

;; `->acm-distance` wraps a distance function as an Apache Commons Math `DistanceMeasure`, for the clustering
;; algorithms of that library. The result is also a Clojure function. It also accepts a `DistanceMeasure`, which then
;; takes any points `fastmath.vector` converts to a `double` array:

((d/->acm-distance (org.apache.commons.math3.ml.distance.ManhattanDistance.)) [0 0] [3 4])

;; The calls:
;;
;; * `(bound distance)` - returns a function of two points, the distance bounded by $1$.
;; * `(bound distance diameter)` - returns a function of two points, the distance bounded by `diameter`.
;; * `(schoenberg-transform distance)` - returns a function of two points, the transform with $\lambda = 1$.
;; * `(schoenberg-transform distance lambda)` - returns a function of two points, the transform with the scale `lambda`.
;; * `(->acm-distance distance)` - returns a `DistanceMeasure`, also a function of two points.

(book/parameters [{:name "`distance`" :meaning "the distance $d$" :values "a function of two points (`->acm-distance`: also a `DistanceMeasure`)"}
                  {:name "`diameter`" :meaning "the bound $D$" :values "positive, default 1"}
                  {:name "`lambda`" :meaning "the scale $\\lambda$" :values "positive, default 1"}])

(book/examples
 ((d/bound d/euclidean) [0 0] [3 4])
 ((d/bound d/euclidean 10.0) [0 0] [3 4])
 ((d/schoenberg-transform d/euclidean) [0 0] [3 4])
 ((d/schoenberg-transform d/euclidean 0.1) [0 0] [3 4])
 ((d/->acm-distance d/manhattan) [0 0] [3 4]))

;; ## Comparison

;; The metrics disagree about which points are near. The maps show the distance from the point `centre`, $(1, 0.5)$
;; (the dot), for the metrics whose shape is not a Minkowski ball, each with its own colour scale.

(def centre [1.0 0.5])

(charts/arrange (for [[label f] [["canberra" d/canberra] ["earth-movers" d/earth-movers] ["angular" d/angular]
                                 ["cosine-distance" d/cosine-distance] ["weierstrass" d/weierstrass]
                                 ["mahalanobis, cov [[1 0.8] [0.8 1]]" (d/mahalanobis [[1 0.8] [0.8 1]])]]]
                  (charts/field (fn [xy] (f xy centre)) {:domain {:x [-2 2] :y [-2 2]} :points [centre]
                                                        :title label :value "" :x "$x_1$" :y "$x_2$" :width 330 :height 330}))
                {:columns 3 :height 700 :title "Distance from the point (1, 0.5)"})

;; The triangle inequality, checked on all triples of `triangle-points`, 15 random points in the cube $[-5, 5]^3$
;; (3375 triples). `violations` counts the triples where it fails for a distance.

(def triangle-points
  (let [rng (r/rng :mersenne 1)]
    (vec (repeatedly 15 (fn [] (vec (repeatedly 3 #(r/drandom rng -5.0 5.0))))))))

(defn violations
  [dist]
  (count (for [a triangle-points b triangle-points c triangle-points
               :when (> (dist a c) (+ (dist a b) (dist b c) 1.0e-12))]
           true)))

;; Three distances need other points. `discrete` gets the coordinates rounded to integers (on random reals every pair
;; differs in all three positions). `periodic-euclidean` gets the period $4$, smaller than the cube, so the
;; differences wrap. `haversine` gets `lat-lon`, the first two coordinates scaled to a latitude in $[-\pi/2, \pi/2]$
;; and a longitude in $[-\pi, \pi]$:

(defn lat-lon [[a b]] [(* a (/ m/PI 10.0)) (* b (/ m/PI 5.0))])

(book/table ["distance" "triangle violations"]
            (for [[label f] [["euclidean" d/euclidean] ["manhattan" d/manhattan] ["chebyshev" d/chebyshev]
                             ["minkowski p = 3" (d/minkowski 3.0)] ["minkowski p = 0.5" (d/minkowski 0.5)]
                             ["euclidean-sq" d/euclidean-sq] ["canberra" d/canberra] ["earth-movers" d/earth-movers]
                             ["discrete, rounded coordinates" (fn [a b] (d/discrete (map m/round a) (map m/round b)))]
                             ["angular" d/angular] ["cosine-distance" d/cosine-distance]
                             ["haversine of lat-lon" (fn [a b] (d/haversine (lat-lon a) (lat-lon b)))]
                             ["periodic-euclidean, period 4" (fn [a b] (d/periodic-euclidean a b 4.0))]
                             ["weierstrass" d/weierstrass]
                             ["mahalanobis, cov [[1 0.5 0] [0.5 1 0.3] [0 0.3 1]]" (d/mahalanobis [[1 0.5 0] [0.5 1 0.3] [0 0.3 1]])]
                             ["bound of euclidean" (d/bound d/euclidean)]
                             ["schoenberg-transform of euclidean" (d/schoenberg-transform d/euclidean)]]]
              [label (violations f)]))

;; ## Use cases

;; #### Distances between cities

;; The great-circle distance on Earth:
;;
;; 1. Convert the latitudes and longitudes from degrees to radians.
;; 2. Compute `haversine` and multiply by the mean radius of the Earth, 6371 km.
;;
;; The cities, `[latitude longitude]` in degrees:

(def cities {"Warsaw" [52.2297 21.0122] "Paris" [48.8566 2.3522] "New York" [40.7128 -74.0060]
             "Tokyo" [35.6762 139.6503]})

;; Step 1, the coordinates in radians:

(def cities-radians (into {} (for [[city lat-lon] cities] [city (mapv m/radians lat-lon)])))

cities-radians

;; Step 2, `km` is the distance in kilometres between two cities:

(defn km [a b] (* 6371.0 (d/haversine (cities-radians a) (cities-radians b))))

(book/table ["from" "to" "km"]
            (for [[a b] [["Warsaw" "Paris"] ["Warsaw" "New York"] ["Paris" "Tokyo"] ["New York" "Tokyo"]]]
              [a b (m/round (km a b))]))

;; #### Comparing histograms

;; Two histograms of the same shape, one moved by `k` bins. `euclidean` stops growing once the bars no longer
;; overlap, `earth-movers` keeps growing with the shift:
;;
;; 1. Build the histograms as vectors of bin heights over the same bins.
;; 2. Compute both distances for each shift.
;; 3. Plot them against the shift.
;;
;; Step 1, `shifted` is the histogram with the bars $1, 3, 1$ moved by `k` bins, over 15 bins:

(defn shifted [k] (vec (concat (repeat k 0.0) [1.0 3.0 1.0] (repeat (- 12 k) 0.0))))

(shifted 2)

;; Step 2, the shift, `euclidean` and `earth-movers` from the unshifted histogram, for each shift from 0 to 12:

(def histogram-distances
  (for [k (range 13)] [k (d/euclidean (shifted 0) (shifted k)) (d/earth-movers (shifted 0) (shifted k))]))

histogram-distances

;; Step 3, the plot. From the shift 3 on, `euclidean` stays at $\sqrt{22}$, the bars no longer overlap:

(charts/series [["euclidean" (map (fn [[k e _]] [k e]) histogram-distances)]
                ["earth-movers" (map (fn [[k _ emd]] [k emd]) histogram-distances)]]
               {:title "Distance of a histogram from its shifted copy" :x "shift (bins)" :y "distance"})

;; #### Outliers of correlated data

;; A point far from the cloud of correlated data in the Mahalanobis distance is an outlier, even when it is near in
;; the Euclidean distance:
;;
;; 1. Estimate the mean and the covariance matrix of the sample.
;; 2. Compute the Mahalanobis distance of every point from the mean.
;; 3. For normal data the squared distance follows the chi-squared distribution with as many degrees of freedom as
;;    coordinates: mark the points above the square root of its 0.99 quantile.
;;
;; The sample: 300 points of a two-dimensional normal distribution with the correlation $0.8$:

(def sample (r/->seq (r/distribution :multi-normal {:means [0 0] :covariances [[1 0.8] [0.8 1]]
                                                     :rng (r/rng :mersenne 7)})
                     300))

;; Step 1, the mean and the covariance matrix of the sample:

(def sample-mean [(stats/mean (map first sample)) (stats/mean (map second sample))])

(def sample-cov (stats/covariance-matrix [(map first sample) (map second sample)]))

[sample-mean sample-cov]

;; Step 2, the distance of every point from the mean, the largest five:

(def sample-distances (map (fn [x] (d/mahalanobis x sample-mean sample-cov)) sample))

(take 5 (sort > sample-distances))

;; Step 3, the threshold and the outliers, with their number:

(def threshold (m/sqrt (r/icdf (r/distribution :chi-squared {:degrees-of-freedom 2}) 0.99)))

(def outliers (map first (filter (fn [[_ dist]] (> dist threshold)) (map vector sample sample-distances))))

[threshold (count outliers)]

;; The 0.99 quantile leaves 1% of the points out, 3 of 300 on average. The count of points outside is random,
;; binomial with 300 trials and the probability $0.01$. The probability of 5 or more outliers, against 3 or more:

(let [b (r/distribution :binomial {:trials 300 :p 0.01})]
  [(- 1.0 (r/cdf b 4)) (- 1.0 (r/cdf b 2))])

;; So 5 outliers are not unusual (and the mean and covariance are estimated from the same sample).
;;
;; The points at the distance `threshold` form an ellipse. `threshold-ellipse` is that ellipse as a polygon: the circle
;; of the radius `threshold` mapped by the Cholesky factor $L$ of the covariance ($\Sigma = L L^T$) and moved to the
;; mean:

(def threshold-ellipse
  (let [[[a b] [_ c]] sample-cov
        l11 (m/sqrt a) l21 (/ b l11) l22 (m/sqrt (- c (* l21 l21)))
        [mx my] sample-mean]
    (for [i (range 61)]
      (let [t (* m/TWO_PI (/ i 60.0)) u (* threshold (m/cos t)) w (* threshold (m/sin t))]
        [(+ mx (* l11 u)) (+ my (* l21 u) (* l22 w))]))))

;; The distance from the mean with the outliers and the ellipse (every outlier lies outside it):

(charts/field (fn [xy] (d/mahalanobis xy sample-mean sample-cov))
              {:domain {:x [-4 4] :y [-4 4]} :points outliers :colour-domain [0 6]
               :paths [["0.99 threshold" threshold-ellipse]]
               :title "Mahalanobis distance from the mean, outliers as dots" :value "distance"
               :x "$x_1$" :y "$x_2$"})

;; Near in the Euclidean distance is not near in the Mahalanobis distance. The point $(1.5, -1.5)$, across the
;; correlation, is nearer the mean than $(2.5, 2.5)$, along it, but only the first is beyond the threshold (the
;; Euclidean distances, then the Mahalanobis distances):

[(d/euclidean [1.5 -1.5] sample-mean) (d/euclidean [2.5 2.5] sample-mean)
 (d/mahalanobis [1.5 -1.5] sample-mean sample-cov) (d/mahalanobis [2.5 2.5] sample-mean sample-cov)]

;; ## Reference

(reference/reference)
