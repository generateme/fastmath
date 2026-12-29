^:kindly/hide-code
(ns utilities.grid
  (:require [fastmath.grid :as grid]
            [fastmath.core :as m]
            [fastmath.vector :as v]
            [fastmath.stats :as stats]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.data :as data]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.grid)

;; # Grids {.unnumbered}

;; A grid divides the plane into cells of one shape: squares, triangles, rhombi or hexagons. It answers two
;; questions: which cell contains a point, and where a cell lies. Use it to bin 2d data into a histogram, to snap
;; points to a lattice, to pixelate an image or to build tiled patterns. This page covers:
;;
;; * **Grids**: `grid`, the six cell types, the size, the translation and the area of a cell.
;; * **From a point to a cell**: `coords->cell`, `coords->anchor`, `coords->mid`.
;; * **From a cell to points**: `cell->anchor`, `cell->mid`, `corners` and the hexagon vertices.
;; * A **Comparison** of the cell types at equal area and of square and hexagonal histograms, and **Use cases**:
;;   pixelation and snapping to a lattice.

(require '[fastmath.grid :as grid])

;; ## Grids

(book/defined-functions "Grids" '[grid cell-names grid-type area area->size])

;; A grid is created from a cell type, a size and an optional translation of the whole grid. Every cell has integer
;; coordinates $(q, r)$ and an anchor, its reference point. The anchor of a hexagon is its centre. The anchor of the
;; other shapes is the leftmost of the vertices with the smallest $y$. The size is the distance between the anchors of
;; neighbouring cells.
;;
;; The calls:
;;
;; * `(grid)` returns `(grid :square)`,
;; * `(grid type)` returns a grid of size 10,
;; * `(grid type size)` returns a grid without translation,
;; * `(grid type size sv)` returns a grid translated by the vector `sv`,
;; * `(grid type size svx svy)` returns a grid translated by $(svx, svy)$,
;; * `(grid-type g)` returns the cell type, a keyword,
;; * `(area g)` returns the area of one cell, a double,
;; * `(area->size type area)` returns the size which gives cells of the given area, a double.

(book/parameters [{:name "`type`" :meaning "the cell shape" :values "`:square`, `:shifted-square` (rows shifted by half a cell, as bricks), `:triangle`, `:rhombus` (angles of 60° and 120°), `:flat-hex` (flat topped hexagons), `:pointy-hex` (pointy topped hexagons)"}
                  {:name "`size`" :meaning "the distance between neighbouring anchors" :values "positive finite, default 10. It is the side of a square, rhombus and triangle. A hexagon has the circumradius $\\text{size}/\\sqrt{3}$."}
                  {:name "`sv`, `svx`, `svy`" :meaning "the translation of the grid, added to every anchor, midpoint and vertex" :values "`sv` a vector `[svx svy]`, or two numbers `svx`, `svy`, default `[0 0]`"}
                  {:name "`g`" :meaning "a grid" :values "returned by `grid`"}
                  {:name "`area`" :meaning "the area of one cell" :values "non-negative"}])

;; The cell types, each with size 1 over the same square. Every cell has its own colour and its anchor is marked by a
;; dot. The helpers: `cells-over` lists the cells met over the square, `anchors` their anchors inside it and
;; `tessellations` draws one panel per grid:

^:kindly/hide-code
(defn cell-colour
  "A pseudo-random colour value of the cell `[q r]` in [0, 1)."
  [[q r]]
  (m/frac (* 43758.5453 (m/sin (+ (* 12.9898 q) (* 78.233 r))))))

^:kindly/hide-code
(def square-domain {:x [0 4] :y [0 4]})

(defn cells-over
  "The distinct cells of `g` met over the square [-0.5, 4.5]²."
  [g]
  (distinct (for [x (range -0.5 4.5 0.1) y (range -0.5 4.5 0.1)] (grid/coords->cell g x y))))

(defn anchors
  "Anchors of the cells of `g` over the square [0, 4]², as `[x y]` pairs."
  [g]
  (->> (cells-over g)
       (map (fn [cell] (let [a (grid/cell->anchor g cell)] [(a 0) (a 1)])))
       (filter (fn [[x y]] (and (<= 0 x 4) (<= 0 y 4))))))

(defn tessellations
  [grids title]
  (charts/field-panels (for [[label g] grids] [label (fn [xy] (cell-colour (grid/coords->cell g xy)))])
                       {:domain square-domain :n 200 :value "cell" :title title :x "x" :y "y"
                        :facet-points (into {} (for [[label g] grids] [label (anchors g)]))}))

(tessellations (for [t grid/cell-names] [(name t) (grid/grid t 1.0)]) "Cell types of size 1, anchors as dots")

(book/examples
 grid/cell-names
 (str (grid/grid :pointy-hex 2.0))
 (grid/grid-type (grid/grid :rhombus))
 (grid/area (grid/grid :square 2.0))
 (grid/area (grid/grid :pointy-hex 2.0))
 (grid/area->size :pointy-hex 1.0))

(book/warning "Size is not the side of a hexagon"
              "For `:flat-hex` and `:pointy-hex` the size is the distance between the centres of neighbouring hexagons. The side (and the circumradius) is $\\text{size}/\\sqrt{3}$. Cells of different types and the same size have different areas: use `area->size` to compare them at equal area.")

;; The translation moves the whole grid. The anchor of the cell $(0, 0)$ of a translated grid is the translation
;; vector:

(def shifted-hex (grid/grid :pointy-hex 1.0 [0.5 0.25]))

(grid/cell->anchor shifted-hex [0 0])

(grid/cell->anchor (grid/grid :square 1.0 0.5 0.25) [0 0])

;; The same grids without and with the translation $(0.5, 0.25)$:

(tessellations [["square" (grid/grid :square 1.0)]
                ["square, svx 0.5, svy 0.25" (grid/grid :square 1.0 0.5 0.25)]
                ["pointy-hex" (grid/grid :pointy-hex 1.0)]
                ["pointy-hex, sv [0.5 0.25]" shifted-hex]]
               "Grids of size 1, without and with a translation, anchors as dots")

;; A size that is not a positive finite number and an unknown type throw `ex-info`:

(try (grid/grid :square 0.0) (catch clojure.lang.ExceptionInfo e (ex-message e)))

(try (grid/grid :octagon 1.0) (catch clojure.lang.ExceptionInfo e (ex-message e)))

;; ## From a point to a cell

(book/defined-functions "From a point to a cell" '[coords->cell coords->anchor coords->mid])

;; `coords->cell` returns the coordinates $(q, r)$ of the cell containing the point $(x, y)$. `coords->anchor` and
;; `coords->mid` return the anchor and the midpoint (the centroid) of that cell.
;;
;; The calls:
;;
;; * `(coords->cell g coords)` returns the cell $(q, r)$ containing the point `coords`, a vector,
;; * `(coords->cell g x y)` returns the cell $(q, r)$ containing the point $(x, y)$, a vector,
;; * `(coords->anchor g coords)` returns the anchor of the cell containing `coords`, a vector,
;; * `(coords->anchor g x y)` returns the anchor of the cell containing $(x, y)$, a vector,
;; * `(coords->mid g coords)` returns the midpoint of the cell containing `coords`, a vector,
;; * `(coords->mid g x y)` returns the midpoint of the cell containing $(x, y)$, a vector.

(book/parameters [{:name "`g`" :meaning "a grid" :values "returned by `grid`"}
                  {:name "`coords`" :meaning "a point of the plane" :values "a vector `[x y]`"}
                  {:name "`x`, `y`" :meaning "the coordinates of the point, given separately" :values "numbers"}])

(def hex (grid/grid :pointy-hex 1.0))

(book/examples
 (grid/coords->cell hex [2.3 1.1])
 (grid/coords->cell hex 2.3 1.1)
 (grid/coords->anchor hex [2.3 1.1])
 (grid/coords->anchor hex 2.3 1.1)
 (grid/coords->mid hex [2.3 1.1])
 (grid/coords->mid hex 2.3 1.1)
 (grid/coords->cell (grid/grid :square 1.0) [2.3 1.1])
 (grid/coords->anchor (grid/grid :square 1.0) [2.3 1.1])
 (grid/coords->mid (grid/grid :square 1.0) [2.3 1.1]))

;; A point on the boundary of two cells belongs to exactly one of them. The points $x = 0.999, 1, 1.001$ at
;; $y = 0.5$ of a square grid of size 1: the boundary point $x = 1$ goes to the right cell $(1, 0)$.

(def squares (grid/grid :square 1.0))

(map (fn [x] (grid/coords->cell squares x 0.5)) [0.999 1.0 1.001])

;; The same across the boundary of the hexagons $(0, 0)$ and $(1, 0)$, at $x = 0.499, 0.5, 0.501$ and $y = 0$: the
;; boundary point goes to the left cell $(0, 0)$.

(map (fn [x] (grid/coords->cell hex x 0.0)) [0.499 0.5 0.501])

;; Triangles come in pairs sharing an anchor: an even $q$ and the odd $q + 1$. The anchor of a triangle has a third
;; coordinate, `0` for the even member and `1` for the odd one. The even triangle has its apex at the anchor and its
;; base above it. The odd triangle has its base from the anchor to the right and its apex above. The first four
;; triangles of the row $r = 0$ of a grid of size 1 (values rounded to 4 decimals):

(def triangles (grid/grid :triangle 1.0))

^:kindly/hide-code
(defn rounded
  "The point `p` with its coordinates rounded to 4 decimals."
  [p]
  (mapv (fn [x] (m/approx (double x) 4)) p))

(book/table ["cell" "a point inside" "`coords->anchor`" "corners"]
            (for [q (range 4)
                  :let [p (grid/cell->mid triangles q 0)]]
              [(str (grid/coords->cell triangles p)) (str (rounded p))
               (str (rounded (grid/coords->anchor triangles p)))
               (str (mapv rounded (grid/corners triangles p)))]))

;; ## From a cell to points

(book/defined-functions "From a cell to points" '[cell->anchor cell->mid corners pointy-hex-corners flat-hex-corners])

;; `cell->anchor` and `cell->mid` return the anchor and the midpoint of the cell $(q, r)$. `corners` returns the
;; vertices of the cell containing a point, optionally scaled about the anchor. For a cell $(q, r)$ pass its midpoint
;; (`cell->mid`): the anchor is shared by the two triangles of a pair and gives the even one. `pointy-hex-corners` and
;; `flat-hex-corners` return the vertices of one hexagon of a given circumradius, without a grid.
;;
;; The calls:
;;
;; * `(cell->anchor g cell)` returns the anchor of the cell `[q r]`, a vector,
;; * `(cell->anchor g q r)` returns the anchor of the cell $(q, r)$, a vector,
;; * `(cell->mid g cell)` returns the midpoint of the cell `[q r]`, a vector,
;; * `(cell->mid g q r)` returns the midpoint of the cell $(q, r)$, a vector,
;; * `(corners g coords)` returns the vertices of the cell containing `coords`, in order around the cell,
;; * `(corners g x y)` returns the vertices of the cell containing $(x, y)$,
;; * `(corners g coords scale)` returns the vertices of the cell containing `coords`, scaled about the anchor,
;; * `(corners g x y scale)` returns the vertices of the cell containing $(x, y)$, scaled about the anchor,
;; * `(pointy-hex-corners radius center)` returns the 6 vertices of a pointy topped hexagon about `center`,
;; * `(pointy-hex-corners radius x y)` returns the 6 vertices of a pointy topped hexagon about $(x, y)$,
;; * `(flat-hex-corners radius center)` returns the 6 vertices of a flat topped hexagon about `center`,
;; * `(flat-hex-corners radius x y)` returns the 6 vertices of a flat topped hexagon about $(x, y)$.

(book/parameters [{:name "`g`" :meaning "a grid" :values "returned by `grid`"}
                  {:name "`cell`" :meaning "the integer coordinates of a cell" :values "a vector `[q r]`"}
                  {:name "`q`, `r`" :meaning "the cell coordinates, given separately" :values "integers"}
                  {:name "`coords`" :meaning "a point inside the cell" :values "a vector `[x y]`"}
                  {:name "`x`, `y`" :meaning "the point (for `corners`) or the centre (for `*-hex-corners`), given separately" :values "numbers"}
                  {:name "`scale`" :meaning "the factor of the polygon about the anchor" :values "positive, default 1. Below 1 the cells shrink and leave gaps, above 1 they grow and overlap."}
                  {:name "`radius`" :meaning "the circumradius of the hexagon, the distance from the centre to a vertex" :values "positive"}
                  {:name "`center`" :meaning "the centre of the hexagon" :values "a vector `[x y]`. The vertices have its type (plain vectors for a plain vector)."}])

(book/examples
 (grid/cell->anchor hex [2 1])
 (grid/cell->anchor hex 2 1)
 (grid/cell->mid hex [2 1])
 (grid/cell->mid hex 2 1)
 (grid/cell->anchor triangles 1 0)
 (grid/cell->mid triangles 1 0)
 (grid/corners squares [2.3 1.1])
 (grid/corners squares 2.3 1.1)
 (grid/corners squares [2.3 1.1] 0.5)
 (grid/corners squares 2.3 1.1 0.5)
 (grid/pointy-hex-corners 1.0 0 0)
 (grid/flat-hex-corners 1.0 0 0))

;; The corners of a cell $(q, r)$ from its midpoint, here the hexagon $(2, 1)$:

(grid/corners hex (grid/cell->mid hex [2 1]))

;; `scale` shrinks or grows the polygon about the anchor, e.g. for drawing tiles with gaps. The anchor of a square is a
;; vertex, so a square shrinks towards its lower left corner. The anchor of a hexagon is its centre. The scaled
;; polygons of the cells over the square for the scales 0.8, 1 and 1.2:

(def scaled-tiles
  (for [t [:square :pointy-hex]
        scale [0.8 1.0 1.2]
        :let [g (grid/grid t 1.0)]]
    [(str (name t) ", scale " scale)
     (map (fn [cell] (grid/corners g (grid/cell->mid g cell) scale)) (cells-over g))]))

;; The chart counts the polygons covering each point: 0 in the gaps (scale 0.8), 1 everywhere at scale 1, 2 or more
;; where the grown polygons overlap (scale 1.2).

^:kindly/hide-code
(defn inside?
  "Whether the point `[x y]` lies in the convex polygon `pts` (either winding, boundary included)."
  [pts [^double x ^double y]]
  (let [crosses (map (fn [a b] (let [ax (double (a 0)) ay (double (a 1)) bx (double (b 0)) by (double (b 1))]
                                 (m/- (m/* (m/- bx ax) (m/- y ay)) (m/* (m/- by ay) (m/- x ax)))))
                     pts (concat (rest pts) [(first pts)]))]
    (or (every? (fn [^double c] (m/>= c -1.0e-12)) crosses)
        (every? (fn [^double c] (m/<= c 1.0e-12)) crosses))))

^:kindly/hide-code
(charts/field-panels (for [[label polygons] scaled-tiles]
                       [label (fn [xy] (count (filter (fn [pts] (inside? pts xy)) polygons)))])
                     {:domain square-domain :n 200 :value "covering polygons" :x "x" :y "y"
                      :title "Number of scaled cells covering a point, cells of size 1"})

;; ## Comparison

;; #### Cells of equal area

;; The six types with cells of area 1 (`area->size`), over the same square:

(tessellations (for [t grid/cell-names] [(name t) (grid/grid t (grid/area->size t 1.0))]) "Cell types of area 1, anchors as dots")

;; The perimeter of a cell and its diameter (the largest distance between two vertices), values rounded to 4
;; decimals. The hexagons are the roundest cells: the shortest perimeter and the smallest diameter. The triangles have
;; the longest perimeter. The rhombi, with angles of 60° and 120°, are the most elongated: the largest diameter, the
;; long diagonal.

^:kindly/hide-code
(defn perimeter [pts] (reduce + (map v/dist pts (concat (rest pts) [(first pts)]))))

^:kindly/hide-code
(defn diameter [pts] (apply max (for [a pts b pts] (v/dist a b))))

(book/table ["type" "size for area 1" "area" "perimeter" "diameter"]
            (for [t grid/cell-names
                  :let [s (grid/area->size t 1.0)
                        g (grid/grid t s)
                        pts (grid/corners g (grid/cell->mid g 0 0))]]
              [(name t) (m/approx s 4) (m/approx (grid/area g) 4)
               (m/approx (perimeter pts) 4) (m/approx (diameter pts) 4)]))

;; #### Square and hexagonal histograms

;; `fastmath.stats/histogram2d` counts points per cell of a grid. The standardised Old Faithful eruptions (duration
;; and waiting time, both shifted to mean 0 and scaled to standard deviation 1 by `fastmath.stats/standardize`),
;; binned into squares and pointy hexagons of the same area:

(def faithful (data/dataset :faithful))

(data/data-table faithful)

(data/source-note :faithful)

(def points (map vector
                 (stats/standardize (map :eruptions faithful))
                 (stats/standardize (map :waiting faithful))))

(def histograms (for [t [:square :pointy-hex]]
                  [(name t) (stats/histogram2d points (grid/area->size t 0.09) {:grid t})]))

^:kindly/hide-code
(charts/field-panels (for [[label h] histograms]
                       [label (fn [xy] (get (:frequencies h) (grid/coords->cell (:grid h) xy) 0))])
                     {:domain {:x [-2.5 2.5] :y [-2.5 2.5]} :n 200 :columns 2 :value "count"
                      :x "eruption duration (standardised)" :y "waiting time (standardised)"
                      :points points :point-size 3 :point-alpha 90
                      :title "Counts per cell of area 0.09, Old Faithful standardised"})

;; At equal cell area both histograms have a similar resolution: a similar number of occupied cells and a similar
;; largest count. Only the shape of the cells differs.

(book/table ["cell type" "points" "occupied cells" "largest count"]
            (for [[label h] histograms]
              [label (reduce + (vals (:frequencies h))) (:size h) (apply max (vals (:frequencies h)))]))

;; A hexagon has six neighbours, all at the same distance from its anchor. A square has four neighbours at the cell
;; size and four diagonal ones $\sqrt{2}$ times farther (distances between anchors, grids of size 1, rounded to 4
;; decimals):

(sort (map (fn [cell] (m/approx (v/dist (grid/cell->anchor hex 0 0) (grid/cell->anchor hex cell)) 4))
           [[1 0] [-1 0] [0 1] [0 -1] [1 -1] [-1 1]]))

(sort (map (fn [cell] (m/approx (v/dist (grid/cell->anchor squares 0 0) (grid/cell->anchor squares cell)) 4))
           [[1 0] [-1 0] [0 1] [0 -1] [1 1] [-1 -1] [1 -1] [-1 1]]))

;; ## Use cases

;; #### Pixelation

;; Replace a smooth image by its value at the midpoint of each cell:
;;
;; 1. Create a grid of the pixel shape and size.
;; 2. Evaluate the image at `coords->mid` of every point.

;; The image, a smooth function of the plane:

(defn image [[x y]] (+ (m/sin (* 1.3 x)) (m/cos (* 0.9 y)) (m/sin (* 0.4 x y))))

;; Step 1, a grid with cells of area 0.5 for each of three pixel shapes:

(def pixel-grids (into {} (for [t [:square :pointy-hex :triangle]] [t (grid/grid t (grid/area->size t 0.5))])))

;; Step 2, the pixelated images: each point takes the value of the image at the midpoint of its cell.

(def pixelated (into {} (for [[t g] pixel-grids] [t (fn [xy] (image (grid/coords->mid g xy)))])))

;; Two points of one square pixel give the same value, the value at its midpoint:

[((pixelated :square) [0.1 0.1]) ((pixelated :square) [0.6 0.6]) (image (grid/coords->mid (pixel-grids :square) [0.1 0.1]))]

;; The original image and its three pixelations:

^:kindly/hide-code
(charts/field-panels (cons ["original" image] (for [t [:square :pointy-hex :triangle]] [(name t) (pixelated t)]))
                     {:domain {:x [0 6] :y [0 6]} :n 200 :columns 2 :value "value" :x "x" :y "y"
                      :title "An image pixelated with cells of area 0.5"})

;; #### Snapping to a lattice

;; Place points on the nearest node of a hexagonal lattice, e.g. for a board game or a sampling design:
;;
;; 1. Create a `:pointy-hex` grid with the lattice spacing as the size.
;; 2. Replace each point by `coords->anchor`. A point closer to a node than to any other ends at that node.

;; Step 1, a lattice of spacing 1:

(def lattice (grid/grid :pointy-hex 1.0))

;; Step 2, five points and their nodes:

(def to-snap [[0.2 0.3] [0.6 0.1] [1.4 0.9] [2.2 1.6] [2.9 0.2]])

(def snapped (map (fn [p] (grid/coords->anchor lattice p)) to-snap))

;; The points and their nodes, rounded to 4 decimals (the computed coordinates carry rounding errors of the order
;; of $10^{-16}$):

(book/table ["point" "node"]
            (map (fn [p node] [(str p) (str (rounded node))]) to-snap snapped))

;; Every node is the nearest one: the same nodes come from a search over all the nodes of the cells
;; $-3 \le q, r \le 3$.

(= snapped
   (map (fn [p] (apply min-key (fn [node] (v/dist p node))
                       (for [q (range -3 4) r (range -3 4)] (grid/cell->anchor lattice q r))))
        to-snap))

;; ## Reference

(reference/reference)
