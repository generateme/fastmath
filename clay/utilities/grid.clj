^:kindly/hide-code
(ns utilities.grid
  (:require [fastmath.grid :as grid]
            [fastmath.core :as m]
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
;; * **Grids**: `grid`, the six cell types, the size and the area of a cell.
;; * **From a point to a cell**: `coords->cell`, `coords->anchor`, `coords->mid`.
;; * **From a cell to points**: `cell->anchor`, `cell->mid`, `corners` and the hexagon vertices.
;; * A **Comparison** of the cell types at equal area and of square and hexagonal histograms, and **Use cases**:
;;   pixelation and snapping to a lattice.

(require '[fastmath.grid :as grid])

;; ## Grids

(book/defined-functions "Grids" '[grid cell-names grid-type area area->size])

;; A grid is created from a cell type, a size and an optional translation of the whole grid. Every cell has integer
;; coordinates $(q, r)$ and an anchor, its reference point: the centre of a hexagon; for the other shapes the leftmost
;; of the vertices with the smallest $y$. The size is the distance between the anchors of neighbouring cells.
;;
;; The calls:
;;
;; * `(grid type size)`, `(grid type size [sx sy])`, `(grid type size sx sy)` return a grid,
;; * `(grid type)` uses size 10, `(grid)` is `(grid :square)`,
;; * `(grid-type g)` returns the cell type, `(area g)` the area of one cell,
;; * `(area->size type a)` returns the size which gives cells of area `a`.

(book/parameters [{:name "`type`" :meaning "the cell shape" :values "`:square`, `:shifted-square` (rows shifted by half a cell, as bricks), `:triangle`, `:rhombus`, `:flat-hex` (flat topped hexagons), `:pointy-hex` (pointy topped hexagons)"}
                  {:name "`size`" :meaning "the distance between neighbouring anchors" :values "positive finite; the side of a square, rhombus and triangle; a hexagon has the circumradius $\\text{size}/\\sqrt{3}$"}
                  {:name "`sv`, `sx`, `sy`" :meaning "the translation of the grid" :values "`[sx sy]` or two numbers, default `[0 0]`"}])

;; The cell types, each with size 1 over the same square; every cell has its own colour and its anchor is marked by a
;; dot:

(defn cell-colour
  "A pseudo-random colour value of the cell `[q r]` in [0, 1)."
  [[q r]]
  (m/frac (* 43758.5453 (m/sin (+ (* 12.9898 q) (* 78.233 r))))))

(def square-domain {:x [0 4] :y [0 4]})

(defn anchors
  "Anchors of the cells of `g` over `square-domain`, as `[x y]` pairs."
  [g]
  (->> (for [x (range -0.5 4.5 0.1) y (range -0.5 4.5 0.1)] (grid/coords->cell g x y))
       distinct
       (map (fn [cell] (let [a (grid/cell->anchor g cell)] [(a 0) (a 1)])))
       (filter (fn [[x y]] (and (<= 0 x 4) (<= 0 y 4))))))

(defn tessellations
  [grids title]
  (charts/field-panels (for [[label g] grids] [label (fn [xy] (cell-colour (grid/coords->cell g xy)))])
                       {:domain square-domain :n 200 :value "cell" :title title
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
              "For `:flat-hex` and `:pointy-hex` the size is the distance between the centres of neighbouring hexagons; the side (and the circumradius) is $\\text{size}/\\sqrt{3}$. Cells of different types and the same size have different areas: use `area->size` to compare them at equal area.")

;; A size that is not a positive finite number, and an unknown type, throw `ex-info`.

;; ## From a point to a cell

(book/defined-functions "From a point to a cell" '[coords->cell coords->anchor coords->mid])

;; `coords->cell` returns the coordinates $(q, r)$ of the cell containing the point $(x, y)$. A point on the boundary
;; of two cells belongs to exactly one of them. `coords->anchor` and `coords->mid` return the anchor and the
;; midpoint (the centroid) of that cell.
;;
;; The calls `(coords->cell g [x y])`, `(coords->cell g x y)` and the same forms of `coords->anchor` and
;; `coords->mid` return a vector: the cell $(q, r)$ or a point.

(def hex (grid/grid :pointy-hex 1.0))

(book/examples
 (grid/coords->cell hex [2.3 1.1])
 (grid/coords->anchor hex [2.3 1.1])
 (grid/coords->mid hex 2.3 1.1)
 (grid/coords->cell (grid/grid :square 1.0) [2.3 1.1])
 (grid/coords->anchor (grid/grid :square 1.0) [2.3 1.1])
 (grid/coords->mid (grid/grid :square 1.0) [2.3 1.1]))

;; Triangles come in pairs sharing an anchor: an even $q$ and the odd $q + 1$. The anchor of a triangle has a third
;; coordinate, `0` for the even member (apex at the anchor) and `1` for the odd one (a side starting at the anchor):

(def triangles (grid/grid :triangle 1.0))

(book/examples
 (grid/coords->cell triangles [0.0 0.6])
 (grid/coords->anchor triangles [0.0 0.6])
 (grid/coords->cell triangles [0.5 0.2])
 (grid/coords->anchor triangles [0.5 0.2]))

;; ## From a cell to points

(book/defined-functions "From a cell to points" '[cell->anchor cell->mid corners pointy-hex-corners flat-hex-corners])

;; `cell->anchor` and `cell->mid` return the anchor and the midpoint of the cell $(q, r)$. `corners` returns the
;; vertices of the cell containing a point, optionally scaled about the anchor; for a cell $(q, r)$ pass its anchor.
;; `pointy-hex-corners` and `flat-hex-corners` return the vertices of one hexagon of a given circumradius, without a
;; grid.
;;
;; The calls:
;;
;; * `(cell->anchor g [q r])`, `(cell->anchor g q r)`, `(cell->mid g [q r])`, `(cell->mid g q r)` return a point,
;; * `(corners g [x y])`, `(corners g x y)`, `(corners g [x y] scale)`, `(corners g x y scale)` return the vertices
;;   in order around the cell,
;; * `(pointy-hex-corners radius [x y])`, `(pointy-hex-corners radius x y)` and the same for `flat-hex-corners`
;;   return the 6 vertices.

(book/examples
 (grid/cell->anchor hex [2 1])
 (grid/cell->mid hex 2 1)
 (grid/cell->anchor triangles 1 0)
 (grid/cell->mid triangles 1 0)
 (grid/corners (grid/grid :square 1.0) [2.3 1.1])
 (grid/corners (grid/grid :square 1.0) 2.3 1.1 0.5)
 (grid/corners hex (grid/cell->anchor hex [2 1]))
 (grid/flat-hex-corners 1.0 [0 0]))

;; `scale` shrinks or grows the polygon about the anchor, which leaves gaps between cells, e.g. for drawing tiles.

;; ## Comparison

;; #### Cells of equal area

;; The six types with cells of area 1 (`area->size`), over the same square: the hexagons are the roundest cells,
;; the triangles the most elongated.

(tessellations (for [t grid/cell-names] [(name t) (grid/grid t (grid/area->size t 1.0))]) "Cell types of area 1, anchors as dots")

(book/table ["type" "size for area 1" "area"]
            (for [t grid/cell-names :let [s (grid/area->size t 1.0)]]
              [(name t) s (grid/area (grid/grid t s))]))

;; #### Square and hexagonal histograms

;; `fastmath.stats/histogram2d` counts points per cell of a grid. The standardised Old Faithful eruptions (duration
;; and waiting time, both shifted to mean 0 and scaled to standard deviation 1), binned into squares and pointy
;; hexagons of the same area:

(def faithful (data/dataset :faithful))

(defn standardised [xs] (let [mu (stats/mean xs) sd (stats/stddev xs)] (map (fn [x] (/ (- x mu) sd)) xs)))

(def points (map vector (standardised (map :eruptions faithful)) (standardised (map :waiting faithful))))

(data/source-note :faithful)

(def histograms (for [t [:square :pointy-hex]]
                  [(name t) (stats/histogram2d points (grid/area->size t 0.09) {:grid t})]))

(charts/field-panels (for [[label h] histograms]
                       [label (fn [xy] (get (:frequencies h) (grid/coords->cell (:grid h) xy) 0))])
                     {:domain {:x [-2.5 2.5] :y [-2.5 2.5]} :n 200 :columns 2 :value "count"
                      :points points :point-size 3 :point-alpha 90
                      :title "Counts per cell of area 0.09, Old Faithful standardised"})

;; Of the six types, hexagons have the shortest boundary for their area and all six neighbours at the same distance,
;; so a hexagonal histogram depends less on the direction of the data than a square one.

(for [[label h] histograms] [label (:size h) (apply max (vals (:frequencies h)))])

;; The printed rows: the cell type, the number of occupied cells, the largest count.

;; ## Use cases

;; #### Pixelation

;; Replace a smooth image by its value at the midpoint of each cell:
;;
;; 1. Create a grid of the pixel shape and size.
;; 2. Evaluate the image at `coords->mid` of every point.

(defn image [[x y]] (+ (m/sin (* 1.3 x)) (m/cos (* 0.9 y)) (m/sin (* 0.4 x y))))

(charts/field-panels (for [[label t] [["original" nil] ["square" :square] ["pointy-hex" :pointy-hex] ["triangle" :triangle]]]
                       [label (if t
                                (let [g (grid/grid t (grid/area->size t 0.5))] (fn [xy] (image (grid/coords->mid g xy))))
                                image)])
                     {:domain {:x [0 6] :y [0 6]} :n 200 :columns 2 :value "value"
                      :title "An image pixelated with cells of area 0.5"})

;; #### Snapping to a lattice

;; Place points on the nearest node of a hexagonal lattice, e.g. for a board game or a sampling design:
;;
;; 1. Create a `:pointy-hex` grid with the lattice spacing as the size.
;; 2. Replace each point by `coords->anchor`; points closer to a node than to any other end at that node.

(def lattice (grid/grid :pointy-hex 1.0))

(def snapped (->> [[0.2 0.3] [0.6 0.1] [1.4 0.9] [2.2 1.6] [2.9 0.2]]
                  (map (fn [p] (grid/coords->anchor lattice p)))))

snapped

;; ## Reference

(reference/reference)
