(ns fastmath.grid
  "Tessellations of the plane into cells: square, shifted square, triangle, rhombus and two hexagonal grids.

  A grid maps a point `(x,y)` to the cell containing it and a cell back to points: its anchor, its midpoint and its corners. Use it for binning 2d data (see `fastmath.stats/histogram2d`), tiling, pixelation and generative patterns.

  Terms:

  * cell type - the cell shape, one of [[cell-names]],
  * coords - a point `(x,y)` of the plane,
  * cell - integer cell coordinates `(q,r)`, axial for the hexagonal, rhombus and triangle grids,
  * anchor - the reference point of a cell: the center for hexagons, the leftmost of the vertices with the smallest y for the other types (top left with the y axis pointing down),
  * mid - the centroid of a cell,
  * corners - the vertices of a cell,
  * size - the distance between the anchors of neighbouring cells; for `:square`, `:shifted-square`, `:rhombus` and `:triangle` it is the side of a cell, for the hexagons the circumradius is `size/√3`.

  A grid is created by [[grid]] from a cell type, a size and an optional translation vector. Triangle cells come in pairs sharing an anchor: even `q` has its apex at the anchor and its base at larger y (pointy topped with the y axis down), odd `q` has its top side from the anchor to larger x; the third coordinate of the anchor is `0` or `1` respectively.

  Hexagonal grids follow https://www.redblobgames.com/grids/hexagons/"
  (:require [fastmath.core :as m]
            [fastmath.vector :as v]
            [fastmath.protocols :as prot])
  (:import [fastmath.vector Vec2 Vec3]
           [clojure.lang Named]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defn coords->cell
  "Converts 2d space coordinates `(x,y)` to cell coordinates `(q,r)`.

  Parameters:

  - `g`: a grid object created by [[grid]].
  - `coords`: `[x y]` pair, or pass `x`/`y` separately.

  Returns a 2d vector `(q,r)` identifying the cell containing `(x,y)`. Points on a cell boundary are attributed to exactly one adjoining cell; the inclusive/exclusive convention is specific to each cell type."
  ([g coords] (prot/coords->cell g coords))
  ([g x y] (prot/coords->cell g x y)))

(defn cell->anchor
  "Converts cell coordinates `(q,r)` to anchor coordinates `(x,y)`.

  Parameters:

  - `g`: a grid object created by [[grid]].
  - `cell`: `[q r]` pair, or pass `q`/`r` separately.

  Returns the cell's anchor point. For `:pointy-hex`/`:flat-hex` the anchor is the cell's center; for all other types it is the leftmost of the vertices with the smallest y (the top left vertex with the y axis pointing down, see the namespace docstring). For `:triangle`, the returned anchor is a 3d vector whose third coordinate is `0` for an even `q` (apex at the anchor, base at larger y) and `1` for an odd `q` (side from the anchor towards larger x, apex at larger y); the pair `2k`, `2k+1` with the same `r` shares the first two coordinates."
  ([g cell] (prot/cell->anchor g cell))
  ([g q r] (prot/cell->anchor g q r)))

(defn coords->mid
  "Converts 2d space coordinates `(x,y)` into the midpoint of the cell containing them.

  Parameters:

  - `g`: a grid object created by [[grid]].
  - `coords`: `[x y]` pair, or pass `x`/`y` separately.

  Returns the centroid of the cell containing `(x,y)`, always strictly inside the cell's [[corners]]. Equivalent to `(cell->mid g (coords->cell g coords))`."
  ([g coords] (prot/coords->mid g coords))
  ([g x y] (prot/coords->mid g x y)))

(defn grid-type
  "Returns the cell type of grid `g`.

  Parameters:

  - `g`: a grid object created by [[grid]].

  Returns one of [[cell-names]]."
  [g] (prot/grid-type g))

(defn area
  "Returns the area of a single cell of grid `g`.

  Parameters:

  - `g`: a grid object created by [[grid]].

  Returns a `double`. Every cell of a given grid is congruent (same type and `size`), so this is a grid-level constant, not dependent on `coords`/`cell`, unlike [[corners]].

  See also [[area->size]]."
  ^double [g] (prot/area g))

(defn corners
  "Returns the vertices of the cell containing the point `(x,y)`.

  Parameters:

  - `g`: a grid object created by [[grid]].
  - `coords`: `[x y]` pair of 2d space coordinates (a point, not cell coordinates `(q,r)`), or pass `x`/`y` separately as numbers.
  - `scale` (double, optional, default `1.0`): scales the cell size used to compute vertices, without moving the cell's anchor. Values `<1.0` shrink the polygon toward the anchor, `>1.0` grow it.

  The 3-argument call is `(corners g x y)` when the second argument is a number, `(corners g coords scale)` otherwise.

  Returns a sequence of 2d vertices, in a fixed winding order: 4 for `:square`/`:shifted-square`/`:rhombus`, 3 for `:triangle`, 6 for `:flat-hex`/`:pointy-hex`. To get the corners of a cell `(q,r)` pass its midpoint, [[cell->mid]]: the anchor of a `:triangle` cell is shared by the pair `2k`, `2k+1` and gives the even member."
  ([g coords] (prot/corners g coords))
  ([g coords-or-x scale-or-y] (if (number? coords-or-x)
                                (prot/corners g coords-or-x scale-or-y 1.0)
                                (prot/corners g coords-or-x scale-or-y)))
  ([g x y scale] (prot/corners g x y scale)))

(defn coords->anchor
  "Converts 2d coordinates `(x,y)` to the anchor of the cell containing them.

  Parameters:

  - `g`: a grid object created by [[grid]].
  - `coords`: `[x y]` pair, or pass `x`/`y` separately.

  Equivalent to `(cell->anchor g (coords->cell g coords))` — routes through the containing cell, unlike [[cell->anchor]] which takes cell coordinates `(q,r)` directly."
  ([g coords] (prot/cell->anchor g (prot/coords->cell g coords)))
  ([g x y] (prot/cell->anchor g (prot/coords->cell g x y))))

(defn cell->mid
  "Converts cell coordinates `(q,r)` to the cell's midpoint `(x,y)`.

  Parameters:

  - `g`: a grid object created by [[grid]].
  - `cell`: `[q r]` pair, or pass `q`/`r` separately.

  Returns the centroid of the given cell. For `:pointy-hex`/`:flat-hex` this equals [[cell->anchor]] (the anchor is already the center)."
  ([g cell] (prot/cell->mid g cell))
  ([g q r] (prot/cell->mid g q r)))

(defn- grid-obj
  "Create grid object."
  ([typ {:keys [from-cell to-cell to-mid vertices anchor] area-fn :area} internal-size user-size ^Vec2 sv]
   (let [size (double internal-size)
         nm (name typ)
         tostr (str nm ", size=" user-size)
         anchor (or anchor coords->anchor)
         ^Vec3 sv3 (v/vec3 sv 0.0)
         triangle? (= typ :triangle)]
     (reify
       prot/GridProto
       (coords->cell [_ [^double x ^double y]] (to-cell size (m/- x (.x sv)) (m/- y (.y sv))))
       (coords->cell [_ x y] (to-cell size (m/- (double x) (.x sv)) (m/- (double y) (.y sv))))
       (cell->anchor [_ [q r]] (let [cell (from-cell size q r)]
                                 (if triangle?
                                   (v/add cell sv3)
                                   (v/add cell sv))))
       (cell->anchor [_ q r] (let [cell (from-cell size q r)]
                               (if triangle?
                                 (v/add cell sv3)
                                 (v/add cell sv))))
       (cell->mid [g cell] (to-mid size (prot/cell->anchor g cell)))
       (cell->mid [g q r] (to-mid size (prot/cell->anchor g q r)))
       (coords->mid [g coords] (to-mid size (anchor g coords)))
       (coords->mid [g x y] (to-mid size (anchor g x y)))
       (corners [g coords] (vertices size (anchor g coords)))
       (corners [g coords scale] (vertices (m/* (double scale) size) (anchor g coords)))
       (corners [g x y scale] (vertices (m/* (double scale) size) (anchor g x y)))
       (grid-type [_] typ)
       (area [_] (area-fn size))
       Named
       (getName [_] nm)
       Object
       (toString [_] tostr)))))

;; square

(defn- square->pixel
  "Square cell coords to anchor."
  [^double size ^long q ^long r]
  (Vec2. (m/* q size) (m/* r size)))

(defn- pixel->square
  "Square 2d coords to cell coords."
  [^double size ^double x ^double y]
  (Vec2. (m/floor (m// x size)) (m/floor (m// y size))))

(defn- square-pixel->mid
  "Mid point of cell"
  [^double size v]
  (let [s2 (m// size 2.0)]
    (v/add v (Vec2. s2 s2))))

(defn- square-corners
  "Square shape."
  ([^double size ^double x ^double y]
   (let [x+ (m/+ x size)
         y+ (m/+ y size)]
     [(v/vec2 x y)
      (v/vec2 x+ y)
      (v/vec2 x+ y+)
      (v/vec2 x y+)]))
  ([size [x y]] (square-corners size x y)))

;; hex

(defn- hex-round-coords
  "Round hex cell coordinates."
  ^Vec2 [^Vec2 v]
  (let [x (.x v)
        z (.y v)
        y (m/- (m/- x) z)
        rx (m/round x)
        ry (m/round y)
        rz (m/round z)
        diff-x (m/abs (m/- rx x))
        diff-y (m/abs (m/- ry y))
        diff-z (m/abs (m/- rz z))]
    (if (and (m/> diff-x diff-y)
             (m/> diff-x diff-z))
      (Vec2. (m/- (m/- ry) rz) rz)
      (if (m/> diff-y diff-z)
        (Vec2. rx rz)
        (Vec2. rx (m/- (m/- rx) ry))))))

(defn- pointy-hex->pixel
  "Pointy hex cell to anchor."
  [^double size ^double q ^double r]
  (v/mult (Vec2. (m/+ (m/* m/SQRT3 q) (m/* m/SQRT3_2 r))
                 (m/* 1.5 r)) size))

(defn- pixel->pointy-hex
  "2d coords to pointy topped hex cell coords."
  [^double size ^double x ^double y]
  (hex-round-coords (v/div (v/vec2 (m/- (m/* m/SQRT3_3 x) (m/* m/THIRD y))
                                   (m/* m/TWO_THIRD y)) size)))

(defn- flat-hex->pixel
  "Flat hex cell to anchor."
  [^double size ^long q ^long r]
  (v/mult (v/vec2 (m/* 1.5 q)
                  (m/+ (m/* m/SQRT3_2 q) (m/* m/SQRT3 r))) size))

(defn- pixel->flat-hex
  "2d coords to flat topped hex cell coords."
  [^double size ^double x ^double y]
  (hex-round-coords (v/div (v/vec2 (m/* m/TWO_THIRD x)
                                   (m/- (m/* m/SQRT3_3 y) (m/* m/THIRD x))) size)))

(defn ^:private angles->vectors
  "Returns list of vertices from unit circle."
  [^double angle]
  (v/from-polar (Vec2. 1.0 (m/radians angle))))

(def ^:private flat-topped-sc (map angles->vectors (range 0 360 60)))
(def ^:private pointy-topped-sc (map angles->vectors (range 30 360 60)))

(defn- hex-corners
  "Returns hex corner vertices."
  ([lst ^double size ^double x ^double y]
   (let [in (v/vec2 x y)]
     (map #(v/add in (v/mult % size)) lst)))
  ([lst ^double size center]
   (map #(v/add center (v/mult % size)) lst)))

(def ^{:doc "Returns the 6 vertices of a pointy topped regular hexagon: `(pointy-hex-corners radius center)` or `(pointy-hex-corners radius x y)`.

  - `radius` (double): the circumradius, the distance from the center to a vertex. A `:pointy-hex` [[grid]] of `size` s has hexagons of circumradius `s/√3`.
  - `center`: `[x y]` center, or pass `x`/`y` separately.

  Returns a sequence of 6 vertices, in order of increasing angle from the vertex at 30 degrees.

  Each vertex has the type of the center: a `Vec2` for `x`, `y` or a `Vec2` center, a plain Clojure vector for a `[x y]` vector center.

  See also [[flat-hex-corners]], [[corners]]."}
  pointy-hex-corners (partial hex-corners pointy-topped-sc))
(def ^{:doc "Returns the 6 vertices of a flat topped regular hexagon: `(flat-hex-corners radius center)` or `(flat-hex-corners radius x y)`.

  - `radius` (double): the circumradius, the distance from the center to a vertex. A `:flat-hex` [[grid]] of `size` s has hexagons of circumradius `s/√3`.
  - `center`: `[x y]` center, or pass `x`/`y` separately.

  Returns a sequence of 6 vertices, in order of increasing angle from the vertex at 0 degrees.

  Each vertex has the type of the center: a `Vec2` for `x`, `y` or a `Vec2` center, a plain Clojure vector for a `[x y]` vector center.

  See also [[pointy-hex-corners]], [[corners]]."}
  flat-hex-corners (partial hex-corners flat-topped-sc))

(defn- hex->mid [_ v] v)

(defn- hex-area
  "Area of a regular hexagon cell with circumradius `size` (the internal, already
  `/sqrt(3)`-scaled size stored for `:pointy-hex`/`:flat-hex`, see [[grid]]):
  `(3*sqrt(3)/2)*size^2`."
  ^double [^double size] (m/* 1.5 m/SQRT3 size size))

;; shifted square

(defn- shifted-square->pixel
  "Shifted square to anchor."
  [^double size ^long q ^long r]
  (v/vec2 (m/+ (m/* 0.5 r size) (m/* q size)) (m/* r size)))

(defn- pixel->shifted-square
  "2d coords to shifted square cell."
  ([^double size ^double x ^double y]
   (let [yy (m/floor (m// y size))]
     (v/vec2 (m/floor (m// (m/- x (m/* 0.5 yy size)) size)) yy))))

;; rhombus

(defn- rhombus->pixel
  "Shifted square to anchor."
  [^double size ^long q ^long r]
  (v/vec2 (m/+ (m/* 0.5 r size) (m/* q size)) (m/* r size m/SQRT3_2)))

(defn- pixel->rhombus
  "2d coords to rhombus cell."
  [^double size ^double x ^double y]
  (let [h (m/* size m/SQRT3_2)
        ys (m// y h)
        yy (m/floor ys)
        fy (m/- ys yy) ;; floor-based fractional part, exact at integer boundaries (as in pixel->triangle)
        hs (m/* 0.5 size)]
    (v/vec2 (m/floor (m// (m/+ (m/* fy hs)
                               (m/- x (m/* yy hs))) size))
            yy)))

(defn- rhombus-pixel->mid
  [^double size v]
  (let [hs (m/* m/SQRT3_4 size)
        qs (m/* 0.25 size)]
    (v/add v (Vec2. qs hs))))

(defn- rhombus-corners
  "Rhombus vertices."
  ([^double size ^double x ^double y]
   (let [hs (m/* 0.5 size)
         y+ (m/+ y (m/* m/SQRT3_2 size))]
     [(v/vec2 x y)
      (v/vec2 (m/+ x size) y)
      (v/vec2 (m/+ x hs) y+)
      (v/vec2 (m/- x hs) y+)]))
  ([size [x y]] (rhombus-corners size x y)))

(defn- rhombus-area
  "Area of a rhombus cell (side `size`, 60°/120° angles): `(sqrt(3)/2)*size^2`."
  ^double [^double size] (m/* m/SQRT3_2 size size))


;; triangle

(defn- triangle->pixel
  "Triangle cell to anchor."
  [^double size ^long q ^long r]
  (v/vec3 (rhombus->pixel size (m/>> q 1) r) (m/bit-and q 0x1)))

(defn- pixel->triangle
  "2d coords to triangle cell.

  Each up/down triangle pair (an even `q` and its odd `q+1` sibling) shares one anchor
  point in 2d space (see [[triangle->pixel]]); at that exact point this function
  deterministically resolves to the even (`down?` false) member, both for positive and
  negative coordinates. That ambiguity is structural (2 cells map to 1 anchor point,
  distinguished only by the out-of-band `down?` flag `coords->cell` never receives) and
  can't be removed by this function alone; what changed vs. the previous formula is that
  the resolution is now sign-symmetric (same convention for negative and positive
  coordinates), where it previously favored different cells depending on coordinate sign."
  [^double size ^double x ^double y]
  (let [h (m/* size m/SQRT3_2)
        ys (m// y h)
        yy (m/floor ys)
        fy (m/- ys yy) ;; floor-based fractional part; sign-symmetric and exact at integer boundaries
        hs (m/* 0.5 size)
        xs (m// (m/+ (m/* fy hs)
                     (m/- x (m/* yy hs))) size)
        xsf (m/floor xs)
        xx (m/* 2.0 xsf)
        fx (m/- xs xsf)]
    (if (m/< fy fx)
      (Vec2. (m/inc xx) yy)
      (Vec2. xx yy))))

(defn- triangle-corners
  "Triangle shape."
  ([^double size ^double x ^double y ^long down?]
   (let [y+ (m/+ y (m/* m/SQRT3_2 size))
         hsize (m/* 0.5 size)]
     (if (m/zero? down?)
       [(v/vec2 x y)
        (v/vec2 (m/+ x hsize) y+)
        (v/vec2 (m/- x hsize) y+)]
       [(v/vec2 x y)
        (v/vec2 (m/+ x size) y)
        (v/vec2 (m/+ x hsize) y+)])))
  ([size [x y down?]] (triangle-corners size x y down?)))

(defn- triangle-area
  "Area of an equilateral triangle cell (side `size`)."
  ^double [^double size] (m/* m/SQRT3_4 size size))

(defn- triangle-pixel->mid
  [^double size [^double x ^double y ^long down?]]
  (let [h (m/* m/SQRT3_2 size)]
    (if (m/zero? down?)
      (v/vec2 x (m/+ y (m/* m/TWO_THIRD h)))
      (v/vec2 (m/+ x (m// size 2.0)) (m/+ y (m/* m/THIRD h))))))

(defn- coords->triangle-anchor
  "2d coordinates to triangle anchor with cell information (even or odd)."
  ([g coords]
   (let [^Vec2 qr (prot/coords->cell g coords)]
     (prot/cell->anchor g qr)))
  ([g x y]
   (let [^Vec2 qr (prot/coords->cell g x y)]
     (prot/cell->anchor g qr))))

;;

(def ^:private grid-type-fns
  {:square {:from-cell square->pixel :to-cell pixel->square :to-mid square-pixel->mid :vertices square-corners :area m/sq}
   :pointy-hex {:from-cell pointy-hex->pixel :to-cell pixel->pointy-hex :to-mid hex->mid :vertices pointy-hex-corners :area hex-area}
   :flat-hex {:from-cell flat-hex->pixel :to-cell pixel->flat-hex :to-mid hex->mid :vertices flat-hex-corners :area hex-area}
   :shifted-square {:from-cell shifted-square->pixel :to-cell pixel->shifted-square :to-mid square-pixel->mid :vertices square-corners :area m/sq}
   :rhombus {:from-cell rhombus->pixel :to-cell pixel->rhombus :to-mid rhombus-pixel->mid :vertices rhombus-corners :area rhombus-area}
   :triangle {:from-cell triangle->pixel :to-cell pixel->triangle :to-mid triangle-pixel->mid :vertices triangle-corners :anchor coords->triangle-anchor :area triangle-area}})

(def cell-names
  "List of valid grid cell types accepted by [[grid]].

  Returns a vector of 6 keywords: `:square`, `:shifted-square`, `:triangle`, `:rhombus`, `:flat-hex`, `:pointy-hex`."
  [:square :shifted-square :triangle :rhombus :flat-hex :pointy-hex])

(def ^:private cell-names-set (set cell-names))

(def ^:private area->size-fns
  "Inverse of each type's area formula: `size` such that `(area (grid type size)) == area`."
  {:square (fn ^double [^double area] (m/sqrt area))
   :shifted-square (fn ^double [^double area] (m/sqrt area))
   :pointy-hex (fn ^double [^double area] (m/sqrt (m// (m/* 2.0 area) m/SQRT3)))
   :flat-hex (fn ^double [^double area] (m/sqrt (m// (m/* 2.0 area) m/SQRT3)))
   :rhombus (fn ^double [^double area] (m/sqrt (m// (m/* 2.0 area) m/SQRT3)))
   :triangle (fn ^double [^double area] (m/* 2.0 (m/sqrt (m// area m/SQRT3))))})

(defn area->size
  "Returns the `size` for which a `type` cell has the given `area`.

  Parameters:

  - `type` (keyword): one of [[cell-names]].
  - `area` (double): target cell area.

  Returns a `double`: the `size` to pass to [[grid]] so that `(area (grid type size))` equals the given `area` (inverse of [[area]]).

  Throws `ExceptionInfo` when `type` is not one of [[cell-names]].

  See also [[area]], [[grid]]."
  ^double [type ^double area]
  (when-not (cell-names-set type)
    (throw (ex-info (str "Unknown grid type: " type ". Valid types are: " cell-names)
                     {:type type :valid-types cell-names})))
  ((area->size-fns type) area))

(defn grid
  "Create a grid object for a given cell `type`, `size` and optional translating vector.

  Parameters:

  - `type` (keyword): one of [[cell-names]] (`:square`, `:shifted-square`, `:triangle`, `:rhombus`, `:flat-hex`, `:pointy-hex`).
  - `size` (double, optional, default `10.0`): distance between neighboring cell anchors (for `:square`/`:rhombus`/`:triangle` this equals the cell's own side length; `:shifted-square` keeps its own q-direction/side-length convention). For `:pointy-hex`/`:flat-hex` the value actually stored and used internally is the circumradius `size/√3` (so adjacent hex centers end up `size` apart, matching the other cell types), not `size` itself.
  - `sv` (2-element vector/sequence, e.g. `[sx sy]`, or a `Vec2`, optional, default `[0.0 0.0]`) or separate `svx`, `svy`: translation vector applied to every anchor/mid/corner coordinate.

  Returns an object satisfying [[fastmath.protocols/GridProto]] (and `Named`/`Object`; `str` gives the type and the `size` as passed, e.g. `\"pointy-hex, size=2.0\"`), usable with [[coords->cell]], [[cell->anchor]], [[coords->mid]], [[cell->mid]], [[corners]], [[coords->anchor]] and [[grid-type]].

  Throws `ExceptionInfo` when `type` is not one of [[cell-names]] or `size` is not a positive finite number.

  Defaults: `(grid type size)` translates by `[0.0 0.0]`; `(grid type)` also sets `size` to `10.0`; `(grid)` creates `(grid :square)`."
  ([type ^double size ^double svx ^double svy] (grid type size [svx svy]))
  ([type ^double size sv]
   (when-not (cell-names-set type)
     (throw (ex-info (str "Unknown grid type: " type ". Valid types are: " cell-names)
                     {:type type :valid-types cell-names})))
   (when-not (and (m/pos? size) (m/valid-double? size))
     (throw (ex-info (str "Grid size should be a positive finite number, got " size ".") {:size size})))
   (let [sv (v/vec2 sv)
         internal-size (if (or (= type :pointy-hex)
                               (= type :flat-hex)) (m// size m/SQRT3) size)
         fp (grid-type-fns type)]
     (grid-obj type fp internal-size size sv)))
  ([type ^double size] (grid type size [0.0 0.0]))
  ([type] (grid type 10.0))
  ([] (grid :square)))

