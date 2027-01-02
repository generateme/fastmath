(ns fastmath.dev.clay.charts
  "cljplot2 chart presets of the fastmath book. Chapters call only these presets. Each returns a plot value: a
  cljplot2 plot map with its image size, which Clay renders as an image (`kind/fn`) and [[arrange]] combines into one
  image with `cljplot2.core/arrange`. New chart kinds belong in cljplot2, presets and wrappers here.

  Sizes: 700x400 by default (square 500x500 for the plane), never above 1000x800; the size of a plot inside [[arrange]]
  is ignored (the arranged image has its own). Magnitudes are coloured by the light part of viridis (blue low, yellow
  high), signed values by blue - white - red. Data points are small translucent near-black dots, visible on both
  gradients and beside the line palette. Every drawn curve has a legend entry when the chart has a legend;
  marked lines, vertical and horizontal, have their label beside them instead.
  Labels are strings, `$...$` marks LaTeX (doubled backslashes in Clojure strings)."
  (:require [cljplot2.core :as plot]
            [cljplot2.chart :as chart]
            [cljplot2.data.field :as field]
            [clojure2d.color :as c]
            [fastmath.core :as m]
            [fastmath.complex :as cplx]
            [fastmath.fitdistr :as fitdistr]
            [fastmath.random :as r]
            [fastmath.signal.iir :as iir]
            [fastmath.solver :as solver]
            [fastmath.stats :as stats]
            [fastmath.stats.hypothesis.common :refer [canonical-sides]]
            [fastmath.transform :as t]
            [fastmath.transform.wavelets :as wv]
            [fastmath.vector :as v]
            [scicloj.kindly.v4.kind :as kind])
  (:import [fastmath.vector Vec2]
           [java.awt Color]
           [java.awt.image BufferedImage]
           [java.io File]
           [java.util Arrays]
           [javax.imageio IIOImage ImageIO ImageWriteParam ImageWriter]
           [uk.me.berndporr.iirj Cascade]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(def ^:private ^:const max-width 1000)
(def ^:private ^:const max-height 800)

(defn- plot-image
  "The image of a cljplot2 plot map. `:hint :highest` draws exact strokes: the default moves the vertices of lines to
  whole pixels, which makes smooth curves wavy."
  ^BufferedImage [plot width height]
  (plot/render-image plot {:width width :height height :hint :highest}))

(defn- render-plot-value
  [{:keys [plot width height]}]
  (plot-image plot width height))

(defn- render
  "The plot value of the plot map `plot` at `width` x `height`: `{:plot :width :height}` rendered by Clay when shown;
  a size above 1000x800 throws."
  [plot ^long width ^long height]
  (when (or (m/> width max-width) (m/> height max-height))
    (throw (ex-info (str "Book images are at most " max-width "x" max-height ", got " width "x" height)
                    {:width width :height height})))
  (kind/fn {:kindly/f render-plot-value :plot plot :width width :height height}))

(defn- labels
  "The `:labels` of a plot from the options; a chart without `:title` is reported on `*err*` (every book chart has one)."
  [{:keys [title x y]}]
  (when-not title
    (binding [*out* *err*]
      (println "Book chart without :title" (str (ns-name *ns*)))))
  (cond-> {}
    title (assoc :title title)
    x (assoc :x x)
    y (assoc :y y)))

(def ^:private point-colour [25 25 25 170])

(def ^:private ^:const charts-point-size 5)

(def ^:private magnitude-gradient
  "Colour range of magnitudes (fields, surfaces): the light part of viridis (from 0.3), blue low, yellow high, so dark
  dots stay visible."
  (let [viridis (c/gradient :mpl/viridis)]
    (fn [^double t] (viridis (m/+ 0.3 (m/* 0.7 t))))))

(def ^:private signed-gradient
  "Colour range of signed values with `:midpoint` 0: blue - white - red."
  [[33 102 172] [247 247 247] [178 24 43]])

(defn- colour-scale
  "The colour scale of a field: viridis, or blue - white - red centred at 0 when `diverging?`; fixed to `colour-domain`
  and titled `value` when given."
  [colour-domain diverging? value]
  (cond-> (if diverging? {:range signed-gradient :midpoint 0.0} {:range magnitude-gradient})
    colour-domain (assoc :domain colour-domain)
    value (assoc :title value)))

(def ^:private point-outline
  "The outline of the dots of field charts: white, so dots stay visible in the dark minima."
  {:stroke-color [255 255 255 230] :stroke-width 1.2})

(defn- points-chart
  "Scatter of `[x y]` pairs: small translucent near-black dots; `size` and `alpha` (0-255) override the default 5 and
  170, e.g. smaller and fainter dots for thousands of samples; `outline?` adds the white outline of field charts."
  ([points] (points-chart points nil nil))
  ([points size alpha] (points-chart points size alpha false))
  ([points size alpha outline?]
   (chart/scatter (cond-> {:data (map (fn [[x y]] {:x x :y y}) points) :mapping {:x :x :y :y} :size (or size charts-point-size)
                           :color (if alpha (assoc point-colour 3 alpha) point-colour)}
                    outline? (merge point-outline)))))

(defn- rug-chart
  "Short near-black ticks at the values `xs` along the bottom of the panel (a sample under a curve)."
  [xs]
  (chart/rug {:data (map (fn [x] {:x x}) xs) :mapping {:x :x} :color [25 25 25] :line-width 1}))

(defn- y-scales
  "Position scales of the options `:x-domain`, `:y-domain`, `:log-x?` and `:log-y?` (logarithmic axes), nil when none
  is given."
  [{:keys [x-domain y-domain log-x? log-y?]}]
  (let [axis (fn [domain log?] (cond-> {}
                                 domain (assoc :domain domain)
                                 log? (assoc :kind :log :formatter :power)))]
    (not-empty (cond-> {}
                 (or y-domain log-y?) (assoc :y (axis y-domain log-y?))
                 (or x-domain log-x?) (assoc :x (axis x-domain log-x?))))))

(def ^:private emphasis-colour "Observed statistics, p-values, distances and marked values." [214 39 40])

(def ^:private label-background
  "Label boxes on the charts: translucent white, so the points and the grid stay visible beneath."
  [255 255 255 190])

(defn- point-labels
  "The labels of `[x y label]` points beside them, points without a label skipped; `nil` without labels. `overlapping` as in
  `cljplot2.chart/text`."
  [points overlapping]
  (when-let [rows (seq (for [[x y label] points :when label] {:x x :y y :label (str label)}))]
    (chart/text {:data rows :mapping {:x :x :y :y :label :label}
                 :anchor [:left :middle] :offset [6 0] :background label-background :inset 2
                 :overlapping-labels overlapping})))

(defn- labelled-line
  "A dashed vertical line of `colour` at `x` with `text` on its `side` (`:left` or `:right`), at `height`, a fraction of
  the panel."
  [x text colour side height]
  (let [right? (= side :right)]
    [(chart/rule {:x x :color colour :dash [6 4] :line-width 1.5})
     (chart/text {:x x :y [:panel height] :text text :color colour :background label-background :inset 2
                  :anchor [(if right? :left :right) :middle] :offset [(if right? 6 -6) 0]})]))

(defn- roomier-side
  "The side of `x` with room for a label in the x `domain`: the right one, unless `x` lies past the fraction `limit`."
  [^double x [^double lo ^double hi] ^double limit]
  (if (m/< (m/- x lo) (m/* limit (m/- hi lo))) :right :left))

(def ^:private marker-colours
  "Colours of the marked values, readable as text on the bars of a histogram."
  [emphasis-colour [0 100 60] [110 40 140] [40 40 40]])

(defn- marker-lines
  "Labelled lines of the `[label x]` pairs `markers`: labels of the lower half on the left, of the upper half on the right,
  where the `domain` has room, each in its own row and colour, since the lines may lie close to each other."
  [markers [^double lo ^double hi :as domain]]
  (let [n (count markers)]
    (mapcat (fn [^long i [label ^double x] colour]
              (labelled-line x label colour
                             (if (and (m/< (m/* 2 i) (m/dec n)) (m/> (m/- x lo) (m/* 0.2 (m/- hi lo)))) :left (roomier-side x domain 0.85))
                             (m/- 0.95 (m/* 0.07 (double i)))))
            (range) (sort-by second markers) (cycle marker-colours))))

(defn- level-lines
  "Dashed horizontal lines of the `levels`, `[label y]` or `[label y corner]`, each with its label at an end of the line:
  `corner` - `:top-right` (default), `:top-left`, `:bottom-right` or `:bottom-left`."
  [levels]
  (mapcat (fn [[label y corner] colour]
            (let [[above? right?] (case (or corner :top-right)
                                    :top-right [true true] :top-left [true false] :bottom-right [false true] :bottom-left [false false])]
              [(chart/rule {:y (double y) :color colour :dash [6 4] :line-width 1.5})
               (chart/text {:x [:panel (if right? 0.99 0.01)] :y (double y) :text label :color colour :background label-background :inset 2
                            :anchor [(if right? :right :left) (if above? :bottom :top)] :offset [0 (if above? -4 4)]})]))
          levels (cycle marker-colours)))

(defn functions
  "Curves of functions of one double sampled over `:domain`.

  `fs` - a function, or a sequence of `[label f]` pairs (a legend shows the labels of two or more curves). Options: `:domain` `[lo hi]`
  (required), `:points` (`[x y]` or `[x y label]` drawn as dots, e.g. the nodes), `:rug` (numbers drawn as ticks along the x axis,
  e.g. the sample under a density), `:y-domain` `[lo hi]` (clips the curves),
  `:residuals` (a function: grey segments from each of `:points` to its value), `:levels` (`[label y]` or `[label y corner]`, dashed
  horizontal lines with their labels beside them, not in the legend), `:log-y?`, `:log-x?` (logarithmic axes; a logarithmic x needs a positive `:domain`),
  `:title`, `:x`, `:y` (axis labels), `:width` (700), `:height` (400)."
  ([fs] (functions fs {}))
  ([fs {:keys [domain points rug residuals levels width height] :or {width 700 height 400} :as options}]
   (let [fs (if (sequential? fs) (vec fs) fs)
         labelled? (and (vector? fs) (vector? (first fs)))
         single? (and labelled? (== 1 (count fs)))
         scales (y-scales options)]
     (render (cond-> {:charts (cond-> [(chart/function (cond-> {:f fs :domain domain}
                                                         labelled? (assoc :mapping {:color :function})))]
                                residuals (conj (chart/segment {:data (map (fn [[x y]] {:x x :y y :xend x :yend (residuals x)})
                                                                           points)
                                                                :mapping {:x :x :y :y :xend :xend :yend :yend}
                                                                :color [150 150 150]}))
                                (seq levels) (into (level-lines levels))
                                (seq points) (conj (points-chart points))
                                (some (fn [[_ _ label]] label) points) (conj (point-labels points :repel))
                                (seq rug) (conj (rug-chart rug)))
                      :labels (cond-> (labels options) labelled? (assoc :color ""))}
               single? (assoc :legend false)
               scales (assoc :scales scales))
             width height))))

(defn cobweb
  "The cobweb diagram of the iteration `x(k+1) = g(x(k))`: the curve of `g` (labelled `:label`, default \"g(x)\") and
  the line `y = x` over `:domain`, and the staircase from `x0` (vertical to the curve, horizontal to the line) for
  `:steps` iterations (default 10) in near-black. A fixed point is a crossing of the curve and the line. Options:
  `:y-domain` (clips the drawing, e.g. for a diverging iteration), `:title`, `:x`, `:y`, `:width` (500), `:height` (500)."
  [g x0 {:keys [domain steps label width height] :or {steps 10 label "g(x)" width 500 height 500} :as options}]
  (let [iterates (take (inc (long steps)) (iterate (fn [x] (double (g x))) (double x0)))
        stairs (cons {:x (first iterates) :y (first iterates)}
                     (mapcat (fn [[x y]] [{:x x :y y} {:x y :y y}]) (partition 2 1 iterates)))
        scales (y-scales options)]
    (render (cond-> {:charts [(chart/function {:f [[label g] ["y = x" identity]] :domain domain
                                               :mapping {:color :function}})
                              (chart/line {:data stairs :order :data :mapping {:x :x :y :y} :color point-colour
                                           :line-width 1.5})
                              (points-chart [[(first iterates) (first iterates)]])]
                     :labels (assoc (labels options) :color "")}
              scales (assoc :scales scales))
            width height)))

(defn family
  "Labelled functions of a family indexed by an integer, for [[functions]]: `[(format label-format i) (fn [x] (f i x))]`
  for each `i` of `indices`, e.g. `(family \"$T_%d$\" poly/eval-chebyshev-T (range 6))`."
  [label-format f indices]
  (mapv (fn [i] [(format label-format i) (fn [x] (f i x))]) indices))

(def ^:private path-line-colour [25 25 25 110])

(def ^:private path-marker-colour [25 25 25 140])

(defn- path-charts
  "Lines through the rows `{:x :y :path}` in data order with markers, translucent near-black (long paths stay
  readable), told apart by the dash and the marker shape of `:path` (a field owns the colour scale, so the paths can't
  be coloured by label); the rows may carry `:method` for facets."
  [path-rows]
  (let [facet? (contains? (first path-rows) :method)]
    [(chart/line {:data path-rows :order :data :color path-line-colour :line-width 1.2
                  :mapping (cond-> {:x :x :y :y :dash :path :group :path} facet? (assoc :facet :method))})
     (chart/scatter {:data path-rows :color path-marker-colour :size 6
                     :mapping (cond-> {:x :x :y :y :shape :path} facet? (assoc :facet :method))})]))

(defn- grid-rows
  [{:keys [xs ys vss]}]
  (for [[x vs] (map vector xs vss) [y v] (map vector ys vs)] {:x x :y y :value v}))

(defn- clamp-to
  "The value `v` clamped to `[lo hi]` (cljplot2 doesn't draw values outside the colour domain); `v` itself without a
  domain or for a non-finite value."
  [colour-domain v]
  (if (and colour-domain (number? v) (m/valid-double? (double v)))
    (let [[lo hi] colour-domain
          margin (m/* 1.0e-6 (m/- (double hi) (double lo)))]
      ;; inside the ends: a value exactly at an end of the colour domain is drawn with speckles by cljplot2
      (m/constrain (double v) (m/+ (double lo) margin) (m/- (double hi) margin)))
    v))

(defn field
  "A scalar field over a rectangle coloured by value with a colour bar, antialiased. `source` - a function of a point
  `[x y]` sampled over `:domain` `{:x [lo hi] :y [lo hi]}` (required then), or a grid `{:xs :ys :vss}` (`(get-in vss
  [i j])` - the value at `(xs[i], ys[j])`, drawn bilinear between the nodes). Options: `:points` (`[x y]` pairs drawn
  as dots with a white outline, e.g. the nodes; `:point-size` and `:point-alpha` (0-255) change the dots, e.g. for many samples), `:paths` (`[label points]` pairs: each sequence of `[x y]` drawn in order as a translucent near-black
  line with markers, told apart by dash and marker shape, e.g. the iterates of methods), `:colour-domain` `[lo hi]` (fixes the colour scale, e.g. to compare maps; values outside are drawn at its ends), `:diverging?`
  (blue - white - red with white at 0, for signed errors; default viridis), `:title`, `:x`, `:y`, `:value` (the colour bar title),
  `:iso?` (equal axis scales, default true), `:width` (500), `:height` (500)."
  [source {:keys [domain points point-size point-alpha paths colour-domain diverging? value iso? width height]
           :or {iso? true width 500 height 500} :as options}]
  (let [path-rows (for [[label path] paths [x y] path] {:x x :y y :path label})
        chart (if (map? source)
                (chart/field {:data (map #(update % :value (partial clamp-to colour-domain)) (grid-rows source))
                              :mapping {:x :x :y :y :value :value} :antialias true})
                (chart/field {:f (fn [^Vec2 p] (clamp-to colour-domain (source [(.x p) (.y p)]))) :domain domain :antialias true}))
        colour (colour-scale colour-domain diverging? value)]
    (render (cond-> {:charts (cond-> [chart]
                               (seq path-rows) (into (path-charts path-rows))
                               (seq points) (conj (points-chart points point-size point-alpha true)))
                     :labels (cond-> (labels options) (seq path-rows) (assoc :dash "" :shape ""))
                     :scales {:color colour}}
              iso? (assoc :aspect :iso))
            width height)))

(defn surface
  "A function `f` of a point `[x y]` as a shaded 3D surface over `:domain` `{:x [lo hi] :y [lo hi]}` (required),
  coloured by height (viridis). Options: `:z-domain` `[lo hi]` (clips the surface, e.g. near a singularity), `:n` (grid points
  per axis, default 40), `:view` (cljplot2 view, default azimuth -40, elevation 30), `:title`, `:x`, `:y`, `:z` (axis
  titles), `:width` (600), `:height` (500)."
  [f {:keys [domain z-domain n view z width height] :or {n 40 width 600 height 500} :as options}]
  (render {:charts [(chart/surface {:f (fn [[x y]] (f [x y])) :n n
                                    :domain (cond-> domain z-domain (assoc :z z-domain))
                                    :view (or view {:azimuth -40 :elevation 30})})]
           :scales {:color {:range magnitude-gradient}}
           :labels (cond-> (labels options) z (assoc :z z))}
          width height))

(defn bubbles
  "Points `[x y value]` as dots sized by the value (a bubble plot of spatial data). Options: `:value` (the legend
  title), `:title`, `:x`, `:y`, `:iso?` (equal axis scales, default true), `:width` (500), `:height` (500)."
  [points {:keys [value iso? width height] :or {iso? true width 500 height 500} :as options}]
  (render (cond-> {:charts [(chart/scatter {:data (map (fn [[x y v]] {:x x :y y :value v}) points)
                                            :mapping {:x :x :y :y :size :value} :color point-colour})]
                   :labels (cond-> (labels options) value (assoc :size value))}
            iso? (assoc :aspect :iso))
          width height))

(defn labelled-scatter
  "Points `[x y]` or `[x y label]` as near-black dots; the labels (non-nil) are written beside their points in
  translucent white boxes, moved apart where they overlap (`:overlapping :repel`, default) or left out
  (`:overlapping :drop`, earlier points first). Without `:x-domain` the x axis extends 15% past the largest x, room for
  the labels of the rightmost points. Options: `:log-x?`, `:log-y?`, `:x-domain`, `:y-domain`, `:title`, `:x`, `:y`,
  `:width` (700), `:height` (450)."
  [points {:keys [width height overlapping x-domain] :or {width 700 height 450 overlapping :repel} :as options}]
  (let [text (point-labels points overlapping)
        xs (map (comp double first) points)
        x-domain (or x-domain
                     (when text
                       (let [lo (double (reduce m/min xs)) hi (double (reduce m/max xs))]
                         [lo (m/+ hi (m/* 0.15 (m/- hi lo)))])))
        scales (y-scales (assoc options :x-domain x-domain))]
    (render (cond-> {:charts (cond-> [(points-chart points)]
                               text (conj text))
                     :labels (labels options)}
              scales (assoc :scales scales))
            width height)))

;; feasible regions of two variables

(defn- clip-half-plane
  "The polygon `vertices` (`[x y]` in order) clipped to the half-plane `a x + b y <= c` (Sutherland-Hodgman)."
  [vertices [a b c]]
  (let [a (double a) b (double b) c (double c)]
    (vec (mapcat (fn [[^double px ^double py] [^double qx ^double qy]]
                   (let [sp (m/- (m/+ (m/* a px) (m/* b py)) c)
                         sq (m/- (m/+ (m/* a qx) (m/* b qy)) c)
                         t (m// sp (m/- sp sq))
                         cross [(m/+ px (m/* t (m/- qx px))) (m/+ py (m/* t (m/- qy py)))]
                         q [qx qy]]
                     (cond
                       (and (m/<= sp 0.0) (m/<= sq 0.0)) [q]
                       (m/<= sp 0.0) [cross]
                       (m/<= sq 0.0) [cross q]
                       :else [])))
                 vertices (concat (rest vertices) [(first vertices)])))))

(defn- line-in-rectangle
  "The segment of the line `a x + b y = c` inside the rectangle `{:x [lo hi] :y [lo hi]}`, `nil` when it misses it."
  [[a b c] {[x0 x1] :x [y0 y1] :y}]
  (let [a (double a) b (double b) c (double c)
        x0 (double x0) x1 (double x1) y0 (double y0) y1 (double y1)
        eps (m/* 1.0e-9 (m/+ (m/- x1 x0) (m/- y1 y0)))
        inside? (fn [[x y]] (and (m/<= (m/- x0 eps) (double x) (m/+ x1 eps)) (m/<= (m/- y0 eps) (double y) (m/+ y1 eps))))
        candidates (concat (when-not (m/zero? b) (for [^double x [x0 x1]] [x (m// (m/- c (m/* a x)) b)]))
                           (when-not (m/zero? a) (for [^double y [y0 y1]] [(m// (m/- c (m/* b y)) a) y])))
        hits (sort (distinct (filter inside? candidates)))]
    (when (m/>= (count hits) 2)
      [(first hits) (last hits)])))

(defn feasible-region
  "The feasible region of a linear program in two variables over the rectangle `:domain` `{:x [lo hi] :y [lo hi]}`
  (required): the intersection of the half-planes shaded, the boundary line of each constraint coloured by its label.
  `constraints` - `[label [a b c]]` pairs, the half-plane `a x + b y <= c` (write `>=` as `<=` with the signs changed,
  an equality as two half-planes with one label). Options: `:objective` `[a b]` with `:levels` (values `v`: dashed grey
  lines `a x + b y = v`, e.g. through the optimum), `:points` (`[x y]` pairs drawn as dots, e.g. the optimum or the
  vertices), `:title`, `:x`, `:y`, `:width` (550), `:height` (default: fitted to the aspect of the domain, at most 800)."
  [constraints {:keys [domain objective levels points width height] :or {width 550} :as options}]
  (let [{[x0 x1] :x [y0 y1] :y} domain
        rectangle [[x0 y0] [x1 y0] [x1 y1] [x0 y1]]
        region (reduce clip-half-plane rectangle (map second constraints))
        boundary (for [[label h] constraints :let [[[xa ya] [xb yb]] (line-in-rectangle h domain)] :when xa]
                   {:x xa :y ya :xend xb :yend yb :constraint label})
        level-rows (when objective
                     (for [v levels :let [[a b] objective [[xa ya] [xb yb]] (line-in-rectangle [a b v] domain)] :when xa]
                       {:x xa :y ya :xend xb :yend yb}))]
    (render {:charts (cond-> []
                       (m/>= (count region) 3) (conj (chart/polygon {:data (map (fn [[x y]] {:x x :y y}) region)
                                                                     :mapping {:x :x :y :y} :color [120 160 200] :alpha 0.35}))
                       (seq level-rows) (conj (chart/segment {:data level-rows :mapping {:x :x :y :y :xend :xend :yend :yend}
                                                              :color [120 120 120] :dash [5 4]}))
                       (seq boundary) (conj (chart/segment {:data boundary :line-width 2
                                                            :mapping {:x :x :y :y :xend :xend :yend :yend :color :constraint}}))
                       (seq points) (conj (points-chart points 9 230)))
             :scales {:x {:domain [x0 x1]} :y {:domain [y0 y1]} :color {:domain (vec (distinct (map first constraints)))}}
             :aspect :iso
             :labels (assoc (labels options) :color "")}
            width
            (long (or height (m/min 800.0 (m/+ 110.0 (m/* (m/- (double width) 170.0)
                                                         (m// (m/- (double y1) (double y0)) (m/- (double x1) (double x0)))))))))))

(defn domain-colouring
  "The domain colouring of a complex function `f` (`Vec2` -> `Vec2`) over `:domain` `{:x [lo hi] :y [lo hi]}`:
  hue - the argument, brightness - the magnitude, antialiased. Options: `:points` (complex numbers drawn as dots, e.g. roots),
  `:title`, `:width` (500), `:height` (500); other options go to `cljplot2.data.field/domain-color`."
  [f {:keys [domain points width height] :or {width 500 height 500} :as options}]
  (let [colour-options (select-keys options [:wrap :gamma :colorspace])
        rows (map (fn [z] (let [^Vec2 z (cplx/ensure-complex z)] {:x (.x z) :y (.y z)})) points)]
    (render {:charts (cond-> [(chart/field {:pixel-color (field/domain-color f colour-options) :domain domain
                                               :antialias true})]
                       (seq points) (conj (chart/scatter {:data rows :mapping {:x :x :y :y}
                                                          :size 9 :color [255 255 255 230]})))
             :aspect :iso
             :labels (merge {:x "$\\mathrm{Re}\\,z$" :y "$\\mathrm{Im}\\,z$"} (labels options))}
            width height)))

(defn- log-domain
  "The decades `[10^a 10^b]` around the errors `es` on a log axis: from the 2nd percentile of the positive errors (or
  1e-17) to the largest one."
  [es]
  (let [above (sort (filter #(m/pos? (double %)) es))
        lo (if (seq above) (double (nth above (long (m/* 0.02 (count above))))) 1.0e-17)
        hi (m/max lo (double (reduce max 0.0 es)))]
    [(m/pow 10.0 (m/floor (m/log10 lo))) (m/pow 10.0 (m/ceil (m/log10 (m/* 1.0000001 hi))))]))

(defn error-chart
  "Errors of functions against reference functions over `:domain`. `triples` - `[label f g]`, the error of `f`
  against the reference `g`: `|f - g|` (default), or `|f - g| / |g|` with `:relative? true`. On the logarithmic axis
  (`:log-y?` default true) errors are floored at 1e-17 and the `:y-domain` spans the decades of the sampled errors
  (default), so exact values leave the panel at its lower edge. Other options as [[functions]] (`:log-x?` included); `:y` defaults to the kind of error."
  [triples {:keys [domain relative? log-y?] :or {relative? false log-y? true} :as options}]
  (let [error-fn (fn [f g] (fn ^double [^double x]
                             (let [gx (double (g x))
                                   e (m/abs (m/- (double (f x)) gx))]
                               (if relative? (m// e (m/abs gx)) e))))
        errors (mapv (fn [[label f g]] [label (error-fn f g)]) triples)
        a (double (first domain))
        b (double (second domain))
        y-domain (or (:y-domain options)
                     (when log-y?
                       (log-domain (for [[_ e] errors i (range 501)] (e (m/+ a (m/* (m/- b a) (m// (double i) 500.0))))))))
        floor (if log-y? 1.0e-17 ##-Inf)]
    (functions (mapv (fn [[label e]] [label (fn ^double [^double x] (m/max floor (double (e x))))]) errors)
               (merge {:y (if relative? "relative error" "absolute error")}
                      options
                      (when y-domain {:y-domain y-domain})
                      {:log-y? log-y?}))))

(defn band
  "Curves with uncertainty bands sampled over `:domain`. `bands` - `[label f interval]` triples: `f` - the curve, `interval`
  - a function of `x` returning `[lo hi]` (e.g. mean plus or minus two standard deviations). Options: `:points`
  (`[x y]` pairs drawn as dots), `:truth` (a function drawn as the curve \"truth\" of the legend; one band without a
  truth has no legend), `:point-size`, `:point-alpha` (0-255, of the `:points`, e.g. larger for a few points), `:n` (samples, 200), `:y-domain`, `:title`,
  `:x`, `:y`, `:width` (700), `:height` (400)."
  [bands {:keys [domain points truth n width height point-size point-alpha] :or {n 200 width 700 height 400} :as options}]
  (let [lo (double (first domain))
        hi (double (second domain))
        xs (map (fn [^long i] (m/+ lo (m/* (m/- hi lo) (m// (double i) (double (m/dec (long n))))))) (range n))
        rows (for [[label f interval] bands x xs :let [[a b] (interval x)]]
               {:x x :y (f x) :ymin a :ymax b :band label})
        scales (y-scales options)
        truth-rows (when truth (for [x xs] {:x x :y (truth x) :band "truth"}))]
    (render (cond-> {:charts (cond-> [(chart/ribbon {:data rows :mapping {:x :x :ymin :ymin :ymax :ymax :color :band}
                                                     :alpha 0.25})
                                      (chart/line {:data (concat rows truth-rows) :mapping {:x :x :y :y :color :band}
                                                   :line-width 2})]
                               (seq points) (conj (points-chart points point-size point-alpha)))
                     :labels (assoc (labels options) :color "")}
              (and (== 1 (count bands)) (not truth)) (assoc :legend false)
              scales (assoc :scales scales))
            width height)))

(declare samples)

(defn area
  "Curves with the region of an integral shaded. `fs` - a function or `[label f]` pairs sampled over `:domain`; the
  region lies over `:interval` `[a b]` (default: the domain) between the first two curves, or between the only curve
  and 0; with `:region` (a function, e.g. the lower of two densities) between it and 0. Options: `:shade` (the legend entry of the region, default \"integral\"), `:points` (`[x y]` pairs drawn as
  dots, e.g. the crossings), `:rug` (numbers drawn as ticks along the x axis), `:n` (samples, 200), `:y-domain`, `:title`, `:x`, `:y`, `:width` (700), `:height` (400)."
  [fs {:keys [domain interval region shade points rug n width height] :or {shade "integral" n 200 width 700 height 400} :as options}]
  (let [curves (if (fn? fs) [["f" fs]] fs)
        [[_ f1] [_ f2]] (if region [[shade region]] curves)
        lower-curve (or f2 (constantly 0.0))
        [a b] (or interval domain)
        line-rows (for [[label f] curves x (samples domain n)] {:x x :y (f x) :curve label})
        shade-rows (for [x (samples [a b] n)
                         :let [y1 (double (f1 x)) y2 (double (lower-curve x))]]
                     {:x x :ymin (m/min y1 y2) :ymax (m/max y1 y2) :curve shade})
        scales (y-scales options)]
    (render (cond-> {:charts (cond-> [(chart/ribbon {:data shade-rows :mapping {:x :x :ymin :ymin :ymax :ymax :color :curve}
                                                     :alpha 0.35})
                                      (chart/line {:data line-rows :mapping {:x :x :y :y :color :curve} :line-width 2})]
                               (seq points) (conj (points-chart points))
                               (seq rug) (conj (rug-chart rug)))
                     :labels (assoc (labels options) :color "")}
              true (assoc-in [:scales :color :domain] (conj (mapv first curves) shade))
              scales (update :scales merge scales))
            width height)))

(defn variogram
  "Empirical semivariograms as points (`:h` against `:gamma`, see `fastmath.kernel.variogram/empirical`) with fitted
  models as curves. `empiricals` - one empirical variogram or a vector of `[label empirical]` pairs. Options: `:models`
  (`[label f]` pairs of semivariogram functions of the lag), `:domain` (lags of the curves, default from 0 to the
  largest lag; the y axis starts at 0), `:title`, `:x` (default \"lag $h$\"), `:y` (default \"$\\gamma(h)$\"), `:width` (700), `:height` (400)."
  [empiricals {:keys [models domain width height] :or {width 700 height 400} :as options}]
  (let [labelled? (vector? (first empiricals))
        pairs (if labelled? empiricals [["empirical" empiricals]])
        rows (for [[label emp] pairs {:keys [h gamma]} emp] {:h h :gamma gamma :estimate label})
        hmax (reduce max 0.0 (map :h rows))
        gmax (double (reduce max 0.0 (map :gamma rows)))]
    (render {:charts (cond-> [(chart/scatter (cond-> {:data rows :mapping {:x :h :y :gamma} :size charts-point-size}
                                               labelled? (assoc-in [:mapping :color] :estimate)
                                               (not labelled?) (assoc :color point-colour)))]
                       (seq models) (conj (chart/function {:f models :domain (or domain [0.0 hmax])
                                                           :mapping {:color :function}})))
             :scales {:y {:domain [0.0 (m/* 1.05 gmax)]}}
             :labels (merge (cond-> {:x "lag $h$" :y "$\\gamma(h)$"} (or labelled? (seq models)) (assoc :color ""))
                            (labels options))}
            width height)))

(defn curve
  "A parametric curve `f` of `t` (returning `[x y]`) over `:t` `[lo hi]`, with optional `:points` (`[x y]` pairs drawn
  as dots joined by a dashed polygon, e.g. control points). Options: `:samples` (number of samples of `t`, cljplot2
  default 500; more for long ranges of `t`), `:title`, `:x`, `:y`, `:iso?` (default true), `:width` (500), `:height` (500)."
  [f {:keys [t points samples iso? width height] :or {iso? true width 500 height 500} :as options}]
  (let [rows (map (fn [[x y]] {:x x :y y}) points)]
    (render (cond-> {:charts (cond-> [(chart/function (cond-> {:parametric f :t t :line-width 2.5}
                                                        samples (assoc :sample-step {:count samples})))]
                               (seq rows) (into [(chart/line {:data rows :mapping {:x :x :y :y} :order :data
                                                              :dash [4 4] :color [120 120 120]})
                                                 (chart/scatter {:data rows :mapping {:x :x :y :y} :size 9
                                                                 :color [120 120 120]})]))
                     :labels (labels options)}
              iso? (assoc :aspect :iso))
            width height)))

(defn arrange
  "Plot values of presets in one image, row by row (`cljplot2.core/arrange`, panels aligned). Options: `:columns`
  (default: all in one row), `:title`, `:width` (default 1000), `:height` (default 330 per row, at most 800)."
  [plot-values {:keys [columns title width height]}]
  (let [n (count plot-values)
        columns (long (or columns n))
        rows (m/long-quot (m/long-dec (m/long-add n columns)) columns)]
    (render (plot/arrange (mapv :plot plot-values) (cond-> {:columns columns} title (assoc :title title)))
            (long (or width 1000))
            (long (or height (m/long-min 800 (m/long-mult 330 rows)))))))

(defn- samples
  "`n` equally spaced points of `[lo hi]`."
  [[lo hi] ^long n]
  (let [lo (double lo) hi (double hi)]
    (map (fn [^long i] (m/+ lo (m/* (m/- hi lo) (m// (double i) (double (m/dec n)))))) (range n))))

(defn- facet-order
  [labels]
  {:facet {:domain (vec labels)}})

(defn- facet-rows
  "Rows of `:columns` facets: the number of facet rows."
  ^long [^long n ^long columns]
  (m/long-quot (m/long-dec (m/long-add n columns)) columns))

(defn panels
  "Facets with shared axes, one per entry of `facets`, titled by its label: `[label f]` (one curve, the method) or
  `[label [[curve-label f] ...]]` (several curves, e.g. random samples; curves of one label share its colour and
  legend entry), functions of one double sampled over `:domain`, or over the domain of the facet's label in
  `:domains` (a map label -> `[lo hi]`; each facet then has its own x and y axes, for unlike functions).
  `:facet-points` (a map label -> `[x y]` pairs) draws points in one facet only. `:truth` (a function) is drawn in every facet. The legend names the curves (\"method\" and \"truth\" for
  one curve per facet), there is none for a single curve or with `:legend? false`. Options: `:free-y?` (each facet
  its own y axis, for unlike functions), `:columns` (default 2),
  `:points` (`[x y]` pairs drawn in every facet), `:levels` (horizontal lines as in [[functions]], in every facet), `:residuals?` (grey segments from the points to the first curve of
  the facet), `:y-domain`, `:log-y?` (a logarithmic y axis, positive values), `:n` (samples, 300), `:legend?`, `:title`,
  `:x`, `:y`, `:width` (default 1000), `:height` (default: 260 per row, at most 800)."
  [facets {:keys [domain domains truth points facet-points levels residuals? free-y? columns n legend? width height]
           :or {columns 2 n 300 width 1000 legend? true} :as options}]
  (let [facet-labels (mapv first facets)
        columns (m/long-min (long columns) (count facets))
        curves-of (fn [f] (if (vector? f) f [["method" f]]))
        xs-of (fn [label] (samples (get domains label domain) n))
        curve-rows (for [[label f] facets
                         :let [xs (xs-of label)]
                         [i [curve g]] (map-indexed vector (cond-> (curves-of f) truth (conj ["truth" truth])))
                         x xs]
                     {:x x :y (g x) :curve curve :series i :method label})
        point-rows (for [label facet-labels [x y] (concat points (get facet-points label))] {:x x :y y :method label})
        residual-rows (when residuals?
                        (for [[label f] facets
                              :let [g (second (first (curves-of f)))]
                              [x y] points]
                          {:x x :y y :xend x :yend (g x) :method label}))
        curve-count (count (distinct (map :curve curve-rows)))]
    (render (cond-> {:charts (cond-> [(chart/line {:data curve-rows :order :data
                                                   :mapping {:x :x :y :y :color :curve :group :series :facet :method}})]
                               residuals? (conj (chart/segment {:data residual-rows :color [150 150 150]
                                                                :mapping {:x :x :y :y :xend :xend :yend :yend
                                                                          :facet :method}}))
                               (seq levels) (into (level-lines levels))
                               (seq point-rows) (conj (chart/scatter {:data point-rows :size charts-point-size :color point-colour
                                                                      :mapping {:x :x :y :y :facet :method}})))
                     :facets (cond-> {:columns columns}
                               domains (assoc :scales {:x :free :y :free})
                               (and free-y? (not domains)) (assoc :scales {:y :free}))
                     :scales (merge (facet-order facet-labels) (y-scales options))
                     :labels (merge {:color ""} (labels options))}
              (or (not legend?) (== 1 curve-count)) (assoc :legend false))
            (long width)
            (long (or height (m/long-min 800 (m/long-mult 260 (facet-rows (count facets) columns))))))))

(defn band-panels
  "Facets with shared axes, one per `[label f interval]` triple: the curve `f` with its band (`interval` - a function
  of `x` returning `[lo hi]`), sampled over `:domain`, titled by the label. `:truth` (a function) is drawn in every
  facet; the legend names the colours of the fit and of the truth. Options: `:columns` (default 2), `:points` (drawn
  in every facet), `:point-size`, `:point-alpha` (of the points), `:y-domain`, `:n` (samples, 200), `:title`, `:x`, `:y`,
  `:width` (default 1000), `:height` (default: 280 per row, at most 800)."
  [bands {:keys [domain truth points y-domain columns n width height point-size point-alpha]
          :or {columns 2 n 200 width 1000} :as options}]
  (let [facet-labels (mapv first bands)
        columns (m/long-min (long columns) (count bands))
        xs (samples domain n)
        band-rows (for [[label f interval] bands x xs :let [[a b] (interval x)]]
                    {:x x :y (f x) :ymin a :ymax b :curve "fit" :method label})
        truth-rows (when truth (for [label facet-labels x xs] {:x x :y (truth x) :curve "truth" :method label}))
        point-rows (for [label facet-labels [x y] points] {:x x :y y :method label})]
    (render (cond-> {:charts (cond-> [(chart/ribbon {:data band-rows :alpha 0.25
                                                     :mapping {:x :x :ymin :ymin :ymax :ymax :color :curve :facet :method}})
                                      (chart/line {:data (concat band-rows truth-rows) :line-width 2
                                                   :mapping {:x :x :y :y :color :curve :group :curve :facet :method}})]
                               (seq points) (conj (chart/scatter {:data point-rows :size (or point-size charts-point-size)
                                                                  :color (if point-alpha (assoc point-colour 3 point-alpha) point-colour)
                                                                  :mapping {:x :x :y :y :facet :method}})))
                     :facets {:columns columns}
                     :scales (cond-> (facet-order facet-labels) y-domain (assoc :y {:domain y-domain}))
                     :labels (merge {:color ""} (labels options))}
              (not truth) (assoc :legend false))
            (long width)
            (long (or height (m/long-min 800 (m/long-mult 280 (facet-rows (count bands) columns))))))))

(defn variogram-panels
  "Facets of empirical semivariograms, one per `[label empirical]` pair (see [[variogram]]), each with its own lag axis
  (free x) and a shared semivariance axis from 0. Options: `:columns` (default 3), `:x` (default \"lag $h$\"),
  `:y` (default \"$\\gamma(h)$\"), `:width` (default 1000), `:height` (default: 280 per row, at most 800)."
  [empiricals {:keys [columns width height] :or {columns 3 width 1000} :as options}]
  (let [facet-labels (mapv first empiricals)
        columns (m/long-min (long columns) (count empiricals))
        rows (for [[label emp] empiricals {:keys [h gamma]} emp] {:h h :gamma gamma :method label})
        gmax (double (reduce max 0.0 (map :gamma rows)))]
    (render {:charts [(chart/scatter {:data rows :size charts-point-size :color point-colour
                                      :mapping {:x :h :y :gamma :facet :method}})]
             :facets {:columns columns :scales {:x :free}}
             :scales (assoc (facet-order facet-labels) :y {:domain [0.0 (m/* 1.05 gmax)]})
             :labels (merge {:x "lag $h$" :y "$\\gamma(h)$"} (labels options))}
            (long width)
            (long (or height (m/long-min 800 (m/long-mult 280 (facet-rows (count empiricals) columns))))))))

(defn field-panels
  "One facet per `[label source]` pair, all over one rectangle with shared axes and one colour scale (e.g. error maps
  of several methods). `source` - a function of a point `[x y]` sampled on an `:n` x `:n` grid over `:domain`
  (`{:x [lo hi] :y [lo hi]}`), or a grid `{:xs :ys :vss}`. Options: `:columns` (default 3), `:n` (default 80),
  `:points` (drawn in every facet, white outlined dots), `:facet-points` (a map label -> `[x y]` pairs drawn in that facet only, e.g. the
  samples of each iteration), `:facet-paths` (a map label -> `[path-label points]` pairs drawn as the paths of
  [[field]] in that facet only, e.g. the evaluations of each method), `:point-size`, `:point-alpha` (0-255, of the points), `:colour-domain`, `:diverging?`,
  `:value`, `:x`, `:y`, `:width` (default 1000),
  `:height` (default: fitted to the aspect of the rectangle, at most 800)."
  [sources {:keys [domain columns n points facet-points facet-paths point-size point-alpha colour-domain diverging? value width height]
            :or {columns 3 n 80 width 1000} :as options}]
  (let [facet-labels (mapv first sources)
        columns (m/long-min (long columns) (count sources))
        grid-of (fn [source]
                  (if (map? source)
                    source
                    (let [gx (vec (samples (:x domain) n)) gy (vec (samples (:y domain) n))]
                      {:xs gx :ys gy :vss (mapv (fn [x] (mapv (fn [y] (source [x y])) gy)) gx)})))
        value-rows (for [[label source] sources
                         row (grid-rows (grid-of source))]
                     (-> row (update :value (partial clamp-to colour-domain)) (assoc :method label)))
        point-rows (concat (for [label facet-labels [x y] points] {:x x :y y :method label})
                           (for [[label pts] facet-points [x y] pts] {:x x :y y :method label}))
        path-rows (for [[label paths] facet-paths [path-label path] paths [x y] path]
                    {:x x :y y :path path-label :method label})
        colour (colour-scale colour-domain diverging? value)
        rows (facet-rows (count sources) columns)
        {gxs :xs gys :ys} (grid-of (second (first sources)))
        aspect (m// (m/- (double (apply max gys)) (double (apply min gys)))
                    (m/- (double (apply max gxs)) (double (apply min gxs))))
        ;; facets of equal axis scales: the panel width (the image less the colour bar, about 130 px) by the aspect, plus
        ;; the strip and the axes of a row (about 50 px) and the x axis (about 50 px)
        fitted-height (m/+ 50.0 (m/* rows (m/+ 50.0 (m/* aspect (m// (m/- (double width) 130.0) columns)))))]
    (render {:charts (cond-> [(chart/field {:data value-rows :antialias true :n (m/long-max 100 (long n))
                                            :mapping {:x :x :y :y :value :value :facet :method}})]
                       (seq path-rows) (into (path-charts path-rows))
                       (seq point-rows) (conj (chart/scatter (merge {:data point-rows :size (or point-size charts-point-size)
                                                                     :color (if point-alpha (assoc point-colour 3 point-alpha) point-colour)
                                                                     :mapping {:x :x :y :y :facet :method}}
                                                                    point-outline))))
             :facets {:columns columns}
             :aspect :iso
             :scales (assoc (facet-order facet-labels) :color colour)
             :labels (cond-> (labels options) (seq path-rows) (assoc :dash "" :shape ""))}
            (long width)
            (long (or height (m/min 800.0 fitted-height))))))

(defn- series-rows
  [series]
  (for [[label points] series [x y] points] {:x x :y y :series label}))

(defn- floored
  "Rows with `:y` raised to `floor` (a logarithmic axis can't show 0 or negative values)."
  [rows floor]
  (if floor (map (fn [row] (update row :y (fn [y] (m/max (double floor) (double y))))) rows) rows))

(defn series
  "Data series as lines with markers, one colour per series: `series` - `[label points]` pairs, `points` - `[x y]` in
  drawing order (e.g. the error against the number of evaluations of each method). One series has no legend. Options:
  `:log-x?`, `:log-y?` (logarithmic axes; with `:log-y?` values below `:floor`, default 1e-17, are drawn at it),
  `:x-domain`, `:y-domain`, `:markers?` (default true), `:title`, `:x`, `:y`, `:width` (700), `:height` (400)."
  [series {:keys [log-y? floor markers? width height] :or {markers? true width 700 height 400} :as options}]
  (let [rows (floored (series-rows series) (when log-y? (or floor 1.0e-17)))
        scales (y-scales options)]
    (render (cond-> {:charts (cond-> [(chart/line {:data rows :order :data :line-width 1.5
                                                   :mapping {:x :x :y :y :color :series :group :series}})]
                               markers? (conj (chart/scatter {:data rows :size 5 :mapping {:x :x :y :y :color :series}})))
                     :scales (merge {:color {:domain (vec (distinct (map first series)))}} scales)
                     :labels (assoc (labels options) :color "")}
              (== 1 (count series)) (assoc :legend false))
            width height)))

(defn series-panels
  "Facets with shared axes, one per `[facet-label series]` pair, `series` as in [[series]] (the same labels share a
  colour across facets). Options as [[series]] plus `:columns` (default 2), `:free-y?` (each facet its own y axis),
  `:width` (default 1000), `:height` (default: 260 per row, at most 800)."
  [facets {:keys [log-y? floor markers? columns free-y? width height]
           :or {markers? true columns 2 width 1000} :as options}]
  (let [facet-labels (mapv first facets)
        columns (m/long-min (long columns) (count facets))
        rows (floored (for [[facet series] facets row (series-rows series)] (assoc row :facet facet))
                      (when log-y? (or floor 1.0e-17)))
        series-labels (vec (distinct (map :series rows)))]
    (render (cond-> {:charts (cond-> [(chart/line {:data rows :order :data :line-width 1.5
                                                   :mapping {:x :x :y :y :color :series :group :series :facet :facet}})]
                               markers? (conj (chart/scatter {:data rows :size 5
                                                              :mapping {:x :x :y :y :color :series :facet :facet}})))
                     :facets (cond-> {:columns columns} free-y? (assoc :scales {:y :free}))
                     :scales (merge {:facet {:domain facet-labels} :color {:domain series-labels}} (y-scales options))
                     :labels (assoc (labels options) :color "")}
              (== 1 (count series-labels)) (assoc :legend false))
            (long width)
            (long (or height (m/long-min 800 (m/long-mult 260 (facet-rows (count facets) columns))))))))

(defn error-dots
  "A dot plot of the errors of methods on a logarithmic axis: one row per method, sorted from the smallest error of the
  first kind (top), one colour per error kind. `measures` - `[label {kind value}]` pairs
  (`fastmath.dev.clay.data/error-measures-1d`, `error-measures-2d`); kinds in the order of their first appearance
  (an entry may have only some kinds, e.g. one class per row); rows sorted by their first value; errors floored at
  1e-17. Options: `:title`, `:x` (default \"error (log scale)\"), `:width` (700), `:height` (default 40 per method
  plus 120, at most 800)."
  [measures {:keys [width height] :or {width 700} :as options}]
  (let [kinds (vec (distinct (mapcat (fn [[_ m]] (keys m)) measures)))
        sorted (sort-by (fn [[_ m]] (double (val (first m)))) measures)
        rows (for [[label m] sorted [k v] m] {:method label :kind k :error (m/max 1.0e-17 (double v))})]
    (render {:charts [(chart/scatter {:data rows :mapping {:x :error :y :method :color :kind} :size 9})]
             :scales {:x {:kind :log :formatter :power}
                      :y {:domain (vec (reverse (map first sorted)))}
                      :color {:domain kinds}}
             :labels (merge {:x "error (log scale)" :y "" :color ""} (labels options))}
            width
            (long (or height (m/long-min 800 (m/long-add 120 (m/long-mult 40 (count measures)))))))))

(defn error-panels
  "Facets of the absolute errors `|f - truth|` of the `[label f]` methods over `:domain`, one per method, on a shared
  logarithmic axis spanning the decades of the sampled errors (smaller errors, e.g. at the nodes, lie on the lower edge).
  `:nodes` - the `x` of the nodes, drawn as dots on the lower edge. Other options as [[panels]]; `:y` defaults to \"absolute error\"."
  [methods truth {:keys [nodes domain] :as options}]
  (let [errors (mapv (fn [[label f]] [label (fn [x] (m/max 1.0e-17 (m/abs (m/- (double (f x)) (double (truth x))))))])
                     methods)
        [lo :as y-domain] (or (:y-domain options)
                              (log-domain (for [[_ e] errors x (samples domain 301)] (e x))))]
    (panels (mapv (fn [[label e]] [label (fn [x] (m/max (double lo) (double (e x))))]) errors)
            (merge {:y "absolute error" :legend? false}
                   (dissoc options :nodes)
                   {:log-y? true :y-domain y-domain}
                   (when nodes {:points (map (fn [x] [x lo]) nodes)})))))

(defn value-bars
  "Horizontal bars of one value per label on a linear axis from 0 (negative values to the left), in the order of
  `values` from the top. `values` - `[label value]` pairs. Options: `:title`, `:x` (the value axis), `:y`, `:width`
  (700), `:height` (default 30 per bar plus 120, at most 800)."
  [values {:keys [width height] :or {width 700} :as options}]
  (let [labels-order (mapv first values)]
    (render {:charts [(chart/bar {:data (map (fn [[label v]] {:label label :value (double v)}) values)
                                  :mapping {:x :value :y :label}})]
             :scales {:y {:domain (vec (reverse labels-order))}}
             :labels (merge {:y ""} (labels options))}
            width
            (long (or height (m/long-min 800 (m/long-add 120 (m/long-mult 30 (count values)))))))))


;; ## Vector field gallery

(defn- jpeg-image
  "The plot map `plot` rendered at `width` x `height` and written as a JPEG of `quality` (0-1) to a temporary file, as
  an image value: Clay copies the file to the page's files."
  [plot width height quality]
  (let [width (long width)
        height (long height)
        img (plot-image plot width height)
        rgb (BufferedImage. width height BufferedImage/TYPE_INT_RGB)
        g (.createGraphics rgb)
        ^ImageWriter writer (.next (ImageIO/getImageWritersByFormatName "jpeg"))
        param (doto (.getDefaultWriteParam writer)
                (.setCompressionMode ImageWriteParam/MODE_EXPLICIT)
                (.setCompressionQuality (float quality)))
        file (doto (File/createTempFile "fastmath-book-" ".jpg") (.deleteOnExit))]
    (.setColor g Color/WHITE)
    (.fillRect g 0 0 width height)
    (.drawImage g img 0 0 nil)
    (.dispose g)
    (with-open [ios (ImageIO/createImageOutputStream file)]
      (.setOutput writer ios)
      (.write writer nil (IIOImage. rgb nil nil) param))
    (.dispose writer)
    (kind/image (str file))))

(defn- quantile-box
  "`[lo hi]` of the sorted array `vs`: the 2%-98% range widened by a quarter of its width on each side, within the
  0.5%-99.5% range (bounded shapes keep their extent, heavy tails are cut); widened to 1 when empty."
  [^doubles vs]
  (let [n (alength vs)
        q (fn [^long permille] (aget vs (m/long-min (m/long-dec n) (m/long-quot (m/long-mult n permille) 1000))))
        q02 (double (q 20)) q98 (double (q 980))
        margin (m/* 0.25 (m/- q98 q02))
        lo (m/max (double (q 5)) (m/- q02 margin))
        hi (m/min (double (q 995)) (m/+ q98 margin))]
    (if (m/< lo hi) [lo hi] [(m/- lo 0.5) (m/+ hi 0.5)])))

(defn- log-density
  "Log of 1 + the number of the finite `points` (`Vec2`) per cell of a `bins` x `bins` grid over their quantile box:
  `{:xs :ys :vss}` (cell centres), or nil without finite points."
  [points ^long bins]
  (let [finite (filterv (fn [^Vec2 p] (and (m/valid-double? (.x p)) (m/valid-double? (.y p)))) points)]
    (when (seq finite)
      (let [xs (double-array (map (fn [^Vec2 p] (.x p)) finite))
            ys (double-array (map (fn [^Vec2 p] (.y p)) finite))
            _ (Arrays/sort xs)
            _ (Arrays/sort ys)
            [^double x0 ^double x1] (quantile-box xs)
            [^double y0 ^double y1] (quantile-box ys)
            dx (m// (m/- x1 x0) bins)
            dy (m// (m/- y1 y0) bins)
            counts (make-array Long/TYPE bins bins)]
        (doseq [^Vec2 p finite
                :let [i (m/floor (m// (m/- (.x p) x0) dx))
                      j (m/floor (m// (m/- (.y p) y0) dy))]
                :when (and (m/<= 0.0 i) (m/< i bins) (m/<= 0.0 j) (m/< j bins))]
          (let [^longs row (aget ^objects counts (long i))]
            (aset row (long j) (m/long-inc (aget row (long j))))))
        {:xs (mapv (fn [^long i] (m/+ x0 (m/* dx (m/+ i 0.5)))) (range bins))
         :ys (mapv (fn [^long j] (m/+ y0 (m/* dy (m/+ j 0.5)))) (range bins))
         :vss (mapv (fn [^longs row] (mapv (fn [^long c] (m/log1p (double c))) row)) counts)}))))

(defn field-gallery
  "A gallery of vector fields drawn as log-density images in a table of `:columns` columns, one image per field,
  titled by its label, saved as JPEG. `panels` - `[title f]` pairs, `f` a function from `Vec2` to `Vec2`: `:samples` points drawn
  uniformly over the square `:domain` are pushed through `f`, and the log of 1 + the number of results per cell of a
  `:bins` x `:bins` grid is drawn (viridis, antialiased) over a quantile box of the results per axis (the 2%-98% range
  widened by a quarter of its width, within the 0.5%-99.5% range), so far outliers don't squeeze the image. The
  sample points come from a generator seeded with `:seed`; fields created with a seeded `:rng` give the same image
  every build. A field without finite results gets its title only. Images are `:size` pixels square, about twice their
  displayed size, with about one cell per pixel, so they stay sharp. Options: `:domain` `[lo hi]` (default `[-3 3]`),
  `:samples` (default 1000000), `:bins` (default 400), `:seed` (default 1), `:size` (default 600), `:quality` (JPEG,
  default 0.8), `:columns` (default 3)."
  [panels {:keys [domain samples bins seed size quality columns]
           :or {domain [-3 3] samples 1000000 bins 400 seed 1 size 600 quality 0.8 columns 3}}]
  (let [[lo hi] domain
        lo (double lo) hi (double hi)
        size (long size)
        quality (double quality)
        panel (fn [[title f]]
                (let [rng (r/rng :mersenne seed)
                      points (vec (repeatedly samples #(f (Vec2. (r/drandom rng lo hi) (r/drandom rng lo hi)))))
                      density (log-density points bins)]
                  (if density
                    (jpeg-image {:charts [(chart/field {:data (grid-rows density) :antialias true :n bins
                                                        :mapping {:x :x :y :y :value :value}})]
                                 :scales {:color {:range magnitude-gradient}}
                                 :legend false
                                 :theme {:text {:title {:size 22} :tick-label {:size 15}}}
                                 :labels {:title title :x "" :y ""}}
                                size size quality)
                    (str title ": no finite values"))))]
    (kind/hiccup
     (into [:table {:style "width:100%;table-layout:fixed"}]
           (for [row (partition-all columns panels)]
             (into [:tr] (for [p row] [:td {:style "padding:2px"} (panel p)])))))))

;; ## Signals and transforms

(defn- magnitude
  "`|v|` of a number or a complex number (`Vec2`)."
  ^double [v]
  (if (instance? Vec2 v) (cplx/abs v) (m/abs (double v))))

(defn- column-bins
  "`[from to)` index ranges splitting `n` samples into at most `max-columns` consecutive bins of equal size (the last
  shorter)."
  [^long n ^long max-columns]
  (let [step (m/long-max 1 (long (m/ceil (m// (double n) (double max-columns)))))]
    (map (fn [^long from] [from (m/long-min n (m/long-add from step))]) (range 0 n step))))

(defn- peak-magnitude
  "The largest `|v|` of `vs` over `[from to)`."
  ^double [vs [from to]]
  (loop [i (long from) mx 0.0]
    (if (m/< i (long to)) (recur (m/long-inc i) (m/max mx (magnitude (nth vs i)))) mx)))

(defn- finite-extent
  "`[min max]` of the finite values, nil when there is none."
  [values]
  (let [fs (filter (fn [v] (m/valid-double? (double v))) values)]
    (when (seq fs) [(reduce min fs) (reduce max fs)])))

(defn- log-ticks
  "1-2-5 ticks of a logarithmic axis over `[lo hi]` (cljplot2's default log ticks skip the values below 10)."
  [^double lo ^double hi]
  (vec (for [e (range (long (m/floor (m/log10 lo))) (m/long-inc (long (m/ceil (m/log10 hi)))))
             ^double k [1.0 2.0 5.0]
             :let [v (m/* k (m/pow 10.0 (double e)))]
             :when (m/<= lo v hi)]
         v)))

(defn- geometric-edges
  "Band edges of the monotone positive frequencies `fs` on a logarithmic axis: geometric midpoints, the ends extended by
  half the neighbouring ratio; `[lower upper]` pairs in the order of `fs`."
  [fs]
  (let [fs (mapv double fs)
        n (count fs)]
    (if (m/== 1 n)
      [[(m// (double (fs 0)) 1.1) (m/* (double (fs 0)) 1.1)]]
      (let [mids (mapv (fn [^double a ^double b] (m/sqrt (m/* a b))) fs (rest fs))
            first-edge (m// (m/sq (double (fs 0))) (double (mids 0)))
            last-edge (m// (m/sq (double (peek fs))) (double (peek mids)))
            edges (vec (concat [first-edge] mids [last-edge]))]
        (mapv (fn [^long i] (let [a (double (edges i)) b (double (edges (m/long-inc i)))] [(m/min a b) (m/max a b)]))
              (range n))))))

(defn- signal-plot
  "The plot map of the analysed `signal` as a thin dark line, sample `i` at `(x-of i)`, over `x-domain`."
  [signal x-of x-domain]
  {:charts [(chart/line {:data (map-indexed (fn [i y] {:x (x-of i) :y (double y)}) signal) :order :data
                         :mapping {:x :x :y :y} :line-width 1.0 :color [60 60 60]})]
   :scales {:x {:domain x-domain :expand [0 0] :nice false}}
   :legend false
   :labels {:title "analysed signal" :x "" :y ""}})

(defn- render-analysis
  "The plot value of the heat map `plot`, with the plot map `signal-plot` above it when given (one column, the signal
  a third of the height)."
  [plot signal-plot width height]
  (if signal-plot
    (render (plot/arrange [signal-plot plot] {:columns 1 :heights [1 2]}) width height)
    (render plot width height)))

(defn spectrogram
  "The result of `fastmath.signal/stft` as a heat map: time (segment centres) on x, frequency on y, the value of each
  bin coloured (viridis), crisp cells. Values are drawn as given (`|z|` for complex ones); with `:db?` they are converted
  to `10 log10` first (for `:power`, `:psd`, `:energy` results) and the colour scale spans `:db-range` dB below the
  maximum (default 80). Values below the colour domain and non-finite ones (e.g. `-Infinity` dB of zero) are drawn at
  its low end. With `:signal` (the analysed samples) and `:fs` (their sample rate) the signal is drawn above on the
  same time axis. Options: `:db?`, `:db-range`, `:colour-domain` `[lo hi]` (fixes the scale), `:value` (the colour bar
  title, default \"dB\" with `:db?`), `:signal`, `:fs`, `:title`, `:x` (default \"time\"), `:y` (default
  \"frequency\"), `:width` (700), `:height` (400; 600 with `:signal`)."
  [{:keys [spectrum freqs times]} {:keys [db? db-range colour-domain value signal fs width height]
                                   :or {db-range 80.0 width 700} :as options}]
  (let [convert (if db? (fn [v] (m/* 10.0 (m/log10 (magnitude v)))) magnitude)
        values (mapv (fn [row] (mapv convert row)) spectrum)
        [lo hi :as extent] (or colour-domain (finite-extent (flatten values)) [0.0 1.0])
        domain (if (and db? (not colour-domain)) [(m/max (double lo) (m/- (double hi) (double db-range))) hi] extent)
        floor-value (double (first domain))
        rows (for [[t row] (map vector times values) [f v] (map vector freqs row)]
               {:x t :y f :value (clamp-to domain (if (m/valid-double? (double v)) (m/max floor-value (double v)) floor-value))})
        x-domain (when signal [0.0 (m// (double (count signal)) (double (or fs 1.0)))])]
    (render-analysis {:charts [(chart/tile {:data rows :mapping {:x :x :y :y :color :value} :stroke-width 0})]
                      :scales {:color (colour-scale domain false (or value (when db? "dB")))
                               :x (cond-> {:expand [0 0]} x-domain (assoc :domain x-domain :nice false)) :y {:expand [0 0]}}
                      :labels (merge {:x "time" :y "frequency"} (labels options))}
                     (when signal (signal-plot signal (fn [i] (m// (double i) (double (or fs 1.0)))) x-domain))
                     width (long (or height (if signal 600 400))))))

(defn scalogram
  "The result of `fastmath.transform/cwt` (rows with its metadata) as a heat map: time (`i dt`) on x, the frequency of
  each scale on a logarithmic y axis, `|W|` coloured (viridis), crisp cells (each row is a band between the geometric
  midpoints of neighbouring frequencies). Columns are pooled to at most `:max-columns` (default 700) by their largest
  `|W|`. The cone of influence (`fastmath.transform/cone-of-influence`) is shaded white with a dashed boundary: below
  it the values are affected by the signal ends; it is omitted for wavelets without an e-folding factor (`shan`,
  `fbsp`) unless `:coi-factor` is given. With `:signal` (the analysed samples) the signal is drawn above on the same time
  axis. Options: `:power?` (`|W|^2`), `:coi?` (default true), `:coi-factor`, `:max-columns`, `:colour-domain`, `:value`
  (default \"|W|\" or \"|W|²\"), `:signal`, `:title`, `:x` (default \"time\"), `:y` (default \"frequency\"), `:width`
  (700), `:height` (400; 600 with `:signal`)."
  [coeffs {:keys [power? coi? coi-factor max-columns colour-domain value signal width height]
           :or {coi? true max-columns 700 width 700} :as options}]
  (let [{:keys [wavelet frequencies dt n]} (::t/cwt (meta coeffs))
        _ (when-not n (throw (ex-info "scalogram needs the result of fastmath.transform/cwt with its metadata." {})))
        dt (double dt)
        bins (column-bins n max-columns)
        edges (geometric-edges frequencies)
        f-lo (double (reduce min (map first edges)))
        f-hi (double (reduce max (map second edges)))
        value-of (if power? (fn [^double v] (m/sq v)) identity)
        cells (for [[row [y0 y1]] (map vector coeffs edges)
                    [from to :as bin] bins]
                {:x0 (m/* dt (m/- (double from) 0.5)) :x1 (m/* dt (m/- (double to) 0.5)) :y0 y0 :y1 y1
                 :value (value-of (peak-magnitude row bin))})
        domain (or colour-domain (finite-extent (map :value cells)))
        efolding (or coi-factor (:efolding (wv/continuous-wavelet wavelet)))
        coi (when (and coi? efolding)
              (let [scales (t/cone-of-influence coeffs {:factor efolding})]
                (for [[from to] bins
                      :let [i (m/long-quot (m/long-add from to) 2)
                            f (wv/scale->frequency wavelet (double (nth scales i)) dt)]]
                  {:x (m/* dt (double i)) :ymin f-lo :y (m/constrain f f-lo f-hi)})))
        x-domain [(m/* -0.5 dt) (m/* dt (m/- (double n) 0.5))]]
    (render-analysis {:charts (cond-> [(chart/rect {:data (map #(update % :value (partial clamp-to domain)) cells) :stroke-width 0
                                           :mapping {:x0 :x0 :x1 :x1 :y0 :y0 :y1 :y1 :color :value}})]
                       coi (into [(chart/ribbon {:data coi :mapping {:x :x :ymin :ymin :ymax :y} :fill [255 255 255 110]})
                                  (chart/line {:data coi :mapping {:x :x :y :y} :order :data :dash [6 4]
                                               :color [255 255 255] :line-width 1.5})]))
             :scales {:color (colour-scale domain false (or value (if power? "|W|²" "|W|")))
                      :x {:domain x-domain :expand [0 0] :nice false}
                      :y {:kind :log :domain [f-lo f-hi] :expand [0 0] :ticks (log-ticks f-lo f-hi)}}
             :labels (merge {:x "time" :y "frequency"} (labels options))}
                     (when signal (signal-plot signal (fn [i] (m/* dt (double i))) x-domain))
                     width (long (or height (if signal 600 400))))))

(defn dwt-scalogram
  "The bands of `fastmath.transform/dwt` (with its metadata) as a heat map: one row per band, the approximation `a<n>`
  at the top and the details `d<n>` ... `d1` below, the coefficients of a band spread evenly over the samples `0..N`
  (a coarser band has wider cells), `|coefficient|` coloured (viridis). Bands are pooled to at most `:max-columns`
  (default 700) cells by their largest `|coefficient|`. With `:normalize?` (default true) each band is divided by its
  largest `|coefficient|`, so all bands use the whole colour scale. With `:signal` (the analysed samples) the signal is
  drawn above on the same sample axis. Options: `:normalize?`, `:max-columns`, `:colour-domain` (fixes the colour scale,
  e.g. to compare transforms; values outside drawn at its ends), `:value` (colour bar title), `:signal`, `:title`, `:x`
  (default \"sample\"), `:y` (default \"band\"), `:width` (700), `:height` (400; 600 with `:signal`)."
  [bands {:keys [normalize? max-columns colour-domain value signal width height]
          :or {normalize? true max-columns 700 width 700} :as options}]
  (let [{:keys [n level]} (::t/dwt (meta bands))
        _ (when-not n (throw (ex-info "dwt-scalogram needs the bands of fastmath.transform/dwt with its metadata." {})))
        n (double n)
        band-labels (vec (cons (str "a" level) (map #(str "d" %) (range level 0 -1))))
        cells (for [[label band] (map vector band-labels bands)
                    :let [len (count band)
                          w (m// n (double len))
                          pooled (for [[from to :as bin] (column-bins len max-columns)]
                                   [from to (peak-magnitude band bin)])
                          mx (double (reduce max 1.0e-300 (map last pooled)))]
                    [from to v] pooled]
                {:x0 (m/* w (double from)) :x1 (m/* w (double to)) :band label
                 :value (clamp-to colour-domain (if normalize? (m// (double v) mx) v))})]
    (render-analysis {:charts [(chart/rect {:data cells :stroke-width 0
                                            :mapping {:x0 :x0 :x1 :x1 :y0 :band :y1 :band :color :value}})]
                      :scales {:color (colour-scale colour-domain false (or value (if normalize? "|c| / band max" "|c|")))
                               :x {:domain [0.0 n] :nice false :expand [0 0]}
                               :y {:domain (vec (reverse band-labels))}}
                      :labels (merge {:x "sample" :y "band"} (labels options))}
                     (when signal (signal-plot signal identity [0.0 n]))
                     width (long (or height (if signal 600 400))))))

(defn stems
  "A stem plot of a discrete sequence (an impulse response, filter taps, coefficients, a line spectrum): a vertical line
  from the baseline to each value with a dot at its end. `ys` - numbers drawn at `0, 1, ...` or at `:xs`. Options: `:xs`,
  `:baseline` (default 0.0; the floor of a spectrum in dB, lower values are drawn at it), `:markers?` (the dots, default
  true; false for hundreds of stems), `:y-domain`, `:title`, `:x` (default \"n\"), `:y`, `:width` (700), `:height` (400)."
  [ys {:keys [xs baseline markers? y-domain width height] :or {markers? true width 700 height 400} :as options}]
  (let [floor (double (or baseline 0.0))
        rows (map (fn [x y] {:x x :y (if baseline (m/max floor (double y)) (double y)) :y0 floor}) (or xs (range)) ys)]
    (render {:charts (cond-> [(chart/rule {:y floor :color [150 150 150]})
                              (chart/segment {:data rows :mapping {:x :x :xend :x :y :y0 :yend :y} :color [40 40 40]})]
                       markers? (conj (chart/scatter {:data rows :mapping {:x :x :y :y} :size 6 :color [40 40 40]})))
             :scales (if y-domain {:y {:domain y-domain}} {})
             :labels (merge {:x "n"} (labels options))}
            width height)))

(defn correlogram
  "The autocorrelation of a `series` above its partial autocorrelation by lag, `cljplot2.core/acf`: a stem per lag, the
  significance band shaded, significant lags in red. Options: `:lags` (the largest lag, default as R `acf`),
  `:correlograms` (`:both`, default, `:acf` or `:pacf`), `:y-domain`, `:title`, `:x` (default \"lag\"), `:y` (of a single
  correlogram), `:width` (700), `:height` (default 400 for one correlogram, 520 for both)."
  [series {:keys [lags correlograms y-domain width height] :as options}]
  (let [correlograms (or correlograms :both)]
    (render (update (plot/acf series {:lags lags :correlograms correlograms :scales (y-scales {:y-domain y-domain})})
                    :labels merge {:x "lag"} (labels options))
            (long (or width 700))
            (long (or height (if (= :both correlograms) 520 400))))))

(defn- unwrapped-degrees
  [response]
  (mapv (fn [^double a] (m/degrees a)) (v/unwrap (mapv cplx/arg response) m/TWO_PI)))

(defn frequency-response
  "Magnitude responses in dB, `20 log10 |H|`, of the results of `fastmath.signal.iir/response` or
  `fastmath.signal.fir/response` (`N/2` complex values at the frequencies `k fs / N`): `responses` - one response or
  `[label response]` pairs (a legend names them). A dashed rule marks `:rule-db` (default -3 dB, nil for none), dashed
  vertical rules the `:cutoff` frequencies (a number or a sequence). With `:phase?` the unwrapped phase in degrees
  is drawn in a second panel below. Options: `:fs` (default 1.0), `:log-x?` (default true; the 0 Hz value is then
  left out), `:floor` (dB, default -120: lower values drawn at it), `:rule-db`, `:cutoff`, `:phase?`, `:y-domain`,
  `:title`, `:x` (default \"frequency\"), `:y` (default \"magnitude (dB)\"), `:width` (700), `:height` (400; 600 with
  `:phase?`)."
  [responses {:keys [fs log-x? floor rule-db cutoff phase? y-domain width height]
              :or {fs 1.0 log-x? true floor -120.0 rule-db -3.0 width 700} :as options}]
  (let [labelled (if (instance? Vec2 (first responses)) [["H" responses]] responses)
        legend? (m/> (count labelled) 1)
        rows (for [[label response] labelled
                   :let [step (m// (double fs) (m/* 2.0 (count response)))
                         phase (when phase? (unwrapped-degrees response))]
                   [k h] (map-indexed vector response)
                   :when (or (not log-x?) (m/pos? (long k)))]
               {:x (m/* (long k) step) :db (m/max (double floor) (m/* 20.0 (m/log10 (cplx/abs h))))
                :phase (when phase (phase k)) :curve label})
        x-scale (cond-> {} log-x? (assoc :kind :log :formatter :power))
        cutoffs (when cutoff (if (number? cutoff) [cutoff] (vec cutoff)))
        line-chart (fn [y] (chart/line {:data rows :order :data :line-width 1.5 :mapping {:x :x :y y :color :curve}}))
        rules (cond-> []
                rule-db (conj (chart/rule {:y (double rule-db) :dash [4 4] :color [120 120 120]}))
                cutoffs (conj (chart/rule {:x cutoffs :dash [4 4] :color [120 120 120]})))
        magnitude-plot (cond-> {:charts (into [(line-chart :db)] rules)
                                :scales (cond-> {:x x-scale} y-domain (assoc :y {:domain y-domain}))
                                :labels (merge {:x "frequency" :y "magnitude (dB)" :color ""} (labels options))}
                         (not legend?) (assoc :legend false))]
    (if phase?
      (render (plot/arrange [magnitude-plot
                             (cond-> {:charts (cond-> [(line-chart :phase)]
                                                cutoffs (conj (chart/rule {:x cutoffs :dash [4 4] :color [120 120 120]})))
                                      :scales {:x x-scale}
                                      :labels {:title "phase" :x (or (:x options) "frequency") :y "phase (degrees)" :color ""}}
                               (not legend?) (assoc :legend false))]
                            {:columns 1})
              width (long (or height 600)))
      (render magnitude-plot width (long (or height 400))))))

(defn- quadratic-roots
  "Complex roots of `a z^2 + b z + c` (fewer for `a = 0`)."
  [^double a ^double b ^double c]
  (cond
    (not (m/zero? a)) (let [d (m/- (m/* b b) (m/* 4.0 a c))
                            two-a (m/* 2.0 a)]
                        (if (m/neg? d)
                          (let [re (m// (m/- b) two-a) im (m// (m/sqrt (m/- d)) two-a)]
                            [(Vec2. re im) (Vec2. re (m/- im))])
                          (let [s (m/sqrt d)]
                            [(Vec2. (m// (m/- (m/- b) s) two-a) 0.0) (Vec2. (m// (m/+ (m/- b) s) two-a) 0.0)])))
    (not (m/zero? b)) [(Vec2. (m// (m/- c) b) 0.0)]
    :else []))

(defn- zeros-and-poles
  [filt]
  (cond
    (instance? Cascade filt) (let [sections (iir/sos-coeffs filt)]
                               {:zeros (mapcat (fn [[b0 b1 b2]] (quadratic-roots b0 b1 b2)) sections)
                                :poles (mapcat (fn [[_ _ _ a0 a1 a2]] (quadratic-roots a0 a1 a2)) sections)})
    (map? filt) filt
    :else (let [taps (vec filt)]
            {:zeros (#_:clj-kondo/ignore solver/polyroot (rseq taps))
             :poles (repeat (m/long-dec (count taps)) (Vec2. 0.0 0.0))})))

(defn pole-zero
  "The zeros (circles) and poles (crosses) of a filter in the complex plane with the dashed unit circle (a causal
  filter is stable when its poles lie inside). `filt` - an IIR filter of `fastmath.signal.iir` (the roots of its
  sections), FIR coefficients (the roots of `sum h_n z^-n`, all poles at 0) or a map `{:zeros :poles}` of complex
  numbers (`Vec2`). Repeated roots are drawn on top of each other. Options: `:title`, `:x` (default \"Re z\"), `:y`
  (default \"Im z\"), `:width` (500), `:height` (500)."
  [filt {:keys [width height] :or {width 500 height 500} :as options}]
  (let [{:keys [zeros poles]} (zeros-and-poles filt)
        rows (fn [zs kind] (map (fn [^Vec2 z] {:x (.x z) :y (.y z) :kind kind}) zs))
        circle (map (fn [^long i] (let [a (m/* m/TWO_PI (m// (double i) 360.0))] {:x (m/cos a) :y (m/sin a)})) (range 361))]
    (render {:charts [(chart/line {:data circle :mapping {:x :x :y :y} :order :data :dash [4 4] :color [120 120 120]})
                      (chart/scatter {:data (concat (rows zeros "zero") (rows poles "pole")) :size 11
                                      :mapping {:x :x :y :y :color :kind :shape :kind}})]
             :scales {:color {:domain ["zero" "pole"] :range [[33 102 172] [178 24 43]]}
                      :shape {:domain ["zero" "pole"] :range ["o" "x"]}}
             :aspect :iso
             :labels (merge {:x "Re z" :y "Im z" :color "" :shape ""} (labels options))}
            width height)))

(def ^:private overlay-colours
  "The first series of an overlay (the input) light grey, then the line palette."
  [[176 176 176] [31 119 180] [214 39 40] [44 160 44] [148 103 189]])

(defn overlay
  "Signals over one time axis, drawn in order: the first (the input, e.g. a noisy signal) thin light grey, the others
  (outputs) in colours on top. `series` - `[label samples]` pairs, at most 5. Options: `:fs` (x is `i / fs`, default
  the sample index), `:samples` `[from to]` (only the samples `from..to-1`, e.g. a zoom), `:y-domain`, `:title`, `:x`
  (default \"time\" with `:fs`, else \"sample\"), `:y`, `:width` (700), `:height` (400)."
  [series {:keys [fs samples y-domain width height] :or {width 700 height 400} :as options}]
  (let [labels-order (mapv first series)
        [from to] samples
        rows (for [[label ys] series
                   :let [ys (vec ys)
                         from (long (or from 0))
                         to (long (or to (count ys)))]
                   i (range from (m/long-min to (count ys)))]
               {:x (if fs (m// (double i) (double fs)) i) :y (double (ys i)) :series label})]
    (render {:charts (vec (for [[k label] (map-indexed vector labels-order)]
                            (chart/line {:data (filter #(= label (:series %)) rows) :order :data
                                         :line-width (if (m/zero? (long k)) 1.0 1.6) :mapping {:x :x :y :y :color :series}})))
             :scales (cond-> {:color {:domain labels-order :range (vec (take (count labels-order) overlay-colours))}}
                       y-domain (assoc :y {:domain y-domain}))
             :labels (merge {:x (if fs "time" "sample") :color ""} (labels options))}
            width height)))

(defn overlay-panels
  "Facets of signals over one shared time axis, one per `[facet-label series]` pair, `series` as in [[overlay]]: the first
  signal of a facet (the reference, e.g. the input) thin light grey, the others in colours on top. Use it where the outputs
  of several methods would cover each other in one [[overlay]]; the same labels in every facet. Options as [[overlay]]
  (without `:samples`) plus `:columns` (default 2), `:width` (1000), `:height` (default 200 per row, at most 800)."
  [facets {:keys [fs y-domain columns width height] :or {columns 2 width 1000} :as options}]
  (let [columns (m/long-min (long columns) (count facets))
        labels-order (vec (distinct (mapcat (fn [[_ series]] (map first series)) facets)))
        rows (for [[facet series] facets
                   [label ys] series
                   [i y] (map-indexed vector ys)]
               {:x (if fs (m// (double i) (double fs)) i) :y (double y) :series label :facet facet})]
    (render {:charts (vec (for [[k label] (map-indexed vector labels-order)]
                            (chart/line {:data (filter #(= label (:series %)) rows) :order :data
                                         :line-width (if (m/zero? (long k)) 1.0 1.6)
                                         :mapping {:x :x :y :y :color :series :facet :facet}})))
             :facets {:columns columns}
             :scales (cond-> {:facet {:domain (mapv first facets)}
                              :color {:domain labels-order :range (vec (take (count labels-order) overlay-colours))}}
                       y-domain (assoc :y {:domain y-domain}))
             :labels (merge {:x (if fs "time" "sample") :color ""} (labels options))}
            (long width)
            (long (or height (m/long-min 800 (m/long-add 60 (m/long-mult 200 (facet-rows (count facets) columns)))))))))

(defn audio
  "An audio player of `samples` (16-bit WAV written by Clay at the sample rate `:fs`, default 22050). Samples with a
  peak above 1 are scaled down to a peak of 1 (Clay clips at ±1); quieter ones are kept. Throws for no samples."
  ([samples] (audio samples nil))
  ([samples {:keys [fs] :or {fs 22050}}]
   (let [xs (mapv double samples)
         _ (when (empty? xs) (throw (ex-info "audio needs samples." {})))
         peak (double (reduce max (map m/abs xs)))]
     (kind/audio {:samples (if (m/> peak 1.0) (mapv #(m// (double %) peak) xs) xs) :sample-rate (double fs)}))))

(defn- gallery-table
  "The `cells` (images with their players) in a table of `columns` equal columns, below the line `legend` when given."
  [cells legend columns]
  (kind/hiccup
   [:div
    (when legend [:p legend])
    (into [:table {:style "width:100%;table-layout:fixed"}]
          (for [row (partition-all columns cells)]
            (into [:tr] (for [cell row] [:td {:style "padding:2px;vertical-align:top"} cell]))))]))

(defn waveform-gallery
  "A gallery of waveforms or functions in a table of `:columns` columns: each panel a line chart (JPEG), titled by its
  label, with an audio player below when it has a clip. `panels` - `[title samples]` or `[title samples clip]`:
  `samples` - numbers (x is `i / fs`, or the index without `:fs`), or curves `[[label points] ...]` with `[x y]`
  points drawn in the colours of the line palette in order (the same labels in every panel, named by `:legend`);
  `clip` - samples played by [[audio]] at `:audio-fs`. Options: `:fs`, `:y-domain` (shared, e.g. `[-1.5 1.5]`; default
  each panel its own), `:legend` (a line of markdown above the table naming the colours, e.g. \"φ blue, ψ orange\"),
  `:audio-fs` (default 22050), `:width` (600), `:height` (360) of an image (about twice its displayed size), `:quality`
  (JPEG, default 0.85), `:columns` (default 3)."
  [panels {:keys [fs y-domain legend audio-fs width height quality columns]
           :or {audio-fs 22050 width 600 height 360 quality 0.85 columns 3}}]
  (let [curves? (fn [samples] (let [s (first samples)] (and (sequential? s) (string? (first s)))))
        panel (fn [[title samples clip]]
                (let [rows (if (curves? samples)
                             (for [[label points] samples [x y] points] {:x (double x) :y (double y) :curve label})
                             (map-indexed (fn [i y] {:x (if fs (m// (double i) (double fs)) i) :y (double y) :curve ""}) samples))
                      labels-order (vec (distinct (map :curve rows)))
                      image (jpeg-image (cond-> {:charts [(chart/line {:data rows :order :data :line-width 2
                                                                       :mapping {:x :x :y :y :color :curve :group :curve}})]
                                                 :scales {:color {:domain labels-order}}
                                                 :legend false
                                                 :theme {:text {:title {:size 22} :tick-label {:size 15}}}
                                                 :labels {:title title :x "" :y ""}}
                                          y-domain (assoc-in [:scales :y] {:domain y-domain}))
                                        width height quality)]
                  (if clip [:div image (audio clip {:fs audio-fs})] image)))]
    (gallery-table (map panel panels) legend columns)))

(defn response-gallery
  "A gallery of frequency responses in a table of `:columns` columns: each panel the magnitude in dB of a result of
  `fastmath.signal.iir/response` or `fastmath.signal.fir/response` on a logarithmic frequency axis (JPEG), titled by its
  label, with an audio player below when it has a clip (e.g. a test sound after the filter). `panels` - `[title response]`
  or `[title response clip]`. A dashed rule marks -3 dB, dashed vertical rules the `:cutoff` frequencies. Options: `:fs`
  (required, the sample rate of the filters and of the clips), `:cutoff` (a number or a sequence), `:x-domain` (default
  from `fs/400` to `fs/2`), `:y-domain` (default `[-80 5]`, lower values drawn at its low end), `:columns` (default 2),
  `:width` (640), `:height` (380), `:quality` (0.85)."
  [panels {:keys [fs cutoff x-domain y-domain columns width height quality]
           :or {y-domain [-80.0 5.0] columns 2 width 640 height 380 quality 0.85}}]
  (let [fs (double fs)
        [f-lo f-hi :as x-domain] (or x-domain [(m// fs 400.0) (m// fs 2.0)])
        floor (double (first y-domain))
        cutoffs (when cutoff (if (number? cutoff) [cutoff] (vec cutoff)))
        panel (fn [[title response clip]]
                (let [step (m// fs (m/* 2.0 (count response)))
                      rows (keep-indexed (fn [k h] (let [f (m/* (double k) step)]
                                                     (when (m/<= (double f-lo) f (double f-hi))
                                                       {:x f :y (m/max floor (m/* 20.0 (m/log10 (cplx/abs h))))})))
                                         response)
                      image (jpeg-image {:charts (cond-> [(chart/line {:data rows :order :data :line-width 2 :mapping {:x :x :y :y}})
                                                          (chart/rule {:y -3.0 :dash [4 4] :color [120 120 120]})]
                                                   cutoffs (conj (chart/rule {:x cutoffs :dash [4 4] :color [120 120 120]})))
                                         :scales {:x {:kind :log :domain x-domain :ticks (log-ticks f-lo f-hi)}
                                                  :y {:domain y-domain}}
                                         :legend false
                                         :theme {:text {:title {:size 20} :tick-label {:size 14}}}
                                         :labels {:title title :x "frequency (Hz, log scale)" :y "magnitude (dB)"}}
                                        width height quality)]
                  (if clip [:div image (audio clip {:fs fs})] image)))]
    (gallery-table (map panel panels) nil columns)))

(defn- gray-code ^long [^long i] (bit-xor i (bit-shift-right i 1)))

(defn packet-tree
  "The result of `fastmath.transform/wpd` (with its metadata) as an icicle: one row per level, the signal at the top,
  each node a cell of equal width under its parent, labelled by its path (`a` approximation, `d` detail) and coloured by
  its energy relative to the strongest node of its level (viridis, 1 - the strongest). With `:order :frequency` the nodes of each level are placed in the
  order of their frequency bands (the inverse Gray code of the natural index), so a column is one frequency band;
  `:natural` (default) keeps the natural order of the splits. Options: `:order`, `:labels?` (paths, default true),
  `:title`, `:x` (default \"natural order\" or \"frequency band\"), `:y` (default \"level\"), `:width` (700),
  `:height` (default 80 per level plus 100, at most 800)."
  [levels {:keys [order labels? width height] :or {order :natural labels? true width 700} :as options}]
  (when-not (::t/wpd (meta levels))
    (throw (ex-info "packet-tree needs the result of fastmath.transform/wpd with its metadata." {})))
  (let [frequency? (= order :frequency)
        depth (count levels)
        energy (fn [node] (reduce (fn [^double acc x] (m/+ acc (m/sq (double x)))) 0.0 node))
        path (fn [^long i ^long level] (apply str (for [b (range (m/long-dec level) -1 -1)] (if (bit-test i b) "d" "a"))))
        cells (for [[level nodes] (map-indexed vector levels)
                    :let [k (count nodes)
                          strongest (double (reduce m/max 1.0e-300 (map energy nodes)))
                          slot (fn [^long i] (if frequency?
                                               (first (filter (fn [^long j] (m/== (gray-code j) i)) (range k)))
                                               i))]
                    [i node] (map-indexed vector nodes)
                    :let [j (long (slot i))]]
                {:x0 (m// (double j) k) :x1 (m// (double (m/long-inc j)) k) :y0 (double level) :y1 (m/inc (double level))
                 :x (m// (m/+ (double j) 0.5) k) :y (m/+ (double level) 0.5)
                 :value (m// (double (energy node)) strongest) :label (if (m/zero? (long level)) "signal" (path i level))})]
    (render {:charts (cond-> [(chart/rect {:data cells :stroke-color [255 255 255] :stroke-width 1.0
                                           :mapping {:x0 :x0 :x1 :x1 :y0 :y0 :y1 :y1 :color :value}})]
                       labels? (conj (chart/text {:data cells :mapping {:x :x :y :y :label :label} :size 9})))
             :scales {:color (colour-scale [0.0 1.0] false "energy / level max")
                      :x {:domain [0.0 1.0] :nice false :expand [0 0] :ticks []}
                      :y {:domain [(double depth) 0.0] :nice false :expand [0 0] :ticks (mapv #(m/+ 0.5 (double %)) (range depth))
                          :formatter (fn [v] (str (long (m/floor (double v)))))}}
             :labels (merge {:x (if frequency? "frequency band (low to high)" "natural order") :y "level"} (labels options))}
            width (long (or height (m/long-min 800 (m/long-add 100 (m/long-mult 80 depth))))))))

;; ## Statistics
;;
;; The statistics come from fastmath: cljplot2 has other defaults (bins, bandwidths, quantiles).


(def ^:private null-colour [120 120 120])

(defn- labelled-pairs
  "`[label value]` pairs as given; a single value without a label gets `label`."
  [values label]
  (if (and (sequential? values) (vector? (first values)) (= 2 (count (first values))) (not (number? (ffirst values))))
    values
    [[label values]]))

(defn- curves-chart
  "Curves of `[label f]` pairs over `domain`, coloured by the label."
  [curves domain]
  (chart/function {:f (vec curves) :domain domain :mapping {:color :function} :line-width 2}))

(defn- finite-domain
  "The range of the finite `values` extended by `margin` (a fraction of it) at both ends."
  [values ^double margin]
  (let [finite (filter m/valid-double? values)
        lo (double (reduce m/min finite))
        hi (double (reduce m/max finite))
        pad (if (m/== lo hi) (m/max 1.0 (m/* 0.1 (m/abs lo))) (m/* margin (m/- hi lo)))]
    [(m/- lo pad) (m/+ hi pad)]))

(defn histogram
  "Bars of one result of `fastmath.stats/histogram`, or of `[label result]` pairs drawn over each other in translucent
  colours; the bar of constant data is one unit wide. Options: `:density?` (the area of the bars is 1, default counts), `:curves` (`[label f]` pairs, e.g. a density
  estimate; needs `:density?`), `:markers` (`[label x]` pairs, dashed vertical lines with their labels beside them, not in the legend, e.g. the mean and the
  median),
  `:rug` (numbers drawn as ticks along the x axis), `:x-domain`, `:y-domain`, `:title`, `:x`, `:y` (default \"count\" or
  \"density\"), `:width` (700), `:height` (400)."
  [histograms {:keys [density? curves markers rug width height] :or {width 700 height 400} :as options}]
  (let [pairs (labelled-pairs histograms "data")
        rows (for [[label h] pairs
                   {:keys [min max count probability]} (:bins-maps h)
                   :let [constant? (m/== (double min) (double max))
                         lo (if constant? (m/- (double min) 0.5) (double min))
                         hi (if constant? (m/+ (double max) 0.5) (double max))]]
               {:lo lo :hi hi :base 0.0 :entry label
                :y (if density? (m// (double probability) (m/- hi lo)) (double count))})
        domain (or (:x-domain options) (finite-domain (concat (mapcat (juxt :lo :hi) rows) (map second markers)) 0.02))
        entries (vec (distinct (concat (map first pairs) (map first curves))))
        scales (y-scales options)]
    (render (cond-> {:charts (cond-> [(chart/rect {:data rows :mapping {:x0 :lo :x1 :hi :y0 :base :y1 :y :color :entry}
                                                   :alpha (if (next pairs) 0.45 0.6)})]
                               (seq curves) (conj (curves-chart curves domain))
                               (seq markers) (into (marker-lines markers domain))
                               (seq rug) (conj (rug-chart rug)))
                     :scales (merge {:color {:domain entries}} scales)
                     :labels (merge {:x "" :y (if density? "density" "count") :color ""} (labels options))}
              (not (next entries)) (assoc :legend false))
            width height)))

(defn groups
  "Samples side by side: a box of each and its values as jittered dots. `samples` - `[label xs]` pairs. A box spans the
  quartiles with the median inside and whiskers to `fastmath.stats/adjacent-values`, a red cross is the mean; a sample without
  values keeps its place. Options: `:estimation-strategy` (of the quartiles, default `:legacy` as in `fastmath.stats`),
  `:dots?` (default true; without the dots the outliers are drawn), `:pairs?` (grey lines between the values at the same
  position of neighbouring samples, for paired data; the dots are then not jittered), `:reference` (a dashed horizontal
  line), `:y-domain`, `:title`, `:x`, `:y`, `:width` (700), `:height` (400)."
  [samples {:keys [estimation-strategy dots? pairs? reference width height]
            :or {estimation-strategy :legacy dots? true width 700 height 400} :as options}]
  (let [order (mapv first samples)
        boxes (for [[label xs] samples :when (seq xs)
                    :let [[q1 median q3] (stats/quantiles xs [0.25 0.5 0.75] estimation-strategy)
                          [lower upper] (stats/adjacent-values xs q1 q3 median)]]
                {:label label :lower lower :q1 q1 :median median :q3 q3 :upper upper
                 :outliers (if dots? [] (vec (stats/outliers xs q1 q3))) :mean (stats/mean xs)})
        dots (for [[label xs] samples x xs] {:label label :value x})
        segments (for [[[from xs] [to ys]] (partition 2 1 samples) [x y] (map vector xs ys)] {:from from :to to :x x :y y})]
    (render {:charts (cond-> [(chart/box {:data boxes :stat :identity :color [205 218 235]
                                          :mapping {:x :label :lower :lower :q1 :q1 :median :median :q3 :q3 :upper :upper
                                                    :outliers :outliers}})]
                       reference (conj (chart/rule {:y (double reference) :color emphasis-colour :dash [6 4] :line-width 1.5}))
                       pairs? (conj (chart/segment {:data segments :mapping {:x :from :xend :to :y :x :yend :y}
                                                    :color [150 150 150]}))
                       (and dots? (not pairs?)) (conj (chart/stripplot {:data dots :mapping {:x :label :y :value} :size charts-point-size
                                                                        :color point-colour :rng (r/rng :mersenne 1)}))
                       (and dots? pairs?) (conj (chart/scatter {:data dots :mapping {:x :label :y :value} :size charts-point-size
                                                                :color point-colour}))
                       true (conj (chart/scatter {:data boxes :mapping {:x :label :y :mean} 
                                                  :shape \x :size 9 :stroke-width 2.5
                                                  :color emphasis-colour})))
             :scales (merge {:x {:type :categorical :domain order}} (y-scales options))
             :labels (merge {:x "" :y ""} (labels options))}
            width height)))

(defn intervals
  "Horizontal intervals, one row per `[label [lo hi centre]]` pair (the vectors returned by the extents and confidence
  intervals of fastmath), in the given order from the top. An infinite end (a one-sided interval) runs to the edge of the
  chart without a cap, a missing `centre` has no dot, an interval with `NaN` keeps an empty row. Options: `:reference` (a
  dashed vertical line, e.g. the value of the null hypothesis), `:rug` (numbers drawn as ticks along the x axis, the
  sample), `:row-references` (a map label -> number, a red tick in the row of that interval, e.g. its expected value), `:x-domain`, `:title`, `:x`, `:y`, `:width` (700), `:height` (default 40 per row plus 110, at most 800)."
  [rows {:keys [reference row-references rug width height] :or {width 700} :as options}]
  (let [order (mapv first rows)
        drawn (remove (fn [[_ [lo hi]]] (or (m/nan? lo) (m/nan? hi))) rows)
        [left right :as domain] (or (:x-domain options)
                                    (finite-domain (concat (remove nil? (mapcat second drawn)) (when reference [reference]) (vals row-references) rug) 0.05))
        bars (map (fn [[label [lo hi centre]]] {:label label :lo (m/max (double lo) (double left)) :hi (m/min (double hi) (double right)) :centre centre}) drawn)
        caps (for [[label [lo hi]] drawn end [lo hi] :when (m/<= (double left) (double end) (double right))] {:label label :x end})]
    (render {:charts (cond-> [(chart/segment {:data bars :mapping {:x :lo :xend :hi :y :label :yend :label} :line-width 2.5 :color [31 119 180]})
                              (chart/scatter {:data caps :mapping {:x :x :y :label} :shape \| :size 13 :color [31 119 180] :stroke-width 2.5})
                              (chart/scatter {:data (filter :centre bars) :mapping {:x :centre :y :label} :size 8 :color point-colour})]
                       reference (conj (chart/rule {:x (double reference) :color emphasis-colour :dash [6 4] :line-width 1.5}))
                       (seq row-references) (conj (chart/scatter {:data (for [[label x] row-references] {:label label :x x}) :mapping {:x :x :y :label}
                                                                  :shape \| :size 20 :color emphasis-colour :stroke-width 2.5}))
                       (seq rug) (conj (rug-chart rug)))
             :scales {:x {:domain domain :expand [0 0] :nice false} :y {:type :categorical :domain (vec (reverse order))}}
             :labels (merge {:x "" :y ""} (labels options))}
            width
            (long (or height (m/long-min 800 (m/long-add 110 (m/long-mult 40 (count rows)))))))))

(defn- p-value-text
  [^double p]
  (if (m/< p 0.001) "p < 0.001" (format "p = %.3f" p)))

(defn- p-value-regions
  "Predicates of the regions of a null distribution which make the p-value of the observed `stat`: the tail beyond it and,
  for two sides, the tail with the same probability at the other end."
  [distribution ^double stat side]
  (let [discrete? (not (r/continuous? distribution))
        lower (double (r/cdf distribution stat))
        upper (double (r/ccdf distribution (if discrete? (m/dec stat) stat)))
        above (fn [^double x] (m/>= x stat))
        below (fn [^double x] (m/<= x stat))
        ;; the opposite tail; steps of a discrete distribution rarely match, only whole ones are taken
        opposite-below (fn [^double x] (m/<= (double (r/cdf distribution x)) (m/+ upper 1.0e-12)))
        opposite-above (fn [^double x] (m/<= (double (r/ccdf distribution (if discrete? (m/dec x) x))) (m/+ lower 1.0e-12)))]
    (case side
      :one-sided-greater [above]
      :one-sided-less [below]
      (cond (m/>= (m/min lower upper) 0.5) [(constantly true)]
            (m/<= upper lower) [opposite-below above]
            :else [below opposite-above]))))

(defn null-distribution
  "The distribution of a test statistic under the null hypothesis with the observed `stat` (dashed line) and the region of
  the p-value shaded: the tail beyond `stat`, for two sides also the tail with the same probability at the other end.
  The p-value is that of `fastmath.stats/p-value`. A density is a curve, a discrete distribution is drawn as stems.
  Options: `:sides` (any name accepted by the tests, default `:two-sided`), `:domain` (default: the quantiles .001 and
  .999 and `stat`), `:y-domain` (default: a density growing without bound at an end is cut), `:title`, `:x` (default
  \"statistic\"), `:y`, `:width` (700), `:height` (400)."
  [distribution stat {:keys [sides domain width height] :or {sides :two-sided width 700 height 400} :as options}]
  (let [stat (double stat)
        _ (when-not (m/valid-double? stat) (throw (ex-info "The observed statistic should be a finite number" {:stat stat})))
        side (canonical-sides sides)
        regions (p-value-regions distribution stat side)
        p (stats/p-value distribution stat side)
        continuous? (r/continuous? distribution)
        [q-lo median q-hi] (map (fn [q] (double (r/icdf distribution q))) [0.001 0.5 0.999])
        lo (m/min (double q-lo) stat)
        hi (m/max (double q-hi) stat)
        [lo hi :as domain] (or domain (if continuous? (let [pad (m/* 0.03 (m/- hi lo))]
                                                        [(if (m/< stat (double q-lo)) (m/- lo pad) lo) (if (m/> stat (double q-hi)) (m/+ hi pad) hi)])
                                          [lo hi]))
        pdf (fn [x] (double (r/pdf distribution x)))
        xs (if continuous? (samples domain 401) (range (m/ceil (double lo)) (m/inc (m/floor (double hi)))))
        top (m/* 1.12 (m/min (double (reduce m/max (filter m/valid-double? (map pdf xs)))) (if continuous? (m/* 2.5 (double (pdf median))) ##Inf)))
        [_ top :as y-domain] (or (:y-domain options) [0.0 top])
        height-at (fn [x] (m/min (double top) (double (pdf x))))
        in-region? (fn [x] (some (fn [region] (region x)) regions))
        marks (if continuous?
                (concat (map-indexed (fn [i region]
                                       (let [inside (filter region (sort (distinct (conj xs stat))))]
                                         (when (next inside)
                                           (chart/ribbon {:data (map (fn [x] {:x x :lo 0.0 :hi (height-at x) :tail i}) inside)
                                                          :mapping {:x :x :ymin :lo :ymax :hi} :color emphasis-colour :alpha 0.45}))))
                                     regions)
                        ;; a cut density leaves the panel, it has no flat top
                        [(chart/function {:f (fn [x] (m/min (m/* 3.0 (double top)) (double (pdf x)))) :domain domain
                                          :line-width 2 :color [40 40 40]})])
                (let [rows (map (fn [x] {:x x :y (height-at x) :base 0.0 :in (boolean (in-region? x))}) xs)]
                  (for [[inside? colour] [[false null-colour] [true emphasis-colour]]
                        :let [part (filter (fn [row] (= inside? (:in row))) rows)]
                        :when (seq part)
                        c [(chart/segment {:data part :mapping {:x :x :xend :x :y :base :yend :y} :line-width 3 :color colour})
                           (chart/scatter {:data part :mapping {:x :x :y :y} :size 6 :color colour})]]
                    c)))]
    (render {:charts (-> (vec (remove nil? marks))
                         (into (labelled-line stat (p-value-text p) emphasis-colour (roomier-side stat domain 0.7) 0.94)))
             :scales {:x {:domain domain} :y {:domain y-domain}}
             :labels (merge {:x "statistic" :y (if continuous? "density" "probability")} (labels options))}
            width height)))

(defn qq
  "The quantile-quantile plot of the sample `xs` against `distribution` (`fastmath.fitdistr/qq`): the line `y = x` and the
  band in which each ordered value lies with the probability `1 - alpha` when the sample comes from the distribution
  (pointwise, from the beta distribution of the order statistics). Options: `:alpha` (0.05), `:title`, `:x` (default
  \"theoretical quantile\"), `:y` (default \"sample quantile\"), `:width` (500), `:height` (500)."
  [xs distribution {:keys [alpha width height] :or {alpha 0.05 width 500 height 500} :as options}]
  (let [n (count xs)
        points (fitdistr/qq distribution xs)
        ends [(m/* 0.5 (double alpha)) (m/- 1.0 (m/* 0.5 (double alpha)))]
        band (map-indexed (fn [^long i [q]]
                            (let [order (r/distribution :beta {:alpha (m/inc i) :beta (m/- n i)})
                                  [lo hi] (map (fn [p] (r/icdf distribution (r/icdf order p))) ends)]
                              {:x q :lo lo :hi hi})) points)]
    (render {:charts [(chart/ribbon {:data band :mapping {:x :x :ymin :lo :ymax :hi} :color [120 160 200] :alpha 0.35})
                      (chart/rule {:slope 1.0 :intercept 0.0 :color emphasis-colour :line-width 1.5})
                      (points-chart points)]
             :scales {:x {:domain (finite-domain (map first points) 0.05)}}
             :labels (merge {:x "theoretical quantile" :y "sample quantile"} (labels options))}
            width height)))

(defn- largest-distance
  "`{:x :from :to}` of the largest vertical distance between the empirical distribution of `xs` and `cdf`, a function
  (`right?` false gives its limit from the left)."
  [xs cdf]
  (let [n (double (count xs))]
    (->> (frequencies xs)
         (sort-by key)
         (reductions (fn [[_ _ ^double after] [x ^long k]] [x after (m/+ after (m// k n))]) [nil 0.0 0.0])
         (rest)
         (mapcat (fn [[x before after]] [{:x x :from before :to (cdf x false)} {:x x :from after :to (cdf x true)}]))
         (apply max-key (fn [{:keys [from to]}] (m/abs (m/- (double from) (double to))))))))

(defn ecdf
  "Empirical distribution functions of samples (steps) with optional distribution functions (curves). `samples` -
  `[label xs]` pairs or one sample. Options: `:cdfs` (`[label f]` pairs), `:distance?` (marks the largest vertical distance,
  the Kolmogorov-Smirnov statistic, between the first sample and the first of `:cdfs`, or the second sample without them),
  `:x-domain`, `:title`, `:x`, `:y` (default \"probability\"), `:width` (700), `:height` (400)."
  [samples-of-groups {:keys [cdfs distance? x-domain width height] :or {width 700 height 400} :as options}]
  (let [pairs (labelled-pairs samples-of-groups "sample")
        [left right :as domain] (or x-domain (finite-domain (mapcat second pairs) 0.05))
        step-rows (for [[label xs] pairs
                        :let [n (double (count xs))
                              steps (reductions (fn [[_ ^double y] [x ^long k]] [x (m/+ y (m// k n))]) [left 0.0] (sort-by key (frequencies xs)))]
                        [[x0 y0] [x1 y1]] (partition 2 1 (concat steps [[right 1.0]]))
                        row [{:x x0 :y y0} {:x x1 :y y0} {:x x1 :y y1}]]
                    (assoc row :entry label))
        entries (vec (distinct (map first (concat pairs cdfs))))
        reference (if-let [[_ f] (first cdfs)]
                    (fn [x _] (f x))
                    (when-let [[_ ys] (second pairs)]
                      (let [n (double (count ys))]
                        (fn [^double x right?] (m// (double (count (filter (fn [^double y] (if right? (m/<= y x) (m/< y x))) ys))) n)))))
        gaps (when (and distance? reference)
               ;; the steps of a second sample may lie farther from the first one than the steps of the first
               (let [points (largest-distance (second (first pairs)) reference)]
                 (if (seq cdfs) [points]
                     (let [xs (second (first pairs)) n (double (count xs))
                           back (largest-distance (second (second pairs))
                                                  (fn [^double x right?] (m// (double (count (filter (fn [^double y] (if right? (m/<= y x) (m/< y x))) xs))) n)))]
                       [points back]))))
        gap (when (seq gaps) (apply max-key (fn [{:keys [from to]}] (m/abs (m/- (double from) (double to)))) gaps))]
    (render (cond-> {:charts (cond-> [(chart/line {:data step-rows :order :data :line-width 2
                                                   :mapping {:x :x :y :y :color :entry}})]
                               (seq cdfs) (conj (curves-chart cdfs domain))
                               gap (conj (chart/segment {:data [gap] :mapping {:x :x :xend :x :y :from :yend :to}
                                                         :color emphasis-colour :line-width 3})
                                         (chart/text {:x (:x gap) :y (m/* 0.5 (m/+ (double (:from gap)) (double (:to gap))))
                                                      :text (format "D = %.3f" (m/abs (m/- (double (:from gap)) (double (:to gap)))))
                                                      :color emphasis-colour :background label-background :inset 2
                                                      :anchor [:left :middle] :offset [8 0]})))
                     :scales {:color {:domain entries} :x {:domain domain :expand [0 0] :nice false} :y {:domain [0.0 1.0]}}
                     :labels (merge {:x "" :y "probability" :color ""} (labels options))}
              (not (next entries)) (assoc :legend false))
            width height)))

(defn heat-table
  "A table of coloured cells with their values printed: a contingency table, a confusion matrix, a correlation matrix.
  `cells` - a map `[row column]` -> number, as `fastmath.stats/contingency-table`. Options: `:rows`, `:columns` (the order,
  default sorted; a missing cell stays empty), `:colours` (a map as `cells` of the values which colour the cells, default
  `cells` themselves, e.g. residuals under printed counts), `:diverging?` (blue - white - red centred at 0),
  `:colour-domain`, `:format` (a function of the number returning the printed text, default `str`), `:color` (the title of
  the colour bar), `:title`, `:x` (the columns), `:y` (the rows), `:width` (500), `:height` (default 60 per row plus 130,
  at most 800)."
  [cells {:keys [rows columns colours diverging? colour-domain color width height] print-value :format
          :or {width 500 print-value str} :as options}]
  (let [rows (vec (or rows (sort (distinct (map first (keys cells))))))
        columns (vec (or columns (sort (distinct (map second (keys cells))))))
        text-of (fn [v] (if (keyword? v) (name v) (str v)))
        shades (or colours cells)
        largest (double (reduce m/max 0.0 (map (fn [v] (m/abs (double v))) (filter m/valid-double? (vals shades)))))
        colour-domain (or colour-domain (when diverging? (if (m/zero? largest) [-1.0 1.0] [(m/- largest) largest])))
        printed (into {} (for [[[row column] v] cells] [[(text-of column) (text-of row)] (print-value v)]))
        data (for [row rows column columns
                   :let [cell [row column]]
                   :when (contains? cells cell)]
               {:row (text-of row) :column (text-of column) :shade (double (get shades cell ##NaN))})]
    (render {:data data
             :mapping {:x :column :y :row :color :shade}
             :charts [(chart/tile {:value-label (fn [{:keys [x y]}] (printed [x y]))})]
             :scales {:x {:type :categorical :domain (mapv text-of columns)}
                      :y {:type :categorical :domain (mapv text-of (reverse rows))}
                      :color (colour-scale colour-domain diverging? (or color ""))}
             :labels (merge {:x "" :y ""} (labels options))}
            width
            (long (or height (m/long-min 800 (m/long-add 130 (m/long-mult 60 (count rows)))))))))

(defn rate-curves
  "Curves of two rates of a classifier over all the thresholds on the unit square: ROC or precision-recall. `curves` -
  `[label points]` pairs, `points` - `[x y]` in the order of the thresholds, points with `NaN` are left out. Options:
  `:kind` - `:roc` (default; axes false and true positive rate, the diagonal of a random classifier) or `:pr` (recall and
  precision; `:baseline`, the prevalence, is the line of a random classifier), `:points` (`[x y label]`, e.g. chosen
  thresholds), `:title`, `:x`, `:y`, `:width` (550), `:height` (500)."
  [curves {:keys [kind baseline points width height] :or {kind :roc width 550 height 500} :as options}]
  (let [rows (for [[label points] curves [x y] points :when (not (or (m/nan? x) (m/nan? y)))] {:x x :y y :entry label})
        random-classifier (case kind
                            :roc {:slope 1.0 :intercept 0.0}
                            :pr (when baseline {:y (double baseline)}))]
    (render (cond-> {:charts (cond-> []
                               random-classifier (conj (chart/rule (assoc random-classifier :color null-colour :dash [6 4] :line-width 1.5)))
                               true (conj (chart/line {:data rows :order :data :mapping {:x :x :y :y :color :entry} :line-width 2}))
                               (seq points) (conj (points-chart points 8 nil)
                                                  (chart/text {:data (map (fn [[x y label]] {:x x :y y :label (str label)}) points)
                                                               :mapping {:x :x :y :y :label :label} :anchor [:left :middle] :offset [8 0]
                                                               :background label-background :inset 2})))
                     :scales {:color {:domain (mapv first curves)} :x {:domain [0.0 1.0]} :y {:domain [0.0 1.0]}}
                     :labels (merge (case kind
                                      :roc {:x "false positive rate" :y "true positive rate"}
                                      :pr {:x "recall" :y "precision"})
                                    {:color ""} (labels options))}
              (not (next curves)) (assoc :legend false))
            width height)))

(defn scatter
  "Groups of points in their own colours, each with an optional fitted line in the same colour. `groups` - `[label points]`
  pairs, `points` - `[x y]`, or one sequence of points (near-black, the line is then red). Options: `:fits` (a map label ->
  function; a function for one sequence), drawn over the range of the points of the group, `:x-domain`, `:y-domain`,
  `:log-x?`, `:log-y?`, `:title`, `:x`, `:y`, `:width` (700), `:height` (450)."
  [groups-or-points {:keys [fits width height] :or {width 700 height 450} :as options}]
  (let [grouped? (not (number? (ffirst groups-or-points)))
        pairs (if grouped? groups-or-points [["points" groups-or-points]])
        fits (if (or grouped? (nil? fits)) fits {"points" fits})
        rows (for [[label points] pairs [x y] points] {:x x :y y :entry label})
        fit-charts (for [[label points] pairs
                         :let [f (get fits label)]
                         :when (and f (seq points))
                         :let [xs (map first points) [lo hi :as domain] [(reduce m/min xs) (reduce m/max xs)]]
                         :when (m/< (double lo) (double hi))]
                     (if grouped? (curves-chart [[label f]] domain)
                         (chart/function {:f f :domain domain :line-width 2 :color emphasis-colour})))
        scales (y-scales options)]
    (render (cond-> {:charts (into [(chart/scatter (cond-> {:data rows :mapping {:x :x :y :y} :size charts-point-size}
                                                    grouped? (assoc-in [:mapping :color] :entry)
                                                    (not grouped?) (assoc :color point-colour)))]
                                   fit-charts)
                     :labels (labels options)}
              grouped? (-> (assoc-in [:labels :color] "") (assoc-in [:scales :color :domain] (mapv first pairs)))
              scales (update :scales merge scales)
              (not (next pairs)) (assoc :legend false))
            width height)))
