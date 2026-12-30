(ns fastmath.dev.clay.charts
  "cljplot2 chart presets of the fastmath book. Chapters call only these presets. Each returns a plot value: a
  cljplot2 plot map with its image size, which Clay renders as an image (`kind/fn`) and [[arrange]] combines into one
  image with `cljplot2.core/arrange`. New chart kinds belong in cljplot2, presets and wrappers here.

  Sizes: 700x400 by default (square 500x500 for the plane), never above 1000x800; the size of a plot inside [[arrange]]
  is ignored (the arranged image has its own). Magnitudes are coloured by the light part of viridis (blue low, yellow
  high), signed values by blue - white - red. Data points are small translucent near-black dots, visible on both
  gradients and beside the line palette. Every drawn curve has a legend entry when the chart has a legend.
  Labels are strings, `$...$` marks LaTeX (doubled backslashes in Clojure strings)."
  (:require [cljplot2.core :as plot]
            [cljplot2.chart :as chart]
            [cljplot2.data.field :as field]
            [clojure2d.color :as c]
            [fastmath.core :as m]
            [fastmath.complex :as cplx]
            [fastmath.random :as r]
            [scicloj.kindly.v4.kind :as kind])
  (:import [fastmath.vector Vec2]
           [java.awt Color]
           [java.awt.image BufferedImage]
           [java.io File]
           [java.util Arrays]
           [javax.imageio IIOImage ImageIO ImageWriteParam ImageWriter]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(def ^:private ^:const max-width 1000)
(def ^:private ^:const max-height 800)

(defn- render-plot-value
  [{:keys [plot width height]}]
  (plot/render-image plot {:width width :height height}))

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

(defn functions
  "Curves of functions of one double sampled over `:domain`.

  `fs` - a function, or a vector of `[label f]` pairs (a legend shows the labels of two or more curves). Options: `:domain` `[lo hi]`
  (required), `:points` (`[x y]` pairs drawn as dots, e.g. the nodes), `:rug` (numbers drawn as ticks along the x axis,
  e.g. the sample under a density), `:y-domain` `[lo hi]` (clips the curves),
  `:residuals` (a function: grey segments from each of `:points` to its value), `:log-y?`, `:log-x?` (logarithmic
  axes; a logarithmic x needs a positive `:domain`),
  `:title`, `:x`, `:y` (axis labels), `:width` (700), `:height` (400)."
  ([fs] (functions fs {}))
  ([fs {:keys [domain points rug residuals width height] :or {width 700 height 400} :as options}]
   (let [labelled? (and (vector? fs) (vector? (first fs)))
         single? (and labelled? (== 1 (count fs)))
         scales (y-scales options)]
     (render (cond-> {:charts (cond-> [(chart/function (cond-> {:f fs :domain domain}
                                                         labelled? (assoc :mapping {:color :function})))]
                                residuals (conj (chart/segment {:data (map (fn [[x y]] {:x x :y y :xend x :yend (residuals x)})
                                                                           points)
                                                                :mapping {:x :x :y :y :xend :xend :yend :yend}
                                                                :color [150 150 150]}))
                                (seq points) (conj (points-chart points))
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

(def ^:private label-background
  "Label boxes of [[labelled-scatter]]: translucent white, so the points and the grid stay visible beneath."
  [255 255 255 190])

(defn labelled-scatter
  "Points `[x y]` or `[x y label]` as near-black dots; the labels (non-nil) are written beside their points in
  translucent white boxes, moved apart where they overlap (`:overlapping :repel`, default) or left out
  (`:overlapping :drop`, earlier points first). Without `:x-domain` the x axis extends 15% past the largest x, room for
  the labels of the rightmost points. Options: `:log-x?`, `:log-y?`, `:x-domain`, `:y-domain`, `:title`, `:x`, `:y`,
  `:width` (700), `:height` (450)."
  [points {:keys [width height overlapping x-domain] :or {width 700 height 450 overlapping :repel} :as options}]
  (let [labelled (keep (fn [[x y label]] (when label {:x x :y y :label (str label)})) points)
        xs (map (comp double first) points)
        x-domain (or x-domain
                     (when (seq labelled)
                       (let [lo (double (reduce m/min xs)) hi (double (reduce m/max xs))]
                         [lo (m/+ hi (m/* 0.15 (m/- hi lo)))])))
        scales (y-scales (assoc options :x-domain x-domain))]
    (render (cond-> {:charts (cond-> [(points-chart points)]
                               (seq labelled) (conj (chart/text {:data labelled :mapping {:x :x :y :y :label :label}
                                                                 :anchor [:left :middle] :offset [6 0]
                                                                 :background label-background :inset 2
                                                                 :overlapping-labels overlapping})))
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
  and 0. Options: `:shade` (the legend entry of the region, default \"integral\"), `:points` (`[x y]` pairs drawn as
  dots, e.g. the crossings), `:rug` (numbers drawn as ticks along the x axis), `:n` (samples, 200), `:y-domain`, `:title`, `:x`, `:y`, `:width` (700), `:height` (400)."
  [fs {:keys [domain interval shade points rug n width height] :or {shade "integral" n 200 width 700 height 400} :as options}]
  (let [curves (if (fn? fs) [["f" fs]] fs)
        [[_ f1] [_ f2]] curves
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
  `:points` (`[x y]` pairs drawn in every facet), `:residuals?` (grey segments from the points to the first curve of
  the facet), `:y-domain`, `:log-y?` (a logarithmic y axis, positive values), `:n` (samples, 300), `:legend?`, `:title`,
  `:x`, `:y`, `:width` (default 1000), `:height` (default: 260 per row, at most 800)."
  [facets {:keys [domain domains truth points facet-points residuals? free-y? columns n legend? width height]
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
  "The plot map `plot` rendered at `size` x `size` and written as a JPEG of `quality` (0-1) to a temporary file, as an
  image value: Clay copies the file to the page's files."
  [plot ^long size ^double quality]
  (let [^BufferedImage img (plot/render-image plot {:width size :height size})
        rgb (BufferedImage. size size BufferedImage/TYPE_INT_RGB)
        g (.createGraphics rgb)
        ^ImageWriter writer (.next (ImageIO/getImageWritersByFormatName "jpeg"))
        param (doto (.getDefaultWriteParam writer)
                (.setCompressionMode ImageWriteParam/MODE_EXPLICIT)
                (.setCompressionQuality (float quality)))
        file (doto (File/createTempFile "fastmath-book-" ".jpg") (.deleteOnExit))]
    (.setColor g Color/WHITE)
    (.fillRect g 0 0 size size)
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
                                size quality)
                    (str title ": no finite values"))))]
    (kind/hiccup
     (into [:table {:style "width:100%;table-layout:fixed"}]
           (for [row (partition-all columns panels)]
             (into [:tr] (for [p row] [:td {:style "padding:2px"} (panel p)])))))))
