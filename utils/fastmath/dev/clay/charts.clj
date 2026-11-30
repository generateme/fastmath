(ns fastmath.dev.clay.charts
  "cljplot2 chart presets of the fastmath book. Chapters call only these presets; each returns a `BufferedImage`
  (shown by Clay). New chart kinds belong in cljplot2, presets and wrappers here.

  Sizes: 700x400 by default (square 500x500 for the plane), smaller in a [[grid]], never above 1000x800.
  Labels are strings, `$...$` marks LaTeX (doubled backslashes in Clojure strings)."
  (:require [cljplot2.core :as plot]
            [cljplot2.chart :as chart]
            [cljplot2.data.field :as field]
            [fastmath.core :as m]
            [fastmath.complex :as cplx]
            [scicloj.kindly.v4.kind :as kind])
  (:import [fastmath.vector Vec2]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(def ^:private ^:const max-width 1000)
(def ^:private ^:const max-height 800)

(defn- render
  "Renders the plot map `plot` at `width` x `height`; a size above 1000x800 throws."
  [plot ^long width ^long height]
  (when (or (m/> width max-width) (m/> height max-height))
    (throw (ex-info (str "Book images are at most " max-width "x" max-height ", got " width "x" height)
                    {:width width :height height})))
  (plot/render-image plot {:width width :height height}))

(defn- labels
  [{:keys [title x y]}]
  (cond-> {}
    title (assoc :title title)
    x (assoc :x x)
    y (assoc :y y)))

(defn functions
  "Curves of functions of one double sampled over `:domain`.

  `fs` - a function, or a vector of `[label f]` pairs (a legend shows the labels). Options: `:domain` `[lo hi]`
  (required), `:y-domain` `[lo hi]` (clips the curves), `:log-y?` (logarithmic y axis), `:title`, `:x`, `:y` (axis
  labels), `:width` (700), `:height` (400)."
  ([fs] (functions fs {}))
  ([fs {:keys [domain y-domain log-y? width height] :or {width 700 height 400} :as options}]
   (let [labelled? (and (vector? fs) (vector? (first fs)))]
     (render (cond-> {:charts [(chart/function (cond-> {:f fs :domain domain}
                                                 labelled? (assoc :mapping {:color :function})))]
                      :labels (cond-> (labels options) labelled? (assoc :color ""))}
               (or y-domain log-y?) (assoc :scales {:y (cond-> {}
                                                         y-domain (assoc :domain y-domain)
                                                         log-y? (assoc :kind :log :formatter :power))}))
             width height))))

(defn family
  "Labelled functions of a family indexed by an integer, for [[functions]]: `[(format label-format i) (fn [x] (f i x))]`
  for each `i` of `indices`, e.g. `(family \"$T_%d$\" poly/eval-chebyshev-T (range 6))`."
  [label-format f indices]
  (mapv (fn [i] [(format label-format i) (fn [x] (f i x))]) indices))

(defn field
  "A scalar field `f` of a point `[x y]` over the rectangle `:domain` `{:x [lo hi] :y [lo hi]}`, coloured by value
  with a colour bar, antialiased. Options: `:title`, `:x`, `:y`, `:iso?` (equal axis scales, default true), `:width`
  (500), `:height` (500)."
  [f {:keys [domain iso? width height] :or {iso? true width 500 height 500} :as options}]
  (render (cond-> {:charts [(chart/field {:f f :domain domain :antialias true})]
                   :labels (labels options)}
            iso? (assoc :aspect :iso))
          width height))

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

(defn error-chart
  "Errors of functions against reference functions over `:domain`. `triples` - `[label f g]`, the error of `f`
  against the reference `g`: `|f - g|` (default), or `|f - g| / |g|` with `:relative? true`. Errors are drawn on a
  logarithmic axis (`:log-y?` default true) with a floor of 1e-17, so exact values stay visible. Other options as
  [[functions]]; `:y` defaults to the kind of error."
  [triples {:keys [relative? log-y?] :or {relative? false log-y? true} :as options}]
  (functions (mapv (fn [[label f g]]
                     [label (fn ^double [^double x]
                              (let [gx (double (g x))
                                    e (m/abs (m/- (double (f x)) gx))]
                                (m/max 1.0e-17 (if relative? (m// e (m/abs gx)) e))))])
                   triples)
             (merge {:y (if relative? "relative error" "absolute error")} options {:log-y? log-y?})))

(defn curve
  "A parametric curve `f` of `t` (returning `[x y]`) over `:t` `[lo hi]`, with optional `:points` (`[x y]` pairs drawn
  as dots joined by a dashed polygon, e.g. control points). Options: `:title`, `:x`, `:y`, `:iso?` (default true),
  `:width` (500), `:height` (500)."
  [f {:keys [t points iso? width height] :or {iso? true width 500 height 500} :as options}]
  (let [rows (map (fn [[x y]] {:x x :y y}) points)]
    (render (cond-> {:charts (cond-> [(chart/function {:parametric f :t t :line-width 2.5})]
                               (seq rows) (into [(chart/line {:data rows :mapping {:x :x :y :y} :order :data
                                                              :dash [4 4] :color [120 120 120]})
                                                 (chart/scatter {:data rows :mapping {:x :x :y :y} :size 9
                                                                 :color [120 120 120]})]))
                     :labels (labels options)}
              iso? (assoc :aspect :iso))
            width height)))

(defn grid
  "Images side by side in `cols` columns (Quarto layout); give the images a size that fits, e.g. 330 wide for 2
  columns, 220 for 3."
  [cols images]
  (kind/fragment
   (concat [(kind/md (str "::: {layout-ncol=" cols "}"))]
           images
           [(kind/md ":::")])))
