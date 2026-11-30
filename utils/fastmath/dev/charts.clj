(ns fastmath.dev.charts
  "Chart (cljplot2) helpers for Clay notebooks."
  (:require [fastmath.core :as m]
            [fastmath.complex :as cplx]
            [fastmath.vector :as v]
            
            [cljplot2.core :as plot]
            [cljplot2.chart :as chart]
            [cljplot2.data.field :as field]))

(set! *warn-on-reflection* true)
(set! *unchecked-math* :warn-on-boxed)

;; # Complex numbers

;; ## Complex grid mapping as lines - adaptive sampling, breaks at poles

(defn- refined
  "Image points of segment p..q (q excluded), halved until an image step is below tol;
  a step still long at max depth is a jump (a pole) - it ends the piece with a nil point."
  [f [p q] ^double tol ^long depth]
  (let [fp (f p)
        fq (f q)
        d (v/dist fp fq)]
    (cond
      (and (m/valid-double? d) (m/< d tol)) [fp]
      (zero? depth) [fp (cplx/complex (fp 0) ##NaN)]
      :else (let [mid (cplx/scale (cplx/add p q) 0.5)]
              (concat (refined f [p mid] tol (dec depth)) (refined f [mid q] tol (dec depth)))))))

(defn- grid-rows
  "Rows {:x :y :line} of f's image of a grid of n lines per direction over [lo hi]^2."
  ([f] (grid-rows f nil))
  ([f {:keys [^long n ^double lo ^double hi ^long segments ^double tol ^long depth]
       :or {n 50 lo m/-PI hi m/PI segments 64 tol 0.02 depth 8}}]
   (let [ts (m/slice-range lo hi n)
         ss (m/slice-range lo hi (inc segments))
         lines (concat (for [y ts] (mapv (fn [x] (cplx/complex x y)) ss))
                       (for [x ts] (mapv (fn [y] (cplx/complex x y)) ss)))]
     (for [[id pts] (map-indexed vector lines)
           [x y] (conj (vec (mapcat (fn [pq] (refined f pq tol depth)) (partition 2 1 pts)))
                       (f (peek pts)))]
       {:x x :y y :line id}))))

(defn- ->domain3d
  [f] (fn [z] (let [r (f z)] [(cplx/abs r) (cplx/arg r)])))

(defn complex-chart-2d
  ([f title] (complex-chart-2d f title nil))
  ([f title {:keys [domain]
             :or {domain {:x [-4.0 4.0] :y [-4.0 4.0]}}}]
   (plot/render-image
    (plot/arrange [{:charts [(chart/field {:pixel-color (field/domain-color f)
                                           :domain domain :antialias true})]
                    :labels {:title "domain colouring" :x "Re(z)" :y "Im(z)"}}
                   {:data (grid-rows f)
                    :mapping {:x :x :y :y :group :line}
                    :charts [(chart/line {:order :data :line-width 0.5})]
                    :scales {:x {:domain (:x domain)} :y {:domain (:y domain)}}
                    :labels {:title "z-plane transformation" :x "Re(z)" :y :none}}]
                  {:columns 2 :title title})
    {:width 800 :height 400})))

(defn complex-chart-3d
  ([f title] (complex-chart-3d f title nil))
  ([f title {:keys [domain]}]
   (let [domain (merge {:x [-4.0 4.0] :y [-4.0 4.0]} domain)]
     (plot/render-image {:charts [(chart/surface {:f (->domain3d f)
                                                  :domain domain
                                                  :view {:distance 0.2 :elevation 15 :azimuth 20}
                                                  :n 200})]
                         :scales {:color {:range (plot/gradient :rainbow)}}
                         :labels {:x "Re(z)" :y "Im(z)" :z "|z|" :color "arg(z)" :title title}}
                        {:width 800 :height 800}))))

(comment
  (complex-chart-2d cplx/sqrt1z "sqrt(1-z^2)")
  (complex-chart-3d cplx/sqrt1z "sqrt(1-z^2)")
  )

