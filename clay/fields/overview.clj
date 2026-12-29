^:kindly/hide-code
(ns fields.overview
  (:require [fastmath.fields :as f]
            [fastmath.random :as r]
            [fastmath.vector :as v]
            [fastmath.core :as m]
            [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.charts :as charts]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.fields)

;; # Vector fields {.unnumbered}

;; A vector field maps a point of the plane to another point. `fastmath.fields` holds a few hundred of them, the
;; variations of fractal flames, for generative art: distorting images, warping functions, drawing flames. This page
;; covers:
;;
;; * **Creating a field**: a field by name, its scale and parameters, and the lists of names.
;; * **Parameters and seeding**: random parameters that can be reproduced, and the three kinds of fields.
;; * **Derived vector fields**: derivatives, sums, products and compositions of fields.
;; * **Scalar fields**: divergence, curl, Jacobian, magnitude and angles of a field.
;; * **Combinations**: fields built from a tree of variations and operations, at random or from a map.
;; * **Use cases**: a reproducible random field and a warped function.
;;
;; The gallery shows every field, in alphabetical order:
;;
;; * [acosech - blurlinear](fields.gallery_01.html),
;; * [blurpixelize - circular](fields.gallery_02.html),
;; * [circular2 - curl](fields.gallery_03.html),
;; * [curve - erotate](fields.gallery_04.html),
;; * [escale - glynnia](fields.gallery_05.html),
;; * [glynnia3 - intersection](fields.gallery_06.html),
;; * [inverted-julia - logapo](fields.gallery_07.html),
;; * [logdb - pdj](fields.gallery_08.html),
;; * [perlin - rectangles](fields.gallery_09.html),
;; * [rhodonea - sintrange](fields.gallery_10.html),
;; * [sinusgrid - swirl](fields.gallery_11.html),
;; * [swirl3 - vogel](fields.gallery_12.html),
;; * [voron - zsymmetry](fields.gallery_13.html),
;; * [patterns](fields.patterns.html).
;;
;; The names and formulas follow the fractal flame programs JWildfire and flam3. The implementations are ports kept
;; as they are; their output may differ from JWildfire for some variations.

(require '[fastmath.fields :as f]
         '[fastmath.random :as r]
         '[fastmath.vector :as v])

;; ## Creating a field

(book/defined-functions "Creating a field"
                        [["create" '[field parametrization]]
                         ["names" '[fields-list fields-list-random fields-list-not-random fields-map]]])

;; A field is a function from a `Vec2` to a `Vec2`. Most fields of the flame programs take parameters; their scale,
;; `amount`, usually multiplies the result.
;;
;; * `(field k)`, `(field k amount)`, `(field k amount params)` - the field named `k`; returns a function of a `Vec2`.
;; * `(parametrization k)`, `(parametrization k params)` - the parameters of `k`, the missing ones drawn at random; returns a map.
;;
;; The names:
;;
;; * `fields-list` - every name, a vector of keywords,
;; * `fields-list-random` - the fields drawing random numbers at every call (random and pattern kinds),
;; * `fields-list-not-random` - the deterministic fields,
;; * `fields-map` - the names by kind: `:regular`, `:random`, `:pattern`.

(book/parameters [{:name "`k`" :meaning "the name of the field" :values "a keyword of `fields-list`; an unknown name throws `ex-info` with `{:field k}`"}
                  {:name "`amount`" :meaning "the scale of the field" :values "a double, default `1.0`"}
                  {:name "`params`" :meaning "the parameters" :values "a map; missing keys and keys with `nil` are drawn at random; `:rng` - the generator of the draws, a fresh one when missing"}])

(def swirl (f/field :swirl))

(swirl (v/vec2 1.0 0.5))

(book/examples
 ((f/field :sinusoidal) (v/vec2 1.0 0.5))
 ((f/field :sinusoidal 2.0) (v/vec2 1.0 0.5))
 (f/parametrization :julian {:rng (r/rng :mersenne 42)})
 (f/parametrization :julian {:power 3 :rng (r/rng :mersenne 42)})
 (f/parametrization :sinusoidal)
 (count f/fields-list)
 (take 5 f/fields-list-not-random))

;; The images of the book push points drawn uniformly over the square $[-3, 3]^2$ through a field and show the
;; density of the results, on a logarithmic scale, over the range where 99% of them land:

(def julian-params (f/parametrization :julian {:power 3 :rng (r/rng :mersenne 42)}))

^:kindly/hide-code
(charts/field-gallery [["sinusoidal" (f/field :sinusoidal)]
                       ["swirl" swirl]
                       ["julian, power 3" (f/field :julian 1.0 julian-params)]]
                      {:seed 42})

;; ## Parameters and seeding

;; `parametrization` draws every missing parameter. With a seeded generator in `:rng` the same seed gives the same
;; parameters, so a random field can be recreated from its name and seed:

(def popcorn-params (f/parametrization :popcorn {:rng (r/rng :mersenne 7)}))

popcorn-params

(= popcorn-params (f/parametrization :popcorn {:rng (r/rng :mersenne 7)}))

;; `field` completes its parameters the same way. When all parameters are given, nothing is drawn, so the map alone
;; recreates the field:

(= ((f/field :popcorn 1.0 popcorn-params) (v/vec2 0.5 0.5))
   ((f/field :popcorn 1.0 popcorn-params) (v/vec2 0.5 0.5)))

;; #### Three kinds

;; The fields come in three kinds:
;;
;; * regular - deterministic: the same point always gives the same result,
;; * random - each call draws random numbers, e.g. `:blur` returns a random point of the unit disc,
;; * pattern - generators of shapes, most of them ignore the input point and draw a random point of the shape.
;;
;; Random and pattern fields draw from the shared generator of `fastmath.random`: reseed it with `r/set-seed!` for a
;; repeatable sequence.

(book/table ["kind" "fields"]
            (for [[kind ks] f/fields-map] [(name kind) (count ks)]))

(r/set-seed! 1)
(def blur-once ((f/field :blur) (v/vec2 0.0 0.0)))
(r/set-seed! 1)
(= blur-once ((f/field :blur) (v/vec2 0.0 0.0)))

;; ## Derived vector fields

(book/defined-functions "Derived vector fields"
                        [["derivatives" '[derivative grad-x grad-y]]
                         ["arithmetic" '[sum multiplication composition scalar->vector-field]]])

;; New fields from one or two fields $F$, $G$:
;;
;; * `(derivative f)`, `(derivative f h)`, `(derivative f amount h)` - $\partial F/\partial x + \partial F/\partial y$, the field's change along $[1, 1]$; returns a field.
;; * `(grad-x f ...)`, `(grad-y f ...)` - $\partial F/\partial x$ and $\partial F/\partial y$, same arities; return a field.
;; * `(sum f1 f2)`, `(sum f1 f2 amount)` - $a\,(F + G)$; returns a field.
;; * `(multiplication f1 f2 ...)` - $a\,(F_x G_x, F_y G_y)$, element by element; returns a field.
;; * `(composition f1 f2 ...)` - $a\,F(G(v))$; returns a field.
;; * `(scalar->vector-field scalar f)`, `(scalar->vector-field scalar f1 f2)` - $(s(F(v)), s(v))$ and $(s(F(v)), s(G(v)))$ for a function $s$ of a vector; returns a field.
;;
;; The derivatives are forward differences with the step $h$:
;;
;; $$\frac{\partial F}{\partial x} \approx \frac{F(x + h, y) - F(x, y)}{h}$$

(book/parameters [{:name "`f`, `f1`, `f2`" :meaning "the fields $F$, $G$" :values "functions of a `Vec2` returning a `Vec2`"}
                  {:name "`amount`" :meaning "the scale $a$ of the result" :values "a double, default `1.0`"}
                  {:name "`h`" :meaning "the step of the differences" :values "a positive double, default `1.0e-6`"}
                  {:name "`scalar`" :meaning "the function $s$" :values "a function of a `Vec2` returning a double, e.g. `v/heading`"}])

(def sinusoidal (f/field :sinusoidal))

(book/examples
 ((f/derivative sinusoidal) (v/vec2 0.0 0.0))
 ((f/grad-x sinusoidal) (v/vec2 0.0 0.0))
 ((f/grad-y sinusoidal) (v/vec2 0.0 0.0))
 ((f/sum sinusoidal swirl) (v/vec2 1.0 0.5))
 ((f/multiplication sinusoidal swirl) (v/vec2 1.0 0.5))
 ((f/composition sinusoidal swirl) (v/vec2 1.0 0.5))
 ((f/scalar->vector-field v/heading sinusoidal swirl) (v/vec2 1.0 0.5)))

;; Composition applies the second field first: the sinusoidal field folds the plane into a square, which the swirl or
;; the heart then moves:

^:kindly/hide-code
(charts/field-gallery [["swirl of sinusoidal" (f/composition swirl sinusoidal)]
                       ["heart of sinusoidal" (f/composition (f/field :heart) sinusoidal)]
                       ["sum of sinusoidal and swirl, amount 0.5" (f/sum sinusoidal swirl 0.5)]]
                      {:seed 42})

;; ## Scalar fields

(book/defined-functions "Scalar fields"
                        [["differential" '[divergence curl jacobian]]
                         ["vectors" '[magnitude heading cross dot angle-between]]])

;; Functions of a point returning a number, made from a field:
;;
;; * `(divergence f)`, `(divergence f h)` - $\partial F_x/\partial x + \partial F_y/\partial y$, the local expansion of the field; returns a function of a `Vec2`.
;; * `(curl f)`, `(curl f h)` - $\partial F_y/\partial x - \partial F_x/\partial y$, the local rotation, positive counterclockwise; returns a function of a `Vec2`.
;; * `(jacobian f)`, `(jacobian f h)` - the determinant of the Jacobian matrix, the local change of area; returns a function of a `Vec2`.
;; * `(magnitude f)`, `(heading f)` - the length and the angle of $F(v)$; return a function of a `Vec2`.
;; * `(cross f)`, `(dot f)`, `(angle-between f)` - the cross product, dot product and angle of $F(v)$ and $v$; with two fields `(cross f1 f2)` ... of $F(v)$ and $G(v)$; return a function of a `Vec2`.

(book/parameters [{:name "`f`, `f1`, `f2`" :meaning "the fields $F$, $G$" :values "functions of a `Vec2` returning a `Vec2`"}
                  {:name "`h`" :meaning "the step of the differences" :values "a positive double, default `1.0e-6`"}])

(def rotation (fn [p] (v/vec2 (- (p 1)) (p 0))))

(book/examples
 ((f/curl rotation) (v/vec2 0.3 0.2))
 ((f/divergence rotation) (v/vec2 0.3 0.2))
 ((f/jacobian swirl) (v/vec2 1.0 0.5))
 ((f/magnitude swirl) (v/vec2 1.0 0.5))
 ((f/heading swirl) (v/vec2 1.0 0.5))
 ((f/cross swirl) (v/vec2 1.0 0.5))
 ((f/dot swirl) (v/vec2 1.0 0.5))
 ((f/angle-between swirl) (v/vec2 1.0 0.5)))

;; The divergence and the curl of three fields over $[-2, 2]^2$. Red marks expansion (divergence) or counterclockwise
;; rotation (curl), blue contraction or clockwise rotation:

(def spiral (f/field :spiral))
(def cosine (f/field :cosine))
(def ex (f/field :ex))

(def scalar-maps
  [["divergence of spiral" (f/divergence spiral)]
   ["divergence of cosine" (f/divergence cosine)]
   ["divergence of ex" (f/divergence ex)]
   ["curl of spiral" (f/curl spiral)]
   ["curl of cosine" (f/curl cosine)]
   ["curl of ex" (f/curl ex)]])

^:kindly/hide-code
(charts/field-panels (for [[label sf] scalar-maps] [label (fn [[x y]] (sf (v/vec2 x y)))])
                     {:domain {:x [-2 2] :y [-2 2]} :columns 3 :n 150 :diverging? true :colour-domain [-4 4]
                      :value "value" :x "$x$" :y "$y$" :title "Divergence and curl of spiral, cosine and ex, clipped to [-4, 4]"})

;; ## Combinations

(book/defined-functions "Combinations"
                        [["build" '[combine]]
                         ["random" '[random-configuration randomize-configuration random-field *skip-random-fields*]]])

;; A combination is a tree of variations joined by operations, written as a map:
;;
;; * `{:type :variation :name k :amount a :config params}` - the field `(field k a params)`,
;; * `{:type :operation :name op :amount a :var1 tree1 :var2 tree2}` - two trees joined by `op`: `:add` (`sum`), `:mult` (`multiplication`), `:comp` (`composition`), `:angles` (`scalar->vector-field` of the headings),
;; * `{:type :operation :name :derivative :amount a :var tree :step h}` - the `derivative` of a tree (`:deriv` works too).
;;
;; Functions:
;;
;; * `(combine tree)` - the field of the tree; `(combine)` a random one; returns a field.
;; * `(random-configuration)`, `(random-configuration depth)`, `(random-configuration depth tree)`, `(random-configuration depth tree rng)` - a random tree with `depth` operations on top of `tree`; returns a map.
;; * `(randomize-configuration tree)`, `(randomize-configuration tree rng)` - new amounts and parameters for the same tree; returns a map.
;; * `(random-field)`, `(random-field depth)`, `(random-field depth rng)` - `combine` of a random tree; returns a field.
;; * `*skip-random-fields*` - bound to true, the random trees use deterministic fields only.

(book/parameters [{:name "`tree`" :meaning "a configuration" :values "a map as above; an unknown operation throws `ex-info` with `{:operation op}`"}
                  {:name "`depth`" :meaning "the number of operations to add" :values "a non-negative long, or `nil` for a random one from 0 to 4"}
                  {:name "`rng`" :meaning "the generator of every draw" :values "a generator of `fastmath.random`; a fresh one when missing"}])

(def tree {:type :operation :name :comp :amount 1.0
           :var1 {:type :variation :name :sinusoidal :amount 1.0 :config {}}
           :var2 {:type :variation :name :julian :amount 1.0 :config julian-params}})

(book/examples
 ((f/combine tree) (v/vec2 1.0 0.5))
 (:name (f/random-configuration 0 nil (r/rng :mersenne 1)))
 ((f/random-field 2 (r/rng :mersenne 5)) (v/vec2 1.0 0.5)))

(binding [f/*skip-random-fields* true]
  (f/random-configuration 1 nil (r/rng :mersenne 3)))

;; ## Use cases

;; #### A reproducible random field

;; Draw random combinations until one looks good, and keep its seed:
;;
;; 1. Draw a tree with a seeded generator; the seed alone recreates it.
;; 2. Build the field with `combine`.
;; 3. Draw it; random fields inside need the shared generator reseeded too (the gallery preset does it).

(defn random-tree [seed]
  (binding [f/*skip-random-fields* true]
    (f/random-configuration 2 nil (r/rng :mersenne seed))))

(= (random-tree 11) (random-tree 11))

^:kindly/hide-code
(charts/field-gallery (for [seed [11 12 13]] [(str "random tree, seed " seed) (f/combine (random-tree seed))])
                      {:seed 42})

;; #### Warping a function

;; A field distorts any function of the plane: evaluate the function at the moved point. The stripes $\sin(4x)$
;; warped by the swirl and by the spherical field (the inversion in the unit circle):

(defn stripes [p] (m/sin (* 4.0 (p 0))))

(def warped [["stripes" stripes]
             ["warped by swirl" (comp stripes swirl)]
             ["warped by spherical" (comp stripes (f/field :spherical))]])

^:kindly/hide-code
(charts/field-panels (for [[label g] warped] [label (fn [[x y]] (g (v/vec2 x y)))])
                     {:domain {:x [-2 2] :y [-2 2]} :n 150 :diverging? true :value "value" :x "$x$" :y "$y$"
                      :title "sin(4x) evaluated at the points moved by a field"})

;; ## Reference

(reference/reference)
