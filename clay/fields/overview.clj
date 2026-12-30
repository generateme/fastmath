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
;; * [Creating a field](#creating-a-field): a field by name, its scale and parameters, and the lists of names.
;; * [Parameters and seeding](#parameters-and-seeding): reproducible parameters and random values, and the three kinds of fields.
;; * [Derived vector fields](#derived-vector-fields): derivatives, sums, products, compositions, and fields built from a scalar function.
;; * [Scalar fields](#scalar-fields): divergence, curl, Jacobian, magnitude, angle, cross and dot products.
;; * [Combinations](#combinations): fields built from a tree of variations and operations, at random or from a map.
;; * [Use cases](#use-cases): a reproducible random field and a warped function.
;;
;; The gallery shows every field except the two aliases `:asinh` and `:atanh` (of `:arcsinh` and `:arctanh`), in
;; alphabetical order:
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

;; A field is a function from a `Vec2` to a `Vec2`, created by name. Most fields of the flame programs take
;; parameters, and their scale `amount` usually multiplies the result.
;;
;; * `(field k)` - the field named `k` with scale 1 and random parameters; returns a function of a `Vec2`.
;; * `(field k amount)` - the same with the scale `amount`; returns a function of a `Vec2`.
;; * `(field k amount params)` - the same with the parameters `params`; returns a function of a `Vec2`.
;; * `(parametrization k)` - random parameters of `k`; returns a map.
;; * `(parametrization k params)` - `params` with the missing parameters drawn at random; returns a map.
;;
;; The names:
;;
;; * `fields-list` - every name, a vector of keywords,
;; * `fields-list-random` - the fields drawing random values at every call (random and pattern kinds),
;; * `fields-list-not-random` - the deterministic fields,
;; * `fields-map` - the names by kind: `:regular`, `:random`, `:pattern`.

(book/parameters [{:name "`k`" :meaning "the name of the field" :values "a keyword of `fields-list`; an unknown name throws `ex-info` with `{:field k}`"}
                  {:name "`amount`" :meaning "the scale of the field" :values "a double, default `1.0`"}
                  {:name "`params`" :meaning "the parameters" :values "a map; missing keys and keys with `nil` are drawn at random; `:rng` - the generator of the field (draws and random values at call time), a fresh one when missing"}])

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

;; The scale multiplies the result of the sinusoidal field:

(= (v/mult ((f/field :sinusoidal) (v/vec2 1.0 0.5)) 2.0)
   ((f/field :sinusoidal 2.0) (v/vec2 1.0 0.5)))

;; An unknown name throws:

(try (f/field :no-such-field)
     (catch clojure.lang.ExceptionInfo e (ex-data e)))

;; The images of the book push points drawn uniformly over the square $[-3, 3]^2$ through a field and show the
;; density of the results on a logarithmic scale. Each axis shows the range between the 2% and 98% quantiles of the
;; results widened by a quarter of its width, but not past the 0.5% and 99.5% quantiles, so far outliers don't squeeze
;; the image. Three fields:

(def sinusoidal (f/field :sinusoidal))
(def julian-3 (f/field :julian 1.0 {:power 3 :rng (r/rng :mersenne 42)}))

^:kindly/hide-code
(charts/field-gallery [["sinusoidal" sinusoidal] ["swirl" swirl] ["julian, power 3" julian-3]] {:seed 42})

;; ## Parameters and seeding

;; `parametrization` draws every missing parameter with the generator in `:rng`. The same seed gives the same
;; parameters, so a field can be recreated from its name and seed:

(def popcorn-params (f/parametrization :popcorn {:rng (r/rng :mersenne 7)}))

popcorn-params

(= popcorn-params (f/parametrization :popcorn {:rng (r/rng :mersenne 7)}))

;; Given parameters are kept and a key with `nil` is drawn:

(f/parametrization :julian {:power 3 :dist nil :rng (r/rng :mersenne 42)})

;; When all parameters are given, nothing is drawn, so the map alone recreates the parameters:

(= popcorn-params (f/parametrization :popcorn popcorn-params))

;; #### Three kinds

;; The fields come in three kinds:
;;
;; * regular - deterministic: the same point always gives the same result,
;; * random - each call draws random values, e.g. `:blur` returns a random point of the unit disc,
;; * [pattern](fields.patterns.html) - generators of shapes, most of them ignore the input point and draw a random point of the shape.

(book/table ["kind" "fields"]
            (for [[kind ks] f/fields-map] [(name kind) (count ks)]))

;; `field` draws the random values of random and pattern fields with the generator of `:rng`, the one that draws its
;; missing parameters. A field created with the same seed gives the same sequence of results:

(defn blur-samples [seed]
  (let [blur (f/field :blur 1.0 {:rng (r/rng :mersenne seed)})]
    (mapv (fn [_] (blur (v/vec2 0.0 0.0))) (range 3))))

(blur-samples 1)

(= (blur-samples 1) (blur-samples 1))

;; Fields with a `:seed` parameter (`:brownian`, `:arctruchet`, `:triantruchet`, `:dlawf`) also keep state between
;; calls: their results depend on the order of the calls, so recreate the field to repeat them.

;; ## Derived vector fields

(book/defined-functions "Derived vector fields"
                        [["derivatives" '[derivative grad-x grad-y]]
                         ["arithmetic" '[sum multiplication composition scalar->vector-field]]])

;; New fields from one or two fields $F$, $G$: their rates of change, sums, products and compositions. They build
;; flows (a derivative as a velocity field) and mix variations, as the flame programs do.
;;
;; * `(derivative f)`, `(derivative f h)`, `(derivative f amount h)` - the change of the field along $[1, 1]$; returns a field.
;; * `(grad-x f)`, `(grad-x f h)`, `(grad-x f amount h)` - the partial derivative in $x$; returns a field.
;; * `(grad-y f)`, `(grad-y f h)`, `(grad-y f amount h)` - the partial derivative in $y$; returns a field.
;; * `(sum f1 f2)`, `(sum f1 f2 amount)` - the scaled sum; returns a field.
;; * `(multiplication f1 f2)`, `(multiplication f1 f2 amount)` - the scaled product, coordinate by coordinate; returns a field.
;; * `(composition f1 f2)`, `(composition f1 f2 amount)` - the scaled composition, `f2` applied first; returns a field.
;; * `(scalar->vector-field scalar f)` - the field of a scalar function of $F(v)$ and of $v$; returns a field.
;; * `(scalar->vector-field scalar f1 f2)` - the field of a scalar function of $F(v)$ and of $G(v)$; returns a field.
;;
;; The partial derivatives are forward differences with the step $h$:
;;
;; $$\frac{\partial F}{\partial x} \approx \frac{F(x + h, y) - F(x, y)}{h}$$
;;
;; `derivative` steps along both axes at once, which approximates the sum of the partial derivatives:
;;
;; $$\frac{F(x + h, y + h) - F(x, y)}{h} \approx \frac{\partial F}{\partial x} + \frac{\partial F}{\partial y}$$
;;
;; The arithmetic with the scale $a$:
;;
;; $$\operatorname{sum}(v) = a\,(F(v) + G(v))$$
;;
;; $$\operatorname{multiplication}(v) = a\,(F_x(v)\,G_x(v),\ F_y(v)\,G_y(v))$$
;;
;; $$\operatorname{composition}(v) = a\,F(G(v))$$
;;
;; $$\operatorname{scalar \to vector}(v) = (s(F(v)),\ s(v)) \quad \text{or} \quad (s(F(v)),\ s(G(v)))$$

(book/parameters [{:name "`f`, `f1`, `f2`" :meaning "the fields $F$, $G$" :values "functions of a `Vec2` returning a `Vec2`"}
                  {:name "`amount`" :meaning "the scale $a$ of the result" :values "a double, default `1.0`"}
                  {:name "`h`" :meaning "the step of the differences" :values "a positive double, default `1.0e-6`"}
                  {:name "`scalar`" :meaning "the function $s$" :values "a function of a `Vec2` returning a double, e.g. `v/heading`"}])

(book/examples
 ((f/derivative sinusoidal) (v/vec2 0.0 0.0))
 ((f/grad-x sinusoidal) (v/vec2 0.0 0.0))
 ((f/grad-y sinusoidal) (v/vec2 0.0 0.0))
 ((f/sum sinusoidal swirl) (v/vec2 1.0 0.5))
 ((f/multiplication sinusoidal swirl) (v/vec2 1.0 0.5))
 ((f/composition sinusoidal swirl) (v/vec2 1.0 0.5))
 ((f/scalar->vector-field v/heading sinusoidal) (v/vec2 1.0 0.5))
 ((f/scalar->vector-field v/heading sinusoidal swirl) (v/vec2 1.0 0.5)))

;; The derivative of the sinusoidal field at $(x, y)$ is $(\cos x, \cos y)$. A larger step $h$ moves the difference
;; away from it, and `amount` scales it:

(def derivative-at-1 [((f/derivative sinusoidal) (v/vec2 1.0 1.0))
                      ((f/derivative sinusoidal 0.1) (v/vec2 1.0 1.0))
                      ((f/derivative sinusoidal 2.0 1.0e-6) (v/vec2 1.0 1.0))
                      (v/vec2 (m/cos 1.0) (m/cos 1.0))])

derivative-at-1

;; The scale works the same for the product and the composition:

[((f/multiplication sinusoidal swirl 0.5) (v/vec2 1.0 0.5))
 ((f/composition sinusoidal swirl 0.5) (v/vec2 1.0 0.5))]

;; Composition applies the second field first: the sinusoidal field folds the plane into a square, which the swirl or
;; the heart then moves. The third image is the sum of the sinusoidal field and the swirl, halved:

(def swirl-of-sinusoidal (f/composition swirl sinusoidal))
(def heart-of-sinusoidal (f/composition (f/field :heart) sinusoidal))
(def sinusoidal-plus-swirl (f/sum sinusoidal swirl 0.5))

^:kindly/hide-code
(charts/field-gallery [["swirl of sinusoidal" swirl-of-sinusoidal]
                       ["heart of sinusoidal" heart-of-sinusoidal]
                       ["sum of sinusoidal and swirl, amount 0.5" sinusoidal-plus-swirl]]
                      {:seed 42})

;; ## Scalar fields

(book/defined-functions "Scalar fields"
                        [["differential" '[divergence curl jacobian]]
                         ["vectors" '[magnitude heading cross dot angle-between]]])

;; Functions of a point returning a number, made from a field: where it expands or contracts, where it rotates, how
;; it changes areas, and the length and the direction of its vectors. They are maps to colour an image by a field.
;;
;; * `(divergence f)`, `(divergence f h)` - the local expansion of the field; returns a function of a `Vec2`.
;; * `(curl f)`, `(curl f h)` - the local rotation, positive counterclockwise; returns a function of a `Vec2`.
;; * `(jacobian f)`, `(jacobian f h)` - the determinant of the Jacobian matrix, the local change of area; returns a function of a `Vec2`.
;; * `(magnitude f)` - the length of $F(v)$; returns a function of a `Vec2`.
;; * `(heading f)` - the angle of $F(v)$; returns a function of a `Vec2`.
;; * `(cross f)` - the cross product of $F(v)$ and $v$; returns a function of a `Vec2`.
;; * `(cross f1 f2)` - the cross product of $F(v)$ and $G(v)$; returns a function of a `Vec2`.
;; * `(dot f)`, `(dot f1 f2)` - the dot product, of the same pairs; returns a function of a `Vec2`.
;; * `(angle-between f)`, `(angle-between f1 f2)` - the angle between the vectors, of the same pairs; returns a function of a `Vec2`.
;;
;; With the partial derivatives of the coordinates $F_x$, $F_y$:
;;
;; $$\operatorname{div} F = \frac{\partial F_x}{\partial x} + \frac{\partial F_y}{\partial y}$$
;;
;; $$\operatorname{curl} F = \frac{\partial F_y}{\partial x} - \frac{\partial F_x}{\partial y}$$
;;
;; $$\det J_F = \frac{\partial F_x}{\partial x}\,\frac{\partial F_y}{\partial y} - \frac{\partial F_x}{\partial y}\,\frac{\partial F_y}{\partial x}$$

(book/parameters [{:name "`f`, `f1`, `f2`" :meaning "the fields $F$, $G$" :values "functions of a `Vec2` returning a `Vec2`"}
                  {:name "`h`" :meaning "the step of the differences" :values "a positive double, default `1.0e-6`"}])

(book/examples
 ((f/jacobian swirl) (v/vec2 1.0 0.5))
 ((f/magnitude swirl) (v/vec2 1.0 0.5))
 ((f/heading swirl) (v/vec2 1.0 0.5))
 ((f/cross swirl) (v/vec2 1.0 0.5))
 ((f/cross swirl sinusoidal) (v/vec2 1.0 0.5))
 ((f/dot swirl) (v/vec2 1.0 0.5))
 ((f/dot swirl sinusoidal) (v/vec2 1.0 0.5))
 ((f/angle-between swirl) (v/vec2 1.0 0.5))
 ((f/angle-between swirl sinusoidal) (v/vec2 1.0 0.5)))

;; The rotation $(x, y) \mapsto (-y, x)$ turns the plane counterclockwise without stretching it: its curl is 2 and
;; its divergence 0. The scaling $(x, y) \mapsto (2x, 2y)$ expands it: divergence 4, curl 0:

(def rotation (fn [p] (v/vec2 (- (p 1)) (p 0))))
(def scaling (fn [p] (v/mult p 2.0)))

[((f/curl rotation) (v/vec2 0.3 0.2)) ((f/divergence rotation) (v/vec2 0.3 0.2))
 ((f/curl scaling) (v/vec2 0.3 0.2)) ((f/divergence scaling) (v/vec2 0.3 0.2))]

;; The swirl keeps areas, so its Jacobian is 1; the forward differences with $h = 10^{-6}$ are off in the sixth
;; decimal, a larger step moves them further:

[((f/jacobian swirl) (v/vec2 1.0 0.5)) ((f/jacobian swirl 1.0e-3) (v/vec2 1.0 0.5))]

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

;; A combination builds one field from several variations and operations, written as a tree of maps, so a random
;; design can be stored, changed and rebuilt. A node is one of:
;;
;; * `{:type :variation :name k :amount a :config params}` - the field `(field k a params)`,
;; * `{:type :operation :name op :amount a :var1 tree1 :var2 tree2}` - two trees joined by `op`,
;; * `{:type :operation :name :derivative :amount a :var tree :step h}` - the `derivative` of a tree (`:deriv` works too).
;;
;; The operations `op`:
;;
;; * `:add` - `sum`,
;; * `:mult` - `multiplication`,
;; * `:comp` - `composition`, `tree1` applied to the result of `tree2`,
;; * `:angles` - `scalar->vector-field` of the headings of both trees (the amount is unused).
;;
;; Functions:
;;
;; * `(combine tree)`, `(combine tree rng)` - the field of the tree, `rng` the generator of every variation without its own `:rng`; returns a field.
;; * `(combine)` - the field of a random tree; returns a field.
;; * `(random-configuration)`, `(random-configuration depth)`, `(random-configuration depth tree)`, `(random-configuration depth tree rng)` - a random tree: at most `depth` operations on top of `tree`, whose amounts and parameters are drawn again when an operation is added; returns a map.
;; * `(randomize-configuration tree)`, `(randomize-configuration tree rng)` - the same tree with new amounts and parameters; returns a map.
;; * `(random-field)`, `(random-field depth)`, `(random-field depth rng)` - the field of a random tree, `rng` also the generator of its fields; returns a field.
;; * `*skip-random-fields*` - bound to true, random trees use deterministic fields only.

(book/parameters [{:name "`tree`" :meaning "a configuration" :values "a map as above; for `random-configuration` also `nil` - a random variation; an unknown operation throws `ex-info` with `{:operation op}`"}
                  {:name "`depth`" :meaning "the largest number of operations to add (each step adds one with probability 0.9)" :values "a non-negative long, or `nil` for a random one from 0 to 4"}
                  {:name "`rng`" :meaning "the generator of every draw" :values "a generator of `fastmath.random`; a fresh one when missing"}])

;; A tree of two regular fields, the composition of the sinusoidal field and the swirl:

(def leaf-sinusoidal {:type :variation :name :sinusoidal :amount 1.0 :config {}})
(def leaf-swirl {:type :variation :name :swirl :amount 1.0 :config {}})

(def tree {:type :operation :name :comp :amount 1.0 :var1 leaf-sinusoidal :var2 leaf-swirl})

(book/examples
 ((f/combine tree) (v/vec2 1.0 0.5))
 ((f/combine (assoc tree :name :add :amount 0.5)) (v/vec2 1.0 0.5))
 ((f/combine (assoc tree :name :mult)) (v/vec2 1.0 0.5))
 ((f/combine (assoc tree :name :angles)) (v/vec2 1.0 0.5))
 ((f/combine {:type :operation :name :derivative :amount 1.0 :step 1.0e-6 :var leaf-sinusoidal}) (v/vec2 0.0 0.0))
 (fn? (f/combine)))

;; The tree of `:comp` is `composition`:

(= ((f/combine tree) (v/vec2 1.0 0.5)) ((f/composition sinusoidal swirl) (v/vec2 1.0 0.5)))

;; `random-configuration` adds at most `depth` operations: a step adds none with probability 0.1. The number of
;; operations added to a single variation with `depth` 3, over 200 seeds:

(defn count-operations [tree]
  (if (= :operation (:type tree))
    (+ 1 (count-operations (or (:var tree) {})) (count-operations (or (:var1 tree) {})) (count-operations (or (:var2 tree) {})))
    0))

(frequencies (for [seed (range 200)]
               (count-operations (f/random-configuration 3 leaf-swirl (r/rng :mersenne seed)))))

;; With `depth` 0 the starting tree is returned as it is. Each added operation keeps its shape but draws its amounts
;; and parameters again, as `randomize-configuration` does. The parameters of a julian leaf, given, after one added
;; operation and after `randomize-configuration`:

(def julian-leaf {:type :variation :name :julian :amount 1.0 :config {:power 3 :dist 1.0}})

[(:config (f/random-configuration 0 julian-leaf (r/rng :mersenne 4)))
 (->> (f/random-configuration 1 julian-leaf (r/rng :mersenne 4))
      (tree-seq map? (fn [node] (keep node [:var :var1 :var2])))
      (filter (fn [node] (= :julian (:name node))))
      first
      :config)
 (:config (f/randomize-configuration julian-leaf (r/rng :mersenne 4)))]

;; With `*skip-random-fields*` the random trees use deterministic fields only:

(binding [f/*skip-random-fields* true]
  (every? (set f/fields-list-not-random)
          (for [seed (range 50)] (:name (f/random-configuration 0 nil (r/rng :mersenne seed))))))

;; A seeded `rng` makes `random-field` reproducible, also when its tree holds random fields:

(= ((f/random-field 2 (r/rng :mersenne 5)) (v/vec2 1.0 0.5))
   ((f/random-field 2 (r/rng :mersenne 5)) (v/vec2 1.0 0.5)))

;; ## Use cases

;; #### A reproducible random field

;; Draw random combinations until one looks good, and keep its seed:
;;
;; 1. Draw a tree with a seeded generator; the seed alone recreates it.
;; 2. Build the field with `combine` and the same generator, so the random fields of the tree repeat too.
;; 3. Draw it.

;; Step 1, a tree of at most two operations from a seed, as `random-tree`:

(defn random-tree [seed]
  (f/random-configuration 2 nil (r/rng :mersenne seed)))

(= (random-tree 11) (random-tree 11))

;; Step 2, the field of the tree, as `tree-field`:

(defn tree-field [seed]
  (f/combine (random-tree seed) (r/rng :mersenne seed)))

(def tree-fields (mapv tree-field [11 12 13]))

;; Step 3, the images:

^:kindly/hide-code
(charts/field-gallery (map (fn [seed fld] [(str "random tree, seed " seed) fld]) [11 12 13] tree-fields)
                      {:seed 42})

;; #### Warping a function

;; A field distorts any function of the plane: evaluate the function at the moved point.
;;
;; 1. Define a function of a point, here the stripes $\sin(4x)$ as `stripes`.
;; 2. Compose it with a field: `(comp stripes field)`.
;; 3. Draw the composed function.

;; Step 1:

(defn stripes [p] (m/sin (* 4.0 (p 0))))

;; Step 2, the stripes warped by the swirl and by the spherical field (the inversion in the unit circle):

(def warped [["stripes" stripes]
             ["warped by swirl" (comp stripes swirl)]
             ["warped by spherical" (comp stripes (f/field :spherical))]])

;; Step 3:

^:kindly/hide-code
(charts/field-panels (for [[label g] warped] [label (fn [[x y]] (g (v/vec2 x y)))])
                     {:domain {:x [-2 2] :y [-2 2]} :n 150 :diverging? true :value "value" :x "$x$" :y "$y$"
                      :title "sin(4x) evaluated at the points moved by a field"})

;; ## Reference

(reference/reference)
