(ns fastmath.fields
  "Vector fields: functions from the plane to the plane, `Vec2` to `Vec2`, for generative art and flame fractals.

  Most fields are variations of fractal flames: the names and the formulas follow JWildfire and flam3. The implementations are ports, kept as they are; their outputs may differ from JWildfire for some variations.

  - Creation: [[field]] creates a field by name with an optional scale `amount` and parameters; [[parametrization]] draws the missing parameters. A seeded `:rng` makes the parameters and the random values of a field reproducible. [[fields-list]], [[fields-list-random]], [[fields-list-not-random]] and [[fields-map]] name the fields.
  - Derived vector fields: [[derivative]], [[grad-x]], [[grad-y]], [[sum]], [[multiplication]], [[composition]], [[scalar->vector-field]].
  - Scalar fields: [[jacobian]], [[divergence]], [[curl]], [[magnitude]], [[heading]], [[cross]], [[dot]], [[angle-between]].
  - Combinations: [[combine]] builds a field from a tree of variations and operations, [[random-configuration]] and [[randomize-configuration]] draw such trees, [[random-field]] combines a random one; [[*skip-random-fields*]] limits them to deterministic fields.

  The namespaces `fastmath.fields.a` to `fastmath.fields.z` hold the implementations and are not a public API: their builders expect the complete parameters with `:rng`, as [[field]] passes them."
  (:require [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.vector :as v]

            [fastmath.fields.a]
            [fastmath.fields.b]
            [fastmath.fields.c]
            [fastmath.fields.d]
            [fastmath.fields.e]
            [fastmath.fields.f]
            [fastmath.fields.g]
            [fastmath.fields.h]
            [fastmath.fields.i]
            [fastmath.fields.j]
            [fastmath.fields.k]
            [fastmath.fields.l]
            [fastmath.fields.m]
            [fastmath.fields.n]
            [fastmath.fields.o]
            [fastmath.fields.p]
            [fastmath.fields.q]
            [fastmath.fields.r]
            [fastmath.fields.s]
            [fastmath.fields.t]
            [fastmath.fields.u]
            [fastmath.fields.v]
            [fastmath.fields.w]
            [fastmath.fields.x]
            [fastmath.fields.y]
            [fastmath.fields.z])
  (:import [fastmath.vector Vec2]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

;; ## Registry

(def ^:private registry
  "Variation key -> `{:type :make :config :parameter-keys}`: `(make amount params)` builds the field (the builder var, so a redefinition is seen), `(config rng)` draws a parametrization (nil for a variation without parameters), `parameter-keys` (a delay) holds the keys it draws."
  (into (sorted-map)
        (for [ns-sym (map #(symbol (str "fastmath.fields." %)) "abcdefghijklmnopqrstuvwxyz")
              [sym v] (ns-publics ns-sym)
              :when (= (first (name sym)) (last (name ns-sym)))
              :let [{:keys [type config]} (v)]]
          [(keyword sym) {:type type
                          :make v
                          :config config
                          :parameter-keys (when config (delay (set (keys (config (r/rng :jdk 0))))))}])))

(defn- entry
  [k]
  (or (registry k) (throw (ex-info (str "Unknown vector field: " k) {:field k}))))

(defn parametrization
  "Returns a parametrization map of the vector field `k`, drawing the missing parameters at random.

  Parameters:

  - `k` (keyword): the name of the vector field, one of [[fields-list]].
  - `params` (map, optional): the parameters to keep. Keys with a `nil` value count as missing. `:rng` is the random number generator for the draws; a fresh generator is created when it is missing.

  Returns the parameters of `params` (without `:rng`) completed with random values. When every parameter is given, no random value is drawn. A field without parameters returns `params` without `:rng`, usually `{}`.

  Throws `ex-info` with `{:field k}` for an unknown name.

  See also [[field]]."
  ([k] (parametrization k nil))
  ([k params]
   (let [{:keys [config parameter-keys]} (entry k)
         given (into {} (remove (comp nil? val)) (dissoc params :rng))]
     (if (or (nil? config) (every? #(contains? given %) @parameter-keys))
       given
       (merge (config (r/ensure-rng (:rng params))) given)))))

(defn field
  "Creates the vector field `k`, a function from a `Vec2` to a `Vec2`.

  Parameters:

  - `k` (keyword): the name of the vector field, one of [[fields-list]].
  - `amount` (double, optional): the scale of the field, default `1.0`; most fields multiply their output by it.
  - `params` (map, optional): the parameters, completed by [[parametrization]]; missing parameters are drawn at random. `:rng` is the random number generator of the field: it draws the missing parameters and every random value of a random or pattern field at call time. A fresh generator is created when it is missing.

  With a seeded `:rng` the field is reproducible: the same seed gives the same parameters and the same sequence of results. The generator is not thread-safe: a random field called from many threads (e.g. `pmap`) needs `fastmath.random/synced-rng` or one field per thread. Fields with a `:seed` parameter (e.g. `:brownian`, `:arctruchet`, `:triantruchet`) also keep state between calls, so their results depend on the call order.

  Throws `ex-info` with `{:field k}` for an unknown name.

  See also [[parametrization]], [[combine]]."
  ([k] (field k 1.0 nil))
  ([k amount] (field k amount nil))
  ([k amount params]
   (let [make (:make (entry k))
         rng (r/ensure-rng (:rng params))]
     (make amount (assoc (parametrization k (assoc params :rng rng)) :rng rng)))))

;; ## Lists

(defn- keys-of-type
  [type]
  (vec (for [[k e] registry :when (= type (:type e))] k)))

(def fields-map
  "Names of the vector fields grouped by kind: `:regular` (deterministic), `:random` (drawing random values at every call) and `:pattern` (generators, most ignore the input). Each a sorted vector of keywords."
  {:regular (keys-of-type :regular)
   :random (keys-of-type :random)
   :pattern (keys-of-type :pattern)})

(def fields-list-random
  "Names of the random and pattern vector fields: they draw random values from the generator of the field (`:rng` of [[field]]) at every call."
  (vec (concat (:random fields-map) (:pattern fields-map))))

(def fields-list-not-random
  "Names of the deterministic vector fields."
  (:regular fields-map))

(def fields-list
  "Names of all vector fields: [[fields-list-random]] followed by [[fields-list-not-random]]."
  (vec (concat fields-list-random fields-list-not-random)))

;; ## Function arithmetic

(def ^{:dynamic true
       :doc "When true, [[random-configuration]] draws only deterministic vector fields ([[fields-list-not-random]]). Default `false`."}
  *skip-random-fields* false)

(defn- directional-derivative
  [f dir ^double amount ^double h]
  (fn [v]
    (let [v1 (f v)
          v2 (f (v/add v dir))]
      (v/mult (v/div (v/sub v2 v1) h) amount))))

(defn derivative
  "Derivative of the vector field `f` along the vector `[1, 1]`, as a vector field.

  The result is the forward difference `(f(v + [h, h]) - f(v)) / h` times `amount`, which approximates the sum of the partial derivatives `dF/dx + dF/dy` (the Jacobian times `[1, 1]`, not a unit directional derivative).

  Parameters:

  - `f`: the vector field.
  - `amount` (double): the scale of the result, default `1.0`.
  - `h` (double): the step, default `1.0e-6`.

  See also [[grad-x]], [[grad-y]], [[jacobian]]."
  ([f ^double amount ^double h]
   (directional-derivative f (Vec2. h h) amount h))
  ([f ^double h]
   (derivative f 1.0 h))
  ([f]
   (derivative f 1.0 1.0e-6)))

(defn grad-x
  "Partial derivative `dF/dx` of the vector field `f`, as a vector field (forward difference with step `h`, default `1.0e-6`, times `amount`, default `1.0`).

  See also [[grad-y]], [[derivative]]."
  ([f ^double amount ^double h]
   (directional-derivative f (Vec2. h 0.0) amount h))
  ([f ^double h]
   (grad-x f 1.0 h))
  ([f]
   (grad-x f 1.0 1.0e-6)))

(defn grad-y
  "Partial derivative `dF/dy` of the vector field `f`, as a vector field (forward difference with step `h`, default `1.0e-6`, times `amount`, default `1.0`).

  See also [[grad-x]], [[derivative]]."
  ([f ^double amount ^double h]
   (directional-derivative f (Vec2. 0.0 h) amount h))
  ([f ^double h]
   (grad-y f 1.0 h))
  ([f]
   (grad-y f 1.0 1.0e-6)))

(defn jacobian
  "Determinant of the Jacobian matrix of the vector field `f`, as a scalar field (forward differences with step `h`, default `1.0e-6`).

  See also [[divergence]], [[curl]]."
  ([f] (jacobian f 1.0e-6))
  ([f ^double h]
   (let [gx (grad-x f h)
         gy (grad-y f h)]
     (fn [^Vec2 v]
       (let [^Vec2 gxv (gx v)
             ^Vec2 gyv (gy v)]
         (m/- (m/* (.x gxv) (.y gyv))
              (m/* (.x gyv) (.y gxv))))))))

(defn divergence
  "Divergence `dFx/dx + dFy/dy` of the vector field `f`, as a scalar field (forward differences with step `h`, default `1.0e-6`).

  See also [[curl]], [[jacobian]]."
  ([f] (divergence f 1.0e-6))
  ([f ^double h]
   (let [gx (grad-x f h)
         gy (grad-y f h)]
     (fn ^double [v]
       (let [^Vec2 gxv (gx v)
             ^Vec2 gyv (gy v)]
         (m/+ (.x gxv) (.y gyv)))))))

(defn curl
  "Curl `dFy/dx - dFx/dy` of the vector field `f` (the 2d curl, positive for a counterclockwise rotation), as a scalar field (forward differences with step `h`, default `1.0e-6`).

  See also [[divergence]], [[jacobian]]."
  ([f] (curl f 1.0e-6))
  ([f ^double h]
   (let [gx (grad-x f h)
         gy (grad-y f h)]
     (fn ^double [v]
       (let [^Vec2 gxv (gx v)
             ^Vec2 gyv (gy v)]
         (m/- (.y gxv) (.x gyv)))))))

(defn magnitude
  "Length of the vectors of the vector field `f`, as a scalar field.

  See also [[heading]]."
  [f]
  (fn ^double [v]
    (v/mag (f v))))

(defn heading
  "Angle of the vectors of the vector field `f` (`atan2`, in `[-π, π]`), as a scalar field.

  See also [[magnitude]], [[angle-between]]."
  [f]
  (fn ^double [v]
    (v/heading (f v))))

(defn- generate-scalar-field
  [op]
  (fn
    ([f]
     (fn [v]
       (op (f v) v)))
    ([f1 f2]
     (fn [v]
       (op (f1 v) (f2 v))))))

(def ^{:arglists '([f] [f1 f2])
       :doc "2d cross product (determinant of the 2x2 matrix) of the field vector and the input vector, as a scalar field: `(cross f)` takes `f(v)` and `v`, `(cross f1 f2)` takes `f1(v)` and `f2(v)`.

See also [[dot]], [[angle-between]]."}
  cross (generate-scalar-field v/cross))

(def ^{:arglists '([f] [f1 f2])
       :doc "Dot product of the field vector and the input vector, as a scalar field: `(dot f)` takes `f(v)` and `v`, `(dot f1 f2)` takes `f1(v)` and `f2(v)`.

See also [[cross]], [[angle-between]]."}
  dot (generate-scalar-field v/dot))

(def ^{:arglists '([f] [f1 f2])
       :doc "Angle between the field vector and the input vector, in `[-π, π]`, as a scalar field: `(angle-between f)` takes `f(v)` and `v`, `(angle-between f1 f2)` takes `f1(v)` and `f2(v)`.

See also [[cross]], [[dot]], [[heading]]."}
  angle-between (generate-scalar-field v/angle-between))

(defn scalar->vector-field
  "Vector field built from a scalar function of vectors: `(scalar->vector-field scalar f)` returns `[scalar(f(v)), scalar(v)]`, `(scalar->vector-field scalar f1 f2)` returns `[scalar(f1(v)), scalar(f2(v))]`.

  `scalar` is a function of a `Vec2` returning a double, e.g. `fastmath.vector/heading`.

  See also [[heading]], [[combine]]."
  ([scalar f]
   (fn [v]
     (Vec2. (scalar (f v)) (scalar v))))
  ([scalar f1 f2]
   (fn [v]
     (Vec2. (scalar (f1 v)) (scalar (f2 v))))))

(defn composition
  "Composition `amount * f1(f2(v))` of two vector fields (`amount` default `1.0`).

  See also [[sum]], [[multiplication]], [[combine]]."
  ([f1 f2 ^double amount]
   (fn [v] (v/mult (f1 (f2 v)) amount)))
  ([f1 f2] (composition f1 f2 1.0)))

(defn sum
  "Sum `amount * (f1(v) + f2(v))` of two vector fields (`amount` default `1.0`).

  See also [[composition]], [[multiplication]], [[combine]]."
  ([f1 f2 ^double amount]
   (fn [v] (v/mult (v/add (f1 v) (f2 v)) amount)))
  ([f1 f2] (sum f1 f2 1.0)))

(defn multiplication
  "Element-wise product `amount * f1(v) * f2(v)` of two vector fields (`amount` default `1.0`).

  See also [[composition]], [[sum]], [[combine]]."
  ([f1 f2 ^double amount]
   (fn [v] (v/mult (v/emult (f1 v) (f2 v)) amount)))
  ([f1 f2] (multiplication f1 f2 1.0)))

;; ## Combinations

(def ^:private operations [:comp :add :comp :add :comp :mult :comp :angles :comp])

(defn- random-variation-step
  [rng]
  (let [names (if *skip-random-fields* fields-list-not-random fields-list)
        n (names (r/irandom rng (count names)))]
    {:type :variation :name n :amount 1.0 :config (parametrization n {:rng rng})}))

(defn- random-operation-step
  ([rng f1 f2]
   {:type :operation :name (operations (r/irandom rng (count operations))) :var1 f1 :var2 f2})
  ([rng f]
   (r/randval-rng rng 0.1 f
                  (r/randval-rng rng 0.1
                                 {:type :operation :name :deriv :var f}
                                 (random-operation-step rng f (random-variation-step rng))))))

(defn randomize-configuration
  "Draws new amounts and parametrizations for the configuration `f` of [[combine]], keeping its tree.

  `rng` is the random number generator for the draws; a fresh generator is created when it is missing.

  See also [[random-configuration]]."
  ([f] (randomize-configuration f nil))
  ([f rng]
   (let [rng (r/ensure-rng rng)]
     (if (= (:type f) :variation)
       (assoc f :amount 1.0 :config (parametrization (:name f) {:rng rng}))
       (let [name (:name f)]
         (if (#{:deriv :derivative} name)
           (assoc f :amount 1.0 :step (m/sq (r/drandom rng 0.01 1.0)) :var (randomize-configuration (:var f) rng))
           (let [amount1 (if (#{:comp :angles} name) 1.0 (r/drandom rng -2.0 2.0))
                 amount2 (if (#{:comp :angles} name) 1.0 (r/drandom rng -2.0 2.0))
                 amount (case name
                          :add (m// 1.0 (m/+ (m/abs amount1) (m/abs amount2)))
                          :mult (m// 1.0 (m/* amount1 amount2))
                          1.0)]
             (assoc f :amount amount
                    :var1 (assoc (randomize-configuration (:var1 f) rng) :amount amount1)
                    :var2 (assoc (randomize-configuration (:var2 f) rng) :amount amount2)))))))))

(defn random-configuration
  "Creates a random configuration for [[combine]].

  Parameters:

  - `depth` (long): the largest number of operations added on top of the starting configuration (0 returns it alone); each step adds an operation with probability 0.9, so fewer may be added; drawn from 0 to 4 when missing or `nil`.
  - `f` (map): the starting configuration, a tree of [[combine]]; returned as it is for `depth` 0, otherwise its shape is kept and its amounts and parameters are drawn again with each added operation; a random variation when missing or `nil`.
  - `rng`: the random number generator for every draw; a fresh generator is created when it is missing.

  Bind [[*skip-random-fields*]] to true to use only deterministic vector fields.

  See also [[combine]], [[randomize-configuration]], [[random-field]]."
  ([] (random-configuration nil nil nil))
  ([depth] (random-configuration depth nil nil))
  ([depth f] (random-configuration depth f nil))
  ([depth f rng]
   (let [rng (r/ensure-rng rng)]
     (loop [depth (long (or depth (r/lrandom rng 5)))
            f (or f (random-variation-step rng))]
       (if (m/pos? depth)
         (recur (m/dec depth) (randomize-configuration (random-operation-step rng f) rng))
         f)))))

(defn combine
  "Creates a vector field from a configuration tree, or a random one without argument.

  A node of the tree is one of:

  - `{:type :variation :name NAME :amount AMOUNT :config CONFIG}`: the vector field `(field NAME AMOUNT CONFIG)`.
  - `{:type :operation :name OPERATION :amount AMOUNT :var1 VAR1 :var2 VAR2}`: two subtrees combined by OPERATION.
  - `{:type :operation :name :derivative :amount AMOUNT :var VAR :step STEP}`: the [[derivative]] of the subtree VAR with step STEP (`:deriv` is accepted as the name too).

  OPERATION is one of:

  - `:add` - [[sum]],
  - `:mult` - [[multiplication]],
  - `:comp` - [[composition]] (`VAR1` applied to the result of `VAR2`),
  - `:angles` - [[scalar->vector-field]] of the headings of `VAR1` and `VAR2` (AMOUNT unused).

  `rng`: the random number generator of every variation of the tree without its own `:rng` in CONFIG (see [[field]]); a fresh generator for each variation when missing.

  Throws `ex-info` with `{:operation OPERATION}` for an unknown operation.

  See also [[random-configuration]], [[random-field]]."
  ([config] (combine config nil))
  ([{:keys [type name amount config var step var1 var2]} rng]
   (if (= type :variation)
     (field name amount (if (and rng (not (:rng config))) (assoc config :rng rng) config))
     (if (#{:deriv :derivative} name)
       (derivative (combine var rng) amount step)
       (let [v1 (combine var1 rng)
             v2 (combine var2 rng)]
         (case name
           :comp (composition v1 v2 amount)
           :add (sum v1 v2 amount)
           :mult (multiplication v1 v2 amount)
           :angles (scalar->vector-field v/heading v1 v2)
           (throw (ex-info (str "Unknown operation: " name) {:operation name})))))))
  ([] (combine (random-configuration) nil)))

(defn random-field
  "Creates a random vector field: [[combine]] of a [[random-configuration]] of at most `depth` operations (0-4 when missing or `nil`). `rng` draws the configuration and every random value of its fields at call time (a fresh generator when missing), so a seeded `rng` gives a reproducible field."
  ([] (combine))
  ([depth] (random-field depth nil))
  ([depth rng]
   (let [rng (r/ensure-rng rng)]
     (combine (random-configuration depth nil rng) rng))))
