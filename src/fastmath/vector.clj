(ns fastmath.vector
  "Vector types and vector algebra operations.

  Provides vector operations inspired by libraries like Processing and openFrameworks. Supported representations include fixed-size custom types `Vec2` (2d), `Vec3` (3d), `Vec4` (4d) and `ArrayVec` (n-dimensional wrapper around `double[]`); `double` arrays; variable-size Clojure collections (persistent vectors and sequences); and plain numbers, treated as 1d vectors. Most operations are defined through the `VectorProto` protocol, extended for all supported types; the vector types also implement standard Clojure/Java protocols (`Seqable`, `Indexed`, `IFn`, `Counted`, `Associative`, `IReduce`, `ILookup`, and others), so they can be used as sequences, arrays or functions.

  Constructors build vectors from components, sequences or arrays: `vec2`, `vec3`, `vec4`, `array-vec`, `make-vector`, `real-vector`, `array->vec2`, `array->vec3`, `array->vec4`, `seq->vec2`, `seq->vec3`, `seq->vec4`, and random vectors with `generate-vec2`, `generate-vec3`, `generate-vec4`. Conversion helpers move between representations: `vec->array`, `vec->seq`, `vec->vector`, `vec->RealVector`, `vec->Vec`, `as-vec`.

  Basic properties and predicates are provided by `size`, `fmap`, `magsq`, `mag`, `sum`, `prod`, `mx`, `mn`, `emx`, `emn`, `maxdim`, `mindim`, `approx`, `delta-eq`, `edelta-eq`, `zero?`, `is-zero?`, `near-zero?`, `is-near-zero?`, `zero-count` and `nonzero-count`.

  Elementwise and scalar arithmetic includes `add`, `sub`, `shift`, `mult`, `emult`, `div`, `ediv`, `abs`, `reciprocal`, `permute`, `interpolate`, `lerp`, `einterpolate`, `econstrain` and `clamp`.

  Geometric operations include `dot`, `cross`, `triple-product`, `heading`, `rotate`, `axis-rotate`, `perpendicular`, `transform`, `to-polar`, `from-polar`, `project`, `faceforward`, `angle-between`, `relative-angle-between`, `aligned?`, `normalize` (and its `normalize-L1`, `normalize-L2`, `normalize-L2sq`, `normalize-LInf` variants), `set-mag` and `limit`.

  Distance and similarity functions include `dist`, `dist-sq`, `dist-abs`, `dist-cheb`, `dist-discrete`, `dist-canberra`, `dist-emd`, `dist-ang`, `sim-cos` and `distance`.

  Aggregate and statistical helpers include `average`, `average-vectors`, `differences`, `unwrap`, `pow`, `softmax`, `logsoftmax`, `logsumexp` and `logmeanexp`.

  Orthogonal and orthonormal polynomial bases over a sequence of values are built with `orthogonal-polynomials` and `orthonormal-polynomials`."
  (:refer-clojure :exclude [abs zero?])
  (:require [fastmath.core :as m]
            [clojure.string :as s]
            [fastmath.protocols :as prot])
  (:import [clojure.lang Counted IFn IPersistentVector IPersistentCollection Seqable Sequential Reversible Indexed ILookup Associative MapEntry IReduce IReduceInit IPersistentStack]
           [clojure.core Vec]
           [org.apache.commons.math3.linear ArrayRealVector RealVector]
           [org.apache.commons.math3.analysis UnivariateFunction]
           [fastmath.java Array]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

;; ## Vector definitions

(declare angle-between)
(declare normalize)
(declare div)
(declare mag)

;; Euclidean length without overflow and underflow: the plain sqrt of the sum of squares
;; when the sum is in the safe range (identical result, fast), hypot otherwise.
(defn- mag2
  ^double [^double x ^double y]
  (let [s (m/+ (m/* x x) (m/* y y))]
    (if (and (m/> s 1.0e-290) (m/< s 1.0e300)) (m/sqrt s) (m/hypot x y))))

(defn- mag3
  ^double [^double x ^double y ^double z]
  (let [s (m/+ (m/* x x) (m/* y y) (m/* z z))]
    (if (and (m/> s 1.0e-290) (m/< s 1.0e300)) (m/sqrt s) (m/hypot x y z))))

(defn- perpendicular3
  "Unit vector perpendicular to `v1` and `v2`, the direction of their cross product.

  The cross product overflows (elements above 1e154) or underflows (below 1e-154) before it is normalized: then the vectors are normalized first, which does not change the direction."
  [v1 v2]
  (let [c (prot/cross v1 v2)
        mc (double (mag c))] ;; `mag` is only declared here, without its ^double hint
    (if (and (m/> mc 1.0e-150) (m/< mc 1.0e300))
      (div c mc)
      (normalize (prot/cross (normalize v1) (normalize v2))))))

(defn- mag4
  ^double [^double x ^double y ^double z ^double w]
  (let [s (m/+ (m/* x x) (m/* y y) (m/* z z) (m/* w w))]
    (if (and (m/> s 1.0e-290) (m/< s 1.0e300)) (m/sqrt s) (m/hypot (m/hypot x y) (m/hypot z w)))))

(defn- find-idx-reducer-fn 
  "Helper function for reduce to find index for maximum/minimum value in vector."
  [f]
  (fn [[^long midx ^long curr ^double v] ^double x]
    (if (f x v)
      [curr (m/inc curr) x]
      [midx (m/inc curr) v])))

;; Add `VectorProto` to Clojure vector using map/reduce terms.
(extend Seqable
  prot/VectorProto
  {:to-double-array m/seq->double-array 
   :to-acm-vec (fn [v] (ArrayRealVector. (m/seq->double-array v)))
   :to-vec (fn [v] (apply vector-of :double v))
   :to-vector vec
   :as-vec (fn ([v xs] (take (count v) (concat xs (repeat 0.0))))
             ([v] (prot/as-vec v nil)))
   :fmap (fn [v f] (map f v))
   :approx (fn
             ([v] (map m/approx v))
             ([v ^long d] (map (fn [^double x] (m/approx x d)) v)))
   :magsq (fn ^double [v] (reduce (fn ^double [^double b ^double x] (m/+ b (m/* x x))) 0.0 v))
   :mag (fn ^double [v] (m/sqrt (prot/magsq v)))
   :dot (fn ^double [v1 v2] (reduce m/+ (map m/* v1 v2)))
   :add (fn [v1 v2] (map m/+ v1 v2))
   :sub (fn [v1 v2] (map m/- v1 v2))
   :shift (fn [v1 ^double v] (map (fn [^double x] (m/+ x v)) v1))
   :mult (fn [v1 ^double v] (map (fn [^double x] (m/* x v)) v1))
   :emult (fn [v1 v2] (map m/* v1 v2))
   :abs (fn [v] (map m/abs v))
   :mx (fn ^double [v] (reduce m/max v))
   :mn (fn ^double [v] (reduce m/min v))
   :emx (fn [v1 v2] (map m/max v1 v2))
   :emn (fn [v1 v2] (map m/min v1 v2))
   :maxdim (fn ^long [v] (first (reduce (find-idx-reducer-fn m/>) [0 0 (first v)] v)))
   :mindim (fn ^long [v] (first (reduce (find-idx-reducer-fn m/<) [0 0 (first v)] v)))
   :sum (fn ^double [v] (reduce m/+ 0.0 v))
   :prod (fn ^double [v] (reduce m/* v))
   :size count
   :permute (fn [v1 v2] (map (fn [^long idx] (nth v1 idx)) v2))
   :reciprocal (fn [v] (map (fn [^double v] (m// v)) v))
   :heading (fn ^double [v] (if (m/== 2 (count v))
                              (m/atan2 (double (second v)) (double (first v)))
                              (angle-between v (conj (repeat (long (m/dec (count v))) 0.0) 1.0))))
   :interpolate (fn [v1 v2 ^double t f] (map (fn [^double x1 ^double x2] (f x1 x2 t)) v1 v2))
   :einterpolate (fn [v1 v2 v f] (map (fn [^double x1 ^double x2 ^double t] (f x1 x2 t)) v1 v2 v))
   :econstrain (fn [v ^double val1 ^double val2] (map (fn [^double x] (m/constrain x val1 val2)) v))
   :is-zero? (fn [v] (every? m/zero? v))})

;; `mapv` with more than one collection is a lazy `map` poured into a vector, slow for longer vectors. Persistent vectors
;; and arrays can be read by an index, so then a counted loop does the same. Any other collection goes to `mapv`.

(defn- indexed-collection?
  "True for a persistent vector or a Java array, the collections read by an index in a constant time."
  [c]
  (or (vector? c) (and (some? c) (.isArray (class c)))))

(defn- mapv2
  "Same as `(mapv f c1 c2)`: a vector of `f` applied to the elements, as long as the shorter collection."
  [f c1 c2]
  (if (and (indexed-collection? c1) (indexed-collection? c2))
    (let [n (m/min (count c1) (count c2))]
      (loop [i 0
             result (transient [])]
        (if (m/< i n)
          (recur (m/inc i) (conj! result (f (nth c1 i) (nth c2 i))))
          (persistent! result))))
    (mapv f c1 c2)))

(defn- mapv3
  "Same as `(mapv f c1 c2 c3)`: a vector of `f` applied to the elements, as long as the shortest collection."
  [f c1 c2 c3]
  (if (and (indexed-collection? c1) (indexed-collection? c2) (indexed-collection? c3))
    (let [n (m/min (count c1) (count c2) (count c3))]
      (loop [i 0
             result (transient [])]
        (if (m/< i n)
          (recur (m/inc i) (conj! result (f (nth c1 i) (nth c2 i) (nth c3 i))))
          (persistent! result))))
    (mapv f c1 c2 c3)))

;; Add `VectorProto` to Clojure vector using mapv/reduce terms.
(extend IPersistentVector
  prot/VectorProto
  {:to-double-array m/seq->double-array
   :to-acm-vec (fn [v] (ArrayRealVector. (m/seq->double-array v)))
   :to-vec (fn [v] (apply vector-of :double v))
   :to-vector identity
   :as-vec (fn
             ([v xs] (vec (take (count v) (concat xs (repeat 0.0)))))
             ([v] (prot/as-vec v nil)))
   :fmap (fn [v f] (mapv f v))
   :approx (fn
             ([v] (mapv m/approx v))
             ([v ^long d] (mapv (fn [^double x] (m/approx x d)) v)))
   :magsq (fn ^double [v] (reduce (fn ^double [^double b ^double x] (m/+ b (m/* x x))) 0.0 v))
   :mag (fn ^double [v] (m/sqrt (prot/magsq v)))
   :dot (fn ^double [v1 v2] (reduce m/+ (mapv2 m/* v1 v2)))
   :add (fn [v1 v2] (mapv2 m/+ v1 v2))
   :sub (fn [v1 v2] (mapv2 m/- v1 v2))
   :shift (fn [v1 ^double v] (mapv (fn [^double x] (m/+ x v)) v1))
   :mult (fn [v1 ^double v] (mapv (fn [^double x] (m/* x v)) v1))
   :emult (fn [v1 v2] (mapv2 m/* v1 v2))
   :abs (fn [v] (mapv m/abs v))
   :mx (fn ^double [v] (reduce m/max v))
   :mn (fn ^double [v] (reduce m/min v))
   :emx (fn [v1 v2] (mapv2 m/max v1 v2))
   :emn (fn [v1 v2] (mapv2 m/min v1 v2))
   :maxdim (fn ^long [v] (first (reduce (find-idx-reducer-fn m/>) [0 0 (first v)] v)))
   :mindim (fn ^long [v] (first (reduce (find-idx-reducer-fn m/<) [0 0 (first v)] v)))
   :sum (fn ^double [v] (reduce m/+ 0.0 v))
   :prod (fn ^double [v] (reduce m/* v))
   :size count
   :permute (fn [v1 v2] (mapv (fn [^long idx] (v1 idx)) v2))
   :reciprocal (fn [v] (mapv (fn [^double v] (m// v)) v))
   :heading (fn ^double [v] (if (m/== 2 (count v))
                              (m/atan2 (double (v 1)) (double (v 0)))
                              (angle-between v (conj (repeat (m/long-dec (count v)) 0.0) 1.0))))
   :interpolate (fn [v1 v2 ^double t f] (mapv2 (fn [^double x1 ^double x2] (f x1 x2 t)) v1 v2))
   :einterpolate (fn [v1 v2 v f] (mapv3 (fn [^double x1 ^double x2 ^double t] (f x1 x2 t)) v1 v2 v))
   :econstrain (fn [v ^double val1 ^double val2] (mapv (fn [^double x] (m/constrain x val1 val2)) v))
   :is-zero? (fn [v] (every? m/zero? v))})

(defn- aevery
  "Array version of every"
  [^doubles arr pred]
  (let [s (alength arr)]
    (loop [idx (unchecked-long 0)]
      (if (m/< idx s)
        (if (pred (aget arr idx))
          (recur (m/inc idx))
          false)
        true))))

(extend (Class/forName "[D")
  prot/VectorProto
  {:to-double-array identity
   :to-acm-vec (fn [^doubles arr] (ArrayRealVector. arr))
   :to-vec (fn [^doubles arr] (let [^Vec v (vector-of :double)]
                               (Vec. (.am v) (alength arr) (.shift v) (.root v) arr (.meta v))))
   :to-vector vec
   :as-vec (fn ([^doubles v xs] (double-array (take (alength v) (concat xs (repeat 0.0)))))
             ([v] (prot/as-vec v nil)))
   :fmap (fn [^doubles arr f] (amap arr idx _ret (double (f (Array/aget arr idx)))))
   :approx (fn ([^doubles arr] (amap arr idx _ret (m/approx (Array/aget arr idx))))
             ([^doubles arr ^long d] (amap arr idx _ret (m/approx (Array/aget arr idx) d))))
   :magsq (fn [^doubles arr] (Array/dot arr arr))
   :mag (fn [^doubles arr] (m/sqrt (Array/dot arr arr)))
   :dot (fn [^doubles arr ^doubles v2] (Array/dot arr v2))
   :add (fn [^doubles arr ^doubles v2] (Array/add arr v2))
   :sub (fn [^doubles arr ^doubles v2] (Array/sub arr v2))
   :shift (fn [^doubles arr ^double v] (Array/shift arr v))
   :mult (fn [^doubles arr ^double v] (Array/scale arr v))
   :emult (fn [^doubles arr ^doubles v2] (Array/emult arr v2))
   :abs (fn [^doubles arr] (Array/abs arr))
   :mx (fn [^doubles arr] (Array/max arr))
   :mn (fn [^doubles arr] (Array/min arr))
   :maxdim (fn [^doubles arr] (Array/which_max arr))
   :mindim (fn [^doubles arr] (Array/which_min arr))
   :emx (fn [^doubles arr ^doubles v2] (Array/emax arr v2))
   :emn (fn [^doubles arr ^doubles v2] (Array/emin arr v2))
   :sum (fn [^doubles arr] (Array/sum arr))
   :prod (fn [^doubles arr] (Array/product arr))
   :size alength
   :heading (fn [^doubles arr] (if (m/== 2 (alength arr))
                                 (m/atan2 (Array/aget arr 1) (Array/aget arr 0))
                                 (let [v (double-array (alength arr) 0.0)]
                                   (Array/aset v 0 1.0)
                                   (angle-between arr v))))
   :reciprocal (fn [^doubles arr] (amap arr idx _ret (m// (Array/aget arr idx))))
   :interpolate (fn [^doubles arr ^doubles v2 ^double t f] (amap arr idx _ret
                                                                (double (f (Array/aget arr idx)
                                                                           (Array/aget v2 idx) t))))
   :einterpolate (fn [^doubles arr ^doubles v2 ^doubles v f] (amap arr idx _ret
                                                                  (double (f (Array/aget arr idx)
                                                                             (Array/aget v2 idx)
                                                                             (Array/aget v idx)))))
   :econstrain (fn [^doubles arr ^double val1 ^double val2] (amap arr idx _ret
                                                                 (double (m/constrain (Array/aget arr idx) val1 val2))))
   :is-zero? (fn [^doubles arr] (aevery arr m/zero?))})

(extend ArrayRealVector
  prot/VectorProto
  {:to-double-array (fn [this] (.getDataRef ^ArrayRealVector this))
   :to-acm-vec identity
   :to-vec (fn [v] (apply vector-of :double (.getDataRef ^ArrayRealVector v)))
   :to-vector (fn [v] (vec (.getDataRef ^ArrayRealVector v)))
   :as-vec (fn
             ([^ArrayRealVector v xs] (ArrayRealVector. (double-array (take (.getDimension v)
                                                                            (concat xs (repeat 0.0))))))
             ([v] (prot/as-vec v nil)))
   :fmap (fn [^ArrayRealVector v f] (.map v (reify UnivariateFunction
                                             (value [_ v] (f v)))))
   :approx (fn
             ([v] (prot/fmap v m/approx))
             ([^ArrayRealVector v ^long d] (.map v (reify UnivariateFunction
                                                     (value [_ v] (m/approx v d))))))
   :magsq (fn [^ArrayRealVector v] (.dotProduct v v))
   :mag (fn [^ArrayRealVector v] (.getNorm v))
   :dot (fn [^ArrayRealVector v1 ^ArrayRealVector v2] (.dotProduct v1 v2))
   :add (fn [^ArrayRealVector v1 ^ArrayRealVector v2] (.add v1 v2))
   :sub (fn [^ArrayRealVector v1 ^ArrayRealVector v2] (.subtract v1 v2))
   :shift (fn [^ArrayRealVector v1 ^double v2] (.mapAddToSelf (.copy v1) v2))
   :mult (fn [^ArrayRealVector v1 ^double v2] (.mapMultiplyToSelf (.copy v1) v2))
   :emult (fn [^ArrayRealVector v1 ^ArrayRealVector v2] (.ebeMultiply v1 v2))
   :abs (fn [v] (prot/fmap v m/abs))
   :mx (fn [^ArrayRealVector v1] (.getMaxValue v1))
   :mn (fn [^ArrayRealVector v1] (.getMinValue v1))
   :emx (fn [^ArrayRealVector v1 ^ArrayRealVector v2] (ArrayRealVector. ^doubles (prot/emx (.getDataRef v1)
                                                                                          (.getDataRef v2))))
   :emn (fn [^ArrayRealVector v1 ^ArrayRealVector v2] (ArrayRealVector. ^doubles (prot/emn (.getDataRef v1)
                                                                                          (.getDataRef v2))))
   :maxdim (fn [^ArrayRealVector v1] (.getMaxIndex v1))
   :mindim (fn [^ArrayRealVector v1] (.getMinIndex v1))
   :sum (fn [^ArrayRealVector v1] (prot/sum (.getDataRef v1)))
   :prod (fn [^ArrayRealVector v1] (prot/prod (.getDataRef v1)))
   :size (fn ^long [^ArrayRealVector v1] (.getDimension v1))
   :heading (fn [^ArrayRealVector v1] (prot/heading (.getDataRef v1)))
   :reciprocal (fn [v1] (prot/fmap v1 m//))
   :interpolate (fn [^ArrayRealVector v1 ^ArrayRealVector v2 ^double t f]
                  (ArrayRealVector. ^doubles (prot/interpolate (.getDataRef v1) (.getDataRef v2) t f)))
   :einterpolate (fn [^ArrayRealVector v1 ^ArrayRealVector v2 ^ArrayRealVector t f]
                   (ArrayRealVector. ^doubles (prot/einterpolate (.getDataRef v1)
                                                                 (.getDataRef v2)
                                                                 (.getDataRef t) f)))
   :econstrain (fn [^ArrayRealVector v ^double v1 ^double v2]
                 (ArrayRealVector. ^doubles (prot/econstrain (.getDataRef v) v1 v2)))
   :is-zero? (fn [^ArrayRealVector v] (prot/is-zero? (.getDataRef v)))})

(defn- vec-id-check
  [^long len id]
  (and (number? id) (m/< (unchecked-int id) len)))

(defn- assert-number
  [n]
  (when-not (number? n) (throw (IllegalArgumentException. "Key must be a number"))))

;; Array Vector
(deftype ArrayVec [^doubles array]
  Object
  (toString [_] (str "#arrayvec " (if (m/> (alength array) 10)
                                    (str "[" (s/join " " (take 10 array)) "...]")
                                    (vec array))))
  (equals [_ v]
    (and (instance? ArrayVec v)
         (java.util.Arrays/equals array ^doubles (.array ^ArrayVec v))))
  (hashCode [_]
    (mix-collection-hash (java.util.Arrays/hashCode array) (alength array)))
  clojure.lang.IHashEq 
  (hasheq [_]
    (mix-collection-hash (java.util.Arrays/hashCode array) (alength array)))
  Sequential
  Seqable
  (seq [_] (seq array))
  Reversible
  (rseq [_] (reverse array))
  Indexed
  (nth [_ id] (Array/aget array (unchecked-long id)))
  (nth [_ id not-found]
    (let [id (unchecked-long id)]
      (if (m/< id (alength array)) (Array/aget array id) not-found)))
  ILookup
  (valAt [_ id] (when (vec-id-check (alength array) id) (Array/aget array (unchecked-long id))))
  (valAt [_ id not-found] (if (vec-id-check (alength array) id) (Array/aget array (unchecked-long id)) not-found))
  IReduce
  (reduce [_ f] (reduce f array))
  IReduceInit
  (reduce [_ f start] (reduce f start array))
  Associative
  (containsKey [_ id] (vec-id-check (alength array) id))
  (assoc [v k vl]
    (assert-number k)
    (let [^ArrayVec v v
          arr (aclone ^doubles (.array v))]
      (Array/aset arr (unchecked-long k) (double vl))
      (ArrayVec. arr)))
  (entryAt [v k] (MapEntry. k (v k)))
  IFn
  (invoke [_ n]
    (assert-number n)
    (Array/aget array (unchecked-long n)))
  Counted
  (count [_] (alength array))
  IPersistentVector
  (length [_] (alength array))
  (cons [_ x] (cons x array))
  IPersistentCollection
  (equiv [v1 v2] (.equals v1 v2))
  (empty [_] (double-array 0))
  prot/VectorProto
  (to-double-array [_] array)
  (to-acm-vec [_] (ArrayRealVector. array))
  (to-vector [_] (vec array))
  (to-vec [_] (let [^Vec v (vector-of :double)]
                (Vec. (.am v) (alength array) (.shift v) (.root v) array (.meta v))))
  (as-vec [_ xs] (ArrayVec. (prot/as-vec array xs)))
  (as-vec [v] (prot/as-vec v (repeat 0.0)))
  (fmap [_ f] (ArrayVec. (prot/fmap array f)))
  (approx [_] (ArrayVec. (prot/approx array)))
  (approx [_ d] (ArrayVec. (prot/approx array d)))
  (magsq [_] (Array/dot array array))
  (mag [_] (m/sqrt (Array/dot array array)))
  (dot [_ v2] (Array/dot array ^doubles (.array ^ArrayVec v2)))
  (add [_ v2] (ArrayVec. (prot/add array (.array ^ArrayVec v2))))
  (sub [_ v2] (ArrayVec. (prot/sub array (.array ^ArrayVec v2))))
  (shift [_ v] (ArrayVec. (prot/shift array v)))
  (mult [_ v] (ArrayVec. (prot/mult array v)))
  (emult [_ v2] (ArrayVec. (prot/emult array (.array ^ArrayVec v2))))
  (abs [_] (ArrayVec. (prot/abs array)))
  (mx [_] (Array/max array))
  (mn [_] (Array/min array))
  (maxdim [_] (Array/which_max array))
  (mindim [_] (Array/which_min array))
  (emx [_ v2] (ArrayVec. (prot/emx array (.array ^ArrayVec v2))))
  (emn [_ v2] (ArrayVec. (prot/emn array (.array ^ArrayVec v2))))
  (sum [_] (Array/sum array))
  (prod [_] (Array/product array))
  (size [_] (alength array))
  (heading [_] (prot/heading array))
  (reciprocal [_] (ArrayVec. (prot/reciprocal array)))
  (interpolate [_ v2 t f] (ArrayVec. (prot/interpolate array (.array ^ArrayVec v2) t f))) 
  (einterpolate [_ v2 v f] (ArrayVec. (prot/einterpolate array (.array ^ArrayVec v2) (.array ^ArrayVec v) f)))
  (econstrain [_ val1 val2] (ArrayVec. (prot/econstrain array val1 val2)))
  (is-zero? [_] (aevery array m/zero?)))

(extend-type Number
  prot/VectorProto
  (to-double-array [v] (double-array [v]))
  (to-acm-vec [v] (ArrayRealVector. 1 (double v)))
  (to-vector [v] (vector v))
  (to-vec [v] (vector-of :double (double v)))
  (as-vec
    ([_] 0.0)
    ([_ xs] (double (or (first xs) 0.0))))
  (fmap [v f] (f v))
  (approx
    ([v] (m/approx v))
    ([v d] (m/approx v d)))
  (magsq [v] (m/sq v))
  (mag [v] (m/abs (double v)))
  (dot [v1 v2] (m/* (double v1) (double v2)))
  (add [v1 v2] (m/+ (double v1) (double v2)))
  (sub [v1 v2] (m/- (double v1) (double v2)))
  (shift [v1 v2] (m/+ (double v1) (double v2)))
  (mult [v1 v] (m/* (double v1) (double v)))
  (emult [v1 v2] (m/* (double v1) (double v2)))
  (abs [v] (m/abs (double v)))
  (mx [v] v)
  (mn [v] v)
  (emx [v1 v2] (m/max (double v1) (double v2)))
  (emn [v1 v2] (m/min (double v1) (double v2)))
  (maxdim [_] 0)
  (mindim [_] 0)
  (sum [v] v)
  (prod [v] v)
  (size [_] 1)
  (reciprocal [v] (m// (double v)))
  (interpolate [v1 v2 t f] (f v1 v2 t))
  (einterpolate [v1 v2 t f] (f v1 v2 t))
  (econstrain [v val1 val2] (m/constrain (double v) (double val1) (double val2)))
  (is-zero? [v] (m/zero? (double v))))

(defn dhash-code
  "Computes a hash code for a `double` value, based on its IEEE 754 bit pattern.

  Parameters:

  - `[a]`: hash of a single value, combined with a fixed seed.
  - `[state a]`: folds `a` into a running `state`, for combining the hashes of multiple values in sequence (e.g. all components of a vector).

  Since the hash is derived from the raw bit pattern, `0.0` and `-0.0` (which are `==` to each other) hash to different values, matching `java.lang.Double/hashCode`'s own convention.

  Backs the `hashCode`/`hasheq` implementations of `Vec2`, `Vec3`, `Vec4` and `ArrayVec`."
  (^long [^long state ^double a]
   (let [abits (Double/doubleToLongBits a)
         elt (m/bit-xor abits (m/>>> abits 32))]
     (m/+ elt (m/* 31 state))))
  (^long [^double a]
   (let [abits (Double/doubleToLongBits a)
         elt (m/bit-xor abits (m/>>> abits 32))]
     (m/+ elt 31))))

(defn- vec-throw-ioobe
  [^long id len]
  (throw (IndexOutOfBoundsException. (str "Index " id " out of bounds for length " len))))

(declare vec3)

;; Create Vec4 and add all necessary protocols
(deftype Vec4 [^double x ^double y ^double z ^double w]
  Object
  (toString [_] (str "#vec4 [" x ", " y ", " z ", " w "]"))
  (equals [_ v]
    (and (instance? Vec4 v)
         (let [^Vec4 v v]
           (and (m/== x (.x v))
                (m/== y (.y v))
                (m/== z (.z v))
                (m/== w (.w v))))))
  (hashCode [_]
    (mix-collection-hash (unchecked-int (dhash-code (dhash-code (dhash-code (dhash-code x) y) z) w)) 4))
  clojure.lang.IHashEq 
  (hasheq [_]
    (mix-collection-hash (unchecked-int (dhash-code (dhash-code (dhash-code (dhash-code x) y) z) w)) 4))
  Sequential
  Seqable
  (seq [_] (list x y z w))
  Reversible
  (rseq [_] (list w z y x))
  Indexed
  (nth [_ id] (case (unchecked-int id) 0 x 1 y 2 z 3 w (vec-throw-ioobe id 4)))
  (nth [_ id not-found] (case (unchecked-int id) 0 x 1 y 2 z 3 w not-found))
  ILookup
  (valAt [_ id] (when (vec-id-check 4 id) (case (unchecked-int id) 0 x 1 y 2 z 3 w)))
  (valAt [_ id not-found] (if (number? id) (case (unchecked-int id) 0 x 1 y 2 z 3 w not-found) not-found))
  Associative
  (containsKey [_ id] (m/<= 0 (unchecked-long id) 3))
  (assoc [_ k vl]
    (assert-number k)
    (case (unchecked-int k)
      0 (Vec4. vl y z w)
      1 (Vec4. x vl z w)
      2 (Vec4. x y vl w)
      3 (Vec4. x y z vl)
      (vec-throw-ioobe k 2)))
  (entryAt [v k] (MapEntry. k (v k)))
  Counted
  (count [_] 4)
  IFn
  (invoke [_ id]
    (assert-number id)
    (case (unchecked-int id)
      0 x
      1 y
      2 z
      3 w
      (vec-throw-ioobe id 2)))
  IReduce
  (reduce [_ f] (f (f (f x y) z) w))
  IReduceInit
  (reduce [_ f start] (f (f (f (f start x) y) z) w))
  IPersistentVector
  (length [_] 4)
  (assocN [v i x] (assoc v i x))
  (cons [_ v] [x y z w v])
  IPersistentStack
  (pop [_] (vec3 x y z))
  (peek [_] w)
  IPersistentCollection
  (equiv [v1 v2] (.equals v1 v2))
  (empty [_] [])
  prot/VectorProto
  (to-double-array [v] (double-array v))
  (to-acm-vec [v] (ArrayRealVector. (double-array v)))
  (to-vector [_] (vector x y z w))
  (to-vec [_] (vector-of :double x y z w))
  (as-vec [_ [x y z w]] (Vec4. (or x 0.0) (or y 0.0) (or z 0.0) (or w 0.0)))
  (as-vec [_] (Vec4. 0.0 0.0 0.0 0.0))
  (fmap [_ f] (Vec4. (f x) (f y) (f z) (f w)))
  (approx [_] (Vec4. (m/approx x) (m/approx y) (m/approx z) (m/approx w)))
  (approx [_ d] (Vec4. (m/approx x d) (m/approx y d) (m/approx z d) (m/approx w d)))
  (magsq [_] (m/+ (m/* x x) (m/* y y) (m/* z z) (m/* w w)))
  (mag [_] (mag4 x y z w))
  (dot [_ v2]
    (let [^Vec4 v2 v2] (m/+ (m/* x (.x v2)) (m/* y (.y v2)) (m/* z (.z v2)) (m/* w (.w v2)))))
  (add [_ v2]
    (let [^Vec4 v2 v2] (Vec4. (m/+ x (.x v2)) (m/+ y (.y v2)) (m/+ z (.z v2)) (m/+ w (.w v2)))))
  (sub [_ v2] 
    (let [^Vec4 v2 v2] (Vec4. (m/- x (.x v2)) (m/- y (.y v2)) (m/- z (.z v2)) (m/- w (.w v2)))))
  (shift [_ v] (let [dv (double v)] (Vec4. (m/+ x dv) (m/+ y dv) (m/+ z dv) (m/+ w dv))))
  (mult [_ v] (let [dv (double v)] (Vec4. (m/* x dv) (m/* y dv) (m/* z dv) (m/* w dv))))
  (emult [_ v]
    (let [^Vec4 v v] (Vec4. (m/* x (.x v)) (m/* y (.y v)) (m/* z (.z v)) (m/* w (.w v)))))
  (abs [_] (Vec4. (m/abs x) (m/abs y) (m/abs z) (m/abs w)))
  (mx [_] (m/max x y z w))
  (mn [_] (m/min x y z w))
  (emx [_ v]
    (let [^Vec4 v v] (Vec4. (m/max (.x v) x) (m/max (.y v) y) (m/max (.z v) z) (m/max (.w v) w))))
  (emn [_ v]
    (let [^Vec4 v v] (Vec4. (m/min (.x v) x) (m/min (.y v) y) (m/min (.z v) z) (m/min (.w v) w))))
  (maxdim [_]
    (max-key [x y z w] 0 1 2 3))
  (mindim [_]
    (min-key [x y z w] 0 1 2 3))
  (sum [_] (m/+ x y z w))
  (prod [_] (m/* x y z w))
  (size [_] 4)
  (permute [p [^long i1 ^long i2 ^long i3 ^long i4]]
    (Vec4. (p i1) (p i2) (p i3) (p i4)))
  (reciprocal [_] (Vec4. (m// x) (m// y) (m// z) (m// w)))
  (interpolate [_ v2 t f]
    (let [^Vec4 v2 v2] (Vec4. (f x (.x v2) t)
                              (f y (.y v2) t)
                              (f z (.z v2) t)
                              (f w (.w v2) t))))
  (einterpolate [_ v2 v f]
    (let [^Vec4 v2 v2
          ^Vec4 v v]
      (Vec4. (f x (.x v2) (.x v))
             (f y (.y v2) (.y v))
             (f z (.z v2) (.z v))
             (f w (.w v2) (.w v)))))
  (econstrain [_ val1 val2] (let [dval1 (double val1)
                                  dval2 (double val2)]
                              (Vec4. (m/constrain x dval1 dval2)
                                     (m/constrain y dval1 dval2)
                                     (m/constrain z dval1 dval2)
                                     (m/constrain w dval1 dval2))))
  (is-zero? [_] (and (m/zero? x) (m/zero? y) (m/zero? z) (m/zero? w)))
  (heading [v1] (angle-between v1 (Vec4. 1 0 0 0))))

(declare vec2)

;; Create Vec3 and add all necessary protocols
(deftype Vec3 [^double x ^double y ^double z]
  Object
  (toString [_] (str "#vec3 [" x ", " y ", " z "]"))
  (equals [_ v]
    (and (instance? Vec3 v)
         (let [^Vec3 v v]
           (and (m/== x (.x v))
                (m/== y (.y v))
                (m/== z (.z v))))))
  (hashCode [_] (mix-collection-hash (unchecked-int (dhash-code (dhash-code (dhash-code x) y) z)) 3))
  clojure.lang.IHashEq 
  (hasheq [_] (mix-collection-hash (unchecked-int (dhash-code (dhash-code (dhash-code x) y) z)) 3))
  Sequential
  Seqable
  (seq [_] (list x y z))
  Reversible
  (rseq [_] (list z y x))
  Indexed
  (nth [_ id] (case (unchecked-int id) 0 x 1 y 2 z (vec-throw-ioobe id 3)))
  (nth [_ id not-found] (case (unchecked-int id) 0 x 1 y 2 z not-found))
  ILookup
  (valAt [_ id] (when (vec-id-check 3 id) (case (unchecked-int id) 0 x 1 y 2 z)))
  (valAt [_ id not-found] (if (number? id) (case (unchecked-int id) 0 x 1 y 2 z not-found) not-found))
  Associative
  (containsKey [_ id] (m/<= 0 (unchecked-long id) 2))
  (assoc [_ k vl]
    (assert-number k)
    (case (unchecked-int k)
      0 (Vec3. vl y z)
      1 (Vec3. x vl z)
      2 (Vec3. x y vl)
      (vec-throw-ioobe k 2)))
  (entryAt [v k] (MapEntry. k (v k)))
  Counted
  (count [_] 3)
  IFn
  (invoke [_ id]
    (assert-number id)
    (case (unchecked-int id)
      0 x
      1 y
      2 z
      (vec-throw-ioobe id 2)))
  IReduce
  (reduce [_ f] (f (f x y) z))
  IReduceInit
  (reduce [_ f start] (f (f (f start x) y) z))
  IPersistentVector
  (length [_] 3)
  (assocN [v i x] (assoc v i x))
  (cons [_ v] (Vec4. x y z (double v)))
  IPersistentStack
  (pop [_] (vec2 x y))
  (peek [_] z)
  IPersistentCollection
  (equiv [v1 v2] (.equals v1 v2))
  (empty [_] [])
  prot/VectorProto
  (to-double-array [v] (double-array v))
  (to-acm-vec [v] (ArrayRealVector. (double-array v)))
  (to-vector [_] (vector x y z))
  (to-vec [_] (vector-of :double x y z))
  (as-vec [_ [x y z]] (Vec3. (or x 0.0) (or y 0.0) (or z 0.0)))
  (as-vec [_] (Vec3. 0.0 0.0 0.0))
  (fmap [_ f] (Vec3. (f x) (f y) (f z)))
  (approx [_] (Vec3. (m/approx x) (m/approx y) (m/approx z)))
  (approx [_ d] (Vec3. (m/approx x d) (m/approx y d) (m/approx z d)))
  (magsq [_] (m/+ (m/* x x) (m/* y y) (m/* z z)))
  (mag [_] (mag3 x y z))
  (dot [_ v2]
    (let [^Vec3 v2 v2] (m/+ (m/* x (.x v2)) (m/* y (.y v2)) (m/* z (.z v2)))))
  (add [_ v2] 
    (let [^Vec3 v2 v2] (Vec3. (m/+ x (.x v2)) (m/+ y (.y v2)) (m/+ z (.z v2)))))
  (sub [_ v2]
    (let [^Vec3 v2 v2] (Vec3. (m/- x (.x v2)) (m/- y (.y v2)) (m/- z (.z v2)))))
  (shift [_ v] (let [dv (double v)] (Vec3. (m/+ x dv) (m/+ y dv) (m/+ z dv))))
  (mult [_ v] (let [dv (double v)] (Vec3. (m/* x dv) (m/* y dv) (m/* z dv))))
  (emult [_ v] 
    (let [^Vec3 v v] (Vec3. (m/* x (.x v)) (m/* y (.y v)) (m/* z (.z v)))))
  (abs [_] (Vec3. (m/abs x) (m/abs y) (m/abs z)))
  (mx [_] (m/max x y z))
  (mn [_] (m/min x y z))
  (emx [_ v]
    (let [^Vec3 v v] (Vec3. (m/max (.x v) x) (m/max (.y v) y) (m/max (.z v) z))))
  (emn [_ v]
    (let [^Vec3 v v] (Vec3. (m/min (.x v) x) (m/min (.y v) y) (m/min (.z v) z))))
  (maxdim [_]
    (if (m/> x y)
      (if (m/> x z) 0 2)
      (if (m/> y z) 1 2)))
  (mindim [_]
    (if (m/< x y)
      (if (m/< x z) 0 2)
      (if (m/< y z) 1 2)))
  (base-from [v]
    (let [v2 (if (m/> (m/abs x) (m/abs y))
               (div (Vec3. (m/- z) 0.0 x) (m/hypot-sqrt x z))
               (div (Vec3. 0.0 z (m/- y)) (m/hypot-sqrt y z)))]
      [v v2 (prot/cross v v2)]))
  (sum [_] (m/+ x y z))
  (prod [_] (m/* x y z))
  (size [_] 3)
  (permute [p [^long i1 ^long i2 ^long i3]]
    (Vec3. (p i1) (p i2) (p i3)))
  (reciprocal [_] (Vec3. (m// x) (m// y) (m// z)))
  (interpolate [_ v2 t f]
    (let [^Vec3 v2 v2] (Vec3. (f x (.x v2) t)
                              (f y (.y v2) t)
                              (f z (.z v2) t))))
  (einterpolate [_ v2 v f]
    (let [^Vec3 v2 v2
          ^Vec3 v v]
      (Vec3. (f x (.x v2) (.x v))
             (f y (.y v2) (.y v))
             (f z (.z v2) (.z v)))))
  (econstrain [_ val1 val2] (let [dval1 (double val1)
                                  dval2 (double val2)]
                              (Vec3. (m/constrain x dval1 dval2)
                                     (m/constrain y dval1 dval2)
                                     (m/constrain z dval1 dval2))))
  (is-zero? [_] (and (m/zero? x) (m/zero? y) (m/zero? z)))
  (heading [v1] (angle-between v1 (Vec3. 1 0 0)))
  (cross [_ v2]
    (let [^Vec3 v2 v2
          cx (m/- (m/* y (.z v2)) (m/* (.y v2) z))
          cy (m/- (m/* z (.x v2)) (m/* (.z v2) x))
          cz (m/- (m/* x (.y v2)) (m/* (.x v2) y))]
      (Vec3. cx cy cz)))
  (perpendicular [v1 v2] (perpendicular3 v1 v2))
  (transform [_ o vx vy vz]
    (let [^Vec3 o o
          ^Vec3 vx vx
          ^Vec3 vy vy
          ^Vec3 vz vz]
      (Vec3. (m/+ (.x o) (m/* x (.x vx)) (m/* y (.x vy)) (m/* z (.x vz)))
             (m/+ (.y o) (m/* x (.y vx)) (m/* y (.y vy)) (m/* z (.y vz)))
             (m/+ (.z o) (m/* x (.z vx)) (m/* y (.z vy)) (m/* z (.z vz))))))
  (axis-rotate [_ angle axis]
    (let [^Vec3 axis axis
          ^Vec3 ax (normalize axis)
          axx (.x ax)
          axy (.y ax)
          axz (.z ax)
          cosa (m/cos angle)
          ^Vec3 sa (prot/mult ax (m/sin angle))
          sax (.x sa)
          say (.y sa)
          saz (.z sa)
          ^Vec3 cb (prot/mult ax (m/- 1.0 cosa))
          cbx (.x cb)
          cby (.y cb)
          cbz (.z cb)
          nx (m/+ (m/* x (m/+ (m/* axx cbx) cosa))
                  (m/* y (m/- (m/* axx cby) saz))
                  (m/* z (m/+ (m/* axx cbz) say)))
          ny (m/+ (m/* x (m/+ (m/* axy cbx) saz))
                  (m/* y (m/+ (m/* axy cby) cosa))
                  (m/* z (m/- (m/* axy cbz) sax)))
          nz (m/+ (m/* x (m/- (m/* axz cbx) say))
                  (m/* y (m/+ (m/* axz cby) sax))
                  (m/* z (m/+ (m/* axz cbz) cosa)))]
      (Vec3. nx ny nz)))
  (axis-rotate [v1 angle axis pivot]
    (prot/add (prot/axis-rotate (prot/sub v1 pivot) angle axis) pivot))
  (rotate [_ anglex angley anglez]
    (let [a (m/cos anglex)
          b (m/sin anglex)
          c (m/cos angley)
          d (m/sin angley)
          e (m/cos anglez)
          f (m/sin anglez)
          cex (m/* c e x)
          cfy (m/* c f y)
          dz (m/* d z)
          nx (m/+ (m/- cex cfy) dz)
          af (m/* a f)
          de (m/* d e)
          bde (m/* b de)
          ae (m/* a e)
          bdf (m/* b d f)
          bcz (m/* b c z)
          ny (m/- (m/+ (m/* (m/+ af bde) x) (m/* (m/- ae bdf) y)) bcz)
          bf (m/* b f)
          ade (m/* a de)
          adf (m/* a d f)
          be (m/* b e)
          acz (m/* a c z)
          nz (m/+ (m/* (m/- bf ade) x) (m/* (m/+ adf be) y) acz)]
      (Vec3. nx ny nz)))
  (to-polar [v1]
    (let [^double r (prot/mag v1)
          zr (m// z r)
          theta (cond
                  (m/<= zr -1.0) m/PI
                  (m/>= zr 1.0) 0
                  :else (m/acos zr))
          phi (m/atan2 y x)]
      (Vec3. r theta phi)))
  (from-polar [_]
    (let [st (m/sin y)
          ct (m/cos y)
          sp (m/sin z)
          cp (m/cos z)]
      (Vec3. (m/* x st cp)
             (m/* x st sp)
             (m/* x ct)))))

;; Create Vec2 and add all necessary protocols
(deftype Vec2 [^double x ^double y]
  Object
  (toString [_] (str "#vec2 [" x ", " y "]"))
  (equals [_ v]
    (and (instance? Vec2 v)
         (let [^Vec2 v v]
           (and (m/== x (.x v))
                (m/== y (.y v))))))
  (hashCode [_] (mix-collection-hash (unchecked-int (dhash-code (dhash-code x) y)) 2))
  clojure.lang.IHashEq 
  (hasheq [_] (mix-collection-hash (unchecked-int (dhash-code (dhash-code x) y)) 2))
  Sequential
  Seqable
  (seq [_] (list x y))
  Reversible
  (rseq [_] (list y x))
  Indexed
  (nth [_ id] (case (unchecked-int id) 0 x 1 y (vec-throw-ioobe id 2)))
  (nth [_ id not-found] (case (unchecked-int id) 0 x 1 y not-found))
  ILookup
  (valAt [_ id] (when (vec-id-check 2 id) (case (unchecked-int id) 0 x 1 y)))
  (valAt [_ id not-found] (if (number? id) (case (unchecked-int id) 0 x 1 y not-found) not-found))
  Associative
  (containsKey [_ id] (m/<= 0 (unchecked-long id) 1))
  (assoc [_ k vl]
    (assert-number k)
    (case (unchecked-int k)
      0 (Vec2. vl y)
      1 (Vec2. x vl)
      (vec-throw-ioobe k 2)))
  (entryAt [v k] (MapEntry. k (v k)))
  Counted
  (count [_] 2)
  IFn
  (invoke [_ id]
    (assert-number id)
    (case (unchecked-int id)
      0 x
      1 y
      (vec-throw-ioobe id 2)))
  IReduce
  (reduce [_ f] (f x y))
  IReduceInit
  (reduce [_ f start] (f (f start x) y))
  IPersistentVector
  (length [_] 2)
  (assocN [v i x] (assoc v i x))
  (cons [_ v] (Vec3. x y (double v)))
  IPersistentStack
  (pop [_] [x])
  (peek [_] y)
  IPersistentCollection
  (equiv [v1 v2] (.equals v1 v2))
  (empty [_] [])
  prot/VectorProto
  (to-double-array [v] (double-array v))
  (to-acm-vec [v] (ArrayRealVector. (double-array v)))
  (to-vector [_] (vector x y))
  (to-vec [_] (vector-of :double x y))
  (as-vec [_ [x y]] (Vec2. (or x 0.0) (or y 0.0)))
  (as-vec [_] (Vec2. 0.0 0.0))
  (fmap [_ f] (Vec2. (f x) (f y)))
  (approx [_] (Vec2. (m/approx x) (m/approx y)))
  (approx [_ d] (Vec2. (m/approx x d) (m/approx y d)))
  (magsq [_] (m/+ (m/* x x) (m/* y y)))
  (mag [_] (mag2 x y))
  (dot [_ v2] 
    (let [^Vec2 v2 v2] (m/+ (m/* x (.x v2)) (m/* y (.y v2)))))
  (add [_ v2] 
    (let [^Vec2 v2 v2] (Vec2. (m/+ x (.x v2)) (m/+ y (.y v2)))))
  (sub [_ v2]
    (let [^Vec2 v2 v2] (Vec2. (m/- x (.x v2)) (m/- y (.y v2)))))
  (shift [_ v] (let [dv (double v)] (Vec2. (m/+ x dv) (m/+ y dv))))
  (mult [_ v] (let [dv (double v)] (Vec2. (m/* x dv) (m/* y dv))))
  (emult [_ v] 
    (let [^Vec2 v v] (Vec2. (m/* x (.x v)) (m/* y (.y v)))))
  (abs [_] (Vec2. (m/abs x) (m/abs y)))
  (mx [_] (m/max x y))
  (mn [_] (m/min x y))
  (emx [_ v]
    (let [^Vec2 v v] (Vec2. (m/max (.x v) x) (m/max (.y v) y))))
  (emn [_ v]
    (let [^Vec2 v v] (Vec2. (m/min (.x v) x) (m/min (.y v) y))))
  (maxdim [_]
    (if (m/> x y) 0 1))
  (mindim [_]
    (if (m/< x y) 0 1))
  (base-from [v]
    [v (prot/perpendicular v)])
  (sum [_] (m/+ x y))
  (prod [_] (m/* x y))
  (size [_] 2)
  (permute [p [^long i1 ^long i2]]
    (Vec2. (p i1) (p i2)))
  (reciprocal [_] (Vec2. (m// x) (m// y)))
  (interpolate [_ v2 t f]
    (let [^Vec2 v2 v2] (Vec2. (f x (.x v2) t)
                              (f y (.y v2) t))))
  (einterpolate [_ v2 v f]
    (let [^Vec2 v2 v2
          ^Vec2 v v]
      (Vec2. (f x (.x v2) (.x v))
             (f y (.y v2) (.y v)))))
  (econstrain [_ val1 val2] (let [dval1 (double val1)
                                  dval2 (double val2)]
                              (Vec2. (m/constrain x dval1 dval2)
                                     (m/constrain y dval1 dval2))))
  (is-zero? [_] (and (m/zero? x) (m/zero? y)))
  (heading [_] (m/atan2 y x))
  (cross [_ v]
    (let [^Vec2 v v]
      (m/- (m/* x (.y v)) (m/* y (.x v)))))
  (rotate [_ angle]
    (let [sa (m/sin angle)
          ca (m/cos angle)
          nx (m/- (m/* x ca) (m/* y sa))
          ny (m/+ (m/* x sa) (m/* y ca))]
      (Vec2. nx ny)))
  (perpendicular [_]
    (normalize (Vec2. (m/- y) x)))
  (transform [_ o vx vy]
    (let [^Vec2 o o
          ^Vec2 vx vx
          ^Vec2 vy vy]
      (Vec2. (m/+ (.x o) (m/* x (.x vx)) (m/* y (.x vy))) (m/+ (.y o) (m/* x (.y vx)) (m/* y (.y vy))))))
  (to-polar [v]
    (Vec2. (prot/mag v) (prot/heading v)))
  (from-polar [_]
    (Vec2. (m/* x (m/cos y))
           (m/* x (m/sin y)))))

;;

(def ^{:deprecated "v1.3.0" :doc "Same as [[fmap]]. Deprecated."} applyf prot/fmap)
(def ^{:deprecated "v1.5.0" :doc "Same as [[vec->Vec]]. Deprecated."} to-vec prot/to-vec)

;; protocol methods mapped

(defn vec->array
  "Converts to double array"
  ^doubles [v] (prot/to-double-array v))

(defn vec->seq
  "Converts to sequence (same as seq)"
  [v]
  (cond
    (instance? RealVector v) (seq (prot/to-double-array v))
    (number? v) (list v)
    :else (seq v)))

(defn vec->vector
  "Converts to a Clojure vector, allow non-numerical entries"
  [v]
  (prot/to-vector v))

(defn vec->RealVector
  "Converts to an Apache Commons Math `RealVector` (`ArrayRealVector`). Same as [[real-vector]]."
  ^RealVector [v]
  (prot/to-acm-vec v))

(defn real-vector
  "Converts to an Apache Commons Math `RealVector` (`ArrayRealVector`). Same as [[vec->RealVector]]."
  ^RealVector [v]
  (prot/to-acm-vec v))

(defn vec->Vec
  "Converts to Clojure primitive vector `Vec`."
  [v] 
  (prot/to-vec v))

(defn as-vec
  "Creates a vector of the same type and dimension as `v`, filled from a sequence `xs`.

  Parameters:

  - `v`: a vector whose type and size determine the shape of the result.
  - `xs` (optional): values to fill in, taken in order; missing values default to `0.0`, extra values are ignored. When omitted, returns the zero vector of `v`'s type and size.

  Used internally by [[normalize]] and its variants to produce a zero vector when the input vector's magnitude is zero."
  ([v] (prot/as-vec v))
  ([v xs] (prot/as-vec v xs)))

(defn size
  "Returns elements count of the vector."
  ^long [v] (prot/size v))

(defn fmap
  "Applies a function `f` to every element of `v`, returning a new vector of the same type and dimension.

  For a scalar (`Number`), `f` is applied once to the value itself. Unlike `map`, the result is never a lazy sequence.

  See also [[approx]] (a common special case, rounding every element)."
  [v f]
  (prot/fmap v f))

(defn magsq
  "Returns length of the vector squared.

  Cheaper than [[mag]] since it avoids the square root; prefer it when only comparing magnitudes."
  ^double [v] (prot/magsq v))

(defn mag
  "Returns the length (Euclidean norm) of the vector.

  For `Vec2`, `Vec3` and `Vec4` the length is correct over the whole range of doubles (no overflow or underflow of the squares, for example `1e200` components)."
  ^double [v] (prot/mag v))

(defn approx
  "Rounds every element of `v` to `d` (default: 2) decimal places, returning a vector of the same type and dimension."
  ([v] (prot/approx v 2))
  ([v d] (prot/approx v d)))

(defn delta-eq
  "Equality with given absolute (and/or relative) tolerance. Default 1.0e-6 absolute tolerance.

  Vectors of different lengths are never equal: `sub`'s elementwise subtraction silently
  truncates to the shorter length (e.g. via `map`), so without this check a vector would
  compare equal to any prefix of itself, and any vector would compare equal to an empty one.

  With a relative tolerance (`rel-tol`), the combined tolerance is `max(abs-tol, rel-tol * max(mag(v1), mag(v2)))`, mirroring [[fastmath.core/delta-eq]]'s scalar convention."
  ([v1 v2] (delta-eq v1 v2 1.0e-6))
  ([v1 v2 ^double abs-tol]
   (and (m/== (size v1) (size v2))
        (m/near-zero? (mag (prot/sub v1 v2)) abs-tol)))
  ([v1 v2 ^double abs-tol ^double rel-tol]
   (and (m/== (size v1) (size v2))
        (m/< (mag (prot/sub v1 v2)) (m/max abs-tol (m/* rel-tol (m/max (mag v1) (mag v2))))))))

(defn edelta-eq
  "Element-wise equality with given absolute (and/or relative) toleance. Default 1.0e-6 absolute tolerance."
  ([v1 v2] (edelta-eq v1 v2 1.0e-6))
  ([v1 v2 ^double abs-tol]
   (and (m/== (size v1) (size v2))
        (every? identity (map (fn [^double a ^double b]
                                (m/delta-eq a b abs-tol)) v1 v2))))
  ([v1 v2 ^double abs-tol ^double rel-tol]
   (and (m/== (size v1) (size v2))
        (every? identity (map (fn [^double a ^double b]
                                (m/delta-eq a b abs-tol rel-tol)) v1 v2)))))

(defn dot
  "Dot product of two vectors: the sum of the elementwise products.

  Equal to [[magsq]] when both arguments are the same vector."
  ^double [v1 v2] (prot/dot v1 v2))

(defn add
  "Sum of two vectors, elementwise.

  With one argument, returns `v` unchanged. When `v1` and `v2` are variable-length sequences of different lengths, the result is truncated to the shorter length."
  ([v] v)
  ([v1 v2] (prot/add v1 v2)))

(defn sub
  "Subtraction of two vectors, elementwise.

  With one argument, returns the negation of `v` (`v` multiplied by `-1.0`). When `v1` and `v2` are variable-length sequences of different lengths, the result is truncated to the shorter length."
  ([v] (prot/mult v -1.0))
  ([v1 v2] (prot/sub v1 v2)))

(defn shift
  "Adds a value `x` to every element of `v`.

  With one argument, returns `v` unchanged."
  ([v] v)
  ([v x] (prot/shift v x)))

(defn mult
  "Multiplies every element of `v` by number `x`.

  With one argument, returns `v` unchanged."
  ([v] v)
  ([v x] (prot/mult v x)))

(defn emult
  "Element-wise vector multiplication (Hadamard product).

  With one argument, returns `v1` unchanged. When `v1` and `v2` are variable-length sequences of different lengths, the result is truncated to the shorter length."
  ([v1] v1)
  ([v1 v2] (prot/emult v1 v2)))

(defn abs
  "Absolute value of vector elements"
  [v] (prot/abs v))

(defn mx
  "Maximum value of vector elements"
  ^double [v] (prot/mx v))

(defn mn
  "Minimum value of vector elements"
  ^double [v] (prot/mn v))

(defn emx
  "Element-wise max from two vectors. When `v1` and `v2` are variable-length sequences of different lengths, the result is truncated to the shorter length."
  [v1 v2] (prot/emx v1 v2))

(defn emn
  "Element-wise min from two vectors. When `v1` and `v2` are variable-length sequences of different lengths, the result is truncated to the shorter length."
  [v1 v2] (prot/emn v1 v2))

(defn maxdim
  "Index of the maximum value. On ties, returns the index of the first occurrence."
  ^long [v] (prot/maxdim v))

(defn mindim
  "Index of the minimum value. On ties, returns the index of the first occurrence."
  ^long [v] (prot/mindim v))

(defn base-from
  "Returns a list of mutually perpendicular vectors derived from `v`, forming an orthogonal basis.

  The first element is `v` itself, unchanged (not normalized). The remaining elements are unit vectors: for `Vec2`, a single unit vector perpendicular to `v` (see [[perpendicular]]); for `Vec3`, a unit vector perpendicular to `v`, followed by their [[cross]] product (which has the same magnitude as `v`, since the second element is a unit vector).

  Only implemented for `Vec2` and `Vec3`."
  [v] (prot/base-from v))

(defn sum
  "Sum of elements. With no arguments, returns `0.0` (the identity for addition)."
  (^double [] 0.0)
  (^double [v] (prot/sum v)))

(defn prod
  "Product of elements. With no arguments, returns `1.0` (the identity for multiplication)."
  (^double [] 1.0)
  (^double [v] (prot/prod v)))

(defn permute
  "Permutes vector elements with given indices `idxs`, i.e. returns a vector where element `i` is `(v (idxs i))`.

  Indices may repeat or be omitted (the result has the same dimension as `idxs`, not `v`).

  Not implemented for `Number`, `double` arrays, `RealVector` or `ArrayVec` (no reordering applies to a scalar, and those representations don't support it)."
  [v idxs] (prot/permute v idxs))

(defn reciprocal
  "Reciprocal (`1/x`) of every element. An element equal to `0.0` produces `##Inf` (or `##-Inf` for `-0.0`), not an exception."
  [v] (prot/reciprocal v))

(defn interpolate 
  "Interpolates between two vectors, elementwise.

  Parameters:

  - `v1`, `v2`: the vectors to interpolate between.
  - `t`: interpolation parameter, typically in `[0,1]` (`0` returns `v1`, `1` returns `v2`), though values outside this range are not rejected.
  - `f` (optional, default [[fastmath.core/lerp]]): a function of `(x1 x2 t)` applied to each pair of corresponding elements.

  See also [[lerp]], [[einterpolate]] (per-element `t`)."
  ([v1 v2 t] (prot/interpolate v1 v2 t m/lerp))
  ([v1 v2 t f] (prot/interpolate v1 v2 t f)))

(defn lerp
  "Linear interpolation of vectors. Same as [[interpolate]] with the default (`lerp`) interpolation function."
  [v1 v2 t] (prot/interpolate v1 v2 t m/lerp))

(defn einterpolate 
  "Interpolates between two vectors, elementwise, with a separate interpolation parameter per element.

  Parameters:

  - `v1`, `v2`: the vectors to interpolate between.
  - `v`: a vector of per-element interpolation parameters, same dimension as `v1`/`v2`.
  - `f` (optional, default [[fastmath.core/lerp]]): a function of `(x1 x2 t)` applied to each triple of corresponding elements.

  See also [[interpolate]] (single shared `t`)."
  ([v1 v2 v] (prot/einterpolate v1 v2 v m/lerp))
  ([v1 v2 v f] (prot/einterpolate v1 v2 v f)))

(defn econstrain
  "Clamps every element of `v` to the closed interval `[mn, mx]`, returning a vector of the same type and dimension."
  [v mn mx] (prot/econstrain v mn mx))

(defn is-zero?
  "Checks if every element of `v` is exactly `0.0`. Same as [[zero?]]."
  [v] (prot/is-zero? v))

(defn zero?
  "Checks if every element of `v` is exactly `0.0`. Same as [[is-zero?]].

  See also [[near-zero?]] for a tolerance-based check."
  [v] (prot/is-zero? v))

(defn is-near-zero?
  "Checks if [[mag]] of `v` is within the given absolute (and/or relative) tolerance of zero. Default 1.0e-6 absolute tolerance. Same as [[near-zero?]]."
  ([v] (is-near-zero? v 1.0e-6))
  ([v ^double abs-tol] (m/near-zero? (mag v) abs-tol))
  ([v ^double abs-tol ^double rel-tol] (m/near-zero? (mag v) abs-tol rel-tol)))

(defn near-zero?
  "Checks if [[mag]] of `v` is within the given absolute (and/or relative) tolerance of zero. Default 1.0e-6 absolute tolerance. Same as [[is-near-zero?]]."
  ([v] (near-zero? v 1.0e-6))
  ([v ^double abs-tol] (m/near-zero? (mag v) abs-tol))
  ([v ^double abs-tol ^double rel-tol] (m/near-zero? (mag v) abs-tol rel-tol)))

(defn heading
  "Angle, in radians, between `v` and the primary axis unit vector `[1,0,...]`.

  For a 2d vector in any representation (`Vec2`, a two element sequence, a `double` array or `RealVector` of length 2), this is the signed polar angle `atan2(y, x)`, ranging over the full circle from `-π` to `π`.

  For every other dimension (`Vec3`, `Vec4`, longer sequences, `double` arrays, `RealVector`), this is the unsigned angle computed via [[angle-between]] against `[1,0,...,0]`, ranging from `0` to `π`. Because that angle depends only on the dot product with the primary axis, it captures the vector's tilt away from that axis but not its full direction: for 3 or more dimensions it is degenerate, e.g. `(heading [-1 4 0])` and `(heading [-1 -4 0])` return the same value, since both vectors share the same `x` component and magnitude.

  See also [[angle-between]]."
  ^double [v] (prot/heading v))

(defn cross
  "Cross product of two vectors.

  For `Vec2`, returns a scalar: the signed magnitude of the cross product (equivalently, the z-component if both vectors were embedded in the xy-plane of 3d space), positive when `v2` is counter-clockwise from `v1`.

  For `Vec3`, returns a `Vec3` perpendicular to both `v1` and `v2`, following the right-hand rule, with magnitude equal to `mag(v1) * mag(v2) * sin(angle-between v1 v2)`.

  Not implemented for `Vec4` or other representations.

  See also [[triple-product]]."
  [v1 v2] (prot/cross v1 v2))

(defn rotate
  "Rotates `v` by the given angle(s), in radians.

  Parameters:

  - `[v angle]`: rotates a `Vec2` counter-clockwise by `angle` around the origin.
  - `[v angle-x angle-y angle-z]`: rotates a `Vec3` by successive Euler rotations around the x, y and z axes (in that order), by `angle-x`, `angle-y` and `angle-z` respectively.

  Only implemented for `Vec2` (2-arity) and `Vec3` (4-arity).

  See also [[axis-rotate]] (rotation around an arbitrary axis)."
  ([v angle] (prot/rotate v angle))
  ([v angle-x angle-y angle-z] (prot/rotate v angle-x angle-y angle-z)))

(defn axis-rotate
  "Rotates a `Vec3` by `angle` radians around an arbitrary `axis`, following the right-hand rule (`axis` need not be normalized).

  Parameters:

  - `[v angle axis]`: rotates `v` around `axis` through the origin.
  - `[v angle axis pivot]`: rotates `v` around an axis parallel to `axis` passing through `pivot`; equivalent to translating `v` by `-pivot`, rotating, then translating back.

  Only implemented for `Vec3`.

  See also [[rotate]] (fixed-axis Euler rotation)."
  ([v angle axis] (prot/axis-rotate v angle axis))
  ([v angle axis pivot] (prot/axis-rotate v angle axis pivot)))

(defn perpendicular
  "Returns a unit vector perpendicular to the input.

  Parameters:

  - `[v]`: for `Vec2`, the unique (up to sign) unit vector perpendicular to `v`.
  - `[v1 v2]`: for `Vec3`, the unit vector perpendicular to both `v1` and `v2` (normalized [[cross]] product).

  Only implemented for `Vec2` (1-arity) and `Vec3` (2-arity)."
  ([v] (prot/perpendicular v))
  ([v1 v2] (prot/perpendicular v1 v2)))

(defn transform
  "Transforms vector.

  Maps point to a coordinate system defined by origin, vx, vy and vz (as bases).

  Only for `Vec2` and `Vec3` types."
  ([v o vx vy] (prot/transform v o vx vy))
  ([v o vx vy vz] (prot/transform v o vx vy vz)))

(defn to-polar
  "Converts `v` to polar (2d) or spherical (3d) coordinates, returned as a vector of the same type.

  For `Vec2`: `[r theta]`, where `r` is the magnitude ([[mag]]) and `theta` is the polar angle ([[heading]]).

  For `Vec3`: `[r theta phi]`, where `r` is the magnitude, `theta` is the angle from the positive z axis (`0` at the north pole, `π` at the south pole), and `phi` is the azimuthal angle in the xy-plane (`atan2(y, x)`).

  Only implemented for `Vec2` and `Vec3`.

  See also [[from-polar]] (inverse)."
  [v] (prot/to-polar v))

(defn from-polar
  "Converts `v` from polar (2d) or spherical (3d) coordinates back to Cartesian coordinates, using the same `[r theta]`/`[r theta phi]` convention as [[to-polar]], which it inverts.

  Only implemented for `Vec2` and `Vec3`."
  [v] (prot/from-polar v))

(defn triple-product
  "Scalar triple product of three 3d vectors: `a . (b x c)`.

  Equal to the signed volume of the parallelepiped spanned by `a`, `b` and `c`; zero when the three are coplanar. Antisymmetric under swapping any two arguments (the sign flips)."
  ^double [a b c]
  (dot a (cross b c)))

;; creators

(defn vec2
  "Creates a 2d vector (`Vec2`).

  Accepts `x` and `y` components directly, a two-element sequence `[x y]`, or no arguments for the zero vector `[0.0 0.0]`.

  See also [[vec3]], [[vec4]], [[array-vec]]."
  ([x y] (Vec2. x y))
  ([[x y]] (Vec2. x y))
  ([] (Vec2. 0.0 0.0)))

(defn vec3
  "Creates a 3d vector (`Vec3`).

  Accepts `x`, `y` and `z` components directly, an existing `Vec2` plus a `z` component, a three-element sequence `[x y z]`, or no arguments for the zero vector `[0.0 0.0 0.0]`.

  See also [[vec2]], [[vec4]], [[array-vec]]."
  ([x y z] (Vec3. x y z))
  ([^Vec2 v z] (Vec3. (.x v) (.y v) z))
  ([[x y z]] (Vec3. x y z))
  ([] (Vec3. 0.0 0.0 0.0)))

(defn vec4
  "Creates a 4d vector (`Vec4`).

  Accepts `x`, `y`, `z` and `w` components directly, an existing `Vec3` plus a `w` component, an existing `Vec2` plus `z` and `w` components, a four-element sequence `[x y z w]`, or no arguments for the zero vector `[0.0 0.0 0.0 0.0]`.

  See also [[vec2]], [[vec3]], [[array-vec]]."
  ([x y z w] (Vec4. x y z w))
  ([^Vec3 v w] (Vec4. (.x v) (.y v) (.z v) w))
  ([^Vec2 v z w] (Vec4. (.x v) (.y v) z w))
  ([[x y z w]] (Vec4. x y z w))
  ([] (Vec4. 0.0 0.0 0.0 0.0)))

(defn array-vec
  "Creates ArrayVec type based on provided sequence `xs`."
  [xs]
  (ArrayVec. (double-array xs)))

(defn make-vector
  "Creates a zero vector of the given number of dimensions, using the most specific available type.

  Parameters:

  - `dims`: target dimension count. Returns `0.0` for `1`, [[vec2]], [[vec3]] or [[vec4]] for `2`, `3` or `4`, and a `double` array of zeros for `5` or more. Returns `nil` for `dims` less than `1`.
  - `xs` (optional): initial values, filled into the created vector via [[as-vec]] (extra values are dropped, missing values default to `0.0`)."
  ([dims xs] (prot/as-vec (make-vector dims) xs))
  ([^long dims]
   (when (m/pos? dims)
     (case dims
       1 0.0
       2 (vec2)
       3 (vec3)
       4 (vec4)
       (double-array dims)))))

;; ## Common vector functions

(defn div
  "Vector division by a number or the reciprocal of a vector.

  The vector is multiplied by `1/v`. When `1/v` is not an accurate number, it overflows (`v` below 5.6e-309) or it is subnormal (`v` above 4.5e307), every element is divided by `v` instead, so the result is correct for the whole range of doubles."
  ([v1 ^double v] (let [r (m// v)]
                    (if (and (or (m/inf? r) (m/< (m/abs r) Double/MIN_NORMAL))
                             (m/not-zero? v) (not (m/inf? v)))
                      (prot/fmap v1 (fn ^double [^double x] (m// x v)))
                      (prot/mult v1 r))))
  ([v1] (prot/reciprocal v1)))

(defn ediv
  "Element-wise division of two vectors."
  [v1 v2]
  (prot/emult v1 (prot/reciprocal v2)))

(defn zero-count
  "Counts the number of elements of `v` equal to `0.0`.

  See also [[nonzero-count]]."
  [v]
  (reduce (fn [^long cnt ^double x]
            (if (m/zero? x) (m/inc cnt) cnt)) 0 v))

(defn clamp
  "Clamps the elements of vector `v` element-wise between a minimum (`mn`) and maximum (`mx`) value.

  In the single-arity version `[v]`, elements are clamped between 0.0 and `Double/MAX_VALUE`."
  ([v mn mx] (prot/econstrain v mn mx))
  ([v] (prot/econstrain v 0.0 Double/MAX_VALUE)))

(defn nonzero-count
  "Counts the number of elements of `v` not equal to `0.0`.

  See also [[zero-count]]."
  [v]
  (reduce (fn [^long cnt ^double x]
            (if (m/zero? x) cnt (m/inc cnt))) 0 v))

(defn average-vectors
  "Computes the average (centroid) of a collection of vectors.

  Parameters:

  - `[vs]`: averages all vectors in `vs`.
  - `[init vs]`: averages `init` together with all vectors in `vs` (`init` counts as one additional vector, not a separate running accumulator); the result is divided by `(inc (count vs))`, the total number of vectors including `init`.

  See also [[average]] (mean of a single vector's own elements, not across multiple vectors)."
  ([init vs]
   (div (reduce prot/add init vs) (m/inc (size vs))))
  ([vs] (average-vectors (first vs) (rest vs))))

(defn average
  "Computes the mean, or weighted mean, of the elements of `v`.

  Parameters:

  - `[v]`: unweighted arithmetic mean, `sum(v) / size(v)`.
  - `[v weights]`: weighted mean, `dot(v, weights) / sum(weights)`.

  See also [[average-vectors]] (average across multiple vectors, not within one)."
  (^double [v] (m// (sum v) (size v)))
  (^double [v weights] (m// (dot v weights) (sum weights))))

(defn dist
  "Euclidean distance between vectors"
  ^double [v1 v2]
  (mag (prot/sub v1 v2)))

(defn dist-sq
  "Squared Euclidean distance between vectors"
  ^double [v1 v2]
  (magsq (prot/sub v1 v2)))

(defn dist-abs
  "Manhattan distance between vectors"
  ^double [v1 v2]
  (sum (prot/abs (prot/sub v1 v2))))

(defn dist-cheb
  "Chebyshev distance between vectors: the maximum absolute elementwise difference."
  ^double [v1 v2]
  (mx (prot/abs (prot/sub v1 v2))))

(defn dist-discrete
  "Computes the discrete distance between two vectors `v1` and `v2`.

  This is the number of positions where the corresponding elements are considered different.
  With an optional absolute tolerance `eps`, elements at index `i` are considered different if `|v1_i - v2_i| > eps`. Equal elements, including equal infinities, and two `##NaN`s count as the same.

  Returns the count of differing elements."
  (^double [v1 v2] (dist-discrete v1 v2 0.0))
  (^double [v1 v2 ^double eps]
   (let [same? (fn [^double a ^double b]
                 (or (m/== a b) (m/<= (m/abs (m/- a b)) eps) (and (m/nan? a) (m/nan? b))))]
     (double (reduce (fn [^long acc same] (if same acc (m/inc acc))) 0
                     (map same? (vec->seq v1) (vec->seq v2)))))))

(defn dist-canberra
  "Canberra distance: the sum, over each element pair, of `|x1-x2| / (|x1|+|x2|)`.

  A pair where both elements are `0.0` contributes `0.0` to the sum rather than `0.0/0.0` (`##NaN`)."
  ^double [v1 v2]
  (let [num (prot/abs (prot/sub v1 v2))
        denom (prot/fmap (prot/add (prot/abs v1) (prot/abs v2)) (fn [^double v] (if (m/zero? v) 0.0 (m// v))))]
    (sum (prot/emult num denom))))

(defn dist-emd
  "Earth Mover's Distance (1d, exact): the sum of absolute differences of the cumulative sums of `v1` and `v2`, `sum_i |sum_{j<=i} (v1_j - v2_j)|`.

  `v1` and `v2` are values over the same ordered positions (e.g. histogram bins). The last term is the mass difference, so vectors of unequal total mass have a positive distance (as Apache Commons Math `EarthMoversDistance`)."
  ^double [v1 v2]
  (first (reduce (fn [[^double s ^double l] [^double a ^double b]]
                   (let [l (m/- (m/+ a l) b)]
                     [(m/+ s (m/abs l)) l])) [0.0 0.0] (map vector v1 v2))))

(defn dist-ang
  "Angular distance: the angle between `v1` and `v2` (see [[angle-between]]), scaled to `[0,1]` by dividing by π.

  Computed from the unit vectors as `2 atan2(|u1-u2|, |u1+u2|)`, accurate also for (nearly) parallel vectors: `0.0` for `v` and `3v`. Returns `##NaN` if either vector is zero. Vectors whose length overflows or underflows are not rescaled, see `fastmath.distance/angular`."
  ^double [v1 v2]
  (let [m1 (mag v1)
        m2 (mag v2)]
    (if (or (m/zero? m1) (m/zero? m2))
      ##NaN
      (let [u1 (prot/mult v1 (m// m1))
            u2 (prot/mult v2 (m// m2))]
        (m/* 2.0 m/M_1_PI (m/atan2 (mag (prot/sub u1 u2)) (mag (prot/add u1 u2))))))))

(defn sim-cos
  "Cosine similarity: the cosine of the angle between `v1` and `v2`, ranging from `-1` (opposite direction) to `1` (same direction), `0` when perpendicular. The result is clamped to `[-1,1]` against rounding.

  Returns `##NaN` if either vector is zero (undefined direction). Vectors whose length overflows or underflows are not rescaled and give a wrong value, see `fastmath.distance/cosine`."
  ^double [v1 v2]
  (let [c (m// (dot v1 v2) (m/* (mag v1) (mag v2)))]
    (if (m/nan? c) c (m/constrain c -1.0 1.0))))

(def ^{:doc "Map of available named distance functions, keyed by the keyword accepted by [[distance]]: `:euclidean`/`:euclide` and `:euclidean-sq`/`:euclid-sq` (aliases for [[dist]]/[[dist-sq]]), `:abs` ([[dist-abs]]), `:cheb`/`:chebyshev` ([[dist-cheb]]), `:canberra` ([[dist-canberra]]), `:emd` ([[dist-emd]]), `:angular` ([[dist-ang]]), `:discrete` ([[dist-discrete]])."}
  distances {:euclide dist
             :euclid-sq dist-sq
             :euclidean dist
             :euclidean-sq dist-sq
             :abs dist-abs
             :cheb dist-cheb
             :chebyshev dist-cheb
             :canberra dist-canberra
             :emd dist-emd
             :angular dist-ang
             :discrete dist-discrete})

(defn distance
  "Distance between two vectors, dispatched by a named method (default: `:euclidean`).

  See [[distances]] for the full list of available `distance-method` keywords."
  (^double [v1 v2] (distance :euclidean v1 v2))
  (^double [distance-method v1 v2] ((distances distance-method) v1 v2)))

(defn normalize
  "Returns a new vector of the same direction as `v` and magnitude of 1.

  If `v` is a zero vector (magnitude is zero), returns a zero vector of the same type. A vector with finite elements is normalized also when its length is not representable (above the largest double, for example `(1.7e308, 1.7e308)`)."
  [v]
  (let [m (mag v)]
    (cond
      (m/zero? m) (as-vec v)
      ;; the length overflows: half of the vector is not longer than the largest double (4 elements at most)
      (m/inf? m) (let [h (prot/mult v 0.5)
                       mh (mag h)]
                   (if (m/inf? mh)
                     (div v m) ;; an infinite element
                     (div h mh)))
      :else (div v m))))

(defn normalize-L2
  "Alias for [[normalize]]."
  [v]
  (normalize v))

(defn normalize-L2sq
  "Divides `v` by its squared L2 norm ([[magsq]]).

  Unlike [[normalize]]/[[normalize-L1]]/[[normalize-LInf]], the result does not have unit length: its magnitude is `1 / mag(v)`, not `1`. Useful in formulas that call for dividing by the squared norm directly (e.g. vector reflection/inversion), rather than for producing a direction vector.

  If `v` is a zero vector (magnitude is zero), returns a zero vector of the same type."
  [v]
  (let [m (magsq v)]
    (if (m/zero? m)
      (as-vec v)
      (div v m))))

(defn normalize-L1
  "Returns a new vector of the same direction as `v`, scaled so its L1 (sum-of-absolute-values) norm is 1.

  If `v` is a zero vector (L1 norm is zero), returns a zero vector of the same type."
  [v]
  (let [s (sum (abs v))]
    (if (m/zero? s)
      (as-vec v)
      (div v s))))

(defn normalize-LInf
  "Returns a new vector of the same direction as `v`, scaled so its L-infinity (maximum absolute element) norm is 1.

  If `v` is a zero vector (L-infinity norm is zero), returns a zero vector of the same type."
  [v]
  (let [m (mx (abs v))]
    (if (m/zero? m)
      (as-vec v)
      (div v m))))

(defn set-mag
  "Returns a new vector in the direction of `v`, with magnitude ([[mag]]) equal to `len`.

  A negative `len` flips the direction instead (the resulting magnitude is `abs(len)`, since [[mag]] is never negative)."
  [v ^double len]
  (prot/mult (normalize v) len))

(defn limit
  "Caps the magnitude of `v` at `len`.

  Returns `v` unchanged (the same value) if its magnitude is already `<= len`; otherwise returns [[set-mag]] applied with `len`."
  [v ^double len]
  (if (m/> (magsq v) (m/* len len))
    (set-mag v len)
    v))

(defn angle-between
  "Returns the angle between two vectors in radians.

  The angle is always positive and lies between 0 and π.
  Returns 0 if either vector is zero."
  ^double [v1 v2]
  (if (or (is-zero? v1) (is-zero? v2))
    0
    (let [d (dot v1 v2)
          amt (m// d (m/* (mag v1) (mag v2)))]
      (cond
        (m/<= amt -1.0) m/PI
        (m/>= amt 1.0) 0
        :else (m/acos amt)))))

(defn relative-angle-between
  "Returns the difference between the heading of `v2` and the heading of `v1`.
  The heading is the angle relative to the positive primary axis ([1,0,...]).
  For 2D vectors, this is the difference between their polar angles.

  Returns a value from -2π to 2π.

  See also [[angle-between]] (absolute angle between vectors) and [[heading]]."
  ^double [v1 v2]
  (m/- (heading v2) (heading v1)))

(defn aligned?
  "Checks if two vectors are aligned, meaning they point in approximately the same direction.
  This is determined by checking if the angle between them (calculated using [[angle-between]])
  is less than the specified `tolerance`.

  Defaults to an absolute tolerance of `1.0e-6`."
  ([v1 v2 ^double tol]
   (m/< (angle-between v1 v2) tol))
  ([v1 v2]
   (m/< (angle-between v1 v2) 1.0e-6)))

(defn faceforward
  "Flips vector `n` if `dot(n, v)` is negative. Returns `n` if `dot(n, v)` is non-negative. Useful for ensuring consistent vector orientation, such as making a normal vector face towards a reference vector `v`."
  [n v]
  (if (m/neg? (dot n v)) 
    (sub n)
    n))

(defn project
  "Calculates the vector projection of `v1` onto `v2`.
  The projection is a vector along the direction of `v2` that represents the component of `v1` in that direction."
  [v1 v2]
  (mult v2 (m// (dot v1 v2) (magsq v2))))

(defn generate-vec2
  "Creates a `Vec2` by evaluating no-argument functions for each component.

  Parameters:

  - `[f1 f2]`: `f1` is called for `x`, then `f2` for `y`.
  - `[f]`: `f` is called independently once per component (twice total); the two calls may return different values when `f` is not constant, e.g. a random number generator.

  See also [[generate-vec3]], [[generate-vec4]]."
  ([f1 f2]
   (Vec2. (f1) (f2)))
  ([f]
   (Vec2. (f) (f))))

(defn generate-vec3
  "Creates a `Vec3` by evaluating no-argument functions for each component.

  Parameters:

  - `[f1 f2 f3]`: `f1` is called for `x`, then `f2` for `y`, then `f3` for `z`.
  - `[f]`: `f` is called independently once per component (three times total); the calls may return different values when `f` is not constant, e.g. a random number generator.

  See also [[generate-vec2]], [[generate-vec4]]."
  ([f1 f2 f3]
   (Vec3. (f1) (f2) (f3)))
  ([f]
   (Vec3. (f) (f) (f))))

(defn generate-vec4
  "Creates a `Vec4` by evaluating no-argument functions for each component.

  Parameters:

  - `[f1 f2 f3 f4]`: `f1` is called for `x`, then `f2` for `y`, then `f3` for `z`, then `f4` for `w`.
  - `[f]`: `f` is called independently once per component (four times total); the calls may return different values when `f` is not constant, e.g. a random number generator.

  See also [[generate-vec2]], [[generate-vec3]]."
  ([f1 f2 f3 f4]
   (Vec4. (f1) (f2) (f3) (f4)))
  ([f]
   (Vec4. (f) (f) (f) (f))))

(defn array->vec2
  "Converts a `double` array to a `Vec2`, reading its first two elements as `x` and `y`.

  Throws `ArrayIndexOutOfBoundsException` if `arr` has fewer than 2 elements; extra elements are ignored.

  See also [[array->vec3]], [[array->vec4]], [[seq->vec2]]."
  [^doubles arr]
  (Vec2. (Array/aget arr 0) (Array/aget arr 1)))

(defn array->vec3
  "Converts a `double` array to a `Vec3`, reading its first three elements as `x`, `y` and `z`.

  Throws `ArrayIndexOutOfBoundsException` if `arr` has fewer than 3 elements; extra elements are ignored.

  See also [[array->vec2]], [[array->vec4]], [[seq->vec3]]."
  [^doubles arr]
  (Vec3. (Array/aget arr 0) (Array/aget arr 1) (Array/aget arr 2)))

(defn array->vec4
  "Converts a `double` array to a `Vec4`, reading its first four elements as `x`, `y`, `z` and `w`.

  Throws `ArrayIndexOutOfBoundsException` if `arr` has fewer than 4 elements; extra elements are ignored.

  See also [[array->vec2]], [[array->vec3]], [[seq->vec4]]."
  [^doubles arr]
  (Vec4. (Array/aget arr 0) (Array/aget arr 1) (Array/aget arr 2) (Array/aget arr 3)))

(defn seq->vec2
  "Converts any sequence to a `Vec2`, reading its first two elements as `x` and `y`.

  Missing elements default to `0.0`; extra elements are ignored.

  See also [[seq->vec3]], [[seq->vec4]], [[array->vec2]]."
  [xs]
  (Vec2. (nth xs 0 0.0) (nth xs 1 0.0)))

(defn seq->vec3
  "Converts any sequence to a `Vec3`, reading its first three elements as `x`, `y` and `z`.

  Missing elements default to `0.0`; extra elements are ignored.

  See also [[seq->vec2]], [[seq->vec4]], [[array->vec3]]."
  [xs]
  (Vec3. (nth xs 0 0.0) (nth xs 1 0.0) (nth xs 2 0.0)))

(defn seq->vec4
  "Converts any sequence to a `Vec4`, reading its first four elements as `x`, `y`, `z` and `w`.

  Missing elements default to `0.0`; extra elements are ignored.

  See also [[seq->vec2]], [[seq->vec3]], [[array->vec4]]."
  [xs]
  (Vec4. (nth xs 0 0.0) (nth xs 1 0.0) (nth xs 2 0.0) (nth xs 3 0.0)))

;;

(defn differences
  "Computes the lagged differences of a vector or sequence.

  This function calculates the difference between elements separated by a fixed distance (`lag`)
  and can apply this operation `diffs` times.

  It supports multiple arities:
  - `[v]`: Computes the 1st difference with lag 1 (default: `diffs=1`, `lag=1`).
  - `[v diffs]`: Computes the `diffs`-th difference with lag 1 (default: `lag=1`).
  - `[v diffs lag]`: Computes the `diffs`-th difference with the specified `lag`.

  Returns a sequence of the computed differences."
  ([v] (differences v 1))
  ([v ^long diffs] (differences v diffs 1))
  ([v ^long diffs ^long lag]
   (loop [v (vec->Vec v)
          d diffs]
     (if (m/zero? d)
       v
       (let [l (count v)]
         (recur (sub (subvec v lag)
                     (subvec v 0 (m/long-sub l lag)))
                (m/dec d)))))))

(defn unwrap
  "Unwrap by replacing large jumps (discontinuity) with their complements relative to the period.

  * `xs` - an input vector
  * `period` - size of wrap in the input (input span), defalut: `1.0`
  * `discontinuity` - maximum difference between values treated as discontinuity in wrapped input, default: `period/2`

  Returns unrwapped vector"
  ([xs] (unwrap xs 1.0))
  ([xs ^double period] (unwrap xs period (m/* 0.5 period)))
  ([xs ^double period ^double discontinuity]
   (let [interval-high discontinuity
         interval-low (m/- discontinuity)
         dd (differences xs)
         ddmod (-> (prot/fmap (shift dd interval-high) (fn [^double x] (m/mod x period)))
                   (shift interval-low)
                   (->> (map (fn [^double d ^double dm]
                               (if (and (m/pos? d) (m/== dm interval-low)) interval-high dm)) dd))
                   (sub dd)
                   (->> (map (fn [^double d ^double dm]
                               (if (m/< (m/abs d) discontinuity) 0.0 dm)) dd)
                        (reductions m/+))
                   (conj 0.0))]
     (add ddmod xs))))

;; primitive functions

(defmacro ^:private primitive-ops
  "Generate primitive functions operating on vectors"
  [fns]
  (let [v (symbol "vector")]
    `(do ~@(for [f fns
                 :let [nm (symbol (name f))
                       doc (str "Applies [[fastmath.core/" nm "]] to every element of `v`, elementwise, returning a vector of the same type.")]]
             `(defn ~nm ~doc
                [~v]
                (prot/fmap ~v ~f))))))

(primitive-ops [m/sin m/cos m/tan m/asin m/acos m/atan m/sinh m/cosh m/tanh m/asinh m/acosh m/atanh
                m/cot m/sec m/csc m/acot m/asec m/acsc m/coth m/sech m/csch m/acoth m/asech m/acsch
                m/sq m/cb m/safe-sqrt m/sqrt m/cbrt m/exp m/log m/log10 m/log2 m/ln m/log1p m/expm1
                m/log1pexp m/log1mexp m/log1psq m/log1pmx m/logmxp1 m/logexpm1
                m/pow10
                m/radians m/degrees m/sinc m/sigmoid m/logit m/xlogx
                m/floor m/ceil m/round m/rint m/trunc m/frac m/sfrac m/signum m/sgn])

(defn pow
  "Raises every element of `v` to `exponent`, elementwise, returning a vector of the same type.

  See also [[fastmath.core/pow]]."
  [v ^double exponent]
  (fmap v (fn [^double x] (m/pow x exponent))))

(defn- empty-vector?
  "True for a vector without elements; the maximum of an empty sequence is undefined (`mx` throws)."
  [v]
  (zero? (size v)))

(defn- softmax-infinite-max
  "Softmax (log-softmax when `log?`) of a non-empty `v` with an infinite maximum `m`: the limit when exactly one element equals `m` (one-hot, or `[1]` for a single element), `NaN` elements otherwise (no limit, or a `NaN` element)."
  [v ^double m log?]
  (let [xs (seq v)
        one-hot? (and (not-any? (fn [^double x] (m/nan? x)) xs)
                      (== 1 (count (filter (fn [^double x] (m/== x m)) xs))))]
    (fmap v (if one-hot?
              (fn ^double [^double x] (if (m/== x m) (if log? 0.0 1.0) (if log? ##-Inf 0.0)))
              (fn ^double [^double _] ##NaN)))))

(defn- log-sum-exp-infinite-max
  "Log-sum-exp of a non-empty `v` with an infinite maximum `m`: `m`, or `NaN` when an element is `NaN`."
  ^double [v ^double m]
  (if (some (fn [^double x] (m/nan? x)) (seq v)) ##NaN m))

(defn softmax
  "Calculates the softmax function for the given vector `v`.

  The softmax function transforms a vector of arbitrary real values into a probability distribution, where each element is a value between 0 and 1, and all elements sum to 1.

  It has two arities:
  - `[v]`: Computes the standard softmax: `softmax(v)_i = exp(v_i) / sum_j(exp(v_j))`.
  - `[v t]`: Computes the temperature-scaled softmax: `softmax(v)_i = exp(v_i / t) / sum_j(exp(v_j / t))`. The `t` parameter (temperature, defaults to 1) controls the shape of the output distribution; higher temperatures produce softer, more uniform distributions, while lower temperatures produce sharper distributions closer to a one-hot encoding.

  The implementation uses a numerically stable approach (by shifting values based on the vector's maximum) to prevent overflow when exponentiating large numbers. With infinite elements it returns the limit when one exists: a one-hot vector for exactly one `##Inf` element, `[1.0]` for a single element; otherwise (several `##Inf`, all `##-Inf`, any `##NaN`) the elements are `##NaN`.

  Returns a new vector of the same type and dimension as the input."
  ([v]
   (if (empty-vector? v)
     v
     (let [m (mx v)]
       (if (m/inf? m)
         (softmax-infinite-max v m false)
         (let [nv (exp (shift v (m/- m)))
               sm (sum nv)]
           (div nv sm))))))
  ([v ^double t]
   (if (empty-vector? v)
     v
     (let [m (mx v)]
       (if (m/inf? m)
         (softmax-infinite-max v m false)
         (let [nv (exp (div (shift v (m/- m)) t))
               sm (sum nv)]
           (div nv sm)))))))

(defn logsoftmax
  "Calculates the element-wise natural logarithm of the softmax function for the given vector `v`.

  The standard log-softmax of an element `v_i` is `log(softmax(v)_i)`, which is mathematically equivalent to `v_i - log(sum_j(exp(v_j)))`.
  This function provides a numerically stable implementation of this calculation, particularly useful for avoiding overflow and underflow issues when dealing with large or small exponential values.

  It supports two arities:
  - `[v]`: Computes the standard log-softmax using the numerically stable form.
  - `[v t]`: Computes the temperature-scaled log-softmax. Elements are divided by the temperature `t` *before* applying the log-softmax formula, i.e., `v_i/t - log(sum_j(exp(v_j/t)))`. The temperature influences the shape of the corresponding softmax output distribution: `t > 1` softens it, `t < 1` sharpens it.

  Log-softmax is frequently used in numerical computations, especially in machine learning (e.g., as part of the cross-entropy loss function) for its superior numerical properties.

  With infinite elements it returns the limit when one exists (`0.0` at the single `##Inf` element and `##-Inf` elsewhere, `[0.0]` for a single element), `##NaN` elements otherwise, as [[softmax]].

  Returns a new vector of the same type and dimension as the input."
  ([v]
   (if (empty-vector? v)
     v
     (let [m (mx v)]
       (if (m/inf? m)
         (softmax-infinite-max v m true)
         (let [shifted (shift v (m/- m))
               lsm (m/- (m/log (sum (exp shifted))))]
           (shift shifted lsm))))))
  ([v ^double t]
   (if (empty-vector? v)
     v
     (let [m (mx v)]
       (if (m/inf? m)
         (softmax-infinite-max v m true)
         (let [shifted (div (shift v (m/- m)) t)
               lsm (m/- (m/log (sum (exp shifted))))]
           (shift shifted lsm)))))))

(defn logsumexp
  "Calculates the LogSumExp of the vector `v`.

  This is the numerically stable computation of `log(sum(exp(x_i)))` for all elements `x_i` in `v`.
  It is often used to prevent overflow when exponentiating large numbers, especially in machine learning and statistics.

  Returns a double value: the maximum when it is infinite (`##NaN` if an element is `##NaN`), `##-Inf` for an empty `v` (of any type)."
  ^double [v]
  (if (empty-vector? v)
    ##-Inf
    (let [m (mx v)]
      (if (m/inf? m)
        (log-sum-exp-infinite-max v m)
        (m/+ m (m/log (sum (exp (shift v (m/- m))))))))))

(defn logmeanexp
  "Calculates the numerically stable log of the mean of the exponential of each element in vector `v`.

  This is equivalent to `log(mean(exp(v_i)))` for all elements `v_i` in `v`.
  It provides a numerically stable way to compute `log(sum(exp(v_i))) - log(count(v))` by shifting values to prevent overflow during exponentiation.

  Often used in machine learning and statistical contexts where dealing with large values inside exponentials is common.

  Returns a double value: the maximum when it is infinite (`##NaN` if an element is `##NaN`), `##NaN` for an empty `v` (of any type)."
  ^double [v]
  (if (empty-vector? v)
    ##NaN
    (let [m (mx v)]
      (if (m/inf? m)
        (log-sum-exp-infinite-max v m)
        (m/+ m (m/log (average (exp (shift v (m/- m))))))))))

;;

;; orthogonal and orthonormal polynomial vectors

(defn orthogonal-polynomials
  "Generates a sequence of orthogonal vectors by evaluating orthogonal polynomials at the points specified in the input sequence `xs`.

  The output vectors represent the values of orthogonal polynomials evaluated at the elements of `xs`. Orthogonality is defined with respect to the discrete inner product based on summation over the points in `xs`.

  The sequence starts with the vector for the polynomial of degree 1 and includes vectors up to degree `(count xs) - 1`.

  This function is useful for constructing orthogonal bases for polynomial approximation or regression on discrete data. The polynomials are monic, so their values grow fast with the degree and the number of points; use [[orthonormal-polynomials]] for more than about 20 points."
  [xs]
  (let [cnt (count xs)
        m (m// (sum xs) cnt)
        p0 (repeat cnt 1.0)
        p1 (shift xs (m/- m))]
    (->> (iterate (fn [[prev curr ^double nprev ^double ncurr]]
                    (let [sigma (m// (sum (emult xs (sq curr))) ncurr)
                          gamma (m// ncurr nprev)
                          np (sub (emult curr (shift xs (m/- sigma)))
                                  (mult prev gamma))]
                      [curr np ncurr (sum (sq np))]))
                  [p0 p1 cnt (sum (sq p1))])
         (rest) ;; drop zero degree
         (map first)
         (take (m/long-dec (count xs))))))

(defn- orthogonalize
  "Removes from `w` the components along the orthonormal vectors `basis`, twice
  (one pass of the classical Gram-Schmidt process is not enough for many vectors)."
  [basis w]
  (let [pass (fn [w] (reduce (fn [w q] (sub w (mult q (dot w q)))) w basis))]
    (pass (pass w))))

(defn orthonormal-polynomials
  "Generates a sequence of orthonormal vectors by evaluating orthogonal polynomials at the points specified in the input sequence `xs`.

  The sequence starts with the vector for the polynomial of degree 1 and includes vectors up to degree `(count xs) - 1`. Orthogonality (and thus orthonormality) is with respect to the discrete inner product based on summation over the points in `xs`. The vectors are the same as [[orthogonal-polynomials]] divided by their norms (the sign is the same: the leading coefficient is positive).

  This function produces an orthonormal basis suitable for polynomial approximation or regression on discrete data points defined by `xs` (the columns of `poly(xs, degree)` of R). Each vector is the previous one multiplied by the centered points and orthogonalized against all previous vectors, so the vectors stay orthonormal also for a large number of points, where the values of [[orthogonal-polynomials]] grow too fast.

  Returns a sequence of vectors, an empty one for fewer than two points. The points should be different: when some of them are repeated, there are fewer different polynomials than requested and the vectors of the higher degrees are filled with `NaN`."
  [xs]
  (let [n (count xs)]
    (if (m/< n 2)
      ()
      (let [centered (shift xs (m/- (average xs)))
            constant (vec (repeat n (m// 1.0 (m/sqrt n))))
            next-vector (fn [basis]
                          (let [raised (emult centered (peek basis))
                                w (orthogonalize basis raised)
                                norm (mag w)]
                            ;; nothing is left when the polynomial is a combination of the previous ones (repeated points)
                            (if (m/<= norm (m/* 1.0e-10 (mag raised)))
                              (vec (repeat n ##NaN))
                              (vec (div w norm)))))]
        (->> (iterate (fn [basis] (conj basis (next-vector basis))) [constant])
             (drop 1)
             (map peek)
             (take (m/long-dec n)))))))

;;

(defmethod print-method Vec2 [v ^java.io.Writer w] (.write w (str v)))
(defmethod print-method Vec3 [v ^java.io.Writer w] (.write w (str v)))
(defmethod print-method Vec4 [v ^java.io.Writer w] (.write w (str v)))
