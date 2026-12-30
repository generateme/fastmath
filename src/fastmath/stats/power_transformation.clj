(ns ^:no-doc fastmath.stats.power-transformation
  "Box-Cox and Yeo-Johnson power transformations."
  (:require [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.vector :as v]
            [fastmath.optimization.lbfgsb :as lbfgsb]
            [fastmath.stats.descriptive :refer [geomean variance]]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defn- box-cox-scaled
  [nxs sgn ^double lambda gm]
  (let [gm (if (number? gm) (double gm) (geomean nxs))]
    (if (seq sgn)
      (if (m/zero? lambda)
        (map (fn [^double s ^double x] (m/* gm s (m/log (m/inc x)))) sgn nxs)
        (let [fact (m/* lambda (m/pow gm (m/dec lambda)))]
          (map (fn [^double s ^double x] (m// (m/dec (m/* s (m/pow x lambda))) fact)) sgn nxs)))
      (if (m/zero? lambda)
        (map (fn [^double x] (m/* gm (m/log x))) nxs)
        (let [fact (m/* lambda (m/pow gm (m/dec lambda)))]
          (map (fn [^double x] (m// (m/dec (m/pow x lambda)) fact)) nxs))))))

(defn- box-cox-scaled-inv
  [xs ^double lambda {:keys [^double alpha negative? scaled?] :or {alpha 0.0}}]
  (when-not (number? scaled?)
    (throw (ex-info "Inverse of a scaled Box-Cox transformation requires the actual numeric geometric mean (`:scaled?`) used by the forward transformation; the auto-compute sentinel `true` can't be inverted, since it can't be recovered from the already-transformed data."
                     {:scaled? scaled?})))
  (-> (let [gm (double scaled?)]
        (if negative?
          (if (m/zero? lambda)
            (map (fn [^double x] (m/* (m/sgn x) (m/dec (m/exp (m// (m/abs x) gm))))) xs)
            (let [rl (m// lambda)
                  fact (m/* lambda (m/pow gm (m/dec lambda)))]
              (map (fn [^double x]
                     (let [y (m/inc (m/* fact x))]
                       (m/* (m/sgn y) (m/pow (m/abs y) rl)))) xs))            )
          (if (m/zero? lambda)
            (map (fn [^double x] (m/exp (m// x gm))) xs)
            (let [fact (m/* lambda (m/pow gm (m/dec lambda)))
                  rl (m// lambda)]
              (map (fn [^double x] (m/pow (m/inc (m/* fact x)) rl)) xs)))))
      (v/shift (m/- alpha))))

(defn- box-cox-not-scaled
  [nxs sgn ^double lambda]
  (if (seq sgn)
    (if (m/zero? lambda)
      (map (fn [^double s ^double x] (m/* s (m/log (m/inc x)))) sgn nxs)
      (map (fn [^double s ^double x] (m// (m/dec (m/* s (m/pow x lambda))) lambda)) sgn nxs))
    (if (m/zero? lambda)
      (map m/log nxs)
      (map (fn [^double x] (m// (m/dec (m/pow x lambda)) lambda)) nxs))))

(defn- box-cox-not-scaled-inv
  [xs ^double lambda {:keys [^double alpha negative?] :or {alpha 0.0}}]
  (-> (if negative?
        (if (m/zero? lambda)
          (map (fn [^double x] (m/* (m/sgn x) (m/dec (m/exp (m/abs x))))) xs)
          (let [rl (m// lambda)]
            (map (fn [^double x]
                   (let [y (m/inc (m/* lambda x))]
                     (m/* (m/sgn y) (m/pow (m/abs y) rl)))) xs)))
        (if (m/zero? lambda)
          (map m/exp xs)
          (let [rl (m// lambda)]
            (map (fn [^double x] (m/pow (m/inc (m/* lambda x)) rl)) xs))))
      (v/shift (m/- alpha))))

(defn- box-cox-prepare-data
  [xs {:keys [^double alpha negative?]
       :or {alpha 0.0}}]
  (let [d (if (m/zero? alpha) xs (v/shift xs alpha))]
    (if negative?
      [(v/abs d) (map m/sgn d)]
      [(map (fn [^double x] (if (m/neg? x) ##NaN x)) d) nil])))

(defn- box-cox-maximize-ll
  ^double [nxs sgn lambda-range]
  (let [[^double lambda-min ^double lambda-max :as lr] (or lambda-range [-3.0 3.0])
        lxs (v/sum (map m/log nxs))
        n- (m/- (m/* 0.5 (count nxs)))
        target (fn ^double [[^double l]]
                 (let [res (box-cox-not-scaled nxs sgn l)
                       v (variance res)]
                   (m/+ (m/* n- (m/log v))
                        (m/* (m/dec l) lxs))))]
    (if (m/nan? lxs)
      ##NaN
      (-> (lbfgsb/lbfgsb target {:bounds [lr]
                                 :goal :maximize
                                 :initial [(m/lerp lambda-min lambda-max 0.51)]})
          (ffirst)))))

(defn box-cox-infer-lambda
  "Finds the optimal lambda (λ) parameter for the Box-Cox transformation of a dataset using the Maximum Likelihood Estimation (MLE) method.

  The Box-Cox transformation is a family of power transformations often applied to positive data to make it more closely resemble a normal distribution and stabilize variance. This function estimates the lambda value that maximizes the log-likelihood function of the transformed data, assuming the transformed data is normally distributed.

  Parameters:

  - `xs` (sequence of numbers): The input numerical data sequence.
  - `lambda-range` (vector of two numbers, optional): A sequence `[min-lambda, max-lambda]` defining the closed interval within which the optimal lambda is searched. Defaults to `[-3.0, 3.0]`.
  - `params` (map, optional): Additional options affecting the data used for the likelihood calculation. These options are passed to the internal data preparation step. Key options include:
    - `:alpha` (double, default 0.0): A constant value added to `xs` before estimating lambda. This is often used when `xs` contains zero or negative values and the standard Box-Cox (which requires positive input) is desired, or to explore transformations around a shifted location.
    - `:negative?` (boolean, default `false`): If `true`, indicates that the likelihood is estimated based on the modified Box-Cox transformation (Bickel and Doksum approach) suitable for negative values. The estimation process will work with the absolute values of the data shifted by `:alpha`.

  Returns the estimated optimal lambda value as a double. Returns `##NaN` when the data contain negative values (after the shift by `:alpha`) and `:negative?` is not set.

  The inferred lambda value can then be used as the `lambda` parameter for the [[box-cox-transformation]] function to apply the actual transformation to the dataset.

  See also [[box-cox-transformation]], [[yeo-johnson-infer-lambda]], [[yeo-johnson-transformation]]."
  (^double [xs] (box-cox-infer-lambda xs nil))
  (^double [xs lambda-range] (box-cox-infer-lambda xs lambda-range nil))
  (^double [xs lambda-range params]
   (let [[nxs sgn] (box-cox-prepare-data xs (opts/drop-nil-options params))]
     (box-cox-maximize-ll nxs sgn lambda-range))))

(defn box-cox-transformation
  "Applies Box-Cox transformation to a data.

   The Box-Cox transformation is a family of power transformations used to stabilize variance and make data more normally distributed.

  Parameters:

  - `xs` (seq of numbers): The input data.
  - `lambda` (optional): The power parameter. If omitted, `nil` or `[lambda-min, lambda-max]`, `lambda` is inferred using maximum log likelihood.
  - Options map:
    - `alpha` (optional): A shift parameter applied before transformation.
    - `scaled?` (default `false`): Scale by geometric mean or any other number
    - `negative?` (default `false`): Allow negative values, the modified (Bickel and Doksum) transformation is used
    - `inverse?` (default: `false`): Perform inverse operation, `lambda` can't be inferred.

  Returns transformed data. Without `negative?` a negative value (after the shift by `alpha`) gives `##NaN`, and the results are all `##NaN` when `lambda` is inferred or the geometric mean is calculated from such data.

  See also [[box-cox-infer-lambda]], [[yeo-johnson-transformation]]."
  ([xs] (box-cox-transformation xs nil))
  ([xs lambda] (box-cox-transformation xs lambda nil))
  ([xs lambda params]
   (let [{:keys [scaled? inverse?] :as params} (opts/drop-nil-options params)]
     (if inverse?
       (if scaled?
         (box-cox-scaled-inv xs lambda params)
         (box-cox-not-scaled-inv xs lambda params))
       (let [[nxs sgn] (box-cox-prepare-data xs params)
             lambda (if (number? lambda) lambda (box-cox-maximize-ll nxs sgn lambda))]
         (if scaled?
           (box-cox-scaled nxs sgn lambda scaled?)
           (box-cox-not-scaled nxs sgn lambda)))))))

(defn- yeo-johnson
  [nxs ^double lambda]
  (let [l2 (m/- 2.0 lambda)]
    (map (fn [^double x]
           (if (m/neg? x)
             (if (m/== lambda 2.0)
               (m/- (m/log (m/- 1.0 x)))
               (m/- (m// (m/dec (m/pow (m/- 1.0 x) l2)) l2)))
             (if (m/zero? lambda)
               (m/log (m/inc x))
               (m// (m/dec (m/pow (m/inc x) lambda)) lambda)))) nxs)))

(defn- yeo-johnson-inv
  [nxs ^double lambda]
  (let [l2 (m/- 2.0 lambda)]
    (map (fn [^double x]
           (if (m/neg? x)
             (if (m/== lambda 2.0)
               (m/- 1.0 (m/exp (m/- x)))
               (m/- 1.0 (m/pow (m/inc (m/* l2 (m/- x))) (m// l2))))
             (if (m/zero? lambda)
               (m/dec (m/exp x))
               (m/dec (m/pow (m/inc (m/* lambda x)) (m// lambda)))))) nxs)))

(defn- yeo-johnson-maximize-ll
  ^double [nxs lambda-range]
  (let [[^double lambda-min ^double lambda-max :as lr] (or lambda-range [-3.0 3.0])
        lxs (v/sum (map (fn [^double x] (m/* (m/signum x) (m/log (m/inc (m/abs x))))) nxs))
        n- (m/- (m/* 0.5 (count nxs)))
        target (fn ^double [[^double l]]
                 (let [res (yeo-johnson nxs l)
                       v (variance res)]
                   (m/+ (m/* n- (m/log v))
                        (m/* (m/dec l) lxs))))]
    (-> (lbfgsb/lbfgsb target {:bounds [lr]
                               :goal :maximize
                               :initial [(m/lerp lambda-min lambda-max 0.51)]})
        (ffirst))))

(defn yeo-johnson-infer-lambda
  "Find optimal `lambda` parameter for Yeo-Johnson tranformation using maximum log likelihood method."
  (^double [xs] (yeo-johnson-infer-lambda xs nil))
  (^double [xs lambda-range] (yeo-johnson-infer-lambda xs lambda-range nil))
  (^double [xs lambda-range params]
   (let [{:keys [^double alpha]
          :or {alpha 0.0}} (opts/drop-nil-options params)
         nxs (if (m/zero? alpha) xs (v/shift xs alpha))]
     (yeo-johnson-maximize-ll nxs lambda-range))))

(defn yeo-johnson-transformation
  "Applies the Yeo-Johnson transformation to a dataset.

  This transformation is used to stabilize variance and make data more normally distributed. It extends the Box-Cox transformation to allow for zero and negative values.

  Parameters:

  - `xs`: The input dataset.
  - `lambda` (optional): The power parameter controlling the transformation. If `lambda` is omitted, `nil` or a range `[lambda-min, lambda-max]` it will be inferred using maximum log-likelihood method.
  - Options map:
    - `:alpha` (optional): A shift parameter applied before transformation.
    - `:inverse?` (optional): Perform inverse operation, `lambda` should be provided (can't be inferred). 

  Returns:

  - A transformed sequence of numbers.

  Related: `box-cox-tranformation`"
  ([xs] (yeo-johnson-transformation xs nil))
  ([xs lambda] (yeo-johnson-transformation xs lambda nil))
  ([xs lambda params]
   (let [{:keys [^double alpha inverse?]
          :or {alpha 0.0}} (opts/drop-nil-options params)]
     (if inverse?
       (let [nxs (yeo-johnson-inv xs lambda)]
         (if (m/zero? alpha) nxs (v/shift nxs (m/- alpha))))
       (let [nxs (if (m/zero? alpha) xs (v/shift xs alpha))
             lambda (if (number? lambda) lambda (yeo-johnson-maximize-ll nxs lambda))]
         (yeo-johnson nxs lambda))))))

(defn power-transformation
  "Applies a power transformation to a data."
  {:deprecated "Use `(box-cox-transformation xs lambda {:scaled? true})"}
  ([xs] (power-transformation xs 0.0))
  ([xs ^double lambda]
   (box-cox-transformation xs lambda {:scaled? true}))
  ([xs ^double lambda ^double alpha]
   (box-cox-transformation xs lambda {:scaled? true :alpha alpha})))

(defn modified-power-transformation
  "Applies a modified power transformation (Bickel and Doksum) to a data."
  {:deprecated "Use `(box-cox-transformation xs lambda {:negative? true})"}
  ([xs] (modified-power-transformation xs 0.0))
  ([xs ^double lambda]
   (box-cox-transformation xs lambda {:negative? true}))
  ([xs ^double lambda ^double alpha]
   (box-cox-transformation xs lambda {:negative? true :alpha alpha})))
