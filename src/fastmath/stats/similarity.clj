(ns ^:no-doc fastmath.stats.similarity
  "Dissimilarity and similarity of distributions given as histograms, probabilities or data."
  (:require [fastmath.core :as m]
            [fastmath.options :as opts]
            [fastmath.random :as r]
            [fastmath.vector :as v]
            [fastmath.stats.descriptive :refer [histogram quantize-distribution sum]]
            [fastmath.stats.error-measures :refer [L1 L2 L2sq LInf]])
  (:import [fastmath.vector Vec2]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

(defn ^{:deprecated "Use [[dissimilarity]]."} kullback-leibler-divergence
  "Kullback-Leibler divergence of two sequences."
  (^double [[vs1 vs2]] (kullback-leibler-divergence vs1 vs2))
  (^double [vs1 vs2]
   (opts/require-equal-sizes [vs1 vs2])
   (let [pairs (map vector vs1 vs2)]
     (if (some (fn [[^double p ^double q]] (and (not (m/zero? p)) (m/zero? q))) pairs)
       ##Inf
       (let [res (->> pairs
                      (remove (fn [[^double p _]] (m/zero? p)))
                      (map (fn [[^double p ^double q]] (m/* p (m/log (m// p q))))))]
         (if (seq res) (sum res) 0.0))))))

(defn ^{:deprecated "Use [[dissimilarity]]."} jensen-shannon-divergence
  "Jensen-Shannon divergence of two sequences."
  (^double [[vs1 vs2]] (jensen-shannon-divergence vs1 vs2))
  (^double [vs1 vs2]
   (let [m (v/mult (mapv m/+ vs1 vs2) 0.5)]
     (m/* 0.5 (m/+ (kullback-leibler-divergence vs1 m)
                   (kullback-leibler-divergence vs2 m))))))

(defn- pq-from-histograms
  [P Q bins]
  (let [[Ph Qh] (histogram [P Q] bins)]
    [(map second (:bins Ph))
     (map second (:bins Qh))]))

(defn- normalize-PQ
  [P-observed Q-expected bins probabilities?]
  (let [[P Q] (cond
                (r/distribution? Q-expected) (quantize-distribution P-observed Q-expected bins)
                bins (pq-from-histograms P-observed Q-expected bins) 
                :else (do (opts/require-equal-sizes [P-observed Q-expected])
                          [P-observed Q-expected]))]
    (cond
      (r/distribution? Q-expected) [(v/div P (v/sum P)) Q]
      probabilities? [(v/div P (v/sum P)) (v/div Q (v/sum Q))]
      :else [P Q])))

(defn- remove-zeros-pairwise
  [[P Q]]
  (let [pairs (->> (map v/vec2 P Q)
                   (remove (fn [^Vec2 v] (or (m/zero? (.x v))
                                            (m/zero? (.y v))))))]
    [(map first pairs) (map second pairs)]))

(defn- safe-div
  ^double [^double n ^double d ^double e]
  (if (m/zero? d) (m// n e) (m// n d)))

(defn- make-safe-log
  [^double ex ^double e]
  (cond
    (m/== ex m/E) (fn ^double [^double v] (m/log (if (m/zero? v) e v)))
    (m/== ex 2.0) (fn ^double [^double v] (m/log2 (if (m/zero? v) e v)))
    (m/== ex 10.0) (fn ^double [^double v] (m/log10 (if (m/zero? v) e v)))
    :else (fn ^double [^double v] (m/logb ex (if (m/zero? v) e v)))))

(defn dissimilarity
  "Calculates a dissimilarity (distance) measure between two probability density functions, `P-observed` and `Q-expected`, given as histograms, frequencies, probabilities, or raw data.

  If `Q-expected` is a distribution object, a histogram is built from `P-observed` and compared against it directly. If `:bins` is set (and `Q-expected` is not a distribution), both `P-observed` and `Q-expected` are treated as raw data and turned into a matching pair of histograms.

  Parameters:

  - `method` (keyword): Dissimilarity method to use, see below.
  - `P-observed` (sequence of numbers): Frequencies, probabilities, or raw data.
  - `Q-expected` (sequence of numbers, or distribution object): Frequencies, probabilities, raw data, or a distribution object to compare `P-observed` against.
  - `params` (map, optional):
    - `:probabilities?` (boolean): Whether `P-observed`/`Q-expected` are normalized to probabilities (summing to `1`) before computing the distance. Defaults to `true`.
    - `:bins` (long or keyword): Number of bins, or a bin-count estimation method, used to turn raw `P-observed`/`Q-expected` data into histograms, see [[histogram]] and [[estimate-bins]].
    - `:remove-zeros?` (boolean): Whether to drop paired entries where either `P-observed` or `Q-expected` is zero before computing the distance. Defaults to `false`.
    - `:epsilon` (double): Small number substituted for `0.0` wherever a division or logarithm would otherwise be undefined. Defaults to `1.0e-6`.
    - `:log-base` (double): Base of the logarithm used by log-based methods. Defaults to `e`.
    - `:power` (double): Exponent used by the `:minkowski` method. Defaults to `2.0`.

  `method` is one of: `:euclidean`, `:city-block`, `:manhattan`, `:chebyshev`, `:minkowski`, `:sorensen`, `:gower`, `:soergel`, `:kulczynski`, `:canberra`, `:lorentzian`, `:non-intersection`, `:wave-hedges`, `:czekanowski`, `:motyka`, `:tanimoto`, `:jaccard`, `:dice`, `:bhattacharyya`, `:hellinger`, `:matusita`, `:squared-chord`, `:euclidean-sq`, `:squared-euclidean`, `:pearson-chisq`, `:chisq`, `:neyman-chisq`, `:squared-chisq`, `:symmetric-chisq`, `:divergence`, `:clark`, `:additive-symmetric-chisq`, `:kullback-leibler`, `:jeffreys`, `:k-divergence`, `:topsoe`, `:jensen-shannon`, `:jensen-difference`, `:taneja`, `:kumar-johnson`, `:avg` (the mean of the `:city-block` and `:chebyshev` distances).

  `:hellinger` and `:matusita` are calculated from the differences of the square roots of the values and include the pairs dropped by `:remove-zeros?`.

  When `Q-expected` is a distribution, the first and the last bin are extended to the infinities.

  Returns the calculated dissimilarity as a double. Throws `ex-info` for sequences of different lengths, unless `:bins` turns them into histograms.

  Definitions for the individual methods are given in the Comprehensive Survey on Distance/Similarity Measures between Probability Density Functions by Sung-Hyuk Cha.

  See also [[similarity]], [[histogram]], [[estimate-bins]]."
  (^double [method P-observed Q-expected] (dissimilarity method P-observed Q-expected nil))
  (^double [method P-observed Q-expected params]
   (let [{:keys [bins probabilities? ^double epsilon ^double log-base ^double power remove-zeros?]
          :or {probabilities? true epsilon 1.0e-6 log-base m/E power 2.0}} (opts/drop-nil-options params)
         pq (normalize-PQ P-observed Q-expected bins probabilities?)
         [P Q] (if remove-zeros? (remove-zeros-pairwise pq) pq)
         log-fn (make-safe-log log-base epsilon)]
     (case method
       :euclidean (L2 P Q)
       :city-block (L1 P Q)
       :manhattan (L1 P Q)
       :chebyshev (LInf P Q)
       :minkowski (m/pow (v/sum (map (fn [^double p ^double q] (m/pow (m/abs (m/- p q)) power)) P Q))
                         (m// power))
       :sorensen (safe-div (L1 P Q) (m/+ (v/sum P) (v/sum Q)) epsilon)
       :gower (safe-div (L1 P Q) (count P) epsilon)
       :soergel (safe-div (L1 P Q) (v/sum (v/emx P Q)) epsilon)
       :kulczynski (safe-div (L1 P Q) (v/sum (v/emn P Q)) epsilon)
       :canberra (v/sum (map (fn [^double p ^double q]
                               (safe-div (m/abs (m/- p q)) (m/+ p q) epsilon)) P Q))
       :lorentzian (v/sum (map (fn [^double p ^double q] (log-fn (m/inc (m/abs (m/- p q))))) P Q))
       :non-intersection (m/* 0.5 (L1 P Q))
       :wave-hedges (v/sum (map (fn [^double p ^double q]
                                  (safe-div (m/abs (m/- p q)) (m/max p q) epsilon)) P Q))
       :czekanowski (safe-div (L1 P Q) (m/+ (v/sum P) (v/sum Q)) epsilon)
       :motyka (safe-div (v/sum (v/emx P Q)) (m/+ (v/sum P) (v/sum Q)) epsilon)
       :tanimoto (let [mx (v/emx P Q)]
                   (safe-div (v/sum (v/sub mx (v/emn P Q))) (v/sum mx) epsilon))
       :jaccard (safe-div (L2sq P Q) (m/- (m/+ (v/sum (v/sq P))
                                               (v/sum (v/sq Q)))
                                          (v/sum (v/emult P Q))) epsilon)
       :dice (safe-div (L2sq P Q) (m/+ (v/sum (v/sq P))
                                       (v/sum (v/sq Q))) epsilon)
       :bhattacharyya (m/- (double (log-fn (v/sum (v/sqrt (v/emult P Q))))))
       ;; a pair with one zero contributes here, so `:remove-zeros?` does not apply
       :hellinger (m/* m/SQRT2 (L2 (v/sqrt (first pq)) (v/sqrt (second pq))))
       :matusita (L2 (v/sqrt (first pq)) (v/sqrt (second pq)))
       :squared-chord (L2sq (v/sqrt P) (v/sqrt Q))
       :euclidean-sq (L2sq P Q)
       :squared-euclidean (L2sq P Q)
       :pearson-chisq (v/sum (map (fn [^double p ^double q]
                                    (safe-div (m/sq (m/- p q)) q epsilon)) P Q))
       :chisq (v/sum (map (fn [^double p ^double q]
                            (safe-div (m/sq (m/- p q)) q epsilon)) P Q))
       :neyman-chisq (v/sum (map (fn [^double p ^double q]
                                   (safe-div (m/sq (m/- p q)) p epsilon)) P Q))
       :squared-chisq (v/sum (map (fn [^double p ^double q]
                                    (safe-div (m/sq (m/- p q)) (m/+ p q) epsilon)) P Q))
       :symmetric-chisq (m/* 2.0 (v/sum (map (fn [^double p ^double q]
                                               (safe-div (m/sq (m/- p q)) (m/+ p q) epsilon)) P Q)))
       :divergence (m/* 2.0 (v/sum (map (fn [^double p ^double q]
                                          (safe-div (m/sq (m/- p q)) (m/sq (m/+ p q)) epsilon)) P Q)))
       :clark (m/sqrt (v/sum (map (fn [^double p ^double q]
                                    (m/sq (safe-div (m/abs (m/- p q)) (m/+ p q) epsilon))) P Q)))
       :additive-symmetric-chisq (v/sum (map (fn [^double p ^double q]
                                               (safe-div (m/* (m/sq (m/- p q)) (m/+ p q))
                                                         (m/* p q)
                                                         epsilon)) P Q))
       :kullback-leibler (v/sum (map (fn [^double p ^double q]
                                       (m/* p (double (log-fn (safe-div p q epsilon))))) P Q))
       :jeffreys (v/sum (map (fn [^double p ^double q]
                               (m/* (m/- p q) (double (log-fn (safe-div p q epsilon))))) P Q))
       :k-divergence (v/sum (map (fn [^double p ^double q]
                                   (m/* p (double (log-fn (safe-div (m/* 2.0 p) (m/+ p q) epsilon))))) P Q))
       :topsoe (v/sum (map (fn [^double p ^double q]
                             (m/+ (m/* p (double (log-fn (safe-div (m/* 2.0 p) (m/+ p q) epsilon))))
                                  (m/* q (double (log-fn (safe-div (m/* 2.0 q) (m/+ p q) epsilon)))))) P Q))
       :jensen-shannon (m/* 0.5 (m/+ (v/sum (map (fn [^double p ^double q]
                                                   (m/* p (double (log-fn (safe-div (m/* 2.0 p) (m/+ p q) epsilon))))) P Q))
                                     (v/sum (map (fn [^double p ^double q]
                                                   (m/* q (double (log-fn (safe-div (m/* 2.0 q) (m/+ p q) epsilon))))) P Q))))
       :jensen-difference (v/sum (map (fn [^double p ^double q]
                                        (let [pq2 (m/* 0.5 (m/+ p q))]
                                          (m/- (m/* 0.5 (m/+ (m/* p (double (log-fn p)))
                                                             (m/* q (double (log-fn q))))) (m/* pq2 (double (log-fn pq2)))))) P Q))
       :taneja (v/sum (map (fn [^double p ^double q]
                             (let [pq2 (m/* 0.5 (m/+ p q))]
                               (m/* pq2 (double (log-fn (safe-div pq2 (m/sqrt (m/* p q)) epsilon)))))) P Q))
       :kumar-johnson (v/sum (map (fn [^double p ^double q]
                                    (safe-div (m/sq (m/- (m/sq p) (m/sq q)))
                                              (m/* 2.0 (m/sqrt (m/cb (m/* p q)))) epsilon)) P Q))
       :avg (m/* 0.5 (m/+ (L1 P Q) (LInf P Q)))))))

(defn similarity
  "Calculates a similarity measure between two probability density functions, `P-observed` and `Q-expected`, given as histograms, frequencies, probabilities, or raw data.

  If `Q-expected` is a distribution object, a histogram is built from `P-observed` and compared against it directly. If `:bins` is set (and `Q-expected` is not a distribution), both `P-observed` and `Q-expected` are treated as raw data and turned into a matching pair of histograms.

  Parameters:

  - `method` (keyword): Similarity method to use, see below.
  - `P-observed` (sequence of numbers): Frequencies, probabilities, or raw data.
  - `Q-expected` (sequence of numbers, or distribution object): Frequencies, probabilities, raw data, or a distribution object to compare `P-observed` against.
  - `params` (map, optional):
    - `:probabilities?` (boolean): Whether `P-observed`/`Q-expected` are normalized to probabilities (summing to `1`) before computing the similarity. Defaults to `true`.
    - `:bins` (long or keyword): Number of bins, or a bin-count estimation method, used to turn raw `P-observed`/`Q-expected` data into histograms, see [[histogram]] and [[estimate-bins]].
    - `:epsilon` (double): Small number substituted for `0.0` wherever a division would otherwise be undefined. Defaults to `1.0e-6`.

  `method` is one of: `:intersection`, `:czekanowski`, `:motyka`, `:kulczynski`, `:ruzicka`, `:inner-product`, `:harmonic-mean`, `:cosine`, `:jaccard`, `:dice`, `:fidelity`, `:squared-chord`.

  Returns the calculated similarity as a double. Throws `ex-info` for sequences of different lengths, unless `:bins` turns them into histograms. Higher values generally indicate more similar distributions, though the range and interpretation depend on the chosen `method`.

  Definitions for the individual methods are given in the Comprehensive Survey on Distance/Similarity Measures between Probability Density Functions by Sung-Hyuk Cha.

  See also [[dissimilarity]], [[histogram]], [[estimate-bins]]."
  (^double [method P-observed Q-expected] (similarity method P-observed Q-expected nil))
  (^double [method P-observed Q-expected params]
   (let [{:keys [bins probabilities? ^double epsilon]
          :or {probabilities? true epsilon 1.0e-6}} (opts/drop-nil-options params)
         [P Q] (normalize-PQ P-observed Q-expected bins probabilities?)]
     (case method
       :intersection (v/sum (v/emn P Q))
       :czekanowski (safe-div (m/* 2.0 (v/sum (v/emn P Q))) (m/+ (v/sum P) (v/sum Q)) epsilon)
       :motyka (safe-div (v/sum (v/emn P Q)) (m/+ (v/sum P) (v/sum Q)) epsilon)
       :kulczynski (safe-div (v/sum (v/emn P Q)) (L1 P Q) epsilon)
       :ruzicka (safe-div (v/sum (v/emn P Q)) (v/sum (v/emx P Q)) epsilon)
       :inner-product (v/dot P Q)
       :harmonic-mean (m/* 2.0 (v/sum (map (fn [^double p ^double q]
                                           (safe-div (m/* p q) (m/+ p q) epsilon)) P Q)))
       :cosine (safe-div (v/sum (v/emult P Q)) (m/* (v/mag P) (v/mag Q)) epsilon)
       :jaccard (let [pq (v/sum (v/emult P Q))]
                  (safe-div pq (m/- (m/+ (v/magsq P) (v/magsq Q)) pq) epsilon))
       :dice (let [pq (v/sum (v/emult P Q))]
               (safe-div (m/* 2.0 pq) (m/+ (v/magsq P) (v/magsq Q)) epsilon))
       :fidelity (v/sum (v/sqrt (v/emult P Q)))
       :squared-chord (m/dec (m/* 2.0 (v/sum (v/sqrt (v/emult P Q)))))))))
