(ns fastmath.stats.similarity-test
  (:require [fastmath.stats :as sut]
            [clojure.test :as t]
            [fastmath.core :as m]
            [fastmath.random :as r]
            [fastmath.stats.fixtures :refer [mtcars py-reference]]))

;; kullback-leibler-divergence / jensen-shannon-divergence (deprecated)
;; reference values: manual R computation of sum(p*log(p/q)) (p=0 terms skipped by convention)
(t/deftest divergence-deprecated-test
  (let [p1 [0.2 0.3 0.5] q1 [0.1 0.4 0.5]
        p2 [0.0 0.5 0.5] q2 [0.2 0.3 0.5]]
    (t/is (m/delta-eq 0.0523248144 (sut/kullback-leibler-divergence p1 q1)))
    (t/is (= (sut/kullback-leibler-divergence p1 q1) (sut/kullback-leibler-divergence [p1 q1]))
          "2-seq-wrapped arity")
    (t/is (m/delta-eq 0.2554128119 (sut/kullback-leibler-divergence p2 q2)) "p=0 term skipped by convention")
    (t/is (m/delta-eq 0.0120786284 (sut/jensen-shannon-divergence p1 q1)))
    ;; bug fixed this session: when q=0 but p>0, the term was silently dropped instead of
    ;; making the whole divergence +Inf, producing a mathematically impossible negative KL
    ;; divergence (KL >= 0 always, by Gibbs' inequality) -- confirmed pre-fix: -0.3466 for
    ;; p=[0.5 0.5] q=[0.0 1.0]; post-fix: correctly +Inf
    (t/is (m/pos-inf? (sut/kullback-leibler-divergence [0.5 0.5] [0.0 1.0]))
          "q=0 with p>0 forces +Inf, per the standard KL-divergence definition")
    (t/is (m/delta= 0.0 (sut/kullback-leibler-divergence [0.0 0.0] [0.5 0.5]))
          "degenerate all-p-zero case is 0.0 (was the incorrect +Inf fallback pre-fix)")))

;; dissimilarity (40 methods) / similarity (12 methods)
;; reference values: independent from-scratch Python re-implementation of every formula listed
;; in dissimilarity's/similarity's own docstrings (Cha's survey); P=[0.1 0.2 0.3 0.4],
;; Q=[0.4 0.3 0.2 0.1], :probabilities? false (already sum to 1). Edge cases (epsilon
;; substitution, :remove-zeros?, :bins raw-data-to-histogram path, distribution-object Q)
;; verified separately below by hand/R computation.
(def diss-P [0.1 0.2 0.3 0.4])

(def diss-Q [0.4 0.3 0.2 0.1])

(t/deftest dissimilarity-similarity-test
  (t/testing "dissimilarity, all 40 methods"
    (t/are [method res] (m/delta-eq res (sut/dissimilarity method diss-P diss-Q {:probabilities? false}))
      :euclidean 0.447213595500
      :city-block 0.800000000000
      :manhattan 0.800000000000
      :chebyshev 0.300000000000
      :minkowski 0.447213595500
      :sorensen 0.400000000000
      :gower 0.200000000000
      :soergel 0.571428571429
      :kulczynski 1.333333333333
      :canberra 1.600000000000
      :lorentzian 0.715348888544
      :non-intersection 0.400000000000
      :wave-hedges 2.166666666667
      :czekanowski 0.400000000000
      :motyka 0.700000000000
      :tanimoto 0.571428571429
      :jaccard 0.500000000000
      :dice 0.333333333333
      :bhattacharyya 0.116648487374
      :hellinger 0.663632583418
      :matusita 0.469259099951
      :squared-chord 0.220204102887
      :euclidean-sq 0.200000000000
      :squared-euclidean 0.200000000000
      :pearson-chisq 1.208333333333
      :chisq 1.208333333333
      :neyman-chisq 1.208333333333
      :squared-chisq 0.400000000000
      :symmetric-chisq 0.800000000000
      :divergence 1.600000000000
      :clark 0.894427191000
      :additive-symmetric-chisq 2.416666666667
      :kullback-leibler 0.456434819147
      :jeffreys 0.912869638294
      :k-divergence 0.106440135286
      :topsoe 0.212880270572
      :jensen-shannon 0.106440135286
      :jensen-difference 0.106440135286
      :taneja 0.121777274287
      :kumar-johnson 2.982603454360
      :avg 0.550000000000))
  (t/testing "similarity, all 12 methods"
    (t/are [method res] (m/delta-eq res (sut/similarity method diss-P diss-Q {:probabilities? false}))
      :intersection 0.600000000000
      :czekanowski 0.600000000000
      :motyka 0.300000000000
      :kulczynski 0.750000000000
      :ruzicka 0.428571428571
      :inner-product 0.200000000000
      :harmonic-mean 0.800000000000
      :cosine 0.666666666667
      :jaccard 0.500000000000
      :dice 0.666666666667
      :fidelity 0.889897948557
      :squared-chord 0.779795897113))
  (t/testing "edge cases"
    (let [Pz [0.2 0.3 0.5] Qz [0.2 0.0 0.8]]
      (t/is (m/delta= 90000.1125 (sut/dissimilarity :chisq Pz Qz {:probabilities? false}))
            "epsilon (1e-6) substituted for the zero denominator")
      (t/is (m/delta= 0.1125 (sut/dissimilarity :chisq Pz Qz {:probabilities? false :remove-zeros? true}))
            "the q=0 pair is dropped entirely instead"))
    (t/testing ":bins raw-data-to-histogram path"
      ;; hand-verified: both sequences binned into 4 shared-edge bins -> counts [2 2 3 1] and
      ;; [1 2 3 2], normalized to probabilities, then euclidean distance = sqrt(2*0.125^2)
      (t/is (m/delta-eq 0.1767766953
                        (sut/dissimilarity :euclidean [1.0 1 2 2 3 3 3 4] [1.0 2 2 3 3 3 4 4] {:bins 4}))))
    (t/testing "distribution-object Q-expected path"
      ;; reference: R pnorm() quantization of Normal(20,6) over the mtcars$mpg :sturges bin
      ;; edges (already R-verified in the Histogram group), euclidean vs. the mpg histogram
      (t/is (m/delta-eq 0.1757709379
                        (sut/dissimilarity :euclidean (mtcars :mpg)
                                           (r/distribution :normal {:mu 20 :sd 6}) {:bins 6}))))))

(t/deftest square-root-distances-test
  (doseq [method [:hellinger :matusita]
          xs [[2 7 1] [1 1 1] [0 3 0 9] (range 1 50)]]
    (t/is (zero? (sut/dissimilarity method xs xs)) (str method xs)))
  (t/is (m/delta-eq 2.0 (sut/dissimilarity :hellinger [1 0] [0 1])))
  (t/is (m/delta-eq m/SQRT2 (sut/dissimilarity :matusita [1 0] [0 1])))
  (t/is (= (sut/dissimilarity :hellinger [1 2 0] [2 1 3]) (sut/dissimilarity :hellinger [1 2 0] [2 1 3] {:remove-zeros? true}))))

(t/deftest histogram-against-distribution-test
  (doseq [{:keys [x bins lower upper city-block hellinger chisq]} (:histogram @py-reference)
          :let [d (r/distribution :uniform-real {:lower lower :upper upper})]]
    (t/is (m/delta-eq city-block (sut/dissimilarity :city-block x d {:bins bins})))
    (t/is (m/delta-eq hellinger (sut/dissimilarity :hellinger x d {:bins bins})))
    (when (< 2 (count bins))
      (t/is (m/delta-eq chisq (:stat (sut/chisq-test x {:p d :bins bins})))))))

(t/deftest array-samples-test
  (let [xs [1 2 2 3 3 3] ys [2 3 3 4 4]
        axs (double-array xs) ays (double-array ys)]
    (t/is (= (map (juxt :samples :intervals :bins) (sut/histogram [xs ys] 4))
             (map (juxt :samples :intervals :bins) (sut/histogram [axs ays] 4))))
    (t/is (= (map :bins (sut/histogram [xs ys])) (map :bins (sut/histogram [axs ays]))))
    (t/is (= (sut/dissimilarity :city-block xs ys {:bins 4}) (sut/dissimilarity :city-block axs ays {:bins 4})))
    (t/is (= (sut/similarity :intersection xs ys {:bins 4}) (sut/similarity :intersection axs ays {:bins 4})))
    (t/testing "one array is one sample"
      (t/is (= (:bins (sut/histogram xs 4)) (:bins (sut/histogram axs 4)))))))

(t/deftest different-lengths-test
  (doseq [f [(partial sut/similarity :intersection) (partial sut/similarity :harmonic-mean) (partial sut/similarity :cosine)
             (partial sut/dissimilarity :minkowski) (partial sut/dissimilarity :chisq) (partial sut/dissimilarity :euclidean)
             sut/kullback-leibler-divergence sut/jensen-shannon-divergence]
          [xs ys] [[[1 2 3] [1 2]] [[1 2] [1 2 3]]]]
    (t/is (thrown? clojure.lang.ExceptionInfo (f xs ys))))
  (t/is (m/valid-double? (sut/similarity :intersection [1 2 3] [1 2] {:bins 2})) "raw samples"))
