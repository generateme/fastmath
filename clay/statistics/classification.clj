^:kindly/hide-code
(ns statistics.classification
  (:require [fastmath.dev.clay.book :as book]
            [fastmath.dev.clay.reference :as reference]))

^:kindly/hide-code
(book/chapter! 'fastmath.stats 'fastmath.stats.binary)

;; # Classification {.unnumbered}

;; This page will cover the quality of a classifier: the confusion matrix, binary and multiclass measures, ROC curves and AUC. It is not written yet: it lists its functions with their reference.

;; ## Confusion matrix and measures

(book/defined-functions "Confusion matrix and measures" '[confusion-matrix binary-measures binary-measures-all multiclass-measure])

;; ## Thresholds

(book/defined-functions "Thresholds" '[binary-measures-thr auc auc-roc multiclass-auc])

;; ## Single measures

(book/defined-functions "Single measures" '[fastmath.stats.binary/measures fastmath.stats.binary/tp fastmath.stats.binary/fp fastmath.stats.binary/fn fastmath.stats.binary/tn fastmath.stats.binary/p fastmath.stats.binary/n fastmath.stats.binary/pp fastmath.stats.binary/pn fastmath.stats.binary/total fastmath.stats.binary/precision fastmath.stats.binary/ppv fastmath.stats.binary/fdr fastmath.stats.binary/for fastmath.stats.binary/npv fastmath.stats.binary/recall fastmath.stats.binary/sensitivity fastmath.stats.binary/tpr fastmath.stats.binary/hit-rate fastmath.stats.binary/fnr fastmath.stats.binary/miss-rate fastmath.stats.binary/fall-out fastmath.stats.binary/fpr fastmath.stats.binary/specificity fastmath.stats.binary/tnr fastmath.stats.binary/selectivity fastmath.stats.binary/prevalence fastmath.stats.binary/accuracy fastmath.stats.binary/error fastmath.stats.binary/ba fastmath.stats.binary/lr+ fastmath.stats.binary/lr- fastmath.stats.binary/dor fastmath.stats.binary/informedness fastmath.stats.binary/bm fastmath.stats.binary/markedness fastmath.stats.binary/mk fastmath.stats.binary/deltaP fastmath.stats.binary/mcc fastmath.stats.binary/phi fastmath.stats.binary/p4 fastmath.stats.binary/f1-score fastmath.stats.binary/->f-beta fastmath.stats.binary/->f-inv-beta fastmath.stats.binary/adj-f-score fastmath.stats.binary/agf fastmath.stats.binary/fm fastmath.stats.binary/gmean fastmath.stats.binary/jaccard fastmath.stats.binary/ts fastmath.stats.binary/csi fastmath.stats.binary/pt fastmath.stats.binary/kappa fastmath.stats.binary/binary-confusion fastmath.stats.binary/binary-process-list fastmath.stats.binary/infer-confusion-matrix fastmath.stats.binary/binary-measures-all-calc fastmath.stats.binary/binary-measures-thr])

;; ## Reference

;; Deprecated functions, each entry names its replacement:

(book/defined-functions "Deprecated" '[->confusion-matrix])

(reference/reference)
