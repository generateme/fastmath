(ns fastmath.stats
  "Namespace provides a comprehensive collection of functions for
  performing statistical analysis in Clojure. It focuses on providing efficient
  implementations for common statistical tasks, leveraging fastmath's underlying
  numerical capabilities.

  This namespace covers a wide range of statistical methods, including:

  *   **Descriptive Statistics**: Measures of central tendency (mean, median, mode, expectile),
      dispersion (variance, standard deviation, MAD, SEM), and shape (skewness, kurtosis, L-moments).
  *   **Quantiles and Percentiles**: Functions for calculating percentiles, quantiles, and the median,
      including weighted versions and various estimation strategies.
  *   **Intervals and Extents**: Methods for defining ranges within data, such as span, IQR,
      standard deviation/MAD/SEM extents, percentile/quantile intervals, prediction intervals (PI, HPDI),
      and fence boundaries for outlier detection.
  *   **Outlier Detection**: Functions for identifying data points outside conventional fence boundaries.
  *   **Data Transformation**: Utilities for scaling, centering, trimming, winsorizing,
      and applying power transformations (Box-Cox, Yeo-Johnson) to data.
  *   **Correlation and Covariance**: Measures of the linear and monotonic relationship
      between two or more variables (Pearson, Spearman, Kendall), and functions for
      generating covariance and correlation matrices.
  *   **Distance and Similarity Metrics**: Functions for quantifying differences or
      likeness between data sequences or distributions, including error metrics (MAE, MSE, RMSE),
      L-p norms, and various distribution dissimilarity/similarity measures.
  *   **Contingency Tables**: Functions for creating, analyzing, and deriving measures
      of association and agreement (Cramer's V, Cohen's Kappa) from contingency tables,
      including specialized functions for 2x2 tables.
  *   **Binary Classification Metrics**: Functions for generating confusion matrices
      and calculating a wide array of performance metrics (Accuracy, Precision, Recall, F1, MCC, etc.).
  *   **Effect Size**: Measures quantifying the magnitude of statistical effects,
      including difference-based (Cohen's d, Hedges' g, Glass's delta), ratio-based,
      ordinal/non-parametric (Cliff's Delta, Vargha-Delaney A), and overlap-based (Cohen's U, p-overlap),
      as well as measures related to explained variance (Eta-squared, Omega-squared, Cohen's f²).
  *   **Statistical Tests**: Functions for performing hypothesis tests, including:
      -   Normality and Shape tests (Skewness, Kurtosis, D'Agostino-Pearson K², Jarque-Bera, Bonett-Seier, Shapiro-Wilk).
      -   Binomial tests and confidence intervals, exact Fisher and McNemar tests of 2x2 tables.
      -   Location tests (one-sample and two-sample T/Z tests, paired/unpaired; Mann-Whitney and Wilcoxon rank tests).
      -   Correlation tests (Pearson, Spearman, Kendall).
      -   Variance tests (F-test, Levene's, Brown-Forsythe, Fligner-Killeen).
      -   Goodness-of-Fit and Independence tests (Power Divergence family including Chi-squared, G-test; AD/KS/CvM tests and their statistics).
      -   ANOVA and Rank Sum tests (One-way and Welch ANOVA, Tukey HSD, Kruskal-Wallis, Friedman).
      -   Permutation tests, adjustment of p-values for multiple tests and power analysis.
      -   Autocorrelation tests (Durbin-Watson).
  *   **Time Series Analysis**: Functions for analyzing the dependence structure of
      time series data, such as Autocorrelation (ACF) and Partial Autocorrelation (PACF).
  *   **Histograms**: Functions for computing 1d and 2d (grid-based) histograms and estimating optimal binning strategies.

  Options: a `nil` option is a missing one and takes its default. The significance level `alpha`, an option or an argument, lies between 0 and 1 (both excluded) and defaults to `0.05`; other values throw `ex-info`.

  This namespace aims to provide a robust set of statistical tools for data analysis
  and modeling within the Clojure ecosystem."
  (:require [fastmath.facade :refer [export]]
            [fastmath.stats.descriptive :as descriptive]
            [fastmath.stats.correlation :as correlation]
            [fastmath.stats.error-measures :as error-measures]
            [fastmath.stats.similarity :as similarity]
            [fastmath.stats.contingency :as contingency]
            [fastmath.stats.classification :as classification]
            [fastmath.stats.effect-size :as effect-size]
            [fastmath.stats.hypothesis.common :as common]
            [fastmath.stats.hypothesis.normality :as normality]
            [fastmath.stats.hypothesis.counts :as counts]
            [fastmath.stats.hypothesis.location :as location]
            [fastmath.stats.hypothesis.anova :as anova]
            [fastmath.stats.hypothesis.variance :as variance]
            [fastmath.stats.hypothesis.rank :as rank]
            [fastmath.stats.hypothesis.goodness-of-fit :as goodness-of-fit]
            [fastmath.stats.hypothesis.association :as association]
            [fastmath.stats.hypothesis.multiple-comparisons :as multiple-comparisons]
            [fastmath.stats.hypothesis.permutation :as permutation]
            [fastmath.stats.hypothesis.power :as power]
            [fastmath.stats.autocorrelation :as autocorrelation]
            [fastmath.stats.power-transformation :as power-transformation]))

(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)

#_{:clj-kondo/ignore [:deprecated-var]}
(export descriptive/minimum
        descriptive/maximum
        descriptive/estimation-strategies-list
        descriptive/sum
        descriptive/percentile
        descriptive/percentiles
        descriptive/quantile
        descriptive/quantiles
        descriptive/wquantile
        descriptive/wquantiles
        descriptive/wmedian
        descriptive/median
        descriptive/median-3
        descriptive/mean
        descriptive/geomean
        descriptive/harmean
        descriptive/powmean
        descriptive/logmean
        descriptive/wmean
        descriptive/population-variance
        descriptive/population-wvariance
        descriptive/variance
        descriptive/wvariance
        descriptive/population-stddev
        descriptive/population-wstddev
        descriptive/stddev
        descriptive/wstddev
        descriptive/variation
        descriptive/median-absolute-deviation
        descriptive/mad
        descriptive/mean-absolute-deviation
        descriptive/sem
        descriptive/stddev-extent
        descriptive/mad-extent
        descriptive/sem-extent
        descriptive/percentile-extent
        descriptive/quantile-extent
        descriptive/pi
        descriptive/pi-extent
        descriptive/hpdi-extent
        descriptive/iqr
        descriptive/adjacent-values
        descriptive/inner-fence-extent
        descriptive/outer-fence-extent
        descriptive/span
        descriptive/extent
        descriptive/outliers
        descriptive/remove-outliers
        descriptive/wmodes
        descriptive/wmode
        descriptive/modes
        descriptive/mode
        descriptive/moment
        descriptive/second-moment
        descriptive/l-moment
        descriptive/l-variation
        descriptive/expectile
        descriptive/winsor
        descriptive/trim
        descriptive/trim-lower
        descriptive/trim-upper
        descriptive/robust-stddev
        descriptive/skewness
        descriptive/kurtosis
        descriptive/ci
        descriptive/bootstrap-ci
        descriptive/bootstrap
        descriptive/stats-map
        descriptive/standardize
        descriptive/robust-standardize
        descriptive/demean
        descriptive/rescale
        descriptive/estimate-bins
        descriptive/estimate-grid-size
        descriptive/histogram
        descriptive/histogram2d
        descriptive/percentile-bca-extent
        descriptive/percentile-bc-extent)

#_{:clj-kondo/ignore [:deprecated-var]}
(export correlation/covariance
        correlation/correlation
        correlation/spearman-correlation
        correlation/pearson-correlation
        correlation/kendall-correlation
        correlation/coefficient-matrix
        correlation/correlation-matrix
        correlation/covariance-matrix)

#_{:clj-kondo/ignore [:deprecated-var]}
(export error-measures/me
        error-measures/mae
        error-measures/mape
        error-measures/rss
        error-measures/r2
        error-measures/mse
        error-measures/rmse
        error-measures/count=
        error-measures/L0
        error-measures/L1
        error-measures/L2sq
        error-measures/L2
        error-measures/LInf
        error-measures/psnr)

#_{:clj-kondo/ignore [:deprecated-var]}
(export similarity/kullback-leibler-divergence
        similarity/jensen-shannon-divergence
        similarity/dissimilarity
        similarity/similarity)

#_{:clj-kondo/ignore [:deprecated-var]}
(export contingency/contingency-table
        contingency/rows->contingency-table
        contingency/contingency-table->marginals
        contingency/mcc
        contingency/cramers-c
        contingency/cramers-v
        contingency/cramers-v-corrected
        contingency/cohens-w
        contingency/tschuprows-t
        contingency/entropy
        contingency/joint-entropy
        contingency/mutual-information
        contingency/theils-u
        contingency/cohens-kappa
        contingency/weighted-kappa
        contingency/contingency-2x2-measures-all
        contingency/contingency-2x2-measures)

#_{:clj-kondo/ignore [:deprecated-var]}
(export classification/confusion-matrix
        classification/->confusion-matrix
        classification/binary-measures-all
        classification/binary-measures
        classification/multiclass-measure
        classification/binary-measures-thr
        classification/auc
        classification/auc-roc
        classification/multiclass-auc)

#_{:clj-kondo/ignore [:deprecated-var]}
(export effect-size/pooled-variance
        effect-size/pooled-stddev
        effect-size/pooled-mad
        effect-size/cohens-d
        effect-size/cohens-d-corrected
        effect-size/hedges-g
        effect-size/hedges-g-corrected
        effect-size/hedges-g*
        effect-size/glass-delta
        effect-size/means-ratio
        effect-size/means-ratio-corrected
        effect-size/cliffs-delta
        effect-size/ameasure
        effect-size/wmw-odds
        effect-size/p-overlap
        effect-size/cohens-u1-normal
        effect-size/cohens-u2-normal
        effect-size/cohens-u3-normal
        effect-size/cohens-u2
        effect-size/cohens-u1
        effect-size/cohens-u3
        effect-size/pearson-r
        effect-size/r2-determination
        effect-size/eta-sq
        effect-size/omega-sq
        effect-size/epsilon-sq
        effect-size/cohens-f2
        effect-size/cohens-f
        effect-size/anova-eta-sq
        effect-size/anova-omega-sq
        effect-size/anova-epsilon-sq
        effect-size/anova-cohens-f2
        effect-size/anova-cohens-f
        effect-size/cohens-q
        effect-size/rank-eta-sq
        effect-size/rank-epsilon-sq
        effect-size/cohens-d-ci
        effect-size/anova-eta-sq-ci)

#_{:clj-kondo/ignore [:deprecated-var]}
(export common/p-value)

#_{:clj-kondo/ignore [:deprecated-var]}
(export normality/skewness-test
        normality/kurtosis-test
        normality/normality-test
        normality/jarque-bera-test
        normality/bonett-seier-test
        normality/shapiro-wilk-test)

#_{:clj-kondo/ignore [:deprecated-var]}
(export counts/binomial-ci-methods
        counts/binomial-ci
        counts/binomial-test
        counts/power-divergence-test
        counts/chisq-test
        counts/multinomial-likelihood-ratio-test
        counts/minimum-discrimination-information-test
        counts/neyman-modified-chisq-test
        counts/freeman-tukey-test
        counts/cressie-read-test
        counts/fisher-exact-test
        counts/mcnemar-test)

#_{:clj-kondo/ignore [:deprecated-var]}
(export location/t-test-one-sample
        location/ttest-one-sample
        location/z-test-one-sample
        location/t-test-two-samples
        location/ttest-two-samples
        location/z-test-two-samples)

#_{:clj-kondo/ignore [:deprecated-var]}
(export anova/one-way-anova-test)

#_{:clj-kondo/ignore [:deprecated-var]}
(export variance/f-test
        variance/levene-test
        variance/brown-forsythe-test
        variance/fligner-killeen-test)

#_{:clj-kondo/ignore [:deprecated-var]}
(export rank/kruskal-test
        rank/mann-whitney-test
        rank/wilcoxon-test
        rank/friedman-test)

#_{:clj-kondo/ignore [:deprecated-var]}
(export goodness-of-fit/ks-statistic
        goodness-of-fit/cvm-statistic
        goodness-of-fit/ad-statistic
        goodness-of-fit/ad-test-one-sample
        goodness-of-fit/cvm-test-one-sample
        goodness-of-fit/ks-test-one-sample
        goodness-of-fit/ks-test-two-samples)

#_{:clj-kondo/ignore [:deprecated-var]}
(export association/correlation-test)

#_{:clj-kondo/ignore [:deprecated-var]}
(export multiple-comparisons/tukey-hsd-test
        multiple-comparisons/adjust-p-values)

#_{:clj-kondo/ignore [:deprecated-var]}
(export permutation/permutation-test)

#_{:clj-kondo/ignore [:deprecated-var]}
(export power/power-analysis)

#_{:clj-kondo/ignore [:deprecated-var]}
(export autocorrelation/durbin-watson
        autocorrelation/acf
        autocorrelation/pacf
        autocorrelation/pacf-ci
        autocorrelation/acf-ci)

#_{:clj-kondo/ignore [:deprecated-var]}
(export power-transformation/box-cox-infer-lambda
        power-transformation/box-cox-transformation
        power-transformation/yeo-johnson-infer-lambda
        power-transformation/yeo-johnson-transformation
        power-transformation/power-transformation
        power-transformation/modified-power-transformation)
