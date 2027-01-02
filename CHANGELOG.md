# Change Log
All notable changes to this project will be documented in this file. This change log follows the conventions of [keepachangelog.com](http://keepachangelog.com/).

## [3.0.0 alpha10 SNAPSHOT]

### Added

* `fastmath.curves` curves `:epitrochoid`, `:rose`, `:archimedean-spiral`, `:logarithmic-spiral`, `:lemniscate`, `:limacon`, `:butterfly`, `:cycloid`; `:delta` (phase) of `:lissajous`
* `fastmath.distance/cosine-distance`
* `fastmath.efloat` `exp`, `expm1`, `log`, `log1p`, `fpow`, `pow`, `cbrt`, `hypot`, `tan`, `asin`, `atan`, `sinh`, `cosh`, `tanh`, `asinh`, `acosh`, `atanh`
* `fastmath.polynomials/integrate` (antiderivative of any order, definite integral), `compose`, `divide` (quotient and remainder), `polynomial->ratio-polynomial` (exact values of double coefficients), `ratio-polynomial->polynomial`
* `fastmath.interpolation/loess` returns a `Loess` record: `(f x true)` gives `[fit stderr]` (hat matrix of the local fits, as R `predict.loess(se = TRUE)`), with `:sigma`, `:df`, `:trace`; `fastmath.interpolation/bootstrap` - bootstrap band of any 1D interpolator / smoother (`Bootstrap` record, `(f x level)`; samples from `fastmath.stats.bootstrap`, `:ci` percentile / basic / normal / bc)
* `fastmath.interpolation/kriging` returns `[value sd]` for `(f x true)` - the kriging standard deviation (gstat `var1.var` is `sd^2`)
* `fastmath.interpolation/kriging` simple kriging with `:mean` and `:sill` (equal to gstat `krige(beta = mean)`); `fastmath.interpolation/aggregate-duplicates` - one value (mean, median or any statistic) per repeated point, used by `bootstrap`; microsphere option `:max-dark-fraction` (`:max-dark-friction` still accepted)
* `fastmath.interpolation/loess` `:degree 2` - local quadratic fits (R `loess` / ggplot2 `geom_smooth` default; equal to R `loess(degree = 2, surface = "direct")` at the nodes, standard errors included)
* `fastmath.kernel/kernel-density-2d` (and `fastmath.kernel.density/kernel-density-2d+`) - 2d KDE, a product kernel with a bandwidth per axis (any 1d selector, `:scott`, default `:nrd` as `MASS::kde2d`), exact or `:binned?`
* `fastmath.stats/histogram2d` - 2d histogram binning points onto a `fastmath.grid` tessellation (any of the 6 cell types, default `:square`), sparse (only occupied cells returned), result shape adapted from `histogram`; `fastmath.stats/estimate-grid-size` - automatic cell-size estimator for it (`:scott-correlated` default, `:scott`, `:freedman-diaconis`, `:cross-validation`, `:shimazaki-shinomoto`), both taking an options map (`:grid`, `:sv`, `:candidates`, `:shifts`); `fastmath.grid/area`, `fastmath.grid/area->size` (and a new `GridProto` `area` method) - per-cell area and its inverse, added so the estimator can target a consistent bin area across cell types with different area-to-`size` ratios
* `fastmath.stats/estimate-bins` methods `:cross-validation` (Rudemo, numpy `stone`) and `:shimazaki-shinomoto`, with options `:candidates`, `:shifts`; `fastmath.stats.bins/scott-correlated`, `freedman-diaconis-2d`, `cross-validation-bins`, `shimazaki-shinomoto-bins`, `cross-validation-2d`, `shimazaki-shinomoto-2d`; `scott-2d` uses the exact constant `(48π)^¼`
* `fastmath.stats.bins/sqrt`, `terrell-scott` - two more simple, data-independent histogram bin-count estimators (square-root choice and the Terrell-Scott rule), alongside the existing `sturges`/`rice`/`doane`/`scott`/`freedman-diaconis`; `fastmath.stats/estimate-bins` gains a `:terrell-scott` option and now delegates `:sqrt` to `fastmath.stats.bins/sqrt` instead of its own inline computation
* `fastmath.optimization.problems` - derivatives (`dproblemXX`) for all univariate test functions, plus previously missing `problem08`, `problem10`-`problem15`, `problem18`, `problem20`-`problem22`
* `fastmath.stats/ks-statistic`, `cvm-statistic`, `ad-statistic` (the `:ad`, `:adr`, `:adl`, `:ad2r`, `:ad2l`, `:ad2` variants) - goodness-of-fit statistics without a p-value, usable as fitting objectives; `cvm-test-one-sample` - Cramer-von Mises test
* `fastmath.fitdistr/fit` - distribution fitting (maximum likelihood, closed form estimate only (`:infer`), minimum KS/CvM/Anderson-Darling distance, maximum product of spacings, quantile, moment and L-moment matching; closed form or numerical, with information criteria, standard errors and goodness-of-fit statistics), `bootstrap`, `qq`, `pp` and `compare` (model table), driven by the new `fastmath.random/fit-spec` (`fastmath.protocols/FittingProto`) of a distribution
* `fastmath.stats.bootstrap/ci-mad-median` - median of the bootstrap replicates with its median absolute deviation extent
* `fastmath.stats/anova-eta-sq`, `anova-omega-sq`, `anova-epsilon-sq`, `anova-cohens-f2`, `anova-cohens-f` - correlation ratio effect sizes for one-way ANOVA (genuine multi-group design, as opposed to the pairwise-regression-based `eta-sq`/`omega-sq`/`epsilon-sq`)
* `fastmath.stats/entropy`, `joint-entropy`, `mutual-information`, `theils-u` - Shannon entropy and Theil's U (uncertainty coefficient) for categorical association, of two sequences or a contingency table
* `fastmath.stats/power-divergence-test` (and `chisq-test`/`multinomial-likelihood-ratio-test`/etc.) now report `:yates`/`:yates-p-value`, the Yates continuity-corrected statistic, for independence tests on 2x2 contingency tables (`:df` 1), matching R's `chisq.test(correct=TRUE)` and SciPy's `chi2_contingency(correction=True)`
* `fastmath.optimization` `:gradient` option (gradient of the function for `:lbfgsb` and `:conjugate-gradient`), `:status` in `:lbfgsb` stats (`:converged`, `:stalled`, `:max-iterations`), `:vector-arg?` in `bayesian-optimization`, validation of `:bounds` with `ex-info`; `fastmath.optimization.problems/rosenbrock-gradient`, `himmelblau-gradient`, `beale-gradient`
* `fastmath.optimization` method `:sceua` (`fastmath.optimization.sceua/sceua`) - Shuffled Complex Evolution global optimizer with parallel evolution of complexes, complex reduction and optional PCA recovery of a collapsed population
* `fastmath.random/ensure-rng`, `child-rngs`; the `rng` argument of `sequence-generator` and `jittered-sequence-generator`; the `:rng` option of `fastmath.calculus/vegas`, `scan-and-minimize`/`scan-and-maximize`/`scan-and-optimize` and `bayesian-optimization`
* log version of utility functions for `bayesian-optimization`: `:log-ei`, `:log-poi` and `:log-ucb` (softplus of the standardised bound, finite for any values)
* `fastmath.core/scalb` - `x * 2^n` through `java.lang.Math/scalb` (the exponent is clamped to the `int` range); `fastmath.polynomials` and `fastmath.core` helpers call the `fastmath.core` functions instead of `java.lang.Math`
* `fastmath.core` `fsin`, `fcos`, `ftan`, `fatan2`, `flog1p` - the previous Jafama-backed (less accurate) versions of `sin`, `cos`, `tan`, `atan2`, `log1p`
* `fastmath.transform` `:norm` option (`:backward`, `:ortho`, `:forward`, as numpy/scipy) for `fft`, `dct`, `dst`, `dht` and inverses; `wpd`; wavelet boundary modes (`:symmetric` default, `:periodization`, `:zero`, `:constant`, `:periodic`, `:smooth`, `:reflect`, `:antisymmetric`, `:antireflect`, as PyWavelets)
* `fastmath.transform/cwt` (continuous wavelet transform, as PyWavelets: gaus, mexh, morl, cgau, cmor, shan, fbsp), `cone-of-influence`, `mra`, `fftshift`, `ifftshift`; `fastmath.transform.wavelets` `continuous-wavelet`, `central-frequency`, `scale->frequency`, `frequency->scale`, `integrate-wavelet`
* `fastmath.transform.wavelets` engine `dwt-level`, `idwt-level`, `coeffs-length`, `max-level`, `modes`; wavelets `coif6`-`coif17`; `idwt`/`iwpt` take the wavelet from metadata; `phi`, `psi`, `coeffs-size`, `wavelet-name` accept names; wavelet `battle3` (cubic Battle–Lemarié, alias `:battle-23`); wavelet coefficients regenerated to PyWavelets precision
* `fastmath.signal` `lfilter`, `unit-impulse`, `rfft-frequencies`, `fft-frequencies` `:negative?`, `filter-filter-signal` `:padlen`/`:padtype`, effects accept `:rate` and `:fs`; `fastmath.signal.fir/response`
* `fastmath.signal.biquad/shelf-slope->Q`, `coeffs` (`[b a]` vectors); `:svf2` `:bandpass-normalized`; `savgol-filter` `delta`; 1-arity of `fft-energy`, `fft-magnitude`, `fft-amplitude`, `fft-power`, `stft`; `:asd`, `:real`, `:imag`, `:complex` methods in `stft`
* `fastmath.signal.waveform` 46 PolyBLEP waves `polyblep-<name>` (`sinn`, `half`, `tri`, `lpsqr2`, `rect`, `saw`, `stairs`, `hssaw`, `circ`, ...; Tale's `poly_blep.jsfx-inc`) with the options `:pw`, `:n`, `:f2` (0-arity: defaults); documented `blep`, `blamp`, `bluh`
* `fastmath.stats/robust-stddev` methods `:qn`, `:gini`, `:tukey` (Qn, Gini mean difference, Tukey biweight scale); documented
* `fastmath.calculus` `integrate-samples` (trapezoid and Simpson rules for sampled data, also cumulative), `jacobian`, `laplacian`, `hessian-diagonal`; `integrate` options `:points` (break points) and `:peak-guard`; `divided`/`divided-all` accept repeated nodes (Hermite, with `:derivatives`); `cubature` and `vegas` work in one dimension
* `fastmath.calculus.autodiff` - forward-mode automatic differentiation: dual numbers with nesting, `derivative` (any order, scalar or vector valued), `gradient`, `jacobian`, `hessian`, `jvp`, `hvp`, user rules, and derivatives of elementary and special functions; `sum`, `prod` of sequences
* `fastmath.interpolation` `pchip` (shape-preserving, equal to scipy `PchipInterpolator`) and the `:makima` method of `akima`; `rbf` option `:regularization :ridge` (kernel ridge, as scipy `smoothing`); `:rng` for `microsphere-projection`, `kriging` and the `gp` samples
* `fastmath.kernel` `sum`, `product`, `rbf->kernel`, `window-function` (the continuous function of a window), re-exported `kde-data`, `continuous->window-fn`, `discrete->window-fn`; `fastmath.kernel.variogram/variogram->covariance`, the `:rng` and `:N` options of `fit` and `fit-params`
* `fastmath.kernel/bandwidth` selectors `:sj` and `:sj-dpi` (Sheather-Jones, equal to R `bw.SJ`), the 4-arity with the options `:info?` (`{:h :value :at-bound? :status}`), `:bounds`, `:grid`, `:bins`, `:rlcv-form` (`:printed` as Wu 2019 or `:continuous`); `:bandwidth-options`, `:radius` and `:extent` of `kernel-density`; `fastmath.kernel.density/kde-data` `:extent`
* `fastmath.kernel` window metrics `psl`, `enbw`, `coherent-gain`, `scalloping-loss` (sequences or `double` arrays)
* `fastmath.kernel/window` `:cosine`, `:kaiser` (`:beta`), `:general-gaussian` (`:p`, `:sig`) and the flat-top windows `:flat-top-hp`, `:flat-top-srs`, `:flat-top-bk` (Octave `flattopwin`), `:hft70`, `:hft90d`, `:hft95`, `:hft116d`, `:hft144d`, `:hft169d`, `:hft196d`, `:hft223d`, `:hft248d` (Heinzel et al. 2002)
* `fastmath.random`: `->seq` takes a trailing `rng` for a distribution; the `:rng`, `:sigma` and `:burn-in` options of `ma`, `ar`, `arma`, `fi`, `arfima`; `white-noise` accepts a generator; the `:rng` option of `random-noise-cfg`, `random-noise`, `random-noise-fn`; `ccdf` is accurate in the upper tail (SSJ `barF` and closed forms); `fastmath.java.dist` (`logistic`, `gumbel`, `nakagami`, `f`, `levy` fixed Commons classes), `fastmath.java.SyncedRandomGenerator`
* `fastmath.matrix/symmetrize` - the symmetric part `(A + A^T) / 2` of a square matrix
* `fastmath.ml.regression`: `:prediction-interval` in `predict` of `lm`, `:nobs`, `:nbinomial-theta-stderr` of `glm-nbinomial`, `:power` link with the exponent 0 (log), `toString` of models; `fastmath.ml.regression.contrast/encode`, `reverse-helmert-unscaled` (`contr.helmert` of R)
* `fastmath.ml.clustering`: `:indices` of every cluster, `:noise?` of `dbscan`, `:add-memberships?` of `fuzzy-kmeans` (`:memberships`, `:objective` in metadata), `:eps-method` (`:knee`, Kneedle, or `:pairs`) of `dbscan` and `infer-dbscan-radius` options, `predict`, `wcss`, `silhouette`
* `fastmath.ml.clustering/hclust` - hierarchical clustering: 8 linkages (as R `hclust`, `:centroid`/`:median`/`:ward` as SciPy) and DIANA, points or a distance matrix (`:precomputed`), `:generic` (R) or `:fast` (MST / nearest-neighbour chain) algorithm, result `{:clusters :tree}` (tree as R `merge`/`height`/`order`); `cut`, `cophenetic`, `cophenetic-correlation`, `->linkage-matrix`
* `fastmath.solver` root finders are native (own namespaces `fastmath.solver.<name>`, Apache Commons Math removed); new methods `:toms748`, `:newton` and `:halley` (derivatives `:df`, `:d2f` or finite differences) for `find-root`, `fixed-point` (Steffensen option); `find-roots` (all roots in an interval), `find-bracket`; `polyroot` - all complex roots of a polynomial (modified Laguerre iteration, backward errors and condition numbers with `:info?`)
* `fastmath.complex/cis`, `proj`, `log1p`, `expm1`, `cbrt`, `nth-root`, `abs-sq`; variadic `add`, `sub`, `mult` in `fastmath.complex` and `fastmath.quaternion`; `fastmath.quaternion/dot`, `inverse`, `nlerp`, `from-axis-angle`, `to-axis-angle`, `from-two-vectors`; quaternion `add`, `sub`, `mult`, `div`, `pow`, `logb`, `slerp` accept numbers and complex numbers
* `fastmath.stats` rank tests `mann-whitney-test`, `wilcoxon-test` (exact or approximate, Hodges-Lehmann estimate and interval) and `friedman-test`
* `fastmath.stats/fisher-exact-test`, `mcnemar-test` - 2x2 tables, independent and paired
* `fastmath.stats/shapiro-wilk-test` - normality test (3 to 5000 values)
* `fastmath.stats/correlation-test` - Pearson, Spearman and Kendall, p-values as in R `cor.test`
* `fastmath.stats/tukey-hsd-test`, `adjust-p-values` (`:bonferroni`, `:holm`, `:hochberg`, `:bh`, `:by`) - multiple comparisons
* `fastmath.stats/power-analysis` - sample size, effect size, power or alpha of t, ANOVA, chi-squared and correlation tests
* `fastmath.stats/permutation-test` - any statistic, independent or paired groups, exact when all the permutations fit in `:samples`
* `fastmath.stats/cohens-d-ci`, `anova-eta-sq-ci` - confidence intervals of effect sizes (noncentral distributions)
* `fastmath.stats` `z-test-one-sample`, `z-test-two-samples` `:sd` - known standard deviation
* `fastmath.stats/one-way-anova-test` `:equal-variances?` (`false`: Welch's test); `:rng` of the bootstrap intervals in `power-divergence-test` and its family

### Fixed

* `fastmath.stats/kruskal-test` returns `NaN` for data with `NaN` (threw an exception)
* `fastmath.stats/histogram`, `dissimilarity`, `similarity` accept groups given as `double` arrays
* `fastmath.stats/contingency-2x2-measures` `:yules-q` is 1 when `b` or `c` is 0 (was `NaN`)
* `fastmath.stats/pi` keys are free of rounding errors (`5.0`, was `4.999999999999999`), `size` 0 works
* `fastmath.fields`: `parametrization` and `field` take `:rng` (fresh generator otherwise), draw only when parameters are missing, and random fields draw their call-time values from it (`combine`, `random-field` pass it on); random choices no longer use `clojure.core/rand-nth`; `curl` sign (positive counterclockwise); `arctruchet` parameters never throw; `combine` accepts `:derivative`, an unknown operation throws `ex-info`
* `fastmath.efloat` is sound: `sub`, `sin`, `cos`, `difference-of-products`, `sum-of-products` (and `quadratic`) could miss the exact result; `sin`/`cos` work on the whole real line; `min`/`max` return `EFloat`; `efloat` orders the bounds; `sqrt` clamps at 0; `div` keeps `v1/v2`
* `fastmath.easings`: `exp` and `elastic` end exactly at 0 and 1 (rescaled as d3-ease 3), an elastic amplitude below 1 is clamped in the swing too, `sin-in` and `back` end exactly; `reflect` throws for a center outside (0,1)
* `fastmath.grid`: a point on a negative row boundary of `:rhombus` got the wrong cell; `corners` accepts `x y`; `grid` throws `ex-info` for a size that is not positive and finite
* `fastmath.vector/dist-emd` (and `fastmath.distance/earth-movers`, clustering `:earth-movers`) adds the last cumulative term (mass difference), as Commons Math; `dist-ang` is exact for parallel vectors (was NaN); `sim-cos` is clamped to [-1,1]
* `fastmath.distance`: points of different sizes throw `ex-info` (were truncated); `weierstrass` without cancellation (was NaN at equal points); `minkowski` `##Inf` is Chebyshev, `p <= 0` throws; `euclidean`, `cosine`, `angular` handle overflow and underflow; `canberra-1d` 0 for two zeros; `discrete` counts NaN pairs equal; `->acm-distance` works with `apply`; `mahalanobis-sq` caches only the last inverse
* `fastmath.calculus/integrate` throws `ex-info` for `:min-iters` below 2 of `:simpson` and `:midpoint` (Commons Math returned a wrong result)
* `fastmath.solver` `:regula-falsi`, `:illinois`, `:pegasus`, `:newton`, `:halley` no longer creep by bisection after the root is found (an interpolated point on an end of the bracket steps one tolerance inside)
* `fastmath.polynomials` Laguerre, Hermite, Meixner-Pollaczek and Bessel evaluators return the signed infinity at once where the value provably overflows (seconds at a degree near 2^31 before)
* `fastmath.core/frac` saturated beyond the `long` range (`(frac 1e20)` was `9.08e19`, now `0.0`)
* log-exp family returns limits at infinities and doesn't overflow: `fastmath.core/logexpm1`, `logaddexp`, `logsumexp` (empty gives `##-Inf`), `smooth-max` (all families; empty gives `##-Inf`, `##Inf` for negative `alpha`, `0.0` for `:p-norm`), `fastmath.vector/logsumexp`, `logmeanexp`, `softmax`, `logsoftmax`
* `fastmath.core/sinpi`, `cospi`, `tanpi`, `cotpi`, `secpi`, `cscpi` reduce the argument exactly: ~1 ulp for any `x`, exact zeros/units at integers and half-integers (were `sin(PI*x)`, no longer inlined)
* `fastmath.core/log2` is a port of fdlibm `log2` (exact at powers of two, was up to 1.3 ulp off)
* `fastmath.special/beta`, `log-beta` where `p+q` is a non-positive integer: no exception for huge arguments, accurate (was up to 100% off)
* `fastmath.special` incomplete gamma for small and large shapes (no `NaN`, negative `Q` or hang) and regularized/incomplete beta for tiny and one large shape (no exception); two large shapes give `##NaN`
* `fastmath.special` exponential integrals: `E1`/`Ein`/`Ei`/`En` at extreme arguments (no `NaN`), `Ein` below -2.15 and near 0, `E0(-0.0)` is `##-Inf`
* `fastmath.special` spherical Bessel functions: limits at 0 for every order (the sign of zero picks the side), NaN and infinite orders; `bessel-I` at negative and `bessel-K` near integer orders accurate
* `fastmath.special` Jacobi and elliptic functions: `jacobi-am` for every `m`, inverses at negative `x` on their principal branches, NaN/Inf arguments no longer throw, complete `K`/`E` at large negative `m` and Jacobi functions next to `m=1` accurate
* `fastmath.min` and `fastmath.max` didn't return `##NaN` when `##NaN` was in arguments
* `fastmath.complex` audit: `acosh` (negative imaginary part) and `asech` returned the negated value for part of the plane; `log`, `pow`, `tan`, `tanh`, `cot`, `coth` and the inverse trigonometric and hyperbolic functions overflowed or returned `NaN` for large arguments, `asin`, `acos`, `asinh`, `atan`, `atanh`, `log` lost the small part near 0, ±1 and the unit circle, `pow` returned `(Inf, Inf)` for a negative zero base and `0` for `0^-1`, signed zeros of `sinh`, `cosh`, `sec`, `cot`, ... did not follow C99; all functions are checked against mpmath and Julia
* `fastmath.quaternion` audit: `exp` (and every function built on it) gave `NaN` for a large argument, `slerp` took the long arc for a negative dot product, `to-euler` and `to-angles` returned wrong angles at the gimbal lock, `reciprocal` overflowed, `norm` type hint, `rotation-quaternion` and `from-two-vectors` throw for a zero, infinite or `NaN` axis, `rotate` normalizes the rotation quaternion; all functions are checked against Quaternions.jl, scipy and pyquaternion
* `fastmath.vector/mag` and `normalize` of `Vec2`, `Vec3` and `Vec4` overflowed above 1e154 and underflowed below 1e-154; `div` by a subnormal number returned `Inf`/`NaN` (the reciprocal overflowed); `normalize` of a vector longer than the largest double returned a zero vector, `perpendicular` of two long (or short) `Vec3` returned `NaN` (or zero) because of the overflow in the cross product
* `fastmath.special` audit: wrong or `NaN` results fixed in `hypergeometric-2F1`, `tricomis-U`, `whittaker-W`, `gamma` (overflow at 142), `Cin`, `lower-incomplete-gamma`, `inv-erfc`, `elliptic-D`, incomplete `elliptic-PI`, `bessel-Y`, `owens-t`, `minkowski`, spherical Bessel, `log-gamma-complex`, `bessel-K-half-odd-complex`
* `fastmath.special` edge conventions: the limit where it exists (`gamma(Inf)`, `log-gamma(0)`, `lambert-W(Inf)`), `NaN` at two-sided poles, `log-beta` is `log|beta|`, `polygamma` order is a double, `bessel-K-half-odd` throws for an even order, `hankel-1/2` principal branch for `x<0`
* `fastmath.stats.bins/doane` truncated its raw formula value instead of rounding up (`ceil`), unlike its sibling bin-count estimators (`sturges`/`rice`/`scott`/`freedman-diaconis`), silently undercounting bins by 1 whenever the raw value wasn't already an integer (i.e. almost always); confirmed against numpy's `histogram_bin_edges(bins='doane')` and an independent R `e1071::skewness(type=1)`-based re-derivation
* `fastmath.stats/estimate-bins`'s `:sqrt` method had the same truncation-instead-of-ceiling issue as `doane` above (its own inline `(int (m/sqrt n))`, not delegating to `fastmath.stats.bins`); fixed by delegating to the new `fastmath.stats.bins/sqrt`
* `fastmath.stats.bins/sturges` threw `IllegalArgumentException: Value out of range for long: -Infinity` for `n < 1` (`log2` of a non-positive `n` is not finite); now returns `1`
* `fastmath.stats.bins/scott`/`freedman-diaconis` (via the shared `scott-fd-helper`) threw `IllegalArgumentException: Value out of range for long: Infinity` on heavily-tied-but-not-fully-constant data (e.g. nine equal values plus one outlier), where both the primary bin-width estimate and its median-absolute-deviation fallback collapse to `0` while the data's range doesn't, dividing by zero; now falls back to `1` bin instead of crashing. Also fixed a crash on empty data (`n=0`)
* `fastmath.stats` `wquantile`, `wquantiles`, `wmedian`: `:average` averages only at a cumulative weight equal to `q` (R `spatstat` type 2; for equal weights `wmedian` is now `median`), rounding of the weights no longer shifts `:step`, `NaN` without data


* `fastmath.stats.bootstrap/ci-bca` crashed with an opaque `NullArgumentException` when its `:data`/`:statistic` were multi-dimensional (i.e. produced by [[bootstrap]] with `:dimensions :multi`), because its jackknife-based acceleration path leave-one-*dimension*-out'd instead of leave-one-*observation*-out'ing; now auto-detects multi-dimensional `:data` and falls back to the already-existing ts-skewness-based acceleration path instead (matching the workaround `notebooks/bootstrap.clj` already applied manually via `dissoc`)
* `fastmath.matrix/eigen-decomposition`'s `:acm`-backend `:det` component (and, by extension, `singular?` for a matrix with complex eigenvalues, which falls back to `:det` when there is no solver) delegated to Apache Commons Math's `EigenDecomposition.getDeterminant()`, which is the product of the diagonal of `D` only -- the *real parts* of complex-conjugate eigenvalue pairs, not their magnitudes -- silently returning the wrong determinant for any matrix with complex eigenvalues; now computed as the product of the eigenvalues via complex arithmetic (correct for real or complex eigenvalues alike), and also newly exposed on the `:colt` backend (previously absent there)
* `fastmath.matrix/shift-cols` wrapped its shift value in an extra negation not present in `shift-rows`, so it shifted every column by the *negative* of the intended value: the default (documented as, and `shift-rows`'s actual behavior for, "subtract the mean") instead **added** the mean, doubling each column's deviation from zero instead of demeaning it; an explicit constant/function shift was silently negated too
* `fastmath.matrix/solve` on a singular `Mat2x2`/`Mat3x3`/`Mat4x4` (where `inverse` documentedly returns `nil`) crashed with an opaque `IllegalArgumentException: No implementation of method: :mulv ... for class: nil` instead of propagating `nil`; now returns `nil`, matching `inverse`'s own contract
* `fastmath.matrix/condition` on a singular matrix crashed the same way (via `norm`/`singular-values`/`mulm` chaining off a `nil` `inverse`); now checks `singular?` first and returns `##Inf`, the conventional condition number of a singular matrix
* A plain `Number`'s (degenerate 1x1 matrix) `norm` implementation returned the raw value unchanged instead of its absolute value, so e.g. `(norm -7.0)` returned `-7.0` instead of `7.0`, for every norm type
* `fastmath.matrix/mulmt`, `tmulm`, `tmulmt` threw a `ClassCastException` when either argument was a plain `Number` (treated as a degenerate 1x1 matrix), because `Number`'s `MatrixProto` `:mulm` implementation was bound to the 2-arity `fastmath.core/*`, which can't accept the transpose-flag booleans passed by the 4-arity dispatch; now a dedicated function that ignores the flags (a scalar's transpose is itself)
* `fastmath.vector/delta-eq`'s 4-arity (`abs-tol`+`rel-tol`) form scaled `rel-tol` by the *difference* vector's own magnitude (via a direct `fastmath.core/near-zero?` delegation), which for any realistic `rel-tol` (< 1.0) made it a near-total no-op instead of a usable relative tolerance; now scales `rel-tol` by `max(mag(v1), mag(v2))`, matching `fastmath.core/delta-eq`'s scalar convention and `fastmath.vector/edelta-eq`'s behavior
* `fastmath.vector/econstrain` on an `ArrayRealVector` called the Apache Commons Math concatenating constructor `ArrayRealVector(RealVector, double[])` instead of the plain `ArrayRealVector(double[])`, silently doubling the result's dimension (original values followed by the correctly-clamped values) instead of clamping in place
* `fastmath.stats/cramers-v-corrected` silently ignored the Bergsma bias-correction term (returning the same value as uncorrected `cramers-v`) whenever the correction was less than 1, due to an integer-truncating division bug
* `fastmath.stats/moment` with `:normalize? true` divided by the sample (n-1) variance instead of the population variance used by the rest of the function, silently biasing every normalized result (e.g. skewness/kurtosis-like moments) by a hidden `(n-1)/n` factor
* `fastmath.stats/trim-upper` used the `quantile`-th percentile as its cutoff instead of the documented `(1.0-quantile)`-th, so it discarded the bottom N% and kept the top `(1-N)%` — the exact opposite of its documented behavior
* `fastmath.stats/skewness`/`kurtosis`'s `:hogg` estimator called the (now-fixed) `trim-upper` with the wrong quantile parameter (`alpha`/`beta` instead of `1.0-alpha`/`1.0-beta`); this had been silently masked by the `trim-upper` bug above (the two cancelled out) and broke as a direct side effect of that fix
* `fastmath.stats/kullback-leibler-divergence` (deprecated) silently dropped any term where `q=0` but `p>0` instead of returning `##Inf`, so it could return a mathematically impossible negative divergence (KL divergence is always ≥ 0)
* `fastmath.stats/mse`'s weighted (3-arity) form called `weights` as a 0-argument function instead of summing it, throwing an `ArityException` on every call; also broke `rmse`'s weighted arity, which is built on `mse`
* `fastmath.stats/cohens-u2` (and its dependent `cohens-u1`) searched its non-unimodal, piecewise-constant objective with a continuous bracketing optimizer (`opt/minimize :brent`), which could converge to a non-global local minimum; replaced with an exact search over the finite set of empirical-quantile breakpoints (including isolated single-point minima created when one sample's breakpoint exactly equals 1 minus another's)
* `fastmath.stats/weighted-kappa`'s default `:equal-spacing` weighting scheme (`1 - |id1-id2|/R`) used integer division on its all-`long` arguments, truncating every fractional weight to 0 and leaving every off-diagonal weight at 1.0 — silently degenerating toward unweighted behavior (or producing `##NaN` outright when that made the chance-agreement term reach exactly 1.0)
* `fastmath.stats/contingency-2x2-measures-all`/`contingency-2x2-measures`'s documented single-argument nested-rows input form (`(f [[a b] [c d]])`) threw an `ArityException`; only the separate-arguments 2-arity form (`(f [a b] [c d])`) actually worked
* `fastmath.stats/binomial-test`'s `:confidence-interval` passed a confidence *level* (`1 - alpha`) into `binomial-ci`'s `alpha` parameter, which expects a significance level directly, producing a drastically too-narrow interval (e.g. the default 95% CI came out as an effective ~5% CI)
* `fastmath.stats/box-cox-transformation` with `{:scaled? true :inverse? true}` threw a raw `ClassCastException` ("Boolean cannot be cast to Number") instead of an informative error; now throws a clear `ex-info` explaining that the actual numeric geometric mean used by the forward transformation must be supplied (it can't be recovered from already-transformed data)
* `fastmath.core/long-mult`'s non-inlined 3-arity body computed `(a*b)+c` instead of `(a*b)*c`; masked whenever the compiler could inline the call, only visible via `apply`/`reduce`/higher-order use
* `fastmath.core/==`, `eq`, `<`, `>`, `<=`, `>=`'s non-inlined 3+-arity bodies never compared the 2nd argument against the 3rd (e.g. `(apply m/< [1 2 0])` returned `true`); masked whenever the compiler could inline the call, only visible via `apply`/`reduce`/higher-order use; `not==` was unaffected
* `fastmath.core/-THIRD_PI` computed `(/ -PI -3.0)` (double negative cancelling out to `+π/3`) instead of `-π/3`, unlike its correctly-negative siblings `-HALF_PI`/`-QUARTER_PI`
* `fastmath.core/exprel`'s `:inline` template computed `expm1(x)` instead of `expm1(x)/x` for its general-case branch (the division was missing), so any direct (inlined) call with a non-trivial `x` silently returned the wrong value; the non-inlined function body was correct, so the bug was only visible on ordinary direct calls, not via `apply`/`reduce`/higher-order use — the opposite masking pattern from the earlier `long-mult`/`==`/`<`-family bugs
* `fastmath.core/spow`'s non-inlined body computed `sign(x) * pow(x, exponent)` instead of `sign(x) * pow(abs(x), exponent)` (the `abs` was missing), producing `##NaN` for negative `x` with a fractional exponent and the wrong sign for negative `x` with an integer exponent; masked whenever the compiler could inline the call (the `:inline` template was correct), only visible via `apply`/`reduce`/higher-order use — same masking pattern as `long-mult`/`==`/`<`-family
* `PrimitiveMath.fastFloor` (backing `fastmath.core/qfloor`, `qceil`, and `itrunc`) was off by one for every non-positive exact-integer input (e.g. `qfloor(0.0)` returned `-1`, `qfloor(-3.0)` returned `-4`), and by extension `fastCeil` was off by one for every non-negative exact-integer input (e.g. `qceil(2.0)` returned `3`)
* `fastmath.core/low-2-exp`/`high-2-exp` computed the base-2 exponent bracket via a floating-point logarithm (`log2`), which is off by one ULP for roughly a third of exact powers of two (e.g. `low-2-exp(8.0)` returned `2` instead of `3`, because `log2(8.0)` evaluates to `2.9999999999999996`); rewritten to use the IEEE 754 exponent field directly (bit-exact for every finite, normal double, via the same technique as `double-exponent`)
* `fastmath.core/low-exp`/`high-exp` had the same class of off-by-one bug as `low-2-exp`/`high-2-exp` above, for any base (e.g. `low-exp(10.0, 1000.0)` returned `2` instead of `3`); unlike base 2, there is no bit-exact shortcut for an arbitrary base, so instead rewritten to round the logarithm to the nearest integer and verify/correct that candidate against a direct `b^n` comparison, rather than trusting `floor`/`ceil` of the raw logarithm
* `fastmath.core/lcm` returned a negative result whenever exactly one of its two arguments was negative (e.g. `(lcm -4 6)` returned `-12` instead of `12`), because the final multiplication used the raw, possibly-negative argument instead of its absolute value, even though the internal `gcd` call was already correctly abs'd; both-negative inputs happened to cancel out to the correct positive answer by coincidence, masking the bug for that sign combination
* `fastmath.core/agm` computed its geometric-mean step as `(sqrt (* x y))`, which overflows to `##Inf` for extreme-magnitude inputs even when the true result is a representable double (e.g. `(agm 1.0 1.0e300)` returned `##Inf` instead of `~2.269e297`); changed to `(* (sqrt x) (sqrt y))`, mathematically identical for non-negative `x`/`y` but avoiding the intermediate-product overflow
* `fastmath.core/sample` with `number-of-values=1` was documented to return the midpoint of the range but instead returned `domain-min` (inheriting `norm`'s degenerate-range `0.0` fallback via an unintended `n-=0` degenerate call), unlike the sibling `slice-range`, which already special-cases `cnt=1` correctly; `sample` now special-cases `number-of-values=1` the same way
* `fastmath.grid/pixel->triangle` (backing `coords->cell` for `:triangle` grids) resolved the shared anchor point of an up/down triangle pair inconsistently depending on coordinate sign (e.g. positive-side ties always favored one member, some negative-side ties the other), because it converted `fastmath.core/frac`'s truncation-based fractional part into a floor-based one via a sign-branch that mishandled exact integers; now computed directly as a floor-based fractional part, which resolves every such tie the same, sign-symmetric way
* [breaking] `fastmath.grid/grid` silently built a `:square` grid for any unrecognized `type` keyword instead of failing (e.g. the library's own `:triangular` typo, meant to be `:triangle`, had rendered as a square grid unnoticed since 2020); now throws `ExceptionInfo` listing the valid `fastmath.grid/cell-names`
* [breaking] `fastmath.grid/grid`'s `size` meant different things for different cell types: for `:square`/`:shifted-square`/`:rhombus`/`:triangle` it was already the distance between neighboring cell anchors, but for `:pointy-hex`/`:flat-hex` it was halved into a circumradius, making neighboring hex anchors only `size·√3/2` apart instead of `size`; now scaled by `1/√3` instead of `1/2`, so `size` means anchor-to-anchor distance uniformly across all 6 cell types (hex grids built with a given `size` are now visually larger than before)
* `fastmath.optimization/scan-and-minimize` and `scan-and-maximize` crashed with `:nelder-mead` and `:multidirectional-simplex` (one mutable simplex shared by parallel runs), ignored `:vector-arg? false` for all methods but `:brent`, and failed for `:brent` with `:stats?` or flat bounds; the `:conjugate-gradient` method failed with `:vector-arg? false`
* `fastmath.optimization` `:powell` with `:maximize` stopped after one iteration with a wrong result (Apache Commons Math bug), now the negated function is minimized
* `fastmath.optimization` `:lbfgsb` with a numerical gradient evaluated the function outside of the bounds and could end with NaN after 1000 iterations; a non-finite value now throws (LBFGSBJava)
* `fastmath.optimization/bayesian-optimization` could evaluate the function outside of the bounds with unconstrained optimizers and failed with `:optimizer :brent` and with a function of separate arguments; `:ei`/`:poi` gave `NaN` where the posterior sd is 0; invalid `:init-points` (also given points outside the bounds), `:warm-up`, `:kernel`, `:utility-param`, `:noise` and `:kscale`, and a value of `f` which is not a finite number throw `ex-info`; a `nil` option means its default; `:xs`/`:ys` of the steps are vectors in the order of evaluation (the order depended on the type of `:init-points`)
* `fastmath.optimization.problems/zakharov`, `holder-table` and `shubert` differed from their definitions (wrong minima)
* `fastmath.optimization.acm/cmaes` default `:stop-fitness` stopped every run of negative values (and of positive maxima) after the first generation; the default is now no stop value
* `fastmath.optimization/linear-optimization` treated any unknown relation as equality, silently ignored an incomplete last constraint and the extra coefficients of a constraint (now `ex-info`), dropped the right side coefficients beyond the left side length, and threw raw exceptions for malformed constraints
* `fastmath.matrix` decomposition `solve` returned an `ArrayRealVector` and `eigen-decomposition`'s `:acm` `:eigenvectors` threw for matrices larger than 4x4 (`->vec` did not convert the vector for sizes other than 2, 3 and 4)
* `fastmath.polynomials/evalpoly-scalar-complex` threw for a single coefficient and returned `NaN` instead of the finite value (or `Inf`) for `|z|` above about 1e154; `makepoly-complex` threw for a single coefficient
* `fastmath.polynomials/mevalpoly` (and `evalpoly` with explicit coefficients) returned the sign of an exactly zero result differently from the function form, and a single coefficient as given instead of as a double (also `makepoly`); all forms now agree
* `fastmath.polynomials` `Polynomial` `mult` threw `ArrayIndexOutOfBoundsException` for any product of two non-constant polynomials (result array sized by the first degree only)
* `fastmath.polynomials/derivative` of an order above the degree (or of a constant) crashed or returned a degree -1 object that could not be evaluated; now the zero polynomial; a negative order throws `IllegalArgumentException`; `PolynomialR` derivative was inexact from order 22 and failed above order 170 (double factorial), now exact
* `fastmath.polynomials` `PolynomialR`: `hashCode` threw, equal polynomials with `Long`/`BigInt` coefficients compared unequal, `evaluate` threw for NaN and infinities; adding or multiplying a `Polynomial` with a `PolynomialR` threw `ClassCastException`, now `IllegalArgumentException`
* `fastmath.polynomials/polynomial`, `ratio-polynomial` with no coefficients gave a degree -1 object; now the zero polynomial (degree 0); polynomial objects can be called through `apply`; `str` of a polynomial uses no locale digit grouping and no longer prints `-0`
* `fastmath.polynomials/eval-chebyshev-V` and `eval-chebyshev-W` returned `NaN` or an infinity for `x <= -1` (and for `V` at `x = -1`), `eval-chebyshev-V` of degree 0 was not exactly 1.0 and both overflowed for huge `x`; now computed from `U` (`V = U(n) - U(n-1)`, `W = U(n) + U(n-1)`) and exact at the endpoints
* `fastmath.polynomials/eval-chebyshev-U` had a relative error of up to 1e-12 next to `x = ±1` for degrees 5 to 50, returned an infinity above `|x|` of about 1e60 although the value is representable, and `NaN` at `##Inf` for degree 4
* `fastmath.polynomials` Chebyshev functions of a negative degree returned the value of another polynomial (for example `T(-1) = x`); now `IllegalArgumentException`
* `fastmath.polynomials` Legendre, Gegenbauer and Jacobi functions of a negative degree returned the value of another polynomial; now `IllegalArgumentException`. Their values at `##Inf`/`##-Inf` were `NaN` (now the limit of the leading term); a degree of `Integer/MAX_VALUE` or more (which wrapped around, `(eval-legendre-P 4294967296 x)` was 1.0) throws `IllegalArgumentException` in all Chebyshev, Legendre, Gegenbauer, Jacobi, Laguerre and Hermite functions
* `fastmath.polynomials` Laguerre and Hermite functions of a negative degree returned the value of another polynomial (now `IllegalArgumentException`) and gave `NaN` at `##Inf`/`##-Inf` for degree 3 and above (now the limit of the leading term); `laguerre-L-ratio` and `laguerre-L` had inexact coefficients for decimal orders (`0.3`), now exact
* `fastmath.polynomials/gegenbauer-C-ratio` and `jacobi-P-ratio` had inexact coefficients for decimal parameters (`0.3`); now exact. `eval-jacobi-P`, `jacobi-P-ratio` returned `NaN`/threw for `alpha + beta` a negative integer of at most `-2` (now the explicit sum, exact in the ratio form)
* `fastmath.polynomials/eval-jacobi-P` (parameter below -1 or `alpha + beta` below -1.9: errors up to 1e-6 relative) and `eval-gegenbauer-C` (order below -0.9: noise of up to 1e6 for the zero polynomials of a negative integer order, errors of 1e-8 relative for non-integers) lost digits in the three term recurrence; now the explicit sum in decimal arithmetic of adaptive precision (nearest double). `eval-gegenbauer-C` of a small order (`1e-8`) had a relative error of `eps / order`; the values at `##Inf` of Gegenbauer and Jacobi take no time for any degree (were minutes at degree 2000)
* `fastmath.polynomials/eval-bessel-y` returned wrong values from degree 2 (the recurrence used the wrong previous term: `y_3(0.5)` was 9.125, is 9.625); `eval-bessel-y` and `eval-bessel-t` lost digits for negative `x` (`theta_50(-30)` had the wrong sign), now the explicit sum in decimal arithmetic; `eval-bessel-t` gave `NaN` at `##-Inf`
* `fastmath.polynomials/eval-bernstein` ignored the order for degrees 0 and 1 (`(eval-bernstein 1 5 x)` was `x`), gave `NaN` for an order outside `0 .. degree` at `x = 0` or `1`, and `0`/`NaN`/`Inf` for degrees above about 800 where the binomial coefficient or the powers over- or underflow; now `0.0` outside the degree and a logarithmic evaluation there. `bernstein` coefficients from exact integers (overflowed above degree 1030). Negative degrees now throw `IllegalArgumentException` in the Bernstein and Bessel functions
* `fastmath.polynomials` Meixner-Pollaczek: a negative degree returned the value of another polynomial (now `IllegalArgumentException`), `eval-meixner-pollaczek-P` gave `NaN` at `##Inf`/`##-Inf` from degree 3 (and for `phi = 0`), used `fastmath.core/cos` and `sin` with a relative error up to 6e-11 next to their zeros (now `Math/cos`, `Math/sin`), and `meixner-pollaczek-P-ratio` had coefficients rounded in doubles (now exact for `lambda`, `cos(phi)`, `sin(phi)` converted with `rationalize`)
* `fastmath.polynomials` Ince polynomials: invalid `p`, `m` (range and parity) threw assorted `IndexOutOfBounds`/`NotStrictlyPositive` exceptions or an `AssertionError` (elided with `-da`), now `IllegalArgumentException`, also for a NaN or infinite `e` (was `MaxCountExceededException`) and for an unknown normalization (was silently `:none`); `p = 0` (`ince-C 0 0 e`) threw; `:none` was the scale the eigen solver returned (norm 1.03 for some odd `p`), now the unit coefficient vector (equal to `:trigonometric` for `S` and odd `p`); the docstrings of the radial functions were copies of the angular ones
* `fastmath.special/airy-Bi` and `airy-Bi'`: a coefficient of the large-argument asymptotic series was mistyped (`e1` for `e15`) in the `Bi` series for `|x| > 10`; the term is below double rounding at `|x| = 10`, so values change by about 1e-15 at most
* `fastmath.polynomials`: ratios were converted to doubles with `double` (16 decimal digits, up to 5 ulps off): `evaluate` of a `PolynomialR` and the coefficients of `laguerre-L`, `legendre-P`, `gegenbauer-C`, `jacobi-P`, `meixner-pollaczek-P` and of `polynomial` of ratios are now the nearest doubles
* `fastmath.polynomials` Ince polynomials: the coefficients were wrong without warning for large `|e|` (from about 200 at `p = 30`, 1000 at `p = 12`; non-symmetric eigen solver), NaN below `|e| = 1e-154` and `MaxCountExceededException` above about `1e200`; the eigenproblem is now solved in a symmetric form (agrees with a 60 digit reference to 4e-15 for `|e|` up to 2500 at `p = 30`); `:millers` gave zeros or NaN from `p = 172`, now correct up to about `p = 340` and `IllegalArgumentException` beyond; `ince-C-radial` and `ince-S-radial` returned NaN instead of an infinity for large `|xi|`
* `fastmath.polynomials` `eval-laguerre-L`, `eval-hermite-H`, `eval-hermite-He`, `eval-meixner-pollaczek-P` returned NaN (and `eval-laguerre-L` an infinity slightly too early) where the value is out of the double range; now the signed infinity, with the recurrence scaled so intermediate overflow does not matter. `eval-bernstein` was up to 2% off when a power of `x` is subnormal
* `fastmath.polynomials` `str` of a `Polynomial` of degree 10 dropped the highest term; `derivative` of a `Polynomial` of order 171 or more returned `Inf` and NaN for a representable result; inline `evalpoly` evaluated the coefficient expressions right to left

* `fastmath.signal` biquad effects (`:biquad-*`, `:dj-eq`) were unstable (wrong sign of `a1`, `a2`); shelves took `:slope` as `Q`
* `fastmath.signal` spectra: metadata of `fft` was not read (wrong `N`, one-sided doubling), DC/Nyquist magnitude doubled, `:asd` was not `sqrt(psd)`, `:umedian` bias wrong for even segment counts, `:db?` used `10 log10` for amplitudes, `stft` times off by `0.5/fs` for odd windows; `savgol-filter` derivatives missed `d!`; `sample-waveform` spacing was not `1/fs`
* `fastmath.signal` effect ports corrected against the originals: `:mda-thru-zero` (sign, rate, stop below 0.01), `:svf2` (`:notch`, dirty `tan`), `:svf3` (`:bandpass`, `:bell`), `:decimator` (`modf`, guards)
* `fastmath.signal.denoise/sure` (MATLAB `rigrsure`), `:sure`/`:hybrid` scaled by the noise deviation; `iwpt`; DCT/DST normalization; `pad` of one sample; polyblep `hyptri` DC offset; chirp/waveform periodicity for negative time
* `fastmath.signal.waveform/polyblep` macro failed outside its namespace (private helpers); effects could not be `apply`-ed (no `applyTo`)
* `fastmath.signal` effects throw for a non-positive sample rate; `filter-filter-signal` resets an IIR filter before the forward pass (`:reset? false` keeps its state)
* `fastmath.calculus` Gauss-Kronrod and cubature refined the interval/box in the order of creation instead of the largest error first (the priority queue comparator always returned -1: sqrt(abs(x)) to 1e-10 took 1.5M evaluations, now 945 like QuadGK); the cubature split dimension differed from HCubature; evaluation counts, `:max-iters`, `:max-evals` and `:fail?` were inexact or missing; Gauss-Kronrod of order 1 failed
* `fastmath.calculus/vegas` crashed for a zero or NaN integrand and a zero-width box; the variance had an absolute floor, was biased and was divided by the next iteration's allocation, so `:sd` was off by an order of magnitude and peaked integrands were 9x less accurate (calibrated against Lepage's vegas now); the default `:alpha` is `1.5` for the original VEGAS (`:nstrats 1`) in any dimension, as documented
* `fastmath.calculus` finite difference coefficients came from an ill-conditioned LU solve (51 of 168 stencils wrong); `gradient` supported only `:acc` 2 and 4; the default step ignored `:acc` and the magnitude of `x`; a negative `n`, `:acc` below 1 and an unknown `:method` were accepted silently; `extrapolate` accepted an invalid `:contract`
* `fastmath.random/integrate-pdf` could leave a flat tail of the cumulative table, which made `icdf` return NaN near 1 (`:von-mises` with an exact quadrature)
* `fastmath.interpolation/monotone` lost monotonicity on 25% of random monotone data (the last interval was not limited, no sign test where the secants change sign) and it is the default of `integrate-pdf`; `pava` and `cir` `:desc` fitted an ascending function
* `fastmath.interpolation`: `shepard` returned NaN for a Long query on a Double node and for distances below 1e-154; `kriging` ignored `:distance` in the default variogram; `gp` `L` was infinite for smooth kernels, `posterior-samples` ignored the normalisation scale and failed on dense grids, `predict-all` returned NaN, constant `ys` with `:normalize?` gave NaN
* `fastmath.kernel`: `pearson` (wrong coefficient), `geometric` (even `n` and the circular normalisation), `log` and `generalized-t-student` (no default distance), `chi-square` (NaN for empty bins), `b-spline` (noise outside the support), `wmean` (returned a function), `:truncated-power-3`
* `fastmath.kernel.rbf`: `wu` and `whittaker` never used their closed forms for a `double` `:k` (`wu-33` at 1e-3 was -20958 instead of 0.9978); `shifted-surface-splines` (truncated exponent, wrong even case); `wendland` for odd `s`; the `:auto` sign of `generalized-multiquadratic` and `thin-plate-splines`; `poisson` was not 1 at 0
* `fastmath.kernel.variogram`: `fit :tpower` fitted `power`; `:ngg2` weights were truncated to integers; a NaN gamma hung `fit-params`; `matern` and `bessel` gave NaN for large orders at small lags; the Dowd estimator used `median(d^2)`
* `fastmath.special/En` returned wrong values (relative error up to 5) at isolated points for a non-integer order and `x < 3` (also `tplstable`)
* `scan-and-*` and `bayesian-optimization` hung forever when the function has no finite value on the scanned points (now `ex-info` after `1000 N` points); `bo.clj` default kernel `:matern-12`
* [breaking] `fastmath.kernel/kernel-density`: the density was `0` or too small in every gap of the data wider than the kernel radius (the epanechnikov estimate of `[0 10]` at `9.5` was `0` instead of `0.28125`); the evaluation sums exactly every point within the radius, `:cauchy` sums all of them. The values of `random` `:kde` and `:continuous-distribution` change
* [breaking] `fastmath.kernel/kernel-density` `:binned?` threw `ArrayIndexOutOfBoundsException` and hung for a divisor `<= 0`; it is a linear binning on a regular grid (error of the second order for the smooth kernels), a divisor which is not a positive finite number throws
* [breaking] `fastmath.kernel/bandwidth` `:lscv`, `:lcv`, `:rlcv` mixed the units of the standardised data, used a stale integration range and clipped the optimum to `[0.2, 3] nrd`; the result is equivariant to a shift and a scale of the data (an h of 64321 for sd 1000 is now 223), the search is deterministic, the LCV floor `1e-3` is removed, the targets `lscv-target`, `lcv-target`, `rlcv-target` are private
* [breaking] `fastmath.kernel/bandwidth` `:nrd`, `:nrd0` use the type 7 IQR as R (up to +34 % on small samples), the fallback for a zero spread is that of `bw.nrd0`, one data point throws; `:nrd-adjust` throws for `:silverman`, `:cauchy` and custom kernels (returned `:nrd`); `kernel-density`, `kernel-density-ci` validate the input with `ex-info`; the silverman kernel is `0` at infinity; `kernel-density-ci` of silverman gave `NaN`
* [breaking] `fastmath.kernel/window`: `:low-sidelobe` is removed (it overflowed the stack); `:vorbis` is the standard Vorbis window (default `:normalize? false`); `:blackman-harris-family` keeps the negative lobes (equal to scipy `flattop`); `b-spline`, `tukey` and `webster-hamming` have the raw integral `1`; `shayesteh-kashtiban` and the Doerry discrete windows have the raw mean `1`; `knab` ends are not `0`; `singla-singh` and `b-spline` are stable for the large order; `flat-top-3` has the exact digits of Heinzel's FTNI; `mottaghi-kashtiban-shayesteh` is unclipped and gives `(1.0)` for `N = 1`
* [breaking] `fastmath.kernel/window` and `fastmath.kernel.window`: `N` must be an integer `>= 0` (`-1`, `3.7` and `nil` throw), `N = 0` gives `()` for every window (`dolph-chebyshev`, `legendre`, `saramaki`... threw), `N = 1` gives `(1.0)`; `:normalize?` accepts `true`, `false`, `:LInf`, `:L1`, `:L2`, `:N` or a finite non-zero number (any other value used to mean `:LInf`), `nil` is the default; parameters out of their domain throw `ex-info`; a custom window function must return `N` coefficients
* [breaking] `fastmath.random` `lrandom`/`irandom`: a span of `2^63` or more and an `irandom` bound above `2^31` returned a wrong range, `lrandom` had modulo bias (accepted draws keep their value); `grandom` with a mean computes `mean + std * g` (last bits); `rng` throws for an unknown name (`:jvm`, `nil`), `set-seed(!)` and `rng` for a seed that is not an integer, `set-seed` of a `synced-rng` stays synchronised
* [breaking] `fastmath.random/->seq` with a distribution and a sampling method used the shared `default-rng` (now the trailing `rng` or a fresh generator), `:stratified` was `:systematic`; `sequence-generator` and `jittered-sequence-generator` validate dimensions (`ex-info`, not `assert`) and `jitter`; jittered `:ball` points are wrapped into `[-1,1)` instead of folded to positive values
* [breaking] `fastmath.random` noise: `NaN` above the lattice limit (`2^30 / lacunarity^(octaves-1)`, was garbage), `ridgedmulti-noise` is normalised by its own weights (output used to leave `[0,1]` unless `gain = 1/lacunarity`), `noise`, `vnoise`, `simplex` have the fixed seed `1337`, the noise configuration is validated, `random-noise*` are seedable with `:rng`, `warp-noise` validates `depth`
* [breaking] `fastmath.random` time series: constant memory (the history grew with the output), all-zero coefficients drop `2 * cnt` like the others, `fi` of an integer order is the d-fold cumulative sum (was a wrong polynomial for `d >= 2`) and a negative integer order differences, `white-noise` takes a generator, inputs are validated
* [breaking] `fastmath.random` `logistic` variance, `gumbel` mean (Euler constant), `nakagami` cdf for `x <= 0`, `f` and `levy` density outside the support (Commons Math), `inverse-gaussian` for `lambda/mu > 100` (cdf overflowed, the sampler returned one value), `ccdf` and the upper tail, `cdf`/`pdf`/`lpdf` of `NaN` and `Inf` (hangs), `icdf` outside `[0,1]` throws
* [breaking] `fastmath.random` discrete distributions (also the Commons ones: `poisson`, `binomial`, `geometric`...): `pdf` is 0, `lpdf` is `-Inf` and `cdf` floors for a non-integer argument, `logarithmic` cdf/`icdf`/sampler for large `k`, `nbi`/`nbii` Poisson limit only for a negligible dispersion, `zero-inflated-poisson` `icdf` at ties, `t-noncentral` variance for `df <= 2`, `half-cauchy` id, parameters of `bb`, `nbi`, `nbii`, `exgaus`, `fishers`/`wallenius`
* [breaking] `fastmath.random/truncated`: wrong in the upper tail, hung for a tiny mass, wrong for a discrete base (pmf summed to 1.2); validates the interval, `icdf` by root finding, inverse-cdf sampling below the mass `1e-3`; `mixture`: `icdf` threw for one component and at symmetric medians, weights are validated, `set-seed!` seeds the components with different seeds (all components used to emit the same variates)
* [breaking] `fastmath.random` `dirichlet` (boundary density, simplex check, sampling for tiny `alpha`), `multinomial` (`0 * log 0`), `multi-normal` (validated covariance, `lpdf` in the far tail, default means), `enumerated-real` (unsorted data), finite-support families and int-typed constructor parameters throw `ex-info` instead of narrowing or failing late
* [breaking] `fastmath.stats/power-divergence-test` bootstrap interval used 10 trials instead of `n`; `fastmath.stats.bootstrap` used an unknown generator name (`:jvm`), failed for `:antithetic? true` without `:rng` and ignored `:rng` for a sampling method and for a `:model`
* [breaking] `fastmath.stats` classification functions compare a keyword, symbol or `false` given as the true value with the labels (it was called as a function, so `multiclass-measure` of keyword classes gave 0.0); use a function to look up a field of a map
* [breaking] `fastmath.stats.binary` measures take the counts as `tp fn fp tn` (was `tp fp fn tn`), the order of `fastmath.stats/confusion-matrix` and `binary-measures`
* [breaking] `fastmath.stats/binary-measures-all`, `binary-measures`: `:f1-score`, `:f-measure` and `:f-beta` are 0 (was `NaN`) when nothing is predicted as positive
* [breaking] `fastmath.stats/cohens-kappa`, `mcc` are right when a category is used in one sequence only (`mcc` could exceed 1)
* [breaking] `fastmath.stats` tests accept `:greater` and `:less` as `:sides`, an unknown name or `nil` selects the default of the test (was "less")
* [breaking] `fastmath.stats` ANOVA, Levene, Brown-Forsythe, Fligner-Killeen, normality, Jarque-Bera and chi-squared family tests return the default `:sides` as `:right` (was `:one-sided-greater`), as the other tests of one tail; the p-values are the same
* [breaking] `fastmath.stats/kurtosis-test` gives the same p-value for every moment `:type` (`:g2`, `:G2` rejected about 97% of normal samples)
* [breaking] `fastmath.stats/acf-ci` `:cis` was shifted by one lag; `:lags` can be a sequence
* [breaking] `fastmath.stats/power-divergence-test` family with zero cells (was `NaN` or negative) and with `:lambda` next to 0 and -1
* [breaking] `fastmath.stats/logmean` of tied values (was `NaN` for three values)
* [breaking] `fastmath.stats/box-cox-transformation` gives `NaN` for negative values without `:negative?` (was the value for `abs`)
* [breaking] `fastmath.stats/dissimilarity`, `similarity` and `chisq-test` against a distribution use the real edges of uneven `:bins`; `:hellinger`, `:matusita` of identical data are 0.0 (could be `NaN`)
* [breaking] `fastmath.stats` `covariance`, `correlation`, error measures and `similarity` throw for sequences of different lengths (the result was wrong)
* [breaking] `fastmath.stats/mape` with weights is the weighted mean of the percentage errors
* [breaking] `fastmath.stats` two-sample t and z tests return the observed difference as `:estimate` (`:mu` was subtracted); every test returns `:stat` and `:sides`
* `fastmath.stats/stats-map`, `hpdi-extent`, `adjacent-values`, `l-variation` no longer sort a `double` array argument in place
* `fastmath.stats/weighted-kappa` of two sequences, `multiclass-auc` with a score vector per instance, `binomial-test` `:ci-method :all`, `fastmath.stats.bootstrap/ci-bca` of constant data work as documented; `cramers-v` and related effect sizes no longer run a bootstrap
* `fastmath.ml.regression/glm` with the default `:cholesky` decomposition threw `NonSymmetricMatrixException` on ordinary binomial data; observations with a zero weight were counted in degrees of freedom, dispersion and information criteria of `lm` and `glm`; wrong null deviance for a binomial pair response with an offset; `lm` with the intercept only threw; binomial pair response with `:augmentation`; the clamps of the links are `.Machine$double.eps` as in R; `lm` and `glm` are invariant to the scale of weights and of terms (rank is checked on scaled columns; weights down to 1e-20 and terms of the size 1e12 used to fail), `:epsilon` of `glm` is only the stopping rule of IRLS (it was also the rank threshold, use `:tol`); `b-spline-transformer` hung for `nseg` 0; `apply`, `comp`, `pmap` on a model; printing, `dose` and `analysis` of a `:simple? true` GLM; `fastmath.vector/orthonormal-polynomials` (and `contrast/polynomial`) lost orthonormality for more than 25 points (error 0.4 for 60 points); binomial pairs with no trials; `lm` ignored the weighting of residuals for weights that are not a sequence (eg. a `double[]`); `:cv` of `glm` counted zero weight observations; the binomial AIC rounds half to even as R (values change at ties) and `:estimated-dispersion?` is a boolean
* `fastmath.ml.regression`: invalid options (`:alpha`, `:tol`, `:decomposition`, `:augmentation`, `:epsilon`, `:max-iters`, `:family`, `:link`, `:dispersion-estimator`, `:nbinomial-theta`, `:init-mu`), a response outside of the domain of the family, not finite response or terms, transformers and isotonic regression with invalid arguments throw `ex-info` with `:option`, `:value` and `:expected` (they gave NaN, hung or failed inside of the libraries); weights and offset of a wrong length, negative or non-finite weights, a rank deficient model and no residual degrees of freedom throw `ex-info` with the details; `fastmath.ml.regression.contrast` codings throw for fewer than two or duplicated levels; `mean-contrasts` labels for a vector of names
* `fastmath.ml.clustering`: `fuzzy-kmeans` hung for `:epsilon` <= 0; `kmeans++` silently ignored `:clusters` < 1, returned nothing for `:trials` 0 and never returned for more clusters than distinct points (throws `ex-info`); unknown `:distance` keywords and `:empty-cluster-strategy` values were not detected; `infer-dbscan-radius` was wrong for a keyword distance; invalid options and data (empty, ragged, not finite) throw `ex-info` with `:option`, `:value` and `:expected`; results are vectors
* `fastmath.solver/find-root`: `:relative-accuracy` and `:absolute-accuracy` were swapped, a function value below 1e-15 stopped the search at a non-root, `:secant`, `:muller2` and `:regula-falsi` returned a non-root or failed on ordinary functions; `quadratic` returned `nil` against its docstring, overflowed outside of 1e+-150 and returned `[NaN -0.0]` for `(1 0 0)`; `cubic` threw for `a = 0`, lost real roots near a multiple root and was only normwise accurate
### Changed

* `fastmath.curves`: `:superellipse` and `:superellipse-general` are Lamé curves (were copies of the superformula); `parametrization` draws only missing keys from `:rng` (a fresh generator when missing), `nil` means the default; an unknown curve throws `ex-info`; random shape parameters avoid degenerate values; `curve` and `parametrization` are functions (were multimethods)
* `fastmath.fields`: `field` and `parametrization` are functions over a registry (were multimethods, no `defmethod` extension); an unknown field throws `ex-info` (`parametrization` returned `{}`)
* `fastmath.easings/easings-list` contains `:linear` and no longer the combinators `:out`, `:in-out`, `:reflect`
* `fastmath.easings` `elastic-in`, `elastic-out`, `elastic-in-out` take `[amplitude period t]` and return the value (the 2-arity returned a function)
* `fastmath.distance/shoenberg-transform` renamed to `schoenberg-transform`
* implementation namespaces `fastmath.interpolation.*` (except `fastmath.interpolation.gp`) are `^:no-doc`; use `fastmath.interpolation`
* implementation namespaces `fastmath.calculus.*` (except `fastmath.calculus.autodiff`) and `fastmath.solver.*` are `^:no-doc`; use `fastmath.calculus` and `fastmath.solver`
* implementation namespaces `fastmath.kernel.rbf`, `.vector`, `.density`, `.window` are `^:no-doc`; use `fastmath.kernel`
* `fastmath.optimization.common` and `fastmath.stats.logmean` are `^:no-doc`
* `fastmath.stats` is implemented in internal (`^:no-doc`) namespaces `fastmath.stats.*` and `fastmath.stats.hypothesis.*`; its functions are the same
* [breaking] `fastmath.stats`: a `nil` option is a missing one and takes its default (except `:average` of the multiclass measures); tests and confidence intervals (also of `fastmath.stats.bootstrap`) throw `ex-info` for `alpha` which is not between 0 and 1
* [breaking] `fastmath.vector/heading` of any 2d vector (two element sequence, `double` array, `RealVector`) is the signed `atan2(y, x)` as for `Vec2` (was the unsigned angle from `[1 0]`); `relative-angle-between` follows
* `fastmath.transform/fft`, `ifft` and the `fastmath.signal` coefficient functions (`fft-energy`, `fft-magnitude`, `fft-amplitude`, `fft-power`, `spectrum :domain :frequency`) accept complex numbers in any form `fastmath.complex/ensure-complex` accepts (`[re im]` pairs, Commons Math `Complex`, `double` arrays), converted by the new `fastmath.transform/ensure-complex-vec-with-meta` (keeps the `fft` metadata); [breaking] `ensure-complex` / `ensure-quaternion` validate sequences (exactly 2 / 4 numbers) and arrays and throw for other values (`:reason` in ex-data), `ensure-quaternion` accepts Commons Math `Complex` and `Quaternion`
* `fastmath.complex` follows the C99 branch cuts and special values: `0^w` is `Infinity+NaN*i` for a negative real part of `w`, `log(0)` has the argument of the signed zeros, `atanh(+-1)` has a zero imaginary part, `asec`, `acsc`, `acot`, `asech`, `acsch`, `acoth` are the inverse functions of the reciprocal (`acot(z) = atan(1/z)`), at zero they take the limit along the real axis (`asec(0) = 0+Inf i`, `acsc(0) = pi/2-Inf i`, `asech(0)`, `acsch(0)` infinite); `fastmath.quaternion/slerp` interpolates on the shortest arc
* [breaking] `fastmath.ml.clustering/dbscan` without `:eps` (and `infer-dbscan-radius`) selects the radius at the knee of the sorted distances to the `:points`-th neighbour (throws when there is no knee), the previous method is `:eps-method :pairs`; `:rng` has to be a random number generator
* faster `fastmath.random/jittered-sequence-generator` for 5 and more dimensions (about 3x) and `fastmath.vector` `add`, `sub`, `emult`, `emx`, `emn`, `dot`, `interpolate`, `einterpolate` on persistent vectors (3-5x on 100 elements)
* [breaking] optimization refactor: `:bfgs` and `:bounded?` are removed, functions receive the point as one sequence by default (`:vector-arg?`, `:brent` receives a number), `:stats?` returns a map `{:point :value ...}` which depends on the method, default `:max-evals`/`:max-iters` is `10000`, the simplex size is set by `:length` (a fraction of bounds)
* [breaking] optimization: method `:gradient` is renamed to `:conjugate-gradient` and `fastmath.optimization.acm/non-linear-gradient` to `non-linear-conjugate-gradient` (the `:gradient` option, the gradient function, is unchanged)
* [breaking] optimization: unknown methods, goals, relations, rules, line searches, formulas and utility function types throw `ex-info`, `linear-optimization` accepts only the relations `<=`, `>=`, `=` (or `:leq`, `:geq`, `:eq`) and its limit is `:max-iters`
* [breaking] `fastmath.random/sequence-generator` and `jittered-sequence-generator` (so `vegas`, `scan-and-*`, `bayesian-optimization` and `->seq` with `:r2`/`:sobol`/`:halton`) no longer draw from the shared `default-rng`: without an `rng` they use a new `JDKRandomGenerator` for every call, so reproduce a result with `:rng`/the `rng` argument instead of `fastmath.random/set-seed!`
* `:rng` given to `scan-and-minimize`/`scan-and-maximize`/`scan-and-optimize` is no longer shared by the optimization runs: every run gets its own generator derived from it
* [breaking] `fastmath.core` `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `log1p`, `cbrt`, `log`, `ln`, `log10`, `sqrt` (and the functions built on them) are backed by `java.lang.Math` instead of Jafama `FastMath`, which was off by up to 8e5 ulps (`acos`), 1e5 (`tan`) and 1e3 (`sin`, `cos`) in some ranges; results differ by a few ulps for typical arguments, the old versions of `sin`, `cos`, `tan`, `atan2`, `log1p` are `fsin`, `fcos`, `ftan`, `fatan2`, `flog1p`; `expm1` now keeps `-0.0`
* [breaking] `fastmath.core` `asinh`, `acosh`, `atanh` have their own implementation (`PrimitiveMath`, accurate to about 2 ulps on every JDK) instead of Jafama's, which was off by up to 2.5e7 ulps (`acosh` close to 1), 33 (`asinh`) and 19 (`atanh`); `atanh` and `acosh` on `1..2` take 13-17 ns, about twice Jafama's time, and `java.lang.Math.asinh/acosh` (JDK 27) are 20-40x slower
* [breaking] `fastmath.core/remainder` is the IEEE remainder (`Math/IEEEremainder`): an exact tie goes to the even quotient (`(remainder 1.5 1.0)` is `-0.5`, was `0.5`)
* [breaking] `fastmath.transform` wavelets reimplemented as PyWavelets (`dwt`, `idwt`, `wpt`, `iwpt`): output is a vector of bands `[cA_n cD_n ... cD_1]`, default mode `:symmetric`, default level = maximum level, a `dwt` `:level` above it throws, 1-d only; JWave dependency removed, JWave keywords are aliases of the PyWavelets names (`:legendre-2`, `:legendre-3` throw)
* [breaking] `fastmath.transform` removed: `:dft`, `:decomposed-*`, `compress`, `compress-peaks-average`, `denoise` aliases, `transformer` keys `:fast`, `:packet`, `:standard`, `:orthogonal`, `:pad?`, `:scale?` (high-level functions use `:norm`); `fastmath.transform.wavelets` removed old engine functions (`dwt-forward-1d`, `dwt-reverse-1d`, `wpt-forward-1d`, `wpt-reverse-1d`, `wavelet-reify`, `decompose-dwt`, `decompose-wpt`) and `qmf` 2-arity
* [breaking] `fastmath.transform/ifft` needs `:kind` (from `fft` metadata `:fastmath.transform/fft`) and `:n` for one-sided spectra, `:complex` returns complex values by default
* [breaking] `fastmath.signal` oscillators removed (`oscillator`, `oscillators`, `oscillators-sum`, `oscillator-gain`, `oscillator->signal`, `signal->oscillator`), use `waveform`, `add-waveforms`, `gain-waveform`, `sample-waveform`; `fastmath.signal.waveform/polyblep-hyptri2` and `fastmath.signal.denoise/sure` 2-arity removed
* [breaking] these functions return vectors instead of arrays or lazy sequences: `fastmath.signal` `convolve`, `fft-convolve`, `correlate`, `filter-signal`, `savgol-filter`, `resample`, `sample-waveform`, `amplitude-envelope`, `instantaneous-phase` and spectra, `fastmath.signal.denoise/denoise`, `fastmath.signal.fir` `firwin`, `gammatone`, `fastmath.signal.iir` `response`, `sos-coeffs` (`fastmath.signal.pad` and `apply-effects-raw` keep `double-array`); unknown options and invalid arguments throw `ex-info`
* [breaking] `fastmath.signal.iir/sos-coeffs` rows are normalized to `a0 = 1` (as scipy); `fastmath.signal` `stft` default window has `min(N, 256)` samples, a one-sided spectrum without `fft` metadata needs `:n` or `:nyquist?`, `:db?` is not floored at -100 dB
* [breaking] `fastmath.signal.biquad` bandwidth uses the digital cookbook formula; `fastmath.signal.iir` Chebyshev type II default ripple 40 dB; `fastmath.signal.fir/gammatone` defaults in Hz (`:cutoff 1000 :fs 16000`)
* [breaking] `fastmath.signal.waveform/polyblep` macro takes `(wave param doc fun)`; `polyblep-hyptri` is multiplied by the PolyBLEP gain (fades out for the phase step `f / fs` from 0.2, silent from 0.25)
* [breaking] `fastmath.calculus`: the Gauss-Kronrod and cubature results change (kernels, windows and sampled distributions use them); `:fail?` is in every result and `:evaluations` counts the calls exactly; limits are never exceeded; reversed bounds negate the result (also infinite bounds and several dimensions); the Commons integrators stop at `:max-evals` 10M; `NaN` bounds throw (also in `cubature` and `vegas`); a `nil` option is a missing option; `vegas` stops when `sd <= max(rel*|I|, abs)`, validates options with `ex-info` and rejects a NaN or infinite integrand; `gradient`, `hessian` return vectors (not lazy sequences); the default derivative step depends on `:acc` and `|x|`
* [breaking] `fastmath.interpolation` `akima` (standard end slopes, equal to scipy), `loess` (true nearest neighbours and median, equal to statsmodels), `b-spline` (interpolating spline equal to `make_interp_spline`; the control polygon, `:clamped?` and `:hp1` are removed), `bicubic` (one-sided boundary derivatives, extrapolates instead of throwing), `polynomial` (barycentric form) and `microsphere-projection` (deterministic in 2-D) are reimplemented: values change
* [breaking] `fastmath.interpolation` constructors validate the data (equal lengths, minimal number of points, finite and where needed strictly increasing `xs`) and throw `ex-info` instead of returning wrong values; `barycentric` accepts unsorted `xs`; `extrapolation` throws for an unknown method, a missing side and `start >= end`, `NaN` gives `NaN`
* [breaking] `fastmath.kernel/kernel` and `rbf` throw `ex-info` for a non-map second argument and for a conflict with a preset; variogram models, `empirical`, `fit` and `fit-params` validate their input and throw `ex-info`; `->bessel` has the default order 1.0; the `matern` vector kernel needs an odd order; `kernel.rbf` `wendland` degree is `floor(s/2) + k + 1`, `poisson` is normalised, `geometric` `n = 2` is normalised
* `fastmath.random` discrete distributions and `fastmath.stats/wquantile` skip zero probabilities and weights (they used to fail with duplicated nodes)
* [breaking] `fastmath.solver/find-root`: the tolerance is `absolute + relative * |root|` with the defaults 1e-300 and four times the machine epsilon (was 1e-6 absolute), `:max-iters` is the limit of function evaluations (default 1200), an unknown `:solver` and invalid options throw `ex-info`, reversed bounds are swapped, failures are `ex-info` with the data `:status` (`:no-bracket`, `:max-evals`, `:nan`, `:diverged`, `:invalid-result`), the option `:info?` returns `{:root :evaluations :status}`; `:initial-value` is used by `:brent`, `:muller`, `:newton` and `:halley`
* [breaking] `fastmath.solver/quadratic` and `cubic` return the real roots in ascending order padded with `NaN` (no `nil`, no exception), `cubic` is accurate for roots of very different sizes
* Removed `use-primitive-operators` from the implementation namespaces; `fastmath.core` still provides it.
* [breaking] `fastmath.stats` `minimum` and `maximum` of empty input are `NaN` (an exception, or an infinity for an array)

## [3.0.0 alpha9]

### Added

* Logarithmic mean (`fastmath.stats/logmean`) and divided differences (`fastmath.calculcus/divided`)
* `stirling-factorial` - factorial approximation
* refactored distributions to allow standalone functions
* added `generalized-*` distributions.
* full test suite for distributions
* `eigenvectors` various scaling

### Fixed

* [breaking] naming in regression, `:laverage` -> `:leverage`
* Clojure 1.13 bug with destructuring
* All distributions are accessible as regular function (additionally to a `distribution` multimethod).
* `normal-inverse-gaussian` implements CDF/iCDF and sampling.
* `eigenvectors` - improper (encoded complex) raw values normalizaton
* `fastmath.ml.regression/predict` (`lm`/`glm` with `stderr?`) put the intercept in the wrong position of the coefficient vector used for the standard error/confidence-interval quadratic form, silently corrupting `:stderr`/`:confidence-interval` (`:fit` was unaffected) whenever the model had an intercept
* `fastmath.matrix/qr-decomposition`, `rrqr-decomposition` and `sv-decomposition` rejected any non-square matrix, even though all three are documented least-squares solvers meant for rectangular input (e.g. `fastmath.ml.regression/polynomial-transformer`'s Vandermonde matrix); `cholesky-decomposition`/`lu-decomposition`/`eigen-decomposition` still correctly reject non-square input, now via the underlying Apache Commons Math constructors' own check

### Changed

* Removed `reciprocal-sqrt` distiribution, use `power` instead.
* `eigenvectors` are now complex by default (`:raw` normalization - to get previous behaviour)

## [3.0.0 alpha8]

Unreleased due to problems with Clojars.

## [3.0.0 alpha7]

### Added

* Variograms
    - added parametrized semivariograms (like: `->matern`) as regular functions version (like: `matern`)
	- more estimation methods (loss)
	- more weighting methods
	- distance parameter for emipirical variogram
* interpolating functions added to `fastmath.interpolation` (only multimethod was available)
* `vec->vector` to convert any sequence or a number to a Clojure vector

### Fixed

* regression prediction failed on a number input
* variogram fitting for range was failing when `h` were less then `1`

### Changed

* [breaking] variogram `fit-params` returns a map with more info about fitting (like `:loss` or `:weights`)

## [3.0.0 alpha6]

### Added

* all binary measures/metrics are implemented also as functions in `fastmath.stats.binary`
* multclass AUC accepts separate scores for each class
* interpolations as functions

### Fixed

* [breaking] renamed multilabel to multiclass
* `:micro` averaging

## [3.0.0 alpha5]

### Added

* Chebyshev T and U polynomials are defined outside [-1,1] range
* Ratio based polynomials made public
* Clojure native wavelet transformation implementation (due to some issues with JWave)
* FFT window (tapering) kernels
* FIR and IIR filters
* various signal paddings
* `bit-count`
* `fft`/`ifft` functions
* `periodogram`, `spectrum`, `stft`
* Elliptic K, E, Pi, Rf, Rd, Rj, Rg, Rc
* Jacobi am, sn, cn, dn, sc, sd, cs, cd, ds, dc, ns, nc, nd
* AUC,ROC/PRECREC/DET curves, thresholded binary measures, multilabel measures

### Fixed

* decomposition of matrix was empty for matrices with rows/cols > 5
* `fastmath.vector/edelta-eq` didn't check if input had the same size
* regression:
   * transformer function didn't accept non-numerical input (in offset extraction in prediction)
   * names didn't accept any sequence of names.

## [3.0.0 alpha4]

### Added

* Polynomials can be build from points which are fitted.
* compensated summation algorithm for `sum`
* `matrix` demean/standardize cols/rows
* `hypergeometric-pFq-complex`, `gamma-complex` - complex versions of functions
* `hypergeometric-pFq` - added weniger acceleration branch
* `tricomis-U-complex`
* `ks-test-two-samples` - exact method added
* `box-cox-tranformation` - generalized power transformation
* `box-cox-infer-lambda` and `yeo-johnson-infer-lambda` - for lambda estimation
* `wmode` and `wmodes` - weighted mode(s)
* `expectile` statistic
* `l-moment` and `l-variation` - L-moment and TL-moment
* `pooled-mad`
* `cohens-u1-normal`, `cohens-u2-normal`, `cohens-u3-normal` - original (parametric) version of Cohen's U statistics
* `cohens-u1` - based on Cohen's formula and `cohens-u2` value.
* `cir`, `pava` - isotonic regression + related interpolators.
* `ks-test-two-samples` - added jittering the data, ties solving and sides calculation for `:exact` method
* `bernstein` polynomial
* `owens-t` special function
* `softmax` and `logsoftmax` accept `t` (temperature) parameter.
* ARFIMA time series generator
* `pow` for vectors
* `tpow` - truncated power
* ridge regression is possible via data augmentation (`augmentation` and `augmentation-param` parameters for `lm`/`glm`)

### Fixed

* `demean` for matrices should work on ACM matrices properly (thanks to @daslu)
* `ks-test-two-samples` - wrong calculation of KS statistic, also fixed :exact method to accept bigger datasets (thanks to `mars0i`)
* `cohens-u2` - bad optimization method used
* OOM when called `hat-matrix` on relatively low number (10k) of entries.
* `:bowley` skewness to be equal `:yule` (default, `u=0.25`)
* `softmax` and `logsoftmax` fixed shift for numerical stability
* bootstrap `:gaussian` smoothing builds a distribution-like model
* quaternion operations bug for 0 imaginary part (should promote complex imaginary part)
* shift and scale matrices use opposite ops

### Deprecated

* `power-transformation` and `modified-power-transformation` are replaced by `box-cox-transformation`

### Changed

* [breaking] `yeo-johnson-transformation` accepts a map as last argument (was `alpha`)
* `ks-test-two-samples` - `:distinct?` now is set to `:ties`
* [breaking] `diagonal` for matrix changed behaviour (vector argument always creates RealMatrix)
* [breaking] `outer` returns either fixed size matrices or RealMatrix (double[][] path removed)
* VectorProto is applied on all `Seqable` (not breaking)

## [3.0.0 alpha3]

### Added

* Vectors implement full IPersistantVector interface (to allow `conj`)
* `:sprague` interpolator
* `:extrapolation` - extension to default extrapolating (zero, value, boundary values, exception)
* LM and GLM printing rounds numbers in tables and reorder columns
* `spow` symmetric power (keeping sign of the argument)
* `vec2`, `vec3` and `vec4` single arity destructures input
* `henkel-1`, `henkel-2` with spherical versions

## [3.0.0 alpha2]

First release without SMILE dependency.
Also a lot of refactoring [breaking] was done.

### Added

* kringing interpolation is enhanced to work with various variograms
* semi-variograms for kringing
* rbf interpolation accepts polynomial term
* barycentric interpolation
* `:frequencies` and `:bins-maps` data in histogram result
* JTransform fft,dct,dst,dht transformations
* Data transformations (Power/Box-Cox/Yeo-Johnson)
* all *mean functions accept optional weights
* `skewness-test`, `kurtosis-test`, `normality-test`
* `durbin-watson` stat
* shifting and scaling matrix columns/rows
* `lm` and `glm`  in `fastmath.ml.regression` with full analysis
* `fastmath.ml.clustering` - (fuzzy) kmeans++ and dbscan clustering algorithms
* `dissimilarity` and `similarity` can accept data for histograms
* `bessel-j0`, `bessel-j1`, `bessel-j`, `bessel-i0`, `bessel-i1`, `bessel-i`, `bessel-y0`, `bessel-y1`, `bessel-y`, `bessel-k0`, `bessel-k1`, `bessel-k` add to `fastmath.special`
* `ince-C` and `ince-S` (with radial versions) polynomials

### Changed

Removed all functions based on SMILE library, most of them are replaced/rewritten.

* [breaking] `fastmath.clustering` namespace is moved to the separate [fastmath-clustering](https://github.com/generateme/fastmath-clustering) library.
* [breaking] `fastmath.gp` moved to the `fastmath.interpolation.gp`
* [breaking] `fastmath.kernel` is rewritten with changed API for `rbf` and `kernel`
* [breaking] `fastmath.interpolation` is rewritten with changed API, part of the methods are implemented directly in Clojure, names are unified
* [breaking] `fastmath.distance` rewritten
* `integrate-pdf` rewritten to use `:gauss-kronrod` integration (safer and faster)
* `fastmath.core` functionality based on functions with inline code not macros
* [breaking] polynomial funcitons moved to `fastmath.polynomials`
* [breaking] special funcitons (gamma, beta, erf, kummers, bessel, Si/Ci etc) moved to `fastmath.special`

### Fixed

* `binary-measures` accepts numerical sequence where `1` is treated as `true` and other values as `false` (#33)

## [2.4.0]

### Added

* Power divergence tests can work on histograms / distribution
* `dissimilarity` and `similarity` distance function of PDF (stats)

### Changed

* `SMILE` downgraded to 2.6.0 due to licence issue (3.0.2 is GPL, 2.6.0 is LGPL)
* [breaking] `correlation-matrix` can use only correlation methods (`:pearson`, `:kendall` and `:spearman`)
* some SMILE based methods are rewritten to Java or Clojure

### Deprecated

* `kullback-leibler-divergence` and `jensen-shannon-divergence`, use `dissimilarity` function instead.

### Fixed

* stats distances type inconsistency on some cases

## [2.3.0]

### Added

* Apache Commons Math `RealMatrix` and double[][] matrix interfaces
* `vec->array` converts any vector to double array
* Rotation matrix, quaternions, vectors consistency

### Changed

* `SMILE` deps updated

## [2.2.2-SNAPSHOT]

### Added

* `mat->float-array2d`, `mat->array`, `mat->float-array` - row-wise matrix representations as arrays
* `debug?` option for `:lbfgsb` optimizer
* `rint` accepts scale argument (same as `floor` and `ceil`)
* `roll-a-dice` to simulate dice rolling
* `double-exponent`, `double-significand` and `ulp` functions
* `fastmath.solver/quadratic` solver of quadratic equation ax^2+bx+c=0
* `fastmath.quaternion` namespace
* Cholesky decomposition for fixed size matrices
* Eigenvectors and eigenvalues for matrices
* `negative-zero?` tests for `-0.0` value
* `linear-optimizer` - linear optimization
* `mat`, `rows->mat` and `cols->mat` - additional matrix creators
* `norm` - various matrix norms (0, 1, Inf, max, generalized L_pq, Shatten p-norm, Frobenius)
* `condition` - condition number of the matrix
* `smooth-maximum` - boltzmann operator, lse, smu, p-norm, mellowmax
* `fastmath.calculus` - integration (VEGAS+ MC, h-adaptive Cubature and Gauss-Kronrod, ACM wrappers) and differentiations: derivative, gradient and hessian + Richardson extrapolation

### Changed

* `fastmath.complex` reimplemented

### Fixed

* `matrix` object name in printing, indentation
* speed of element matrix accessing is improved
* eastwood boxed math and reflection warnings (removed problematic macros, shadowing global vars, etc.)
* ensuring working with Clojure 1.10.3
* problem with field methods propagation in uberjar [#25](https://github.com/generateme/fastmath/pull/25), thanks @pfeodrippe

## [2.2.1]

### Added

* `:lbfgsb` java implementation of L-BFGS-B optimization algorithm, use it instead of `:bfgs` (buggy SMILE implementation)

## [2.2.0]

`2.1.9-SNAPSHOT` renamed to be `2.2.0` - see changes below

## [2.1.9-SNAPSHOT]

### Added

* `fma` - fused multiply and add `(+ (* x y) z)` (for java 9+)
* `fastmath.efloat` - floating point operations with error bounds
* `project` - vector projection
* Apache Commons Math `ArrayRealVector` extended with `VectorProto`
* `fastmath.matrix` - matrix 2x2, 3x3 and 4x4 basic operations (unrolled)
* fields refactored
* `binomial-ci` - confidence interval methods for binomial distribution
* new distributions (based on R package `gamlss.dist`):
    - `:zaga` - zero adjusted gamma distribution
	- `:nbi` - negative binomial type I
	- `:zinbi` - zero inflated negative binomial type I
	- `:zanbi` - zero altered negative binomial type I
	- `:zip` - poisson zero inflated
	- `:zip2` - zero inflated poisson 2
	- `:exgaus` - ex-Gaussian, exponentially modified gaussian
	- `:zabi` - zero adjusted binomial
	- `:zibi` - binomial zero inflated
	- `:bb` - beta binomial
	- `:zabb` - zero adjusted beta binomial
	- `:zibb` - zero inflated beta binomial
* other distributions
    - `:kolmogorov` - Kolmogorov distribution
	- `:half-normal` - half-normal distribution
	- `:truncated` and `:mixture` distributions
	- `:multinomial` distribution
* `hpdi-extent` and `pi-extent` - new extents based on HPDI and PI from `rethinking` R package
* `distribution-parameters` accept a keyword additionally
* `fastmath.solver/find-root` - root solver for univariate functions
* `delta-eq` and `delta=` for checking eqality with given accuracy.
* `coefficient-matrix` and `correlation-matrix`
* grid functions accept separate coordinates
* many additional `log-exp` functions
* weighted mean (`wmean`), median (`wmedian`) and quantiles (`wquantile`,`wquantiles`)
* Vec2/3/4 implement IReduce and IReduceInit
* historical trigonometric functions (versine with variants, chord, exsec/excsc) with their inverses
* Clerk notebook for: fastmath.core
* Added PDF to `:cramer-von-misses` distribution (based on finite difference)
* `integrate-pdf` converted from private to public
* `contingency-2x2-measures` - selection of 2x2 contingency measures
* clj-kondo hooks
* `fastmath.stats.bootstrap` introduced as the replacement of `fastmath.stats/bootstrap` function (now deprecated)

#### Tests

* `p-value` - helper for calculating p-value
* `contingency-table` - calculate frequencies
* `binomial-test`
* `t-test-one-sample`, `t-test-two-samples` (more information returned)
* `z-test-one-sample`, `z-test-two-samples`
* `f-test`
* `power-divergence-test` + special cases
    - `chisq-test`
	- `multinomial-likelihood-ratio-test`
	- `minimum-discrimination-information-test`
	- `neyman-modified-chisq-test`
	- `freeman-tukey-test`
	- `cressie-read-test`
* distribution tests
    - `ad-test-one-sample` - Anderson Darling test
	- `ks-test-one-sample`, `ks-test-two-samples` - Kolmogorov Smirnov test
* ANOVA tests
	- `one-way-anova-test`
	- `levene-test`
	- `brown-forsythe-test`
	- `fligner-killeen-test`
* `kruskal-test` - Kruskal-Wallis rank sum test

### Changed

* `(set! *warn-on-reflection* true)` removed ([motivation](https://github.com/clojure-emacs/refactor-nrepl/issues/347))
* names changed: `ttest-` -> `t-test-`
* RidgedMulti.java refactored
* effect size functions revisited

### Fixed

* a nasty bug with primitive macro generation, how could I missed that?
* `:histogram` issues with low number of samples
* `fast-max` and `fast-min` had wrong inline operation
* wrong primitive hinting and protocol extensions
* `set-seed` calls protocol for PRNGs
* `integrate-pdf` accuracy increased
* `nrd` fixed when bandwidth was 0
* kde estimator revisited

## [2.1.8]

### Added

* `use-primitive-operators` accepts optional set of symbols which shouldn't be imported

### Fixed

* `abs` redefinition in `vector` was not properly implemented (problem was visible when `vector` was precompiled with javac for Clojure2d)

## [2.1.7 - do not use]

### Added

* `ball-random` - unit ball random vector
* `sequence-generator` `:ball` added - unit ball random sampling
* some more fields
* `ceil` and `floor` can snap to the nearest multiply of scale parameter (optional)

### Fixed

* Vec3 rotation
* [breaking] ensure proper behaviour for Clojure interfaces for fastmath.vector custom types (see: https://github.com/nextjournal/clerk/issues/64)
* `next-double` and `prev-double` to properly cross 0.0
* Clojure 1.11.0 fixes (`abs`)

## [2.1.6]

### Added

* `jinc` - besselj1(x)/x
* `muladd` macro
* `evalpoly` and `mevalpoly` - evaluate polynomial (from Julia)
* `makepoly` create polynomial function
* `Si` and `Ci` - https://dlmf.nist.gov/6.2#ii
* much more types of `skewness` and `kurtosis`
* much more effect size functions: `r2-determination`, `eta-sq`, `omega-sq`, `epsilon-sq`, `cohens-f2`, `cohens-q`, `cramers-v`, `cohens-w`, `tschuprows-t`
* `trim` and `winsor` data based on quantiles
* distances:
  - `dist-ang` - angular distance
  - `sim-cos` - cosine similarity
  - `angular` - refers to angular distance
* `->seq` in `fastmath.random` can accept sampling scheme (`:uniform`, `:stratified` and `:systematic`)
* new vector functions: `softmax`, `logsoftmax`, `logsumexp`, `logmeanexp`, `shift` (adds a value to all elements), `average` (mean / weighted average)

### Fixed

* `moment` didn't work properly for certain cases
* `effect-size` methods fixed
* [breaking] fixes around cosine distance and similarity

### Changed

* `fastmath.distance/cosine` - refers to cosine similarity now
* changes around data based distributions:
  - `continuous-distribution` is the same as `kde`
  - `integer-discrete-distribution` and `real-discrete-distribution` are sorted version of `enumerated-int` and `enumerated-real`

### Removed

* [breaking] `fastmath.vector/dist-cos` - wrong implementation

## [2.1.5]

### Fixed

* grid: `rhombus` is now a real rhombus, `triangle` is equilateral now (cont. #8)

## [2.1.4]

### Fixed

* `cell->mid` for `:triangle` grid returned wrong mid point for `down` triangles (#8)

### Changed

* [breaking] `:triangle` grid anchor is 3d now, last coordinate indicates triangle position (up/down)

## [2.1.3]

### Fixed

* better histogram split

## [2.1.2]

### Added

* bias corrected and accelerated percentile method for boostrap ([PR7](https://github.com/generateme/fastmath/pull/7))

## [2.1.1]

### Added

* bias corrected percentile method for boostrap ([PR6](https://github.com/generateme/fastmath/pull/6))

## [2.1.0]

### Added

* `l-bfgs-b` optimizer as `:bfgs`

### Changed

* SMILE version bump to 2.6.0
* `fastmath.gp` relies now on SMILE backend (openblas/mkl)

## [2.0.5]

### Added

* `set-seed!` accept `:smile` RNG which calls `smile.math.MathEx/setSeed` function. Also, without RNG function will set seed to both: Smile and `default-rng`.

## [2.0.4]

### Added

* `:kde` distribution - create distribution based on kernel density estimation

## [2.0.3]

### Changed

* SMILE version bumped to 2.5.0
* netlib replaced by mkl (smile)

## [2.0.2]

### Added

* `moving-average-filter` - moving average smoothing
* `kernel-smoothing-filter` - signal smoothing filter using kernel methods

## [2.0.1]

### Added

* `savgol-filter` - Savitzky-Golay smoothing filter

## [2.0.0-alpha1]

Breaking change: due to significant change of SMILE API I decided to remove three ML namespaces: classification and regression. They probably be back as a separated bindings or incorporeted into SMILE directly.

### Added

* `lloyd` k-means variants
* `spectral` clustering
* `gp` namespace (GaussianProcesses) - moved from regression namespace

### Removed

* `neural-gas` clustering

### Changed

* [breaking] removed namespaces: classification and regression
* `:outliers?` key is removed from regrouped data for clusters, now `:outliers` key is created when outliers are present

## [1.5.3]

### Added

* `round-even` - even (or IEEE/IEC) rounding
* `cut` - cut range into even intervals
* `slice-range` - cut range into even steps
* `:dense` rank ties method

### Changed

* R2 sequence is able to generate up to dimensions=15
* [breaking] `rank` and `order` chagned to be zero based.
* Licence changed to MIT

### Fixed

* `co-intervals` works the same as in R now
* `group-by-intervals` checks all intervals instead the first one

## [1.5.2]

### Fixed

* `moment` when center is nil should use mean

## [1.5.1]

### Added

* `moment` function

### Removed

* `second-moment` (invalid implementation)

## [1.5.0]

### Changed

* removed slf4j deps

## [1.5.0-alpha4]

### Changed

* some defaults for scan optimization

## [1.5.0-alpha3]

### Added

* B-Spline and polynomial interpolation
* `cb` as cube of the number

## [1.5.0-alpha2]

### Added

* `mnorm` - macro version of `norm`

### Changed

* protocol's wrapping functions shouldn't have primitive math hints (to avoid too many primitive->boxed conversions)

## [1.5.0-alpha1]

Cleaned documentation with more usage examples.

### Added

* `demean` function
* `seq->vec2`, `seq->vec3` and `seq->vec4`
* `warp-noise`
* fastmath.signal - audio signal processing with effects + oscillators

### Changed

* [possibly breaking] all protocols put in separate namespace, wrapping functions introduced (with type hints where possible)
* binary measure parameters

### Fixed

* acf calculation
* MAD SMILE bindings replaced (SMILE mutates an array)

### Removed

* `TOLERANCE` constant in `fastmath.vector`

## [1.4.0 SNAPSHOT]

### Added

* `optimization` package with various optimization methods
* BayesianOptimization
* NegativeBinomial distribution
* bunch of SSJ based distributions
* bootstrap datasets
* t-test

### Changed

* [breaking] `classification` and `regression` refactored
* [breaking] `kernel-density` moved to `kernel` namespace

### Fixed

* m/seq->double-array didn't recognize array type properly

## [1.3.0 SNAPSHOT]

### Added

* `make-vector` returns vector for given number of dimensions and optional sequence.
* vectors implements now `IPersistentVector` to work with `vector?`
* core.matrix protocols for vectors
* math functions can operate on vectors now (like [[sin]] etc.)
* new functions for vectors `clamp`, `zero-count`, `nonzero-count`, `as-vec`
* classification bindings for SMILE, ~~XGBoost~~ and LIBLINEAR
* `expm1` function
* monotone interpolation
* various extent stats funcions
* `haversine` and `haversine-dist` (distance)
* predicates `nan?`, `inf?`, `valid-double?`, `invalid-double?`, `between?`
* calculate intervals for set of values `co-intervals` (same as R's function). Also `group-by-intervals`.
* various kernel-density methods and `kernel-density-ci` for kernel density with confidence interval
* various effect size functions
* binary measures like fn, tp, etc... (around 30 statistics)
* multivariate normal distribution added
* gaussian processes reimplemented
* kernels consolidated in one namespace

### Changed

* use `fmap` instead of `applyf` (now deprecated)
* outliers are samples which are outside inner fence instead of outer fence
* Vectors are associative now
* [breaking] `kernel-density` is now multimethod
* [breaking] `histogram` `:bins` contain starting point and sample counts only

### Removed

* rbf-obj converter
* rbf and mercer namespaces (use fastmath.kernel instead)

## [1.2.0]

### Added

* Various grid operations
* hashCode for vectors

### Changed

* Breaking: sequence generator creatators return lazy sequence now (instead of function returning sequence)

## [1.1.4]

### Added

* `lcm` - least common multiplier
* Vec types implement `Reversible` `Indexed` `ILookup`
* negative values for some constants (`PI`, `E` etc.)

### Fixed

* `GAMMA` constant name clash

### Changed

* `stats-map` returns list of outliers rather than number of outliers

### Removed

* `:bessel` vector field removed (hard to limit input range)

## [1.1.3]

### Added

* `sample` can now return pairs of `[x,(f x)]`.

## [1.1.2]

### Added

* estimators for number of bins in histogram
* kernel-density function

## [1.1.1]

### Changed

* histogram data enhanced

## [1.1.0]

### Added

* `fastmath.clustering` namespace

### Changed

* removed `k-means` from `fastmath.stats`

## [1.0.3]

### Fixed

* `norm` when domain is a point, returns range start when value is less or equal domain, range end otherwise
* small fix in one field

## [1.0.2]

### Added

* curl for 2d vector fields

## [1.0.1]

### Added

* :default (:jdk) rng is added

### Fixed

* MersenneTwister is not synchronized, default RNG is :jdk now

## [1.0.0]

### Added

* easings namespace
* `sample` function
* extent stat ([min,max] pair)
* histgram
* vector field functions moved from clojure2d, api changed

### Changed

* interpolator have shorter names now (without `-interpolator` suffix)
* rbf functions are moved to separate namespace
* changed parameters order in interpolators (xs and ys are last)
* next-float-up -> next-double
* next-float-down -> prev-double

## [0.1.1]

### Added

* BesselJ
* all Gamma function variants (regularized, etc)
* regularized Beta
* log1p
* `estimation-strategy` can be passed to any function calculating quantiles/percentiles
* ->seq can accept number of samples now
* low-exp, high-exp to find lower/greater exponent for given base and number

### Changed

* `stats-map` doesn't contain select keys option anymore

## [0.1.0]

Initial version created from `Clojure2d` library.
