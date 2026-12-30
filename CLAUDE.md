# CLAUDE.md — fastmath

## General info

Fastmath is a general math library.
Mathematics, statistics, machine learning, numerical methods/computing.

### Namespaces

| Namespace  | Alias | Content |
|:-----------|:--|:--|
| `fastmath.core` | m | basic math (arithmetic, trigonometric/hyperbolic, log/power), bitwise, floating point ops, combinatorics, lerp, gcm/lcm |
| `fastmath.vector` | v | 2,3,4d and general vectors, vector ops, rotations, distances, elementwise ops |
| `fastmath.matrix` | mat | 2,3,4d and general matrices, matrix ops, rotations, metrics, decompositions, elemenentwise ops |
| `fastmath.random` | r | RNGs, random and low-discrepancy sequences, noise, probabilistic distributions |
| `fastmath.fitdistr` | fitdistr | distribution fitting: mle, minimum distance (ks, cvm, ad), mps, quantile, moment and L-moment matching, closed form or numeric, information criteria, standard errors, goodness-of-fit, bootstrap, qq/pp, model comparison; driven by `fastmath.random/fit-spec` |
| `fastmath.stats` | stats | descriptive statistics, quantiles, extents, data transformations, correlation, similarity, contingency tables, classification metrics (`fastmath.stats.binary`), effect size (with confidence intervals), statistical tests (t, z, F, ANOVA and Welch, variance, normality incl. Shapiro-Wilk, chi-squared family, binomial, Fisher exact, McNemar, rank: Mann-Whitney, Wilcoxon, Kruskal, Friedman, correlation, KS/CvM/AD, permutation), Tukey HSD, p-value adjustment, power analysis, acf/pacf, histograms; the namespace is the API, internals (`^:no-doc`, re-exported by `fastmath.facade/export`): `.descriptive`, `.correlation`, `.error-measures`, `.similarity`, `.contingency`, `.classification`, `.effect-size`, `.autocorrelation`, `.power-transformation`, `.hypothesis.*` (one per family of tests), `.ranks`, `.noncentral`, `.shapiro-wilk` (null distributions and numerics) |
| `fastmath.stats.bootstrap` | boot | bootstrap data with confidence intervals |
| `fastmath.complex` | cplx | complex number ops |
| `fastmath.quaternion` | quat | quaternion ops |
| `fastmath.special` | spec | special functions: bessel, elliptic, jacobi, gamma, beta, erf, airy, zeta, integrals (Si, Ci, li/Li, Ei, Ein, En), hypergeometric, lambert, minkowski, harmonic, owen's t |
| `fastmath.calculus` | calc | integration: vegas/vegas+, h-cubature, quadrature, romberg/trapezoid/simson/midpoint; finite differences derivatives |
| `fastmath.calculus.autodiff` | ad | forward-mode automatic differentiation: tagged dual numbers (nesting without perturbation confusion), arithmetic, elementary functions (trigonometric, hyperbolic, reciprocal and inverses, pi-scaled, sinc, exp/log variants, pow, sqrt, cbrt, hypot), log-exp family (xlogy, log1pexp, logsumexp, sigmoid, logit, exprel, ...), smooth-max (5 families), piecewise (abs, min, max, signum, floor, ceil, trunc, round, rint, frac, mod, rem, copy-sign; kinks as ForwardDiff, NaN at jumps), powers and convenience (spow, fma, lerp, smoothstep, norm, sum, prod), gamma/beta family (incl. incomplete and regularized, derivative in x only), erf family and inverses, Lambert W (both branches), exponential/logarithmic/trigonometric integrals (E0, E1, En, Ei, Ein, Si, si, Ci, Cin, li, Li), Bessel J/Y/I/K (real order, 0, 1, half odd K, scaled), spherical Bessel (j, y, i1, i2, k; real order, 0-2), Airy (Ai, Ai', Bi, Bi'), Jacobi elliptic (12, am, 12 inverses) and incomplete elliptic integrals (F, E, D, PI in phi); orders and the elliptic parameter without derivative, first-order user rules (`rule`), numeric comparisons (`==`, `<`, ...), `derivative` (any order, scalar or vector valued), `gradient`, `jacobian`, `hessian` (chunked passes), `jvp`, `hvp`; the facade is the API, internals (`^:no-doc`): `.dual` (type, tags, partials arrays), `.ops` (instance?-dispatched arithmetic and its rules), `.rules` (`dispatch`, `chain` macro for n args, `chain-seq` for sequences: chain rule, NaN guard, args without derivative; user rules), `.elementary`, `.logexp`, `.piecewise`, `.arithmetic`, `.special`, `.expint`, `.bessel`, `.elliptic` (functions and rules), `.derivatives` (seeding, extraction, passes, products) |
| `fastmath.curves` | c | parametric plane curves: astroid, Lissajous, trochoids, spirals, rose, superellipse, superformula; add, mult |
| `fastmath.distance` | dist | distance, metric functions |
| `fastmath.easings` | ease | easing functions |
| `fastmath.efloat` | efloat | floating point ops with error tracking |
| `fastmath.fields` | f | 2d vector fields (fractal flame variations), derivatives, divergence, curl, combinations, seeded parametrization; builders in `fastmath.fields.a`–`z` (`^:no-doc`) |
| `fastmath.grid` | grid | euclidean (2d) grid cells: square, hexagonal, rhombus, triangle and coordinate ops |
| `fastmath.interpolation` | interp | 1d interpolation functions: linear, cubic, monotone, pchip, akima (and makima), sprague, step, barycentric, polynomial, neville, divided difference, b-spline; smoothing: loess, cubic smoothing spline; 2d grid: bilinear, bicubic, cubic-2d; scattered data: microsphere projection, shepard, rbf, kriging, gaussian processes (`fastmath.interpolation.gp`); isotonic: pava, cir; extrapolation |
| `fastmath.kernel` | k, kernel | Kernel functions: rbf (`fastmath.kernel.rbf`), vector/covariance kernels (`fastmath.kernel.vector`), KDE (`fastmath.kernel.density`), window (`fastmath.kernel.window`), kernel combinators (`sum`, `product`, `wmean`); the variograms are not re-exported here |
| `fastmath.kernel.variogram` | vgram | semivariogram models, empirical variogram (classical, Cressie, Dowd, Genton, quantile and M-robust estimators), model fitting, variogram to covariance |
| `fastmath.ml.regression` | reg, regr | LM, GLM |
| `fastmath.ml.regression.contrast` | contrast | categorical encoding functions |
| `fastmath.ml.clustering` | clust | kmeans++, fuzzy-kmeans, dbscan |
| `fastmath.optimization` | opt | brent, bobyqa, powell, nelder-mead, simplex, cmaes, gradient, l-bfgs-b, bayesian optimisation, linear problem solver |
| `fastmath.polynomials` | poly | real and complex polynomial evaluation and ops, orthogonal polynomials: bernstein, laguerre, chebyshev, legendre, gegenbauer, hermite, jacobi, bessel, meixner-pollaczek, ince beams |
| `fastmath.solver` | solver | Root finders (each in `fastmath.solver.<name>`): brent, bisection, illinois, muller, muller2, pegasus, regula-falsi, ridders, secant, toms748, newton, halley, `fixed-point`; `find-root`, `find-roots`, `find-bracket`; closed forms: quadratic, cubic; `polyroot` (complex polynomial roots) |
| `fastmath.signal` | signal processing, audio filters, convolution, correlation, iir/fir filters, smoothing, spectrum, stft, periodogram, waveforms, chirp, padding |
| `fastmath.transform` | wavelets: dwt, wpt (`fastmath.transform.wavelets`); dft/fft, cosine, sine, hadamard, hartley |

## Build & Test Commands

deps.edn + tools.build (`build.clj`); `project.clj` is a frozen backup. The `-T:build` tasks compile the Java sources first.

- **Run all tests:** `clojure -T:build test`
- **Run a single namespace:** `clojure -T:build test :ns fastmath.core-test`
- **Run a single var:** `clojure -T:build test :var fastmath.core-test/my-test`
- **Other Clojure version:** add `:aliases '[:1.10]'` (`:1.10`, `:1.11`, `:1.12`, `:1.13`)
- **Lint (clj-kondo):** `clj-kondo --lint <filename>`
- **Clay book (into `docs/clay`):** `clojure -T:build clay`; chosen chapters or parts served for review: `clojure -M:clay serve 1972 chapter polynomials.clj Interpolation`; scripts on the book classpath: `clojure -M:clay:clay-dev -i script.clj`
- **Build JAR / install / deploy:** `clojure -T:build jar | install | deploy`
- **Plain aliases / REPL jack-in:** `clojure -T:build compile-java` first (Java classes in `target/classes`)

## Code Style

### Namespace & Requires

- Use `fastmath.*` namespace hierarchy; one `:require` / `:import` entry per line.

### Performance (mandatory in computational namespaces)

Every source file starts with:
```clojure
(set! *unchecked-math* :warn-on-boxed)
(set! *warn-on-reflection* true)
```

Use:

- `fastmath.core` (alias `m`) for every primitive math operations.
- `fastmath.java.Array` (import it first) for `Array/aget` and `Array/aset` for working with double/long/int arrays (`^doubles`, `^long` and `^int` types).
- `^{:private true :const true :tag 'double}` metadata for a constant, private, double values (use `'long` for long values, etc.)

### Naming & Formatting

- All names use `kebab-case`; predicate functions end with `?`, mutating funcitons end with `!`.
- Private helpers: `defn ^:private foo`.
- Type-hint aggressively: `^double`, `^long`, `^doubles`, `^Vec2`, etc. on params and return types.
- 2-space indentation; no trailing commas.

### Auditing

Audit is a proces of verification of numerical correctness and completeness of given namespace or namespaces, writing docstings, writing tests, filling gaps and implementing low hanging fruits.

### Documentation of development

Use `obisdian` vault to store all information about the development process: findings, spec, progress log, overview and maybe other related files documenting the process.

Book pages: before each visual review, go through the pre-review checklist in the vault (`Topics/Fastmath/Book/Pre-review Checklist.md`, scripts in `utils/fastmath/dev/clay/check/`); library additions need the user's acceptance, one by one.

### Writing tests

- For a reference values in tests you can use (with caution):
  - `Rscript` - for any R package
  - `/home/ts/.juliaup/bin/julia` - for any Julia package
  - `uv` Python package manager run in `/home/ts/penv` environment - for any Python package 
  - `octave` - for any Octave/Matlab package
- Use `m/delta-eq` or `v/delta-eq`  with the default tolerance for anything closed-form; use an explicit looser tolerance (with a one-line comment stating why and the empirically observed error) when needed
- when creating EDN reference test file, always keep script in the `utils/fastmath/dev` folder for reproducibility
- more in `fastmath-testing` skill

## Skills

Available skill for this project

- `docstring` - load this skill for function or var documentation.
- `obsidian` - for general topic memory store and retrieve in Obsidian
- `clojure-eval` - evaluate Clojure against a running nREPL via `clj-nrepl-eval`, to verify edits compile and behave as expected
- `fastmath-testing` - instructions about writing tests and fixing bugs

## Gotchas

- never commit to the fastmath repo, it requires signing
- add to the CHANGELOG.md only the most important changes or additions, concise as much as possible (one liners), only things which differ from previous release
