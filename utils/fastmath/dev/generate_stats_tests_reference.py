"""Reference values for the tests, association measures and descriptive statistics of fastmath.stats

Tools: Python, numpy 2.5.2, scipy 1.18.1, statsmodels 0.15.0, sklearn 1.9.0, mpmath (50 digits). The versions used are
stored under :versions. See also generate_stats_tests_reference.R.
Run: cd /home/ts/penv && uv run python /home/ts/clojure/fastmath/utils/fastmath/dev/generate_stats_tests_reference.py
Output: test/resources/stats/tests_py_reference.edn (regeneration is byte-identical: fixed seeds and order, repr() of doubles).

Why: these functions had results without an independent check in the cases stored here: categories used by one rating only
(sklearn), zero cells and exponents next to 0 and -1 of the power divergence (scipy, mpmath), Bartlett's band (statsmodels),
logarithmic means of tied values (mpmath, the divided differences with the ties separated by 1e-20), kurtosis tests (scipy),
bins of unequal width (numpy). Also the power analysis (statsmodels), the permutation test with all the permutations (scipy), and
the odds ratios of Fisher's test and the intervals of effect sizes (scipy), which R finds only to about 1e-4 and 1e-6.

Excluded: scipy returns NaN for zero cells with a negative exponent (0 * inf). The limit of each cell is used instead, computed
with mpmath: finite for -1 < lambda < 0, infinite for lambda <= -1. scipy is asserted to agree for the other cases.
"""
import os
import mpmath as mp
import numpy as np
import scipy
import sklearn
import statsmodels
from scipy import optimize, special, stats
from sklearn import metrics
from statsmodels.stats import power
from statsmodels.tsa.stattools import acf

mp.mp.dps = 50
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "test", "resources", "stats", "tests_py_reference.edn")


class Kw(str):
    pass


def edn(v):
    if v is None:
        return "nil"
    if isinstance(v, Kw):
        return ":" + v
    if isinstance(v, str):
        return '"' + v + '"'
    if isinstance(v, (bool, np.bool_)):
        return "true" if v else "false"
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    if isinstance(v, (float, np.floating, mp.mpf)):
        v = float(v)
        return "##NaN" if v != v else "##Inf" if v == float("inf") else "##-Inf" if v == float("-inf") else repr(v)
    if isinstance(v, dict):
        return "{" + " ".join((k if k.startswith('"') else ":" + k) + " " + edn(x) for k, x in v.items()) + "}"
    return "[" + " ".join(edn(x) for x in v) + "]"


# agreement of two ratings
ratings = [("aabbcccc", "aacccccc"), ("aacccccc", "aabbcccc"), ("aabbccdd", "aabbccdd"), ("abab", "cdcd"), ("abcabcabc", "abcbcacab"), ("aabb", "abab")]
agreement = [{"actual": list(a), "predicted": list(b), "kappa": metrics.cohen_kappa_score(list(a), list(b)),
              "mcc": metrics.matthews_corrcoef(list(a), list(b)),
              "linear": metrics.cohen_kappa_score(list(a), list(b), weights="linear"),
              "quadratic": metrics.cohen_kappa_score(list(a), list(b), weights="quadratic")} for a, b in ratings]

# one versus the rest
labels = list("abcabcabbc")
raw = np.random.RandomState(6).randint(1, 20, (10, 3)).astype(float)
classification = {"classes": labels, "scores": raw.tolist(),
                  "auc": {f'"{c}"': metrics.roc_auc_score([l == c for l in labels], raw[:, i]) for i, c in enumerate("abc")},
                  "predicted": list("abdaacabcc"),
                  "f1-weighted": metrics.f1_score(labels, list("abdaacabcc"), average="weighted", zero_division=0),
                  "f1-macro": metrics.f1_score(labels, list("abdaacabcc"), average="macro", zero_division=0)}


# power divergence
def cell_sum(observed, expected, lam):
    lam = mp.mpf(lam)
    total = mp.mpf(0)
    for o, e in zip(observed, expected):
        o, e = mp.mpf(o), mp.mpf(e)
        if lam == 0:
            total += 0 if o == 0 else 2 * o * mp.log(o / e)
        elif lam == -1:
            if o == 0:
                return mp.inf
            total += 2 * e * mp.log(e / o)
        elif o == 0:  # the cell e ((o/e)^(lam+1) - 1) of the form weighted by the expected counts
            if lam < -1:
                return mp.inf
            total += 2 / (lam * (lam + 1)) * -e
        else:
            total += 2 / (lam * (lam + 1)) * e * ((o / e) ** (lam + 1) - 1)
    return total


lambdas = [-3.0, -2.0, -1.0 - 2.220446049250313e-16, -1.0, -1.0 + 1.1102230246251565e-16, -0.75, -0.5, -0.25, -1e-16, 0.0, 1e-16, 2 / 3, 1.0, 2.5]


def divergence(observed, expected, df):
    res = []
    for lam in lambdas:
        stat = cell_sum(observed, expected, lam)
        res.append({"lambda": lam, "stat": stat, "p": 0.0 if stat == mp.inf else stats.chi2.sf(float(stat), df)})
    return res


gof = []
for counts in ([20, 30, 25, 12, 8], [10, 0, 20], [1, 1, 1, 0], [7, 13]):
    e = [sum(counts) / len(counts)] * len(counts)
    results = divergence(counts, e, len(counts) - 1)
    for r in results:  # scipy agrees wherever it is defined and not next to a pole
        pole_distance = min(abs(r["lambda"]), abs(r["lambda"] + 1))
        if min(counts) > 0 and (pole_distance == 0 or pole_distance > 1e-10):
            assert np.isclose(stats.power_divergence(counts, lambda_=r["lambda"]).statistic, float(r["stat"]), rtol=1e-12)
    gof.append({"counts": counts, "results": results})
assert np.isclose(stats.power_divergence([10, 0, 20], lambda_=0).statistic, float(gof[1]["results"][9]["stat"]), rtol=1e-12)
tables = []
for t in ([[10, 0], [20, 5]], [[10, 5], [3, 12]], [[5, 0, 7], [0, 9, 4], [3, 3, 3]]):
    t = np.array(t)
    # exact products: the totals of rounded expected counts differ by 1e-16, which is divided by lambda = 1e-16
    e = [mp.mpf(int(r)) * int(c) / int(t.sum()) for r in t.sum(axis=1) for c in t.sum(axis=0)]
    tables.append({"table": t.tolist(), "results": divergence(t.ravel().tolist(), e, (t.shape[0] - 1) * (t.shape[1] - 1))})

# kurtosis test
rs = np.random.RandomState(20261230)
kurtosis = []
for x in (np.round(rs.normal(5, 2, 30), 6), np.round(rs.standard_t(3, 50), 6), np.round(rs.uniform(0, 1, 25), 6)):
    kurtosis.append({"x": x, "kurt": stats.kurtosis(x, fisher=False), "g2": stats.kurtosis(x), "G2": stats.kurtosis(x, bias=False),
                     "results": [{"sides": Kw(k), "stat": stats.kurtosistest(x, alternative=a).statistic, "p": stats.kurtosistest(x, alternative=a).pvalue}
                                 for k, a in (("two-sided", "two-sided"), ("one-sided-greater", "greater"), ("one-sided-less", "less"))]})

# Bartlett's band
lake = [580.38, 581.86, 580.97, 580.8, 579.79, 580.39, 580.42, 580.82, 581.4, 581.32, 581.44, 581.68, 581.17, 580.53, 580.01, 579.91, 579.14, 579.16, 579.55, 579.67]
bands = []
for x, n in (([1, 3, 2, 5, 4, 6, 5, 8, 7, 9], 5), (lake, 19), ([1, 2, 1, 2], 1)):
    r, ci = acf(np.array(x, float), nlags=n, alpha=0.05, fft=False, bartlett_confint=True)
    bands.append({"x": x, "lags": n, "acf": r, "band": ci[:, 1] - r})


# logarithmic means of tied values
def difference(f, xs):
    ys = [f(x) for x in xs]
    for level in range(1, len(xs)):
        ys = [(ys[i + 1] - ys[i]) / (xs[i + level] - xs[i]) for i in range(len(xs) - level)]
    return ys[0]


def separated(xs, step=mp.mpf("1e-20")):
    res = []
    for x in sorted(xs):
        x = mp.mpf(x)
        while x in res:
            x = x * (1 + step)
        res.append(x)
    return res


def log_means(xs):
    s = separated(xs)
    n = len(s)
    return {"xs": xs, "integral": mp.factorial(n - 1) * difference(mp.exp, [mp.log(x) for x in s]),
            "mean-value": ((n - 1) * abs(difference(mp.log, s))) ** (mp.mpf(-1) / (n - 1))}


mp.mp.dps = 120
logmeans = [log_means([float(x) for x in xs]) for xs in
            ([1, 1, 2], [2, 1, 1], [1, 2, 1], [1, 2, 2], [1, 1, 100], [1e-6, 1e6, 1e6], [1, 1, 1.0999], [1, 1, 1.1001], [1, 1.0000001, 1.0000002], [1, 1 + 1e-9, 2],
             [3, 3, 3 * 2.718], [3, 3, 3 * 2.719], [1, 10, 100], [1, 1, 2, 3], [1, 2, 1, 3], [5, 1, 5, 5], [1, 2, 3, 4, 5])]
mean_value_long = [{"n": n, "mean-value": log_means([float(x) for x in range(1, n + 1)])["mean-value"]} for n in (10, 15, 18, 20, 22, 25, 30)]
mp.mp.dps = 50

# errors
errors = [{"actual": a, "predicted": b, "weights": w, "mape": metrics.mean_absolute_percentage_error(a, b), "weighted-mape": metrics.mean_absolute_percentage_error(a, b, sample_weight=w)}
          for a, b, w in (([1, 2, 4], [2, 2, 2], [1, 1, 1]), ([10, 20, 5, 8], [12, 18, 5, 4], [1, 2, 3, 0.5]), ([-4, 2], [-2, 1], [3, 1]))]

# histogram against a distribution
density = []
for x, edges, lo, hi in (([1.5, 2.5, 2.7, 9], [1, 2, 3, 10], 1, 10), ([0.05, 0.1, 0.5, 0.7, 0.95], [0, 0.1, 0.2, 0.9, 1], 0, 1), ([1, 2, 3, 4], [0, 5], 0, 5)):
    c, _ = np.histogram(x, edges)
    cdf = (np.clip(np.array(edges, float), lo, hi) - lo) / (hi - lo)
    q = np.diff(np.concatenate([[0], cdf[1:-1], [1]]))
    p = c / c.sum()
    density.append({"x": x, "bins": edges, "lower": lo, "upper": hi, "city-block": np.abs(p - q).sum(),
                    "hellinger": np.sqrt(2 * ((np.sqrt(p) - np.sqrt(q)) ** 2).sum()), "chisq": ((c - c.sum() * q) ** 2 / (c.sum() * q)).sum()})

# power analysis
analysis = []
for alternative, key in (("two-sided", "two-sided"), ("larger", "one-sided-greater")):
    for n, d, alpha in ((20, 0.5, 0.05), (64, 0.5, 0.05), (10, 1.2, 0.01)):
        analysis.append({"test": Kw("t-one-sample"), "sides": Kw(key), "n": n, "effect-size": d, "alpha": alpha, "power": power.TTestPower().power(d, n, alpha, alternative=alternative)})
        analysis.append({"test": Kw("t-two-samples"), "sides": Kw(key), "n": n, "effect-size": d, "alpha": alpha, "power": power.TTestIndPower().power(d, n, alpha, alternative=alternative)})
for n, f, k in ((10, 0.4, 3), (25, 0.25, 4)):  # n per group, statsmodels takes the total
    analysis.append({"test": Kw("anova"), "k": k, "n": n, "effect-size": f, "alpha": 0.05, "power": power.FTestAnovaPower().power(f, n * k, 0.05, k_groups=k)})
for n, w, df in ((100, 0.3, 1), (60, 0.4, 4)):
    analysis.append({"test": Kw("chisq"), "df": df, "n": n, "effect-size": w, "alpha": 0.05, "power": power.GofChisquarePower().power(w, n, 0.05, n_bins=df + 1)})

# permutation test: all the permutations
permutation = []
diff = lambda a, b, axis=-1: np.mean(a, axis=axis) - np.mean(b, axis=axis)
for x, y in (([1.1, 2.3, 3.2, 4.8], [2.9, 4.1, 5.7, 6.2]), ([1, 2, 3], [10, 11, 12])):
    for kind, paired in (("independent", False), ("samples", True)):
        permutation.append({"x": x, "y": y, "paired": paired, "stat": diff(np.array(x), np.array(y)),
                            "results": [{"sides": Kw(k), "p": stats.permutation_test((x, y), diff, permutation_type=kind, n_resamples=np.inf, alternative=a).pvalue}
                                        for k, a in (("two-sided", "two-sided"), ("one-sided-greater", "greater"), ("one-sided-less", "less"))]})

# conditional odds ratio
odds_ratios = []
for t in ([[3, 1], [1, 3]], [[8, 2], [1, 5]], [[10, 0], [3, 7]], [[0, 5], [6, 0]], [[12, 30], [25, 17]], [[5, 5], [5, 5]]):
    r = stats.contingency.odds_ratio(t)
    odds_ratios.append({"table": t, "odds-ratio": r.statistic,
                        "results": [{"sides": Kw(k), "p": stats.fisher_exact(t, alternative=a).pvalue, "ci": list(r.confidence_interval(alternative=a))}
                                    for k, a in (("two-sided", "two-sided"), ("one-sided-greater", "greater"), ("one-sided-less", "less"))]})


# intervals of effect sizes
def root(f, lo, hi):
    return optimize.brentq(f, lo, hi, xtol=1e-13, rtol=1e-14)


sleep = [0.7, -1.6, -0.2, -1.2, -0.1, 3.4, 3.7, 0.8, 0.0, 2.0], [1.9, 0.8, 1.1, 0.1, -0.1, 4.4, 5.5, 1.6, 4.6, 3.4]
d_ci = []
for x, y, alpha in ((*sleep, 0.05), (*sleep, 0.1), ([1, 2, 3], [10, 11, 13, 14], 0.05), ([1, 2, 3, 4], [1, 2, 3, 4], 0.05)):
    t = stats.ttest_ind(x, y).statistic
    scale, df = np.sqrt(1 / len(x) + 1 / len(y)), len(x) + len(y) - 2
    d_ci.append({"x": x, "y": y, "alpha": alpha, "d": t * scale,
                 "ci": [scale * root(lambda nc: special.nctdtr(df, nc, t) - q, t - 7, t + 7) for q in (1 - alpha / 2, alpha / 2)]})
eta_ci = []
for groups, alpha in (([[24, 27, 31, 22, 26], [30, 35, 33, 38], [21, 19, 25, 24, 20, 23, 22]], 0.05), ([[1, 2, 3, 4], [2, 3, 4, 6], [1, 3, 3, 4]], 0.05), (list(sleep), 0.2)):
    f = stats.f_oneway(*groups).statistic
    df1, df2 = len(groups) - 1, sum(map(len, groups)) - len(groups)
    ncp = [0.0 if stats.f.cdf(f, df1, df2) < q else root(lambda nc: special.ncfdtr(df1, df2, nc, f) - q, 1e-12, 500) for q in (1 - alpha / 2, alpha / 2)]
    eta_ci.append({"groups": groups, "alpha": alpha, "eta-sq": f * df1 / (f * df1 + df2), "ci": [nc / (nc + df2) for nc in ncp]})

out = {"versions": {"numpy": np.__version__, "scipy": scipy.__version__, "statsmodels": statsmodels.__version__, "sklearn": sklearn.__version__, "mpmath": mp.__version__},
       "agreement": agreement, "classification": classification, "goodness-of-fit": gof, "tables": tables, "kurtosis": kurtosis,
       "bartlett": bands, "logmean": logmeans, "logmean-long": mean_value_long, "errors": errors, "histogram": density,
       "power": analysis, "permutation": permutation, "odds-ratio": odds_ratios, "cohens-d-ci": d_ci, "anova-eta-sq-ci": eta_ci}
with open(OUT, "w") as f:
    f.write("{" + "\n ".join(":" + k + " " + (edn(v) if isinstance(v, dict) else "[" + "\n  ".join(edn(x) for x in v) + "]") for k, v in out.items()) + "}\n")
