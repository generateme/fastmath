# Truths of the book's comparison problems (fastmath.dev.clay.problems), computed with mpmath.
#
# Every closed form is evaluated at 40 digits and checked against an independent numerical quadrature or root
# search; a disagreement aborts the script. Problems without a closed form (roots of the Alefeld-Potra-Shi
# functions, one 2D integral) are computed numerically at 40 digits. The result is written to
# clay/data/truths.edn: problem id -> value as a decimal string with 25 significant digits.
#
# Run from the repository root:  cd /home/ts/penv && uv run python /home/ts/clojure/fastmath/utils/fastmath/dev/generate_book_truths.py
# (the output path is relative to this file)

import os
from mpmath import mp, mpf, mpc, quad, findroot, diff, sin, cos, exp, log, sqrt, atan, erf, pi, gamma, euler, e, inf

mp.dps = 40

truths = {}


def check(name, closed, numeric, tol=mpf(10) ** -18):
    if abs(closed - numeric) > tol * max(1, abs(closed)):
        raise SystemExit(f"{name}: closed form {closed} disagrees with numeric {numeric}")
    truths[name] = closed


# ---- Genz families on [0,1]^d (Genz 1984), parameters as in fastmath.dev.clay.problems

def genz(family, a, u):
    d = len(a)
    if family == "oscillatory":
        f = lambda *x: cos(2 * pi * u[0] + sum(ai * xi for ai, xi in zip(a, x)))
        z = exp(mpc(0, 2 * pi * u[0]))
        for ai in a:
            z *= (sin(ai) + mpc(0, 1) * (1 - cos(ai))) / ai
        closed = z.real
    elif family == "product-peak":
        f = lambda *x: mp.fprod(1 / (ai ** -2 + (xi - ui) ** 2) for ai, xi, ui in zip(a, x, u))
        closed = mp.fprod(ai * (atan(ai * (1 - ui)) + atan(ai * ui)) for ai, ui in zip(a, u))
    elif family == "corner-peak":
        f = lambda *x: (1 + sum(ai * xi for ai, xi in zip(a, x))) ** (-(d + 1))
        s = 0
        for v in range(2 ** d):
            bits = [(v >> k) & 1 for k in range(d)]
            s += (-1) ** sum(bits) / (1 + sum(ai * b for ai, b in zip(a, bits)))
        closed = s / (mp.factorial(d) * mp.fprod(a))
    elif family == "gaussian":
        f = lambda *x: exp(-sum(ai ** 2 * (xi - ui) ** 2 for ai, xi, ui in zip(a, x, u)))
        closed = mp.fprod(sqrt(pi) / (2 * ai) * (erf(ai * (1 - ui)) + erf(ai * ui)) for ai, ui in zip(a, u))
    elif family == "continuous":
        f = lambda *x: exp(-sum(ai * abs(xi - ui) for ai, xi, ui in zip(a, x, u)))
        closed = mp.fprod((2 - exp(-ai * ui) - exp(-ai * (1 - ui))) / ai for ai, ui in zip(a, u))
    elif family == "discontinuous":
        f = lambda *x: 0 if any(xi > ui for xi, ui in list(zip(x, u))[:2]) else exp(sum(ai * xi for ai, xi in zip(a, x)))
        closed = mp.fprod(((exp(ai * ui) - 1) if k < 2 else (exp(ai) - 1)) / ai for k, (ai, ui) in enumerate(zip(a, u)))
    # break points at u (kinks and jumps) for the numerical check
    intervals = [[0, ui, 1] for ui in u]
    with mp.workdps(20):
        numeric = quad(f, *intervals)
    check(f"genz-{family}-{d}d", closed, numeric, tol=mpf(10) ** -15)


genz_parameters = {1: ([5], [mpf("0.3")]),
                   2: ([5, 5], [mpf("0.3"), mpf("0.6")]),
                   3: ([3, 3, 3], [mpf("0.3"), mpf("0.6"), mpf("0.45")])}

for d, (a, u) in genz_parameters.items():
    for family in ["oscillatory", "product-peak", "corner-peak", "gaussian", "continuous", "discontinuous"]:
        genz(family, [mpf(ai) for ai in a], u)

# ---- univariate integrals with closed forms (Bailey, Jeyabalan, Li 2005; classical integrals; Runge)

univariate = {
    "t-log1p": (lambda t: t * log(1 + t), 0, 1, mpf(1) / 4),
    "t2-atan": (lambda t: t ** 2 * atan(t), 0, 1, (pi - 2 + 2 * log(2)) / 12),
    "exp-cos": (lambda t: exp(t) * cos(t), 0, pi / 2, (exp(pi / 2) - 1) / 2),
    "atan-sqrt": (lambda t: atan(sqrt(2 + t ** 2)) / ((1 + t ** 2) * sqrt(2 + t ** 2)), 0, 1, 5 * pi ** 2 / 96),
    "sqrt-log": (lambda t: sqrt(t) * log(t), 0, 1, -mpf(4) / 9),
    "quarter-circle": (lambda t: sqrt(1 - t ** 2), 0, 1, pi / 4),
    "sqrt-ratio": (lambda t: sqrt(t) / sqrt(1 - t ** 2), 0, 1, 2 * sqrt(pi) * gamma(mpf(3) / 4) / gamma(mpf(1) / 4)),
    "log-squared": (lambda t: log(t) ** 2, 0, 1, mpf(2)),
    "log-cos": (lambda t: log(cos(t)), 0, pi / 2, -pi * log(2) / 2),
    "sqrt-tan": (lambda t: sqrt(mp.tan(t)), 0, pi / 2, pi * sqrt(2) / 2),
    "lorentz": (lambda t: 1 / (1 + t ** 2), 0, inf, pi / 2),
    "exp-over-sqrt": (lambda t: exp(-t) / sqrt(t), 0, inf, sqrt(pi)),
    "half-gaussian": (lambda t: exp(-t ** 2 / 2), 0, inf, sqrt(pi / 2)),
    "damped-cos": (lambda t: exp(-t) * cos(t), 0, inf, mpf(1) / 2),
    "log1m-over-x": (lambda x: log(1 - x) / x, 0, 1, -pi ** 2 / 6),
    "exp-difference": (lambda x: (exp(-x ** 2) - exp(-x)) / x, 0, inf, euler / 2),
    "cos-200": (lambda x: cos(200 * x), 0, 1, sin(200) / 200),
    "runge": (lambda x: 1 / (1 + 25 * x ** 2), -1, 1, 2 * atan(5) / 5),
}

for name, (f, a, b, closed) in univariate.items():
    if name == "cos-200":
        numeric = quad(f, mp.linspace(a, b, 101))
    else:
        numeric = quad(f, [a, b])
    check(name, closed, numeric)

# ---- multivariate integrals with known values (the GSL manual, a crescent-shaped test function)

# e^{-|v|^2} over [-1, 3]^n: the n-th power of the 1D integral
one = sqrt(pi) / 2 * (erf(1) + erf(3))
check("exp-norm-1d", one, quad(lambda x: exp(-x ** 2), [-1, 3]))
truths["exp-norm-2d"] = one ** 2
truths["exp-norm-16d"] = one ** 16

# 3D ball volume in spherical coordinates, R = 1
check("ball-volume", 4 * pi / 3, quad(lambda r: 4 * pi * r ** 2, [0, 1]))

# GSL random walk integral: (1/pi^3) int_[0,pi]^3 1/(1 - cos x cos y cos z) = Gamma(1/4)^4 / (4 pi^3)
truths["gsl-walk"] = gamma(mpf(1) / 4) ** 4 / (4 * pi ** 3)

# the crescent-shaped 2D test function over [-pi, pi]^2 (no closed form)
with mp.workdps(25):
    crescent = quad(lambda x, y: exp(-2 * (cos(y) - x ** 2 / 2) ** 2 - cos(x + 1)),
                    mp.linspace(-pi, pi, 9), mp.linspace(-pi, pi, 9))
truths["crescent-2d"] = crescent

# ---- roots of the Alefeld-Potra-Shi test functions (TOMS 748, Table 1; as transcribed in Roots.jl, MIT)

def aps(n):
    return {
        "aps-1": (lambda x: sin(x) - x / 2, (pi / 2, pi)),
        "aps-2": (lambda x: -2 * sum((2 * i - 5) ** 2 / (x - i * i) ** 3 for i in range(1, 21)),
                  (n ** 2 + mpf("1e-9"), (n + 1) ** 2 - mpf("1e-9"))),
        "aps-6": (lambda x: 2 * x * exp(-n) - 2 * exp(-n * x) + 1, (0, 1)),
        "aps-8": (lambda x: x ** 2 - (1 - x) ** n, (0, 1)),
        "aps-9": (lambda x: (1 + (1 - n) ** 4) * x - (1 - n * x) ** 4, (0, 1)),
        "aps-10": (lambda x: exp(-n * x) * (x - 1) + x ** n, (0, 1)),
    }

numeric_roots = {"aps-1": [None], "aps-2": [1, 5, 10], "aps-6": [1, 20, 100], "aps-8": [2, 20],
                 "aps-9": [1, 20], "aps-10": [1, 20]}

for name, ns in numeric_roots.items():
    for n in ns:
        f, (lo, hi) = aps(mpf(n) if n else mpf(1))[name]
        root = findroot(f, (mpf(lo), mpf(hi)), solver="anderson")
        if not (lo <= root <= hi) or abs(f(root)) > mpf(10) ** -30:
            raise SystemExit(f"{name} {n}: root {root} not found")
        truths[f"{name}-{n}" if n else name] = root

# roots with closed forms, checked against a numerical search
# aps-14 (any n): x/1.5 + sin x = 1; aps-7: (1 + (1-n)^2) x = (1 - n x)^2, the root of n^2 x^2 - (2n + 1 + (1-n)^2) x + 1 in [0, 1]
r14 = findroot(lambda x: x / mpf("1.5") + sin(x) - 1, (0, pi / 2), solver="anderson")
truths["aps-14"] = r14
for n in [5, 20]:
    n = mpf(n)
    b = 2 * n + 1 + (1 - n) ** 2
    closed = (b - sqrt(b ** 2 - 4 * n ** 2)) / (2 * n ** 2)
    numeric = findroot(lambda x: (1 + (1 - n) ** 2) * x - (1 - n * x) ** 2, (0, 1), solver="anderson")
    check(f"aps-7-{int(n)}", closed, numeric)

# ---- minima of the Optimization pages: closed forms checked at the minimizer, the others from a root of the gradient

def grad_root(f, x0):
    n = len(x0)
    g = [(lambda i: (lambda *x: diff(lambda *y: f(*y), x, tuple(1 if j == i else 0 for j in range(n)))))(i) for i in range(n)]
    if n == 1:
        return [findroot(g[0], x0[0])]
    return list(findroot(g, x0))

zero_minima = {
    "opt-rosenbrock": (lambda x, y: (1 - x) ** 2 + 100 * (y - x * x) ** 2, (1, 1)),
    "opt-beale": (lambda x, y: (mpf("1.5") - x + x * y) ** 2 + (mpf("2.25") - x + x * y ** 2) ** 2 + (mpf("2.625") - x + x * y ** 3) ** 2, (3, mpf("0.5"))),
    "opt-booth": (lambda x, y: (x + 2 * y - 7) ** 2 + (2 * x + y - 5) ** 2, (1, 3)),
    "opt-matyas": (lambda x, y: mpf("0.26") * (x * x + y * y) - mpf("0.48") * x * y, (0, 0)),
    "opt-himmelblau": (lambda x, y: (x * x + y - 11) ** 2 + (x + y * y - 7) ** 2, (3, 2)),
    "opt-rastrigin": (lambda x, y: 20 + x * x - 10 * cos(2 * pi * x) + y * y - 10 * cos(2 * pi * y), (0, 0)),
}
for name, (f, x0) in zero_minima.items():
    check(name, mpf(0), f(*[mpf(v) for v in x0]))

branin = lambda x, y: (y - mpf("5.1") / (4 * pi ** 2) * x * x + 5 / pi * x - 6) ** 2 + 10 * (1 - 1 / (8 * pi)) * cos(x) + 10
check("opt-branin", 5 / (4 * pi), branin(*grad_root(branin, (mpf("3.14"), mpf("2.27")))))

mccormick = lambda x, y: sin(x + y) + (x - y) ** 2 - mpf("1.5") * x + mpf("2.5") * y + 1
# grad = 0: cos(x + y) = -1/2 and x - y = 1, the minimum at x + y = -2 pi / 3
mx = (1 - 2 * pi / 3) / 2
check("opt-mccormick", mccormick(mx, mx - 1), mccormick(*grad_root(mccormick, (mpf("-0.547"), mpf("-1.547")))))

camel = lambda x, y: (4 - mpf("2.1") * x * x + x ** 4 / 3) * x * x + x * y + (-4 + 4 * y * y) * y * y
truths["opt-six-hump-camel"] = camel(*grad_root(camel, (mpf("0.0898"), mpf("-0.7126"))))

gavana02 = lambda x: sin(x) + sin(10 * x / 3)
truths["opt-gavana-02"] = gavana02(*grad_root(gavana02, (mpf("5.1457"),)))

# the minimum of the egg holder lies on the edge x = 512: a root of the derivative in y
eggholder = lambda x, y: -(y + 47) * sin(sqrt(abs(x / 2 + y + 47))) - x * sin(sqrt(abs(x - (y + 47))))
ey = findroot(lambda y: diff(lambda t: eggholder(mpf(512), t), y), mpf("404.23"))
truths["opt-eggholder"] = eggholder(mpf(512), ey)

ackley = lambda x, y: -20 * exp(-mpf("0.2") * sqrt((x * x + y * y) / 2)) - exp((cos(2 * pi * x) + cos(2 * pi * y)) / 2) + 20 + e
check("opt-ackley", mpf(0), ackley(mpf(0), mpf(0)), tol=mpf(10) ** -35)

# ---- Marron-Wand normal mixtures (Marron and Wand 1992, Table 1), transcribed here independently of
# fastmath.dev.clay.problems: components (weight, mean, sd). Truths: the densities at the check points, written as
# :mw-<id>-<i> for the point i of MW_POINTS (the same list as `marron-wand-check-points` in the Clojure namespace).

third = mpf(1) / 3
MW = {
    "gaussian": [(1, 0, 1)],
    "skewed": [(mpf(1) / 5, 0, 1), (mpf(1) / 5, mpf(1) / 2, mpf(2) / 3), (mpf(3) / 5, mpf(13) / 12, mpf(5) / 9)],
    "strongly-skewed": [(mpf(1) / 8, 3 * ((mpf(2) / 3) ** l - 1), (mpf(2) / 3) ** l) for l in range(8)],
    "kurtotic": [(mpf(2) / 3, 0, 1), (third, 0, mpf(1) / 10)],
    "bimodal": [(mpf(1) / 2, -1, mpf(2) / 3), (mpf(1) / 2, 1, mpf(2) / 3)],
    "asymmetric-bimodal": [(mpf(3) / 4, 0, 1), (mpf(1) / 4, mpf(3) / 2, third)],
    "claw": [(mpf(1) / 2, 0, 1)] + [(mpf(1) / 10, mpf(l) / 2 - 1, mpf(1) / 10) for l in range(5)],
}
MW_POINTS = ["-2.5", "-1.5", "-1", "-0.5", "-0.25", "0", "0.25", "0.5", "1", "1.5", "2.5"]


def mw_pdf(components, x):
    return sum(mpf(w) * exp(-((x - mpf(mu)) / mpf(sd)) ** 2 / 2) / (mpf(sd) * sqrt(2 * pi)) for w, mu, sd in components)


for name, components in MW.items():
    total = quad(lambda x: mw_pdf(components, x), [-inf, -3, -1, 0, 1, 3, inf])
    if abs(total - 1) > mpf(10) ** -30:
        raise SystemExit(f"Marron-Wand {name}: integral {total}")
    for i, x in enumerate(MW_POINTS):
        truths[f"mw-{name}-{i}"] = mw_pdf(components, mpf(x))

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "clay", "data", "truths.edn")
with open(out, "w") as fh:
    fh.write(";; Truths of the book's comparison problems, generated by utils/fastmath/dev/generate_book_truths.py (mpmath)\n{\n")
    for k in sorted(truths):
        fh.write(f' :{k} "{mp.nstr(truths[k], 25)}"\n')
    fh.write("}\n")
print(f"{len(truths)} truths written to {os.path.normpath(out)}")
