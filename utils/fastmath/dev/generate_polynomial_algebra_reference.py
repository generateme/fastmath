"""One-off generator of reference values for the algebra of the polynomial objects of
`fastmath.polynomials`: `integrate` (antiderivatives and definite integrals), `compose`
and `divide`.

Produces `test/resources/polynomials/polynomial_algebra_reference.edn`. The values are
computed in exact rational arithmetic (`fractions.Fraction`) from decimal coefficients
with at most 3 digits after the decimal point, so every reference is exact. Before
writing, each exact result is checked against `numpy.polynomial.polynomial`
(`polyint`, `polyval` of a composition, `polydiv`) in double precision; the script stops
when they disagree beyond a loose relative tolerance. A ratio is written as
`[numerator denominator]`; the decimal inputs are written as doubles, so `rationalize`
on the Clojure side gives back the same rational numbers.

Blocks (coefficients ascending: `c0 + c1*x + ...`):
  - `:integrate`  `{:polys [...] :orders [...] :ref [[...]]}`; `ref[i][j]` = antiderivative of
                  order `orders[j]` (constant terms 0) of `polys[i]`
  - `:definite`   `{:polys [...] :bounds [[a b] ...] :ref [[...]]}`; `ref[i][j]` = integral of
                  `polys[i]` from `a` to `b` (one ratio)
  - `:compose`    `[{:p [...] :q [...] :ref [...]}]`; `p(q(x))`, nominal degree `deg p * deg q`
  - `:divide`     `[{:p [...] :d [...] :q [...] :r [...]}]`; `p = q*d + r` after dropping the exact
                  zero leading coefficients of `d`; `r` has `k` coefficients (`k` = trimmed degree
                  of `d`), the zero polynomial `[[0 1]]` when `k = 0`; `q` is `[[0 1]]` and `r` is `p`
                  when `deg p < k`

Run with (from the repo root):
    cd /home/ts/penv && uv run python \
        /home/ts/clojure/fastmath/utils/fastmath/dev/generate_polynomial_algebra_reference.py
"""
import random
from fractions import Fraction

import numpy as np
from numpy.polynomial import polynomial as P

OUT = "/home/ts/clojure/fastmath/test/resources/polynomials/polynomial_algebra_reference.edn"

random.seed(20261130)


def fr(c):
    return Fraction(str(c))


def random_coeff():
    return 0.0 if random.random() < 0.15 else round(random.uniform(-5.0, 5.0), 3)


def random_poly(n):
    return [random_coeff() for _ in range(n)]


def nonzero_lead(n):
    p = random_poly(n)
    while p[-1] == 0.0:
        p[-1] = round(random.uniform(-5.0, 5.0), 3)
    return p


def add(a, b):
    n = max(len(a), len(b))
    return [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)]


def mul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def antiderivative(a, k):
    out = list(a)
    for _ in range(k):
        out = [Fraction(0)] + [c / (j + 1) for j, c in enumerate(out)]
    return out


def horner(a, x):
    acc = Fraction(0)
    for c in reversed(a):
        acc = acc * x + c
    return acc


def compose(p, q):
    acc = [p[-1]]
    for c in reversed(p[:-1]):
        acc = add(mul(acc, q), [c])
    return acc


def divide(p, d):
    m = max(i for i, c in enumerate(d) if c != 0)
    n = len(p) - 1
    if n < m:
        return [Fraction(0)], list(p)
    r = list(p)
    q = [Fraction(0)] * (n - m + 1)
    for k in range(n - m, -1, -1):
        qk = r[m + k] / d[m]
        q[k] = qk
        for j in range(m + 1):
            r[j + k] -= qk * d[j]
    return q, (r[:m] if m > 0 else [Fraction(0)])


def close(exact, approx, scale):
    return all(abs(float(e) - a) <= 1e-9 * max(1.0, scale) for e, a in zip(exact, approx))


def edn_double(c):
    return repr(float(c))


def edn_doubles(cs):
    return "[" + " ".join(edn_double(c) for c in cs) + "]"


def edn_ratio(q):
    q = Fraction(q)
    return "[%d %d]" % (q.numerator, q.denominator)


def edn_ratios(qs):
    return "[" + " ".join(edn_ratio(q) for q in qs) + "]"


FIXED = [[0.0], [1.0], [-2.5], [0.0, 1.0], [1.0, 2.0, 3.0], [0.0, 0.0, 1.0], [1.0, -1.0, 1.0, -1.0],
         [2.0, 0.0, 0.0, 0.0, 3.0]]

# integrate
int_polys = FIXED + [random_poly(random.randint(1, 9)) for _ in range(12)]
orders = [1, 2, 3, 5]
int_ref = []
for p in int_polys:
    exact_p = [fr(c) for c in p]
    row = []
    for k in orders:
        a = antiderivative(exact_p, k)
        np_a = P.polyint(np.array(p, dtype=float), m=k)
        assert close(a, np_a, sum(abs(float(c)) for c in a)), (p, k)
        row.append(a)
    int_ref.append(row)

# definite
bounds = [[0.0, 1.0], [-1.0, 1.0], [0.5, 2.25], [2.0, -3.0], [1.5, 1.5], [-0.125, 0.75]]
def_ref = []
for p in int_polys:
    exact_p = [fr(c) for c in p]
    a = antiderivative(exact_p, 1)
    np_a = P.polyint(np.array(p, dtype=float))
    row = []
    for lo, hi in bounds:
        v = horner(a, fr(hi)) - horner(a, fr(lo))
        np_v = P.polyval(hi, np_a) - P.polyval(lo, np_a)
        assert abs(float(v) - np_v) <= 1e-9 * max(1.0, abs(float(v))), (p, lo, hi)
        row.append(v)
    def_ref.append(row)

# compose
comp = []
pairs = [([1.0, 2.0, 3.0], [0.0, 1.0, 1.0]), ([2.5], [1.0, 2.0]), ([1.0, 2.0], [-3.0]),
         ([0.0, 1.0], [1.0, -1.0, 0.5]), ([1.0, 0.0, 1.0], [0.0, 0.0, 1.0])]
pairs += [(random_poly(random.randint(1, 5)), random_poly(random.randint(1, 4))) for _ in range(12)]
for p, q in pairs:
    exact = compose([fr(c) for c in p], [fr(c) for c in q])
    xs = np.linspace(-1.5, 1.5, 7)
    np_vals = P.polyval(P.polyval(xs, np.array(q, dtype=float)), np.array(p, dtype=float))
    ex_vals = [horner(exact, fr(round(float(x), 12))) for x in xs]
    assert close(ex_vals, np_vals, max(1.0, max(abs(float(v)) for v in ex_vals))), (p, q)
    comp.append((p, q, exact))

# divide
divs = [([-1.0, 0.0, 0.0, 1.0], [-1.0, 1.0]), ([-1.0, 0.0, 0.0, 1.0], [-1.0, 1.0, 0.0, 0.0]),
        ([1.0, 2.0], [3.0]), ([1.0, 2.0], [3.0, 0.0, 0.0]), ([1.0, 2.0], [1.0, 2.0, 3.0]),
        ([2.0, 0.0, 0.0, 0.0, 3.0], [1.0, 0.0, 1.0]), ([0.0], [2.0, 1.0])]
for _ in range(14):
    n = random.randint(1, 9)
    m = random.randint(1, 6)
    d = nonzero_lead(m)
    if random.random() < 0.3:
        d = d + [0.0] * random.randint(1, 2)
    divs.append((random_poly(n), d))
div_ref = []
for p, d in divs:
    q, r = divide([fr(c) for c in p], [fr(c) for c in d])
    trimmed = list(d)
    while trimmed[-1] == 0.0:
        trimmed.pop()
    np_q, np_r = P.polydiv(np.array(p, dtype=float), np.array(trimmed, dtype=float))
    scale = max(1.0, max(abs(float(c)) for c in q + r))
    assert close(q, np_q, scale), (p, d, q, np_q)
    assert close(r[:len(np_r)], np_r, scale), (p, d, r, np_r)
    div_ref.append((p, d, q, r))

with open(OUT, "w") as f:
    f.write(";; generated by utils/fastmath/dev/generate_polynomial_algebra_reference.py\n{\n")
    f.write(":integrate {:polys [" + " ".join(edn_doubles(p) for p in int_polys) + "]\n")
    f.write("            :orders [" + " ".join(str(k) for k in orders) + "]\n")
    f.write("            :ref [" + "\n                  ".join(
        "[" + " ".join(edn_ratios(a) for a in row) + "]" for row in int_ref) + "]}\n")
    f.write(":definite {:polys [" + " ".join(edn_doubles(p) for p in int_polys) + "]\n")
    f.write("           :bounds [" + " ".join(edn_doubles(b) for b in bounds) + "]\n")
    f.write("           :ref [" + "\n                 ".join(
        "[" + " ".join(edn_ratio(v) for v in row) + "]" for row in def_ref) + "]}\n")
    f.write(":compose [" + "\n          ".join(
        "{:p %s :q %s :ref %s}" % (edn_doubles(p), edn_doubles(q), edn_ratios(e)) for p, q, e in comp) + "]\n")
    f.write(":divide [" + "\n         ".join(
        "{:p %s :d %s :q %s :r %s}" % (edn_doubles(p), edn_doubles(d), edn_ratios(q), edn_ratios(r))
        for p, d, q, r in div_ref) + "]}\n")
print("written", OUT)
