"""Generator of test/resources/efloat/efloat_reference.edn (book round 4, Spec 2.2).

Regeneration:
    cd /home/ts/penv && uv run python \
        /home/ts/clojure/fastmath/utils/fastmath/dev/generate_efloat_reference.py

Random interval inputs (seed 20261229) and the exact image of each operation over the input box, computed
with mpmath at 300 bits and rounded outward to doubles (lower bound down, upper bound up).  Every input
variable appears once in its formula, so the image is the interval of the formula over the box: `iv`
arithmetic for + - * / and products (exact at 300 bits for double inputs), monotonicity for `sqrt`, `sq`,
`abs`, `acos`, and the ends plus the extrema `pi/2 + k pi` (sin) or `k pi` (cos) for the trigonometric
functions (`pi/2 + k pi` poles for tan).  Monotone functions use their values at the ends, `cosh`, `fpow`,
`hypot` the extreme magnitudes, `pow` the four corners; parts outside the domain are clipped, an empty domain
gives NaN.  No Clojure code is used.

Rows (doubles; an interval is `low high`, the value of an input is its midpoint in the test):
- :binary   x y | add sub mul div | addf subf mulf divf with the double y-low   (4 + 16 numbers)
- :unary    x | sq sqrt abs neg                                                  (2 + 8)
- :trig     x | sin cos tan                                                      (2 + 6)
- :unit     x | acos asin atanh                                                  (2 + 6)
- :expo     x | exp expm1 sinh cosh tanh asinh cbrt atan                         (2 + 16)
- :loga     x | log log1p acosh                                                  (2 + 6)
- :fpow     x n | x^n                                                            (3 + 2)
- :pow      x y | x^y                                                            (4 + 2)
- :hypot    x y | sqrt(x^2 + y^2)                                                (4 + 2)
- :products a b c d | fma(a, b, c) a*b-c*d a*b+c*d                               (8 + 6)
- :quadratic a b c (doubles) | discriminant sign, smaller root, larger root (rounded to nearest)
"""

import math
import random

import mpmath as mp
from mpmath import iv

OUT = "/home/ts/clojure/fastmath/test/resources/efloat/efloat_reference.edn"
N = 4000
mp.mp.prec = 300
iv.prec = 300
rnd = random.Random(20261229)


# outward rounding of an exact value to a double

def down(x):
    x = mp.mpf(x)
    if mp.isinf(x):
        return float(x)
    f = float(x)
    return math.nextafter(f, -math.inf) if mp.mpf(f) > x else f


def up(x):
    x = mp.mpf(x)
    if mp.isinf(x):
        return float(x)
    f = float(x)
    return math.nextafter(f, math.inf) if mp.mpf(f) < x else f


def fmt(x):
    if math.isnan(x):
        return "##NaN"
    if math.isinf(x):
        return "##Inf" if x > 0 else "##-Inf"
    return repr(float(x))


# inputs

def value(lo=-5.0, hi=5.0):
    return rnd.choice([-1.0, 1.0]) * 10.0 ** rnd.uniform(lo, hi)


def interval(v=None, straddle=0.1, point=0.15):
    """Random interval `[l, h]` around `v`: a point, one straddling zero, or a relative width 1e-16...1e-1."""
    v = value() if v is None else v
    u = rnd.random()
    if u < point:
        return (v, v)
    if u < point + straddle:
        s = abs(v)
        return (-s * rnd.uniform(0.01, 1.0), s * rnd.uniform(0.01, 1.0))
    w = abs(v) * 10.0 ** rnd.uniform(-16, -1)
    return (v - w * rnd.random(), v + w * rnd.random())


def ival(x):
    return iv.mpf([x[0], x[1]])


def outward(r):
    return (down(r.a), up(r.b))


# exact images

def img_div(x, y):
    if y[0] <= 0.0 <= y[1]:
        return (-math.inf, math.inf)
    return outward(ival(x) / ival(y))


def img_sq(x):
    l, h = mp.mpf(x[0]), mp.mpf(x[1])
    lo = 0 if l <= 0 <= h else min(l * l, h * h)
    return (down(lo), up(max(l * l, h * h)))


def img_sqrt(x):
    if x[1] < 0.0:
        return (math.nan, math.nan)
    return (down(mp.sqrt(max(mp.mpf(0), mp.mpf(x[0])))), up(mp.sqrt(mp.mpf(x[1]))))


def img_abs(x):
    l, h = mp.mpf(x[0]), mp.mpf(x[1])
    lo = 0 if l <= 0 <= h else min(abs(l), abs(h))
    return (down(lo), up(max(abs(l), abs(h))))


def contains_point(l, h, x0, period):
    """True when `[l, h]` contains `x0 + k period` for an integer `k`."""
    k = mp.ceil((l - x0) / period)
    return x0 + k * period <= h


def img_trig(x, f, x_max, x_min):
    l, h = mp.mpf(x[0]), mp.mpf(x[1])
    lo, hi = min(f(l), f(h)), max(f(l), f(h))
    if contains_point(l, h, x_max, 2 * mp.pi):
        hi = mp.mpf(1)
    if contains_point(l, h, x_min, 2 * mp.pi):
        lo = mp.mpf(-1)
    return (down(lo), up(hi))


def img_acos(x):
    """Decreasing on [-1, 1]; NaN for an empty intersection."""
    l, h = mp.mpf(x[0]), mp.mpf(x[1])
    if h < -1 or l > 1:
        return (math.nan, math.nan)
    return (down(mp.acos(min(mp.mpf(1), h))), up(mp.acos(max(mp.mpf(-1), l))))


def img_increasing(x, f):
    return (down(f(mp.mpf(x[0]))), up(f(mp.mpf(x[1]))))


def real_cbrt(v):
    return mp.sign(v) * mp.cbrt(abs(v))


def magnitudes(x):
    l, h = mp.mpf(x[0]), mp.mpf(x[1])
    return (mp.mpf(0) if l <= 0 <= h else min(abs(l), abs(h))), max(abs(l), abs(h))


def img_cosh(x):
    a, b = magnitudes(x)
    return (down(mp.cosh(a)), up(mp.cosh(b)))


def img_clipped(x, f, lo, hi):
    """Increasing `f` on `[lo, hi]` (None: unbounded); NaN for an empty intersection."""
    l, h = mp.mpf(x[0]), mp.mpf(x[1])
    if (lo is not None and h < lo) or (hi is not None and l > hi):
        return (math.nan, math.nan)
    l = l if lo is None else max(l, mp.mpf(lo))
    h = h if hi is None else min(h, mp.mpf(hi))
    return (down(f(l)), up(f(h)))


def safe_log(v):
    return -mp.inf if v == 0 else mp.log(v)


def safe_log1p(v):
    return -mp.inf if v == -1 else mp.log1p(v)


def safe_atanh(v):
    return mp.inf if v == 1 else (-mp.inf if v == -1 else mp.atanh(v))


def img_tan(x):
    l, h = mp.mpf(x[0]), mp.mpf(x[1])
    if contains_point(l, h, mp.pi / 2, mp.pi):
        return (-math.inf, math.inf)
    return (down(mp.tan(l)), up(mp.tan(h)))


def power(a, b):
    if a == 0:
        return mp.inf if b < 0 else (mp.mpf(1) if b == 0 else mp.mpf(0))
    return mp.power(a, b)


def img_fpow(x, n):
    l, h = mp.mpf(x[0]), mp.mpf(x[1])
    if n == 0:
        return (1.0, 1.0)
    if n % 2 == 0:
        a, b = magnitudes(x)
        vals = [power(a, n), power(b, n)]
        return (down(min(vals)), up(max(vals)))
    if n > 0:
        return (down(power(l, n)), up(power(h, n)))
    if l <= 0 <= h:
        return (-math.inf, math.inf)
    return (down(power(h, n)), up(power(l, n)))


def img_pow(x, y):
    if x[1] < 0:
        return (math.nan, math.nan)
    xs = [max(mp.mpf(0), mp.mpf(x[0])), max(mp.mpf(0), mp.mpf(x[1]))]
    vals = [power(a, mp.mpf(b)) for a in xs for b in y]
    return (down(min(vals)), up(max(vals)))


def img_hypot(x, y):
    xa, xb = magnitudes(x)
    ya, yb = magnitudes(y)
    return (down(mp.hypot(xa, ya)), up(mp.hypot(xb, yb)))


# row generators

def binary_row():
    x = interval()
    if rnd.random() < 0.1:
        y = (0.0, 0.0) if rnd.random() < 0.2 else interval(straddle=1.0)
    else:
        y = interval()
    X, Y, yl = ival(x), ival(y), iv.mpf(y[0])
    out = [outward(X + Y), outward(X - Y), outward(X * Y), img_div(x, y),
           outward(X + yl), outward(X - yl), outward(X * yl),
           (-math.inf, math.inf) if y[0] == 0.0 else outward(X / yl)]
    return list(x) + list(y) + [b for p in out for b in p]


def unary_row():
    x = interval(straddle=0.15)
    out = [img_sq(x), img_sqrt(x), img_abs(x), outward(-ival(x))]
    return list(x) + [b for p in out for b in p]


def trig_input():
    u = rnd.random()
    if u < 0.6:
        c = rnd.uniform(-20.0, 20.0)
    elif u < 0.9:
        c = rnd.choice([-1.0, 1.0]) * 10.0 ** rnd.uniform(1, 8)
    else:
        c = rnd.uniform(-1.0, 1.0) * 1e-3
    u = rnd.random()
    if u < 0.15:
        return (c, c)
    w = rnd.uniform(1.0, 7.0) if u < 0.3 else 10.0 ** rnd.uniform(-15, 0)
    return (c - w * rnd.random(), c + w * rnd.random())


def trig_row():
    x = trig_input()
    out = [img_trig(x, mp.sin, mp.pi / 2, -mp.pi / 2), img_trig(x, mp.cos, mp.mpf(0), mp.pi), img_tan(x)]
    return list(x) + [b for p in out for b in p]


def unit_row():
    u = rnd.random()
    if u < 0.15:
        x = (rnd.uniform(-1, 1),) * 2
    elif u < 0.3:
        c = rnd.choice([-1.0, 1.0])
        w = 10.0 ** rnd.uniform(-16, -2)
        x = (c - w * rnd.random(), c + w * rnd.random())
    elif u < 0.35:
        c = rnd.choice([-1.0, 1.0]) * rnd.uniform(1.5, 3.0)
        x = (c - 0.1, c + 0.1)
    else:
        c = rnd.uniform(-1, 1)
        w = 10.0 ** rnd.uniform(-16, 0)
        x = (max(-1.0, c - w * rnd.random()), min(1.0, c + w * rnd.random()))
    out = [img_acos(x), img_clipped(x, mp.asin, -1, 1), img_clipped(x, safe_atanh, -1, 1)]
    return list(x) + [b for p in out for b in p]


def expo_row():
    v = rnd.uniform(-30.0, 30.0) if rnd.random() < 0.5 else value(-5, 2.8)
    x = interval(v)
    out = [img_increasing(x, mp.exp), img_increasing(x, mp.expm1), img_increasing(x, mp.sinh), img_cosh(x),
           img_increasing(x, mp.tanh), img_increasing(x, mp.asinh), img_increasing(x, real_cbrt),
           img_increasing(x, mp.atan)]
    return list(x) + [b for p in out for b in p]


def loga_row():
    u = rnd.random()
    if u < 0.7:
        x = interval(abs(value()), straddle=0.0)
    elif u < 0.85:
        x = interval(rnd.uniform(-1.5, 3.0), straddle=0.3)
    else:
        x = interval(rnd.uniform(0.5, 2.0), straddle=0.0)
    out = [img_clipped(x, safe_log, 0, None), img_clipped(x, safe_log1p, -1, None), img_clipped(x, mp.acosh, 1, None)]
    return list(x) + [b for p in out for b in p]


def fpow_row():
    x = interval(value(-3, 3), straddle=0.15)
    n = rnd.randint(-7, 7)
    return list(x) + [float(n)] + list(img_fpow(x, n))


def pow_row():
    u = rnd.random()
    if u < 0.85:
        x = interval(abs(value(-3, 3)), straddle=0.0)
    elif u < 0.95:
        x = interval(abs(value(-3, 3)), straddle=1.0)
    else:
        x = interval(-abs(value(-3, 3)), straddle=0.0)
    y = interval(rnd.uniform(-5.0, 5.0), straddle=0.1)
    return list(x) + list(y) + list(img_pow(x, y))


def hypot_row():
    x, y = interval(), interval()
    return list(x) + list(y) + list(img_hypot(x, y))


def products_row():
    """Random boxes; half of them with c * d close to a * b (cancellation), some with a = b straddling zero."""
    a, b = interval(), interval()
    u = rnd.random()
    if u < 0.4:
        d = interval()
        dv = (d[0] + d[1]) / 2 or 1.0
        cv = ((a[0] + a[1]) / 2) * ((b[0] + b[1]) / 2) / dv
        c = interval(cv if cv != 0.0 else 1.0, straddle=0.0)
    elif u < 0.5:
        s = abs(value())
        a = b = (-s * rnd.uniform(0.01, 1.0), s * rnd.uniform(0.01, 1.0))
        c, d = interval(), interval()
    else:
        c, d = interval(), interval()
    A, B, C, D = ival(a), ival(b), ival(c), ival(d)
    out = [outward(A * B + C), outward(A * B - C * D), outward(A * B + C * D)]
    return list(a) + list(b) + list(c) + list(d) + [v for p in out for v in p]


def quadratic_row():
    """Point coefficients: random, or from two roots (one of them near zero for cancellation)."""
    if rnd.random() < 0.5:
        a, b, c = value(-2, 2), value(-2, 2), value(-2, 2)
    else:
        r1, r2 = value(-3, 3), value(-8, 3)
        a = value(-1, 1)
        b, c = -a * (r1 + r2), a * r1 * r2
    A, B, C = mp.mpf(a), mp.mpf(b), mp.mpf(c)
    disc = B * B - 4 * A * C
    if disc < 0:
        return [a, b, c, -1.0, math.nan, math.nan]
    s = mp.sqrt(disc)
    t1, t2 = (-B - s) / (2 * A), (-B + s) / (2 * A)
    return [a, b, c, 1.0 if disc > 0 else 0.0, float(min(t1, t2)), float(max(t1, t2))]


def section(name, gen, n=N):
    rows = [" [" + " ".join(fmt(v) for v in gen()) + "]" for _ in range(n)]
    return " :" + name + "\n [" + "\n".join(rows) + "]"


def main():
    parts = [section("binary", binary_row), section("unary", unary_row), section("trig", trig_row),
             section("unit", unit_row), section("expo", expo_row), section("loga", loga_row),
             section("fpow", fpow_row), section("pow", pow_row), section("hypot", hypot_row),
             section("products", products_row), section("quadratic", quadratic_row)]
    with open(OUT, "w") as f:
        f.write(";; generated by utils/fastmath/dev/generate_efloat_reference.py\n{\n")
        f.write("\n".join(parts))
        f.write("}\n")


if __name__ == "__main__":
    main()
