"""Diagnostic symbolic checks and exact sampled inequalities; see sections 3-5."""

import random
from fractions import Fraction as Q
import sympy as s

x, y, a, b, r, p, H = s.symbols("x y a b r p H", positive=True)
g = r * r + H
am = 1 / (2 * g)
print("trace coefficient", s.factor((s.diff(am, r, 2) + s.diff(am, r) / r) * g**2))
print("mass penalty", s.factor(a * a / (1 - p) + b * b / p - (a + b) ** 2))
print(
    "Simpson slack",
    s.factor((a * a + 3 * b * b) / 4 - 3 * (a * a + b * b + 4 * a * b) / 24),
)


def rot(g):
    return y * s.diff(g, x) - x * s.diff(g, y)


d = s.sqrt((x - a) ** 2 + y * y)
V = -1 / d
print(
    "single-pair angular identities:",
    s.factor(rot(V) + a * y / d**3),
    s.factor(rot(rot(V)) - a * x / d**3 + 3 * a * a * y * y / d**5),
)
print(
    "distance equality",
    s.expand(
        (x - 2 * a * (1 - p)) ** 2
        - (x + 2 * a * p) ** 2
        + 4 * a * (x + a * (2 * p - 1))
    ),
)
print(
    "squared radii lower bound at eta=1/4",
    s.sqrt(3) * s.sqrt(1 - s.Rational(1, 4)) - s.Rational(1, 2),
)
# Independent finite rational stress cases for both geometric alternatives
rng = random.Random(147)
for kind in [0, 1]:
    n = 0
    for _ in range(18000):
        a, b, c = [Q(rng.randint(1, 999), 1000) for _ in range(3)]
        if not kind:
            a, b = max(a, b), min(a, b)
        y0 = Q(rng.randint(1, 4800), 1000)
        y1 = y0 + 2 * b
        t = y0 + Q(rng.randint(1, 999), 1000) * (y1 - y0)
        mid = c * t
        if (mid <= a) != bool(kind):
            continue
        dist2 = mid**2 + (y0 + b) ** 2 - 2 * mid * (y0 + b) * c
        if dist2 <= (a + b) ** 2:
            continue
        lhs = (
            (1 + a / (2 * mid)) * c * c * (t - y0) * (y1 - t) / ((1 - c * c) * y0 * y1)
        )
        if not lhs < Q(3, 4):
            raise ArithmeticError("angle bound")
        n += 1
    print("geometry", kind, "rational stress cases", n)
