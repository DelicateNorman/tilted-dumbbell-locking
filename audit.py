"""Numerical audit, independent of the Arb Hessian. No certification here."""

import mpmath as m

m.mp.dps = 90
F = m.mpf

# Geometry constructed in the lab frame, without solving by odds formulas.
phi = m.acos(F("0.999185"))
x = [F(".3853"), F(1)]
y = [F(".3526"), F(".7958")]
A = x
B = [u * m.exp(1j * phi) for u in y]


def residual(p, q):
    accA = [
        sum(w * (b - a) / abs(b - a) ** 3 for w, b in zip((1 - q, q), B)) for a in A
    ]
    accB = [
        sum(w * (a - b) / abs(a - b) ** 3 for w, a in zip((1 - p, p), A)) for b in B
    ]
    return m.im(accA[0] - accA[1]), m.im((accB[0] - accB[1]) * m.exp(-1j * phi))


p, q = m.findroot(residual, (F(".99"), F(".99")))
a = (1 - p) * A[0] + p * A[1]
b = (1 - q) * B[0] + q * B[1]
r = abs(b - a)
sa = m.sqrt((1 - p) * abs(A[0] - a) ** 2 + p * abs(A[1] - a) ** 2)
sb = m.sqrt((1 - q) * abs(B[0] - b) ** 2 + q * abs(B[1] - b) ** 2)
z = sb / (sa + sb)
ma = [z * (1 - p), z * p]
mb = [(1 - z) * (1 - q), (1 - z) * q]
force = sum(
    t * w * (v - u) / abs(v - u) ** 3 for v, w in zip(B, mb) for u, t in zip(A, ma)
)
speed = m.sqrt(m.re(force / (b - a)) / (z * (1 - z)))
center = z * a + (1 - z) * b
mom = speed * sum(weight * abs(u - center) ** 2 for u, weight in zip(A + B, ma + mb))


# Fix the FIRST rod horizontally. Free shape coordinates are two Cartesian
# translations of B's center, and its angle relative to A.
def amended(dx, dy, t):
    shift = dx + 1j * dy
    rot = m.exp(1j * t)
    ua = [u - a for u in A]
    ub = [shift + (u - b) * rot for u in B]
    cm = z * sum(w * v for v, w in zip(ua, (1 - p, p))) + (1 - z) * sum(
        w * v for v, w in zip(ub, (1 - q, q))
    )
    inertia = sum(w * abs(v - cm) ** 2 for w, v in zip(ma + mb, ua + ub))
    grav = -sum(w * t / abs(u - v) for u, t in zip(ua, ma) for v, w in zip(ub, mb))
    return grav + mom**2 / (2 * inertia)


base = (m.re(b - a), m.im(b - a), F(0))


def derivative(i, j=-1):
    return m.diff(amended, base, tuple(int(k == i) + int(k == j) for k in range(3)))


g = m.matrix([derivative(i) for i in range(3)])
h = m.matrix(3)
for i in range(3):
    for j in range(3):
        h[i, j] = derivative(i, j)
ev = m.eigsy(h, eigvals_only=True)
# Pull back to the relative-distance increment and the two absolute swings.
xx, yy, _ = base
T = m.matrix([[xx, yy, 0], [yy, -xx, 0], [0, -1, 1]])
matched = T.T * h * T / (z * (1 - z))
if not (m.norm(g) < F("1e-75") and m.norm(h - h.T) < F("1e-75") and min(ev) > 0):
    raise ArithmeticError("stationarity or definiteness")
print("light fractions", m.nstr(1 - p, 22), m.nstr(1 - q, 22))
print(
    "rate squared",
    m.nstr(speed**2, 22),
    "scaled momentum",
    m.nstr(mom / (z * (1 - z)), 22),
)
print("gradient norm", m.nstr(m.norm(g), 5))
print("Cartesian-gauge eigenvalues", *[m.nstr(k, 18) for k in ev])
print(
    "pulled-back leading minors",
    *[m.nstr(m.det(matched[:i, :i]), 22) for i in (1, 2, 3)],
)
