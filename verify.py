"""Interval part of the lower bound. Exact stationarity is algebraic; see proof."""

from flint import arb as B, arb_mat, ctx

ctx.prec = 192
CASE = ("0.3853", "1", "0.3526", "0.7958", "0.999185")
TARGET = B("0.01013")


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def scale(a, b):
    return [a * c for c in b]


def cross_axis(x, y, e, f):
    return [y * b - x * a for a, b in zip(e, f)]


def j(v):
    return [-v[1], v[0]]


def minors(h):
    out = []
    for n in (1, 2, 3):
        m = arb_mat([[h[r, k] for k in range(n)] for r in range(n)])
        v = m.det()
        check(v > 0, "Hessian minor " + str(n))
        out.append(v)
    return out


def certify(case, threshold=TARGET, mass_a=None):
    x0, x1, y0, y1, c = map(B, case)
    check(x1 > x0 and x0 > 0 and y1 > y0 and y0 > 0 and -1 < c < 1, "disjoint rays")
    e = [B(1), B(0)]
    f = [c, (1 - c * c).sqrt()]

    def kernel(x, y):
        v = cross_axis(x, y, e, f)
        d = dot(v, v)
        check(d > 0, "distance")
        return 1 / (d * d.sqrt())

    a, b, k, d = [kernel(x, y) for x in (x0, x1) for y in (y0, y1)]
    u = -x0 * (a - b) / (x1 * (k - d))
    v = -y0 * (a - k) / (y1 * (b - d))
    check(u > 0 and v > 0, "tip odds")
    p = u / (1 + u)
    q = v / (1 + v)
    check(all(z > threshold for z in (p, q, 1 - p, 1 - q)), "tip fraction")
    X = x0 + p * (x1 - x0)
    Y = y0 + q * (y1 - y0)
    sa = (x1 - x0) * (p * (1 - p)).sqrt()
    sb = (y1 - y0) * (q * (1 - q)).sqrt()
    R = cross_axis(X, Y, e, f)
    r2 = dot(R, R)
    omega = ((1 - q) * y0 * a + q * y1 * b) / Y
    check(omega > 0 and r2 > 0, "rate or separation")
    z = sb / (sa + sb) if mass_a is None else B(mass_a)
    check(0 < z < 1, "body mass")
    inertia = r2 + sa * sa / (1 - z) + sb * sb / z
    H = arb_mat(3, 3)
    H[0, 0] = omega * r2 * (4 * r2 / inertia - 1)
    for x, wa in ((x0, 1 - p), (x1, p)):
        for y, wb in ((y0, 1 - q), (y1, q)):
            delta = cross_axis(x, y, e, f)
            offset_a = scale(x - X, e)
            offset_b = scale(y - Y, f)
            tangent = [R, scale(-1, j(offset_a)), j(offset_b)]
            curvature = [B(0), dot(delta, offset_a), -dot(delta, offset_b)]
            for i, vi in enumerate(tangent):
                for col, vl in enumerate(tangent):
                    H[i, col] += (
                        wa
                        * wb
                        * kernel(x, y)
                        * (
                            dot(vi, vl)
                            + (curvature[i] if i == col else 0)
                            - 3 * dot(delta, vi) * dot(delta, vl) / dot(delta, delta)
                        )
                    )
    return {
        "light A": 1 - p,
        "light B": 1 - q,
        "mass A": z,
        "r": r2.sqrt(),
        "omega squared": omega,
        "scaled momentum": inertia * omega.sqrt(),
        **{"minor " + str(i): t for i, t in enumerate(minors(H), 1)},
    }


def main():
    for name, value in certify(CASE).items():
        print(name, value.str(17))
    print(
        "PASS: tilt, disjoint segments, physical angular speed, all fractions > 0.01013, positive definite"
    )
    for label, args in [
        ("collinear", dict(case=CASE[:-1] + ("1",))),
        ("sign of mass ratio", dict(case=(".8", "1", ".2", ".3", ".99"))),
        ("inflated threshold", dict(case=CASE, threshold=B(".01014"))),
        ("wrong body split", dict(case=CASE, mass_a=".9")),
    ]:
        try:
            certify(**args)
        except ArithmeticError as err:
            print("rejected", label, ":", str(err))
        else:
            raise RuntimeError("unexpected pass: " + label)


if __name__ == "__main__":
    main()
