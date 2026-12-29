"""Checks for the revised bubble question. The asymptotic proof is analytical."""

import sympy as sp
from mpmath import mp


def formal():
    e, s, z = sp.symbols("e s z", positive=True)
    root = sp.sqrt
    A = 7 * root(2) / 2
    lam = 2 * s / root(A)
    n = root(2) / e**2 + s / e
    tau = z * root(e) / A ** sp.Rational(1, 4)
    r = 1 + tau**2 / 2 + tau**4 / 24
    F = 1 - r**-2 - r**2 * e**4 - r**3 * e**5
    x2 = r**-2 - r**2 * e**4 - 3 * r**3 * e**5 / 2
    beta = (n - 1) * (n + 1) * (n + 2)
    V = (
        e
        / root(A)
        * (beta * r**2 * e**4 / 2 - (n - 1) * (x2 - 3 * F / 2) - x2 / 4 - F / 16)
    )
    c = (sp.Rational(11, 4) + 3 * root(2) * s**2 / 2) / root(A)
    a = -4 * root(2) / (3 * A ** sp.Rational(3, 2)) / 8
    b = (11 * s / (2 * A) - 6 * a * lam) / 4
    T = z + e * (a * z**3 + b * z)
    nu = lam + e * (c - 2 * b * lam - 3 * a)
    u = sp.diff(T, z)

    def D(w):
        return -sp.diff(w, z, 2) / (2 * w) + 3 * (sp.diff(w, z) / w) ** 2 / 4

    pulled = u * u * (T * T + nu) - D(u)

    def first(q):
        return sp.series(q, e, 0, 2).removeO()

    assert sp.simplify(first(V) - first(pulled)) == 0
    W = sp.Function("W")
    x = sp.Symbol("x")
    Dx = D(W(z)).subs(z, x)
    assert sp.simplify(D(u * W(T)) - D(u) - u * u * Dx.subs(x, T)) == 0
    assert sp.simplify(first(pulled + 2 * D(u)) - first(V)) != 0
    print("direct coefficient, Schwarzian sign, frequency transformation OK")


def numerical(logE):
    # Compare the exact potential (implicit inner radius via Taylor integration
    # of the radial ODE) to the transformed Weber potential.
    E = mp.mpf(2) ** logE
    A = 7 * mp.sqrt(2) / 2
    K = E ** (mp.mpf(1) / 16)
    d = (A * E) ** mp.mpf(".25")
    s = mp.sqrt(A) / mp.pi * (mp.log(E) / 2 + mp.log(2 * mp.sqrt(A) / mp.pi**2))
    n = mp.sqrt(2) * E + s * mp.sqrt(E)
    eps = 1 / mp.sqrt(E)
    lam = 2 * s / mp.sqrt(A)
    a = -mp.sqrt(2) / (6 * A ** mp.mpf("1.5"))
    b = (11 * s / (2 * A) - 6 * a * lam) / 4
    nu = lam + eps * (
        (mp.mpf("2.75") + mp.mpf("1.5") * mp.sqrt(2) * s * s) / mp.sqrt(A)
        - 2 * b * lam
        - 3 * a
    )

    def T(z):
        return z + eps * (a * z**3 + b * z)

    r0 = mp.findroot(lambda r: 1 - r**-2 - r * r / E**2 - r**3 / E ** mp.mpf("2.5"), 1)
    radius = mp.odefun(
        lambda u, Y: [
            Y[1],
            Y[0]
            - 2 * Y[0] ** 3 / E**2
            - mp.mpf("2.5") * Y[0] ** 4 / E ** mp.mpf("2.5"),
        ],
        0,
        [r0, 0],
    )
    max0 = max1 = 0
    for j in range(17):
        z = K * j / 16
        r, dr = radius(z / d)
        F = (dr / r) ** 2
        dd = 1 / r**2 - r * r / E**2 - 3 * r**3 / (2 * E ** mp.mpf("2.5"))
        v = (
            (n - 1) * (n + 1) * (n + 2) * r**2 / (2 * E**2)
            - (n - 1) * (dd - 3 * F / 2)
            - dd / 4
            - F / 16
        ) / d**2
        p = mp.diff(T, z)
        vt = (
            p * p * (T(z) ** 2 + nu)
            + mp.diff(T, z, 3) / (2 * p)
            - mp.mpf(".75") * (mp.diff(T, z, 2) / p) ** 2
        )
        max0 = max(max0, abs(v - z * z - lam))
        max1 = max(max1, abs(v - vt))
    print("log2 E", logE, "bare and corrected", mp.nstr(max0, 8), mp.nstr(max1, 8))
    assert max1 < max0 / 100
    return max1


def void():
    # Toy model on (0,infinity) with the correct first two factorial moments.
    def falling(n, k):
        return mp.fac(n) / mp.fac(n - k) if k <= n else 0

    assert [falling(2, k) * mp.mpf(".5") for k in (1, 2, 3)] == [1, 1, 0]
    assert abs(mp.exp(-1) - mp.mpf("0.5")) > 0.13
    print("third factorial moment and void test distinguish the models")


if __name__ == "__main__":
    mp.dps = 55
    formal()
    vals = [numerical(n) for n in (24, 36, 48)]
    assert vals[0] > vals[1] > vals[2]
    void()
