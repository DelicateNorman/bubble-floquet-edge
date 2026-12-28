"""Numerical comparison in (a,R^3 da/dt); no normal-form coefficients."""

import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
import math


def physical(e, n, tol=2e-11, whole=True):
    def U(r):
        return r**-2 + r * r + r**3

    a = brentq(lambda r: U(r) - e, 1e-3, 1, xtol=1e-15)
    b = brentq(lambda r: U(r) - e, 1, e, xtol=1e-15)
    # Synthetic division of R^2(E-U).
    p, remainder = np.polydiv([-1.0, -1.0, 0.0, e, 0.0, -1.0], [-1.0, a + b, -a * b])
    assert max(abs(remainder)) < 1e-7

    def rhs(theta, v):
        r = a + (b - a) * math.sin(theta) ** 2
        speed = math.sqrt(2 * r**5 / (((p[0] * r + p[1]) * r + p[2]) * r + p[3]))
        rdd = (2 * r**-5 - 3 - 2 / r - 3 * (e - U(r)) / r**3) / r
        k = (n - 1) * ((n + 1) * (n + 2) - r * r * rdd)
        f = speed / r**3
        g = -k * speed
        return [f * v[2], f * v[3], g * v[0], g * v[1]]

    res = solve_ivp(
        rhs,
        [0, math.pi if whole else math.pi / 2],
        [1.0, 0.0, 0.0, 1.0],
        method="DOP853",
        atol=tol,
        rtol=tol,
    )
    assert res.success
    A, B, C, D = res.y[:, -1]
    return (A + D) / 2 if whole else A * D + B * C


if __name__ == "__main__":
    for e in [8, 12, 16, 24, 32, 48, 64]:
        k = math.ceil(math.sqrt(2) * e)
        for n in range(k - 1, k + 6):
            print(e, n, physical(e, n, 1e-8, False), flush=True)
