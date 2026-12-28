"""Cross-check finite enclosures with physical integration and algebra."""

import sympy as sp
from verify import rows, check
from physical import physical


def symbolic():
    n, r, e, v, w, R = sp.symbols("n r E v w R")
    beta = (n - 1) * (n + 1) * (n + 2)
    j = (24 * n - 25) / 16
    k = n - sp.Rational(3, 4)
    F = 1 - r**-2 - r**2 / e**2 - r**3 / e ** sp.Rational(5, 2)
    D = r * sp.diff(F, r) / 2
    q = beta * r**2 / (2 * e**2) - (n - 1) * (D - 3 * F / 2) - D / 4 - F / 16
    assert (
        sp.simplify(
            q
            - j
            + (j + k) / r**2
            - (beta / 2 - j + k) * r**2 / e**2
            - (3 * k / 2 - j) * r**3 / e ** sp.Rational(5, 2)
        )
        == 0
    )
    h, s, z = sp.symbols("h s z", positive=True)
    model = q.subs(
        [(n, sp.sqrt(2) * e + s * sp.sqrt(e)), (e, h**-4), (r, 1 + z**2 * h**2 / 2)]
    )
    assert (
        sp.simplify(sp.limit(model * h**2, h, 0) - 2 * s - 7 * sp.sqrt(2) * z**2 / 2)
        == 0
    )
    p = R**3 + (v + w + 1) * R**2 + (v * v + v * w + w * w + v + w) * R + 1 / (v * w)
    diff = sp.expand((R - v) * (w - R) * p - (R**2 * e - 1 - R**4 - R**5))
    assert sp.degree(diff, R) <= 2 and diff.coeff(R, 0) == 0
    print("normal form, critical scaling and polynomial division OK")


def run():
    symbolic()
    data = rows("cases.json")
    for row in data:
        e, n = row[:2]
        x = physical(e, n, 2e-12)
        err = abs(x - (row[3] + 0.5) * 1e-8)
        print(e, n, "whole period", x, "error vs bin center", err, flush=True)
        assert err < 5e-8 and (abs(x) > 1) == (row[-1] == "growing")
    for i, x in [
        (0, True),
        (1, 13),
        (2, 1),
        (3, data[0][3] + 1),
        (4, "growing"),
        (4, "unstable"),
    ]:
        row = data[0].copy()
        row[i] = x
        try:
            check(row)
        except ValueError:
            continue
        raise AssertionError(row)
    print("six altered rows rejected")


if __name__ == "__main__":
    run()
