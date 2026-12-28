"""Validated half-cycle transfer using polynomial residuals and real balls."""

import json
import sys
from flint import arb, arb_mat, arb_poly, ctx

ctx.prec = 192


def need(cond):
    if not cond:
        raise ValueError("insufficient enclosure or invalid certificate")


def ends(e):
    def f(x):
        return 1 + x**4 + x**5 - e * x**2

    def bracket(lo, hi, sign):
        lo, hi = arb(lo), arb(hi)
        for _ in range(155):
            x = (lo + hi) / 2
            if f(x) * sign > 0:
                hi = x
            elif f(x) * sign < 0:
                lo = x
            else:
                break
        need(f(lo) * sign < 0 and f(hi) * sign > 0 and lo > 0)
        return lo.union(hi)

    return bracket(0, 1, -1), bracket(1, e, 1)


def equation(e, n, a, b, i, m):
    t = arb_poly([arb(i) / m, arb(1) / m])
    d = t * t + (1 - t) ** 2
    u = a * (1 - t) ** 2 + b * t * t
    p = (
        u**3
        + (a + b + 1) * u**2 * d
        + (a * a + a * b + b * b + a + b) * u * d**2
        + d**3 * (1 / (a * b))
    )
    A = p * d**2 * u**2
    B = (p.derivative() * d - p * d.derivative()) * d * u**2 * (arb(1) / 2)
    j = arb(24 * n - 25) / 16
    k = n - arb(3) / 4
    beta = (n - 1) * (n + 1) * (n + 2)
    C = (
        4
        * (
            e * j * d**3 * u**2
            - (j + k) * d**5
            + (arb(beta) / 2 - j + k) * u**4 * d
            + (3 * k / 2 - j) * u**5
        )
        * (arb(1) / (m * m))
    )
    return A, B, C


def norm(p):
    return sum(map(abs, p.coeffs()), arb(0))


def local(A, B, C, order):
    lower = A[0] - sum(map(abs, A.coeffs()[1:]), arb(0))
    need(lower > 0)
    bound = 1 + (norm(B) + norm(C)) / lower
    growth = bound.exp()
    aa, bb, cc = A.coeffs(), B.coeffs(), C.coeffs()

    def col(x, y):
        r = [arb(x), arb(y)]
        for j in range(order - 1):
            v = sum(
                aa[i] * ((j + 2 - i) * (j + 1 - i)) * r[j + 2 - i]
                for i in range(1, min(j + 1, len(aa)))
            )
            v += sum(
                bb[i] * (j + 1 - i) * r[j + 1 - i] for i in range(min(j + 1, len(bb)))
            )
            v += sum(cc[i] * r[j - i] for i in range(min(j + 1, len(cc))))
            r.append((-v / (aa[0] * ((j + 2) * (j + 1)))).mid())
        f = arb_poly(r)
        g = f.derivative()
        residual = A * g.derivative() + B * g + C * f
        error = arb(0, (growth * norm(residual) / lower).upper())
        return [f(1) + error, g(1) + error]

    return arb_mat([col(1, 0), col(0, 1)]).transpose()


def trace(e, n, m, order=32):
    a, b = ends(e)

    def steps(lo, hi):
        if hi - lo == 1:
            return local(*equation(e, n, a, b, lo, m), order)
        j = (lo + hi) // 2
        return steps(j, hi) * steps(lo, j)

    M = steps(0, m)
    det = M.det()
    need(det > 0)
    return (M[0, 0] * M[1, 1] + M[0, 1] * M[1, 0]) / det


def check(row):
    need(type(row) is list and len(row) == 5)
    e, n, m, v, tag = row
    need(all(type(x) is int for x in row[:4]))
    need(4 <= e <= 500 and 2 <= n <= 1500 and 10 <= m <= 20000 and abs(v) <= 10**14)
    need(type(tag) is str and tag in ("stable", "growing"))
    x = trace(e, n, m)
    need(v < 10**8 * x and 10**8 * x < v + 1)
    need(abs(x) > 1 if tag == "growing" else abs(x) < 1)
    return x


def rows(path):
    with open(path, encoding="utf-8") as f:
        data = json.load(f)
    need(type(data) is list and 0 < len(data) <= 200)
    return data


if __name__ == "__main__":
    need(len(sys.argv) == 2)
    for row in rows(sys.argv[1]):
        print(row, check(row))
