"""Direct numerical test of the phase, sign and amplitude in (10)."""

import numpy as np
from scipy.special import loggamma
from scipy.integrate import solve_ivp


def error(lam, K):
    p = -lam / 2
    h = 1 / (np.hypot(1, np.exp(np.pi * p)) + np.exp(np.pi * p))
    x = K * np.sqrt(2)
    omega = x * x / 4 - p * np.log(x) + np.pi / 4 + loggamma(0.5 + 1j * p).imag / 2
    co, si = np.cos(omega), np.sin(omega)
    rot = np.array([[co, si], [-si, co]])
    approximation = rot @ np.array([[0.0, -h], [1 / h, 0.0]]) @ rot

    def rhs(z, v):
        q = z * z + lam
        return [v[2], v[3], -q * v[0], -q * v[1]]

    transfer = solve_ivp(
        rhs, [-K, K], [1.0, 0.0, 0.0, 1.0], method="DOP853", atol=1e-12, rtol=1e-12
    )
    assert transfer.success

    def cut(z):
        w = np.sqrt(z * z + lam)
        return np.array([[np.sqrt(w), 0.0], [z / (2 * w**2.5), 1 / np.sqrt(w)]])

    actual = cut(K) @ transfer.y[:, -1].reshape(2, 2) @ np.linalg.inv(cut(-K))
    return np.linalg.norm(approximation - actual) / np.linalg.norm(actual)


if __name__ == "__main__":
    for lam in [-1, 0, 1, 2, 4]:
        vals = [error(lam, K) for K in (20, 40)]
        print("Weber", lam, *vals, flush=True)
        assert vals[1] < 0.01 and vals[1] < 0.4 * vals[0]
