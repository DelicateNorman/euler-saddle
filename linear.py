"""Diagnostics for the adjoint response used only in the shear appendix."""

from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
from scipy.integrate import quad
import numpy as np


def adj(t, n):
    j = np.arange(-n, n + 1)
    a = j * j / (1.0 + j * j)
    # i sin(x) g, with A on the output
    L = diags([a[1:] / 2, -a[:-1] / 2], [-1, 1], format="csr")
    initial = np.zeros(2 * n + 1)
    initial[n] = 1
    v = expm_multiply(t * L, initial)
    if abs(v[n] - 1) > 1.0e-11:
        raise ArithmeticError()
    return np.linalg.norm(v)


def run():
    for t in [2, 4, 8, 16, 32, 64, 128]:
        v = adj(t, 3 * t + 32)
        w = adj(t, 6 * t + 64)
        print("time", t, "norm", v, "scaled", v / np.sqrt(t), "change", abs(v - w))
        if abs(v - w) > 1.0e-8:
            raise ArithmeticError()
    for d in [0.2, 0.07, 0.01, 0.002]:
        val = (
            quad(
                lambda x: d * d / (d * d + np.sin(x) ** 2), 0, np.pi / 2, epsabs=1.0e-13
            )[0]
            * 2
            / np.pi
        )
        print("resolvent integral", d, val)
        if abs(val - d / np.hypot(1, d)) > 1.0e-10:
            raise ArithmeticError()


if __name__ == "__main__":
    run()
