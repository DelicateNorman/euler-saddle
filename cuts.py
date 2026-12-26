"""Numerical controls for the smooth logarithmic test. No time integration."""

import numpy as np
from scipy.special import expit


def quantities(u, v, a, b, d):
    r, s = np.cos(u), np.cos(v)
    p, q = np.sin(u), np.sin(v)
    eta = d**1.25
    R, S = r * r + eta**2, s * s + eta**2
    X, Y = 0.5 * np.log(R), 0.5 * np.log(S)
    J = a * r * s - b * p * q
    Z = 0.5 * np.log(J * J + d * d)
    scale = np.log(1 / d) / 4
    z = (X - Y) / scale
    w = np.clip(z, -0.9999, 0.9999)
    m = expit(2 * w / (1 - w * w))
    chi = 2 * m - 1
    prim = 4 * m * (1 - m) * (1 + w * w) / (1 - w * w) ** 2 / scale
    err = X + Y - Z
    A = -p * r / R
    B = -q * s / S
    du = A * (1 + chi + prim * err) - chi * J * (-a * p * s - b * r * q) / (
        J * J + d * d
    )
    dv = B * (-1 + chi - prim * err) - chi * J * (-a * r * q - b * p * s) / (
        J * J + d * d
    )
    return X - Y + chi * err, du, dv


def controls():
    rng = np.random.default_rng(6403)
    for d in [0.1, 0.02, 0.005]:
        a = 1 - d / 8
        b = 0.8 * d
        u, v = rng.uniform(0, 2 * np.pi, (2, 400))
        f, du, dv = quantities(u, v, a, b, d)

        def at(x, y):
            return quantities(x, y, a, b, d)[0]

        step = 1.0e-7
        err = max(
            abs((at(u + step, v) - at(u - step, v)) / (2 * step) - du).max(),
            abs((at(u, v + step) - at(u, v - step)) / (2 * step) - dv).max(),
        )
        print("cut derivative", d, err)
        if err > 3.0e-5 or abs(f - at(u + np.pi, v)).max() > 1.0e-9:
            raise ArithmeticError()
    for d in [0.2, 0.1, 0.05, 0.025, 0.0125]:
        n = 1024
        u = (np.arange(n) + 0.5) * np.pi / n
        v = u[:, None]
        a = 1.0
        b = d
        f, du, dv = quantities(u, v, a, b, d)
        e = (
            du * (a * np.cos(u) * np.sin(v) + b * np.sin(u) * np.cos(v))
            - dv * (a * np.sin(u) * np.cos(v) + b * np.cos(u) * np.sin(v))
            + 2 * a * np.sin(u) * np.sin(v)
        )
        print(
            "scale",
            d,
            "transport defect",
            np.mean(e**2) ** 0.5,
            "normalized",
            (np.mean(e**2) * np.log(1 / d) / d) ** 0.5,
        )


if __name__ == "__main__":
    controls()
