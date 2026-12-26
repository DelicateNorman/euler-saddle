"""Value-density diagnostics and an independent quadrature of the limiting cost."""

import numpy as np
from scipy import special, integrate
import mpmath as mp


def density(t, s):
    q2 = (np.asarray(t) / 2) ** 2
    return special.ellipkm1(abs(q2 - s * s) / (1 - np.minimum(q2, s * s))) / (
        np.pi**2 * np.sqrt(1 - np.minimum(q2, s * s))
    )


def diff(z):
    def f(x):
        return special.xlogy(x, np.abs(x))

    return (f(z - 2) + f(z + 2)) / 2 - f(z)


def cdf_gap(s, z):
    upper = min(2 / s, z)
    return integrate.quad(
        lambda t: np.pi**2 * (density(t * s, 0) - density(t * s, s)),
        0,
        upper,
        points=[2] if upper > 2 else [],
        epsabs=2e-11,
        epsrel=2e-11,
    )[0]


def verify():
    mp.mp.dps = 65

    def dist(t, s):
        q = t / 2
        lim = mp.asin(mp.sqrt((1 - q * q) / (1 - s * s))) if q > s else mp.pi / 2
        return 1 - 2 / mp.pi**2 * mp.quad(
            lambda a: mp.acos(
                min(1, q / mp.sqrt(mp.cos(a) ** 2 + s * s * mp.sin(a) ** 2))
            ),
            [0, lim],
        )

    def fun(z):
        def f(y):
            return y * mp.log(abs(y)) if y else mp.mpf(0)

        return ((f(z + 2) + f(z - 2)) / 2 - f(z)) ** 2

    mass = 2 * mp.quad(fun, [0, 1, 2, 4, 10, 100, 10000, mp.mpf(10) ** 17]) / mp.pi**2
    print("direct integral up to 1e17", mp.nstr(mass, 24))
    if abs(mass - mp.mpf(4) / 3) > mp.mpf("1e-15"):
        raise ArithmeticError()
    for k in [3, 7, 11]:
        s = mp.mpf(2) ** (-k)
        err = []
        asym = []
        for j in [1, 3, 4, 5, 8, 11]:
            z = mp.mpf(j) / 2
            integral = (dist(z * s, 0) - dist(z * s, s)) * mp.pi**2 / s
            err.append(abs(float(integral) - cdf_gap(float(s), float(z))))
            asym.append(abs(float(integral) - diff(float(z))))
        print("power", k, "CDF discrepancy", max(err), "profile discrepancy", max(asym))
        if max(err) > 5e-9:
            raise ArithmeticError()
    for s in [0.02, 0.2, 0.4]:
        q = (
            2
            * integrate.quad(
                lambda t: density(t, s),
                0.0,
                2.0,
                points=[2 * s],
                epsabs=1e-10,
                epsrel=1e-10,
            )[0]
        )
        if abs(q - 1) > 1.0e-9:
            raise ArithmeticError("normalization")
        print("s, mass", s, q)


if __name__ == "__main__":
    verify()
