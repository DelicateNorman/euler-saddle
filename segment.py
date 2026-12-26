"""One short exact Euler segment. Real Fourier coefficients and inversion symmetry."""

from fractions import Fraction as Q
from math import isqrt
from collections import defaultdict
import json
import sys


def require(b):
    if not b:
        raise ValueError("invalid input")


def parse(z):
    require(type(z) in (int, str))
    return Q(z)


def root_floor(z):
    base = 10**28
    return Q(isqrt(z.numerator * base**2 // z.denominator), base)


def root_ceil(z):
    t = root_floor(z)
    return t if t * t == z else t + Q(1, 10**28)


def sq(A):
    return sum((v * v for v in A.values()), Q(0))


def dist2(A):
    ans = sq(A) + 1 - 2 * abs(A.get((1, 0), 0)) - 2 * abs(A.get((0, 1), 0))
    require(ans >= 0)
    return ans


def add(R, k, v):
    R[k] += v
    if not R[k]:
        del R[k]


def transport(A, B, R, factor):
    for (p, q), a in A.items():
        t = factor * a / (p * p + q * q)
        for (u, v), b in B.items():
            cross = p * v - q * u
            if cross:
                add(R, (p + u, q + v), cross * t * b)


def read(data):
    T = parse(data["duration"])
    require(T > 0 and type(data["coefficients"]) is list and data["coefficients"])
    arr = []
    for row in data["coefficients"]:
        require(type(row) is list)
        A = {}
        for line in row:
            require(type(line) is list and len(line) == 3)
            p, q, c = line
            require(type(p) is int and type(q) is int and (p or q) and (p, q) not in A)
            A[p, q] = parse(c)
        require(all(A.get((-p, -q)) == v for (p, q), v in A.items()))
        arr.append(A)
    return T, arr


def bound(data):
    T, a = read(data)
    ans = defaultdict(Q)
    res = [defaultdict(Q) for i in range(2 * len(a) - 1)]
    lip = Q(0)
    for i, A in enumerate(a):
        for k, c in A.items():
            add(ans, k, c)
            if i:
                add(res[i - 1], k, i * c)
            lip += T * (abs(k[0]) + abs(k[1])) * abs(c)
        for j, B in enumerate(a):
            transport(A, B, res[i + j], T)
    N = max(64, int(2 * lip) + 1)
    exp_bound = (1 - lip / N) ** (-N)
    err = exp_bound * sum(root_ceil(sq(A)) / (i + 1) for i, A in enumerate(res))
    initial = root_ceil(dist2(a[0]))
    final = max(Q(0), root_floor(dist2(ans)) - err)
    return initial, final, err


if __name__ == "__main__":
    with open(sys.argv[1]) as f:
        data = json.load(f)
    start, end, error = bound(data)
    print(
        "outward in 1e-16 units: initial at most",
        -((-start * 10**16) // 1),
        "final at least",
        (end * 10**16) // 1,
        "residual error at most",
        -((-error * 10**16) // 1),
    )
