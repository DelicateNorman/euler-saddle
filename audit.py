"""Independent interaction sum, control inputs and model checks."""

from flint import fmpq as F, arb, ctx
import json
import copy
import segment as cert
from collections import defaultdict
from itertools import combinations


def cross_check(d):
    ctx.prec = 128
    T = F(d["duration"])
    terms = [
        (i, (p, q), F(a)) for i, row in enumerate(d["coefficients"]) for p, q, a in row
    ]
    rows = [defaultdict(F) for _ in range(2 * len(d["coefficients"]) - 1)]
    lip = F(0)
    last = defaultdict(F)
    first = defaultdict(F)
    for i, (a, b), v in terms:
        lip += T * (abs(a) + abs(b)) * abs(v)
        if i:
            rows[i - 1][a, b] += v * i
        else:
            first[a, b] += v
        last[a, b] += v
    norms = {k: p * p + q * q for _, k, _ in terms for p, q in [k]}
    for (i, p, v), (j, q, w) in combinations(terms, 2):
        x, y = p
        u, z = q
        if norms[p] != norms[q]:
            rows[i + j][x + u, y + z] += (
                T
                * v
                * w
                * F((x * z - y * u) * (norms[q] - norms[p]), norms[p] * norms[q])
            )
    totals = [sum(v * v for v in a.values()) for a in rows]
    if any(totals[:8]) or any(not t for t in totals[8:]):
        raise ArithmeticError("residual degrees")
    print("residual degrees present", [i for i, t in enumerate(totals) if t])

    def raw(A):
        for k in ((1, 0), (-1, 0), (0, -1), (0, 1)):
            if A[k] <= 0:
                raise ArithmeticError()
            A[k] -= F(1, 2)
        return arb(sum(t * t for t in A.values())).sqrt()

    d0 = raw(first)
    d1 = raw(last)
    r = sum(arb(q).sqrt() / (i + 1) for i, q in enumerate(totals)) * arb(lip).exp()
    print("initial", d0, "polynomial endpoint", d1.str(14), "residual cost", r.str(14))
    if not (d0 == arb(1) / 32 and d1 - r > arb("0.03155113")):
        raise ArithmeticError()
    return d1, r


def controls(d):
    cases = []
    for T in [0, -1, True, 1.0]:
        cases.append(dict(d, duration=T))
    for row in [
        [[0, 0, 1]],
        [[1, 0, 1]],
        [[1, 0, 1], [-1, 0, 2]],
        [[1.0, 0, 1]],
        [[1, 0, 1], [1, 0, 1]],
        [[1, 0, True]],
        [[]],
    ]:
        cases.append(dict(d, coefficients=[row]))
    cases.append(dict(d, coefficients=[]))
    for z in cases:
        try:
            cert.bound(z)
        except ValueError:
            continue
        raise ArithmeticError("accepted invalid input")
    print("rejected", len(cases), "malformed inputs")
    for n in [0, 1, 2]:
        w = copy.deepcopy(d)
        w["coefficients"] = w["coefficients"][: n + 1]
        start, end, _ = cert.bound(w)
        if end > start:
            raise ArithmeticError("unexpected lower bound")
        print("shortened degree", n, "does not certify growth")


if __name__ == "__main__":
    with open("example.json") as f:
        data = json.load(f)
    controls(data)
    cross_check(data)
