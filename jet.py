from segment import Q, transport, bound, defaultdict, json


def trial(T, amp, n):
    a = {(1, 0): Q(1, 2), (-1, 0): Q(1, 2), (0, 1): Q(1, 2), (0, -1): Q(1, 2)}
    a.update({(p, q): -p * q * amp for p in (1, -1) for q in (1, -1)})
    rows = [a]
    for j in range(n):
        R = defaultdict(Q)
        for k in range(j + 1):
            transport(rows[k], rows[j - k], R, -T / (j + 1))
        rows.append(R)
    return dict(
        duration=str(T),
        coefficients=[[[p, q, str(v)] for (p, q), v in A.items()] for A in rows],
    )


if __name__ == "__main__":
    z = trial(Q(1, 3), Q(1, 64), 8)
    print("terms", list(map(len, z["coefficients"])))
    print("approx", list(map(float, bound(z))))
    with open("example.json", "w") as f:
        json.dump(z, f, separators=(",", ":"))
        f.write("\n")
