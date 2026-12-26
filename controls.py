import json
from math import gcd
from fractions import Fraction as F
from verify import load, verify, certify, unique, BUDGETS


def reject(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise AssertionError("accepted a bad certificate")


def controls():
    d = load()
    reject(verify, [])
    reject(verify, {})
    reject(verify, dict(d, unknown=[]))
    reject(lambda s: json.loads(s, object_pairs_hook=unique), '{"5":[], "5":[]}')
    for R in BUDGETS:
        v = d[str(R)]
        for bad in [None, True, "3", 1.0, 8 * R + 1, -8 * R - 1]:
            reject(certify, R, [bad] + v[1:])
        reject(certify, R, v[1:])
        reject(certify, R, v + [0])
        reject(certify, R, [0] * len(v))
    print("Rejected 116 invalid inputs and 14 valid offset lists failing the target.")


def exhaust():
    count = equal = 0
    for N in range(2, 12):
        for mask in range(1, 2**N - 1):
            f = [(mask >> j) & 1 for j in range(N)]
            k = sum(f)
            ends = [i for i in range(N) if f[i] != f[i - 1]]
            R = len(ends) // 2
            if R < 2:
                continue
            count += 1
            overlap = [sum(f[i] * f[i - j] for i in range(N)) for j in range(N)]
            y = [z * N - k * k for z in overlap]
            cost = F(sum(2 * t * t + t * y[i - 1] for i, t in enumerate(y)), 3 * N**5)
            h = 1 - F(4 * k * (N - k), R * N**2)
            z = 48 * cost / R**2 - 1 + 6 * h + 3 * h * h
            assert z >= 0 and z * z >= 64 * h**3
            attained = z * z == 64 * h**3
            step = gcd(N, *(i - ends[0] for i in ends))
            # The coarsest aligned cell grid captures any equality case.
            exact_grid = len(set(overlap[step::step])) == 1
            assert exact_grid == attained
            equal += int(attained)
    print(
        f"Checked {count} cell patterns of 2+ runs, through 11 cells, including {equal} exact equality cases."
    )


if __name__ == "__main__":
    controls()
    exhaust()
