"""Integer sweep of endpoint differences. Rational lower enclosure for L_R."""

from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import sys, json

BUDGETS = (5, 8, 12, 15, 18, 26, 32, 38, 48, 60, 66, 78, 90, 105)
FILE = Path(__file__).with_name("offsets.json")


def require(test):
    if not test:
        raise ValueError("invalid certificate")


def unique(pairs):
    d = dict(pairs)
    require(len(d) == len(pairs))
    return d


def load(file=FILE):
    return json.loads(file.read_text(), object_pairs_hook=unique)


def lower(R):
    t = 10**50
    # a lower bound on a, using an upper bound on sqrt((R-1)/R).
    x = F(t - 1 - isqrt((R - 1) * t * t // R), 2 * t)
    require(0 < x < F(1, 2) and 4 * R * x * (1 - x) < 1)
    return R * R * x**3 * (F(2, 3) - x)


def menu(R, offsets=None):
    p = 4 * R - 1
    D = 32 * R * p
    require(all(p % i for i in range(2, isqrt(p) + 1)))
    active = {j * j % p for j in range(1, p)}
    sign = {j: int(j in active) - int((j - 1) % p in active) for j in range(p)}
    J = [j for j in range(p) if sign[j]]
    require(len(J) == 2 * R and 0 not in J)
    plus = []
    minus = []
    for j in J:
        b = (1 - j) % p
        if j < b and sign[b] == sign[j]:
            (plus if sign[j] > 0 else minus).append((j, b))
    groups = [a + b for a, b in zip(plus, minus)]
    if offsets is None:
        offsets = [0] * len(groups)
    require(type(offsets) == list and len(offsets) == len(groups))
    require(all(type(t) == int and abs(t) <= 8 * R for t in offsets))
    change = {j: z for g, z in zip(groups, offsets) for j in g}
    x = [(2 * j - 1) * 16 * R - 8 * sign[j] + change.get(j, 0) for j in J]
    require([sign[j] for j in J] == [1, -1] * R)
    require(0 < x[0] < x[-1] < D and all(i < j for i, j in zip(x, x[1:])))
    require(sum(x[1::2]) - sum(x[0::2]) == D // 2)
    return D, x


def integral(D, x):
    jumps = {}
    for i, a in enumerate(x):
        for j, b in enumerate(x):
            d = (b - a) % D
            if d:
                jumps[d] = jumps.get(d, 0) + (1 if (i + j) % 2 else -1)
    m = -len(x) // 2
    last = 0
    y = D // 4
    total = mean = 0
    jumps[D] = 0
    for b, h in sorted(jumps.items()):
        step = b - last
        end = y + m * step
        total += step * (y * y + y * end + end * end)
        mean += step * (y + end)
        m += h
        y = end
        last = b
    require(y == D // 4 and m == len(x) // 2 and mean == 0)
    return F(total, 3 * D**3)


def certify(R, q):
    require(type(q) == list)
    moved = integral(*menu(R, q))
    unif = integral(*menu(R))
    low = lower(R)
    # (moved-l)/(unif-l) decreases as l increases.
    require(0 < moved - low < F(17, 20) * (unif - low))
    return unif - low, moved - low


def verify(obj):
    require(type(obj) == dict and obj.keys() == {str(R) for R in BUDGETS})
    return {R: certify(R, obj[str(R)]) for R in BUDGETS}


if __name__ == "__main__":
    require(len(sys.argv) <= 2)
    d = load(Path(sys.argv[1]) if len(sys.argv) > 1 else FILE)
    print("  R   uniform gap    moved gap     ratio (rounded)")
    for R, (u, v) in verify(d).items():
        print(f"{R:3d}   {float(u):.6e}   {float(v):.6e}   {float(v / u):.6f}")
