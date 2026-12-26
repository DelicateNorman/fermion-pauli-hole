import numpy as np
from numpy.random import default_rng
from mpmath import mp

mp.dps = 36


def base(R, k=8):
    p = 4 * R - 1
    D = 4 * p * R * k
    a = np.zeros(p, dtype=int)
    a[np.arange(1, p) ** 2 % p] = 1
    b = a - np.roll(a, 1)
    J = np.flatnonzero(b)
    s = b[J]
    x = (2 * J - 1) * 2 * R * k - s * k
    groups = np.full(len(s), -1, dtype=int)
    pairs = [
        (i, np.searchsorted(J, (1 - j) % p))
        for i, j in enumerate(J)
        if j > 1 and j < (1 - j) % p
    ]
    P = [(i, j) for i, j in pairs if s[i] == 1]
    M = [(i, j) for i, j in pairs if s[i] == -1]
    for g, (a, b) in enumerate(zip(P, M)):
        groups[list(a + b)] = g
    assert (s * x).sum() == -D // 2
    return D, x, s, groups


def score(D, x, s):
    t = (x[:, None] - x[None, :]).ravel() % D
    c = -(s[:, None] * s[None, :]).ravel()
    i = t.argsort()
    t = t[i]
    c = c[i]
    h = np.diff(np.r_[t, D])
    m = c.cumsum() + len(s) // 2
    y = D // 4 + np.r_[0, (m * h).cumsum()]
    assert y[-1] == D // 4
    l, r = y[1:].astype(float), y[:-1].astype(float)
    return np.dot(h, l * l + l * r + r * r) / (3 * D**3)


def fit(R, k=8, M=100):
    p = 4 * R - 1
    rng = default_rng(21343 + R)
    D, x, s, g = base(R, k)
    a = (1 - mp.sqrt(1 - 1 / mp.mpf(R))) / 2
    low = float(R**2 * (2 * a**3 / 3 - a**4))
    f = lambda q: score(D, x + np.r_[q, 0][g], s) - low
    q = np.zeros(g.max() + 1, dtype=int)
    u = f(q)
    best = u
    for t in range(M):
        z = int(k * min(R, 0.105 * (t % 8 + 1) * R**0.25))
        h = rng.integers(-z, z + 1, size=q.shape)
        w = f(h)
        if w < best:
            best = w
            q = h
    print(
        R,
        "u",
        u * R**3,
        "b",
        best * R**3.25,
        "ratio",
        best / u,
        "q",
        q.tolist(),
        flush=True,
    )


if __name__ == "__main__":
    for R in (5, 8, 12, 15, 18, 26, 32, 38, 48, 60, 66, 78, 90, 105):
        from sympy import isprime

        if isprime(4 * R - 1):
            fit(R)
