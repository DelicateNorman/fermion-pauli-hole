"""Independent periodic overlap calculation on all grid cells via a real FFT."""

from fractions import Fraction
import numpy as np
from scipy.fft import rfft, irfft, next_fast_len
from fit import base
from verify import load, integral, menu, BUDGETS


def fft_integral(R, offsets):
    D, x, s, g = base(R)
    x = x + np.r_[offsets, 0][g]
    indicator = np.zeros(D)
    indicator[x] = s
    np.cumsum(indicator, out=indicator)
    assert indicator.min() == 0 and indicator.max() == 1 and indicator.sum() == D // 2
    n = next_fast_len(2 * D, real=True)
    z = irfft(abs(rfft(indicator, n=n)) ** 2, n=n)
    c = z[:D].copy()
    c[1:] += z[D - 1 : 0 : -1]
    a = np.rint(c)
    assert np.max(abs(c - a)) < 1e-6
    y = a.astype(np.int64) - D // 4
    assert y.sum() == 0
    return Fraction(int(2 * (y @ y) + y @ np.roll(y, 1)), 3 * D**3)


if __name__ == "__main__":
    d = load()
    for R in BUDGETS:
        for v in (d[str(R)], [0] * len(d[str(R)])):
            assert fft_integral(R, v) == integral(*menu(R, v))
    print("Rounded cell overlaps matched all 28 rational integrals.")
