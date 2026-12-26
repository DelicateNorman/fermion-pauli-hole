"""Profiles near a repeated grid shift, and improvement across 14 ranges."""

from verify import load, verify, menu
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np


def profile(R, offsets, t):
    D, x = menu(R, offsets)
    x = np.array(x)
    s = (-1) ** np.arange(len(x))
    v = (x[:, None] - x[None, :]).ravel() % D
    q = -(s[:, None] * s[None, :]).ravel()
    i = v.argsort()
    v = v[i]
    q = q[i]
    h = np.diff(np.r_[v, D])
    m = q.cumsum() + R
    F = (D // 4 + np.r_[0, (m * h).cumsum()]) / D
    a = (1 - np.sqrt(1 - 1 / R)) / 2
    return np.interp(t * D, np.r_[v, D], F) + R * a * a


plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 10,
        "axes.titleweight": "bold",
        "axes.titlelocation": "left",
        "text.color": "#16304A",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#8DA1AF",
        "axes.labelcolor": "#16304A",
        "xtick.color": "#254960",
        "ytick.color": "#254960",
    }
)
fig, (left, right) = plt.subplots(1, 2, figsize=(8.8, 3.3), layout="constrained")
d = load()
results = verify(d)
R = 32
p = 4 * R - 1
z = np.linspace(-6, 6, 800)
for name, clr, o in [("Uniform", "#A9461D", None), ("Grouped", "#00685E", d[str(R)])]:
    t = 5 / p + z / (4 * p * R)
    left.plot(z, profile(R, o, t) * 1.0e4, label=name, lw=2, color=clr)
left.axhline(0, ls="--", color="#536879", alpha=0.85, lw=1.2)
left.set_xlim(-6, 6)
left.set_xlabel(r"$(t-5/p)/\delta$")
left.set_title(r"A    $10^4(F-F_*)$   at $R=32$", pad=10)
left.legend(frameon=False, fontsize=9, loc="upper right", handlelength=1.2)
x = np.array(list(results))
y = np.array([float(v / u) for u, v in results.values()])
right.scatter(x, y, s=37, color="#00685E", edgecolor="white", linewidth=0.8, zorder=4)
right.set_ylim(0.59, 0.88)
right.axhline(0.85, ls="--", color="#536879", lw=1.2)
right.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
right.set_xlabel("Hopping range  R")
right.set_title("B    Gap relative to uniform expansion", pad=10)
for ax in (left, right):
    ax.grid(axis="y", color="#E0E8EB")
fig.savefig("profiles.png", dpi=235)
