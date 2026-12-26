"""Draw the projected contact network and a pair of offset stacks."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
import numpy as np
from itertools import product
from model import X, E, ax, ay, c

blue, red, ink = "#006963", "#b94923", "#203652"
fig = plt.figure(figsize=(10, 4.7))
a = fig.add_axes([0.02, 0.10, 0.62, 0.78])
b = fig.add_axes([0.66, 0.10, 0.32, 0.78])
fig.text(0.04, 0.93, "A    Projected columns", fontsize=15, weight="bold", color=ink)
fig.text(0.675, 0.93, "B    Offset contacts", fontsize=15, weight="bold", color=ink)
for k in (a, b):
    k.set_aspect("equal")
    k.axis("off")
P = np.array([[float(x), float(y) * np.sqrt(2)] for x, y in X])
period = np.array([float(ax), float(ay) * np.sqrt(2)])
L = np.array([-0.35, -0.20])
a.add_patch(
    Rectangle(
        L, *period, facecolor="#f2f7f6", edgecolor=ink, linestyle="--", linewidth=1.2
    )
)
for n, m in product([-1, 0, 1], repeat=2):
    off = period * [n, m]
    for i, j, h, k in E:
        pair = np.array([P[i], P[j] + period * [h, k]]) + off
        a.plot(*pair.T, lw=1.8, c="#697f8b" if c[i] != c[j] else "#c2a277", zorder=2)
    for i, p in enumerate(P):
        pos = p + off
        color = (blue, red)[c[i]]
        a.add_patch(
            Circle(
                pos,
                0.136,
                fc=color if not n and not m else "#c4cfd3",
                ec="white",
                lw=0.8,
                zorder=3,
            )
        )
        if not n and not m:
            a.text(
                *pos,
                str(i),
                color="white",
                weight="bold",
                fontsize=10,
                ha="center",
                va="center",
                zorder=4,
            )
for fn, u, t in zip([a.set_xlim, a.set_ylim], L, period):
    fn(u - 0.47, u + t + 0.47)
fig.text(0.07, 0.045, "Height 0 mod 1", color=blue, weight="bold", fontsize=12)
fig.text(0.33, 0.045, "Height ½ mod 1", color=red, weight="bold", fontsize=12)
d = np.sqrt(3) / 2
for col, x, heights in ((blue, 0, [-1, 0, 1]), (red, d, [-0.5, 0.5])):
    for z in heights:
        b.add_patch(Circle([x, z], 0.5, ec=col, fc=col + "12", lw=1.5))
        b.plot(x, z, "o", color=col, ms=7, zorder=4)
for z in [-0.5, 0.5]:
    b.plot([0, d], [0, z], lw=2, c=ink)
    b.text(d + 0.6, z, f"{z:+.1f}", va="center", fontsize=12, color=ink)
b.plot([0, d], [0, 0], ls=":", c=ink)
b.plot([d, d], [-0.5, 0.5], ls=":", c=ink)
b.text(-0.60, 0, "0", fontsize=12, color=ink, va="center", ha="right")
b.set_xlim(-0.73, 1.95)
b.set_ylim(-1.6, 1.6)
fig.text(0.69, 0.045, "Horizontal gap  √3 / 2", fontsize=12, color=ink)
fig.savefig("stack.png", dpi=200)
