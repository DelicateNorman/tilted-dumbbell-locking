"""Scale drawing and vertical enlargement of the lower-bound witness."""

import matplotlib.pyplot as plt
import numpy as np
from verify import CASE, certify

cs = certify(CASE)
x0, x1, y0, y1, c = map(float, CASE)
s = np.sqrt(1 - c * c)
x = np.array([x0, x1])
y = np.array([y0, y1])
X = x1 - float(cs["light A"]) * (x1 - x0)
Y = y1 - float(cs["light B"]) * (y1 - y0)
navy = "#162f4c"
green = "#056457"
orange = "#bd500d"
plt.rcParams.update(
    {
        "text.color": navy,
        "axes.labelcolor": navy,
        "xtick.color": navy,
        "ytick.color": navy,
        "font.size": 10,
    }
)
fig, (ax, b) = plt.subplots(
    2, 1, figsize=(9, 3.65), gridspec_kw={"height_ratios": [1, 2.3]}
)
for a in (ax, b):
    a.plot(x, [0, 0], color=green, lw=2)
    a.plot(c * y, s * y, color=orange, lw=2)
    a.scatter(x, [0, 0], s=[30, 100], color=green, zorder=5)
    a.scatter(c * y, s * y, s=[30, 100], color=orange, zorder=5)
    a.set_axis_off()
ax.plot([0, x0], [0, 0], ls="--", color="#7999a3", lw=1)
ax.plot([0, c * y0], [0, s * y0], ls="--", color="#7999a3", lw=1)
ax.plot([0], [0], marker="+", color=navy)
ax.set_aspect("equal", adjustable="box")
ax.set(xlim=(-0.055, 1.06), ylim=(-0.038, 0.064))
ax.text(0, 0.025, "line intersection", fontsize=9)
ax.text(0.3, 0.043, "true angle 2.31°", fontsize=9, weight="bold")
ax.text(0.982, 0.04, "equal scales", fontsize=9, ha="right")
b.plot([X, c * Y], [0, s * Y], color=navy, lw=1, ls=":")
b.scatter([X, c * Y], [0, s * Y], marker="|", s=190, color=navy, zorder=6)
b.set(xlim=(0.29, 1.06), ylim=(-0.011, 0.047))
b.text(x0, -0.006, "A   1.290%", color=green, ha="left", weight="bold")
b.text(x1, -0.006, "98.710%", color=green, ha="right")
b.text(c * y0, s * y0 + 0.004, "B   1.013%", color=orange, ha="left", weight="bold")
b.text(c * y1, s * y1 + 0.004, "98.987%", color=orange, ha="right")
b.text(0.909, 0.022, "centers of mass", fontsize=9, ha="left")
b.text(0.305, 0.041, "vertical enlargement", fontsize=9)
fig.subplots_adjust(left=0.015, right=0.985, top=0.98, bottom=0.01, hspace=0.12)
fig.savefig("orbit.png", dpi=240, bbox_inches="tight")
