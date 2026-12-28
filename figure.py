"""Separate the certified finite example from the asymptotic prediction."""

import json
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from pathlib import Path

navy, pine, gold = "#162f4c", "#056457", "#b44927"
plt.rcParams.update(
    {
        "font.size": 11,
        "text.color": navy,
        "axes.labelcolor": navy,
        "xtick.color": navy,
        "ytick.color": navy,
    }
)
fig, (ax, bx) = plt.subplots(
    2,
    1,
    figsize=(7.4, 6.55),
    layout="constrained",
    gridspec_kw={"height_ratios": [1.1, 1]},
)
rows = [r for r in json.loads(Path("cases.json").read_text()) if r[0] == 32]
for a in [ax, bx]:
    a.spines[:].set_visible(False)
    a.tick_params(length=0, pad=6)
    a.grid(axis="y", color="#e8eef1")
    a.set_axisbelow(True)
ax.set_title(
    "A   Seven consecutive degrees at E = 32", loc="left", weight="bold", pad=16
)
for _, n, _, v, tag in rows:
    y = abs(v + 0.5) * 1e-8
    ax.bar(n, y, width=0.55, color=gold if tag == "growing" else pine)
    ax.text(n, y + 0.045, f"{y:.4f}", ha="center", fontsize=9)
ax.axhline(1, color=navy, lw=1.1, ls="--")
ax.set(
    xlabel="Spherical harmonic degree",
    ylabel="Absolute half-trace",
    ylim=[0, 1.32],
    yticks=[0, 0.5, 1],
    xticks=range(45, 52),
)
c = np.pi / np.sqrt(7 * np.sqrt(2) / 2)
s = np.linspace(-3, 3, 401)
p = 2 / np.pi * np.arctan(np.exp(-c * s))
bx.plot(s, p, color=pine, lw=2.6)
bx.axvline(0, color=navy, lw=1, ls="--")
bx.scatter([0], [0.5], s=45, c=gold, zorder=3)
bx.set_title("B   Limiting density of growing modes", loc="left", weight="bold", pad=13)
bx.set(
    ylabel="Fraction",
    xlabel=r"Scaled offset  $s=(n-\sqrt{2}E)/\sqrt{E}$",
    xlim=[-3, 3],
    ylim=[0, 1],
    yticks=np.arange(5) * 0.25,
)
bx.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
fig.savefig("edge.pdf")
