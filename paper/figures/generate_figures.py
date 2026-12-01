from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch


HERE = Path(__file__).resolve().parent

# A compact, colorblind-safe proof schematic. The arrows show the logical
# sequence in the proof; they do not represent simulation output.
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.labelsize": 8,
        "legend.fontsize": 7,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)

fig, ax = plt.subplots(figsize=(7.2, 3.0))
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")
ax.text(
    0.5,
    0.94,
    r"Proof mechanism at the test scale $t_j$",
    ha="center",
    va="center",
    fontsize=10,
    fontweight="bold",
    color="#222222",
)

boxes = [
    (
        0.035,
        0.34,
        0.275,
        0.43,
        "Normal-state equation",
        "Neighboring-transfer differences\ntelescope and restore diagonal\nweight.",
        "#EAF2F8",
        "#0072B2",
    ),
    (
        0.363,
        0.34,
        0.275,
        0.43,
        "Pairing test",
        r"At $t_j$, phonon transfers add to a" + "\n" + r"Rayleigh quotient strictly above $1$.",
        "#FCEFE3",
        "#D55E00",
    ),
    (
        0.69,
        0.34,
        0.275,
        0.43,
        "Finite high-$T$ ceiling",
        "Contraction is below 1 beyond the\nceiling; continuity gives a crossing\nand a bounded-gap eigenfunction.",
        "#E6F4EF",
        "#009E73",
    ),
]

for x, y, width, height, title, body, fill, edge in boxes:
    ax.add_patch(
        FancyBboxPatch(
            (x, y),
            width,
            height,
            boxstyle="round,pad=0.012,rounding_size=0.018",
            facecolor=fill,
            edgecolor=edge,
            linewidth=1.2,
            transform=ax.transAxes,
        )
    )
    ax.text(
        x + width / 2,
        y + height * 0.70,
        title,
        ha="center",
        va="center",
        fontsize=8.5,
        fontweight="bold",
        color="#222222",
        transform=ax.transAxes,
    )
    ax.text(
        x + width / 2,
        y + height * 0.38,
        body,
        ha="center",
        va="center",
        fontsize=7.3,
        color="#222222",
        linespacing=1.25,
        transform=ax.transAxes,
    )

for start, end in ((0.316, 0.356), (0.644, 0.683)):
    ax.add_patch(
        FancyArrowPatch(
            (start, 0.555),
            (end, 0.555),
            arrowstyle="-|>",
            mutation_scale=11,
            linewidth=1.2,
            color="#555555",
            transform=ax.transAxes,
        )
    )

ax.text(
    0.5,
    0.16,
    r"For sufficiently large $j$:  $k_B T_{\mathrm{lin}}(j)>t_j$",
    ha="center",
    va="center",
    fontsize=9,
    fontweight="bold",
    color="#222222",
)
fig.subplots_adjust(left=0.015, right=0.985, top=0.98, bottom=0.06)
fig.savefig(HERE / "escape-schematic.pdf")
fig.savefig(HERE / "escape-schematic.png", dpi=180)
plt.close(fig)

# Exact scales from Eq. (1) in paper/main.tex, with e=1 and j=1,...,12.
# The test scale is not a computed onset temperature.
j = np.arange(1, 13, dtype=int)
fig, ax = plt.subplots(figsize=(7.2, 3.4))
ax.plot(
    j,
    j**3,
    color="#0072B2",
    marker="o",
    markersize=4,
    linewidth=1.7,
    label=r"Frequency: $\Omega_j/e=j^3$",
)
ax.plot(
    j,
    j**4,
    color="#D55E00",
    marker="s",
    markersize=3.6,
    linewidth=1.7,
    label=r"Test scale: $t_j/e=j^4$",
)
ax.set_yscale("log")
ax.set_xlabel(r"Family index $j$")
ax.set_ylabel(r"Scale divided by $e$")
ax.set_xticks([1, 2, 4, 6, 8, 10, 12])
ax.set_xlim(0.7, 12.3)
ax.set_ylim(0.8, 3.0e4)
ax.grid(axis="y", color="#B8B8B8", linewidth=0.6, alpha=0.45)
ax.legend(frameon=False, loc="upper left")
fig.subplots_adjust(left=0.11, right=0.985, top=0.96, bottom=0.16)
fig.savefig(HERE / "escape-scales.pdf")
plt.close(fig)
