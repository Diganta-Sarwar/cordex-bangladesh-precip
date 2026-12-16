import os

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

os.makedirs("figures", exist_ok=True)


MASK = "standard"
XMAX = 1000  # mm/day, right end of the x axis
MIN_COUNT = (
    1  # draw a bin only if at least this many cell-days fall in it (5-10 hides single-event dots)
)

z = np.load("data/intensity_pdf_hist.npz")
BIN = float(z["BIN"])
pdf = {}
for key in z.files:
    if "__" in key:
        name, field = key.split("__")
        pdf.setdefault(name, {})[field] = z[key]
NB = len(next(iter(pdf.values()))["standard"])

names = ["CHIRPS 0.25deg", "APHRODITE", "RegCM4.7", "COSMO-crCLIM", "REMO2015"]
style = {
    "CHIRPS 0.25deg": dict(color="black", label="CHIRPS (0.25° block mean)"),
    "APHRODITE": dict(color="dimgray", label="APHRODITE"),
    "RegCM4.7": dict(color="#1f77b4", label="RegCM4.7"),
    "COSMO-crCLIM": dict(color="#d62728", label="COSMO-crCLIM"),
    "REMO2015": dict(color="#2ca02c", label="REMO2015"),
}
x = (np.arange(NB) + 0.5) * BIN

fig, ax = plt.subplots(figsize=(10.5, 6.5))
for n in names:
    counts = pdf[n][MASK]
    y = counts / counts.sum()  # fraction of all cell-days in each 1 mm/day bin
    show = (counts >= MIN_COUNT) & (x <= XMAX)
    ax.plot(x[show], y[show], ".", markersize=5, color=style[n]["color"])
ax.set_yscale("log")
ax.set_xlim(0, XMAX)
ax.set_ylim(1e-8, 2)
ax.set_xlabel("Precipitation intensity (mm/day)", fontsize=12)
ax.set_ylabel("Frequency", fontsize=12)
ax.set_title(
    f"Probability density function of daily precipitation (1981-2015)\n"
    f"Land cells of the Bangladesh and Northeast India domain, {BIN:g} mm/day bins (observations at 0.25°)",
    fontsize=11,
)
ax.grid(True, which="major", alpha=0.3)
ax.legend(
    handles=[
        Line2D(
            [],
            [],
            marker="o",
            linestyle="",
            color=style[n]["color"],
            markersize=9,
            label=style[n]["label"],
        )
        for n in names
    ],
    loc="upper right",
    frameon=True,
    fontsize=10,
)
plt.tight_layout()
out = f"figures/intensity_pdf_{MASK}.png"
plt.savefig(out, dpi=300, bbox_inches="tight")
plt.show()
