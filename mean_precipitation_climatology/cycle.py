import os

import matplotlib.pyplot as plt
import pandas as pd

os.makedirs("figures", exist_ok=True)


MASK = "land"
D = "data/"
clim = pd.read_csv(D + f"monthly_climatology_{MASK}.csv", index_col="month")
names = ["CHIRPS", "APHRODITE", "RegCM4.7", "COSMO", "REMO"]
style = {
    "CHIRPS": dict(color="black", marker="o", lw=2.2, ls="-", label="CHIRPS"),
    "APHRODITE": dict(color="dimgray", marker="s", lw=2.2, ls="-", label="APHRODITE"),
    "RegCM4.7": dict(color="#1f77b4", marker="^", lw=1.8, ls="--", label="RegCM4.7"),
    "COSMO": dict(color="#d62728", marker="D", lw=1.8, ls="--", label="COSMO-crCLIM"),
    "REMO": dict(color="#2ca02c", marker="v", lw=1.8, ls="--", label="REMO2015"),
}
scope = "land cells only" if MASK == "land" else "all cells in the box"

# ---- Figure 1: mean annual cycle
fig, ax = plt.subplots(figsize=(11, 6))
for n in names:
    st = style[n]
    ax.plot(
        clim.index,
        clim[n],
        marker=st["marker"],
        linewidth=st["lw"],
        linestyle=st["ls"],
        color=st["color"],
        label=st["label"],
    )
ax.set_ylabel("Precipitation (mm/day)", fontsize=12)
ax.set_xlabel("Month", fontsize=12)
ax.set_title(
    f"Mean annual cycle of precipitation, 1981-2015\nBangladesh and Northeast India domain ({scope})",
    fontsize=12,
)
ax.grid(alpha=0.3)
ax.legend(loc="upper left", fontsize=10)
ax.set_ylim(bottom=0)
plt.tight_layout()
f1 = f"figures/monthly_climatology_{MASK}.png"
plt.savefig(f1, dpi=300, bbox_inches="tight")
plt.show()
