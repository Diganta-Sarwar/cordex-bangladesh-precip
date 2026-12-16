import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

os.makedirs("figures", exist_ok=True)
# ===== Trend analysis for Northeast India (parts of the seven sister states inside the study area) =====


OUT = "figures"
names = ["CHIRPS", "APHRODITE", "RegCM4.7", "COSMO", "REMO"]
Y0, Y1 = 1981, 2015
SEASONS = {"MAM": [3, 4, 5], "JJAS": [6, 7, 8, 9], "ON": [10, 11], "Annual": list(range(1, 13))}
style = {
    "CHIRPS": dict(color="black", marker="o"),
    "APHRODITE": dict(color="dimgray", marker="s"),
    "RegCM4.7": dict(color="#1f77b4", marker="^"),
    "COSMO": dict(color="#d62728", marker="D"),
    "REMO": dict(color="#2ca02c", marker="v"),
}


def mk_p(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    n = len(x)
    s = sum(np.sign(x[j] - x[i]) for i in range(n - 1) for j in range(i + 1, n))
    _, c = np.unique(x, return_counts=True)
    var = (n * (n - 1) * (2 * n + 5) - sum(t * (t - 1) * (2 * t + 5) for t in c)) / 18
    z = 0.0 if s == 0 else (s - np.sign(s)) / np.sqrt(var)
    return 2 * (1 - stats.norm.cdf(abs(z)))


TS = pd.read_csv("data/trend_timeseries_NE_India.csv", index_col="year")
fig, axes = plt.subplots(2, 2, figsize=(14, 9))
for ax, s in zip(axes.flat, SEASONS):
    for n in names:
        y = TS[f"{n}__{s}"]
        valid = y.dropna()
        slope, intercept, *_ = stats.theilslopes(valid.values, valid.index.values, 0.95)
        p = mk_p(valid.values)
        ax.plot(
            y.index,
            y.values,
            marker=style[n]["marker"],
            markersize=3,
            linewidth=0.9,
            alpha=0.6,
            color=style[n]["color"],
        )
        ax.plot(
            y.index,
            intercept + slope * y.index.values,
            "--",
            linewidth=2,
            color=style[n]["color"],
            label=f"{n}: {10 * slope:+.2f} mm/day/decade (p={p:.2f})",
        )
    ax.set_title(s, fontsize=12)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7.5, loc="best", framealpha=0.85)
for ax in axes[:, 0]:
    ax.set_ylabel("Region-mean precipitation (mm/day)")
for ax in axes[1]:
    ax.set_xlabel("Year")
fig.suptitle(f"Northeast India: mean precipitation and Theil-Sen trends, {Y0}-{Y1}", fontsize=13)
plt.tight_layout()
plt.savefig(os.path.join(OUT, "trend_NE_India.png"), dpi=300, bbox_inches="tight")
plt.show()
