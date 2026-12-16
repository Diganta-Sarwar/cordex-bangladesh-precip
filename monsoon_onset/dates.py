import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

os.makedirs("figures", exist_ok=True)


OUT = "figures"
names = ["CHIRPS", "APHRODITE", "RegCM4.7", "COSMO", "REMO"]
Y0, Y1 = 1981, 2015
REGION = "Bangladesh"
REL_FRAC = 0.9  # onset when rain reaches this fraction of the dataset's own JJAS mean
col = {
    "CHIRPS": "black",
    "APHRODITE": "dimgray",
    "RegCM4.7": "#1f77b4",
    "COSMO": "#d62728",
    "REMO": "#2ca02c",
}

# ---------- 1. read daily rainfall, land cells of Bangladesh with data in all five datasets
D = pd.read_csv("data/onset_dates_Bangladesh_REL.csv", index_col="year")


def to_date(x):
    return (pd.Timestamp(2001, 5, 15) + pd.Timedelta(days=int(round(x)))).strftime("%d %b")


fig, (ax, ax2) = plt.subplots(
    1, 2, figsize=(17, 5.2), gridspec_kw=dict(width_ratios=[2, 3], wspace=0.06)
)
bp = ax.boxplot(
    [D[n].dropna().values for n in names],
    widths=0.55,
    patch_artist=True,
    showmeans=True,
    meanline=True,
    medianprops=dict(color="black", lw=1.8),
    meanprops=dict(color="red", lw=1.8, ls="-"),
)
ax.set_xticks(range(1, len(names) + 1))
ax.set_xticklabels(names)
for patch, n in zip(bp["boxes"], names):
    patch.set_facecolor(col[n])
    patch.set_alpha(0.35)
yt = np.arange(np.floor(np.nanmin(D.values) / 10) * 10, np.nanmax(D.values) + 10, 10)
ax.set_yticks(yt)
ax.set_yticklabels([to_date(v) for v in yt])
ax.set_ylabel("Onset date")
ax.grid(axis="y", alpha=0.3)
ax.set_title(f"(a) Onset dates {Y0}-{Y1} (black: median, red: mean)", fontsize=11)

for n in names:
    ax2.plot(
        D.index,
        D[n],
        marker="o",
        ms=3.5,
        lw=2 if n in ("CHIRPS", "APHRODITE") else 1.2,
        ls="--" if n == "APHRODITE" else "-",
        color=col[n],
        label=n
        if n in ("CHIRPS", "APHRODITE")
        else f"{n} (r = {D[n].corr(D['CHIRPS']):.2f} / {D[n].corr(D['APHRODITE']):.2f})",
    )
ax2.set_yticks(yt)
ax2.set_yticklabels([to_date(v) for v in yt])
ax2.set_ylim(ax.get_ylim())
ax2.grid(alpha=0.3)
ax2.yaxis.tick_right()
ax2.yaxis.set_label_position("right")
ax2.set_ylabel("Onset date")
ax2.set_xlabel("Year")
ax2.legend(fontsize=8.5, ncol=2, loc="best", framealpha=0.85)
ax2.set_title("(b) Onset date in each year (r = correlation with CHIRPS / APHRODITE)", fontsize=11)

fig.suptitle(
    f"Monsoon onset over {REGION}, {Y0}-{Y1} (method: rain >= {REL_FRAC:g} x own JJAS mean)",
    fontsize=13,
    y=1.0,
)
fname = f"monsoon_onset_{REGION}_REL_boxplot_timeseries.png"
plt.savefig(os.path.join(OUT, fname), dpi=300, bbox_inches="tight")
plt.show()
