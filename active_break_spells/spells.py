import os

import matplotlib.pyplot as plt
import pandas as pd

os.makedirs("figures", exist_ok=True)
# ===== Longest active and break spell of each JJAS season (after Shahi 2024, Fig. 11) =====
# needs active_break_spells_by_year_land.csv, written by the active/break composite cell


OUT = "figures"
INDEX_REGION = "land"
f = os.path.join("data", f"active_break_spells_by_year_{INDEX_REGION}.csv")
if not os.path.exists(f):
    raise FileNotFoundError(f"{f} not found: run the active/break composite cell first")
ST = pd.read_csv(f)
names = ["CHIRPS", "APHRODITE", "RegCM4.7", "COSMO", "REMO"]
col = {
    "CHIRPS": "black",
    "APHRODITE": "dimgray",
    "RegCM4.7": "#1f77b4",
    "COSMO": "#d62728",
    "REMO": "#2ca02c",
}

fig, ax = plt.subplots(figsize=(12, 5.5))
pos, data, colors, ticks, labels = [], [], [], [], []
for i, n in enumerate(names):
    for k, (c, lab) in enumerate((("longest_active", "a"), ("longest_break", "b"))):
        p = i * 3 + k
        pos.append(p)
        data.append(ST.loc[ST.dataset == n, c].values)
        colors.append(col[n])
        ticks.append(p)
        labels.append("active" if lab == "a" else "break")
bp = ax.boxplot(
    data,
    positions=pos,
    widths=0.75,
    patch_artist=True,
    showmeans=True,
    meanline=True,
    medianprops=dict(color="black", lw=1.8),
    meanprops=dict(color="red", lw=1.8, ls="-"),
    flierprops=dict(marker="o", ms=4, markerfacecolor="none"),
)
for j, (patch, c) in enumerate(zip(bp["boxes"], colors)):
    patch.set_facecolor(c)
    patch.set_alpha(0.45 if j % 2 == 0 else 0.15)
    patch.set_hatch("" if j % 2 == 0 else "///")
ax.set_xticks(ticks)
ax.set_xticklabels(labels, fontsize=9)
for i, n in enumerate(names):
    ax.text(
        i * 3 + 0.5,
        -0.11,
        n,
        transform=ax.get_xaxis_transform(),
        ha="center",
        va="top",
        fontsize=11,
        fontweight="bold",
        color=col[n],
    )
for i in range(1, len(names)):
    ax.axvline(i * 3 - 1, color="lightgray", lw=0.8)
ax.set_ylabel("Length of the longest spell (days)")
ax.grid(axis="y", alpha=0.3)
ax.set_title(
    "Longest active and break spell in each JJAS season, 1981-2015 (black: median, red: mean)",
    fontsize=12,
)
plt.tight_layout()
plt.savefig(
    os.path.join(OUT, f"longest_spells_boxplot_{INDEX_REGION}.png"), dpi=300, bbox_inches="tight"
)
plt.show()
