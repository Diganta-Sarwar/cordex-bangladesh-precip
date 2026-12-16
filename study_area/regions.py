import os

import geopandas as gpd
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from shapely.geometry import box
from shapely.ops import unary_union

from shared.geography import boundaries as load_borders

os.makedirs("figures", exist_ok=True)
# ===== Study-area map: 6 old divisions of Bangladesh + Northeast India (one colour), same box as the topography figure =====


OUT_DIR = "figures"
LAT0, LAT1, LON0, LON1 = 20.02, 26.98, 87.02, 93.98
VIEW = box(LON0, LAT0, LON1, LAT1)

adm0 = load_borders()
adm1 = load_borders("admin_1_states_provinces")
# Bangladesh: old 6 divisions (Rangpur joined to Rajshahi, Mymensingh to Dhaka)
bgd = adm1[adm1["adm0_a3"] == "BGD"].copy()
bgd["div"] = bgd["name"].replace(
    {"Rangpur": "Rajshahi", "Mymensingh": "Dhaka", "Barisal": "Barishal", "Chittagong": "Chattogram"}
)
bgd = bgd.dissolve(by="div").reset_index()[["div", "geometry"]]

# Northeast India as one region: the seven states, merged and clipped to the box
SISTERS = ["Assam", "Meghalaya", "Tripura", "Mizoram", "Manipur", "Nagaland", "Arunachal Pradesh"]
ne_geom = unary_union(
    list(adm1[(adm1["adm0_a3"] == "IND") & adm1["name"].isin(SISTERS)].geometry)
).intersection(VIEW)
countries = adm0[adm0.intersects(VIEW)].copy()
countries["geometry"] = countries.geometry.intersection(VIEW)

COL = {
    "Rajshahi": "#F4C77D",
    "Dhaka": "#E8806E",
    "Sylhet": "#D99BC6",
    "Khulna": "#A9D18E",
    "Barishal": "#7FC8C2",
    "Chattogram": "#9DB4E0",
}
NE_COL = "#C9C2A6"
SEA, OTHER = "#D6E8F5", "#F2F0EB"

fig, ax = plt.subplots(figsize=(8, 8.6))
ax.set_facecolor(SEA)
countries.plot(ax=ax, color=OTHER, edgecolor="none", zorder=1)
gpd.GeoSeries([ne_geom]).plot(ax=ax, color=NE_COL, edgecolor="none", zorder=2)
for _, r in bgd.iterrows():
    gpd.GeoSeries([r.geometry]).plot(
        ax=ax, color=COL[r["div"]], edgecolor="white", linewidth=1.0, zorder=3
    )
countries.boundary.plot(ax=ax, color="black", linewidth=1.0, zorder=4)

halo = [pe.withStroke(linewidth=2.5, foreground="white")]


def lab(x, y, s, size=10.5, weight="bold", color="#222222", style="normal"):
    ax.text(
        x,
        y,
        s,
        ha="center",
        va="center",
        fontsize=size,
        fontweight=weight,
        color=color,
        fontstyle=style,
        path_effects=halo,
        zorder=6,
    )


for name, (x, y) in {
    "Rajshahi": (89.05, 25.15),
    "Dhaka": (90.25, 24.05),
    "Sylhet": (91.55, 24.6),
    "Khulna": (89.35, 22.75),
    "Barishal": (90.3, 22.45),
    "Chattogram": (91.85, 22.55),
}.items():
    lab(x, y, name)
lab(92.4, 25.75, "Northeast India", 12, color="#4A4430")
lab(88.1, 23.6, "West Bengal\n(India)", 9, "normal", "#6B6B6B", "italic")
lab(93.35, 21.4, "Myanmar", 10, "normal", "#6B6B6B", "italic")
lab(89.4, 20.8, "Bay of Bengal", 12, "normal", "#2F6E9E", "italic")

ax.set_xlim(LON0, LON1)
ax.set_ylim(LAT0, LAT1)
ax.set_aspect(1 / np.cos(np.deg2rad(23.5)))
xt, yt = np.arange(88, 94, 1), np.arange(21, 27, 1)
ax.set_xticks(xt)
ax.set_yticks(yt)
ax.set_xticklabels([f"{v}°E" for v in xt])
ax.set_yticklabels([f"{v}°N" for v in yt])
ax.tick_params(labelsize=9.5, top=True, right=True, labeltop=True, labelright=True)
ax.set_xlabel("")
ax.set_ylabel("")
ax.grid(color="black", linestyle="--", linewidth=0.5, alpha=0.6, zorder=5)
for s in ax.spines.values():
    s.set_linewidth(1.0)

handles = [
    Patch(facecolor=COL[d], edgecolor="white", label=d)
    for d in ["Rajshahi", "Dhaka", "Sylhet", "Khulna", "Barishal", "Chattogram"]
]
handles += [
    Patch(facecolor=NE_COL, edgecolor="white", label="Northeast India"),
    Line2D([], [], color="black", lw=1.0, label="International border"),
]
ax.legend(
    handles=handles,
    loc="upper center",
    bbox_to_anchor=(0.5, -0.06),
    ncol=4,
    frameon=False,
    fontsize=10,
    handlelength=1.8,
    columnspacing=1.6,
)

for ext in ("png", "pdf"):
    fig.savefig(
        os.path.join(OUT_DIR, f"study_area_divisions_NEIndia.{ext}"),
        dpi=300,
        bbox_inches="tight",
        facecolor="white",
    )
plt.show()
print("Saved to", OUT_DIR)
