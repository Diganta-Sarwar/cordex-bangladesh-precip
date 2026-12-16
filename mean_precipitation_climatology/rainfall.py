import os

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shapely
from matplotlib.patches import PathPatch
from matplotlib.path import Path
from scipy.ndimage import distance_transform_edt
from shapely.geometry import box
from shapely.ops import unary_union

from shared.geography import boundaries as load_borders

os.makedirs("figures", exist_ok=True)


SRC = "data/seasonal_mean_pr_mmday.npz"  # saved earlier by the land-only bias-map cell
lat_box = (20.02, 26.98)
lon_box = (87.02, 93.98)
names = ["CHIRPS", "APHRODITE", "RegCM4.7", "COSMO-crCLIM", "REMO2015"]
labels = {
    "CHIRPS": "CHIRPS",
    "APHRODITE": "APHRODITE",
    "RegCM4.7": "RegCM4.7",
    "COSMO-crCLIM": "COSMO-crCLIM",
    "REMO2015": "REMO2015",
}
seasons = [
    ("Pre-Monsoon", "Pre-monsoon (MAM)"),
    ("Monsoon", "Monsoon (JJAS)"),
    ("Post-Monsoon", "Post-monsoon (ON)"),
]
levels = [0, 1, 2, 3, 4, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50, 60]  # mm/day, finer at low values
CMAP = "YlGnBu"

z = np.load(SRC)
sm = {}
for key in z.files:
    n, f = key.split("__")
    sm.setdefault(n, {})[f] = z[key]
missing = [n for n in names if n not in sm]
assert not missing, f"missing in the saved file: {missing}"

world = load_borders()
boundaries = world[world["ADMIN"].isin(["Bangladesh", "India", "Myanmar"])]
land_all = unary_union(
    list(world[world["ADMIN"].isin(["Bangladesh", "India", "Myanmar", "Bhutan", "Nepal"])].geometry)
)
clip_geom = land_all.intersection(
    box(lon_box[0] - 0.5, lat_box[0] - 0.5, lon_box[1] + 0.5, lat_box[1] + 0.5)
)
polys = [g for g in getattr(clip_geom, "geoms", [clip_geom]) if g.geom_type == "Polygon"]
verts, codes = [], []
for p in polys:
    for ring in [p.exterior] + list(p.interiors):
        xy = np.asarray(ring.coords)
        verts.extend(xy)
        codes.extend([Path.MOVETO] + [Path.LINETO] * (len(xy) - 2) + [Path.CLOSEPOLY])
land_path = Path(np.array(verts), codes)
land_geom = land_all.buffer(0.05)


def clip_to_land(cs, ax):
    patch = PathPatch(land_path, transform=ax.transData, facecolor="none", edgecolor="none")
    try:
        cs.set_clip_path(patch)
    except AttributeError:
        for coll in cs.collections:
            coll.set_clip_path(patch)


def fill_nearest(a):
    """Fill NaN (sea in the observations) with the nearest valid value, so the land clip reaches the coastline."""
    bad = ~np.isfinite(a)
    if not bad.any():
        return a
    idx = distance_transform_edt(bad, return_distances=False, return_indices=True)
    return a[tuple(idx)]


def land_mean(e, field):
    LAT, LON = e["lat"], e["lon"]
    if LAT.ndim == 1:
        LON, LAT = np.meshgrid(LON, LAT)
    m = (LAT >= lat_box[0]) & (LAT <= lat_box[1]) & (LON >= lon_box[0]) & (LON <= lon_box[1])
    m &= shapely.contains_xy(land_geom, LON, LAT) & np.isfinite(field)
    w = np.cos(np.deg2rad(LAT))
    return float((field[m] * w[m]).sum() / w[m].sum())


table = pd.DataFrame({lab: {labels[n]: land_mean(sm[n], sm[n][s]) for n in names} for s, lab in seasons})
print("Land-mean seasonal precipitation 1981-2015 (mm/day, area-weighted, land cells inside the box):")
print(table.round(2).to_string())

norm = mcolors.BoundaryNorm(levels, plt.get_cmap(CMAP).N, extend="max")
fig, axes = plt.subplots(len(seasons), len(names), figsize=(4.0 * len(names), 4.3 * len(seasons) + 1))
for c, n in enumerate(names):  # columns: datasets
    e = sm[n]
    LAT, LON = e["lat"], e["lon"]
    if LAT.ndim == 1:
        LON, LAT = np.meshgrid(LON, LAT)
    for r, (s, title) in enumerate(seasons):  # rows: seasons
        ax = axes[r, c]
        cs = ax.contourf(LON, LAT, fill_nearest(e[s]), levels=levels, cmap=CMAP, norm=norm, extend="max")
        clip_to_land(cs, ax)
        boundaries.boundary.plot(ax=ax, color="black", linewidth=0.7)
        ax.set_xlim(lon_box)
        ax.set_ylim(lat_box)
        ax.set_aspect(1 / np.cos(np.deg2rad(np.mean(lat_box))))
        ax.set_xticks([88, 90, 92])
        ax.set_yticks([22, 24, 26])
        ax.set_xticklabels(["88°E", "90°E", "92°E"])
        ax.set_yticklabels(["22°N", "24°N", "26°N"])
        ax.set_xlabel("")
        ax.set_ylabel("")
        if c > 0:
            ax.set_yticklabels([])  # latitude labels only on the left column
        if r < len(seasons) - 1:
            ax.set_xticklabels([])  # longitude labels only on the bottom row
        ax.text(
            0.98,
            0.03,
            f"{table.loc[labels[n], title]:.1f} mm/day",
            transform=ax.transAxes,
            ha="right",
            va="bottom",
            fontsize=9,
            bbox=dict(facecolor="white", alpha=0.8, edgecolor="none", pad=2),
        )
        if r == 0:
            ax.set_title(labels[n], fontsize=13)
        if c == 0:
            ax.set_ylabel(title, fontsize=12)
fig.suptitle("Mean seasonal precipitation, 1981-2015 (land)", fontsize=15)
cb = fig.colorbar(
    cs, ax=axes, orientation="horizontal", fraction=0.04, pad=0.05, aspect=60, ticks=levels
)
cb.set_label("Precipitation (mm/day)", fontsize=12)

out = "figures/mean_seasonal_precipitation_5datasets.png"
plt.savefig(out, dpi=300, bbox_inches="tight")
plt.show()

table.round(3).to_csv("figures/mean_seasonal_precipitation_land_means.csv")
