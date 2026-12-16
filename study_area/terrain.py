import os

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np
from matplotlib.cm import ScalarMappable

from shared.geography import boundaries as load_borders

os.makedirs("figures", exist_ok=True)


lat_box = (20.02, 26.98)
lon_box = (87.02, 93.98)
cache = "data/topography_box.npz"
d = np.load(cache)
lat, lon, z = d["lat"], d["lon"], d["z"]


bounds = [-1e4, 0, 10, 25, 50, 100, 200, 400, 600, 800, 1000, 1500, 2000, 3000, 1e4]
colors = [
    "#2a3797",  # sea (<= 0 m)
    "#22c96f",
    "#5ee07b",
    "#a6ec86",
    "#d9f28f",
    "#f5e79e",
    "#e9cf8f",
    "#c9a273",
    "#b0845e",
    "#9c6a58",
    "#b59a90",
    "#d3c4be",
    "#efe6e3",
    "#ffffff",
]
cmap = mcolors.ListedColormap(colors)
norm = mcolors.BoundaryNorm(bounds, cmap.N)

TICK = 1.0  # degrees between ticks / dashed grid lines

world = load_borders()
borders = world[world["ADMIN"].isin(["Bangladesh", "India", "Myanmar", "Bhutan", "Nepal"])]

SEA_LEVEL = 0.0  # cells at or below this height are drawn as sea
zp = np.where(z <= SEA_LEVEL, -1.0, z)

fig, ax = plt.subplots(figsize=(10, 9))
ax.pcolormesh(lon, lat, zp, cmap=cmap, norm=norm, shading="auto")
borders.boundary.plot(ax=ax, color="black", linewidth=0.8)
ax.set_xlim(lon_box)
ax.set_ylim(lat_box)
ax.set_xlabel("")
ax.set_ylabel("")  # geopandas adds 'Geodetic ... [degree]' labels from the CRS
ax.set_aspect(1 / np.cos(np.deg2rad(np.mean(lat_box))))  # true shape at this latitude

ax.set_xticks(np.arange(np.ceil(lon_box[0]), lon_box[1] + 0.01, TICK))
ax.set_yticks(np.arange(np.ceil(lat_box[0]), lat_box[1] + 0.01, TICK))
ax.xaxis.set_major_formatter(mticker.FuncFormatter(lambda v, p: f"{v:g}°E"))
ax.yaxis.set_major_formatter(mticker.FuncFormatter(lambda v, p: f"{v:g}°N"))
ax.tick_params(top=True, right=True, labeltop=True, labelright=True, direction="out", length=5)
ax.grid(True, linestyle="--", color="black", linewidth=0.5, alpha=0.8)

cb = fig.colorbar(
    ScalarMappable(norm=norm, cmap=cmap),
    ax=ax,
    orientation="horizontal",
    spacing="uniform",
    ticks=bounds[1:-1],
    fraction=0.045,
    pad=0.08,
    aspect=40,
)
cb.ax.set_xticklabels([f"{b:g}" for b in bounds[1:-1]])
cb.outline.set_linewidth(0.8)
cb.set_label("Surface height [m]", fontsize=12)

plt.savefig("figures/topography_study_area.png", dpi=300, bbox_inches="tight")
plt.show()
