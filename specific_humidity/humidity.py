import os

import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib.pyplot as plt
import numpy as np
from cartopy.mpl.ticker import LatitudeFormatter, LongitudeFormatter

os.makedirs("figures", exist_ok=True)
# ===== Humidity map in viridis, high-resolution borders (restart-safe: run on its own) =====


BASE = "data/"
z = np.load(BASE + "huss_seasonal_means_gkg.npz")

data = {}
for k in z.files:
    if "__" in k:
        name, field = k.split("__", 1)
        data.setdefault(name, {})[field] = z[k]


def find_field(fields, season):
    keys = list(fields)
    tests = {
        "MAM": lambda s: "MAM" in s or s.lower().startswith("pre"),
        "JJAS": lambda s: "JJAS" in s or s.lower() in ("monsoon", "monsoon_q", "monsoon_huss"),
        "ON": lambda s: s.startswith("ON") or s.lower().startswith("post"),
    }
    hit = [k for k in keys if tests[season](k)]
    if not hit:
        raise KeyError(f"No {season} field among {keys}")
    return fields[hit[0]]


models = [m for m in ["RegCM4.7", "COSMO-crCLIM", "REMO2015"] if m in data] or list(data)[:3]
seasons = [("MAM", "Pre-monsoon (MAM)"), ("JJAS", "Monsoon (JJAS)"), ("ON", "Post-monsoon (ON)")]
levels = np.arange(8, 23.01, 0.5)
CMAP = "viridis"
proj = ccrs.PlateCarree()

# high-resolution (1:10m) Natural Earth outlines
coast = cfeature.NaturalEarthFeature("physical", "coastline", "10m", edgecolor="black", facecolor="none")
borders = cfeature.NaturalEarthFeature(
    "cultural", "admin_0_boundary_lines_land", "10m", edgecolor="black", facecolor="none"
)

fig, axs = plt.subplots(3, 3, figsize=(12, 12), subplot_kw={"projection": proj})
for i, m in enumerate(models):
    lat, lon = data[m]["lat"], data[m]["lon"]
    if lat.ndim == 1:
        lon, lat = np.meshgrid(lon, lat)
    for j, (s, title) in enumerate(seasons):
        ax = axs[i, j]
        q = np.squeeze(find_field({k: v for k, v in data[m].items() if k not in ("lat", "lon")}, s))
        cs = ax.contourf(lon, lat, q, levels=levels, cmap=CMAP, extend="both", transform=proj)
        ax.add_feature(coast, linewidth=0.8)
        ax.add_feature(borders, linewidth=0.8)
        ax.set_extent([87.02, 93.98, 20.02, 26.98], crs=proj)
        ax.set_xticks([88, 90, 92], crs=proj)
        ax.set_yticks([22, 24, 26], crs=proj)
        ax.xaxis.set_major_formatter(LongitudeFormatter())
        ax.yaxis.set_major_formatter(LatitudeFormatter())
        if i == 0:
            ax.set_title(title, fontsize=12)
        if j == 0:
            ax.text(-0.28, 0.5, m, transform=ax.transAxes, rotation=90, va="center", fontsize=12)

cax = fig.add_axes([0.08, 0.05, 0.84, 0.018])
cb = fig.colorbar(cs, cax=cax, orientation="horizontal", ticks=np.arange(8, 23, 2))
cb.set_label("Specific humidity at 2 m (g/kg)", fontsize=12)
fig.suptitle("2 m specific humidity, seasonal mean 1981-2015", fontsize=14, y=0.96)
plt.subplots_adjust(bottom=0.1, top=0.91, wspace=0.25, hspace=0.18)

out = "figures/huss_seasonal_mean_viridis.png"
plt.savefig(out, dpi=300, bbox_inches="tight")
plt.show()
