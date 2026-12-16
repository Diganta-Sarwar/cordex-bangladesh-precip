import os

import matplotlib.pyplot as plt
import numpy as np

from shared.geography import boundaries as load_borders

os.makedirs("figures", exist_ok=True)


CMAP = "Oranges"
KEY_MS = 10  # the reference arrow below the maps represents this wind speed (m/s)
ARROW_STEP = 3  # draw an arrow at every 3rd model cell

lat_box = (20.02, 26.98)
lon_box = (87.02, 93.98)
seas = ["MAM", "JJAS", "ON"]
titles = {"MAM": "Pre-monsoon (MAM)", "JJAS": "Monsoon (JJAS)", "ON": "Post-monsoon (ON)"}

z = np.load("data/wind_seasonal_means.npz")
wsm = {}
for key in z.files:
    name, field = key.split("__")
    wsm.setdefault(name, {})[field] = z[key]
models = [m for m in ["RegCM4.7", "COSMO-crCLIM", "REMO2015"] if m in wsm]
print("Models plotted:", models)

# one colour scale for all panels, so the models and seasons are directly comparable
vals = np.concatenate(
    [
        wsm[m][f"{s}_speed"][
            (wsm[m]["lat"] >= lat_box[0])
            & (wsm[m]["lat"] <= lat_box[1])
            & (wsm[m]["lon"] >= lon_box[0])
            & (wsm[m]["lon"] <= lon_box[1])
        ]
        for m in models
        for s in seas
    ]
)
vmax = np.ceil(np.nanmax(vals))
levels = np.arange(0, vmax + 0.25, 0.25 if vmax <= 6 else 0.5)
print(f"Wind speed colour scale: 0 to {vmax:g} m/s")

world = load_borders()
borders = world[world["ADMIN"].isin(["Bangladesh", "India", "Myanmar", "Bhutan", "Nepal"])]

nr = len(models)
fig, axes = plt.subplots(nr, 3, figsize=(14, 4.6 * nr + 1.2), squeeze=False)
for r, m in enumerate(models):
    e = wsm[m]
    for c, s in enumerate(seas):
        ax = axes[r, c]
        cs = ax.contourf(e["lon"], e["lat"], e[f"{s}_speed"], levels=levels, cmap=CMAP, extend="max")
        sl = (slice(None, None, ARROW_STEP), slice(None, None, ARROW_STEP))
        Q = ax.quiver(
            e["lon"][sl],
            e["lat"][sl],
            e[f"{s}_u"][sl],
            e[f"{s}_v"][sl],
            color="black",
            edgecolor="white",
            linewidth=0.3,
            width=0.006,
            headwidth=3.5,
            pivot="mid",
            angles="uv",
            scale=KEY_MS / 0.30,
            scale_units="width",
        )
        borders.boundary.plot(ax=ax, color="black", linewidth=0.7)
        ax.set_xlim(lon_box)
        ax.set_ylim(lat_box)
        ax.set_aspect(1 / np.cos(np.deg2rad(np.mean(lat_box))))
        ax.set_xticks([88, 90, 92])
        ax.set_yticks([22, 24, 26])
        ax.set_xticklabels(["88°E", "90°E", "92°E"])
        ax.set_yticklabels(["22°N", "24°N", "26°N"])
        ax.set_xlabel("")
        ax.set_ylabel("")  # geopandas adds 'Geodetic ... [degree]' labels from the CRS
        if r == 0:
            ax.set_title(titles[s], fontsize=12)
        if c == 0:
            ax.set_ylabel(m, fontsize=12)
axes[-1, -1].quiverkey(
    Q,
    0.62,
    -0.17,
    KEY_MS,
    f"{KEY_MS} m/s",
    labelpos="E",
    coordinates="axes",
    labelsep=0.06,
    fontproperties={"size": 11},
)
fig.suptitle("10 m wind speed (shading) and mean wind vectors, seasonal mean 1981-2015", fontsize=14)
cb = fig.colorbar(cs, ax=axes, orientation="horizontal", fraction=0.04, pad=0.10, aspect=50)
cb.set_label("10 m wind speed (m/s)", fontsize=12)

out = f"figures/wind_speed_circulation_{CMAP}.png"
plt.savefig(out, dpi=300, bbox_inches="tight")
plt.show()
