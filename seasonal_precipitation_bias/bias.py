import os

import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import uniform_filter

from shared.bias_common import boundaries, clip_to_land, lat_box, lon_box, regrid_full

os.makedirs("figures", exist_ok=True)


sm = {}
with np.load("data/seasonal_mean_pr_mmday.npz") as archive:
    for key in archive.files:
        model, field = key.split("__")
        sm.setdefault(model, {})[field] = archive[key]
seasons = ["Pre-Monsoon", "Monsoon", "Post-Monsoon"]


def seasonal_bias_figure(model_name, levels=np.linspace(-20, 20, 41), smooth=5):
    m = sm[model_name]
    refs = [("CHIRPS", sm["CHIRPS"]), ("APHRODITE", sm["APHRODITE"])]
    fig, axes = plt.subplots(2, 3, figsize=(16, 10))
    for r, (ref_name, ref) in enumerate(refs):
        for c, sname in enumerate(seasons):
            obs = regrid_full(ref["lat"], ref["lon"], ref[sname], m["lat"], m["lon"])
            bias = uniform_filter(m[sname] - obs, size=smooth, mode="nearest")
            ax = axes[r, c]
            cs = ax.contourf(m["lon"], m["lat"], bias, levels=levels, cmap=plt.cm.RdBu, extend="both")
            clip_to_land(cs, ax)
            boundaries.boundary.plot(ax=ax, color="black", linewidth=0.7)
            ax.set_xlim(lon_box)
            ax.set_ylim(lat_box)
            ax.set_xlabel("")
            ax.set_ylabel("")
            if r == 0:
                ax.set_title(sname)
            if c == 0:
                ax.set_ylabel(f"{model_name} - {ref_name}", fontsize=11)
    fig.suptitle(f"{model_name} Seasonal Mean Precipitation Bias (land), 1981-2015", fontsize=14)
    cb = fig.colorbar(cs, ax=axes, orientation="horizontal", fraction=0.04, pad=0.08, aspect=50)
    cb.set_label("mm/day")
    out = f"figures/seasonal_bias_land_{model_name.replace(' ', '_')}.png"
    plt.savefig(out, dpi=300, bbox_inches="tight")
    plt.show()

    return fig, axes


for mname in ["RegCM4.7", "COSMO-crCLIM", "REMO2015"]:
    seasonal_bias_figure(mname)
