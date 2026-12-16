import os

import matplotlib.pyplot as plt
import numpy as np
from scipy.ndimage import uniform_filter

from shared.bias_common import boundaries, clip_to_land, lat_box, lon_box, regrid_full

os.makedirs("figures", exist_ok=True)


pc = {}
with np.load("data/percentiles_pr_mmday_alldays.npz") as archive:
    for key in archive.files:
        model, field = key.split("__")
        pc.setdefault(model, {})[field] = archive[key]
WET_ONLY = False
tag = "alldays"


DEFN = "wet days (>= 1 mm/day)" if WET_ONLY else "all days"


def percentile_bias_figure(
    model_name, smooth=3, lev95=np.linspace(-80, 80, 33), lev99=np.linspace(-160, 160, 33)
):
    m = pc[model_name]
    refs = [("CHIRPS", pc["CHIRPS 0.25deg"]), ("APHRODITE", pc["APHRODITE"])]
    fig, axes = plt.subplots(2, 2, figsize=(14, 12))
    for r, (key, label, levels) in enumerate([("p95", "95th", lev95), ("p99", "99th", lev99)]):
        for c, (ref_name, ref) in enumerate(refs):
            obs = regrid_full(ref["lat"], ref["lon"], ref[key], m["lat"], m["lon"])
            bias = uniform_filter(m[key] - obs, size=smooth, mode="nearest")
            ax = axes[r, c]
            cs = ax.contourf(m["lon"], m["lat"], bias, levels=levels, cmap=plt.cm.RdBu, extend="both")
            clip_to_land(cs, ax)
            boundaries.boundary.plot(ax=ax, color="black", linewidth=0.7)
            ax.set_xlim(lon_box)
            ax.set_ylim(lat_box)
            ax.set_xlabel("Longitude" if r == 1 else "")
            ax.set_ylabel("Latitude" if c == 0 else "")
            ax.set_title(f"{model_name} - {ref_name}\n{label} percentile bias")
        cb = fig.colorbar(cs, ax=axes[r, :], shrink=0.9, pad=0.03)
        cb.set_ticks(levels[::4])  # round-number ticks: every 20 (p95) and every 40 (p99)
        cb.set_label("Bias (mm/day)")
    fig.suptitle(
        f"{model_name} Precipitation Percentile Bias vs Observations (land), 1981-2015\nPercentiles over {DEFN}; CHIRPS block-averaged to 0.25 deg",
        fontsize=13,
    )
    out = f"figures/percentile_bias_land_{model_name.replace(' ', '_')}_{tag}.png"
    plt.savefig(out, dpi=300, bbox_inches="tight")
    plt.show()

    return fig, axes


for mname in ["RegCM4.7", "COSMO-crCLIM", "REMO2015"]:
    percentile_bias_figure(mname)
