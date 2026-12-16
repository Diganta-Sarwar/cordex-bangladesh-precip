import os

import matplotlib.pyplot as plt
import mpl_toolkits.axisartist.floating_axes as FA
import mpl_toolkits.axisartist.grid_finder as GF
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.projections import PolarAxes

os.makedirs("figures", exist_ok=True)


T = pd.read_csv("data/taylor_stats_land.csv")
for REF in ["CHIRPS", "APHRODITE"]:
    models = ["RegCM4.7", "COSMO", "REMO"]
    labels = {"RegCM4.7": "RegCM4.7", "COSMO": "COSMO-crCLIM", "REMO": "GERICS-REMO2015"}
    model_color = {"RegCM4.7": "#1f77b4", "COSMO": "#d62728", "REMO": "#2ca02c"}
    season_marker = {"MAM": "^", "JJAS": "D", "ON": "v"}
    season_size = {
        "MAM": 14,
        "JJAS": 9.5,
        "ON": 12,
    }  # different sizes keep near-identical points visible
    season_z = {"MAM": 3, "JJAS": 5, "ON": 4}

    pts = T[(T.reference == REF) & (T.dataset.isin(models))]
    if (pts.r < 0).any():
        raise ValueError(
            "A negative correlation was found - a quarter-circle diagram cannot show it. Send me the printed table."
        )
    max_std = max(2.0, np.ceil(pts.std_ratio.max() * 1.08 * 10) / 10)

    fig = plt.figure(figsize=(11, 7.5))
    tr = PolarAxes.PolarTransform()
    r_locs = np.array([0, 0.2, 0.4, 0.6, 0.7, 0.8, 0.9, 0.95, 0.99, 1])
    t_locs = np.arccos(r_locs)
    gh = FA.GridHelperCurveLinear(
        tr,
        extremes=(0, np.pi / 2, 0, max_std),
        grid_locator1=GF.FixedLocator(t_locs),
        tick_formatter1=GF.DictFormatter(dict(zip(t_locs, [f"{x:.2f}" for x in r_locs]))),
    )
    ax = fig.add_subplot(111, axes_class=FA.FloatingAxes, grid_helper=gh)
    fig.subplots_adjust(left=0.08, right=0.70, bottom=0.12, top=0.88)
    ax.axis["top"].set_axis_direction("bottom")
    ax.axis["top"].toggle(ticklabels=True, label=True)
    ax.axis["top"].major_ticklabels.set_axis_direction("top")
    ax.axis["top"].label.set_axis_direction("top")
    ax.axis["top"].label.set_text("Correlation")
    ax.axis["left"].set_axis_direction("bottom")
    ax.axis["left"].label.set_text("Standard deviation ratio (model / observation)")
    ax.axis["right"].set_axis_direction("top")
    ax.axis["right"].toggle(ticklabels=True)
    ax.axis["right"].major_ticklabels.set_axis_direction("left")
    ax.axis["bottom"].set_visible(False)
    ax.grid(True, linestyle=":", alpha=0.5)
    pa = ax.get_aux_axes(tr)
    phi = np.linspace(0, np.pi, 400)
    for rms in (0.5, 1.0, 1.5, 2.0):  # centred-RMS-difference circles around the reference point (1, 0)
        x = 1 + rms * np.cos(phi)
        y = rms * np.sin(phi)
        keep = (x >= 0) & (np.hypot(x, y) <= max_std)
        pa.plot(
            np.arctan2(y[keep], x[keep]),
            np.hypot(x[keep], y[keep]),
            "--",
            color="gray",
            alpha=0.45,
            linewidth=0.9,
        )
    pa.plot(0, 1, "k*", markersize=18, zorder=6)
    for _, p in pts.iterrows():
        pa.plot(
            np.arccos(np.clip(p.r, -1, 1)),
            p.std_ratio,
            marker=season_marker[p.season],
            color=model_color[p.dataset],
            markeredgecolor="black",
            markeredgewidth=0.6,
            markersize=season_size[p.season],
            linestyle="",
            zorder=season_z[p.season],
        )
    ax.set_title(
        f"Taylor diagram: seasonal-mean precipitation vs {REF} (1981-2015)\ncolour = model, symbol = season; land cells only",
        pad=30,
        fontsize=11,
    )
    mh = [
        Line2D(
            [],
            [],
            marker="o",
            color=model_color[m],
            markeredgecolor="black",
            linestyle="",
            markersize=10,
            label=labels[m],
        )
        for m in models
    ]
    sh = [
        Line2D(
            [],
            [],
            marker=mk,
            color="lightgray",
            markeredgecolor="black",
            linestyle="",
            markersize=10,
            label=s,
        )
        for s, mk in season_marker.items()
    ]
    oh = [
        Line2D([], [], marker="*", color="k", linestyle="", markersize=14, label=f"{REF} (reference)"),
        Line2D(
            [], [], linestyle="--", color="gray", label="centred RMS difference\n(0.5, 1.0, 1.5, 2.0)"
        ),
    ]
    fig.legend(handles=mh, title="Model", loc="upper left", bbox_to_anchor=(0.72, 0.82), frameon=True)
    fig.legend(handles=sh, title="Season", loc="upper left", bbox_to_anchor=(0.72, 0.60), frameon=True)
    fig.legend(handles=oh, loc="upper left", bbox_to_anchor=(0.72, 0.38), frameon=True)
    out = f"figures/taylor_{REF}_3seasons_land.png"
    plt.savefig(out, dpi=300, bbox_inches="tight")
    plt.show()
