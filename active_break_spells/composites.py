import os

import matplotlib.pyplot as plt
import numpy as np
import shapely

from shared.geography import boundaries as load_borders

os.makedirs("figures", exist_ok=True)
# ===== 10 m wind on active and break days of the monsoon (JJAS): RegCM4.7 and COSMO-crCLIM =====


OUT = "figures"
MODELS = ["RegCM4.7", "COSMO"]
Z = np.load("data/wind_active_break_composites.npz")
LAT0, LAT1, LON0, LON1 = 20.02, 26.98, 87.02, 93.98
adm0 = load_borders()
box_gdf = adm0[adm0.intersects(shapely.box(LON0 - 1, LAT0 - 1, LON1 + 1, LAT1 + 1))]
# ---------- 4. figure: rows = active, break, active minus break; columns = models
BOX = shapely.box(LON0, LAT0, LON1, LAT1)
borders = box_gdf.boundary.clip(BOX)
spd = lambda m, kk: np.hypot(Z[f"{m}__u_{kk}"], Z[f"{m}__v_{kk}"])
vmax = np.ceil(
    max(
        np.nanmax(
            spd(m, kk)[
                (Z[f"{m}__lat"] >= LAT0)
                & (Z[f"{m}__lat"] <= LAT1)
                & (Z[f"{m}__lon"] >= LON0)
                & (Z[f"{m}__lon"] <= LON1)
            ]
        )
        for m in MODELS
        for kk in ("active", "brk")
    )
)
dmax = max(np.nanpercentile(np.abs(spd(m, "active") - spd(m, "brk")), 99) for m in MODELS)
dmax = np.ceil(dmax * 2) / 2
ST = 2  # draw every 2nd arrow
fig, axes = plt.subplots(3, len(MODELS), figsize=(5.4 * len(MODELS), 15.5))
for j, m in enumerate(MODELS):
    la, lo = Z[f"{m}__lat"], Z[f"{m}__lon"]
    for i, (kk, lab) in enumerate(
        (("active", "active days"), ("brk", "break days"), ("diff", "active minus break"))
    ):
        ax = axes[i, j]
        if kk == "diff":
            u, v = Z[f"{m}__u_active"] - Z[f"{m}__u_brk"], Z[f"{m}__v_active"] - Z[f"{m}__v_brk"]
            cf2 = ax.contourf(
                lo,
                la,
                spd(m, "active") - spd(m, "brk"),
                levels=np.linspace(-dmax, dmax, 9),
                cmap="RdBu_r",
                extend="both",
            )
            q2 = ax.quiver(
                lo[::ST, ::ST],
                la[::ST, ::ST],
                u[::ST, ::ST],
                v[::ST, ::ST],
                scale=dmax * 12,
                width=0.004,
                color="k",
            )
            title = f"({'abcdef'[i * len(MODELS) + j]}) {m}: {lab}"
        else:
            u, v = Z[f"{m}__u_{kk}"], Z[f"{m}__v_{kk}"]
            cf1 = ax.contourf(
                lo, la, np.hypot(u, v), levels=np.linspace(0, vmax, 11), cmap="YlGnBu", extend="max"
            )
            q1 = ax.quiver(
                lo[::ST, ::ST],
                la[::ST, ::ST],
                u[::ST, ::ST],
                v[::ST, ::ST],
                scale=vmax * 12,
                width=0.004,
                color="k",
            )
            title = f"({'abcdef'[i * len(MODELS) + j]}) {m}: {lab} ({int(Z[f'{m}__n_{kk}'])} days)"
        borders.plot(ax=ax, color="black", linewidth=0.8)
        ax.set_xlim(LON0, LON1)
        ax.set_ylim(LAT0, LAT1)
        ax.set_aspect(1 / np.cos(np.deg2rad(23.5)))
        ax.set_xticks(range(88, 94))
        ax.set_xticklabels([f"{x}°E" for x in range(88, 94)], fontsize=8)
        ax.set_yticks(range(21, 27))
        ax.set_yticklabels([f"{y}°N" for y in range(21, 27)] if j == 0 else [], fontsize=8)
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.set_title(title, fontsize=11)
        if j == len(MODELS) - 1:
            ax.quiverkey(
                q2 if kk == "diff" else q1,
                0.82,
                -0.085,
                1 if kk == "diff" else 5,
                f"{1 if kk == 'diff' else 5} m/s",
                labelpos="E",
                coordinates="axes",
                fontproperties=dict(size=8),
            )
fig.subplots_adjust(left=0.07, right=0.88, top=0.95, bottom=0.04, hspace=0.2, wspace=0.06)
p1, p2, p3 = axes[0, -1].get_position(), axes[1, -1].get_position(), axes[2, -1].get_position()
fig.colorbar(
    cf1, cax=fig.add_axes([0.9, p2.y0, 0.018, p1.y1 - p2.y0]), label="Speed of the mean 10 m wind (m/s)"
)
fig.colorbar(
    cf2,
    cax=fig.add_axes([0.9, p3.y0, 0.018, p3.height]),
    format="%.2f",
    label="Speed difference, active minus break (m/s)",
)
fig.suptitle("Mean 10 m wind on active and break days of the monsoon (JJAS 1981-2015)", fontsize=13)
plt.savefig(OUT + "/wind_active_break_composites.png", dpi=300, bbox_inches="tight")
plt.show()
