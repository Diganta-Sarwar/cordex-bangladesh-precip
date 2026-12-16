import os

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shapely
import xarray as xr
from shapely.ops import unary_union

from shared.geography import boundaries as load_borders

os.makedirs("figures", exist_ok=True)


OUT = "figures"
DIR = "data/trend_inputs"
FILES = {
    "CHIRPS": "CHIRPS_0p22.nc",
    "APHRODITE": "APHRODITE_0p22.nc",
    "RegCM4.7": "RegCM4.7_0p22.nc",
    "COSMO": "COSMO_0p22.nc",
    "REMO": "REMO_0p22.nc",
}
names = list(FILES)
LAT0, LAT1, LON0, LON1 = 20.02, 26.98, 87.02, 93.98
Y0, Y1 = 1981, 2015
REGION = "Bangladesh"
REL_FRAC = 0.9  # onset when rain reaches this fraction of the dataset's own JJAS mean
SEARCH = ("05-01", "07-31")  # onset is searched for between these dates
col = {
    "CHIRPS": "black",
    "APHRODITE": "dimgray",
    "RegCM4.7": "#1f77b4",
    "COSMO": "#d62728",
    "REMO": "#2ca02c",
}


# ---------- 1. read daily rainfall, land cells of Bangladesh with data in all five datasets
def pick(ns, cands):
    low = {n.lower(): n for n in ns}
    return next((low[c] for c in cands if c in low), None)


def load(path):
    ds = xr.open_dataset(path)
    ns = list(ds.variables)
    latn, lonn, tn = (
        pick(ns, ["lat", "latitude", "y"]),
        pick(ns, ["lon", "longitude", "x"]),
        pick(ns, ["time"]),
    )
    cands = [v for v in ds.data_vars if ds[v].ndim == 3]
    v = (
        [c for c in cands if c.lower() in ("pr", "precip", "precipitation", "rain", "rainfall", "tp")]
        or cands
    )[0]
    da = (
        ds[v]
        .transpose(tn, latn, lonn)
        .sortby(latn)
        .sortby(lonn)
        .sel({tn: slice(f"{Y0}-01-01", f"{Y1}-12-31")})
    )
    vals = da.values.astype(np.float32)
    if "kg" in da.attrs.get("units", "").lower() or np.nanmean(vals) < 1e-3:
        vals *= 86400
    return pd.DatetimeIndex(da[tn].values).normalize(), da[latn].values, da[lonn].values, vals


print("Reading the daily files ...")
raw = {n: load(os.path.join(DIR, f)) for n, f in FILES.items()}
t, lat, lon, _ = raw["CHIRPS"]
for n in names:
    assert len(raw[n][0]) == len(t) and (raw[n][0] == t).all(), f"{n}: dates differ from CHIRPS"
LON, LAT = np.meshgrid(lon, lat)

adm0 = load_borders()
box_gdf = adm0[adm0.intersects(shapely.box(LON0 - 1, LAT0 - 1, LON1 + 1, LAT1 + 1))]
inbox = (LAT >= LAT0) & (LAT <= LAT1) & (LON >= LON0) & (LON <= LON1)
land = inbox & shapely.contains_xy(unary_union(list(box_gdf.geometry)).buffer(0.05), LON, LAT)
for n in names:
    land &= np.isfinite(raw[n][3]).mean(axis=0) >= 0.99
bgd = adm0[adm0["ADM0_A3"] == "BGD"].geometry.iloc[0].buffer(0.05)
reg = land & shapely.contains_xy(bgd, LON, LAT)
w = np.cos(np.deg2rad(LAT)) * reg
print(f"Cells in the region ({REGION}): {int(reg.sum())}")

S = {
    n: np.nansum(np.where(np.isfinite(raw[n][3]), raw[n][3], 0) * w, axis=(1, 2)) / w.sum()
    for n in names
}  # region-mean daily rain

# ---------- 2. onset date of each year
JJAS_CLIM = {n: S[n][np.isin(t.month, [6, 7, 8, 9])].mean() for n in names}


def onset_rel(s, y, thr):
    """first day in the search window when the 5-day mean AND the following 30-day mean both reach
    REL_FRAC x the dataset's own JJAS mean"""
    yr = t.year == y
    d0, d1 = (
        np.where(yr & (t >= f"{y}-{SEARCH[0]}"))[0][0],
        np.where(yr & (t <= f"{y}-{SEARCH[1]}"))[0][-1],
    )
    for d in range(d0, d1 + 1):
        if s[d : d + 5].mean() >= thr and s[d : d + 30].mean() >= thr:
            return t[d]
    return pd.NaT


def day_since_15may(d):
    return np.nan if pd.isna(d) else (d - pd.Timestamp(d.year, 5, 15)).days


D = pd.DataFrame(
    {
        n: [day_since_15may(onset_rel(S[n], y, REL_FRAC * JJAS_CLIM[n])) for y in range(Y0, Y1 + 1)]
        for n in names
    },
    index=pd.Index(range(Y0, Y1 + 1), name="year"),
)
D.to_csv(os.path.join(OUT, f"onset_dates_{REGION}_REL.csv"))
fig, ax = plt.subplots(figsize=(11, 4.8))
doy = np.minimum(t.dayofyear.values, 365)
for n in names:
    c = pd.Series(S[n]).groupby(doy).mean().rolling(5, center=True, min_periods=1).mean()
    x = pd.Timestamp(2001, 1, 1) + pd.to_timedelta(c.index - 1, unit="D")
    ax.plot(
        x,
        c.values,
        color=col[n],
        lw=2 if n in ("CHIRPS", "APHRODITE") else 1.4,
        ls="--" if n == "APHRODITE" else "-",
        label=n,
    )
    ax.axhline(REL_FRAC * JJAS_CLIM[n], color=col[n], lw=0.8, ls=":")
    ax.axvline(
        pd.Timestamp(2001, 5, 15) + pd.Timedelta(days=float(D[n].mean())), color=col[n], lw=1, ls="-."
    )
ax.set_xlim(pd.Timestamp(2001, 3, 1), pd.Timestamp(2001, 10, 31))
ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
ax.set_ylabel("Region-mean rain, 5-day smoothed (mm/day)")
ax.grid(alpha=0.3)
ax.legend(fontsize=9)
ax.set_title(
    f"Mean annual cycle over {REGION}, {Y0}-{Y1}: dotted = REL threshold, dash-dot = mean REL onset date",
    fontsize=11,
)
plt.tight_layout()
plt.savefig(os.path.join(OUT, f"onset_check_annual_cycle_{REGION}.png"), dpi=200, bbox_inches="tight")
plt.show()
