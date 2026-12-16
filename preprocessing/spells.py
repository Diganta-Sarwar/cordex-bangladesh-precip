import os

import numpy as np
import pandas as pd
import shapely
import xarray as xr
from scipy.ndimage import convolve1d
from shapely.ops import unary_union

from shared.geography import boundaries

OUT = "data"
DIR = OUT + "/trend_inputs"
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
BAND = (10, 90)  # band-pass periods (days), as in Shahi
NWT = 100  # Lanczos weights on each side
THRESH, MIN_LEN = (
    1.0,
    3,
)  # active: index >= +1 for >= 3 consecutive days; break: index <= -1 for >= 3 days
INDEX_REGION = "land"  # 'land' = all land cells in the box;  'hills' = Meghalaya-Sylhet box below (sensitivity test)
HILLS = (24.2, 26.0, 90.0, 92.5)  # lat0, lat1, lon0, lon1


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

adm0 = boundaries()
box_gdf = adm0[adm0.intersects(shapely.box(LON0 - 1, LAT0 - 1, LON1 + 1, LAT1 + 1))]
land_geom = unary_union(list(box_gdf.geometry)).buffer(0.05)
inbox = (LAT >= LAT0) & (LAT <= LAT1) & (LON >= LON0) & (LON <= LON1)
land = inbox & shapely.contains_xy(land_geom, LON, LAT)
for n in names:
    land &= np.isfinite(raw[n][3]).mean(axis=0) >= 0.99
idx_mask = (
    land
    if INDEX_REGION == "land"
    else land & (LAT >= HILLS[0]) & (LAT <= HILLS[1]) & (LON >= HILLS[2]) & (LON <= HILLS[3])
)
w_idx = np.cos(np.deg2rad(LAT)) * idx_mask
print(
    f"Land cells: {int(land.sum())};  cells in the index region ({INDEX_REGION}): {int(idx_mask.sum())}"
)


def anomalies(x):
    doy = np.minimum(t.dayofyear.values, 365) - 1
    x = np.where(np.isfinite(x), x, 0.0)
    clim = np.zeros((365,) + x.shape[1:], np.float32)
    for d in range(365):
        clim[d] = x[doy == d].mean(axis=0)
    F = np.fft.rfft(clim, axis=0)
    F[4:] = 0
    return x - np.fft.irfft(F, n=365, axis=0)[doy]


def lanczos_bandpass(T_short, T_long, nwt):
    k = np.arange(-nwt, nwt + 1)
    f1, f2 = 1 / T_long, 1 / T_short
    w = np.where(
        k == 0,
        2 * (f2 - f1),
        (np.sin(2 * np.pi * f2 * k) - np.sin(2 * np.pi * f1 * k)) / (np.pi * np.where(k == 0, 1, k)),
    )
    return (w * np.sinc(k / (nwt + 1))).astype(np.float32)


wts = lanczos_bandpass(BAND[0], BAND[1], NWT)
jjas = np.isin(t.month, [6, 7, 8, 9])


def spells(cond):
    """boolean array -> list of (start, end) runs of True that last at least MIN_LEN days, within one JJAS season"""
    runs, start = [], None
    for i, c in enumerate(np.append(cond, False)):
        if c and start is None:
            start = i
        if not c and start is not None:
            if i - start >= MIN_LEN:
                runs.append((start, i))
            start = None
    return runs


Fd, ACT, BRK, STATS = {}, {}, {}, []
for n in names:
    a = anomalies(raw[n][3])
    a[:, ~land] = 0
    Fd[n] = convolve1d(a, wts, axis=0, mode="constant")
    idx = (Fd[n] * w_idx).sum(axis=(1, 2)) / w_idx.sum()
    act = np.zeros(len(t), bool)
    brk = np.zeros(len(t), bool)
    for y in range(Y0, Y1 + 1):
        sel = np.where(jjas & (t.year == y))[0]
        z = (idx[sel] - idx[sel].mean()) / idx[sel].std()
        ra, rb = spells(z >= THRESH), spells(z <= -THRESH)
        for s, e in ra:
            act[sel[s:e]] = True
        for s, e in rb:
            brk[sel[s:e]] = True
        STATS.append(
            dict(
                dataset=n,
                year=y,
                n_active_spells=len(ra),
                n_break_spells=len(rb),
                active_days=sum(e - s for s, e in ra),
                break_days=sum(e - s for s, e in rb),
                longest_active=max([e - s for s, e in ra], default=0),
                longest_break=max([e - s for s, e in rb], default=0),
            )
        )
    ACT[n], BRK[n] = act, brk

ST = pd.DataFrame(STATS)
ST.to_csv(os.path.join(OUT, f"active_break_spells_by_year_{INDEX_REGION}.csv"), index=False)
