import calendar
import os

import numpy as np
import pandas as pd
import shapely
import xarray as xr
from scipy import stats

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
SEASONS = {"MAM": [3, 4, 5], "JJAS": [6, 7, 8, 9], "ON": [10, 11], "Annual": list(range(1, 13))}
MIN_VALID_FRAC = 0.99
SISTERS = ["Assam", "Meghalaya", "Tripura", "Mizoram", "Manipur", "Nagaland", "Arunachal Pradesh"]
style = {
    "CHIRPS": dict(color="black", marker="o"),
    "APHRODITE": dict(color="dimgray", marker="s"),
    "RegCM4.7": dict(color="#1f77b4", marker="^"),
    "COSMO": dict(color="#d62728", marker="D"),
    "REMO": dict(color="#2ca02c", marker="v"),
}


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
    da = ds[v].transpose(tn, latn, lonn).sortby(latn).sortby(lonn)
    yr, mo = da[tn].dt.year.values, da[tn].dt.month.values
    keep = (yr >= Y0) & (yr <= Y1)
    da, yr, mo = da.isel({tn: np.where(keep)[0]}), yr[keep], mo[keep]
    vals = da.values.astype(np.float64)
    if "kg" in da.attrs.get("units", "").lower() or np.nanmean(vals) < 1e-3:
        vals *= 86400
    monthly = len(set(zip(yr, mo))) == len(yr)
    wt = (
        np.array([calendar.monthrange(int(a), int(b))[1] for a, b in zip(yr, mo)], float)
        if monthly
        else np.ones(len(yr))
    )
    return dict(
        lat=da[latn].values, lon=da[lonn].values, vals=vals, year=yr, month=mo, wt=wt, monthly=monthly
    )


print("Reading the trend input files ...")
D = {n: load(os.path.join(DIR, f)) for n, f in FILES.items()}
lat, lon = D["CHIRPS"]["lat"], D["CHIRPS"]["lon"]
for n, d in D.items():
    assert np.allclose(d["lat"], lat, atol=1e-3) and np.allclose(d["lon"], lon, atol=1e-3), (
        f"{n} is not on the CHIRPS grid"
    )
LON, LAT = np.meshgrid(lon, lat)
w2d = np.cos(np.deg2rad(LAT))
inbox = (LAT >= LAT0) & (LAT <= LAT1) & (LON >= LON0) & (LON <= LON1)
has_all = np.logical_and.reduce(
    [np.isfinite(d["vals"]).mean(axis=0) >= MIN_VALID_FRAC for d in D.values()]
)

adm1 = boundaries("admin_1_states_provinces")
st = adm1[(adm1["adm0_a3"] == "IND") & adm1["name"].isin(SISTERS)].set_index("name")
masks = {
    s: inbox & has_all & shapely.contains_xy(st.loc[s].geometry, LON, LAT)
    for s in SISTERS
    if s in st.index
}
ne_mask = np.logical_or.reduce(list(masks.values()))
print("\nGrid cells (0.22°) used, land cells with data in all five datasets:")
for s, m in masks.items():
    print(f"  {s:18s} {int(m.sum()):4d}")
print(
    f"  {'Northeast India':18s} {int(ne_mask.sum()):4d}  (all parts of the seven states inside the box)"
)


def series(d, mask, months):
    x, w = d["vals"][:, mask], w2d[mask]
    ok = np.isfinite(x)
    daily = np.nansum(np.where(ok, x, 0) * w, axis=1) / np.maximum((ok * w).sum(axis=1), 1e-12)
    out = []
    for y in range(Y0, Y1 + 1):
        sel = (d["year"] == y) & np.isin(d["month"], months) & ok.any(axis=1)
        need = len(months) if d["monthly"] else sum(calendar.monthrange(y, m)[1] for m in months)
        out.append(
            np.sum(daily[sel] * d["wt"][sel]) / np.sum(d["wt"][sel])
            if sel.sum() >= 0.9 * need
            else np.nan
        )
    return np.array(out)


def mk_p(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    n = len(x)
    s = sum(np.sign(x[j] - x[i]) for i in range(n - 1) for j in range(i + 1, n))
    _, c = np.unique(x, return_counts=True)
    var = (n * (n - 1) * (2 * n + 5) - sum(t * (t - 1) * (2 * t + 5) for t in c)) / 18
    z = 0.0 if s == 0 else (s - np.sign(s)) / np.sqrt(var)
    return 2 * (1 - stats.norm.cdf(abs(z)))


def trends(region, mask):
    rows, ts = [], {}
    yrs = np.arange(Y0, Y1 + 1, dtype=float)
    for s, ms in SEASONS.items():
        for n in names:
            y = series(D[n], mask, ms)
            ts[f"{n}__{s}"] = y
            ok = np.isfinite(y)
            sl, ic, lo, hi = stats.theilslopes(y[ok], yrs[ok], 0.95)
            rows.append(
                dict(
                    region=region,
                    season=s,
                    dataset=n,
                    mean=np.nanmean(y),
                    slope_dec=10 * sl,
                    lo_dec=10 * lo,
                    hi_dec=10 * hi,
                    pct_dec=100 * 10 * sl / np.nanmean(y),
                    p_mk=mk_p(y[ok]),
                    intercept=ic,
                    n_cells=int(mask.sum()),
                )
            )
    return pd.DataFrame(rows), pd.DataFrame(ts, index=pd.Index(range(Y0, Y1 + 1), name="year"))


R, TS = trends("Northeast India", ne_mask)
TS.to_csv(os.path.join(OUT, "trend_timeseries_NE_India.csv"))
