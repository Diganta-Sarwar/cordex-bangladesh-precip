import calendar
import os

import numpy as np
import pandas as pd
import shapely
import xarray as xr
from shapely.ops import unary_union

from shared.geography import boundaries

DIR = "data/trend_inputs"
FILES = {
    "CHIRPS": "CHIRPS_0p22.nc",
    "APHRODITE": "APHRODITE_0p22.nc",
    "RegCM4.7": "RegCM4.7_0p22.nc",
    "COSMO": "COSMO_0p22.nc",
    "REMO": "REMO_0p22.nc",
}
lat_box = (20.02, 26.98)
lon_box = (87.02, 93.98)
Y0, Y1 = 1981, 2015
MIN_VALID_FRAC = 0.99  # a cell counts as having data in a dataset if at least this fraction of its time steps are valid


def pick(names, candidates):
    low = {n.lower(): n for n in names}
    for c in candidates:
        if c in low:
            return low[c]
    return None


def load(path):
    ds = xr.open_dataset(path)
    names = list(ds.variables)
    latn = pick(names, ["lat", "latitude", "y"])
    lonn = pick(names, ["lon", "longitude", "x"])
    tn = pick(names, ["time"])
    assert latn and lonn and tn, f"cannot find lat/lon/time in {os.path.basename(path)}: {names}"
    assert ds[latn].ndim == 1 and ds[lonn].ndim == 1, "expected a regular lat/lon grid (1-D lat and lon)"
    cands = [v for v in ds.data_vars if ds[v].ndim == 3]
    pri = [v for v in cands if v.lower() in ("pr", "precip", "precipitation", "tp", "rain", "rainfall")]
    vname = (pri or cands)[0]
    da = ds[vname].transpose(tn, latn, lonn)
    da = da.sortby(latn).sortby(lonn)
    yr = da[tn].dt.year.values
    mo = da[tn].dt.month.values
    keep = np.where((yr >= Y0) & (yr <= Y1))[0]
    da = da.isel({tn: keep})
    yr, mo = yr[keep], mo[keep]
    vals = da.values.astype(np.float64)
    units = da.attrs.get("units", "")
    flux = ("kg" in units.lower()) or (np.nanmean(vals) < 1e-3)
    if flux:
        vals = vals * 86400
    monthly = len(set(zip(yr, mo))) == len(yr)
    wt = (
        np.array([calendar.monthrange(int(y), int(m))[1] for y, m in zip(yr, mo)], float)
        if monthly
        else np.ones(len(yr))
    )
    print(
        f"  {os.path.basename(path)}: variable '{vname}', units '{units or '?'}'{' (converted from flux to mm/day)' if flux else ''}, "
        f"{'monthly' if monthly else 'daily'} steps, {len(yr)} time steps {yr.min()}-{yr.max()}, grid {vals.shape[1]}x{vals.shape[2]}"
    )
    return dict(
        lat=da[latn].values, lon=da[lonn].values, vals=vals, year=yr, month=mo, wt=wt, monthly=monthly
    )


print("Reading the trend input files:")
D = {n: load(os.path.join(DIR, f)) for n, f in FILES.items()}
ref = D["CHIRPS"]
for n, d in D.items():
    assert (
        d["lat"].shape == ref["lat"].shape
        and d["lon"].shape == ref["lon"].shape
        and np.allclose(d["lat"], ref["lat"], atol=1e-3)
        and np.allclose(d["lon"], ref["lon"], atol=1e-3)
    ), f"{n} is not on the same grid as CHIRPS"
lat, lon = ref["lat"], ref["lon"]
LON, LAT = np.meshgrid(lon, lat)
w2d = np.cos(np.deg2rad(LAT))

# land cells: centre inside the land polygon (Bangladesh, India, Myanmar, Bhutan, Nepal) and inside the box
world = boundaries()
land_geom = unary_union(
    list(world[world["ADMIN"].isin(["Bangladesh", "India", "Myanmar", "Bhutan", "Nepal"])].geometry)
).buffer(0.05)
inbox = (LAT >= lat_box[0]) & (LAT <= lat_box[1]) & (LON >= lon_box[0]) & (LON <= lon_box[1])
land = inbox & shapely.contains_xy(land_geom, LON, LAT)
has = {
    n: (np.isfinite(d["vals"]).mean(axis=0) >= MIN_VALID_FRAC) for n, d in D.items()
}  # cells with data, per dataset
common = land & np.logical_and.reduce(list(has.values()))  # the SAME land cells for all five datasets
print(
    f"\nCells in the box: {int(inbox.sum())} | land cells: {int(land.sum())} | land cells with data in every dataset (used): {int(common.sum())}"
)

seasons = {"MAM": [3, 4, 5], "JJAS": [6, 7, 8, 9], "ON": [10, 11]}


def season_map(d, months):
    """1981-2015 mean precipitation of the season (mm/day) at every cell."""
    sel = np.isin(d["month"], months)
    x = d["vals"][sel]
    wt = d["wt"][sel][:, None, None]
    ok = np.isfinite(x)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.nansum(np.where(ok, x, 0) * wt, axis=0) / (ok * wt).sum(axis=0)


def taylor_stats(m, o, w):
    """Area-weighted centred pattern correlation, std ratio (model/obs) and normalised centred RMS difference."""
    mo, oo, ww = m[common], o[common], w[common]
    mm, om = np.sum(ww * mo) / ww.sum(), np.sum(ww * oo) / ww.sum()
    sm_, so_ = (
        np.sqrt(np.sum(ww * (mo - mm) ** 2) / ww.sum()),
        np.sqrt(np.sum(ww * (oo - om) ** 2) / ww.sum()),
    )
    r = np.sum(ww * (mo - mm) * (oo - om)) / ww.sum() / (sm_ * so_)
    crmsd = np.sqrt(np.sum(ww * ((mo - mm) - (oo - om)) ** 2) / ww.sum()) / so_
    return r, sm_ / so_, crmsd, mm, om


rows = []
for s, months in seasons.items():
    maps = {n: season_map(d, months) for n, d in D.items()}
    for ref_ in ["CHIRPS", "APHRODITE"]:
        for n in ["RegCM4.7", "COSMO", "REMO"] + (["APHRODITE"] if ref_ == "CHIRPS" else []):
            r, sd, cr, mm, om = taylor_stats(maps[n], maps[ref_], w2d)
            rows.append(
                dict(
                    reference=ref_,
                    dataset=n,
                    season=s,
                    r=r,
                    std_ratio=sd,
                    crmsd_norm=cr,
                    land_mean=mm,
                    ref_land_mean=om,
                    bias_pct=100 * (mm - om) / om,
                )
            )
T = pd.DataFrame(rows)
T.to_csv("data/taylor_stats_land.csv", index=False)
