import geopandas as gpd
import numpy as np
import pandas as pd
import shapely
import xarray as xr

from .native import APHRO, CHIRPS, MODELS

PATHS = {"CHIRPS": (str(CHIRPS), "pr"), "APHRODITE": (str(APHRO), "precip")}
for short, label in zip(MODELS, ["RegCM4.7", "COSMO-crCLIM", "REMO2015"]):
    PATHS[label] = (str(MODELS[short]), "pr")
OUT = "data/"


URL = (
    "https://media.githubusercontent.com/media/wmgeolab/geoBoundaries/main/"
    "releaseData/gbOpen/BGD/ADM1/geoBoundaries-BGD-ADM1.geojson"
)
adm1 = gpd.read_file(URL)

to_old = {
    "Dhaka": "Dhaka",
    "Mymensingh": "Dhaka",
    "Rajshani": "Rajshahi",
    "Rajshahi": "Rajshahi",
    "Rangpur": "Rajshahi",  # 'Rajshani' = typo in the source file
    "Chittagong": "Chittagong",
    "Chattogram": "Chittagong",
    "Khulna": "Khulna",
    "Barisal": "Barishal",
    "Barishal": "Barishal",
    "Sylhet": "Sylhet",
}
adm1["old_div"] = adm1["shapeName"].map(to_old)
assert adm1["old_div"].notna().all(), adm1.loc[adm1["old_div"].isna(), "shapeName"]

DIVS = ["Dhaka", "Chittagong", "Rajshahi", "Khulna", "Barishal", "Sylhet"]
divs = adm1.dissolve(by="old_div").loc[DIVS, ["geometry"]]
BOX = dict(lat=(20.3, 26.8), lon=(87.9, 92.8))  # covers all of Bangladesh


def _find(ds, names):
    for n in names:
        if n in ds.variables:
            return n
    raise KeyError(f"none of {names} in {list(ds.variables)}")


def load_std(path, var=None):
    """Return (da, lat2d, lon2d) with da in mm/day, cropped to BOX."""
    if any(ch in path for ch in "*?"):
        ds = xr.open_mfdataset(
            path, combine="by_coords", data_vars="minimal", coords="minimal", compat="override"
        )
    else:
        ds = xr.open_dataset(path)
    var = var or [v for v in ds.data_vars if ds[v].ndim >= 3][0]
    da = ds[var]
    la, lo = _find(ds, ["lat", "latitude"]), _find(ds, ["lon", "longitude"])
    lat, lon = ds[la], ds[lo]
    if lat.ndim == 1:  # regular grid (CHIRPS, APHRODITE)
        sdims = (lat.dims[0], lon.dims[0])
        da = da.sortby(la).sel({la: slice(*BOX["lat"]), lo: slice(*BOX["lon"])})
        lon2d, lat2d = np.meshgrid(da[lo].values, da[la].values)
    else:  # rotated / curvilinear (models)
        sdims = lat.dims
        inside = (
            (lat >= BOX["lat"][0])
            & (lat <= BOX["lat"][1])
            & (lon >= BOX["lon"][0])
            & (lon <= BOX["lon"][1])
        ).values
        r, c = np.where(inside)
        sl = {sdims[0]: slice(r.min(), r.max() + 1), sdims[1]: slice(c.min(), c.max() + 1)}
        da = da.isel(sl)
        lat2d, lon2d = lat.isel(sl).values, lon.isel(sl).values
    da = da.transpose(..., *sdims)
    units = str(da.attrs.get("units", ""))
    if "s-1" in units or "s**-1" in units or "/s" in units:
        da = da * 86400.0
        print(f"  converted {units} -> mm/day")
    return da, lat2d, lon2d


def division_weights(lat2d, lon2d):
    W = np.zeros((len(DIVS), lat2d.size))
    for i, d in enumerate(DIVS):
        inside = shapely.contains_xy(divs.geometry[d], lon2d.ravel(), lat2d.ravel())
        W[i, inside] = np.cos(np.deg2rad(lat2d.ravel()[inside]))
    return W


def _wmean(X, W):  # NaN-aware weighted mean
    V = np.isfinite(X)
    num = np.where(V, X, 0.0) @ W.T
    den = V.astype(float) @ W.T
    with np.errstate(invalid="ignore", divide="ignore"):
        return num / den


def division_daily(da, W, block=366):
    lead = list(da.dims)[:-2]
    if "time" in lead:  # (time, y, x)
        da = da.sel(time=slice("1981-01-01", "2015-12-31"))
        out = [
            _wmean(da.isel(time=slice(s, s + block)).values.reshape(-1, W.shape[1]), W)
            for s in range(0, da.sizes["time"], block)
        ]
        df = pd.DataFrame(np.vstack(out), columns=DIVS)
        df["year"] = da["time"].dt.year.values
        df["month"] = da["time"].dt.month.values
    else:  # CHIRPS (year, month, day, y, x), 0-indexed month/day
        assert lead == ["year", "month", "day"], lead
        da = da.sel(year=slice(1981, 2015))
        m0, d0 = int(da["month"].min()), int(da["day"].min())
        rows = []
        for y in da["year"].values:
            X = da.sel(year=y).values
            nm, nd = X.shape[:2]
            M = _wmean(X.reshape(nm * nd, -1), W)
            mm = np.repeat(da["month"].values - m0 + 1, nd)
            dd = np.tile(da["day"].values - d0 + 1, nm)
            ok = (
                pd.to_datetime(dict(year=np.full(mm.size, int(y)), month=mm, day=dd), errors="coerce")
                .notna()
                .values
            )  # drops Feb 30 etc.
            r = pd.DataFrame(M[ok], columns=DIVS)
            r["year"] = int(y)
            r["month"] = mm[ok]
            rows.append(r)
        df = pd.concat(rows, ignore_index=True)
    return df


daily, ncells = {}, {}
for name, (path, var) in PATHS.items():
    csv = OUT + f"daily_division_mean_{name}.csv"

    print(name, "...")
    da, la, lo = load_std(path, var)
    W = division_weights(la, lo)
    ncells[name] = dict(zip(DIVS, (W > 0).sum(1)))
    daily[name] = division_daily(da, W)
    daily[name].to_csv(csv, index=False)

print(pd.DataFrame(ncells).T)  # grid cells per division, per dataset
