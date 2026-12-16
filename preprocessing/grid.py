import os

import numpy as np
import pandas as pd
import xarray as xr
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import Delaunay

from .native import MODELS, observations

chirps, aphro = observations()
Y0, Y1 = 1981, 2015
OUT = "data/trend_inputs"
os.makedirs(OUT, exist_ok=True)


# common regular 0.22° grid over the Bangladesh + NE India box
tlat = np.round(np.arange(20.02, 26.99, 0.22), 3)
tlon = np.round(np.arange(87.02, 93.99, 0.22), 3)
print("target grid:", len(tlat), "x", len(tlon))

# CHIRPS: real time axis (month/day are 0-indexed)
pr_c = chirps["pr"].sel(year=slice(Y0, Y1))
yy, mm, dd = np.meshgrid(
    pr_c.year.values.astype(int), pr_c.month.values + 1, pr_c.day.values + 1, indexing="ij"
)
dates = pd.to_datetime(
    pd.DataFrame({"year": yy.ravel(), "month": mm.ravel(), "day": dd.ravel()}), errors="coerce"
)  # invalid dates (Feb 30 etc.) -> NaT
valid = dates.notna().values

vals = pr_c.transpose("year", "month", "day", "lat", "lon").values.reshape(
    -1, pr_c.sizes["lat"], pr_c.sizes["lon"]
)
chirps_d = xr.DataArray(
    vals[valid],
    dims=("time", "lat", "lon"),
    coords={"time": dates[valid].values, "lat": pr_c.lat.values, "lon": pr_c.lon.values},
    name="pr",
)
del vals, pr_c
print(
    "CHIRPS days:",
    chirps_d.time.size,
    "(expect 12783)",
    chirps_d.time.values[0],
    chirps_d.time.values[-1],
)


# average 0.05° cells into each 0.22° target box, one year at a time (saves memory)
def block_mean(da, half=0.11):
    latb = np.append(tlat - half, tlat[-1] + half)
    lonb = np.append(tlon - half, tlon[-1] + half)
    out = (
        da.groupby_bins("lat", latb, labels=tlat)
        .mean("lat")
        .groupby_bins("lon", lonb, labels=tlon)
        .mean("lon")
    )
    return out.rename({"lat_bins": "lat", "lon_bins": "lon"})


chirps_r = xr.concat([block_mean(chirps_d.sel(time=str(y))) for y in range(Y0, Y1 + 1)], dim="time")
chirps_r = chirps_r.transpose("time", "lat", "lon")
del chirps_d

# APHRODITE: 0.25° -> 0.22°
aph = aphro["precip"].rename({"latitude": "lat", "longitude": "lon"}).sel(time=slice(str(Y0), str(Y1)))
aph = aph.where(aph >= 0)  # remove any missing-value flags
aph_r = aph.interp(lat=tlat, lon=tlon, kwargs={"fill_value": "extrapolate"})

print(
    "annual mean (mm/yr)  CHIRPS:",
    round(float(chirps_r.mean()) * 365.25),
    " APHRODITE:",
    round(float(aph_r.mean()) * 365.25),
)


model_files = MODELS
DROP = ["lat_vertices", "lon_vertices", "time_bnds", "lat_bnds", "lon_bnds"]
gx, gy = np.meshgrid(tlon, tlat)
target_pts = np.column_stack([gx.ravel(), gy.ravel()])


def load_and_regrid(path, name):
    ds = xr.open_dataset(path, drop_variables=DROP)
    print(name, dict(ds.sizes))
    lat2d, lon2d = ds["lat"], ds["lon"]
    ydim, xdim = lat2d.dims

    # crop to the box + 1° margin so we only read what we need
    inbox = (
        (lat2d > tlat[0] - 1) & (lat2d < tlat[-1] + 1) & (lon2d > tlon[0] - 1) & (lon2d < tlon[-1] + 1)
    )
    iy = np.where(inbox.any(xdim))[0]
    ix = np.where(inbox.any(ydim))[0]
    sl = {ydim: slice(iy.min(), iy.max() + 1), xdim: slice(ix.min(), ix.max() + 1)}

    pr = ds["pr"].sel(time=slice(str(Y0), str(Y1))).isel(sl).squeeze(drop=True)
    pr = (pr.transpose("time", ydim, xdim) * 86400).load()  # kg m-2 s-1 -> mm/day
    lat_c, lon_c = lat2d.isel(sl).values, lon2d.isel(sl).values

    tri = Delaunay(np.column_stack([lon_c.ravel(), lat_c.ravel()]))
    flat = pr.values.reshape(pr.sizes["time"], -1)  # (time, points)
    out = LinearNDInterpolator(tri, flat.T)(target_pts)  # (targets, time)
    out = out.T.reshape(-1, len(tlat), len(tlon))
    res = xr.DataArray(
        out.astype("float32"),
        dims=("time", "lat", "lon"),
        coords={"time": pr.time.values, "lat": tlat, "lon": tlon},
        name="pr",
    )
    print("   days:", res.time.size, " annual mean (mm/yr):", round(float(res.mean()) * 365.25))
    return res


models = {n: load_and_regrid(p, n) for n, p in model_files.items()}

# one valid-cell mask shared by ALL five datasets
mask = (
    np.isfinite(chirps_r.mean("time"))
    & np.isfinite(aph_r.mean("time"))
    & np.all([np.isfinite(m.mean("time")) for m in models.values()], axis=0)
)
print("valid cells in all datasets:", int(mask.sum()))

datasets = {"CHIRPS": chirps_r.where(mask), "APHRODITE": aph_r.where(mask)}
datasets.update({n: m.where(mask) for n, m in models.items()})

for n, d in datasets.items():
    d.to_netcdf(f"data/trend_inputs/{n}_0p22.nc")
