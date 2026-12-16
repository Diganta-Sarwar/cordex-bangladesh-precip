import numpy as np

from .native import inputs, pr_to_mmday

lat_box = (20.02, 26.98)
lon_box = (87.02, 93.98)
ds_chirps, ds_aphro, ds_regcm, ds_cosmo, ds_remo = inputs()
seasons = {"Pre-Monsoon": [3, 4, 5], "Monsoon": [6, 7, 8, 9], "Post-Monsoon": [10, 11]}
PAD = 3  # extra model cells around the box so edge cells are never cut off

sm = {}  # seasonal-mean precipitation (mm/day), native grids

# CHIRPS: native 0.05 deg, month index is 0-based in this file
lon2d, lat2d = np.meshgrid(ds_chirps["lon"].values, ds_chirps["lat"].values)
e = dict(lat=lat2d, lon=lon2d)
for s, months in seasons.items():
    e[s] = (
        ds_chirps["pr"]
        .sel(month=[m - 1 for m in months])
        .mean(dim=["year", "month", "day"], skipna=True)
        .values
    )
sm["CHIRPS"] = e

# APHRODITE: native 0.25 deg, already mm/day
lon2d, lat2d = np.meshgrid(ds_aphro["longitude"].values, ds_aphro["latitude"].values)
e = dict(lat=lat2d, lon=lon2d)
for s, months in seasons.items():
    e[s] = (
        ds_aphro["precip"]
        .sel(time=ds_aphro["time.month"].isin(months))
        .mean(dim="time", skipna=True)
        .values
    )
sm["APHRODITE"] = e

# CORDEX models: crop to the box plus PAD cells, 1981-2015, flux -> mm/day
for name, ds, ld, xd in [
    ("RegCM4.7", ds_regcm, "y", "x"),
    ("COSMO-crCLIM", ds_cosmo, "rlat", "rlon"),
    ("REMO2015", ds_remo, "rlat", "rlon"),
]:
    lat = ds["lat"].values
    lon = ds["lon"].values
    inbox = (lat >= lat_box[0]) & (lat <= lat_box[1]) & (lon >= lon_box[0]) & (lon <= lon_box[1])
    rows = np.where(inbox.any(axis=1))[0]
    cols = np.where(inbox.any(axis=0))[0]
    rs = slice(max(rows.min() - PAD, 0), min(rows.max() + PAD + 1, lat.shape[0]))
    cs_ = slice(max(cols.min() - PAD, 0), min(cols.max() + PAD + 1, lat.shape[1]))
    sub = ds["pr"].sel(time=slice("1981-01-01", "2015-12-31")).isel({ld: rs, xd: cs_})
    units = ds["pr"].attrs.get("units")
    e = dict(lat=lat[rs, cs_], lon=lon[rs, cs_])
    for s, months in seasons.items():
        e[s] = pr_to_mmday(sub.sel(time=sub["time.month"].isin(months)).mean(dim="time").values, units)
    sm[name] = e
    print(
        f"{name}: grid {e['lat'].shape}, monsoon mean over grid = {np.nanmean(e['Monsoon']):.2f} mm/day"
    )

np.savez_compressed(
    "data/seasonal_mean_pr_mmday.npz", **{f"{n}__{k}": v for n, e in sm.items() for k, v in e.items()}
)
print("Saved:", list(sm))
