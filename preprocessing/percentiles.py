import warnings

import numpy as np

from .native import inputs, pr_to_mmday

lat_box = (20.02, 26.98)
lon_box = (87.02, 93.98)
ds_chirps, ds_aphro, ds_regcm, ds_cosmo, ds_remo = inputs()
QS = (95, 99)
WET_ONLY = False  # False: percentiles over ALL days; True: over wet days only (>= THR)
THR = 1.0  # mm/day, used only if WET_ONLY
MIN_VALID = 5  # a CHIRPS 0.25deg block is kept if at least this many of its 25 fine cells are land
PAD = 3  # extra model cells around the box so edge cells are never cut off
tag = "wetdays" if WET_ONLY else "alldays"


def percentiles(a):
    """a: (time, y, x) in mm/day, NaN = missing. Returns {'p95': 2D, 'p99': 2D}."""
    a = a.astype("float32", copy=False)
    if WET_ONLY:
        a = np.where(a >= THR, a, np.nan)
    out = {}
    has_nan = bool(np.isnan(a).any())
    for q in QS:
        if has_nan:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", category=RuntimeWarning)
                out[f"p{q}"] = np.nanpercentile(a, q, axis=0)
        else:
            out[f"p{q}"] = np.percentile(a, q, axis=0)
    return out


pc = {}  # percentile maps (mm/day) on each dataset's grid

# CHIRPS: average daily rainfall over 5x5 blocks (0.25 deg, APHRODITE's grid) BEFORE taking percentiles
a = ds_chirps["pr"].values  # (year, month0, day, lat, lon)
ny_, nm_, nd_, nlat, nlon = a.shape
by, bx = nlat // 5, nlon // 5
blocks = np.full((ny_, nm_, nd_, by, bx), np.nan, np.float32)
for yi in range(ny_):
    b = a[yi, :, :, : by * 5, : bx * 5].reshape(nm_, nd_, by, 5, bx, 5)
    cnt = np.isfinite(b).sum(axis=(3, 5))
    tot = np.nansum(b, axis=(3, 5))
    with np.errstate(invalid="ignore", divide="ignore"):
        blocks[yi] = np.where(cnt >= MIN_VALID, tot / cnt, np.nan)
del a
lat_c = ds_chirps["lat"].values[: by * 5][2::5]
lon_c = ds_chirps["lon"].values[: bx * 5][2::5]
lon2d, lat2d = np.meshgrid(lon_c, lat_c)
pc["CHIRPS 0.25deg"] = dict(
    lat=lat2d, lon=lon2d, **percentiles(blocks.reshape(-1, by, bx))
)  # padding days are NaN and ignored
del blocks

# APHRODITE: native 0.25 deg, already mm/day
lon2d, lat2d = np.meshgrid(ds_aphro["longitude"].values, ds_aphro["latitude"].values)
pc["APHRODITE"] = dict(lat=lat2d, lon=lon2d, **percentiles(ds_aphro["precip"].values))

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
    a = pr_to_mmday(sub.values, ds["pr"].attrs.get("units"))
    pc[name] = dict(lat=lat[rs, cs_], lon=lon[rs, cs_], **percentiles(a))
    del a

for n, e in pc.items():
    print(
        f"{n:15s} grid {e['lat'].shape} | mean p95 = {np.nanmean(e['p95']):6.1f} | mean p99 = {np.nanmean(e['p99']):6.1f} mm/day"
    )

np.savez_compressed(
    f"data/percentiles_pr_mmday_{tag}.npz",
    **{f"{n}__{k}": v for n, e in pc.items() for k, v in e.items()},
)
print("Saved percentiles_pr_mmday_%s.npz" % tag)
