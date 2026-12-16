import numpy as np
import shapely
from shapely.ops import unary_union

from shared.geography import boundaries

from .native import inputs, pr_to_mmday

lat_box = (20.02, 26.98)
lon_box = (87.02, 93.98)
ds_chirps, ds_aphro, ds_regcm, ds_cosmo, ds_remo = inputs()


BIN = 1.0  # mm/day, width of each intensity bin
NB = 3001  # bins 0-1, 1-2, ... ; the last bin also catches anything larger than 3000 mm/day
MIN_VALID = 5  # a CHIRPS 0.25deg block is kept if at least this many of its 25 fine cells are land
PAD = 3  # extra model cells around the box so edge cells are never cut off

world = boundaries()
land = unary_union(
    list(world[world["ADMIN"].isin(["Bangladesh", "India", "Myanmar", "Bhutan", "Nepal"])].geometry)
)
geoms = {
    "standard": land.buffer(0.05),  # land cells: centre on land (small margin so coastal cells are kept)
    "interior": land.buffer(-0.15),
}  # robustness check: only cells at least ~0.15 deg (about one cell) inland


def cells_in(geom, lat2d, lon2d):
    inbox = (lat2d >= lat_box[0]) & (lat2d <= lat_box[1]) & (lon2d >= lon_box[0]) & (lon2d <= lon_box[1])
    minx, miny, maxx, maxy = geom.bounds
    cand = inbox & (lon2d >= minx) & (lon2d <= maxx) & (lat2d >= miny) & (lat2d <= maxy)
    m = np.zeros(lat2d.shape, bool)
    jj, ii = np.where(cand)
    if len(jj):
        m[jj, ii] = shapely.contains_xy(geom, lon2d[jj, ii], lat2d[jj, ii])
    return m


def pooled_hist(a, lat2d, lon2d):
    """a: (time, y, x) in mm/day. Pools every valid day of every land cell into 1 mm/day bins (dry days included)."""
    out = {}
    for key, geom in geoms.items():
        m = cells_in(geom, lat2d, lon2d)
        x = a[:, m]
        x = x[np.isfinite(x)]
        idx = np.minimum((np.maximum(x, 0) / BIN).astype(np.int64), NB - 1)
        out[key] = np.bincount(idx, minlength=NB).astype(np.int64)
        out[key + "_cells"] = np.array(int(m.sum()))
    return out


pdf = {}

# CHIRPS: average daily rainfall over 5x5 blocks (0.25 deg, APHRODITE's grid) BEFORE binning, so its scale matches the models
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
lon2d, lat2d = np.meshgrid(
    ds_chirps["lon"].values[: bx * 5][2::5], ds_chirps["lat"].values[: by * 5][2::5]
)
pdf["CHIRPS 0.25deg"] = pooled_hist(
    blocks.reshape(-1, by, bx), lat2d, lon2d
)  # padding days are NaN and ignored
del blocks

# APHRODITE: native 0.25 deg, already mm/day
lon2d, lat2d = np.meshgrid(ds_aphro["longitude"].values, ds_aphro["latitude"].values)
pdf["APHRODITE"] = pooled_hist(ds_aphro["precip"].values, lat2d, lon2d)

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
    pdf[name] = pooled_hist(a, lat[rs, cs_], lon[rs, cs_])
    del a

np.savez_compressed(
    "data/intensity_pdf_hist.npz",
    BIN=BIN,
    **{f"{n}__{k}": v for n, e in pdf.items() for k, v in e.items()},
)
