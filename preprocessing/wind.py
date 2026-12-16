import os
import shutil
import zipfile
from tempfile import TemporaryDirectory

import numpy as np
import xarray as xr

lat_box = (20.02, 26.98)
lon_box = (87.02, 93.98)
PAD = 3  # extra model cells around the box so edge cells are never cut off
Y0, Y1 = 1981, 2015
seasons = {"MAM": [3, 4, 5], "JJAS": [6, 7, 8, 9], "ON": [10, 11]}
ROOT = "data/raw/wind"
_scratch = TemporaryDirectory()
OUT = _scratch.name
DELETE_AFTER = True
MODEL_KEYS = [
    ("RegCM4.7", ("regcm",)),
    ("COSMO-crCLIM", ("cosmo", "clmcom")),
    ("REMO2015", ("remo", "gerics")),
]
USE = [
    "RegCM4.7",
    "COSMO-crCLIM",
]
VARS = {
    "uas": "u",
    "vas": "v",
    "sfcwind": "speed",
}  # CORDEX names: eastward / northward 10 m wind and 10 m wind speed


def which_model(text):
    t = text.lower()
    for m, keys in MODEL_KEYS:
        if any(k in t for k in keys):
            return m
    return None


found = {}  # (model, variable) -> {file name: (container path, member name or None)}
dupes = 0


def register(base, container, member):
    global dupes
    var = base.split("_")[0].lower()
    if base.lower().endswith(".nc") and var in VARS:
        d = found.setdefault((which_model(base), var), {})
        if base in d:
            dupes += 1  # Keep one copy per filename.
        else:
            d[base] = (container, member)


for dp, dn, fn in os.walk(ROOT):
    for f in fn:
        p = os.path.join(dp, f)
        if f.lower().endswith(".nc"):
            register(f, p, None)
        elif f.lower().endswith(".zip"):
            try:
                with zipfile.ZipFile(p) as z:
                    for nm in z.namelist():
                        register(os.path.basename(nm), p, nm)
            except Exception as ex:
                print(f"  could not read {f} ({type(ex).__name__})")
need = [(m, v) for m in USE for v in VARS]
print("\nWind files found (model / variable -> number of files; only the models in USE are processed):")
for m, _ in MODEL_KEYS:
    print(f"  {m:14s}", {v: len(found.get((m, v), {})) for v in VARS})
if None in {k[0] for k in found}:
    print(
        "  (some wind files could not be matched to a model:",
        [b for k, d in found.items() if k[0] is None for b in d],
        ")",
    )
if dupes:
    print(f"  ({dupes} duplicate copies of the same file were ignored)")
missing = [k for k in need if not found.get(k)]
if missing:
    raise RuntimeError(f"Missing wind inputs {missing}")


def rot2geo(rlat, rlon, pole_lat, pole_lon):
    """Rotated-pole grid -> geographic lat/lon (degrees); checked against pyproj."""
    rlat, rlon = np.meshgrid(np.asarray(rlat, float), np.asarray(rlon, float), indexing="ij")
    pr, lr, pp = np.deg2rad(rlat), np.deg2rad(rlon), np.deg2rad(pole_lat)
    lat = np.rad2deg(
        np.arcsin(np.clip(np.sin(pr) * np.sin(pp) + np.cos(pr) * np.cos(lr) * np.cos(pp), -1, 1))
    )
    lon = (
        np.rad2deg(
            np.arctan2(
                np.cos(pr) * np.sin(lr), np.sin(pp) * np.cos(pr) * np.cos(lr) - np.cos(pp) * np.sin(pr)
            )
        )
        + pole_lon
        + 180.0
    )
    return lat, (lon + 180.0) % 360.0 - 180.0


def data_latlon(ds, sd):
    """Geographic lat/lon of the DATA grid. Some COSMO u/v files store lat/lon on a different (y, x) grid than the data;
    then the coordinates are rebuilt from the data's own rlat/rlon and the rotated pole."""
    if ds["lat"].ndim == 1:
        lon, lat = np.meshgrid(ds["lon"].values, ds["lat"].values)
        return lat, lon
    if ds["lat"].dims == tuple(sd):
        return ds["lat"].values, ds["lon"].values
    gm = [v for v in ds.variables if "grid_north_pole_latitude" in ds[v].attrs][0]
    print(
        f"    (stored lat/lon are on {ds['lat'].dims}, data on {tuple(sd)}: rebuilding coordinates from {sd[0]}/{sd[1]})"
    )
    return rot2geo(
        ds[sd[0]].values,
        ds[sd[1]].values,
        float(ds[gm].attrs["grid_north_pole_latitude"]),
        float(ds[gm].attrs["grid_north_pole_longitude"]),
    )


def grid_angle(lat, lon, ysign=1):
    """Angle of the grid's +y direction, clockwise from true north (radians), at every cell."""
    dlat = np.gradient(lat, axis=0) * ysign
    dlon = np.gradient(lon, axis=0) * ysign * np.cos(np.deg2rad(lat))
    return np.arctan2(dlon, dlat)


def accumulate(model, var):
    sums = cnts = None
    seen = set()
    info = {}
    for base, (container, member) in sorted(found[(model, var)].items()):
        if member is None:
            path, extracted = container, False
        else:
            os.makedirs(OUT, exist_ok=True)
            path, extracted = os.path.join(OUT, base), True
            if not os.path.exists(path):
                print(f"  extracting {base} ...")
                with zipfile.ZipFile(container) as z, z.open(member) as src, open(path, "wb") as dst:
                    shutil.copyfileobj(src, dst, 1 << 24)
        ds = xr.open_dataset(path, drop_variables=["lat_vertices", "lon_vertices"])
        vname = [v for v in ds.data_vars if v.lower() == var][0]
        da = ds[vname]
        for d in list(da.dims):  # drop a length-1 height dimension if present
            if d != "time" and da.sizes[d] == 1:
                da = da.isel({d: 0}, drop=True)
        sd = [d for d in da.dims if d != "time"]
        assert len(sd) == 2, f"unexpected dimensions {da.dims}"
        lat, lon = data_latlon(ds, sd)
        ysign = (
            1
            if (
                sd[0] not in ds.coords or ds[sd[0]].size < 2 or ds[sd[0]].values[1] > ds[sd[0]].values[0]
            )
            else -1
        )
        inbox = (lat >= lat_box[0]) & (lat <= lat_box[1]) & (lon >= lon_box[0]) & (lon <= lon_box[1])
        rows = np.where(inbox.any(axis=1))[0]
        cols = np.where(inbox.any(axis=0))[0]
        rs = slice(max(rows.min() - PAD, 0), min(rows.max() + PAD + 1, lat.shape[0]))
        cs = slice(max(cols.min() - PAD, 0), min(cols.max() + PAD + 1, lat.shape[1]))
        yr = da["time"].dt.year.values
        mo = da["time"].dt.month.values
        dy = da["time"].dt.day.values
        key = yr * 10000 + mo * 100 + dy
        keep = np.array(
            [i for i in np.where((yr >= Y0) & (yr <= Y1))[0] if key[i] not in seen], dtype=int
        )  # skips days already read from another file
        seen.update(key[keep].tolist())
        a = da.isel({sd[0]: rs, sd[1]: cs, "time": keep}).values.astype(np.float64)
        if sums is None:
            sums = np.zeros((12,) + a.shape[1:])
            cnts = np.zeros((12,) + a.shape[1:])
            info = dict(
                lat=lat[rs, cs],
                lon=lon[rs, cs],
                units=da.attrs.get("units", "?"),
                std=da.attrs.get("standard_name", ""),
                ysign=ysign,
            )
        for m in range(1, 13):
            sel = mo[keep] == m
            if sel.any():
                sums[m - 1] += np.nansum(a[sel], axis=0)
                cnts[m - 1] += np.isfinite(a[sel]).sum(axis=0)
        ds.close()
        if extracted and DELETE_AFTER:
            os.remove(path)
    return sums, cnts, info


sm = {}
for model in USE:
    e = {}
    meta = {}
    for var, short in VARS.items():
        print(f"{model}: {var}")
        sums, cnts, info = accumulate(model, var)
        meta[var] = info
        for s, months in seasons.items():
            tot, n = sums[[m - 1 for m in months]].sum(axis=0), cnts[[m - 1 for m in months]].sum(axis=0)
            with np.errstate(invalid="ignore", divide="ignore"):
                e[f"{s}_{short}"] = np.where(n > 0, tot / n, np.nan)
            e[f"days_{s}_{short}"] = np.array(int(n.max()))
    lat, lon = meta["uas"]["lat"], meta["uas"]["lon"]
    for var in ("vas", "sfcwind"):
        assert (
            meta[var]["lat"].shape == lat.shape
            and np.allclose(meta[var]["lat"], lat)
            and np.allclose(meta[var]["lon"], lon)
        ), "grids differ between variables"
    e["lat"], e["lon"] = lat, lon
    grid_rel = meta["uas"]["std"].startswith("grid_") or meta["vas"]["std"].startswith("grid_")
    if grid_rel:  # components along the model grid: rotate the seasonal means to east / north (rotation is linear, so this is exact)
        th = grid_angle(lat, lon, meta["uas"]["ysign"])
        for s in seasons:
            ug, vg = e[f"{s}_u"].copy(), e[f"{s}_v"].copy()
            e[f"{s}_u"] = ug * np.cos(th) + vg * np.sin(th)
            e[f"{s}_v"] = -ug * np.sin(th) + vg * np.cos(th)
    sm[model] = e
    print(
        f"{model}: units {[meta[v]['units'] for v in VARS]}, standard names {[meta[v]['std'] or 'none' for v in ('uas', 'vas')]} -> "
        + (
            "grid-relative components, rotated to east/north"
            if grid_rel
            else "earth-relative (east/north), used as they are"
        )
        + f" | days MAM {int(e['days_MAM_speed'])}, JJAS {int(e['days_JJAS_speed'])}, ON {int(e['days_ON_speed'])}"
    )

np.savez_compressed(
    "data/wind_seasonal_means.npz",
    **{f"{n}__{k}": v for n, e in sm.items() for k, v in e.items()},
)
