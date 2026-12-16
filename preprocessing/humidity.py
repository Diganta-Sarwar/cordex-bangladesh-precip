import glob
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
SRC = "data/raw/humidity"
_scratch = TemporaryDirectory()
OUT = _scratch.name
MODEL_KEYS = [
    ("RegCM4.7", ("regcm",)),
    ("COSMO-crCLIM", ("cosmo", "clmcom")),
    ("REMO2015", ("remo", "gerics")),
]


def which_model(text):
    t = text.lower()
    for m, keys in MODEL_KEYS:
        if any(k in t for k in keys):
            return m
    return None


members = {}
for zp in sorted(glob.glob(SRC + "/*.zip")):
    with zipfile.ZipFile(zp) as z:
        for nm in z.namelist():
            base = os.path.basename(nm)
            if base.lower().endswith(".nc") and "huss" in base.lower():
                model = which_model(base)
                print(f"{os.path.basename(zp)}: {base} -> {model}")
                members.setdefault(model, []).append((zp, nm))
need = {m for m, _ in MODEL_KEYS}
if set(members) != need:
    raise RuntimeError(
        f"Expected one humidity file for each of {sorted(need)} but found {sorted(map(str, members))}. "
        "Check the archive member names."
    )


os.makedirs(OUT, exist_ok=True)
paths = {}
for model, items in members.items():
    paths[model] = []
    for zp, nm in items:
        target = os.path.join(OUT, os.path.basename(nm))
        if not os.path.exists(target):
            print(f"Extracting {os.path.basename(nm)} from {os.path.basename(zp)} ...")
            with zipfile.ZipFile(zp) as z, z.open(nm) as src, open(target, "wb") as dst:
                shutil.copyfileobj(src, dst, 1 << 24)
        paths[model].append(target)


sm = {}
for model, files in paths.items():
    sums = cnts = None
    first_day = last_day = None
    for f in sorted(files):
        ds = xr.open_dataset(f, drop_variables=["lat_vertices", "lon_vertices"])
        da = ds["huss"]
        for d in list(da.dims):  # drop a length-1 height dimension if present
            if d != "time" and da.sizes[d] == 1:
                da = da.isel({d: 0}, drop=True)
        sd = [d for d in da.dims if d != "time"]
        assert len(sd) == 2, f"unexpected dimensions {da.dims}"
        lat, lon = ds["lat"].values, ds["lon"].values
        if lat.ndim == 1:
            lon, lat = np.meshgrid(lon, lat)
        inbox = (lat >= lat_box[0]) & (lat <= lat_box[1]) & (lon >= lon_box[0]) & (lon <= lon_box[1])
        rows = np.where(inbox.any(axis=1))[0]
        cols = np.where(inbox.any(axis=0))[0]
        rs = slice(max(rows.min() - PAD, 0), min(rows.max() + PAD + 1, lat.shape[0]))
        cs = slice(max(cols.min() - PAD, 0), min(cols.max() + PAD + 1, lat.shape[1]))
        yr = da["time"].dt.year.values
        mo = da["time"].dt.month.values
        keep = np.where((yr >= Y0) & (yr <= Y1))[0]
        a = da.isel({sd[0]: rs, sd[1]: cs, "time": keep}).values.astype(np.float64)
        mo = mo[keep]
        if sums is None:
            sums = np.zeros((12,) + a.shape[1:])
            cnts = np.zeros((12,) + a.shape[1:])
            units = da.attrs.get("units", "?")
            lat_c, lon_c = lat[rs, cs], lon[rs, cs]
        for m in range(1, 13):
            sel = mo == m
            if sel.any():
                sums[m - 1] += np.nansum(a[sel], axis=0)
                cnts[m - 1] += np.isfinite(a[sel]).sum(axis=0)
        t = da["time"].isel(time=keep)
        first_day = t.values[0] if first_day is None else min(first_day, t.values[0])
        last_day = t.values[-1] if last_day is None else max(last_day, t.values[-1])
        ds.close()
    e = dict(lat=lat_c, lon=lon_c)
    for s, months in seasons.items():
        tot, n = sums[[m - 1 for m in months]].sum(axis=0), cnts[[m - 1 for m in months]].sum(axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            e[s] = np.where(n > 0, tot / n, np.nan)
        e["days_" + s] = np.array(int(n.max()))
    scale = (
        1000.0 if np.nanmax(e["JJAS"]) < 0.1 else 1.0
    )  # kg/kg -> g/kg (auto-detected from the magnitude)
    for s in seasons:
        e[s] = e[s] * scale
    sm[model] = e
    print(
        f"{model}: units '{units}', x{scale:g} -> g/kg | {str(first_day)[:10]} to {str(last_day)[:10]} | "
        f"days used MAM {int(e['days_MAM'])}, JJAS {int(e['days_JJAS'])}, ON {int(e['days_ON'])}"
    )

np.savez_compressed(
    "data/huss_seasonal_means_gkg.npz", **{f"{n}__{k}": v for n, e in sm.items() for k, v in e.items()}
)
