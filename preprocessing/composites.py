import os
import shutil
import zipfile
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
import shapely
import xarray as xr
from scipy.ndimage import convolve1d
from shapely.ops import unary_union

from shared.geography import boundaries

OUT = "data"
DIR = "data/trend_inputs"
WIND_DIR = "data/raw/wind"
_scratch = TemporaryDirectory()
TMP = _scratch.name
CACHE = OUT + "/wind_active_break_composites.npz"
RECOMPUTE = True
MODELS = {
    "RegCM4.7": ("regcm", "RegCM4.7_0p22.nc"),
    "COSMO": ("cosmo", "COSMO_0p22.nc"),
}  # key in the wind file name, rainfall file
RAIN = {
    "CHIRPS": "CHIRPS_0p22.nc",
    "APHRODITE": "APHRODITE_0p22.nc",
    "RegCM4.7": "RegCM4.7_0p22.nc",
    "COSMO": "COSMO_0p22.nc",
    "REMO": "REMO_0p22.nc",
}
LAT0, LAT1, LON0, LON1 = 20.02, 26.98, 87.02, 93.98
PAD = 3
Y0, Y1 = 1981, 2015
BAND, NWT, THRESH, MIN_LEN = (
    (10, 90),
    100,
    1.0,
    3,
)  # same definition of active and break days as the rainfall composites

adm0 = boundaries()
box_gdf = adm0[adm0.intersects(shapely.box(LON0 - 1, LAT0 - 1, LON1 + 1, LAT1 + 1))]
land_geom = unary_union(list(box_gdf.geometry))


def compute():
    # ---------- 1. active and break days of each model from its own rainfall (identical to the rainfall composite cell)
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
            [
                c
                for c in cands
                if c.lower() in ("pr", "precip", "precipitation", "rain", "rainfall", "tp")
            ]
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

    print("Reading rainfall and finding the active and break days ...")
    raw = {n: load(os.path.join(DIR, f)) for n, f in RAIN.items()}
    t, lat, lon, _ = raw["CHIRPS"]
    LON, LAT = np.meshgrid(lon, lat)
    land = (
        (LAT >= LAT0)
        & (LAT <= LAT1)
        & (LON >= LON0)
        & (LON <= LON1)
        & shapely.contains_xy(land_geom.buffer(0.05), LON, LAT)
    )
    for n in RAIN:
        land &= np.isfinite(raw[n][3]).mean(axis=0) >= 0.99
    w = np.cos(np.deg2rad(LAT)) * land
    doy = np.minimum(t.dayofyear.values, 365) - 1
    k = np.arange(-NWT, NWT + 1)
    f1, f2 = 1 / BAND[1], 1 / BAND[0]
    wts = (
        np.where(
            k == 0,
            2 * (f2 - f1),
            (np.sin(2 * np.pi * f2 * k) - np.sin(2 * np.pi * f1 * k)) / (np.pi * np.where(k == 0, 1, k)),
        )
        * np.sinc(k / (NWT + 1))
    ).astype(np.float32)
    jjas = np.isin(t.month, [6, 7, 8, 9])

    def runs(cond):
        out, start = [], None
        for i, c in enumerate(np.append(cond, False)):
            if c and start is None:
                start = i
            if not c and start is not None:
                if i - start >= MIN_LEN:
                    out.append((start, i))
                start = None
        return out

    DAYS = {}
    for n in MODELS:
        x = np.where(np.isfinite(raw[n][3]), raw[n][3], 0.0)
        s = (x * w).sum(
            axis=(1, 2)
        ) / w.sum()  # land-mean rain (filtering is linear, so filter the mean)
        clim = np.array([s[doy == d].mean() for d in range(365)])
        F = np.fft.rfft(clim)
        F[4:] = 0
        idx = convolve1d(s - np.fft.irfft(F, n=365)[doy], wts, mode="constant")
        act = np.zeros(len(t), bool)
        brk = np.zeros(len(t), bool)
        for y in range(Y0, Y1 + 1):
            sel = np.where(jjas & (t.year == y))[0]
            z = (idx[sel] - idx[sel].mean()) / idx[sel].std()
            for a, b in runs(z >= THRESH):
                act[sel[a:b]] = True
            for a, b in runs(z <= -THRESH):
                brk[sel[a:b]] = True
        DAYS[n] = dict(active=set(t[act]), brk=set(t[brk]), jjas=set(t[jjas]))
        print(f"  {n}: {act.sum()} active days, {brk.sum()} break days, {jjas.sum()} JJAS days")

    # ---------- 2. wind files inside the zips
    found = {}
    for zf in sorted(os.listdir(WIND_DIR)):
        if zf.lower().endswith(".zip"):
            with zipfile.ZipFile(os.path.join(WIND_DIR, zf)) as z:
                for nm in z.namelist():
                    b = os.path.basename(nm)
                    var = b.split("_")[0].lower()
                    if b.endswith(".nc") and var in ("uas", "vas"):
                        for m, (key, _) in MODELS.items():
                            if key in b.lower():
                                found.setdefault((m, var), {})[b] = (os.path.join(WIND_DIR, zf), nm)
    for m in MODELS:
        print(f"  wind files for {m}:", {v: len(found.get((m, v), {})) for v in ("uas", "vas")})
        assert found.get((m, "uas")) and found.get((m, "vas")), (
            f"uas/vas files for {m} not found in {WIND_DIR}"
        )

    def rot2geo(rlat, rlon, pole_lat, pole_lon):
        rlat, rlon = np.meshgrid(np.asarray(rlat, float), np.asarray(rlon, float), indexing="ij")
        pr, lr, pp = np.deg2rad(rlat), np.deg2rad(rlon), np.deg2rad(pole_lat)
        la = np.rad2deg(
            np.arcsin(np.clip(np.sin(pr) * np.sin(pp) + np.cos(pr) * np.cos(lr) * np.cos(pp), -1, 1))
        )
        lo = (
            np.rad2deg(
                np.arctan2(
                    np.cos(pr) * np.sin(lr),
                    np.sin(pp) * np.cos(pr) * np.cos(lr) - np.cos(pp) * np.sin(pr),
                )
            )
            + pole_lon
            + 180.0
        )
        return la, (lo + 180.0) % 360.0 - 180.0

    def data_latlon(ds, sd):
        """lat/lon of the DATA grid; some COSMO u/v files store lat/lon on another grid, then they are rebuilt from rlat/rlon"""
        if ds["lat"].ndim == 1:
            lo, la = np.meshgrid(ds["lon"].values, ds["lat"].values)
            return la, lo
        if ds["lat"].dims == tuple(sd):
            return ds["lat"].values, ds["lon"].values
        gm = [v for v in ds.variables if "grid_north_pole_latitude" in ds[v].attrs][0]
        print(
            f"    (stored lat/lon are on {ds['lat'].dims}, data on {tuple(sd)}: coordinates rebuilt from {sd[0]}/{sd[1]})"
        )
        return rot2geo(
            ds[sd[0]].values,
            ds[sd[1]].values,
            float(ds[gm].attrs["grid_north_pole_latitude"]),
            float(ds[gm].attrs["grid_north_pole_longitude"]),
        )

    def composite(model, var):
        """mean of one wind component over active, break and all JJAS days, on the model grid around the study area"""
        sums = {k: None for k in ("active", "brk", "jjas")}
        cnt = dict(active=0, brk=0, jjas=0)
        info = {}
        seen = set()
        for b, (zpath, member) in sorted(found[(model, var)].items()):
            os.makedirs(TMP, exist_ok=True)
            path = os.path.join(TMP, b)
            if not os.path.exists(path):
                print(f"  extracting {b} ...")
                with zipfile.ZipFile(zpath) as z, z.open(member) as src, open(path, "wb") as dst:
                    shutil.copyfileobj(src, dst, 1 << 24)
            ds = xr.open_dataset(path, drop_variables=["lat_vertices", "lon_vertices"])
            da = ds[[v for v in ds.data_vars if v.lower() == var][0]]
            for d in list(da.dims):
                if d != "time" and da.sizes[d] == 1:
                    da = da.isel({d: 0}, drop=True)
            sd = [d for d in da.dims if d != "time"]
            la, lo = data_latlon(ds, sd)
            inb = (la >= LAT0) & (la <= LAT1) & (lo >= LON0) & (lo <= LON1)
            rows, cols = np.where(inb.any(axis=1))[0], np.where(inb.any(axis=0))[0]
            rs = slice(max(rows.min() - PAD, 0), min(rows.max() + PAD + 1, la.shape[0]))
            cs = slice(max(cols.min() - PAD, 0), min(cols.max() + PAD + 1, la.shape[1]))
            tw = pd.DatetimeIndex(da["time"].values).normalize()
            ysign = 1 if (sd[0] not in ds.coords or ds[sd[0]].values[1] > ds[sd[0]].values[0]) else -1
            info = dict(
                lat=la[rs, cs], lon=lo[rs, cs], std=da.attrs.get("standard_name", ""), ysign=ysign
            )
            for y in sorted(set(tw.year)):
                if y < Y0 or y > Y1:
                    continue
                ii = np.where((tw.year == y) & np.isin(tw.month, [6, 7, 8, 9]))[0]
                ii = np.array([i for i in ii if tw[i] not in seen], dtype=int)
                if len(ii) == 0:
                    continue
                seen.update(tw[ii])
                a = da.isel({"time": slice(ii.min(), ii.max() + 1), sd[0]: rs, sd[1]: cs}).values.astype(
                    np.float64
                )[ii - ii.min()]
                for kk in sums:
                    m = np.array([d in DAYS[model][kk] for d in tw[ii]])
                    if m.any():
                        sums[kk] = a[m].sum(axis=0) if sums[kk] is None else sums[kk] + a[m].sum(axis=0)
                        cnt[kk] += int(m.sum())
            ds.close()
            os.remove(path)
        return {kk: sums[kk] / cnt[kk] for kk in sums}, cnt, info

    def grid_angle(la, lo, ysign):
        dlat = np.gradient(la, axis=0) * ysign
        dlon = np.gradient(lo, axis=0) * ysign * np.cos(np.deg2rad(la))
        return np.arctan2(dlon, dlat)

    res = {}
    for model in MODELS:
        print(f"{model}: reading uas")
        U, cu, iu = composite(model, "uas")
        print(f"{model}: reading vas")
        V, cv, iv = composite(model, "vas")
        assert iu["lat"].shape == iv["lat"].shape and np.allclose(iu["lat"], iv["lat"]), (
            "uas and vas are on different grids"
        )
        grid_rel = iu["std"].startswith("grid_") or iv["std"].startswith("grid_")
        th = grid_angle(iu["lat"], iu["lon"], iu["ysign"]) if grid_rel else None
        res[f"{model}__lat"], res[f"{model}__lon"] = iu["lat"], iu["lon"]
        for kk in U:
            u, v = U[kk], V[kk]
            if (
                grid_rel
            ):  # components along the model grid -> rotate to east/north (linear, so exact for means)
                u, v = u * np.cos(th) + v * np.sin(th), -u * np.sin(th) + v * np.cos(th)
            res[f"{model}__u_{kk}"], res[f"{model}__v_{kk}"] = u, v
            res[f"{model}__n_{kk}"] = np.array(cu[kk])
        print(
            f"  {model}: standard names {iu['std'] or 'none'} / {iv['std'] or 'none'} -> "
            + ("grid-relative, rotated to east/north" if grid_rel else "east/north, used as they are")
            + f"; days used: active {cu['active']}, break {cu['brk']}, JJAS {cu['jjas']}"
        )
    np.savez_compressed(CACHE, **res)
    print("Composites saved to", CACHE)


if RECOMPUTE or not os.path.exists(CACHE):
    compute()
