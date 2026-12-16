"""Subset a local NOAA ETOPO1 relief grid in metres."""

import numpy as np
import xarray as xr

lat_box = (20.02, 26.98)
lon_box = (87.02, 93.98)
PAD = 0.2


def pick(names, candidates):
    low = {n.lower(): n for n in names}
    for c in candidates:
        if c in low:
            return low[c]
    return None


def sub(da, name, lo, hi):
    c = da[name].values
    return da.sel({name: slice(hi, lo)}) if c[0] > c[-1] else da.sel({name: slice(lo, hi)})


def from_dataset(ds):
    names = list(ds.variables)
    latn = pick(names, ["lat", "latitude", "y"])
    lonn = pick(names, ["lon", "longitude", "x"])
    varn = pick(names, ["z", "altitude", "elevation", "elev", "topo", "height", "dem", "band1"])
    if varn is None:
        varn = [v for v in ds.data_vars if ds[v].ndim == 2][0]
    da = ds[varn]
    da = sub(da, latn, lat_box[0] - PAD, lat_box[1] + PAD)
    da = sub(da, lonn, lon_box[0] - PAD, lon_box[1] + PAD).transpose(latn, lonn)
    lat, lon, z = da[latn].values, da[lonn].values, da.values.astype("float32")
    if lat[0] > lat[-1]:
        lat, z = lat[::-1], z[::-1]
    return lat, lon, z


with xr.open_dataset("data/raw/etopo1.nc") as ds:
    lat, lon, z = from_dataset(ds)
    np.savez_compressed("data/topography_box.npz", lat=lat, lon=lon, z=z)
