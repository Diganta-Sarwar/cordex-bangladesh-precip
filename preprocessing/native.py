from pathlib import Path

import xarray as xr

RAW = Path("data/raw")
MODELS = {"RegCM4.7": RAW / "regcm.nc", "COSMO": RAW / "cosmo.nc", "REMO": RAW / "remo.nc"}
CHIRPS = RAW / "chirps.nc"
APHRO = RAW / "aphrodite.nc"


def observations():
    c = xr.open_dataset(CHIRPS).sel(year=slice(1981, 2015))
    a = xr.open_dataset(APHRO).sel(time=slice("1981", "2015"))
    if (
        list(c.month.values) != list(range(12))
        or list(c.day.values) != list(range(31))
        or list(c.year.values) != list(range(1981, 2016))
    ):
        raise ValueError("Expected annual CHIRPS with zero-based months and days, 1981–2015")
    return c, a


def inputs():
    return (
        *observations(),
        *(xr.open_dataset(p, drop_variables=["lat_vertices", "lon_vertices"]) for p in MODELS.values()),
    )


def pr_to_mmday(v, units):
    return v * 86400 if units and "kg" in units.lower() else v
