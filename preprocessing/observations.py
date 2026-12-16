"""Convert daily NetCDF observations into the regional layouts used by the analysis."""

import numpy as np
import pandas as pd
import xarray as xr

from .native import APHRO, CHIRPS, RAW


def annual(folder, year, variable, spacing):
    path = RAW / folder / f"{year}.nc"
    with xr.open_dataset(path) as ds:
        a = ds[variable]
        a = a.rename({k: v for k, v in [("latitude", "lat"), ("longitude", "lon")] if k in a.dims})
        a = a.transpose("time", "lat", "lon").sortby("lat").sortby("lon")
        a = a.sel(time=str(year), lat=slice(20.02, 26.98), lon=slice(87.02, 93.98))
        dates = pd.date_range(f"{year}-01-01", f"{year}-12-31")
        if not dates.equals(pd.DatetimeIndex(a.time.values).normalize()):
            raise ValueError(f"{path} requires one ordered daily value per Gregorian date")
        for coord, origin in [("lat", 20), ("lon", 87)]:
            expected = origin + (np.arange(round(7 / spacing)) + 0.5) * spacing
            if a.sizes[coord] != len(expected) or not np.allclose(
                a[coord], expected, rtol=0, atol=0.0001
            ):
                raise ValueError(f"Unexpected {coord} centres in {path}")
        return a.assign_coords(time=dates).where(a >= 0).astype("float32").load()


def convert():
    if CHIRPS.exists() or APHRO.exists():
        raise FileExistsError("Move existing chirps.nc and aphrodite.nc before conversion.")
    years = range(1981, 2016)
    rain = np.full((35, 12, 31, 140, 140), np.nan, dtype="float32")
    aph = []
    for i, year in enumerate(years):
        c = annual("chirps", year, "precip", 0.05)
        rain[i, c.time.dt.month.values - 1, c.time.dt.day.values - 1] = c.values
        folder = "V1101" if year <= 2006 else "V1101_EXR1"
        aph.append(annual(folder, year, "precip", 0.25))
    regional = xr.concat(aph, dim="time", join="exact").rename({"lat": "latitude", "lon": "longitude"})
    regional.to_netcdf(APHRO)
    xr.DataArray(
        rain,
        dims=["year", "month", "day", "lat", "lon"],
        coords={
            "year": list(years),
            "month": range(12),
            "day": range(31),
            "lat": c.lat.values,
            "lon": c.lon.values,
        },
        name="pr",
        attrs={"units": "mm/day"},
    ).to_netcdf(CHIRPS)


if __name__ == "__main__":
    convert()
