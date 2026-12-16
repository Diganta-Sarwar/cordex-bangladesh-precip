# Preparing the thesis inputs

Run the modules from the repository root in the environment described in the [setup guide](../README.md). Use a fresh working directory for a rebuild. Calculations write to `data/` and can replace existing outputs. Keep original downloads separately. The [input reference](../INPUTS.md) lists the resulting CSV headers and NPZ keys.

## 1. Prepare local NetCDF files

Obtain the data from the [providers](../README.md#data-sources-and-availability). The code starts with local files. It does not authenticate to archives, merge split CORDEX downloads or convert GRIB. Use daily data spanning 1981–2015, including leap days. Check the dates, units, missing values and grid orientation before processing.

| Path under `data/raw/` | Contents |
|---|---|
| `regcm.nc` | ICTP-RegCM4-7 v0, precipitation on time, y, x |
| `cosmo.nc` | CLMcom-ETH-COSMO-crCLIM-v1-1 v1, precipitation on time, rlat, rlon |
| `remo.nc` | GERICS-REMO2015 v1, precipitation on time, rlat, rlon |
| `chirps.nc` | Regional CHIRPS daily totals in mm, variable `pr` on year, month, day, lat, lon |
| `aphrodite.nc` | Regional APHRODITE daily totals in mm, variable `precip` on time, latitude, longitude |
| `humidity/*.zip` | Daily `huss` NetCDF files for all three models |
| `wind/*.zip` | Daily `uas`, `vas` and `sfcWind` NetCDF files for RegCM and COSMO |
| `etopo1.nc` | NOAA ETOPO1 relief in metres, including at least 19.82–27.18°N and 86.82–94.18°E |

Each precipitation model file must contain `pr` in kg m⁻² s⁻¹ and 2D geographic `lat` and `lon` arrays. Keep the native grids and at least a one-degree margin around the region. Wind and humidity archives should retain the original CORDEX variable and model names in their filenames. Supply a single evaluation run per model without overlapping chunks.

### Converting observations

Skip this step if the two regional observation files already exist. Otherwise, place one decompressed NetCDF per calendar year in these folders, naming each file by year, for example `1981.nc`.

- `data/raw/chirps/` for 1981–2015
- `data/raw/V1101/` for 1981–2006
- `data/raw/V1101_EXR1/` for 2007–2015

Run `python -m preprocessing.observations`. This reconstructed converter expects `precip` in mm/day with time and one-dimensional latitude and longitude coordinates. It accepts either lat/lon or latitude/longitude. Separate multiyear files by calendar year first. It crops to 20.02–26.98°N and 87.02–93.98°E. The expected sizes are 140 × 140 and 28 × 28. CHIRPS uses zero-based months and days, with invalid calendar slots filled by NaN. The conversion holds roughly 1 GB of CHIRPS values in memory plus working arrays.

## 2. Generate intermediate files

Run only the rows needed for a particular analysis. Each command begins with `python -m`.

| Module | Prerequisite | Produces |
|---|---|---|
| `preprocessing.seasonal` | Five precipitation files | Native seasonal means for climatology and seasonal bias |
| `preprocessing.percentiles` | Five precipitation files | All-day 95th and 99th percentiles |
| `preprocessing.intensity` | Five precipitation files | Daily rainfall histograms |
| `preprocessing.divisions` | Five precipitation files and [geoBoundaries gbOpen](https://www.geoboundaries.org/) Bangladesh ADM1 | Daily means for six historical divisions |
| `preprocessing.grid` | Five precipitation files | Five daily NetCDFs in `data/trend_inputs/` |
| `preprocessing.monthly` | Common grid | Monthly land climatology |
| `preprocessing.taylor` | Common grid | Spatial Taylor statistics |
| `preprocessing.northeast` | Common grid | Northeast India seasonal and annual series |
| `preprocessing.spells` | Common grid | Annual active and break spell statistics |
| `monsoon_onset.onset` | Common grid | Daily cycle and onset offsets in `figures/` |
| `preprocessing.wind` | Wind archives | Seasonal wind speed and components |
| `preprocessing.composites` | Common grid and wind archives | Active and break wind composites |
| `preprocessing.humidity` | Humidity archives | Seasonal specific humidity in g/kg |
| `preprocessing.terrain` | ETOPO1 | Regional elevation grid |

Copy `figures/onset_dates_Bangladesh_REL.csv` into `data/` for `python -m monsoon_onset.dates`. For the other plots, follow the [figure index](../README.md#figure-index).

The common grid is 32 × 32 with 0.22° spacing. CHIRPS uses spatial bins, APHRODITE uses linear interpolation with extrapolation at the edges, and model fields use triangulation. The percentile and intensity calculations instead aggregate CHIRPS over 5 × 5 cells before calculating statistics, requiring at least five valid cells per block.

## Verification limits

These modules adapt the original Colab calculations. The figure scripts can also read existing processed files directly. Synthetic tests checked the processing steps and output formats. Numerical agreement with the full original downloads has not been established. The CHIRPS release, the exact boundary file revisions and any differences between source archives may affect results.
