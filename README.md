# CORDEX-CORE precipitation over Bangladesh and Northeast India

**Diganta Sarwar · MSc thesis code · 1981–2015**

This repository contains the plotting and analysis scripts for 26 figures comparing regional climate simulations with CHIRPS and APHRODITE observations. The study covers pre-monsoon (March–May), monsoon (June–September) and post-monsoon (October–November) conditions.

## Quick start

Use Python 3.12 in a virtual environment. From the repository root, run the study-area example to check the installation. Cartopy downloads [Natural Earth](https://www.naturalearthdata.com/) boundaries on first use. This example requires no climate inputs.

```bash
python -m pip install -r requirements.txt
python -m study_area.regions
```

Look for `figures/study_area_divisions_NEIndia.png` and its PDF counterpart. Run each analysis as a module from the repository root so that Python can import the [shared map helpers](shared/). Rerunning a script replaces its previous outputs.

## Data sources and availability

The study uses daily CORDEX-CORE evaluation simulations from the Earth System Grid Federation (ESGF) archive, accessed through the [Copernicus Climate Data Store](https://cds.climate.copernicus.eu/datasets/projections-cordex-domains-single-levels). The three runs use ERA-Interim forcing, ensemble member `r1i1p1` and the South Asia domain `WAS-22` at approximately 0.22°.

| Dataset | Product used | Access |
|---|---|---|
| RegCM4.7 | ICTP-RegCM4-7 v0 | Copernicus CDS |
| COSMO-crCLIM | CLMcom-ETH-COSMO-crCLIM-v1-1 v1 | Copernicus CDS |
| REMO2015 | GERICS-REMO2015 v1 | Copernicus CDS |
| CHIRPS | Daily precipitation, 0.05° | [UC Santa Barbara Climate Hazards Center](https://www.chc.ucsb.edu/data/chirps) |
| APHRODITE | Monsoon Asia, 0.25°, V1101 for 1981–2006 and V1101_EXR1 for 2007–2015 | Request access from the APHRODITE team · [Dataset paper](https://doi.org/10.1175/BAMS-D-11-00122.1) |

The CHIRPS link identifies the provider. The saved regional file did not establish the exact release or download portal. The APHRODITE team granted access directly for this study. Researchers should request their own access from the project and follow the applicable terms.

The elevation map uses [NOAA ETOPO1](https://www.ncei.noaa.gov/products/etopo-global-relief-model/etopo1). Maps use Natural Earth boundaries. Division rainfall calculations use [geoBoundaries](https://www.geoboundaries.org/) gbOpen administrative boundaries.

The CSV and NPZ files contain derived statistics or regional arrays. The daily NetCDF inputs for common-grid analyses were also prepared from the source datasets. The repository distributes code only. See the [preprocessing guide](preprocessing/) for the processing order and limitations, and the [input reference](INPUTS.md) for file layouts. Reproducing the climate figures requires separately obtained data.

For example, place `taylor_stats_land.csv` in `data/` and run `python -m taylor_diagrams.taylor`. Each analysis folder lists its own commands. The figure numbers below follow the order of this code collection.

## Figure index

| Figure | Analysis and script | Required files under `data/` |
|---|---|---|
| 1 · Elevation | [Study area](study_area/) · [terrain.py](study_area/terrain.py) | topography_box.npz |
| 2 · Study area | [Study area](study_area/) · [regions.py](study_area/regions.py) | Natural Earth only |
| 3 · Seasonal wind | [Seasonal wind](seasonal_wind/) · [wind.py](seasonal_wind/wind.py) | wind_seasonal_means.npz |
| 4–5 · Taylor diagrams | [Taylor diagrams](taylor_diagrams/) · [taylor.py](taylor_diagrams/taylor.py) | taylor_stats_land.csv |
| 6 · Specific humidity | [Specific humidity](specific_humidity/) · [humidity.py](specific_humidity/humidity.py) | huss_seasonal_means_gkg.npz |
| 7 · Seasonal rainfall | [Mean precipitation climatology](mean_precipitation_climatology/) · [rainfall.py](mean_precipitation_climatology/rainfall.py) | seasonal_mean_pr_mmday.npz |
| 8 · Monthly rainfall | [Mean precipitation climatology](mean_precipitation_climatology/) · [cycle.py](mean_precipitation_climatology/cycle.py) | monthly_climatology_land.csv |
| 9 · Daily rainfall distribution | [Precipitation distribution](precipitation_distribution/) · [density.py](precipitation_distribution/density.py) | intensity_pdf_hist.npz |
| 10–13, 15–16 · Bangladesh divisions | [Precipitation trends](precipitation_trends/) · [divisions.py](precipitation_trends/divisions.py) | daily_division_mean_{dataset}.csv for all five datasets |
| 14 · Northeast India | [Precipitation trends](precipitation_trends/) · [northeast.py](precipitation_trends/northeast.py) | trend_timeseries_NE_India.csv |
| 17–19 · Seasonal bias | [Seasonal precipitation bias](seasonal_precipitation_bias/) · [bias.py](seasonal_precipitation_bias/bias.py) | seasonal_mean_pr_mmday.npz |
| 20 · Longest active and break spells | [Active and break spells](active_break_spells/) · [spells.py](active_break_spells/spells.py) | active_break_spells_by_year_land.csv |
| 21 · Five-day rainfall cycle | [Monsoon onset](monsoon_onset/) · [onset.py](monsoon_onset/onset.py) | Five NetCDF files described below |
| 22 · Onset dates and correlations | [Monsoon onset](monsoon_onset/) · [dates.py](monsoon_onset/dates.py) | onset_dates_Bangladesh_REL.csv |
| 23 · Active and break winds | [Active and break spells](active_break_spells/) · [composites.py](active_break_spells/composites.py) | wind_active_break_composites.npz |
| 24–26 · Percentile bias | [Percentile bias](percentile_bias/) · [percentiles.py](percentile_bias/percentiles.py) | percentiles_pr_mmday_alldays.npz |

## Input conventions

For the division CSV filenames use CHIRPS, APHRODITE, RegCM4.7, COSMO-crCLIM and REMO2015. Each table has year and month plus one column per historical division.

For the daily cycle put `CHIRPS_0p22.nc`, `APHRODITE_0p22.nc`, `RegCM4.7_0p22.nc`, `COSMO_0p22.nc` and `REMO_0p22.nc` in `data/trend_inputs/`. These are daily rainfall series on the same grid and calendar. The original onset rule requires both the five-day and 30-day means starting on the same day to reach 90% of the dataset’s JJAS mean. The search runs from May 1 through July 31. The script also writes onset offsets in days from May 15 to `figures/onset_dates_Bangladesh_REL.csv`. To plot newly calculated dates, copy that file to `data/` before running `dates.py`.

## Methods

- Seasonal rainfall maps report cosine-latitude-weighted means over land. The monthly cycle covers the full study domain. The daily onset analysis covers Bangladesh.
- Both bias calculations subtract observations from the model after interpolation to the model grid. Seasonal bias uses a 5 × 5 moving average and percentile bias uses 3 × 3. The 95th and 99th percentiles include dry days. CHIRPS was block-averaged to 0.25° for this comparison.
- The trend plots report Theil–Sen slopes in mm/day per decade and Mann–Kendall p-values. Division trends use `pymannkendall.original_test`. Northeast India uses SciPy’s Theil–Sen estimator and a tie-corrected Mann–Kendall test.
- The active and break wind maps show the magnitude of each vector mean. The bottom row subtracts break-day speed from active-day speed.

## Citing this code

For a fixed version, cite Diganta Sarwar, *CORDEX-CORE precipitation over Bangladesh and Northeast India*, and include the GitHub commit permalink used for the analysis. The [MIT license](LICENSE) covers the code. Climate datasets retain their respective terms.
