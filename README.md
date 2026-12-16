# cordex-bangladesh-precip
"Code for MSc thesis: precipitation bias in CORDEX-CORE regional climate models over Bangladesh and Northeast India"

## Climate figures

These Python scripts draw 26 figures for 1981–2015 using CHIRPS, APHRODITE, RegCM4.7, COSMO-crCLIM and REMO2015. Seasons are March–May (MAM), June–September (JJAS) and October–November (ON).

## Run a figure

Use Python 3.12. From the repository root, install dependencies and put the required files in `data/`. For example, with `data/taylor_stats_land.csv` in place, run

```bash
python -m pip install -r requirements.txt
python -m taylor_diagrams.taylor
```

In Colab, change to the repository directory with `%cd`, then use `%pip install -r requirements.txt` and `%run -m taylor_diagrams.taylor`. Run each command from the repository root so Python can import the [shared map helpers](shared/). Cartopy downloads Natural Earth boundaries on first use. Figures and derived tables go to `figures/`. Rerunning replaces files with the same names.

## Inputs and figures

Most scripts read processed arrays or tables from the original analysis. The repository excludes data and generated figures. Preserve the original column names and NPZ keys.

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
| 20 · Longest active and break spells | [Active break spells](active_break_spells/) · [spells.py](active_break_spells/spells.py) | active_break_spells_by_year_land.csv |
| 21 · Five-day rainfall cycle | [Monsoon onset](monsoon_onset/) · [onset.py](monsoon_onset/onset.py) | Five NetCDF files described below |
| 22 · Onset dates and correlations | [Monsoon onset](monsoon_onset/) · [dates.py](monsoon_onset/dates.py) | onset_dates_Bangladesh_REL.csv |
| 23 · Active and break winds | [Active break spells](active_break_spells/) · [composites.py](active_break_spells/composites.py) | wind_active_break_composites.npz |
| 24–26 · Percentile bias | [Percentile bias](percentile_bias/) · [percentiles.py](percentile_bias/percentiles.py) | percentiles_pr_mmday_alldays.npz |

For the division CSV filenames use CHIRPS, APHRODITE, RegCM4.7, COSMO-crCLIM and REMO2015. Each table has year and month plus one column per historical division.

For the daily cycle put `CHIRPS_0p22.nc`, `APHRODITE_0p22.nc`, `RegCM4.7_0p22.nc`, `COSMO_0p22.nc` and `REMO_0p22.nc` in `data/trend_inputs/`. These are daily rainfall series on the same grid and calendar. The original onset rule requires both the five-day and 30-day means starting on the same day to reach 90% of the dataset’s JJAS mean. The search runs from May 1 through July 31. The script also writes onset offsets in days from May 15 to `figures/onset_dates_Bangladesh_REL.csv`. To plot newly calculated dates, copy that file to `data/` before running `dates.py`.

Seasonal and percentile biases are model minus observation. The original interpolation, smoothing widths and colour limits are retained. The percentile comparison uses all days and CHIRPS block averages at 0.25°. Wind composites show the magnitude of the vector mean. The division and Northeast India scripts retain their separate trend estimators.
