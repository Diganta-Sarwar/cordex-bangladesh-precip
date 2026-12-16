# Processed input files

These names describe the files used for the figures. Place them under `data/`. The tables below list headers and array keys only. Some scripts use a subset of the fields. See the [figure index](README.md) for NetCDF inputs and the mapping to individual scripts.

## CSV tables

### `active_break_spells_by_year_land.csv`

`dataset`, `year`, `n_active_spells`, `n_break_spells`, `active_days`, `break_days`, `longest_active`, `longest_break`

### `daily_division_mean_APHRODITE.csv`

`Dhaka`, `Chittagong`, `Rajshahi`, `Khulna`, `Barishal`, `Sylhet`, `year`, `month`

### `daily_division_mean_CHIRPS.csv`

`Dhaka`, `Chittagong`, `Rajshahi`, `Khulna`, `Barishal`, `Sylhet`, `year`, `month`

### `daily_division_mean_COSMO-crCLIM.csv`

`Dhaka`, `Chittagong`, `Rajshahi`, `Khulna`, `Barishal`, `Sylhet`, `year`, `month`

### `daily_division_mean_REMO2015.csv`

`Dhaka`, `Chittagong`, `Rajshahi`, `Khulna`, `Barishal`, `Sylhet`, `year`, `month`

### `daily_division_mean_RegCM4.7.csv`

`Dhaka`, `Chittagong`, `Rajshahi`, `Khulna`, `Barishal`, `Sylhet`, `year`, `month`

### `monthly_climatology_land.csv`

`month`, `CHIRPS`, `APHRODITE`, `RegCM4.7`, `COSMO`, `REMO`

### `onset_dates_Bangladesh_REL.csv`

`year`, `CHIRPS`, `APHRODITE`, `RegCM4.7`, `COSMO`, `REMO`

### `taylor_stats_land.csv`

`reference`, `dataset`, `season`, `r`, `std_ratio`, `crmsd_norm`, `land_mean`, `ref_land_mean`, `bias_pct`

### `trend_timeseries_NE_India.csv`

`year`, `CHIRPS__MAM`, `APHRODITE__MAM`, `RegCM4.7__MAM`, `COSMO__MAM`, `REMO__MAM`, `CHIRPS__JJAS`, `APHRODITE__JJAS`, `RegCM4.7__JJAS`, `COSMO__JJAS`, `REMO__JJAS`, `CHIRPS__ON`, `APHRODITE__ON`, `RegCM4.7__ON`, `COSMO__ON`, `REMO__ON`, `CHIRPS__Annual`, `APHRODITE__Annual`, `RegCM4.7__Annual`, `COSMO__Annual`, `REMO__Annual`

## NumPy archives

Keys are case-sensitive. For grouped arrays, join the prefix and field with two underscores, as in `CHIRPS__lat`. A dash means the field is the complete key.

### `huss_seasonal_means_gkg.npz`

| Prefix | Fields |
|---|---|
| `COSMO-crCLIM` | `lat`, `lon`, `MAM`, `days_MAM`, `JJAS`, `days_JJAS`, `ON`, `days_ON` |
| `RegCM4.7` | `lat`, `lon`, `MAM`, `days_MAM`, `JJAS`, `days_JJAS`, `ON`, `days_ON` |
| `REMO2015` | `lat`, `lon`, `MAM`, `days_MAM`, `JJAS`, `days_JJAS`, `ON`, `days_ON` |

### `intensity_pdf_hist.npz`

| Prefix | Fields |
|---|---|
| `—` | `BIN` |
| `CHIRPS 0.25deg` | `standard`, `standard_cells`, `interior`, `interior_cells` |
| `APHRODITE` | `standard`, `standard_cells`, `interior`, `interior_cells` |
| `RegCM4.7` | `standard`, `standard_cells`, `interior`, `interior_cells` |
| `COSMO-crCLIM` | `standard`, `standard_cells`, `interior`, `interior_cells` |
| `REMO2015` | `standard`, `standard_cells`, `interior`, `interior_cells` |

### `percentiles_pr_mmday_alldays.npz`

| Prefix | Fields |
|---|---|
| `CHIRPS 0.25deg` | `lat`, `lon`, `p95`, `p99` |
| `APHRODITE` | `lat`, `lon`, `p95`, `p99` |
| `RegCM4.7` | `lat`, `lon`, `p95`, `p99` |
| `COSMO-crCLIM` | `lat`, `lon`, `p95`, `p99` |
| `REMO2015` | `lat`, `lon`, `p95`, `p99` |

### `seasonal_mean_pr_mmday.npz`

| Prefix | Fields |
|---|---|
| `CHIRPS` | `lat`, `lon`, `Pre-Monsoon`, `Monsoon`, `Post-Monsoon` |
| `APHRODITE` | `lat`, `lon`, `Pre-Monsoon`, `Monsoon`, `Post-Monsoon` |
| `RegCM4.7` | `lat`, `lon`, `Pre-Monsoon`, `Monsoon`, `Post-Monsoon` |
| `COSMO-crCLIM` | `lat`, `lon`, `Pre-Monsoon`, `Monsoon`, `Post-Monsoon` |
| `REMO2015` | `lat`, `lon`, `Pre-Monsoon`, `Monsoon`, `Post-Monsoon` |

### `topography_box.npz`

| Prefix | Fields |
|---|---|
| `—` | `lat`, `lon`, `z` |

### `wind_active_break_composites.npz`

| Prefix | Fields |
|---|---|
| `RegCM4.7` | `lat`, `lon`, `u_active`, `v_active`, `n_active`, `u_brk`, `v_brk`, `n_brk`, `u_jjas`, `v_jjas`, `n_jjas` |
| `COSMO` | `lat`, `lon`, `u_active`, `v_active`, `n_active`, `u_brk`, `v_brk`, `n_brk`, `u_jjas`, `v_jjas`, `n_jjas` |

### `wind_seasonal_means.npz`

| Prefix | Fields |
|---|---|
| `RegCM4.7` | `MAM_u`, `days_MAM_u`, `JJAS_u`, `days_JJAS_u`, `ON_u`, `days_ON_u`, `MAM_v`, `days_MAM_v`, `JJAS_v`, `days_JJAS_v`, `ON_v`, `days_ON_v`, `MAM_speed`, `days_MAM_speed`, `JJAS_speed`, `days_JJAS_speed`, `ON_speed`, `days_ON_speed`, `lat`, `lon` |
| `COSMO-crCLIM` | `MAM_u`, `days_MAM_u`, `JJAS_u`, `days_JJAS_u`, `ON_u`, `days_ON_u`, `MAM_v`, `days_MAM_v`, `JJAS_v`, `days_JJAS_v`, `ON_v`, `days_ON_v`, `MAM_speed`, `days_MAM_speed`, `JJAS_speed`, `days_JJAS_speed`, `ON_speed`, `days_ON_speed`, `lat`, `lon` |
