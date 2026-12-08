# DetectingSalinityRS

Scaling White & Kaplan (2021), *Identifying the effects of chronic saltwater
intrusion in coastal floodplain swamps using remote sensing* (RSE 258:112385),
from 4 paired sites on the northern Gulf to all coastal floodplain swamps (CFS)
of the Gulf and Atlantic coastal plain.

## Approach

| 2021 paper | Basin-scale version |
|---|---|
| 4 hand-picked upstream/downstream pairs | every CFS pixel (C-CAP 1996 forested wetland ∩ NWI, ≤ ~10 m elevation); upstream control reach assigned per river |
| MODIS MOD09GA, 500 m, 2000–2018 | Landsat 5/7/8/9 C2 L2, 30 m, 1984–present (OLI harmonised to ETM+) |
| fixed Apr–Jun / Dec–Feb seasons | per-pixel harmonic fit, so seasonal metrics are latitude-invariant |
| binary SWI-impacted vs control | continuous exposure gradient (elevation, distance to coast, tidal range, SLR, discharge) calibrated with well salinity |
| Mann-Kendall / Sen on 18 yr | decadal epochs + CCDC break detection to separate storms/drought from chronic decline |

Hypothesis → metric: H1A median (`EVI_p50`), H1B distribution (`p10–p90`, `iqr`),
H2A trend (`slope`), H3A growing season (`gs` = harmonic peak), H3B dormant
season (`ds` = trough), H3C ratio (`gs_ds`), H3D change in `gs_ds` across
epochs; plus `amp` and `peak_doy` (phenological timing).

## Layout

- `wells/00_well_qc_summary.py` – QC + exposure metrics for the 2015–2018
  Gulf groundwater-well network (salinity, water level); writes
  `wells/out/wells_summary.csv` and `wells.geojson` for upload to GEE.
- `gee/01_phenometrics.py` – Earth Engine: per-pixel phenometrics by decade,
  covariates, exports (wall-to-wall asset, HUC8 sample table, values at wells).

## Running

```bash
pip install earthengine-api pandas
python3 wells/00_well_qc_summary.py data/All_Sites_Salinity_15_Minute.csv \
    data/All_Sites_Water_Level_15_Minute.csv data/Gulf_of_Mexico_Groundwater_Wells.kmz
```

Then fill the `TODO` asset IDs in `gee/01_phenometrics.py` (CFS mask, C-CAP
change labels, shoreline, wells) and run it with an authenticated GEE project.

## Well-data QC rules

- salinity ≥ 17.6 ppt removed (logger ceiling; 10% of *Ten Mile Test*)
- salinity ≈ 0 removed (sensor out of water)
- readings while water level sits at a repeated record minimum treated as a dry well
- ±14 days around Hermine (2016), Harvey and Irma (2017) and Michael (2018) excluded
  from the "chronic" metrics; storm peaks reported separately
