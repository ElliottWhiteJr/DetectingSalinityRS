# DetectingSalinityRS

Scaling White & Kaplan (2021), *Identifying the effects of chronic saltwater
intrusion in coastal floodplain swamps using remote sensing* (RSE 258:112385),
from 4 paired sites on the northern Gulf to all coastal floodplain swamps (CFS)
of the Gulf and Atlantic coastal plain. Pure Python (no Google Earth Engine):
Landsat is streamed as Cloud-Optimized GeoTIFFs from the Microsoft Planetary
Computer STAC catalog (free, no account) and processed with NumPy.

## Approach

| 2021 paper | Basin-scale version |
|---|---|
| 4 hand-picked upstream/downstream pairs | every CFS pixel (C-CAP 1996 palustrine forested wetland); controls assigned per river downstream of this pipeline |
| MODIS MOD09GA, 500 m, 2000–2018 | Landsat 5/7/8/9 C2 L2, 30 m, 1986–2025 (OLI harmonised to ETM+, Roy et al. 2016) |
| fixed Apr–Jun / Dec–Feb seasons | per-pixel harmonic fit, so seasonal metrics are latitude-invariant |
| binary SWI-impacted vs control | continuous exposure gradient (elevation, distance to coast, …) calibrated with well salinity |
| Mann-Kendall / Sen on 18 yr | four decadal epochs (1986–95, 96–05, 06–15, 16–25) + C-CAP 1996→2016 change labels |

Hypothesis → metric (one GeoTIFF band each, per epoch):

| Hypothesis | Metric |
|---|---|
| H1A median EVI | `p50` |
| H1B EVI distribution | `p10 p25 p75 p90 iqr` |
| H2A long-term slope | `slope` (EVI yr⁻¹, trend term of the harmonic fit) |
| H3A growing-season EVI | `gs` = fitted seasonal peak (`mean + amp`) |
| H3B dormant-season EVI | `ds` = fitted seasonal trough (`mean − amp`) |
| H3C GS:DS ratio | `gs_ds` |
| H3D GS:DS trend | change in `gs_ds` across epochs |
| timing | `peak_doy`, `amp`; QC: `rmse`, `nobs` |

## Layout

```
swirs/            library
  grid.py         256×256-px (7.68 km) tiles on a 30 m EPSG:5070 grid
  ccap.py         C-CAP reader on the grid, CFS mask, 1996→later change labels
  landsat.py      STAC search, QA masking, OLI harmonisation, EVI
  metrics.py      vectorised per-pixel percentiles + harmonic regression
  tile.py         one tile -> mask GeoTIFF + one metrics GeoTIFF per epoch
wells/00_well_qc_summary.py   QC + exposure metrics for the 2015–18 well network
pipeline/01_build_tiles.py    which tiles contain CFS (or a well)
pipeline/02_phenometrics.py   per-tile Landsat processing (resumable, SLURM-array ready)
pipeline/03_extract.py        wells_phenometrics.csv + cfs_samples.parquet (+ covariates)
tests/                        synthetic-data tests, incl. an end-to-end run
```

## Inputs you download once (into `data/`, not tracked)

- **C-CAP regional land cover**, 1996 and 2016 (NOAA Digital Coast), every
  Gulf/Atlantic region. Class 13 = palustrine forested wetland.
- **DEM** (optional covariate): 3DEP / CoNED topobathy, any CRS.
- **Shoreline** (optional): e.g. NOAA CUSP lines.
- **WBD HUC8** polygons (optional): river-basin grouping / random effects.

## Running

```bash
pip install -r requirements.txt
```

```bash
python3 wells/00_well_qc_summary.py data/All_Sites_Salinity_15_Minute.csv data/All_Sites_Water_Level_15_Minute.csv data/Gulf_of_Mexico_Groundwater_Wells.kmz
```

```bash
python3 pipeline/01_build_tiles.py --ccap data/ccap/*1996*.tif --wells wells/out/wells.geojson --out runs/v1
```

```bash
python3 pipeline/02_phenometrics.py --tiles runs/v1/tiles.csv --ccap data/ccap/*1996*.tif --ccap-later data/ccap/*2016*.tif --out runs/v1 --limit 5
```

(drop `--limit` for the full run; split across a cluster with
`--task-index $SLURM_ARRAY_TASK_ID --n-tasks N`; finished tiles are skipped,
failures are logged in `runs/v1/logs/` and retried on the next run)

```bash
python3 pipeline/03_extract.py --run runs/v1 --wells wells/out/wells.geojson --wells-summary wells/out/wells_summary.csv --dem data/dem/*.tif --shoreline data/shoreline.gpkg --huc8 data/WBD_HU8.gpkg
```

```bash
python3 -m pytest -q tests
```

A good first real run is the handful of tiles containing wells
(`has_well == True` in `tiles.csv`): the results can be checked directly
against the 2021 MODIS findings and the well salinity.

## Well-data QC rules

- salinity ≥ 17.6 ppt removed (logger ceiling; 10% of *Ten Mile Test*)
- salinity ≈ 0 removed (sensor out of water)
- readings while water level sits at a repeated record minimum treated as a dry well
- ±14 days around Hermine (2016), Harvey and Irma (2017) and Michael (2018) excluded
  from the "chronic" metrics; storm peaks reported separately
