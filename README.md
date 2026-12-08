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
| Mann-Kendall / Sen on 18 yr | four decadal epochs (1986–95, 96–05, 06–15, 16–25) + C-CAP 1996→2021 change labels |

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
  nhd.py          NHDPlus HR river systems + along-channel distance to the coast
  env.py          rainfall, PDSI, cyclones, USGS gages/wells, drainage, topography, trends
wells/00_well_qc_summary.py   QC + exposure metrics for the 2015–18 well network
pipeline/01_build_tiles.py    which tiles contain CFS (or a well)
pipeline/02_phenometrics.py   per-tile Landsat processing (resumable, SLURM-array ready)
pipeline/03_extract.py        wells_phenometrics.csv + cfs_samples.parquet/.csv.gz (+ covariates)
pipeline/05_environment.py    hydrologic/environmental covariates per HUC8, HUC12, tile + trends
stats/04_river_controls.R     river controls, hypothesis tests, gradient GAMs, early warning, well calibration
tests/                        synthetic-data tests, incl. an end-to-end run
```

## Data sources (all public, fetched by API)

| Dataset | Source | How |
|---|---|---|
| C-CAP land cover 1996 baseline, 2021 end point (30 m, CONUS, EPSG:5070, COG) | NOAA OCM C-CAP bulk download (Azure) | `00_download_data.py` → `data/ccap/` (~650 MB each) |
| WBD HUC8, regions 01 02 03 08 12 | USGS National Map (S3) | `00_download_data.py` → `data/wbd_hu8.gpkg` |
| Atlantic + Gulf coastline | Census TIGER 2023 | `00_download_data.py` → `data/coastline_gulf_atlantic.gpkg` |
| Sea-level trends per tide gauge | NOAA CO-OPS API | `00_download_data.py` → `data/noaa_slr_trends.csv` |
| Landsat 5/7/8/9 C2 L2 | Microsoft Planetary Computer STAC | streamed per tile in step 02 |
| NHDPlus HR (flowlines, VAAs, HUC12) per HU4 | USGS National Map (S3) | `00_download_data.py --only nhdplus --tiles runs/v1/tiles.csv` → `data/nhdplus/` |
| nClimGrid monthly precipitation (1/24°, 1895–) | NOAA NCEI open data (S3) | `00_download_data.py --only climate` → `data/env/` (1.8 GB) |
| Climate-division PDSI, PHDI, Z-index, precip + division polygons | NOAA NCEI climdiv | same |
| IBTrACS v04r01 North Atlantic best tracks | NOAA NCEI | same |
| USGS daily discharge, gage height, spec. conductance, salinity, tidal water level, groundwater level; discrete groundwater levels | USGS Water Data OGC API (`api.waterdata.usgs.gov`) | queried per unit in step 5 (cached in `runs/v1/env/usgs_cache/`) |
| 3DEP 1/3″ DEM (lidar bare earth, NAVD88 m) | USGS seamless VRT on S3 | streamed per tile in step 03 (`--dem 3dep`) |

## Running

```bash
pip install -r requirements.txt
```

```bash
python3 pipeline/00_download_data.py --out data
```

```bash
python3 wells/00_well_qc_summary.py data/All_Sites_Salinity_15_Minute.csv data/All_Sites_Water_Level_15_Minute.csv data/Gulf_of_Mexico_Groundwater_Wells.kmz
```

```bash
python3 pipeline/01_build_tiles.py --ccap data/ccap/conus_1996_ccap_landcover_20200311.tif --huc8 data/wbd_hu8.gpkg --coastline data/coastline_gulf_atlantic.gpkg --wells wells/out/wells.geojson --out runs/v1
```

With the defaults (HUC8 regions above, tile centre ≤ 60 km from the coast,
≥ 10 CFS pixels) this gives 6,980 tiles holding 64,499 km² of 1996 palustrine
forested wetland, 12 of them with wells (~1.5 min).

```bash
python3 pipeline/02_phenometrics.py --tiles runs/v1/tiles.csv --ccap data/ccap/conus_1996_ccap_landcover_20200311.tif --ccap-later data/ccap/conus_2021_ccap_landcover_20241217.tif --out runs/v1 --limit 5
```

(drop `--limit` for the full run; split across a cluster with
`--task-index $SLURM_ARRAY_TASK_ID --n-tasks N`; finished tiles are skipped,
failures are logged in `runs/v1/logs/` and retried on the next run)

```bash
python3 pipeline/03_extract.py --run runs/v1 --wells wells/out/wells.geojson --wells-summary wells/out/wells_summary.csv --dem 3dep --shoreline data/coastline_gulf_atlantic.gpkg --huc8 data/wbd_hu8.gpkg
```

```bash
Rscript stats/04_river_controls.R --run runs/v1
```

```bash
Rscript stats/05_manuscript_summary.R --run runs/v1
```

Step 5 (stats) repeats the 2021 analysis for the well regions (Suwannee, Big
Bend, SE Louisiana, Neches), with upstream = the region's control pixels and
downstream = its exposed pixels. Figures and tables follow the manuscript's
style (`runs/v1/stats/manuscript/`): `table3_regions.md` (True/False per
region, Support %, All Correct %, Best Supported %), `table_basins.md` (support
across every control unit), and `fig4_regional_kde.png`,
`fig5_epoch_series.png`, `fig6_pooled.png` and `fig7_region_kde.png`.

Step 4 (R: dplyr, tidyr, mgcv, ggplot2; arrow optional) assigns controls per
river basin instead of hand-picked pairs:

- **control** = persistent swamp (PFO in both 1996 and 2021 C-CAP) at or above
  the basin's upper-quartile elevation (and ≥ 2 m) and at or above its median
  distance to the coast; **exposed** = swamp ≤ 1.5 m NAVD88. The basin is the
  HUC8, or its HUC6 when the HUC8 has < 30 control pixels (all thresholds are
  options).
- Each 2021 hypothesis is tested per basin on the last epoch (H1A/B, H2A,
  H3A–C) or on the change from first to last epoch (H2B, H2C, H3D), with
  rank-biserial effect sizes and thinning to 200 pixels per group to limit
  pseudo-replication → `hypothesis_support_summary.csv` is the basin-scale
  version of Table 3.
- Departures from the control median are modelled along elevation, distance
  to coast and latitude with a basin random effect (`bam`).
- Early warning: do 1986–95 departures predict 1996→2021 swamp loss beyond
  elevation and distance alone? (AUC, cross-validated by basin)
- Wells: Spearman correlation of median salinity with each departure.

Step 5 — environmental covariates and trends (Python):

```bash
python3 pipeline/00_download_data.py --only climate
```

```bash
python3 pipeline/05_environment.py --run runs/v1 --tiles runs/v1/tiles.csv --select-tiles runs/v1/tiles_wells.csv --steps all
```

(drop `--select-tiles` for every HUC8 with study tiles; `--steps` runs a
subset: units rainfall pdsi storms usgs drainage topo trends figures; a USGS
API key, `--usgs-api-key`, raises the request rate limit for the full domain)

| Output (`runs/v1/env/`) | Content |
|---|---|
| `units.gpkg` | HUC8 units, tile counts, CFS area, CFS-weighted reference point |
| `rainfall_monthly/annual.csv` | HUC8-mean nClimGrid precipitation; annual, Apr–Sep, Oct–Mar totals (mm) |
| `pdsi_monthly/annual.csv` | area-weighted climate-division PDSI; annual mean/min, Apr–Sep, Oct–Mar |
| `storm_events.csv`, `storm_annual.csv` | each storm passing within 200 mi of a unit (closest approach, max wind inside 50/100/150/200 mi); annual counts of TS+ (≥34 kt), hurricanes (≥64 kt), majors (≥96 kt) per buffer. Tracks are densified to 10 km. |
| `usgs_inventory/sites/daily/monthly/annual.csv` | daily-value series by site × parameter (mean statistic preferred); sites snapped to NHDPlus (`river_name`, `channel_km`); monthly means need ≥20 days, annual ≥10 months |
| `usgs_gw_field(_annual).csv` | discrete groundwater-level measurements (depth below land surface, NGVD29/NAVD88 levels) |
| `drainage_huc12/huc8/tile.csv` | channel length and drainage density (m/m², also km/km²) for natural flowlines (StreamRiver, ArtificialPath, Connector) vs anthropogenic (CanalDitch, Pipeline, Underground conduit), anthropogenic fraction, longest and mean flow path (NHDPlus PathLength, km) |
| `topo_huc8.csv`, `topo_tile.csv`, `topo/*.tif` | elevation (mean, p10/p50/p90, sd, fraction < 1/2/5 m) and slope (mean, p90) per HUC8 at ~90 m and per tile at 30 m (all pixels and `cfs_` pixels); 2-band tile GeoTIFFs on the analysis grid |
| `trends_temporal.csv` | Mann–Kendall p, Kendall τ and Sen's slope (per year) for every unit × annual variable, USGS site × variable and groundwater site |
| `trends_spatial.csv` | OLS of the Sen's slopes on latitude and longitude of the units/sites, plus the share of units with significant increases/decreases |
| `env_epoch.csv`, `usgs_epoch.csv` | epoch means (1986–95 … 2016–25) for joining to the phenometric epochs |
| `env_static.csv` | one row per HUC8: long-term means, drainage, topography, number of USGS sites by variable |
| `figures/` | annual rainfall/PDSI by unit, storm counts by buffer, USGS annual series |

```bash
python3 -m pytest -q tests
```

A good first real run is the tiles containing wells (`has_well == True` in
`tiles.csv`): results can be checked against the 2021 MODIS findings and the
well salinity.

## Notes from the first run on real inputs

- At 30 m, C-CAP 1996 already maps the saltiest Suwannee wells (T1W1, T1W2)
  as estuarine emergent marsh and T2W1 as palustrine emergent, so a strict
  1996-PFO mask misses open-canopy, already-degraded swamp. Tiles with wells
  are processed for every pixel; consider also keeping scrub-shrub (14) or
  pixels adjacent to PFO.
- 3DEP lidar puts the wells at 0.1–2.5 m NAVD88, versus the 6–25 m from SRTM
  in the 2021 paper (SRTM reads near canopy top in forest).
- The 60 km coastal window includes New England red-maple swamps (ME, MA,
  CT); restrict `--huc8` regions if they are out of scope.

### First real run of steps 3–5 (12 well tiles, 7 HUC8s)

- Steps 3–4: all 12 well tiles sit on the coastal fringe, so only 3 of the 39
  river basins have controls on their own river. Ten fall back to HUC6 and 26
  have no controls, so the basin hypothesis tests are not meaningful until
  upstream tiles are processed (the full `tiles.csv`). At the wells themselves,
  higher median salinity goes with lower 2016–25 EVI (Spearman ρ = −0.55 for
  `p50`, −0.60 for `gs`, −0.42 for `amp`). The two saltiest Suwannee wells
  (T1W1, T1W2) have almost no seasonal amplitude (0.01, against 0.07–0.15 at
  the fresher wells), as the 2021 paper reported.
- Step 5 temporal trends (1980–2026; MK p < 0.05; Sen slope per year):
  - Oct–Mar (dormant-season) rainfall fell 3.5–4.2 mm yr⁻¹ in 4 of 5 Big Bend
    HUC8s (Econfina–Steinhatchee p = 0.06) and in coastal Louisiana. Annual
    totals and PDSI show no significant
    trend.
  - Gage height rose at 16 of 47 USGS gages and fell at 1.
  - Specific conductance rose at 2 of 18 sites and fell at 2; salinity showed
    no trend at any of 11 sites.
  - Groundwater depth: water tables deepened at 7 of 15 Waccasassa wells and
    rose at 12 of 28 Lower Neches wells.
- Drainage density ranges from 0.35 km km⁻² (Lower Suwannee) to 1.9 km km⁻²
  (Lower Neches). Canals and ditches make up 26% of channel length in the
  Lower Suwannee and 33% in East Central Louisiana.

## Well-data QC rules

- salinity ≥ 17.6 ppt removed (logger ceiling; 10% of *Ten Mile Test*)
- salinity ≈ 0 removed (sensor out of water)
- readings while water level sits at a repeated record minimum treated as a dry well
- ±14 days around Hermine (2016), Harvey and Irma (2017) and Michael (2018) excluded
  from the "chronic" metrics; storm peaks reported separately
