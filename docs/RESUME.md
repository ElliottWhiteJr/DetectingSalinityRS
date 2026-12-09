# Resume guide

State when this was written (9 Dec 2026):

- **Landsat processing:** 28 of 70 tiles (12 well + 58 upstream control) were done. The 2016–2025 well-tile epochs had been redone after the SAS-token fix.
- **Waiting on the Landsat run:** steps 03 and 04 (statistics) and the manuscript summary, plus the basin-driver tests (`stats/07_basin_drivers.R`) and the results page and PDF.
- **Already done:** the well-driver analysis (`stats/06_well_drivers.R`) and the environment for the run2 HUC8s (`runs/env_run2`).

`data/`, `runs/` and `wells/out/` are not in git. If the session's container was reclaimed, rebuild them as below. Every step skips work that is already on disk.

## 0. Is anything left?

```bash
ls runs/v1/tiles 2>/dev/null | wc -l
```

```bash
ls runs/v1/up/done runs/v1/up3/done 2>/dev/null
```

If `runs/v1/tiles` holds the 70 run2 tiles and a `done` file exists, skip to step 4.

## 1. Inputs that must be re-uploaded

These come from the `reupload_files.zip` handed over with this guide. Put them in `data/`:

- `All_Sites_Salinity_15_Minute.csv`
- `All_Sites_Water_Level_15_Minute.csv`
- `Gulf_of_Mexico_Groundwater_Wells.kmz`
- the 2021 RSE paper (reference only)

Then QC the well records. This writes `wells/out/` (sensors about 1 m below the surface, water level relative to the soil surface; dry-sensor and 17.6 ppt ceiling readings are masked):

```bash
python3 wells/00_well_qc_summary.py data/All_Sites_Salinity_15_Minute.csv data/All_Sites_Water_Level_15_Minute.csv data/Gulf_of_Mexico_Groundwater_Wells.kmz
```

## 2. Public data (about 15 minutes plus NHDPlus)

C-CAP 1996 and 2021, WBD HUC8s and the coastline:

```bash
python3 pipeline/00_download_data.py --out data --only ccap wbd coastline
```

nClimGrid, climate-division PDSI and IBTrACS:

```bash
python3 pipeline/00_download_data.py --out data --only climate
```

NHDPlus HR for the HU4s the well and upstream tiles touch:

```bash
python3 -W ignore pipeline/00_download_data.py --out data --only nhdplus --nhd-hu4 0311 0312 0809 1201 1202 1204 --keep-zips
```

Census state outlines (study-area map only):

```bash
mkdir -p data/raw/census && curl -sSfL -o data/raw/census/cb_2023_us_state_20m.zip https://www2.census.gov/geo/tiger/GENZ2023/shp/cb_2023_us_state_20m.zip
```

## 3. Tiles and Landsat (Planetary Computer, about 20 min per tile, 4 workers)

`docs/run_inputs/` holds the exact tile lists used: `tiles_wells.csv`, `tiles_upstream.csv` and `tiles_run2.csv` (the 70-tile union). Do not regenerate them; selection depends on NHD versions.

Build the coast grid (`runs/v1/tiles.csv`, used by step 03 sampling and step 5):

```bash
python3 pipeline/01_build_tiles.py --ccap data/ccap/conus_1996_ccap_landcover_20200311.tif --huc8 data/wbd_hu8.gpkg --coastline data/coastline_gulf_atlantic.gpkg --wells wells/out/wells.geojson --out runs/v1
```

Copy in the fixed tile lists:

```bash
cp docs/run_inputs/tiles_*.csv runs/v1/
```

Run Landsat for all 70 tiles, then step 03 extraction and step 04 stats. This is detached and survives the shell. Logs go to `runs/v1/up/task*.out`, and `runs/v1/up/done` appears at the end:

```bash
mkdir -p runs/v1/up && setsid nohup bash docs/run_inputs/run_full.sh > runs/v1/up/launcher.out 2>&1 < /dev/null &
```

Watch progress with:

```bash
grep -h "^\[" runs/v1/up/task*.out | grep -v exists | sort -u | wc -l
```

If a run is killed, start the same command again. Finished epochs are skipped. Partly written tiles keep their finished epochs, and only the missing ones are recomputed.

## 4. After `runs/v1/up/done`

Manuscript-style tables and Figs 4–7 (`runs/v1/stats/manuscript/`):

```bash
Rscript stats/05_manuscript_summary.R --run runs/v1
```

Environment for the 10 HUC8s holding the 70 tiles (if `runs/env_run2` is gone). The USGS step is the slow one:

```bash
python3 -W ignore pipeline/05_environment.py --run runs/env_run2 --tiles runs/v1/tiles.csv --select-tiles runs/v1/tiles_run2.csv --steps all
```

Well environment (7 HUC8s), used by Figure 8:

```bash
python3 -W ignore pipeline/05_environment.py --run runs/v1 --tiles runs/v1/tiles.csv --select-tiles runs/v1/tiles_wells.csv --steps all
```

Basin-scale drivers of hypothesis support. It runs under a memory cap; the earlier OOM came from a bad join, now guarded:

```bash
( ulimit -v 6000000; Rscript stats/07_basin_drivers.R --stats runs/v1/stats --env runs/env_run2/env --wells runs/v1/drivers/well_attributes.csv --out runs/v1/drivers/basin )
```

Well drivers, if `runs/v1/drivers` is gone. The first command builds `well_attributes.csv`, `well_gage_match.csv` and the 2015–18 USGS daily extract. It joins `wells_phenometrics.csv` from step 03, the well departures, HUC12 drainage and the nearest USGS gages. The second command gets daily rain at the wells from nClimGrid-daily:

```bash
python3 -W ignore pipeline/qa/well_driver_inputs.py --run runs/v1 --env runs/v1/env --out runs/v1/drivers
```

```bash
python3 -W ignore pipeline/qa/nclimgrid_daily_points.py --points runs/v1/drivers/well_attributes.csv --out runs/v1/drivers/daily_precip.csv
```

```bash
Rscript stats/06_well_drivers.R
```

```bash
Rscript stats/06b_well_drivers_figure.R
```

Figures:

```bash
python3 pipeline/figure_study_area.py --out runs/v1/stats/manuscript/fig1_study_area.png
```

```bash
Rscript stats/06_env_trends_figure.R --env runs/v1/env --out runs/v1/stats/manuscript/fig8_env_trends.png
```

```bash
python3 pipeline/figure_methods.py --run runs/v1 --out runs/v1/stats/manuscript/fig3_methods.png
```

```bash
Rscript stats/06c_wells_calibration_figure.R runs/v1/stats/wells_departures.csv runs/v1/stats/manuscript/wells_calibration.png
```

## 5. Results page (HTML + PDF)

The sections already written are in `docs/results_page/`, and `ORDER.txt` gives the page order. Lines marked `*` are built from the final stats. The page still needs:

- **Findings summary.**
- **Table 3 analogue and basin table:** from `runs/v1/stats/manuscript/table3_regions.md` and `table_basins.md`.
- **Figs 4–7.**
- **Methods figure:** re-rendered with real panels G and H. `fig3_methods_draft.png` is the schematic version.
- **Final well calibration:** `runs/v1/stats/wells_calibration.csv`.
- **Basin-driver results:** from `runs/v1/drivers/basin/`.

Publish the HTML as an artifact. Print the PDF from the HTML with Playwright.

`docs/results_page/tables/` keeps the summary tables behind the sections that are done: the token-fix comparison, the corrected calibration and the well-driver CCF, storm and cross-site results.

## Known issues and notes

- About 3–9 Landsat band reads per tile still fail with a permanent 403, the same file each time. They are logged as `failed_reads` in `runs/v1/logs/task*.jsonl`. The losses are small; check the logs if a tile looks thin.
- Step 03 samples tiles from `--tiles` (default: `tiles.csv` plus every `tiles_*.csv` in the run). Before 9 Dec 2026 it read `tiles.csv` only, which silently dropped the 21 upstream control tiles outside the coastal grid. Pass the 70-tile lists explicitly: `--tiles runs/v1/tiles.csv runs/v1/tiles_run2.csv`.
- Louisiana/Texas river pairs: `pipeline/01c_coastal_rivers.py` finds rivers with exposed swamp, then `01b_upstream_tiles.py --wells runs/v1/tiles_lt_exposed_targets.csv --no-huc6 --per-group 3` picks their controls. NHDPlus HU4s 0807 0808 1203 are needed as well. The 55-tile list is `docs/run_inputs/tiles_lt.csv`.
- Python packages cannot be installed in this environment without approval. Daymet (zarr) was replaced by nClimGrid-daily for that reason.

## Exposed zone from swamp loss (added 9 Dec 2026)

Loss = C-CAP 1996 class 13 (PFO) that is another class in 2021; patches >= 4 px; patches within
20 km of the coastline form the zone. Whole coast (7,004 tiles) takes about 55 minutes with
3 workers and writes `runs/v1/exposed_zone/` (loss_patches.gpkg, zone/*.tif, zone_tiles.csv):

```
python3 -W ignore pipeline/01e_exposed_zone.py --tiles runs/v1/tiles_all.csv runs/v1/tiles_run2.csv runs/v1/tiles_lt.csv --ccap data/ccap/conus_1996_ccap_landcover_20200311.tif --ccap-later data/ccap/conus_2021_ccap_landcover_20241217.tif --coastline data/coastline_gulf_atlantic.gpkg --out runs/v1/exposed_zone --workers 3
```

After every step 03 run (03 rewrites the sample files), tag the samples and run step 04 in zone mode:

```
python3 -W ignore pipeline/03b_tag_exposed_zone.py --run runs/v1 --zone runs/v1/exposed_zone
Rscript stats/04_river_controls.R --run runs/v1 --out runs/v1/stats_zone --control-by zone
```

`docs/run_inputs/post_zone.sh` does both after the post_lt chain.

## Sensitivity grid (added 9 Dec 2026)

The loss zone now has 5 and 10 km bands and a natural / anthropogenic split (01e takes about
18 minutes with 4 workers). `docs/run_inputs/sensitivity.sh` runs seeds 0-2 (seeds 1-2 in
`runs/v1_s1`, `runs/v1_s2`, which symlink `runs/v1/tiles`) x 10 exposure definitions through
steps 03b, 04, 05 and 06c into `runs/v1/sensitivity/s<seed>/<config>/` (about 30 minutes), then
`stats/09_sensitivity_summary.py` writes `runs/v1/sensitivity/summary.md`.

## Salt-water edge (added 9 Dec 2026)

Channel distance is measured to the salt-water edge (C-CAP 1996 estuarine classes 16-18, 23 plus
the open coastline), not the open coastline. Build the edge and the per-HU4 NHDPlus salt tables
(about 10 minutes; needs the raw NHDPlus zips in data/raw):

```
python3 -W ignore pipeline/01f_salt_edge.py --ccap data/ccap/conus_1996_ccap_landcover_20200311.tif --huc8 data/wbd_hu8.gpkg --coastline data/coastline_gulf_atlantic.gpkg --raw data/raw --nhd data/nhdplus --out data/salt_edge --hu4 0311 0312 0807 0808 0809 1201 1202 1203 1204
```

`swirs.nhd.load_flowlines` merges `salt_<hu4>.parquet` automatically, so 01b, 01c and 03 use the
new distance (`channel_coast_km` keeps the old one). Pass `--salt-edge data/salt_edge` to 01e and
03. Step 04 reads `config/river_overrides.csv` and writes `qc_04.json`; in channel mode it exits
with status 3 if a QC gate fails. `docs/run_inputs/salt_fix.sh` reruns everything after the fix.


## Drainage and salinity-evidence rules (added 9 Dec 2026)

To rebuild after the salt edge (`pipeline/01f_salt_edge.py`, which also writes `outlet_class`):

```bash
bash docs/run_inputs/drainage.sh
```

It re-extracts seeds 0–2 with `--nhd-raw data/raw` (catchment drainage assignment), tags the loss
zone, pulls Water Quality Portal salinity into `data/salinity/` (`pipeline/01g_salinity_evidence.py`,
cached per HUC8; needs www.waterqualitydata.us on the network allowlist), then reruns the stats
grid and main stats. `STATS_ONLY=1 bash docs/run_inputs/drainage.sh` reruns only the stats.
Pre-rule outputs: `runs/v1/sensitivity_predrain`, `runs/v1/drainage/before`.
