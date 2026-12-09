#!/bin/bash
# Salt-water-edge fix (9 Dec 2026): rebuild the loss zone against the edge, rerun the sensitivity
# grid (03 for all seeds with channel_km to the edge), then the main stats in runs/v1/stats.
# Needs data/salt_edge and data/nhdplus/salt_<hu4>.parquet from pipeline/01f_salt_edge.py.
cd /home/user/detectingsalinityrs; L=runs/v1/salt_fix; mkdir -p $L/before; : > $L/status
cp runs/v1/stats/*.csv runs/v1/stats/manuscript/*.md $L/before/ 2>/dev/null
mv runs/v1/sensitivity runs/v1/sensitivity_coastline 2>/dev/null
rm -rf runs/v1/exposed_zone/zone
python3 -W ignore pipeline/01e_exposed_zone.py --tiles runs/v1/tiles_all.csv \
  --ccap data/ccap/conus_1996_ccap_landcover_20200311.tif --ccap-later data/ccap/conus_2021_ccap_landcover_20241217.tif \
  --coastline data/coastline_gulf_atlantic.gpkg --salt-edge data/salt_edge --out runs/v1/exposed_zone --workers 4 \
  > runs/v1/exposed_zone/run.out 2>&1; echo "zone $?" >> $L/status
mkdir -p runs/v1/sensitivity; bash docs/run_inputs/sensitivity.sh > $L/sensitivity.out 2>&1; echo "sensitivity $?" >> $L/status
# main results = seed 0 (runs/v1 samples were re-extracted by the grid)
Rscript stats/04_river_controls.R --run runs/v1 > $L/stats.out 2>&1; echo "stats $?" >> $L/status
Rscript stats/05_manuscript_summary.R --run runs/v1 > $L/manuscript.out 2>&1; echo "manuscript $?" >> $L/status
( ulimit -v 6000000; timeout 1800 Rscript stats/07_basin_drivers.R --stats runs/v1/stats --env runs/env_run3/env --wells runs/v1/drivers/well_attributes.csv --out runs/v1/drivers/basin ) > $L/basin.out 2>&1; echo "basin $?" >> $L/status
Rscript stats/06c_wells_calibration_figure.R runs/v1/stats/wells_departures.csv runs/v1/stats/manuscript/wells_calibration.png runs/v1/stats/wells_calibration_within_region.csv > $L/cal.out 2>&1; echo "cal $?" >> $L/status
echo done >> $L/status
