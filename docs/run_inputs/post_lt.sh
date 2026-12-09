#!/bin/bash
# After the LA/TX Landsat run and the 21-HUC8 environment step: extract, stats, basin drivers, figures
cd /home/user/detectingsalinityrs; L=runs/v1/post_lt
until [ -e runs/v1/lt/landsat_done ]; do sleep 60; done
while pgrep -f "05_environment.py --run runs/env_run3" >/dev/null; do sleep 60; done
echo "env tail:" > $L/status; tail -n 3 runs/env_run3/env.out >> $L/status
mkdir -p $L/before; cp runs/v1/stats/*.csv $L/before/; cp runs/v1/stats/manuscript/*.md $L/before/
python3 -W ignore pipeline/03_extract.py --run runs/v1 --wells wells/out/wells.geojson \
  --wells-summary wells/out/wells_summary.csv --dem 3dep --shoreline data/coastline_gulf_atlantic.gpkg \
  --huc8 data/wbd_hu8.gpkg --nhd data/nhdplus \
  --tiles runs/v1/tiles.csv runs/v1/tiles_run2.csv runs/v1/tiles_lt.csv > $L/extract.out 2>&1; echo "extract $?" >> $L/status
Rscript stats/04_river_controls.R --run runs/v1 > $L/stats.out 2>&1; echo "stats $?" >> $L/status
Rscript stats/05_manuscript_summary.R --run runs/v1 > $L/manuscript.out 2>&1; echo "manuscript $?" >> $L/status
( ulimit -v 6000000; timeout 1800 Rscript stats/07_basin_drivers.R --stats runs/v1/stats --env runs/env_run3/env --wells runs/v1/drivers/well_attributes.csv --out runs/v1/drivers/basin ) > $L/basin.out 2>&1; echo "basin $?" >> $L/status
Rscript stats/06c_wells_calibration_figure.R runs/v1/stats/wells_departures.csv runs/v1/stats/manuscript/wells_calibration.png runs/v1/stats/wells_calibration_within_region.csv > $L/cal.out 2>&1; echo "cal $?" >> $L/status
echo done >> $L/status
