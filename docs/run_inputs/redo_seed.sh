#!/bin/bash
# Rerun extract and all stats after the per-tile sampling seed fix (125 tiles, channel + zone modes)
cd /home/user/detectingsalinityrs; L=runs/v1/redo_seed; mkdir -p $L/before
cp runs/v1/stats/*.csv runs/v1/stats/manuscript/*.md runs/v1/stats/manuscript/*.csv $L/before/ 2>/dev/null
mkdir -p $L/before/zone; cp runs/v1/stats_zone/*.csv $L/before/zone/
: > $L/status
python3 -W ignore pipeline/03_extract.py --run runs/v1 --wells wells/out/wells.geojson \
  --wells-summary wells/out/wells_summary.csv --dem 3dep --shoreline data/coastline_gulf_atlantic.gpkg \
  --huc8 data/wbd_hu8.gpkg --nhd data/nhdplus \
  --tiles runs/v1/tiles.csv runs/v1/tiles_run2.csv runs/v1/tiles_lt.csv > $L/extract.out 2>&1; echo "extract $?" >> $L/status
python3 -W ignore pipeline/03b_tag_exposed_zone.py --run runs/v1 --zone runs/v1/exposed_zone > $L/tag.out 2>&1; echo "tag $?" >> $L/status
Rscript stats/04_river_controls.R --run runs/v1 > $L/stats.out 2>&1; echo "stats $?" >> $L/status
Rscript stats/05_manuscript_summary.R --run runs/v1 > $L/manuscript.out 2>&1; echo "manuscript $?" >> $L/status
( ulimit -v 6000000; timeout 1800 Rscript stats/07_basin_drivers.R --stats runs/v1/stats --env runs/env_run3/env --wells runs/v1/drivers/well_attributes.csv --out runs/v1/drivers/basin ) > $L/basin.out 2>&1; echo "basin $?" >> $L/status
Rscript stats/06c_wells_calibration_figure.R runs/v1/stats/wells_departures.csv runs/v1/stats/manuscript/wells_calibration.png runs/v1/stats/wells_calibration_within_region.csv > $L/cal.out 2>&1; echo "cal $?" >> $L/status
( ulimit -v 7000000; Rscript stats/04_river_controls.R --run runs/v1 --out runs/v1/stats_zone --control-by zone ) > $L/zone.out 2>&1; echo "stats_zone $?" >> $L/status
echo done >> $L/status
