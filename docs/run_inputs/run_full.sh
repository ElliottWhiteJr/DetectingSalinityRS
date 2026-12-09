#!/bin/bash
# Landsat for the 12 well tiles (redo after the SAS-token fix) + 58 upstream control tiles,
# then step 03 extraction and the step 04 R statistics.
cd /home/user/detectingsalinityrs
for k in 0 1 2 3; do
  python3 -W ignore pipeline/02_phenometrics.py --tiles runs/v1/tiles_run2.csv \
    --ccap data/ccap/conus_1996_ccap_landcover_20200311.tif \
    --ccap-later data/ccap/conus_2021_ccap_landcover_20241217.tif \
    --out runs/v1 --task-index $k --n-tasks 4 --workers 8 > runs/v1/up/task$k.out 2>&1 &
done
wait
echo LANDSAT_DONE > runs/v1/up/landsat_done
python3 -W ignore pipeline/03_extract.py --run runs/v1 --wells wells/out/wells.geojson \
  --wells-summary wells/out/wells_summary.csv --dem 3dep --shoreline data/coastline_gulf_atlantic.gpkg \
  --huc8 data/wbd_hu8.gpkg --nhd data/nhdplus > runs/v1/up/extract.out 2>&1
echo "extract exit $?" >> runs/v1/up/landsat_done
Rscript stats/04_river_controls.R --run runs/v1 > runs/v1/up/stats.out 2>&1
echo "stats exit $?" > runs/v1/up/done
