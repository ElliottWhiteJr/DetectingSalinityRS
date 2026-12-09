#!/bin/bash
# Landsat for the Louisiana/Texas river-pair tiles (01c exposed + 01b upstream controls)
cd /home/user/detectingsalinityrs
for k in 0 1 2 3; do
  python3 -W ignore pipeline/02_phenometrics.py --tiles runs/v1/tiles_lt.csv \
    --ccap data/ccap/conus_1996_ccap_landcover_20200311.tif \
    --ccap-later data/ccap/conus_2021_ccap_landcover_20241217.tif \
    --out runs/v1 --task-index $k --n-tasks 4 --workers 8 > runs/v1/lt/task$k.out 2>&1 &
done
wait
echo LANDSAT_DONE > runs/v1/lt/landsat_done
