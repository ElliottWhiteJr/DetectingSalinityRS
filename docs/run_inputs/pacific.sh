#!/bin/bash
# Pacific CONUS coast: watersheds, candidate tiles, salt-water edge and loss zone, then the
# coast-wide watershed frame and map. No Landsat. Needs the WBD 17/18 append and
# data/coastline_conus.gpkg from 00_download_data.py --only wbd coastline --wbd-append.
cd /home/user/detectingsalinityrs; L=runs/pacific; mkdir -p $L; : > $L/status
C96=data/ccap/conus_1996_ccap_landcover_20200311.tif; C21=data/ccap/conus_2021_ccap_landcover_20241217.tif
until grep -q "coastline_conus.gpkg" $L/download.out 2>/dev/null; do sleep 30; done
python3 -W ignore pipeline/01_build_tiles.py --ccap $C96 --huc8 data/wbd_hu8.gpkg \
  --coastline data/coastline_conus.gpkg --coasts Pacific --out $L > $L/tiles.out 2>&1; echo "tiles $?" >> $L/status
python3 -W ignore pipeline/01f_salt_edge.py --ccap $C96 --huc8 data/wbd_hu8.gpkg \
  --coastline data/coastline_conus.gpkg --out data/salt_edge --append > $L/salt_edge.out 2>&1; echo "salt_edge $?" >> $L/status
python3 -W ignore pipeline/01e_exposed_zone.py --tiles $L/tiles.csv --ccap $C96 --ccap-later $C21 \
  --coastline data/coastline_conus.gpkg --salt-edge data/salt_edge --out $L/exposed_zone --workers 4 \
  > $L/zone.out 2>&1; echo "zone $?" >> $L/status
python3 -W ignore pipeline/01a_coastal_watersheds.py --huc8 data/wbd_hu8.gpkg --coastline data/coastline_conus.gpkg \
  --salt-edge data/salt_edge --tiles runs/v1/tiles_all.csv $L/tiles.csv \
  --pilot-tiles runs/v1/tiles.csv runs/v1/tiles_run2.csv runs/v1/tiles_lt.csv \
  --nhd data/nhdplus --out data/coastal_watersheds > $L/watersheds.out 2>&1; echo "watersheds $?" >> $L/status
python3 -W ignore pipeline/figure_watersheds.py --ws data/coastal_watersheds.gpkg \
  --out docs/figures/coastal_watersheds.png > $L/map.out 2>&1; echo "map $?" >> $L/status
echo done >> $L/status
