#!/bin/bash
# Atlantic + Pacific river frame (no Landsat): NHDPlus HR -> 01f salt tables -> 01c frame
# (all rivers) -> 01g salinity evidence on the frame -> 01d draw previews. Status: runs/ap/status
cd /home/user/detectingsalinityrs; R=runs/ap; F=$R/frame; mkdir -p $F; HU=$(cat $R/hu4.txt)
: > $R/status
while pgrep -f "[0]0_download_data.py" > /dev/null; do sleep 60; done
python3 -W ignore pipeline/00_download_data.py --out data --only nhdplus --nhd-hu4 $HU --keep-zips >> $R/download.out 2>&1
echo "download $?" >> $R/status
python3 -W ignore pipeline/01f_salt_edge.py --ccap data/ccap/conus_1996_ccap_landcover_20200311.tif \
  --huc8 data/wbd_hu8.gpkg --coastline data/coastline_conus.gpkg --raw data/raw --nhd data/nhdplus \
  --out data/salt_edge --skip-edge --hu4 $HU > $R/01f.out 2>&1; echo "01f $?" >> $R/status
c01 () {
  local h=$1; local T=runs/v1/tiles_all.csv; case $h in 17*|18*) T=runs/pacific/tiles.csv;; esac
  python3 -W ignore pipeline/01c_coastal_rivers.py --hu4 $h --tiles $T \
    --ccap data/ccap/conus_1996_ccap_landcover_20200311.tif --nhd data/nhdplus --huc8 data/wbd_hu8.gpkg \
    --max-rivers 100000 --out $F/exposed_$h.csv > $F/01c_$h.out 2>&1; echo "01c $h $?" >> $R/status
}
for h in $HU; do
  while [ $(jobs -r | wc -l) -ge 4 ]; do sleep 5; done
  c01 $h &
done
wait
python3 -W ignore pipeline/01g_salinity_evidence.py --samples $F/exposed_*_targets.csv --nhd data/nhdplus \
  --out data/salinity_frame --sources data/salinity/sources > $R/01g.out 2>&1; echo "01g $?" >> $R/status
for e in all substantiated; do
  python3 pipeline/01d_sample_rivers.py --targets $F/exposed_*_targets.csv --tiles $F/exposed_????.csv \
    --evidence data/salinity_frame/river_evidence.csv --coast data/coastal_watersheds_hu4.csv \
    --eligible $e --out $R/draw_$e > $R/01d_$e.out 2>&1; echo "01d $e $?" >> $R/status
done
echo done >> $R/status
