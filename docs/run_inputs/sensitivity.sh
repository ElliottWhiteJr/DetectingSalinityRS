#!/bin/bash
# Sensitivity grid: pixel-sample seeds 0-2 x exposure definitions
#   channel_10km                      distance rule (exposed <= 10 km, control >= 25 km)
#   zone_{all,natural,anthropogenic}_{1,5,10}km
#                                     exposed within 1/5/10 km of coastal swamp loss of that type;
#                                     controls > max(2 km, buffer) from loss of any type
# Seed s: step 03 --seed s, steps 04/05 --seed s+1.
# Seeds 1-2 run in runs/v1_s<s>, which symlink the Landsat tiles of runs/v1.
cd /home/user/detectingsalinityrs; L=runs/v1/sensitivity; mkdir -p $L
until grep -q "within  10000 m" runs/v1/exposed_zone/run.out 2>/dev/null; do sleep 60; done
: > $L/status
for s in 0 1 2; do
  if [ $s -eq 0 ]; then R=runs/v1; else
    R=runs/v1_s$s; mkdir -p $R
    for f in tiles tiles.csv tiles_run2.csv tiles_lt.csv exposed_zone; do ln -sfn ../v1/$f $R/$f; done
  fi
  # channel_km is measured to the salt-water edge (NHDPlus salt tables from 01f_salt_edge.py)
  python3 -W ignore pipeline/03_extract.py --run $R --seed $s --wells wells/out/wells.geojson \
    --wells-summary wells/out/wells_summary.csv --dem 3dep --shoreline data/coastline_gulf_atlantic.gpkg \
    --huc8 data/wbd_hu8.gpkg --nhd data/nhdplus --salt-edge data/salt_edge \
    --tiles $R/tiles.csv $R/tiles_run2.csv $R/tiles_lt.csv > $L/extract_s$s.out 2>&1
  echo "extract s$s $?" >> $L/status
  python3 -W ignore pipeline/03b_tag_exposed_zone.py --run $R --zone runs/v1/exposed_zone > $L/tag_s$s.out 2>&1
  echo "tag s$s $?" >> $L/status
  k=$((s + 1))
  run_cfg () {  # name, then step 04 options
    local name=$1; shift; local O=$L/s$s/$name; mkdir -p $O
    ( ulimit -v 7000000; Rscript stats/04_river_controls.R --run $R --out $O --seed $k "$@" ) > $O/04.out 2>&1
    local r4=$?
    Rscript stats/05_manuscript_summary.R --run $R --stats $O --seed $k > $O/05.out 2>&1; local r5=$?
    Rscript stats/06c_wells_calibration_figure.R $O/wells_departures.csv $O/wells_calibration.png \
      $O/wells_calibration_within_region.csv > $O/06c.out 2>&1; local r6=$?
    echo "s$s $name 04:$r4 05:$r5 06c:$r6" >> $L/status
  }
  run_cfg channel_10km --control-by channel
  for t in all natural anthropogenic; do
    for b in 1 5 10; do run_cfg zone_${t}_${b}km --control-by zone --zone-loss $t --zone-buffer-m ${b}000; done
  done
done
python3 stats/09_sensitivity_summary.py --dir $L > $L/summary.out 2>&1; echo "summary $?" >> $L/status
echo done >> $L/status
