#!/bin/bash
# Pilot rerun with the surface-water screen in step 02 (10 Dec 2026): the 125 pilot tiles into
# runs/v1w (runs/v1 = unscreened, kept for comparison), then extraction (3 seeds), the stats
# grid and main stats, and stats/11_water_compare.py. Resumable: step 02 skips finished
# epochs, later stages rerun. Status: runs/v1w/status
cd /home/user/detectingsalinityrs; B=runs/v1w; L=$B/sensitivity; F=$B; mkdir -p $B/l02 $L
for f in tiles.csv tiles_run2.csv tiles_lt.csv tiles_study125.csv tiles_wells.csv exposed_zone; do
  [ -e $B/$f ] || ln -s ../v1/$f $B/$f; done
for s in 1 2; do mkdir -p ${B}_s$s; for f in tiles tiles.csv tiles_run2.csv tiles_lt.csv exposed_zone; do
  [ -e ${B}_s$s/$f ] || ln -s ../v1w/$f ${B}_s$s/$f; done; done
: >> $B/status
if ! grep -q "^landsat done" $B/status; then
  for k in 0 1 2 3; do
    python3 -W ignore pipeline/02_phenometrics.py --tiles $B/tiles_study125.csv \
      --ccap data/ccap/conus_1996_ccap_landcover_20200311.tif \
      --ccap-later data/ccap/conus_2021_ccap_landcover_20241217.tif \
      --out $B --task-index $k --n-tasks 4 --workers 8 >> $B/l02/task$k.out 2>&1 &
  done
  wait
  n=$(ls $B/tiles/*/*_2016_2025.tif 2>/dev/null | wc -l); echo "landsat tiles with 2016-2025: $n" >> $B/status
  python3 - <<'P' >> $B/status 2>&1 || exit 1
import pandas as pd, pathlib
t = pd.read_csv("runs/v1w/tiles_study125.csv")
miss = [x for x in t.tile_id for e in ("1986_1995", "1996_2005", "2006_2015", "2016_2025")
        if not pathlib.Path(f"runs/v1w/tiles/{x}/{x}_{e}.tif").exists()
        and pathlib.Path(f"runs/v1/tiles/{x}/{x}_{e}.tif").exists()]
print(f"missing epochs vs runs/v1: {len(miss)}")
raise SystemExit(1 if miss else 0)
P
  echo "landsat done" >> $B/status
fi
extract () {
  local s=$1; local R=$B; [ $s -gt 0 ] && R=${B}_s$s
  python3 -W ignore pipeline/03_extract.py --run $R --seed $s --wells wells/out/wells.geojson \
    --wells-summary wells/out/wells_summary.csv --dem 3dep --shoreline data/coastline_gulf_atlantic.gpkg \
    --huc8 data/wbd_hu8.gpkg --nhd data/nhdplus --nhd-raw data/raw --salt-edge data/salt_edge \
    --tiles $R/tiles.csv $R/tiles_run2.csv $R/tiles_lt.csv > $B/extract_s$s.out 2>&1
  echo "extract s$s $?" >> $B/status
  python3 -W ignore pipeline/03b_tag_exposed_zone.py --run $R --zone runs/v1/exposed_zone > $B/tag_s$s.out 2>&1
  echo "tag s$s $?" >> $B/status
}
extract 0; extract 1 & extract 2 & wait
grid () {
  local s=$1; local k=$((s + 1)); local R=$B; [ $s -gt 0 ] && R=${B}_s$s
  run_cfg () {
    local name=$1; shift; local O=$L/s$s/$name; rm -rf $O; mkdir -p $O
    ( ulimit -v 7000000; Rscript stats/04_river_controls.R --run $R --out $O --seed $k "$@" ) > $O/04.out 2>&1
    local r4=$?
    Rscript stats/05_manuscript_summary.R --run $R --stats $O --seed $k > $O/05.out 2>&1; local r5=$?
    Rscript stats/06c_wells_calibration_figure.R $O/wells_departures.csv $O/wells_calibration.png \
      $O/wells_calibration_within_region.csv > $O/06c.out 2>&1; local r6=$?
    echo "s$s $name 04:$r4 05:$r5 06c:$r6" >> $F/status
  }
  run_cfg channel_10km --control-by channel
  run_cfg channel_10km_ev_notfresh --control-by channel --require-evidence not_fresh
  run_cfg channel_10km_ev_none --control-by channel --require-evidence none
  run_cfg channel_10km_allcover --control-by channel --exposed-cover all
  run_cfg channel_10km_converted --control-by channel --exposed-cover converted --qc-strict 0
  for t in all natural anthropogenic; do
    for b in 1 5 10; do run_cfg zone_${t}_${b}km --control-by zone --zone-loss $t --zone-buffer-m ${b}000; done
  done
}
grid 0 & grid 1 & grid 2 & wait
python3 stats/09_sensitivity_summary.py --dir $L > $L/summary.out 2>&1; echo "summary $?" >> $B/status
Rscript stats/04_river_controls.R --run $B --out $B/stats > $B/stats.out 2>&1; echo "stats $?" >> $B/status
Rscript stats/05_manuscript_summary.R --run $B --stats $B/stats > $B/manuscript.out 2>&1; echo "manuscript $?" >> $B/status
Rscript stats/06c_wells_calibration_figure.R $B/stats/wells_departures.csv $B/stats/manuscript/wells_calibration.png \
  $B/stats/wells_calibration_within_region.csv > $B/cal.out 2>&1; echo "cal $?" >> $B/status
python3 stats/11_water_compare.py > $B/compare.out 2>&1; echo "compare $?" >> $B/status
echo alldone >> $B/status
