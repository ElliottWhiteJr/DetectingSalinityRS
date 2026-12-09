#!/bin/bash
# Drainage + salinity-evidence fix (9 Dec 2026):
#  - 01f outlet_class (edge / coastal_water / inland) per terminal system (run beforehand)
#  - 03 re-extraction with --nhd-raw: pixels assigned to the NHDPlus HR catchment they drain to
#    (backswamp behind a levee goes to its bayou, not the leveed main stem); drain column
#  - 01g: WQP salinity / specific conductance stations -> data/salinity/river_evidence.csv
#  - stats grid with the inland-drainage drop and the salinity-evidence requirement, plus
#    evidence sensitivities (not_fresh, none)
cd /home/user/detectingsalinityrs; L=runs/v1/sensitivity; F=runs/v1/drainage; mkdir -p $F
: > $F/status
[ -n "$STATS_ONLY" ] || [ -d $L ] && [ ! -d runs/v1/sensitivity_predrain ] && cp -r $L runs/v1/sensitivity_predrain
if [ ! -d $F/before ]; then mkdir -p $F/before; cp runs/v1/stats/*.csv runs/v1/stats/qc_04.json $F/before/ 2>/dev/null; fi
extract () {
  local s=$1; local R=runs/v1; [ $s -gt 0 ] && R=runs/v1_s$s
  python3 -W ignore pipeline/03_extract.py --run $R --seed $s --wells wells/out/wells.geojson \
    --wells-summary wells/out/wells_summary.csv --dem 3dep --shoreline data/coastline_gulf_atlantic.gpkg \
    --huc8 data/wbd_hu8.gpkg --nhd data/nhdplus --nhd-raw data/raw --salt-edge data/salt_edge \
    --tiles $R/tiles.csv $R/tiles_run2.csv $R/tiles_lt.csv > $F/extract_s$s.out 2>&1
  echo "extract s$s $?" >> $F/status
  python3 -W ignore pipeline/03b_tag_exposed_zone.py --run $R --zone runs/v1/exposed_zone > $F/tag_s$s.out 2>&1
  echo "tag s$s $?" >> $F/status
}
if [ -z "$STATS_ONLY" ]; then
extract 0            # builds the catchment caches (data/nhdplus/catchment_<hu4>.parquet)
extract 1 & extract 2 & wait
python3 -W ignore pipeline/01g_salinity_evidence.py --samples runs/v1/cfs_samples.parquet \
  runs/v1_s1/cfs_samples.parquet runs/v1_s2/cfs_samples.parquet --nhd data/nhdplus --out data/salinity \
  > $F/01g.out 2>&1; echo "01g $?" >> $F/status
fi   # STATS_ONLY=1 reruns the grid and main stats on the existing samples and evidence
grid () {
  local s=$1; local k=$((s + 1)); local R=runs/v1; [ $s -gt 0 ] && R=runs/v1_s$s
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
python3 stats/09_sensitivity_summary.py --dir $L > $L/summary.out 2>&1; echo "summary $?" >> $F/status
Rscript stats/04_river_controls.R --run runs/v1 > $F/stats.out 2>&1; echo "stats $?" >> $F/status
Rscript stats/05_manuscript_summary.R --run runs/v1 > $F/manuscript.out 2>&1; echo "manuscript $?" >> $F/status
( ulimit -v 6000000; timeout 1800 Rscript stats/07_basin_drivers.R --stats runs/v1/stats --env runs/env_run3/env --wells runs/v1/drivers/well_attributes.csv --out runs/v1/drivers/basin ) > $F/basin.out 2>&1; echo "basin $?" >> $F/status
Rscript stats/06c_wells_calibration_figure.R runs/v1/stats/wells_departures.csv runs/v1/stats/manuscript/wells_calibration.png runs/v1/stats/wells_calibration_within_region.csv > $F/cal.out 2>&1; echo "cal $?" >> $F/status
echo done >> $F/status
