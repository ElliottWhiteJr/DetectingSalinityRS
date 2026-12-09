#!/bin/bash
# Exposure land-cover rule (9 Dec 2026): main rule = persistent swamp forest (C-CAP PFO 1996 and
# 2021) for exposed as for controls. Parallel analyses: all 1996 swamp (previous rule) and converted
# swamp only (PFO -> scrub-shrub / marsh / water by 2021). Reruns the grid and the main stats.
cd /home/user/detectingsalinityrs; F=runs/v1/drainage
[ -d $F/allcover_main ] || { mkdir -p $F/allcover_main; cp -r runs/v1/stats/*.csv runs/v1/stats/qc_04.json runs/v1/stats/manuscript $F/allcover_main/; }
STATS_ONLY=1 bash docs/run_inputs/drainage.sh
par () {  # parallel main-sample analyses
  local name=$1; shift; local O=runs/v1/stats_$name; rm -rf $O; mkdir -p $O
  Rscript stats/04_river_controls.R --run runs/v1 --out $O "$@" > $O/04.out 2>&1; local r4=$?
  Rscript stats/05_manuscript_summary.R --run runs/v1 --stats $O > $O/05.out 2>&1; local r5=$?
  Rscript stats/06c_wells_calibration_figure.R $O/wells_departures.csv $O/wells_calibration.png \
    $O/wells_calibration_within_region.csv > $O/06c.out 2>&1
  echo "main_$name 04:$r4 05:$r5" >> $F/status
}
par allcover --exposed-cover all & par converted --exposed-cover converted --qc-strict 0 & wait
python3 stats/10_landcover_compare.py > $F/landcover.out 2>&1; echo "compare $?" >> $F/status
echo alldone >> $F/status
