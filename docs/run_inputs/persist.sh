#!/bin/bash
# Sensitivity: exposed limited to persistent swamp forest (C-CAP PFO in 1996 and 2021), 3 seeds
cd /home/user/detectingsalinityrs; L=runs/v1/sensitivity; F=runs/v1/drainage; name=channel_10km_persist
one () {
  local s=$1; local k=$((s + 1)); local R=runs/v1; [ $s -gt 0 ] && R=runs/v1_s$s
  local O=$L/s$s/$name; rm -rf $O; mkdir -p $O
  ( ulimit -v 7000000; Rscript stats/04_river_controls.R --run $R --out $O --seed $k --control-by channel --exposed-persistent 1 ) > $O/04.out 2>&1; local r4=$?
  Rscript stats/05_manuscript_summary.R --run $R --stats $O --seed $k > $O/05.out 2>&1; local r5=$?
  Rscript stats/06c_wells_calibration_figure.R $O/wells_departures.csv $O/wells_calibration.png \
    $O/wells_calibration_within_region.csv > $O/06c.out 2>&1; local r6=$?
  echo "s$s $name 04:$r4 05:$r5 06c:$r6" >> $F/status_persist
}
: > $F/status_persist
one 0 & one 1 & one 2 & wait
python3 stats/09_sensitivity_summary.py --dir $L > $L/summary.out 2>&1; echo "summary $?" >> $F/status_persist
