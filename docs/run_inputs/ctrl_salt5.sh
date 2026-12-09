#!/bin/bash
# Rerun the stats (04/05/06c) for the sensitivity grid and the main results after adding the
# 5 km straight-line control rule (stats/04_river_controls.R --ctrl-min-salt-km 5).
# Samples (03/03b) are unchanged from salt_fix.sh. Seeds run in parallel.
cd /home/user/detectingsalinityrs; L=runs/v1/sensitivity; F=runs/v1/ctrl_salt5; mkdir -p $F
: > $F/status
[ -d $L ] && [ ! -d runs/v1/sensitivity_nosalt5 ] && cp -r $L runs/v1/sensitivity_nosalt5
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
