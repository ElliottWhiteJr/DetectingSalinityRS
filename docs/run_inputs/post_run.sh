#!/bin/bash
cd /home/user/detectingsalinityrs
L=runs/v1/up3
echo "start $(date -u +%T)" > $L/post_status
Rscript stats/05_manuscript_summary.R --run runs/v1 > $L/post_manuscript.out 2>&1; echo "manuscript $?" >> $L/post_status
( ulimit -v 6000000; timeout 1800 Rscript stats/07_basin_drivers.R --stats runs/v1/stats --env runs/env_run2/env --wells runs/v1/drivers/well_attributes.csv --out runs/v1/drivers/basin ) > $L/post_basin.out 2>&1; echo "basin $?" >> $L/post_status
Rscript stats/06c_wells_calibration_figure.R runs/v1/stats/wells_departures.csv runs/v1/stats/manuscript/wells_calibration.png > $L/post_cal.out 2>&1; echo "cal $?" >> $L/post_status
( ulimit -v 7000000; timeout 2400 python3 pipeline/figure_methods.py --run runs/v1 --out runs/v1/stats/manuscript/fig3_methods.png ) > $L/post_methods.out 2>&1; echo "methods $?" >> $L/post_status
echo "end $(date -u +%T)" >> $L/post_status
touch $L/post_done
