#!/bin/bash
# After post_lt (125-tile extract + channel-mode stats): tag samples with distance to
# coastal swamp loss, then run step 04 in zone mode into runs/v1/stats_zone
cd /home/user/detectingsalinityrs; L=runs/v1/post_zone
until grep -q "^done" runs/v1/post_lt/status 2>/dev/null; do sleep 60; done
python3 -W ignore pipeline/03b_tag_exposed_zone.py --run runs/v1 --zone runs/v1/exposed_zone > $L/tag.out 2>&1; echo "tag $?" > $L/status
( ulimit -v 7000000; Rscript stats/04_river_controls.R --run runs/v1 --out runs/v1/stats_zone --control-by zone ) > $L/stats.out 2>&1; echo "stats_zone $?" >> $L/status
echo done >> $L/status
