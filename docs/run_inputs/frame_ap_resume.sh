#!/bin/bash
# Resume the Atlantic + Pacific frame after a container restart: drop half-built NHDPlus outputs,
# download in two streams (zips resume from .part), then run frame_ap.sh (skips finished work).
cd /home/user/detectingsalinityrs
todo=()
for h in $(cat runs/ap/hu4.txt); do
  if ! { [ -f data/nhdplus/flowlines_$h.gpkg ] && [ -f data/nhdplus/allflow_$h.gpkg ] && [ -f data/nhdplus/wbdhu12_$h.gpkg ]; }; then
    rm -f data/nhdplus/flowlines_$h.gpkg data/nhdplus/allflow_$h.gpkg data/nhdplus/wbdhu12_$h.gpkg; todo+=($h)
  fi
done
echo "to download: ${todo[*]}"
atl=(); pac=(); for h in "${todo[@]}"; do case $h in 17*|18*) pac+=($h);; *) atl+=($h);; esac; done
[ ${#atl[@]} -gt 0 ] && python3 -W ignore pipeline/00_download_data.py --out data --only nhdplus --nhd-hu4 ${atl[@]} --keep-zips >> runs/ap/download_atl.out 2>&1 &
[ ${#pac[@]} -gt 0 ] && python3 -W ignore pipeline/00_download_data.py --out data --only nhdplus --nhd-hu4 ${pac[@]} --keep-zips >> runs/ap/download_pac.out 2>&1 &
wait
bash docs/run_inputs/frame_ap.sh
