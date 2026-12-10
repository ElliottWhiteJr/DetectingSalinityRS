"""Step 2: per-tile Landsat EVI phenometrics for every epoch.

Tiles are independent, so the run can be split across machines or a SLURM
array with --task-index / --n-tasks. Finished tiles are skipped on re-run.

Example (one machine):
  python3 pipeline/02_phenometrics.py --tiles runs/v1/tiles.csv \
      --ccap data/ccap/*_1996_*.tif --ccap-later data/ccap/conus_2021_*.tif --out runs/v1

Example (SLURM array of 200 tasks):
  #SBATCH --array=0-199
  python3 pipeline/02_phenometrics.py ... --task-index $SLURM_ARRAY_TASK_ID --n-tasks 200
"""
import argparse
import json
import sys
import time
import traceback
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from swirs.ccap import GridReader  # noqa: E402
from swirs.grid import Tile  # noqa: E402
from swirs.tile import EPOCHS, process_tile  # noqa: E402


def parse_epochs(s):
    return [tuple(int(y) for y in e.split("-")) for e in s.split(",")] if s else EPOCHS


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tiles", required=True)
    ap.add_argument("--ccap", nargs="+", required=True, help="baseline C-CAP raster(s)")
    ap.add_argument("--ccap-later", nargs="+", help="end-point C-CAP raster(s) for change labels (2021)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--epochs", help="e.g. 1986-1995,1996-2005 (default: 4 decades 1986-2025)")
    ap.add_argument("--task-index", type=int, default=0)
    ap.add_argument("--n-tasks", type=int, default=1)
    ap.add_argument("--workers", type=int, default=8, help="parallel COG reads per tile")
    ap.add_argument("--min-obs", type=int, default=20)
    ap.add_argument("--limit", type=int, help="process at most N tiles (testing)")
    ap.add_argument("--overwrite", action="store_true", help="recompute epochs that already exist")
    ap.add_argument("--no-water-mask", action="store_true",
                    help="keep surface-water observations (QA water bit / MNDWI) in EVI (pre-10 Dec 2026 behaviour)")
    ap.add_argument("--mndwi-thr", type=float, default=0.0, help="MNDWI above this = surface water")
    a = ap.parse_args()

    tiles = pd.read_csv(a.tiles)
    tiles = tiles.iloc[a.task_index::a.n_tasks]
    if a.limit:
        tiles = tiles.head(a.limit)
    log = Path(a.out) / "logs" / f"task{a.task_index:04d}.jsonl"
    log.parent.mkdir(parents=True, exist_ok=True)
    epochs = parse_epochs(a.epochs)

    with GridReader(a.ccap) as c0, GridReader(a.ccap_later or []) as c1, log.open("a") as fh:
        for k, r in enumerate(tiles.itertuples(index=False), 1):
            t0 = time.time()
            try:
                res = process_tile(Tile.from_id(r.tile_id), a.out, c0, c1 if c1 else None,
                                   all_pixels=bool(r.has_well), epochs=epochs,
                                   min_obs=a.min_obs, workers=a.workers,
                                   overwrite=a.overwrite, water=not a.no_water_mask,
                                   mndwi_thr=a.mndwi_thr)
            except Exception as e:  # keep going; failed tiles are re-tried on the next run
                res = {"tile": r.tile_id, "status": "error", "error": repr(e),
                       "trace": traceback.format_exc(limit=3)}
            res["seconds"] = round(time.time() - t0, 1)
            res = {k2: (str(v) if isinstance(v, dict) else v) for k2, v in res.items()}
            if res.get("failed_reads"):
                res["failed_reads"] = sorted(set(res["failed_reads"]))[:100]
            fh.write(json.dumps(res) + "\n")
            fh.flush()
            print(f"[{k}/{len(tiles)}] {r.tile_id} {res['status']} {res['seconds']}s"
                  f" read_failures={res.get('read_failures', 0)} 403={res.get('read_403', 0)}", flush=True)


if __name__ == "__main__":
    main()
