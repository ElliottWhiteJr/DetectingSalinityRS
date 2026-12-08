"""Step 1: list the grid tiles to process.

Scans the baseline C-CAP raster(s) tile by tile and keeps every tile with at
least --min-cfs palustrine forested wetland pixels, plus every tile that holds
a groundwater well (flagged so all its pixels are processed, not just CFS).

Example:
  python3 pipeline/01_build_tiles.py \
      --ccap data/ccap/*_1996_ccap_land_cover.tif \
      --wells wells/out/wells.geojson --out runs/v1
"""
import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from swirs.ccap import PFO, GridReader  # noqa: E402
from swirs.grid import Tile  # noqa: E402


def well_tiles(path):
    import geopandas as gpd

    w = gpd.read_file(path).to_crs("EPSG:5070")
    return {Tile.containing(p.x, p.y).id for p in w.geometry}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ccap", nargs="+", required=True, help="baseline (e.g. 1996) C-CAP raster(s)")
    ap.add_argument("--wells", help="wells GeoJSON from wells/00_well_qc_summary.py")
    ap.add_argument("--min-cfs", type=int, default=10, help="minimum CFS pixels per tile")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    wt = well_tiles(a.wells) if a.wells else set()
    rows = []
    with GridReader(a.ccap) as rd:
        for i, t in enumerate(rd.iter_tiles()):
            n = int((rd.read(t) == PFO).sum())
            if n >= a.min_cfs or t.id in wt:
                x0, y0, x1, y1 = t.bounds
                rows.append(dict(tile_id=t.id, row=t.row, col=t.col, xmin=x0, ymin=y0, xmax=x1,
                                 ymax=y1, n_cfs=n, has_well=t.id in wt))
            if i % 5000 == 0:
                print(f"scanned {i} tiles, kept {len(rows)}", flush=True)
    df = pd.DataFrame(rows).sort_values(["row", "col"])
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out / "tiles.csv", index=False)
    print(f"{len(df)} tiles ({df.has_well.sum()} with wells), {df.n_cfs.sum() * 900 / 1e6:,.0f} km2 CFS"
          f" -> {out / 'tiles.csv'}")


if __name__ == "__main__":
    main()
