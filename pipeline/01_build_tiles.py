"""Step 1: list the grid tiles to process.

Candidate tiles are those inside the Gulf/Atlantic HUC8s (--huc8) whose
centre lies within --max-dist-km of the Gulf/Atlantic coastline. Each
candidate is read from the baseline C-CAP raster(s) and kept if it has at
least --min-cfs palustrine forested wetland pixels. Tiles holding a
groundwater well are always kept (flagged so all their pixels are processed).

Example:
  python3 pipeline/01_build_tiles.py \
      --ccap data/ccap/conus_1996_ccap_landcover_20200311.tif \
      --huc8 data/wbd_hu8.gpkg --coastline data/coastline_gulf_atlantic.gpkg \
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


def candidate_filter(tiles, huc8=None, coastline=None, max_dist_km=60.0, coasts=None):
    """Keep tiles whose centre is in a HUC8 and within max_dist_km of the coast
    (optionally of the named coasts only: the `coast` column of data/coastline_conus.gpkg)."""
    import geopandas as gpd

    if not (huc8 or coastline):
        return tiles
    cx = [(t.bounds[0] + t.bounds[2]) / 2 for t in tiles]
    cy = [(t.bounds[1] + t.bounds[3]) / 2 for t in tiles]
    pts = gpd.GeoDataFrame({"i": range(len(tiles))}, geometry=gpd.points_from_xy(cx, cy),
                           crs="EPSG:5070")
    keep = pts
    if huc8:
        h = gpd.read_file(huc8).to_crs("EPSG:5070")[["geometry"]]
        # buffer by a half tile so swamps at basin edges are not dropped
        h["geometry"] = h.buffer(3900)
        keep = gpd.sjoin(keep, h, predicate="within", how="inner").drop(columns="index_right")
        keep = keep[~keep.index.duplicated()]
    if coastline:
        c = gpd.read_file(coastline).to_crs("EPSG:5070")
        if coasts:
            c = c[c["coast"].isin(coasts)]
        c = c[["geometry"]]
        keep = gpd.sjoin_nearest(keep, c, max_distance=max_dist_km * 1000, how="inner")
        keep = keep[~keep.index.duplicated()]
    return [tiles[i] for i in sorted(keep["i"])]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ccap", nargs="+", required=True, help="baseline (e.g. 1996) C-CAP raster(s)")
    ap.add_argument("--wells", help="wells GeoJSON from wells/00_well_qc_summary.py")
    ap.add_argument("--huc8", help="HUC8 polygons limiting the study area (data/wbd_hu8.gpkg)")
    ap.add_argument("--coastline", help="coastline lines (data/coastline_gulf_atlantic.gpkg)")
    ap.add_argument("--max-dist-km", type=float, default=60.0,
                    help="max straight-line distance of tile centre to coast (default 60)")
    ap.add_argument("--coasts", nargs="+", help="only these coasts (Atlantic Gulf Pacific); needs coastline_conus.gpkg")
    ap.add_argument("--min-cfs", type=int, default=10, help="minimum CFS pixels per tile")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    wt = well_tiles(a.wells) if a.wells else set()
    rows = []
    with GridReader(a.ccap) as rd:
        cand = list(rd.iter_tiles())
        n_all = len(cand)
        cand = candidate_filter(cand, a.huc8, a.coastline, a.max_dist_km, a.coasts)
        cand_ids = {t.id for t in cand}
        cand += [Tile.from_id(w) for w in sorted(wt - cand_ids)]
        print(f"{n_all} tiles cover the raster; {len(cand)} candidates after area filters", flush=True)
        for i, t in enumerate(cand):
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
