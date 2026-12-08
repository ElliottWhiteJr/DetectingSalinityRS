"""Step 1b: pick upstream control tiles for the rivers (and HUC6s) of target sites.

Step 04 needs persistent swamp far up the same river (channel_km >= 25 km and
>= the river's upper quartile), or, failing that, anywhere in the HUC6. The
coastal well tiles alone hold almost none, so this script finds the grid
tiles that do:

  1. target rivers  = NHDPlus river systems the wells snap to (river_id), and
     target HUC6s   = the wells' HUC6s;
  2. candidate tiles = every grid tile touched by a target river's flowlines
     (within --max-channel-km of the coast) or inside a target HUC6, and not
     restricted to the step-01 coastal window, since controls can lie further
     inland;
  3. each candidate is scored from a sample of its 1996 C-CAP PFO pixels,
     snapped to NHDPlus: n_river = pixels on the target river with
     --min-km <= channel_km <= --max-channel-km, n_huc6 = the same in the HUC6;
  4. the best --per-group tiles are chosen for each river and each HUC6.

Output: a tiles CSV in the step-01 format (plus score columns) for step 02.

Example:
  python3 pipeline/01b_upstream_tiles.py --wells runs/v1/wells_phenometrics.csv \
      --ccap data/ccap/conus_1996_ccap_landcover_20200311.tif --nhd data/nhdplus \
      --huc8 data/wbd_hu8.gpkg --exclude runs/v1/tiles_wells.csv --out runs/v1/tiles_upstream.csv
"""
import argparse
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import box

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from swirs import nhd  # noqa: E402
from swirs.ccap import PFO, GridReader  # noqa: E402
from swirs.grid import CRS, RES, TILE_M, Tile  # noqa: E402


def tiles_covering(geom_series):
    """Grid tiles intersecting any geometry (tested against real tile boxes)."""
    out = set()
    for g in geom_series:
        if g is None or g.is_empty:
            continue
        x0, y0, x1, y1 = g.bounds
        a, b = Tile.containing(x0, y0), Tile.containing(x1, y1)  # rows increase northward
        for r in range(a.row, b.row + 1):
            for c in range(a.col, b.col + 1):
                t = Tile(r, c)
                if (t.id not in out) and g.intersects(box(*t.bounds)):
                    out.add(t.id)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--wells", required=True, help="wells_phenometrics.csv (huc8, river_id, river_name)")
    ap.add_argument("--ccap", required=True)
    ap.add_argument("--nhd", required=True)
    ap.add_argument("--huc8", required=True, help="WBD HUC8 GeoPackage")
    ap.add_argument("--out", required=True)
    ap.add_argument("--exclude", nargs="*", default=[], help="tiles CSVs already processed")
    ap.add_argument("--min-km", type=float, default=25)
    ap.add_argument("--max-channel-km", type=float, default=150,
                    help="controls further up-channel than this are not counted")
    ap.add_argument("--max-snap-m", type=float, default=1500)
    ap.add_argument("--per-group", type=int, default=8, help="tiles to keep per river and per HUC6")
    ap.add_argument("--min-score", type=int, default=20, help="min qualifying sample pixels per tile")
    ap.add_argument("--n-sample", type=int, default=600, help="PFO pixels sampled per candidate tile")
    ap.add_argument("--min-pfo", type=int, default=500, help="skip tiles with fewer PFO pixels")
    ap.add_argument("--skip-river", nargs="*", default=[],
                    help="river names not to use as targets (e.g. a mis-snapped distributary)")
    ap.add_argument("--no-huc6", action="store_true", help="only river groups")
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)

    w = pd.read_csv(a.wells)
    w["huc8"] = w.huc8.astype(str).str.split(".").str[0].str.zfill(8)
    rivers = sorted({int(v) for v in w.river_id.dropna()})
    huc6s = [] if a.no_huc6 else sorted(set(w.huc8.str[:6]))
    hu4s = sorted(set(w.huc8.str[:4]))
    fl = nhd.load_flowlines(a.nhd, hu4s)
    if fl.empty:
        sys.exit(f"no NHDPlus flowlines for {hu4s} in {a.nhd}")
    fl = fl[fl.river_id.notna()].copy()
    fl["river_id"] = fl.river_id.astype("int64")
    names = fl.drop_duplicates("river_id").set_index("river_id").river_name
    h8 = gpd.read_file(a.huc8).to_crs(CRS)
    h8["huc6"] = h8.huc8.str[:6]
    rivers = [r for r in rivers if names.get(r) not in set(a.skip_river)]
    print(f"targets: {len(rivers)} rivers {[names.get(r) for r in rivers]}, HUC6s {huc6s}")

    cand = {}
    for r in rivers:
        f = fl[(fl.river_id == r) & (fl.pathlength + fl.outlet_coast_km.fillna(0) <= a.max_channel_km)]
        for t in tiles_covering(f.buffer(a.max_snap_m).geometry):
            cand.setdefault(t, set()).add(f"river:{r}")
    for h in huc6s:
        poly = h8[h8.huc6 == h].union_all()
        for t in tiles_covering([poly]):
            cand.setdefault(t, set()).add(f"huc6:{h}")
    done = set()
    for f in a.exclude:
        done |= set(pd.read_csv(f).tile_id)
    cand = {t: g for t, g in cand.items() if t not in done}
    print(f"candidates: {len(cand)} tiles (excluding {len(done)} already processed)")

    rows = []
    with GridReader([a.ccap]) as rd:
        for k, tid in enumerate(sorted(cand), 1):
            tile = Tile.from_id(tid)
            c = rd.read(tile)
            iy, ix = np.nonzero(c == PFO)
            if len(iy) < a.min_pfo:
                continue
            s = rng.choice(len(iy), min(a.n_sample, len(iy)), replace=False)
            x0, _, _, y1 = tile.bounds
            pts = gpd.GeoDataFrame(geometry=gpd.points_from_xy(x0 + (ix[s] + .5) * RES,
                                                               y1 - (iy[s] + .5) * RES), crs=CRS)
            cd = nhd.channel_distance(pts, fl, max_snap_m=a.max_snap_m)
            far = (cd.channel_km >= a.min_km) & (cd.channel_km <= a.max_channel_km)
            hj = gpd.sjoin(pts, h8[["huc6", "geometry"]], predicate="within", how="left")
            hj = hj[~hj.index.duplicated()]
            frac = len(iy) / len(s)  # scale sample counts to the tile's PFO pixels
            rec = {"tile_id": tid, "row": tile.row, "col": tile.col, "n_pfo": len(iy),
                   "groups": ";".join(sorted(cand[tid]))}
            for g in cand[tid]:
                kind, gid = g.split(":")
                if kind == "river":
                    n = int((far & (pd.to_numeric(cd.river_id) == int(gid))).sum())
                else:
                    n = int((far & (hj.huc6.values == gid)).sum())
                rec[g] = n
                rec[g + ":px"] = n * frac
            rec["median_channel_km"] = float(cd.channel_km.median())
            rows.append(rec)
            if k % 50 == 0:
                print(f"  scored {k}/{len(cand)}", flush=True)
    sc = pd.DataFrame(rows)
    groups = [f"river:{r}" for r in rivers] + [f"huc6:{h}" for h in huc6s]
    keep, report = {}, []
    for g in groups:
        if g not in sc:
            report.append((g, 0, 0, 0.0))
            continue
        top = sc[sc[g] >= a.min_score].sort_values(g, ascending=False).head(a.per_group)
        for t in top.tile_id:
            keep.setdefault(t, []).append(g)
        report.append((g, int((sc[g] >= a.min_score).sum()), len(top), float(top[g + ":px"].sum())))
    print("\ngroup                         qualifying  chosen  est. control px")
    for g, nq, nc, px in report:
        lab = g if not g.startswith("river:") else f"{g} ({names.get(int(g[6:]))})"
        print(f"  {lab:40s} {nq:5d} {nc:6d} {px:12,.0f}")
    out = sc[sc.tile_id.isin(keep)].copy()
    out["chosen_for"] = out.tile_id.map(lambda t: ";".join(keep[t]))
    b = np.array([Tile.from_id(t).bounds for t in out.tile_id])
    out["xmin"], out["ymin"], out["xmax"], out["ymax"] = b.T if len(b) else ([], [], [], [])
    out["n_cfs"], out["has_well"] = out.n_pfo, False
    cols = ["tile_id", "row", "col", "xmin", "ymin", "xmax", "ymax", "n_cfs", "has_well", "chosen_for",
            "median_channel_km"]
    # order round-robin by rank within each group so a partial run covers every group
    rank = {}
    for g in groups:
        if g in sc:
            ids = sc[sc.tile_id.isin(out.tile_id) & sc[g].notna()].sort_values(g, ascending=False).tile_id
            for i, t in enumerate(t for t in ids if g in keep.get(t, [])):
                rank[t] = min(rank.get(t, 10 ** 6), i)
    out["rank"] = out.tile_id.map(rank)
    out.sort_values(["rank", "tile_id"])[cols].to_csv(a.out, index=False)
    sc.to_csv(Path(a.out).with_suffix(".scores.csv"), index=False)
    print(f"\n{len(out)} tiles -> {a.out} (~{len(out) * 17 / 60:.1f} tile-hours of Landsat processing)")


if __name__ == "__main__":
    main()
