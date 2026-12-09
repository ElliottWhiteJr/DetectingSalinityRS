"""Step 1c: find rivers with exposed coastal swamp, to extend the river-control design
beyond the well rivers.

Step 04 tests a river only if it has exposed swamp (channel_km <= --exposed-max-km)
and control swamp far upstream. The well rivers in Louisiana and Texas have
controls but no exposed swamp, because the wells sit 48-71 km upriver. This
script scans the coastal grid tiles of the given HU4s for 1996 C-CAP PFO
swamp near the coast and ranks the rivers it snaps to:

  1. candidate tiles = step-01 tiles (tiles.csv) inside the HU4s, not yet processed;
  2. each candidate is scored from a sample of its PFO pixels snapped to NHDPlus HR:
     exposed pixels per river (channel_km <= --exposed-max-km);
  3. rivers with >= --min-river-px estimated exposed pixels are kept, and the best
     --per-river tiles of each are chosen as exposed tiles.

Outputs
  <out>                 exposed tiles CSV (step-01 format plus chosen_for), for step 02
  <out stem>_targets.csv  one row per kept river (huc8, river_id, river_name, exposed px,
                        tiles); pass it to 01b_upstream_tiles.py --wells ... --no-huc6
                        to pick each river's upstream control tiles
  <out stem>.scores.csv per-tile scores

Example:
  python3 pipeline/01c_coastal_rivers.py --hu4 0807 0808 0809 1201 1202 1203 1204 \
      --tiles runs/v1/tiles.csv --ccap data/ccap/conus_1996_ccap_landcover_20200311.tif \
      --nhd data/nhdplus --huc8 data/wbd_hu8.gpkg --exclude runs/v1/tiles_run2.csv \
      --out runs/v1/tiles_lt_exposed.csv
"""
import argparse
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from swirs import nhd  # noqa: E402
from swirs.ccap import PFO, GridReader  # noqa: E402
from swirs.grid import CRS, RES, Tile  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--hu4", nargs="+", required=True)
    ap.add_argument("--tiles", required=True, help="step-01 tiles.csv (coastal grid)")
    ap.add_argument("--ccap", required=True)
    ap.add_argument("--nhd", required=True)
    ap.add_argument("--huc8", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--exclude", nargs="*", default=[], help="tiles CSVs already processed")
    ap.add_argument("--exposed-max-km", type=float, default=10)
    ap.add_argument("--max-snap-m", type=float, default=1500)
    ap.add_argument("--n-sample", type=int, default=600)
    ap.add_argument("--min-pfo", type=int, default=300)
    ap.add_argument("--min-tile-score", type=int, default=10, help="min exposed sample pixels per chosen tile")
    ap.add_argument("--min-river-px", type=float, default=300, help="min estimated exposed pixels per river")
    ap.add_argument("--min-river-km", type=float, default=40,
                    help="keep rivers whose network reaches at least this far up-channel (controls need >= 25 km)")
    ap.add_argument("--per-river", type=int, default=2)
    ap.add_argument("--max-rivers", type=int, default=12)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)

    fl = nhd.load_flowlines(a.nhd, a.hu4)
    fl = fl[fl.river_id.notna()].copy()
    fl["river_id"] = fl.river_id.astype("int64")
    names = fl.drop_duplicates("river_id").set_index("river_id").river_name
    reach = pd.Series(nhd.flowline_channel_km(fl), index=fl.index).groupby(fl.river_id).max()
    h8 = gpd.read_file(a.huc8).to_crs(CRS)
    h8 = h8[h8.huc8.str[:4].isin(a.hu4)][["huc8", "geometry"]]
    area = h8.union_all()

    t = pd.read_csv(a.tiles)
    done = set()
    for f in a.exclude:
        done |= set(pd.read_csv(f).tile_id)
    tg = gpd.GeoDataFrame(t, geometry=gpd.GeoSeries.from_xy((t.xmin + t.xmax) / 2, (t.ymin + t.ymax) / 2), crs=CRS)
    cand = t[tg.intersects(area).values & ~t.tile_id.isin(done)]
    if "n_cfs" in cand:
        cand = cand[cand.n_cfs >= a.min_pfo]
    print(f"HU4s {a.hu4}: {len(cand)} candidate coastal tiles (excluding {len(done)} processed)", flush=True)

    rows, per = [], []
    with GridReader([a.ccap]) as rd:
        for k, tid in enumerate(cand.tile_id, 1):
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
            frac = len(iy) / len(s)
            ex = cd[(cd.channel_km <= a.exposed_max_km) & cd.river_id.notna()].copy()
            hj = gpd.sjoin(pts.loc[ex.index], h8, predicate="within", how="left")
            ex["huc8"] = hj[~hj.index.duplicated()].huc8.reindex(ex.index).values
            rows.append({"tile_id": tid, "row": tile.row, "col": tile.col, "n_pfo": len(iy),
                         "n_exposed": len(ex), "median_channel_km": float(cd.channel_km.median())})
            for rid, g in ex.groupby(pd.to_numeric(ex.river_id).astype("int64")):
                per.append({"tile_id": tid, "river_id": rid, "n": len(g), "px": len(g) * frac,
                            "huc8": g.huc8.mode().iloc[0] if g.huc8.notna().any() else None})
            if k % 25 == 0:
                print(f"  scored {k}/{len(cand)}", flush=True)
    sc, per = pd.DataFrame(rows), pd.DataFrame(per)
    stem = Path(a.out).with_suffix("")
    sc.to_csv(f"{stem}.scores.csv", index=False)
    if per.empty:
        sys.exit("no exposed swamp found")

    riv = (per.groupby("river_id")
              .agg(exposed_px=("px", "sum"), n_tiles=("tile_id", "nunique"),
                   huc8=("huc8", lambda v: v.dropna().mode().iloc[0] if v.notna().any() else None))
              .reset_index())
    riv["river_name"] = riv.river_id.map(names)
    riv["river_km"] = riv.river_id.map(reach)
    riv = riv[(riv.exposed_px >= a.min_river_px) & (riv.river_km >= a.min_river_km)].sort_values("exposed_px", ascending=False).head(a.max_rivers)
    keep = {}
    for rid in riv.river_id:
        top = per[(per.river_id == rid) & (per.n >= a.min_tile_score)].nlargest(a.per_river, "n")
        for tid in top.tile_id:
            keep.setdefault(tid, []).append(f"exposed:{rid}")
    riv["chosen_tiles"] = riv.river_id.map(lambda r: ";".join(t for t, g in keep.items() if f"exposed:{r}" in g))
    riv.to_csv(f"{stem}_targets.csv", index=False)

    out = sc[sc.tile_id.isin(keep)].copy()
    b = np.array([Tile.from_id(x).bounds for x in out.tile_id])
    out["xmin"], out["ymin"], out["xmax"], out["ymax"] = b.T if len(b) else ([], [], [], [])
    out["n_cfs"], out["has_well"] = out.n_pfo, False
    out["chosen_for"] = out.tile_id.map(lambda x: ";".join(keep[x]))
    out[["tile_id", "row", "col", "xmin", "ymin", "xmax", "ymax", "n_cfs", "has_well", "chosen_for",
         "median_channel_km"]].to_csv(a.out, index=False)
    print("\nriver                                   HUC8      river km  est. exposed px  tiles  chosen")
    for r in riv.itertuples():
        print(f"  {str(r.river_name)[:36]:36s} {str(r.huc8):9s} {r.river_km:8.0f} {r.exposed_px:12,.0f} {r.n_tiles:6d}  {r.chosen_tiles}")
    print(f"\n{len(out)} exposed tiles -> {a.out}; {len(riv)} rivers -> {stem}_targets.csv")


if __name__ == "__main__":
    main()
