"""Step 1a: coastal watersheds of the CONUS Atlantic, Gulf and Pacific coasts.

Defines the study frame at the watershed level, before any river or tile is chosen:

  * a HUC8 is **coastal** if it lies within --touch-km of the open coastline or holds
    salt-water edge cells (C-CAP 1996 estuarine habitat; pipeline/01f_salt_edge.py);
  * its **coast** (Atlantic / Gulf / Pacific) is that of the nearest TIGER coastline segment;
  * its **PFO** is the C-CAP 1996 palustrine forested wetland in the 7.68 km candidate
    tiles (step 01, centre within 60 km of the coast) whose centre falls in the HUC8
    (approximate: a tile straddling two HUC8s counts in one);
  * an HU4 is coastal if any of its HUC8s is; its status records what has been built for
    it (NHDPlus HR channel tables from 01f, pilot Landsat tiles).

Outputs:
  <out>.gpkg  layers hu8 and hu4 (EPSG:5070)
  <out>_hu4.csv, <out>_hu8.csv  attribute tables

Example:
  python3 pipeline/01a_coastal_watersheds.py --huc8 data/wbd_hu8.gpkg \\
      --coastline data/coastline_conus.gpkg --salt-edge data/salt_edge \\
      --tiles runs/v1/tiles_all.csv runs/pacific/tiles.csv \\
      --pilot-tiles runs/v1/tiles.csv runs/v1/tiles_run2.csv runs/v1/tiles_lt.csv \\
      --nhd data/nhdplus --out data/coastal_watersheds
"""
import argparse
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from swirs.grid import CRS  # noqa: E402

PX_KM2 = 900 / 1e6


def tile_points(paths):
    df = pd.concat([pd.read_csv(p) for p in paths], ignore_index=True).drop_duplicates("tile_id")
    return gpd.GeoDataFrame(df, geometry=gpd.points_from_xy((df.xmin + df.xmax) / 2,
                                                            (df.ymin + df.ymax) / 2), crs=CRS)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--huc8", default="data/wbd_hu8.gpkg")
    ap.add_argument("--coastline", default="data/coastline_conus.gpkg")
    ap.add_argument("--salt-edge", help="folder with edge240.parquet (01f)")
    ap.add_argument("--tiles", nargs="+", required=True, help="candidate tile CSVs from step 01 (n_cfs)")
    ap.add_argument("--pilot-tiles", nargs="*", default=[], help="tile lists processed with Landsat")
    ap.add_argument("--nhd", default="data/nhdplus", help="folder with salt_<hu4>.parquet")
    ap.add_argument("--touch-km", type=float, default=1.0)
    ap.add_argument("--out", default="data/coastal_watersheds")
    a = ap.parse_args()

    h = gpd.read_file(a.huc8).to_crs(CRS)
    h["hu4"], h["hu2"] = h.huc8.str[:4], h.huc8.str[:2]
    c = gpd.read_file(a.coastline).to_crs(CRS)
    if "coast" not in c:
        c["coast"] = c["NAME"]
    c = c[["coast", "geometry"]]

    # coastal: near the open coastline, or holding salt-water edge cells
    near = gpd.sjoin(h[["huc8", "geometry"]], gpd.GeoDataFrame(geometry=c.buffer(a.touch_km * 1000), crs=CRS),
                     predicate="intersects")
    h["touches_coastline"] = h.huc8.isin(near.huc8)
    h["salt_edge_cells"] = 0
    if a.salt_edge:
        e = pd.read_parquet(Path(a.salt_edge) / "edge240.parquet")
        ep = gpd.GeoDataFrame(geometry=gpd.points_from_xy(e.x, e.y), crs=CRS)
        n = gpd.sjoin(ep, h[["huc8", "geometry"]], predicate="within").groupby("huc8").size()
        h["salt_edge_cells"] = h.huc8.map(n).fillna(0).astype(int)
    h["coastal"] = h.touches_coastline | (h.salt_edge_cells > 0)

    # coast of the nearest coastline segment (from a point inside the HUC8)
    rp = gpd.GeoDataFrame(h[["huc8"]], geometry=h.representative_point(), crs=CRS)
    nn = gpd.sjoin_nearest(rp, c, distance_col="coast_dist_m").drop_duplicates("huc8").set_index("huc8")
    h["coast"] = h.huc8.map(nn.coast)
    h["coast_dist_km"] = (h.huc8.map(nn.coast_dist_m) / 1000).round(1)

    # PFO in candidate tiles, by tile centre
    tp = tile_points(a.tiles)
    tj = gpd.sjoin(tp, h[["huc8", "geometry"]], predicate="within")
    g = tj.groupby("huc8").agg(n_tiles=("tile_id", "size"), pfo_px=("n_cfs", "sum"))
    h["n_cand_tiles"] = h.huc8.map(g.n_tiles).fillna(0).astype(int)
    h["pfo1996_km2"] = (h.huc8.map(g.pfo_px).fillna(0) * PX_KM2).round(1)
    h["n_pilot_tiles"] = 0
    if a.pilot_tiles:
        pp = tile_points(a.pilot_tiles)
        pj = gpd.sjoin(pp, h[["huc8", "geometry"]], predicate="within").groupby("huc8").size()
        h["n_pilot_tiles"] = h.huc8.map(pj).fillna(0).astype(int)

    salt = {p.stem.split("_")[-1] for p in Path(a.nhd).glob("salt_*.parquet")}
    nhd = {p.stem.split("_")[-1] for p in Path(a.nhd).glob("flowlines_*.gpkg")}

    # HU4s: full extent from all their HUC8s; coastal if any HUC8 is
    hc = h[h.coastal]
    u = h.dissolve("hu4", aggfunc={"hu2": "first"}).reset_index()
    agg = hc.groupby("hu4").agg(n_coastal_hu8=("huc8", "size"), pfo1996_km2=("pfo1996_km2", "sum"),
                                n_cand_tiles=("n_cand_tiles", "sum"), n_pilot_tiles=("n_pilot_tiles", "sum"),
                                salt_edge_cells=("salt_edge_cells", "sum"))
    coast = hc.groupby("hu4").apply(lambda d: d.groupby("coast").pfo1996_km2.sum().add(
        d.groupby("coast").size() * 1e-6).idxmax())  # coast holding most PFO (ties: most HUC8s)
    u = u[u.hu4.isin(agg.index)].join(agg, on="hu4")
    u["coast"] = u.hu4.map(coast)
    u["nhdplus"] = u.hu4.isin(nhd)
    u["salt_tables"] = u.hu4.isin(salt)
    u["status"] = np.select([u.n_pilot_tiles > 0, u.salt_tables, u.nhdplus],
                            ["pilot (Landsat tiles)", "channel tables built", "NHDPlus downloaded"],
                            "frame only")
    u["pfo1996_km2"] = u.pfo1996_km2.round(0)

    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    keep8 = ["huc8", "name", "states", "areasqkm", "hu4", "hu2", "coast", "coast_dist_km", "coastal",
             "touches_coastline", "salt_edge_cells", "n_cand_tiles", "pfo1996_km2", "n_pilot_tiles"]
    hc[[k for k in keep8 if k in hc] + ["geometry"]].to_file(f"{out}.gpkg", layer="hu8", driver="GPKG")
    keep4 = ["hu4", "hu2", "coast", "n_coastal_hu8", "pfo1996_km2", "n_cand_tiles", "salt_edge_cells",
             "nhdplus", "salt_tables", "n_pilot_tiles", "status"]
    u[keep4 + ["geometry"]].to_file(f"{out}.gpkg", layer="hu4", driver="GPKG")
    hc[[k for k in keep8 if k in hc]].to_csv(f"{out}_hu8.csv", index=False)
    u[keep4].sort_values("hu4").to_csv(f"{out}_hu4.csv", index=False)

    s = u.groupby("coast").agg(hu4=("hu4", "size"), hu8=("n_coastal_hu8", "sum"),
                               pfo_km2=("pfo1996_km2", "sum"), cand_tiles=("n_cand_tiles", "sum"),
                               salt_tables=("salt_tables", "sum"), pilot_hu4=("n_pilot_tiles", lambda x: (x > 0).sum()))
    print(f"coastal HUC8s: {len(hc)} of {len(h)}; coastal HU4s: {len(u)}")
    print(s.to_string())
    print(f"-> {out}.gpkg (layers hu8, hu4), {out}_hu4.csv, {out}_hu8.csv")


if __name__ == "__main__":
    main()
