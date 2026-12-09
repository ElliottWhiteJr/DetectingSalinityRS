"""Step 3: tables for statistics.

(a) wells_phenometrics.csv — metrics at each groundwater well (3x3-pixel mean,
    ~90 m), joined to the well salinity/water-level summary.
(b) cfs_samples.parquet — random sample of CFS pixels per tile with all epoch
    metrics, C-CAP change label and covariates (elevation, distance to coast,
    HUC8, NHDPlus river system and along-channel distance to the coast) for
    the basin-wide exposure models.

Example:
  python3 pipeline/03_extract.py --run runs/v1 \
      --wells wells/out/wells.geojson --wells-summary wells/out/wells_summary.csv \
      --dem 3dep --shoreline data/coastline_gulf_atlantic.gpkg --huc8 data/wbd_hu8.gpkg \
      --nhd data/nhdplus
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from swirs.ccap import LABELS  # noqa: E402
from swirs.grid import CRS, RES, Tile  # noqa: E402
from swirs.metrics import METRICS  # noqa: E402
from swirs.tile import EPOCHS, tile_paths  # noqa: E402

COLS = [f"{m}_{y0}_{y1}" for (y0, y1) in EPOCHS for m in METRICS]


def read_epochs(run, tile):
    """{col_name: (256,256) array} for all epochs present, plus mask/label."""
    _, eps, mask_path = tile_paths(run, tile)
    out = {}
    for (y0, y1), p in eps.items():
        if p.exists():
            with rasterio.open(p) as src:
                a = src.read()
                for b, name in enumerate(src.descriptions):
                    out[f"{name}_{y0}_{y1}"] = a[b]
    if mask_path.exists():
        with rasterio.open(mask_path) as src:
            out["cfs"], out["ccap_label"] = src.read(1), src.read(2)
    return out


def extract_wells(run, wells_geojson, summary_csv, half=1):
    import geopandas as gpd

    w = gpd.read_file(wells_geojson).to_crs(CRS)
    rows = []
    for well, pt in zip(w["well"], w.geometry):
        t = Tile.containing(pt.x, pt.y)
        arr = read_epochs(run, t)
        i, j = t.pixel(pt.x, pt.y)
        rec = {"well": well, "tile_id": t.id, "x": pt.x, "y": pt.y}
        for k, a in arr.items():
            if k in ("cfs", "ccap_label"):
                rec[k] = int(a[i, j])
                continue
            win = a[max(i - half, 0):i + half + 1, max(j - half, 0):j + half + 1]
            rec[k] = float(np.nanmean(win)) if np.isfinite(win).any() else np.nan
        rows.append(rec)
    df = pd.DataFrame(rows)
    if summary_csv:
        df = pd.read_csv(summary_csv).merge(df, on="well", how="left")
    return df


def sample_tiles(run, tiles_csvs, n_per_tile, seed=0):
    """Sample swamp pixels from every processed tile listed in any of tiles_csvs.

    Each tile draws from its own generator, seeded from (seed, row, col), so a
    tile's sample does not change when tiles are added, removed or reordered.
    """
    if isinstance(tiles_csvs, (str, Path)):
        tiles_csvs = [tiles_csvs]
    ids = list(dict.fromkeys(t for f in tiles_csvs for t in pd.read_csv(f).tile_id))
    parts = []
    for tid in ids:
        t = Tile.from_id(tid)
        arr = read_epochs(run, t)
        if "cfs" not in arr or not any(c in arr for c in COLS):
            continue
        ii, jj = np.nonzero(arr["cfs"] == 1)
        if len(ii) == 0:
            continue
        rng = np.random.default_rng([seed, t.row + 100000, t.col + 100000])
        sel = rng.choice(len(ii), size=min(n_per_tile, len(ii)), replace=False)
        ii, jj = ii[sel], jj[sel]
        x0, _, _, y1 = t.bounds
        d = {"tile_id": tid, "x": x0 + (jj + 0.5) * RES, "y": y1 - (ii + 0.5) * RES,
             "ccap_label": arr["ccap_label"][ii, jj]}
        for c in COLS:
            d[c] = arr[c][ii, jj] if c in arr else np.nan
        parts.append(pd.DataFrame(d))
    df = pd.concat(parts, ignore_index=True)
    df["ccap_label_name"] = df.ccap_label.map(LABELS)
    return df


DEM_3DEP = ("/vsicurl/https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/13/TIFF/"
            "USGS_Seamless_DEM_13.vrt")  # 1/3 arc-second (~10 m), NAVD88 metres


def sample_rasters(paths, x, y, groups):
    """Sample raster(s) (any CRS, local or /vsicurl/) at EPSG:5070 points.

    Reads one window per group (tile) per raster, so remote rasters are
    fetched in a few range requests per tile. "3dep" = USGS seamless DEM.
    First valid value across `paths` wins.
    """
    from rasterio.transform import rowcol
    from rasterio.warp import transform as warp_pts
    from rasterio.windows import Window

    paths = [DEM_3DEP if p == "3dep" else p for p in paths]
    out = np.full(len(x), np.nan, "float64")
    for p in paths:
        with rasterio.open(p) as src:
            nod = src.nodata
            for _, idx in pd.Series(range(len(x))).groupby(np.asarray(groups)).indices.items():
                todo = idx[np.isnan(out[idx])]
                if len(todo) == 0:
                    continue
                xs, ys = warp_pts(CRS, src.crs, x[todo].tolist(), y[todo].tolist())
                r, c = rowcol(src.transform, xs, ys)
                r, c = np.asarray(r), np.asarray(c)
                inside = (r >= 0) & (c >= 0) & (r < src.height) & (c < src.width)
                if not inside.any():
                    continue
                r0, c0 = r[inside].min(), c[inside].min()
                win = Window(c0, r0, c[inside].max() - c0 + 1, r[inside].max() - r0 + 1)
                a = src.read(1, window=win).astype("float64")
                v = np.full(len(todo), np.nan)
                v[inside] = a[r[inside] - r0, c[inside] - c0]
                if nod is not None:
                    v[v == nod] = np.nan
                out[todo] = v
    return out


def add_channel_distance(g, nhd_dir, max_snap_m=3000.0, nhd_raw=None):
    """Along-channel distance to the salt-water edge from NHDPlus HR (per HU4 file). With
    nhd_raw (folder of the raw NHDPlus HR HU4 zips), each pixel is assigned to the flowline
    of the catchment it lies in (swirs.nhd.drainage_assign) instead of the nearest one."""
    import geopandas as gpd

    from swirs import nhd

    cols = ["river_id", "terminal_id", "river_name", "channel_km", "snap_m", "stream_order",
            "totda_km2", "outlet_coast_km", "flowline_id", "channel_coast_km", "outlet_salt_km",
            "channel_ref", "drain", "snap_method"]
    res = pd.DataFrame(index=g.index, columns=cols, dtype=object)
    hu4 = g["huc8"].astype(str).str[:4] if "huc8" in g else pd.Series("all", index=g.index)
    for h, idx in g.groupby(hu4).groups.items():
        fl = nhd.load_flowlines(nhd_dir, None if h == "all" else [h])
        if fl.empty:
            print(f"  no NHDPlus flowlines for HU4 {h} ({len(idx)} points)")
            continue
        gi = gpd.GeoDataFrame(g.loc[idx])
        asg = nhd.drainage_assign(gi, fl, nhd_raw, h, nhd_dir, max_snap_m) if nhd_raw and h != "all" else None
        cd = nhd.channel_distance(gi, fl, max_snap_m, assign=asg)
        if asg is not None:
            print(f"  HU4 {h}: {len(idx)} pixels; assigned by " + ", ".join(
                f"{k} {v}" for k, v in asg.snap_method.value_counts().items()), flush=True)
        res.loc[idx, cols] = cd.reindex(columns=cols)
    for c in cols:
        if c not in ("river_name", "channel_ref", "drain", "snap_method"):
            res[c] = pd.to_numeric(res[c])
    res["river_id"] = res["river_id"].astype("Int64").astype(str).replace("<NA>", "")
    res["terminal_id"] = res["terminal_id"].astype("Int64").astype(str).replace("<NA>", "")
    res["flowline_id"] = res["flowline_id"].astype("Int64").astype(str).replace("<NA>", "")
    for c in cols:
        g[c] = res[c].values
    return g


def add_covariates(df, dem=None, shoreline=None, huc8=None, nhd_dir=None, max_snap_m=3000.0,
                   salt_edge=None, nhd_raw=None):
    import geopandas as gpd

    g = gpd.GeoDataFrame(df, geometry=gpd.points_from_xy(df.x, df.y), crs=CRS)
    ll = g.to_crs("EPSG:4326").geometry
    g["lon"], g["lat"] = ll.x, ll.y
    if dem:
        g["elev_m"] = sample_rasters(dem, g.x.values, g.y.values, g.tile_id.values)
    if shoreline:
        sh = gpd.read_file(shoreline).to_crs(CRS)[["geometry"]]
        g = gpd.sjoin_nearest(g, sh, how="left", distance_col="dist_coast_m").drop(
            columns="index_right")
        g = g[~g.index.duplicated()]
    if huc8:
        h = gpd.read_file(huc8).to_crs(CRS)
        keep = [c for c in h.columns if c.lower() in ("huc8", "name")] + ["geometry"]
        g = gpd.sjoin(g, h[keep], how="left", predicate="within").drop(columns="index_right")
        g = g[~g.index.duplicated()]
    if nhd_dir:
        g = add_channel_distance(g, nhd_dir, max_snap_m, nhd_raw)
    if salt_edge:  # straight-line distance to the salt-water edge (swirs.salt)
        from swirs.salt import SaltEdge
        g["dist_salt_m"] = SaltEdge(salt_edge).distance(g.x.values, g.y.values)
    return pd.DataFrame(g.drop(columns="geometry"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True)
    ap.add_argument("--wells")
    ap.add_argument("--wells-summary")
    ap.add_argument("--n-per-tile", type=int, default=500)
    ap.add_argument("--dem", nargs="+",
                    help='DEM raster(s) in metres, any CRS; "3dep" streams the USGS 1/3" seamless DEM')
    ap.add_argument("--shoreline", help="coastline lines (data/coastline_gulf_atlantic.gpkg)")
    ap.add_argument("--huc8", help="HUC8 polygons (data/wbd_hu8.gpkg)")
    ap.add_argument("--nhd", help="NHDPlus HR folder from 00_download_data.py (data/nhdplus)")
    ap.add_argument("--tiles", nargs="+", default=None,
                    help="tiles CSVs to sample (default: <run>/tiles.csv plus any <run>/tiles_*.csv); "
                         "upstream control tiles lie outside the coastal grid, so list them here")
    ap.add_argument("--nhd-raw", help="raw NHDPlus HR HU4 zips (data/raw): assign pixels by catchment "
                    "(drainage) instead of nearest flowline")
    ap.add_argument("--salt-edge", help="salt-water edge folder from 01f_salt_edge.py "
                    "(adds dist_salt_m; channel_km is measured to the edge when the NHDPlus "
                    "salt tables exist)")
    ap.add_argument("--seed", type=int, default=0, help="pixel-sample seed (per tile; default 0)")
    ap.add_argument("--max-snap-m", type=float, default=1500.0,
                    help="max distance from a pixel to its flowline (default 1500 m)")
    a = ap.parse_args()
    run = Path(a.run)

    if a.wells:
        wdf = extract_wells(run, a.wells, a.wells_summary)
        wdf = add_covariates(wdf.dropna(subset=["x"]), a.dem, a.shoreline, a.huc8, a.nhd, a.max_snap_m,
                             a.salt_edge, a.nhd_raw)
        wdf.to_csv(run / "wells_phenometrics.csv", index=False)
        print(f"wells -> {run / 'wells_phenometrics.csv'} ({len(wdf)} rows)")
    tl = a.tiles or [run / "tiles.csv"] + sorted(p for p in run.glob("tiles_*.csv")
                                                 if not p.name.endswith((".scores.csv", "_targets.csv")))
    print("tile lists: " + ", ".join(Path(f).name for f in tl))
    s = sample_tiles(run, tl, a.n_per_tile, a.seed)
    s = add_covariates(s, a.dem, a.shoreline, a.huc8, a.nhd, a.max_snap_m, a.salt_edge, a.nhd_raw)
    s.to_parquet(run / "cfs_samples.parquet", index=False)
    s.to_csv(run / "cfs_samples.csv.gz", index=False, float_format="%.5g")  # for R without arrow
    print(f"samples -> {run / 'cfs_samples.parquet'} ({len(s):,} pixels)")


if __name__ == "__main__":
    main()
