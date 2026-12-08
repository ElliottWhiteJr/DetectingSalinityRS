"""Step 3: tables for statistics.

(a) wells_phenometrics.csv — metrics at each groundwater well (3x3-pixel mean,
    ~90 m), joined to the well salinity/water-level summary.
(b) cfs_samples.parquet — random sample of CFS pixels per tile with all epoch
    metrics, C-CAP change label and covariates (elevation, distance to coast,
    HUC8) for the basin-wide exposure models.

Example:
  python3 pipeline/03_extract.py --run runs/v1 \
      --wells wells/out/wells.geojson --wells-summary wells/out/wells_summary.csv \
      --dem data/dem/*.tif --shoreline data/shoreline.gpkg --huc8 data/WBD_HU8.gpkg
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from swirs.ccap import LABELS, GridReader  # noqa: E402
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
        rec = {"well": well, "tile_id": t.id}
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


def sample_tiles(run, tiles_csv, n_per_tile, seed=0):
    rng = np.random.default_rng(seed)
    tiles = pd.read_csv(tiles_csv)
    parts = []
    for tid in tiles.tile_id:
        t = Tile.from_id(tid)
        arr = read_epochs(run, t)
        if "cfs" not in arr or not any(c in arr for c in COLS):
            continue
        ii, jj = np.nonzero(arr["cfs"] == 1)
        if len(ii) == 0:
            continue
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


def add_covariates(df, dem=None, shoreline=None, huc8=None):
    import geopandas as gpd

    g = gpd.GeoDataFrame(df, geometry=gpd.points_from_xy(df.x, df.y), crs=CRS)
    ll = g.to_crs("EPSG:4326").geometry
    g["lon"], g["lat"] = ll.x, ll.y
    if dem:
        with GridReader(dem, dtype="float32") as rd:
            vals = np.full(len(g), np.nan, "float32")
            for tid, idx in g.groupby("tile_id").indices.items():
                t = Tile.from_id(tid)
                a = rd.read(t, fill=np.nan)
                ij = [t.pixel(x, y) for x, y in zip(g.x.values[idx], g.y.values[idx])]
                vals[idx] = [a[i, j] for i, j in ij]
            g["elev_m"] = vals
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
    return pd.DataFrame(g.drop(columns="geometry"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True)
    ap.add_argument("--wells")
    ap.add_argument("--wells-summary")
    ap.add_argument("--n-per-tile", type=int, default=500)
    ap.add_argument("--dem", nargs="+", help="DEM raster(s), metres (e.g. 3DEP / CoNED)")
    ap.add_argument("--shoreline", help="shoreline lines (e.g. NOAA CUSP)")
    ap.add_argument("--huc8", help="WBD HUC8 polygons")
    a = ap.parse_args()
    run = Path(a.run)

    if a.wells:
        wdf = extract_wells(run, a.wells, a.wells_summary)
        wdf.to_csv(run / "wells_phenometrics.csv", index=False)
        print(f"wells -> {run / 'wells_phenometrics.csv'} ({len(wdf)} rows)")
    s = sample_tiles(run, run / "tiles.csv", a.n_per_tile)
    s = add_covariates(s, a.dem, a.shoreline, a.huc8)
    s.to_parquet(run / "cfs_samples.parquet", index=False)
    print(f"samples -> {run / 'cfs_samples.parquet'} ({len(s):,} pixels)")


if __name__ == "__main__":
    main()
