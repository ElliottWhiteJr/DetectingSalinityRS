"""Step 1e: exposed zone from observed swamp loss (C-CAP 1996 PFO -> other class by 2021).

Loss pixels are C-CAP 1996 palustrine forested wetland (class 13) that are a
different class in C-CAP 2021 (by default any class; pick a subset of the
change labels in swirs.ccap.LABELS with --loss-labels). Patches smaller than
--min-patch-px (8-connected) are dropped as likely classification noise. Each
patch gets its straight-line distance to the Gulf/Atlantic coastline, so the
"along the coast" limit (--max-coast-km) can be changed later without
re-reading C-CAP.

The exposed zone is the area within --buffer-m of a loss patch that lies
within --max-coast-km of the coast. Step 03b (03b_tag_exposed_zone.py) gives
every sample pixel its exact distance to the nearest loss patch, and step 04
(--control-by zone) uses that distance to class pixels as exposed or control.

Outputs (in --out):
  loss_patches.gpkg   one polygon per loss patch piece (clipped to its tile):
                      tile_id, n_px, label (majority change label), coast_km
  zone/<tile>.tif     uint16 distance band to the nearest kept loss patch (m):
                      0 = loss pixel, else the smallest of --bands that covers
                      the pixel, 65535 = farther than the largest band
  zone_tiles.csv      per tile: PFO 1996 pixels, loss pixels by label, kept
                      loss pixels, persistent PFO pixels within each band
  zone.vrt            mosaic of zone/*.tif (if gdalbuildvrt is installed)

Example:
  python3 pipeline/01e_exposed_zone.py --tiles runs/v1/tiles_all.csv \\
      --ccap data/ccap/conus_1996_ccap_landcover_20200311.tif \\
      --ccap-later data/ccap/conus_2021_ccap_landcover_20241217.tif \\
      --coastline data/coastline_gulf_atlantic.gpkg --out runs/v1/exposed_zone
"""
import argparse
import os
import shutil
import subprocess
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from swirs.ccap import PFO, GridReader, change_label, NODATA_LABEL  # noqa: E402
from swirs.grid import CRS, RES, TILE_M, TILE_PX, Tile  # noqa: E402

NODIST = 65535
_W = {}  # per-worker state


def _init(a):
    import geopandas as gpd
    from shapely import STRtree

    _W["a"] = a
    _W["c0"] = GridReader(a.ccap)
    _W["c1"] = GridReader(a.ccap_later)
    coast = gpd.read_file(a.coastline).to_crs(CRS).geometry.values
    _W["coast"] = coast
    _W["tree"] = STRtree(coast)


def read_block(rd, tile, pad):
    """(TILE_PX*(2*pad+1))^2 block centred on tile, assembled from grid tiles."""
    n = 2 * pad + 1
    out = np.zeros((n * TILE_PX, n * TILE_PX), np.uint8)
    for i, dr in enumerate(range(pad, -pad - 1, -1)):  # north (higher row) first
        for j, dc in enumerate(range(-pad, pad + 1)):
            out[i * TILE_PX:(i + 1) * TILE_PX, j * TILE_PX:(j + 1) * TILE_PX] = \
                rd.read(Tile(tile.row + dr, tile.col + dc))
    return out


def _polygonal(gm):
    """Polygonal part of an intersection (drops edge-touching lines and points)."""
    from shapely import MultiPolygon, Polygon, get_parts

    if gm.geom_type in ("Polygon", "MultiPolygon"):
        return gm
    ps = [p for p in get_parts(gm) if isinstance(p, Polygon)]
    return MultiPolygon(ps) if ps else Polygon()


def do_tile(tid):
    import geopandas as gpd
    from affine import Affine
    from rasterio import features
    from shapely import box
    from shapely.geometry import shape

    a = _W["a"]
    t = Tile.from_id(tid)
    pad = 1
    x0, _, _, y1 = t.bounds
    tr = Affine(RES, 0, x0 - pad * TILE_M, 0, -RES, y1 + pad * TILE_M)  # block transform
    b0 = read_block(_W["c0"], t, pad)
    b1 = read_block(_W["c1"], t, pad)
    lab = change_label(b0, b1)
    loss = np.isin(lab, a.loss_labels)
    if a.min_patch_px > 1 and loss.any():
        # sieve merges small patches into their neighbour; restrict to 1996 PFO so
        # holes of non-PFO land inside a loss patch are not filled
        sv = features.sieve(loss.astype(np.uint8), size=a.min_patch_px, connectivity=8)
        loss = (sv == 1) & loss
    cs = slice(pad * TILE_PX, (pad + 1) * TILE_PX)  # central tile
    row = dict(tile_id=tid, pfo96_px=int((b0[cs, cs] == PFO).sum()))
    for k in range(5):
        row[f"lab{k}_px"] = int((lab[cs, cs] == k).sum())
    row["loss_kept_px"] = int(loss[cs, cs].sum())

    polys = []
    if loss.any():
        lab_m = np.where(loss, lab, 0).astype(np.uint8)
        for geom, _ in features.shapes(loss.astype(np.uint8), mask=loss, connectivity=8,
                                       transform=tr):
            polys.append(shape(geom))
    g = gpd.GeoDataFrame(geometry=polys, crs=CRS)
    if len(g):
        _, dist = _W["tree"].query_nearest(g.geometry.values, return_distance=True,
                                           all_matches=False)
        g["coast_km"] = dist / 1000.0
        near = g[g.coast_km <= a.max_coast_km]
    else:
        near = g

    # distance bands on the central tile (from patches anywhere in the block)
    zone = np.full((TILE_PX, TILE_PX), NODIST, np.uint16)
    ttr = Affine(RES, 0, x0, 0, -RES, y1)
    if len(near):
        geoms = near.geometry.simplify(RES / 2).values
        for bnd in sorted(a.bands, reverse=True):
            sh = [(gm.buffer(bnd, quad_segs=4), bnd) for gm in geoms]
            features.rasterize(sh, out=zone, transform=ttr, merge_alg=features.MergeAlg.replace)
        features.rasterize([(gm, 0) for gm in near.geometry.values], out=zone, transform=ttr)
    persist = (b0[cs, cs] == PFO) & (lab[cs, cs] == 0)
    for bnd in a.bands:
        row[f"pfo_in_{bnd}m"] = int((persist & (zone <= bnd)).sum())
    row["n_patches_near"] = int(len(near))

    if a.write_rasters:
        import rasterio
        with rasterio.open(Path(a.out) / "zone" / f"{tid}.tif", "w", driver="GTiff",
                           height=TILE_PX, width=TILE_PX, count=1, dtype="uint16", crs=CRS,
                           transform=ttr, nodata=NODIST, compress="deflate") as dst:
            dst.write(zone, 1)

    # patch pieces clipped to the central tile, for 03b (all patches, any coast distance)
    out = None
    if len(g):
        tb = box(*t.bounds)
        c = g[g.intersects(tb)].copy()
        if len(c):
            c["geometry"] = [_polygonal(gm) for gm in c.geometry.intersection(tb).values]
            c = c[~c.geometry.is_empty]
            if len(c):
                # majority change label and pixel count of each piece
                pid = features.rasterize([(gm, i + 1) for i, gm in enumerate(c.geometry.values)],
                                         out_shape=(TILE_PX, TILE_PX), transform=ttr,
                                         dtype="int32")
                lc = lab_m[cs, cs]
                n_px, maj = [], []
                for i in range(len(c)):
                    v = lc[pid == i + 1]
                    v = v[(v > 0) & (v != NODATA_LABEL)]
                    n_px.append(len(v))
                    maj.append(int(np.bincount(v).argmax()) if len(v) else 0)
                c["n_px"], c["label"], c["tile_id"] = n_px, maj, tid
                c = c[c.n_px > 0]
                out = c[["tile_id", "n_px", "label", "coast_km", "geometry"]]
    return row, out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tiles", nargs="+", required=True, help="tile CSV(s) with a tile_id column")
    ap.add_argument("--ccap", nargs="+", required=True, help="baseline C-CAP raster(s) (1996)")
    ap.add_argument("--ccap-later", nargs="+", required=True, help="end-point C-CAP raster(s) (2021)")
    ap.add_argument("--coastline", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--loss-labels", default="1,2,3,4",
                    help="change labels counted as loss: 1 scrub-shrub, 2 marsh, 3 water/shore, "
                         "4 other (development, agriculture, upland). Default: all")
    ap.add_argument("--min-patch-px", type=int, default=4, help="smallest loss patch kept (pixels)")
    ap.add_argument("--max-coast-km", type=float, default=20.0,
                    help="loss patches farther than this from the coastline do not form the "
                         "zone raster (all patches are still written, with coast_km)")
    ap.add_argument("--buffer-m", type=float, default=1000.0,
                    help="exposed-zone buffer, reported in the summary (default 1000 m)")
    ap.add_argument("--bands", default="250,500,1000,2000,5000",
                    help="distance bands (m) written to the zone rasters; max must be < tile size")
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int, help="first N tiles only (testing)")
    ap.add_argument("--no-rasters", dest="write_rasters", action="store_false")
    a = ap.parse_args()
    a.loss_labels = [int(v) for v in a.loss_labels.split(",")]
    a.bands = sorted(int(v) for v in a.bands.split(","))
    if int(a.buffer_m) not in a.bands:
        a.bands = sorted(set(a.bands) | {int(a.buffer_m)})
    if max(a.bands) >= TILE_M:
        sys.exit("largest band must be smaller than one tile (7680 m)")
    out = Path(a.out)
    (out / "zone").mkdir(parents=True, exist_ok=True)

    ids = list(dict.fromkeys(i for f in a.tiles for i in pd.read_csv(f).tile_id))
    if a.limit:
        ids = ids[:a.limit]
    print(f"{len(ids)} tiles; loss labels {a.loss_labels}, min patch {a.min_patch_px} px, "
          f"coast <= {a.max_coast_km} km, bands {a.bands} m", flush=True)
    rows, parts, t0 = [], [], time.time()
    with Pool(a.workers, initializer=_init, initargs=(a,)) as pool:
        for k, (r, p) in enumerate(pool.imap_unordered(do_tile, ids, chunksize=4), 1):
            rows.append(r)
            if p is not None:
                parts.append(p)
            if k % 200 == 0 or k == len(ids):
                el = time.time() - t0
                print(f"  {k}/{len(ids)} tiles, {el / 60:.1f} min, "
                      f"eta {el / k * (len(ids) - k) / 60:.0f} min", flush=True)

    import geopandas as gpd
    df = pd.DataFrame(rows).sort_values("tile_id")
    df.to_csv(out / "zone_tiles.csv", index=False)
    gp = out / "loss_patches.gpkg"
    if gp.exists():
        gp.unlink()
    if parts:
        g = gpd.GeoDataFrame(pd.concat(parts, ignore_index=True), crs=CRS)
        g.to_file(gp, driver="GPKG")
        print(f"{len(g):,} loss patch pieces -> {gp}")
    if a.write_rasters and shutil.which("gdalbuildvrt"):
        subprocess.run(["gdalbuildvrt", str(out / "zone.vrt")] + sorted(
            str(p) for p in (out / "zone").glob("*.tif")), check=False)

    lost = df[[f"lab{k}_px" for k in range(1, 5)]].sum()
    pfo = df.pfo96_px.sum()
    print(f"1996 PFO {pfo * 900 / 1e6:,.0f} km2; lost by 2021: " + ", ".join(
        f"{n} {v * 900 / 1e6:,.0f} km2" for n, v in
        zip(["scrub-shrub", "marsh", "water/shore", "other"], lost)))
    print(f"kept loss (patches >= {a.min_patch_px} px, labels {a.loss_labels}): "
          f"{df.loss_kept_px.sum() * 900 / 1e6:,.0f} km2")
    per = df.lab0_px.sum()
    for bnd in a.bands:
        print(f"  persistent PFO within {bnd:>5} m of coastal loss: "
              f"{df[f'pfo_in_{bnd}m'].sum() / per:6.1%}")


if __name__ == "__main__":
    os.environ.setdefault("GDAL_CACHEMAX", "256")
    main()
