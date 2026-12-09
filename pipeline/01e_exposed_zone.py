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
  loss_patches.gpkg   one polygon per loss patch piece (clipped to its tile), split by
                      loss type: tile_id, n_px, loss_type (natural / anthropogenic:
                      2021 class developed 2-5, cultivated 6 or pasture/hay 7),
                      label (majority change label), class2021 (majority), coast_km
  zone/<tile>.tif     uint16 distance band to the nearest kept loss patch (m):
                      0 = loss pixel, else the smallest of --bands that covers
                      the pixel, 65535 = farther than the largest band
  zone_tiles.csv      per tile: PFO 1996 pixels, lost pixels by 2021 class group,
                      kept loss pixels by type, persistent PFO pixels within each band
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


def split_lines(geoms, n=64):
    """Split lines into pieces of <= n vertices: nearest-line queries on a few very long
    coastline features are slow, and pieces keep the STRtree boxes small."""
    from shapely import LineString, get_coordinates, get_parts

    out = []
    for g in geoms:
        for part in get_parts(g):
            xy = get_coordinates(part)
            for k in range(0, len(xy) - 1, n - 1):
                seg = xy[k:k + n]
                if len(seg) >= 2:
                    out.append(LineString(seg))
    return np.array(out, dtype=object)


def _init(a):
    import geopandas as gpd
    from shapely import STRtree

    _W["a"] = a
    _W["c0"] = GridReader(a.ccap)
    _W["c1"] = GridReader(a.ccap_later)
    coast = split_lines(gpd.read_file(a.coastline).to_crs(CRS).geometry.values)
    _W["coast"] = coast
    _W["tree"] = STRtree(coast)
    _W["cache"] = {}
    if a.salt_edge:
        from swirs.salt import SaltEdge
        _W["edge"] = SaltEdge(a.salt_edge)


# 2021 class groups for 1996 PFO that changed (C-CAP class codes)
ANTHRO = (2, 3, 4, 5, 6, 7)  # developed (high/medium/low/open space), cultivated, pasture/hay
GROUPS = {  # reporting groups
    "developed": (2, 3, 4, 5), "agriculture": (6, 7),  # anthropogenic
    "wetland": (14, 15, 16, 17, 18), "water_shore": (19, 21, 22, 23),
    "upland_natural": (8, 9, 10, 11, 12, 20),  # natural
}
LOSS_TYPE = {1: "natural", 2: "anthropogenic"}


def _read(key, tile):
    """C-CAP tile read with a small per-worker cache (neighbouring tiles share blocks)."""
    c = _W["cache"]
    k = (key, tile.row, tile.col)
    if k not in c:
        if len(c) > 400:
            c.pop(next(iter(c)))
        c[k] = _W[key].read(tile)
    return c[k]


def read_block(key, tile, pad):
    """(TILE_PX*(2*pad+1))^2 block centred on tile, assembled from grid tiles."""
    n = 2 * pad + 1
    out = np.zeros((n * TILE_PX, n * TILE_PX), np.uint8)
    for i, dr in enumerate(range(pad, -pad - 1, -1)):  # north (higher row) first
        for j, dc in enumerate(range(-pad, pad + 1)):
            out[i * TILE_PX:(i + 1) * TILE_PX, j * TILE_PX:(j + 1) * TILE_PX] = \
                _read(key, Tile(tile.row + dr, tile.col + dc))
    return out


def edt(mask, r):
    """Euclidean distance (pixels) to the nearest True pixel, exact up to r (else > r).

    Two passes: distance along each column, then the minimum over horizontal offsets
    within r. Pure numpy (scipy is not available here).
    """
    h, w = mask.shape
    big = r + 1
    g = np.full((h, w), big, np.float32)
    run = np.full(w, big, np.float32)
    for y in range(h):  # downward
        run = np.where(mask[y], 0, np.minimum(run + 1, big))
        g[y] = run
    run = np.full(w, big, np.float32)
    for y in range(h - 1, -1, -1):  # upward
        run = np.where(mask[y], 0, np.minimum(run + 1, big))
        g[y] = np.minimum(g[y], run)
    g2 = g * g
    d2 = g2.copy()
    for dx in range(1, r + 1):
        k = dx * dx
        d2[:, dx:] = np.minimum(d2[:, dx:], g2[:, :-dx] + k)
        d2[:, :-dx] = np.minimum(d2[:, :-dx], g2[:, dx:] + k)
    return np.sqrt(d2)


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
    pad = a.pad
    x0, _, _, y1 = t.bounds
    tr = Affine(RES, 0, x0 - pad * TILE_M, 0, -RES, y1 + pad * TILE_M)  # block transform
    b0 = read_block("c0", t, pad)
    b1 = read_block("c1", t, pad)
    lab = change_label(b0, b1)
    loss = np.isin(lab, a.loss_labels)
    if a.min_patch_px > 1 and loss.any():
        # patch size from all loss types together; sieve merges small patches into their
        # neighbour, so restrict back to loss pixels (holes inside patches are not filled)
        sv = features.sieve(loss.astype(np.uint8), size=a.min_patch_px, connectivity=8)
        loss = (sv == 1) & loss
    # loss type: 1 natural, 2 anthropogenic (by the 2021 class)
    ltype = np.where(loss, np.where(np.isin(b1, ANTHRO), 2, 1), 0).astype(np.uint8)
    cs = slice(pad * TILE_PX, (pad + 1) * TILE_PX)  # central tile
    c0c, c1c, lc, tc = b0[cs, cs], b1[cs, cs], lab[cs, cs], ltype[cs, cs]
    row = dict(tile_id=tid, pfo96_px=int((c0c == PFO).sum()), persist_px=int((lc == 0).sum()))
    lost = (c0c == PFO) & (lc != 0) & (lc != NODATA_LABEL)
    for gname, cls in GROUPS.items():
        row[f"lost_{gname}_px"] = int((lost & np.isin(c1c, cls)).sum())
    row["kept_natural_px"] = int((tc == 1).sum())
    row["kept_anthropogenic_px"] = int((tc == 2).sum())

    polys, types = [], []
    if loss.any():
        for geom, v in features.shapes(ltype, mask=loss, connectivity=8, transform=tr):
            polys.append(shape(geom))
            types.append(int(v))
    g = gpd.GeoDataFrame({"ltype": types}, geometry=polys, crs=CRS)
    if len(g):
        _, dist = _W["tree"].query_nearest(g.geometry.values, return_distance=True,
                                           all_matches=False)
        g["coast_km"] = dist / 1000.0
        if "edge" in _W:  # distance to the salt-water edge (swirs.salt), not the open coastline
            rp = g.geometry.representative_point()
            g["salt_km"] = _W["edge"].distance(rp.x.values, rp.y.values) / 1000.0
        else:
            g["salt_km"] = g["coast_km"]
        near = g[g.salt_km <= a.max_coast_km]
    else:
        near = g

    # distance bands on the central tile (from coastal patches anywhere in the block):
    # 30 m distance transform for bands <= --fine-max-m, 150 m above (error < ~110 m)
    zone = np.full((TILE_PX, TILE_PX), NODIST, np.uint16)
    ttr = Affine(RES, 0, x0, 0, -RES, y1)
    if len(near):
        nm = features.rasterize([(gm, 1) for gm in near.geometry.values], out_shape=ltype.shape,
                                transform=tr, dtype="uint8").astype(bool) & loss
        fine = [b for b in a.bands if b <= a.fine_max_m]
        coarse = [b for b in a.bands if b > a.fine_max_m]
        if fine:
            r = int(np.ceil(max(fine) / RES)) + 1
            lo, hi = pad * TILE_PX - r, (pad + 1) * TILE_PX + r
            d = edt(nm[lo:hi, lo:hi], r)[r:-r, r:-r] * RES
            for bnd in sorted(fine, reverse=True):
                zone[d <= bnd] = bnd
        if coarse:
            f = 5
            n = nm.shape[0] // f
            cm = nm.reshape(n, f, n, f).any(axis=(1, 3))
            dc = edt(cm, int(np.ceil(max(coarse) / (RES * f))) + 1) * RES * f
            dc = np.repeat(np.repeat(dc, f, 0), f, 1)[cs, cs]
            free = zone == NODIST
            for bnd in sorted(coarse, reverse=True):
                zone[free & (dc <= bnd)] = bnd
        zone[nm[cs, cs]] = 0
    persist = (c0c == PFO) & (lc == 0)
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
                # pixel count, majority change label and majority 2021 class of each piece
                pid = features.rasterize([(gm, i + 1) for i, gm in enumerate(c.geometry.values)],
                                         out_shape=(TILE_PX, TILE_PX), transform=ttr,
                                         dtype="int32")
                n_px, maj, cls = [], [], []
                for i in range(len(c)):
                    m = (pid == i + 1) & (tc > 0)
                    v = lc[m]
                    n_px.append(int(m.sum()))
                    maj.append(int(np.bincount(v).argmax()) if len(v) else 0)
                    w = c1c[m]
                    cls.append(int(np.bincount(w).argmax()) if len(w) else 0)
                c["n_px"], c["label"], c["class2021"], c["tile_id"] = n_px, maj, cls, tid
                c["loss_type"] = c.ltype.map(LOSS_TYPE)
                c = c[c.n_px > 0]
                out = c[["tile_id", "n_px", "loss_type", "label", "class2021", "coast_km", "salt_km",
                         "geometry"]]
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
    ap.add_argument("--salt-edge", help="salt-water edge folder (01f_salt_edge.py); the zone "
                    "limit is then measured to the edge, not the open coastline")
    ap.add_argument("--max-coast-km", type=float, default=20.0,
                    help="loss patches farther than this from the coastline do not form the "
                         "zone raster (all patches are still written, with coast_km)")
    ap.add_argument("--buffer-m", type=float, default=1000.0,
                    help="exposed-zone buffer, reported in the summary (default 1000 m)")
    ap.add_argument("--bands", default="250,500,1000,2000,5000,10000",
                    help="distance bands (m) written to the zone rasters")
    ap.add_argument("--fine-max-m", type=int, default=1000,
                    help="bands up to this use a 30 m distance transform, larger ones 150 m")
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--limit", type=int, help="first N tiles only (testing)")
    ap.add_argument("--no-rasters", dest="write_rasters", action="store_false")
    a = ap.parse_args()
    a.loss_labels = [int(v) for v in a.loss_labels.split(",")]
    a.bands = sorted(int(v) for v in a.bands.split(","))
    if int(a.buffer_m) not in a.bands:
        a.bands = sorted(set(a.bands) | {int(a.buffer_m)})
    a.pad = int(np.ceil(max(a.bands) / TILE_M))  # neighbour tiles read on each side
    out = Path(a.out)
    (out / "zone").mkdir(parents=True, exist_ok=True)

    ids = list(dict.fromkeys(i for f in a.tiles for i in pd.read_csv(f).tile_id))
    ids.sort(key=lambda v: (Tile.from_id(v).row, Tile.from_id(v).col))  # neighbours together
    if a.limit:
        ids = ids[:a.limit]
    print(f"{len(ids)} tiles; loss labels {a.loss_labels}, min patch {a.min_patch_px} px, "
          f"coast <= {a.max_coast_km} km, bands {a.bands} m", flush=True)
    rows, parts, t0 = [], [], time.time()
    with Pool(a.workers, initializer=_init, initargs=(a,)) as pool:
        for k, (r, p) in enumerate(pool.imap_unordered(do_tile, ids, chunksize=32), 1):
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

    km2 = lambda v: v * 900 / 1e6  # noqa: E731
    pfo = df.pfo96_px.sum()
    print(f"1996 PFO {km2(pfo):,.0f} km2; changed class by 2021:")
    nat = ["wetland", "water_shore", "upland_natural"]
    for gname in nat + ["developed", "agriculture"]:
        kind = "natural" if gname in nat else "anthropogenic"
        print(f"  {gname:<15} ({kind:<13}) {km2(df[f'lost_{gname}_px'].sum()):8,.0f} km2")
    print(f"kept loss (patches >= {a.min_patch_px} px): natural "
          f"{km2(df.kept_natural_px.sum()):,.0f} km2, anthropogenic "
          f"{km2(df.kept_anthropogenic_px.sum()):,.0f} km2")
    per = df.persist_px.sum()
    for bnd in a.bands:
        print(f"  persistent PFO within {bnd:>6} m of coastal loss: "
              f"{df[f'pfo_in_{bnd}m'].sum() / per:6.1%}")


if __name__ == "__main__":
    os.environ.setdefault("GDAL_CACHEMAX", "256")
    main()
