"""Process one grid tile: EVI time series -> phenometric GeoTIFFs per epoch."""
from pathlib import Path

import numpy as np
import rasterio
from rasterio.transform import from_origin

from .ccap import NODATA_LABEL, PFO, change_label
from .grid import CRS, RES, TILE_PX, Tile
from .landsat import decimal_years
from .metrics import METRICS, epoch_metrics

EPOCHS = [(1986, 1995), (1996, 2005), (2006, 2015), (2016, 2025)]


def tile_paths(out_dir, tile: Tile, epochs=EPOCHS):
    d = Path(out_dir) / "tiles" / tile.id
    return d, {e: d / f"{tile.id}_{e[0]}_{e[1]}.tif" for e in epochs}, d / f"{tile.id}_mask.tif"


def _profile(tile, count, dtype, nodata):
    x0, _, _, y1 = tile.bounds
    return dict(driver="GTiff", width=TILE_PX, height=TILE_PX, count=count, dtype=dtype,
                crs=CRS, transform=from_origin(x0, y1, RES, RES), nodata=nodata,
                compress="deflate", predictor=2 if dtype != "float32" else 3, tiled=True,
                blockxsize=256, blockysize=256)


def write_mask(path, tile, cfs, label):
    with rasterio.open(path, "w", **_profile(tile, 2, "uint8", NODATA_LABEL)) as dst:
        dst.write(np.where(cfs, 1, 0).astype("uint8"), 1)
        dst.write(label, 2)
        dst.set_band_description(1, "cfs_mask")
        dst.set_band_description(2, "ccap_change_label")


EXTRA = ["flood_frac", "nobs_clear"]  # written when the water screen is on


def write_metrics(path, tile, m: dict, pix):
    names = METRICS + [k for k in EXTRA if k in m]
    with rasterio.open(path, "w", **_profile(tile, len(names), "float32", np.nan)) as dst:
        for b, k in enumerate(names, 1):
            band = np.full((TILE_PX, TILE_PX), np.nan, "float32")
            band[pix] = m[k]
            dst.write(band, b)
            dst.set_band_description(b, k)


def process_tile(tile: Tile, out_dir, ccap0, ccap1=None, all_pixels=False, epochs=EPOCHS,
                 search_fn=None, load_fn=None, min_obs=20, workers=8, overwrite=False,
                 water=False, mndwi_thr=None):
    """Compute phenometrics for one tile.

    ccap0 / ccap1: swirs.ccap.GridReader for the baseline (1996) and end-point (2021) C-CAP.
    all_pixels: compute every pixel, not just CFS (used for tiles with wells).
    search_fn(bbox_lonlat, start, end) -> items; load_fn(items, geobox) -> (times, evi),
    or (times, evi, water_flag) when water=True.
    water: drop surface-water observations (QA water bit or MNDWI > mndwi_thr) from EVI and
    write flood_frac (share of clear observations flagged as water) and nobs_clear per epoch.
    Returns a dict of what was done.
    """
    from . import landsat
    from .landsat import load_evi, search

    if mndwi_thr is not None:
        landsat.MNDWI_THR = mndwi_thr
    search_fn = search_fn or search
    stats = {"water_screen": bool(water), "mndwi_thr": landsat.MNDWI_THR} if water else {}
    load_fn = load_fn or (lambda items, gb: load_evi(items, gb, workers=workers, stats=stats,
                                                     water=water))
    d, epoch_paths, mask_path = tile_paths(out_dir, tile, epochs)
    todo = [e for e in epochs if overwrite or not epoch_paths[e].exists()]
    if not todo:
        return {"tile": tile.id, "status": "exists"}
    d.mkdir(parents=True, exist_ok=True)

    c0 = ccap0.read(tile)
    c1 = ccap1.read(tile) if ccap1 else np.zeros_like(c0)
    cfs = c0 == PFO
    label = change_label(c0, c1) if ccap1 else np.full(c0.shape, NODATA_LABEL, "uint8")
    write_mask(mask_path, tile, cfs, label)
    pix = np.ones_like(cfs) if all_pixels else cfs
    if not pix.any():
        return {"tile": tile.id, "status": "no_cfs"}

    gb = tile.geobox()
    bbox_ll = gb.extent.to_crs("EPSG:4326").boundingbox
    items = search_fn(tuple(bbox_ll), f"{epochs[0][0]}-01-01", f"{epochs[-1][1]}-12-31")
    done = {}
    for y0, y1 in todo:
        sub = [i for i in items if y0 <= _year(i) <= y1]
        r = load_fn(sub, gb)
        times, cube = r[0], r[1]
        if len(times) == 0:
            done[(y0, y1)] = 0
            continue
        t = decimal_years(times.values)
        y = cube[:, pix].astype("float64")
        extra = {}
        if water:
            w = r[2][:, pix]
            clear = np.isfinite(y)
            n_clear = clear.sum(0)
            with np.errstate(divide="ignore", invalid="ignore"):
                extra["flood_frac"] = np.where(n_clear > 0, (w & clear).sum(0) / n_clear, np.nan)
            extra["nobs_clear"] = n_clear.astype("float64")
            y[w] = np.nan
        m = epoch_metrics(t, y, t_mid=(y0 + y1 + 1) / 2 - 2000, min_obs=min_obs)
        m.update(extra)
        write_metrics(epoch_paths[(y0, y1)], tile, m, pix)
        done[(y0, y1)] = len(times)
    return {"tile": tile.id, "status": "ok", "n_pixels": int(pix.sum()), "scenes": done, **stats}


def _year(item):
    dt = item.datetime or item.properties.get("datetime")
    return dt.year if hasattr(dt, "year") else int(str(dt)[:4])
