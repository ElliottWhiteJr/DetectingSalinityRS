"""NOAA C-CAP land cover -> coastal floodplain swamp (CFS) mask and change labels.

C-CAP regional rasters (30 m, Albers) are read through a WarpedVRT that puts
them exactly on the processing grid (swirs.grid), so any number of regional
files can be passed and tiles are read window-by-window without mosaicking
the whole coast into memory.
"""
from contextlib import ExitStack

import numpy as np
import rasterio
from rasterio.enums import Resampling
from rasterio.transform import from_origin
from rasterio.vrt import WarpedVRT
from rasterio.warp import transform_bounds
from rasterio.windows import from_bounds

from .grid import CRS, OFFSET, RES, Tile, snap_bounds

# C-CAP classes
PFO = 13  # Palustrine Forested Wetland  -> CFS
PSS, PEM = 14, 15  # palustrine scrub-shrub, emergent
EFO, ESS, EEM = 16, 17, 18  # estuarine forested (mangrove), scrub-shrub, emergent
SHORE, BARE, WATER = 19, 20, 21
DEVELOPED = (2, 3, 4, 5)

# Change label (1996 PFO pixel -> class at the end point, 2021 by default)
LABELS = {
    0: "persistent_pfo",
    1: "to_scrub_shrub",  # often the ghost-forest / transitional stage
    2: "to_marsh",
    3: "to_water_or_shore",
    4: "to_other",  # development, agriculture, upland, etc.
}
NODATA_LABEL = 255


def change_label(c0: np.ndarray, c1: np.ndarray) -> np.ndarray:
    """Label for pixels that were PFO in c0 (others = NODATA_LABEL)."""
    out = np.full(c0.shape, NODATA_LABEL, np.uint8)
    pfo = c0 == PFO
    out[pfo] = 4
    out[pfo & (c1 == PFO)] = 0
    out[pfo & np.isin(c1, (PSS, ESS))] = 1
    out[pfo & np.isin(c1, (PEM, EEM))] = 2
    out[pfo & np.isin(c1, (SHORE, WATER))] = 3
    out[pfo & (c1 == 0)] = NODATA_LABEL  # outside later raster
    return out


def aligned_vrt(src, resampling=Resampling.nearest):
    """WarpedVRT of `src` on the processing grid, padded to whole tiles."""
    b = snap_bounds(transform_bounds(src.crs, CRS, *src.bounds))
    width, height = int(round((b[2] - b[0]) / RES)), int(round((b[3] - b[1]) / RES))
    nodata = src.nodata
    if nodata is None:  # C-CAP uses 0 = background; for float rasters (DEM) use NaN
        nodata = float("nan") if np.dtype(src.dtypes[0]).kind == "f" else 0
    return WarpedVRT(
        src, crs=CRS, transform=from_origin(b[0], b[3], RES, RES), width=width, height=height,
        resampling=resampling, nodata=nodata,
    )


class GridReader:
    """Read any set of rasters onto a tile of the processing grid.

    The first raster with valid data at a pixel wins (regional C-CAP files
    do not overlap much; order them as you prefer).
    """

    def __init__(self, paths, resampling=Resampling.nearest, dtype=None):
        self._stack = ExitStack()
        self.vrts = []
        for p in paths or []:
            src = self._stack.enter_context(rasterio.open(p))
            self.vrts.append(self._stack.enter_context(aligned_vrt(src, resampling)))
        self.dtype = dtype

    def __bool__(self):
        return bool(self.vrts)

    def close(self):
        self._stack.close()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def read(self, tile: Tile, fill=0):
        from .grid import TILE_PX

        dtype = self.dtype or (self.vrts[0].dtypes[0] if self.vrts else "uint8")
        out = np.full((TILE_PX, TILE_PX), fill, dtype=dtype)
        filled = np.zeros(out.shape, bool)
        for v in self.vrts:
            win = from_bounds(*tile.bounds, transform=v.transform).round_offsets().round_lengths()
            if win.col_off >= v.width or win.row_off >= v.height or win.col_off + win.width <= 0 \
                    or win.row_off + win.height <= 0:
                continue
            a = v.read(1, window=win)  # VRT is snapped to whole tiles: window is inside
            valid = ~filled & np.isfinite(a)
            if v.nodata is not None and np.isfinite(v.nodata):
                valid &= a != v.nodata
            out[valid] = a[valid]
            filled |= valid
        return out

    def iter_tiles(self):
        """Yield every grid tile that intersects any raster."""
        seen = set()
        from .grid import TILE_M

        for v in self.vrts:
            x0, y1 = v.transform.c, v.transform.f
            ncol, nrow = v.width * RES / TILE_M, v.height * RES / TILE_M
            c0, r1 = int(round((x0 - OFFSET) / TILE_M)), int(round((y1 - OFFSET) / TILE_M))
            for r in range(r1 - int(nrow), r1):
                for c in range(c0, c0 + int(ncol)):
                    if (r, c) not in seen:
                        seen.add((r, c))
                        yield Tile(r, c)
