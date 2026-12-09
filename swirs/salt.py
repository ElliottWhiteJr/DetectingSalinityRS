"""Salt-water edge from C-CAP 1996 estuarine classes plus the open-ocean coastline.

C-CAP's estuarine classes follow Cowardin: tidal habitat with ocean-derived
salinity above 0.5 ppt. The edge is the union of

  * C-CAP 1996 estuarine forested (16), scrub-shrub (17), emergent (18) wetland and
    estuarine aquatic bed (23), in patches of at least `min_patch_px` pixels
    (8-connected), and
  * the open-ocean coastline (TIGER L4150 lines), rasterised.

Open water (class 21) is not split by salinity in C-CAP and river channels are
water too, so it is not part of the edge.

Two products, written by pipeline/01f_salt_edge.py into <dir>:
  edge60.npz      per grid tile, a 128 x 128 (60 m) mask of cells holding edge pixels,
                  dilated by one cell (so a flowline "touches" the edge within ~60-90 m)
  edge240.parquet x, y (EPSG:5070) of the centres of 240 m cells holding edge pixels,
                  for straight-line distances (error < ~170 m)
"""
from pathlib import Path

import numpy as np
import pandas as pd

from .grid import OFFSET, TILE_M, TILE_PX

ESTUARINE = (16, 17, 18, 23)
F60 = 2  # 30 m pixels per 60 m cell
N60 = TILE_PX // F60
F240 = 8
N240 = TILE_PX // F240


def _dilate(m):
    out = m.copy()
    out[1:] |= m[:-1]
    out[:-1] |= m[1:]
    o2 = out.copy()
    o2[:, 1:] |= out[:, :-1]
    o2[:, :-1] |= out[:, 1:]
    return o2


def coarse(mask, f):
    n = mask.shape[0] // f
    return mask.reshape(n, f, n, f).any(axis=(1, 3))


class SaltEdge:
    """Lookups on the edge products of 01f_salt_edge.py."""

    def __init__(self, d):
        d = Path(d)
        z = np.load(d / "edge60.npz")
        self.keys = {int(k): i for i, k in enumerate(z["keys"])}
        self.bits = z["bits"]  # (n_tiles, N60*N60/8) packed
        p = pd.read_parquet(d / "edge240.parquet")
        self.xy = p[["x", "y"]].to_numpy()
        self._tree = None

    @staticmethod
    def key(row, col):
        return int(row) * 100000 + int(col) + 50000

    def touch(self, x, y):
        """Bool array: is each point in a (dilated) 60 m edge cell?"""
        x, y = np.asarray(x, float), np.asarray(y, float)
        col = np.floor((x - OFFSET) / TILE_M).astype(int)
        row = np.floor((y - OFFSET) / TILE_M).astype(int)
        i = ((OFFSET + (row + 1) * TILE_M - y) // (TILE_M / N60)).astype(int).clip(0, N60 - 1)
        j = ((x - (OFFSET + col * TILE_M)) // (TILE_M / N60)).astype(int).clip(0, N60 - 1)
        k = row * 100000 + col + 50000
        out = np.zeros(len(x), bool)
        if not len(x):
            return out
        for kk, sel in pd.Series(np.arange(len(k))).groupby(k).indices.items():
            t = self.keys.get(int(kk))
            if t is None:
                continue
            m = np.unpackbits(self.bits[t])[:N60 * N60].reshape(N60, N60).astype(bool)
            out[sel] = m[i[sel], j[sel]]
        return out

    def distance(self, x, y, max_m=200000.0):
        """Straight-line distance (m) to the nearest edge cell centre (NaN beyond max_m)."""
        import shapely
        from shapely import STRtree

        if self._tree is None:
            self._pts = shapely.points(self.xy)
            self._tree = STRtree(self._pts)
        q = shapely.points(np.column_stack([x, y]))
        d = np.full(len(q), np.nan)
        (iq, _), dist = self._tree.query_nearest(q, max_distance=max_m, return_distance=True,
                                                 all_matches=False)
        d[iq] = dist
        return d
