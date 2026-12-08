"""Fixed processing grid: 256 x 256 px tiles of 30 m on CONUS Albers (EPSG:5070).

Tile (row, col) covers x in [OFFSET + col*TILE_M, OFFSET + (col+1)*TILE_M)
(same for y with row). OFFSET = 15 m puts pixel edges on the NOAA C-CAP and
Landsat ARD grids (edges at 15 m mod 30 m), so C-CAP is read without
resampling. Every tile is pixel-aligned with every other.
"""
import math
from dataclasses import dataclass

CRS = "EPSG:5070"
RES = 30.0
TILE_PX = 256
TILE_M = RES * TILE_PX  # 7680 m
OFFSET = 15.0  # grid origin (m) in x and y


@dataclass(frozen=True)
class Tile:
    row: int
    col: int

    @property
    def id(self) -> str:
        return f"r{self.row}_c{self.col}"

    @property
    def bounds(self):
        """(xmin, ymin, xmax, ymax) in EPSG:5070 metres."""
        x0, y0 = OFFSET + self.col * TILE_M, OFFSET + self.row * TILE_M
        return (x0, y0, x0 + TILE_M, y0 + TILE_M)

    @classmethod
    def from_id(cls, tid: str) -> "Tile":
        r, c = tid.split("_")
        return cls(int(r[1:]), int(c[1:]))

    @classmethod
    def containing(cls, x: float, y: float) -> "Tile":
        return cls(math.floor((y - OFFSET) / TILE_M), math.floor((x - OFFSET) / TILE_M))

    def pixel(self, x: float, y: float):
        """(i_row, j_col) of the pixel holding (x, y) inside this tile."""
        x0, _, _, y1 = self.bounds
        return int((y1 - y) // RES), int((x - x0) // RES)

    def geobox(self):
        """Exact 256 x 256 odc-geo GeoBox (from_bbox would snap to a 257-px box)."""
        from affine import Affine
        from odc.geo.geobox import GeoBox

        x0, _, _, y1 = self.bounds
        return GeoBox((TILE_PX, TILE_PX), Affine(RES, 0, x0, 0, -RES, y1), CRS)


def snap_bounds(bounds):
    """Expand (xmin, ymin, xmax, ymax) outwards to whole tiles."""
    xmin, ymin, xmax, ymax = bounds
    def lo(v):
        return OFFSET + math.floor((v - OFFSET) / TILE_M) * TILE_M

    def hi(v):
        return OFFSET + math.ceil((v - OFFSET) / TILE_M) * TILE_M

    return lo(xmin), lo(ymin), hi(xmax), hi(ymax)
