"""Fixed processing grid: 256 x 256 px tiles of 30 m on CONUS Albers (EPSG:5070).

Tile (row, col) covers x in [col*TILE_M, (col+1)*TILE_M) and
y in [row*TILE_M, (row+1)*TILE_M). Every tile is pixel-aligned with every
other, so outputs can be mosaicked without resampling.
"""
import math
from dataclasses import dataclass

CRS = "EPSG:5070"
RES = 30.0
TILE_PX = 256
TILE_M = RES * TILE_PX  # 7680 m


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
        x0, y0 = self.col * TILE_M, self.row * TILE_M
        return (x0, y0, x0 + TILE_M, y0 + TILE_M)

    @classmethod
    def from_id(cls, tid: str) -> "Tile":
        r, c = tid.split("_")
        return cls(int(r[1:]), int(c[1:]))

    @classmethod
    def containing(cls, x: float, y: float) -> "Tile":
        return cls(math.floor(y / TILE_M), math.floor(x / TILE_M))

    def pixel(self, x: float, y: float):
        """(i_row, j_col) of the pixel holding (x, y) inside this tile."""
        x0, _, _, y1 = self.bounds
        return int((y1 - y) // RES), int((x - x0) // RES)

    def geobox(self):
        from odc.geo.geobox import GeoBox

        return GeoBox.from_bbox(self.bounds, crs=CRS, resolution=RES)


def snap_bounds(bounds):
    """Expand (xmin, ymin, xmax, ymax) outwards to whole tiles."""
    xmin, ymin, xmax, ymax = bounds
    return (
        math.floor(xmin / TILE_M) * TILE_M,
        math.floor(ymin / TILE_M) * TILE_M,
        math.ceil(xmax / TILE_M) * TILE_M,
        math.ceil(ymax / TILE_M) * TILE_M,
    )
