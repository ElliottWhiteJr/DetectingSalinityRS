#!/usr/bin/env python3
"""Study-area map (manuscript Fig. 1/S1 analogue).

A) Gulf and Atlantic domain: study HUC8 basins, 7.68-km processing tiles shaded by
   coastal floodplain swamp (CFS = C-CAP 1996 palustrine forest) cover, well tiles,
   upstream control tiles and the inset boxes.
B-D) Well regions: C-CAP 1996 PFO that persisted to 2021 vs. was lost, NHDPlus HR
   flowlines (stream order >= 3), well and upstream tile outlines, and the wells
   coloured by median porewater salinity.

    python3 pipeline/figure_study_area.py --run runs/v1 --out runs/v1/stats/manuscript/fig1_study_area.png
"""
import argparse
import sys
from pathlib import Path

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import rasterio  # noqa: E402
from matplotlib.collections import PatchCollection  # noqa: E402
from matplotlib.colors import ListedColormap, LogNorm  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402
from rasterio.enums import Resampling  # noqa: E402
from rasterio.windows import from_bounds  # noqa: E402
from shapely.geometry import box  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from swirs.ccap import PFO  # noqa: E402
from swirs.grid import CRS  # noqa: E402

TILE_PX = 256 * 256
# inset definitions: label, title, well regions, NHD HU4s
INSETS = [
    ("B", "Big Bend and Suwannee River, FL", ["Florida/Big Bend", "Florida/Suwannee River"], ["0311", "0312"]),
    ("C", "Barataria Basin, LA", ["Louisiana"], ["0809"]),
    ("D", "Neches River, TX", ["Texas"], ["1202"]),
]


def tile_boxes(df):
    return [Rectangle((r.xmin, r.ymin), r.xmax - r.xmin, r.ymax - r.ymin) for r in df.itertuples()]


def ccap_window(path, bounds, res):
    with rasterio.open(path) as src:
        win = from_bounds(*bounds, transform=src.transform)
        h = int(round((bounds[3] - bounds[1]) / res))
        w = int(round((bounds[2] - bounds[0]) / res))
        return src.read(1, window=win, out_shape=(h, w), resampling=Resampling.nearest, boundless=True)


def scalebar(ax, km, loc=(0.05, 0.06)):
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    x = x0 + loc[0] * (x1 - x0)
    y = y0 + loc[1] * (y1 - y0)
    ax.plot([x, x + km * 1000], [y, y], color="k", lw=2.5, solid_capstyle="butt", zorder=10)
    ax.text(x + km * 500, y + 0.015 * (y1 - y0), f"{km:g} km", ha="center", va="bottom", fontsize=7, zorder=10,
            bbox=dict(fc="white", ec="none", alpha=0.75, pad=0.6))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", default="runs/v1")
    ap.add_argument("--out", required=True)
    ap.add_argument("--huc8", default="data/wbd_hu8.gpkg")
    ap.add_argument("--states", default="data/raw/census/cb_2023_us_state_20m.zip")
    ap.add_argument("--coast", default="data/coastline_gulf_atlantic.gpkg")
    ap.add_argument("--wells", default="wells/out/wells.geojson")
    ap.add_argument("--nhd", default="data/nhdplus")
    ap.add_argument("--ccap", default="data/ccap/conus_1996_ccap_landcover_20200311.tif")
    ap.add_argument("--ccap-later", default="data/ccap/conus_2021_ccap_landcover_20241217.tif")
    ap.add_argument("--pad-km", type=float, default=25)
    ap.add_argument("--res", type=float, default=90, help="inset raster resolution (m)")
    a = ap.parse_args()
    run = Path(a.run)

    huc8 = gpd.read_file(a.huc8).to_crs(CRS)
    states = gpd.read_file(a.states).to_crs(CRS)
    coast = gpd.read_file(a.coast).to_crs(CRS)
    wells = gpd.read_file(a.wells).to_crs(CRS)
    tiles = pd.read_csv(run / "tiles.csv")
    wt = pd.read_csv(run / "tiles_wells.csv")
    ut = pd.read_csv(run / "tiles_upstream.csv")

    plt.rcParams.update({"font.family": "sans-serif", "font.size": 8})
    fig = plt.figure(figsize=(7.5, 7.7))
    gsp = fig.add_gridspec(3, 3, hspace=0.16, wspace=0.06, left=0.015, right=0.985, top=0.965, bottom=0.01)

    # ---------------------------------------------------------------- A) domain
    ax = fig.add_subplot(gsp[0:2, 0:2])
    xmin, ymin, xmax, ymax = huc8.total_bounds
    pad = 60_000
    ext = (xmin - pad, ymin - pad, xmax + pad, ymax + pad)
    states.clip(box(*ext)).plot(ax=ax, color="#f2f2f2", edgecolor="#9a9a9a", lw=0.4)
    huc8.plot(ax=ax, color="#dde8f3", edgecolor="#b5c7da", lw=0.25)
    frac = (tiles.n_cfs / TILE_PX).clip(lower=1e-3)
    pc = PatchCollection(tile_boxes(tiles), cmap="YlGn", norm=LogNorm(1e-3, 1), lw=0)
    pc.set_array(frac.values)
    ax.add_collection(pc)
    ax.add_collection(PatchCollection(tile_boxes(ut), facecolor="none", edgecolor="#0000FF", lw=0.8))
    ax.add_collection(PatchCollection(tile_boxes(wt), facecolor="none", edgecolor="#FF0000", lw=0.8))
    ax.set_xlim(ext[0], ext[2])
    ax.set_ylim(ext[1], ext[3])
    ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel(""); ax.set_ylabel("")
    ax.set_title("A) Gulf and Atlantic coastal basins", loc="left", fontsize=10)
    cax = ax.inset_axes([0.36, 0.10, 0.3, 0.03])
    cb = fig.colorbar(pc, cax=cax, orientation="horizontal")
    cb.set_label("Swamp (CFS) cover per 7.7-km tile, 1996", fontsize=7)
    cb.ax.tick_params(labelsize=6)
    cb.set_ticks([1e-3, 1e-2, 1e-1, 1]); cb.set_ticklabels(["<0.1%", "1%", "10%", "100%"])
    ax.legend(handles=[Patch(fc="#dde8f3", ec="#b5c7da", label=f"Study HUC8 basins (n = {len(huc8)})"),
                       Patch(fc="none", ec="#FF0000", label=f"Well tiles (n = {len(wt)})"),
                       Patch(fc="none", ec="#0000FF", label=f"Upstream control tiles (n = {len(ut)})")],
              loc="upper left", fontsize=7, frameon=True, framealpha=0.9, edgecolor="none")
    scalebar(ax, 300, loc=(0.8, 0.05))

    # ---------------------------------------------------------------- insets
    pfo_cmap = ListedColormap(["#1b7837", "#e08214"])
    sal_norm = LogNorm(0.1, 10)
    sal_cmap = plt.get_cmap("plasma")
    sc = None
    for k, (lab, title, regions, hu4s) in enumerate(INSETS):
        wsub = wells[wells.region.isin(regions)]
        tsub = wt[[any(wsub.intersects(box(r.xmin, r.ymin, r.xmax, r.ymax))) for r in wt.itertuples()]]
        bx = [tsub.xmin.min(), tsub.ymin.min(), tsub.xmax.max(), tsub.ymax.max()]
        p = a.pad_km * 1000
        bx = [bx[0] - p, bx[1] - p, bx[2] + p, bx[3] + p]
        # square-ish window
        w, h = bx[2] - bx[0], bx[3] - bx[1]
        s = max(w, h)
        cx, cy = (bx[0] + bx[2]) / 2, (bx[1] + bx[3]) / 2
        bx = [cx - s / 2, cy - s / 2, cx + s / 2, cy + s / 2]
        Bb = box(*bx)

        # inset box on A
        ax.add_patch(Rectangle((bx[0], bx[1]), s, s, fill=False, ec="k", lw=0.9, zorder=8))
        ax.text(bx[0], bx[3], lab, ha="right", va="bottom", fontsize=9, fontweight="bold", zorder=8)

        axi = fig.add_subplot(gsp[k, 2])
        c0 = ccap_window(a.ccap, bx, a.res)
        c1 = ccap_window(a.ccap_later, bx, a.res)
        m = np.full(c0.shape, np.nan)
        m[c0 == PFO] = 0
        m[(c0 == PFO) & (c1 != PFO)] = 1
        states.clip(Bb).plot(ax=axi, color="#f2f2f2", edgecolor="#9a9a9a", lw=0.4)
        axi.imshow(m, extent=(bx[0], bx[2], bx[1], bx[3]), cmap=pfo_cmap, vmin=0, vmax=1,
                   interpolation="nearest", zorder=2)
        coast.clip(Bb).plot(ax=axi, color="#555555", lw=0.4, zorder=3)
        for hu in hu4s:
            f = Path(a.nhd) / f"flowlines_{hu}.gpkg"
            if f.exists():
                fl = gpd.read_file(f, bbox=tuple(gpd.GeoSeries([Bb], crs=CRS).to_crs(
                    gpd.read_file(f, rows=1).crs).total_bounds))
                fl = fl.to_crs(CRS)
                if "streamorde" in fl:
                    fl = fl[fl.streamorde >= 3]
                    fl.plot(ax=axi, color="#3a7bd5", lw=(fl.streamorde - 2).clip(upper=5) * 0.35, zorder=4)
        usub = ut[[Bb.intersects(box(r.xmin, r.ymin, r.xmax, r.ymax)) for r in ut.itertuples()]]
        axi.add_collection(PatchCollection(tile_boxes(usub), facecolor="none", edgecolor="#0000FF", lw=1.0, zorder=5))
        axi.add_collection(PatchCollection(tile_boxes(tsub), facecolor="none", edgecolor="#FF0000", lw=1.0, zorder=5))
        sc = axi.scatter(wsub.geometry.x, wsub.geometry.y, c=wsub.sal_median.clip(0.1, 10), cmap=sal_cmap,
                         norm=sal_norm, s=28, edgecolor="k", lw=0.5, zorder=7)
        axi.set_xlim(bx[0], bx[2]); axi.set_ylim(bx[1], bx[3]); axi.set_aspect("equal")
        axi.set_xticks([]); axi.set_yticks([]); axi.set_xlabel(""); axi.set_ylabel("")
        axi.set_title(f"{lab}) {title}", loc="left", fontsize=8.5)
        scalebar(axi, 20 if s < 150_000 else 50)

    # shared legend for insets
    lax = fig.add_subplot(gsp[2, 0:2]); lax.axis("off")
    lax.legend(handles=[Patch(fc="#1b7837", label="Swamp forest 1996, persisted to 2021"),
                        Patch(fc="#e08214", label="Swamp forest 1996, lost by 2021"),
                        Line2D([], [], color="#3a7bd5", lw=1.2, label="Rivers (NHDPlus HR, order ≥ 3)"),
                        Patch(fc="none", ec="#FF0000", label="Well tile"),
                        Patch(fc="none", ec="#0000FF", label="Upstream control tile")],
               loc="upper left", bbox_to_anchor=(0.0, 1.12), ncol=2, fontsize=7.5, frameon=False,
               title="B–D", title_fontsize=7.5, alignment="left")
    pos = lax.get_position()
    sax = fig.add_axes([pos.x0 + 0.02, pos.y0 + pos.height * 0.45, 0.35, 0.018])
    cb2 = fig.colorbar(sc, cax=sax, orientation="horizontal")
    cb2.set_label("Well median porewater salinity, 2015–18 (ppt)", fontsize=7)
    cb2.set_ticks([0.1, 0.3, 1, 3, 10]); cb2.set_ticklabels(["≤0.1", "0.3", "1", "3", "≥10"])
    cb2.ax.tick_params(labelsize=6)

    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=300)
    print(f"-> {out}")


if __name__ == "__main__":
    main()
