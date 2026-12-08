"""Methods (workflow) figure in the style of White & Kaplan (2021), Fig. 3.

Top row, as in the manuscript, for one Landsat scene over a Suwannee well tile:
  A) Scene Acquisition   Landsat 8 C2 L2 true colour (Planetary Computer), red box = tile
  B) Cloud Filtering     QA_PIXEL fill/cloud/shadow/snow masked
  C) EVI Calculation     per-pixel EVI (OLI harmonised to ETM+)
  D) Iterate A-C         scenes stacked per decadal epoch (1986-2025)
Bottom row, basin-scale steps:
  E) Timeseries          EVI at an upstream (fresh) and a downstream (salty) well pixel with
                         the per-pixel harmonic fit (mean + amplitude + phase + trend)
  F) Phenometrics        fitted average year: growing-season peak (GS), dormant trough (DS)
  G) Controls            NHDPlus channel distance to the coast, C-CAP 1996 swamp, sampled
                         control (blue) and exposed (red) pixels, wells
  H) Distribution        median-EVI densities of controls vs exposed swamp (last epoch;
                         schematic until step 04 has run)

G and H use step-04 outputs (stats/pixel_groups.csv.gz) when present.

  python3 pipeline/figure_methods.py --run runs/v1 --out runs/v1/stats/manuscript/fig3_methods.png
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
from matplotlib.colors import ListedColormap  # noqa: E402
from matplotlib.patches import Polygon, Rectangle  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from swirs import landsat, nhd  # noqa: E402
from swirs.ccap import PFO, GridReader  # noqa: E402
from swirs.grid import CRS, RES, Tile  # noqa: E402
from swirs.metrics import harmonic_fit  # noqa: E402


UP, DOWN = "#0000FF", "#FF0000"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titleweight": "bold",
                     "axes.titlesize": 11})


def geobox_for(x0, y0, x1, y1):
    from odc.geo.geobox import GeoBox
    from affine import Affine
    from odc.geo import CRS as GCRS

    w, h = int(round((x1 - x0) / RES)), int(round((y1 - y0) / RES))
    return GeoBox((h, w), Affine(RES, 0, x0, 0, -RES, y1), GCRS(CRS))


def pick_scene(gb, years=("2018-01-01", "2023-12-31"), cc=(10, 45)):
    """Landsat 8 scene whose footprint contains the whole window, partly cloudy, near June."""
    from shapely.geometry import box as sbox, shape

    bb = gb.extent.to_crs("EPSG:4326").boundingbox
    win = sbox(*bb).buffer(0.02)
    items = landsat.search(tuple(bb), *years, max_cloud=cc[1])
    items = [i for i in items if i.properties.get("platform") == "landsat-8"
             and i.properties.get("eo:cloud_cover", 100) >= cc[0]
             and shape(i.geometry).contains(win)]
    if not items:
        raise SystemExit("no Landsat 8 scene covers the whole window; try --tile or other years")
    items.sort(key=lambda i: (abs(i.datetime.month - 6), -i.properties["eo:cloud_cover"]))
    return items


def load_scene(item, gb):
    import odc.stac

    it = landsat.fresh_sign([item])
    ds = odc.stac.load(it, bands=["red", "green", "blue", "nir08", "qa_pixel"], geobox=gb,
                       resampling="nearest")
    v = {k: ds[k].values[0] for k in ds.data_vars}
    refl = {k: landsat.reflectance(v[k]) for k in ("red", "green", "blue", "nir08")}
    return refl, v["qa_pixel"]


def pixel_series(x, y, start="2016-01-01", end="2025-12-31"):
    """EVI time series of the 3x3 pixels around (x, y) (median), with the harmonic fit."""
    t = Tile.containing(x, y)
    i, j = t.pixel(x, y)
    x0, _, _, y1 = t.bounds
    gb = geobox_for(x0 + (j - 1) * RES, y1 - (i + 2) * RES, x0 + (j + 2) * RES, y1 - (i - 1) * RES)
    bb = gb.extent.to_crs("EPSG:4326").boundingbox
    items = landsat.search(tuple(bb), start, end)
    times, cube = landsat.load_evi(items, gb, workers=16)
    e = np.nanmedian(cube.reshape(len(times), -1), axis=1)
    ok = np.isfinite(e)
    ty = landsat.decimal_years(times.values)
    coef, _ = harmonic_fit(ty[ok], e[ok][:, None])
    return times[ok], e[ok], dict(zip(("b0", "b1", "c", "s"), map(float, coef[0])))


def fit_curve(f, tdec):
    """Harmonic model of swirs.metrics.design: b0 + b1 t + c cos 2pi t + s sin 2pi t."""
    w = 2 * np.pi * tdec
    return f["b0"] + f["b1"] * tdec + f["c"] * np.cos(w) + f["s"] * np.sin(w)


def kde(v, xs):
    """Gaussian KDE with Silverman's bandwidth (as R density(bw = "nrd0"))."""
    v = np.asarray(v, float)
    sd = min(v.std(ddof=1), (np.percentile(v, 75) - np.percentile(v, 25)) / 1.34)
    bw = 0.9 * sd * len(v) ** -0.2
    return np.exp(-0.5 * ((xs[:, None] - v[None, :]) / bw) ** 2).sum(1) / (len(v) * bw * np.sqrt(2 * np.pi))


def panel_stack(ax, evi, cmap):
    """D) iterate: skewed copies of the EVI frame stacked by epoch."""
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")
    small = evi[::8, ::8]
    for k, lab in enumerate(["1986-95", "1996-05", "2006-15", "2016-25"]):
        dx, dy = 1.2 * k, 1.5 * k
        poly = np.array([[0.3 + dx, 1 + dy], [5.3 + dx, 1 + dy], [6.8 + dx, 3.2 + dy], [1.8 + dx, 3.2 + dy]])
        ax.add_patch(Polygon(poly, closed=True, fc="none", ec="black", lw=0.6, zorder=10 + k))
        h, w = small.shape
        X, Y = np.meshgrid(np.linspace(0, 1, w + 1), np.linspace(1, 0, h + 1))
        px = poly[0, 0] + X * (poly[1, 0] - poly[0, 0]) + Y * (poly[3, 0] - poly[0, 0])
        py = poly[0, 1] + Y * (poly[3, 1] - poly[0, 1])
        ax.pcolormesh(px, py, small, cmap=cmap, vmin=0, vmax=0.8, shading="flat", zorder=9 + k)
        ax.text(7.0 + dx, 2.1 + dy, lab, fontsize=7, va="center")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", default="runs/v1")
    ap.add_argument("--out", default=None)
    ap.add_argument("--tile", default="r101_c162", help="tile for the scene panels")
    ap.add_argument("--up-well", default="MS1")
    ap.add_argument("--down-well", default="T1W1")
    ap.add_argument("--wells", default="wells/out/wells.geojson")
    ap.add_argument("--ccap", default="data/ccap/conus_1996_ccap_landcover_20200311.tif")
    ap.add_argument("--nhd", default="data/nhdplus")
    ap.add_argument("--cache", default=None, help="npz cache of downloaded scene/series")
    a = ap.parse_args()
    run = Path(a.run)
    out = Path(a.out or run / "stats" / "manuscript" / "fig3_methods.png")
    out.parent.mkdir(parents=True, exist_ok=True)
    cache = Path(a.cache or out.with_suffix(".cache.npz"))

    tile = Tile.from_id(a.tile)
    x0, y0, x1, y1 = tile.bounds
    pad = 1.5 * (x1 - x0)
    gb = geobox_for(x0 - pad, y0 - pad, x1 + pad, y1 + pad)  # 4 x 4 tiles around the tile
    w = gpd.read_file(a.wells).to_crs(CRS)
    nm = w.columns[0]
    up = w[w[nm] == a.up_well].geometry.iloc[0]
    dn = w[w[nm] == a.down_well].geometry.iloc[0]

    scache = cache.with_name(cache.stem + "_scene.npz")
    tcache = cache.with_name(cache.stem + "_series.npz")
    if scache.exists():
        z = np.load(scache, allow_pickle=True)
        refl = z["refl"].item(); qa = z["qa"]; scene_id = str(z["scene"])
    else:
        for item in pick_scene(gb)[:6]:
            refl, qa = load_scene(item, gb)
            valid = np.isfinite(refl["red"]).mean()
            bad = ((qa & landsat.QA_BAD) != 0).mean()
            print("scene", item.id, item.properties["eo:cloud_cover"], f"valid {valid:.2f} masked {bad:.2f}")
            if valid > 0.98 and 0.08 < bad < 0.6:
                break
        scene_id = item.id
        np.savez_compressed(scache, refl=np.array(refl, dtype=object), qa=qa, scene=scene_id)
    if tcache.exists():
        z = np.load(tcache, allow_pickle=True)
        tu, eu, fu = pd.DatetimeIndex(z["tu"]), z["eu"], z["fu"].item()
        td, ed, fd = pd.DatetimeIndex(z["td"]), z["ed"], z["fd"].item()
    else:
        tu, eu, fu = pixel_series(up.x, up.y)
        td, ed, fd = pixel_series(dn.x, dn.y)
        np.savez_compressed(tcache, tu=tu.values, eu=eu, fu=np.array(fu, dtype=object),
                            td=td.values, ed=ed, fd=np.array(fd, dtype=object))

    fig = plt.figure(figsize=(12, 7.4))
    gs = fig.add_gridspec(2, 8, height_ratios=[1, 1.05], hspace=0.3, wspace=0.75)
    ext = (gb.extent.boundingbox.left, gb.extent.boundingbox.right, gb.extent.boundingbox.bottom,
           gb.extent.boundingbox.top)

    def box(ax):
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, ec="red", lw=1.6))
        ax.set_xticks([]); ax.set_yticks([])

    # A) true colour
    ax = fig.add_subplot(gs[0, 0:2])
    rgb = np.dstack([refl["red"], refl["green"], refl["blue"]])
    rgb = np.clip(rgb / np.nanpercentile(rgb, 98), 0, 1)
    ax.imshow(np.nan_to_num(rgb), extent=ext)
    box(ax); ax.set_title("A) Scene Acquisition")
    ax.text(0.02, 0.02, scene_id[:25], transform=ax.transAxes, fontsize=5.5, color="white")
    # B) QA mask
    bad = (qa & landsat.QA_BAD) != 0
    ax = fig.add_subplot(gs[0, 2:4])
    rgbm = rgb.copy(); rgbm[bad] = [0.6, 0.6, 0.6]
    ax.imshow(np.nan_to_num(rgbm), extent=ext)
    box(ax); ax.set_title("B) Cloud Filtering")
    ax.text(0.02, 0.02, f"{100 * bad.mean():.0f}% masked", transform=ax.transAxes, fontsize=7,
            color="black", bbox=dict(fc="white", ec="none", pad=1))
    # C) EVI (harmonised)
    h = {k: landsat.harmonise_oli(refl[k], k) for k in ("blue", "red", "nir08")}
    ev = landsat.evi(h["blue"], h["red"], h["nir08"], qa)
    cmap = plt.get_cmap("RdYlGn").copy(); cmap.set_bad("#9e9e9e")
    ax = fig.add_subplot(gs[0, 4:6])
    im = ax.imshow(np.ma.masked_invalid(ev), cmap=cmap, vmin=0, vmax=0.8, extent=ext)
    box(ax); ax.set_title("C) EVI Calculation")
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02); cb.set_label("EVI", fontsize=8)
    # D) iterate
    ax = fig.add_subplot(gs[0, 6:8])
    r0 = int(round((gb.extent.boundingbox.top - y1) / RES)); c0 = int(round((x0 - gb.extent.boundingbox.left) / RES))
    panel_stack(ax, ev[r0:r0 + 256, c0:c0 + 256], cmap)
    ax.set_title("D) Iterate A – C")
    ax.text(0.5, -0.02, "≈150–700 scenes per epoch", transform=ax.transAxes, ha="center", fontsize=7.5)

    # E) time series with harmonic fit
    ax = fig.add_subplot(gs[1, 0:3])
    for t, e, f, col, lab in ((tu, eu, fu, UP, f"Upstream ({a.up_well})"),
                              (td, ed, fd, DOWN, f"Downstream ({a.down_well})")):
        ty = landsat.decimal_years(t.values)
        ax.plot(t, e, "o", ms=2.2, color=col, alpha=0.45, mec="none")
        tt = np.linspace(ty.min(), ty.max(), 1500)
        dates = pd.Timestamp("2000-01-01") + pd.to_timedelta(tt * 365.25, unit="D")
        ax.plot(dates, fit_curve(f, tt), color=col, lw=2.0, label=lab)
    ax.set_ylim(0, 1); ax.set_ylabel("EVI"); ax.set_xlabel("Date")
    import matplotlib.dates as mdates
    ax.xaxis.set_major_locator(mdates.YearLocator(2)); ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax.set_title("E) Timeseries + harmonic fit (2016–2025)")
    ax.legend(loc="upper left", frameon=False, fontsize=8)
    ax.text(0.99, 0.04, "EVI = b₀ + b₁t + c cos 2πt + s sin 2πt",
            transform=ax.transAxes, ha="right", fontsize=8)

    # F) fitted average year with GS peak / DS trough
    ax = fig.add_subplot(gs[1, 3:5])
    doy = np.linspace(0, 1, 366)
    for f, col in ((fu, UP), (fd, DOWN)):
        yv = fit_curve(f, 2021.0 - 2000 + doy)  # mid-epoch year
        ax.plot(doy * 12 + 0.5, yv, color=col, lw=2.4)
        k1, k2 = np.argmax(yv), np.argmin(yv)
        ax.plot(doy[k1] * 12 + 0.5, yv[k1], "^", color=col, ms=7)
        ax.plot(doy[k2] * 12 + 0.5, yv[k2], "v", color=col, ms=7)
        ax.annotate("", xy=(doy[k1] * 12 + 0.5, yv[k2]), xytext=(doy[k1] * 12 + 0.5, yv[k1]),
                    arrowprops=dict(arrowstyle="<->", color=col, lw=1))
    ax.set_xlim(0.5, 12.5); ax.set_ylim(0, 0.8); ax.set_xlabel("Month"); ax.set_ylabel("EVI")
    ax.set_xticks([1, 3, 5, 7, 9, 11])
    ax.set_title("F) Phenometrics")
    ax.text(0.03, 0.96, "▲ GS peak   ▼ DS trough\n↕ amplitude; GS:DS ratio",
            transform=ax.transAxes, va="top", fontsize=7.5)

    # G) controls along the channel / H) distribution
    grp = None
    pg = run / "stats" / "pixel_groups.csv.gz"
    if pg.exists():
        grp = pd.read_csv(pg, dtype={"huc8": str})
        if "x" not in grp:
            grp = None
    axg = fig.add_subplot(gs[1, 5:7])
    # larger window around the lower Suwannee
    gx0, gy0, gx1, gy1 = min(up.x, dn.x) - 25000, min(up.y, dn.y) - 15000, max(up.x, dn.x) + 25000, \
        max(up.y, dn.y) + 45000
    fl = nhd.load_flowlines(a.nhd, [nhd_hu4 for nhd_hu4 in ["0311"]])
    fl = fl.cx[gx0:gx1, gy0:gy1]
    with GridReader([a.ccap]) as rd:
        tl = [Tile(r, c) for r in range(Tile.containing(gx0, gy0).row, Tile.containing(gx0, gy1).row + 1)
              for c in range(Tile.containing(gx0, gy0).col, Tile.containing(gx1, gy0).col + 1)]
        rows = sorted({t.row for t in tl}, reverse=True); cols = sorted({t.col for t in tl})
        mos = np.vstack([np.hstack([rd.read(Tile(r, c))[::4, ::4] == PFO for c in cols]) for r in rows])
    mx0 = Tile(rows[0], cols[0]).bounds[0]; my1 = Tile(rows[0], cols[0]).bounds[3]
    mext = (mx0, mx0 + len(cols) * 256 * RES, my1 - len(rows) * 256 * RES, my1)
    axg.imshow(np.ma.masked_where(~mos, mos), extent=mext, cmap=ListedColormap(["#b9d8a6"]), interpolation="nearest")
    big = fl[fl.streamorde >= 3]
    sm = (big.pathlength + big.outlet_coast_km.fillna(0))
    big.assign(ck=sm).plot(ax=axg, column="ck", cmap="viridis", vmin=0, vmax=120, linewidth=1.0, legend=False)
    if grp is not None:
        g = grp[grp.epoch == grp.epoch.max()]
        g = g[(g.x > gx0) & (g.x < gx1) & (g.y > gy0) & (g.y < gy1)]
        for gname, col, ms in (("intermediate", "#8c8c8c", 2), ("control", UP, 4), ("exposed", DOWN, 4)):
            s = g[g.group == gname] if gname != "control" else g[g.ctrl1 | g.ctrl6]
            axg.plot(s.x, s.y, "o", ms=ms * 0.6, color=col, mec="none", alpha=0.8)
    ww = w[(w.geometry.x > gx0) & (w.geometry.x < gx1) & (w.geometry.y > gy0) & (w.geometry.y < gy1)]
    axg.plot(ww.geometry.x, ww.geometry.y, "k^", ms=5)
    axg.set_xlim(gx0, gx1); axg.set_ylim(gy0, gy1); axg.set_xticks([]); axg.set_yticks([])
    axg.set_xlabel(""); axg.set_ylabel("")
    axg.set_aspect("equal")
    sc = plt.cm.ScalarMappable(cmap="viridis", norm=plt.Normalize(0, 120))
    cb = fig.colorbar(sc, ax=axg, orientation="horizontal", fraction=0.05, pad=0.03)
    cb.set_label("channel distance to coast (km)", fontsize=7); cb.ax.tick_params(labelsize=7)
    axg.set_title("G) River controls")
    axg.text(0.02, 0.02, "● control  ● exposed  ▲ well\n(green: 1996 swamp)", transform=axg.transAxes,
             fontsize=6.5, bbox=dict(fc="white", ec="none", pad=1))

    # H) distribution of median EVI, controls vs exposed (last epoch), as in Fig. 3F / 6C
    axh = fig.add_subplot(gs[1, 7])
    if grp is not None:
        g = grp[grp.epoch == grp.epoch.max()]
        xs = np.linspace(0, 0.8, 300)
        for sel, col in ((g.ctrl1 | g.ctrl6, UP), (g.group == "exposed", DOWN)):
            v = g.loc[sel, "p50"].dropna().values
            if len(v) > 5:
                axh.plot(xs, kde(v, xs), color=col, lw=2.4)
                axh.axvline(np.median(v), color=col, ls="--", lw=2)
        axh.set_xlim(0, 0.8); axh.set_xlabel("median EVI"); axh.set_ylabel("Density")
    else:
        xs = np.linspace(0, 1, 300)
        yb = np.exp(-((xs - 0.3) / 0.1) ** 2) + np.exp(-((xs - 0.7) / 0.1) ** 2)
        axh.plot(xs, yb, color="#203f9a", lw=2.4); axh.axvline(0.5, color="red", ls="--", lw=2)
        axh.set_yticks([]); axh.set_xticks([0, 1]); axh.set_xlabel("EVI"); axh.set_ylabel("Density")
    axh.set_title("H) Distribution")

    fig.savefig(out, dpi=300, bbox_inches="tight")
    print("->", out)
    return out


if __name__ == "__main__":
    main()
