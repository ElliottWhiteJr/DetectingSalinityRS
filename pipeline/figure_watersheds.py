#!/usr/bin/env python3
"""Map of the coastal watersheds (CONUS Atlantic, Gulf and Pacific) from 01a_coastal_watersheds.py.

A) Coastal HU4s coloured by coast, with build status: pilot HU4s (Landsat tiles) outlined
   in black, HU4s with NHDPlus channel tables hatched, HU4 codes labelled.
B) Coastal HUC8s shaded by C-CAP 1996 palustrine forested wetland (PFO) in the candidate
   tiles, with HU4 outlines.
C) PFO, coastal HU4s and HUC8s by coast.

    python3 pipeline/figure_watersheds.py --ws data/coastal_watersheds.gpkg \\
        --states data/raw/census/cb_2023_us_state_20m.zip --out docs/figures/coastal_watersheds.png
"""
import argparse
from pathlib import Path

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

CRS = "EPSG:5070"
COAST = {"Atlantic": "#257de0", "Gulf": "#f47230", "Pacific": "#00b894"}  # validated categorical slots 1-3
SEQ = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]  # one-hue ramp
INK, INK2, GRID = "#1f1f1f", "#5f5f5f", "#d9d9d9"
CONUS = (-2.42e6, 0.24e6, 2.32e6, 3.20e6)


def base(ax, states):
    states.plot(ax=ax, color="#f4f4f4", edgecolor="#c8c8c8", lw=0.4)
    ax.set_xlim(CONUS[0], CONUS[2])
    ax.set_ylim(CONUS[1], CONUS[3])
    ax.set_aspect("equal")
    ax.set_axis_off()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ws", default="data/coastal_watersheds.gpkg")
    ap.add_argument("--states", default="data/raw/census/cb_2023_us_state_20m.zip")
    ap.add_argument("--out", default="docs/figures/coastal_watersheds.png")
    a = ap.parse_args()

    h4 = gpd.read_file(a.ws, layer="hu4").to_crs(CRS)
    h8 = gpd.read_file(a.ws, layer="hu8").to_crs(CRS)
    st = gpd.read_file(f"zip://{a.states}").to_crs(CRS)
    st = st[~st.STUSPS.isin(["AK", "HI", "PR", "VI", "GU", "MP", "AS"])]

    fig = plt.figure(figsize=(14, 16.5))
    axA = fig.add_axes([0.0, 0.53, 1.0, 0.44])
    axB = fig.add_axes([0.0, 0.10, 1.0, 0.44])
    axC = fig.add_axes([0.08, 0.025, 0.86, 0.075])

    # A: HU4s by coast and status
    base(axA, st)
    for k, col in COAST.items():
        d = h4[h4.coast == k]
        d.plot(ax=axA, color=col, alpha=0.45, edgecolor="white", lw=0.8)
    h4[h4.salt_tables].plot(ax=axA, facecolor="none", edgecolor=INK2, hatch="////", lw=0)
    h4[h4.n_pilot_tiles > 0].plot(ax=axA, facecolor="none", edgecolor=INK, lw=1.6)
    for r in h4.itertuples():
        p = r.geometry.representative_point()
        axA.text(p.x, p.y, r.hu4, fontsize=5.5, color=INK, ha="center", va="center")
    for k, (x, y) in {"Pacific": (-2.25e6, 1.0e6), "Gulf": (0.25e6, 0.42e6), "Atlantic": (2.0e6, 1.45e6)}.items():
        axA.text(x, y, f"{k} coast", fontsize=12, weight="bold", color=INK, ha="center")
    axA.set_title("A  Coastal HU4 watersheds and build status", loc="left", fontsize=12, color=INK)
    leg = [Patch(fc=c, alpha=0.45, ec="white", label=f"{k} ({(h4.coast == k).sum()} HU4s)") for k, c in COAST.items()]
    leg += [Patch(fc="none", ec=INK2, hatch="////", label="NHDPlus channel tables to the salt-water edge built"),
            Patch(fc="none", ec=INK, lw=1.6, label="pilot: Landsat tiles processed")]
    axA.legend(handles=leg, loc="center", bbox_to_anchor=(0.45, 0.5), fontsize=9.5, frameon=False)

    # B: HUC8 PFO
    base(axB, st)
    v = h8.pfo1996_km2.clip(lower=0.1)
    norm = LogNorm(vmin=1, vmax=max(10, float(v.max())))
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("seq", SEQ)
    h8[h8.pfo1996_km2 < 1].plot(ax=axB, color="#ececec", edgecolor="white", lw=0.2)
    h8[h8.pfo1996_km2 >= 1].plot(ax=axB, column="pfo1996_km2", cmap=cmap, norm=norm, edgecolor="white", lw=0.2)
    h4.boundary.plot(ax=axB, color=INK2, lw=0.5)
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    cax = axB.inset_axes([0.03, 0.10, 0.25, 0.018])
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
    cb.set_label("1996 forested wetland (PFO) in candidate tiles, km² per HUC8", fontsize=8, color=INK)
    cb.ax.tick_params(labelsize=7, colors=INK2)
    axB.text(0.03, 0.14, f"{len(h8):,} coastal HUC8s; grey: < 1 km² PFO", transform=axB.transAxes, fontsize=8, color=INK2)
    axB.set_title("B  Coastal HUC8 watersheds: 1996 forested wetland", loc="left", fontsize=12, color=INK)

    # C: totals by coast
    s = h4.groupby("coast").agg(pfo=("pfo1996_km2", "sum"), hu4=("hu4", "size"), hu8=("n_coastal_hu8", "sum"),
                                pilot=("n_pilot_tiles", lambda x: int((x > 0).sum())),
                                tables=("salt_tables", "sum")).reindex(list(COAST)).fillna(0)
    y = np.arange(len(s))[::-1]
    axC.barh(y, s.pfo, color=[COAST[k] for k in s.index], height=0.6)
    for yi, (k, r) in zip(y, s.iterrows()):
        axC.text(r.pfo + s.pfo.max() * 0.01, yi,
                 f"{r.pfo:,.0f} km²  ·  {int(r.hu4)} HU4s, {int(r.hu8)} HUC8s  ·  channel tables {int(r.tables)}, pilot {int(r.pilot)}",
                 va="center", fontsize=8.5, color=INK)
    axC.set_yticks(y, s.index, fontsize=9, color=INK)
    axC.set_xlim(0, s.pfo.max() * 1.9)
    axC.tick_params(axis="x", labelsize=7, colors=INK2)
    axC.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    axC.set_xlabel("1996 PFO in candidate tiles (km²)", fontsize=8, color=INK2)
    for sp in ("top", "right"):
        axC.spines[sp].set_visible(False)
    axC.spines["left"].set_color(GRID)
    axC.spines["bottom"].set_color(GRID)
    axC.set_title("C  By coast", loc="left", fontsize=12, color=INK)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(a.out, dpi=150)
    print(f"-> {a.out}")


if __name__ == "__main__":
    main()
