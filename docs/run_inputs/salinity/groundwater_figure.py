"""Well median salinity vs channel distance to the salt edge, for the sampled rivers with the
most USGS wells (data/salinity/gw/wells.csv from pipeline/01i_groundwater_salinity.py).
-> docs/figures/salinity_groundwater_rivers.png"""
from pathlib import Path
import matplotlib
import numpy as np
import pandas as pd
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[3]
w = pd.read_csv(ROOT / "data/salinity/gw/wells.csv", dtype={"river_id": str})
rv = pd.read_csv(ROOT / "data/salinity/gw/river_groundwater.csv", dtype={"river_id": str})
w = w[w.channel_km <= 60]
top = rv[rv.n_wells >= 15].sort_values("n_px", ascending=False).head(8)
DEPTH = [(0, 100, "#0e3d7e", "≤ 100 ft"), (100, 500, "#338ced", "100–500 ft"),
         (500, 1e9, "#9dc8f7", "> 500 ft")]
fig, axs = plt.subplots(2, 4, figsize=(15, 7.2), sharey=True)
for ax, (_, r) in zip(axs.ravel(), top.iterrows()):
    o = w[w.river_id == r.river_id]
    for lo, hi, c, _ in DEPTH:
        for era, mk in ((o.last_year < 1990, "o"), (o.last_year >= 1990, "s")):
            m = (o.depth_ft >= lo) & (o.depth_ft < hi) & era
            ax.scatter(o.channel_km[m], o.sal_median[m].clip(lower=0.01), s=26, marker=mk, c=c,
                       edgecolors="white", linewidths=0.6, zorder=3)
    m = o.depth_ft.isna()
    ax.scatter(o.channel_km[m], o.sal_median[m].clip(lower=0.01), s=22, marker="x", c="#8a8a8a", zorder=2)
    for y, t in ((0.5, "0.5 ppt"), (2, "2 ppt")):
        ax.axhline(y, color="#bbbbbb", lw=0.8, ls="--", zorder=1)
    ax.set_yscale("log")
    ax.set_ylim(0.01, 60)
    ax.set_xlim(-2, 61)
    ax.set_title(f"{str(r.river_name).replace(' Navigational Channel', '')}: {int(r.n_wells)} wells, {int(r.n_shallow)} shallow", fontsize=10, loc="left")
    ax.grid(axis="y", color="#eeeeee", lw=0.6)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
for ax in axs[1]:
    ax.set_xlabel("Channel distance above the salt-water edge (km)")
for ax in axs[:, 0]:
    ax.set_ylabel("Well median salinity (ppt, log)")
    ax.text(0.5, 0.5, "0.5", fontsize=7, color="#888888", va="bottom")
    ax.text(0.5, 2, "2", fontsize=7, color="#888888", va="bottom")
hand = [Line2D([], [], marker="o", ls="", ms=7, mfc=c, mec="white", label=l) for *_, c, l in DEPTH]
hand += [Line2D([], [], marker="x", ls="", ms=6, color="#8a8a8a", label="depth unknown"),
         Line2D([], [], marker="o", ls="", ms=7, mfc="none", mec="#444444", label="last sampled before 1990"),
         Line2D([], [], marker="s", ls="", ms=7, mfc="none", mec="#444444", label="sampled 1990 or later")]
fig.legend(handles=hand, loc="lower center", ncol=6, frameon=False, fontsize=9, title="Well depth / era")
fig.suptitle("USGS well salinity along the sampled rivers (wells within 2 km of the network)", x=0.01,
             ha="left", fontsize=12)
fig.tight_layout(rect=(0, 0.08, 1, 0.96))
fig.savefig(ROOT / "docs/figures/salinity_groundwater_rivers.png", dpi=150)
