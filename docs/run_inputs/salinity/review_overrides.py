"""Review and map the salinity override candidates (data/salinity/override_candidates.csv).

For each candidate river: the WQP stations on it (>= 10 results), coloured by p90 salinity,
the measured salt reach at p90 >= 0.5 ppt (the 01g rule) and at the stricter p90 >= 1 and
>= 2 ppt, and a recommendation:
  accept    p90 >= 2 ppt reach > 10 channel-km: brackish water measured well above the edge
  episodic  p90 >= 1 ppt reach > 10 km but p90 >= 2 ppt reach <= 10 km: drought pulses only
  reject    only p90 0.5-1 ppt beyond 10 km: within the range of hard fresh water
            (about 1,000-2,000 uS/cm), not evidence of tidal salt
  no override  every reach <= 10 km
Writes docs/tables/salinity/override_review.csv and docs/figures/salinity_override_candidates.png.
"""
import sys
from pathlib import Path

import geopandas as gpd
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
from swirs import nhd  # noqa: E402

MIN_OBS, EXPOSED_KM = 10, 10.0
CLASSES = [(-1, 0.5, "#bdbdbd", "< 0.5 (fresh)"), (0.5, 1, "#84b9f3", "0.5–1"),
           (1, 2, "#338ced", "1–2"), (2, 5, "#1b64be", "2–5"), (5, 99, "#0e3d7e", "≥ 5")]
EDGE = "#f47230"


def reach(w, thr, fresh=0.5):
    """Farthest station with p90 >= thr before two consecutive fresh stations (01g rule)."""
    w = w.sort_values("channel_km")
    fr = (w.sal_p90 < fresh).values
    two = np.flatnonzero(fr & np.append(fr[1:], True))
    wall = w.channel_km.values[two[0]] if len(two) else np.inf
    s = w[(w.channel_km < wall) & (w.sal_p90 >= thr)]
    return float(s.channel_km.max()) if len(s) else 0.0


def main():
    oc = pd.read_csv(ROOT / "data/salinity/override_candidates.csv", dtype={"river_id": str})
    st = pd.read_csv(ROOT / "data/salinity/stations.csv", dtype={"river_id": str})
    ovr = pd.read_csv(ROOT / "config/river_overrides.csv", dtype={"river_id": str})
    edge = pd.read_parquet(ROOT / "data/salt_edge/edge240.parquet")
    rows = []
    for _, r in oc.iterrows():
        w = st[(st.river_id == r.river_id) & (st.n >= MIN_OBS)]
        r05, r1, r2 = reach(w, 0.5), reach(w, 1.0), reach(w, 2.0)
        rec = ("accept" if r2 > EXPOSED_KM else "episodic" if r1 > EXPOSED_KM else
               "reject" if r05 > EXPOSED_KM else "no override")
        far = w[w.channel_km <= r05 + 1e-6].sort_values("channel_km").tail(1)
        rows.append(dict(river_id=r.river_id, river_name=r.river_name, n_px=r.n_px,
                         huc8=str(w.huc8.iloc[0]).zfill(8) if len(w) else "",
                         n_stations=len(w), reach_p90_05_km=round(r05, 1), reach_p90_1_km=round(r1, 1),
                         reach_p90_2_km=round(r2, 1), recommendation=rec,
                         proposed_salt_limit_km=round(r2, 1) if rec == "accept" else 0.0,
                         current_override_km=float(ovr.set_index("river_id").salt_limit_km.get(r.river_id, 0)),
                         reach_station=far.MonitoringLocationName.iloc[0] if len(far) else "",
                         reach_station_median_ppt=round(float(far.sal_median.iloc[0]), 2) if len(far) else np.nan,
                         reach_station_p90_ppt=round(float(far.sal_p90.iloc[0]), 2) if len(far) else np.nan))
    rv = pd.DataFrame(rows)
    out = ROOT / "docs/tables/salinity/override_review.csv"
    rv.to_csv(out, index=False)
    print(rv.drop(columns=["river_id"]).to_string(index=False))

    # ---- map: one panel per candidate river
    n = len(rv)
    nc = 4
    nr = int(np.ceil(n / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(4.2 * nc, 4.0 * nr + 1.0))
    axs = axs.ravel()
    fl_cache = {}
    for ax, (_, r) in zip(axs, rv.iterrows()):
        hu4 = r.huc8[:4]
        if hu4 not in fl_cache:
            fl_cache[hu4] = nhd.load_flowlines(ROOT / "data/nhdplus", [hu4])
        fl = fl_cache[hu4]
        riv = fl[fl.river_id.astype("Int64").astype(str) == r.river_id]
        w = st[(st.river_id == r.river_id) & (st.n >= MIN_OBS)].sort_values("sal_p90")
        # zoom to the lower river: stations up to 10 km beyond the longest reach
        near = w[w.channel_km <= r.reach_p90_05_km + 10]
        near = near if len(near) else w
        x0, x1, y0, y1 = near.x.min(), near.x.max(), near.y.min(), near.y.max()
        cx, cy, half = (x0 + x1) / 2, (y0 + y1) / 2, max(x1 - x0, y1 - y0, 12000) / 2
        x0, x1, y0, y1 = cx - half, cx + half, cy - half, cy + half
        pad = 0.10 * 2 * half
        x0, x1, y0, y1 = x0 - pad, x1 + pad, y0 - pad, y1 + pad
        e = edge[(edge.x > x0) & (edge.x < x1) & (edge.y > y0) & (edge.y < y1)]
        ax.scatter(e.x, e.y, s=1.2, marker="s", c=EDGE, alpha=0.35, linewidths=0, zorder=1)
        if len(riv):
            lw = 0.3 + 0.25 * (riv.streamorde.clip(1, 8) - 1)
            riv.plot(ax=ax, color="#6b6b6b", linewidth=lw, zorder=2)
        for lo, hi, col, _ in CLASSES:
            m = (w.sal_p90 >= lo) & (w.sal_p90 < hi)
            ax.scatter(w.x[m], w.y[m], s=30, c=col, edgecolors="white", linewidths=1.0, zorder=3)
        # stations that set each reach: ring the farthest station of the 0.5 and 2 ppt reaches
        for km, mk in ((r.reach_p90_05_km, "s"), (r.reach_p90_2_km, "o")):
            if km > 0:
                s = w.iloc[(w.channel_km - km).abs().argsort()[:1]]
                ax.scatter(s.x, s.y, s=150, marker=mk, facecolors="none", edgecolors="black",
                           linewidths=1.3, zorder=4)
        ax.set_xlim(x0, x1)
        ax.set_ylim(y0, y1)
        ax.set_aspect("equal")
        ax.set_xlabel("")
        ax.set_ylabel("")
        ax.set_xticks([])
        ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color("#cccccc")
        ax.set_title(f"{r.river_name}: {r.recommendation}", fontsize=10.5, loc="left")
        ax.text(0.02, 0.02, f"reach p90 ≥ 0.5 ppt: {r.reach_p90_05_km:g} km\n"
                f"p90 ≥ 1: {r.reach_p90_1_km:g} km   p90 ≥ 2: {r.reach_p90_2_km:g} km\n"
                f"{r.n_px:,} sample px, {r.n_stations} stations", transform=ax.transAxes,
                fontsize=7.5, va="bottom", color="#333333",
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85))
        # 10 km scale bar
        sx, sy = x1 - pad * 0.4 - 10000, y1 - pad * 0.6
        ax.plot([sx, sx + 10000], [sy, sy], color="#333333", lw=1.5)
        ax.text(sx + 5000, sy + pad * 0.15, "10 km", ha="center", fontsize=7, color="#333333")
    for ax in axs[n:]:
        ax.axis("off")
    hand = [Line2D([], [], marker="o", ls="", ms=7, mfc=c, mec="white", label=l) for *_, c, l in CLASSES]
    hand += [Line2D([], [], marker="s", ls="", ms=5, mfc=EDGE, mec="none", alpha=0.6, label="salt-water edge (C-CAP 1996)"),
             Line2D([], [], color="#6b6b6b", lw=1.2, label="NHDPlus HR network of the river"),
             Line2D([], [], marker="o", ls="", ms=11, mfc="none", mec="black", mew=1.2, label="station setting the p90 ≥ 2 ppt reach"),
             Line2D([], [], marker="s", ls="", ms=11, mfc="none", mec="black", mew=1.2,
                    label="station setting the p90 ≥ 0.5 ppt reach")]
    fig.legend(handles=hand, loc="lower center", ncol=4, fontsize=8.5, frameon=False,
               title="Station p90 salinity (ppt), WQP stations with ≥ 10 results", title_fontsize=9)
    fig.suptitle("Salt-reach override candidates: measured salinity along each river above the salt-water edge",
                 fontsize=13, x=0.01, ha="left")
    fig.tight_layout(rect=(0, 0.07, 1, 0.97))
    fo = ROOT / "docs/figures/salinity_override_candidates.png"
    fig.savefig(fo, dpi=150)
    print("->", out, fo)


if __name__ == "__main__":
    main()
