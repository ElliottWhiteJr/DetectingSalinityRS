"""Step 10: relative impact of land-cover change on the exposed:control comparison.

Main rule: exposed = persistent swamp forest (C-CAP PFO 1996 and 2021), as for controls.
Parallel analyses: all 1996 swamp (persistent + converted) and converted swamp only
(PFO 1996 -> scrub-shrub, marsh or water 2021).

Inputs
  runs/v1/sensitivity/s{0,1,2}/channel_10km{,_allcover,_converted}/hypothesis_tests_by_basin.csv
  runs/v1/stats_allcover/pixel_groups.csv.gz   (exposed of any cover, with ccap_label)
Outputs
  docs/tables/landcover_compare.md, landcover_support.csv, landcover_gap_by_unit.csv
  docs/figures/landcover_gap_by_unit.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SENS = ROOT / "runs/v1/sensitivity"
CFG = {"channel_10km": "Persistent swamp (main)", "channel_10km_allcover": "All 1996 swamp",
       "channel_10km_converted": "Converted swamp only"}
MIN_X = 10  # exposed pixels a unit needs for its test to count
TAB, FIG = ROOT / "docs/tables", ROOT / "docs/figures"
COL = {"persistent": "#257de0", "converted": "#f47230", "all": "#5f6368"}


def md(df):
    cols = list(df.columns)
    rows = ["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)]
    rows += ["| " + " | ".join("" if pd.isna(v) else str(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(rows)


def support():
    t = []
    for s in (0, 1, 2):
        for c in CFG:
            f = SENS / f"s{s}/{c}/hypothesis_tests_by_basin.csv"
            if f.exists():
                t.append(pd.read_csv(f).assign(seed=s, config=c))
    t = pd.concat(t, ignore_index=True)
    t = t[t.nx >= 5]  # same unit set as stats/09 (tests need >= 5 exposed pixels)
    g = (t.groupby(["config", "hypothesis", "seed"])
         .agg(units=("ctrl_unit", "nunique"), pct=("supported", lambda x: 100 * x.mean()),
              eff=("eff", "median")).reset_index())
    g = (g.groupby(["config", "hypothesis"])
         .agg(units=("units", "mean"), mean_pct=("pct", "mean"), min_pct=("pct", "min"),
              max_pct=("pct", "max"), median_eff=("eff", "mean")).reset_index())
    return t, g


def gaps():
    f = ROOT / "runs/v1/stats_allcover/pixel_groups.csv.gz"
    d = pd.read_csv(f, usecols=["pid", "ctrl_unit", "river_name", "group", "ccap_label", "epoch", "p50", "gs"])
    d = d[d.epoch == d.epoch.max()]
    out = []
    for u, x in d.groupby("ctrl_unit"):
        c = x[x.group == "control"]
        e = x[x.group == "exposed"]
        if len(c) < MIN_X or len(e) < MIN_X:
            continue
        pe, ce = e[e.ccap_label == 0], e[e.ccap_label.between(1, 3)]
        r = {"ctrl_unit": u, "name": (x.river_name.dropna().mode().iloc[0] if x.river_name.notna().any() else u),
             "n_control": len(c), "n_persistent": len(pe), "n_converted": len(ce),
             "converted_share": len(ce) / len(e)}
        for m in ("p50", "gs"):
            cm = c[m].median()
            r[f"gap_all_{m}"] = e[m].median() - cm
            r[f"gap_persistent_{m}"] = pe[m].median() - cm if len(pe) else np.nan
            r[f"gap_converted_{m}"] = ce[m].median() - cm if len(ce) >= 5 else np.nan
        out.append(r)
    return pd.DataFrame(out).sort_values("gap_all_p50")


def figure(g):
    g = g.sort_values("gap_persistent_p50", ascending=False).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(7.2, 0.34 * len(g) + 1.3), dpi=200)
    y = np.arange(len(g))
    for i, r in g.iterrows():
        v = [r.gap_persistent_p50, r.gap_converted_p50]
        if np.isfinite(v).all():
            ax.plot(v, [i, i], color="#bdbdbd", lw=2, zorder=1)
    ax.scatter(g.gap_persistent_p50, y, s=36, color=COL["persistent"], label="Persistent swamp (main)", zorder=3,
               edgecolor="white", lw=1)
    ax.scatter(g.gap_converted_p50, y, s=36, color=COL["converted"], label="Converted swamp (n ≥ 5)", zorder=3,
               edgecolor="white", lw=1)
    ax.scatter(g.gap_all_p50, y, s=60, facecolor="none", edgecolor=COL["all"], lw=1.2, label="All exposed", zorder=2)
    ax.axvline(0, color="#121212", lw=0.8)
    lab = [f"{n[:26]}  ({100 * s:.0f}% conv.)" for n, s in zip(g.name, g.converted_share)]
    ax.set_yticks(y, lab, fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlabel("Median EVI, exposed minus control, 2016–2025", fontsize=8.5)
    ax.tick_params(axis="x", labelsize=8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="x", color="#e5e5e5", lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(fontsize=7.5, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3)
    fig.tight_layout()
    fig.savefig(FIG / "landcover_gap_by_unit.png")


def main():
    t, s = support()
    s.round(2).to_csv(TAB / "landcover_support.csv", index=False)
    g = gaps()
    g.round(4).to_csv(TAB / "landcover_gap_by_unit.csv", index=False)
    figure(g)
    w = s.assign(cell=lambda x: x.apply(lambda r: f"{r.mean_pct:.0f} ({r.min_pct:.0f}-{r.max_pct:.0f})", axis=1))
    w = w.pivot(index="hypothesis", columns="config", values="cell")[list(CFG)].rename(columns=CFG).reset_index()
    u = s.groupby("config").units.mean().reindex(list(CFG)).round(1)
    both = g.dropna(subset=["gap_persistent_p50", "gap_converted_p50"])
    pooled = {m: (g[f"gap_all_{m}"].median(), g[f"gap_persistent_{m}"].median()) for m in ("p50", "gs")}
    lines = ["# Land-cover change and the exposed:control comparison", "",
             f"Units with a test (>= 5 exposed pixels), as in stats/09; % of units supporting, mean (range) over 3 seeds.", "",
             "Units tested: " + ", ".join(f"{CFG[k]} {v}" for k, v in u.items()), "", md(w), "",
             "## Median EVI gap by exposed land cover (seed 0, last epoch 2016-2025)", "",
             f"Units: {len(g)}; units with >= 5 converted exposed pixels: {len(both)}.",
             f"Converted share of exposed pixels: median {100 * g.converted_share.median():.1f}%, "
             f"max {100 * g.converted_share.max():.0f}%.",
             f"Median across units of the p50 gap: all {pooled['p50'][0]:+.4f}, persistent {pooled['p50'][1]:+.4f}; "
             f"GS gap: all {pooled['gs'][0]:+.4f}, persistent {pooled['gs'][1]:+.4f}.",
             f"Where both exist, converted gap is more negative than persistent in "
             f"{int((both.gap_converted_p50 < both.gap_persistent_p50).sum())} of {len(both)} units "
             f"(median difference {(both.gap_converted_p50 - both.gap_persistent_p50).median():+.4f}).", "",
             md(g[["name", "n_persistent", "n_converted", "gap_persistent_p50", "gap_converted_p50", "gap_all_p50"]]
                .round(3)), ""]
    (TAB / "landcover_compare.md").write_text("\n".join(lines))
    print("\n".join(lines))


if __name__ == "__main__":
    sys.exit(main())
