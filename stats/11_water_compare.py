"""Step 11: does the surface-water screen (step 02, 10 Dec 2026) change the pilot results?

runs/v1  = EVI from all clear observations (no water screen)
runs/v1w = surface-water observations dropped (QA water bit or MNDWI > 0)

Outputs
  docs/tables/water_compare.md, water_support.csv, water_gap_by_unit.csv, water_flood_by_group.csv
  docs/figures/water_gap_by_unit.png
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RUNS = {"no screen": ROOT / "runs/v1", "water screen": ROOT / "runs/v1w"}
CFG = {"channel_10km": "Main rule (persistent swamp, evidence)",
       "channel_10km_ev_none": "No salinity-evidence rule",
       "channel_10km_allcover": "Converted swamp included"}
EP = ["1986_1995", "1996_2005", "2006_2015", "2016_2025"]
TAB, FIG = ROOT / "docs/tables", ROOT / "docs/figures"
COL = {"no screen": "#5f6368", "water screen": "#257de0"}


def md(df):
    cols = list(df.columns)
    rows = ["| " + " | ".join(map(str, cols)) + " |", "|" + "---|" * len(cols)]
    rows += ["| " + " | ".join("" if pd.isna(v) else str(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(rows)


def support():
    out = []
    for k, r in RUNS.items():
        f = r / "sensitivity/support_summary.csv"
        if f.exists():
            s = pd.read_csv(f)
            out.append(s[s.config.isin(list(CFG))].assign(run=k))
    s = pd.concat(out, ignore_index=True)
    s["cell"] = s.apply(lambda r: f"{r.mean_pct:.0f} ({r.min_pct:.0f}-{r.max_pct:.0f})", axis=1)
    w = s.pivot_table(index="hypothesis", columns=["config", "run"], values="cell", aggfunc="first")
    cols = [(c, r) for c in CFG for r in RUNS if (c, r) in w.columns]
    w = w[cols]
    w.columns = [f"{CFG[c]}: {r}" for c, r in cols]
    s.to_csv(TAB / "water_support.csv", index=False)
    return w.reset_index()


def groups(run):
    g = pd.read_csv(run / "stats/pixel_groups.csv.gz",
                    usecols=["tile_id", "x", "y", "ctrl_unit", "river_name", "group", "epoch", "p50", "gs"])
    return g


LEVEL = ["H1A", "H1B", "H3A", "H3B", "H3C"]  # tested on the 2016-2025 epoch alone


def main():
    level_only = (RUNS["water screen"] / "LEVEL_ONLY").exists()
    sup = support()
    if level_only:
        sup = sup[sup.hypothesis.isin(LEVEL)]
    gw = groups(RUNS["water screen"])
    g0 = groups(RUNS["no screen"])
    smp = pd.read_parquet(RUNS["water screen"] / "cfs_samples.parquet",
                          columns=["tile_id", "x", "y"] + [f"flood_frac_{e}" for e in EP
                                                           if not level_only or e == "2016_2025"])
    fl = smp.melt(id_vars=["tile_id", "x", "y"], var_name="epoch", value_name="flood_frac")
    fl["epoch"] = fl.epoch.str.replace("flood_frac_", "").str.replace("_", "-")
    gw = gw.merge(fl, on=["tile_id", "x", "y", "epoch"], how="left")
    if level_only:
        gw = gw[gw.epoch == "2016-2025"]
    fg = (gw.groupby(["epoch", "group"]).flood_frac
          .agg(median="median", mean="mean", share_gt10=lambda x: (x > 0.1).mean()).round(3).reset_index())
    fg.to_csv(TAB / "water_flood_by_group.csv", index=False)

    last = "2016-2025"
    rows = []
    for (u, run), g in pd.concat([g0.assign(run="no screen"), gw.assign(run="water screen")]) \
            .query("epoch == @last").groupby(["ctrl_unit", "run"]):
        c, e = g[g.group == "control"], g[g.group == "exposed"]
        if len(c) >= 10 and len(e) >= 10:
            rows.append({"ctrl_unit": u, "run": run,
                         "name": g.river_name.dropna().mode().iloc[0] if g.river_name.notna().any() else u,
                         "gap_p50": e.p50.median() - c.p50.median(), "gap_gs": e.gs.median() - c.gs.median()})
    gap = pd.DataFrame(rows).pivot_table(index=["ctrl_unit", "name"], columns="run",
                                         values=["gap_p50", "gap_gs"]).reset_index()
    gap.columns = ["_".join(x for x in c if x) for c in gap.columns]
    ff = gw[gw.epoch == last].groupby(["ctrl_unit", "group"]).flood_frac.median().unstack()
    gap["flood_exposed"] = gap.ctrl_unit.map(ff.get("exposed"))
    gap["flood_control"] = gap.ctrl_unit.map(ff.get("control"))
    gap = gap.sort_values("gap_gs_water screen")
    gap.round(4).to_csv(TAB / "water_gap_by_unit.csv", index=False)

    # figure: per-unit growing-season gap, no screen vs water screen
    d = gap.dropna(subset=["gap_gs_no screen", "gap_gs_water screen"]).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(7.2, 0.34 * len(d) + 1.3), dpi=200)
    y = np.arange(len(d))
    for i, r in d.iterrows():
        ax.plot([r["gap_gs_no screen"], r["gap_gs_water screen"]], [i, i], color="#bdbdbd", lw=2, zorder=1)
    for k in RUNS:
        ax.scatter(d[f"gap_gs_{k}"], y, s=36, color=COL[k], edgecolor="white", lw=1, zorder=3,
                   label=("No water screen" if k == "no screen" else "Water screen (main)"))
    ax.axvline(0, color="#121212", lw=0.8)
    lab = [f"{n[:26]}  (flooded {100 * (fe if np.isfinite(fe) else 0):.0f}% / {100 * (fc if np.isfinite(fc) else 0):.0f}%)"
           for n, fe, fc in zip(d.name, d.flood_exposed, d.flood_control)]
    ax.set_yticks(y, lab, fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlabel("Growing-season EVI, exposed minus control, 2016–2025", fontsize=8.5)
    ax.tick_params(axis="x", labelsize=8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="x", color="#e5e5e5", lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(fontsize=7.5, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2)
    fig.tight_layout()
    fig.savefig(FIG / "water_gap_by_unit.png")

    both = gap.dropna(subset=["gap_gs_no screen", "gap_gs_water screen"])
    shrink = (both["gap_gs_water screen"].abs() < both["gap_gs_no screen"].abs()).sum()
    lines = ["# Surface-water screen and the pilot results", "",
             "Water screen: observations with the Landsat QA water bit or MNDWI > 0 dropped before the "
             "phenometrics. % of units supporting, mean (range) over 3 seeds.", "",
             *(["**Level-only pass:** only 2016-2025 is screened; earlier epochs are the unscreened "
                "runs/v1 files, so trend hypotheses (H2A-C, H3D) are not compared.", ""] if level_only else []),
             md(sup), "",
             "## Share of clear observations flagged as water, by group", "", md(fg), "",
             "## Per-unit EVI gap, 2016-2025 (seed 0)", "",
             f"Units {len(both)}; the growing-season gap is smaller in magnitude with the screen in {shrink}. "
             f"Median gap (GS): no screen {both['gap_gs_no screen'].median():+.4f}, "
             f"screen {both['gap_gs_water screen'].median():+.4f}; "
             f"p50: no screen {both['gap_p50_no screen'].median():+.4f}, "
             f"screen {both['gap_p50_water screen'].median():+.4f}.", "",
             md(gap.round(3)), ""]
    (TAB / "water_compare.md").write_text("\n".join(lines))
    print("\n".join(lines))


if __name__ == "__main__":
    sys.exit(main())
