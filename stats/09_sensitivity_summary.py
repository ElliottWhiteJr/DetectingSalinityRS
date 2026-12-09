"""Summarise the sensitivity grid: pixel-sample seed x exposure definition.

Reads runs/<...>/sensitivity/s<seed>/<config>/ folders written by
docs/run_inputs/sensitivity.sh (each a step 04 --out folder with step 05
tables in manuscript/) and writes to --out:

  support_long.csv      seed, config, hypothesis, units tested, % supported, median effect
  support_summary.csv   per config x hypothesis: mean, min and max % supported across
                        seeds (from 04's hypothesis_support_summary.csv: all units with
                        any exposed pixels)
  table3_stability.csv  per config x region x hypothesis: seeds supporting / seeds run
  groups.csv            per seed x config: control / exposed / intermediate pixels
                        (last epoch), and the AUC and well calibration where present
  summary.md            the same, as Markdown tables

Usage:
  python3 stats/09_sensitivity_summary.py --dir runs/v1/sensitivity
"""
import argparse
import re
from pathlib import Path

import pandas as pd

ORDER = ["channel_10km", "channel_10km_ev_notfresh", "channel_10km_ev_none", "channel_10km_allcover", "channel_10km_converted", "zone_all_1km", "zone_all_5km", "zone_all_10km",
         "zone_natural_1km", "zone_natural_5km", "zone_natural_10km",
         "zone_anthropogenic_1km", "zone_anthropogenic_5km", "zone_anthropogenic_10km"]


def label(cfg):
    if cfg == "channel_10km_ev_notfresh":
        return "Distance, salinity evidence: not measured fresh"
    if cfg == "channel_10km_ev_none":
        return "Distance, no salinity evidence rule"
    if cfg == "channel_10km_allcover":
        return "Distance, exposed any 1996 swamp (incl. converted)"
    if cfg == "channel_10km_converted":
        return "Distance, exposed converted swamp only"
    if cfg.startswith("channel"):
        return "Distance: exposed <= 10 km, persistent swamp"
    _, kind, b = cfg.split("_")
    return f"Loss zone ({kind}): within {b}"


def md(df):
    cols = list(df.columns)
    rows = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    rows += ["| " + " | ".join(str(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", help="default: --dir")
    a = ap.parse_args()
    root = Path(a.dir)
    out = Path(a.out or root)
    sup, t3, grp = [], [], []
    for d in sorted(root.glob("s*/*")):
        m = re.fullmatch(r"s(\d+)", d.parent.name)
        if not (m and d.is_dir()):
            continue
        seed, cfg = int(m.group(1)), d.name
        f = d / "hypothesis_support_summary.csv"
        if f.exists():
            s = pd.read_csv(f)
            s["seed"], s["config"] = seed, cfg
            sup.append(s)
        f = d / "manuscript" / "region_tests_detail.csv"
        if f.exists():
            r = pd.read_csv(f)
            r = r[r.n_down > 0]
            r["seed"], r["config"] = seed, cfg
            t3.append(r[["seed", "config", "region", "hypothesis", "supported", "p", "eff"]])
        g = {"seed": seed, "config": cfg}
        f = d / "pixel_groups.csv.gz"
        if f.exists():
            p = pd.read_csv(f, usecols=["epoch", "group", "ctrl_unit"])
            p = p[p.epoch == p.epoch.max()]
            g.update(p.group.value_counts().to_dict())
        f = d / "control_assignment.csv"
        if f.exists():
            c = pd.read_csv(f)
            g["units_with_exposed"] = int(c.groupby("ctrl_unit").n_exposed.sum().gt(0).sum())
        f = d / "early_warning_auc.csv"
        if f.exists() and cfg.startswith("channel"):
            e = pd.read_csv(f).set_index("model")
            g["auc_setting"] = round(e.loc["setting", "auc_cv_by_basin"], 3)
            g["auc_phenology"] = round(e.loc["setting_plus_phenology", "auc_cv_by_basin"], 3)
        f = d / "wells_calibration_within_region.csv"
        if f.exists():
            w = pd.read_csv(f).set_index("metric")
            for k in ("d_p50", "d_gs"):
                g[f"within_rho_{k}"] = round(w.loc[k, "within_rho"], 2)
                g[f"perm_p_{k}"] = w.loc[k, "perm_p"]
        grp.append(g)

    sup = pd.concat(sup, ignore_index=True)
    sup.to_csv(out / "support_long.csv", index=False)
    ss = (sup.groupby(["config", "hypothesis"])
          .agg(units=("n_basins", "max"), n_seeds=("seed", "nunique"),
               mean_pct=("pct_supported", "mean"), min_pct=("pct_supported", "min"),
               max_pct=("pct_supported", "max"))
          .reset_index())
    ss["config"] = pd.Categorical(ss.config, [c for c in ORDER if c in set(ss.config)] +
                                  sorted(set(ss.config) - set(ORDER)))
    ss = ss.sort_values(["config", "hypothesis"])
    ss.round(1).to_csv(out / "support_summary.csv", index=False)

    t3 = pd.concat(t3, ignore_index=True) if t3 else pd.DataFrame()
    if len(t3):
        st = (t3.groupby(["config", "region", "hypothesis"])
              .agg(seeds_supported=("supported", "sum"), seeds=("seed", "nunique"),
                   p_min=("p", "min"), p_max=("p", "max"))
              .reset_index())
        st.to_csv(out / "table3_stability.csv", index=False)
    gr = pd.DataFrame(grp)
    gr.to_csv(out / "groups.csv", index=False)

    lines = ["# Sensitivity grid: pixel-sample seed x exposure definition", ""]
    w = ss.assign(cell=lambda x: x.apply(
        lambda r: f"{r.mean_pct:.0f} ({r.min_pct:.0f}-{r.max_pct:.0f})", axis=1))
    wide = w.pivot(index="hypothesis", columns="config", values="cell").reset_index()
    wide.columns = ["Hypothesis"] + [label(c) for c in wide.columns[1:]]
    lines += ["## Hypothesis support: % of units, mean (range) across seeds", "", md(wide), ""]
    if len(t3):
        x = st.assign(cell=lambda d: d.seeds_supported.astype(int).astype(str) + "/" +
                      d.seeds.astype(str))
        for cfg in [c for c in ORDER if c in set(x.config)]:
            y = x[x.config == cfg].pivot(index="hypothesis", columns="region",
                                         values="cell").reset_index()
            lines += [f"## Table 3 stability, {label(cfg)}: seeds supporting / seeds", "",
                      md(y), ""]
    lines += ["## Pixel classes (last epoch), units, AUC and well calibration", "", md(gr), ""]
    (out / "summary.md").write_text("\n".join(lines))
    print(f"{len(gr)} runs -> {out / 'summary.md'}")


if __name__ == "__main__":
    main()
