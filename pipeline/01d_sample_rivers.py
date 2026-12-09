"""Step 1d: river frame and stratified random draw (WORKFLOW_SPEC §3).

Frame = rivers from 01c (all rivers kept: --max-rivers large) with >= 40 channel-km and
>= 300 estimated exposed PFO pixels, whose network ends <= --max-outlet-km from the
salt-water edge (01f rivers_<hu4>.csv outlet_salt_km); inland termini are listed, not drawn.
Each river carries its measured-salinity class (01g river_evidence.csv run on the frame).

Strata = HU4 x tercile of river channel length (within the HU4; one stratum when an HU4 has
fewer than 3 rivers). Draw = simple random sample of --per-stratum rivers per stratum
(fewer where a stratum has fewer), fixed seed. Each drawn river carries its inclusion
probability (n drawn / N in stratum).

--eligible substantiated|not_fresh|all restricts the drawn population (the frame and its
counts are always written in full).

Outputs (--out):
  frame.csv            every river with hu4, coast, stratum, evidence, eligible, drawn, p_incl
  inland_termini.csv   rivers excluded for ending > --max-outlet-km from the edge
  draw.csv             drawn rivers (01b --wells input: huc8, river_id, river_name)
  exposed_tiles.csv    01c exposed tiles of the drawn rivers (step-01 format)
  summary_hu4.csv      per HU4 counts
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--targets", nargs="+", required=True, help="01c <out>_targets.csv files")
    ap.add_argument("--tiles", nargs="+", required=True, help="01c exposed tiles CSVs")
    ap.add_argument("--salt-edge", default="data/salt_edge", help="01f folder with rivers_<hu4>.csv")
    ap.add_argument("--evidence", help="01g river_evidence.csv for the frame rivers")
    ap.add_argument("--coast", help="data/coastal_watersheds_hu4.csv (hu4 -> coast)")
    ap.add_argument("--eligible", default="all", choices=["all", "not_fresh", "substantiated"])
    ap.add_argument("--per-stratum", type=int, default=2)
    ap.add_argument("--strata", type=int, default=3)
    ap.add_argument("--max-outlet-km", type=float, default=25.0)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    fr = pd.concat([pd.read_csv(f, dtype={"huc8": str}) for f in a.targets], ignore_index=True)
    fr = fr.drop_duplicates("river_id")
    fr["huc8"] = fr.huc8.str.zfill(8)
    fr["hu4"] = fr.huc8.str[:4]
    # outlet distance to the salt-water edge, per HU4 (01f)
    ol = []
    for h in sorted(fr.hu4.unique()):
        f = Path(a.salt_edge) / f"rivers_{h}.csv"
        if f.exists():
            r = pd.read_csv(f)
            ol.append(r.dropna(subset=["river_id"])[["river_id", "outlet_salt_km", "outlet_class"]])
    if ol:
        ol = pd.concat(ol).assign(river_id=lambda d: d.river_id.astype("int64")).drop_duplicates("river_id")
        fr = fr.merge(ol, on="river_id", how="left")
    else:
        fr["outlet_salt_km"], fr["outlet_class"] = np.nan, None
    inland = fr.outlet_salt_km > a.max_outlet_km
    fr[inland].to_csv(out / "inland_termini.csv", index=False)
    fr = fr[~inland].copy()
    if a.coast:
        c = pd.read_csv(a.coast, dtype={"hu4": str})
        c["hu4"] = c.hu4.str.zfill(4)
        fr["coast"] = fr.hu4.map(c.set_index("hu4").coast)
    if a.evidence and Path(a.evidence).exists():
        ev = pd.read_csv(a.evidence, dtype={"river_id": str})
        ev["river_id"] = ev.river_id.str.replace(r"\.0$", "", regex=True).astype("int64")
        fr = fr.merge(ev[["river_id", "evidence", "exposed_p90_max", "salt_reach_km", "n_stations"]],
                      on="river_id", how="left")
        fr["evidence"] = fr.evidence.fillna("no_data")
    else:
        fr["evidence"] = "no_data"
    fr["eligible"] = {"all": True, "not_fresh": fr.evidence != "fresh_measured",
                      "substantiated": fr.evidence == "substantiated"}[a.eligible]

    # strata: tercile of channel length within the HU4 (among eligible rivers)
    fr["stratum"] = ""
    rng = np.random.default_rng(a.seed)
    fr["drawn"], fr["p_incl"] = False, np.nan
    for h, g in fr[fr.eligible].groupby("hu4"):
        k = a.strata if len(g) >= a.strata else 1
        q = pd.qcut(g.river_km.rank(method="first"), k, labels=False) if k > 1 else pd.Series(0, index=g.index)
        names = ["short", "mid", "long"] if k == 3 else [f"s{i}" for i in range(k)]
        fr.loc[g.index, "stratum"] = h + ":" + q.map(lambda i: names[int(i)])
        for s, gs in fr.loc[g.index].groupby("stratum"):
            idx = gs.index.to_numpy()
            pick = rng.choice(idx, min(a.per_stratum, len(idx)), replace=False)
            fr.loc[pick, "drawn"] = True
            fr.loc[idx, "p_incl"] = min(a.per_stratum, len(idx)) / len(idx)
    fr.sort_values(["hu4", "stratum", "river_km"]).to_csv(out / "frame.csv", index=False)
    dr = fr[fr.drawn]
    dr[["huc8", "river_id", "river_name", "hu4", "stratum", "p_incl", "evidence", "chosen_tiles"]] \
        .to_csv(out / "draw.csv", index=False)

    t = pd.concat([pd.read_csv(f) for f in a.tiles], ignore_index=True).drop_duplicates("tile_id")
    want = {x for v in dr.chosen_tiles.fillna("") for x in v.split(";") if x}
    t[t.tile_id.isin(want)].to_csv(out / "exposed_tiles.csv", index=False)

    sm = fr.groupby("hu4").agg(coast=("coast", "first") if "coast" in fr else ("hu4", "size"),
                               rivers=("river_id", "size"),
                               substantiated=("evidence", lambda e: (e == "substantiated").sum()),
                               fresh_measured=("evidence", lambda e: (e == "fresh_measured").sum()),
                               no_data=("evidence", lambda e: (e == "no_data").sum()),
                               eligible=("eligible", "sum"), drawn=("drawn", "sum")).reset_index()
    ni = int(inland.sum())
    sm.to_csv(out / "summary_hu4.csv", index=False)
    print(sm.to_string(index=False))
    print(f"\nframe {len(fr)} rivers ({ni} inland termini excluded); eligible ({a.eligible}) "
          f"{int(fr.eligible.sum())}; drawn {len(dr)}; exposed tiles {len(want)}")


if __name__ == "__main__":
    sys.exit(main())
