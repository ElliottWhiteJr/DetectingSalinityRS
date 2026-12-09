"""Step 3b: distance from every sample pixel to the nearest coastal swamp-loss patch.

Reads the loss patches from step 1e (01e_exposed_zone.py) and adds to the step 03
outputs (cfs_samples.parquet / .csv.gz and wells_phenometrics.csv, in place):

  dist_loss_m      exact distance (m) to the nearest loss patch within
                   --max-coast-km of the coast; 0 inside a patch; NaN if none
                   within --max-dist-m
  loss_type        natural / anthropogenic (2021 class developed, cultivated or
                   pasture/hay) for that patch
  loss_label       majority change label of that patch (swirs.ccap.LABELS)
  loss_coast_km    that patch's distance to the coastline
  dist_loss_natural_m, dist_loss_anthropogenic_m
                   the same distance to the nearest patch of each type

Step 04 --control-by zone then classes pixels with dist_loss_m <= --zone-buffer-m
as exposed. Rerun this after every step 03 run (03 rewrites the sample files).

Example:
  python3 pipeline/03b_tag_exposed_zone.py --run runs/v1 --zone runs/v1/exposed_zone
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

CRS = "EPSG:5070"


def nearest(pts, idx, tree, max_dist_m, n):
    d = np.full(n, np.nan)
    j = np.full(n, -1)
    (ip, jg), dist = tree.query_nearest(pts[idx], max_distance=max_dist_m, return_distance=True,
                                        all_matches=False)
    d[idx[ip]], j[idx[ip]] = dist, jg
    return d, j


def tag(df, patches, trees, max_dist_m):
    import geopandas as gpd

    pts = gpd.points_from_xy(df.x, df.y, crs=CRS)
    idx = np.flatnonzero(np.isfinite(df.x.values) & np.isfinite(df.y.values))
    out = df.copy()
    d, j = nearest(pts, idx, trees["all"][0], max_dist_m, len(df))
    ok = j >= 0
    out["dist_loss_m"] = d
    for c, col in (("loss_type", "loss_type"), ("loss_label", "label"),
                   ("loss_coast_km", "coast_km")):
        v = np.full(len(df), np.nan, dtype=object if c == "loss_type" else float)
        v[ok] = patches[col].values[j[ok]]
        out[c] = v
    for k in ("natural", "anthropogenic"):
        out[f"dist_loss_{k}_m"] = nearest(pts, idx, trees[k][0], max_dist_m, len(df))[0]
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True)
    ap.add_argument("--zone", required=True, help="step 1e output folder (holds loss_patches.gpkg)")
    ap.add_argument("--max-coast-km", type=float, default=20.0,
                    help="only patches this close to the coastline count (default 20)")
    ap.add_argument("--loss-labels", default=None,
                    help="subset of change labels to count (default: all patches written by 1e)")
    ap.add_argument("--max-dist-m", type=float, default=20000.0,
                    help="search radius; farther pixels get NaN (default 20 km)")
    a = ap.parse_args()
    import geopandas as gpd
    from shapely import STRtree

    run, zone = Path(a.run), Path(a.zone)
    p = gpd.read_file(zone / "loss_patches.gpkg").to_crs(CRS)
    ref = "salt_km" if "salt_km" in p else "coast_km"  # salt-water edge when 01e had it
    p = p[p[ref] <= a.max_coast_km]
    if a.loss_labels:
        p = p[p.label.isin([int(v) for v in a.loss_labels.split(",")])]
    p = p.reset_index(drop=True)
    print(f"{len(p):,} loss patch pieces within {a.max_coast_km} km of the "
          f"{'salt-water edge' if ref == 'salt_km' else 'coastline'}")
    if "loss_type" not in p:
        raise SystemExit("loss_patches.gpkg has no loss_type: rerun 01e_exposed_zone.py")
    trees = {"all": (STRtree(p.geometry.values), p)}
    for k in ("natural", "anthropogenic"):
        q = p[p.loss_type == k]
        trees[k] = (STRtree(q.geometry.values), q)
    print("  by type: " + ", ".join(f"{k} {len(trees[k][1]):,}" for k in ("natural", "anthropogenic")))

    pq = run / "cfs_samples.parquet"
    s = tag(pd.read_parquet(pq), p, trees, a.max_dist_m)
    s.to_parquet(pq, index=False)
    s.to_csv(run / "cfs_samples.csv.gz", index=False, float_format="%.5g")
    q = s.dist_loss_m
    print(f"samples: {len(s):,} pixels; within 250/500/1000/2000/5000 m: " + ", ".join(
        f"{(q <= b).mean():.1%}" for b in (250, 500, 1000, 2000, 5000)) +
        f"; none within {a.max_dist_m / 1000:g} km: {q.isna().mean():.1%}")
    for k in ("natural", "anthropogenic"):
        q = s[f"dist_loss_{k}_m"]
        print(f"  {k} loss within 1/5/10 km: " + ", ".join(
            f"{(q <= b).mean():.1%}" for b in (1000, 5000, 10000)))
    w = run / "wells_phenometrics.csv"
    if w.exists():
        wd = pd.read_csv(w, dtype={"huc8": str, "river_id": str})
        wd = tag(wd, p, trees, a.max_dist_m)
        wd.to_csv(w, index=False)
        print(f"wells: {len(wd)} rows, median distance to loss "
              f"{wd.dist_loss_m.median():.0f} m")


if __name__ == "__main__":
    main()
