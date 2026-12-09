"""Step 3b: distance from every sample pixel to the nearest coastal swamp-loss patch.

Reads the loss patches from step 1e (01e_exposed_zone.py) and adds to the step 03
outputs (cfs_samples.parquet / .csv.gz and wells_phenometrics.csv, in place):

  dist_loss_m      exact distance (m) to the nearest loss patch within
                   --max-coast-km of the coast; 0 inside a patch; NaN if none
                   within --max-dist-m
  loss_label       majority change label of that patch (swirs.ccap.LABELS)
  loss_coast_km    that patch's distance to the coastline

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


def tag(df, patches, tree, max_dist_m):
    import geopandas as gpd

    pts = gpd.points_from_xy(df.x, df.y, crs=CRS)
    ok = np.isfinite(df.x.values) & np.isfinite(df.y.values)
    d = np.full(len(df), np.nan)
    lab = np.full(len(df), np.nan)
    ck = np.full(len(df), np.nan)
    idx = np.flatnonzero(ok)
    (ip, jg), dist = tree.query_nearest(pts[idx], max_distance=max_dist_m, return_distance=True,
                                        all_matches=False)
    i = idx[ip]
    d[i] = dist
    lab[i] = patches.label.values[jg]
    ck[i] = patches.coast_km.values[jg]
    out = df.copy()
    out["dist_loss_m"], out["loss_label"], out["loss_coast_km"] = d, lab, ck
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
    p = p[p.coast_km <= a.max_coast_km]
    if a.loss_labels:
        p = p[p.label.isin([int(v) for v in a.loss_labels.split(",")])]
    p = p.reset_index(drop=True)
    print(f"{len(p):,} loss patch pieces within {a.max_coast_km} km of the coast")
    tree = STRtree(p.geometry.values)

    pq = run / "cfs_samples.parquet"
    s = tag(pd.read_parquet(pq), p, tree, a.max_dist_m)
    s.to_parquet(pq, index=False)
    s.to_csv(run / "cfs_samples.csv.gz", index=False, float_format="%.5g")
    q = s.dist_loss_m
    print(f"samples: {len(s):,} pixels; within 250/500/1000/2000/5000 m: " + ", ".join(
        f"{(q <= b).mean():.1%}" for b in (250, 500, 1000, 2000, 5000)) +
        f"; none within {a.max_dist_m / 1000:g} km: {q.isna().mean():.1%}")
    w = run / "wells_phenometrics.csv"
    if w.exists():
        wd = pd.read_csv(w, dtype={"huc8": str, "river_id": str})
        wd = tag(wd, p, tree, a.max_dist_m)
        wd.to_csv(w, index=False)
        print(f"wells: {len(wd)} rows, median distance to loss "
              f"{wd.dist_loss_m.median():.0f} m")


if __name__ == "__main__":
    main()
