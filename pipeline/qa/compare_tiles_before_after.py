"""Compare well-tile phenometrics before (token-expiry losses) and after the SAS fix."""
from pathlib import Path
import argparse, json, glob, sys
import numpy as np, pandas as pd, rasterio
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from swirs.metrics import METRICS
from swirs.tile import EPOCHS

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--run", default="runs/v1")
ap.add_argument("--old", required=True, help="dir with <tile>/<tile>_<y0>_<y1>.tif from the earlier run")
ap.add_argument("--out", default=None)
ARGS = ap.parse_args()
RUN, OLD = Path(ARGS.run), Path(ARGS.old)
wells = pd.read_csv(RUN / "tiles_wells.csv").tile_id
rows = []
for t in wells:
    for y0, y1 in EPOCHS:
        fo, fn = OLD / t / f"{t}_{y0}_{y1}.tif", RUN / "tiles" / t / f"{t}_{y0}_{y1}.tif"
        if not (fo.exists() and fn.exists()):
            continue
        with rasterio.open(fo) as a, rasterio.open(fn) as b:
            A, B = a.read().astype("float64"), b.read().astype("float64")
        m = {k: i for i, k in enumerate(METRICS)}
        va, vb = np.isfinite(A[m["p50"]]), np.isfinite(B[m["p50"]])
        both = va & vb
        r = {"tile": t, "epoch": f"{y0}-{y1}", "valid_px_before": int(va.sum()), "valid_px_after": int(vb.sum()),
             "nobs_med_before": np.nanmedian(A[m["nobs"]][both]), "nobs_med_after": np.nanmedian(B[m["nobs"]][both])}
        r["nobs_gain_pct"] = 100 * (r["nobs_med_after"] / r["nobs_med_before"] - 1)
        for k in ("p50", "gs", "ds", "amp", "gs_ds", "slope", "peak_doy"):
            d = (B[m[k]] - A[m[k]])[both]
            r[f"{k}_bias"] = np.nanmedian(d)
            r[f"{k}_mad"] = np.nanmedian(np.abs(d))
            r[f"{k}_r"] = np.corrcoef(A[m[k]][both], B[m[k]][both])[0, 1] if both.sum() > 10 else np.nan
        rows.append(r)
d = pd.DataFrame(rows)
out = Path(ARGS.out or RUN / "stats" / "qa" / "well_tiles_before_after.csv"); out.parent.mkdir(parents=True, exist_ok=True)
d.to_csv(out, index=False)
pd.set_option("display.width", 250)
cols = ["tile", "epoch", "valid_px_before", "valid_px_after", "nobs_med_before", "nobs_med_after", "nobs_gain_pct",
        "p50_bias", "p50_mad", "amp_mad", "gs_ds_mad", "p50_r", "amp_r"]
print(d[cols].round(3).to_string(index=False))
print("\nby epoch (median over tiles):")
print(d.groupby("epoch")[["nobs_gain_pct", "p50_mad", "gs_mad", "amp_mad", "gs_ds_mad", "slope_mad", "peak_doy_mad", "p50_r", "amp_r"]].median().round(4))
# well-pixel values: old wells_phenometrics vs the new extraction, when available
print(f"\n-> {out}")
