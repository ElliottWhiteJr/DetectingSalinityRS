"""Groundwater salinity context for the sampled rivers, from USGS wells (full history).

Shallow groundwater that is brackish beside a river's lower reach is salt the swamp roots can
reach even where the channel itself reads fresh (saltwater intrusion, relict marine water, or
brackish water pushed inland along the channel). This step builds that context; it is reported
next to the channel evidence of pipeline/01g_salinity_evidence.py, not used to classify rivers.

Data: the Water Quality Portal, providers=NWIS, siteType=Well, characteristics Salinity,
Specific conductance and Chloride, with no start date, so historical records back to the
1900s are kept. Per HUC8 of the sampled rivers; cached as data/salinity/gw/gw_<huc8>.csv and
gw_sites_<huc8>.csv.

Salinity per sample, in order of preference: Salinity (ppt); specific conductance by PSS-78;
chloride by the seawater ratio S = 1.80655 x Cl (g/kg) (flagged `cl_derived`; it reads high for
non-marine chloride such as brines and road salt).

Per well: n, first/last year, median, p90, max, the median before 1990 and from 1990 on, well
depth (ft) and aquifer. Wells are snapped to the river network within 2 km
(swirs.nhd.channel_distance), which gives each a river and a channel distance to the salt edge.

Per river (river_groundwater.csv): wells within 2 km of the river and <= 50 channel-km above
the edge; shallow wells (depth <= 100 ft, the aquifer swamp roots and surface water exchange
with); the median and p90 of shallow-well median salinity; the share of shallow wells with a
median >= 0.5 and >= 2 ppt; the farthest channel-km with a brackish (median >= 2 ppt) shallow
well; and the pre-1990 vs 1990+ medians where both eras have wells.

Outputs: data/salinity/gw/wells.csv, river_groundwater.csv (copied to docs/tables/salinity/).
"""
import argparse
import io
import sys
import time
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from swirs import nhd  # noqa: E402
from swirs.grid import CRS  # noqa: E402

WQP = "https://www.waterqualitydata.us/data/{kind}/search"
UA = {"User-Agent": "salinity-evidence-research-pipeline"}
CHARS = ["Salinity", "Specific conductance", "Chloride"]


def pss78(sc_us_cm, t=25.0):
    r = np.asarray(sc_us_cm, float) / 53087.0
    a = [0.0080, -0.1692, 25.3851, 14.0941, -7.0261, 2.7081]
    b = [0.0005, -0.0056, -0.0066, -0.0375, 0.0636, -0.0144]
    dt = t - 15.0
    rr = np.sqrt(np.clip(r, 0, None))
    s = sum(a[i] * rr ** i for i in range(6)) + dt / (1 + 0.0162 * dt) * sum(b[i] * rr ** i for i in range(6))
    return np.where(r > 0, s, np.nan)


def fetch(kind, huc8, dest):
    params = [("huc", huc8), ("siteType", "Well"), ("providers", "NWIS"), ("mimeType", "csv"), ("zip", "no")]
    params += [("characteristicName", c) for c in CHARS]
    if kind == "Result":
        params.append(("dataProfile", "narrowResult"))
    for k in range(4):
        try:
            r = requests.get(WQP.format(kind=kind), params=params, headers=UA, timeout=900)
            r.raise_for_status()
            Path(dest).write_bytes(r.content)
            return
        except Exception as e:
            if k == 3:
                raise
            print(f"  retry {kind} {huc8}: {e!r}", flush=True)
            time.sleep(5 * 2 ** k)


def load(huc8, out):
    rp, sp = out / f"gw_{huc8}.csv", out / f"gw_sites_{huc8}.csv"
    if not rp.exists():
        fetch("Result", huc8, rp)
    if not sp.exists():
        fetch("Station", huc8, sp)
    rd = lambda p: pd.read_csv(p, low_memory=False) if p.stat().st_size > 10 else pd.DataFrame()
    return rd(rp), rd(sp)


def to_salinity(res):
    v = pd.to_numeric(res["ResultMeasureValue"], errors="coerce")
    u = res["ResultMeasure/MeasureUnitCode"].astype(str).str.lower().str.replace(" ", "")
    ch = res["CharacteristicName"]
    sal = pd.Series(np.nan, index=res.index)
    src = pd.Series("", index=res.index)
    m = (ch == "Salinity") & u.isin(["ppt", "ppth", "psu", "pss", "nan", "g/kg"])
    sal[m], src[m] = v[m], "salinity"
    sc = pd.Series(np.nan, index=res.index)
    for unit, f in (("us/cm", 1.0), ("us/cm@25c", 1.0), ("umho/cm", 1.0), ("umho/cm@25c", 1.0),
                    ("ms/cm", 1000.0), ("ms/cm@25c", 1000.0)):
        mm = (ch == "Specific conductance") & (u == unit)
        sc[mm] = v[mm] * f
    ok = sc.notna() & (sc > 0) & (sc < 120000)
    sal[ok], src[ok] = pss78(sc[ok]), "conductance"
    cl = (ch == "Chloride") & u.isin(["mg/l", "mg/lascl"])
    res = res.assign(sal=sal, src=src, cl_sal=np.where(cl, 1.80655 * v / 1000.0, np.nan))
    return res


def river_context(w, rid, a):
    o = w[(w.river_id == rid) & (w.channel_km <= a.max_channel_km)]
    sh = o[o.depth_ft <= a.shallow_ft]
    pre, post = sh[sh.med_pre1990.notna()], sh[sh.med_1990on.notna()]
    br = sh[sh.sal_median >= 2]
    return dict(n_wells=len(o), n_shallow=len(sh), n_shallow_unknown_depth=int(o.depth_ft.isna().sum()),
                shallow_median_ppt=sh.sal_median.median() if len(sh) else np.nan,
                shallow_p90_ppt=sh.sal_median.quantile(0.9) if len(sh) else np.nan,
                share_shallow_ge05=(sh.sal_median >= 0.5).mean() if len(sh) else np.nan,
                share_shallow_ge2=(sh.sal_median >= 2).mean() if len(sh) else np.nan,
                brackish_gw_reach_km=br.channel_km.max() if len(br) else np.nan,
                shallow_pre1990_median=pre.med_pre1990.median() if len(pre) else np.nan,
                shallow_1990on_median=post.med_1990on.median() if len(post) else np.nan,
                n_shallow_pre1990=len(pre), n_shallow_1990on=len(post),
                cl_derived_share=o.cl_derived.mean() if len(o) else np.nan,
                first_year=o.first_year.min() if len(o) else np.nan,
                last_year=o.last_year.max() if len(o) else np.nan)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples", nargs="+", default=["runs/v1/cfs_samples.parquet"])
    ap.add_argument("--nhd", default="data/nhdplus")
    ap.add_argument("--out", default="data/salinity/gw")
    ap.add_argument("--snap-m", type=float, default=2000.0)
    ap.add_argument("--shallow-ft", type=float, default=100.0)
    ap.add_argument("--max-channel-km", type=float, default=50.0)
    ap.add_argument("--min-obs", type=int, default=1)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    s = pd.concat([pd.read_parquet(f, columns=["river_id", "huc8", "river_name"]) for f in a.samples])
    s["river_id"] = s.river_id.astype(str).str.replace(r"\.0$", "", regex=True)
    s = s[~s.river_id.isin(["", "nan", "<NA>"])]
    s["huc8"] = s.huc8.astype(str).str.zfill(8)
    rivers = s.groupby("river_id").agg(river_name=("river_name", "first"), n_px=("huc8", "size"))
    hucs = sorted(s.huc8.unique())
    print(f"{len(rivers)} rivers, {len(hucs)} HUC8s", flush=True)

    rs, ss = [], []
    for i, h in enumerate(hucs, 1):
        r, t = load(h, out)
        print(f"  {i}/{len(hucs)} {h}: {len(r):,} well results, {len(t):,} wells", flush=True)
        if len(r):
            rs.append(r)
        if len(t):
            ss.append(t)
    res = to_salinity(pd.concat(rs, ignore_index=True))
    sit = pd.concat(ss, ignore_index=True).drop_duplicates("MonitoringLocationIdentifier")
    res["date"] = pd.to_datetime(res["ActivityStartDate"], errors="coerce")
    res["year"] = res.date.dt.year
    # one value per well-date: measured salinity / conductance first, chloride only if neither
    key = ["MonitoringLocationIdentifier", "date"]
    meas = res.dropna(subset=["sal"]).groupby(key).sal.mean()
    clv = res.dropna(subset=["cl_sal"]).groupby(key).cl_sal.mean()
    v = pd.concat([meas.rename("sal").to_frame().assign(cl_derived=False),
                   clv[~clv.index.isin(meas.index)].rename("sal").to_frame().assign(cl_derived=True)])
    v = v[(v.sal >= 0) & (v.sal <= 60)].reset_index()
    v["year"] = v.date.dt.year
    st = v.groupby("MonitoringLocationIdentifier").agg(
        n=("sal", "size"), first_year=("year", "min"), last_year=("year", "max"),
        sal_median=("sal", "median"), sal_p90=("sal", lambda x: x.quantile(0.9)), sal_max=("sal", "max"),
        cl_derived=("cl_derived", "mean"))
    st["cl_derived"] = st.cl_derived > 0.5
    st["med_pre1990"] = v[v.year < 1990].groupby("MonitoringLocationIdentifier").sal.median()
    st["med_1990on"] = v[v.year >= 1990].groupby("MonitoringLocationIdentifier").sal.median()
    st = st[st.n >= a.min_obs]
    keep = ["MonitoringLocationIdentifier", "MonitoringLocationName", "LatitudeMeasure", "LongitudeMeasure",
            "HUCEightDigitCode", "WellDepthMeasure/MeasureValue", "WellDepthMeasure/MeasureUnitCode",
            "AquiferName", "AquiferTypeName"]
    st = st.join(sit[[k for k in keep if k in sit]].set_index("MonitoringLocationIdentifier"), how="left")
    dep = pd.to_numeric(st["WellDepthMeasure/MeasureValue"], errors="coerce")
    unit = st["WellDepthMeasure/MeasureUnitCode"].astype(str).str.lower()
    st["depth_ft"] = np.where(unit.str.startswith("m"), dep * 3.28084, dep)
    st = st.dropna(subset=["LatitudeMeasure", "LongitudeMeasure"])
    g = gpd.GeoDataFrame(st, geometry=gpd.points_from_xy(st.LongitudeMeasure, st.LatitudeMeasure),
                         crs="EPSG:4269").to_crs(CRS)
    g["huc8"] = g.HUCEightDigitCode.astype("string").str.replace(r"\.0$", "", regex=True).str.zfill(8)
    parts = []
    for hu4, idx in g.groupby(g.huc8.str[:4]).groups.items():
        fl = nhd.load_flowlines(a.nhd, [hu4])
        if fl.empty:
            continue
        cd = nhd.channel_distance(g.loc[idx], fl, a.snap_m)
        parts.append(cd[["river_id", "river_name", "channel_km", "snap_m"]])
    g = g.join(pd.concat(parts), rsuffix="_nhd")
    g["river_id"] = g.river_id.astype("Int64").astype(str).replace("<NA>", "")
    w = pd.DataFrame(g.drop(columns="geometry"))
    w["x"], w["y"] = g.geometry.x, g.geometry.y
    w.reset_index().to_csv(out / "wells.csv", index=False)
    print(f"{len(w):,} USGS wells with salinity, conductance or chloride "
          f"({int(w.cl_derived.sum()):,} chloride-only); {int((w.depth_ft <= a.shallow_ft).sum()):,} "
          f"<= {a.shallow_ft:g} ft; {int(w.river_id.isin(rivers.index).sum()):,} within "
          f"{a.snap_m:g} m of a sampled river; records {int(w.first_year.min())}-{int(w.last_year.max())}",
          flush=True)
    rows = [dict(river_id=rid, river_name=r.river_name, n_px=int(r.n_px), **river_context(w, rid, a))
            for rid, r in rivers.iterrows()]
    rv = pd.DataFrame(rows).sort_values("n_px", ascending=False)
    rv.to_csv(out / "river_groundwater.csv", index=False)
    d = ROOT / "docs/tables/salinity"
    d.mkdir(parents=True, exist_ok=True)
    rv.to_csv(d / "river_groundwater.csv", index=False)
    print(rv[rv.n_wells > 0].head(25).round(2).drop(columns=["river_id"]).to_string(index=False))


if __name__ == "__main__":
    main()
