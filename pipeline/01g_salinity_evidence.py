"""Step 1g: public salinity observations for the rivers in the analysis.

Substantiates, river by river, that the "exposed" reach actually sees salt water, and finds
how far upriver salt has been measured, from public monitoring data:

  Water Quality Portal (WQP; www.waterqualitydata.us): discrete Salinity and Specific
  conductance results from USGS (NWIS), EPA STORET/WQX (state agencies, NERRS,
  universities, tribes) since --start, per HUC8.

Specific conductance (uS/cm at 25 C) is converted to practical salinity with PSS-78.
Each station is summarised (n, years, median, 90th percentile, max), snapped to the
NHDPlus HR network (nearest network flowline within --snap-m; swirs.nhd) and given its
channel distance to the salt-water edge (salt tables from 01f), like the swamp pixels.

Per river (`river_id` of the samples):
  salt_reach_km    farthest channel distance of a station whose 90th-percentile salinity is
                   >= --fresh-ppt (0.5 ppt, the oligohaline limit): how far salt reaches
  brackish_reach_km  same for median salinity >= --brackish-ppt (2 ppt)
  evidence         substantiated     a station within the exposed reach (channel <= --exposed-km)
                                     has p90 >= 0.5 ppt
                   fresh_measured    stations in the exposed reach, none reaching 0.5 ppt
                   no_data           no station in the exposed reach
  ctrl_limit_km    salt_reach_km + --margin-km: step 04 keeps controls only above this
                   (data-driven version of config/river_overrides.csv)

Outputs (in --out):
  wqp_<huc8>.csv          raw WQP results (cache; delete to refresh)
  stations.csv            one row per station with its summary, river and channel_km
  river_evidence.csv      one row per river
  override_candidates.csv rivers whose measured salt reaches beyond the exposed limit

Example:
  python3 pipeline/01g_salinity_evidence.py --samples runs/v1/cfs_samples.parquet \\
      --nhd data/nhdplus --out data/salinity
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

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from swirs import nhd  # noqa: E402
from swirs.grid import CRS  # noqa: E402

WQP = "https://www.waterqualitydata.us/data/{kind}/search"
UA = {"User-Agent": "DetectingSalinityRS-salinity-evidence"}
CHARS = ["Salinity", "Specific conductance"]


def pss78(sc_us_cm, t=25.0):
    """Practical salinity from conductivity (uS/cm) at temperature t (PSS-78)."""
    a = (0.0080, -0.1692, 25.3851, 14.0941, -7.0261, 2.7081)
    b = (0.0005, -0.0056, -0.0066, -0.0375, 0.0636, -0.0144)
    c = (0.6766097, 2.00564e-2, 1.104259e-4, -6.9698e-7, 1.0031e-9)
    rt35 = c[0] + c[1] * t + c[2] * t ** 2 + c[3] * t ** 3 + c[4] * t ** 4
    r = np.asarray(sc_us_cm, float) / 42914.0 / rt35
    r = np.clip(r, 0, None)
    k = (t - 15) / (1 + 0.0162 * (t - 15))
    s = sum(a[i] * r ** (i / 2) for i in range(6)) + k * sum(b[i] * r ** (i / 2) for i in range(6))
    return np.clip(s, 0, None)


def fetch(kind, huc8, start, dest=None):
    params = [("huc", huc8), ("mimeType", "csv"), ("zip", "no"), ("startDateLo", start)]
    params += [("characteristicName", c) for c in CHARS]
    if kind == "Result":
        params.append(("dataProfile", "narrowResult"))
    for k in range(4):
        try:
            r = requests.get(WQP.format(kind=kind), params=params, headers=UA, timeout=600)
            r.raise_for_status()
            if dest:
                Path(dest).write_bytes(r.content)
            return pd.read_csv(io.BytesIO(r.content), low_memory=False) if r.content.strip() else pd.DataFrame()
        except Exception as e:  # retry with backoff
            if k == 3:
                raise
            print(f"  retry {kind} {huc8}: {e!r}", flush=True)
            time.sleep(5 * 2 ** k)


def load_huc8(huc8, out, start):
    rp, sp = out / f"wqp_{huc8}.csv", out / f"wqp_sites_{huc8}.csv"
    res = pd.read_csv(rp, low_memory=False) if rp.exists() and rp.stat().st_size else (
        fetch("Result", huc8, start, rp) if not rp.exists() else pd.DataFrame())
    sit = pd.read_csv(sp, low_memory=False) if sp.exists() and sp.stat().st_size else (
        fetch("Station", huc8, start, sp) if not sp.exists() else pd.DataFrame())
    return res, sit


def to_salinity(res):
    """ResultMeasureValue -> salinity (ppt), from Salinity or Specific conductance rows."""
    v = pd.to_numeric(res["ResultMeasureValue"], errors="coerce")
    u = res["ResultMeasure/MeasureUnitCode"].astype(str).str.lower().str.replace(" ", "")
    ch = res["CharacteristicName"]
    sal = pd.Series(np.nan, index=res.index)
    m = (ch == "Salinity") & u.isin(["ppt", "ppth", "psu", "pss", "‰", "nan", "ppt(psu)", "g/kg"])
    sal[m] = v[m]
    m2 = (ch == "Salinity") & u.isin(["mg/l", "mg/kg"])
    sal[m2] = v[m2] / 1000.0
    sc = pd.Series(np.nan, index=res.index)
    for unit, f in (("us/cm", 1.0), ("us/cm@25c", 1.0), ("umho/cm", 1.0), ("umho/cm@25c", 1.0),
                    ("ms/cm", 1000.0), ("ms/cm@25c", 1000.0), ("mmho/cm", 1000.0)):
        mm = (ch == "Specific conductance") & (u == unit)
        sc[mm] = v[mm] * f
    ok = sc.notna() & (sc > 0) & (sc < 80000)
    sal[ok] = pss78(sc[ok])
    sal[(sal < 0) | (sal > 50)] = np.nan
    return sal


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--samples", nargs="+", default=["runs/v1/cfs_samples.parquet"],
                    help="pixel samples (river_id, huc8); several files (e.g. seeds) are pooled")
    ap.add_argument("--huc8", nargs="*", help="HUC8s to query (default: those of the samples' rivers)")
    ap.add_argument("--nhd", default="data/nhdplus")
    ap.add_argument("--out", default="data/salinity")
    ap.add_argument("--start", default="01-01-1990", help="WQP startDateLo (MM-DD-YYYY)")
    ap.add_argument("--snap-m", type=float, default=500.0)
    ap.add_argument("--fresh-ppt", type=float, default=0.5)
    ap.add_argument("--brackish-ppt", type=float, default=2.0)
    ap.add_argument("--reach-ppt", type=float, default=2.0,
                    help="p90 salinity that extends the measured salt reach (the 0.5 ppt fresh limit "
                         "still substantiates a river; 0.5-2 ppt p90 is within hard fresh water on "
                         "the Texas coastal plain, docs/figures/salinity_override_candidates.png)")
    ap.add_argument("--exposed-km", type=float, default=10.0)
    ap.add_argument("--margin-km", type=float, default=5.0)
    ap.add_argument("--min-obs", type=int, default=3, help="results needed to summarise a station")
    ap.add_argument("--sources", default="data/salinity/sources",
                    help="station summaries from pipeline/01h_salinity_sources.py (CRMS, CO-OPS, NWIS daily "
                         "values, TWDB, CDEC, CEDEN, ERDDAP) pooled with WQP; '' to use WQP only. Porewater "
                         "files (*_porewater.csv) are not used for channel evidence")
    ap.add_argument("--huc8-gpkg", default="data/wbd_hu8.gpkg")
    ap.add_argument("--reach-min-obs", type=int, default=10,
                    help="results a station needs to extend or stop the measured salt reach")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    s = pd.concat([pd.read_parquet(f, columns=["river_id", "huc8", "river_name"]) if f.endswith(".parquet")
                   else pd.read_csv(f, usecols=["river_id", "huc8", "river_name"], dtype=str)
                   for f in a.samples], ignore_index=True)
    s["river_id"] = s.river_id.astype(str).str.replace(r"\.0$", "", regex=True).replace({"nan": "", "<NA>": ""})
    s = s[s.river_id.astype(str).str.len() > 0]
    s["huc8"] = s.huc8.astype(str).str.zfill(8)
    hucs = sorted(a.huc8 or s.huc8.dropna().unique())
    rivers = s.groupby("river_id").agg(river_name=("river_name", "first"), n_px=("huc8", "size"))
    print(f"{len(rivers)} rivers in the samples, {len(hucs)} HUC8s to query", flush=True)

    rs, ss = [], []
    for i, h in enumerate(hucs, 1):
        res, sit = load_huc8(h, out, a.start)
        print(f"  {i}/{len(hucs)} HUC8 {h}: {len(res):,} results, {len(sit):,} sites", flush=True)
        if len(res):
            rs.append(res)
        if len(sit):
            ss.append(sit)
    if not rs:
        sys.exit("no WQP results")
    res = pd.concat(rs, ignore_index=True)
    sit = pd.concat(ss, ignore_index=True).drop_duplicates("MonitoringLocationIdentifier")
    res["sal"] = to_salinity(res)
    res["year"] = pd.to_datetime(res["ActivityStartDate"], errors="coerce").dt.year
    res = res.dropna(subset=["sal"])
    st = res.groupby("MonitoringLocationIdentifier").agg(
        n=("sal", "size"), first_year=("year", "min"), last_year=("year", "max"),
        sal_median=("sal", "median"), sal_p90=("sal", lambda x: x.quantile(0.9)), sal_max=("sal", "max"),
        org=("OrganizationIdentifier", "first"))
    st = st[st.n >= a.min_obs]
    keep = ["MonitoringLocationIdentifier", "MonitoringLocationName", "MonitoringLocationTypeName",
            "HUCEightDigitCode", "LatitudeMeasure", "LongitudeMeasure", "ProviderName"]
    st = st.join(sit[[k for k in keep if k in sit]].set_index("MonitoringLocationIdentifier"), how="left")
    st["ProviderName"] = st.get("ProviderName", "WQP")
    st["kind"], st["medium"] = "discrete", "surface"
    # other sources (01h): daily means for continuous records, so n counts days
    if a.sources and Path(a.sources).is_dir():
        ex = [pd.read_csv(f) for f in sorted(Path(a.sources).glob("*.csv")) if "porewater" not in f.name]
        ex = [e for e in ex if len(e)]
        if ex:
            ex = pd.concat(ex, ignore_index=True).set_index("MonitoringLocationIdentifier")
            ex = ex[~ex.index.isin(st.index)]
            print("other sources: " + ", ".join(f"{k} {v}" for k, v in ex.ProviderName.value_counts().items()),
                  flush=True)
            st = pd.concat([st, ex])
    st = st[st.n >= a.min_obs]
    st = st.dropna(subset=["LatitudeMeasure", "LongitudeMeasure"])
    # channel surface water only: wells, springs, lakes and reservoirs measure groundwater or
    # standing water whose conductance says nothing about tidal salt in the channel
    typ = st.MonitoringLocationTypeName.fillna("")
    surf = typ.str.match(r"(River|Stream|Estuary|Canal|Other-Surface Water|Ocean)", case=False) & \
        ~typ.str.contains("BEACH", case=False)
    print(f"{surf.sum()} of {len(st)} stations are channel/estuary surface water "
          f"(dropped: {typ[~surf].value_counts().head(6).to_dict()})", flush=True)
    st = st[surf]
    g = gpd.GeoDataFrame(st, geometry=gpd.points_from_xy(st.LongitudeMeasure, st.LatitudeMeasure),
                         crs="EPSG:4269").to_crs(CRS)
    g["huc8"] = g.HUCEightDigitCode.astype("string").str.replace(r"\.0$", "", regex=True).str.zfill(8)
    miss = g.huc8.isna() | ~g.huc8.str.fullmatch(r"\d{8}").fillna(False)
    if miss.any():  # sources without a HUC code: spatial join to WBD HUC8
        hu = gpd.read_file(a.huc8_gpkg).to_crs(CRS)
        hc = next(c for c in hu.columns if c.lower() == "huc8")
        j = gpd.sjoin(g.loc[miss, ["geometry"]], hu[[hc, "geometry"]], how="left", predicate="within")
        j = j[~j.index.duplicated()]
        g.loc[miss, "huc8"] = j[hc].astype("string").values
    g = g.dropna(subset=["huc8"])

    # station channel distance to the salt-water edge (nearest network flowline)
    parts = []
    for hu4, idx in g.groupby(g.huc8.str[:4]).groups.items():
        fl = nhd.load_flowlines(a.nhd, [hu4])
        if fl.empty:
            continue
        cd = nhd.channel_distance(g.loc[idx], fl, a.snap_m)
        parts.append(cd[["river_id", "river_name", "channel_km", "snap_m", "drain"]
                        if "drain" in cd else ["river_id", "river_name", "channel_km", "snap_m"]])
    cd = pd.concat(parts)
    g = g.join(cd, rsuffix="_nhd")
    g["river_id"] = g.river_id.astype("Int64").astype(str).replace("<NA>", "")
    stations = pd.DataFrame(g.drop(columns="geometry"))
    stations["x"], stations["y"] = g.geometry.x, g.geometry.y
    stations.reset_index().to_csv(out / "stations.csv", index=False)
    on = stations[stations.river_id.isin(rivers.index) & stations.channel_km.notna()]
    print(f"{len(stations)} stations with >= {a.min_obs} salinity/conductance results; "
          f"{len(on)} on the samples' rivers", flush=True)

    rows = []
    for rid, r in rivers.iterrows():
        o = on[on.river_id == rid]
        # measured salt reach: walk upstream from the edge over well-sampled stations and stop
        # at two consecutive fresh ones (one fresh side channel near the mouth does not end it),
        # so isolated salty readings far upstream (effluent, irrigation return) do not extend it
        o = o.sort_values("channel_km")
        w = o[o.n >= a.reach_min_obs]
        fr = (w.sal_p90 < a.fresh_ppt).values
        two = np.flatnonzero(fr & np.append(fr[1:], True))
        fresh_wall = w.channel_km.values[two[0]] if len(two) else np.inf
        below = o[o.channel_km < fresh_wall]
        salty = below[(below.sal_p90 >= a.reach_ppt) & (below.n >= a.reach_min_obs)]
        brack = below[(below.sal_median >= a.brackish_ppt) & (below.n >= a.reach_min_obs)]
        exp = o[o.channel_km <= a.exposed_km]
        ev = ("substantiated" if (exp.sal_p90 >= a.fresh_ppt).any() else
              "fresh_measured" if len(exp) else "no_data")
        reach = float(salty.channel_km.max()) if len(salty) else np.nan
        rows.append(dict(river_id=rid, river_name=r.river_name, n_px=int(r.n_px), n_stations=len(o),
                         n_stations_exposed=len(exp), evidence=ev,
                         exposed_p90_max=float(exp.sal_p90.max()) if len(exp) else np.nan,
                         salt_reach_km=reach,
                         brackish_reach_km=float(brack.channel_km.max()) if len(brack) else np.nan,
                         ctrl_limit_km=reach + a.margin_km if np.isfinite(reach) else np.nan,
                         stations=";".join(o.sort_values("channel_km").index.astype(str)[:20])))
    rv = pd.DataFrame(rows).sort_values("n_px", ascending=False)
    rv.to_csv(out / "river_evidence.csv", index=False)
    # candidates are listed on the loose 0.5 ppt reach so that marginal rivers are still reviewed
    rows_loose = {}
    for rid in rv.river_id:
        o = on[(on.river_id == rid) & (on.n >= a.reach_min_obs)].sort_values("channel_km")
        fr = (o.sal_p90 < a.fresh_ppt).values
        two = np.flatnonzero(fr & np.append(fr[1:], True))
        wall = o.channel_km.values[two[0]] if len(two) else np.inf
        sl = o[(o.channel_km < wall) & (o.sal_p90 >= a.fresh_ppt)]
        rows_loose[rid] = float(sl.channel_km.max()) if len(sl) else np.nan
    rv["salt_reach_05_km"] = rv.river_id.map(rows_loose)
    rv.to_csv(out / "river_evidence.csv", index=False)
    oc = rv[(rv.salt_reach_05_km > a.exposed_km) | (rv.salt_reach_km > a.exposed_km)]
    oc.to_csv(out / "override_candidates.csv", index=False)
    w = rv.groupby("evidence").agg(rivers=("river_id", "size"), pixels=("n_px", "sum"))
    print(w.to_string())
    print(f"{len(oc)} rivers with salt (p90 >= {a.fresh_ppt} ppt, or reach p90 >= {a.reach_ppt}) measured > {a.exposed_km:g} channel-km "
          f"above the edge -> override_candidates.csv")
    print(f"-> {out}/river_evidence.csv, stations.csv")


if __name__ == "__main__":
    main()
