"""Salinity station summaries from sources outside the Water Quality Portal.

Each source writes data/salinity/sources/<source>.csv in the station schema that
pipeline/01g_salinity_evidence.py uses for WQP, so 01g can pool them:

  MonitoringLocationIdentifier, MonitoringLocationName, MonitoringLocationTypeName,
  LatitudeMeasure, LongitudeMeasure, n, first_year, last_year, sal_median, sal_p90, sal_max,
  org, ProviderName, kind (discrete | continuous), medium (surface | porewater)

Continuous records are reduced to daily means first, so n counts days and the quantiles are
of daily means (one sonde does not outweigh many discrete stations by its sampling rate).
Raw downloads are cached under data/salinity/<source>/.

Sources:
  crms     Louisiana CPRA Coastwide Reference Monitoring System: the CIMS full-table exports
           CRMS_Continuous_Hydrographic.zip (hourly sondes) and CRMS_Discrete_Hydrographic.zip
           (surface water and soil porewater), downloaded from cims.coastal.la.gov once.
  coops    NOAA CO-OPS water-level / PORTS stations with conductivity (api.tidesandcurrents.noaa.gov)
  nwis     USGS continuous sondes: daily values of salinity (00480) and specific conductance
           (00095) from the NWIS dv service (waterservices.usgs.gov)
  nerrs    NERRS System-Wide Monitoring Program water-quality sondes, NCEI archive (yearly CSV)
  twdb     Texas Water Development Board coastal datasondes (waterdatafortexas.org/coastal API)
  cdec     California DWR CDEC electrical-conductivity sensors (cdec.water.ca.gov)
  ceden    California Environmental Data Exchange Network water chemistry (data.ca.gov CKAN
           datastore): salinity and specific conductivity, discrete
  erddap   IOOS regional ERDDAP servers (CeNCOOS, SCCOOS, NANOOS): fixed-station salinity
           time series, daily means computed by the server (orderByMean)
"""
import argparse
import io
import json
import sys
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
UA = {"User-Agent": "salinity-evidence-research-pipeline"}
COLS = ["MonitoringLocationIdentifier", "MonitoringLocationName", "MonitoringLocationTypeName",
        "LatitudeMeasure", "LongitudeMeasure", "n", "first_year", "last_year", "sal_median",
        "sal_p90", "sal_max", "org", "ProviderName", "kind", "medium"]
# lon/lat boxes of the coastal frame (Gulf + Atlantic, Pacific)
BOX_GA = (-98.0, 24.0, -66.5, 45.5)
BOX_PAC = (-125.5, 32.0, -116.5, 49.2)


def pss78(sc_us_cm, t=25.0):
    """Practical salinity from specific conductance at 25 C (uS/cm), PSS-78."""
    r = np.asarray(sc_us_cm, float) / 53087.0
    a = [0.0080, -0.1692, 25.3851, 14.0941, -7.0261, 2.7081]
    b = [0.0005, -0.0056, -0.0066, -0.0375, 0.0636, -0.0144]
    k = 0.0162
    dt = t - 15.0
    rr = np.sqrt(np.clip(r, 0, None))
    s = sum(a[i] * rr ** i for i in range(6)) + dt / (1 + k * dt) * sum(b[i] * rr ** i for i in range(6))
    return np.where(r > 0, s, np.nan)


def get(url, params=None, timeout=300, tries=4, **kw):
    for k in range(tries):
        try:
            r = requests.get(url, params=params, headers=UA, timeout=timeout, **kw)
            r.raise_for_status()
            return r
        except Exception as e:
            if k == tries - 1:
                raise
            print(f"  retry {url}: {e!r}", flush=True)
            time.sleep(5 * 2 ** k)


def summarise(daily, meta, kind, medium):
    """daily: DataFrame(sid, date, sal); meta: DataFrame indexed by sid with name/type/lat/lon/org/provider."""
    d = daily.dropna(subset=["sal"])
    d = d[(d.sal >= 0) & (d.sal <= 50)]
    d["year"] = pd.to_datetime(d.date).dt.year
    st = d.groupby("sid").agg(n=("sal", "size"), first_year=("year", "min"), last_year=("year", "max"),
                              sal_median=("sal", "median"), sal_p90=("sal", lambda x: x.quantile(0.9)),
                              sal_max=("sal", "max"))
    st = st.join(meta, how="left")
    st.index.name = "MonitoringLocationIdentifier"
    st["kind"], st["medium"] = kind, medium
    st = st.reset_index()
    for c in COLS:
        if c not in st:
            st[c] = np.nan
    return st[COLS]


def write(df, name):
    out = ROOT / "data/salinity/sources"
    out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out / f"{name}.csv", index=False)
    print(f"{name}: {len(df)} stations, {int(df.n.sum()):,} station-days/samples -> {out / name}.csv",
          flush=True)


# ------------------------------------------------------------------ CRMS
def crms(a):
    d = ROOT / "data/salinity/crms"
    # continuous hourly sondes -> daily means (streamed; the CSV is 15 GB)
    zf = zipfile.ZipFile(d / "CRMS_Continuous_Hydrographic.zip")
    name = next(n for n in zf.namelist() if n.endswith(".csv"))
    hdr = pd.read_csv(zf.open(name), nrows=0, encoding_errors="replace").columns
    pick = {c: c for c in hdr if c.startswith(("Station ID", "Date", "Sensor Environment",
                                               "Adjusted Salinity", "Adjusted Specific Conductance",
                                               "Organization Name", "Latitude", "Longitude"))}
    acc, meta = [], {}
    for i, ch in enumerate(pd.read_csv(zf.open(name), usecols=list(pick), chunksize=2_000_000,
                                       encoding_errors="replace", low_memory=False)):
        sid = ch[[c for c in ch.columns if c.startswith("Station ID")][0]]
        date = ch[[c for c in ch.columns if c.startswith("Date")][0]]
        env = ch[[c for c in ch.columns if c.startswith("Sensor Environment")][0]].astype(str)
        sal = pd.to_numeric(ch[[c for c in ch.columns if c.startswith("Adjusted Salinity")][0]], errors="coerce")
        sc = pd.to_numeric(ch[[c for c in ch.columns if c.startswith("Adjusted Specific")][0]], errors="coerce")
        sal = sal.where(sal.notna(), pd.Series(pss78(sc), index=sc.index))
        g = pd.DataFrame({"sid": sid + "|" + env, "date": date, "sal": sal})
        acc.append(g.groupby(["sid", "date"]).sal.agg(["sum", "count"]))
        first = ch.drop_duplicates(sid.name)
        for _, r in first.iterrows():
            meta.setdefault(r[sid.name], (r[[c for c in ch.columns if c.startswith("Latitude")][0]],
                                          r[[c for c in ch.columns if c.startswith("Longitude")][0]],
                                          r[[c for c in ch.columns if c.startswith("Organization")][0]]))
        if i % 10 == 0:
            print(f"  CRMS continuous chunk {i}: {len(meta)} stations so far", flush=True)
            acc = [pd.concat(acc).groupby(level=[0, 1]).sum()]
    s = pd.concat(acc).groupby(level=[0, 1]).sum()
    daily = (s["sum"] / s["count"]).rename("sal").reset_index()
    env = daily.sid.str.split("|").str[1]
    daily["sid"] = daily.sid.str.split("|").str[0]
    m = pd.DataFrame.from_dict(meta, orient="index", columns=["LatitudeMeasure", "LongitudeMeasure", "org"])
    m["MonitoringLocationName"] = m.index
    m["MonitoringLocationTypeName"] = "Estuary"  # CRMS hydrographic stations sit in marsh channels/ponds
    m["ProviderName"] = "CPRA CIMS (CRMS)"
    surf = daily[env.str.contains("Surface", case=False).values]
    st = summarise(surf, m, "continuous", "surface")
    st["MonitoringLocationIdentifier"] = "CRMS-" + st.MonitoringLocationIdentifier
    # discrete: surface salinity and soil porewater salinity
    zd = zipfile.ZipFile(d / "CRMS_Discrete_Hydrographic.zip")
    dn = next(n for n in zd.namelist() if n.endswith(".csv"))
    x = pd.read_csv(zd.open(dn), encoding_errors="replace", low_memory=False)
    col = lambda p: next(c for c in x.columns if c.startswith(p))
    x["sid"], x["date"] = x[col("CPRA Station ID")], x[col("Date")]
    md = x.drop_duplicates("sid").set_index("sid")
    md = pd.DataFrame({"LatitudeMeasure": md[col("Latitude")], "LongitudeMeasure": md[col("Longitude")],
                       "org": md[col("Organization Name")], "MonitoringLocationName": md.index,
                       "ProviderName": "CPRA CIMS (CRMS)"})
    ps = pd.to_numeric(x[col("Soil Porewater Salinity")], errors="coerce")
    ss = pd.to_numeric(x[col("Salinity (ppt)")], errors="coerce")
    pore = summarise(x.assign(sal=ps)[["sid", "date", "sal"]], md.assign(MonitoringLocationTypeName="Soil porewater"),
                     "discrete", "porewater")
    surfd = summarise(x.assign(sal=ss)[["sid", "date", "sal"]], md.assign(MonitoringLocationTypeName="Estuary"),
                      "discrete", "surface")
    for t in (pore, surfd):
        t["MonitoringLocationIdentifier"] = "CRMS-" + t.MonitoringLocationIdentifier
    write(pd.concat([st, surfd], ignore_index=True), "crms")
    write(pore, "crms_porewater")


# ------------------------------------------------------------------ NOAA CO-OPS
COOPS = "https://api.tidesandcurrents.noaa.gov"


def in_box(lon, lat, boxes=(BOX_GA, BOX_PAC)):
    return any(b[0] <= lon <= b[2] and b[1] <= lat <= b[3] for b in boxes)


def coops(a):
    import concurrent.futures as cf
    d = ROOT / "data/salinity/coops"
    d.mkdir(parents=True, exist_ok=True)
    sts = get(f"{COOPS}/mdapi/prod/webapi/stations.json", {"type": "physocean"}).json()["stations"]

    def sensors(st):
        try:
            j = get(f"{COOPS}/mdapi/prod/webapi/stations/{st['id']}/sensors.json", tries=2).json()
            return st, [x.get("name", "") for x in j.get("sensors", [])]
        except Exception:
            return st, []
    with cf.ThreadPoolExecutor(8) as ex:
        res = list(ex.map(sensors, sts))
    cond = [st for st, nm in res if any("onduct" in n for n in nm) and in_box(st["lng"], st["lat"])]
    print(f"CO-OPS: {len(cond)} conductivity stations in the coastal frame", flush=True)
    y0 = int(a.start[:4])
    months = pd.date_range(f"{max(y0, 1996)}-01-01", pd.Timestamp.today(), freq="MS")

    def month(sid, m):
        e = min(m + pd.offsets.MonthEnd(0), pd.Timestamp.today())
        try:
            j = get(f"{COOPS}/api/prod/datagetter", dict(product="salinity", station=sid,
                    begin_date=m.strftime("%Y%m%d"), end_date=e.strftime("%Y%m%d"), time_zone="gmt",
                    units="metric", format="json", application="research"), tries=2, timeout=120).json()
        except Exception:
            return None
        v = j.get("data")
        if not v:
            return None
        x = pd.DataFrame(v)
        x["date"] = x.t.str[:10]
        x["sal"] = pd.to_numeric(x.s, errors="coerce")
        return x.groupby("date").sal.mean().reset_index()

    daily, meta = [], {}
    for st in cond:
        cache = d / f"{st['id']}.csv"
        if cache.exists():
            dd = pd.read_csv(cache)
        else:
            with cf.ThreadPoolExecutor(6) as ex:
                parts = [p for p in ex.map(lambda m: month(st["id"], m), months) if p is not None]
            dd = pd.concat(parts) if parts else pd.DataFrame(columns=["date", "sal"])
            dd.to_csv(cache, index=False)
        print(f"  {st['id']} {st['name']}: {len(dd)} days", flush=True)
        dd["sid"] = "COOPS-" + st["id"]
        daily.append(dd)
        meta["COOPS-" + st["id"]] = dict(MonitoringLocationName=st["name"], LatitudeMeasure=st["lat"],
                                          LongitudeMeasure=st["lng"], MonitoringLocationTypeName="Estuary",
                                          org="NOAA CO-OPS", ProviderName="NOAA CO-OPS")
    write(summarise(pd.concat(daily), pd.DataFrame.from_dict(meta, orient="index"), "continuous", "surface"),
          "coops")


# ------------------------------------------------------------------ USGS NWIS daily values
NWIS = "https://waterservices.usgs.gov/nwis"
STATES = ["tx", "la", "ms", "al", "fl", "ga", "sc", "nc", "va", "md", "de", "dc", "pa", "nj", "ny", "ct",
          "ri", "ma", "nh", "me", "ca", "or", "wa"]


def frame_huc8():
    import geopandas as gpd
    h = gpd.read_file(ROOT / "data/coastal_watersheds.gpkg", layer="hu8")
    if "coastal" in h:
        h = h[h.coastal.astype(bool)]
    return set(h.huc8.astype(str).str.zfill(8))


def nwis(a):
    import concurrent.futures as cf
    d = ROOT / "data/salinity/nwis"
    d.mkdir(parents=True, exist_ok=True)
    hu = frame_huc8()
    sites = []
    for stc in STATES:
        r = get(f"{NWIS}/site/", dict(format="rdb", stateCd=stc, parameterCd="00480,00095",
                                      hasDataTypeCd="dv", siteType="ES,ST,ST-TS,ST-CA,OC,OC-CO,LK",
                                      siteOutput="expanded"))
        t = pd.read_csv(io.StringIO(r.text), sep="\t", comment="#", dtype=str).iloc[1:]
        sites.append(t)
    s = pd.concat(sites)
    s = s[s.huc_cd.astype(str).str[:8].isin(hu)].drop_duplicates("site_no")
    print(f"NWIS: {len(s)} sites with daily salinity/conductance in the coastal HUC8 frame", flush=True)

    def fetch(sno):
        cache = d / f"{sno}.csv"
        if cache.exists():
            return pd.read_csv(cache, dtype={"sid": str})
        try:
            j = get(f"{NWIS}/dv/", dict(format="json", sites=sno, parameterCd="00480,00095",
                                        statCd="00003", startDT=a.start), tries=3, timeout=300).json()
        except Exception as e:
            print(f"  {sno}: {e!r}", flush=True)
            return None
        out = {}
        for ts in j["value"]["timeSeries"]:
            pc = ts["variable"]["variableCode"][0]["value"]
            for blk in ts["values"]:
                for v in blk["value"]:
                    x = float(v["value"])
                    if x <= -999:
                        continue
                    k = v["dateTime"][:10]
                    sal = x if pc == "00480" else float(pss78(x))
                    out.setdefault(k, {})[pc] = sal
        rows = [(k, v.get("00480", v.get("00095"))) for k, v in out.items()]
        dd = pd.DataFrame(rows, columns=["date", "sal"]).assign(sid=sno)
        dd.to_csv(cache, index=False)
        return dd
    with cf.ThreadPoolExecutor(6) as ex:
        parts = [p for p in ex.map(fetch, s.site_no) if p is not None and len(p)]
    daily = pd.concat(parts)
    daily["sid"] = "USGS-" + daily.sid.astype(str)
    m = s.assign(sid="USGS-" + s.site_no).set_index("sid")
    meta = pd.DataFrame({"MonitoringLocationName": m.station_nm, "LatitudeMeasure": pd.to_numeric(m.dec_lat_va),
                         "LongitudeMeasure": pd.to_numeric(m.dec_long_va),
                         "MonitoringLocationTypeName": m.site_tp_cd.map(
                             {"ES": "Estuary", "OC": "Ocean", "OC-CO": "Ocean", "LK": "Lake"}).fillna("River/Stream"),
                         "org": "USGS", "ProviderName": "NWIS daily values"})
    write(summarise(daily, meta, "continuous", "surface"), "nwis")


# ------------------------------------------------------------------ TWDB coastal datasondes
TWDB = "https://waterdatafortexas.org/coastal/api"


def twdb(a):
    d = ROOT / "data/salinity/twdb"
    d.mkdir(parents=True, exist_ok=True)
    sts = get(f"{TWDB}/stations", {"output_format": "json"}).json()
    daily, meta = [], {}
    for st in sts:
        code = st["station_code"]
        cache = d / f"{code}.csv"
        if not cache.exists():
            try:
                r = get(f"{TWDB}/stations/{code}/data/seawater_salinity",
                        dict(start_date=a.start, end_date=str(pd.Timestamp.today().date()), binning="day",
                             output_format="csv"), tries=2, timeout=300)
                txt = "\n".join(l for l in r.text.splitlines() if not l.startswith("#"))
                x = pd.read_csv(io.StringIO(txt)) if txt.strip() else pd.DataFrame(columns=["datetime", "value"])
            except Exception as e:
                print(f"  {code}: {e!r}", flush=True)
                x = pd.DataFrame(columns=["datetime", "value"])
            x.to_csv(cache, index=False)
        x = pd.read_csv(cache)
        if not len(x):
            continue
        sid = f"TWDB-{code}"
        daily.append(pd.DataFrame({"sid": sid, "date": x.datetime.astype(str).str[:10],
                                   "sal": pd.to_numeric(x.value, errors="coerce")}))
        lon, lat = st["coordinates"]
        meta[sid] = dict(MonitoringLocationName=st.get("description") or code, LatitudeMeasure=lat,
                         LongitudeMeasure=lon, MonitoringLocationTypeName="Estuary",
                         org=(st.get("agency") or {}).get("abbreviation", "TWDB"),
                         ProviderName="TWDB Water Data for Texas (coastal)")
    print(f"TWDB: {len(daily)} of {len(sts)} stations with salinity", flush=True)
    write(summarise(pd.concat(daily), pd.DataFrame.from_dict(meta, orient="index"), "continuous", "surface"),
          "twdb")


# ------------------------------------------------------------------ CDEC (California DWR)
CDEC = "https://cdec.water.ca.gov/dynamicapp"


def cdec(a):
    import concurrent.futures as cf
    d = ROOT / "data/salinity/cdec"
    d.mkdir(parents=True, exist_ok=True)
    html = get(f"{CDEC}/staSearch", dict(sensor_chk="on", sensor="100", elev1="-5", elev2="50",
                                         display="sta")).text
    st = pd.read_html(io.StringIO(html))[0]
    st = st[[in_box(x, y, (BOX_PAC,)) for x, y in zip(st.Longitude, st.Latitude)]]
    print(f"CDEC: {len(st)} EC stations below 50 ft in the Pacific frame", flush=True)

    def fetch(sid):
        cache = d / f"{sid}.csv"
        if cache.exists():
            return pd.read_csv(cache)
        parts = []
        for dur in ("D", "H", "E"):  # daily if the station has it, else hourly / event -> daily mean
            try:
                r = get(f"{CDEC}/req/CSVDataServlet", dict(Stations=sid, SensorNums="100", dur_code=dur,
                        Start=a.start, End=str(pd.Timestamp.today().date())), tries=2, timeout=600)
                x = pd.read_csv(io.StringIO(r.text))
            except Exception:
                continue
            if len(x) and pd.to_numeric(x.VALUE, errors="coerce").notna().any():
                x["date"] = pd.to_datetime(x["DATE TIME"].astype(str).str[:8], format="%Y%m%d", errors="coerce")
                x["ec"] = pd.to_numeric(x.VALUE, errors="coerce")
                x.loc[x.UNITS.astype(str).str.lower().str.contains("ms"), "ec"] *= 1000
                parts.append(x.groupby("date").ec.mean().reset_index())
                break
        y = parts[0] if parts else pd.DataFrame(columns=["date", "ec"])
        y.to_csv(cache, index=False)
        return y
    with cf.ThreadPoolExecutor(4) as ex:
        res = dict(zip(st.ID, ex.map(fetch, st.ID)))
    daily = []
    for sid, y in res.items():
        if len(y):
            daily.append(pd.DataFrame({"sid": f"CDEC-{sid}", "date": y.date.astype(str).str[:10],
                                       "sal": pss78(pd.to_numeric(y.ec, errors="coerce"))}))
    m = st.assign(sid="CDEC-" + st.ID).set_index("sid")
    meta = pd.DataFrame({"MonitoringLocationName": m["Station Name"], "LatitudeMeasure": m.Latitude,
                         "LongitudeMeasure": m.Longitude, "MonitoringLocationTypeName": "River/Stream",
                         "org": m.Operator, "ProviderName": "CDEC (California DWR)"})
    write(summarise(pd.concat(daily), meta, "continuous", "surface"), "cdec")


# ------------------------------------------------------------------ CEDEN (California Water Boards)
CKAN = "https://data.ca.gov/api/3/action"
CEDEN_ANALYTES = ["Salinity, Total", "Salinity", "SpecificConductivity, Total", "SpecificConductivity"]


def ceden(a):
    d = ROOT / "data/salinity/ceden"
    d.mkdir(parents=True, exist_ok=True)
    pk = get(f"{CKAN}/package_show", {"id": "surface-water-chemistry-results"}).json()["result"]
    res = [r for r in pk["resources"] if r.get("datastore_active") and "CEDEN Water Chemistry Data" in r["name"]
           and "Zipped" not in r["name"] and "Parquet" not in r["name"]]
    rows = []
    for r in res:
        cache = d / f"{r['id']}.csv"
        if not cache.exists():
            got = []
            for an in CEDEN_ANALYTES:
                off = 0
                while True:
                    j = get(f"{CKAN}/datastore_search", {"resource_id": r["id"], "filters": json.dumps({"Analyte": an}),
                            "limit": 32000, "offset": off,
                            "fields": "StationCode,StationName,SampleDate,Analyte,Unit,Result,Latitude,Longitude,MatrixName,SampleAgency"},
                            timeout=600).json()["result"]
                    got += j["records"]
                    off += 32000
                    if off >= j.get("total", 0):
                        break
            pd.DataFrame(got).to_csv(cache, index=False)
            print(f"  {r['name']}: {len(got):,} results", flush=True)
        x = pd.read_csv(cache, low_memory=False)
        if len(x):
            rows.append(x)
    x = pd.concat(rows, ignore_index=True)
    x = x[x.MatrixName.astype(str).str.lower().str.contains("samplewater")]
    x = x[[in_box(lo, la, (BOX_PAC,)) for lo, la in zip(x.Longitude, x.Latitude)]]
    v = pd.to_numeric(x.Result, errors="coerce")
    u = x.Unit.astype(str).str.lower()
    sal = pd.Series(np.nan, index=x.index)
    m = x.Analyte.str.startswith("Salinity") & u.isin(["ppt", "psu", "ppth", "g/kg"])
    sal[m] = v[m]
    for unit, f in (("us/cm", 1.0), ("umhos/cm", 1.0), ("ms/cm", 1000.0), ("mmhos/cm", 1000.0)):
        mm = x.Analyte.str.startswith("Specific") & (u == unit)
        sal[mm] = pss78(v[mm] * f)
    daily = pd.DataFrame({"sid": "CEDEN-" + x.StationCode.astype(str), "date": x.SampleDate.astype(str).str[:10],
                          "sal": sal}).groupby(["sid", "date"]).sal.mean().reset_index()
    md = x.assign(sid="CEDEN-" + x.StationCode.astype(str)).drop_duplicates("sid").set_index("sid")
    meta = pd.DataFrame({"MonitoringLocationName": md.StationName, "LatitudeMeasure": md.Latitude,
                         "LongitudeMeasure": md.Longitude, "MonitoringLocationTypeName": "River/Stream",
                         "org": md.SampleAgency, "ProviderName": "CEDEN (California Water Boards)"})
    write(summarise(daily, meta, "discrete", "surface"), "ceden")


# ------------------------------------------------------------------ IOOS regional ERDDAP
ERDDAPS = ["https://erddap.cencoos.org/erddap", "https://erddap.sccoos.org/erddap", "https://erddap.nanoos.org/erddap"]


def erddap(a):
    d = ROOT / "data/salinity/erddap"
    d.mkdir(parents=True, exist_ok=True)
    daily, meta = [], {}
    for base in ERDDAPS:
        try:
            ls = pd.read_csv(io.StringIO(get(f"{base}/search/advanced.csv",
                             dict(searchFor="salinity", protocol="tabledap", page=1, itemsPerPage=5000),
                             tries=2).text))
        except Exception as e:
            print(f"  {base}: {e!r}", flush=True)
            continue
        ids = ls["Dataset ID"].dropna().unique()
        print(f"{base}: {len(ids)} tabledap datasets mention salinity", flush=True)
        for ds in ids:
            sid = f"ERDDAP-{base.split('//')[1].split('.')[1]}-{ds}"
            cache = d / f"{sid}.csv"
            if not cache.exists():
                try:
                    info = pd.read_csv(io.StringIO(get(f"{base}/info/{ds}/index.csv", tries=2).text))
                    var = info[(info["Row Type"] == "variable")]["Variable Name"]
                    attrs = info[(info["Attribute Name"] == "standard_name")]
                    sv = attrs[attrs.Value.astype(str).str.contains("salinity") &
                               ~attrs.Value.astype(str).str.contains("qc|flag|quality", case=False)]["Variable Name"]
                    sv = [v for v in sv if v in set(var)]
                    if not sv or not {"time", "latitude", "longitude"} <= set(var):
                        pd.DataFrame(columns=["date", "sal", "lat", "lon"]).to_csv(cache, index=False)
                        continue
                    q = f"time,latitude,longitude,{sv[0]}&time>={a.start}T00:00:00Z" \
                        f"&orderByMean(%22time/1day%22)"
                    x = pd.read_csv(io.StringIO(get(f"{base}/tabledap/{ds}.csv?{q}", tries=2, timeout=900).text),
                                    skiprows=[1])
                    x.columns = ["time", "lat", "lon", "sal"]
                    x["date"] = x.time.astype(str).str[:10]
                    x[["date", "sal", "lat", "lon"]].to_csv(cache, index=False)
                except Exception as e:
                    print(f"  {ds}: {e!r}"[:200], flush=True)
                    pd.DataFrame(columns=["date", "sal", "lat", "lon"]).to_csv(cache, index=False)
                    continue
            x = pd.read_csv(cache)
            if not len(x) or x.lat.std() > 0.05 or x.lon.std() > 0.05:   # fixed stations only
                continue
            if not in_box(x.lon.median(), x.lat.median(), (BOX_PAC,)):
                continue
            daily.append(pd.DataFrame({"sid": sid, "date": x.date, "sal": pd.to_numeric(x.sal, errors="coerce")}))
            t = ls.set_index("Dataset ID").Title.get(ds, ds)
            meta[sid] = dict(MonitoringLocationName=t, LatitudeMeasure=x.lat.median(), LongitudeMeasure=x.lon.median(),
                             MonitoringLocationTypeName="Estuary", org=ls.set_index("Dataset ID").Institution.get(ds, ""),
                             ProviderName=f"IOOS ERDDAP ({base.split('//')[1]})")
    write(summarise(pd.concat(daily), pd.DataFrame.from_dict(meta, orient="index"), "continuous", "surface"),
          "erddap")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sources", nargs="+", choices=["crms", "coops", "nwis", "nerrs", "twdb", "cdec", "ceden", "erddap"])
    ap.add_argument("--start", default="1990-01-01")
    a = ap.parse_args()
    for s in a.sources:
        globals()[s](a)


if __name__ == "__main__":
    main()
