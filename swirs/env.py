"""Hydrologic and environmental covariates for the analysis units.

Analysis unit = HUC8 basin holding study tiles (river systems map onto their
dominant HUC8); drainage and topography are also summarised per HUC12 and
per tile. Every function returns tidy pandas tables.

Sources (all public):
  rainfall      NOAA nClimGrid monthly precipitation, 1/24 deg (S3 open data)
  drought       NOAA NCEI climate-division monthly PDSI (area-weighted to HUC8)
  cyclones      NOAA IBTrACS v04r01 North Atlantic best tracks
  gages/wells   USGS Water Data OGC API (daily values + field measurements)
  drainage      NHDPlus HR flowlines (natural vs anthropogenic), network VAAs
  topography    USGS 3DEP 1/3 arc-second seamless DEM
"""
import json
import math
import time
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import requests

CRS = "EPSG:5070"
UA = {"User-Agent": "DetectingSalinityRS-env"}
MILE_M = 1609.344

NCLIMGRID_PRCP = "https://noaa-nclimgrid-monthly-pds.s3.amazonaws.com/nclimgrid_prcp.nc"
CLIMDIV_DIR = "https://www.ncei.noaa.gov/monitoring-content/data/us/climdiv/monthly/current/"
CLIMDIV_SHP = CLIMDIV_DIR + "CONUS_CLIMATE_DIVISIONS.shp.zip"
IBTRACS_NA = ("https://www.ncei.noaa.gov/data/international-best-track-archive-for-climate-"
              "stewardship-ibtracs/v04r01/access/csv/ibtracs.NA.list.v04r01.csv")
USGS_API = "https://api.waterdata.usgs.gov/ogcapi/v0/collections/"

# USGS parameters: daily-value series and discrete groundwater measurements
USGS_DAILY = {
    "00060": "discharge_cfs",
    "00065": "gage_height_ft",
    "00095": "spec_cond_uScm",
    "00480": "salinity_ppt",
    "62620": "water_level_navd88_ft",  # estuary / tidal water surface
    "72019": "gw_depth_below_lsd_ft",
    "62610": "gw_level_ngvd29_ft",
    "62611": "gw_level_navd88_ft",
}
USGS_GW_FIELD = {"72019": "gw_depth_below_lsd_ft", "62610": "gw_level_ngvd29_ft",
                 "62611": "gw_level_navd88_ft"}
STAT_PRIORITY = ["00003", "00008", "00001", "00002"]  # mean, median, max, min

# NHD FType classes for drainage statistics
NATURAL_FTYPE = {460: "stream_river", 558: "artificial_path", 334: "connector"}
ANTHRO_FTYPE = {336: "canal_ditch", 428: "pipeline", 420: "underground_conduit"}

BUFFERS_MI = (50, 100, 150, 200)


# ----------------------------------------------------------------- helpers
def get_json(url, params=None, retries=5, timeout=120, api_key=None):
    hdr = dict(UA)
    if api_key:
        hdr["X-Api-Key"] = api_key
    for k in range(retries):
        try:
            r = requests.get(url, params=params, headers=hdr, timeout=timeout)
            if r.status_code in (429, 500, 502, 503, 504):
                wait = int(r.headers.get("Retry-After", 2 ** (k + 1)))
                time.sleep(min(wait, 120))
                continue
            r.raise_for_status()
            return r.json()
        except (requests.ConnectionError, requests.Timeout):
            time.sleep(2 ** (k + 1))
    raise IOError(f"failed after {retries} tries: {url} {params}")


def ogc_items(collection, params, api_key=None, max_pages=1000):
    """All features of an OGC API query, following `next` links."""
    url, p, out = USGS_API + collection + "/items", dict(params, f="json"), []
    for _ in range(max_pages):
        d = get_json(url, p, api_key=api_key)
        out.extend(d.get("features", []))
        nxt = [lk["href"] for lk in d.get("links", []) if lk.get("rel") == "next"]
        if not nxt:
            break
        url, p = nxt[0], None
    return out


# ----------------------------------------------------------------- units
def build_units(tiles_csv, wbd_hu8, huc8_subset=None):
    """HUC8 units with study tiles; ref point = CFS-weighted tile centroid."""
    t = pd.read_csv(tiles_csv)
    pts = gpd.GeoDataFrame(t, geometry=gpd.points_from_xy((t.xmin + t.xmax) / 2, (t.ymin + t.ymax) / 2),
                           crs=CRS)
    h = gpd.read_file(wbd_hu8).to_crs(CRS)
    j = gpd.sjoin(pts, h[["huc8", "name", "geometry"]], how="inner").drop(columns="index_right")
    if huc8_subset:
        keep = tuple(huc8_subset)
        j = j[j.huc8.str.startswith(keep)]
    w = j.n_cfs.clip(lower=1)
    agg = j.assign(wx=j.geometry.x * w, wy=j.geometry.y * w, w=w).groupby("huc8").agg(
        n_tiles=("tile_id", "size"), cfs_km2=("n_cfs", lambda v: v.sum() * 900 / 1e6),
        wx=("wx", "sum"), wy=("wy", "sum"), w=("w", "sum"))
    agg["ref_x"], agg["ref_y"] = agg.wx / agg.w, agg.wy / agg.w
    u = h[h.huc8.isin(agg.index)].merge(agg[["n_tiles", "cfs_km2", "ref_x", "ref_y"]].reset_index(),
                                        on="huc8")
    ll = gpd.GeoSeries(gpd.points_from_xy(u.ref_x, u.ref_y), crs=CRS).to_crs("EPSG:4326")
    u["ref_lon"], u["ref_lat"] = ll.x.values, ll.y.values
    u["area_km2"] = u.geometry.area / 1e6
    return u[["huc8", "name", "n_tiles", "cfs_km2", "area_km2", "ref_x", "ref_y", "ref_lon",
              "ref_lat", "geometry"]]


# ----------------------------------------------------------------- rainfall
def nclimgrid_precip(nc_path, units, start_year=1980, chunk=120):
    """Monthly HUC8-mean precipitation (mm) from nClimGrid."""
    import rasterio.features
    import xarray as xr
    from rasterio.transform import from_origin

    ds = xr.open_dataset(nc_path, engine="netcdf4")
    var = "prcp" if "prcp" in ds else list(ds.data_vars)[0]
    da = ds[var].sel(time=slice(f"{start_year}-01-01", None))
    lat, lon = da["lat"].values, da["lon"].values
    u = units.to_crs("EPSG:4326")
    b = u.total_bounds
    li = np.where((lat >= b[1] - 0.1) & (lat <= b[3] + 0.1))[0]
    lj = np.where((lon >= b[0] - 0.1) & (lon <= b[2] + 0.1))[0]
    da = da.isel(lat=slice(li.min(), li.max() + 1), lon=slice(lj.min(), lj.max() + 1))
    lat, lon = da["lat"].values, da["lon"].values
    res = float(abs(lon[1] - lon[0]))
    flip = lat[0] < lat[-1]
    top = (lat.max() + res / 2)
    tr = from_origin(lon.min() - res / 2, top, res, res)
    shapes = [(g, i + 1) for i, g in enumerate(u.geometry)]
    lab = rasterio.features.rasterize(shapes, out_shape=(len(lat), len(lon)), transform=tr, fill=0,
                                      all_touched=True, dtype="int32")
    if flip:
        lab = lab[::-1]
    n_lab = len(u) + 1
    rows = []
    times = pd.DatetimeIndex(da["time"].values)
    for k0 in range(0, len(times), chunk):
        a = da.isel(time=slice(k0, k0 + chunk)).values  # (t, lat, lon)
        for k in range(a.shape[0]):
            v = a[k]
            ok = np.isfinite(v) & (lab > 0)
            s = np.bincount(lab[ok], weights=v[ok], minlength=n_lab)
            n = np.bincount(lab[ok], minlength=n_lab)
            with np.errstate(invalid="ignore", divide="ignore"):
                m = s / n
            rows.append(pd.DataFrame({"huc8": u.huc8.values, "date": times[k0 + k],
                                      "prcp_mm": m[1:], "n_cells": n[1:]}))
    out = pd.concat(rows, ignore_index=True)
    return out[out.n_cells > 0]


# ----------------------------------------------------------------- drought
def read_climdiv(path, element="05"):
    """NCEI climdiv fixed-width file -> long monthly table (climdiv, date, value)."""
    rows = []
    with open(path) as fh:
        for line in fh:
            code = line[:10]
            if code[4:6] != element:
                continue
            vals = [float(x) for x in line[10:].split()]
            for m, v in enumerate(vals[:12], 1):
                rows.append((code[:4], int(code[6:10]), m, np.nan if v <= -99 else v))
    d = pd.DataFrame(rows, columns=["climdiv", "year", "month", "value"])
    d["date"] = pd.to_datetime(dict(year=d.year, month=d.month, day=1))
    return d


def pdsi_by_unit(pdsi_file, div_shp, units, start_year=1980):
    """Area-weighted monthly PDSI per HUC8 from climate divisions."""
    p = read_climdiv(pdsi_file, "05")
    p = p[p.year >= start_year]
    div = gpd.read_file(div_shp).to_crs(CRS)
    div["climdiv"] = div["CLIMDIV"].astype(str).str.zfill(4)
    ov = gpd.overlay(units[["huc8", "geometry"]], div[["climdiv", "geometry"]], how="intersection",
                     keep_geom_type=True)
    ov["w"] = ov.geometry.area
    ov["w"] = ov.w / ov.groupby("huc8").w.transform("sum")
    m = ov[["huc8", "climdiv", "w"]].merge(p[["climdiv", "date", "value"]], on="climdiv")
    m = m.dropna(subset=["value"])
    m["wv"] = m.w * m.value
    g = m.groupby(["huc8", "date"]).agg(wv=("wv", "sum"), w=("w", "sum")).reset_index()
    g["pdsi"] = g.wv / g.w
    return g[["huc8", "date", "pdsi"]], ov[["huc8", "climdiv", "w"]]


# ----------------------------------------------------------------- cyclones
def read_ibtracs(path, start_year=1980, natures=("TS", "SS")):
    d = pd.read_csv(path, skiprows=[1], low_memory=False, keep_default_na=False, na_values=[" ", ""])
    d = d[pd.to_numeric(d.SEASON, errors="coerce") >= start_year]
    d = d[d.NATURE.isin(natures)]
    d["wind_kt"] = pd.to_numeric(d.USA_WIND, errors="coerce").fillna(
        pd.to_numeric(d.WMO_WIND, errors="coerce"))
    d["time"] = pd.to_datetime(d.ISO_TIME)
    d["LAT"], d["LON"] = pd.to_numeric(d.LAT), pd.to_numeric(d.LON)
    return d[["SID", "SEASON", "NAME", "time", "LAT", "LON", "wind_kt", "USA_SSHS"]].dropna(
        subset=["LAT", "LON"])


def storm_exposure(tracks, units, buffers_mi=BUFFERS_MI, step_km=10.0):
    """Per storm x unit: closest approach and max wind within each buffer.

    Tracks are densified by linear interpolation to <= step_km spacing (in
    EPSG:5070) so fast-moving storms do not skip a buffer between fixes.
    Returns (events, annual): events = one row per storm passing within the
    largest buffer; annual = counts per unit x year x buffer for tropical
    storm+ (>= 34 kt), hurricane (>= 64 kt) and major hurricane (>= 96 kt)
    based on the maximum wind while inside the buffer.
    """
    from pyproj import Transformer

    tr = Transformer.from_crs("EPSG:4326", CRS, always_xy=True)
    ux, uy = units.ref_x.values, units.ref_y.values
    rmax = max(buffers_mi) * MILE_M
    ev = []
    for sid, g in tracks.sort_values("time").groupby("SID"):
        x, y = tr.transform(g.LON.values, g.LAT.values)
        w = g.wind_kt.values.astype(float)
        t = g.time.values.astype("datetime64[s]").astype(float)
        if len(x) > 1:
            seg = np.hypot(np.diff(x), np.diff(y))
            n = np.maximum(1, np.ceil(seg / (step_km * 1000)).astype(int))
            frac = np.concatenate([np.arange(k) / k for k in n] + [[0.0]])
            idx = np.concatenate([np.full(k, i) for i, k in enumerate(n)] + [[len(x) - 1]])
            nxt = np.minimum(idx + 1, len(x) - 1)
            X = x[idx] + frac * (x[nxt] - x[idx])
            Y = y[idx] + frac * (y[nxt] - y[idx])
            W = w[idx] + frac * (np.nan_to_num(w[nxt], nan=w[idx]) - w[idx])
            T = t[idx] + frac * (t[nxt] - t[idx])
        else:
            X, Y, W, T = np.asarray(x), np.asarray(y), w, t
        d = np.hypot(X[:, None] - ux[None, :], Y[:, None] - uy[None, :])  # (pts, units)
        dmin = d.min(0)
        near = np.where(dmin <= rmax)[0]
        for k in near:
            rec = {"huc8": units.huc8.values[k], "sid": sid, "name": g.NAME.iloc[0],
                   "season": int(g.SEASON.iloc[0]), "min_dist_mi": dmin[k] / MILE_M,
                   "time_closest": pd.Timestamp(T[d[:, k].argmin()], unit="s")}
            for b in buffers_mi:
                inside = d[:, k] <= b * MILE_M
                rec[f"maxwind_kt_{b}mi"] = np.nanmax(W[inside]) if inside.any() else np.nan
            ev.append(rec)
    ev = pd.DataFrame(ev)
    years = np.arange(int(tracks.SEASON.astype(int).min()), int(tracks.SEASON.astype(int).max()) + 1)
    rows = []
    for h in units.huc8.values:
        e = ev[ev.huc8 == h] if len(ev) else ev
        for b in buffers_mi:
            col = f"maxwind_kt_{b}mi"
            for yr in years:
                v = e.loc[e.season == yr, col] if len(e) else pd.Series(dtype=float)
                v = v.dropna()
                rows.append({"huc8": h, "year": yr, "buffer_mi": b, "n_ts_plus": int((v >= 34).sum()),
                             "n_hurricane": int((v >= 64).sum()), "n_major": int((v >= 96).sum()),
                             "max_wind_kt": float(v.max()) if len(v) else 0.0})
    return ev, pd.DataFrame(rows)


# ----------------------------------------------------------------- USGS
def usgs_inventory(units, start_year=1980, api_key=None, params=USGS_DAILY):
    """Daily-value time series inside each unit for the hydrologic parameters."""
    recs = []
    u4 = units.to_crs("EPSG:4326")
    for _, u in u4.iterrows():
        b = u.geometry.bounds
        for pc in params:
            feats = ogc_items("time-series-metadata",
                              {"bbox": ",".join(f"{v:.5f}" for v in b), "parameter_code": pc,
                               "limit": 2000}, api_key=api_key)
            for f in feats:
                p = f["properties"]
                if p.get("computation_period_identifier") != "Daily":
                    continue
                if not f.get("geometry"):
                    continue
                end = p.get("end") or ""
                if end and int(end[:4]) < start_year:
                    continue
                lon, lat = f["geometry"]["coordinates"][:2]
                recs.append({"time_series_id": p["id"], "monitoring_location_id": p["monitoring_location_id"],
                             "parameter_code": pc, "variable": params[pc],
                             "statistic_id": p.get("statistic_id"), "unit_of_measure": p.get("unit_of_measure"),
                             "begin": p.get("begin"), "end": end, "lon": lon, "lat": lat,
                             "bbox_huc8": u.huc8})
    inv = pd.DataFrame(recs).drop_duplicates("time_series_id")
    if inv.empty:
        return inv
    g = gpd.GeoDataFrame(inv, geometry=gpd.points_from_xy(inv.lon, inv.lat), crs="EPSG:4326").to_crs(CRS)
    g = gpd.sjoin(g, units[["huc8", "geometry"]], predicate="within", how="inner").drop(columns="index_right")
    # best statistic per site x parameter (mean first); a site can hold several
    # series of that statistic (e.g. sensor moves) - all are kept and merged later
    g["prio"] = g.statistic_id.map({s: i for i, s in enumerate(STAT_PRIORITY)}).fillna(99)
    g = g[g.prio < 99]
    best = g.groupby(["monitoring_location_id", "parameter_code"]).prio.transform("min")
    g = g[g.prio == best]
    return pd.DataFrame(g.drop(columns=["geometry", "bbox_huc8", "prio"]))


def usgs_daily(inv, cache_dir, start_year=1980, api_key=None):
    """Download daily values for every inventoried series (cached per series)."""
    cache = Path(cache_dir)
    cache.mkdir(parents=True, exist_ok=True)
    out = []
    for k, r in enumerate(inv.itertuples(index=False), 1):
        f = cache / f"{r.time_series_id}.csv"
        if not f.exists():
            feats = ogc_items("daily", {"time_series_id": r.time_series_id,
                                        "time": f"{start_year}-01-01/..",
                                        "properties": "time,value,qualifier",
                                        "skipGeometry": "true", "limit": 50000}, api_key=api_key)
            d = pd.DataFrame([x["properties"] for x in feats])
            if d.empty:
                d = pd.DataFrame(columns=["time", "value", "qualifier"])
            d.to_csv(f, index=False)
        d = pd.read_csv(f)
        if len(d):
            d["value"] = pd.to_numeric(d["value"], errors="coerce")
            d = d.dropna(subset=["value"])
            d["time_series_id"] = r.time_series_id
            d["monitoring_location_id"] = r.monitoring_location_id
            d["parameter_code"] = r.parameter_code
            out.append(d[["monitoring_location_id", "parameter_code", "time_series_id", "time", "value"]])
        if k % 25 == 0:
            print(f"  usgs daily {k}/{len(inv)}", flush=True)
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(
        columns=["monitoring_location_id", "parameter_code", "time_series_id", "time", "value"])


def usgs_gw_field(units, start_year=1980, api_key=None):
    """Discrete groundwater-level measurements (most wells have no daily record)."""
    rows = []
    u4 = units.to_crs("EPSG:4326")
    for _, u in u4.iterrows():
        b = ",".join(f"{v:.5f}" for v in u.geometry.bounds)
        for pc, name in USGS_GW_FIELD.items():
            for f in ogc_items("field-measurements", {"bbox": b, "parameter_code": pc,
                                                      "time": f"{start_year}-01-01/..",
                                                      "limit": 10000}, api_key=api_key):
                p = f["properties"]
                if not f.get("geometry"):
                    continue
                lon, lat = f["geometry"]["coordinates"][:2]
                rows.append({"monitoring_location_id": p["monitoring_location_id"], "parameter_code": pc,
                             "variable": name, "time": p.get("time"), "value": p.get("value"),
                             "lon": lon, "lat": lat})
    d = pd.DataFrame(rows)
    if d.empty:
        return d
    d["value"] = pd.to_numeric(d["value"], errors="coerce")
    d = d.dropna(subset=["value"]).drop_duplicates(["monitoring_location_id", "parameter_code", "time"])
    g = gpd.GeoDataFrame(d, geometry=gpd.points_from_xy(d.lon, d.lat), crs="EPSG:4326").to_crs(CRS)
    g = gpd.sjoin(g, units[["huc8", "geometry"]], predicate="within", how="inner").drop(columns="index_right")
    return pd.DataFrame(g.drop(columns="geometry"))


def monthly_annual(daily, key=("monitoring_location_id", "parameter_code"), min_days=20,
                   min_months=10):
    """Daily -> monthly means (>= min_days) -> annual means (>= min_months).

    Daily values of several series at one site/parameter are averaged first.
    """
    key = list(key)
    d = daily.copy()
    d["time"] = pd.to_datetime(d["time"], utc=True).dt.tz_localize(None).dt.normalize()
    d = d.groupby(key + ["time"], as_index=False)["value"].mean()
    d["year"], d["month"] = d.time.dt.year, d.time.dt.month
    m = d.groupby(key + ["year", "month"]).agg(value=("value", "mean"),
                                               n_days=("value", "size")).reset_index()
    m = m[m.n_days >= min_days]
    a = m.groupby(key + ["year"]).agg(value=("value", "mean"),
                                     n_months=("value", "size")).reset_index()
    return m, a[a.n_months >= min_months]


# ----------------------------------------------------------------- drainage
def drainage_stats(allflow, network, polys, key):
    """Drainage density and flow-path lengths per polygon.

    allflow: all NHD flowlines (ftype) in EPSG:5070; network: NHDPlus network
    flowlines with pathlength; polys: polygons with column `key`.
    Densities are m of channel per m^2 of polygon area.
    """
    p = polys[[key, "geometry"]].copy()
    p["area_m2"] = p.geometry.area
    fl = allflow[allflow.ftype.isin(list(NATURAL_FTYPE) + list(ANTHRO_FTYPE))]
    ov = gpd.overlay(fl[["ftype", "geometry"]], p[[key, "geometry"]], how="intersection",
                     keep_geom_type=True)
    ov["len_m"] = ov.geometry.length
    ov["cls"] = np.where(ov.ftype.isin(list(ANTHRO_FTYPE)), "anthro", "natural")
    by = ov.pivot_table(index=key, columns="cls", values="len_m", aggfunc="sum", fill_value=0)
    by = by.reindex(columns=["natural", "anthro"], fill_value=0)
    by_t = ov.assign(ft=ov.ftype.map({**NATURAL_FTYPE, **ANTHRO_FTYPE})).pivot_table(
        index=key, columns="ft", values="len_m", aggfunc="sum", fill_value=0)
    by_t.columns = [f"len_m_{c}" for c in by_t.columns]
    out = p.drop(columns="geometry").set_index(key).join(by).join(by_t).fillna(0)
    out = out.rename(columns={"natural": "len_m_natural", "anthro": "len_m_anthro"})
    out["len_m_total"] = out.len_m_natural + out.len_m_anthro
    for c in ("natural", "anthro", "total"):
        out[f"dd_{c}_m_per_m2"] = out[f"len_m_{c}"] / out.area_m2
        out[f"dd_{c}_km_per_km2"] = out[f"dd_{c}_m_per_m2"] * 1000
    out["anthro_frac"] = np.where(out.len_m_total > 0, out.len_m_anthro / out.len_m_total, np.nan)
    if network is not None and len(network):
        nv = gpd.sjoin(network[["pathlength", "geometry"]].assign(
            seg_km=network.geometry.length / 1000), p[[key, "geometry"]], predicate="intersects")
        nv["up_km"] = nv.pathlength + nv.seg_km  # upstream end of each flowline
        fp = nv.groupby(key).agg(max_flowpath_km=("up_km", "max"),
                                 mean_flowpath_km=("pathlength", "mean"),
                                 n_network_flowlines=("pathlength", "size"))
        out = out.join(fp)
    return out.reset_index()


# ----------------------------------------------------------------- topography
DEM_3DEP = ("/vsicurl/https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/13/TIFF/"
            "USGS_Seamless_DEM_13.vrt")


def tile_topography(tile, dem=DEM_3DEP):
    """30 m elevation (average of 10 m 3DEP) and slope (degrees) for a tile."""
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.transform import from_origin
    from rasterio.vrt import WarpedVRT

    from .grid import RES, TILE_PX

    x0, _, _, y1 = tile.bounds
    with rasterio.open(dem) as src:
        with WarpedVRT(src, crs=CRS, transform=from_origin(x0, y1, RES, RES), width=TILE_PX,
                       height=TILE_PX, resampling=Resampling.average,
                       src_nodata=src.nodata, nodata=np.nan, dtype="float32") as v:
            z = v.read(1).astype("float32")
    gy, gx = np.gradient(z, RES)
    slope = np.degrees(np.arctan(np.hypot(gx, gy))).astype("float32")
    return z, slope


# ----------------------------------------------------------------- trends
def mann_kendall(y):
    """Mann-Kendall test (tie-corrected, normal approx.) and Sen's slope per step."""
    y = np.asarray(y, float)
    t = np.arange(len(y), dtype=float)
    ok = np.isfinite(y)
    y, t = y[ok], t[ok]
    n = len(y)
    if n < 3:
        return np.nan, np.nan, np.nan, n
    diff = y[None, :] - y[:, None]
    iu = np.triu_indices(n, 1)
    s = np.sign(diff[iu]).sum()
    _, cnt = np.unique(y, return_counts=True)
    var = (n * (n - 1) * (2 * n + 5) - np.sum(cnt * (cnt - 1) * (2 * cnt + 5))) / 18
    z = 0.0 if s == 0 else (s - np.sign(s)) / math.sqrt(var)
    p = math.erfc(abs(z) / math.sqrt(2))
    dt = t[None, :] - t[:, None]
    slope = np.median(diff[iu] / dt[iu])
    tau = s / (n * (n - 1) / 2)
    return slope, p, tau, n


def trend_table(annual, id_cols, year_col="year", value_col="value", min_years=10):
    """Sen's slope / Mann-Kendall per group of an annual table."""
    rows = []
    for key, g in annual.groupby(id_cols):
        g = g.sort_values(year_col)
        if g[value_col].notna().sum() < min_years:
            continue
        full = g.set_index(year_col)[value_col].reindex(range(int(g[year_col].min()),
                                                              int(g[year_col].max()) + 1))
        slope, p, tau, n = mann_kendall(full.values)
        key = key if isinstance(key, tuple) else (key,)
        rows.append(dict(zip(id_cols, key), sen_slope_per_yr=slope, mk_p=p, kendall_tau=tau,
                         n_years=n, first_year=int(full.index.min()), last_year=int(full.index.max()),
                         mean=float(np.nanmean(full.values))))
    return pd.DataFrame(rows)


def spatial_gradients(trends, units, group_cols):
    """OLS of Sen's slopes on latitude and longitude of the unit reference point."""
    t = trends.merge(units[["huc8", "ref_lat", "ref_lon"]], on="huc8", how="left")
    rows = []
    for key, g in t.groupby(group_cols):
        g = g.dropna(subset=["sen_slope_per_yr", "ref_lat", "ref_lon"])
        if len(g) < 5:
            continue
        X = np.column_stack([np.ones(len(g)), g.ref_lat, g.ref_lon])
        y = g.sen_slope_per_yr.values
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        resid = y - X @ beta
        dof = max(len(g) - 3, 1)
        cov = np.linalg.pinv(X.T @ X) * (resid @ resid / dof)
        se = np.sqrt(np.diag(cov))
        zt = beta / np.where(se > 0, se, np.nan)
        pv = [math.erfc(abs(z) / math.sqrt(2)) if np.isfinite(z) else np.nan for z in zt]
        key = key if isinstance(key, tuple) else (key,)
        rows.append(dict(zip(group_cols, key), n_units=len(g),
                         slope_per_deg_lat=beta[1], p_lat=pv[1],
                         slope_per_deg_lon=beta[2], p_lon=pv[2],
                         frac_units_sig_up=float(((g.mk_p < 0.05) & (g.sen_slope_per_yr > 0)).mean()),
                         frac_units_sig_down=float(((g.mk_p < 0.05) & (g.sen_slope_per_yr < 0)).mean())))
    return pd.DataFrame(rows)


EPOCHS = [(1986, 1995), (1996, 2005), (2006, 2015), (2016, 2025)]


def epoch_means(annual, id_cols, value_col="value", epochs=EPOCHS):
    a = annual.copy()
    a["epoch"] = None
    for y0, y1 in epochs:
        a.loc[(a.year >= y0) & (a.year <= y1), "epoch"] = f"{y0}-{y1}"
    a = a.dropna(subset=["epoch"])
    return a.groupby(id_cols + ["epoch"])[value_col].mean().reset_index()


def save_json(obj, path):
    Path(path).write_text(json.dumps(obj, indent=1, default=str))


def unit_topography(units, dem=DEM_3DEP, res_deg=1 / 1200):
    """Elevation and slope over each whole unit polygon at ~90 m (3 arc-second).

    Reads the 3DEP seamless VRT decimated with average resampling (GDAL uses
    the VRT overviews), computes slope with the latitude-dependent cell size
    and summarises inside the polygon.
    """
    import rasterio
    import rasterio.features
    from rasterio.enums import Resampling
    from rasterio.transform import from_bounds as tr_from_bounds
    from rasterio.windows import from_bounds

    rows = []
    u4 = units.to_crs("EPSG:4326")
    with rasterio.open(dem) as src:
        for _, u in u4.iterrows():
            b = u.geometry.bounds
            w = max(1, int(round((b[2] - b[0]) / res_deg)))
            h = max(1, int(round((b[3] - b[1]) / res_deg)))
            win = from_bounds(*b, transform=src.transform)
            z = src.read(1, window=win, out_shape=(h, w), resampling=Resampling.average,
                         boundless=False, masked=True).astype("float64").filled(np.nan)
            tr = tr_from_bounds(*b, w, h)
            inside = rasterio.features.geometry_mask([u.geometry], (h, w), tr, invert=True)
            lat = b[3] - (np.arange(h) + 0.5) * (b[3] - b[1]) / h
            dy = (b[3] - b[1]) / h * 111320.0
            dx = (b[2] - b[0]) / w * 111320.0 * np.cos(np.radians(lat))[:, None]
            gy = np.gradient(z, axis=0) / dy
            gx = np.gradient(z, axis=1) / dx
            slope = np.degrees(np.arctan(np.hypot(gx, gy)))
            zz, ss = z[inside & np.isfinite(z)], slope[inside & np.isfinite(slope)]
            rec = {"huc8": u.huc8}
            rec.update(topo_summary(zz, ss))
            rows.append(rec)
    return pd.DataFrame(rows)


def topo_summary(z, s, prefix=""):
    z, s = z[np.isfinite(z)], s[np.isfinite(s)]
    if len(z) == 0:
        return {}
    q = np.percentile(z, [10, 50, 90])
    return {f"{prefix}elev_mean_m": z.mean(), f"{prefix}elev_p10_m": q[0], f"{prefix}elev_p50_m": q[1],
            f"{prefix}elev_p90_m": q[2], f"{prefix}elev_sd_m": z.std(),
            f"{prefix}frac_below_1m": (z < 1).mean(), f"{prefix}frac_below_2m": (z < 2).mean(),
            f"{prefix}frac_below_5m": (z < 5).mean(),
            f"{prefix}slope_mean_deg": s.mean() if len(s) else np.nan,
            f"{prefix}slope_p90_deg": np.percentile(s, 90) if len(s) else np.nan,
            f"{prefix}n_px": int(len(z))}
