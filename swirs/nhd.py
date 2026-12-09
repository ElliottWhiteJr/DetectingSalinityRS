"""NHDPlus HR flowlines -> along-channel distance to the coast for sample points.

NHDPlus HR value-added attributes used:
  PathLength  km from the downstream end of a flowline to the network terminus
  TerminalPa  identifier of the terminal path = the river system
  LevelPathI  identifier of the stream (main path) a flowline belongs to

Flowlines are digitised in the direction of flow, so a point's distance to
the downstream end of its flowline is length - line_locate_point(). The
channel distance to the coast is then

  channel_km = PathLength + along-flowline offset + terminus-to-coast distance

where the last term is ~0 for rivers that end at the coast and flags networks
that end inland or at an HU4 boundary (check `outlet_coast_km`).
"""
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely

CRS = "EPSG:5070"
# FType codes kept: 460 StreamRiver, 558 ArtificialPath (through lakes/estuaries),
# 336 CanalDitch, 334 Connector. Dropped: 566 Coastline, 420 Underground conduit,
# 428 Pipeline.
KEEP_FTYPE = (460, 558, 336, 334)
FLOW_COLS = ["NHDPlusID", "GNIS_Name", "FType", "geometry"]
VAA_COLS = ["NHDPlusID", "PathLength", "TerminalPa", "LevelPathI", "StreamOrde", "TotDASqKm",
            "Divergence", "HydroSeq", "AreaSqKm"]


def read_layer(src, layer, columns=None, **kw):
    """pyogrio.read_dataframe with case-insensitive column names.

    NHDPlus HR packages from 2023 on use lower-case field names (nhdplusid, ftype ...);
    earlier ones use mixed case (NHDPlusID, FType ...). Columns come back named as requested.
    """
    import pyogrio

    if columns is None:
        return pyogrio.read_dataframe(src, layer=layer, **kw)
    have = {f.lower(): f for f in pyogrio.read_info(src, layer=layer)["fields"]}
    miss = [c for c in columns if c.lower() not in have]
    if miss:
        raise KeyError(f"{layer}: no field(s) {miss} in {src}")
    df = pyogrio.read_dataframe(src, layer=layer, columns=[have[c.lower()] for c in columns], **kw)
    return df.rename(columns={have[c.lower()]: c for c in columns})


def build_flowlines(gpkg, coastline=None, simplify_m=5.0) -> gpd.GeoDataFrame:
    """Reduce one NHDPlus HR HU4 GeoPackage to network flowlines with VAAs.

    gpkg: path (or /vsizip/ path) to NHDPLUS_H_<hu4>_HU4_GPKG.gpkg.
    coastline: GeoDataFrame of coastline lines (any CRS) for outlet_coast_km.
    """
    import pyogrio

    fl = read_layer(gpkg, layer="NHDFlowline", columns=FLOW_COLS[:-1])
    vaa = read_layer(gpkg, layer="NHDPlusFlowlineVAA", columns=VAA_COLS[1:] + ["NHDPlusID"],
                                 read_geometry=False)
    fl = fl[fl["FType"].isin(KEEP_FTYPE)]
    fl = fl.merge(vaa, on="NHDPlusID", how="inner")  # network flowlines only
    fl = fl[np.isfinite(fl["PathLength"]) & (fl["PathLength"] >= 0)]
    geom = shapely.force_2d(fl.geometry.values)
    geom = shapely.line_merge(geom)
    fl = gpd.GeoDataFrame(fl.drop(columns="geometry"), geometry=geom, crs=fl.crs).to_crs(CRS)
    if simplify_m:
        fl["geometry"] = fl.geometry.simplify(simplify_m, preserve_topology=False)
    fl.columns = [c if c == "geometry" else c.lower() for c in fl.columns]

    # river system attributes from its terminal path
    term = fl[fl["levelpathi"] == fl["terminalpa"]]
    names = (term.dropna(subset=["gnis_name"]).sort_values("totdasqkm", ascending=False)
             .groupby("terminalpa")["gnis_name"].first())
    outlet = term.sort_values("hydroseq").groupby("terminalpa").head(1)  # most downstream
    out_pts = gpd.GeoDataFrame(outlet[["terminalpa", "totdasqkm"]],
                               geometry=_last_point(outlet.geometry.values), crs=CRS)
    if coastline is not None:
        c = coastline.to_crs(CRS)[["geometry"]]
        j = gpd.sjoin_nearest(out_pts, c, distance_col="d")
        j = j[~j.index.duplicated()]
        out_pts["outlet_coast_km"] = j["d"] / 1000
    else:
        out_pts["outlet_coast_km"] = np.nan
    riv = out_pts.drop(columns="geometry").rename(columns={"totdasqkm": "outlet_da_km2"})
    # local catchment area of each terminal system (excludes area inherited through
    # divergences/diversions, which TotDASqKm carries in full)
    local = vaa.groupby("TerminalPa")["AreaSqKm"].sum()
    riv["local_area_km2"] = riv["terminalpa"].map(local).fillna(0)
    riv["name"] = riv["terminalpa"].map(names)
    riv["main_len_km"] = riv["terminalpa"].map(term.geometry.length.groupby(term["terminalpa"]).sum()
                                               / 1000)
    groups = merge_distributaries(gpkg, riv)
    riv = riv.merge(groups, on="terminalpa", how="left")
    fl = fl.merge(riv[["terminalpa", "outlet_coast_km", "river_id", "river_name", "river_da_km2",
                       "river_local_km2"]], on="terminalpa", how="left")
    fl = fl.drop(columns="areasqkm")
    return fl[["nhdplusid", "gnis_name", "ftype", "pathlength", "terminalpa", "river_id",
               "levelpathi", "streamorde", "totdasqkm", "divergence", "river_name",
               "river_da_km2", "river_local_km2", "outlet_coast_km", "geometry"]]


def merge_distributaries(gpkg, riv, min_ratio=0.5, max_local_ratio=0.25, max_local_km2=None):
    """Group terminal paths that are distributaries of one river.

    NHDPlus gives every delta/distributary outlet its own TerminalPa. Using the
    NHDPlusFlow table, a terminal system B fed by system A is merged into A when

      * B's outlet drainage area is >= min_ratio of A's (B carries A's water), and
      * B's own local catchment is <= max_local_ratio of the catchment of the
        system A belongs to (B is mostly channel, like a delta pass), and
        optionally <= max_local_km2.

    Each B attaches to one donor system only (the largest local catchment).
    The second test keeps separate basins that only receive a diversion. For example,
    the Barataria Basin gets Mississippi water through Davis Pond, so its outlet
    TotDASqKm equals the Mississippi's, yet it drains thousands of km2 of its own.
    Small creeks linked by canals also stay separate (first test). Returns
    terminalpa -> river_id (system with the largest local catchment), river_name (its main
    stem, else the longest named main stem), river_da_km2 (outlet drainage area), river_local_km2
    (summed local catchment area of the group).
    """
    import pyogrio

    flow = read_layer(gpkg, layer="NHDPlusFlow", columns=["FromNHDPID", "ToNHDPID"],
                                  read_geometry=False)
    vaa = read_layer(gpkg, layer="NHDPlusFlowlineVAA",
                                 columns=["NHDPlusID", "TerminalPa"], read_geometry=False)
    tp = vaa.set_index("NHDPlusID")["TerminalPa"]
    da = riv.set_index("terminalpa")["outlet_da_km2"]
    loc = riv.set_index("terminalpa")["local_area_km2"]
    f = pd.DataFrame({"a": flow["FromNHDPID"].map(tp), "b": flow["ToNHDPID"].map(tp)}).dropna()
    f = f[f.a != f.b].drop_duplicates()
    f["da_a"], f["da_b"] = f.a.map(da), f.b.map(da)
    f["loc_a"], f["loc_b"] = f.a.map(loc), f.b.map(loc)
    f = f[(f.da_a > 0) & (f.da_b > 0) & (f.da_b >= min_ratio * f.da_a)]
    if max_local_km2 is not None:
        f = f[f.loc_b <= max_local_km2]
    donors = f.groupby("b")["a"].apply(list).to_dict()

    # A receiver b attaches to the donor whose ROOT system has the largest local
    # catchment, provided loc_b <= max_local_ratio * that root's catchment. Comparing
    # against the root (not the donor terminal) lets a pass fed through other small
    # passes still join its river (Suwannee delta), while a basin that only receives
    # a diversion stays separate (Barataria vs the leveed Mississippi). Passes can feed
    # each other in any order, so attachment repeats until nothing changes. Every
    # attachment goes to a root with a >= 1/ratio larger catchment, so no cycles form.
    parent = {}

    def find(x):
        while x in parent:
            x = parent[x]
        return x

    order = list(riv.sort_values("local_area_km2", ascending=False)["terminalpa"])
    changed = True
    while changed:
        changed = False
        for bt in order:
            if bt in parent:
                continue
            best_root, best_loc = None, -1.0
            for at in donors.get(bt, []):
                r = find(at)
                if r == bt:
                    continue
                lr = loc.get(r, 0.0)
                if loc.get(bt, 0.0) <= max_local_ratio * lr and lr > best_loc:
                    best_root, best_loc = r, lr
            if best_root is not None:
                parent[bt] = best_root
                changed = True

    g = riv[["terminalpa", "outlet_da_km2", "local_area_km2", "name", "main_len_km"]].copy()
    g["root"] = g["terminalpa"].map(find)
    # representative = the system with the largest local catchment (the river proper,
    # not a pass that inherits the same total drainage area)
    rep = g.sort_values(["local_area_km2", "outlet_da_km2"], ascending=False).groupby("root").agg(
        river_id=("terminalpa", "first"), river_da_km2=("outlet_da_km2", "max"),
        river_local_km2=("local_area_km2", "sum"))
    # name: the representative system's own main stem; if unnamed, the longest named
    # main stem in the group (deltas: the river, not a pass)
    nm = (g.dropna(subset=["name"]).sort_values("main_len_km", ascending=False)
          .groupby("root")["name"].first().rename("longest_name"))
    g = g.join(rep, on="root").join(nm, on="root")
    own = g.set_index("terminalpa")["name"]
    g["river_name"] = g["river_id"].map(own).fillna(g["longest_name"])
    return g[["terminalpa", "river_id", "river_name", "river_da_km2", "river_local_km2"]]


def _last_point(geoms):
    """Downstream end point of each (merged) flowline."""
    out = []
    for g in geoms:
        if g is None or g.is_empty:
            out.append(None)
            continue
        if g.geom_type == "MultiLineString":
            g = max(g.geoms, key=lambda p: p.length)
        out.append(shapely.Point(g.coords[-1]))
    return np.array(out, dtype=object)


def drainage_assign(points: gpd.GeoDataFrame, flowlines: gpd.GeoDataFrame, raw_dir, hu4,
                    nhd_dir=None, max_snap_m=1500.0) -> pd.DataFrame:
    """Assign each point to the flowline it drains to, not merely the nearest one.

    1. catchment: the NHDPlus HR catchment (NHDPlusCatchment, from the raw HU4 GeoPackage)
       holding the point; its NHDPlusID is the flowline it drains to. Catchments follow
       the 10 m DEM and NHDPlus walls, so backswamp behind a levee drains to the bayou
       or canal of its own catchment, not to the leveed main stem next to it.
    2. hu12: if that catchment's flowline is not in the network (isolated, coastline or
       ditch features), the nearest network flowline within max_snap_m inside the same
       HU12 (data/nhdplus/wbdhu12_<hu4>.gpkg).
    3. none: neither; the point is left unassigned.

    Returns DataFrame(index=points.index, flowline_index, snap_method).
    """
    import zipfile

    import pyogrio

    pts = points[["geometry"]].to_crs(CRS)
    out = pd.DataFrame({"flowline_index": np.nan, "snap_method": "none"}, index=points.index)
    raw = next(Path(raw_dir).glob(f"NHDPLUS_H_{hu4}_HU4_GPKG*.zip"), None)
    ids = pd.Series(flowlines.index.values, index=flowlines.nhdplusid.astype("int64").values)
    ids = ids[~ids.index.duplicated()]
    if raw is not None:
        # cache the HU4 catchment layer once (reading it from the zip per call is slow)
        cache = Path(nhd_dir or Path(raw_dir)) / f"catchment_{hu4}.parquet"
        if cache.exists():
            cat = gpd.read_parquet(cache)
        else:
            with zipfile.ZipFile(raw) as zf:
                inner = next(n for n in zf.namelist() if n.lower().endswith(".gpkg"))
            cat = read_layer(f"/vsizip/{raw}/{inner}", layer="NHDPlusCatchment",
                                         columns=["NHDPlusID"]).to_crs(CRS)
            cat.to_parquet(cache)
        bb = pts.total_bounds + np.array([-2000, -2000, 2000, 2000])
        cat = cat.iloc[cat.sindex.query(shapely.box(*bb))]
        j = gpd.sjoin(pts, cat, how="left", predicate="within")
        j = j[~j.index.duplicated()]
        cid = j["NHDPlusID"].astype("float").astype("Int64")
        fi = cid.map(ids)
        ok = fi.notna()
        out.loc[ok[ok].index, "flowline_index"] = fi[ok].astype(float)
        out.loc[ok[ok].index, "snap_method"] = "catchment"
    todo = out.index[out.snap_method == "none"]
    h12p = Path(nhd_dir or "") / f"wbdhu12_{hu4}.gpkg"
    if len(todo) and h12p.exists():
        h12 = gpd.read_file(h12p).to_crs(CRS)
        hc = next(c for c in h12.columns if c.lower() == "huc12")
        h12 = h12[[hc, "geometry"]].rename(columns={hc: "huc12"})
        pj = gpd.sjoin(pts.loc[todo], h12, how="left", predicate="within")
        pj = pj[~pj.index.duplicated()]
        bb = pts.loc[todo].total_bounds + np.array([-1, -1, 1, 1]) * (max_snap_m + 5000)
        near = flowlines.iloc[flowlines.sindex.query(shapely.box(*bb))]
        mid = gpd.GeoDataFrame(geometry=near.geometry.interpolate(0.5, normalized=True), crs=CRS)
        fj = gpd.sjoin(mid, h12, how="left", predicate="within")
        fh = fj[~fj.index.duplicated()]["huc12"]
        for code, sub in pj.dropna(subset=["huc12"]).groupby("huc12"):
            cand = flowlines.loc[fh.index[fh == code]]
            if cand.empty:
                continue
            nj = gpd.sjoin_nearest(sub[["geometry"]], cand[["geometry"]], how="left",
                                   max_distance=max_snap_m)
            nj = nj[~nj.index.duplicated()].dropna(subset=["index_right"])
            out.loc[nj.index, "flowline_index"] = nj["index_right"].astype(float).values
            out.loc[nj.index, "snap_method"] = "hu12"
    return out


def channel_distance(points: gpd.GeoDataFrame, flowlines: gpd.GeoDataFrame,
                     max_snap_m=3000.0, assign: pd.DataFrame | None = None) -> pd.DataFrame:
    """Snap points to a flowline and compute along-channel distance.

    Without `assign`, each point snaps to the nearest flowline within max_snap_m. With
    `assign` (drainage_assign), each point uses its assigned flowline instead; points with
    none get NaN. Returns a DataFrame aligned with `points.index` with columns
    river_id (distributaries merged), terminal_id, river_name, channel_km,
    snap_m, stream_order, totda_km2, outlet_coast_km, flowline_id, and, with the salt tables,
    outlet_salt_km, channel_ref and drain (edge: the downstream path reaches the salt-water
    edge; otherwise the system's outlet class, coastal_water or inland).
    """
    pts = points[["geometry"]].to_crs(CRS)
    if assign is None:
        j = gpd.sjoin_nearest(pts, flowlines, how="left", max_distance=max_snap_m,
                              distance_col="snap_m")
        j = j[~j.index.duplicated()]
    else:
        fi = assign.reindex(pts.index)["flowline_index"]
        j = pd.DataFrame(index=pts.index)
        j["index_right"] = fi.values
        have = fi.notna().values
        att = flowlines.drop(columns="geometry").reindex(fi[have].astype(int).values)
        att.index = pts.index[have]
        j = j.join(att)
        j = gpd.GeoDataFrame(j, geometry=pts.geometry, crs=CRS)
        sm = np.full(len(j), np.nan)
        sm[have] = shapely.distance(pts.geometry.values[have],
                                    flowlines.geometry.reindex(fi[have].astype(int).values).values)
        j["snap_m"] = sm
        j["snap_method"] = assign.reindex(pts.index)["snap_method"].values
    out = pd.DataFrame(index=points.index)
    if "snap_method" in j:
        out["snap_method"] = j["snap_method"]
    hit = j["index_right"].notna()
    line = flowlines.geometry.reindex(j.loc[hit, "index_right"].astype(int)).values
    along = shapely.line_locate_point(line, j.loc[hit].geometry.values)
    offset_km = (shapely.length(line) - along) / 1000.0
    out["flowline_id"] = j["nhdplusid"]
    out["river_id"] = j["river_id"]
    out["terminal_id"] = j["terminalpa"]
    out["river_name"] = j["river_name"]
    out["stream_order"] = j["streamorde"]
    out["totda_km2"] = j["totdasqkm"]
    out["outlet_coast_km"] = j["outlet_coast_km"]
    out["snap_m"] = j["snap_m"]
    ck = np.full(len(out), np.nan)
    pl = j.loc[hit, "pathlength"].values
    ck[hit.values] = pl + offset_km + np.nan_to_num(j.loc[hit, "outlet_coast_km"].values)
    out["channel_coast_km"] = ck  # to the open-ocean coastline (pre-9 Dec 2026 definition)
    if "psalt_km" in flowlines:
        # to the salt-water edge (swirs.salt; pipeline/01f_salt_edge.py)
        t = j.loc[hit, "touch_t_km"].values.astype(float)
        ps = j.loc[hit, "psalt_km"].values.astype(float)
        os_ = j.loc[hit, "outlet_salt_km"].values.astype(float)
        own = np.isfinite(t)
        cs = np.where(own, np.maximum(offset_km - np.nan_to_num(t), 0.0),
                      np.where(np.isfinite(ps), pl + offset_km - ps, pl + offset_km + os_))
        sk = np.full(len(out), np.nan)
        sk[hit.values] = cs
        out["channel_km"] = sk
        osk = np.full(len(out), np.nan)
        osk[hit.values] = os_
        out["outlet_salt_km"] = osk
        out["channel_ref"] = np.where(np.isfinite(sk), "salt_edge", "")
        reach = np.where(own | np.isfinite(ps), "edge", "")
        if "outlet_class" in j:
            oc = j.loc[hit, "outlet_class"].astype(object).fillna("").values
            reach = np.where(reach == "edge", "edge", oc)
        dr = np.full(len(out), "", dtype=object)
        dr[hit.values] = reach
        out["drain"] = dr
    else:
        out["channel_km"] = ck
        out["channel_ref"] = np.where(np.isfinite(ck), "coastline", "")
    return out


def flowline_channel_km(fl):
    """Channel distance of each flowline's downstream end (to the salt-water edge when the
    salt tables are loaded, else to the coastline)."""
    if "psalt_km" in fl:
        t, ps = fl["touch_t_km"].astype(float), fl["psalt_km"].astype(float)
        return np.where(np.isfinite(t), 0.0, np.where(np.isfinite(ps), fl.pathlength - ps,
                                                     fl.pathlength + fl.outlet_salt_km.astype(float)))
    return fl.pathlength + fl.outlet_coast_km.fillna(0)


def load_flowlines(nhd_dir, hu4s=None) -> gpd.GeoDataFrame:
    files = sorted(Path(nhd_dir).glob("flowlines_*.gpkg"))
    if hu4s is not None:
        files = [f for f in files if f.stem.split("_")[-1] in set(hu4s)]
    if not files:
        return gpd.GeoDataFrame(columns=["geometry"], geometry="geometry", crs=CRS)
    parts = []
    for f in files:
        g = gpd.read_file(f)
        sp = f.with_name(f.name.replace("flowlines_", "salt_").replace(".gpkg", ".parquet"))
        if sp.exists():  # salt-water edge distances (pipeline/01f_salt_edge.py)
            st = pd.read_parquet(sp)
            g = g.merge(st, left_on=g.nhdplusid.astype("int64"), right_on="nhdplusid",
                        how="left", suffixes=("", "_s")).drop(columns=["key_0", "nhdplusid_s"],
                                                              errors="ignore")
        parts.append(g)
    have = [("psalt_km" in g) for g in parts]
    if any(have) and not all(have):
        raise RuntimeError("salt tables exist for some HU4s only; run 01f_salt_edge.py for all")
    return gpd.GeoDataFrame(pd.concat(parts, ignore_index=True), crs=CRS)
