"""Step 1f: salt-water edge and along-channel distance to it, per NHDPlus HR HU4.

Replaces the open-ocean coastline as the reference for "distance to the coast".
The open coastline leaves out bays, sounds, coastal lakes and estuaries, so rivers
that end in them (the Neches in Sabine Lake, the Barataria swamps behind Barataria
Bay) got channel distances of 50-70 km for swamp next to brackish water. The edge
(swirs.salt) is C-CAP 1996 estuarine wetland / aquatic bed plus the open coastline.

1. Edge masks for every grid tile within --max-coast-km of the coastline (no PFO
   filter: open marsh and bay tiles hold most of the edge).
2. For each HU4 in --hu4 (raw NHDPlus HR GeoPackages in --raw):
   * which network flowlines touch the edge, and how far above each flowline's
     downstream end its most upstream touch lies (touch_t_km);
   * walking down DnHydroSeq, the PathLength of the first touch on each flowline's
     downstream path (psalt_km = PathLength(s) + touch_t_km(s));
   * for each terminal system, the straight-line distance from its outlet to the
     edge (outlet_salt_km), used where no flowline on the path touches the edge, and its
     outlet class (edge / coastal_water / inland): whether it drains to salt water at all.
   Written to <nhd>/salt_<hu4>.parquet; swirs.nhd.load_flowlines merges it, and
   swirs.nhd.channel_distance then returns channel_km measured to the salt-water
   edge (the coastline-based value is kept as channel_coast_km).

Outputs:
  <out>/edge60.npz, <out>/edge240.parquet, <out>/edge_tiles.csv
  <nhd>/salt_<hu4>.parquet          nhdplusid, touch_t_km, psalt_km, outlet_salt_km
  <out>/rivers_<hu4>.csv            per river: outlet_coast_km, outlet_salt_km, flag

Example:
  python3 pipeline/01f_salt_edge.py --ccap data/ccap/conus_1996_ccap_landcover_20200311.tif \\
      --huc8 data/wbd_hu8.gpkg --coastline data/coastline_gulf_atlantic.gpkg \\
      --raw data/raw --nhd data/nhdplus --out data/salt_edge \\
      --hu4 0311 0312 0807 0808 0809 1201 1202 1203 1204

  # add the Pacific coast to the existing edge (edge only; channel tables need NHDPlus per HU4)
  python3 pipeline/01f_salt_edge.py --ccap data/ccap/conus_1996_ccap_landcover_20200311.tif \\
      --huc8 data/wbd_hu8.gpkg --coastline data/coastline_conus.gpkg --out data/salt_edge --append
"""
import argparse
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from swirs import nhd  # noqa: E402
from swirs.ccap import GridReader  # noqa: E402
from swirs.grid import CRS, RES, TILE_PX, Tile  # noqa: E402
from swirs.salt import ESTUARINE, F60, F240, N240, SaltEdge, _dilate, coarse  # noqa: E402

_W = {}


def _init(a):
    import geopandas as gpd

    _W["a"] = a
    _W["rd"] = GridReader(a.ccap)
    _W["coast"] = gpd.read_file(a.coastline).to_crs(CRS)[["geometry"]]


def edge_tile(tid):
    from affine import Affine
    from rasterio import features

    a = _W["a"]
    t = Tile.from_id(tid)
    c = _W["rd"].read(t)
    m = np.isin(c, ESTUARINE)
    n_est = int(m.sum())
    if a.min_patch_px > 1 and m.any():
        sv = features.sieve(m.astype(np.uint8), size=a.min_patch_px, connectivity=8)
        m = (sv == 1) & m
    x0, _, _, y1 = t.bounds
    tr = Affine(RES, 0, x0, 0, -RES, y1)
    cs = _W["coast"].cx[x0:x0 + TILE_PX * RES, y1 - TILE_PX * RES:y1]
    n_coast = 0
    if len(cs):
        cm = features.rasterize([(g, 1) for g in cs.geometry], out_shape=m.shape, transform=tr,
                                all_touched=True, dtype="uint8").astype(bool)
        n_coast = int(cm.sum())
        m |= cm
    if not m.any():
        return tid, None, None, n_est, n_coast
    m60 = _dilate(coarse(m, F60))
    m240 = coarse(m, F240)
    ii, jj = np.nonzero(m240)
    cell = TILE_PX * RES / N240
    pts = np.column_stack([x0 + (jj + 0.5) * cell, y1 - (ii + 0.5) * cell])
    return tid, np.packbits(m60.ravel()), pts, n_est, n_coast


def build_edge(a):
    import geopandas as gpd

    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from importlib import import_module

    bt = import_module("01_build_tiles")
    with GridReader(a.ccap) as rd:
        cand = list(rd.iter_tiles())
    cand = bt.candidate_filter(cand, a.huc8, a.coastline, a.max_coast_km)
    ids = sorted({t.id for t in cand})
    print(f"edge: {len(ids)} grid tiles within {a.max_coast_km} km of the coastline", flush=True)
    out = Path(a.out)
    keys, bits, pts, rows = [], [], [], []
    if a.append and (out / "edge_tiles.csv").exists():
        # keep the tiles already built (same inputs give the same masks); build the rest
        old = pd.read_csv(out / "edge_tiles.csv")
        z = np.load(out / "edge60.npz")
        keys, bits = list(z["keys"]), list(z["bits"])
        pts = [pd.read_parquet(out / "edge240.parquet")[["x", "y"]].to_numpy()]
        rows = old.to_dict("records")
        done = set(old.tile_id)
        ids = [i for i in ids if i not in done]
        print(f"edge: appending; {len(done)} tiles kept, {len(ids)} new", flush=True)
    t0 = time.time()
    with Pool(a.workers, initializer=_init, initargs=(a,)) as pool:
        for k, (tid, b, p, ne, nc) in enumerate(pool.imap_unordered(edge_tile, ids, chunksize=32), 1):
            rows.append(dict(tile_id=tid, estuarine_px=ne, coast_px=nc, has_edge=b is not None))
            if b is not None:
                t = Tile.from_id(tid)
                keys.append(SaltEdge.key(t.row, t.col))
                bits.append(b)
                pts.append(p)
            if k % 2000 == 0:
                print(f"  {k}/{len(ids)} tiles, {(time.time() - t0) / 60:.1f} min", flush=True)
    out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out / "edge60.npz", keys=np.array(keys, np.int64), bits=np.stack(bits))
    p = np.vstack(pts)
    pd.DataFrame({"x": p[:, 0], "y": p[:, 1]}).to_parquet(out / "edge240.parquet", index=False)
    pd.DataFrame(rows).sort_values("tile_id").to_csv(out / "edge_tiles.csv", index=False)
    print(f"edge: {len(keys)} tiles with edge, {len(p):,} 240 m cells", flush=True)


def flowline_touch(fl, edge, step=30.0):
    """touch_t_km per flowline: distance from the downstream end up to the most upstream
    point within the edge (NaN if the flowline does not touch it). Flowlines are
    digitised downstream, so along-distance from the start runs upstream -> downstream."""
    import shapely

    g = shapely.segmentize(fl.geometry.values, step)
    xy, idx = shapely.get_coordinates(g, return_index=True)
    seg = np.r_[0, np.hypot(np.diff(xy[:, 0]), np.diff(xy[:, 1]))]
    seg[np.r_[True, idx[1:] != idx[:-1]]] = 0  # restart at each line
    along = pd.Series(seg).groupby(idx).cumsum().to_numpy()
    length = shapely.length(fl.geometry.values)
    hit = edge.touch(xy[:, 0], xy[:, 1])
    t = np.full(len(fl), np.nan)
    if hit.any():
        first = pd.Series(along[hit]).groupby(idx[hit]).min()  # most upstream touching point
        t[first.index.to_numpy()] = (length[first.index.to_numpy()] - first.to_numpy()) / 1000.0
    return np.clip(t, 0, None)


WATER_WB = (390, 436, 493)  # NHDWaterbody: LakePond, Reservoir, Estuary (not SwampMarsh 466)
WATER_AREA = (312, 336, 445, 460, 537)  # NHDArea: BayInlet, CanalDitch, SeaOcean, StreamRiver, complex channels


def coastal_water(gpkg, edge, coastline, link_m=60.0, reach_m=250.0, min_km2=0.001):
    """Open-water polygons (NHD waterbodies and areas) grouped into connected bodies, and
    whether each body reaches the salt-water edge, the coastline or the sea. Returns
    (polygons GeoDataFrame with `body` and `coastal`, STRtree over them)."""
    import geopandas as gpd
    import pyogrio
    import shapely
    from shapely import STRtree

    parts = []
    for layer, codes in (("NHDWaterbody", WATER_WB), ("NHDArea", WATER_AREA)):
        g = nhd.read_layer(gpkg, layer=layer, columns=["FType", "AreaSqKm"])
        g = g[g.FType.isin(codes) & (g.AreaSqKm.fillna(0) >= min_km2)]
        parts.append(g)
    w = gpd.GeoDataFrame(pd.concat(parts, ignore_index=True), crs=parts[0].crs).to_crs(CRS)
    w["geometry"] = shapely.force_2d(w.geometry.values)
    w = w[~w.geometry.is_empty].reset_index(drop=True)
    tree = STRtree(w.geometry.values)
    a_i, b_i = tree.query(w.geometry.values, predicate="dwithin", distance=link_m)
    parent = np.arange(len(w))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i, j in zip(a_i, b_i):
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[ri] = rj
    w["body"] = [find(i) for i in range(len(w))]
    sea = w.FType.isin([445, 312, 493])
    e_tree = STRtree(shapely.points(edge.xy))
    near_edge = np.zeros(len(w), bool)
    qi, _ = e_tree.query(w.geometry.values, predicate="dwithin", distance=reach_m)
    near_edge[np.unique(qi)] = True
    near_coast = np.zeros(len(w), bool)
    if coastline is not None and len(coastline):
        ci, _ = STRtree(coastline.geometry.values).query(w.geometry.values, predicate="dwithin", distance=reach_m)
        near_coast[np.unique(ci)] = True
    hit = pd.Series(sea.values | near_edge | near_coast).groupby(w.body.values).any()
    w["coastal"] = w.body.map(hit).values
    return w, tree


def do_hu4(hu, a, edge):
    import geopandas as gpd
    import pyogrio
    import shapely

    raw = next(Path(a.raw).glob(f"NHDPLUS_H_{hu}_HU4_GPKG*.zip"), None)
    flp = Path(a.nhd) / f"flowlines_{hu}.gpkg"
    if raw is None or not flp.exists():
        print(f"HU4 {hu}: missing raw zip or {flp.name}; skipped")
        return
    import zipfile

    with zipfile.ZipFile(raw) as zf:
        inner = next(n for n in zf.namelist() if n.lower().endswith(".gpkg"))
    vaa = nhd.read_layer(f"/vsizip/{raw}/{inner}", layer="NHDPlusFlowlineVAA",
                                 columns=["NHDPlusID", "HydroSeq", "DnHydroSeq", "PathLength",
                                          "TerminalPa"], read_geometry=False)
    vaa.columns = [c.lower() for c in vaa.columns]
    fl = gpd.read_file(flp)
    t = flowline_touch(fl, edge)
    touch = pd.Series(t, index=fl.nhdplusid.astype("int64").values)
    v = vaa.dropna(subset=["hydroseq"]).copy()
    v["nhdplusid"] = v.nhdplusid.astype("int64")
    v["t"] = v.nhdplusid.map(touch)
    v = v.sort_values("hydroseq")  # downstream first
    by_hs = dict(zip(v.hydroseq.values, range(len(v))))
    ps = np.full(len(v), np.nan)  # PathLength of the first touch at or below each flowline
    pl, tt, dn = v.pathlength.values, v.t.values, v.dnhydroseq.values
    for i in range(len(v)):
        own = pl[i] + tt[i] if np.isfinite(tt[i]) else np.nan
        d = by_hs.get(dn[i])
        below = ps[d] if d is not None else np.nan
        # nearest salt going downstream from the flowline's downstream end is `below`;
        # psalt of this flowline as seen from upstream is its own touch if it has one
        ps[i] = own if np.isfinite(own) else below
    v["psalt_self"] = ps
    # for a pixel on flowline f, the first touch below f's downstream end:
    dn_idx = [by_hs.get(d) for d in v.dnhydroseq.values]
    v["psalt_km"] = [ps[d] if d is not None else np.nan for d in dn_idx]
    # outlets: straight distance from each terminal system's outlet to the edge
    term = fl.loc[fl.groupby("terminalpa").pathlength.idxmin()]
    end = shapely.get_point(term.geometry.values, -1)
    ex, ey = shapely.get_x(end), shapely.get_y(end)
    od = edge.distance(ex, ey) / 1000.0
    on_edge = edge.touch(ex, ey)
    od[on_edge] = 0.0
    outlet = pd.Series(od, index=term.terminalpa.astype("int64").values)
    # outlet class: does the terminal system drain to salt water?
    #   edge           some flowline of the system touches the edge, or the outlet is <= flag_km from it
    #   coastal_water  the outlet ends in (<= outlet_link_m) a connected body of lakes / estuary / bay / sea
    #                  that reaches the edge or the coastline (e.g. Lake Maurepas -> Pontchartrain)
    #   inland         neither: sinks, closed basins, networks ending in freshwater lakes or marsh
    gk = f"/vsizip/{raw}/{inner}"
    coast = gpd.read_file(a.coastline).to_crs(CRS) if a.coastline else None
    w, wtree = coastal_water(gk, edge, coast)
    oi, wi = wtree.query(shapely.points(np.column_stack([ex, ey])), predicate="dwithin", distance=a.outlet_link_m)
    cw = pd.Series(w.coastal.values[wi]).groupby(oi).any().reindex(range(len(term)), fill_value=False).values
    touch_sys = fl.assign(t=t).groupby("terminalpa").t.apply(lambda s: bool(np.isfinite(s).any()))
    sys_touch = term.terminalpa.map(touch_sys).fillna(False).values.astype(bool)
    ocls = np.where(sys_touch | (od <= a.flag_km), "edge", np.where(cw, "coastal_water", "inland"))
    oclass = pd.Series(ocls, index=term.terminalpa.astype("int64").values)
    fl_out = pd.DataFrame({"nhdplusid": fl.nhdplusid.astype("int64").values, "touch_t_km": t})
    fl_out = fl_out.merge(v[["nhdplusid", "psalt_km"]], on="nhdplusid", how="left")
    fl_out["outlet_salt_km"] = fl.terminalpa.astype("int64").map(outlet).values
    fl_out["outlet_class"] = fl.terminalpa.astype("int64").map(oclass).values
    fl_out.to_parquet(Path(a.nhd) / f"salt_{hu}.parquet", index=False)
    riv = term[["terminalpa", "river_id", "river_name", "outlet_coast_km"]].copy()
    riv["outlet_salt_km"] = od
    riv["any_touch"] = riv.terminalpa.map(fl.assign(t=t).groupby("terminalpa").t.apply(
        lambda s: bool(np.isfinite(s).any())))
    riv["flag_outlet_gt2km"] = riv.outlet_salt_km > a.flag_km
    riv["outlet_class"] = ocls
    riv.to_csv(Path(a.out) / f"rivers_{hu}.csv", index=False)
    big = riv.merge(fl.groupby("terminalpa").totdasqkm.max().rename("da"), left_on="terminalpa",
                    right_index=True)
    big = big[big.da >= 100]
    print(f"HU4 {hu}: {len(fl):,} flowlines, {np.isfinite(t).sum():,} touch the edge; "
          f"{len(big)} terminal systems >= 100 km2: median outlet to coastline "
          f"{big.outlet_coast_km.median():.1f} km, to salt edge {big.outlet_salt_km.median():.1f} km; "
          f"{int(big.flag_outlet_gt2km.sum())} end > {a.flag_km:g} km from the edge; outlet classes "
          + ", ".join(f"{k} {v}" for k, v in riv.outlet_class.value_counts().items()), flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ccap", nargs="+", required=True, help="C-CAP 1996 raster(s)")
    ap.add_argument("--huc8", required=True)
    ap.add_argument("--coastline", required=True)
    ap.add_argument("--raw", default="data/raw", help="folder with NHDPLUS_H_<hu4>_HU4_GPKG.zip")
    ap.add_argument("--nhd", default="data/nhdplus", help="folder with flowlines_<hu4>.gpkg (00_download_data.py)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--hu4", nargs="*", default=[], help="HU4s for the channel tables (none: edge only)")
    ap.add_argument("--append", action="store_true",
                    help="add tiles missing from an existing <out> edge (e.g. a new coast) instead of rebuilding")
    ap.add_argument("--max-coast-km", type=float, default=80.0,
                    help="edge tiles: grid tiles within this distance of the coastline")
    ap.add_argument("--min-patch-px", type=int, default=10, help="smallest estuarine patch kept")
    ap.add_argument("--flag-km", type=float, default=2.0, help="QC: list outlets farther than this")
    ap.add_argument("--outlet-link-m", type=float, default=500.0,
                    help="an outlet this close to a coastal water body drains to it (networks often stop at a bank)")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--skip-edge", action="store_true", help="reuse <out>/edge60.npz")
    a = ap.parse_args()
    if not a.skip_edge:
        build_edge(a)
    edge = SaltEdge(a.out)
    for hu in a.hu4:
        do_hu4(hu, a, edge)


if __name__ == "__main__":
    main()
