"""Step 5: hydrologic and environmental covariates, with spatial and temporal trends.

Analysis units are the HUC8 basins that hold study tiles (optionally only the
basins of selected tiles, e.g. the well tiles). For each unit:

  rainfall   nClimGrid monthly precip -> annual, Apr-Sep (growing season), Oct-Mar totals
  pdsi       climate-division PDSI (area-weighted) -> annual mean / min, Apr-Sep mean
  storms     IBTrACS tracks within 50/100/150/200 miles of the unit reference point
             (CFS-weighted tile centroid): annual counts of TS+, hurricanes, majors
  usgs       USGS daily discharge, gage height, specific conductance, salinity,
             tidal water level, groundwater level; discrete groundwater levels.
             Sites are snapped to NHDPlus for along-channel distance to the coast.
  drainage   drainage density (m/m^2) natural vs anthropogenic (canals, ditches,
             pipelines, conduits) and flow-path lengths, per HUC12, HUC8 and tile
  topo       elevation/slope per HUC8 (~90 m) and per tile (30 m, all + CFS pixels),
             tile GeoTIFFs on the analysis grid
  trends     Mann-Kendall / Sen's slope per unit and variable; spatial gradients
             of the slopes with latitude/longitude; epoch means for joining to
             the phenometric epochs (env_epoch.csv), static covariates (env_static.csv)

Example (well basins):
  python3 pipeline/05_environment.py --run runs/v1 --tiles runs/v1/tiles.csv \
      --select-tiles runs/v1/tiles_wells.csv --steps all
"""
import argparse
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import box

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from swirs import env  # noqa: E402
from swirs.grid import Tile  # noqa: E402

STEPS = ["units", "rainfall", "pdsi", "storms", "usgs", "drainage", "topo", "trends", "figures"]


def load_units(o):
    return gpd.read_file(o / "units.gpkg", dtype={"huc8": str}).astype({"huc8": str})


def unit_tiles(a, units):
    t = pd.read_csv(a.tiles)
    pts = gpd.GeoDataFrame(t, geometry=gpd.points_from_xy((t.xmin + t.xmax) / 2, (t.ymin + t.ymax) / 2),
                           crs=env.CRS)
    j = gpd.sjoin(pts, units[["huc8", "geometry"]], how="inner").drop(columns="index_right")
    if a.select_tiles and not a.all_unit_tiles:
        sel = set(pd.read_csv(a.select_tiles).tile_id)
        j = j[j.tile_id.isin(sel)]
    return j


def step_units(a, o):
    huc_subset = None
    if a.select_tiles:
        s = pd.read_csv(a.select_tiles)
        g = gpd.GeoDataFrame(s, geometry=gpd.points_from_xy((s.xmin + s.xmax) / 2, (s.ymin + s.ymax) / 2),
                             crs=env.CRS)
        h = gpd.read_file(a.wbd_hu8).to_crs(env.CRS)
        huc_subset = sorted(gpd.sjoin(g, h[["huc8", "geometry"]]).huc8.unique())
    if a.huc8:
        huc_subset = sorted(set(huc_subset or []) | set(a.huc8))
    u = env.build_units(a.tiles, a.wbd_hu8, huc_subset)
    u.to_file(o / "units.gpkg", driver="GPKG")
    print(f"units: {len(u)} HUC8s, {u.n_tiles.sum()} tiles, {u.cfs_km2.sum():,.0f} km2 CFS")
    print(u[["huc8", "name", "n_tiles", "cfs_km2"]].to_string(index=False))


def season_sums(m, value, how):
    m = m.copy()
    m["year"], m["month"] = m.date.dt.year, m.date.dt.month
    gs = m[m.month.between(4, 9)]
    out = m.groupby(["huc8", "year"]).agg(**{f"{value}_n": (value, "size")})
    agg = {"sum": "sum", "mean": "mean"}[how]
    out[f"{value}_annual"] = m.groupby(["huc8", "year"])[value].agg(agg)
    out[f"{value}_aprsep"] = gs.groupby(["huc8", "year"])[value].agg(agg)
    out[f"{value}_octmar"] = m[~m.month.between(4, 9)].groupby(["huc8", "year"])[value].agg(agg)
    if how == "mean":
        out[f"{value}_min"] = m.groupby(["huc8", "year"])[value].min()
    out = out[out[f"{value}_n"] == 12].drop(columns=f"{value}_n")
    return out.reset_index()


def step_rainfall(a, o):
    u = load_units(o)
    m = env.nclimgrid_precip(Path(a.data) / "env/nclimgrid_prcp.nc", u, a.start_year)
    m.to_csv(o / "rainfall_monthly.csv", index=False)
    yr = season_sums(m, "prcp_mm", "sum")
    yr.to_csv(o / "rainfall_annual.csv", index=False)
    print(f"rainfall: {len(m):,} unit-months; mean annual "
          f"{yr.groupby('huc8').prcp_mm_annual.mean().round(0).to_dict()}")


def step_pdsi(a, o):
    u = load_units(o)
    d = Path(a.data) / "env"
    m, w = env.pdsi_by_unit(d / "climdiv-pdsidv.txt", f"zip://{d / 'CONUS_CLIMATE_DIVISIONS.shp.zip'}", u,
                            a.start_year)
    m.to_csv(o / "pdsi_monthly.csv", index=False)
    w.to_csv(o / "pdsi_division_weights.csv", index=False)
    yr = season_sums(m, "pdsi", "mean")
    yr.to_csv(o / "pdsi_annual.csv", index=False)
    print(f"pdsi: {len(m):,} unit-months from {w.climdiv.nunique()} divisions")


def step_storms(a, o):
    u = load_units(o)
    tr = env.read_ibtracs(Path(a.data) / "env/ibtracs.NA.list.v04r01.csv", a.start_year)
    ev, yr = env.storm_exposure(tr, u)
    ev.to_csv(o / "storm_events.csv", index=False)
    yr.to_csv(o / "storm_annual.csv", index=False)
    s = yr.groupby(["buffer_mi"])[["n_ts_plus", "n_hurricane", "n_major"]].sum() / u.huc8.nunique()
    print(f"storms: {tr.SID.nunique()} tracks since {a.start_year}; per-unit totals:\n{s}")


def step_usgs(a, o):
    from swirs import nhd

    u = load_units(o)
    key = a.usgs_api_key
    inv = env.usgs_inventory(u, a.start_year, key)
    print(f"usgs: {len(inv)} daily series at {inv.monitoring_location_id.nunique() if len(inv) else 0} sites")
    if len(inv) == 0:
        return
    # along-channel position of each site
    sites = inv.drop_duplicates("monitoring_location_id")[["monitoring_location_id", "lon", "lat", "huc8"]]
    if a.nhd and Path(a.nhd).exists():
        g = gpd.GeoDataFrame(sites, geometry=gpd.points_from_xy(sites.lon, sites.lat), crs="EPSG:4326")
        fl = nhd.load_flowlines(a.nhd, sorted({h[:4] for h in u.huc8}))
        if len(fl):
            cd = nhd.channel_distance(g, fl, max_snap_m=a.max_snap_m)
            sites = pd.concat([sites, cd[["river_id", "river_name", "channel_km", "snap_m",
                                          "stream_order", "totda_km2"]]], axis=1)
    sites.to_csv(o / "usgs_sites.csv", index=False)
    inv.to_csv(o / "usgs_inventory.csv", index=False)
    daily = env.usgs_daily(inv, o / "usgs_cache", a.start_year, key)
    daily.to_parquet(o / "usgs_daily.parquet", index=False)
    mon, ann = env.monthly_annual(daily)
    var = inv.drop_duplicates(["monitoring_location_id", "parameter_code"])[
        ["monitoring_location_id", "parameter_code", "variable", "huc8"]]
    mon.merge(var, how="left").to_csv(o / "usgs_monthly.csv", index=False)
    ann.merge(var, how="left").to_csv(o / "usgs_annual.csv", index=False)
    gw = env.usgs_gw_field(u, a.start_year, key)
    if len(gw):
        gw.to_csv(o / "usgs_gw_field.csv", index=False)
        gw["time"] = pd.to_datetime(gw.time, utc=True, format="mixed")
        gw["year"] = gw.time.dt.year
        gwa = gw.groupby(["monitoring_location_id", "parameter_code", "variable", "huc8", "year"]).agg(
            value=("value", "mean"), n_meas=("value", "size")).reset_index()
        gwa.to_csv(o / "usgs_gw_field_annual.csv", index=False)
    print(f"usgs: {len(daily):,} daily values; {len(ann):,} site-years; "
          f"{len(gw):,} groundwater field measurements")
    print(ann.merge(var).groupby("variable").monitoring_location_id.nunique().rename("sites").to_string())


def step_drainage(a, o):
    u = load_units(o)
    nd = Path(a.nhd)
    hu4s = sorted({h[:4] for h in u.huc8})
    af = [nd / f"allflow_{h}.gpkg" for h in hu4s if (nd / f"allflow_{h}.gpkg").exists()]
    if not af:
        raise SystemExit(f"no allflow_*.gpkg for {hu4s} in {nd}; run step 00 with --only nhdplus")
    allflow = gpd.GeoDataFrame(pd.concat([gpd.read_file(f) for f in af]), crs=env.CRS)
    from swirs import nhd
    net = nhd.load_flowlines(nd, hu4s)
    h12 = gpd.GeoDataFrame(pd.concat([gpd.read_file(nd / f"wbdhu12_{h}.gpkg") for h in hu4s
                                      if (nd / f"wbdhu12_{h}.gpkg").exists()]), crs=env.CRS).to_crs(env.CRS)
    h12 = h12[h12.huc12.str[:8].isin(set(u.huc8))]
    allflow = allflow[allflow.intersects(u.union_all())]
    d12 = env.drainage_stats(allflow, net, h12, "huc12")
    d12["huc8"] = d12.huc12.str[:8]
    d12.to_csv(o / "drainage_huc12.csv", index=False)
    d8 = env.drainage_stats(allflow, net, u, "huc8")
    d8.to_csv(o / "drainage_huc8.csv", index=False)
    t = unit_tiles(a, u)
    tp = gpd.GeoDataFrame(t[["tile_id", "huc8"]], geometry=[box(*Tile.from_id(i).bounds) for i in t.tile_id],
                          crs=env.CRS)
    dt = env.drainage_stats(allflow, net, tp, "tile_id")
    dt.to_csv(o / "drainage_tile.csv", index=False)
    cols = ["huc8", "dd_natural_m_per_m2", "dd_anthro_m_per_m2", "anthro_frac", "max_flowpath_km"]
    print(d8[[c for c in cols if c in d8]].to_string(index=False))


def step_topo(a, o):
    import rasterio

    from swirs.grid import CRS, RES, TILE_PX

    u = load_units(o)
    th = env.unit_topography(u)
    th.to_csv(o / "topo_huc8.csv", index=False)
    print(th.round(3).to_string(index=False))
    t = unit_tiles(a, u)
    td = o / "topo"
    td.mkdir(exist_ok=True)
    rows = []
    for k, r in enumerate(t.itertuples(index=False), 1):
        tile = Tile.from_id(r.tile_id)
        f = td / f"{r.tile_id}_topo.tif"
        if f.exists():
            with rasterio.open(f) as src:
                z, s = src.read(1), src.read(2)
        else:
            z, s = env.tile_topography(tile)
            x0, _, _, y1 = tile.bounds
            from rasterio.transform import from_origin
            with rasterio.open(f, "w", driver="GTiff", width=TILE_PX, height=TILE_PX, count=2,
                               dtype="float32", crs=CRS, transform=from_origin(x0, y1, RES, RES),
                               nodata=np.nan, compress="deflate", predictor=3, tiled=True) as dst:
                dst.write(z, 1)
                dst.write(s, 2)
                dst.set_band_description(1, "elevation_m")
                dst.set_band_description(2, "slope_deg")
        rec = {"tile_id": r.tile_id, "huc8": r.huc8, **env.topo_summary(z.ravel(), s.ravel())}
        mp = Path(a.run) / "tiles" / r.tile_id / f"{r.tile_id}_mask.tif"
        if mp.exists():
            with rasterio.open(mp) as src:
                m = src.read(1) == 1
            rec.update(env.topo_summary(z[m], s[m], prefix="cfs_"))
        rows.append(rec)
        if k % 20 == 0:
            print(f"  topo tiles {k}/{len(t)}", flush=True)
    pd.DataFrame(rows).to_csv(o / "topo_tile.csv", index=False)
    print(f"topo: {len(rows)} tiles -> {td}")


def _annual_long(o):
    """Stack every annual unit-level series into (huc8, variable, year, value)."""
    out = []
    f = o / "rainfall_annual.csv"
    if f.exists():
        d = pd.read_csv(f, dtype={"huc8": str})
        out.append(d.melt(["huc8", "year"], var_name="variable"))
    f = o / "pdsi_annual.csv"
    if f.exists():
        d = pd.read_csv(f, dtype={"huc8": str})
        out.append(d.melt(["huc8", "year"], var_name="variable"))
    f = o / "storm_annual.csv"
    if f.exists():
        d = pd.read_csv(f, dtype={"huc8": str})
        d = d.melt(["huc8", "year", "buffer_mi"], var_name="v")
        d["variable"] = d.v + "_" + d.buffer_mi.astype(str) + "mi"
        out.append(d[["huc8", "year", "variable", "value"]])
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def step_trends(a, o):
    u = load_units(o)
    al = _annual_long(o)
    trows, srows = [], []
    if len(al):
        tu = env.trend_table(al, ["variable", "huc8"], min_years=a.min_years)
        tu["scale"] = "huc8"
        trows.append(tu)
        srows.append(env.spatial_gradients(tu, u, ["variable"]).assign(scale="huc8"))
        ep = env.epoch_means(al, ["huc8", "variable"])
        ep.pivot_table(index=["huc8", "epoch"], columns="variable", values="value").reset_index().to_csv(
            o / "env_epoch.csv", index=False)
    f = o / "usgs_annual.csv"
    if f.exists():
        ua = pd.read_csv(f, dtype={"huc8": str})
        ts = env.trend_table(ua, ["variable", "monitoring_location_id", "huc8"], min_years=a.min_years)
        if len(ts):
            ts["scale"] = "site"
            sites = pd.read_csv(o / "usgs_sites.csv")
            ts = ts.merge(sites.drop(columns=["huc8"]), on="monitoring_location_id", how="left")
            trows.append(ts)
            # spatial: site trend slopes vs site latitude/longitude
            loc = sites[["monitoring_location_id", "lat", "lon"]].rename(
                columns={"monitoring_location_id": "huc8", "lat": "ref_lat", "lon": "ref_lon"})
            srows.append(env.spatial_gradients(
                ts[["variable", "monitoring_location_id", "sen_slope_per_yr", "mk_p"]].rename(
                    columns={"monitoring_location_id": "huc8"}), loc, ["variable"]).assign(scale="site"))
        ep = env.epoch_means(ua, ["monitoring_location_id", "variable"])
        ep.to_csv(o / "usgs_epoch.csv", index=False)
    f = o / "usgs_gw_field_annual.csv"
    if f.exists():
        ga = pd.read_csv(f, dtype={"huc8": str})
        tg = env.trend_table(ga, ["variable", "monitoring_location_id", "huc8"], min_years=a.min_years)
        if len(tg):
            tg["scale"] = "gw_field_site"
            trows.append(tg)
    tr = pd.concat(trows, ignore_index=True) if trows else pd.DataFrame()
    tr.to_csv(o / "trends_temporal.csv", index=False)
    sp = pd.concat(srows, ignore_index=True) if srows else pd.DataFrame()
    sp.to_csv(o / "trends_spatial.csv", index=False)
    # static per-unit table: long-term means + drainage + topography + gauge counts
    st = u[["huc8", "name", "n_tiles", "cfs_km2", "area_km2", "ref_lon", "ref_lat"]].copy()
    if len(al):
        lt = al.pivot_table(index="huc8", columns="variable", values="value", aggfunc="mean")
        lt.columns = [f"mean_{c}" for c in lt.columns]
        st = st.merge(lt.reset_index(), on="huc8", how="left")
    for fn, pre in [("drainage_huc8.csv", ""), ("topo_huc8.csv", "")]:
        if (o / fn).exists():
            st = st.merge(pd.read_csv(o / fn, dtype={"huc8": str}), on="huc8", how="left")
    if (o / "usgs_inventory.csv").exists():
        inv = pd.read_csv(o / "usgs_inventory.csv", dtype={"huc8": str})
        n = inv.groupby(["huc8", "variable"]).monitoring_location_id.nunique().unstack(fill_value=0)
        n.columns = [f"n_sites_{c}" for c in n.columns]
        st = st.merge(n.reset_index(), on="huc8", how="left")
    st.to_csv(o / "env_static.csv", index=False)
    if len(tr):
        sig = tr[tr.mk_p < 0.05]
        print(f"trends: {len(tr)} series, {len(sig)} significant (p<0.05)")
        cols = ["scale", "variable", "huc8", "sen_slope_per_yr", "mk_p", "n_years"]
        print(sig.sort_values(["scale", "variable"])[cols].head(40).to_string(index=False))
    if len(sp):
        print(sp.round(4).to_string(index=False))


def step_figures(a, o):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fd = o / "figures"
    fd.mkdir(exist_ok=True)
    u = load_units(o)
    names = dict(zip(u.huc8, u.name))
    panels = []
    if (o / "rainfall_annual.csv").exists():
        panels.append(("rainfall_annual.csv", "prcp_mm_annual", "Annual precipitation (mm)"))
    if (o / "pdsi_annual.csv").exists():
        panels.append(("pdsi_annual.csv", "pdsi_annual", "Annual mean PDSI"))
    for fn, col, lab in panels:
        d = pd.read_csv(o / fn, dtype={"huc8": str})
        fig, ax = plt.subplots(figsize=(8, 4))
        for h, g in d.groupby("huc8"):
            ax.plot(g.year, g[col], lw=1, label=f"{h} {names.get(h, '')}"[:32])
        ax.set_ylabel(lab)
        ax.legend(fontsize=6, ncol=2)
        fig.tight_layout()
        fig.savefig(fd / f"{col}.png", dpi=150)
        plt.close(fig)
    if (o / "storm_annual.csv").exists():
        d = pd.read_csv(o / "storm_annual.csv", dtype={"huc8": str})
        fig, axs = plt.subplots(1, 4, figsize=(12, 3.2), sharey=True)
        for ax, (b, g) in zip(axs, d.groupby("buffer_mi")):
            m = g.groupby("year")[["n_ts_plus", "n_hurricane", "n_major"]].mean()
            for c in m:
                ax.plot(m.index, m[c].rolling(5, center=True, min_periods=3).mean(), label=c)
            ax.set_title(f"within {b} mi")
        axs[0].set_ylabel("storms / unit / yr (5-yr mean)")
        axs[0].legend(fontsize=7)
        fig.tight_layout()
        fig.savefig(fd / "storm_counts.png", dpi=150)
        plt.close(fig)
    if (o / "usgs_annual.csv").exists():
        d = pd.read_csv(o / "usgs_annual.csv", dtype={"huc8": str})
        vs = sorted(d.variable.unique())
        fig, axs = plt.subplots(len(vs), 1, figsize=(8, 2.2 * len(vs)), squeeze=False)
        for ax, v in zip(axs[:, 0], vs):
            for s, g in d[d.variable == v].groupby("monitoring_location_id"):
                ax.plot(g.year, g.value, lw=.8)
            ax.set_ylabel(v, fontsize=7)
        fig.tight_layout()
        fig.savefig(fd / "usgs_annual.png", dpi=150)
        plt.close(fig)
    print(f"figures -> {fd}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", required=True)
    ap.add_argument("--tiles", required=True, help="tiles.csv from step 01")
    ap.add_argument("--select-tiles", help="only the HUC8s holding these tiles (e.g. tiles_wells.csv)")
    ap.add_argument("--all-unit-tiles", action="store_true",
                    help="tile-level stats for every tile in the selected HUC8s, not only --select-tiles")
    ap.add_argument("--huc8", nargs="+", help="extra HUC8 codes to include")
    ap.add_argument("--data", default="data")
    ap.add_argument("--wbd-hu8", default="data/wbd_hu8.gpkg")
    ap.add_argument("--nhd", default="data/nhdplus")
    ap.add_argument("--max-snap-m", type=float, default=1500)
    ap.add_argument("--start-year", type=int, default=1980)
    ap.add_argument("--min-years", type=int, default=10)
    ap.add_argument("--usgs-api-key", default=None, help="api.waterdata.usgs.gov key (higher rate limit)")
    ap.add_argument("--steps", nargs="+", default=["all"], choices=STEPS + ["all"])
    a = ap.parse_args()
    o = Path(a.run) / "env"
    o.mkdir(parents=True, exist_ok=True)
    steps = STEPS if "all" in a.steps else a.steps
    for s in STEPS:
        if s in steps:
            print(f"== {s}", flush=True)
            globals()[f"step_{s}"](a, o)


if __name__ == "__main__":
    main()
