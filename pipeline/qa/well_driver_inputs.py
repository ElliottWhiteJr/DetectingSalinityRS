"""Inputs for stats/06_well_drivers.R: well attributes, nearest USGS gages, 2015-18 USGS daily extract.

    python3 -W ignore pipeline/qa/well_driver_inputs.py --run runs/v1 --env runs/v1/env --out runs/v1/drivers
"""
import argparse
from pathlib import Path
import numpy as np, pandas as pd, geopandas as gpd

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--run", default="runs/v1"); ap.add_argument("--env", default="runs/v1/env")
ap.add_argument("--nhd", default="data/nhdplus"); ap.add_argument("--hu4", nargs="+", default=["0311", "0312", "0809", "1202"])
ap.add_argument("--departures", default=None, help="wells_departures.csv (default <run>/stats)")
ap.add_argument("--out", default="runs/v1/drivers"); ap.add_argument("--max-km", type=float, default=100)
a = ap.parse_args()
run, env, O = Path(a.run), Path(a.env), Path(a.out); O.mkdir(parents=True, exist_ok=True)

d = pd.read_parquet(env / "usgs_daily.parquet")
d = d[(d.time >= "2014-10-01") & (d.time <= "2019-03-31")].copy()
d["time"] = pd.to_datetime(d.time).dt.strftime("%Y-%m-%d")
d = d.groupby(["monitoring_location_id", "parameter_code", "time"], as_index=False).value.mean()
d.to_csv(O / "usgs_daily_2015_2018.csv.gz", index=False)

w = pd.read_csv(run / "wells_phenometrics.csv", dtype={"huc8": str, "river_id": str}); w["huc8"] = w.huc8.str.zfill(8)
dep = pd.read_csv(a.departures or run / "stats" / "wells_departures.csv")
keep = ["well", "region", "huc8", "river_id", "river_name", "channel_km", "x", "y", "lon", "lat", "sal_median", "sal_p90",
        "frac_gt2ppt", "wl_median_cm", "frac_wl_gt0", "wl_storm_max_cm"]
att = w[[c for c in keep if c in w]].merge(
    dep[["well"] + [c for c in ["elev_m", "dist_coast_m", "d_p50", "d_gs", "d_ds", "d_gs_ds", "d_amp"] if c in dep]], on="well", how="left")
g = gpd.GeoDataFrame(att, geometry=gpd.points_from_xy(att.x, att.y), crs="EPSG:5070")
h = pd.concat([gpd.read_file(Path(a.nhd) / f"wbdhu12_{x}.gpkg").to_crs(5070)[["huc12", "geometry"]] for x in a.hu4])
g = gpd.sjoin(g, h, how="left", predicate="within").drop(columns="index_right")
dd = pd.read_csv(env / "drainage_huc12.csv", dtype={"huc12": str})
g = g.merge(dd[["huc12", "dd_natural_km_per_km2", "dd_anthro_km_per_km2", "dd_total_km_per_km2", "anthro_frac"]], on="huc12", how="left")
g.drop(columns="geometry").to_csv(O / "well_attributes.csv", index=False)

s = pd.read_csv(env / "usgs_sites.csv", dtype={"huc8": str, "river_id": str}); s["huc8"] = s.huc8.str.zfill(8)
s = gpd.GeoDataFrame(s, geometry=gpd.points_from_xy(s.lon, s.lat), crs=4326).to_crs(5070)
s["sx"], s["sy"] = s.geometry.x, s.geometry.y
s = pd.DataFrame(s.drop(columns="geometry")).drop_duplicates("monitoring_location_id")
dw = d[(d.time >= "2015-04-01") & (d.time <= "2018-12-31")]
cov = dw.groupby(["monitoring_location_id", "parameter_code"]).size().rename("n_days").reset_index()
PAR = {"00060": "discharge", "00065": "gage_height", "00095": "spec_cond", "00480": "salinity"}
rows = []
for _, r in g.iterrows():
    for pc, name in PAR.items():
        c = cov[(cov.parameter_code == pc) & (cov.n_days >= 300)].merge(s, on="monitoring_location_id")
        if c.empty:
            continue
        c["dist_km"] = np.hypot(c.sx - r.x, c.sy - r.y) / 1000
        c["relation"] = np.where(c.river_id == r.river_id, "same river", np.where(c.huc8 == r.huc8, "same HUC8", "nearest"))
        c["rank"] = c.relation.map({"same river": 0, "same HUC8": 1, "nearest": 2})
        c = c[c.dist_km <= a.max_km].sort_values(["rank", "dist_km"])
        if c.empty:
            continue
        b = c.iloc[0]
        rows.append(dict(well=r.well, driver=name, parameter_code=pc, site=b.monitoring_location_id, relation=b.relation,
                         dist_km=round(b.dist_km, 1), site_channel_km=b.channel_km, n_days=b.n_days))
pd.DataFrame(rows).to_csv(O / "well_gage_match.csv", index=False)
print("->", O)
