"""Unit tests for swirs.env (no network)."""
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
from shapely.geometry import LineString, box

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from swirs import env  # noqa: E402


def test_mann_kendall_sen():
    rng = np.random.default_rng(0)
    y = 2.0 * np.arange(30) + rng.normal(0, 1, 30)
    slope, p, tau, n = env.mann_kendall(y)
    assert abs(slope - 2.0) < 0.15 and p < 1e-6 and tau > 0.9 and n == 30
    slope, p, _, _ = env.mann_kendall(rng.normal(0, 1, 30))
    assert p > 0.01 and abs(slope) < 0.1
    y = np.r_[np.full(10, 1.0), np.full(10, 2.0)]  # ties
    assert env.mann_kendall(y)[1] < 0.01


def test_read_climdiv(tmp_path):
    f = tmp_path / "pdsi.txt"
    f.write_text("0801052001" + "".join(f"{v:7.2f}" for v in [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, -99.99])
                 + "\n" + "0801012001" + "   1.00" * 12 + "\n")
    d = env.read_climdiv(f, "05")
    assert len(d) == 12 and set(d.climdiv) == {"0801"}
    assert d.value.isna().sum() == 1 and d.value.iloc[0] == 1


def units_gdf():
    u = gpd.GeoDataFrame({"huc8": ["00000001"], "name": ["a"]},
                         geometry=[box(1_000_000, 800_000, 1_010_000, 810_000)], crs=env.CRS)
    u["ref_x"], u["ref_y"] = 1_005_000.0, 805_000.0
    ll = gpd.GeoSeries(gpd.points_from_xy(u.ref_x, u.ref_y), crs=env.CRS).to_crs("EPSG:4326")
    u["ref_lon"], u["ref_lat"] = ll.x, ll.y
    return u


def test_storm_buffers():
    u = units_gdf()
    from pyproj import Transformer
    inv = Transformer.from_crs(env.CRS, "EPSG:4326", always_xy=True)
    # straight track passing 75 miles east of the unit, sparse fixes 600 km apart
    xs = np.full(3, 1_005_000 + 75 * env.MILE_M)
    ys = np.array([205_000.0, 805_000.0, 1_405_000.0])
    lon, lat = inv.transform(xs, ys)
    t = pd.DataFrame({"SID": "s1", "SEASON": 2000, "NAME": "X", "LAT": lat, "LON": lon,
                      "time": pd.date_range("2000-09-01", periods=3, freq="12h"),
                      "wind_kt": [70.0, 100.0, 70.0], "USA_SSHS": 3})
    ev, yr = env.storm_exposure(t, u)
    assert abs(ev.min_dist_mi.iloc[0] - 75) < 1
    r = yr[yr.year == 2000].set_index("buffer_mi")
    assert r.loc[50, "n_ts_plus"] == 0
    assert r.loc[100, "n_major"] == 1 and r.loc[200, "n_hurricane"] == 1


def test_drainage_density():
    u = units_gdf()
    x0, y0 = 1_000_000, 800_000
    lines = [LineString([(x0 + 1000, y0 + 5000), (x0 + 9000, y0 + 5000)]),  # 8 km natural
             LineString([(x0 + 5000, y0 - 5000), (x0 + 5000, y0 + 5000)]),  # 5 km inside, canal
             LineString([(x0 + 2000, y0 + 2000), (x0 + 2000, y0 + 3000)])]  # coastline, ignored
    af = gpd.GeoDataFrame({"ftype": [460, 336, 566]}, geometry=lines, crs=env.CRS)
    net = gpd.GeoDataFrame({"pathlength": [10.0]}, geometry=[lines[0]], crs=env.CRS)
    d = env.drainage_stats(af, net, u, "huc8").iloc[0]
    assert np.isclose(d.dd_natural_m_per_m2, 8000 / 1e8)
    assert np.isclose(d.dd_anthro_m_per_m2, 5000 / 1e8)
    assert np.isclose(d.anthro_frac, 5 / 13)
    assert np.isclose(d.max_flowpath_km, 18.0)


def test_monthly_annual_and_trend():
    t = pd.date_range("1990-01-01", "2009-12-31", freq="D")
    v = 100 + 0.01 * np.arange(len(t)) / 365.25 * 365  # +3.65/yr
    d = pd.DataFrame({"monitoring_location_id": "USGS-1", "parameter_code": "00060",
                      "time_series_id": "a", "time": t.astype(str), "value": v})
    d = d[~((d.time >= "1995-03-01") & (d.time < "1995-03-25"))]  # incomplete month dropped
    m, a = env.monthly_annual(d)
    assert len(a) == 20 and (m.n_days >= 20).all() and len(m) == 239
    tr = env.trend_table(a, ["monitoring_location_id"]).iloc[0]
    assert abs(tr.sen_slope_per_yr - 3.65) < 0.1 and tr.mk_p < 1e-6
