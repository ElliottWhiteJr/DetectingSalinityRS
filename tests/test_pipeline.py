"""Tests on synthetic data (no network): metrics recovery and the full
tiles -> phenometrics -> extraction chain with a fake Landsat loader."""
import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import from_origin

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from swirs import landsat  # noqa: E402
from swirs.ccap import GridReader, change_label  # noqa: E402
from swirs.grid import Tile  # noqa: E402
from swirs.metrics import epoch_metrics, harmonic_fit  # noqa: E402
from swirs.tile import process_tile  # noqa: E402

RNG = np.random.default_rng(42)


def synth(t, mean, slope, amp, peak_doy, noise=0.02):
    phase = 2 * np.pi * peak_doy / 365.25
    return mean + slope * t + amp * np.cos(2 * np.pi * t - phase) + RNG.normal(0, noise, t.shape)


def test_harmonic_fit_recovers_parameters_with_gaps():
    t = np.sort(RNG.uniform(6, 16, 400))
    truth = [(0.40, 0.000, 0.15, 150), (0.33, -0.004, 0.08, 120), (0.45, 0.002, 0.20, 200)]
    y = np.column_stack([synth(t, *p) for p in truth])
    y[RNG.random(y.shape) < 0.5] = np.nan  # clouds
    m = epoch_metrics(t, y, t_mid=11.0)
    for k, (mean, slope, amp, doy) in enumerate(truth):
        assert abs(m["mean"][k] - (mean + slope * 11.0)) < 0.01
        assert abs(m["slope"][k] - slope) < 0.002
        assert abs(m["amp"][k] - amp) < 0.01
        assert abs(m["peak_doy"][k] - doy) < 6
        assert np.isclose(m["gs"][k], m["mean"][k] + m["amp"][k])
    # lower amplitude & mean (SWI-like pixel) -> lower GS:DS ratio
    assert m["gs_ds"][1] < m["gs_ds"][0]


def test_too_few_observations_is_nan():
    t = np.linspace(0, 1, 10)
    y = np.full((10, 1), 0.4)
    coef, rmse = harmonic_fit(t, y, min_obs=20)
    assert np.isnan(coef).all() and np.isnan(rmse).all()


def test_oli_harmonisation_and_qa():
    dn = np.array([[0, 10000, 20000]], dtype="uint16")
    r = landsat.reflectance(dn)
    assert np.isnan(r[0, 0]) and np.isclose(r[0, 1], 10000 * 2.75e-5 - 0.2)
    qa = np.array([21824, 22280, 1], dtype="uint16")  # clear L8, cloud, fill
    e = landsat.evi(np.full(3, 0.03), np.full(3, 0.04), np.full(3, 0.30), qa)
    assert np.isfinite(e[0]) and np.isnan(e[1]) and np.isnan(e[2])


def test_tile_geobox_matches_grid():
    t = Tile.containing(1_000_000.0, 700_000.0)
    gb = t.geobox()
    assert tuple(gb.shape) == (256, 256)
    assert gb.affine.c == t.bounds[0] and gb.affine.f == t.bounds[3]
    assert (t.bounds[0] - 15) % 30 == 0  # C-CAP / ARD pixel edges


def test_change_label():
    c0 = np.array([13, 13, 13, 13, 13, 2])
    c1 = np.array([13, 14, 18, 21, 5, 13])
    assert change_label(c0, c1).tolist() == [0, 1, 2, 3, 4, 255]


# ---------------------------------------------------------------- end to end
def _write_ccap(path, arr, crs, x0, y1):
    with rasterio.open(path, "w", driver="GTiff", width=arr.shape[1], height=arr.shape[0], count=1,
                       dtype="uint8", crs=crs, transform=from_origin(x0, y1, 30, 30), nodata=0) as d:
        d.write(arr, 1)


def test_end_to_end(tmp_path):
    # Synthetic C-CAP in UTM 17N near the lower Suwannee (exercises reprojection)
    n = 500
    c96 = np.full((n, n), 8, "uint8")  # upland forest
    c96[100:400, 100:400] = 13  # swamp
    c16 = c96.copy()
    c16[100:400, 100:200] = 18  # western third became marsh by 2016
    x0, y1 = 305000.0, 3247000.0
    _write_ccap(tmp_path / "c96.tif", c96, "EPSG:26917", x0, y1)
    _write_ccap(tmp_path / "c16.tif", c16, "EPSG:26917", x0, y1)

    # One well in the converted part, one in persistent swamp
    from pyproj import Transformer

    tr = Transformer.from_crs("EPSG:26917", "EPSG:4326", always_xy=True)
    wells = []
    for name, (i, j) in {"down": (250, 150), "up": (250, 350)}.items():
        lon, lat = tr.transform(x0 + (j + 0.5) * 30, y1 - (i + 0.5) * 30)
        wells.append({"type": "Feature", "geometry": {"type": "Point", "coordinates": [lon, lat]},
                      "properties": {"well": name}})
    (tmp_path / "wells.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": wells}))
    pd.DataFrame({"well": ["down", "up"], "sal_median": [5.0, 0.2]}).to_csv(
        tmp_path / "wells_summary.csv", index=False)

    run = tmp_path / "run"
    subprocess.run([sys.executable, ROOT / "pipeline/01_build_tiles.py", "--ccap", tmp_path / "c96.tif",
                    "--wells", tmp_path / "wells.geojson", "--out", run], check=True)
    tiles = pd.read_csv(run / "tiles.csv")
    assert tiles.has_well.sum() >= 1
    # CFS area survives reprojection (300 x 300 px = 81 km2)
    assert abs(tiles.n_cfs.sum() * 900 / 1e6 - 81) < 2

    # Fake STAC + loader: EVI signal depends on the 2016 C-CAP class at each pixel
    dates = pd.date_range("1986-01-01", "2025-12-31", freq="16D")
    items = [SimpleNamespace(datetime=d.to_pydatetime(), properties={}) for d in dates]

    def fake_search(bbox, start, end):
        assert -84 < bbox[0] < -82 and 28 < bbox[1] < 30
        return items

    reader16 = GridReader([tmp_path / "c16.tif"])
    current = {}

    def fake_load(sub, gb):
        times = pd.DatetimeIndex([i.datetime for i in sub])
        t = landsat.decimal_years(times.values)
        cls = reader16.read(current["tile"])
        amp = np.where(cls == 18, 0.06, 0.15)[None]
        mean = np.where(cls == 18, 0.30, 0.40)[None]
        cube = mean + amp * np.cos(2 * np.pi * t[:, None, None] - 2.4) + RNG.normal(0, .02, (len(t), *cls.shape))
        cube[RNG.random(cube.shape) < 0.4] = np.nan
        return times, cube.astype("float32")

    with GridReader([tmp_path / "c96.tif"]) as c0, GridReader([tmp_path / "c16.tif"]) as c1:
        for r in tiles.itertuples():
            current["tile"] = Tile.from_id(r.tile_id)
            res = process_tile(current["tile"], run, c0, c1, all_pixels=bool(r.has_well),
                               search_fn=fake_search, load_fn=fake_load)
            assert res["status"] in ("ok", "no_cfs"), res
        again = process_tile(current["tile"], run, c0, c1, search_fn=fake_search, load_fn=fake_load)
        assert again["status"] == "exists"
    reader16.close()

    subprocess.run([sys.executable, ROOT / "pipeline/03_extract.py", "--run", run,
                    "--wells", tmp_path / "wells.geojson", "--wells-summary", tmp_path / "wells_summary.csv",
                    "--n-per-tile", "2000"], check=True)
    w = pd.read_csv(run / "wells_phenometrics.csv").set_index("well")
    for e in ("1986_1995", "2016_2025"):
        assert w.loc["down", f"amp_{e}"] < w.loc["up", f"amp_{e}"]
        assert w.loc["down", f"p50_{e}"] < w.loc["up", f"p50_{e}"]
        assert abs(w.loc["up", f"amp_{e}"] - 0.15) < 0.02
    assert w.loc["down", "ccap_label"] == 2 and w.loc["up", "ccap_label"] == 0

    s = pd.read_parquet(run / "cfs_samples.parquet")
    g = s.groupby("ccap_label_name")["gs_ds_2006_2015"].median()
    assert g["to_marsh"] < g["persistent_pfo"]
    assert {"lon", "lat", "x", "y"} <= set(s.columns)


def test_sample_rasters_other_crs(tmp_path):
    import importlib.util

    spec = importlib.util.spec_from_file_location("ex", ROOT / "pipeline/03_extract.py")
    ex = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ex)
    # geographic DEM whose value = 100 * longitude offset from -84
    lon0, lat1, res = -84.0, 30.5, 0.001
    n = 1000
    vals = np.tile((np.arange(n) + 0.5) * res * 100, (n, 1)).astype("float32")
    with rasterio.open(tmp_path / "dem.tif", "w", driver="GTiff", width=n, height=n, count=1,
                       dtype="float32", crs="EPSG:4269", transform=from_origin(lon0, lat1, res, res),
                       nodata=-9999) as d:
        d.write(vals, 1)
    from pyproj import Transformer

    lons, lats = np.array([-83.9, -83.5, -83.2, -90.0]), np.array([30.2, 30.1, 29.8, 30.0])
    x, y = Transformer.from_crs("EPSG:4269", "EPSG:5070", always_xy=True).transform(lons, lats)
    groups = [Tile.containing(a, b).id for a, b in zip(x, y)]
    e = ex.sample_rasters([str(tmp_path / "dem.tif")], np.asarray(x), np.asarray(y), groups)
    assert np.allclose(e[:3], (lons[:3] - lon0) * 100, atol=0.11)
    assert np.isnan(e[3])  # outside the raster


def test_channel_distance_along_flowline():
    import geopandas as gpd
    from shapely.geometry import LineString, Point

    from swirs import nhd

    # flowline digitised upstream -> downstream (west -> east), 10 km long,
    # whose downstream end is 3 km (PathLength) above a terminus 0.5 km from coast
    fl = gpd.GeoDataFrame({"nhdplusid": [1], "pathlength": [3.0], "terminalpa": [7], "river_id": [7],
                           "river_name": ["Test River"], "streamorde": [5], "totdasqkm": [100.0],
                           "outlet_coast_km": [0.5]},
                          geometry=[LineString([(0, 0), (10_000, 0)])], crs="EPSG:5070")
    pts = gpd.GeoDataFrame(geometry=[Point(2_000, 300), Point(9_000, -100), Point(5_000, 9_000)],
                           crs="EPSG:5070")
    cd = nhd.channel_distance(pts, fl, max_snap_m=3000)
    assert np.allclose(cd.channel_km.values[:2], [3 + 8 + 0.5, 3 + 1 + 0.5])
    assert np.allclose(cd.snap_m.values[:2], [300, 100])
    assert np.isnan(cd.channel_km.values[2])  # too far from any flowline
    assert cd.river_name.iloc[0] == "Test River"


def test_merge_distributaries_rules(tmp_path):
    """Passes join their river; diversion-fed basins and canal-linked creeks stay separate."""
    import pyogrio

    from swirs import nhd

    # terminal systems: (id, outlet DA, local catchment km2)
    sys_ = {1: ("Main River", 1e6, 1000.0), 2: ("Main Pass", 1e6, 10.0),
            3: ("Basin Bayou", 1e6, 800.0), 4: ("Shared Pass", 1e6, 5.0), 5: ("Small Creek", 60.0, 50.0),
            6: ("Sub Pass", 1e6, 8.0), 7: ("Tiny Pass", 1e6, 6.0)}
    # one flowline per system (NHDPlusID = 100 + terminal id)
    vaa = pd.DataFrame({"NHDPlusID": [100.0 + t for t in sys_], "TerminalPa": [float(t) for t in sys_]})
    # links: main -> pass, main -> basin (diversion), main & basin -> shared pass, main -> creek
    # sub pass is fed only through the main pass (local 8 > 0.25 * 10, but << river)
    # and a sub pass fed only via a smaller pass (visited after it): main -> pass -> tiny -> sub
    flow = pd.DataFrame({"FromNHDPID": [101.0, 101.0, 101.0, 103.0, 101.0, 102.0, 107.0],
                         "ToNHDPID": [102.0, 103.0, 104.0, 104.0, 105.0, 107.0, 106.0]})
    gpkg = tmp_path / "t.gpkg"
    pyogrio.write_dataframe(vaa, gpkg, layer="NHDPlusFlowlineVAA")
    pyogrio.write_dataframe(flow, gpkg, layer="NHDPlusFlow", append=True)
    riv = pd.DataFrame({"terminalpa": [float(t) for t in sys_],
                        "outlet_da_km2": [v[1] for v in sys_.values()],
                        "local_area_km2": [v[2] for v in sys_.values()],
                        "name": [v[0] for v in sys_.values()],
                        "main_len_km": [100.0, 5.0, 60.0, 2.0, 10.0, 3.0, 1.0]})
    g = nhd.merge_distributaries(str(gpkg), riv).set_index("terminalpa")
    rid = g.river_id
    assert rid[2.0] == rid[1.0] == 1.0          # pass joins the river
    assert rid[4.0] == 1.0                      # shared pass goes to the larger donor only
    assert rid[6.0] == rid[7.0] == 1.0          # passes fed through smaller passes join the river
    assert rid[3.0] == 3.0                      # diversion-fed basin stays its own system
    assert rid[5.0] == 5.0                      # canal-linked creek (small DA) stays separate
    assert g.river_name[2.0] == "Main River" and g.river_name[3.0] == "Basin Bayou"
    assert g.river_local_km2[1.0] == 1029.0


def test_water_flag():
    g = np.array([0.05, 0.05, 0.08, np.nan], "float32")
    sw = np.array([0.20, 0.02, 0.10, 0.1], "float32")
    qa = np.array([0, 0, landsat.QA_WATER, 0], "uint16")
    assert landsat.water_flag(g, sw, qa).tolist() == [False, True, True, False]


def test_water_mask_removes_flooded_scenes(tmp_path):
    # one swamp tile; a third of scenes are flooded (EVI 0.1, flagged), the rest EVI 0.45
    from swirs.grid import TILE_PX
    t0 = Tile(80, 60)
    x0, _, _, y1 = t0.bounds
    c = np.full((TILE_PX, TILE_PX), 13, "uint8")
    _write_ccap(tmp_path / "c.tif", c, "EPSG:5070", x0, y1)
    dates = pd.date_range("2016-01-01", "2025-12-31", freq="16D")
    items = [SimpleNamespace(datetime=d.to_pydatetime(), properties={}) for d in dates]
    flood = (np.arange(len(dates)) % 3) == 0

    def load(sub, gb):
        times = pd.DatetimeIndex([i.datetime for i in sub])
        k = np.isin(dates, times)
        cube = np.where(flood[k][:, None, None], 0.10, 0.45) + np.zeros((k.sum(), TILE_PX, TILE_PX))
        w = np.broadcast_to(flood[k][:, None, None], cube.shape).copy()
        return times, cube.astype("float32"), w

    out = {}
    for water in (False, True):
        run = tmp_path / f"run{int(water)}"
        with GridReader([tmp_path / "c.tif"]) as c0:
            r = process_tile(t0, run, c0, epochs=[(2016, 2025)], search_fn=lambda *a: items,
                             load_fn=load, water=water)
        assert r["status"] == "ok", r
        import rasterio
        with rasterio.open(run / "tiles" / t0.id / f"{t0.id}_2016_2025.tif") as src:
            out[water] = {d: src.read(i + 1)[128, 128] for i, d in enumerate(src.descriptions)}
    assert abs(out[True]["p50"] - 0.45) < 1e-6 and abs(out[True]["p10"] - 0.45) < 1e-6
    assert out[False]["p10"] < 0.2 and out[False]["mean"] < out[True]["mean"] - 0.05
    assert abs(out[True]["flood_frac"] - flood.mean()) < 0.01
    assert "flood_frac" not in out[False]
