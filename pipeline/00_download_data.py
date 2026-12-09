"""Step 0: download the public inputs into data/ (resumable; re-runs skip finished files).

  C-CAP land cover (NOAA OCM)   CONUS 30 m rasters for the requested years
                                (default 1996 baseline, 2021 end point), from
                                NOAA's C-CAP bulk-download container on Azure
  WBD HUC8 (USGS)               HU2 GeoPackages for the coastal regions, reduced to one
                                HUC8 layer: data/wbd_hu8.gpkg (--wbd-append adds regions
                                to an existing file instead of rebuilding it)
  Coastline (Census TIGER)      CONUS Atlantic + Gulf + Pacific shoreline with a `coast`
                                column: data/coastline_conus.gpkg; the Gulf/Atlantic subset
                                is also written as data/coastline_gulf_atlantic.gpkg (pilot)
  Sea-level trends (NOAA CO-OPS) station SLR trends: data/noaa_slr_trends.csv
  NHDPlus HR (USGS)             per HU4: network flowlines with PathLength /
                                river system (data/nhdplus/flowlines_<hu4>.gpkg),
                                all flowlines incl. ditches/canals for drainage
                                statistics (allflow_<hu4>.gpkg) and HUC12s
                                (wbdhu12_<hu4>.gpkg). HU4s from --nhd-hu4, or
                                from the tiles of step 01 with --tiles.

Not downloaded (streamed on demand by later steps):
  Landsat C2 L2    Microsoft Planetary Computer STAC (step 02)
  3DEP 1/3" DEM    USGS seamless VRT on S3; pass `--dem 3dep` to step 03

Example:
  python3 pipeline/00_download_data.py --out data
  python3 pipeline/00_download_data.py --out data --only ccap --ccap-years 1996 2010 2016 2021
  python3 pipeline/00_download_data.py --out data --only nhdplus --tiles runs/v1/tiles.csv
"""
import argparse
import json
import shutil
import sys
import time
import zipfile
from pathlib import Path

import requests

CCAP_URL = ("https://coastalimagery.blob.core.windows.net/ccap-landcover/CCAP_bulk_download/"
            "Regional_30meter_Land_Cover/")
CCAP_FILES = {  # file names as published (date stamps differ by year)
    1975: "conus_1975_ccap_landcover_20200311.tif",
    1985: "conus_1985_ccap_landcover_20200311.tif",
    1992: "conus_1992_ccap_landcover_20201019.tif",
    1996: "conus_1996_ccap_landcover_20200311.tif",
    2001: "conus_2001_ccap_landcover_20200311.tif",
    2006: "conus_2006_ccap_landcover_20200311.tif",
    2010: "conus_2010_ccap_landcover_20200311.tif",
    2016: "conus_2016_ccap_landcover_20200311.tif",
    2021: "conus_2021_ccap_landcover_20241217.tif",
}
WBD_URL = "https://prd-tnm.s3.amazonaws.com/StagedProducts/Hydrography/WBD/HU2/GPKG/WBD_{hu2}_HU2_GPKG.zip"
# 01 New England, 02 Mid-Atlantic, 03 South Atlantic-Gulf, 08 Lower Mississippi, 12 Texas-Gulf,
# 17 Pacific Northwest, 18 California
WBD_REGIONS = ["01", "02", "03", "08", "12", "17", "18"]
# CONUS clip for the TIGER "Pacific" coastline, which also holds Alaska, Hawaii and the territories
PACIFIC_CONUS_LONLAT = (-125.5, 32.0, -116.5, 49.2)
TIGER_URL = "https://www2.census.gov/geo/tiger/TIGER{y}/COASTLINE/tl_{y}_us_coastline.zip"
SLR_URL = "https://api.tidesandcurrents.noaa.gov/dpapi/prod/webapi/product/sealvltrends.json"
NHD_BUCKET = "https://prd-tnm.s3.amazonaws.com/"
NHD_PREFIX = "StagedProducts/Hydrography/NHDPlusHR/VPU/Current/GPKG/NHDPLUS_H_{hu4}_HU4_"
UA = {"User-Agent": "DetectingSalinityRS-data-downloader"}
NCLIMGRID_PRCP = "https://noaa-nclimgrid-monthly-pds.s3.amazonaws.com/nclimgrid_prcp.nc"
CLIMDIV_DIR = "https://www.ncei.noaa.gov/monitoring-content/data/us/climdiv/monthly/current/"
IBTRACS_NA = ("https://www.ncei.noaa.gov/data/international-best-track-archive-for-climate-"
              "stewardship-ibtracs/v04r01/access/csv/ibtracs.NA.list.v04r01.csv")


def fetch(url, dest: Path, retries=4, chunk=1 << 20):
    """Download with HTTP Range resume and size check. Returns dest."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    head = requests.head(url, headers=UA, allow_redirects=True, timeout=60)
    head.raise_for_status()
    size = int(head.headers.get("content-length", 0))
    if dest.exists() and size and dest.stat().st_size == size:
        print(f"  ok (exists) {dest.name}")
        return dest
    part = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(retries + 1):
        have = part.stat().st_size if part.exists() else 0
        hdr = dict(UA, **({"Range": f"bytes={have}-"} if have else {}))
        try:
            with requests.get(url, headers=hdr, stream=True, timeout=120) as r:
                if r.status_code == 416:  # already complete
                    break
                r.raise_for_status()
                mode = "ab" if have and r.status_code == 206 else "wb"
                done, t0 = (have if mode == "ab" else 0), time.time()
                with part.open(mode) as fh:
                    for b in r.iter_content(chunk):
                        fh.write(b)
                        done += len(b)
                        if size and time.time() - t0 > 5:
                            print(f"  {dest.name}: {done / 1e6:,.0f}/{size / 1e6:,.0f} MB", flush=True)
                            t0 = time.time()
            break
        except (requests.ConnectionError, requests.Timeout, requests.exceptions.ChunkedEncodingError) as e:
            if attempt == retries:
                raise
            wait = 2 ** (attempt + 1)
            print(f"  retry in {wait}s after {e!r}", flush=True)
            time.sleep(wait)
    if size and part.stat().st_size != size:
        raise IOError(f"{dest.name}: got {part.stat().st_size} of {size} bytes")
    part.replace(dest)
    print(f"  ok {dest.name} ({dest.stat().st_size / 1e6:,.0f} MB)")
    return dest


def get_ccap(out: Path, years):
    print("C-CAP land cover")
    for y in years:
        if y not in CCAP_FILES:
            sys.exit(f"no CONUS C-CAP for {y}; available: {sorted(CCAP_FILES)}")
        fetch(CCAP_URL + CCAP_FILES[y], out / "ccap" / CCAP_FILES[y])


def get_wbd(out: Path, regions, keep_zips=False, append=False):
    import geopandas as gpd
    import pandas as pd

    print("WBD HUC8")
    dest = out / "wbd_hu8.gpkg"
    parts = []
    if append and dest.exists():
        old = gpd.read_file(dest).to_crs("EPSG:4269")
        have = set(old.huc8.str[:2])
        regions = [r for r in regions if r not in have]
        print(f"  appending to {dest.name} (has HU2 {sorted(have)}); fetching {regions or 'nothing'}")
        if not regions:
            return
        parts.append(old)
    for hu2 in regions:
        z = fetch(WBD_URL.format(hu2=hu2), out / "raw" / f"WBD_{hu2}_HU2_GPKG.zip")
        with zipfile.ZipFile(z) as zf:
            gpkg = next(n for n in zf.namelist() if n.lower().endswith(".gpkg"))
        g = gpd.read_file(f"/vsizip/{z}/{gpkg}", layer="WBDHU8")
        g.columns = [c.lower() if c != "geometry" else c for c in g.columns]
        g = g[[c for c in ("huc8", "name", "states", "areasqkm") if c in g.columns] + ["geometry"]]
        parts.append(g.to_crs("EPSG:4269"))
        print(f"  HU2 {hu2}: {len(g)} HUC8s")
        if not keep_zips:
            z.unlink()
    hu8 = gpd.GeoDataFrame(pd.concat(parts, ignore_index=True), crs="EPSG:4269")
    hu8 = hu8.drop_duplicates("huc8")
    hu8.to_file(dest, layer="hu8", driver="GPKG")
    print(f"  ok {dest} ({len(hu8)} HUC8s)")


def get_coastline(out: Path, year=2023, keep_zips=False):
    import geopandas as gpd
    import pandas as pd
    from shapely.geometry import box

    print("Coastline (TIGER)")
    z = fetch(TIGER_URL.format(y=year), out / "raw" / f"tl_{year}_us_coastline.zip")
    g = gpd.read_file(f"zip://{z}")
    ga = g[g["NAME"].isin(["Atlantic", "Gulf"])]
    ga.to_file(out / "coastline_gulf_atlantic.gpkg", driver="GPKG")  # pilot input, unchanged
    pac = g[g["NAME"] == "Pacific"].to_crs("EPSG:4269")
    pac = gpd.clip(pac, box(*PACIFIC_CONUS_LONLAT)).explode(index_parts=False)
    pac = pac[pac.geom_type == "LineString"]
    c = gpd.GeoDataFrame(pd.concat([ga.to_crs("EPSG:4269"), pac], ignore_index=True), crs="EPSG:4269")
    c["coast"] = c["NAME"]
    dest = out / "coastline_conus.gpkg"
    c.to_file(dest, driver="GPKG")
    print(f"  ok {dest} ({len(c)} segments: " + ", ".join(f"{k} {v}" for k, v in c.coast.value_counts().items()) + ")")
    if not keep_zips:
        z.unlink()


def get_slr(out: Path):
    import pandas as pd

    print("NOAA CO-OPS sea-level trends")
    r = requests.get(SLR_URL, params={"affil": "US"}, headers=UA, timeout=120)
    r.raise_for_status()
    js = r.json()
    rows = next((v for v in js.values() if isinstance(v, list)), None) if isinstance(js, dict) else js
    if not rows:
        raise ValueError(f"unexpected response: {json.dumps(js)[:300]}")
    df = pd.json_normalize(rows)
    dest = out / "noaa_slr_trends.csv"
    df.to_csv(dest, index=False)
    print(f"  ok {dest} ({len(df)} stations)")


def hu4s_from_tiles(tiles_csv, wbd_hu8):
    import geopandas as gpd
    import pandas as pd

    t = pd.read_csv(tiles_csv)
    pts = gpd.GeoDataFrame(t, geometry=gpd.points_from_xy((t.xmin + t.xmax) / 2, (t.ymin + t.ymax) / 2),
                           crs="EPSG:5070")
    h = gpd.read_file(wbd_hu8).to_crs("EPSG:5070")[["huc8", "geometry"]]
    j = gpd.sjoin(pts, h, how="inner")
    return sorted(j["huc8"].str[:4].unique())


def get_nhdplus(out: Path, hu4s, keep_zips=False, force=False):
    import re

    import geopandas as gpd
    import pyogrio

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from swirs import nhd

    print(f"NHDPlus HR ({len(hu4s)} HU4s)")
    d = out / "nhdplus"
    d.mkdir(parents=True, exist_ok=True)
    # CONUS coastline (Pacific too) when present; the Gulf/Atlantic file otherwise
    coast_path = out / "coastline_conus.gpkg"
    if not coast_path.exists():
        coast_path = out / "coastline_gulf_atlantic.gpkg"
    coast = gpd.read_file(coast_path) if coast_path.exists() else None
    for hu4 in hu4s:
        f_net, f_all, f_h12 = (d / f"flowlines_{hu4}.gpkg", d / f"allflow_{hu4}.gpkg",
                               d / f"wbdhu12_{hu4}.gpkg")
        if f_net.exists() and f_all.exists() and f_h12.exists() and not force:
            print(f"  ok (exists) {hu4}")
            continue
        lst = requests.get(NHD_BUCKET, params={"list-type": "2", "prefix": NHD_PREFIX.format(hu4=hu4)},
                           headers=UA, timeout=60).text
        keys = [k for k in re.findall(r"<Key>([^<]*)</Key>", lst) if k.endswith("_GPKG.zip")]
        if not keys:
            print(f"  no NHDPlus HR GeoPackage for HU4 {hu4}")
            continue
        z = fetch(NHD_BUCKET + sorted(keys)[-1], out / "raw" / Path(sorted(keys)[-1]).name)
        with zipfile.ZipFile(z) as zf:
            gp = next(n for n in zf.namelist() if n.lower().endswith(".gpkg"))
        src = f"/vsizip/{z}/{gp}"
        nhd.build_flowlines(src, coast).to_file(f_net, driver="GPKG")
        allf = nhd.read_layer(src, layer="NHDFlowline", columns=["NHDPlusID", "FType", "FCode"])
        allf = allf.set_geometry(allf.geometry.force_2d()).to_crs("EPSG:5070")
        allf.columns = [c.lower() if c != "geometry" else c for c in allf.columns]
        allf.to_file(f_all, driver="GPKG")
        h12 = nhd.read_layer(src, layer="WBDHU12", columns=["HUC12", "Name", "AreaSqKm"])
        h12 = h12.to_crs("EPSG:5070")
        h12.columns = [c.lower() if c != "geometry" else c for c in h12.columns]
        h12.to_file(f_h12, driver="GPKG")
        print(f"  ok HU4 {hu4}: {len(allf):,} flowlines, {len(h12)} HUC12s")
        if not keep_zips:
            z.unlink()


def get_climate(out: Path):
    """nClimGrid monthly precipitation, climate-division PDSI/PHDI/ZNDX (+ polygons), IBTrACS NA."""
    import re

    env = out / "env"
    fetch(NCLIMGRID_PRCP, env / "nclimgrid_prcp.nc")
    listing = requests.get(CLIMDIV_DIR, headers=UA, timeout=60).text
    for el in ("pdsidv", "phdidv", "zndxdv", "pcpndv"):
        names = sorted(set(re.findall(rf"climdiv-{el}-v[0-9.]+-[0-9]{{8}}", listing)))
        if not names:
            raise IOError(f"no climdiv {el} file listed at {CLIMDIV_DIR}")
        dest = env / f"climdiv-{el}.txt"
        fetch(CLIMDIV_DIR + names[-1], dest)
        (env / f"climdiv-{el}.version").write_text(names[-1] + "\n")
    shp = fetch(CLIMDIV_DIR + "CONUS_CLIMATE_DIVISIONS.shp.zip", env / "CONUS_CLIMATE_DIVISIONS.shp.zip")
    print(f"  climate divisions -> {shp}")
    fetch(IBTRACS_NA, env / "ibtracs.NA.list.v04r01.csv")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="data")
    ap.add_argument("--only", nargs="+", choices=["ccap", "wbd", "coastline", "slr", "nhdplus", "climate"],
                    help="subset of datasets (default: all)")
    ap.add_argument("--ccap-years", nargs="+", type=int, default=[1996, 2021])
    ap.add_argument("--wbd-regions", nargs="+", default=WBD_REGIONS)
    ap.add_argument("--wbd-append", action="store_true",
                    help="add missing HU2 regions to an existing data/wbd_hu8.gpkg")
    ap.add_argument("--keep-zips", action="store_true")
    ap.add_argument("--nhd-hu4", nargs="+", help="HU4 codes for NHDPlus HR (e.g. 0311 0809)")
    ap.add_argument("--nhd-force", action="store_true",
                    help="rebuild NHDPlus products even if present (after a change to swirs/nhd.py)")
    ap.add_argument("--tiles", help="tiles.csv from step 01: NHDPlus HU4s are derived from it")
    a = ap.parse_args()
    out = Path(a.out)
    default = ["ccap", "wbd", "coastline", "slr", "climate"] + (["nhdplus"] if (a.tiles or a.nhd_hu4) else [])
    want = set(a.only or default)
    failed = []

    def nhd_hu4s():
        if a.nhd_hu4:
            return a.nhd_hu4
        if a.tiles:
            return hu4s_from_tiles(a.tiles, out / "wbd_hu8.gpkg")
        raise ValueError("NHDPlus needs --nhd-hu4 or --tiles (run step 01 first)")

    for name, fn in [("ccap", lambda: get_ccap(out, a.ccap_years)),
                     ("wbd", lambda: get_wbd(out, a.wbd_regions, a.keep_zips, a.wbd_append)),
                     ("coastline", lambda: get_coastline(out, keep_zips=a.keep_zips)),
                     ("slr", lambda: get_slr(out)),
                     ("climate", lambda: get_climate(out)),
                     ("nhdplus", lambda: get_nhdplus(out, nhd_hu4s(), a.keep_zips, a.nhd_force))]:
        if name in want:
            try:
                fn()
            except Exception as e:  # report and carry on with the other datasets
                print(f"  FAILED {name}: {e!r}")
                failed.append(name)
    raw = out / "raw"
    if raw.exists() and not any(raw.iterdir()):
        shutil.rmtree(raw)
    if failed:
        sys.exit(f"failed: {failed} (re-run to resume)")


if __name__ == "__main__":
    main()
