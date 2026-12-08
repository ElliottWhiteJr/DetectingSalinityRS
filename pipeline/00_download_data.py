"""Step 0: download the public inputs into data/ (resumable; re-runs skip finished files).

  C-CAP land cover (NOAA OCM)   CONUS 30 m rasters for the requested years
                                (default 1996 baseline, 2021 end point), from
                                NOAA's C-CAP bulk-download container on Azure
  WBD HUC8 (USGS)               HU2 GeoPackages for the Gulf/Atlantic regions,
                                reduced to one HUC8 layer: data/wbd_hu8.gpkg
  Coastline (Census TIGER)      Atlantic + Gulf shoreline: data/coastline_gulf_atlantic.gpkg
  Sea-level trends (NOAA CO-OPS) station SLR trends: data/noaa_slr_trends.csv

Not downloaded (streamed on demand by later steps):
  Landsat C2 L2    Microsoft Planetary Computer STAC (step 02)
  3DEP 1/3" DEM    USGS seamless VRT on S3; pass `--dem 3dep` to step 03

Example:
  python3 pipeline/00_download_data.py --out data
  python3 pipeline/00_download_data.py --out data --only ccap --ccap-years 1996 2010 2016 2021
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
# 01 New England, 02 Mid-Atlantic, 03 South Atlantic-Gulf, 08 Lower Mississippi, 12 Texas-Gulf
WBD_REGIONS = ["01", "02", "03", "08", "12"]
TIGER_URL = "https://www2.census.gov/geo/tiger/TIGER{y}/COASTLINE/tl_{y}_us_coastline.zip"
SLR_URL = "https://api.tidesandcurrents.noaa.gov/dpapi/prod/webapi/product/sealvltrends.json"
UA = {"User-Agent": "DetectingSalinityRS-data-downloader"}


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


def get_wbd(out: Path, regions, keep_zips=False):
    import geopandas as gpd
    import pandas as pd

    print("WBD HUC8")
    dest = out / "wbd_hu8.gpkg"
    parts = []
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

    print("Coastline (TIGER)")
    z = fetch(TIGER_URL.format(y=year), out / "raw" / f"tl_{year}_us_coastline.zip")
    g = gpd.read_file(f"zip://{z}")
    g = g[g["NAME"].isin(["Atlantic", "Gulf"])]
    dest = out / "coastline_gulf_atlantic.gpkg"
    g.to_file(dest, driver="GPKG")
    print(f"  ok {dest} ({len(g)} segments)")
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


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="data")
    ap.add_argument("--only", nargs="+", choices=["ccap", "wbd", "coastline", "slr"],
                    help="subset of datasets (default: all)")
    ap.add_argument("--ccap-years", nargs="+", type=int, default=[1996, 2021])
    ap.add_argument("--wbd-regions", nargs="+", default=WBD_REGIONS)
    ap.add_argument("--keep-zips", action="store_true")
    a = ap.parse_args()
    out = Path(a.out)
    want = set(a.only or ["ccap", "wbd", "coastline", "slr"])
    failed = []
    for name, fn in [("ccap", lambda: get_ccap(out, a.ccap_years)),
                     ("wbd", lambda: get_wbd(out, a.wbd_regions, a.keep_zips)),
                     ("coastline", lambda: get_coastline(out, keep_zips=a.keep_zips)),
                     ("slr", lambda: get_slr(out))]:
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
