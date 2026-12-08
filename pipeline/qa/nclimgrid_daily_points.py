"""Daily precipitation at point locations from NOAA nClimGrid-daily monthly grids (5 km, CONUS).

    python3 pipeline/qa/nclimgrid_daily_points.py --points runs/v1/drivers/well_attributes.csv \
        --start 2014-10 --end 2018-12 --out runs/v1/drivers/daily_precip.csv
Each monthly netCDF (~60 MB) is downloaded to a temp dir, sampled at the nearest cell, and deleted.
"""
import argparse, os, tempfile, urllib.request
import numpy as np, pandas as pd, netCDF4

URL = "https://noaa-nclimgrid-daily-pds.s3.amazonaws.com/access/grids/{y}/ncdd-{y}{m:02d}-grd-scaled.nc"
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("--points", required=True, help="csv with well, lon, lat")
ap.add_argument("--start", default="2014-10"); ap.add_argument("--end", default="2018-12")
ap.add_argument("--out", required=True)
a = ap.parse_args()
pts = pd.read_csv(a.points)[["well", "lon", "lat"]].drop_duplicates("well")
rows, idx = [], None
tmp = tempfile.mkdtemp()
for per in pd.period_range(a.start, a.end, freq="M"):
    f = os.path.join(tmp, "m.nc")
    urllib.request.urlretrieve(URL.format(y=per.year, m=per.month), f)
    with netCDF4.Dataset(f) as nc:
        if idx is None:
            lat, lon = nc["lat"][:], nc["lon"][:]
            valid = ~np.ma.getmaskarray(nc["prcp"][0])  # land cells; coastal points snap to the nearest one
            vi, vj = np.nonzero(valid)
            idx = []
            for lo, la in zip(pts.lon, pts.lat):
                k = np.argmin((lat[vi] - la) ** 2 + ((lon[vj] - lo) * np.cos(np.radians(la))) ** 2)
                idx.append((int(vi[k]), int(vj[k])))
        t = netCDF4.num2date(nc["time"][:], nc["time"].units)
        pr = nc["prcp"]
        for (i, j), w in zip(idx, pts.well):
            v = np.ma.filled(pr[:, i, j].astype(float), np.nan)
            rows += [(w, str(tt)[:10], x) for tt, x in zip(t, v)]
    os.remove(f)
    print(per, flush=True)
pd.DataFrame(rows, columns=["well", "date", "prcp_mm"]).to_csv(a.out, index=False)
print("->", a.out)
