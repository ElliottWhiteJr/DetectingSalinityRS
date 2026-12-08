"""
QC and summarise the Gulf of Mexico groundwater-well records (2015-2018) so
they can be joined to the Landsat phenometrics (gee/01_phenometrics.py) as
salinity "ground truth" for the basin-scale model.

Inputs : 15-min salinity (ppt) and water level (cm) CSVs, the wells KMZ.
Outputs (in ./out/):
  wells_daily.csv      daily mean salinity / water level per well (QC'd)
  wells_summary.csv    one row per well: exposure metrics + coordinates
  wells.geojson        same, as points (upload to GEE as a table asset)

Usage:
  python3 wells/00_well_qc_summary.py SALINITY.csv WATERLEVEL.csv WELLS.kmz
"""
import json
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import pandas as pd

SAL_CEILING = 17.6  # logger/conversion ceiling: values pinned at 17.64 ppt
SAL_ZERO = 0.005  # readings of ~0 ppt = sensor out of water / failure
DRY_TOL_CM = 2.0  # water level within this of a repeated record minimum = dry well
STORM_PAD = pd.Timedelta(days=14)
# Storm surges visible in the records; excluded from "chronic" metrics.
STORMS = {
    "Hermine": "2016-09-02",  # FL Big Bend / Suwannee
    "Harvey": "2017-08-30",  # TX Neches
    "Irma": "2017-09-11",  # FL
    "Michael": "2018-10-10",  # FL Big Bend
}

# KMZ placemark -> CSV column(s)
KMZ_TO_CSV = {
    "Palmetto Trail (PT)": ["PT Deep", "PT Shallow"],
    "Parking Lot (PL)": ["PL Deep", "PL Shallow"],
    "Ten Mile Bayou": ["Ten Mile"],
    "10 Mile Test": ["Ten Mile Test"],
    "Lake Bayou": ["Lake Bayou"],
    "Lake Bayou- Surface Water": ["Lake Bayou Surface"],
    "Lower Cypress Tract": ["Lower Cypress Tract"],
    "Baird's Bayou": ["Baird's Bayou"],
    "Spur": ["Spur Road"],
    "Econ- HP": ["Econ HP"],
    "Econ-Spur": ["Econ Spur"],
    # identical names for the rest (Waylani, Mandalay, Boat Ramp, HL*, MS*, T*W*)
}


def read_series(path):
    d = pd.read_csv(path, na_values=["#N/A"])
    d["Date"] = pd.to_datetime(d["Date"], format="%m/%d/%Y %H:%M")
    return d.set_index("Date").astype(float)


def read_kmz(path):
    ns = {"k": "http://www.opengis.net/kml/2.2"}
    with zipfile.ZipFile(path) as z:
        root = ET.fromstring(z.read("doc.kml"))
    rows = []

    def walk(el, folders):
        for c in el:
            tag = c.tag.split("}")[1]
            if tag == "Folder":
                walk(c, folders + [c.find("k:name", ns).text])
            elif tag == "Placemark":
                lon, lat, _ = c.find(".//k:coordinates", ns).text.strip().split(",")
                rows.append(
                    {"placemark": c.find("k:name", ns).text, "region": "/".join(folders[1:]),
                     "lon": float(lon), "lat": float(lat)}
                )

    walk(root.find("k:Document", ns), [])
    return pd.DataFrame(rows)


def dry_mask(wl):
    """True where the logger is sitting at a repeated floor (well dry)."""
    s = wl.dropna()
    if s.empty:
        return pd.Series(False, index=wl.index)
    floor = s.min()
    at_floor = (wl - floor).abs() <= DRY_TOL_CM
    return at_floor if at_floor.mean() > 0.01 else pd.Series(False, index=wl.index)


def storm_mask(idx):
    m = pd.Series(False, index=idx)
    for d in STORMS.values():
        t = pd.Timestamp(d)
        m |= (idx >= t - STORM_PAD) & (idx <= t + STORM_PAD)
    return m


def main(sal_csv, wl_csv, kmz):
    out = Path(__file__).resolve().parent / "out"
    out.mkdir(exist_ok=True)
    sal, wl = read_series(sal_csv), read_series(wl_csv).reindex_like(read_series(sal_csv))
    storm = storm_mask(sal.index)

    qc_log, summ, daily = [], [], {}
    for w in sal.columns:
        s, h = sal[w].copy(), wl[w].copy() if w in wl else pd.Series(index=sal.index, dtype=float)
        n0 = s.notna().sum()
        ceil, zero, dry = s >= SAL_CEILING, s <= SAL_ZERO, dry_mask(h)
        s[ceil | zero | dry] = float("nan")
        h[dry] = float("nan")
        qc_log.append({"well": w, "n_raw": n0, "ceiling": int(ceil.sum()), "zero": int(zero.sum()),
                       "dry": int((dry & sal[w].notna()).sum()), "n_kept": int(s.notna().sum())})

        sd, hd = s.resample("D").mean(), h.resample("D").mean()
        daily[f"{w}|sal_ppt"], daily[f"{w}|wl_cm"] = sd, hd
        sc = s[~storm]  # chronic (storm-excluded)
        summ.append({
            "well": w,
            "start": s.first_valid_index(), "end": s.last_valid_index(),
            "days": int(sd.notna().sum()),
            "sal_median": sc.median(), "sal_p90": sc.quantile(0.9), "sal_max_all": s.max(),
            # ~2 ppt: commonly cited onset of chronic stress for Taxodium/Nyssa
            "frac_gt2ppt": (sc.dropna() > 2).mean() if sc.notna().any() else float("nan"),
            "frac_gt5ppt": (sc.dropna() > 5).mean() if sc.notna().any() else float("nan"),
            "sal_gs_median": sc[sc.index.month.isin([4, 5, 6])].median(),
            "sal_ds_median": sc[sc.index.month.isin([12, 1, 2])].median(),
            "wl_median_cm": h[~storm].median(),
            "frac_wl_gt0": (h[~storm].dropna() > 0).mean(),  # proxy hydroperiod (WL rel. ground)
            "wl_storm_max_cm": h[storm].max(),
        })

    summ = pd.DataFrame(summ)
    pts = read_kmz(kmz)
    pts["well"] = pts["placemark"].map(lambda p: KMZ_TO_CSV.get(p, [p]))
    pts = pts.explode("well")
    summ = summ.merge(pts, on="well", how="left")
    missing = summ[summ.lon.isna()].well.tolist()
    no_data = sorted(set(pts.well) - set(summ.well))

    pd.DataFrame(daily).to_csv(out / "wells_daily.csv", float_format="%.3f")
    summ.to_csv(out / "wells_summary.csv", index=False, float_format="%.4f")
    feats = [{"type": "Feature", "geometry": {"type": "Point", "coordinates": [r.lon, r.lat]},
              "properties": {k: (None if pd.isna(v) else (str(v) if isinstance(v, pd.Timestamp) else v))
                             for k, v in r.drop(["lon", "lat"]).items()}}
             for r in summ.dropna(subset=["lon"]).itertuples(index=False) for r in [pd.Series(r._asdict())]]
    (out / "wells.geojson").write_text(json.dumps({"type": "FeatureCollection", "features": feats}, indent=1))

    pd.set_option("display.width", 200)
    print(pd.DataFrame(qc_log).to_string(index=False))
    print()
    print(summ[["well", "region", "days", "sal_median", "sal_p90", "frac_gt2ppt", "wl_median_cm",
                "frac_wl_gt0"]].round(2).to_string(index=False))
    print(f"\nCSV wells without coordinates: {missing or 'none'}")
    print(f"KMZ placemarks without data: {no_data or 'none'}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
