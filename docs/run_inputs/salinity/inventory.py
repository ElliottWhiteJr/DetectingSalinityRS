"""Inventory of salinity stations by source and coast, and a map of the Pacific coastal frame.

Pools the WQP station summaries cached by pipeline/01g_salinity_evidence.py (wqp_<huc8>.csv)
with the 01h source files (data/salinity/sources/*.csv), keeps surface channel/estuary water
with >= 10 results (or days), and assigns each station to a coastal HUC8 of the frame
(data/coastal_watersheds.gpkg). Writes
  docs/tables/salinity/inventory_by_source.csv   stations and results by coast x source
  docs/tables/salinity/inventory_hu4.csv         stations by HU4 x source
  docs/figures/salinity_stations_pacific.png     Pacific HU4s with stations by source and p90
"""
import importlib.util
import sys
from pathlib import Path

import geopandas as gpd
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))
spec = importlib.util.spec_from_file_location("g", ROOT / "pipeline/01g_salinity_evidence.py")
g01 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(g01)
MIN_N = 10
SURF = r"(River|Stream|Estuary|Canal|Other-Surface Water|Ocean)"


def wqp_stations(hucs):
    out = ROOT / "data/salinity"
    rs, ss = [], []
    for h in hucs:
        rp, sp = out / f"wqp_{h}.csv", out / f"wqp_sites_{h}.csv"
        if rp.exists() and rp.stat().st_size and sp.exists() and sp.stat().st_size:
            rs.append(pd.read_csv(rp, low_memory=False))
            ss.append(pd.read_csv(sp, low_memory=False))
    res = pd.concat(rs, ignore_index=True)
    sit = pd.concat(ss, ignore_index=True).drop_duplicates("MonitoringLocationIdentifier")
    res["sal"] = g01.to_salinity(res)
    res["year"] = pd.to_datetime(res["ActivityStartDate"], errors="coerce").dt.year
    res = res.dropna(subset=["sal"])
    st = res.groupby("MonitoringLocationIdentifier").agg(
        n=("sal", "size"), first_year=("year", "min"), last_year=("year", "max"),
        sal_median=("sal", "median"), sal_p90=("sal", lambda x: x.quantile(0.9)), sal_max=("sal", "max"),
        org=("OrganizationIdentifier", "first"))
    keep = ["MonitoringLocationIdentifier", "MonitoringLocationName", "MonitoringLocationTypeName",
            "LatitudeMeasure", "LongitudeMeasure"]
    st = st.join(sit[keep].set_index("MonitoringLocationIdentifier"), how="left").reset_index()
    st["ProviderName"], st["source"], st["kind"] = "WQP", "WQP (USGS + EPA WQX)", "discrete"
    return st


SOURCE_LABEL = {"crms": "CRMS (Louisiana CPRA)", "coops": "NOAA CO-OPS", "nwis": "USGS continuous (NWIS daily)",
                "twdb": "TWDB datasondes (Texas)", "cdec": "CDEC (California DWR)",
                "ceden": "CEDEN (California Water Boards)", "erddap": "IOOS ERDDAP (CeNCOOS/SCCOOS/NANOOS)"}


def main():
    fr = gpd.read_file(ROOT / "data/coastal_watersheds.gpkg", layer="hu8")
    fr["huc8"] = fr.huc8.astype(str).str.zfill(8)
    hu4 = gpd.read_file(ROOT / "data/coastal_watersheds.gpkg", layer="hu4")
    st = [wqp_stations(fr.huc8)]
    for f in sorted((ROOT / "data/salinity/sources").glob("*.csv")):
        if "porewater" in f.name:
            continue
        x = pd.read_csv(f)
        x["source"] = SOURCE_LABEL.get(f.stem, f.stem)
        st.append(x)
    st = pd.concat(st, ignore_index=True)
    st = st[st.MonitoringLocationTypeName.fillna("").str.match(SURF, case=False)
            & ~st.MonitoringLocationTypeName.fillna("").str.contains("BEACH", case=False)]
    st = st[st.n >= MIN_N].dropna(subset=["LatitudeMeasure", "LongitudeMeasure"])
    g = gpd.GeoDataFrame(st, geometry=gpd.points_from_xy(st.LongitudeMeasure, st.LatitudeMeasure),
                         crs="EPSG:4269").to_crs(fr.crs)
    g = gpd.sjoin(g, fr[["huc8", "hu4", "coast", "geometry"]], how="inner", predicate="within")
    g = g[~g.index.duplicated()]
    t = g.groupby(["coast", "source"]).agg(stations=("n", "size"), results_or_days=("n", "sum"),
                                         salty_p90_ge_2ppt=("sal_p90", lambda v: int((v >= 2).sum())),
                                         median_last_year=("last_year", "median")).reset_index()
    od = ROOT / "docs/tables/salinity"
    t.to_csv(od / "inventory_by_source.csv", index=False)
    h4 = g.pivot_table(index="hu4", columns="source", values="n", aggfunc="size", fill_value=0)
    h4.to_csv(od / "inventory_hu4.csv")
    print(t.to_string(index=False))

    # ---- Pacific map
    p4 = hu4[hu4.coast == "Pacific"].to_crs(fr.crs)
    pg = g[g.coast == "Pacific"].sort_values("sal_p90")
    srcs = [s for s in ["WQP (USGS + EPA WQX)", "CEDEN (California Water Boards)", "CDEC (California DWR)",
                        "IOOS ERDDAP (CeNCOOS/SCCOOS/NANOOS)", "USGS continuous (NWIS daily)", "NOAA CO-OPS"]
            if s in set(pg.source)]
    marker = dict(zip(srcs, ["o", "^", "s", "D", "P", "X"]))
    classes = [(-1, 0.5, "#bdbdbd", "< 0.5 (fresh)"), (0.5, 2, "#84b9f3", "0.5–2"),
               (2, 5, "#338ced", "2–5"), (5, 15, "#1b64be", "5–15"), (15, 99, "#0e3d7e", "≥ 15")]
    fig, ax = plt.subplots(figsize=(8.5, 12))
    p4.plot(ax=ax, color="#f4f4f4", edgecolor="#9a9a9a", linewidth=0.6)
    for _, r in p4.iterrows():
        c = r.geometry.representative_point()
        ax.annotate(r.hu4, (c.x, c.y), fontsize=8, color="#555555", ha="center")
    for s in srcs:
        for lo, hi, col, _ in classes:
            m = (pg.source == s) & (pg.sal_p90 >= lo) & (pg.sal_p90 < hi)
            ax.scatter(pg.geometry.x[m], pg.geometry.y[m], s=16, marker=marker[s], c=col,
                       edgecolors="white", linewidths=0.4, zorder=3)
    ax.set_axis_off()
    h1 = [Line2D([], [], marker="o", ls="", ms=7, mfc=c, mec="white", label=l) for *_, c, l in classes]
    h2 = [Line2D([], [], marker=marker[s], ls="", ms=7, mfc="#6b6b6b", mec="white",
                 label=f"{s} ({int((pg.source == s).sum())})") for s in srcs]
    l1 = ax.legend(handles=h1, title="Station p90 salinity (ppt)", loc="center left", bbox_to_anchor=(0.62, 0.40), fontsize=8,
                   title_fontsize=8.5, frameon=False)
    ax.add_artist(l1)
    ax.legend(handles=h2, title="Source (stations with ≥ 10 results)", loc="center left", bbox_to_anchor=(0.55, 0.62), fontsize=8,
              title_fontsize=8.5, frameon=False)
    ax.set_title(f"Pacific coastal frame: {len(pg):,} surface salinity stations in {pg.hu4.nunique()} of "
                 f"{len(p4)} HU4s", fontsize=11, loc="left")
    fig.tight_layout()
    fo = ROOT / "docs/figures/salinity_stations_pacific.png"
    fig.savefig(fo, dpi=150)
    print("->", od, fo)


if __name__ == "__main__":
    main()
