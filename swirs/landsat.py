"""Landsat Collection 2 Level-2 EVI time series from a public STAC catalog.

Default source: Microsoft Planetary Computer (free, no account; URLs are
signed automatically). Data are streamed as Cloud-Optimized GeoTIFF windows,
so only the pixels of the requested tile are downloaded.
"""
import numpy as np
import pandas as pd

STAC_URL = "https://planetarycomputer.microsoft.com/api/stac/v1"
COLLECTION = "landsat-c2-l2"
TM_ETM = ("landsat-5", "landsat-7")
OLI = ("landsat-8", "landsat-9")
BANDS = ["blue", "red", "nir08", "qa_pixel"]

# QA_PIXEL bits: 0 fill, 1 dilated cloud, 3 cloud, 4 cloud shadow, 5 snow
QA_BAD = 0b111011
# Roy et al. (2016) OLI -> ETM+ (slope, intercept), surface reflectance
ROY = {"blue": (0.8474, 0.0003), "red": (0.9047, 0.0061), "nir08": (0.8462, 0.0412)}
T0 = np.datetime64("2000-01-01")


def decimal_years(times) -> np.ndarray:
    """Decimal years since 2000-01-01."""
    return (np.asarray(times, "datetime64[s]") - T0).astype("timedelta64[s]").astype(float) / (
        365.25 * 86400)


def search(bbox_lonlat, start, end, max_cloud=80, url=STAC_URL):
    import planetary_computer
    import pystac_client

    client = pystac_client.Client.open(url, modifier=planetary_computer.sign_inplace)
    s = client.search(
        collections=[COLLECTION], bbox=bbox_lonlat, datetime=f"{start}/{end}",
        query={"eo:cloud_cover": {"lt": max_cloud}, "platform": {"in": list(TM_ETM + OLI)}},
    )
    return list(s.items())


def reflectance(dn):
    """C2 L2 integer surface reflectance -> float reflectance (0 = fill -> NaN)."""
    x = dn.astype("float32")
    return np.where(dn == 0, np.nan, x * 2.75e-5 - 0.2).astype("float32")


def harmonise_oli(refl, band):
    """Roy et al. (2016) OLI -> ETM+ adjustment."""
    slope, icpt = ROY[band]
    return refl * slope + icpt


def evi(blue, red, nir, qa):
    """EVI (Huete et al. 2002) from reflectance; flagged or out-of-range -> NaN."""
    with np.errstate(divide="ignore", invalid="ignore"):
        e = 2.5 * (nir - red) / (nir + 6 * red - 7.5 * blue + 1)
    e[((qa & QA_BAD) != 0) | ~(e >= -0.2) | ~(e <= 1)] = np.nan
    return e.astype("float32")


def _load_group(items, geobox, oli: bool, workers: int):
    import odc.stac

    if not items:
        return None
    ds = odc.stac.load(items, bands=BANDS, geobox=geobox, groupby="solar_day",
                       resampling="nearest", pool=workers, fail_on_error=False)
    refl = {k: reflectance(ds[k].values) for k in BANDS[:3]}
    if oli:  # harmonise to ETM+ before computing EVI
        refl = {k: harmonise_oli(v, k) for k, v in refl.items()}
    return pd.DatetimeIndex(ds.time.values), evi(refl["blue"], refl["red"], refl["nir08"],
                                                 ds["qa_pixel"].values)


def load_evi(items, geobox, workers: int = 8):
    """EVI cube for a geobox: returns (times DatetimeIndex, evi (T, ny, nx) float32).

    TM/ETM+ and OLI are loaded separately (so same-day Landsat 7 + 8 scenes are
    not fused before harmonisation) and then interleaved by date.
    """
    parts = []
    for plats, oli in ((TM_ETM, False), (OLI, True)):
        sub = [i for i in items if i.properties.get("platform") in plats]
        r = _load_group(sub, geobox, oli, workers)
        if r is not None:
            parts.append(r)
    if not parts:
        return pd.DatetimeIndex([]), np.empty((0, *geobox.shape), "float32")
    times = np.concatenate([p[0].values for p in parts])
    evi = np.concatenate([p[1] for p in parts], axis=0)
    order = np.argsort(times, kind="stable")
    return pd.DatetimeIndex(times[order]), evi[order]
