"""Landsat Collection 2 Level-2 EVI time series from a public STAC catalog.

Default source: Microsoft Planetary Computer (free, no account; URLs are
signed automatically). Data are streamed as Cloud-Optimized GeoTIFF windows,
so only the pixels of the requested tile are downloaded.
"""
import re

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


class _ReadFailures:
    """Counts the read failures odc/rasterio log (and skip) with fail_on_error=False."""

    def __init__(self):
        import logging

        self.n = self.n403 = 0
        self.failed = []  # "item/asset: reason" (query string removed)
        outer = self

        class H(logging.Handler):
            def emit(self, rec):
                msg = rec.getMessage()
                if "read failure" in msg.lower() or "failed to read" in msg.lower():
                    outer.n += 1
                    outer.n403 += "403" in msg
                    m = re.search(r"/([^/?]+/[^/?]+\.TIF)[^ ]*.*reason: '([^']*)'", msg, re.I)
                    outer.failed.append(f"{m.group(1)}: {m.group(2)}" if m else msg[:200])

        self.h = H(level=logging.WARNING)

    def __enter__(self):
        import logging
        logging.getLogger().addHandler(self.h)
        return self

    def __exit__(self, *exc):
        import logging
        logging.getLogger().removeHandler(self.h)


# Planetary Computer SAS tokens live ~45 min (per process, cached) and the client only
# renews them when < 60 s remain, so a long tile kept reading with an expired token and
# odc silently skipped the 403s. Every chunk is now re-signed with >= MIN_TTL_S left.
# Note: attaching a handler to the root logger disables Python's last-resort stderr
# output, so failed reads are recorded in the tile log ("failed_reads") instead.
MIN_TTL_S = 20 * 60
CHUNK_ITEMS = 40


def fresh_sign(items, min_ttl_s=MIN_TTL_S):
    """Re-sign STAC items with a SAS token valid for at least min_ttl_s seconds."""
    import planetary_computer
    from planetary_computer import sas

    for k, tok in list(sas.TOKEN_CACHE.items()):
        if tok.ttl() < min_ttl_s:
            del sas.TOKEN_CACHE[k]
    out = []
    for it in items:
        it = it.clone()
        for a in it.assets.values():
            a.href = a.href.split("?", 1)[0]
        out.append(planetary_computer.sign(it))
    return out


def date_chunks(items, size=CHUNK_ITEMS):
    """Split items into chunks of ~size without splitting a solar day across chunks."""
    items = sorted(items, key=lambda i: str(i.properties.get("datetime") or i.datetime))
    chunks, cur, last_day = [], [], None
    for it in items:
        day = str(it.properties.get("datetime") or it.datetime)[:10]
        if len(cur) >= size and day != last_day:
            chunks.append(cur)
            cur = []
        cur.append(it)
        last_day = day
    if cur:
        chunks.append(cur)
    return chunks


def _load_chunk(items, geobox, workers, sign=True, retries=2, stats=None):
    import odc.stac

    for attempt in range(retries + 1):
        its = fresh_sign(items, MIN_TTL_S if attempt == 0 else 10 ** 9) if sign else items
        with _ReadFailures() as rf:
            ds = odc.stac.load(its, bands=BANDS, geobox=geobox, groupby="solar_day",
                               resampling="nearest", pool=workers, fail_on_error=False)
            vals = {k: ds[k].values for k in BANDS}  # reads happen here (lazy otherwise)
        if stats is not None:
            stats["read_failures"] = stats.get("read_failures", 0) + rf.n
            stats["read_403"] = stats.get("read_403", 0) + rf.n403
        if rf.n403 == 0 or not sign or attempt == retries:
            if stats is not None and rf.failed:  # reads still missing after the last attempt
                stats.setdefault("failed_reads", []).extend(sorted(set(rf.failed))[:50])
            break
        if stats is not None:
            stats["chunk_retries"] = stats.get("chunk_retries", 0) + 1
    return pd.DatetimeIndex(ds.time.values), vals


def _load_group(items, geobox, oli: bool, workers: int, sign=True, stats=None):
    if not items:
        return None
    times, vals = [], {k: [] for k in BANDS}
    for ch in date_chunks(items):
        t, v = _load_chunk(ch, geobox, workers, sign=sign, stats=stats)
        times.append(t.values)
        for k in BANDS:
            vals[k].append(v[k])
    times = np.concatenate(times)
    v = {k: np.concatenate(vals[k], axis=0) for k in BANDS}
    refl = {k: reflectance(v[k]) for k in BANDS[:3]}
    if oli:  # harmonise to ETM+ before computing EVI
        refl = {k: harmonise_oli(x, k) for k, x in refl.items()}
    return pd.DatetimeIndex(times), evi(refl["blue"], refl["red"], refl["nir08"], v["qa_pixel"])


def load_evi(items, geobox, workers: int = 8, sign=True, stats=None):
    """EVI cube for a geobox: returns (times DatetimeIndex, evi (T, ny, nx) float32).

    TM/ETM+ and OLI are loaded separately (so same-day Landsat 7 + 8 scenes are
    not fused before harmonisation) and then interleaved by date. Items are
    loaded in date chunks, each re-signed with a fresh SAS token; read failures
    are counted into `stats` (dict) when given.
    """
    parts = []
    for plats, oli in ((TM_ETM, False), (OLI, True)):
        sub = [i for i in items if i.properties.get("platform") in plats]
        r = _load_group(sub, geobox, oli, workers, sign=sign, stats=stats)
        if r is not None:
            parts.append(r)
    if not parts:
        return pd.DatetimeIndex([]), np.empty((0, *geobox.shape), "float32")
    times = np.concatenate([p[0].values for p in parts])
    evi = np.concatenate([p[1] for p in parts], axis=0)
    order = np.argsort(times, kind="stable")
    return pd.DatetimeIndex(times[order]), evi[order]
