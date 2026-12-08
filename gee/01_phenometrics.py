"""
Basin-scale extension of White & Kaplan (2021, RSE 258:112385).

Step 1 (Google Earth Engine): per-pixel EVI phenometrics for every coastal
floodplain swamp (CFS) pixel from Texas to the Mid-Atlantic, by decade,
from Landsat 5/7/8/9 Collection 2 Level-2 (30 m, 1984-present).

Each original hypothesis is mapped to a pixel metric that does not depend on
a fixed calendar window, because seasonality shifts with latitude across the
domain (Apr-Jun "growing season" in Texas is not the same as in Virginia):

  H1A  median EVI                   -> p50
  H1B  EVI distribution             -> p10, p25, p75, p90, IQR
  H2A  long-term slope              -> harmonic-fit trend term per epoch,
                                       plus epoch-to-epoch differences
  H3A  growing-season EVI           -> harmonic peak  (mean + amplitude)
  H3B  dormant-season EVI           -> harmonic trough (mean - amplitude)
  H3C  GS:DS ratio                  -> peak / trough
  H3D  GS:DS slope                  -> change in ratio across epochs
  extra: amplitude, phase (timing of peak, i.e. leaf-out/senescence shifts)

The "upstream control" is assigned later (step 2, in R/Python) per river from
these exported samples, instead of being hand-picked.

Fill in the asset IDs marked TODO before running. Requires `earthengine-api`
and an authenticated Earth Engine project.
"""
import math

import ee

PROJECT = "TODO-your-gee-project"
ee.Initialize(project=PROJECT)

# --------------------------------------------------------------------------
# Inputs
# --------------------------------------------------------------------------
# CFS mask: 1 = palustrine forested wetland in the coastal zone.
# Suggested build: NOAA C-CAP 1996 (earliest epoch, so pixels already lost to
# marsh/water are kept) PFO class, intersected with NWI PFO, clipped to
# elevation <= ~10 m and the tidal/estuarine HUC12s. Mangrove zones excluded.
CFS_MASK = ee.Image("projects/TODO/assets/cfs_mask_ccap1996").selfMask()

# Optional label image from C-CAP change (e.g. 1 = PFO->marsh/water by 2016,
# 0 = persistent PFO). Used as training/validation labels, not as a mask.
CCAP_CHANGE = ee.Image("projects/TODO/assets/ccap_pfo_change_1996_2016")

# Shoreline lines (e.g. NOAA medium-resolution shoreline) for distance-to-coast.
COASTLINE = ee.FeatureCollection("projects/TODO/assets/noaa_shoreline")

# HUC8s draining to the Gulf / Atlantic: regions 02, 03, 08, 12 (add 01 if
# extending into New England).
HUC8 = ee.FeatureCollection("USGS/WBD/2017/HUC08").filter(
    ee.Filter.Or(*[ee.Filter.stringStartsWith("huc8", r) for r in ["02", "03", "08", "12"]])
)
AOI = HUC8.filterBounds(CFS_MASK.geometry()).union(maxError=1000).geometry()

# Groundwater wells (wells/out/wells.geojson uploaded as a table asset).
WELLS = ee.FeatureCollection("projects/TODO/assets/gom_wells")

DEM = ee.Image("USGS/3DEP/10m").select("elevation")

EPOCHS = [(1986, 1995), (1996, 2005), (2006, 2015), (2016, 2025)]
SCALE = 30

# --------------------------------------------------------------------------
# Landsat preprocessing
# --------------------------------------------------------------------------
# Roy et al. (2016) OLI -> ETM+ coefficients (slope, intercept) so the
# 1984-present record is internally consistent.
ROY = {"blue": (0.8474, 0.0003), "red": (0.9047, 0.0061), "nir": (0.8462, 0.0412)}


def _mask_and_scale(img):
    qa = img.select("QA_PIXEL")
    # bits 1 dilated cloud, 3 cloud, 4 shadow, 5 snow
    clear = qa.bitwiseAnd(0b111010).eq(0).And(img.select("QA_RADSAT").eq(0))
    return img.select("SR_B.").multiply(0.0000275).add(-0.2).updateMask(clear)


def _add_time(img, out):
    t = img.date().difference(ee.Date("2000-01-01"), "year")
    tr = ee.Image.constant(t).float().rename("t")
    w = tr.multiply(2 * math.pi)
    return (
        out.addBands([ee.Image.constant(1).rename("constant"), tr, w.cos().rename("cos"), w.sin().rename("sin")])
        .updateMask(CFS_MASK)
        .copyProperties(img, ["system:time_start"])
    )


def _evi(b, r, n):
    return (
        n.subtract(r)
        .multiply(2.5)
        .divide(n.add(r.multiply(6)).subtract(b.multiply(7.5)).add(1))
        .clamp(-0.2, 1)
        .rename("EVI")
    )


def prep_tm_etm(img):
    sr = _mask_and_scale(img)
    return _add_time(img, _evi(sr.select("SR_B1"), sr.select("SR_B3"), sr.select("SR_B4")))


def prep_oli(img):
    sr = _mask_and_scale(img)
    b = sr.select("SR_B2").multiply(ROY["blue"][0]).add(ROY["blue"][1])
    r = sr.select("SR_B4").multiply(ROY["red"][0]).add(ROY["red"][1])
    n = sr.select("SR_B5").multiply(ROY["nir"][0]).add(ROY["nir"][1])
    return _add_time(img, _evi(b, r, n))


def landsat(start, end):
    def col(cid):
        return ee.ImageCollection(cid).filterBounds(AOI).filterDate(start, end)

    tm = col("LANDSAT/LT05/C02/T1_L2").merge(col("LANDSAT/LE07/C02/T1_L2"))
    oli = col("LANDSAT/LC08/C02/T1_L2").merge(col("LANDSAT/LC09/C02/T1_L2"))
    return tm.map(prep_tm_etm).merge(oli.map(prep_oli))


# --------------------------------------------------------------------------
# Per-epoch phenometrics
# --------------------------------------------------------------------------
def epoch_metrics(y0, y1):
    ic = landsat(f"{y0}-01-01", f"{y1 + 1}-01-01")
    tag = f"{y0}_{y1}"

    # Distribution metrics (H1A, H1B) with outlier trimming like the 2.5 SD
    # filter in the original paper, done robustly via percentiles.
    pct = ic.select("EVI").reduce(ee.Reducer.percentile([2, 10, 25, 50, 75, 90, 98]))
    lo, hi = pct.select("EVI_p2"), pct.select("EVI_p98")
    trimmed = ic.map(lambda i: i.updateMask(i.select("EVI").gte(lo).And(i.select("EVI").lte(hi))))

    # Harmonic regression with linear trend: EVI = b0 + b1 t + b2 cos + b3 sin
    xs = ["constant", "t", "cos", "sin"]
    fit = trimmed.select(xs + ["EVI"]).reduce(ee.Reducer.linearRegression(numX=4, numY=1))
    coef = fit.select("coefficients").arrayProject([0]).arrayFlatten([xs])
    t_mid = (y0 + y1 + 1) / 2 - 2000
    mean_mid = coef.select("constant").add(coef.select("t").multiply(t_mid))
    amp = coef.select("cos").hypot(coef.select("sin"))
    phase = coef.select("sin").atan2(coef.select("cos"))  # radians; -> DOY of peak
    peak = mean_mid.add(amp)  # H3A
    trough = mean_mid.subtract(amp)  # H3B
    ratio = peak.divide(trough.max(0.01))  # H3C
    rmse = fit.select("residuals").arrayProject([0]).arrayFlatten([["rmse"]])
    nobs = trimmed.select("EVI").count()

    out = ee.Image.cat(
        [
            pct.select(["EVI_p10", "EVI_p25", "EVI_p50", "EVI_p75", "EVI_p90"]),
            pct.select("EVI_p75").subtract(pct.select("EVI_p25")).rename("EVI_iqr"),
            coef.select("t").rename("slope"),  # H2A (per year)
            mean_mid.rename("mean"),
            amp.rename("amp"),
            phase.multiply(365.25 / (2 * math.pi)).rename("peak_doy"),
            peak.rename("gs"),
            trough.rename("ds"),
            ratio.rename("gs_ds"),
            rmse,
            nobs.rename("nobs"),
        ]
    ).float()
    return out.rename(out.bandNames().map(lambda b: ee.String(b).cat("_").cat(tag)))


# --------------------------------------------------------------------------
# Covariates (exposure gradient instead of binary up/downstream)
# --------------------------------------------------------------------------
covariates = ee.Image.cat(
    [
        DEM.rename("elev_m"),
        COASTLINE.distance(searchRadius=150000, maxError=50).rename("dist_coast_m"),
        ee.Image.pixelLonLat(),
        CCAP_CHANGE.rename("ccap_change").unmask(-1),
    ]
)

stack = ee.Image.cat([epoch_metrics(*e) for e in EPOCHS] + [covariates]).updateMask(CFS_MASK)

# Optional: CCDC on the full record for abrupt vs gradual change (the
# temporal hypotheses H2/H3D failed with 18 yr of MODIS; 40 yr of Landsat plus
# break detection separates hurricane/drought shocks from slow SWI decline).
# ccdc = ee.Algorithms.TemporalSegmentation.Ccdc(
#     collection=landsat("1984-01-01", "2026-01-01").select(["EVI"]),
#     breakpointBands=["EVI"], minObservations=6, chiSquareProbability=0.99)

# --------------------------------------------------------------------------
# Exports
# --------------------------------------------------------------------------
if __name__ == "__main__":
    # 1) Wall-to-wall metric image (asset) for mapping.
    ee.batch.Export.image.toAsset(
        image=stack,
        description="cfs_phenometrics_gulf_atlantic",
        assetId=f"projects/{PROJECT}/assets/cfs_phenometrics_gulf_atlantic",
        region=AOI,
        scale=SCALE,
        maxPixels=1e13,
    ).start()

    # 2) Sample table per HUC8 for statistics (step 2). Point samples keep
    # HUC8 ID so rivers/basins can be random effects.
    def sample_huc(f):
        s = stack.sample(region=f.geometry(), scale=SCALE, numPixels=5000, geometries=True, tileScale=8)
        return s.map(lambda p: p.set({"huc8": f.get("huc8"), "huc8_name": f.get("name")}))

    samples = HUC8.filterBounds(AOI).map(sample_huc).flatten()
    ee.batch.Export.table.toDrive(
        collection=samples,
        description="cfs_samples_gulf_atlantic",
        fileFormat="CSV",
    ).start()
    # 3) Phenometrics at the groundwater wells (3x3 Landsat window, ~90 m),
    # to calibrate the EVI metrics against measured porewater salinity.
    well_px = stack.reduceRegions(
        collection=WELLS.map(lambda f: f.buffer(45)),
        reducer=ee.Reducer.mean().combine(ee.Reducer.count(), sharedInputs=True),
        scale=SCALE,
        tileScale=4,
    )
    ee.batch.Export.table.toDrive(
        collection=well_px,
        description="cfs_phenometrics_at_wells",
        fileFormat="CSV",
    ).start()
    print("Exports started; monitor in the Earth Engine Tasks tab.")
