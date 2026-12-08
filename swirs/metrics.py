"""Per-pixel EVI phenometrics (NumPy, vectorised over pixels).

Each 2021 hypothesis maps to a calendar-free metric so it is comparable from
Texas to the Mid-Atlantic, where growing/dormant seasons shift with latitude:

  H1A median EVI            p50
  H1B EVI distribution      p10, p25, p75, p90, iqr
  H2A long-term slope       slope (EVI / yr, from harmonic fit with trend)
  H3A growing-season EVI    gs   = fitted seasonal peak  (mean + amplitude)
  H3B dormant-season EVI    ds   = fitted seasonal trough (mean - amplitude)
  H3C GS:DS ratio           gs_ds
  H3D GS:DS trend           change in gs_ds across epochs (done downstream)
  timing                    peak_doy, amp
"""
import warnings

import numpy as np

METRICS = [
    "p10", "p25", "p50", "p75", "p90", "iqr",
    "slope", "mean", "amp", "peak_doy", "gs", "ds", "gs_ds",
    "rmse", "nobs",
]
TWO_PI = 2 * np.pi


def design(t: np.ndarray) -> np.ndarray:
    """Design matrix [1, t, cos 2πt, sin 2πt]; t in decimal years since 2000."""
    w = TWO_PI * t
    return np.column_stack([np.ones_like(t), t, np.cos(w), np.sin(w)])


def harmonic_fit(t: np.ndarray, y: np.ndarray, min_obs: int = 20):
    """Weighted least squares per pixel with missing data.

    t: (T,) decimal years. y: (T, P) with NaN for missing.
    Returns coef (P, 4) and rmse (P,), NaN where nobs < min_obs.
    """
    X = design(t)  # (T, 4)
    w = np.isfinite(y)
    y0 = np.where(w, y, 0.0)
    wf = w.astype(float)
    A = np.einsum("ti,tj,tp->pij", X, X, wf, optimize=True)  # (P, 4, 4)
    b = np.einsum("ti,tp->pi", X, y0, optimize=True)  # (P, 4)
    n = w.sum(0)
    ok = n >= min_obs
    coef = np.full((y.shape[1], 4), np.nan)
    if ok.any():
        A_ok = A[ok] + np.eye(4) * 1e-9  # guard against singular fits
        coef[ok] = np.linalg.solve(A_ok, b[ok][..., None])[..., 0]
    resid = np.where(w, y - X @ np.nan_to_num(coef.T), np.nan)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        rmse = np.sqrt(np.nanmean(resid**2, axis=0))
    rmse[~ok] = np.nan
    return coef, rmse


def epoch_metrics(t: np.ndarray, evi: np.ndarray, t_mid: float, min_obs: int = 20,
                  trim=(2, 98)) -> dict:
    """Phenometrics for one epoch.

    t: (T,) decimal years since 2000; evi: (T, P); t_mid: epoch midpoint (same units).
    Observations outside the per-pixel `trim` percentiles are dropped before
    fitting (robust version of the 2.5 SD outlier screen in the 2021 paper).
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        lo, hi = np.nanpercentile(evi, trim, axis=0)
        y = np.where((evi >= lo) & (evi <= hi), evi, np.nan)
        pct = np.nanpercentile(y, [10, 25, 50, 75, 90], axis=0)
    coef, rmse = harmonic_fit(t, y, min_obs)
    b0, b1, bc, bs = coef.T
    mean = b0 + b1 * t_mid
    amp = np.hypot(bc, bs)
    # peak of bc*cos(wt) + bs*sin(wt) is at wt = atan2(bs, bc)
    peak_doy = np.mod(np.arctan2(bs, bc) / TWO_PI, 1.0) * 365.25
    gs, ds = mean + amp, mean - amp
    nobs = np.isfinite(y).sum(0).astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        gs_ds = np.where(ds > 0.01, gs / ds, np.nan)
    out = dict(p10=pct[0], p25=pct[1], p50=pct[2], p75=pct[3], p90=pct[4], iqr=pct[3] - pct[1],
               slope=b1, mean=mean, amp=amp, peak_doy=peak_doy, gs=gs, ds=ds, gs_ds=gs_ds,
               rmse=rmse, nobs=nobs)
    few = nobs < min_obs
    for k in out:
        if k != "nobs":
            out[k] = np.where(few, np.nan, out[k])
    return out
