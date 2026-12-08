"""Runs stats/04_river_controls.R on synthetic samples with known effects.
Skipped when Rscript (with mgcv, dplyr, tidyr, ggplot2) is not available."""
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
EPOCHS = [(1986, 1995), (1996, 2005), (2006, 2015), (2016, 2025)]
METRICS = ["p10", "p25", "p50", "p75", "p90", "iqr", "slope", "mean", "amp", "peak_doy",
           "gs", "ds", "gs_ds", "rmse", "nobs"]


def synth_samples(n_per=400, seed=3):
    rng = np.random.default_rng(seed)
    rows = []
    hucs = [f"{h2}{b:02d}{s:02d}{k:02d}" for h2 in ("03", "12") for b in (1, 2) for s in (1,)
            for k in (1, 2, 3)]
    for h in hucs:
        no_upland = h.endswith("03")  # forces the HUC6 fallback
        elev = rng.uniform(0, 1.8 if no_upland else 6, n_per)
        dist = np.clip(elev * 8 + rng.normal(0, 4, n_per), 0.2, None) * 1000
        expo = np.clip((2.5 - elev) / 2.5, 0, 1)  # 1 at sea level, 0 above 2.5 m
        lat = 29 + int(h[:2] == "12") + rng.normal(0, .1, n_per)
        d = {"huc8": h, "name": f"basin {h}", "elev_m": elev, "dist_coast_m": dist, "lat": lat,
             "lon": -85 + rng.normal(0, .1, n_per), "x": rng.uniform(0, 1e5, n_per),
             "y": rng.uniform(0, 1e5, n_per), "tile_id": "r0_c0"}
        p50_0 = None
        for k, (y0, y1) in enumerate(EPOCHS):
            drop = expo * (0.04 + 0.02 * k)  # stress grows through time
            mean = 0.40 - drop + rng.normal(0, .03, n_per)
            amp = 0.15 - 1.2 * drop + rng.normal(0, .015, n_per)
            amp = np.clip(amp, 0.02, None)
            gs, ds = mean + amp, mean - amp + 0.3 * drop
            tag = f"{y0}_{y1}"
            d.update({f"p50_{tag}": mean, f"mean_{tag}": mean, f"amp_{tag}": amp,
                      f"gs_{tag}": gs, f"ds_{tag}": ds, f"gs_ds_{tag}": gs / ds,
                      f"p10_{tag}": mean - amp, f"p25_{tag}": mean - amp / 2,
                      f"p75_{tag}": mean + amp / 2, f"p90_{tag}": mean + amp,
                      f"iqr_{tag}": amp, f"slope_{tag}": -0.002 * expo + rng.normal(0, .001, n_per),
                      f"peak_doy_{tag}": 190 - 10 * expo + rng.normal(0, 5, n_per),
                      f"rmse_{tag}": np.full(n_per, 0.05), f"nobs_{tag}": np.full(n_per, 80.0)})
            if k == 0:
                p50_0 = mean
        # loss 1996->2021 more likely where early EVI already depressed
        logit = -3 + 30 * (0.40 - p50_0)
        lost = rng.random(n_per) < 1 / (1 + np.exp(-logit))
        d["ccap_label"] = np.where(lost, rng.choice([1, 2, 3], n_per), 0)
        rows.append(pd.DataFrame(d))
    df = pd.concat(rows, ignore_index=True)
    df.loc[df.sample(frac=0.02, random_state=1).index, "ccap_label"] = 4  # land use, dropped
    return df


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not installed")
def test_river_controls_r(tmp_path):
    s = synth_samples()
    s.to_csv(tmp_path / "cfs_samples.csv.gz", index=False)
    # wells: three in one basin along the gradient, salinity rising toward the coast
    w = s[s.huc8 == "03010101"].sort_values("elev_m").iloc[[5, 200, 395]].copy()
    w["well"], w["region"], w["sal_median"] = ["a", "b", "c"], "test", [8.0, 1.0, 0.1]
    w2 = s[s.huc8 == "12010101"].sort_values("elev_m").iloc[[3, 390]].copy()
    w2["well"], w2["region"], w2["sal_median"] = ["d", "e"], "test", [5.0, 0.2]
    pd.concat([w, w2]).to_csv(tmp_path / "wells_phenometrics.csv", index=False)

    r = subprocess.run(["Rscript", ROOT / "stats/04_river_controls.R", "--run", tmp_path],
                       capture_output=True, text=True)
    print(r.stdout[-4000:], r.stderr[-4000:])
    assert r.returncode == 0
    out = tmp_path / "stats"
    ctrl = pd.read_csv(out / "control_assignment.csv", dtype={"huc8": str})
    assert set(ctrl.loc[ctrl.huc8.str.endswith("03"), "ctrl_scale"]) == {"HUC6"}
    assert set(ctrl.loc[~ctrl.huc8.str.endswith("03"), "ctrl_scale"]) == {"HUC8"}

    sup = pd.read_csv(out / "hypothesis_support_summary.csv").set_index("hypothesis")
    for h in ("H1A", "H1B", "H2B", "H2C", "H3A", "H3B", "H3C"):
        assert sup.loc[h, "pct_supported"] >= 75, (h, sup.loc[h].to_dict())

    ew = pd.read_csv(out / "early_warning_auc.csv").set_index("model")
    assert ew.loc["setting_plus_phenology", "auc_cv_by_basin"] > ew.loc["setting", "auc_cv_by_basin"]

    cal = pd.read_csv(out / "wells_calibration.csv").set_index("metric")
    assert cal.loc["d_p50", "spearman_rho"] < 0
    for f in ("gam_summaries.txt", "gam_d_p50.png", "hypothesis_support_by_huc2.png",
              "wells_salinity_vs_gs_ds.png"):
        assert (out / f).exists(), f


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not installed")
def test_river_controls_channel_mode(tmp_path):
    s = synth_samples(seed=5)
    rng = np.random.default_rng(9)
    # two river systems per HUC8; channel distance tracks elevation (exposure)
    s["river_id"] = (s.huc8.astype(int) * 10 + (rng.random(len(s)) < 0.5)).astype(str)
    s["river_name"] = "river " + s.river_id
    s["channel_km"] = s.elev_m * 12 + rng.normal(0, 2, len(s)).clip(-1, None)
    s["channel_km"] = s.channel_km.clip(0.2, None)
    s["snap_m"] = rng.uniform(0, 2500, len(s))  # ~40% beyond the 1500 m default
    s.to_csv(tmp_path / "cfs_samples.csv.gz", index=False)
    r = subprocess.run(["Rscript", ROOT / "stats/04_river_controls.R", "--run", tmp_path,
                        "--min-n", "10"], capture_output=True, text=True)
    print(r.stdout[-3000:], r.stderr[-3000:])
    assert r.returncode == 0
    assert "channel mode" in r.stdout
    ctrl = pd.read_csv(tmp_path / "stats/control_assignment.csv", dtype={"huc8": str})
    assert (ctrl.threshold_units == "channel_km").all()
    # rivers in the no-upland HUC8s (max channel_km ~ 22 < 25 km) fall back to HUC6
    low = ctrl[ctrl.huc8.str.endswith("03")]
    assert set(low.ctrl_scale) == {"HUC6"}
    assert set(ctrl.loc[~ctrl.huc8.str.endswith("03"), "ctrl_scale"]) == {"river"}
    sup = pd.read_csv(tmp_path / "stats/hypothesis_support_summary.csv").set_index("hypothesis")
    for h in ("H1A", "H3A", "H3C"):
        assert sup.loc[h, "pct_supported"] >= 75, (h, sup.loc[h].to_dict())


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not installed")
def test_manuscript_summary(tmp_path):
    """05_manuscript_summary.R: Table 3 analogue + figures on synthetic samples (channel mode)."""
    s = synth_samples(seed=5)
    rng = np.random.default_rng(9)
    s["river_id"] = (s.huc8.astype(int) * 10).astype(str)
    s["river_name"] = "river " + s.huc8
    s["channel_km"] = (s.elev_m * 12 + rng.normal(0, 2, len(s))).clip(0.2, None)
    s["snap_m"] = 100.0
    s.to_csv(tmp_path / "cfs_samples.csv.gz", index=False)
    regions = {"03010101": "Florida/Suwannee River", "03020101": "Florida/Big Bend",
               "12010101": "Louisiana", "12020101": "Texas"}
    w = []
    for h, reg in regions.items():
        x = s[s.huc8 == h].sort_values("elev_m").iloc[[3, 10]].copy()
        x["well"], x["region"], x["sal_median"] = [f"{h}a", f"{h}b"], reg, [6.0, 3.0]
        w.append(x)
    pd.concat(w).to_csv(tmp_path / "wells_phenometrics.csv", index=False)
    r = subprocess.run(["Rscript", ROOT / "stats/04_river_controls.R", "--run", tmp_path, "--min-n", "10"],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-3000:]
    r = subprocess.run(["Rscript", ROOT / "stats/05_manuscript_summary.R", "--run", tmp_path],
                       capture_output=True, text=True)
    print(r.stdout[-3000:], r.stderr[-3000:])
    assert r.returncode == 0
    out = tmp_path / "stats/manuscript"
    t3 = pd.read_csv(out / "table3_regions.csv")
    assert list(t3.columns[1:5]) == ["Suwannee", "Big Bend", "SE Louisiana", "Neches"]
    body = t3.set_index("Hypothesis")
    for h in ("H1A", "H3A", "H3C"):
        row = body.loc[[i for i in body.index if i.startswith(h)][0]]
        assert (row.iloc[:4] == "True").all(), (h, row.to_dict())
    for f in ("fig4_regional_kde.png", "fig5_epoch_series.png", "fig6_pooled.png", "fig7_region_kde.png",
              "table3_regions.md", "table_basins.csv"):
        assert (out / f).exists(), f
