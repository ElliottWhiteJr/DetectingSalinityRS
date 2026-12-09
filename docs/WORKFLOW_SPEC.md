# Analytical workflow spec (draft)

Status: **draft for review**, 9 Dec 2026. This spec fixes the analysis before it is scaled from
the 125 Louisiana–Florida tiles to the whole Gulf and Atlantic coast. Items marked
**DECISION** are open. Each one has a proposed default, which you can change. Once the decisions
are made, move the numbers into `config/workflow.yaml` (§8) and tag the commit as `workflow-v1`.

The 125-tile set (70 well-anchored + 55 Louisiana/Texas rivers chosen without wells) is the
**pilot**. The frozen workflow is run end to end on the pilot before any new tiles are processed.

---

## 1. Question and primary endpoint

**Question.** Across Gulf and Atlantic coastal rivers, is forested wetland near the coast
declining in vegetation greenness (EVI) relative to the same river's upstream forested
wetland, consistent with saltwater intrusion?

**Primary endpoint.** The exposed-minus-control difference in the per-pixel trend of median EVI
(`slope` of `p50` across the four decadal epochs, 1986–2025). Within each river, controls are the
reference, so

  Δ_river = trend(exposed) − trend(control),

and the coast-wide estimate is the model's fixed effect for exposure on trend (§4).
H: Δ < 0.

**DECISION 1: primary endpoint.** The proposed default is above. Alternatives:
(a) the last-epoch level difference in `p50` (H1A), which is not a change and is more open to
confounding by site type; (b) the growing-season / dormant-season ratio `gs_ds` (H3C), the
metric with the strongest well calibration (within-region ρ −0.46), though less direct than EVI
level.

**Secondary endpoints.** These are reported and not used for the headline claim:

| Code | Quantity | Expected (exposed vs control) |
|---|---|---|
| H1A | last-epoch median EVI `p50` | lower |
| H1B | `p50` distribution (KS) | different |
| H2C | change in `p50`, first → last epoch | negative |
| H2B | change in exposed:control `p50` gap | widening |
| H3A | growing-season EVI `gs` | lower |
| H3B | dormant-season EVI `ds` | higher |
| H3C | `gs_ds` | lower |
| H3D | change in `gs_ds` | lower |
| — | amplitude `amp` | lower |

Secondary endpoints get Benjamini–Hochberg control across the endpoint family. The count of
hypotheses that pass in each unit ("All Correct") is dropped. Per-river estimates are shown as a
forest plot instead.

---

## 2. Definitions

### 2.1 Forested wetland pixels
- Palustrine forested wetland (PFO) in C-CAP 1996, still PFO in C-CAP 2021 (stable class).
  Pixels that convert away from PFO are analysed separately as transitions, not as exposed swamp.
- At least `min_obs = 20` clear Landsat observations per epoch.

### 2.2 Distance and river assignment
- Each pixel snaps to the nearest NHDPlus HR flowline within `max_snap_m`. Its channel distance is
  the flowline path length to the coastal outlet (`pathlength + outlet_coast_km`).
- **Inconsistency to fix:** step 03 snaps within 3000 m, while 01c and 04 use 1500 m. Proposed: 1500 m everywhere.

**Systematic error found 9 Dec 2026: "coast" is the open-ocean shoreline, not the salt-water
edge.** `data/coastline_gulf_atlantic.gpkg` is the TIGER L4150 coastline, which follows the open
Gulf/Atlantic shore and leaves out bays, sounds, coastal lakes and estuaries. NHDPlus networks end
where rivers enter those water bodies, and `channel_km` then adds the straight line from that
terminus to the open shore (`outlet_coast_km`). Florida's Big Bend rivers end on the open shore
(outlet 0.6 km), so the rule works there. The Neches ends in Sabine Lake (outlet 28 km) and the
Barataria swamps drain to Lake Salvador / Barataria Bay (outlet 37.5 km). So wells with 4 ppt
porewater sit at a "channel distance" of 66–71 km, and no swamp on those rivers can be exposed
(map: `docs/figures/salt_edge_la_tx.png`).

The same geometry is common along the whole study coast. At tile resolution (approximate),
14% of 1996 swamp lies within 10 km of the open coastline, but 46% lies within 5 km of 1996
estuarine wetland or aquatic bed (C-CAP 16–18, 23). About 32% of all swamp is more than 10 km
from the open coastline yet within 5 km of estuarine habitat:

| Region | 1996 PFO (km²) | ≤ 10 km of open coastline | ≤ 5 km of estuarine habitat | > 10 km from coastline but ≤ 5 km of estuarine |
|---|---|---|---|---|
| Texas Gulf | 3,238 | 4% | 35% | 31% |
| Lower Mississippi (LA) | 5,196 | 6% | 42% | 36% |
| Gulf FL–AL–MS | 11,523 | 16% | 39% | 23% |
| South Atlantic (FL–NC) | 31,014 | 11% | 41% | 30% |
| Mid-Atlantic | 8,660 | 28% | 79% | 51% |
| New England | 5,237 | 19% | 47% | 27% |

Left as is, the full-coast run would class the swamp behind barrier islands and around estuaries
(Albemarle–Pamlico, Chesapeake, Mobile Bay, the Texas bays, the Louisiana deltaic plain) as
intermediate or control, which is where saltwater intrusion is best documented.

**Fix (implemented 9 Dec 2026: `pipeline/01f_salt_edge.py`, `swirs/salt.py`, `swirs/nhd.py`; overrides and gates in `stats/04_river_controls.R`):**
1. **Salt-water edge** replaces the coastline as the reference: open-ocean coastline ∪ C-CAP
   **1996** estuarine classes (16 forested, 17 scrub-shrub, 18 emergent, 23 aquatic bed). C-CAP's
   estuarine classes follow Cowardin (ocean-derived salinity > 0.5 ppt), so the edge is defined by
   salinity, and the 1996 baseline keeps it independent of the 1996–2021 outcome. Open water
   (class 21) is not split by salinity, so it is used only where it touches estuarine classes.
2. **Channel distance to the salt-water edge**: along the NHDPlus network from the pixel's flowline
   downstream to the first flowline that touches the edge (`channel_salt_km`), replacing
   `pathlength + outlet_coast_km`. Needs the NHDPlus `HydroSeq`/`DnHydroSeq` columns.
3. Keep `outlet_coast_km` and add `outlet_salt_km` (terminus to edge) as diagnostics.
4. **QC gates** (§7): any river with `outlet_salt_km` > 2 km is listed for review. Every well with
   median salinity > 2 ppt must be exposed or intermediate, never control. Any region with wells and
   no exposed pixels stops the run (step 04 exits with status 3 in channel mode; `qc_04.json`).
5. **Per-river salt limits** (`config/river_overrides.csv`): where measured salinity reaches beyond
   the C-CAP estuarine edge, the edge moves `salt_limit_km` upstream on that river. First entry:
   the Neches (+35 km), where C-CAP maps the lower marsh as palustrine but wells at 30–34 km above
   the edge read 2–4 ppt. Each row records its evidence.

First check of the fix on the wells: the Barataria wells move from 48–71 to 2–11 channel-km
(exposed or intermediate); the Neches wells from 66–70 to 30–34 km before the override; the
Florida wells change little (Big Bend 3.5–17.5 → 0–13 km).

The loss-zone limit ("within 20 km of the coast") had the same error and is now measured to the
salt-water edge (`salt_km` on each patch).

### 2.3 Exposed and control
- Default (channel distance): exposed ≤ `exposed_max_km = 10`; control ≥ `ctrl_min_km = 25`
  and above the river's threshold; anything between is intermediate and excluded.
- Controls must also be ≥ `ctrl_min_salt_km = 5` km in a straight line from the salt-water edge
  (all modes, when samples carry `dist_salt_m`). Reason: a pixel snapped to a fresh, leveed main
  stem gets a large channel distance even when it borders brackish marsh. In the seed-0 QC
  review, 477 lower-Mississippi controls sat a median 0.26 km from the edge at about 88
  channel-km (`docs/figures/qc04_review_map.png`). The rule removes about 920 candidates on
  9 rivers; Southwest Pass is left without controls. Removed candidates are listed in `qc_04.json`.
- Known failure: on large or dredged rivers salt reaches far upstream. Louisiana and Neches wells
  sit 48–71 km up and still show salinity, so distance-only controls there can be
  salt-affected.

**DECISION 2: how exposure is defined.** Proposed default: distance-based classes as above,
**plus a per-river override**. Where there is salinity evidence (USGS specific conductance or
salinity gauges, CRMS or other wells), the control limit moves upstream of the farthest point with
porewater or channel salinity > 2 ppt. The overrides live in `config/river_overrides.csv`, one row
per river with its source. Alternatives: (a) distance only; (b) elevation-based classes
(`--control-by elev`: exposed ≤ 1.5 m, control ≥ 2 m NAVD88), already implemented in step 04;
(c) both, with elevation as the sensitivity run.

**Loss-zone definition (implemented 9 Dec 2026, under evaluation).** Exposure from observed swamp
loss rather than distance:
- Loss pixels: C-CAP 1996 class 13 (PFO) that are any other class in 2021 (`--loss-labels`
  can restrict this to scrub-shrub / marsh / water). Patches < 4 pixels (8-connected) are dropped
  as classification noise. Patches farther than 20 km (straight line) from the coastline are
  ignored, so inland harvest and development do not create exposed zones.
- Exposed: swamp within `zone_buffer_m = 1000` m of a coastal loss patch, whatever its channel
  distance.
- Control: the channel rule above (≥ 25 km and above the river's upper quartile), **and** more
  than `ctrl_min_loss_m = 2000` m from any coastal loss patch.
- Code: `pipeline/01e_exposed_zone.py` (loss patches and zone rasters, whole coast) →
  `pipeline/03b_tag_exposed_zone.py` (adds `dist_loss_m` to the samples after step 03) →
  `stats/04_river_controls.R --control-by zone`.
- Caveat: the zone is built from the 1996→2021 change, so the exposed class is partly defined by
  the outcome. Trend tests in the zone ask whether the swamp that *survived* next to loss is
  declining; they cannot be read as predicting loss. The early-warning AUC must not use this
  definition.

**Loss-zone reporting (9 Dec 2026).** All loss types count toward the zone. For reporting, loss
is split by its 2021 C-CAP class: **anthropogenic** = developed (2–5), cultivated (6),
pasture/hay (7); **natural** = every other class (scrub-shrub, marsh, water/shore, upland
forest, grassland, bare). Patches carry `loss_type`; samples carry `dist_loss_natural_m` and
`dist_loss_anthropogenic_m`; step 04 takes `--zone-loss all|natural|anthropogenic`. Controls are
always farther than max(2 km, buffer) from loss of any type.

**Required sensitivity runs** (§6): pixel-sample seeds 0 / 1 / 2 × {distance rule; loss zone at
1 / 5 / 10 km for all, natural and anthropogenic loss} (`docs/run_inputs/sensitivity.sh`,
summary by `stats/09_sensitivity_summary.py`); also exposed ≤ 5 / 10 / 15 km × control
≥ 25 / 40 km and the elevation definition.

### 2.4 Unit of analysis
- **River** (NHDPlus `river_id`, a unique terminal flowline network), nested in **HU4**.
- A river is analysable if it has ≥ `min_exposed_px = 300` exposed and ≥ `min_ctrl_px = 300`
  control pixels in the last epoch (the 01c `--min-river-px` default).
- Replaces the current "control unit" grouping (shared control pools across HUC8s), which makes
  the unit count depend on how tiles were picked.

---

## 3. Sampling design (tile and river selection)

The current tiles are not a sample: the first 70 sit on well rivers, and the 55 Louisiana/Texas
tiles are the top rivers by exposed swamp. Before scaling:

1. **Frame.** Every river reaching the Gulf or Atlantic coast with ≥ `min_river_km = 40` of
   channel and ≥ 300 exposed PFO pixels (01c scoring, run on all coastal HU4s; cheap, no Landsat).
2. **Strata.** HU4 × river size (terciles of channel length or mean flow).
3. **Draw.** Simple random sample of `rivers_per_stratum = 2` rivers per stratum (fewer where the
   stratum has fewer), with fixed seed. Record the frame and the draw in `runs/<run>/sample/`.
4. **Tiles per river.** Up to `per_river = 2` exposed tiles (01c) and `per_group = 3` upstream
   control tiles (01b `--no-huc6`).
5. **Weights.** Each river carries its inclusion probability, so coast-wide estimates can be weighted.

**DECISION 3: sample size.** At 2 rivers × 3 size strata in ~25 coastal HU4s, that is about 150
rivers and 750 tiles. The pilot runs at about 30 minutes of Landsat per tile per task (4 tasks),
which is roughly 4 days. Option: start with 1 river per stratum (~375 tiles, ~2 days) and add a
second draw if the precision is too low.

The pilot rivers are kept as a separate, non-random stratum and are left out of the weighted
estimate. They remain in the per-river results.

---

## 4. Statistical model

### 4.1 Primary model
Pixel-level linear mixed model, last-epoch pixel set:

```
slope_p50 ~ exposed + covariates + (1 + exposed | river) + (1 + exposed | hu4)
```

- `exposed`: 1 = exposed, 0 = control (intermediate excluded).
- Fixed effect of `exposed` = coast-wide Δ (primary estimate).
- Random slopes give per-river and per-HU4 Δ, shown as the forest plot.
- Spatial autocorrelation: subsample pixels to ≥ 1 km spacing (or use an exponential
  correlation within river). Check with a variogram of the residuals.
- Fitted with `lme4`/`glmmTMB`; inference by parametric bootstrap of the fixed effect (999).
- Survey weights (§3.5) enter as a sensitivity fit, not the primary one.

Covariates (pixel level): elevation (NAVD88), C-CAP canopy subclass, distance to channel. These
are fixed so that exposure is not confounded with landscape position beyond what the river
pairing already handles.

### 4.2 Drivers (replaces `07_basin_drivers.R` single-predictor tests)
Add river-level predictors as interactions with `exposed`:

```
slope_p50 ~ exposed * (sea-level trend + discharge trend + drought index + tidal range + navigation channel)
            + (1 + exposed | river) + (1 + exposed | hu4)
```

- No minimum unit count. The model's uncertainty shows how few rivers there are.
- Predictors standardised; at most 5 pre-chosen predictors. Others are exploratory only.
- Environment inputs come from step 05 (`runs/<run>/env`) for each river's HUC8.

**DECISION 4: driver list.** Proposed above; confirm the five.

### 4.3 Secondary endpoints
Same model form with each secondary response. For distribution tests (H1B), use a per-river KS
test combined with Fisher's method. BH control across the family.

---

## 5. Validation

### 5.1 Wells (external check)
The wells are not used to pick units. They test whether the remote-sensing signal follows measured
porewater salinity.
- 26 wells in 4 regions (Suwannee, Big Bend, Neches, Louisiana).
- Response: well-pixel departure from its river's control median (d_p50, d_gs, d_gs_ds, d_amp).
- Model: `departure ~ log(median salinity) + (1 | region)`, plus within-region Spearman
  with a within-region permutation test (4999), as in `06c_wells_calibration_figure.R`.
- Pass criterion (proposed): within-region ρ < 0 with p < 0.05 for the primary endpoint's metric.
  Current values: p50 ρ −0.50 (p = 0.018), gs −0.65 (p = 0.001).
- **Note:** the primary endpoint is a *trend*, while the wells give a 2015–18 salinity *level*.
  The calibration supports the metric, not the trend directly. Say so in the paper.

### 5.2 Held-out HU4s (predictive check)
- Classifier exposed vs control from phenometrics, cross-validated by leaving out whole HU4s.
- Current pilot AUC 0.61 (0.62 with phenology).

**DECISION 5: how AUC is reported.** Proposed: descriptive (signal is real but weak per pixel),
with no pass/fail threshold, since the paper's claim rests on §4.1. Alternative: set a
threshold (e.g. AUC ≥ 0.65) for claiming pixel-level mapping skill.

---

## 6. Sensitivity analyses (fixed list)

1. Exposure thresholds: exposed ≤ 5 / 10 / 15 km × control ≥ 25 / 40 km.
2. Elevation-based classes (step 04 `--control-by elev`).
3. Pixel snap distance 1500 vs 3000 m.
4. Epoch scheme: four decades vs 1986–2005 / 2006–2025 halves.
5. Stable-PFO only vs all 1996 PFO.
6. Survey-weighted vs unweighted fit.
7. Leave-one-HU4-out influence on the fixed effect.

Each one is reported as the Δ estimate and its 95% CI, next to the primary estimate.

---

## 7. QC gates

The pipeline stops, with a message, if any gate fails. Gates are written by each step to
`runs/<run>/qc/<step>.json`.

| After step | Gate |
|---|---|
| 01c / 01b | every sampled river has ≥ 1 exposed and ≥ 1 control tile |
| 02 | every listed tile has all epochs; per tile, failed COG reads (403 etc.) < 5% of scenes; ≥ `min_obs` per epoch for ≥ 80% of PFO pixels |
| 03 | **tile ids processed == union of the tile lists given** (the 9 Dec bug dropped 21 tiles); pixels per tile within 10% of `n_per_tile` |
| 03 / 04 | rivers with `outlet_salt_km` > 2 km listed; control candidates < 5 km straight-line from the salt edge removed and listed; wells with median salinity > 2 ppt never classed control; no region with wells and zero exposed pixels |
| 04 | per river, exposed and control counts ≥ the §2.4 minimums; rivers that fail are listed, not silently dropped |
| 05 | each analysable river's HUC8 has environment rows for every predictor |
| model | convergence, no singular fit on the primary model; residual variogram range reported |

---

## 8. Configuration and reproducibility

- All thresholds go in one file, `config/workflow.yaml`, read by every step (the CLI flags
  stay but default from the config):

```yaml
version: workflow-v1
pixels:   {ccap_base: 1996, ccap_end: 2021, stable_pfo: true, min_obs: 20}
snap:     {max_snap_m: 1500}
classes:  {by: channel, exposed_max_km: 10, ctrl_min_km: 25,
           zone: {loss_labels: [1, 2, 3, 4], min_patch_px: 4, max_coast_km: 20,
                  buffer_m: [1000, 5000, 10000], ctrl_min_loss_m: 2000,
                  loss_types: [all, natural, anthropogenic],
                  anthropogenic_classes: [2, 3, 4, 5, 6, 7]},
seeds:    [0, 1, 2]   # step 03 pixel draw (per tile); steps 04/05 use seed + 1
           exposed_max_elev: 1.5, ctrl_min_elev: 2.0, overrides: config/river_overrides.csv}
units:    {min_exposed_px: 300, min_ctrl_px: 300, min_river_km: 40}
sampling: {rivers_per_stratum: 2, size_strata: 3, per_river: 2, per_group: 3, seed: 1}
extract:  {n_per_tile: 500, min_spacing_m: 1000}
epochs:   [1986-1995, 1996-2005, 2006-2015, 2016-2025]
model:    {primary: slope_p50, bootstrap: 999, fdr: BH}
```

- The run directory records the config hash, the git commit and the tile lists used.
- Tile lists in `docs/run_inputs/` are never regenerated for a published run (NHD versions change).

---

## 9. Pipeline order (frozen)

1. `01c_coastal_rivers.py` on all coastal HU4s → river frame (§3.1).
2. Sampling draw (new script `01d_sample_rivers.py`) → sampled rivers.
3. `01c` (exposed tiles) and `01b` (control tiles) for the sampled rivers.
4. `02_phenometrics.py` → epochs. QC gate.
5. `03_extract.py --tiles <all lists>` → pixel table. QC gate.
6. `04_river_controls.R` → classes and units. QC gate.
7. `05_environment.py` → river-level drivers.
8. New `08_mixed_model.R` → primary, drivers, secondary, sensitivity (§4, §6).
9. `06c_wells_calibration_figure.R` and held-out AUC → validation (§5).
10. `05_manuscript_summary.R` → tables and figures. The per-unit hypothesis table stays as a
    supplement for comparison with White & Kaplan (2021).

---

## 10. What changes from the current code

| Area | Now | Spec |
|---|---|---|
| Headline result | count of 9 hypotheses passed per unit | one fixed effect, Δ trend (§4.1) |
| Unit | control unit (shared pools, HUC8-based) | river nested in HU4 |
| Unit selection | well rivers + top-ranked LA/TX rivers | stratified random draw (§3) |
| Drivers | single-predictor tests, needs ≥ 6 units | interactions in the mixed model |
| Wells | source of units and calibration | external validation only |
| Snap distance | 3000 m (03) vs 1500 m (01c, 04) | 1500 m everywhere |
| Thresholds | CLI defaults spread across scripts | `config/workflow.yaml` |
| QC | manual | gates after each step (§7) |

New code needed: `01d_sample_rivers.py`, `08_mixed_model.R`, the config reader and the QC
gates. Changes needed: 04 must group by `river_id` (03 already writes it) instead of control
units, and must filter on the C-CAP change label (03 already writes it) to keep stable PFO.

## 11. Open decisions (summary)

1. Primary endpoint: trend in median EVI (default) vs level or `gs_ds`.
2. Exposure definition: distance + salinity overrides (default) vs distance only vs elevation.
3. Sample size: ~2 rivers per HU4 × size stratum (~750 tiles) vs 1 (~375).
4. Driver list: sea-level trend, discharge trend, drought, tidal range, navigation channel.
5. AUC: descriptive (default) vs a skill threshold.
