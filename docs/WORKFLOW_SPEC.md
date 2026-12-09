# Analytical workflow spec

Status: **v1 candidate**, 9 Dec 2026. You accepted the defaults for the five decisions (§11),
and they are the working settings. This spec fixes the analysis before it is scaled from the
125-tile pilot (Louisiana–Florida, plus Texas) to the whole Gulf and Atlantic coast. Once the
remaining code in §10 exists, the numbers move into `config/workflow.yaml` (§8) and the commit is
tagged `workflow-v1`.

The 125-tile set (70 well-anchored tiles plus 55 Louisiana/Texas tiles on rivers chosen without
wells) is the **pilot**. The frozen workflow runs end to end on the pilot before any new tiles are
processed. §12 gives the scaling plan and what the pilot taught.

---

## 0. Pilot status (9 Dec 2026, after the salt-water edge, the 5 km control rule, catchment drainage assignment, the inland-outlet filter and the WQP salinity-evidence rule)

| Item | Result |
|---|---|
| Tiles / sampled PFO pixels | 125 / 61,888 (53,886 after the 1500 m snap and label filters) |
| Units with exposed and control pixels | 19 (22 before the drainage/evidence rules; 18 with a 0.5 ppt salt reach, which took Cedar and New bayous' controls on hard-fresh-water readings) |
| Pixels dropped as inland-draining | 3,220 on 156 networks (seed 0), mostly unnamed Big Bend karst and isolated networks |
| Salinity evidence (WQP) | 47 rivers substantiated, 1 measured fresh, 328 no data; exposed pixels only on substantiated rivers |
| Regions in Table 3 | 4 of 4 (Suwannee, Big Bend, SE Louisiana, Neches); before the fix, 2 |
| Unit support, distance rule (3 seeds) | H1B 86%, H3A 79%, H1A 67%, H2A 66%, H3C 62% (before the drainage/evidence rules: 86 / 71 / 53 / 61 / 62) |
| Without the evidence rule (3 seeds) | H1B 87%, H3A 68%, H3C 68%, H1A 54%, H2A 62% |
| Unit support, loss zone 5–10 km | H1B 87–94%, H3A 77–87%, H1A 77–83%, but on only 10–12 units |
| Basin drivers | 0 of 36 tests with p < 0.05 (4 before the fix, so those were artefacts) |
| Well calibration (26 wells) | within-region ρ −0.61 (p50, p = 0.003), −0.70 (gs, p < 0.001); before −0.50 / −0.65 |
| Swamp-loss AUC, HU4 held out | 0.60 (setting), 0.61 (+ phenology) |
| QC gates | all pass; 42 rivers end > 2 km from the edge; 928 near-edge control candidates removed (8 rivers) |

Outputs: `runs/v1/stats`, `runs/v1/sensitivity/summary.md`, the results page
(`docs/results_page/index.html`), and the QC map `docs/figures/qc04_review_map.png`.

---

## 1. Question and primary endpoint

**Question.** Across Gulf and Atlantic coastal rivers, is forested wetland near the salt-water
edge declining in greenness (EVI) relative to the same river's upstream forested wetland, as
saltwater intrusion would predict?

**Primary endpoint (Decision 1, accepted).** The exposed-minus-control difference in the
per-pixel trend of median EVI (`slope` of `p50` across the four decadal epochs, 1986–2025).
Within each river the controls are the reference:

  Δ_river = trend(exposed) − trend(control).

The coast-wide estimate is the model's fixed effect for exposure on trend (§4). The hypothesis is
Δ < 0.

Pilot note: in the per-unit tests, falling exposed EVI (H2A) holds in 56–74% of units across all
settings. It is less consistent than the level and season contrasts (H1B, H3A). The trend is still
the endpoint that directly asks "is it getting worse", and the mixed model (§4) pools trends across
rivers instead of thresholding each one at p < 0.05.

**Secondary endpoints.** These are reported but not used for the headline claim:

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
hypotheses passed per unit ("All Correct") is dropped. Per-river estimates are shown as a
forest plot instead. The per-unit table stays as a supplement for comparison with the 2021 paper.

---

## 2. Definitions

### 2.1 Forested wetland pixels
- Palustrine forested wetland (PFO, C-CAP class 13) in 1996.
- Step 04 currently keeps pixels that stayed PFO (change label 0) or became scrub-shrub, marsh or
  water (labels 1–3). Pixels converted to development or agriculture (label 4) are dropped.
  Controls must be persistent PFO. **To do:** the spec's stable-PFO-only analysis is §6 item 8.
- At least `min_obs = 20` clear Landsat observations per epoch.

### 2.2 Salt-water edge and channel distance (implemented)

**Reference edge.** Distances are measured to the **salt-water edge**, not the open coastline. The
edge is:
- the TIGER L4150 coastline, plus
- C-CAP **1996** estuarine classes 16 (forested), 17 (scrub-shrub), 18 (emergent) and 23 (aquatic
  bed), in patches of ≥ 10 pixels.

Why these sources:
- C-CAP's estuarine classes follow Cowardin (ocean-derived salinity > 0.5 ppt), so the edge is
  defined by salinity.
- The 1996 baseline keeps the edge independent of the 1996–2021 outcome.
- Open water (class 21) is not split by salinity, so it counts only where it touches estuarine
  classes.

The edge is built once for the whole coast (`pipeline/01f_salt_edge.py`: 10,459 tiles within
80 km of the coast). It is stored as 60 m masks and 240 m cell centres in `data/salt_edge/`
(`swirs/salt.py`).

**Why the change (found 9 Dec 2026).** TIGER follows the open Gulf/Atlantic shore and leaves out
bays, sounds, coastal lakes and estuaries. NHDPlus networks end where rivers enter those water
bodies, so the old `pathlength + outlet_coast_km` added a straight line from the terminus to the
open shore:
- Neches: about 28 km, because the river ends in Sabine Lake.
- Barataria (Lake Salvador): about 37.5 km.

Wells with 4 ppt porewater then sat at a "channel distance" of 48–71 km, and no swamp on those
rivers could be exposed. The geometry is common along the whole coast:

| Region | 1996 PFO (km²) | ≤ 10 km of open coastline | ≤ 5 km of estuarine habitat | > 10 km from coastline but ≤ 5 km of estuarine |
|---|---|---|---|---|
| Texas Gulf | 3,238 | 4% | 35% | 31% |
| Lower Mississippi (LA) | 5,196 | 6% | 42% | 36% |
| Gulf FL–AL–MS | 11,523 | 16% | 39% | 23% |
| South Atlantic (FL–NC) | 31,014 | 11% | 41% | 30% |
| Mid-Atlantic | 8,660 | 28% | 79% | 51% |
| New England | 5,237 | 19% | 47% | 27% |

**Drainage assignment (implemented 9 Dec 2026, `swirs/nhd.drainage_assign`, step 03
`--nhd-raw`).** Each pixel goes to the flowline it *drains to*, not the nearest one:
1. *catchment*: the NHDPlus HR catchment (`NHDPlusCatchment`) holding the pixel; its NHDPlusID
   is the flowline. Catchments follow the 10 m DEM, so backswamp behind a levee is assigned to
   its own bayou or canal, not the leveed main stem beside it (186 of the 477 near-edge
   lower-Mississippi controls moved to Grand Bayou / Doullut Canal catchments).
2. *hu12*: if that flowline is not on the network, the nearest network flowline within 1500 m in
   the same HU12.
3. *none*: unassigned and dropped.
Seed 0: 96.4% catchment, 3.0% hu12, 0.6% none. Catchment layers are cached as
`data/nhdplus/catchment_<hu4>.parquet`.

**Outlet class (`pipeline/01f_salt_edge.py`).** Each terminal system is classed by where it ends:
- *edge*: it touches the salt-water edge, or its outlet is ≤ 2 km from it;
- *coastal_water*: its outlet is within 500 m of a chain of NHD water polygons (NHDWaterbody
  390/436/493, NHDArea 312/336/445/460/537, linked within 60 m) that reaches the edge, the
  coastline or the sea;
- *inland*: anything else (karst sinks, isolated networks, inland lakes).
Step 03 writes `drain` (edge for pixels whose downstream path reaches the edge, otherwise the
outlet class). Step 04 drops `drain == inland` (`--drop-inland 1`).

**Channel distance.** Each pixel uses its assigned flowline (above; without `--nhd-raw`, the
nearest NHDPlus HR flowline within `max_snap_m = 1500` m). Its distance is measured downstream along the network (HydroSeq /
DnHydroSeq) to the first flowline that touches the edge:
- On a flowline that touches the edge: the distance from the pixel to the touch point.
- Otherwise: the distance to the nearest downstream touch.
- If the network never touches the edge: the path length to the terminus plus the straight line
  from the terminus to the edge (`outlet_salt_km`).

Per-HU4 tables are `data/nhdplus/salt_<hu4>.parquet`. Step 03 writes `channel_km` (to the edge),
`channel_coast_km` (old definition, kept as a diagnostic), `outlet_salt_km`, `channel_ref` and
`dist_salt_m` (straight-line distance to the edge).

**Per-river salt limits** (`config/river_overrides.csv`). Where measured salinity reaches beyond
the mapped edge, the edge moves `salt_limit_km` upstream on that river, and each row records its
evidence. There is one entry so far: the Neches (+35 km). C-CAP maps its lower marsh as
palustrine, yet wells 30–34 km above the edge read 2–4 ppt.

**Effect on the wells:**
- Barataria: 48–71 → 2–11 channel-km.
- Neches: 66–70 → 30–34 km, which the override then makes exposed.
- Big Bend: 3.5–17.5 → 0–13 km.

**Snap distance.** Step 03 snaps within 3000 m. Steps 01c and 04 use 1500 m, and step 04 drops
pixels beyond 1500 m (about 5%). Keep 1500 m as the rule; 3000 m is a sensitivity run (§6).

### 2.3 Exposed and control (Decision 2, accepted: distance plus overrides)

- **Exposed:** channel distance to the salt-water edge ≤ `exposed_max_km = 10`, on a river
  whose salinity is *substantiated* by measurements (§5.3; `--require-evidence substantiated`,
  sensitivities `not_fresh` and `none`).
- **Exposed land cover (9 Dec 2026):** main rule `--exposed-cover persistent`, which means
  C-CAP PFO in both 1996 and 2021, the same as controls. Parallel analyses:
  - `all`, the previous rule: any 1996 PFO, persistent or converted;
  - `converted`: PFO 1996 that became scrub-shrub, marsh or water by 2021 (`--qc-strict 0`).

  Outputs are in runs/v1/stats_{allcover,converted} and the grid configs
  channel_10km_{allcover,converted}. The comparison (stats/10_landcover_compare.py) is in
  docs/tables/landcover_compare.md and docs/figures/landcover_gap_by_unit.png.
- **Dropped:** pixels on inland-draining networks (§2.2); in every rule, 1996 PFO that became
  developed, cultivated or pasture by 2021.
- **Control** must meet all four conditions:
  - persistent PFO;
  - channel distance ≥ `ctrl_min_km = 25` and above the unit's upper quartile;
  - ≥ `ctrl_min_salt_km = 5` km from the edge in a straight line;
  - beyond any per-river salt limit, because the overrides shift the distance;
  - beyond the river's measured salt reach + 5 km (`ctrl_limit_km`, §5.3).
- **Intermediate:** everything else, which is excluded.

Why the 5 km straight-line rule: a pixel snapped to a fresh, leveed main stem gets a large channel
distance even when it borders brackish marsh. In the seed-0 QC review, 477 lower-Mississippi
controls sat a median 0.26 km from the edge at about 88 channel-km. The rule removes about 920
candidates on 9 rivers (Mississippi, Lower Atchafalaya, Weeks Bay, Bayou Cutler and others) and
lists them in `qc_04.json`. Southwest Pass is left with no controls. A stricter 10 km rule would
remove 31% of all controls, most of them legitimate Florida controls.

Elevation-based classes (`--control-by elev`: exposed ≤ 1.5 m, control ≥ 2 m NAVD88) remain a
sensitivity run.

**Loss-zone definition (sensitivity, not primary).** Exposure comes from observed swamp loss:
- **Loss pixels:** C-CAP 1996 PFO that is another class in 2021, in patches of ≥ 4 pixels
  (8-connected), within 20 km of the salt-water edge (`salt_km`).
- **Exposed:** swamp within `zone_buffer_m` (1, 5 or 10 km) of a loss patch, whatever its channel
  distance.
- **Control:** the channel rule above, and farther than max(`ctrl_min_loss_m = 2000`, buffer)
  from any loss.
- **Loss types for reporting:** anthropogenic = 2021 developed (2–5), cultivated (6) or
  pasture/hay (7); natural = every other class.
- **Code:** `pipeline/01e_exposed_zone.py` (whole coast) → `pipeline/03b_tag_exposed_zone.py` →
  `stats/04_river_controls.R --control-by zone --zone-loss all|natural|anthropogenic`.

Why the loss zone stays a sensitivity run:
1. The exposed class is partly defined by the 1996→2021 outcome. A trend test there asks whether
   the swamp that *survived* next to loss is declining, so it cannot be used for the
   early-warning AUC.
2. The control rule removes units. Controls must lie beyond the buffer from any loss, which
   leaves 10–16 units, against 22 under the distance rule. Bayou Cutler has no loss-zone
   controls at 5 km and beyond.

The loss zone agrees with the distance rule on direction and gives stronger level and season
contrasts (§0).

### 2.4 Unit of analysis
- **River** (NHDPlus `river_id`, a terminal flowline network), nested in **HU4**.
- A river is analysable if it has ≥ `min_exposed_px = 300` exposed and ≥ `min_ctrl_px = 300`
  control pixels in the last epoch.
- **Not yet implemented.** Step 04 still pools controls by "control unit": the river, or the HUC6
  when the river has fewer than `min_n` controls. In the pilot, 26 river units have their own
  controls and 318 small river networks fall back to a HUC6 pool. A HUC6 pool mixes rivers and
  makes the unit count depend on tile choice. At scale, the sampling design (§3.4) must supply
  control tiles per river so the fallback becomes rare, and it is reported when used.

---

## 3. Sampling design (tile and river selection)

The pilot tiles are not a sample: 70 sit on well rivers, and 55 are the top Louisiana/Texas
rivers by exposed swamp. The scaled run uses this design:

1. **Frame.** Every river that reaches the salt-water edge with ≥ `min_river_km = 40` of
   channel and ≥ 300 exposed PFO pixels. This comes from 01c scoring on all coastal HU4s with
   channel distance to the salt-water edge (not the coastline); it is cheap and needs no Landsat.
   Rivers whose network ends > 25 km from the edge (inland termini) are excluded from the frame
   and listed.
2. **Strata.** HU4 × river size (terciles of channel length or mean flow).
3. **Draw (Decision 3, accepted).** A simple random sample of `rivers_per_stratum = 2` rivers per
   stratum (fewer where a stratum has fewer), with a fixed seed. The frame and the draw are
   recorded in `runs/<run>/sample/`.
4. **Tiles per river.** Up to `per_river = 2` exposed tiles (01c) and `per_group = 3` upstream
   control tiles on the *same river* (01b `--no-huc6`). Control tiles must also be ≥ 5 km from
   the salt-water edge in a straight line, so the 5 km rule does not empty them.
5. **Weights.** Each river carries its inclusion probability, so coast-wide estimates can be
   weighted.

The pilot rivers form a separate, non-random stratum. They are left out of the weighted estimate
but kept in the per-river results.

---

## 4. Statistical model

### 4.1 Primary model
Pixel-level linear mixed model on the last-epoch pixel set:

```
slope_p50 ~ exposed + covariates + (1 + exposed | river) + (1 + exposed | hu4)
```

- `exposed`: 1 = exposed, 0 = control (intermediate excluded).
- The fixed effect of `exposed` is the coast-wide Δ (primary estimate).
- The random slopes give per-river and per-HU4 Δ, shown as a forest plot.
- Spatial autocorrelation: subsample pixels to ≥ 1 km spacing, or use an exponential correlation
  within each river. Check with a variogram of the residuals.
- Fit with `lme4` or `glmmTMB`. Inference is a parametric bootstrap of the fixed effect (999).
- Survey weights (§3.5) enter as a sensitivity fit, not the primary one.
- Pixel-sample seeds: fit on seeds 0, 1 and 2 and report the range. The pilot shows that per-unit
  calls near p = 0.05 change with the draw; the pooled fixed effect should not.

Pixel-level covariates: elevation (NAVD88), C-CAP canopy subclass and distance to channel.

### 4.2 Drivers (Decision 4, accepted; replaces the single-predictor tests in `07_basin_drivers.R`)

```
slope_p50 ~ exposed * (sea-level trend + discharge trend + drought index + tidal range + navigation channel)
            + (1 + exposed | river) + (1 + exposed | hu4)
```

- Predictors are standardised, and there are at most 5 pre-chosen predictors. Others are
  exploratory only.
- Environment inputs come from step 05 (`runs/<run>/env`) for each river's HUC8.
- Pilot note: with 22 units, none of 36 single-predictor tests held up after the distance fix.
  Driver inference needs the scaled sample.

### 4.3 Secondary endpoints
Each secondary response uses the same model form. For the distribution test (H1B), use a
per-river KS test combined with Fisher's method. Apply BH control across the family.

---

## 5. Validation

### 5.1 Wells (external check)
- 26 wells in 4 regions: Suwannee and Big Bend (Florida), Barataria (Louisiana) and the Neches
  (Texas). There are none on the Atlantic coast (§12).
- Response: the well pixel's departure from its river's control median (d_p50, d_gs, d_gs_ds,
  d_amp).
- Models:
  - `departure ~ log(median salinity) + (1 | region)`;
  - within-region Spearman with a within-region permutation test (4999), as in
    `06c_wells_calibration_figure.R`.
- Pass criterion: within-region ρ < 0 with p < 0.05 for the primary endpoint's metric.
  - Pilot: p50 ρ −0.50 (p = 0.018) and gs −0.65 (p = 0.001). Both pass.
  - Unchanged by the salt-edge fix and in all 30 sensitivity runs: −0.50 to −0.61 (p50) and
    −0.65 to −0.70 (gs).
- Within each region the wells share one control, so changing the control shifts every well
  equally. The calibration therefore validates the metric, not the control choice.
- The wells measure the porewater salinity *level* in 2015–18, while the primary endpoint is a
  *trend*. The calibration supports the metric, not the trend directly. Say so in the paper.

### 5.2 Held-out HU4s (predictive check; Decision 5, accepted: descriptive)
- Predicts 1996–2021 swamp loss from setting, with and without phenometrics, cross-validated by
  leaving out whole HU4s.
- Pilot: AUC 0.61 / 0.62. This is reported descriptively, with no pass/fail threshold.

---

### 5.3 Measured salinity on the analysed rivers (implemented, `pipeline/01g_salinity_evidence.py`)

Sources: the Water Quality Portal (USGS NWIS + EPA WQX/STORET), `Salinity` and `Specific
conductance` from 1990 on, per HUC8 of the sampled rivers, plus the state and federal
monitoring networks below; conductance → salinity by PSS-78.
- Stations: surface channel water only (River/Stream, Stream, Estuary, Canal, Ocean); wells,
  springs, lakes and reservoirs are dropped (they stretched salt reaches 75–200 km upstream in
  the first pass). ≥ 3 results per station. Snapped to the network within 500 m.
- *substantiated*: a station ≤ 10 channel-km above the edge has p90 ≥ 0.5 ppt;
  *fresh_measured*: stations there, none that salty; *no_data*: none there.
- Measured salt reach: walking upstream over stations with ≥ 10 results, the farthest with
  p90 ≥ **2 ppt** (`--reach-ppt 2`) before two consecutive fresh (p90 < 0.5 ppt) ones.
  `ctrl_limit_km` = reach + 5 km. The 0.5 ppt limit still decides *substantiated*; for the reach
  it is too loose, because 0.5–2 ppt p90 (about 1,000–3,500 µS/cm) is within hard fresh water
  on the Texas coastal plain (review: `docs/figures/salinity_override_candidates.png`,
  `docs/tables/salinity/override_review.csv`).
- Overrides accepted from that review (`config/river_overrides.csv`): Neches +35 km (kept;
  wells), Calcasieu Ship Channel +32, East Bay Bayou +28 (drought pulses; weakest), Buffalo
  Bayou / Houston Ship Channel +21, Bayou Sale (Terrebonne) +16. Rejected: Cedar, New, Chocolate,
  Halls, East Fork Double bayous and Clear Creek (salt ≤ 10 km or only hard fresh water).
- Pilot: 2,158 stations (215,508 results; TCEQ, Louisiana DEQ, Suwannee River WMD, USGS, FDEP,
  NPS) on the sample rivers. The Neches reach (35.2 km) matches its hand-set override (+35 km).
  Lower Atchafalaya has no station in its exposed reach and so no exposed pixels.
- Outputs: `data/salinity/river_evidence.csv`, `stations.csv`, `override_candidates.csv`
  (12 rivers with salt measured > 10 km above the edge, to review for `river_overrides.csv`).
- Other sources pooled with WQP (`pipeline/01h_salinity_sources.py`, station summaries in
  `data/salinity/sources/<source>.csv`; continuous records reduced to daily means, so n counts
  days):

  | Source | What | Coast | Stations (≥ 10 results / days) |
  |---|---|---|---|
  | CRMS (Louisiana CPRA, CIMS full-table exports) | hourly sondes + discrete surface water; porewater kept separately (`crms_porewater.csv`, context only) | Gulf | 580 |
  | NOAA CO-OPS | conductivity at tide/PORTS stations | Gulf, Atlantic | 22 |
  | USGS NWIS daily values (00480, 00095) | continuous sondes | all | 630 |
  | TWDB Water Data for Texas | coastal datasondes (TWDB, LCRA and partners) | Gulf | 126 |
  | CDEC (California DWR) | EC sensors ≤ 50 ft elevation (Delta, Bay, coast) | Pacific | 164 |
  | CEDEN (California Water Boards, data.ca.gov) | discrete salinity / specific conductivity | Pacific | 1,156 |
  | IOOS ERDDAP (CeNCOOS, SCCOOS, NANOOS) | fixed-station salinity, server-side daily means | Pacific | 120 |

  Counts are stations in the coastal frame (`docs/tables/salinity/inventory_by_source.csv`).
  Pacific stations are inventoried (`docs/figures/salinity_stations_pacific.png`; 5,091 stations
  in all 9 Pacific HU4s, WQP included) but not yet matched to rivers: the Pacific has no NHDPlus
  salt tables or sample tiles yet.
- **Groundwater context** (`pipeline/01i_groundwater_salinity.py`; reported, not used to classify):
  USGS wells (WQP providers=NWIS, siteType=Well; salinity, conductance, or chloride at the
  seawater ratio, flagged) with full history, 1907–2023; 5,983 wells in the pilot HUC8s, 3,436
  within 2 km of a sampled river, 1,139 ≤ 100 ft deep. Per river: shallow-well median / p90,
  share ≥ 0.5 and ≥ 2 ppt, brackish-groundwater reach, pre-1990 vs 1990+ medians
  (`docs/tables/salinity/river_groundwater.csv`, `docs/figures/salinity_groundwater_rivers.png`).
  Pilot: brackish shallow groundwater beside Bayou Cutler (median 2.9 ppt; to 37 channel-km) and
  Four Mile Cutoff (to 32 km); fresh beside the Neches, Suwannee and Weeks Bay. Most shallow-well
  records are pre-1990, so this is historical context, not a current state.
- Not used: NERRS SWMP (project decision); Washington Ecology EIM (form-only export, refuses
  scripted access); WQP for Atlantic HUC8s outside the pilot (fetched per sampled HUC8 at scale).
- Pooling changes the pilot evidence little: 237 CRMS and 39 continuous stations land on the
  sampled rivers; New Pass (Atchafalaya delta) becomes fresh_measured; the Lower Atchafalaya
  stays no_data in its exposed reach (all stations from 14 km up read p90 0.2 ppt).

## 6. Sensitivity analyses (fixed list)

| # | Analysis | Pilot status |
|---|---|---|
| 1 | Pixel-sample seeds 0 / 1 / 2 | done (all runs) |
| 2 | Loss zone at 1 / 5 / 10 km × all / natural / anthropogenic loss | done (`docs/run_inputs/sensitivity.sh`, `ctrl_salt5.sh`; summary `stats/09_sensitivity_summary.py`) |
| 3 | Exposure thresholds: exposed ≤ 5 / 10 / 15 km × control ≥ 25 / 40 km | to do |
| 4 | Straight-line control rule 2 / 5 / 10 km | to do (5 vs none done) |
| 5 | Elevation-based classes (`--control-by elev`) | to do |
| 6 | Snap distance 1500 vs 3000 m | to do |
| 7 | Epoch scheme: four decades vs two 20-year halves | to do |
| 8 | Stable PFO only vs labels 0–3 | to do |
| 9 | Without the per-river overrides | to do |
| 10 | Survey-weighted vs unweighted fit | scaled run only |
| 11 | Leave-one-HU4-out influence on the fixed effect | scaled run only |
| 12 | Salinity-evidence rule: substantiated / not measured fresh / none | done (`docs/run_inputs/drainage.sh`) |
| 13 | Drainage assignment: catchment vs nearest flowline; inland drop on / off | catchment vs nearest done (`runs/v1/sensitivity_predrain`); inland off to do |

Each analysis is reported as the Δ estimate and its 95% CI, next to the primary estimate.

---

## 7. QC gates

The pipeline stops with a message if any gate fails. Gates are written by each step to
`runs/<run>/qc/<step>.json`; step 04 currently writes `<stats>/qc_04.json`.

| After step | Gate | Status |
|---|---|---|
| 01f | every coastal HU4 in the frame has a salt table (`load_flowlines` raises if only some do) | implemented |
| 01c / 01b | every sampled river has ≥ 1 exposed and ≥ 1 control tile; control tiles ≥ 5 km from the edge | to do |
| 02 | every listed tile has all epochs; per tile, failed COG reads (403 etc.) < 5% of scenes; ≥ `min_obs` per epoch for ≥ 80% of PFO pixels | to do |
| 03 | tile ids processed == union of the tile lists given; pixels per tile within 10% of `n_per_tile` | to do |
| 04 | wells with median > 2 ppt never control; no region with wells and zero exposed pixels (exits 3 in channel mode) | implemented |
| 04 | rivers with `outlet_salt_km` > 2 km listed; control candidates < 5 km from the edge removed and listed | implemented (review only) |
| 04 | inland-draining pixels dropped and listed; salinity evidence per river and `snap_method` counts in `qc_04.json` | implemented |
| 04 | per river, exposed and control counts ≥ the §2.4 minimums; failing rivers listed, not silently dropped | to do |
| 05 | each analysable river's HUC8 has environment rows for every predictor | to do |
| model | convergence and no singular fit on the primary model; residual variogram range reported | to do |

---

## 8. Configuration and reproducibility

All thresholds go in one file, `config/workflow.yaml`, read by every step. The CLI flags stay,
but their defaults come from the config:

```yaml
version: workflow-v1
pixels:    {ccap_base: 1996, ccap_end: 2021, keep_labels: [0, 1, 2, 3], min_obs: 20}
salt_edge: {estuarine_classes: [16, 17, 18, 23], min_patch_px: 10, coastline: tiger_l4150,
            overrides: config/river_overrides.csv}
snap:      {max_snap_m: 1500}
classes:   {by: channel, exposed_max_km: 10, ctrl_min_km: 25, ctrl_q: 0.75,
            ctrl_min_salt_km: 5, exposed_max_elev: 1.5, ctrl_min_elev: 2.0}
zone:      {min_patch_px: 4, max_salt_km: 20, buffer_m: [1000, 5000, 10000],
            ctrl_min_loss_m: 2000, loss_types: [all, natural, anthropogenic],
            anthropogenic_classes: [2, 3, 4, 5, 6, 7]}
seeds:     [0, 1, 2]   # step 03 pixel draw (per tile); steps 04/05 use seed + 1
units:     {min_exposed_px: 300, min_ctrl_px: 300, min_river_km: 40, max_outlet_salt_km: 25}
sampling:  {rivers_per_stratum: 2, size_strata: 3, per_river: 2, per_group: 3, seed: 1}
extract:   {n_per_tile: 500, min_spacing_m: 1000}
epochs:    [1986-1995, 1996-2005, 2006-2015, 2016-2025]
model:     {primary: slope_p50, bootstrap: 999, fdr: BH}
```

- The run directory records the config hash, the git commit and the tile lists used.
- Tile lists in `docs/run_inputs/` are never regenerated for a published run, because NHD
  versions change.

---

## 9. Pipeline order (frozen)

| # | Step | Scope | Output |
|---|---|---|---|
| 1 | `01f_salt_edge.py` | whole coast (edge masks); per coastal HU4 (salt tables) | `data/salt_edge/`, `data/nhdplus/salt_<hu4>.parquet` |
| 2 | `01e_exposed_zone.py --salt-edge` | whole coast | loss patches, zone rasters (sensitivity only) |
| 3 | `01c_coastal_rivers.py` | all coastal HU4s | river frame (§3.1) |
| 4 | `01d_sample_rivers.py` (new) | frame | sampled rivers and weights |
| 5 | `01c` / `01b` | sampled rivers | exposed and control tile lists; QC gate |
| 6 | `02_phenometrics.py` | tiles | epoch phenometrics; QC gate |
| 7 | `03_extract.py --salt-edge` then `03b_tag_exposed_zone.py`, for seeds 0–2 | tiles | pixel tables; QC gate |
| 8 | `04_river_controls.R` | pixels | classes, units, `qc_04.json`; QC gate |
| 9 | `05_environment.py` | river HUC8s | drivers |
| 10 | `08_mixed_model.R` (new) | pixels | primary, drivers, secondary, sensitivity (§4, §6) |
| 11 | `06c_wells_calibration_figure.R`, held-out AUC | wells, pixels | validation (§5) |
| 12 | `05_manuscript_summary.R`, `09_sensitivity_summary.py` | all | tables, figures, results page |

---

## 10. What changes from the current code

| Area | Now (pilot) | Spec | Status |
|---|---|---|---|
| Distance reference | salt-water edge + overrides | same | done |
| Control rule | channel ≥ 25 km + 5 km straight line | same | done |
| Pixel seeds | per tile, 3 seeds | same | done |
| Headline result | count of 9 hypotheses passed per unit | one fixed effect, Δ trend (§4.1) | to do (`08_mixed_model.R`) |
| Unit | control unit (river or HUC6 pool) | river nested in HU4 | to do (step 04) |
| Unit selection | well rivers + top LA/TX rivers | stratified random draw (§3) | to do (`01d_sample_rivers.py`) |
| Drivers | single-predictor tests | interactions in the mixed model | to do |
| Wells | source of units and calibration | external validation only | at scale |
| Snap distance | 3000 m in 03, 1500 m filter in 04 | 1500 m everywhere | to do |
| Thresholds | CLI defaults spread across scripts | `config/workflow.yaml` | to do |
| QC | three gates in 04 | gates after each step (§7) | partly done |

---

## 11. Decisions (accepted defaults, 9 Dec 2026)

1. Primary endpoint: trend in median EVI, exposed minus control.
2. Exposure: channel distance to the salt-water edge (exposed ≤ 10 km, control ≥ 25 km and
   ≥ 5 km straight line), with per-river salinity overrides. The loss zone and elevation classes
   are sensitivity runs.
3. Sample: 2 rivers per HU4 × size stratum (about 750 tiles).
4. Drivers: sea-level trend, discharge trend, drought index, tidal range, navigation channel.
5. AUC: descriptive only.

---

## 12. Scaling plan

### 12.1 What the pilot taught

Each problem below was found on the pilot and would have been systematic at full scale.

| Problem | Where seen | Fix in the workflow | Residual risk at scale |
|---|---|---|---|
| Open coastline used as the salt reference; estuaries ignored | Neches, Barataria (wells 48–71 km "inland") | salt-water edge from C-CAP 1996 estuarine classes (§2.2) | estuarine marsh that C-CAP maps as palustrine (as on the Neches) still needs overrides |
| Pixel snapped to a fresh, leveed main stem beside brackish marsh | lower Mississippi, Atchafalaya | 5 km straight-line control rule (§2.3) | some backswamp is still assigned to the wrong river; HU12-constrained snapping is the full fix |
| Networks that end short of the edge (sinks, fresh lakes, gaps) | Florida karst, Louisiana marsh, Texas bays (229 rivers) | review list; inland termini (> 25 km) excluded from the frame | the 2–25 km cases overstate distance, which is conservative for exposed pixels; the 5 km rule protects controls |
| One random stream shared by all tiles | Suwannee H3C flipped when tiles were added | per-tile seed, 3 seeds (§4.1) | none |
| Tiles silently dropped from extraction | 21 tiles on 9 Dec | step 03 gate (§7) | gate still to code |
| Loss zone leaves few controls | 10–16 units against 22; none on Bayou Cutler | loss zone kept as a sensitivity run | none for the primary analysis |
| HUC6 control pools | 318 small networks on HUC6 fallback | per-river control tiles in the draw (§3.4) | needs step 04 to group by river |

### 12.2 Coverage now and still needed

| Input | Pilot | Full coast | Work |
|---|---|---|---|
| Salt-water edge masks | 10,459 tiles (whole coast) | done | none |
| Loss patches and zones | whole coast (01e, about 18 min) | done | none |
| NHDPlus HR + salt tables | 9 HU4s (0311–0312, 0807–0809, 1201–1204) | every HU4 with a coastal outlet (New England 01, Mid-Atlantic 02, South Atlantic–Gulf 03, Lower Mississippi 08, Texas Gulf 12) | download each HU4's NHDPlus HR package and run 01f; minutes per HU4 |
| River frame (01c) | pilot HU4s only | all coastal HU4s | cheap, no Landsat |
| Landsat phenometrics (02) | 125 tiles | about 750 tiles in the draw | about 30 min per tile per task with 4 tasks, so about 4 days |
| Extraction + stats (03–06c, 3 seeds × 10 settings) | about 30 min | about 6× the pilot | hours |
| Overrides | 1 river (Neches) | evidence-based, coast-wide | see §12.3 |
| Wells | 26 (FL, LA, TX) | no Atlantic wells | see §12.3 |

### 12.3 Before the full run

1. **Code** (§10): `01d_sample_rivers.py`, river-level units in step 04, `08_mixed_model.R`,
   the config reader and the remaining QC gates. Then run the frozen workflow on the pilot and
   compare it with §0.
2. **Salt tables** for all coastal HU4s (01f), then the frame (01c). Check the frame's review
   list per HU4 before the draw: share of rivers with `outlet_salt_km` > 2 km, and where they
   are.
3. **Override candidates** come from data, not judgement:
   - USGS specific-conductance and salinity gauges (NWIS);
   - CRMS stations (Louisiana);
   - any other porewater sets.

   A river gets an override when a gauge with a median above 2 ppt sits upstream of the C-CAP
   edge. Each override is a row with its source, and a sensitivity run drops them all (§6 #9).
4. **Atlantic validation.** The wells cover only Florida, Louisiana and Texas. Before claiming
   coast-wide calibration, add Atlantic porewater or groundwater salinity data, or state that the
   calibration is Gulf-only.
5. **Draw, then Landsat.** Run the draw with a fixed seed, build the tile lists, freeze them in
   `docs/run_inputs/`, and only then start step 02. About 4 days of Landsat is the longest step
   and the one to avoid repeating.
