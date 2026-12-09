#!/usr/bin/env Rscript
# Step 4: river-control statistics for the basin-scale CFS analysis.
#
# Replaces the hand-picked upstream/downstream pairs of White & Kaplan (2021)
# with controls assigned automatically within each river.
#
# --control-by channel (default when NHDPlus columns are present):
#   basin    = NHDPlus HR river system (distributaries merged), falling back to
#              the HUC6 pool when a river has < --min-n control pixels
#   control  = persistent swamp (C-CAP PFO in 1996 AND 2021) at or beyond the
#              river's upper quartile of along-channel distance to the coast
#              and >= --ctrl-min-km km upstream
#   exposed  = swamp <= --exposed-max-km km upstream of the coast
#              --exposed-cover persistent (default): only swamp still PFO in 2021, as for controls;
#              converted: only PFO -> scrub-shrub / marsh / water by 2021; all: either
#   pixels farther than --max-snap-m from any flowline are dropped (not
#   floodplain swamp)
# --control-by elevation:
#   basin    = HUC8 (HUC6 fallback)
#   control  = persistent swamp at or above the basin's upper-quartile
#              elevation (and >= --ctrl-min-elev m) and median distance to coast
#   exposed  = swamp <= --exposed-max-elev m (NAVD88)
# --control-by zone (needs 03b_tag_exposed_zone.py):
#   basin and control as for channel, but controls must also lie more than
#   --ctrl-min-loss-m from any coastal swamp-loss patch (01e_exposed_zone.py)
#   exposed  = swamp within --zone-buffer-m of a coastal loss patch (C-CAP 1996
#              PFO that is another class in 2021), whatever its channel distance
# others = intermediate; used in the continuous models only
#
# Then, per basin:
#   * the nine 2021 hypotheses, re-expressed with the per-pixel phenometrics
#     (H1A/B median & distribution, H2A/B/C trends, H3A-D seasonal metrics),
#     with effect sizes and a Table-3-style summary of support across basins
#   * metrics as departures from the basin's control (delta = value - control
#     median), modelled along the exposure gradient with mgcv GAMs
#   * early warning: do 1986-95 departures predict 1996->2021 swamp loss?
#   * calibration of the departures against measured well salinity
#
# Inputs (from pipeline/03_extract.py):
#   <run>/cfs_samples.parquet  (or cfs_samples.csv.gz if arrow is missing)
#   <run>/wells_phenometrics.csv (optional)
#
# Usage:
#   Rscript stats/04_river_controls.R --run runs/v1 [--out runs/v1/stats]
#       [--control-by channel|elevation] [--ctrl-q 0.75]
#       [--ctrl-min-km 25] [--exposed-max-km 10] [--max-snap-m 1500]
#       [--ctrl-min-elev 2] [--exposed-max-elev 1.5]
#       [--zone-buffer-m 1000] [--ctrl-min-loss-m 2000]   (zone mode)
#       [--zone-loss all|natural|anthropogenic]           (zone mode)
#       [--min-n 30] [--n-test 200] [--alpha 0.05] [--seed 1]
#
# Packages: dplyr, tidyr, mgcv, ggplot2 (arrow optional).

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(mgcv)
  library(ggplot2)
})

# ------------------------------------------------------------------ options
parse_args <- function(argv) {
  opt <- list(run = NULL, out = NULL, control_by = NULL, ctrl_min_elev = 2, ctrl_q = 0.75,
              exposed_max_elev = 1.5, ctrl_min_km = 25, exposed_max_km = 10,
              max_snap_m = 1500, ctrl_min_salt_km = 5, zone_buffer_m = 1000, ctrl_min_loss_m = 2000, zone_loss = "all", overrides = "config/river_overrides.csv", drop_inland = 1, evidence = "data/salinity/river_evidence.csv", require_evidence = "substantiated", exposed_cover = "persistent", qc_strict = NA, min_n = 30, n_test = 200, alpha = 0.05, seed = 1)
  i <- 1
  while (i <= length(argv)) {
    key <- gsub("-", "_", sub("^--", "", argv[i]))
    if (!key %in% names(opt)) stop("unknown option ", argv[i])
    val <- argv[i + 1]
    opt[[key]] <- if (key %in% c("run", "out", "control_by", "zone_loss", "overrides", "evidence", "require_evidence", "exposed_cover")) val else as.numeric(val)
    i <- i + 2
  }
  if (is.null(opt$run)) stop("--run is required")
  if (is.null(opt$out)) opt$out <- file.path(opt$run, "stats")
  opt
}
opt <- parse_args(commandArgs(trailingOnly = TRUE))
dir.create(opt$out, showWarnings = FALSE, recursive = TRUE)
set.seed(opt$seed)
say <- function(...) cat(sprintf(...), "\n", sep = "")

METRICS <- c("p10", "p25", "p50", "p75", "p90", "iqr", "slope", "mean", "amp",
             "peak_doy", "gs", "ds", "gs_ds", "rmse", "nobs")
DELTA <- c("p50", "gs", "ds", "gs_ds", "amp", "iqr", "peak_doy")

# ------------------------------------------------------------------ load
read_samples <- function(run) {
  pq <- file.path(run, "cfs_samples.parquet")
  cs <- file.path(run, "cfs_samples.csv.gz")
  if (file.exists(pq) && requireNamespace("arrow", quietly = TRUE)) {
    as.data.frame(arrow::read_parquet(pq))
  } else if (file.exists(cs)) {
    read.csv(cs, colClasses = c(huc8 = "character", river_id = "character"))
  } else stop("no cfs_samples.parquet (with arrow) or cfs_samples.csv.gz in ", run)
}

to_long <- function(d) {
  # metric_YYYY_YYYY columns -> one row per pixel x epoch
  pat <- paste0("^(", paste(METRICS, collapse = "|"), ")_(\\d{4})_(\\d{4})$")
  d %>%
    pivot_longer(matches(pat), names_to = c(".value", "y0", "y1"), names_pattern = pat) %>%
    mutate(epoch = paste0(y0, "-", y1), y0 = as.integer(y0)) %>%
    filter(is.finite(p50))
}

raw <- read_samples(opt$run)
need <- c("huc8", "elev_m", "dist_coast_m", "ccap_label")
miss <- setdiff(need, names(raw))
if (length(miss)) stop("samples lack ", paste(miss, collapse = ", "),
                       "; run 03_extract.py with --dem, --shoreline and --huc8")
raw <- raw %>%
  mutate(huc8 = sprintf("%08s", as.character(huc8)), huc8 = gsub(" ", "0", huc8),
         huc6 = substr(huc8, 1, 6), huc2 = substr(huc8, 1, 2),
         pid = row_number(), dist_coast_km = dist_coast_m / 1000) %>%
  # keep swamp that persisted or was lost to scrub-shrub / marsh / water;
  # drop conversion to development/agriculture (label 4: not SWI)
  filter(!is.na(huc8), is.finite(elev_m), is.finite(dist_coast_m), ccap_label %in% 0:3)
has_nhd <- all(c("channel_km", "river_id", "snap_m") %in% names(raw))
if (is.null(opt$control_by)) opt$control_by <- if (has_nhd) "channel" else "elevation"
chan <- opt$control_by %in% c("channel", "zone")
if (chan && !has_nhd) stop("--control-by ", opt$control_by, " needs 03_extract.py --nhd")
if (opt$control_by == "zone") {
  if (!"dist_loss_m" %in% names(raw)) stop("--control-by zone needs pipeline/03b_tag_exposed_zone.py")
  # exposed: near loss of the chosen type; controls: far from loss of any type, and
  # never closer than the exposed buffer
  zcol <- if (opt$zone_loss == "all") "dist_loss_m" else paste0("dist_loss_", opt$zone_loss, "_m")
  if (!zcol %in% names(raw)) stop("samples lack ", zcol, "; rerun 01e and 03b")
  ctrl_gap <- max(opt$ctrl_min_loss_m, opt$zone_buffer_m)
  raw <- raw %>% mutate(near_loss = is.finite(.data[[zcol]]) & .data[[zcol]] <= opt$zone_buffer_m,
                        far_loss = !is.finite(dist_loss_m) | dist_loss_m > ctrl_gap)
  say("zone mode: exposed = within %g m of coastal %s loss; controls > %g m from any loss",
      opt$zone_buffer_m, opt$zone_loss, ctrl_gap)
}
if (chan) {
  n0 <- nrow(raw)
  raw <- raw %>%
    filter(is.finite(channel_km), is.finite(snap_m), snap_m <= opt$max_snap_m,
           !is.na(river_id), river_id != "") %>%
    mutate(basin1 = paste0("R", river_id), dmet = channel_km)
  # per-river salt-limit overrides: the salt-water edge moves salt_limit_km upstream on rivers
  # where measured salinity reaches beyond the C-CAP estuarine edge (config/river_overrides.csv)
  ovr <- if (!is.null(opt$overrides) && nzchar(opt$overrides) && file.exists(opt$overrides))
    read.csv(opt$overrides, colClasses = c(river_id = "character")) else NULL
  apply_ovr <- function(d) {
    d$salt_limit_km <- 0
    if (!is.null(ovr) && nrow(ovr)) {
      k <- match(d$river_id, ovr$river_id)
      d$salt_limit_km[!is.na(k)] <- ovr$salt_limit_km[k[!is.na(k)]]
    }
    d$channel_km_edge <- d$channel_km
    d$dmet <- pmax(d$channel_km - d$salt_limit_km, 0)
    d
  }
  raw <- apply_ovr(raw)
  if (!is.null(ovr)) say("salt-limit overrides: %s", paste(sprintf("%s +%g km (%d px)", ovr$river_name,
      ovr$salt_limit_km, sapply(ovr$river_id, function(r) sum(raw$river_id == r))), collapse = "; "))
  if ("snap_method" %in% names(raw))
    say("drainage assignment: %s", paste(sprintf("%s %d", names(table(raw$snap_method)),
        table(raw$snap_method)), collapse = ", "))
  # pixels on networks whose outlet reaches neither the salt-water edge nor coastal water
  # (pipeline/01f_salt_edge.py outlet_class) cannot be salt-exposed and make poor controls
  inland_drop <- NULL
  if (opt$drop_inland > 0 && "drain" %in% names(raw)) {
    inland_drop <- raw %>% filter(drain == "inland") %>% group_by(river_id, river_name) %>%
      summarise(n = n(), median_channel_km = median(channel_km), .groups = "drop") %>% arrange(desc(n))
    raw <- raw %>% filter(is.na(drain) | drain != "inland")
    say("dropped %d pixels on %d inland-draining networks", sum(inland_drop$n), nrow(inland_drop))
  }
  # measured salinity (pipeline/01g_salinity_evidence.py, WQP): exposed pixels only on rivers
  # with salinity substantiated in the exposed reach; controls beyond the measured salt reach
  ev <- if (nzchar(opt$evidence) && file.exists(opt$evidence))
    read.csv(opt$evidence, colClasses = c(river_id = "character")) else NULL
  raw$evidence <- "no_data"; raw$ctrl_limit_km <- 0
  if (!is.null(ev)) {
    k <- match(raw$river_id, ev$river_id)
    raw$evidence[!is.na(k)] <- ev$evidence[k[!is.na(k)]]
    lim <- ev$ctrl_limit_km[k]; lim[!is.finite(lim)] <- 0
    raw$ctrl_limit_km <- lim
    say("salinity evidence (%s): %s", opt$evidence, paste(sprintf("%s %d px", names(table(raw$evidence)),
        table(raw$evidence)), collapse = ", "))
  }
  raw$ev_ok <- switch(opt$require_evidence,
                      substantiated = raw$evidence == "substantiated",
                      not_fresh = raw$evidence != "fresh_measured",
                      none = TRUE, stop("--require-evidence substantiated|not_fresh|none"))
  say("exposed pixels require salinity evidence: %s", opt$require_evidence)
  if ("channel_ref" %in% names(raw))
    say("channel distance measured to: %s", paste(names(table(raw$channel_ref)), collapse = ", "))
  say("channel mode: kept %d of %d pixels within %g m of an NHDPlus flowline",
      nrow(raw), n0, opt$max_snap_m)
} else {
  raw <- raw %>% mutate(basin1 = huc8, dmet = dist_coast_km)
}
raw <- raw %>% mutate(ldist = log1p(dmet))
if (!"river_name" %in% names(raw)) raw$river_name <- NA_character_
say("%d sample pixels in %d %s basins (%d HUC8s) after filtering", nrow(raw),
    n_distinct(raw$basin1), opt$control_by, n_distinct(raw$huc8))

# ------------------------------------------------------------------ controls
# Controls must also lie >= ctrl_min_salt_km in a straight line from the salt-water edge:
# channel distance along a fresh, leveed main stem (e.g. the lower Mississippi) can be large
# for backslope forest that borders brackish marsh (docs/figures/qc04_review_map.png).
has_salt <- chan && "dist_salt_m" %in% names(raw)
raw <- raw %>% mutate(far_salt = if (has_salt)
  !is.finite(dist_salt_m) | dist_salt_m >= opt$ctrl_min_salt_km * 1000 else TRUE)
if (chan) raw <- raw %>% mutate(far_salt = far_salt & channel_km_edge >= ctrl_limit_km)
if (!chan) raw$ev_ok <- TRUE
if (has_salt) say("controls also >= %g km straight-line from the salt-water edge", opt$ctrl_min_salt_km)
ctrl_flag <- function(px, level) {
  g <- px %>% group_by(.data[[level]])
  g <- if (chan) {
    # upstream reaches of the same river network
    g %>% mutate(thr = max(opt$ctrl_min_km, quantile(dmet, opt$ctrl_q, na.rm = TRUE)),
                 flag = ccap_label == 0 & dmet >= thr & far_salt &
                   (if (opt$control_by == "zone") far_loss else TRUE))
  } else {
    g %>% mutate(thr = max(opt$ctrl_min_elev, quantile(elev_m, opt$ctrl_q, na.rm = TRUE)),
                 flag = ccap_label == 0 & elev_m >= thr &
                   dist_coast_m >= median(dist_coast_m, na.rm = TRUE))
  }
  g %>% ungroup() %>% select(pid, flag, thr)
}
f1 <- ctrl_flag(raw, "basin1") %>% rename(ctrl1 = flag, thr1 = thr)
f6 <- ctrl_flag(raw, "huc6") %>% rename(ctrl6 = flag, thr6 = thr)
px <- raw %>% left_join(f1, by = "pid") %>% left_join(f6, by = "pid")
lvl1 <- if (chan) "river" else "HUC8"

# control unit for each basin: itself if it has enough controls, else the
# HUC6 pool (controls may then come from neighbouring rivers / HUC8s).
# A river spanning HUC6s takes the HUC6 holding most of its pixels.
n1 <- px %>% group_by(basin1) %>%
  summarise(n1 = sum(ctrl1), huc6_main = names(which.max(table(huc6))), .groups = "drop")
n6 <- px %>% group_by(huc6) %>% summarise(n6 = sum(ctrl6), .groups = "drop")
unit_of <- n1 %>%
  left_join(n6, by = c("huc6_main" = "huc6")) %>%
  mutate(ctrl_scale = case_when(n1 >= opt$min_n ~ lvl1, n6 >= opt$min_n ~ "HUC6",
                                TRUE ~ "none"),
         ctrl_unit = ifelse(ctrl_scale == "HUC6", paste0("H6:", huc6_main), basin1))
px <- px %>%
  left_join(unit_of %>% select(basin1, huc6_main, ctrl_scale, ctrl_unit), by = "basin1") %>%
  mutate(thr = ifelse(ctrl_scale == "HUC6", thr6, thr1),
         is_ctrl = ifelse(ctrl_scale == "HUC6", ctrl6, ctrl1),
         exposed = switch(opt$control_by, zone = near_loss & ev_ok,
                          channel = dmet <= opt$exposed_max_km & ev_ok,
                          elev_m <= opt$exposed_max_elev),
         exposed = exposed & switch(opt$exposed_cover, persistent = ccap_label == 0,
                                    converted = ccap_label %in% 1:3, all = TRUE,
                                    stop("--exposed-cover must be persistent, converted or all")),
         group = case_when(is_ctrl ~ "control", exposed ~ "exposed", TRUE ~ "intermediate"))
say("exposed land cover: %s (persistent = C-CAP PFO 1996 and 2021; converted = PFO 1996 -> scrub-shrub, marsh or water 2021; all = either)", opt$exposed_cover)

# control pixels of a unit (basin1 units or "H6:" pools)
ctrl_rows <- function(d, u) {
  if (startsWith(u, "H6:")) d$ctrl6 & d$huc6 == substring(u, 4) else d$ctrl1 & d$basin1 == u
}

ctrl_table <- px %>%
  group_by(basin1, ctrl_scale, ctrl_unit) %>%
  summarise(river_name = first(river_name), huc8 = names(which.max(table(huc8))),
            huc6 = first(huc6_main),
            name = if ("name" %in% names(px)) first(name) else NA_character_,
            n = n(), n_exposed = sum(group == "exposed"),
            ctrl_threshold = first(thr),
            median_dmet = median(dmet), max_dmet = max(dmet),
            median_elev_m = median(elev_m), lost_frac = mean(ccap_label > 0),
            .groups = "drop") %>%
  left_join(n1 %>% select(basin1, n1), by = "basin1") %>% left_join(n6, by = "huc6") %>%
  mutate(n_control = ifelse(ctrl_scale == "HUC6", n6, ifelse(ctrl_scale == lvl1, n1, 0L)),
         threshold_units = ifelse(chan, "channel_km", "elev_m")) %>%
  select(-n1, -n6)
write.csv(ctrl_table, file.path(opt$out, "control_assignment.csv"), row.names = FALSE)
say("controls (%s): %d basins on own %s, %d on HUC6 fallback, %d without controls",
    opt$control_by, sum(ctrl_table$ctrl_scale == lvl1), lvl1,
    sum(ctrl_table$ctrl_scale == "HUC6"), sum(ctrl_table$ctrl_scale == "none"))

# ------------------------------------------------------------------ deltas
long_all <- to_long(px)
ref <- function(flag, level) {
  long_all %>%
    filter(.data[[flag]]) %>%
    group_by(ctrl_unit = .data[[level]], epoch) %>%
    summarise(across(all_of(DELTA), ~ median(.x, na.rm = TRUE), .names = "ctrl_{.col}"),
              .groups = "drop")
}
ctrl_ref <- bind_rows(ref("ctrl1", "basin1"),
                      ref("ctrl6", "huc6") %>% mutate(ctrl_unit = paste0("H6:", ctrl_unit)))
long <- long_all %>%
  filter(ctrl_scale != "none") %>%
  left_join(ctrl_ref, by = c("ctrl_unit", "epoch"))
for (m in DELTA) long[[paste0("d_", m)]] <- long[[m]] - long[[paste0("ctrl_", m)]]
epochs <- sort(unique(long$epoch))
first_ep <- epochs[1]
last_ep <- epochs[length(epochs)]
say("epochs: %s", paste(epochs, collapse = ", "))

# ------------------------------------------------------------------ hypotheses
# rank-biserial effect size: P(x > y) - P(x < y) in [-1, 1]
rb <- function(x, y) {
  if (length(x) < 2 || length(y) < 2) return(NA_real_)
  w <- suppressWarnings(wilcox.test(x, y, exact = FALSE))$statistic
  unname(2 * w / (length(x) * length(y)) - 1)
}
thin <- function(v) if (length(v) > opt$n_test) sample(v, opt$n_test) else v
two <- function(x, y, alt) {
  x <- thin(x[is.finite(x)]); y <- thin(y[is.finite(y)])
  if (length(x) < 5 || length(y) < 5) return(c(p = NA, eff = NA, nx = length(x), ny = length(y)))
  p <- suppressWarnings(wilcox.test(x, y, alternative = alt, exact = FALSE))$p.value
  c(p = p, eff = rb(x, y), nx = length(x), ny = length(y))
}
one <- function(x, alt) {
  x <- thin(x[is.finite(x)])
  if (length(x) < 5) return(c(p = NA, eff = NA, nx = length(x), ny = NA))
  p <- suppressWarnings(wilcox.test(x, mu = 0, alternative = alt, exact = FALSE))$p.value
  c(p = p, eff = unname(median(x)), nx = length(x), ny = NA)
}
ks <- function(x, y) {
  x <- thin(x[is.finite(x)]); y <- thin(y[is.finite(y)])
  if (length(x) < 5 || length(y) < 5) return(c(p = NA, eff = NA, nx = length(x), ny = length(y)))
  k <- suppressWarnings(ks.test(x, y))
  c(p = k$p.value, eff = unname(k$statistic), nx = length(x), ny = length(y))
}

# per-pixel change from first to last epoch (for H2B, H2C, H3D)
chg <- long_all %>%
  filter(epoch %in% c(first_ep, last_ep)) %>%
  left_join(ctrl_ref, by = c("ctrl_unit", "epoch")) %>%
  mutate(d_p50 = p50 - ctrl_p50) %>%
  select(pid, basin1, huc6, ctrl1, ctrl6, ctrl_unit, group, epoch, d_p50, p50, gs_ds) %>%
  pivot_wider(names_from = epoch, values_from = c(d_p50, p50, gs_ds)) %>%
  mutate(ch_d_p50 = .data[[paste0("d_p50_", last_ep)]] - .data[[paste0("d_p50_", first_ep)]],
         ch_p50 = .data[[paste0("p50_", last_ep)]] - .data[[paste0("p50_", first_ep)]],
         ch_gs_ds = .data[[paste0("gs_ds_", last_ep)]] - .data[[paste0("gs_ds_", first_ep)]])
last_all <- long_all %>% filter(epoch == last_ep)

test_unit <- function(u) {
  # exposed pixels: those of the HUC8s assigned to unit u; controls: u's pool
  L <- last_all
  C <- chg
  e <- L$ctrl_unit == u & L$group == "exposed"; k <- ctrl_rows(L, u)
  ce <- C$ctrl_unit == u & C$group == "exposed"; ck <- ctrl_rows(C, u)
  res <- rbind(
    H1A = two(L$p50[e], L$p50[k], "less"),       # median EVI lower downstream
    H1B = ks(L$p50[e], L$p50[k]),                # distributions differ
    H2A = one(L$slope[e], "less"),               # within-epoch trend < 0
    H2B = one(C$ch_d_p50[ce], "less"),           # exposed:control gap widens
    H2C = one(C$ch_p50[ce], "less"),             # exposed median falls across epochs
    H3A = two(L$gs[e], L$gs[k], "less"),         # lower growing-season EVI
    H3B = two(L$ds[e], L$ds[k], "greater"),      # higher dormant-season EVI
    H3C = two(L$gs_ds[e], L$gs_ds[k], "less"),   # lower GS:DS ratio
    H3D = two(C$ch_gs_ds[ce], C$ch_gs_ds[ck], "less")  # GS:DS declines faster
  )
  data.frame(ctrl_unit = u, hypothesis = rownames(res), res, row.names = NULL)
}
units <- sort(unique(long$ctrl_unit))
tests <- bind_rows(lapply(units, test_unit))
direction_ok <- function(h, eff) {
  ifelse(h %in% c("H1B"), TRUE,
         ifelse(h %in% c("H3B"), eff > 0, eff < 0))
}
tests <- tests %>%
  mutate(supported = !is.na(p) & p < opt$alpha & direction_ok(hypothesis, eff)) %>%
  left_join(ctrl_table %>% group_by(ctrl_unit) %>%
              summarise(ctrl_scale = first(ctrl_scale), huc2 = substr(first(huc8), 1, 2),
                        river_name = first(river_name), .groups = "drop"),
            by = "ctrl_unit")
write.csv(tests, file.path(opt$out, "hypothesis_tests_by_basin.csv"), row.names = FALSE)

# pixel x epoch table with group membership, for regional summaries / figures (05)
px_out <- long_all %>%
  select(any_of(c("pid", "tile_id", "x", "y", "huc8", "huc6", "basin1", "river_name", "ctrl_unit",
                  "ctrl_scale", "group", "ctrl1", "ctrl6", "elev_m", "dmet", "ccap_label",
                  "epoch", "p50", "p10", "p90", "gs", "ds", "gs_ds", "amp", "mean",
                  "peak_doy", "slope", "nobs")))
gz <- gzfile(file.path(opt$out, "pixel_groups.csv.gz"), "w")
write.csv(px_out, gz, row.names = FALSE)
close(gz)

support <- tests %>%
  filter(!is.na(p)) %>%
  group_by(hypothesis) %>%
  summarise(n_basins = n(), pct_supported = 100 * mean(supported),
            median_effect = median(eff, na.rm = TRUE), .groups = "drop")
support_huc2 <- tests %>%
  filter(!is.na(p)) %>%
  group_by(huc2, hypothesis) %>%
  summarise(n_basins = n(), pct_supported = 100 * mean(supported), .groups = "drop")
write.csv(support, file.path(opt$out, "hypothesis_support_summary.csv"), row.names = FALSE)
write.csv(support_huc2, file.path(opt$out, "hypothesis_support_by_huc2.csv"), row.names = FALSE)
say("hypothesis support across basins (last epoch %s):", last_ep)
print(as.data.frame(support), row.names = FALSE, digits = 3)

p <- ggplot(support_huc2, aes(hypothesis, huc2, fill = pct_supported)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.0f", pct_supported)), size = 3) +
  scale_fill_gradient(low = "#f7f7f7", high = "#2166ac", limits = c(0, 100),
                      name = "% basins\nsupporting") +
  labs(x = NULL, y = "HUC2 region", title = "Support for 2021 hypotheses by region") +
  theme_minimal()
ggsave(file.path(opt$out, "hypothesis_support_by_huc2.png"), p, width = 7, height = 3.5, dpi = 150)

# ------------------------------------------------------------------ gradient GAMs
gdat <- long %>%
  mutate(basinf = factor(basin1), epochf = factor(epoch))
gam_out <- file.path(opt$out, "gam_summaries.txt")
cat("Departure from basin control along the exposure gradient\n",
    sprintf("d_metric ~ s(elev_m) + s(log1p(%s)) + s(lat) + epoch + s(basin, re)\n\n",
            ifelse(chan, "channel_km", "dist_coast_km")),
    file = gam_out)
n_bas <- nlevels(gdat$basinf)
for (m in c("d_p50", "d_gs_ds", "d_gs", "d_ds", "d_amp")) {
  f <- if (n_bas > 1) {
    as.formula(paste(m, "~ s(elev_m, k = 8) + s(ldist, k = 8) + s(lat, k = 8) + epochf + s(basinf, bs = 're')"))
  } else {
    as.formula(paste(m, "~ s(elev_m, k = 8) + s(ldist, k = 8) + epochf"))
  }
  fit <- tryCatch(bam(f, data = gdat, discrete = TRUE, method = "fREML"),
                  error = function(e) { say("GAM %s failed: %s", m, conditionMessage(e)); NULL })
  if (is.null(fit)) next
  capture.output(cat("==== ", m, " ====\n"), print(summary(fit)), file = gam_out, append = TRUE)
  png(file.path(opt$out, paste0("gam_", m, ".png")), width = 1500, height = 500, res = 130)
  par(mfrow = c(1, 3))
  plot(fit, select = 1, shade = TRUE, xlab = "elevation (m NAVD88)", ylab = m)
  abline(h = 0, lty = 2)
  plot(fit, select = 2, shade = TRUE, ylab = m,
       xlab = ifelse(chan, "log(1 + channel distance to coast, km)",
                     "log(1 + distance to coast, km)"))
  abline(h = 0, lty = 2)
  if (n_bas > 1) { plot(fit, select = 3, shade = TRUE, xlab = "latitude", ylab = m); abline(h = 0, lty = 2) }
  dev.off()
}
say("GAM summaries -> %s", gam_out)

# ------------------------------------------------------------------ early warning
auc <- function(y, s) {
  ok <- is.finite(s) & !is.na(y); y <- y[ok]; s <- s[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  (sum(rank(s)[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
ew <- long %>%
  filter(epoch == first_ep) %>%
  mutate(lost = as.integer(ccap_label > 0), basinf = factor(basin1)) %>%
  filter(is.finite(d_p50), is.finite(d_gs_ds), is.finite(d_ds))
ew_res <- NULL
if (sum(ew$lost) >= 20 && sum(ew$lost == 0) >= 20) {
  folds <- as.integer(factor(ew$basin1)) %% 5 + 1  # grouped by basin
  re <- if (nlevels(ew$basinf) > 5) " + s(basinf, bs = 're')" else ""
  forms <- list(
    setting = paste("lost ~ s(elev_m, k = 6) + s(ldist, k = 6)", re),
    setting_plus_phenology = paste("lost ~ s(elev_m, k = 6) + s(ldist, k = 6) +",
                                   "s(d_p50, k = 6) + s(d_gs_ds, k = 6) + s(d_ds, k = 6)", re)
  )
  ew_res <- bind_rows(lapply(names(forms), function(nm) {
    f <- as.formula(forms[[nm]])
    # held-out basins are unseen levels, so CV fits omit the basin random effect
    f_cv <- as.formula(sub(re, "", forms[[nm]], fixed = TRUE))
    pred <- rep(NA_real_, nrow(ew))
    for (k in sort(unique(folds))) {
      tr <- folds != k
      if (length(unique(ew$lost[tr])) < 2) next
      fit <- tryCatch(bam(f_cv, data = ew[tr, ], family = binomial(), discrete = TRUE),
                      error = function(e) NULL)
      if (!is.null(fit)) pred[!tr] <- predict(fit, ew[!tr, ], type = "response")
    }
    full <- bam(f, data = ew, family = binomial(), discrete = TRUE)
    data.frame(model = nm, n = nrow(ew), n_lost = sum(ew$lost),
               auc_in_sample = auc(ew$lost, fitted(full)),
               auc_cv_by_basin = auc(ew$lost, pred))
  }))
  write.csv(ew_res, file.path(opt$out, "early_warning_auc.csv"), row.names = FALSE)
  say("early warning (%s departures -> 1996-2021 swamp loss):", first_ep)
  print(ew_res, row.names = FALSE, digits = 3)
} else {
  say("early warning skipped: too few lost (%d) or persistent (%d) pixels",
      sum(ew$lost), sum(ew$lost == 0))
}

# ------------------------------------------------------------------ wells
wpath <- file.path(opt$run, "wells_phenometrics.csv")
if (file.exists(wpath)) {
  w <- read.csv(wpath, colClasses = c(huc8 = "character", river_id = "character"))
  if (!"huc8" %in% names(w)) {
    say("wells file has no huc8; rerun 03_extract.py with --huc8")
  } else {
    if (chan && exists("apply_ovr") && "channel_km" %in% names(w)) w <- apply_ovr(w)
    w <- w %>% mutate(huc8 = gsub(" ", "0", sprintf("%08s", huc8)), huc6 = substr(huc8, 1, 6),
                      basin1 = if (chan) paste0("R", river_id) else huc8) %>%
      left_join(ctrl_table %>% distinct(basin1, ctrl_unit), by = "basin1") %>%
      mutate(ctrl_unit = coalesce(ctrl_unit, paste0("H6:", huc6)))
    wl <- to_long(w %>% select(-any_of(c("ccap_label")))) %>%
      left_join(ctrl_ref, by = c("ctrl_unit", "epoch"))
    for (m in DELTA) wl[[paste0("d_", m)]] <- wl[[m]] - wl[[paste0("ctrl_", m)]]
    # the 2015-2018 well record overlaps the last epoch
    wl_last <- wl %>% filter(epoch == last_ep)
    cal <- bind_rows(lapply(paste0("d_", c("p50", "gs", "ds", "gs_ds", "amp")), function(m) {
      ok <- is.finite(wl_last[[m]]) & is.finite(wl_last$sal_median)
      if (sum(ok) < 5) return(NULL)
      ct <- suppressWarnings(cor.test(wl_last$sal_median[ok], wl_last[[m]][ok], method = "spearman"))
      data.frame(metric = m, n_wells = sum(ok), spearman_rho = unname(ct$estimate), p = ct$p.value)
    }))
    write.csv(wl_last %>% select(any_of(c("well", "region", "huc8", "river_name", "ctrl_unit",
                                          "sal_median", "frac_gt2ppt", "elev_m", "dist_coast_m",
                                          "channel_km", "snap_m")),
                                 starts_with("d_"), any_of(DELTA)),
              file.path(opt$out, "wells_departures.csv"), row.names = FALSE)
    if (!is.null(cal) && nrow(cal)) {
      write.csv(cal, file.path(opt$out, "wells_calibration.csv"), row.names = FALSE)
      say("well salinity vs departure from control (%s):", last_ep)
      print(cal, row.names = FALSE, digits = 3)
      pw <- ggplot(wl_last %>% filter(is.finite(d_gs_ds), is.finite(sal_median)),
                   aes(sal_median, d_gs_ds, colour = region)) +
        geom_hline(yintercept = 0, linetype = 2) + geom_point(size = 2.5) +
        scale_x_log10() +
        labs(x = "median porewater salinity 2015-18 (ppt, log scale)",
             y = sprintf("GS:DS ratio minus basin control (%s)", last_ep), colour = NULL) +
        theme_minimal()
      ggsave(file.path(opt$out, "wells_salinity_vs_gs_ds.png"), pw, width = 6.5, height = 4, dpi = 150)
    }
  }
}
say("outputs in %s", opt$out)

# ------------------------------------------------------------------ QC gates (spec §7)
# 1. saline wells (median > 2 ppt) must not sit where swamp would be control
# 2. every river/unit holding wells must have exposed pixels
# 3. rivers whose network ends > 2 km from the salt-water edge are listed for review
qc <- list(mode = opt$control_by, fail = character(0), info = list())
if (chan && exists("w") && "dmet" %in% names(w)) {
  bad <- w %>% filter(is.finite(sal_median), sal_median > 2, is.finite(dmet), dmet >= opt$ctrl_min_km)
  if (nrow(bad)) qc$fail <- c(qc$fail, sprintf("saline well in control range: %s (%.1f ppt, %.1f km)",
                                               bad$well, bad$sal_median, bad$dmet))
  wu <- unique(w$ctrl_unit[!is.na(w$ctrl_unit)])
  ne <- ctrl_table %>% group_by(ctrl_unit) %>% summarise(n_exposed = sum(n_exposed), .groups = "drop")
  noexp <- setdiff(wu, ne$ctrl_unit[ne$n_exposed > 0])
  if (length(noexp)) qc$fail <- c(qc$fail, sprintf("unit with wells but no exposed pixels: %s (%s)",
      noexp, sapply(noexp, function(u) paste(unique(w$region[w$ctrl_unit == u]), collapse = "/"))))
}
if ("outlet_salt_km" %in% names(raw)) {
  far <- raw %>% filter(is.finite(outlet_salt_km), outlet_salt_km > 2) %>%
    group_by(river_id, river_name) %>% summarise(outlet_salt_km = first(outlet_salt_km), n = n(),
                                                 .groups = "drop") %>% arrange(desc(n))
  qc$info$rivers_outlet_gt2km <- far
  if (nrow(far)) say("QC review: %d rivers end > 2 km from the salt-water edge (%d pixels); see qc_04.json",
                     nrow(far), sum(far$n))
}
if (has_salt) {
  # pixels that would be controls by channel distance alone but sit near the salt-water edge
  near <- raw %>% filter(ccap_label == 0, dmet >= opt$ctrl_min_km, !far_salt) %>%
    group_by(river_id, river_name) %>%
    summarise(n = n(), median_dmet = median(dmet), median_salt_km = median(dist_salt_m) / 1000,
              .groups = "drop") %>% arrange(desc(n))
  qc$info$controls_removed_near_salt_edge <- near
  say("QC: %d channel-control candidates removed for lying < %g km from the salt-water edge (%d rivers)",
      sum(near$n), opt$ctrl_min_salt_km, nrow(near))
}
if (chan && !is.null(inland_drop)) qc$info$pixels_dropped_inland_drainage <- inland_drop
if (chan) {
  qc$info$salinity_evidence <- raw %>% group_by(river_id, river_name, evidence) %>%
    summarise(n = n(), ctrl_limit_km = first(ctrl_limit_km), .groups = "drop") %>% arrange(desc(n))
  if ("snap_method" %in% names(raw)) qc$info$snap_method <- as.list(table(raw$snap_method))
}
for (f in qc$fail) say("QC FAIL: %s", f)
if (!length(qc$fail)) say("QC: all gates passed")
if (requireNamespace("jsonlite", quietly = TRUE)) {
  jsonlite::write_json(qc, file.path(opt$out, "qc_04.json"), auto_unbox = TRUE, pretty = TRUE)
} else writeLines(c(qc$fail, ""), file.path(opt$out, "qc_04.txt"))
strict <- if (is.na(opt$qc_strict)) opt$control_by == "channel" else opt$qc_strict == 1
if (length(qc$fail) && strict) quit(status = 3)

