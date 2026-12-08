#!/usr/bin/env Rscript
# Step 4: river-control statistics for the basin-scale CFS analysis.
#
# Replaces the hand-picked upstream/downstream pairs of White & Kaplan (2021)
# with controls assigned automatically within each river basin (HUC8, falling
# back to HUC6 when a HUC8 has too few upland swamp pixels):
#
#   control  = persistent swamp (C-CAP PFO in 1996 AND 2021), elevation at or
#              above the basin's upper quartile (and >= --ctrl-min-elev m),
#              distance to coast at or above the basin median
#   exposed  = swamp at or below --exposed-max-elev m (NAVD88)
#   others   = intermediate; used in the continuous models only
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
#       [--ctrl-min-elev 2] [--ctrl-q 0.75] [--exposed-max-elev 1.5]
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
  opt <- list(run = NULL, out = NULL, ctrl_min_elev = 2, ctrl_q = 0.75,
              exposed_max_elev = 1.5, min_n = 30, n_test = 200, alpha = 0.05,
              seed = 1)
  i <- 1
  while (i <= length(argv)) {
    key <- gsub("-", "_", sub("^--", "", argv[i]))
    if (!key %in% names(opt)) stop("unknown option ", argv[i])
    val <- argv[i + 1]
    opt[[key]] <- if (key %in% c("run", "out")) val else as.numeric(val)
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
    read.csv(cs, colClasses = c(huc8 = "character"))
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
say("%d sample pixels in %d HUC8s after filtering", nrow(raw), n_distinct(raw$huc8))

# ------------------------------------------------------------------ controls
ctrl_flag <- function(px, level) {
  px %>%
    group_by(.data[[level]]) %>%
    mutate(thr = max(opt$ctrl_min_elev, quantile(elev_m, opt$ctrl_q, na.rm = TRUE)),
           flag = ccap_label == 0 & elev_m >= thr &
             dist_coast_m >= median(dist_coast_m, na.rm = TRUE)) %>%
    ungroup() %>%
    select(pid, flag, thr)
}
f8 <- ctrl_flag(raw, "huc8") %>% rename(ctrl8 = flag, thr8 = thr)
f6 <- ctrl_flag(raw, "huc6") %>% rename(ctrl6 = flag, thr6 = thr)
px <- raw %>% left_join(f8, by = "pid") %>% left_join(f6, by = "pid")

# basin unit for each HUC8: its own HUC8 if it has enough upland controls,
# else the HUC6 pool (controls may then come from neighbouring HUC8s)
n8 <- px %>% group_by(huc8) %>% summarise(n8 = sum(ctrl8), .groups = "drop")
n6 <- px %>% group_by(huc6) %>% summarise(n6 = sum(ctrl6), .groups = "drop")
unit_of <- n8 %>%
  mutate(huc6 = substr(huc8, 1, 6)) %>%
  left_join(n6, by = "huc6") %>%
  mutate(ctrl_scale = case_when(n8 >= opt$min_n ~ "HUC8", n6 >= opt$min_n ~ "HUC6",
                                TRUE ~ "none"),
         ctrl_unit = ifelse(ctrl_scale == "HUC6", huc6, huc8))
px <- px %>%
  left_join(unit_of %>% select(huc8, ctrl_scale, ctrl_unit), by = "huc8") %>%
  mutate(elev_thr = ifelse(ctrl_scale == "HUC6", thr6, thr8),
         is_ctrl = ifelse(ctrl_scale == "HUC6", ctrl6, ctrl8),
         group = case_when(is_ctrl ~ "control",
                           elev_m <= opt$exposed_max_elev ~ "exposed",
                           TRUE ~ "intermediate"))

# control pixels of a unit (works for HUC8 and HUC6 units)
ctrl_rows <- function(d, u) {
  if (nchar(u) == 8) d$ctrl8 & d$huc8 == u else d$ctrl6 & d$huc6 == u
}

ctrl_table <- px %>%
  group_by(huc8, huc6, ctrl_scale, ctrl_unit) %>%
  summarise(name = if ("name" %in% names(px)) first(name) else NA_character_,
            n = n(), n_exposed = sum(group == "exposed"),
            ctrl_elev_thr_m = first(elev_thr),
            median_elev_m = median(elev_m), lost_frac = mean(ccap_label > 0),
            .groups = "drop") %>%
  left_join(n8, by = "huc8") %>% left_join(n6, by = "huc6") %>%
  mutate(n_control = ifelse(ctrl_scale == "HUC6", n6, ifelse(ctrl_scale == "HUC8", n8, 0L))) %>%
  select(-n8, -n6)
write.csv(ctrl_table, file.path(opt$out, "control_assignment.csv"), row.names = FALSE)
say("controls: %d HUC8s on own HUC8, %d on HUC6 fallback, %d without controls",
    sum(ctrl_table$ctrl_scale == "HUC8"), sum(ctrl_table$ctrl_scale == "HUC6"),
    sum(ctrl_table$ctrl_scale == "none"))

# ------------------------------------------------------------------ deltas
long_all <- to_long(px)
ref <- function(flag, level) {
  long_all %>%
    filter(.data[[flag]]) %>%
    group_by(ctrl_unit = .data[[level]], epoch) %>%
    summarise(across(all_of(DELTA), ~ median(.x, na.rm = TRUE), .names = "ctrl_{.col}"),
              .groups = "drop")
}
ctrl_ref <- bind_rows(ref("ctrl8", "huc8"), ref("ctrl6", "huc6"))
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
  select(pid, huc8, huc6, ctrl8, ctrl6, ctrl_unit, group, epoch, d_p50, p50, gs_ds) %>%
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
  left_join(ctrl_table %>% distinct(ctrl_unit, ctrl_scale), by = "ctrl_unit") %>%
  distinct()
write.csv(tests, file.path(opt$out, "hypothesis_tests_by_basin.csv"), row.names = FALSE)

support <- tests %>%
  filter(!is.na(p)) %>%
  mutate(huc2 = substr(ctrl_unit, 1, 2)) %>%
  group_by(hypothesis) %>%
  summarise(n_basins = n(), pct_supported = 100 * mean(supported),
            median_effect = median(eff, na.rm = TRUE), .groups = "drop")
support_huc2 <- tests %>%
  filter(!is.na(p)) %>%
  mutate(huc2 = substr(ctrl_unit, 1, 2)) %>%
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
  mutate(huc8f = factor(huc8), epochf = factor(epoch), ldist = log1p(dist_coast_km))
gam_out <- file.path(opt$out, "gam_summaries.txt")
cat("Departure from basin control along the exposure gradient\n",
    "d_metric ~ s(elev_m) + s(log1p(dist_coast_km)) + s(lat) + epoch + s(HUC8, re)\n\n",
    file = gam_out)
n_huc8 <- nlevels(gdat$huc8f)
for (m in c("d_p50", "d_gs_ds", "d_gs", "d_ds", "d_amp")) {
  f <- if (n_huc8 > 1) {
    as.formula(paste(m, "~ s(elev_m, k = 8) + s(ldist, k = 8) + s(lat, k = 8) + epochf + s(huc8f, bs = 're')"))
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
  plot(fit, select = 2, shade = TRUE, xlab = "log(1 + distance to coast, km)", ylab = m)
  abline(h = 0, lty = 2)
  if (n_huc8 > 1) { plot(fit, select = 3, shade = TRUE, xlab = "latitude", ylab = m); abline(h = 0, lty = 2) }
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
  mutate(lost = as.integer(ccap_label > 0), huc8f = factor(huc8),
         ldist = log1p(dist_coast_km)) %>%
  filter(is.finite(d_p50), is.finite(d_gs_ds), is.finite(d_ds))
ew_res <- NULL
if (sum(ew$lost) >= 20 && sum(ew$lost == 0) >= 20) {
  folds <- as.integer(factor(ew$huc8)) %% 5 + 1  # grouped by basin
  re <- if (nlevels(ew$huc8f) > 5) " + s(huc8f, bs = 're')" else ""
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
  w <- read.csv(wpath, colClasses = c(huc8 = "character"))
  if (!"huc8" %in% names(w)) {
    say("wells file has no huc8; rerun 03_extract.py with --huc8")
  } else {
    w <- w %>% mutate(huc8 = gsub(" ", "0", sprintf("%08s", huc8)), huc6 = substr(huc8, 1, 6)) %>%
      left_join(ctrl_table %>% distinct(huc8, ctrl_unit), by = "huc8") %>%
      mutate(ctrl_unit = coalesce(ctrl_unit, huc6))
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
    write.csv(wl_last %>% select(any_of(c("well", "region", "huc8", "ctrl_unit", "sal_median",
                                          "frac_gt2ppt", "elev_m", "dist_coast_m")),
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
