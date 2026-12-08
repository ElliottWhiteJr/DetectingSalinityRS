#!/usr/bin/env Rscript
# Environmental drivers of where the basin-scale hypotheses hold, and whether the basins
# that disagree with the wells lie outside the conditions the wells sample.
#
#   Rscript stats/07_basin_drivers.R --stats runs/v1/stats --env runs/env_run2/env \
#       --wells runs/v1/drivers/well_attributes.csv --out runs/v1/drivers/basin
#
# Unit = control unit of stats/04 (river system, or HUC6 fallback). Each unit gets:
#   * support score: share of the 9 hypotheses supported (and each hypothesis as 0/1),
#     plus the median exposed-minus-control departure in p50 and GS:DS (last epoch);
#   * setting from its pixels: median elevation, channel distance, 1996-2021 PFO loss;
#   * environment of its dominant HUC8 (step 5): Oct-Mar rainfall trend, PDSI mean and
#     trend, storm (TS+, 100 mi) frequency and trend, drainage density, anthropogenic
#     channel share, low-lying land fraction, median USGS gage-height / conductance /
#     groundwater-depth trends.
# Tests (each predictor on its own; units are few):
#   * Spearman rho, and a GLS with exponential spatial correlation on the unit centroids
#     (falls back to OLS when the range cannot be estimated) - p_gls is the one to read;
#   * Moran's I of the support score and of the GLS residuals (k nearest neighbours);
#   * well envelope: for each predictor, is the unit inside the range spanned by the
#     well HUC8s? Units outside on >= 1 key driver are compared with those inside
#     (Wilcoxon on the support score).

suppressPackageStartupMessages({ library(dplyr); library(nlme); library(spdep) })
args <- commandArgs(trailingOnly = TRUE)
opt <- list(stats = "runs/v1/stats", env = "runs/env_run2/env", wells = "runs/v1/drivers/well_attributes.csv",
            out = "runs/v1/drivers/basin", k = 4, min_units = 6)
for (i in seq_len(length(args) %/% 2) * 2 - 1) opt[[sub("^--", "", args[i])]] <- args[i + 1]
opt$k <- as.numeric(opt$k); opt$min_units <- as.numeric(opt$min_units)
dir.create(opt$out, showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(sprintf(...), "\n", sep = "")
rdc <- function(f, ...) read.csv(f, colClasses = c(huc8 = "character"), ...)
z8 <- function(h) sprintf("%08d", as.integer(round(as.numeric(h))))

# ------------------------------------------------------------------ units: response
ht <- read.csv(file.path(opt$stats, "hypothesis_tests_by_basin.csv"))
ht <- ht[is.finite(ht$p), ]
ht$supported <- as.logical(toupper(as.character(ht$supported)))
score <- ht %>% group_by(ctrl_unit) %>%
  summarise(n_tests = n(), support = mean(supported), river_name = first(river_name),
            ctrl_scale = first(ctrl_scale), .groups = "drop")
hw <- ht %>% select(ctrl_unit, hypothesis, supported) %>%
  tidyr::pivot_wider(names_from = hypothesis, values_from = supported, names_prefix = "sup_")

pg <- read.csv(file.path(opt$stats, "pixel_groups.csv.gz"), colClasses = c(huc8 = "character", huc6 = "character"))
pg$huc8 <- z8(pg$huc8)
last_ep <- sort(unique(pg$epoch), decreasing = TRUE)[1]
pl <- pg[pg$epoch == last_ep, ]
ex <- pl[pl$group == "exposed", ]; ct <- pl[pl$group == "control", ]
cref <- ct %>% group_by(ctrl_unit) %>% summarise(c_p50 = median(p50, na.rm = TRUE), c_gsds = median(gs_ds, na.rm = TRUE), .groups = "drop")
setting <- ex %>% group_by(ctrl_unit) %>%
  summarise(x = mean(x), y = mean(y), n_px = n(), elev_m = median(elev_m, na.rm = TRUE),
            dmet = median(dmet, na.rm = TRUE), lost_frac = mean(ccap_label != "persistent_pfo", na.rm = TRUE),
            e_p50 = median(p50, na.rm = TRUE), e_gsds = median(gs_ds, na.rm = TRUE),
            huc8 = names(sort(table(huc8), decreasing = TRUE))[1], .groups = "drop") %>%
  left_join(cref, by = "ctrl_unit") %>%
  mutate(dep_p50 = e_p50 - c_p50, dep_gsds = e_gsds - c_gsds)
units <- score %>% inner_join(setting, by = "ctrl_unit") %>% left_join(hw, by = "ctrl_unit")
say("%d control units with tests and pixels (epoch %s)", nrow(units), last_ep)
if (nrow(units) < opt$min_units) {
  say("fewer than %d units - basin driver tests need the full run (upstream control tiles)", opt$min_units)
  quit(save = "no", status = 0)
}

# ------------------------------------------------------------------ HUC8 environment
E <- opt$env
tr <- rdc(file.path(E, "trends_temporal.csv")); tr$huc8 <- z8(tr$huc8)
h8 <- tr[tr$scale == "huc8", ]
pick <- function(v, col = "sen_slope_per_yr") { s <- h8[h8$variable == v, c("huc8", col)]; names(s)[2] <- v; s[!duplicated(s$huc8), ] }
sites <- tr[tr$scale != "huc8", ] %>% group_by(huc8, variable) %>%
  summarise(med = median(sen_slope_per_yr, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = variable, values_from = med, names_prefix = "site_trend_")
st <- rdc(file.path(E, "env_static.csv")); st$huc8 <- z8(st$huc8)
dr <- rdc(file.path(E, "drainage_huc8.csv")); dr$huc8 <- z8(dr$huc8)
tp <- rdc(file.path(E, "topo_huc8.csv")); tp$huc8 <- z8(tp$huc8)
env8 <- st %>% select(huc8, name, any_of(c("mean_n_ts_plus_100mi", "mean_pdsi"))) %>%
  left_join(pick("prcp_mm_octmar") %>% rename(trend_rain_octmar = prcp_mm_octmar), by = "huc8") %>%
  left_join(pick("pdsi_annual") %>% rename(trend_pdsi = pdsi_annual), by = "huc8") %>%
  left_join(pick("n_ts_plus_100mi", "kendall_tau") %>% rename(tau_storms = n_ts_plus_100mi), by = "huc8") %>%
  left_join(dr %>% select(huc8, dd_total_km_per_km2, anthro_frac), by = "huc8") %>%
  left_join(tp %>% select(huc8, frac_below_2m, slope_mean_deg), by = "huc8") %>%
  left_join(sites %>% select(huc8, any_of(c("site_trend_gage_height_ft", "site_trend_spec_cond_uScm",
                                            "site_trend_gw_depth_below_lsd_ft"))), by = "huc8")
stopifnot(!anyDuplicated(env8$huc8))  # guard: a bad join here multiplies rows
write.csv(env8, file.path(opt$out, "env_by_huc8.csv"), row.names = FALSE)
units <- units %>% left_join(env8, by = "huc8")
write.csv(units, file.path(opt$out, "units_with_drivers.csv"), row.names = FALSE)

PRED <- c(elev_m = "Median elevation (m)", dmet = "Channel distance (km)", lost_frac = "PFO lost 1996-2021",
          trend_rain_octmar = "Oct-Mar rain trend (mm/yr)", mean_pdsi = "Mean PDSI", trend_pdsi = "PDSI trend (/yr)",
          mean_n_ts_plus_100mi = "Storms/yr within 100 mi", tau_storms = "Storm trend (Kendall tau)",
          dd_total_km_per_km2 = "Drainage density (km/km2)", anthro_frac = "Anthropogenic channel share",
          frac_below_2m = "Land below 2 m (share)", site_trend_gage_height_ft = "Gage-height trend (ft/yr)",
          site_trend_spec_cond_uScm = "Conductance trend (uS/cm/yr)", site_trend_gw_depth_below_lsd_ft = "GW-depth trend (ft/yr)")
PRED <- PRED[names(PRED) %in% names(units)]
RESP <- c(support = "Share of hypotheses supported", dep_p50 = "Exposed - control p50", dep_gsds = "Exposed - control GS:DS")

# ------------------------------------------------------------------ tests
xy <- as.matrix(units[, c("x", "y")]) / 1000
fit_gls <- function(f, d) {
  g <- tryCatch(gls(f, data = d, correlation = corExp(form = ~ xk + yk, nugget = TRUE), method = "ML",
                    control = glsControl(maxIter = 50, msMaxIter = 50, returnObject = TRUE)),
                error = function(e) NULL)
  if (is.null(g)) g <- tryCatch(gls(f, data = d, correlation = corExp(form = ~ xk + yk), method = "ML",
                    control = glsControl(maxIter = 50, msMaxIter = 50, returnObject = TRUE)), error = function(e) NULL)
  list(g = g, o = gls(f, data = d, method = "ML"))
}
rows <- list()
for (rv in names(RESP)) for (pv in names(PRED)) {
  d <- units[is.finite(units[[rv]]) & is.finite(units[[pv]]), ]
  if (nrow(d) < opt$min_units || sd(d[[pv]]) == 0) next
  d$xk <- d$x / 1000 + rnorm(nrow(d), 0, 0.01); d$yk <- d$y / 1000
  d$z <- as.numeric(scale(d[[pv]]))
  sp <- suppressWarnings(cor.test(d[[rv]], d[[pv]], method = "spearman"))
  m <- fit_gls(as.formula(paste(rv, "~ z")), d)
  pick_m <- if (!is.null(m$g) && AIC(m$g) < AIC(m$o) + 2) m$g else m$o
  tt <- summary(pick_m)$tTable["z", ]
  mi <- tryCatch({ nb <- knn2nb(knearneigh(cbind(d$xk, d$yk), k = min(opt$k, nrow(d) - 1)))
                   moran.test(residuals(pick_m, type = "response"), nb2listw(nb, style = "W"))$p.value },
                 error = function(e) NA)
  rows[[length(rows) + 1]] <- data.frame(response = rv, predictor = pv, label = PRED[[pv]], n_units = nrow(d),
    n_huc8 = length(unique(d$huc8)), rho = unname(sp$estimate), p_spearman = sp$p.value,
    beta_per_sd = tt[["Value"]], p_gls = tt[["p-value"]],
    model = if (identical(pick_m, m$o)) "OLS" else "GLS-exp", moran_p_resid = mi)
}
res <- bind_rows(rows) %>% arrange(response, p_gls)
write.csv(res, file.path(opt$out, "basin_driver_tests.csv"), row.names = FALSE)

# Moran's I of the response itself
mor <- lapply(names(RESP), function(rv) {
  d <- units[is.finite(units[[rv]]), ]
  if (nrow(d) < opt$min_units) return(NULL)
  nb <- knn2nb(knearneigh(cbind(d$x / 1000 + rnorm(nrow(d), 0, 0.01), d$y / 1000), k = min(opt$k, nrow(d) - 1)))
  mt <- moran.test(d[[rv]], nb2listw(nb, style = "W"))
  data.frame(response = rv, n = nrow(d), moran_I = unname(mt$estimate[1]), p = mt$p.value)
})
mor <- bind_rows(mor); write.csv(mor, file.path(opt$out, "moran_response.csv"), row.names = FALSE)

# ------------------------------------------------------------------ well envelope
wa <- read.csv(opt$wells, colClasses = c(huc8 = "character")); wa$huc8 <- z8(wa$huc8)
well_units <- units[units$huc8 %in% wa$huc8, ]
env_w <- env8[env8$huc8 %in% wa$huc8, ]
key <- intersect(c("trend_rain_octmar", "mean_pdsi", "mean_n_ts_plus_100mi", "tau_storms", "dd_total_km_per_km2",
                   "anthro_frac", "frac_below_2m", "elev_m", "dmet"), names(units))
rng <- sapply(key, function(k) {
  v <- if (k %in% names(env_w)) env_w[[k]] else c(wa[[k]], well_units[[k]])
  if (k == "dmet" && "channel_km" %in% names(wa)) v <- c(v, wa$channel_km)
  range(v, na.rm = TRUE)
})
outside <- sapply(key, function(k) units[[k]] < rng[1, k] | units[[k]] > rng[2, k])
outside[is.na(outside)] <- FALSE
units$n_outside <- rowSums(outside)
units$outside_vars <- apply(outside, 1, function(r) paste(key[r], collapse = ";"))
units$in_well_huc8 <- units$huc8 %in% wa$huc8
env_tab <- units %>% select(ctrl_unit, river_name, huc8, name, support, dep_p50, in_well_huc8, n_outside, outside_vars)
write.csv(env_tab, file.path(opt$out, "well_envelope.csv"), row.names = FALSE)
cmp <- if (sum(units$n_outside > 0) >= 3 && sum(units$n_outside == 0) >= 3)
  suppressWarnings(wilcox.test(units$support[units$n_outside > 0], units$support[units$n_outside == 0])) else NULL
by_var <- bind_rows(lapply(key, function(k) {
  o <- outside[, k]; if (sum(o) < 2 || sum(!o) < 2) return(NULL)
  data.frame(predictor = k, n_outside = sum(o), support_outside = mean(units$support[o]),
             support_inside = mean(units$support[!o]),
             p = suppressWarnings(wilcox.test(units$support[o], units$support[!o])$p.value))
}))
write.csv(by_var, file.path(opt$out, "well_envelope_by_driver.csv"), row.names = FALSE)

# ------------------------------------------------------------------ console
say("\n== Moran's I of the responses across units"); print(mor, digits = 3, row.names = FALSE)
say("\n== driver tests (sorted by spatially-corrected p)")
print(res %>% select(response, label, n_units, n_huc8, rho, p_spearman, beta_per_sd, p_gls, model, moran_p_resid),
      digits = 2, row.names = FALSE)
say("\n== well envelope: units outside the range sampled by the wells")
print(table(outside_any = units$n_outside > 0, in_well_huc8 = units$in_well_huc8))
if (!is.null(cmp)) say("support score, outside vs inside the well envelope: Wilcoxon p = %.3g (means %.2f vs %.2f)",
                       cmp$p.value, mean(units$support[units$n_outside > 0]), mean(units$support[units$n_outside == 0]))
if (nrow(by_var)) print(by_var, digits = 2, row.names = FALSE)
