#!/usr/bin/env Rscript
# Drivers of porewater salinity and water level at the wells (2015-2018), with the
# serial autocorrelation of both series accounted for.
#
#   Rscript stats/06_well_drivers.R --drivers runs/v1/drivers --env runs/v1/env \
#       --wells wells/out/wells_daily.csv --out runs/v1/drivers/out
#
# Inputs prepared in runs/v1/drivers: well_attributes.csv, well_gage_match.csv,
# usgs_daily_2015_2018.csv.gz (and optionally daily_precip.csv: well, date, prcp_mm).
#
# 1. Daily cross-correlation (CCF) of well salinity and water level with the nearest
#    river gage (discharge, stage, specific conductance/salinity) and daily rainfall,
#    after prewhitening. An AR(p) model (AIC) fitted to the driver is applied to both
#    series (Box-Jenkins), so the CCF is not inflated by autocorrelation. Lags 0..max_lag
#    days with the driver leading. The peak |r| over all lags is tested against a null from
#    circular shifts of the prewhitened driver (p_max_shift), which corrects for picking the best lag.
# 2. Monthly CCF with HUC8 rainfall, 3- and 6-month rainfall sums and PDSI (lags 0..6 mo).
# 3. Storm response: salinity and water level in the 30 days after each storm within
#    the buffer vs. the 30 days before, against a null from random dates (block bootstrap).
# 4. Cross-site: well median salinity and EVI departure vs. site setting (elevation,
#    distance to coast, channel distance, drainage density), as Spearman correlations and
#    a mixed model with a region random intercept. Moran's I is computed on the residuals.

suppressPackageStartupMessages({ library(dplyr); library(nlme); library(spdep) })
args <- commandArgs(trailingOnly = TRUE)
opt <- list(drivers = "runs/v1/drivers", env = "runs/v1/env", wells = "wells/out/wells_daily.csv",
            out = "runs/v1/drivers/out", max_lag = 60, buffer = 100, gap = 7, nboot = 2000, nshift = 199, seed = 1)
for (i in seq_len(length(args) %/% 2) * 2 - 1) opt[[sub("^--", "", args[i])]] <- args[i + 1]
for (k in c("max_lag", "buffer", "gap", "nboot", "nshift", "seed")) opt[[k]] <- as.numeric(opt[[k]])
dir.create(opt$out, showWarnings = FALSE, recursive = TRUE)
set.seed(opt$seed)
say <- function(...) cat(sprintf(...), "\n", sep = "")

# ------------------------------------------------------------------ data
wd <- read.csv(opt$wells, check.names = FALSE)
wd$date <- as.Date(wd$Date)
att <- read.csv(file.path(opt$drivers, "well_attributes.csv"), colClasses = c(huc8 = "character", huc12 = "character"))
gm <- read.csv(file.path(opt$drivers, "well_gage_match.csv"), colClasses = c(parameter_code = "character"))
ud <- read.csv(file.path(opt$drivers, "usgs_daily_2015_2018.csv.gz"), colClasses = c(parameter_code = "character"))
ud$date <- as.Date(ud$time)
pfile <- file.path(opt$drivers, "daily_precip.csv")
pd <- if (file.exists(pfile)) { x <- read.csv(pfile); x$date <- as.Date(x$date); x } else NULL
rain_m <- read.csv(file.path(opt$env, "rainfall_monthly.csv"), colClasses = c(huc8 = "character"))
pdsi_m <- read.csv(file.path(opt$env, "pdsi_monthly.csv"), colClasses = c(huc8 = "character"))
storms <- read.csv(file.path(opt$env, "storm_events.csv"), colClasses = c(huc8 = "character"))
wells <- att$well

# ------------------------------------------------------------------ helpers
fill_gaps <- function(x, maxgap) {  # linear interpolation over runs of NA up to maxgap
  ok <- which(is.finite(x)); if (length(ok) < 2) return(x)
  y <- approx(ok, x[ok], seq_along(x), rule = 1)$y
  r <- rle(is.na(x)); ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1
  for (k in which(r$values & r$lengths > maxgap)) y[starts[k]:ends[k]] <- NA
  y
}
prewhiten <- function(x, y, order.max = 10) {
  fit <- tryCatch(ar(x, aic = TRUE, order.max = order.max, method = "yule-walker", na.action = na.pass),
                  error = function(e) NULL)
  if (is.null(fit) || fit$order == 0) return(list(x = x - mean(x, na.rm = TRUE), y = y - mean(y, na.rm = TRUE), p = 0))
  f <- c(1, -fit$ar)
  pw <- function(z) as.numeric(stats::filter(z - mean(z, na.rm = TRUE), f, sides = 1, method = "convolution"))
  list(x = pw(x), y = pw(y), p = fit$order)
}
ccf_lags <- function(x, y, lags) {  # cor(x[t], y[t + lag]) : driver x leads response y
  t(sapply(lags, function(L) {
    n <- length(x)
    a <- x[1:(n - L)]; b <- y[(1 + L):n]
    ok <- is.finite(a) & is.finite(b)
    c(lag = L, r = if (sum(ok) > 10) cor(a[ok], b[ok]) else NA, n = sum(ok))
  }))
}
shift_null <- function(x, y, lags, nshift, buf) {  # max |r| over lags under circular shifts of x
  n <- length(x); ok <- seq(buf, n - buf)
  if (length(ok) < 10) return(rep(NA, nshift))
  sh <- sample(ok, nshift, replace = TRUE)
  vapply(sh, function(k) { xs <- c(x[(k + 1):n], x[1:k]); max(abs(ccf_lags(xs, y, lags)[, "r"]), na.rm = TRUE) }, 0)
}
p_max <- function(obs, nul) { nul <- nul[is.finite(nul)]; (1 + sum(nul >= abs(obs))) / (1 + length(nul)) }
ar1 <- function(z) { z <- z[is.finite(z)]; if (length(z) < 10) return(NA); acf(z, lag.max = 1, plot = FALSE, na.action = na.pass)$acf[2] }
neff_p <- function(x, y) {  # raw lag-0 correlation with the Bretherton et al. (1999) effective n
  ok <- is.finite(x) & is.finite(y)
  r <- cor(x[ok], y[ok]); n <- sum(ok)
  a <- ar1(x); b <- ar1(y)
  ne <- max(3, min(n, n * (1 - a * b) / (1 + a * b)))
  tt <- r * sqrt((ne - 2) / (1 - r^2))
  c(r_raw = r, n = n, n_eff = ne, p_raw_eff = 2 * pt(-abs(tt), ne - 2))
}
tf <- function(v, name) {  # transforms: logs for skewed positive series
  if (name %in% c("sal_ppt")) return(log10(pmax(v, 0.05)))
  if (name %in% c("discharge", "spec_cond", "salinity", "prcp_3d")) return(log10(pmax(v, 0) + 1))
  v
}

# ------------------------------------------------------------------ 1. daily CCF
lags <- 0:opt$max_lag
daily_rows <- list(); curves <- list()
for (w in wells) {
  for (resp in c("sal_ppt", "wl_cm")) {
    col <- paste0(w, "|", resp)
    if (!col %in% names(wd)) next
    y0 <- wd[[col]]
    if (sum(is.finite(y0)) < 200) next
    drv <- gm[gm$well == w, ]
    dl <- lapply(seq_len(nrow(drv)), function(k) {
      s <- ud[ud$monitoring_location_id == drv$site[k] & ud$parameter_code == drv$parameter_code[k], c("date", "value")]
      list(name = drv$driver[k], site = drv$site[k], s = s)
    })
    if (!is.null(pd)) {
      s <- pd[pd$well == w, c("date", "prcp_mm")]; names(s)[2] <- "value"
      if (nrow(s)) {
        dl[[length(dl) + 1]] <- list(name = "rain_daily", site = "Daymet", s = s)
        s3 <- s; s3$value <- as.numeric(stats::filter(s$value, rep(1, 3), sides = 1))
        dl[[length(dl) + 1]] <- list(name = "rain_3day", site = "Daymet", s = s3)
      }
    }
    for (d in dl) {
      x0 <- d$s$value[match(wd$date, d$s$date)]
      if (sum(is.finite(x0) & is.finite(y0)) < 200) next
      x <- tf(fill_gaps(x0, opt$gap), d$name); y <- tf(fill_gaps(y0, opt$gap), resp)
      pw <- prewhiten(x, y)
      cc <- ccf_lags(pw$x, pw$y, lags)
      ci <- 1.96 / sqrt(cc[, "n"])
      k <- which.max(abs(cc[, "r"]))
      raw <- neff_p(x, y)
      pm <- p_max(cc[k, "r"], shift_null(pw$x, pw$y, lags, opt$nshift, opt$max_lag + 30))
      daily_rows[[length(daily_rows) + 1]] <- data.frame(
        well = w, response = resp, driver = d$name, site = d$site, ar_order = pw$p,
        r_lag0 = cc[1, "r"], sig_lag0 = abs(cc[1, "r"]) > ci[1],
        best_lag_d = cc[k, "lag"], r_best = cc[k, "r"], sig_best = abs(cc[k, "r"]) > ci[k],
        p_max_shift = pm, n = cc[1, "n"], r_raw = raw["r_raw"], n_eff = raw["n_eff"], p_raw_eff = raw["p_raw_eff"])
      curves[[length(curves) + 1]] <- data.frame(well = w, response = resp, driver = d$name,
                                                 lag = cc[, "lag"], r = cc[, "r"], ci = ci)
    }
  }
}
daily <- bind_rows(daily_rows) %>% left_join(att %>% select(well, region), by = "well")
curves <- bind_rows(curves) %>% left_join(att %>% select(well, region), by = "well")
write.csv(daily, file.path(opt$out, "ccf_daily_summary.csv"), row.names = FALSE)
write.csv(curves, file.path(opt$out, "ccf_daily_curves.csv"), row.names = FALSE)
say("daily CCF: %d well x response x driver combinations", nrow(daily))

# ------------------------------------------------------------------ 2. monthly CCF
wd$ym <- format(wd$date, "%Y-%m")
mon_rows <- list()
rain_m$ym <- substr(rain_m$date, 1, 7); pdsi_m$ym <- substr(pdsi_m$date, 1, 7)
rain_m <- rain_m %>% arrange(huc8, ym) %>% group_by(huc8) %>%
  mutate(rain_3mo = as.numeric(stats::filter(prcp_mm, rep(1, 3), sides = 1)),
         rain_6mo = as.numeric(stats::filter(prcp_mm, rep(1, 6), sides = 1))) %>% ungroup()
for (w in wells) {
  h <- att$huc8[att$well == w]
  for (resp in c("sal_ppt", "wl_cm")) {
    col <- paste0(w, "|", resp); if (!col %in% names(wd)) next
    m <- wd %>% group_by(ym) %>% summarise(v = if (sum(is.finite(.data[[col]])) >= 15) mean(.data[[col]], na.rm = TRUE) else NA_real_, .groups = "drop")
    if (sum(is.finite(m$v)) < 18) next
    allym <- format(seq(as.Date(paste0(min(m$ym), "-01")), as.Date(paste0(max(m$ym), "-01")), by = "month"), "%Y-%m")
    y <- tf(m$v[match(allym, m$ym)], resp)
    # drivers lead: include up to 6 months before the record
    pre <- format(seq(as.Date(paste0(allym[1], "-01")), by = "-1 month", length.out = 7)[7:2], "%Y-%m")
    yy <- c(rep(NA, 6), y); ymx <- c(pre, allym)
    r <- rain_m[rain_m$huc8 == h, ]; p <- pdsi_m[pdsi_m$huc8 == h, ]
    for (dn in c("prcp_mm", "rain_3mo", "rain_6mo", "pdsi")) {
      x <- if (dn == "pdsi") p$pdsi[match(ymx, p$ym)] else r[[dn]][match(ymx, r$ym)]
      if (sum(is.finite(x)) < 18) next
      pw <- prewhiten(x, yy, order.max = 3)
      cc <- ccf_lags(pw$x, pw$y, 0:6); ci <- 1.96 / sqrt(cc[, "n"])
      k <- which.max(abs(cc[, "r"]))
      pm <- p_max(cc[k, "r"], shift_null(pw$x, pw$y, 0:6, 4 * opt$nshift, 8))
      mon_rows[[length(mon_rows) + 1]] <- data.frame(well = w, response = resp, driver = dn, ar_order = pw$p,
        r_lag0 = cc[1, "r"], best_lag_mo = cc[k, "lag"], r_best = cc[k, "r"], sig_best = abs(cc[k, "r"]) > ci[k],
        p_max_shift = pm, n = cc[1, "n"])
    }
  }
}
monthly <- bind_rows(mon_rows) %>% left_join(att %>% select(well, region), by = "well")
write.csv(monthly, file.path(opt$out, "ccf_monthly_summary.csv"), row.names = FALSE)

# ------------------------------------------------------------------ 3. storm response
storms$t <- as.Date(substr(storms$time_closest, 1, 10))
st <- storms %>% filter(min_dist_mi <= opt$buffer, t >= min(wd$date) + 30, t <= max(wd$date) - 30)
win <- function(v, t0) {
  i <- match(t0, wd$date)
  c(before = mean(v[(i - 30):(i - 1)], na.rm = TRUE), after = mean(v[(i + 1):(i + 30)], na.rm = TRUE),
    peak = max(v[(i):(i + 10)], na.rm = TRUE) - mean(v[(i - 30):(i - 1)], na.rm = TRUE))
}
storm_rows <- list()
for (w in wells) {
  h <- att$huc8[att$well == w]
  for (resp in c("sal_ppt", "wl_cm")) {
    col <- paste0(w, "|", resp); if (!col %in% names(wd)) next
    v <- wd[[col]]
    ev <- st[st$huc8 == h, ]
    for (k in seq_len(nrow(ev))) {
      o <- suppressWarnings(win(v, ev$t[k]))
      if (!all(is.finite(o[1:2]))) next
      d_obs <- o["after"] - o["before"]
      # null: same statistic at random dates (avoiding +-30 d of any storm)
      cand <- wd$date[31:(nrow(wd) - 31)]
      cand <- cand[!sapply(cand, function(z) any(abs(as.numeric(z - ev$t)) < 30))]
      nul <- replicate(min(opt$nboot, 500), { z <- suppressWarnings(win(v, sample(cand, 1))); z["after"] - z["before"] })
      nul <- nul[is.finite(nul)]
      storm_rows[[length(storm_rows) + 1]] <- data.frame(well = w, response = resp, storm = ev$name[k],
        date = ev$t[k], dist_mi = ev$min_dist_mi[k], maxwind_kt = ev[[sprintf("maxwind_kt_%gmi", opt$buffer)]][k],
        before = o["before"], after = o["after"], change = d_obs, peak10d = o["peak"],
        p_rand = if (length(nul) > 50) mean(abs(nul) >= abs(d_obs)) else NA)
    }
  }
}
storm_res <- bind_rows(storm_rows) %>% left_join(att %>% select(well, region), by = "well")
write.csv(storm_res, file.path(opt$out, "storm_response.csv"), row.names = FALSE)
say("storm response: %d well x storm x response rows", nrow(storm_res))

# ------------------------------------------------------------------ 4. cross-site
cs <- att %>% mutate(log_sal = log10(pmax(sal_median, 0.05)), log_dcoast = log10(dist_coast_m),
                     log_ch = log10(pmax(channel_km, 0.5)))
preds <- c("elev_m", "log_dcoast", "log_ch", "dd_total_km_per_km2", "anthro_frac", "wl_median_cm", "frac_wl_gt0")
resp_cs <- c("log_sal", "d_p50", "d_gs")
cs_rows <- list()
for (rv in resp_cs) for (pv in preds) {
  ok <- is.finite(cs[[rv]]) & is.finite(cs[[pv]])
  if (sum(ok) < 6) next
  ct <- suppressWarnings(cor.test(cs[[rv]][ok], cs[[pv]][ok], method = "spearman"))
  # within-region (region random intercept) slope, so clustering of wells does not drive the result
  mm <- tryCatch({
    d <- cs[ok, ]; d$z <- as.numeric(scale(d[[pv]]))
    f <- lme(as.formula(paste(rv, "~ z")), random = ~ 1 | region, data = d, method = "REML")
    tt <- summary(f)$tTable["z", ]; c(beta = tt[["Value"]], p = tt[["p-value"]])
  }, error = function(e) c(beta = NA, p = NA))
  cs_rows[[length(cs_rows) + 1]] <- data.frame(response = rv, predictor = pv, n = sum(ok),
    rho = unname(ct$estimate), p_spearman = ct$p.value, beta_within_region_per_sd = mm[["beta"]],
    p_within_region = mm[["p"]])
}
cross <- bind_rows(cs_rows)
write.csv(cross, file.path(opt$out, "cross_site.csv"), row.names = FALSE)
# spatial autocorrelation of the salinity-departure relation
ok <- is.finite(cs$d_p50) & is.finite(cs$log_sal)
if (sum(ok) >= 8) {
  d <- cs[ok, ]
  res <- residuals(lm(d_p50 ~ log_sal, data = d))
  nb <- knn2nb(knearneigh(cbind(d$x + rnorm(nrow(d), 0, 1), d$y), k = 3))
  mi <- moran.test(res, nb2listw(nb, style = "W"))
  mr <- moran.test(d$log_sal, nb2listw(nb, style = "W"))
  writeLines(c(sprintf("Moran's I, residuals of d_p50 ~ log salinity (k = 3 neighbours): I = %.3f, p = %.3g",
                       mi$estimate[1], mi$p.value),
               sprintf("Moran's I, log salinity: I = %.3f, p = %.3g", mr$estimate[1], mr$p.value)),
             file.path(opt$out, "moran.txt"))
  cat(readLines(file.path(opt$out, "moran.txt")), sep = "\n")
}

# ------------------------------------------------------------------ console summary
say("\n== daily prewhitened CCF, salinity (share of wells with a significant peak, median best lag)")
print(daily %>% filter(response == "sal_ppt") %>% group_by(region, driver) %>%
        summarise(n_wells = n(), sig = sum(p_max_shift < 0.05), med_r = median(r_best), med_lag_d = median(best_lag_d),
                  .groups = "drop"), n = 100)
say("\n== daily prewhitened CCF, water level")
print(daily %>% filter(response == "wl_cm") %>% group_by(region, driver) %>%
        summarise(n_wells = n(), sig = sum(p_max_shift < 0.05), med_r = median(r_best), med_lag_d = median(best_lag_d),
                  .groups = "drop"), n = 100)
say("\n== monthly CCF, salinity")
print(monthly %>% filter(response == "sal_ppt") %>% group_by(region, driver) %>%
        summarise(n_wells = n(), sig = sum(p_max_shift < 0.05), med_r = median(r_best), med_lag_mo = median(best_lag_mo),
                  .groups = "drop"), n = 100)
say("\n== storm response, salinity")
if (nrow(storm_res)) print(storm_res %>% filter(response == "sal_ppt") %>% group_by(region, storm, date) %>%
        summarise(n = n(), med_change = median(change), n_sig = sum(p_rand < 0.05, na.rm = TRUE), .groups = "drop"), n = 100)
say("\n== cross-site")
print(cross, digits = 2, row.names = FALSE)
