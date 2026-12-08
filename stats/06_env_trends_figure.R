#!/usr/bin/env Rscript
# Environmental trends figure (manuscript style, base R) from pipeline/05_environment.py outputs.
#
#   Rscript stats/06_env_trends_figure.R --env runs/v1/env --out runs/v1/stats/manuscript/fig8_env_trends.png
#
# A) Oct-Mar rainfall, B) annual PDSI, C) tropical storms (TS+) within 100 mi: regional means
#    of the HUC8 series with the Sen slope and Mann-Kendall p.
# D) USGS surface-water site trends (% of site mean per yr), E) water-level trends (cm/yr),
# F) share of sites with a significant (p < 0.05) rise or fall.
# Also writes env_trends_regional.csv next to the figure.

args <- commandArgs(trailingOnly = TRUE)
opt <- list(env = "runs/v1/env", out = "runs/v1/stats/manuscript/fig8_env_trends.png",
            last_year = 2025, buffer = 100)
for (i in seq_len(length(args) %/% 2) * 2 - 1) opt[[sub("^--", "", args[i])]] <- args[i + 1]
opt$last_year <- as.numeric(opt$last_year); opt$buffer <- as.numeric(opt$buffer)

REGION <- function(h) ifelse(substr(h, 1, 4) %in% c("0311", "0312"), "Big Bend & Suwannee, FL",
                      ifelse(substr(h, 1, 4) == "0809", "Barataria, LA",
                      ifelse(substr(h, 1, 4) == "1202", "Neches, TX", NA)))
REGIONS <- c("Big Bend & Suwannee, FL", "Barataria, LA", "Neches, TX")
COL <- c("Big Bend & Suwannee, FL" = "#0072B2", "Barataria, LA" = "#D55E00", "Neches, TX" = "#CC79A7")

rd <- function(f) read.csv(file.path(opt$env, f), colClasses = c(huc8 = "character"))
sen <- function(x, y) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]
  ij <- combn(length(x), 2)
  s <- (y[ij[2, ]] - y[ij[1, ]]) / (x[ij[2, ]] - x[ij[1, ]])
  b <- median(s[is.finite(s)])
  list(slope = b, intercept = median(y - b * x),
       p = suppressWarnings(cor.test(x, y, method = "kendall", exact = FALSE)$p.value), n = length(x))
}
regional <- function(d, v) {
  d <- d[d$year <= opt$last_year, ]
  d$region <- REGION(d$huc8)
  aggregate(d[[v]], by = list(region = d$region, year = d$year), FUN = mean, na.rm = TRUE)
}
fmt_p <- function(p) if (p < 0.001) "p < 0.001" else sprintf("p = %.2f", p)

rain <- regional(rd("rainfall_annual.csv"), "prcp_mm_octmar")
pdsi <- regional(rd("pdsi_annual.csv"), "pdsi_annual")
st <- rd("storm_annual.csv"); st <- st[st$buffer_mi == opt$buffer, ]
storm <- regional(st, "n_ts_plus")

tr <- read.csv(file.path(opt$env, "trends_temporal.csv"), colClasses = c(huc8 = "character"))
tr <- tr[tr$scale != "huc8", ]
tr$region <- REGION(tr$huc8)
tr$sig <- tr$mk_p < 0.05

png(opt$out, width = 3000, height = 2000, res = 300, type = "cairo")
par(mfrow = c(2, 3), oma = c(1.6, 0, 0, 0), mar = c(4.2, 4.6, 2.2, 0.8), las = 1, cex = 0.78, mgp = c(2.6, 0.7, 0))
out <- list()
series_panel <- function(d, lab, ylab, unit, digits = 1, counts = FALSE) {
  plot(NA, xlim = range(d$year), ylim = range(d$x, na.rm = TRUE) * c(1, 1.12), xlab = "Year", ylab = ylab,
       main = lab, adj = 0, font.main = 1)
  y0 <- par("usr")[4]
  for (k in seq_along(REGIONS)) {
    r <- REGIONS[k]; s <- d[d$region == r, ]
    lines(s$year, s$x, col = adjustcolor(COL[r], 0.55), lwd = 1)
    f <- sen(s$year, s$x)
    if (counts) {  # Sen slope is 0 for sparse counts: show a 10-yr running mean and the change per decade
      rm <- stats::filter(s$x, rep(1 / 10, 10), sides = 2)
      lines(s$year, rm, col = COL[r], lwd = 3, lty = if (f$p < 0.05) 1 else 2)
      g <- suppressWarnings(glm(round(s$x * 100) ~ s$year, family = quasipoisson))
      txt <- sprintf("%+.0f%% per decade, %s", 100 * (exp(10 * coef(g)[2]) - 1), fmt_p(f$p))
    } else {
      lines(range(s$year), f$intercept + f$slope * range(s$year), col = COL[r], lwd = 3,
            lty = if (f$p < 0.05) 1 else 2)
      txt <- sprintf("%+.*f %s/yr, %s", digits, f$slope, unit, fmt_p(f$p))
    }
    mtext(txt, side = 3, line = -1 - 0.9 * (k - 1), adj = 0.03, cex = 0.62, col = COL[r])
    out[[length(out) + 1]] <<- data.frame(panel = lab, region = r, sen_slope_per_yr = f$slope, mk_p = f$p,
                                         n_years = f$n, first = min(s$year), last = max(s$year))
  }
}
series_panel(rain, "A) Oct-Mar rainfall", "Oct-Mar precipitation (mm)", "mm")
series_panel(pdsi, "B) Drought (PDSI)", "Annual mean PDSI", "", digits = 3)
abline(h = 0, col = "grey60", lty = 3)
series_panel(storm, sprintf("C) Tropical storms within %g mi", opt$buffer),
             "Storms >= 34 kt per year (HUC8 mean)", "", digits = 3, counts = TRUE)


site_panel <- function(vars, labels, scale_fun, lab, xlab) {
  par(mar = c(4.2, 6.6, 2.2, 0.8))
  s <- tr[tr$variable %in% vars, ]
  s$v <- factor(s$variable, levels = vars)
  s$x <- scale_fun(s)
  yy <- as.numeric(s$v) + (match(s$region, REGIONS) - 2) * 0.22
  plot(s$x, yy, ylim = c(0.5, length(vars) + 0.5), yaxt = "n", ylab = "", xlab = xlab,
       pch = ifelse(s$sig, 19, 1), col = COL[s$region], cex = 1.1, main = lab, adj = 0, font.main = 1)
  axis(2, at = seq_along(vars), labels = labels, cex.axis = 0.9)
  abline(v = 0, lty = 2)
  for (k in seq_along(vars)) {
    m <- median(s$x[s$v == vars[k]], na.rm = TRUE)
    segments(m, k - 0.42, m, k + 0.42, lwd = 2.5)
  }
}
site_panel(c("discharge_cfs", "spec_cond_uScm", "salinity_ppt"),
           c("Discharge", "Specific\nconductance", "Salinity"),
           function(s) 100 * s$sen_slope_per_yr / abs(s$mean),
           "D) River gages: flow and salinity", "Sen slope (% of site mean per yr)")
site_panel(c("gage_height_ft", "gw_depth_below_lsd_ft"),
           c("Gage height", "Groundwater\ndepth"),
           function(s) 30.48 * s$sen_slope_per_yr,
           "E) Water levels", "Sen slope (cm/yr)")
legend("bottomright", bty = "n", cex = 0.75, pch = c(19, 1, NA), lty = c(NA, NA, 1), lwd = c(NA, NA, 2.5),
       legend = c("p < 0.05", "not significant", "median"))

par(mar = c(4.2, 5.6, 2.2, 3.2))
vars <- c("discharge_cfs", "spec_cond_uScm", "salinity_ppt", "gage_height_ft", "gw_depth_below_lsd_ft")
labs <- c("Discharge", "Spec. cond.", "Salinity", "Gage height", "GW depth")
m <- sapply(vars, function(v) {
  s <- tr[tr$variable == v, ]
  c(up = sum(s$sig & s$sen_slope_per_yr > 0), down = sum(s$sig & s$sen_slope_per_yr < 0),
    ns = sum(!s$sig)) / nrow(s) * 100
})
n <- sapply(vars, function(v) sum(tr$variable == v))
bp <- barplot(m, horiz = TRUE, names.arg = labs, col = c("#b2182b", "#2166ac", "grey85"), border = NA,
              xlab = "Sites (%)", main = "F) Sites with significant trends", adj = 0, font.main = 1,
              cex.names = 0.9, xlim = c(0, 100))
text(101, bp, sprintf("n = %d", n), xpd = NA, adj = 0, cex = 0.7)

par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); plot.new()
lg <- c(REGIONS, "Panel F:", "rising", "falling", "no trend")
legend("bottom", horiz = TRUE, bty = "n", cex = 0.8, xpd = NA, inset = c(0, -0.005),
       text.width = strwidth(lg, cex = 0.8) * 1.05,
       col = c(COL, NA, NA, NA, NA), lwd = c(3, 3, 3, NA, NA, NA, NA),
       fill = c(NA, NA, NA, NA, "#b2182b", "#2166ac", "grey85"), border = NA, legend = lg)
invisible(dev.off())

res <- do.call(rbind, out)
write.csv(res, sub("\\.png$", "_regional.csv", opt$out), row.names = FALSE)
print(res, digits = 3, row.names = FALSE)
cat("->", opt$out, "\n")
