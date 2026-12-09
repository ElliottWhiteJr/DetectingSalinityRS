#!/usr/bin/env Rscript
# Figure for stats/06_well_drivers.R (manuscript style, base R).
#   Rscript stats/06b_well_drivers_figure.R --res runs/v1/drivers/out --wells wells/out/wells_daily.csv \
#       --att runs/v1/drivers/well_attributes.csv --out runs/v1/stats/manuscript/fig9_well_drivers.png
# A) share of wells with a significant prewhitened cross-correlation (shift-null corrected), salinity vs water level
# B) median prewhitened CCF by lag for discharge and rainfall
# C) Hurricane Hermine (2016-09-02): salinity and water level at the Suwannee wells, days from landfall
# D) salinity vs distance to coast, within regions

args <- commandArgs(trailingOnly = TRUE)
opt <- list(res = "runs/v1/drivers/out", wells = "wells/out/wells_daily.csv",
            att = "runs/v1/drivers/well_attributes.csv", out = "runs/v1/stats/manuscript/fig9_well_drivers.png")
for (i in seq_len(length(args) %/% 2) * 2 - 1) opt[[sub("^--", "", args[i])]] <- args[i + 1]
d <- read.csv(file.path(opt$res, "ccf_daily_summary.csv"))
cv <- read.csv(file.path(opt$res, "ccf_daily_curves.csv"))
wd <- read.csv(opt$wells, check.names = FALSE); wd$date <- as.Date(wd$Date)
att <- read.csv(opt$att)
REG <- c("Florida/Suwannee River" = "#0072B2", "Florida/Big Bend" = "#009E73", "Louisiana" = "#D55E00", "Texas" = "#CC79A7")
LAB <- c("Florida/Suwannee River" = "Suwannee", "Florida/Big Bend" = "Big Bend", "Louisiana" = "Barataria", "Texas" = "Neches")
DRV <- c(rain_daily = "Rain (daily)", rain_3day = "Rain (3-day)", discharge = "River discharge",
         gage_height = "River stage", spec_cond = "River conductance", salinity = "River salinity")

png(opt$out, width = 3000, height = 2300, res = 300, type = "cairo")
par(mfrow = c(2, 2), mar = c(4.3, 4.6, 2.3, 1), las = 1, cex = 0.8, mgp = c(2.7, 0.7, 0))

# A
par(mar = c(4.3, 7.6, 2.3, 1))
m <- sapply(names(DRV), function(v) sapply(c("sal_ppt", "wl_cm"), function(r) {
  s <- d[d$driver == v & d$response == r, ]; if (!nrow(s)) NA else 100 * mean(s$p_max_shift < 0.05) }))
nn <- sapply(names(DRV), function(v) sum(d$driver == v & d$response == "sal_ppt"))
bp <- barplot(m, beside = TRUE, horiz = TRUE, names.arg = DRV, col = c("#b2182b", "#4393c3"), border = NA,
              xlim = c(0, 100), xlab = "Wells with a significant link (%)", cex.names = 0.85,
              main = "A) Daily cross-correlation, prewhitened", adj = 0, font.main = 1)
abline(v = 5, lty = 2, col = "grey40")
text(5, max(bp) + 0.9, "5% expected by chance", pos = 4, cex = 0.65, col = "grey30", xpd = NA)
legend("bottomright", bty = "n", fill = c("#b2182b", "#4393c3"), border = NA, cex = 0.8,
       legend = c("Porewater salinity", "Well water level"))

# B
par(mar = c(4.3, 4.6, 2.3, 1))
plot(NA, xlim = c(0, 60), ylim = c(-0.35, 0.45), xlab = "Lag (days, driver leads)", ylab = "Median prewhitened r",
     main = "B) Response by lag", adj = 0, font.main = 1)
abline(h = 0, col = "grey60")
ci <- median(cv$ci, na.rm = TRUE); rect(-5, -ci, 65, ci, col = adjustcolor("grey80", 0.5), border = NA)
for (v in c("discharge", "rain_daily")) for (r in c("sal_ppt", "wl_cm")) {
  s <- cv[cv$driver == v & cv$response == r, ]
  a <- aggregate(r ~ lag, data = s, FUN = median)
  lines(a$lag, a$r, lwd = 2.5, col = if (r == "sal_ppt") "#b2182b" else "#4393c3", lty = if (v == "discharge") 1 else 3)
}
legend("topright", bty = "n", cex = 0.75, lwd = 2.5, col = c("#4393c3", "#4393c3", "#b2182b", "#b2182b"),
       lty = c(1, 3, 1, 3), legend = c("Water level ~ discharge", "Water level ~ rain", "Salinity ~ discharge", "Salinity ~ rain"))
legend("bottomright", bty = "n", cex = 0.7, fill = adjustcolor("grey80", 0.5), border = NA, legend = "95% band (median n)")

# C
par(mar = c(4.3, 4.6, 2.3, 4.2))
t0 <- as.Date("2016-09-02"); w <- att$well[att$region == "Florida/Suwannee River"]
k <- which(wd$date >= t0 - 45 & wd$date <= t0 + 75); dd <- as.numeric(wd$date[k] - t0)
plot(NA, xlim = range(dd), ylim = c(0, 20), xlab = "Days from Hurricane Hermine landfall (2016-09-02)",
     ylab = "Porewater salinity at ~1 m (ppt)", main = "C) Storm surge, Suwannee wells", adj = 0, font.main = 1)
abline(v = 0, lty = 2)
for (x in w) { v <- wd[[paste0(x, "|sal_ppt")]][k]; if (any(is.finite(v))) lines(dd, v, col = adjustcolor("#b2182b", 0.7), lwd = 1.5) }
par(new = TRUE)
wl <- sapply(w, function(x) wd[[paste0(x, "|wl_cm")]][k]); wlm <- apply(wl, 1, median, na.rm = TRUE)
plot(dd, wlm, type = "l", col = "#4393c3", lwd = 2, axes = FALSE, xlab = "", ylab = "", ylim = c(-100, 250))
axis(4, col.axis = "#4393c3", cex.axis = 0.8); mtext("Median water level above soil surface (cm)", side = 4, line = 2.6, las = 0, cex = 0.7, col = "#4393c3")
legend("topleft", bty = "n", cex = 0.75, lwd = c(1.5, 2), col = c("#b2182b", "#4393c3"),
       legend = c("Salinity, each well", "Water level, median"))

# D
par(mar = c(4.3, 4.6, 2.3, 1))
plot(att$dist_coast_m / 1000, pmax(att$sal_median, 0.05), log = "xy", pch = 19, cex = 1.3, col = REG[att$region],
     xlab = "Distance to coast (km)", ylab = "Median porewater salinity (ppt)",
     main = "D) Salinity and distance to coast", adj = 0, font.main = 1)
for (r in names(REG)) { s <- att[att$region == r & is.finite(att$sal_median), ]
  if (nrow(s) > 2) { f <- lm(log10(pmax(sal_median, 0.05)) ~ log10(dist_coast_m / 1000), data = s)
    xs <- range(s$dist_coast_m / 1000); lines(xs, 10^predict(f, data.frame(dist_coast_m = xs * 1000)), col = REG[r], lwd = 2.5) } }
legend("topright", bty = "n", pch = 19, col = REG, legend = LAB[names(REG)], cex = 0.8)
invisible(dev.off())
cat("->", opt$out, "\n")
