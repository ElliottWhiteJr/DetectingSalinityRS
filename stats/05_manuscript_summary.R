#!/usr/bin/env Rscript
# Step 5 (stats): regional summary in the style of White & Kaplan (2021).
#
# Reads the outputs of 04_river_controls.R (pixel_groups.csv.gz, wells_departures.csv,
# hypothesis_support_summary.csv) and writes, to <run>/stats/manuscript/:
#
#   table3_regions.csv / .md   Table 3 analogue: each hypothesis True/False per region,
#                              Support (%) across regions (* >= 75%), All Correct (%),
#                              Best Supported (%)
#   table_basins.csv / .md     the same hypotheses across every river/HUC6 control unit
#   fig4_regional_kde.png      Fig. 4 analogue: upstream (control, blue) vs downstream
#                              (exposed, red) median-EVI densities per region, dashed
#                              medians, median +/- MAD labels
#   fig5_epoch_series.png      Fig. 5 analogue: epoch medians (IQR bars) per region with the
#                              change from the first to the last epoch
#   fig6_pooled.png            Fig. 6 analogue: pooled epoch series, average year (from the
#                              per-pixel harmonic fit) and pooled distribution
#   fig7_region_kde.png        Fig. 7 analogue: upstream and downstream densities by region
#                              with the pooled distribution (black)
#
# Regions are the control units of the groundwater wells, named after the 2021 regions
# (Suwannee, Big Bend, SE Louisiana, Neches); "upstream" = control pixels of those units
# and "downstream" = exposed pixels. Tests are the same as in 04 (Wilcoxon / KS, alpha 0.05,
# thinning to --n-test pixels per group).
#
# Usage: Rscript stats/05_manuscript_summary.R --run runs/v1 [--n-test 200] [--seed 1]

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

args <- commandArgs(trailingOnly = TRUE)
opt <- list(run = NULL, stats = NULL, n_test = 200, alpha = 0.05, seed = 1)
i <- 1
while (i <= length(args)) {
  k <- sub("^--", "", args[i]); k <- gsub("-", "_", k)
  opt[[k]] <- args[i + 1]; i <- i + 2
}
if (is.null(opt$run)) stop("--run is required")
opt$n_test <- as.integer(opt$n_test); opt$alpha <- as.numeric(opt$alpha)
set.seed(as.integer(opt$seed))
sdir <- if (is.null(opt$stats)) file.path(opt$run, "stats") else opt$stats
out <- file.path(sdir, "manuscript")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(sprintf(...), "\n")

UP <- "#0000FF"; DOWN <- "#FF0000"                       # manuscript colours
REG_COL <- c("Suwannee" = "#FF0000", "Big Bend" = "#0000FF", "SE Louisiana" = "#008000",
             "Neches" = "#FFA500")
REGION_OF <- c("Florida/Suwannee River" = "Suwannee", "Florida/Big Bend" = "Big Bend",
               "Louisiana" = "SE Louisiana", "Texas" = "Neches")

# ------------------------------------------------------------------ data
px <- read.csv(file.path(sdir, "pixel_groups.csv.gz"), colClasses = c(huc8 = "character",
                                                                      huc6 = "character"))
px$ctrl1 <- as.logical(px$ctrl1); px$ctrl6 <- as.logical(px$ctrl6)
w <- read.csv(file.path(sdir, "wells_departures.csv"))
w$region2 <- ifelse(w$region %in% names(REGION_OF), REGION_OF[w$region], w$region)
reg_units <- w %>% filter(!is.na(ctrl_unit)) %>% distinct(region2, ctrl_unit)
regions <- intersect(names(REG_COL), unique(reg_units$region2))
regions <- c(regions, setdiff(unique(reg_units$region2), regions))
say("regions: %s", paste(sprintf("%s [%s]", regions,
    sapply(regions, function(r) paste(reg_units$ctrl_unit[reg_units$region2 == r], collapse = ", "))),
    collapse = "; "))

epochs <- sort(unique(px$epoch)); first_ep <- epochs[1]; last_ep <- epochs[length(epochs)]
ep_mid <- sapply(strsplit(epochs, "-"), function(v) mean(as.numeric(v)))

ctrl_of_unit <- function(d, u) {
  if (startsWith(u, "H6:")) d$ctrl6 & d$huc6 == substring(u, 4) else d$ctrl1 & d$basin1 == u
}
# control (upstream) and exposed (downstream) rows of a set of units, deduplicated by pixel
region_rows <- function(d, units) {
  k <- Reduce(`|`, lapply(units, function(u) ctrl_of_unit(d, u)), FALSE)
  e <- d$group == "exposed" & d$ctrl_unit %in% units
  list(up = k, down = e)
}
# per-unit control medians per epoch -> departures of the exposed pixels
ctrl_ref <- bind_rows(lapply(unique(px$ctrl_unit[!is.na(px$ctrl_unit)]), function(u) {
  px[ctrl_of_unit(px, u), ] %>% group_by(epoch) %>%
    summarise(ctrl_p50 = median(p50, na.rm = TRUE), .groups = "drop") %>% mutate(ctrl_unit = u)
}))
px <- px %>% left_join(ctrl_ref, by = c("ctrl_unit", "epoch")) %>% mutate(d_p50 = p50 - ctrl_p50)
chg <- px %>% filter(epoch %in% c(first_ep, last_ep)) %>%
  select(pid, epoch, p50, d_p50, gs_ds) %>%
  pivot_wider(names_from = epoch, values_from = c(p50, d_p50, gs_ds)) %>%
  transmute(pid, ch_p50 = .data[[paste0("p50_", last_ep)]] - .data[[paste0("p50_", first_ep)]],
            ch_d_p50 = .data[[paste0("d_p50_", last_ep)]] - .data[[paste0("d_p50_", first_ep)]],
            ch_gs_ds = .data[[paste0("gs_ds_", last_ep)]] - .data[[paste0("gs_ds_", first_ep)]])
last <- px %>% filter(epoch == last_ep) %>% left_join(chg, by = "pid")

# ------------------------------------------------------------------ tests (as in 04)
thin <- function(v) { v <- v[is.finite(v)]; if (length(v) > opt$n_test) sample(v, opt$n_test) else v }
two <- function(x, y, alt) {
  x <- thin(x); y <- thin(y)
  if (length(x) < 5 || length(y) < 5) return(c(p = NA, eff = NA))
  p <- suppressWarnings(wilcox.test(x, y, alternative = alt, exact = FALSE))$p.value
  c(p = p, eff = median(x) - median(y))
}
one <- function(x, alt) {
  x <- thin(x)
  if (length(x) < 5) return(c(p = NA, eff = NA))
  c(p = suppressWarnings(wilcox.test(x, mu = 0, alternative = alt, exact = FALSE))$p.value,
    eff = median(x))
}
ks2 <- function(x, y) {
  x <- thin(x); y <- thin(y)
  if (length(x) < 5 || length(y) < 5) return(c(p = NA, eff = NA))
  k <- suppressWarnings(ks.test(x, y)); c(p = k$p.value, eff = unname(k$statistic))
}
HYP <- c(H1A = "H1A: median EVI down < up", H1B = "H1B: EVI distribution down ≠ up",
         H2A = "H2A: slope EVI down < 0", H2C = "H2C: median EVI down, last < first epoch",
         H2B = "H2B: EVI down:up gap widens", H3A = "H3A: median EVI GS down < up",
         H3B = "H3B: median EVI DS down > up", H3C = "H3C: median EVI GS:DS down < up",
         H3D = "H3D: change in GS:DS down < up")
run_tests <- function(d, units) {
  r <- region_rows(d, units); U <- d[r$up, ]; D <- d[r$down, ]
  res <- rbind(H1A = two(D$p50, U$p50, "less"), H1B = ks2(D$p50, U$p50),
               H2A = one(D$slope, "less"), H2C = one(D$ch_p50, "less"),
               H2B = one(D$ch_d_p50, "less"), H3A = two(D$gs, U$gs, "less"),
               H3B = two(D$ds, U$ds, "greater"), H3C = two(D$gs_ds, U$gs_ds, "less"),
               H3D = two(D$ch_gs_ds, U$ch_gs_ds, "less"))
  ok <- !is.na(res[, "p"]) & res[, "p"] < opt$alpha &
    ifelse(rownames(res) == "H1B", TRUE,
           ifelse(rownames(res) == "H3B", res[, "eff"] > 0, res[, "eff"] < 0))
  data.frame(hypothesis = rownames(res), p = res[, "p"], eff = res[, "eff"], supported = ok,
             n_up = sum(r$up), n_down = sum(r$down), row.names = NULL)
}
reg_tests <- bind_rows(lapply(regions, function(g) {
  run_tests(last, reg_units$ctrl_unit[reg_units$region2 == g]) %>% mutate(region = g)
}))
write.csv(reg_tests, file.path(out, "region_tests_detail.csv"), row.names = FALSE)

table3 <- function(t, cols, col_label) {
  t <- t %>% mutate(val = ifelse(is.na(p), "n/a", ifelse(supported, "True", "False")))
  wide <- t %>% select(hypothesis, all_of(col_label), val) %>%
    pivot_wider(names_from = all_of(col_label), values_from = val)
  wide <- wide[match(names(HYP), wide$hypothesis), c("hypothesis", cols)]
  sup <- t %>% filter(!is.na(p)) %>% group_by(hypothesis) %>%
    summarise(pct = 100 * mean(supported), n = n(), .groups = "drop")
  wide$support <- sup$pct[match(wide$hypothesis, sup$hypothesis)]
  best <- sup$hypothesis[sup$pct >= 75]
  allc <- sapply(cols, function(c) { v <- wide[[c]][wide[[c]] != "n/a"]
    if (length(v)) 100 * mean(v == "True") else NA })
  bests <- sapply(cols, function(c) {
    v <- wide[[c]][wide$hypothesis %in% best & wide[[c]] != "n/a"]
    if (length(v)) 100 * mean(v == "True") else NA })
  lab <- HYP[wide$hypothesis]
  body <- data.frame(Hypothesis = lab, wide[, cols, drop = FALSE], check.names = FALSE)
  body$`Support (%)` <- ifelse(is.na(wide$support), "n/a",
                               paste0(round(wide$support), ifelse(wide$support >= 75, "*", "")))
  foot <- rbind(c("All Correct (%)", round(allc), round(mean(allc, na.rm = TRUE))),
                c("Best Supported (%)ᵃ", round(bests), round(mean(bests, na.rm = TRUE))))
  colnames(foot) <- colnames(body)
  rbind(body, foot)
}
md <- function(tab, file, title, note) {
  con <- file(file, "w")
  writeLines(c(title, "", paste("|", paste(colnames(tab), collapse = " | "), "|"),
               paste("|", paste(rep("---", ncol(tab)), collapse = " | "), "|"),
               apply(tab, 1, function(r) paste("|", paste(r, collapse = " | "), "|")), "", note), con)
  close(con)
}
NOTE <- "ᵃ “Best-supported” hypotheses were those supported at ≥75% across columns. * ≥75%."
t3 <- table3(reg_tests, regions, "region")
write.csv(t3, file.path(out, "table3_regions.csv"), row.names = FALSE)
md(t3, file.path(out, "table3_regions.md"),
   sprintf("Table 3. Results of hypothesis testing in each region (epoch %s; changes %s → %s).",
           last_ep, first_ep, last_ep), NOTE)
cat(paste(readLines(file.path(out, "table3_regions.md")), collapse = "\n"), "\n\n")

# basin scale: every control unit with both groups
units_all <- sort(unique(last$ctrl_unit[last$group == "exposed" & !is.na(last$ctrl_unit)]))
bas <- bind_rows(lapply(units_all, function(u) run_tests(last, u) %>% mutate(unit = u)))
bas <- bas %>% filter(n_up >= 10, n_down >= 10)
unit_lab <- px %>% filter(!is.na(ctrl_unit)) %>% group_by(ctrl_unit) %>%
  summarise(river = names(which.max(table(river_name, useNA = "no")))[1], .groups = "drop")
write.csv(bas %>% left_join(unit_lab, by = c("unit" = "ctrl_unit")),
          file.path(out, "basin_tests_detail.csv"), row.names = FALSE)
if (nrow(bas)) {
  bsum <- bas %>% group_by(hypothesis) %>%
    summarise(`Units tested` = n(), `Supported` = sum(supported),
              `Support (%)` = round(100 * mean(supported)), .groups = "drop")
  bsum <- bsum[match(names(HYP), bsum$hypothesis), ]
  bsum$`Support (%)` <- paste0(bsum$`Support (%)`, ifelse(bsum$`Support (%)` >= 75, "*", ""))
  bt <- data.frame(Hypothesis = HYP[bsum$hypothesis], bsum[, -1], check.names = FALSE)
  write.csv(bt, file.path(out, "table_basins.csv"), row.names = FALSE)
  md(bt, file.path(out, "table_basins.md"),
     sprintf("Table S. Hypothesis support across %d river/HUC6 control units with ≥10 control and exposed pixels.",
             length(unique(bas$unit))), "* ≥75% of units.")
}

# ------------------------------------------------------------------ figures (base R, as published)
mad1 <- function(x) median(abs(x - median(x, na.rm = TRUE)), na.rm = TRUE)
kde <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 5) return(list(x = numeric(0), y = numeric(0)))
  density(x, bw = "nrd0", from = 0, to = 0.8, n = 256)
}
lines_kde <- function(d, ...) if (length(d$x)) lines(d$x, d$y, ...)
med <- function(x) if (any(is.finite(x))) median(x, na.rm = TRUE) else NA
png_open <- function(f, w = 7.5, h = 6) png(file.path(out, f), width = w, height = h, units = "in", res = 300, type = "cairo")
panel_kde <- function(u, d, title, legend = FALSE, ymax = NULL) {
  du <- kde(u); dd <- kde(d)
  ym <- if (is.null(ymax)) max(c(du$y, dd$y, 1)) * 1.1 else ymax
  plot(NA, xlim = c(0, 0.8), ylim = c(0, ym), xlab = "EVI", ylab = "Density", main = title,
       las = 0, font.main = 2, cex.main = 1.2)
  abline(h = 0, col = "grey70")
  lines_kde(du, col = UP, lwd = 4); lines_kde(dd, col = DOWN, lwd = 4)
  if (is.finite(med(u))) abline(v = med(u), col = UP, lty = 2, lwd = 4)
  if (is.finite(med(d))) abline(v = med(d), col = DOWN, lty = 2, lwd = 4)
  usr <- par("usr")
  text(usr[2] - 0.02, usr[4] * 0.88, sprintf("%.2f \u00b1 %.2f", median(u, na.rm = TRUE), mad1(u)),
       col = UP, adj = 1, font = 2, cex = 1.1)
  text(usr[2] - 0.02, usr[4] * 0.76, sprintf("%.2f \u00b1 %.2f", median(d, na.rm = TRUE), mad1(d)),
       col = DOWN, adj = 1, font = 2, cex = 1.1)
  text(usr[2] - 0.02, usr[4] * 0.65, sprintf("n = %d / %d", sum(is.finite(u)), sum(is.finite(d))),
       adj = 1, cex = 0.75)
  if (legend)
    legend("topleft", c("Upstream", "Downstream", "KDE", "Median"), col = c(UP, DOWN, 1, 1),
           pch = c(15, 15, NA, NA), lty = c(NA, NA, 1, 2), lwd = c(NA, NA, 3, 3), bty = "n", cex = 0.9)
}
abc <- function(i) LETTERS[i]

# Fig. 4: regional KDEs of median EVI (last epoch)
nr <- ceiling(length(regions) / 2)
png_open("fig4_regional_kde.png", 7.5, 3 * nr)
par(mfrow = c(nr, 2), mar = c(4, 4, 2.5, 1), mgp = c(2.2, 0.7, 0))
for (j in seq_along(regions)) {
  r <- region_rows(last, reg_units$ctrl_unit[reg_units$region2 == regions[j]])
  panel_kde(last$p50[r$up], last$p50[r$down], sprintf("%s) %s", abc(j), regions[j]), legend = j == 2)
}
dev.off()

# Fig. 5: epoch series per region (median, IQR) with change first -> last epoch
ser <- function(d, sel) {
  d[sel, ] %>% group_by(epoch) %>%
    filter(is.finite(p50)) %>%
    summarise(m = median(p50), lo = quantile(p50, .25), hi = quantile(p50, .75), .groups = "drop") %>%
    mutate(x = ep_mid[match(epoch, epochs)])
}
png_open("fig5_epoch_series.png", 7.5, 3 * nr)
par(mfrow = c(nr, 2), mar = c(4, 4, 2.5, 1), mgp = c(2.2, 0.7, 0))
for (j in seq_along(regions)) {
  units <- reg_units$ctrl_unit[reg_units$region2 == regions[j]]
  r <- region_rows(px, units); su <- ser(px, r$up); sd <- ser(px, r$down)
  rl <- region_rows(last, units)
  pu <- one(last$ch_p50[rl$up], "less"); pd <- one(last$ch_p50[rl$down], "less")
  plot(NA, xlim = range(ep_mid) + c(-3, 3), ylim = c(0, 1), xlab = "Epoch (centre year)", ylab = "EVI",
       main = sprintf("%s) %s", abc(j), regions[j]), font.main = 2, cex.main = 1.2)
  for (s in list(list(su, UP, -0.4), list(sd, DOWN, 0.4))) {
    arrows(s[[1]]$x + s[[3]], s[[1]]$lo, s[[1]]$x + s[[3]], s[[1]]$hi, angle = 90, code = 3,
           length = 0.03, col = s[[2]], lwd = 2)
    lines(s[[1]]$x + s[[3]], s[[1]]$m, col = s[[2]], lwd = 3, type = "o", pch = 16)
  }
  legend("topleft", bty = "o", bg = "white", cex = 0.8, text.font = 2, text.col = c(UP, DOWN),
         legend = c(sprintf("Up \u0394median = %+.3f; p = %.2g", pu["eff"], pu["p"]),
                    sprintf("Down \u0394median = %+.3f; p = %.2g", pd["eff"], pd["p"])))
}
dev.off()

# Fig. 6: pooled across regions
allu <- unique(reg_units$ctrl_unit)
rp <- region_rows(px, allu); rl <- region_rows(last, allu)
png_open("fig6_pooled.png", 7.5, 7.5)
layout(matrix(c(1, 1, 2, 3), 2, byrow = TRUE))
par(mar = c(4, 4, 2.5, 1), mgp = c(2.2, 0.7, 0))
su <- ser(px, rp$up); sd <- ser(px, rp$down)
pu <- one(last$ch_p50[rl$up], "less"); pd <- one(last$ch_p50[rl$down], "less")
plot(NA, xlim = range(ep_mid) + c(-3, 3), ylim = c(0, 0.8), xlab = "Epoch (centre year)", ylab = "EVI",
     main = "A) Timeseries", font.main = 2, cex.main = 1.3)
for (s in list(list(su, UP, -0.4), list(sd, DOWN, 0.4))) {
  arrows(s[[1]]$x + s[[3]], s[[1]]$lo, s[[1]]$x + s[[3]], s[[1]]$hi, angle = 90, code = 3,
         length = 0.03, col = s[[2]], lwd = 2)
  lines(s[[1]]$x + s[[3]], s[[1]]$m, col = s[[2]], lwd = 3, type = "o", pch = 16)
}
if (is.finite(med(last$p50[rl$up]))) abline(h = med(last$p50[rl$up]), col = UP)
if (is.finite(med(last$p50[rl$down]))) abline(h = med(last$p50[rl$down]), col = DOWN)
text(min(ep_mid) - 3, 0.78, sprintf("Up \u0394median = %+.3f; p = %.2g", pu["eff"], pu["p"]), col = UP, font = 2, adj = 0)
text(min(ep_mid) - 3, 0.71, sprintf("Down \u0394median = %+.3f; p = %.2g", pd["eff"], pd["p"]), col = DOWN, font = 2, adj = 0)
# average year from the harmonic fit: mean + amp * cos(2 pi (doy - peak) / 365.25)
avg_year <- function(d) {
  if (!nrow(d) || !any(is.finite(d$mean))) return(rep(NA, 12))
  doy <- (seq_len(12) - 0.5) * 365.25 / 12
  pk <- atan2(median(sin(2 * pi * d$peak_doy / 365.25), na.rm = TRUE),
              median(cos(2 * pi * d$peak_doy / 365.25), na.rm = TRUE)) * 365.25 / (2 * pi)
  median(d$mean, na.rm = TRUE) + median(d$amp, na.rm = TRUE) * cos(2 * pi * (doy - pk) / 365.25)
}
plot(1:12, avg_year(last[rl$up, ]), type = "l", col = UP, lwd = 4, ylim = c(0, 0.8), xlab = "Month",
     ylab = "EVI", main = "B) Average Year", font.main = 2, cex.main = 1.3)
lines(1:12, avg_year(last[rl$down, ]), col = DOWN, lwd = 4)
legend("topright", c("Upstream", "Downstream"), col = c(UP, DOWN), pch = 15, bty = "n")
panel_kde(last$p50[rl$up], last$p50[rl$down], "C) Distribution")
dev.off()

# Fig. 7: distributions by region with pooled (black)
png_open("fig7_region_kde.png", 7.5, 3.6)
par(mfrow = c(1, 2), mar = c(4, 4, 2.5, 1), mgp = c(2.2, 0.7, 0))
for (side in c("up", "down")) {
  dens <- lapply(regions, function(g) {
    r <- region_rows(last, reg_units$ctrl_unit[reg_units$region2 == g]); kde(last$p50[r[[side]]]) })
  pooled <- last$p50[rl[[side]]]
  dp <- kde(pooled)
  ym <- max(c(unlist(lapply(dens, `[[`, "y")), dp$y, 1)) * 1.05
  plot(NA, xlim = c(0, 0.8), ylim = c(0, ym), xlab = "EVI", ylab = "Density",
       main = if (side == "up") "A) Upstream" else "B) Downstream", font.main = 2, cex.main = 1.2)
  for (j in seq_along(regions)) lines_kde(dens[[j]], col = REG_COL[regions[j]], lwd = 3)
  lines_kde(dp, col = "black", lwd = 6)
  if (is.finite(med(pooled))) abline(v = med(pooled), lty = 2, lwd = 3)
  if (side == "up")
    legend("topleft", c(regions, "Pooled", "Median"), col = c(REG_COL[regions], "black", "black"),
           pch = c(rep(15, length(regions) + 1), NA), lty = c(rep(NA, length(regions) + 1), 2),
           lwd = c(rep(NA, length(regions) + 1), 3), bty = "n", cex = 0.8)
}
dev.off()
say("manuscript-style tables and figures -> %s", out)
