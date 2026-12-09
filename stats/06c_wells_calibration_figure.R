# Well calibration figure: departure from river control vs well salinity.
# Usage: Rscript stats/06c_wells_calibration_figure.R <wells_departures.csv> <out.png> [within_region.csv]
# Pooled Spearman, plus a within-region test: Spearman of region-centred ranks with a
# within-region permutation p (4999), and an lme slope (region random intercept).
args <- commandArgs(trailingOnly = TRUE)
d <- read.csv(args[1]); out <- args[2]
wout <- if (length(args) >= 3) args[3] else sub("\\.png$", "_within_region.csv", out)
d <- d[is.finite(d$sal_median), ]
cols <- c("Florida/Suwannee River" = "#0072B2", "Florida/Big Bend" = "#009E73",
          "Louisiana" = "#D55E00", "Texas" = "#CC79A7")
labs <- c("Suwannee", "Big Bend", "SE Louisiana", "Neches")

rk <- function(v, g) ave(v, g, FUN = function(z) (rank(z) - mean(rank(z))) / length(z))
within <- function(x, m) {
  stat <- function(y) cor(rk(log(x$sal_median), x$region), rk(y, x$region))
  r0 <- stat(x[[m]])
  set.seed(1); null <- replicate(4999, stat(ave(x[[m]], x$region, FUN = sample)))
  f <- nlme::lme(as.formula(paste(m, "~ log(sal_median)")), random = ~1 | region, data = x)
  tt <- summary(f)$tTable[2, ]
  data.frame(metric = m, n = nrow(x), within_rho = r0, perm_p = (1 + sum(abs(null) >= abs(r0))) / 5000,
             lme_slope_per_log_ppt = tt[[1]], lme_p = tt[[5]])
}
W <- do.call(rbind, lapply(c("d_p50", "d_gs", "d_ds", "d_gs_ds", "d_amp"), function(m)
  within(d[is.finite(d[[m]]), ], m)))
write.csv(W, wout, row.names = FALSE)

png(out, width = 2400, height = 1300, res = 300, type = "cairo")
par(mfrow = c(1, 2), mar = c(4.2, 4.5, 2, 1), oma = c(1.6, 0, 0, 0), las = 1, cex = 0.9)
for (m in c("d_p50", "d_gs")) {
  ok <- is.finite(d[[m]]); x <- d[ok, ]
  ct <- suppressWarnings(cor.test(x$sal_median, x[[m]], method = "spearman"))
  w <- W[W$metric == m, ]
  yl <- range(x[[m]]); yl[1] <- yl[1] - 0.22 * diff(yl)
  plot(x$sal_median, x[[m]], log = "x", pch = 19, cex = 1.3, ylim = yl,
       col = cols[x$region], xlab = "Median porewater salinity 2015-18 (ppt)",
       ylab = if (m == "d_p50") "Median EVI minus control" else "Growing-season EVI minus control",
       main = sprintf("%s) %s", if (m == "d_p50") "A" else "B",
                      if (m == "d_p50") "Median EVI" else "Growing season"),
       font.main = 1, adj = 0)
  abline(h = 0, lty = 2)
  for (g in names(cols)) { s <- x[x$region == g, ]
    if (nrow(s) >= 3) { f <- lm(s[[m]] ~ log(s$sal_median)); xs <- range(s$sal_median)
      lines(xs, coef(f)[1] + coef(f)[2] * log(xs), col = cols[g], lwd = 2) } }
  legend("bottomleft", bty = "n", cex = 0.9, y.intersp = 1.2, legend = c(
    as.expression(bquote("Pooled " * rho == .(sprintf("%.2f", ct$estimate)) * ", p = " * .(format(signif(ct$p.value, 2))))),
    as.expression(bquote("Within regions " * rho == .(sprintf("%.2f", w$within_rho)) * ", p = " * .(format(signif(w$perm_p, 2)))))))
}
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")
present <- names(cols) %in% d$region
lt <- paste0(labs[present], " (n = ", table(factor(d$region, names(cols)))[present], ")")
legend("bottom", horiz = TRUE, bty = "n", pch = 19, lwd = 2, col = cols[present], cex = 0.85,
       legend = lt, text.width = strwidth(lt, cex = 0.85) * 1.1, x.intersp = 0.6)
invisible(dev.off())
