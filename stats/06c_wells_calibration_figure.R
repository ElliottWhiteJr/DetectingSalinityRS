args <- commandArgs(trailingOnly = TRUE)
d <- read.csv(args[1]); out <- args[2]
d <- d[is.finite(d$sal_median), ]
cols <- c("Florida/Suwannee River" = "#0072B2", "Florida/Big Bend" = "#009E73",
          "Louisiana" = "#D55E00", "Texas" = "#CC79A7")
png(out, width = 2400, height = 1150, res = 300)
par(mfrow = c(1, 2), mar = c(4.2, 4.5, 2, 1), las = 1, cex = 0.9)
for (m in c("d_p50", "d_gs")) {
  ok <- is.finite(d[[m]])
  ct <- suppressWarnings(cor.test(d$sal_median[ok], d[[m]][ok], method = "spearman"))
  plot(d$sal_median[ok], d[[m]][ok], log = "x", pch = 19, cex = 1.3,
       col = cols[d$region[ok]], xlab = "Median porewater salinity 2015-18 (ppt)",
       ylab = if (m == "d_p50") "Median EVI minus control" else "Growing-season EVI minus control",
       main = sprintf("%s) %s", if (m == "d_p50") "A" else "B",
                      if (m == "d_p50") "Median EVI" else "Growing season"),
       font.main = 1, adj = 0)
  abline(h = 0, lty = 2)
  legend("bottomleft", bty = "n", legend = bquote(rho == .(sprintf("%.2f", ct$estimate)) * ", p = " * .(format(signif(ct$p.value, 2))) * ", n = " * .(sum(ok))))
  if (m == "d_gs") { present <- names(cols) %in% d$region[ok]
    legend("topright", bg = "white", box.col = NA, pch = 19, col = cols[present], cex = 0.85,
           legend = c("Suwannee", "Big Bend", "SE Louisiana", "Neches")[present], inset = 0.01); box() }
}
invisible(dev.off())
