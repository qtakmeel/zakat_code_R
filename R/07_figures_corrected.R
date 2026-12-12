# Figures for the correction paper. Reads the CSVs written by
# 06_replicate_corrected.R; writes SVG files next to the paper.

root <- "C:/Users/qanit/Documents/R Programming/zakat_code_R"
setwd(root)
traj <- read.csv("data_gini_corrected.csv")
rep  <- read.csv("data_replication_corrected.csv")

COL <- c("A defer"="#7a2e2e", "B discount"="#3d5a80", "C full balance"="#2d5a3d",
         "D 0.5%"="#a8842c", "E 25% rule"="#6b4fa0")
NAMES5 <- c("A defer","B discount","C full balance","D 0.5%","E 25% rule")

# ---------- Figure 1: Gini trajectories, sigma = 0 vs 0.5 ----------
svg("fig_corrected_trajectories.svg", width = 7.4, height = 4.2, pointsize = 9)
layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), heights = c(1, 0.20))
par(mar = c(3.4, 3.6, 2.1, 0.7), mgp = c(2.1, 0.6, 0), las = 1)
for (sg in c(0, 0.5)) {
  d <- traj[traj$sigma == sg, ]
  ys <- range(d$gini, na.rm = TRUE)
  plot(NA, xlim = c(0, 30), ylim = ys, xlab = "years", ylab = "Gini coefficient",
       bty = "l", main = if (sg == 0) "sigma = 0: transfer consumed" else "sigma = 0.5: half retained")
  b <- d[d$series == "baseline", ]
  lines(b$year, b$gini, col = "#6b675f", lwd = 2, lty = 2)
  for (m in NAMES5) {
    s <- d[d$series == m, ]
    lines(s$year, s$gini, col = COL[m], lwd = 1.8)
  }
}
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", legend = c("no zakat", NAMES5),
       col = c("#6b675f", COL), lty = c(2, rep(1, 5)), lwd = c(2, rep(1.8, 5)),
       bty = "n", cex = 0.72, horiz = TRUE)
dev.off()

# ---------- Figure 2: mean dGini with 95% CI, both arms ----------
svg("fig_corrected_ci.svg", width = 7.4, height = 3.4, pointsize = 9)
par(mfrow = c(1, 2), mar = c(3.6, 5.2, 2.1, 0.7), mgp = c(2.1, 0.6, 0), las = 1)
for (sg in c(0, 0.5)) {
  d <- rep[rep$sigma == sg, ]
  mu <- tapply(d$dg, d$method, mean)
  se <- tapply(d$dg, d$method, function(x) sd(x) / sqrt(length(x)))
  rng <- range(mu - 1.96 * se, mu + 1.96 * se)
  plot(NA, xlim = rng, ylim = c(0.5, 5.5), yaxt = "n", xlab = expression(Delta * "Gini"),
       ylab = "", bty = "l",
       main = if (sg == 0) "sigma = 0: transfer consumed" else "sigma = 0.5: half retained")
  abline(v = 0, col = "#d8d5cd")
  segments(mu - 1.96 * se, 1:5, mu + 1.96 * se, 1:5, col = COL[NAMES5], lwd = 3)
  points(mu, 1:5, pch = 19, col = COL[NAMES5], cex = 1.2)
  axis(2, at = 1:5, labels = NAMES5, cex.axis = 0.72, tick = FALSE, las = 1)
}
dev.off()

# ---------- Figure 3: the base swap (verified decomposition) ----------
mode0 <- c(-0.0357, -0.0318, -0.0298, -0.0355, -0.0350)
mode1 <- c( 0.0036,  0.0084,  0.0116,  0.0027,  0.0033)
mode2 <- c(-0.0120, -0.0134, -0.0184, -0.0036, -0.0045)
svg("fig_corrected_baseswap.svg", width = 7.0, height = 3.4, pointsize = 9)
par(mar = c(3.4, 4.0, 2.0, 0.8), mgp = c(2.1, 0.6, 0), las = 1)
M <- rbind(mode0, mode1, mode2)
cols <- c("#9a9a92", "#7a2e2e", "#2d5a3d")
barplot(M, beside = TRUE, col = cols, border = NA,
        names.arg = substr(NAMES5, 1, 1), ylim = c(-0.045, 0.018),
        ylab = expression(Delta * "Gini"), xlab = "methodology")
abline(h = 0, col = "#191817", lwd = 0.8)
legend("bottomright", legend = c("as published", "retirement only", "total net worth"),
       fill = cols, border = NA, bty = "n", cex = 0.7)
dev.off()

cat("wrote three SVGs\n")
