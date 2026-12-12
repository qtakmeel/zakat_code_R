# Paired-seed replication of the corrected Study 3.
# Within a replication, all five methods share one household population and one
# market path (common random numbers). Across replications we estimate the
# sampling distribution of dGini, the rank order, and the C-vs-D gap.

library(parallel)
root <- "C:/Users/qanit/Documents/R Programming/zakat_code_R"
setwd(root)
source("R/00_params.R")          # NAMES5 etc. for the reporting step

NREP <- 200
N0   <- 20000
seeds <- seq_len(NREP)

cl <- makeCluster(5)
clusterExport(cl, c("root", "N0"))
clusterEvalQ(cl, { setwd(root); ZAKAT_NO_RUN <- TRUE; source("R/03_study3_gini_corrected.R") })

all_res <- list()
for (sg in c(0, 0.5)) {
  clusterExport(cl, "sg")
  out <- parLapply(cl, seeds, function(s) {
    r <- run_model(sg, N0 = N0, seed = s)
    data.frame(sigma = sg, rep = s, method = 1:5,
               dg   = as.numeric(r$ginZ[, 31] - r$gin0[31]),
               pool = as.numeric(100 * rowMeans(r$pools) / r$baseW),
               g0   = as.numeric(r$gin0[31]))
  })
  all_res[[as.character(sg)]] <- do.call(rbind, out)
  cat(sprintf("sigma = %.1f done\n", sg))
}
stopCluster(cl)

res <- do.call(rbind, all_res)
write.csv(res, "data_replication_corrected.csv", row.names = FALSE)

q975 <- function(n) qt(0.975, n - 1)
for (sg in c(0, 0.5)) {
  d <- res[res$sigma == sg, ]
  cat(sprintf("\n================ sigma = %.2f ================\n", sg))
  cat(sprintf("%-26s %9s %8s %19s %8s %8s\n",
              "method", "mean", "SE", "95% CI", "meanRk", "P(rk1)"))
  R <- matrix(NA_real_, NREP, 5)
  for (r in seq_len(NREP)) {
    sub <- d[d$rep == r, ]
    sub <- sub[order(sub$method), ]
    R[r, ] <- rank(sub$dg, ties.method = "average")
  }
  for (j in 1:5) {
    x  <- d$dg[d$method == j]
    m  <- mean(x); se <- sd(x) / sqrt(length(x))
    cat(sprintf("%-26s %9.4f %8.4f  [%7.4f, %7.4f] %8.2f %7.1f%%\n",
                NAMES5[j], m, se, m - q975(length(x)) * se, m + q975(length(x)) * se,
                mean(R[, j]), 100 * mean(R[, j] == 1)))
  }
  sp <- sapply(seq_len(NREP), function(r) {
    sub <- d[d$rep == r, ]; sub <- sub[order(sub$method), ]
    suppressWarnings(cor(sub$pool, sub$dg, method = "spearman"))
  })
  cat(sprintf("Spearman(pool, dGini) across methods: mean %.3f, range [%.2f, %.2f]\n",
              mean(sp), min(sp), max(sp)))
  dc <- d$dg[d$method == 3]; dd <- d$dg[d$method == 4]
  diff <- dd - dc
  m <- mean(diff); se <- sd(diff) / sqrt(length(diff))
  cat(sprintf("paired dGini(D) - dGini(C): mean %+.4f, SE %.4f, 95%% CI [%+.4f, %+.4f]\n",
              m, se, m - q975(length(diff)) * se, m + q975(length(diff)) * se))
  cat(sprintf("P(C reduces more than D) = %.1f%%   |   P(D reduces more than C) = %.1f%%\n",
              100 * mean(dc < dd), 100 * mean(dd < dc)))
  cat(sprintf("rank-1 frequency: %s\n",
              paste(sprintf("%s %.1f%%", substr(NAMES5, 1, 1), 100 * colMeans(R == 1)),
                    collapse = " | ")))
}

# trajectories for seed 11 (figure data)
ZAKAT_NO_RUN <- TRUE; source("R/03_study3_gini_corrected.R")
r0 <- run_model(0.00, N0 = N0, seed = 11)
r5 <- run_model(0.50, N0 = N0, seed = 11)
out <- data.frame(
  sigma  = rep(c(0, 0.5), each = 31 * 6),
  year   = rep(0:30, times = 2 * 6),
  series = rep(c("baseline", NAMES5), each = 31, times = 2),
  gini   = c(r0$gin0, as.vector(t(r0$ginZ)), r5$gin0, as.vector(t(r5$ginZ)))
)
write.csv(out, "data_gini_corrected.csv", row.names = FALSE)
cat("\nwrote data_replication_corrected.csv and data_gini_corrected.csv\n")
