# Study 5: retirement portfolio survival under each zakat rate.
# A retiree withdraws 4% of the INITIAL balance for living expenses,
# inflation-adjusted (real-constant), for 30 years. Zakat is paid each
# year on top of it, as a % of the CURRENT balance. Real returns: the
# post-60 leg of the locked glide, 3.4% real mean, 10% sd, lognormal.
# All flows are proportional to the balance, so the survival probability
# is independent of the starting balance (nisab ignored).
# Produces Table 6 and the survival-curve data (Figure 7).
#
# Note: the paper's printed numbers come from the NumPy PCG64 stream
# with seed 21; this R port uses R's native generator and reproduces
# every statistic within Monte Carlo error.

source("R/00_params.R")

set.seed(21)
NP_   <- 100000
YEARS <- 30
LIVE  <- 0.04                    # 4% of initial, real-constant
MU    <- log(1.0341) - 0.10^2 / 2   # R60 real = 1.06/1.025 - 1
SD    <- 0.10

RATES <- list(c("no zakat", 0.0), c("A / C  2.5%", 0.025),
              c("B  1.875%", 0.01875), c("E  0.625%", 0.00625),
              c("D  0.5%", 0.005))

# one shared return matrix, as in the Python original
G <- matrix(exp(rnorm(YEARS * NP_, MU, SD)), YEARS, NP_)

run <- function(zrate, live = LIVE) {
  bal   <- rep(1, NP_)
  alive <- rep(TRUE, NP_)
  first_death <- rep(YEARS + 1, NP_)
  for (t in 1:YEARS) {
    bal <- bal * G[t, ] * (1 - zrate) - live
    dead <- alive & (bal <= 0)
    first_death[dead] <- t
    alive <- alive & !dead
    bal <- pmax(bal, 0)
  }
  surv <- sapply(0:YEARS, function(t) mean(first_death > t))
  list(surv = surv, fd = first_death)
}

cat(sprintf("living withdrawal: %.1f%% of initial (real-constant), %d-year retirement, %s paths, 3.4%% real / 10%% sd\n",
            100 * LIVE, YEARS, format(NP_, big.mark = ",")))
cat(sprintf("%12s %12s %11s %15s\n", "zakat rate", "survive 30y", "median yrs", "median bequest"))
curves <- list()
for (rr in RATES) {
  name <- rr[1]; r <- as.numeric(rr[2])
  res <- run(r)
  curves[[name]] <- res$surv
  # median bequest in real terms (initial = 1.0), zeros for depleted
  bal <- rep(1, NP_); alive <- rep(TRUE, NP_)
  for (t in 1:YEARS) {
    bal <- ifelse(alive, pmax(bal * G[t, ] * (1 - r) - LIVE, 0), bal)
    alive <- alive & bal > 0
  }
  cat(sprintf("%12s %11.1f%% %10.1f %14.1f%% of initial\n",
              name, 100 * res$surv[YEARS + 1], median(res$fd), 100 * median(bal)))
}

cat("\nsurvival curve, % still solvent at year:\n")
cat(sprintf("%5s", "year"))
for (rr in RATES) cat(sprintf("%13s", rr[1]))
cat("\n")
for (t in c(5, 10, 15, 20, 25, 30)) {
  cat(sprintf("%5d", t))
  for (rr in RATES) cat(sprintf("%12.1f%%", 100 * curves[[rr[1]]][t + 1]))
  cat("\n")
}

cat("\nliving withdrawal rate that still gives 90% survival (bisection):\n")
bisect <- list()
for (rr in RATES) {
  name <- rr[1]; r <- as.numeric(rr[2])
  lo <- 0.0; hi <- 0.12
  for (it in 1:50) {
    mid <- (lo + hi) / 2
    s <- run(r, live = mid)$surv
    if (s[YEARS + 1] > 0.90) lo <- mid else hi <- mid
  }
  bisect[[name]] <- (lo + hi) / 2
  cat(sprintf("  %12s  zakat %.3f%%  ->  living %.2f%%  (total drain %.2f%%)\n",
              name, 100 * r, 100 * bisect[[name]], 100 * (bisect[[name]] + r)))
}

# survival-curve data behind Figure 7
# check.names = FALSE keeps the rate names ("no zakat", "A / C  2.5%", ...)
# intact in the CSV header instead of make.names() mangling them.
sc <- sapply(RATES, function(rr) curves[[rr[1]]])
colnames(sc) <- sapply(RATES, `[[`, 1)
write.csv(data.frame(year = 0:YEARS, sc, check.names = FALSE),
          "data_survival_curves.csv", row.names = FALSE)
cat("wrote data_survival_curves.csv\n")
