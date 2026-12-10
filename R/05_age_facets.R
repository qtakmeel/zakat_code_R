# Figure study: zakat paid as % of salary by age, all five methodologies,
# faceted by salary level (terciles of the permanent-income multiplier).
# Same population and mechanics as studies 1-2 (seed 7, CAP = 0.735).
# At each age: median due/salary across ALIVE households in the tercile
# (zeros included = households below the nisab that year). Salary = gross
# wages before 65; the chart stops at 64 because from 65 the denominator
# becomes the 4% withdrawal (covered by the retiree vignette instead).
# Produces the age-facet data (Figure 6).
#
# Note: the paper's printed numbers come from the NumPy PCG64 stream
# with seed 7; this R port uses R's native generator and reproduces
# every statistic within Monte Carlo error.

source("R/00_params.R")

set.seed(7)
PATHS <- 100
HH    <- 100
N     <- PATHS * HH

due_all   <- array(0, c(5, NAGE, N))
cf_all    <- matrix(0, NAGE, N)
alive_all <- matrix(0, NAGE, N)
mult_all  <- numeric(N)

k <- 0
for (path in 1:PATHS) {
  z <- rnorm(HH)
  p <- pnorm(z)
  sr   <- 0.40 * p^2
  nec  <- 1 - 0.5 * p
  mult <- exp(0.75 * z)
  mult_all[(k + 1):(k + HH)] <- mult
  death <- pmin(pmax(round(rnorm(HH, 84, 9)), 22), 100)
  start <- ifelse(runif(HH) < 0.25, sample(30:55, HH, replace = TRUE), 22)
  m <- pmin(pmax(rnorm(HH, 0.035, 0.0125), 0.01), 0.06)
  inc_work <- lapply(22:64, function(a) med_income(a) * mult)
  g_by_age <- vapply(AGES, function(a) {
    gl <- glide(a)
    exp(rnorm(1, log(1 + gl$r) - gl$s^2 / 2, gl$s))
  }, numeric(1))

  for (j in 1:5) {
    ret <- numeric(HH); taxable <- numeric(HH); ef <- numeric(HH); w <- numeric(HH)
    for (ii in seq_along(AGES)) {
      age   <- AGES[ii]
      alive <- age <= death
      if (age == 65) w <- 0.04 * ret
      g    <- g_by_age[ii]
      post <- age >= 59.5
      if (j == 1) base <- if (post) ret else rep(0, HH)
      else if (j == 2) base <- ret * (if (post) 0.75 else 0.65)
      else base <- ret
      tot <- if (j == 1 && age < 60) taxable else taxable + base
      due <- RATE[j] * base + 0.025 * taxable
      due[!(tot >= NISAB & alive)] <- 0
      cf <- if (age < 65) inc_work[[age - 21]] else w
      due_all[j, ii, (k + 1):(k + HH)]   <- due
      cf_all[ii, (k + 1):(k + HH)]       <- cf
      alive_all[ii, (k + 1):(k + HH)]    <- as.numeric(alive)
      # payment mechanics identical to study 2 (keeps wealth paths comparable)
      from_liq <- pmin(due, pmax(taxable, 0))
      from_ret <- pmin(due - from_liq, pmax(ret, 0))
      taxable <- taxable - from_liq
      ret     <- ret - from_ret
      ret <- ret * g; taxable <- taxable * g
      if (age < 65) {
        inc  <- inc_work[[age - 21]]
        tEF  <- 0.5 * nec * inc * (1 - sr)
        ef   <- ef + pmin(pmax(0, tEF - ef), inc * (1 - sr)) * alive
        saving <- sr * inc
        emp    <- pmin(saving, LIMIT)
        match  <- pmin(m * inc, emp)
        on     <- as.numeric(age >= start & alive)
        ret    <- ret + CAP * (emp + match) * on
        taxable <- taxable + CAP * pmax(0, saving - emp) * on
      } else {
        wd  <- pmin(w, pmax(ret, 0))
        ret <- ret - wd * alive
      }
    }
  }
  k <- k + HH
}

# salary terciles (by permanent-income multiplier)
ord <- order(mult_all)
t3 <- integer(N)
t3[ord[1:(N %/% 3)]] <- 1
t3[ord[(N %/% 3 + 1):(2 * (N %/% 3))]] <- 2
t3[ord[(2 * (N %/% 3) + 1):N]] <- 3

# Divide each (method, age) slice elementwise, vector by vector. Dividing the
# (5, N) matrix due_all[, ii, ] by the length-N vector would NOT give
# due[m, n] / cf[n]: R recycles the vector over the matrix's linear
# column-major order, so household n would pick up another household's
# salary (roughly household 5n's), inflating the upper tercile by its median
# multiplier and deflating the lower by the same factor. NumPy broadcasts
# this correctly; R does not.
ratio <- array(0, dim(due_all))
for (j in seq_len(dim(due_all)[1]))
  for (ii in seq_len(dim(due_all)[2]))
    ratio[j, ii, ] <- due_all[j, ii, ] / pmax(cf_all[ii, ], 1)
PLOT_AGES <- 22:64
IA <- PLOT_AGES - 21
med   <- array(0, c(3, 5, length(PLOT_AGES)))
share <- array(0, c(3, 5, length(PLOT_AGES)))
TLAB <- c("lower-third salaries", "middle-third salaries", "upper-third salaries")
for (tt in 1:3) {
  sel <- t3 == tt
  for (j in 1:5) {
    for (ii in seq_along(IA)) {
      i <- IA[ii]
      mask <- sel & (alive_all[i, ] > 0)
      med[tt, j, ii]   <- median(ratio[j, i, ][mask])
      share[tt, j, ii] <- mean(due_all[j, i, ][mask] > 0)
    }
  }
}

NAMES6 <- c("A defer", "B discounted", "C full balance", "D 0.5%", "E 25% rule")
cat("median zakat as % of salary, by age (alive households, zeros included)\n")
for (tt in 1:3) {
  cat(sprintf("--- %s ---\n", TLAB[tt]))
  cat(sprintf("%5s", "age"))
  for (j in 1:5) cat(sprintf("%14s", substr(NAMES6[j], 1, 12)))
  cat("\n")
  for (a in c(25, 30, 35, 40, 45, 50, 55, 59, 60, 62, 64)) {
    ii <- a - 21
    cat(sprintf("%5d", a))
    for (j in 1:5) cat(sprintf("%13.1f%%", 100 * med[tt, j, ii]))
    cat("\n")
  }
}
mi <- which(med == max(med), arr.ind = TRUE)[1, ]
cat(sprintf("\nmax median across all panels: %.1f%% (method %s, age %d)\n",
            100 * max(med), NAMES6[mi[2]], 21 + mi[3]))

# age-facet data behind Figure 6
rows <- expand.grid(age = PLOT_AGES, method = NAMES6,
                    tercile = factor(TLAB, levels = TLAB))
rows$median_pct   <- as.vector(aperm(med, c(3, 2, 1))) * 100
rows$payer_share  <- as.vector(aperm(share, c(3, 2, 1))) * 100
rows <- rows[order(match(rows$tercile, TLAB), rows$method, rows$age), ]
write.csv(rows, "data_age_facets.csv", row.names = FALSE)
cat("wrote data_age_facets.csv\n")
