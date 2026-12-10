# Diagnostic: tercile composition + age-64 stats, same sim as 05_age_facets.R.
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

ord <- order(mult_all)
t3 <- integer(N)
t3[ord[1:(N %/% 3)]] <- 1
t3[ord[(N %/% 3 + 1):(2 * (N %/% 3))]] <- 2
t3[ord[(2 * (N %/% 3) + 1):N]] <- 3

cat(sprintf("boundaries: %.3f %.3f\n", mult_all[ord[N %/% 3]], mult_all[ord[2 * (N %/% 3) + 1]]))
i64 <- 64 - 21
cat(sprintf("%-4s %6s %9s %9s %11s %10s\n", "ter", "n", "medMult", "medCF64", "medDueC64", "medRatioC"))
for (tt in 1:3) {
  mask <- (t3 == tt) & (alive_all[i64, ] > 0)
  r <- due_all[3, i64, ][mask] / pmax(cf_all[i64, ][mask], 1)
  cat(sprintf("t%d %6d %9.3f %9.0f %11.0f %10.4f\n", tt, sum(mask),
              median(mult_all[mask]), median(cf_all[i64, ][mask]),
              median(due_all[3, i64, ][mask]), median(r)))
}
