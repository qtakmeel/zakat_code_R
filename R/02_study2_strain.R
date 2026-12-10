# Study 2: practicality / affordability of each zakat methodology.
# Same population and mechanics as study 1 (SCF-calibrated, 10%->6%
# nominal glide). Every payer-year is classified by where the zakat
# money can come from, in order of what a household would draw on:
#
#   tier 0  liquid surplus        taxable savings beyond the emergency fund
#   tier 1  + discretionary income  the non-necessities share of cash flow
#   tier 2  emergency fund        the 6-month cushion gets touched
#   tier 3  retirement raid       pull from the 401(k) before 59.5
#   tier 4  unable                no source covers the due amount
#
# Produces Table 3 and the strain facet data (Figure 6).

source("R/00_params.R")

set.seed(7)
PATHS <- 100
HH    <- 100
N     <- PATHS * HH

TIER_NAMES <- c("liquid surplus", "+ discretionary income", "emergency fund touched",
                "retirement account", "unable / zakat debt")

run <- function() {
  tiers <- matrix(0, 5, 5)                 # [method, tier] payer-year counts
  pct   <- vector("list", 5)               # zakat as % of gross cash flow
  quint <- matrix(vector("list", 25), 5, 5)  # [quintile, method]
  early <- numeric(5)
  k <- 0
  for (path in 1:PATHS) {
    z <- rnorm(HH)
    p <- pnorm(z)
    sr   <- 0.40 * p^2
    nec  <- 1 - 0.5 * p
    mult <- exp(0.75 * z)
    q <- pmin(as.integer(p * 5), 4)
    death <- pmin(pmax(round(rnorm(HH, 84, 9)), 22), 100)
    start <- ifelse(runif(HH) < 0.25, sample(30:55, HH, replace = TRUE), 22)
    m <- pmin(pmax(rnorm(HH, 0.035, 0.0125), 0.01), 0.06)
    inc_work <- lapply(22:64, function(a) med_income(a) * mult)
    g_by_age <- vapply(AGES, function(a) {
      gl <- glide(a)
      exp(rnorm(1, log(1 + gl$r) - gl$s^2 / 2, gl$s))
    }, numeric(1))

    for (j in 1:5) {
      ret <- numeric(HH); taxable <- numeric(HH); ef <- numeric(HH)
      w <- numeric(HH)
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
        cf   <- if (age < 65) inc_work[[age - 21]] else w
        disc <- 0.5 * p * cf                 # non-necessities share of cash flow
        liq  <- pmax(taxable - ef, 0)        # savings beyond the EF
        av1 <- liq
        av2 <- liq + disc
        av3 <- av2 + ef
        t <- rep(5L, HH)                     # tier 5 = "unable" (index 5 in R)
        t[due <= av1] <- 1L
        t[due > av1 & due <= av2] <- 2L
        t[due > av2 & due <= av3] <- 3L
        t[due > av3 & ret > 0] <- 4L
        payers <- (due > 0) & alive
        for (tt in 1:5) tiers[j, tt] <- tiers[j, tt] + sum((t == tt) & payers)
        if (any(payers)) {
          pct[[j]] <- c(pct[[j]], due[payers] / pmax(cf[payers], 1))
          for (qq in 1:5) {
            sel <- payers & (q == qq - 1)
            if (any(sel)) quint[[qq, j]] <- c(quint[[qq, j]],
                                              due[sel] / pmax(cf[sel], 1))
          }
        }
        # payment mechanics as in study 1
        from_liq <- pmin(due, pmax(taxable, 0))
        from_ret <- pmin(due - from_liq, pmax(ret, 0))
        if (age < 59.5) early[j] <- early[j] + sum(from_ret)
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
  list(tiers = tiers, pct = pct, quint = quint, early = early)
}

res <- run()

cat("=== where the zakat money comes from (share of payer-years) ===\n")
cat(sprintf("%-26s", "methodology"))
for (t in 1:5) cat(sprintf("%16s", substr(TIER_NAMES[t], 1, 14)))
cat("\n")
for (j in 1:5) {
  cat(sprintf("%-26s", NAMES5[j]))
  tot <- sum(res$tiers[j, ])
  for (t in 1:5) cat(sprintf("%15.1f%%", 100 * res$tiers[j, t] / tot))
  cat("\n")
}

cat("\n=== zakat as % of gross cash flow, payer-years (median / p90) ===\n")
cat(sprintf("%-26s %8s %8s %9s\n", "methodology", "median", "p90", ">20% cf"))
for (j in 1:5) {
  a <- unlist(res$pct[[j]])
  cat(sprintf("%-26s %7.1f%% %7.1f%% %8.1f%%\n", NAMES5[j],
              100 * median(a), 100 * quantile(a, 0.90), 100 * mean(a > 0.20)))
}

cat("\n=== median zakat % of cash flow by permanent-income quintile (Q1 poorest) ===\n")
cat(sprintf("%-26s", "methodology"))
for (qq in 1:5) cat(sprintf("%9s", paste0("Q", qq)))
cat("\n")
for (j in 1:5) {
  cat(sprintf("%-26s", NAMES5[j]))
  for (qq in 1:5) cat(sprintf("%8.1f%%", 100 * median(unlist(res$quint[qq, j]))))
  cat("\n")
}

cat("\nmean pre-59.5 retirement withdrawals to pay zakat (per household):\n")
for (j in 1:5) cat(sprintf("  %-26s $%s\n", NAMES5[j], fmt(res$early[j] / N)))

cat("\n=== headline vignettes (analytic) ===\n")
cat("1) Age 58, $40k income, $1M retirement balance, no liquid surplus:\n")
for (v in list(c("A defer", 0), c("D 0.5%", 5000), c("E IFG 25%", 6250),
               c("B discounted", 16250), c("C full balance", 25000))) {
  due <- as.numeric(v[2])
  cat(sprintf("   %-16s $%6s/yr  (%.1f%% of gross income)%s\n", v[1], fmt(due),
              due / 40000,
              if (due > 8000) "  -> raid the 401(k): 10% penalty + tax, or zakat debt" else ""))
}
cat("2) Retiree age 70, $800k balance, 4% rule -> $32k withdrawal income ",
    "(A's deferral ends at 59.5, so it pays like C here):\n")
for (v in list(c("A defer", 20000), c("D 0.5%", 4000), c("E IFG 25%", 5000),
               c("B discounted", 12000), c("C full balance", 20000))) {
  due <- as.numeric(v[2])
  cat(sprintf("   %-16s $%6s/yr  (%.1f%% of retirement income)\n",
              v[1], fmt(due), due / 32000))
}
cat("3) Late starter: age 55, $300k income, started saving at 50 ",
    "(~$35k/yr with match, ~$230k balance):\n")
for (v in list(c("A defer", 0), c("D 0.5%", 1150), c("E IFG 25%", 1440),
               c("B discounted", 3740), c("C full balance", 5750))) {
  due <- as.numeric(v[2])
  cat(sprintf("   %-16s $%6s/yr  (%.2f%% of income)\n", v[1], fmt(due), due / 300000))
}
