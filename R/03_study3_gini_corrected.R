# Study 3 (corrected): community wealth inequality with the zakat pool
# actually distributed, and with recipient retention (tamlik) modelled.
#
# This is the corrected successor to 03_study3_gini.R. The original
# computed a pool and never distributed it; see the correction paper.
#
# Changes relative to the original:
#   1. the pool is distributed: nisab-gap first, surplus to the bottom quintile
#   2. recipients retain a share sigma of what they receive (0 = consumed)
#   3. withdrawals are fixed at 4% of the BASELINE balance, so a method that
#      shrinks a portfolio does not also shrink its withdrawals and thereby
#      appear richer
#
# Outputs: data_gini_corrected.csv  (trajectories, both sigma arms)
#          console tables used in the paper

source("R/00_params.R")

set.seed(11)

S22G <- 0.161
R_AGE <- R22 + (R60 - R22) * pmin(AGES - 22, 38) / 38
S_AGE <- S22G + (S60 - S22G) * pmin(AGES - 22, 38) / 38
MU_AGE <- log(1 + R_AGE) - S_AGE^2 / 2

make_params <- function(n) {
  z <- rnorm(n); p <- pnorm(z)
  list(sr = 0.40 * p^2, nec = 1 - 0.5 * p, mult = exp(0.75 * z),
       death = pmin(pmax(round(rnorm(n, 84, 9)), 23), 100),
       start = ifelse(runif(n) < 0.25, sample(30:55, n, replace = TRUE), 22),
       m = pmin(pmax(rnorm(n, 0.035, 0.0125), 0.01), 0.06))
}

gini <- function(x) {
  x <- sort(x); n <- length(x); s <- sum(x)
  if (s <= 0) return(0)
  sum(2 * seq_len(n) * x) / (n * s) - (n + 1) / n
}

top_share <- function(x, p = 0.10) {
  s <- sort(x, decreasing = TRUE)
  sum(s[1:round(p * length(s))]) / sum(x)
}

# The burn-in cross-section is built inside run_model so that one seed governs
# the whole draw (burn-in, initial ages, donor assignment, market paths).

# ---- corrected community simulation ----
run_model <- function(sigma, years = 30, N0 = 20000, seed = 11) {
  set.seed(seed)

  # ---- burn-in cross-section ----
  NB <- 3000
  par_b <- make_params(NB)
  ret_b <- numeric(NB); tax_b <- numeric(NB); ef_b <- numeric(NB); w_b <- numeric(NB)
  snap_ret <- matrix(0, NAGE, NB)
  snap_tax <- matrix(0, NAGE, NB)
  snap_ef  <- matrix(0, NAGE, NB)
  for (ii in seq_along(AGES)) {
    age <- AGES[ii]; alive <- age <= par_b$death
    g <- exp(MU_AGE[ii] + S_AGE[ii] * rnorm(NB))
    ret_b <- ret_b * g; tax_b <- tax_b * g
    if (age < 65) {
      inc <- med_income(age) * par_b$mult
      saving <- par_b$sr * inc
      emp <- pmin(saving, LIMIT)
      match <- pmin(par_b$m * inc, emp)
      on <- as.numeric(age >= par_b$start & alive)
      ret_b <- ret_b + CAP * (emp + match) * on
      tax_b <- tax_b + CAP * pmax(0, saving - emp) * on
      tEF <- 0.5 * par_b$nec * inc * (1 - par_b$sr)
      ef_b <- ef_b + pmin(pmax(0, tEF - ef_b), inc * (1 - par_b$sr)) * alive
    } else {
      if (age == 65) w_b <- 0.04 * ret_b
      ret_b <- ret_b - pmin(w_b, pmax(ret_b, 0)) * alive
    }
    snap_ret[ii, ] <- ret_b; snap_tax[ii, ] <- tax_b; snap_ef[ii, ] <- ef_b
  }

  maxn <- as.integer(N0 * 1.05)
  age0 <- sample(22:85, N0, replace = TRUE)
  donor <- sample.int(NB, N0, replace = TRUE)

  age <- integer(maxn); ret <- numeric(maxn); taxable <- numeric(maxn)
  ef <- numeric(maxn); w <- numeric(maxn)
  ret_z <- matrix(0, 5, maxn); tax_z <- matrix(0, 5, maxn)
  ef_z  <- matrix(0, 5, maxn); w_z   <- matrix(0, 5, maxn)
  tr_cum <- matrix(0, 5, maxn)

  P <- lapply(par_b, function(v) numeric(maxn))
  idx <- cbind(age0 - 21, donor)
  age[1:N0] <- age0
  ret[1:N0] <- snap_ret[idx]; taxable[1:N0] <- snap_tax[idx]; ef[1:N0] <- snap_ef[idx]
  for (j in 1:5) {
    ret_z[j, 1:N0] <- ret[1:N0]
    tax_z[j, 1:N0] <- taxable[1:N0]
    ef_z[j, 1:N0]  <- ef[1:N0]
  }
  for (kk in names(P)) P[[kk]][1:N0] <- par_b[[kk]][donor]

  n <- N0
  gin0 <- numeric(years + 1)
  ginZ <- matrix(0, 5, years + 1)
  pools <- matrix(0, 5, years)
  gap_ratio <- matrix(NA_real_, 5, years)
  recips <- matrix(0, 5, years + 1)

  for (t in 0:years) {
    if (t > 0) {
      i1 <- 1:n
      age[i1] <- age[i1] + 1
      alive <- age[i1] <= P$death[i1]
      ai <- pmin(age[i1], 100) - 21
      g <- exp(MU_AGE[ai] + S_AGE[ai] * rnorm(n))
      just65 <- (age[i1] == 65) & alive

      inc <- med_income(age[i1]) * P$mult[i1]
      inc[age[i1] >= 65] <- 0
      saving <- P$sr[i1] * inc
      emp <- pmin(saving, LIMIT)
      match <- pmin(P$m[i1] * inc, emp)
      on <- as.numeric(age[i1] >= P$start[i1] & alive & age[i1] < 65)
      tEF <- 0.5 * P$nec[i1] * inc * (1 - P$sr[i1])
      ef_add <- pmin(pmax(0, tEF - ef[i1]), inc * (1 - P$sr[i1])) * (alive & age[i1] < 65)
      retired <- age[i1] >= 65

      # withdrawal reference: 4% of the BASELINE balance (see correction §6)
      w_new <- rep(NA_real_, n)
      w_new[just65] <- 0.04 * ret[i1][just65]

      for (st in 0:5) {
        if (st == 0) { r_ <- ret; tx_ <- taxable; e_ <- ef; w_ <- w }
        else { r_ <- ret_z[st, ]; tx_ <- tax_z[st, ]; e_ <- ef_z[st, ]; w_ <- w_z[st, ] }
        if (any(just65)) w_[i1][just65] <- w_new[just65]
        r_[i1] <- r_[i1] * g
        tx_[i1] <- tx_[i1] * g
        r_[i1] <- r_[i1] + CAP * (emp + match) * on
        tx_[i1] <- tx_[i1] + CAP * pmax(0, saving - emp) * on
        e_[i1] <- e_[i1] + ef_add
        wd <- pmin(w_[i1], pmax(r_[i1], 0))
        r_[i1] <- r_[i1] - wd * (alive & retired)
        if (st == 0) {
          ret <- r_; taxable <- tx_; ef <- e_; w <- w_
        } else {
          ret_z[st, ] <- r_; tax_z[st, ] <- tx_; ef_z[st, ] <- e_; w_z[st, ] <- w_
        }
      }

      post <- age[i1] >= 60
      for (j in 1:5) {
        rate <- ifelse(post, POST[j], PRE[j])
        if (j == 1) zakatable <- tax_z[j, i1] + ifelse(post, ret_z[j, i1], 0)
        else zakatable <- tax_z[j, i1] + ret_z[j, i1]
        due <- rate * ret_z[j, i1] + 0.025 * tax_z[j, i1]
        due[!(zakatable >= NISAB & alive)] <- 0
        from_liq <- pmin(due, pmax(tax_z[j, i1], 0))
        from_ret <- pmin(due - from_liq, pmax(ret_z[j, i1], 0))
        tax_z[j, i1] <- tax_z[j, i1] - from_liq
        ret_z[j, i1] <- ret_z[j, i1] - from_ret
        pool <- sum(from_liq + from_ret)
        pools[j, t] <- pool

        # ---- distribution (the correction) ----
        base_j <- (ret_z[j, i1] + tax_z[j, i1]) * alive
        nw_j   <- (ret_z[j, i1] + tax_z[j, i1] + ef_z[j, i1]) * alive
        elig <- which(base_j < NISAB & alive)
        recips[j, t + 1] <- length(elig)
        tr <- numeric(n)

        if (pool > 0 && length(elig) > 0) {
          gap <- pmax(0, NISAB - base_j[elig])
          tg <- sum(gap)
          gap_ratio[j, t] <- pool / max(tg, 1)
          give <- min(pool, tg)
          if (give > 0) {
            tr[elig] <- give * (if (tg > 0) gap / tg else rep(1 / length(elig), length(elig)))
          }
          surplus <- pool - give
          if (surplus > 0) {
            alw <- which(alive)
            bq <- alw[order(nw_j[alw])[1:max(1, round(0.20 * length(alw)))]]
            tr[bq] <- tr[bq] + surplus / length(bq)
          }
          tax_z[j, i1] <- tax_z[j, i1] + sigma * tr
          tr_cum[j, i1] <- tr_cum[j, i1] + tr
        }
      }

      dead <- which(age[i1] > P$death[i1])
      nd <- length(dead)
      if (nd > 0) {
        np_ <- make_params(nd)
        age[dead] <- 22
        ret[dead] <- 0; taxable[dead] <- 0; ef[dead] <- 0; w[dead] <- 0
        ret_z[, dead] <- 0; tax_z[, dead] <- 0; ef_z[, dead] <- 0; w_z[, dead] <- 0
        tr_cum[, dead] <- 0
        for (kk in names(P)) P[[kk]][dead] <- np_[[kk]]
      }
    }

    i1 <- 1:n
    nw0 <- (ret[i1] + taxable[i1] + ef[i1]) * (age[i1] <= P$death[i1])
    gin0[t + 1] <- gini(nw0)
    for (j in 1:5) {
      nwZ <- (ret_z[j, i1] + tax_z[j, i1] + ef_z[j, i1]) * (age[i1] <= P$death[i1])
      ginZ[j, t + 1] <- gini(nwZ)
    }
  }

  i1 <- 1:n
  list(
    gin0 = gin0, ginZ = ginZ, pools = pools, gap_ratio = gap_ratio, recips = recips,
    nw0 = (ret[i1] + taxable[i1] + ef[i1]) * (age[i1] <= P$death[i1]),
    nwZ = sapply(1:5, function(j)
      (ret_z[j, i1] + tax_z[j, i1] + ef_z[j, i1]) * (age[i1] <= P$death[i1])),
    trcum = sapply(1:5, function(j) tr_cum[j, i1]),
    baseW = sum(ret[i1] + taxable[i1] + ef[i1])
  )
}

report <- function(r, tag) {
  cat(sprintf("\n===== %s =====\n", tag))
  cat(sprintf("%-24s %9s %8s %9s %9s %8s %9s\n",
              "method", "dGini", "top10%", "median", "mean", "pool%", "meanTr$"))
  cat(sprintf("%-24s %9s %7.1f%% %9s %9s\n", "baseline", "",
              100 * top_share(r$nw0), format(round(median(r$nw0)), big.mark = ","),
              format(round(mean(r$nw0)), big.mark = ",")))
  for (j in 1:5) {
    cat(sprintf("%-24s %9.4f %7.1f%% %9s %9s %7.2f %9s\n", NAMES5[j],
                r$ginZ[j, 31] - r$gin0[31],
                100 * top_share(r$nwZ[, j]),
                format(round(median(r$nwZ[, j])), big.mark = ","),
                format(round(mean(r$nwZ[, j])), big.mark = ","),
                100 * mean(r$pools[j, ]) / r$baseW,
                format(round(mean(r$trcum[, j])), big.mark = ",")))
  }
  cat(sprintf("pool/gap (median over years): %.1fx | recipients at y30: %s%%\n",
              median(r$gap_ratio[3, ], na.rm = TRUE),
              paste(round(100 * r$recips[, 31] / length(r$nw0), 1), collapse = ", ")))
}

if (!exists("ZAKAT_NO_RUN", inherits = FALSE)) {
  r0 <- run_model(0.00); report(r0, "sigma = 0.00  (distributed, then consumed)")
  r5 <- run_model(0.50); report(r5, "sigma = 0.50  (half retained / tamlik)")

  # trajectory data for figure generation
  out <- data.frame(
    sigma = rep(c(0, 0.5), each = 31 * 6),
    year = rep(0:30, times = 2 * 6),
    series = rep(c("baseline", NAMES5), each = 31, times = 2),
    gini = c(r0$gin0, as.vector(t(r0$ginZ)), r5$gin0, as.vector(t(r5$ginZ)))
  )
  write.csv(out, "data_gini_corrected.csv", row.names = FALSE)
  cat("\nwrote data_gini_corrected.csv\n")
}
