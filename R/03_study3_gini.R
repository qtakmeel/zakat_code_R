# Study 3: Gini coefficient of community wealth under the five
# methodologies and a no-zakat baseline. 20,000 households drawn from
# a burn-in cross-section, zakat pool redistributed to below-nisab
# households who spend it. Produces Table 5 and the Gini trajectory
# data (Figure 9).
#
# Note: the paper's printed numbers come from the NumPy PCG64 stream
# with seed 11; this R port uses R's native generator and reproduces
# every statistic within Monte Carlo error.

source("R/00_params.R")

set.seed(11)

# The Gini study hardcodes its own glide volatility (0.161 at 22).
S22G <- 0.161
R_AGE <- R22 + (R60 - R22) * pmin(AGES - 22, 38) / 38
S_AGE <- S22G + (S60 - S22G) * pmin(AGES - 22, 38) / 38
MU_AGE <- log(1 + R_AGE) - S_AGE^2 / 2

make_params <- function(n) {
  z <- rnorm(n)
  p <- pnorm(z)
  list(sr = 0.40 * p^2, nec = 1 - 0.5 * p, mult = exp(0.75 * z),
       death = pmin(pmax(round(rnorm(n, 84, 9)), 23), 100),
       start = ifelse(runif(n) < 0.25, sample(30:55, n, replace = TRUE), 22),
       m = pmin(pmax(rnorm(n, 0.035, 0.0125), 0.01), 0.06))
}

gini <- function(x) {
  x <- sort(x)
  n <- length(x)
  s <- sum(x)
  if (s <= 0) return(0)
  sum(2 * seq_len(n) * x) / (n * s) - (n + 1) / n
}

# ---- burn-in cross-section ----
NB <- 3000
par_b <- make_params(NB)
ret_b <- numeric(NB); tax_b <- numeric(NB); ef_b <- numeric(NB); w_b <- numeric(NB)
snap_ret <- matrix(0, NAGE, NB); snap_tax <- matrix(0, NAGE, NB); snap_ef <- matrix(0, NAGE, NB)
for (ii in seq_along(AGES)) {
  age <- AGES[ii]
  alive <- age <= par_b$death
  eps <- rnorm(NB)
  g <- exp(MU_AGE[ii] + S_AGE[ii] * eps)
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
    wd <- pmin(w_b, pmax(ret_b, 0))
    ret_b <- ret_b - wd * alive
  }
  snap_ret[ii, ] <- ret_b; snap_tax[ii, ] <- tax_b; snap_ef[ii, ] <- ef_b
}

# ---- 30-year community simulation ----
simulate <- function(growth, years = 30) {
  N0 <- 20000
  maxn <- as.integer(N0 * (1.01^years) * 1.05)
  age0 <- sample(22:85, N0, replace = TRUE)
  donor <- sample.int(NB, N0, replace = TRUE)
  age <- integer(maxn); ret <- numeric(maxn); taxable <- numeric(maxn)
  ef <- numeric(maxn); w <- numeric(maxn)
  ret_z <- matrix(0, 5, maxn); tax_z <- matrix(0, 5, maxn)
  ef_z <- matrix(0, 5, maxn); w_z <- matrix(0, 5, maxn)
  P <- lapply(par_b, function(v) numeric(maxn))

  idx <- cbind(age0 - 21, donor)
  age[1:N0] <- age0
  ret[1:N0] <- snap_ret[idx]
  taxable[1:N0] <- snap_tax[idx]
  ef[1:N0] <- snap_ef[idx]
  for (j in 1:5) {
    ret_z[j, 1:N0] <- ret[1:N0]
    tax_z[j, 1:N0] <- taxable[1:N0]
    ef_z[j, 1:N0] <- ef[1:N0]
  }
  for (kk in names(P)) P[[kk]][1:N0] <- par_b[[kk]][donor]

  n <- N0
  gin0 <- numeric(years + 1)
  ginZ <- matrix(0, 5, years + 1)
  pools <- matrix(0, 5, years)
  for (t in 0:years) {
    if (t > 0) {
      i1 <- 1:n
      age[i1] <- age[i1] + 1
      eps <- rnorm(n)
      alive <- age[i1] <= P$death[i1]
      ai <- pmin(age[i1], 100) - 21
      g <- exp(MU_AGE[ai] + S_AGE[ai] * eps)
      just65 <- (age[i1] == 65) & alive
      inc <- med_income(age[i1]) * P$mult[i1]
      # approx() returns NA past 64 where np.interp clamps to the last knot.
      # Retired and dead households contribute nothing through inc anyway
      # (on = 0, ef_add guarded by age < 65), so zeroing inc for 65+
      # reproduces the Python arithmetic exactly and keeps the arrays finite.
      inc[age[i1] >= 65] <- 0
      saving <- P$sr[i1] * inc
      emp <- pmin(saving, LIMIT)
      match <- pmin(P$m[i1] * inc, emp)
      on <- as.numeric(age[i1] >= P$start[i1] & alive & age[i1] < 65)
      tEF <- 0.5 * P$nec[i1] * inc * (1 - P$sr[i1])
      ef_add <- pmin(pmax(0, tEF - ef[i1]), inc * (1 - P$sr[i1])) *
        (alive & age[i1] < 65)
      retired <- age[i1] >= 65
      for (st in 0:5) {
        if (st == 0) {
          r_ <- ret; tx_ <- taxable; e_ <- ef; w_ <- w
        } else {
          r_ <- ret_z[st, ]; tx_ <- tax_z[st, ]; e_ <- ef_z[st, ]; w_ <- w_z[st, ]
        }
        if (any(just65)) w_[i1][just65] <- 0.04 * r_[i1][just65]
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
          ret_z[st, ] <- r_; tax_z[st, ] <- tx_
          ef_z[st, ] <- e_; w_z[st, ] <- w_
        }
      }
      # zakat per methodology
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
        pools[j, t] <- sum(from_liq + from_ret)
      }
      # replace the dead with 22-year-olds
      dead <- which(age[i1] > P$death[i1])
      nd <- length(dead)
      if (nd > 0) {
        np_ <- make_params(nd)
        age[dead] <- 22
        ret[dead] <- 0; taxable[dead] <- 0; ef[dead] <- 0; w[dead] <- 0
        ret_z[, dead] <- 0; tax_z[, dead] <- 0; ef_z[, dead] <- 0; w_z[, dead] <- 0
        for (kk in names(P)) P[[kk]][dead] <- np_[[kk]]
      }
      if (growth) {
        add <- round(0.01 * n)
        if (n + add > maxn) add <- maxn - n
        if (add > 0) {
          np_ <- make_params(add)
          idxn <- (n + 1):(n + add)
          age[idxn] <- 22
          ret[idxn] <- 0; taxable[idxn] <- 0; ef[idxn] <- 0; w[idxn] <- 0
          ret_z[, idxn] <- 0; tax_z[, idxn] <- 0; ef_z[, idxn] <- 0; w_z[, idxn] <- 0
          for (kk in names(P)) P[[kk]][idxn] <- np_[[kk]]
          n <- n + add
        }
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
  tot_w <- sum(ret[i1] + taxable[i1] + ef[i1])
  list(gin0 = gin0, ginZ = ginZ, pools = pools, tot_w = tot_w, n = n)
}

traj <- list()
for (gr in c(FALSE, TRUE)) {
  res <- simulate(gr)
  label <- if (gr) "1% growth per year" else "constant population"
  cat(sprintf("=== %s ===\n", label))
  cat(sprintf("%6s %10s", "year", "baseline"))
  for (j in 1:5) cat(sprintf("%16s", NAMES5[j]))
  cat("\n")
  for (t in c(1, 11, 21, 31)) {
    cat(sprintf("%6d %10.4f", t - 1, res$gin0[t]))
    for (j in 1:5) cat(sprintf("%16.4f", res$ginZ[j, t]))
    cat("\n")
  }
  cat("     change vs baseline at 30 yr:")
  for (j in 1:5) cat(sprintf("%15.4f", res$ginZ[j, 31] - res$gin0[31]))
  cat("\n     annual pool, % of total wealth:")
  for (j in 1:5) cat(sprintf("%15.2f", 100 * mean(res$pools[j, ]) / res$tot_w))
  cat("\n\n")
  traj[[as.character(gr)]] <- res
}

# Gini trajectory data behind Figure 9 (constant population).
# ginZ is 5 methodologies x 31 years, so t() gives 31 years x 5 methods;
# column names are assigned after data.frame() because its default
# check.names would mangle NAMES5 into syntactic names.
gz <- traj[["FALSE"]]$ginZ
df <- data.frame(year = 0:30, baseline = traj[["FALSE"]]$gin0, t(gz),
                 check.names = FALSE)
names(df) <- c("year", "baseline", NAMES5)
write.csv(df, "data_gini_trajectories.csv", row.names = FALSE)
cat("wrote data_gini_trajectories.csv\n")
