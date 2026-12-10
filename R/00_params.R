# Shared constants for the zakat retirement-account studies.
# Sourced by every study script; edit nothing here without
# updating the assumptions ledger (assumptions.md).

# S&P 500 total returns 1976-2025 (percent), ChartRow
# (Damodaran 1928-95, SPY after).
SP <- c(23.8, -7.0,   6.5,  18.5,  31.7, -4.7,  20.4,  22.3,   6.1,  31.2,
        18.5,  5.8,  16.5,  31.5,  -3.1,  30.2,   7.5,  10.0,   1.3,  37.2,
        22.5, 33.5,  28.7,  20.4,  -9.7, -11.8, -21.6,  28.2,  10.7,   4.8,
        15.8,  5.1, -36.8,  26.4,  15.1,   1.9,  16.0,  32.3,  13.5,   1.2,
        12.0, 21.7,  -4.6,  31.2,  18.3,  28.7, -18.2,  26.2,  24.9,  17.7) / 100
ARITH <- mean(SP)
SD    <- sd(SP)                       # sample sd (ddof = 1)
GEOM  <- prod(1 + SP)^(1 / 50) - 1

INFL <- 0.025
# Portfolio glide 10% -> 6% NOMINAL, reflecting the shift from all-equity
# to bonds/gold with age; converted to real terms below.
R22 <- 1.10 / (1 + INFL) - 1
R60 <- 1.06 / (1 + INFL) - 1
S60 <- 0.10

NISAB <- 85 * 122.0                   # 85 g gold at $122/g
LIMIT <- 24500.0                      # employee deferral limit (catch-up not modeled)
CAP   <- 0.735                        # SCF calibration factor (study 1)

IX <- c(22, 25, 30, 35, 40, 45, 50, 55, 60, 64)
IY <- c(42000, 55000, 72000, 85000, 92000, 96000, 97000, 95000, 88000, 82000)

AGES <- 22:100
NAGE <- length(AGES)

# Effective annual rates on the retirement balance, A B C D E.
RATE <- c(0.025, 0.025, 0.025, 0.005, 0.00625)
# Gini study splits pre/post 59.5:
PRE  <- c(0.0, 0.01625, 0.025, 0.005, 0.00625)
POST <- c(0.025, 0.01875, 0.025, 0.005, 0.00625)

NAMES5 <- c("A Bradford (defer)", "B FCNA/AMJA (discount)", "C IOK (full balance)",
            "D Mahmoud (0.5%)", "E IFG (25% x 2.5%)")

med_income <- function(a) approx(IX, IY, a)$y

# Return glide: expected real return and volatility at age a (vectorized).
glide <- function(a) {
  k <- pmin(a - 22, 38) / 38
  list(r = R22 + (R60 - R22) * k, s = SD + (S60 - SD) * k)
}

fmt <- function(x) prettyNum(round(x), big.mark = ",", scientific = FALSE)

cat(sprintf("S&P 1976-2025 nominal: arithmetic %.3f, geometric %.3f, sd %.3f\n",
            ARITH, GEOM, SD))
cat(sprintf("Real glide (arithmetic): %.3f at 22 -> %.3f at 60; vol %.2f -> %.2f\n",
            R22, R60, SD, S60))
cat(sprintf("Nisab (85 g gold at $122/g): $%s\n\n", fmt(NISAB)))
