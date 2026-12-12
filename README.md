# Zakat on Retirement Accounts: Simulation Code (R)

Companion code for the paper "Zakat on Retirement Accounts: A Quantitative
Comparison" and its video. Five zakat methodologies for retirement accounts
are simulated over lifetimes, cash-flow strain, portfolio survival, and
community-level inequality.

## Methodologies

| Label | Source | Retirement-account rate |
|---|---|---|
| A | Bradford accessibility-deferral | 0% before 59½; 2.5% of the FULL balance annually from 59½ |
| B | FCNA / AMJA discounted | 2.5% × 0.65 = 1.625% before 59½; 2.5% × 0.75 = 1.875% after |
| C | IOK full balance | 2.5% of the full balance at every age |
| D | 0.5% heuristic | 0.5% of the full balance |
| E | IFG 25% rule | 25% of the balance zakatable → 0.625% effective |

Liquid (taxable) savings are assessed at 2.5% under every methodology; a
six-month emergency fund is exempt; the nisab is 85 g of gold at $122/g
(≈ $10,370). The D/E discount factor is an asset-composition estimate: the
share of a corporate retirement account considered zakatable (published
range roughly 0.2–0.75).

## Files

- `R/00_params.R` — shared constants: return distribution, glide path,
  income curve, rates, nisab, helpers.
- `R/01_study1_lifetime.R` — Study 1: lifetime zakat paid per household,
  SCF-calibrated (Table 2, Figure 4, Figure 5). Writes
  `data_study1_paid.csv`.
- `R/02_study2_strain.R` — Study 2: where the zakat money comes from,
  five-tier affordability classification, quintile burden, vignettes
  (Table 3, Figure 6 vignettes).
- `R/03_study3_gini.R` — Study 3: Gini coefficient of community wealth
  under each methodology vs a no-zakat baseline, constant population and
  1% growth (Table 5, Figure 9). Writes `data_gini_trajectories.csv`.
  **Superseded.** This version computes a zakat pool but never distributes
  it; see the correction paper and `03_study3_gini_corrected.R`.
- `R/03_study3_gini_corrected.R` — Corrected Study 3: the pool is
  distributed (nisab gap first, surplus to the bottom quintile), recipients
  retain a share sigma (tamlik), and withdrawals are fixed at 4% of the
  baseline balance. Runs sigma = 0 and 0.5. Writes
  `data_gini_corrected.csv`. This is the script behind the correction
  paper's tables.
- `R/06_replicate_corrected.R` — 200 paired replications of the corrected
  Study 3 for both sigma arms; estimates confidence intervals, rank
  stability, and the C-vs-D gap. Writes `data_replication_corrected.csv`.
- `R/07_figures_corrected.R` — the correction paper's three SVG figures,
  read from the two CSVs above.
- `R/04_study5_survival.R` — Study 5: 30-year retirement portfolio
  survival at 4% real-constant withdrawals, and the bisection for the
  living rate that keeps 90% survival (Table 6, Figure 7, Figure 8).
  Writes `data_survival_curves.csv`.
- `R/05_age_facets.R` — zakat as % of salary by age, faceted by
  salary tercile (Figure 6). Writes `data_age_facets.csv`.

## Running

Each script is self-contained apart from `R/00_params.R`, which it sources
by relative path. From the package root:

```
Rscript R/01_study1_lifetime.R
Rscript R/02_study2_strain.R
Rscript R/03_study3_gini.R
Rscript R/04_study5_survival.R
Rscript R/05_age_facets.R
```

Base R only; no packages are required. Runtime is a few minutes for the
larger studies (Study 3 is the heaviest). CSV outputs land in the working
directory; the outputs from a full run are also packaged as
`zakat_data.zip` under [Releases](../../releases).

## Reproducibility

Seeds: 7 (Studies 1, 2 and the age facets), 21 (Study 5), 11 (Study 3).

The paper's printed numbers were produced by the original Python
implementation (NumPy 2.5.4, PCG64 generator, same seeds). This R port
uses R's native Mersenne-Twister generator: the same seed draws a
different random stream, so every statistic here reproduces the paper's
value within Monte Carlo error (the sampling uncertainty of the
simulation itself), not digit for digit. The assumptions, mechanics and
estimands are identical; `assumptions.md` is the shared ledger.

## Scope note

The released studies cover the five public methodologies. Deferred-payment
and estate-levy variants explored during the work are not part of this
package.
