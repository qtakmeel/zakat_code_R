# Assumptions Ledger

Shared by the paper, the video and this R code. One list, in one place, so
that any number in the results can be traced to the assumption that
produced it.

## Population

- 10,000 households (Studies 1–2, age facets): 100 paths × 100 households,
  each household simulated from age 22 to death.
- Permanent income: a single standard-normal draw z drives earnings
  (income multiplier exp(0.75 z)), savings propensity (0.40 · Φ(z)²), and
  the non-necessities share of cash flow (0.5 · Φ(z)). The same z therefore
  produces realistic joint variation: high earners save more and have more
  discretionary income.
- 25% of households are late starters, beginning contributions at a
  uniform age between 30 and 55; the rest start at 22.
- Death: normal(84, 9), clipped to [22, 100].
- Employer match: normal(3.5%, 1.25%) of salary, clipped to [1%, 6%],
  applied to the employee contribution.

## Income and savings

- Median gross wage by age, linear interpolation over
  (22, $42k), (25, $55k), (30, $72k), (35, $85k), (40, $92k),
  (45, $96k), (50, $97k), (55, $95k), (60, $88k), (64, $82k).
- Savings rate s applied to wages; the employee 401(k) contribution is
  min(s·w, $24,500); the match adds on top. Total inflow to the
  retirement account is 0.735 × (employee + match): the SCF calibration
  constant that reproduces the 2019 Survey of Consumer Finances median
  net worth at age 60.
- Savings beyond the employee contribution accumulate as taxable savings.
- Emergency fund: households accumulate toward 0.5 · (necessities share)
  × income × (1 − s), capped by after-tax disposable income.

## Returns

- Annual equity-style returns drawn lognormally. The mean return glides
  from 10% nominal at 22 to 6% nominal at 60 and stays there; volatility
  glides from 16% to 10% over the same 38-year span (10% thereafter).
  The arithmetic mean (13.2%) and standard deviation (16.1%) come from the
  last 50 years of S&P 500 total returns; the geometric mean is 11.9%.
- Inflation 2.5% throughout; the real glide is therefore 7.3% → 3.4%.
- Lognormal draws are centered: μ = ln(1 + r) − σ²/2.

## Zakat mechanics (all studies)

- Nisab: 85 g of gold at $122/g ≈ $10,370, assessed on the zakatable
  base each year.
- Liquid (taxable) savings: 2.5% under every methodology, with the
  six-month emergency fund exempt.
- Retirement account: per the methodology table in the README. A pays
  nothing before 59½ and 2.5% of the full balance from 59½; B applies
  factors 0.65 (pre) and 0.75 (post) to 2.5%; C applies 2.5% throughout;
  D applies 0.5%; E applies 0.625% (25% of the balance deemed zakatable).
- Payment order: zakat is drawn from taxable savings first, then from the
  retirement account. Withdrawals before 59½ are tracked separately
  (they carry a 10% penalty in practice; the simulation counts the
  outflow, not the penalty).
- Below-nisab households pay nothing that year; in Study 3 they receive
  and spend the redistributed pool.

## Study-specific settings

- Study 1 (lifetime): accumulation 22 → death, 4% rule from 65 (4% of the
  balance at 65, real-constant thereafter). RMDs ignored. SCF calibration
  pass runs uncalibrated first, then rescales contributions so the median
  age-60 net worth matches the SCF.
- Study 2 (strain): every payer-year classified by the first source that
  covers the due amount: liquid surplus beyond the emergency fund, then
  discretionary income, then the emergency fund itself, then a
  pre-59½ retirement raid, then unable.
- Study 3 (Gini): 20,000 households drawn from a 3,000-household burn-in
  cross-section, aged 22–85; dead households replaced with 22-year-olds;
  30-year horizon; the pool is redistributed to below-nisab households
  who spend it (it does not re-enter measured wealth). Baseline is the
  same society with no zakat.
- Study 5 (survival): 100,000 paths, 30-year retirement, withdrawals at
  4% of the initial balance, real-constant; zakat charged annually on the
  current balance on top of the withdrawal; the account holds everything
  (the taxable share is assumed negligible for a retiree). Returns: the
  post-60 glide leg, 3.4% real mean, 10% sd. The living rate that keeps
  90% survival is found by bisection to 50 iterations.

## Deliberately out of scope

- Taxes on withdrawal, RMD schedules, Roth accounts, spousal accounts.
- Asset-class composition inside the retirement account (the D/E factor
  stands in for it; the published range is roughly 0.2–0.75).
- Administrative costs of collection and distribution; imperfect
  targeting of the pool.
- Gold, business assets, and other zakatable classes outside the
  retirement account and taxable savings modeled here.
