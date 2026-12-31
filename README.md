# inflation-rs

Rust pricing kernels for three-month-lag inflation indices, inflation swaps, CPI options and sovereign linkers. The repository includes US CPI-U history and matched nominal and real Federal Reserve zero curves. Library rates are annual decimals, times are years from settlement, and cash values use the supplied face.

## US breakevens

Across 6,984 matched dates from 1999-01-04 through 2026-12-18, the two-year spread reached −4.8911% during December 2008. The ten-year spread stayed positive throughout the sample. These figures are calculated from the [nominal](data/sveny.csv) and [real](data/tipsy.csv) continuously compounded zero yields.

| Years | Minimum (%) | Date of minimum | Mean (%) | Maximum (%) | Date of maximum | 2026-12-18 (%) |
|---:|---:|:---|---:|---:|:---|---:|
| 2 | -4.8911 | 2008-12-10 | 1.8648 | 4.8859 | 2022-03-25 | 1.7507 |
| 5 | -1.7822 | 2008-11-28 | 1.9319 | 3.5152 | 2022-03-25 | 2.1153 |
| 10 | 0.1737 | 2008-11-21 | 2.1502 | 3.0009 | 2022-04-21 | 2.1299 |
| 20 | 0.8231 | 2008-11-28 | 2.3076 | 3.3789 | 2004-05-19 | 2.1896 |

Each date has equal weight. The spread includes risk and liquidity premia. The two source vintages give spreads differing by up to 2.7400 bp from the Fed's separately published breakeven field. The [data manifest](data/MANIFEST.md) documents extraction, vintages, checksums and missing values.

## Run locally

Use stable Rust with edition 2024 support. Local verification also needs Clang, Python with NumPy and SciPy, and optionally Rscript. Set `PYTHON` to the interpreter path when using a separate environment.

```sh
./scripts/verify.sh
target/release/inflation breakeven data/sveny.csv data/tipsy.csv > target/spreads.csv
target/release/inflation schedule data/cpi.csv 2024 2 24786700
target/release/inflation season data/cpi.csv hac=12
target/release/inflation season data/cpi.csv bootstrap=999
```

The schedule uses the January 2018 CPI-U base of 247.867, supplied in hundred-thousandths. On February 1, 2024 it gives reference CPI 307.05100 and ratio 1.23877. On February 29 it gives 306.75652 and 1.23759.

| Command | Input and output |
|---|---|
| `breakeven NOMINAL REAL` | Each file has Date (YYYY-MM-DD) and SVENYnn or TIPSYnn columns in annual percent. Outputs continuous and annual effective spreads as decimals for each matched date and tenor. |
| `schedule FILE YEAR MONTH BASE` | Monthly columns month (YYYY-MM) and level in index points with up to five decimal places. Requires both publications for a full month. |
| `season FILE METHOD` | Same monthly schema. Reports counts, growth factors and standard errors of centered **log** effects, plus calendar-year count and residual RMS on stderr. |
| `daily YEAR MONTH LEFT RIGHT BASE` | Two adjacent lagged fixings and base as integers scaled by 100,000. |
| `zc YEARS TENOR=RATE ...` | Interpolated annual effective zero inflation rate. |
| `cap F K V`, `floor F K V` | Undiscounted unit option on a gross ratio, gross strike and total log variance. |

Use CSV headers or a `.json` array of flat objects with those keys. Blank cells, NA, N/A, NaN, null and a single dot denote missing observations. In JSON use null or quoted missing markers. Duplicate columns, dates and monthly keys fail. Missing yield pairs are excluded. Missing months break both adjacent log returns.

## Seasonal inference

The [CPI series](data/cpi.csv) gives 83 returns from 84 monthly levels. February's fitted multiplier is 1.00245926 and December's is 0.99652192. The estimator fits destination-month dummies, centers the twelve coefficients equally, then exponentiates. The product of factors is one. The one-hot design has an exact thin SVD with singular values equal to square roots of month counts. Unidentified months fail explicitly.

- `hc0` through `hc3` use heteroskedasticity-consistent variances. HC1 applies N/(N−12).
- `crv1` through `crv3` cluster by destination calendar year. CRV1 scales by G/(G−1) × (N−1)/(N−12). CRV2 and CRV3 use inverse square root and inverse residual leverage blocks, respectively. CRV3 includes (G−1)/G. N counts returns and G counts years.
- `hac=L` uses Bartlett weights by calendar-month distance through lag L. `bootstrap=B` resamples whole years with replacement and reports sample standard deviations over B draws. The CLI uses seed zero. A rank-deficient draw fails the fit.

Only seven calendar years contribute to this sample. Treat cluster inference and the bootstrap as diagnostics. The lower-level `Seasonality::fit` retains its balanced whole-year contract. Use `Monthly::estimate` for partial years.

## Pricing conventions

- **Indexation.** For day d in a month of D days, interpolate M−3 and M−2 with weight (d−1)/D on M−2. Day one needs only M−3. The integer API rounds both reference level and ratio half up at five decimals. Use `interpolate` for raw levels. Supply a consistent index base and publication vintage.
- **Seasonality.** Average monthly log changes by destination month and subtract the mean across months. Exponentiating gives twelve growth factors with unit product. Apply the cumulative multiplier once to unseasonalized growth, or divide to remove it.
- **Curves.** ZCIIS nodes satisfy G(T) = (1+K)ᵀ. Interpolate log G from G(0) = 1. Annual YoYIS nodes solve Σ Dᵢ(Aᵢ Gᵢ/Gᵢ₋₁ − 1 − K) = 0 with constant annual growth between consecutive quoted maturities. Aᵢ is the model convexity multiplier or one. Breakeven growth equals real divided by nominal discount factors. Out-of-range queries fail. `Curve::yoy_option` prices an annual cap or floor strip at a net rate strike.
- **Options.** For gross forward F, strike K and total variance V, the unit put is KΦ(−d₂) − FΦ(−d₁), with d₁ = log(F/K)/√V + √V/2 and d₂ = d₁ − √V. `RatioOption` includes payment delay and discounting. `Smile` interpolates total variance in log strike/forward within one expiry.
- **Models.** Jarrow–Yildirim uses nominal and real Gaussian short rates with constant parameters. With B = σ(1−exp(−aτ))/a, the log-index loading is (Bₙ, −Bᵣ, σᵢ) until fixing. Integrate the correlated squared difference of end and start loadings, splitting at reset. `ForwardMarket` implements a restricted Belgrade–Benhamou–Koehler-style specification with a common CPI driver, piecewise residual-maturity volatility and Ho–Lee nominal rates. Both return payment-measure growth corrections.
- **Bonds.** Supply ordered remaining payments, M−3 and M−2 fixing states, and signed indexed accrued cash. The last payment redeems principal. TIPS and three-month UK linkers pay semiannually, OAT€i annually. Only TIPS and OAT€i add a strike-one put on principal. Clean cash equals dirty cash less accrued cash. IE01 is half the up-minus-down PV difference for ±1 bp continuous inflation shifts at fixed nominal discounting. Real DV01 reverses the difference for discount-rate shifts at fixed inflation. Known observations stay fixed. `Bond::price_and_risk` shares model moments across the shifts.

See the [pricing example](benchmarks/kernel.rs) for the library calls, including the three redemption conventions.

### Scope

The caller owns calendars, day counts, stubs, detached coupons, index rebasing, parameter calibration and quote conventions. The five-decimal path follows US and UK conventions. French rounding was unconfirmed, so validate against the issue's published coefficient. Projected references use unrounded means. With no smile, a single uncertain fixing uses a Black put after subtracting the known contribution from the strike. Two uncertain fixings use moment matching. A supplied smile refers to the full reference ratio. The smile has no arbitrage repair or wing extrapolation. Older UK eight-month gilts are outside scope. No live security, QuantLib or vendor-price reconciliation has been performed. Only US data are bundled. Supply compatible RPI or HICP excluding tobacco observations for other markets.

## Same-host floor benchmark

[Recorded samples and versions](benchmarks/results.json) on Apple M5 Max, macOS arm64, Rust 1.98.1, Apple Clang 21.0.0 and Python 3.12.14 with NumPy 2.6.0 and SciPy 1.18.1. Rscript was absent from PATH. The harness includes the R reference when available.

The workload prices **9,554,112 discounted principal floors**. Each of the 132,696 date-tenor pairs (2–20 years) is crossed with 72 trailing twelve-month sums of squared log changes from the CPI history. Each sum is treated as an annual variance scenario. This is a cross-period stress exercise. It uses no implied volatility quotes and makes no historical trading claim.

For tenor T, continuous nominal and real rates n and r, and annual variance v, use F = exp((n−r)T), discount exp(−nT), gross strike one and total variance vT. Each engine writes the full vector of unit present values. Timings cover in-process repricing, including native thread creation and joining. They exclude process launch, parsing, invariant transforms, table construction, output allocation, serialization and checksum reduction.

| Engine | Median ms | Engine time / Rust | Sum of PVs | Absolute sum error vs SciPy | Max absolute PV error vs SciPy |
|---|---:|---:|---:|---:|---:|
| Rust release | 4.779333 | 1.00× | 3709.214939547538 | 4.54747e-13 | 3.40006e-16 |
| Clang `-O3 -mcpu=native` | 5.157000 | 1.08× | 3709.2149395475367 | 9.09495e-13 | 4.3715e-16 |
| Python / SciPy | 115.024958 | 24.07× | 3709.2149395475376 | 0 | 0 |

Nine runs follow two warmups. Rust and Clang both use native CPU targeting, eight workers, 1,024-node blocks and seventh-degree local normal CDF polynomials. Rust uses explicit fused multiply-adds. Python uses vectorized SciPy `ndtr` and reusable NumPy buffers in a single thread. The comparisons combine algorithm and threading effects. Rust and Clang differ by at most 2.16 × 10⁻¹⁶ per price and 1.37 × 10⁻¹² in the full sum (upper bounds rounded up). The harness checks individual values and unrounded `math.fsum` checksums against absolute tolerance 10⁻¹⁰.

The benchmark measures the floor component only. The local gate also checks curve exports, seasonal inference, lagged schedules, swap repricing, model quadrature and bond sensitivities. `./scripts/verify.sh` writes fresh measurements to `target/results.json` and checks the committed receipt. Use `./scripts/verify.sh --record` to replace the receipt, then update the table before running the gate again.

## Sources

- [BLS US city average, all items, unadjusted CPI-U](https://www.bls.gov/regions/mid-atlantic/data/consumerpriceindexhistorical_us_table.htm) supplies [2018–2024 observations](data/cpi.csv) in index points.
- [US Treasury, 31 CFR 356 Appendix B](https://treasurydirect.gov/files/laws-and-regulations/auction-regulations-uoc/31-cfr-part-356.pdf), [UK DMO offering terms](https://www.dmo.gov.uk/media/atpfryzb/prosp230709b.pdf#page=4) and [AFT annual report, p. 93](https://www.aft.gouv.fr/files/medias-aft/7_Publications/7.3_RA/RA%202024/0045-24-AFT-RA%202024-INT%20-%20Eng_Web.pdf#page=93) describe the sovereign conventions for US CPI-U, UK RPI and euro HICP excluding tobacco.
- [Andersen, §2.3](https://research-api.cbs.dk/ws/portalfiles/portal/58915955/AllanSallTangAnderen_PhDThesis.pdf#page=64) and [MathWorks YoY floor equations](https://www.mathworks.com/help/fininst/fininstrument.yearyearinflationfloor.html) provide model cross-checks.
