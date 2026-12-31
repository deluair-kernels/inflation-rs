# inflation-rs

Rust pricing kernels for lagged inflation indices, annual inflation swaps, CPI options and sovereign linkers. The core uses the standard library and system libm. Rates are annual decimals, times are years from settlement, and prices are cash amounts for the supplied face.

## Run locally

Use a current stable Rust toolchain. The local verification script also needs Clang and uv. It resolves pinned NumPy and SciPy versions, runs release tests and rewrites the benchmark results.

```sh
scripts/verify.sh
target/release/inflation daily 2024 2 30705100 30674600 24786700
```

The command prints February 2024 day numbers and ratios. The inputs are November and December 2023 US CPI-U and a January 2018 reference base, each multiplied by 100,000. The first row is `01,1.23877`. Use `inflation zc YEARS TENOR=RATE ...` for an annual zero rate and `inflation floor F K V` or `inflation cap F K V` for an undiscounted gross-ratio option with total log variance V.

The library exposes the full pricing API. This example uses the same observations.

```rust
use inflation_core::index::{History, month};

fn main() -> inflation_core::Result<()> {
    let history = History {
        first: month(2023, 11)?,
        levels: &[30_705_100, 30_674_600],
    };
    let (level, ratio) = history.reference(month(2024, 2)?, 1, 24_786_700)?;
    assert_eq!((level, ratio), (30_705_100, 123_877));
    Ok(())
}
```

See [the executable pricing example](benchmarks/kernel.rs) for curve construction, model inputs, bond valuation and risk.

## Pricing conventions

- **Indexation.** For day d in a month of D days, interpolate M−3 and M−2 with weight (d−1)/D on M−2. Day one needs only M−3. The integer API rounds both reference level and ratio half up at five decimals. Use `interpolate` for raw levels. Supply a consistent index base and publication vintage.
- **Seasonality.** Average monthly log changes by destination month and subtract the mean across months. Exponentiating gives twelve growth factors with unit product. Apply the cumulative multiplier once to unseasonalized growth, or divide to remove it.
- **Curves.** ZCIIS nodes satisfy G(T) = (1+K)ᵀ. Interpolate log G from G(0) = 1. Annual YoYIS nodes solve Σ Dᵢ(Aᵢ Gᵢ/Gᵢ₋₁ − 1 − K) = 0 with constant annual growth between consecutive quoted maturities. Aᵢ is the model convexity multiplier or one. Breakeven growth equals real divided by nominal discount factors. Out-of-range queries fail.
- **Options.** For gross forward F, strike K and total variance V, the unit put is KΦ(−d₂) − FΦ(−d₁), with d₁ = log(F/K)/√V + √V/2 and d₂ = d₁ − √V. `RatioOption` includes payment delay and discounting. `Smile` interpolates total variance in log strike/forward within one expiry.
- **Models.** Jarrow–Yildirim uses nominal and real Gaussian short rates with constant parameters. With B = σ(1−exp(−aτ))/a, the log-index loading is (Bₙ, −Bᵣ, σᵢ) until fixing. Integrate the correlated squared difference of end and start loadings, splitting at reset. `ForwardMarket` implements a restricted Belgrade–Benhamou–Koehler-style specification with a common CPI driver, piecewise residual-maturity volatility and Ho–Lee nominal rates. Both return payment-measure growth corrections.
- **Bonds.** Supply ordered remaining payments, M−3 and M−2 fixing states, and signed indexed accrued cash. The last payment redeems principal. TIPS and three-month UK linkers pay semiannually, OAT€i annually. Only TIPS and OAT€i add a strike-one put on principal. Clean cash equals dirty cash less accrued cash. IE01 is half the up-minus-down PV difference for ±1 bp continuous inflation shifts at fixed nominal discounting. Real DV01 reverses the difference for discount-rate shifts at fixed inflation. Known observations stay fixed.

### Scope

The caller owns calendars, day counts, stubs, detached coupons, index rebasing, parameter calibration and quote conventions. The five-decimal path follows US and UK conventions. French rounding was unconfirmed, so validate against the issue's published coefficient. Projected daily references use unrounded means and a moment-matched lognormal floor for two fixing dates. The smile has no arbitrage repair or wing extrapolation. Older UK eight-month gilts are outside scope. No vendor-price reconciliation has been performed.

## Measurements

[Recorded samples and toolchains](benchmarks/results.json) on Apple M5 Max, Rust 1.98.1 and Apple Clang 21.0.0. Times are median microseconds for nine in-process runs after two warmups. Speedup divides reference time by Rust time.

| Workload | Rust µs | Clang -O3 µs | Python µs | vs C | vs Python |
|---|---:|---:|---:|---:|---:|
| 1,278,200 rebased daily ratios | 455.125 | 871.000 | 1,176.625 NumPy | 1.91× | 2.59× |
| 33,600 unit principal floors | 187.208 | 903.000 | 572.042 SciPy | 4.82× | 3.06× |

Rebasing sums scaled integers for 1,826 bases across 700 daily levels. The floor stress crosses 365-day historical gross ratios with 48 rolling sums of twelve squared monthly log changes. These are historical stress inputs, without market calibration. Rust uses a reusable piecewise Taylor normal CDF table, C uses scalar erfc and SciPy uses vectorized ndtr. Timings exclude setup, compilation and process launch. Both benchmarks compare identical outputs using different numerical implementations. Host load can affect these short runs.

## Sources

- [BLS US city average, all items, unadjusted CPI-U](https://www.bls.gov/regions/mid-atlantic/data/consumerpriceindexhistorical_us_table.htm) supplies [2018–2024 observations](benchmarks/cpi.txt) in thousandths of an index point.
- [US Treasury, 31 CFR 356 Appendix B](https://treasurydirect.gov/files/laws-and-regulations/auction-regulations-uoc/31-cfr-part-356.pdf), [UK DMO offering terms](https://www.dmo.gov.uk/media/atpfryzb/prosp230709b.pdf#page=4) and [AFT annual report, p. 93](https://www.aft.gouv.fr/files/medias-aft/7_Publications/7.3_RA/RA%202024/0045-24-AFT-RA%202024-INT%20-%20Eng_Web.pdf#page=93) describe the sovereign conventions for US CPI-U, UK RPI and euro HICP excluding tobacco.
- [Andersen, §2.3](https://research-api.cbs.dk/ws/portalfiles/portal/58915955/AllanSallTangAnderen_PhDThesis.pdf#page=64) and [MathWorks YoY floor equations](https://www.mathworks.com/help/fininst/fininstrument.yearyearinflationfloor.html) provide model cross-checks.
