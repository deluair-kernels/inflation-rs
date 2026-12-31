# Codebase ledger

## 2026-12-30 · SOTA v2 (New York)

**VERIFIED** against [the source manifest](../data/MANIFEST.md). The [Fed nominal](https://www.federalreserve.gov/data/nominal-yield-curve.htm) and [TIPS](https://www.federalreserve.gov/data/tips-yield-curve-and-inflation-compensation.htm) extracts intersect on 7,295 calendar rows. Pairwise filtering gives 6,984 dates × 19 maturities = 132,696 observations. Independent decimal subtraction reproduced the README statistics. All 84 [BLS CPI-U levels](https://www.bls.gov/regions/mid-atlantic/data/consumerpriceindexhistorical_us_table.htm) match the converted CSV.

| Area | Verified change or constraint |
|---|---|
| data, CLI | CSV and JSON use unique fields, validated calendar keys and decimal level units. Month gaps are explicit. Schedule generation requires both lagged fixings. Individual day one still needs only M−3. No yield imputation. |
| season | The old whole-year sample excluded the last 11 returns. The new estimator uses all adjacent pairs and exact singular values for the monthly dummy design. Dense NumPy pseudoinverse and sandwich checks cover HC0–3, calendar-year CRV1–3 and Bartlett HAC(12). Bootstrap reproducibility checked across reversed JSON and CSV. A fit or bootstrap resample without coverage of every destination month fails closed. |
| curve | Direct log nodes preserve tiny rates. Continuous discount curves, log-spread breakevens, stable ZC and YoY net cash flows, one-pass YoY legs and annual YoY cap/floor parity. |
| option, bond | ATM erf path, OTM pricing plus intrinsic, deterministic expiries, exact remaining strike on partly fixed principal without a smile and zero floor once the known part covers par. Shared moments for central IE01. Real DV01 uses the equivalent hyperbolic sine of the rate bump times payment time. |
| benchmark | The initial rounded grid checksum could conceal offsetting errors. Native implementations now share cache blocks, worker count and CDF polynomial order. The harness checks every final price against SciPy and compares unrounded sums. It measures floor repricing alone. |

**VERIFIED** locally by `./scripts/verify.sh` with formatting, Clippy, locked release build, seven integration tests, 28 independent pricing and seasonal outputs, empirical curve exports and 9,554,112 floor comparisons. The [v2 receipt](../benchmarks/results.json) contains the samples and data hashes. The verification script writes repeat runs under target. Rscript was absent from PATH.

**COULD NOT CONFIRM** the cause of the largest discrepancy between the two-vintage nominal less TIPS spread and BKEVEN06 (2.7400 bp absolute, 2001-02-14). Keep the calculated spread labeled separately. French issue rounding and live instrument reconciliation remain open. The stress volatilities are historical scenarios, without market calibration.

## 2026-12-30 · Initial release verification (New York)

| Module | Contract |
|---|---|
| inflation-core/index | Gregorian M−3/M−2 interpolation, scaled integer rounding, exact reciprocal rebasing, normalized seasonal growth |
| inflation-core/curve | Positive factors anchored at unity, log interpolation, annual ZC and YoY swap repricing, discount-factor breakevens |
| inflation-core/option | Gaussian and bucketed forward models, payment-measure adjustments, total-variance smiles, scalar Black and allocation-free floor grid |
| inflation-core/bond | Known and projected fixing pairs, payment-date discounting, principal protection, central cash sensitivities |
| inflation-cli | Daily ratios, interpolated zero rates and unit caps or floors |
| benchmarks | Rust timer, Clang reference, NumPy direct division and SciPy quadrature |

**VERIFIED** against the [BLS table](https://www.bls.gov/regions/mid-atlantic/data/consumerpriceindexhistorical_us_table.htm). All 84 CPI-U observations match the 2018–2024 rows. The fixture stores thousandths and the daily API takes hundred-thousandths.

**VERIFIED** locally by `scripts/verify.sh`. Formatting, Clippy with warnings denied, release build, seven integration tests and the hosted-workflow check passed. Coverage includes century leap rules, missing publications, integer division boundaries, seasonal reversal, sparse swap repricing, forward model limits, put-call parity and principal-only protection. SciPy and NumPy checked 25 floating outputs within 2e-13 absolute tolerance. The [initial measurement receipt](https://github.com/deluair/inflation-rs/blob/b8499e3f5743257102e47316227490e66cd6c116/benchmarks/results.json) uses UTC. Every timed implementation returned 148952698713 for ratios and 1482639910 for the grid sum rounded after multiplication by 10⁸.

**COULD NOT CONFIRM** French contractual rounding from the [AFT report](https://www.aft.gouv.fr/files/medias-aft/7_Publications/7.3_RA/RA%202024/0045-24-AFT-RA%202024-INT%20-%20Eng_Web.pdf#page=93). Use issue-specific coefficients for settlement reconciliation. Model validation covers mathematical identities and independent numerical integration. Live security reconciliation remains open.
