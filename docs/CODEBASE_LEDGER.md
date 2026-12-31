# Codebase ledger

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

**VERIFIED** locally by `scripts/verify.sh`. Formatting, Clippy with warnings denied, release build, seven integration tests and the hosted-workflow check passed. Coverage includes century leap rules, missing publications, integer division boundaries, seasonal reversal, sparse swap repricing, forward model limits, put-call parity and principal-only protection. SciPy and NumPy checked 25 floating outputs within 2e-13 absolute tolerance. The [measurement receipt](../benchmarks/results.json) uses UTC. Every timed implementation returned 148952698713 for ratios and 1482639910 for the grid sum rounded after multiplication by 10⁸.

**COULD NOT CONFIRM** French contractual rounding from the [AFT report](https://www.aft.gouv.fr/files/medias-aft/7_Publications/7.3_RA/RA%202024/0045-24-AFT-RA%202024-INT%20-%20Eng_Web.pdf#page=93). Use issue-specific coefficients for settlement reconciliation. Model validation covers mathematical identities and independent numerical integration. Live security reconciliation remains open.
