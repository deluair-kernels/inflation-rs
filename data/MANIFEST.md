# Empirical inputs

VERIFIED on 2026-12-30 (New York). CSV files use UTF-8, one header, LF line endings and no row index. Counts exclude headers and include the date or month column in the width.

| File | First through last observation date | Rows | Columns | Missing yield cells | SHA-256 |
|---|---|---:|---:|---:|---|
| sveny.csv | 1999-01-04 to 2026-12-18 | 7,295 | 20 | 5,776 | 79d73af66623e82eff8bc49ccfb4fb9294f33146aed1d09c02f6310b9753b25b |
| tipsy.csv | 1999-01-04 to 2026-12-18 | 7,295 | 20 | 5,890 | 13bb672384824d1167dd23bad42ecdb787f34d931e5991594bfb392f30d16e53 |
| cpi.csv | 2018-01 to 2024-12 | 84 | 2 | n/a | 2d09048cc06f1fdca5b439e06d108e72abc0be48b089119138e41cc1cd159f9d |

## Federal Reserve Board staff estimates

- [Nominal curve](https://www.federalreserve.gov/data/nominal-yield-curve.htm), [source CSV](https://www.federalreserve.gov/data/yield-curve-tables/feds200628.csv). Staged snapshot `feds200628.csv.gz` through 2026-12-18, 17,093 rows × 100 fields. Compressed SHA-256 `7bef895bfc687ab9ac9c801cc6548c934a184d08b7abc4a662ec8e9199eaa0e5`. The upstream publication timestamp for this snapshot is unconfirmed.
- [TIPS curve and inflation compensation](https://www.federalreserve.gov/data/tips-yield-curve-and-inflation-compensation.htm), [source CSV](https://www.federalreserve.gov/data/yield-curve-tables/feds200805.csv). HTTP Last-Modified 2026-12-29 20:00:09 UTC, through 2026-12-25, 7,300 rows × 127 fields. Raw SHA-256 `6dba4115f7c8d072b01691da0574234990bf9a364deec354c7f7eb986e94542a`.

For each source, start at the header beginning with `Date,`. Keep the sorted intersection of dates. Copy Date and the original text of SVENY02–SVENY20 or TIPSY02–TIPSY20, including NA. These are continuously compounded annual zero yields in percent for integer maturities in years. The files retain holidays. Pricing uses each pair with both yields observed, without filling gaps. The two source vintages can be revised independently.

The calculated nominal less real spread differs from the source's separate BKEVEN field by up to 2.7400 bp (absolute, rounded, 2001-02-14 at six years, checked across 132,696 pairs). The cause is unconfirmed. The benchmark uses the two yield columns throughout. Neither series is a pure expectation of future CPI.

## Monthly prices

[Bureau of Labor Statistics historical CPI table](https://www.bls.gov/regions/mid-atlantic/data/consumerpriceindexhistorical_us_table.htm), US city average, all items, CPI-U, unadjusted, 1982–84 = 100. Transcribed the existing 2018–2024 fixture from commit `b8499e3f5743257102e47316227490e66cd6c116` into calendar order, dividing integer thousandths by 1,000. All 84 levels were cross-checked against the BLS table on the verification date. This is a historical extract without release timestamps.
