# Changelog

## Unreleased
### Fixed
- **`p_corr_pp()` used `mean(a, b, c, ...)` instead of `mean(c(a, b, c, ...))`.** R's `mean()` takes extra arguments as
  `trim`/`na.rm`, so the call silently returned the first value (31.9) rather than the average (32.0) of the six
  literature values for the partial molar volume of O2. Effect on pO2 is about 5e-5 relative at 12 bar, but it is a real
  error. Found while porting the function to Python and comparing outputs. Fixed in `05_metabolic_index.R` and
  `Metabolic index calculator.R`.
- Removed two figures that disagreed with the committed result tables (a legend that did not match the data, and a
  variable named DOM where the result tables contain POC).

### Added
- Modular pipeline `00`-`10` under `R scripts/pipeline/`, with caches and a run-order README.
- Summary statistics, diagnostic figures and a sensitivity analysis computed from the committed result files.
- R unit tests, a Python port of the Metabolic Index validated against R (96 reference cases), CI, Makefile, Dockerfile.
- Data dictionary (`Data/README.md`).
