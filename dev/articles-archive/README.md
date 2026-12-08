# Archived articles

These files are the original sources of vignettes that were removed from the
site on 2026-12-08 and merged into other articles. They are kept unchanged for
reference and are not built (`dev/` is in `.Rbuildignore`). Paths to caches
inside them are those of their former location (`vignettes/`), so they do not
render from here without copying the files they need.

| Archived file | Former location | Merged into |
|---|---|---|
| `fp_variation.Rmd` | `vignettes/` (CRAN vignette) | `vignettes/site_effects.Rmd`: `#among-sites` (one dataset with `random_fp`) and `#among-occasions` (an occasion covariate in `fp`); its "Which to use" items joined that of `site_effects`. Its cache stays at `vignettes/fp-variation-results.rds`, written by `dev/precompute-fp-variation.R`. |
| `simulation.Rmd` | `vignettes/` (CRAN vignette) | `vignettes/calibration.Rmd` (`#simulating`), which now opens with the regimes and observation options of `simulate_fp()`. |

The old URLs (`articles/fp_variation.html`, `articles/simulation.html`)
redirect to those sections through `redirects:` in `_pkgdown.yml`.
