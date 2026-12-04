# Prototype: dynamic multispecies false-positive occupancy

Prototype of the model scoped in `dev/proposal-ms-dyn.md` (approved 03/12/2026).
Each site-season is a "site" of `fp_occu_ms.stan`, so the observation model and
the data builder (`.build_ms_stan_data()`) are reused unchanged. The occupancy
process becomes a forward pass over seasons for each site x species chain, with
species-level initial occupancy, colonisation and extinction drawn from
community distributions (intercept-only, non-centred):
`logit(psi1) = mu_psi1 + sigma_psi1 * zp`, and likewise for `col` and `ext`.
Nothing here is exported or tested by the package; `dev/` is in `.Rbuildignore`.

## Files

| File | What it does |
|---|---|
| `fp_occu_ms_dyn.stan` | The prototype. Units are ordered site, season, species; `reduce_sum()` runs over physical sites. |
| `check_equivalence.R` | Equivalence of `log_lik` with the package models (see below). |
| `cost_small.R` | Cost on the small design of the proposal (section 6) against the equivalent `fp_occu_ms()` fit, and recovery of the community parameters. Writes `cost_small.rds`. |
| `run-cost-small.sh` | Runs `cost_small.R` on the Mac after the random_ver grid, with `caffeinate -w`. Log: `cost_small.log`. |
| `grainsize_test.R` | Gradient cost of both models with the package grainsize (1) and with a single slice. |

## Equivalence (03/12/2026)

`log_lik` of the prototype computed with standalone `generate_quantities()`
(`sig_figs = 18`) at parameter values from short fits of the package models:

- one season against `fp_occu_ms.stan` (`occ = ~ 1`): max gap 1.2e-14;
- one species, species deviations at 0, against `fp_occu_dyn.stan`
  (intercept-only `psi1`, `col`, `ext`): max gap 1.1e-14.

## Cost on the small design (04/12/2026)

Simulated data: 12 species x 80 sites x 5 seasons x 8 automated occasions,
30% of site-seasons verified on 3 occasions, seed 31 (10,059 automated
detections). Both models: 4 chains of 1000 + 1000, one thread each, chains in
parallel, `adapt_delta = 0.95`, on an Apple M5 Pro.

| Model | Minutes | Max R-hat | Min bulk ESS | Divergences | Leapfrog steps | ms per gradient |
|---|---|---|---|---|---|---|
| `ms_dyn` (prototype) | 9.2 | 1.011 | 723 | 0 | 124,883 | 4.4 |
| `ms` (`fp_occu_ms.stan`, site-seasons as sites) | 82.3 | 1.004 | 1,086 | 0 | 133,768 | 36.9 |

The raw time ratio `ms_dyn / ms` is 0.11, but it does not measure the cost of
the dynamics. Both fits took a similar number of leapfrog steps, and the whole
difference is the cost per gradient. `fp_occu_ms.stan` calls `reduce_sum()` with
grainsize 1 over its 4,800 units (site-season x species) and passes unit-length
parameter vectors (`lpsi`, `e_fp`, `d_ver`) as shared arguments, which are
copied for every slice; the prototype slices over 80 sites. Short fits of the
same data (4 x 150 + 150, `grainsize_test.R`; the numbers below come from
scratch copies of that script run on 04/12/2026):

| Model | Grainsize 1 (ms per gradient) | One slice (ms per gradient) |
|---|---|---|
| `ms` | 41.4 | 2.39 |
| `ms_dyn` | 5.69 | 2.88 |

With a single slice in both, the prototype costs about 1.2x per gradient, and
with similar numbers of leapfrog steps the time ratio is about 1.1-1.2x, within
the continuation criterion (up to 2x the equivalent `fp_occu_ms()` fit).
"ms per gradient" here is total chain time (warmup, sampling and generated
quantities) divided by leapfrog steps. PR #83 derives the grainsize of the
package models from the threads; the prototype keeps grainsize 1, so a later
comparison should give both models the same grainsize.

Recovery of the community parameters by the prototype (posterior mean and 90%
interval); every truth falls inside its interval:

| Parameter | Truth | Mean | 5% | 95% |
|---|---|---|---|---|
| `mu_psi1` | 0.0 | 0.30 | -0.25 | 0.84 |
| `sigma_psi1` | 1.0 | 1.13 | 0.77 | 1.60 |
| `mu_col` | -1.5 | -1.61 | -1.98 | -1.23 |
| `sigma_col` | 0.7 | 0.72 | 0.48 | 1.07 |
| `mu_ext` | -1.5 | -1.43 | -1.78 | -1.09 |
| `sigma_ext` | 0.7 | 0.71 | 0.47 | 1.02 |

One simulated dataset only; this is a cost check, not a calibration study.

## Run

```sh
Rscript dev/ms-dyn/check_equivalence.R
sh dev/ms-dyn/run-cost-small.sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript dev/ms-dyn/grainsize_test.R
```
