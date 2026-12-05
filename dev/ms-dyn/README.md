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
| `grainsize_test.R` | Gradient cost of both models with grainsize 1 and with a single slice (historical: ran before PR #83 and no longer matches the models). |
| `rare_species.R` | Recovery of two rare species (6 replicates). Writes `rare_species/` and `rare_species.rds`; log `rare_species.log`. |
| `curiango_pilot.R` | Short-chain pilot of 20 simulated species on the design of `curiango`, projecting the time of a full fit. Setting `centered`: `FALSE` wrote `curiango_pilot.rds` (log `curiango_pilot.log`), `TRUE` writes `curiango_pilot_centered.rds` (log `curiango_pilot_centered.log`). |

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
"ms per gradient" in the two tables above is total chain time (warmup,
sampling and generated quantities) divided by the leapfrog steps of the
sampling phase only, so it overstates the absolute cost of a step (about
2x); the ratios between models, run with the same settings, are unaffected.
`cost_small.R` now divides sampling time by sampling steps. PR #83 derives the grainsize of the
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

## Grainsize (04/12/2026)

After PR #83 the prototype takes `grainsize` as data, the number of
physical sites per `reduce_sum()` slice, set with `.grainsize(nsite_phys,
threads)` as `fp_occu_ms()` does for units. The equivalence checks still pass
(gaps 1.2e-14 and 1.1e-14). The cost table above predates this change.

## Rare species (04/12/2026)

Simulated data, the small design (12 species x 80 sites x 5 seasons x 8
occasions, 30% of site-seasons verified on 3 occasions), 6 replicates (seeds
41-46). Ten species are drawn from the community distributions; species 11
and 12 are rare and fixed at logit psi1 = -2.5, logit col = -3.5 (both about
2.5 and 2.9 community sds below the means) and logit ext = -0.5 (1.4 sds
above), with p11 = 0.30 and the median false-positive gap. Each held 22-44
occupied site-seasons, 5-13 colonisations, 48-107 true and 49-71 false
automated detections, and 10-35 verified detections. All 6 fits converged
(max R-hat 1.007, no divergences, 9-13 min each with two fits at once).

| Group | Parameter | Mean bias (logit) | Mean 90% width | Coverage |
|---|---|---|---|---|
| common (60) | psi1 | -0.01 | 0.85 | 0.87 |
| common | col | -0.04 | 0.81 | 0.90 |
| common | ext | 0.00 | 0.78 | 0.92 |
| rare (12) | psi1 | 0.12 | 1.46 | 1.00 |
| rare | col | 0.12 | 1.20 | 1.00 |
| rare | ext | -0.42 | 1.63 | 0.83 |

Initial occupancy and colonisation of the rare species are recovered,
with wider intervals. Their extinction is pulled toward the community mean
(-1.5): the posterior mean is below the truth in 10 of 12 cases, and 2 of 12
intervals miss it. Extinction of a rare species rests on few occupied-to-next
transitions, so the hierarchy shrinks it; this is the expected behaviour of
partial pooling, not a failure of the model, but a user reading the
extinction of a rare species should know it is shrunk.

## Pilot on the curiango design (04/12/2026)

Simulated detections for 20 species (community of `cost_small.R`, seed 51)
on the real structure of `curiango`: 7 sites x 460 nights (25/11/2023 to
26/02/2025, dates without data filled in), the 1,753 site-nights with data,
their 97,806 automated recordings and 1,199 verified recordings per species
(64,400 units, 626,893 simulated automated detections). Pilot: 4 chains of
150 + 100, 2 threads each (8 cores), `adapt_delta = 0.95`.

| Wall time | ms per leapfrog step (sampling) | Steps per sampling iteration | Iterations at max treedepth (10) | Divergences |
|---|---|---|---|---|
| 42.8 min | 12.6 | 812 | 174 of 400 (44%) | 0 |

At these numbers a fit of 1000 + 1000 would take about 5.2 h per chain (2.8 h
of sampling, warmup about 0.84 times the sampling cost per iteration; the
log of the run printed 12.8 h, from the same per-step error as above,
corrected in the script and recomputed from `curiango_pilot.rds`). This is
not a reliable estimate: the gradient is cheap, and the cost comes from the
number of steps per iteration, about 50 times that of the small design
(about 16).
Two causes are likely and neither has been tested:

- 150 warmup iterations leave almost no window for adapting the metric;
- with about 98,000 automated occasions per species, the species-level
  detection and false-positive parameters, and the colonisation and
  extinction (informed by up to 3,213 transitions per species), are strongly
  identified, the case where the non-centred parameterisation (the default
  of `.build_ms_stan_data()`, and fixed for `zp`, `zc`, `ze` in the
  prototype) gives a hard geometry and the centred one is usually better.

### Centred pilot (04/12/2026)

The prototype now takes `centered_occ` for `psi1`, `col` and `ext`: with 1,
`zp`, `zc` and `ze` are the species logits, drawn from `Normal(mu, sigma)`
(the equivalence checks, run non-centred, still pass). Second pilot, same
data and seed, with `centered = centered_occ = TRUE` and 300 + 100 iterations:

| Pilot | Wall time | ms per leapfrog step (sampling) | Steps per sampling iteration | Max treedepth | Divergences |
|---|---|---|---|---|---|
| non-centred, 150 + 100 | 42.8 min | 12.6 | 812 | 10 (44% of iterations) | 0 |
| centred, 300 + 100 | 23.5 min | 10.9 | 28 | 5 | 0 |

With the centred parametrisation the sampler takes about 30 times fewer
steps per iteration; the 100 sampling iterations took 23-44 s per chain.
Almost all of the pilot's time is warmup (1,228-1,386 s per chain), and
most of it is likely spent in the first iterations, before the step size
and metric adapt. The script's projection for 1000 + 1000, 1.3 h per chain,
charges every warmup iteration the pilot's average warmup cost, so it is an
upper bound. If the warmup cost after the first 300 iterations falls to
that of sampling (my inference, not measured), a full fit would take about
30 min per chain (8 cores). Either way a full fit stays under 2 h on the
Mac. The pilot's 100 draws per chain are too few to judge convergence or
recovery.

## Run

```sh
Rscript dev/ms-dyn/check_equivalence.R
sh dev/ms-dyn/run-cost-small.sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript dev/ms-dyn/rare_species.R
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 Rscript dev/ms-dyn/curiango_pilot.R
```
