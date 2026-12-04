# Site random effect on the verified detection probability

Prototype for the roadmap item of 01/12/2026 (`dev/roadmap-v2.md`). Origin:
the Bocaina data (tadpoles as the verified method, calling males as the
automated one), where `fp_ppc(method = "verified")` fails (p_B = 0) and the
verified detections per pool × species are bimodal (many 6 of 6 months,
many 1 of 6).

## Files

- `fp_occu_ver_re.stan`: single species, automated method (false positives
  optional), verified method with logit(r11_i) = delta0 + d_i,
  d_i ~ Normal(0, sigma_ver), half-Normal(0, 1) on sigma_ver; other priors as
  `fp_priors()`. Its generated quantities give the Freeman–Tukey PPC of the
  verified detections, as `fp_ppc(method = "verified")`.
- `pilot.R`, `pilot.rds`: the pilot below.
- `fp_occu_ms_ver_re.stan`, `pilot_ms.R`, `pilot_ms.rds`: the multispecies
  pilot below.
- `grid.R`, `run-grid.sh`: the grid below; one file per replicate in `grid/`
  (not in git). `grid_summary.R` gathers them in `grid_results.rds` and
  summarises them in `grid_summary.rds`.

## Pilot (01/12/2026)

Design like the Bocaina data: 6 automated and 6 verified occasions at every
site, no false positives, psi = 0.5, p11 = 0.5, r11 = 0.5 at the median site.
Among-site SD of logit(r11) 0, 1 or 2, plus a phenology scenario (no detection
heterogeneity, the verified stage present in only m_i of the 6 occasions,
m_i uniform on 1..6). 12, 30 or 100 sites; **one dataset per cell**, so the
numbers below are single draws, not bias or coverage.

All 24 fits converged: R-hat at most 1.01, no divergences, smallest bulk
ESS 973, about 1 s per fit.

| Sites | True SD | sigma_ver: mean (90% interval) | PPC p_B: base / with effect |
|---|---|---|---|
| 12 | 0 | 0.70 (0.08–1.52) | 0.15 / 0.41 |
| 12 | 1 | 0.93 (0.14–1.86) | 0.07 / 0.30 |
| 12 | 2 | 0.95 (0.13–1.97) | 0.07 / 0.38 |
| 30 | 0 | 0.32 (0.02–0.78) | 0.64 / 0.70 |
| 30 | 1 | 0.94 (0.38–1.57) | 0.09 / 0.53 |
| 30 | 2 | 1.37 (0.71–2.17) | 0.01 / 0.44 |
| 100 | 0 | 0.31 (0.03–0.66) | 0.46 / 0.63 |
| 100 | 1 | 0.72 (0.33–1.10) | 0.01 / 0.31 |
| 100 | 2 | 1.96 (1.46–2.54) | 0.00 / 0.37 |

- **Recovery.** With 30 or more sites the posterior of sigma_ver separates
  from zero when the true SD is 1 or 2. With 12 sites it stays close to the
  prior (means near 1 whatever the truth). In one species of the Bocaina
  data (12 pools) the effect would be weakly identified; in `fp_occu_ms()`,
  with one SD shared by the species, the information would come from all
  pool × species cells (192 in the Bocaina data). That is an expectation, not
  yet tested.
- **PPC.** Without the effect, the verified PPC failed with SD 2 and 30 or
  more sites (p_B 0.00–0.01), as in the Bocaina data. With the effect, p_B
  was 0.30–0.70 in every cell.
- **Occupancy.** psi was the same with and without the effect in every
  cell. Here the automated method almost fixes z (6 occasions with p11 = 0.5
  miss an occupied site with probability 0.016), so the verified detections
  carry little information on z. With a weaker automated method the effect
  could matter for psi; the pilot did not test this.
- **Phenology.** The phenology scenario did not make the base PPC fail (p_B
  0.05–0.58), and sigma_ver stayed small with 100 sites (0.26). r11 was
  biased low (about 0.3 against 0.5 when the stage is present), because it
  absorbs the occasions without the stage. With uniform m_i the counts are
  not bimodal; a bimodal phenology (a stage present in all months at some
  pools and in one month at others) would give the same counts as a large
  sigma_ver. The counts alone do not separate the two; the months of the
  detections do.

## Grid (01/12/2026)

`grid.R` crossed the pilot design with a weaker automated method (p11 = 0.2
against 0.5) and replaced the uniform phenology by a bimodal one: at each
occupied site the verified stage is present in all 6 occasions or in only 1,
with probability 0.5 each, and r11 = 0.5 when present. 12, 30 or 100 sites,
100 replicates per cell, each fitted with and without the site effect: 4800
fits, 8.4 min on 10 workers. Summary in `grid_summary.rds`
(`grid_summary.R`).

**Convergence.** In every cell, at least 98% of the fits had R-hat at most
1.01 and bulk ESS of at least 400; at most 1% had a divergence.

**sigma_ver** (model with the effect; mean of the posterior means, and
coverage of the 90% interval):

| Sites | True SD 1, p11 0.5 / 0.2 | True SD 2, p11 0.5 / 0.2 | True SD 0: lower bound > 0.1 |
|---|---|---|---|
| 12 | 0.87 (0.98) / 0.97 (0.97) | 1.33 (0.71) / 1.29 (0.67) | 19% / 11% |
| 30 | 0.95 (0.92) / 0.99 (0.96) | 1.68 (0.84) / 1.68 (0.88) | 7% / 8% |
| 100 | 0.97 (0.88) / 1.00 (0.89) | 1.86 (0.93) / 1.87 (0.89) | 9% / 7% |

- With SD 1, sigma_ver was recovered at every size. With SD 2, it was
  shrunk toward the half-Normal(0, 1) prior: by a third with 12 sites
  (coverage 0.67–0.71), by about 0.3 with 30 sites and by about 0.15 with
  100 sites.
- With no heterogeneity, the posterior stayed off zero (means 0.30–0.63), as
  a half-Normal prior does, but its lower bound passed 0.1 in only 7–19% of
  the fits.

**PPC of the verified detections** (share of fits with p_B < 0.05):

| Scenario | Base model, 12 / 30 / 100 sites | With the effect |
|---|---|---|
| SD 0 | 0.02–0.07 | 0 |
| SD 1 | 0.20–0.25 / 0.45–0.47 / 0.81–0.89 | 0 |
| SD 2 | 0.51–0.65 / 0.91–0.92 / 1.00 | 0 |
| Bimodal phenology | 0.20–0.27 / 0.43–0.50 / 0.83–0.88 | 0 |

**Occupancy.** psi was close to the truth in every cell, with or without the
effect: largest absolute bias 0.036 (base model, SD 2, 30 sites, p11 = 0.2;
0.018 with the effect). The coverage of the 90% interval of psi was 0.80 to
0.95 in both models. Even with p11 = 0.2, where 6 automated occasions miss an
occupied site with probability 0.26, ignoring the heterogeneity did not bias
psi in this design.

**Phenology.** The bimodal phenology looked like detection heterogeneity to
both checks: the base PPC failed as often as with SD 1, and the model with
the effect estimated sigma_ver at 0.88–1.10, with the lower bound above 0.1
in 97–98% of the fits with 100 sites. psi was unaffected, but r11 was 0.25 to
0.32 (0.5 when the stage is present), because it averages over the occasions
without the stage.

### What this means for the roadmap item

- The effect fixes the verified PPC in every scenario tested, and costs
  nothing in psi when there is no heterogeneity.
- In this design, the heterogeneity did not bias psi, so the effect is a
  matter of model adequacy (an honest PPC, and r11 read as a median over
  sites) more than of occupancy estimates. Other designs (fewer verified
  occasions, false positives, covariates on psi) were not tested.
- With 12 sites, a large SD is underestimated; in a single species of the
  Bocaina data the effect would be weakly identified.
- The effect cannot tell detection heterogeneity from phenology. Where the
  verified method is a life stage, the documentation must say that sigma_ver
  and r11 then absorb the phenology.
- The multispecies version is tested in the next section.

## Multispecies pilot (01/12/2026)

`fp_occu_ms_ver_re.stan` is the multispecies version: random species effects
on occupancy, automated detection and verified detection (as `fp_occu_ms()`
with `by_det = TRUE` and `by_ver = TRUE`), no false positives, and one effect
per site x species cell on logit(r11), d_si ~ Normal(0, sigma_vs), with one
SD shared by all species. Size of the Bocaina data: 16 species x 12 sites,
6 automated and 6 verified occasions. Species vary: logit(psi_s) ~
Normal(0, 1), logit(p11_s) ~ Normal(0, 0.5), logit of the median r11_s ~
Normal(0, 0.5). Scenarios as in the grid: SD of the cell effect 0, 1 or 2, or
the bimodal phenology. `pilot_ms.R`: 50 datasets per scenario, each fitted
with and without the effect (400 fits, 14 min on 10 workers; median 7 to
36 s per fit); results in `pilot_ms.rds`.

**Convergence.** All base fits had R-hat at most 1.01 and bulk ESS of at
least 400. With the effect, 88–100% did; the others had R-hat of 1.02 at
most (one fit with ESS 373). At most 6% of the fits had a divergence. The
check covers the community parameters, sigma_vs and the species effects on
occupancy and automated detection, not the species and cell deviations of
the verified intercept.

| Scenario | sigma_vs: mean (mean 90% interval), coverage | Lower bound > 0.1 | Base PPC p_B < 0.05: overall / species per fit | With the effect |
|---|---|---|---|---|
| SD 0 | 0.24 (0.02–0.51) | 2% | 2% / 0.3 of 16 | 0% / 0.2 of 16 |
| SD 1 | 1.00 (0.71–1.30), 0.94 | 100% | 94% / 3.1 of 16 | 0% / 0.02 of 16 |
| SD 2 | 1.89 (1.51–2.32), 0.88 | 100% | 100% / 8.5 of 16 | 0% / 0 of 16 |
| Bimodal phenology | 1.21 (0.89–1.55) | 100% | 98% / 3.4 of 16 | 0% / 0 of 16 |

- **Recovery.** With the SD shared by the species, the 192 cells identify
  it: an SD of 2 was estimated at 1.89 (coverage 0.88), against 1.3 with 12
  sites of one species in the grid. With no heterogeneity, the lower bound
  passed 0.1 in only 1 of 50 fits.
- **PPC.** Without the effect, the overall verified PPC failed in 94–100% of
  the datasets with heterogeneity or phenology, as in the Bocaina data, and
  3 to 9 of the 16 species failed on their own. With the effect, the overall
  PPC never failed, and at most 2 species of a dataset failed (SD 0, about
  what 16 tests at 0.05 give).
- **Occupancy.** psi_s was the same with and without the effect: mean bias
  -0.006 to 0.004, RMSE 0.12 in every scenario. The 90% intervals of psi_s
  covered the truth for 86–88% of the species in both models; the effect did
  not change this.
- **Phenology.** As in the grid, the bimodal phenology was read as
  heterogeneity (sigma_vs 1.21, lower bound above 0.1 in every fit), and r11
  fell to 0.24 (0.28 in the base model; 0.5 when the stage is present).

The multispecies results agree with the single-species grid, with one
difference: the SD shared by the species is well identified at the size of
the Bocaina data. Not tested here: false positives, covariates on psi or on
detection, fewer verified occasions, and an effect per site shared by the
species (in place of one per site x species cell); see the package grid
below.

## Package grid (04/12/2026)

`package_ms.R` fits `fp_occu_ms(random_ver = FALSE)` ("base") and
`fp_occu_ms(random_ver = TRUE)` to data from `simulate_fp_ms()`: 16 species
x 12 sites, 6 automated occasions, verified occasions at every site, false
positives (community p10 = 0.05), occupancy `~ x` (slope -0.5) and true
detection `~ bio` (slope 0.5), r11 = 0.5, no recorder effect. Scenarios:
`unit0` and `unit1` (SD of the effect per site x species 0 or 1, 6 verified
occasions), `unit1_nver2` (SD 1, 2 verified occasions), and `site1` (one
effect per site shared by the species, SD 1, fitted with the per-unit
effect). 20 datasets per scenario, 4 chains of 1000 + 1000. 160 fits in 56
min on 10 workers (median 2.7 to 4.8 min per fit); results in
`package_ms.rds` (`summarise_package_ms.R`).

| Scenario | Model | Converged | SD of the effect: mean (mean 90% interval), coverage | Verified PPC p < 0.05 | Bias of p10 | Bias of occupancy intercepts (logit), coverage |
|---|---|---|---|---|---|---|
| SD 0 | base | 100% | | 0% | 0.001 | 0.04, 0.88 |
| SD 0 | effect | 100% | 0.25 (0.03–0.51) | 0% | 0.000 | 0.05, 0.87 |
| SD 1 | base | 100% | | 90% | 0.016 | -0.15, 0.88 |
| SD 1 | effect | 100% | 1.00 (0.71–1.30), 0.90 | 0% | 0.003 | -0.05, 0.91 |
| SD 1, 2 verified | base | 100% | | 5% | 0.013 | -0.05, 0.88 |
| SD 1, 2 verified | effect | 95% | 0.87 (0.23–1.54), 0.90 | 0% | 0.006 | 0.02, 0.87 |
| Shared by site | base | 100% | | 70% | 0.019 | -0.06, 0.87 |
| Shared by site | effect | 100% | 0.94 (0.64–1.25) | 0% | 0.005 | 0.04, 0.85 |

Converged: R-hat at most 1.02 and no divergence. The one fit that failed
had R-hat 1.023 and no divergence. The automated PPC failed in 0–5% of
the fits in every row. Biases of the occupancy and detection slopes were at
most 0.055 in absolute value in every row.

- **False positives and covariates.** With SD 1, the effect was recovered as
  well as without false positives (1.00, coverage 0.90). Ignoring it made the
  verified check fail in 90% of the datasets and inflated p10 by 0.016
  (truth 0.05): the base model reads the cells where the verified method
  missed the species as false positives.
- **Two verified occasions.** The SD was poorly identified (interval 0.23 to
  1.54), and the base check failed in only 5% of the datasets: with two
  occasions per site, all-or-none patterns are common even without
  heterogeneity. The effect did no harm.
- **Effect shared by site.** The per-unit effect absorbed it (0.94) and the
  check passed. A separate per-site term is not needed for this.
- **No heterogeneity.** The SD stayed near 0 (0.25, interval from 0.03) and
  nothing else changed; the fit was about 25% slower.

## Run

```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  Rscript dev/verified-site-re/pilot.R
sh dev/verified-site-re/run-grid.sh     # about 10 min; resumes where it stopped
Rscript dev/verified-site-re/grid_summary.R
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  REPS=50 Rscript dev/verified-site-re/pilot_ms.R   # about 15 min
sh dev/verified-site-re/run-package-ms.sh            # at 01:00; START=now to start now (about 1 h)
Rscript dev/verified-site-re/summarise_package_ms.R
```

`grid.R` uses `mclapply()` with prescheduled workers. With one forked process
per replicate (`mc.preschedule = FALSE`), the run was killed (SIGKILL) about
2 minutes after each start, three times, with nothing in the R log or the
system log; with 10 fixed workers it ran to the end. The cause was not
found.
