# Simulations of the dynamic multispecies model (`fp_occu_ms_dyn()`)

PR 5 of `dev/proposal-ms-dyn.md`: recovery (5 and 20 species, a rare
species, one observation option per cell) and simulation-based calibration,
all from `simulate_fp_ms_dyn()`. The design is in the header of
`run_sims.R`. Nothing here is exported or tested by the package; `dev/` is in
`.Rbuildignore`.

| File | What it does |
|---|---|
| `run_sims.R` | The simulations; one `.rds` per task in `jobs/`, skipped on a rerun. |
| `summarise.R` | Reads `jobs/` and writes `results.rds` and `results.md`. |
| `results.md` | All the tables: fits, recovery by cell, the rare species, SBC. |

## Results (run of 05/12/2026)

All 550 tasks ran on AWS spot (c7a.48xlarge, code at 585537c); the first
instance was reclaimed after 1 h 38 min and the second resumed from the
saved jobs. No fit failed. Fits count as converged with R-hat < 1.01 for
every parameter with a true value and no divergent transitions.

| Species | Scenario | Fits | Converged | With divergences | Max R-hat | Min bulk ESS | Median hours |
|---|---|---|---|---|---|---|---|
| 5 | base | 50 | 0.86 | 0.14 | 1.01 | 748 | 0.36 |
| 5 | rare | 50 | 0.92 | 0.08 | 1.01 | 830 | 0.41 |
| 10 | fs | 30 | 0.87 | 0 | 1.01 | 426 | 0.57 |
| 10 | mixed | 30 | 0.67 | 0 | 1.02 | 343 | 0.72 |
| 10 | ver | 30 | 0.70 | 0 | 1.02 | 412 | 0.76 |
| 10 | slopes | 30 | 0.90 | 0 | 1.02 | 585 | 1.02 |
| 10 | confirm | 30 | 0.83 | 0 | 1.01 | 596 | 1.04 |
| 20 | base | 50 | 0.16 | 0.84 | 1.32 | 10 | 0.54 |
| 20 | rare | 50 | 0.02 | 0.98 | 1.34 | 10 | 0.58 |

- **Recovery.** In every cell up to 10 species, and in the 20-species
  cells despite their sampling problems, the community and species
  parameters show small bias and 95% coverage between 0.83 and 1 (apart
  from the among-species SDs of the rare cells, below).
  This holds for the parameters of each observation option (`sd_fp_group`,
  `sd_fp_site`, `sd_verified_site`, the slopes of `det` and `fp`) and for
  the confirmation design.
- **The rare species.** Its own parameters are recovered with coverage of
  0.80 to 0.98; its colonization intercept is pulled up toward the
  community (bias 0.15 with 5 species, 0.46 with 20). The rare species is
  drawn outside the community distribution of the simulation, so the
  among-species SD of colonization is above its generating value (coverage
  0.10 with 5 species, 0.56 with 20). That gap concerns the truth used
  here, not the fit.
- **SBC.** 200 fits, none failed, 5 with divergences, 7 with R-hat >= 1.01;
  the ranks of the 15 parameters are compatible with uniformity
  (chi-squared p from 0.11 to 0.91).
- **The 20-species cells.** `centered = "auto"` chose the centred
  parametrization, of both the observation and the occupancy effects
  (20 species and 400 site-seasons pass the rule of `fp_occu_ms()`,
  >= 20 species and >= 100 sites). Most of these fits have divergent
  transitions (median 30 per fit, up to 772), and the among-species SDs of
  the slopes have low ESS (`sd_psi1_x`, `sd_ext_x`, `sd_col_rain`). My
  reading, not yet tested: the rule counts site-seasons, but `psi1` is
  informed only by the 80 sites of the first season, and `col` and `ext`
  only by the transitions, so the occupancy effects carry less information
  than 400 site-seasons suggest. The rule of `centered = "auto"` for
  `fp_occu_ms_dyn()` needs revision before the model leaves the
  experimental stage.

## Parametrizations with 20 species (run of 06/12/2026)

Cells 10-13 of `run_sims.R` refit the first 20 datasets of cells 2 and 4
with `centered = TRUE, centered_occ = FALSE` (`obs_centred`) and with both
`FALSE` (`noncentred`); `auto` is the first run on the same datasets. AWS
spot (c7a.24xlarge, code at 5b84395); two instances were reclaimed and the
third finished the 80 fits.

| Scenario | Parametrization | Fits | Converged | With divergences | Median divergences | Max R-hat | Median min ESS | Median hours | Coverage |
|---|---|---|---|---|---|---|---|---|---|
| base | auto | 20 | 0.20 | 0.80 | 31 | 1.32 | 303 | 0.57 | 0.95 |
| base | noncentred | 20 | 0.45 | 0 | 0 | 1.02 | 427 | 0.63 | 0.95 |
| base | obs_centred | 20 | 0.95 | 0 | 0 | 1.01 | 707 | 0.54 | 0.95 |
| rare | auto | 20 | 0.05 | 0.95 | 17 | 1.34 | 288 | 0.53 | 0.90 |
| rare | noncentred | 20 | 0.35 | 0 | 0 | 1.03 | 401 | 0.65 | 0.90 |
| rare | obs_centred | 20 | 0.75 | 0 | 0 | 1.01 | 538 | 0.56 | 0.91 |

Coverage is that of the community parameters. Centring the occupancy
effects causes the divergences: with them non-centred, no fit diverges.
Centring the observation effects (400 site-seasons) doubles the share of
converged fits over the fully non-centred model. Coverage barely changes
between the three. This supports the reading above: the occupancy effects
should be centred by the number of sites of the first season, not by
site-seasons.

## Timing pilot (05/12/2026)

On the Mac (Apple M5 Pro), `REPS=1 ITER=100 WORKERS=10`, one core per fit
(4 chains of 100 + 100 in sequence), crywolf installed from the branch
`ms-dyn-pr5` into a scratch library. The 10 tasks took 12 minutes; every fit
ran without error.

| Cell | Species | Scenario | Seconds | Centred | Max R-hat | Divergences |
|---|---|---|---|---|---|---|
| 1 | 5 | base | 150 | no | 1.04 | 0 |
| 2 | 20 | base | 219 | yes | 1.22 | 3 |
| 3 | 5 | rare | 229 | no | 1.03 | 0 |
| 4 | 20 | rare | 282 | yes | 1.09 | 1 |
| 5 | 10 | fs | 445 | no | 1.10 | 0 |
| 6 | 10 | mixed | 599 | no | 1.03 | 0 |
| 7 | 10 | ver | 488 | no | 1.03 | 0 |
| 8 | 10 | slopes | 713 | no | 1.03 | 0 |
| 9 | 10 | confirm | 685 | no | 1.05 | 0 |
| SBC | 8 | priors | 150 | no | 1.03 | 0 |

R-hat and divergences of 100-iteration chains say nothing about the full
fits. The 10-species cells, fitted non-centred by `centered = "auto"` (fewer
than 20 species), took two to three times as long as the 20-species cells,
fitted centred.

Projection (my inference): the full fits run 10 times as many iterations,
so about 10 times the pilot. With the replicates of the header, the whole
design comes to about 450 core-hours on the Mac, and 500 to 600 vCPU-hours on
c7a. On one c7a.48xlarge (190 workers), that is about 3 to 4 hours of wall
time. The longest single fit (cell 8, about 2 hours) sets the tail.

## AWS (spot)

With the recipe of `dev/dyn-sim/aws/` (commit first):

```bash
export AWS_PROFILE=pcps
B=pcps-sim-560246495553
dev/dyn-sim/aws/pack_code.sh $B crywolf-ms-dyn
ID=$(JOBS=dev/ms-dyn-sim/jobs AZ=us-east-1d dev/dyn-sim/aws/launch_spot.sh $B crywolf-ms-dyn dev/ms-dyn-sim/run_sims.R c7a.48xlarge 190 pcps-sim-ec2 6)
JOBS=dev/ms-dyn-sim/jobs dev/dyn-sim/aws/supervise.sh $B crywolf-ms-dyn dev/ms-dyn-sim/run_sims.R 190 pcps-sim-ec2 6 $ID c7a.48xlarge c7i.48xlarge m7a.48xlarge
aws s3 sync s3://$B/fpcalib/runs/crywolf-ms-dyn/jobs dev/ms-dyn-sim/jobs
```
