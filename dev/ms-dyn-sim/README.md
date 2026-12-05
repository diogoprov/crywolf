# Simulations of the dynamic multispecies model (`fp_occu_ms_dyn()`)

PR 5 of `dev/proposal-ms-dyn.md`: recovery (5 and 20 species, a rare
species, one observation option per cell) and simulation-based calibration,
all from `simulate_fp_ms_dyn()`. The design is in the header of
`run_sims.R`. Nothing here is exported or tested by the package; `dev/` is in
`.Rbuildignore`.

| File | What it does |
|---|---|
| `run_sims.R` | The simulations; one `.rds` per task in `jobs/`, skipped on a rerun. |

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
