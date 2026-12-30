# Architecture of crywolf

This page describes how crywolf is organized, for people who want to change
it. The statistical model is described in `vignette("crywolf")` and the Stan
program, block by block, in `vignette("stan_model")`.

## Overview

crywolf is an R package around five Stan programs. R prepares the data,
starts the sampler and works on the posterior draws. The sampler runs outside
R, as an executable that CmdStan compiles from each program.

```
classifier tables, 'sheepdog' exports, data frames
        |
        |  readers and fp_data(): check, code, aggregate
        v
   fp_data object   <-----------------  simulate_fp*(), simulate(fit)
        |                                          ^
        |  fp_occu*(): design matrices, priors     |
        v                                          |
   list of data for Stan                           |
        |                                          |
        |  'cmdstanr' runs the executable          |
        v                                          |
   fit object (draws, design, diagnostics)         |
        |                                          |
        +--> summaries, plots, predictions, loo    |
        +--> predictive checks (fp_ppc)            |
        +--> calibration (fp_calibrate*, fp_sbc) --+
```

## Components

| Component | Files | What it does |
|---|---|---|
| Readers | `R/import.R`, `R/fp_read_sheepdog.R`, `R/fp_draws_data.R` | Read BirdNET tables, reviewed clips and 'sheepdog' exports, and build the occasions |
| Data | `R/fp_data.R` | Checks the detections and covariates and returns an `fp_data` object, the input of every model |
| Models | `R/fp_occu.R`, `R/fp_occu_dyn.R`, `R/fp_occu_ms.R`, `R/fp_occu_ms_dyn.R`, `R/fp_occu_rn.R`, `R/fp_occu_mc.R` | Turn formulas and priors into the data of a Stan program, run it, and rename its parameters |
| Stan programs | `src/stan/` | One program per model |
| Compilation | `src/install.libs.R`, `R/model.R` | Compile the programs and find the executables |
| Results | `R/methods.R`, `R/plots.R`, `R/*-outputs.R` | Methods of the fit classes, effects, site estimates and richness |
| Checks | `R/fp_ppc.R`, `R/fp_prior_predictive.R`, `R/fp_sbc.R`, `R/fp_calibrate.R`, `R/fp_calibrate_fit.R` | Predictive checks, simulation-based calibration and coverage of a design |
| Simulators | `R/simulate_fp*.R` | Simulate data from known values |
| Links to other packages | `R/fp_to_unmarked.R`, `R/fp_review_priority.R` | Pass data to 'unmarked' and plan review rounds in 'sheepdog' |

## The models and their Stan programs

| Function | Program | Occupancy process |
|---|---|---|
| `fp_occu()` | `fp_occu.stan` | One species, one season |
| `fp_occu_dyn()` | `fp_occu_dyn.stan` | Colonization and extinction between seasons |
| `fp_occu_ms()` | `fp_occu_ms.stan` | Several species around a community mean |
| `fp_occu_ms_dyn()` | `fp_occu_ms_dyn.stan` | Several species and seasons |
| `fp_occu_rn()` | `fp_occu_rn.stan` | Latent abundance (Royle-Nichols) |

`fp_occu_mc()` has no program of its own: it fits `fp_occu()`, or
`fp_occu_ms()` with several species, to several versions of the data and
combines the draws.

The first four programs include `fp_emissions.stanfunctions`, which computes
the log-likelihood of the observations of a unit (a site, or a site in a
season or of a species) when occupied and when not. A change to the
observation model is made there once. `fp_occu_rn.stan` has its own
likelihood, because detection depends on abundance.

The latent states are summed out in Stan. R computes the same likelihood when
it needs the states back, for `fp_sites()`, `fp_ppc()` and simulation, and
tests compare the two versions. A change to the likelihood therefore has to be
made in both languages.

## Compilation

1. When the package is installed from source and CmdStan is available,
   `src/install.libs.R` compiles the programs into the installation folder,
   through 'instantiate'.
2. Otherwise, as in binary packages, the program is compiled when a function
   first needs it, into `tools::R_user_dir("crywolf", "cache")`. A program
   that changed is compiled again.

Without CmdStan the package still installs, reads and simulates data. The
functions that fit models stop with a message on how to install it.

## Data exchanged with 'sheepdog'

'sheepdog' handles the sampling and review of audio clips, and crywolf the
occupancy models. Neither requires the other. They meet in a folder written
by `sheepdog::export_occupancy_data()`: a `schema.json` with the name and
version of the format, CSV tables and, with a calibration, Parquet files of
posterior draws. `fp_read_sheepdog()` accepts version 1.x of the
`sheepdog-occupancy` format and stops on any other.

## Tests

`tests/README.md` explains how the tests are organized. Tests that fit models
need CmdStan and are skipped without it; long statistical tests run weekly.
Simulations that take hours are in `dev/`, and the vignettes show their saved
results. Most of these files carry the MD5 of `fp_occu.stan` and its shared
functions, and the vignette shows a note when it no longer matches.
