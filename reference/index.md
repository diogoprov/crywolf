# Package index

## Data

Assemble automated and verified detections and site covariates.

- [`fp_data()`](https://provetelab.org/crywolf/reference/fp_data.md) :
  Assemble data for a false-positive occupancy model
- [`fp_data_wide()`](https://provetelab.org/crywolf/reference/fp_data_wide.md)
  : Assemble data from detection matrices
- [`fp_to_unmarked()`](https://provetelab.org/crywolf/reference/fp_to_unmarked.md)
  : Convert data for unmarked::occuFP()

## Reading classifier output

Read BirdNET selection tables and reviewed clips, and build occasions.

- [`fp_read_birdnet()`](https://provetelab.org/crywolf/reference/fp_read_birdnet.md)
  : Read BirdNET selection tables
- [`fp_read_validation()`](https://provetelab.org/crywolf/reference/fp_read_validation.md)
  : Read the verdicts of a clip review
- [`fp_read_sheepdog()`](https://provetelab.org/crywolf/reference/fp_read_sheepdog.md)
  : Read an export of the sheepdog package
- [`fp_aggregate()`](https://provetelab.org/crywolf/reference/fp_aggregate.md)
  : Detections and confirmations per occasion
- [`fp_threshold_sweep()`](https://provetelab.org/crywolf/reference/fp_threshold_sweep.md)
  [`plot(`*`<fp_threshold_sweep>`*`)`](https://provetelab.org/crywolf/reference/fp_threshold_sweep.md)
  : Fit the model at several classifier thresholds

## Fitting

Fit the model and inspect, summarize, predict, and compare fits.

- [`fp_occu()`](https://provetelab.org/crywolf/reference/fp_occu.md) :
  Fit a Bayesian false-positive occupancy model
- [`fp_occu_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md)
  [`print(`*`<fp_occu_dyn>`*`)`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md)
  [`summary(`*`<fp_occu_dyn>`*`)`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md)
  [`as_draws_df(`*`<fp_occu_dyn>`*`)`](https://provetelab.org/crywolf/reference/fp_occu_dyn.md)
  : Dynamic (multi-season) false-positive occupancy model
- [`fp_occu_ms()`](https://provetelab.org/crywolf/reference/fp_occu_ms.md)
  [`print(`*`<fp_occu_ms>`*`)`](https://provetelab.org/crywolf/reference/fp_occu_ms.md)
  [`summary(`*`<fp_occu_ms>`*`)`](https://provetelab.org/crywolf/reference/fp_occu_ms.md)
  [`as_draws_df(`*`<fp_occu_ms>`*`)`](https://provetelab.org/crywolf/reference/fp_occu_ms.md)
  : Multispecies false-positive occupancy model
- [`fp_occu_ms_dyn()`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md)
  [`print(`*`<fp_occu_ms_dyn>`*`)`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md)
  [`summary(`*`<fp_occu_ms_dyn>`*`)`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md)
  [`as_draws_df(`*`<fp_occu_ms_dyn>`*`)`](https://provetelab.org/crywolf/reference/fp_occu_ms_dyn.md)
  : Fit a dynamic multispecies false-positive occupancy model
- [`fp_richness()`](https://provetelab.org/crywolf/reference/fp_richness.md)
  : Species richness of each site from a multispecies model
- [`fp_state_draws()`](https://provetelab.org/crywolf/reference/fp_state_draws.md)
  : Posterior draws of the occupancy states of a multispecies model
- [`predict(`*`<fp_occu_ms>`*`)`](https://provetelab.org/crywolf/reference/predict.fp_occu_ms.md)
  : Predicted probabilities of a fitted multispecies model
- [`simulate_fp_ms()`](https://provetelab.org/crywolf/reference/simulate_fp_ms.md)
  : Simulate data for a multispecies false-positive occupancy model
- [`simulate_fp_ms_dyn()`](https://provetelab.org/crywolf/reference/simulate_fp_ms_dyn.md)
  : Simulate data for a dynamic multispecies false-positive occupancy
  model
- [`fp_occu_rn()`](https://provetelab.org/crywolf/reference/fp_occu_rn.md)
  : Fit a Royle-Nichols occupancy model with false positives
- [`loo(`*`<fp_occu_rn>`*`)`](https://provetelab.org/crywolf/reference/fp_occu_rn-methods.md)
  [`simulate(`*`<fp_occu_rn>`*`)`](https://provetelab.org/crywolf/reference/fp_occu_rn-methods.md)
  [`print(`*`<fp_occu_rn>`*`)`](https://provetelab.org/crywolf/reference/fp_occu_rn-methods.md)
  [`summary(`*`<fp_occu_rn>`*`)`](https://provetelab.org/crywolf/reference/fp_occu_rn-methods.md)
  [`as_draws_df(`*`<fp_occu_rn>`*`)`](https://provetelab.org/crywolf/reference/fp_occu_rn-methods.md)
  : Methods for Royle-Nichols fits
- [`fp_occu_mc()`](https://provetelab.org/crywolf/reference/fp_occu_mc.md)
  [`summary(`*`<fp_occu_mc>`*`)`](https://provetelab.org/crywolf/reference/fp_occu_mc.md)
  [`print(`*`<summary.fp_occu_mc>`*`)`](https://provetelab.org/crywolf/reference/fp_occu_mc.md)
  [`print(`*`<fp_occu_mc>`*`)`](https://provetelab.org/crywolf/reference/fp_occu_mc.md)
  [`as_draws_df(`*`<fp_occu_mc>`*`)`](https://provetelab.org/crywolf/reference/fp_occu_mc.md)
  : Fit the model to draws of the detection histories
- [`fp_draws_data()`](https://provetelab.org/crywolf/reference/fp_draws_data.md)
  : Detection histories over the draws of a classifier calibration
- [`fp_priors()`](https://provetelab.org/crywolf/reference/fp_priors.md)
  : Prior settings for fp_occu()
- [`print(`*`<fp_occu>`*`)`](https://provetelab.org/crywolf/reference/fp_occu-methods.md)
  [`summary(`*`<fp_occu>`*`)`](https://provetelab.org/crywolf/reference/fp_occu-methods.md)
  [`print(`*`<summary.fp_occu>`*`)`](https://provetelab.org/crywolf/reference/fp_occu-methods.md)
  [`coef(`*`<fp_occu>`*`)`](https://provetelab.org/crywolf/reference/fp_occu-methods.md)
  [`predict(`*`<fp_occu>`*`)`](https://provetelab.org/crywolf/reference/fp_occu-methods.md)
  [`loo(`*`<fp_occu>`*`)`](https://provetelab.org/crywolf/reference/fp_occu-methods.md)
  [`as_draws_df(`*`<fp_occu>`*`)`](https://provetelab.org/crywolf/reference/fp_occu-methods.md)
  : Methods for fp_occu fits
- [`crywolf-output`](https://provetelab.org/crywolf/reference/crywolf-output.md)
  [`output-names`](https://provetelab.org/crywolf/reference/crywolf-output.md)
  : Output names and interpretation
- [`crywolf-api`](https://provetelab.org/crywolf/reference/crywolf-api.md)
  : Stability of the crywolf interface
- [`fp_loo_weights()`](https://provetelab.org/crywolf/reference/fp_loo_weights.md)
  : Model weights by stacking
- [`fp_gap_prior()`](https://provetelab.org/crywolf/reference/fp_gap_prior.md)
  : A prior for the gap from validated detections
- [`fp_prior_predictive()`](https://provetelab.org/crywolf/reference/fp_prior_predictive.md)
  [`plot(`*`<fp_prior_predictive>`*`)`](https://provetelab.org/crywolf/reference/fp_prior_predictive.md)
  : Prior predictive check
- [`fp_ppc()`](https://provetelab.org/crywolf/reference/fp_ppc.md) :
  Posterior predictive check for a false-positive occupancy model
- [`fp_compile()`](https://provetelab.org/crywolf/reference/fp_compile.md)
  : Compile (or load) the Stan model
- [`fp_stan_file()`](https://provetelab.org/crywolf/reference/fp_stan_file.md)
  : Path to the Stan program

## Plots and site-level estimates

Coefficients, diagnostics, marginal effects, and occupancy of each site.

- [`plot(`*`<fp_occu>`*`)`](https://provetelab.org/crywolf/reference/plot.fp_occu.md)
  : Plot a fitted model
- [`fp_effects()`](https://provetelab.org/crywolf/reference/fp_effects.md)
  [`plot(`*`<fp_effects>`*`)`](https://provetelab.org/crywolf/reference/fp_effects.md)
  : Marginal effect of a covariate
- [`fp_sites()`](https://provetelab.org/crywolf/reference/fp_sites.md)
  [`plot(`*`<fp_sites>`*`)`](https://provetelab.org/crywolf/reference/fp_sites.md)
  : Site-level estimates
- [`fp_review_priority()`](https://provetelab.org/crywolf/reference/fp_review_priority.md)
  : Review priority of each site, for a directed review round of
  sheepdog
- [`plot(`*`<fp_ppc>`*`)`](https://provetelab.org/crywolf/reference/plot.fp_ppc.md)
  : Plot a posterior predictive check

## Simulation and calibration

Simulate false-positive regimes and check interval calibration for a
design.

- [`simulate_fp()`](https://provetelab.org/crywolf/reference/simulate_fp.md)
  : Simulate data for a false-positive occupancy model
- [`simulate_fp_dyn()`](https://provetelab.org/crywolf/reference/simulate_fp_dyn.md)
  : Simulate data for a dynamic false-positive occupancy model
- [`simulate_fp_rn()`](https://provetelab.org/crywolf/reference/simulate_fp_rn.md)
  : Simulate data for a Royle-Nichols model with false positives
- [`fp_calibrate()`](https://provetelab.org/crywolf/reference/fp_calibrate.md)
  : Simulation-based calibration check for a study design
- [`fp_verification_curve()`](https://provetelab.org/crywolf/reference/fp_verification_curve.md)
  : Coverage as a function of verification effort
- [`fp_calibrate_fit()`](https://provetelab.org/crywolf/reference/fp_calibrate_fit.md)
  : Calibration of a fitted model on data like the real ones
- [`fp_sbc()`](https://provetelab.org/crywolf/reference/fp_sbc.md)
  [`plot(`*`<fp_sbc>`*`)`](https://provetelab.org/crywolf/reference/fp_sbc.md)
  : Simulation-based calibration
- [`simulate(`*`<fp_occu>`*`)`](https://provetelab.org/crywolf/reference/simulate.fp_occu.md)
  : Simulate data from a fitted model
- [`simulate(`*`<fp_occu_dyn>`*`)`](https://provetelab.org/crywolf/reference/simulate.fp_occu_dyn.md)
  : Simulate data from a fitted dynamic model
- [`simulate(`*`<fp_occu_ms>`*`)`](https://provetelab.org/crywolf/reference/simulate.fp_occu_ms.md)
  : Simulate data from a fitted multispecies model
- [`simulate(`*`<fp_occu_ms_dyn>`*`)`](https://provetelab.org/crywolf/reference/simulate.fp_occu_ms_dyn.md)
  : Simulate data from a fitted dynamic multispecies model
- [`plot(`*`<fp_calibration>`*`)`](https://provetelab.org/crywolf/reference/plot.fp_calibration.md)
  : Plot the results of a calibration check

## Example data

Passive acoustic monitoring of the Common Pauraque in the Pantanal, and
surveys of the American pika.

- [`curiango`](https://provetelab.org/crywolf/reference/curiango.md) :
  Passive acoustic monitoring of the Common Pauraque in the Pantanal
- [`pika`](https://provetelab.org/crywolf/reference/pika.md) : Surveys
  of the American pika in five park units of the western United States

## Package

- [`crywolf`](https://provetelab.org/crywolf/reference/crywolf-package.md)
  [`crywolf-package`](https://provetelab.org/crywolf/reference/crywolf-package.md)
  : crywolf: Bayesian false-positive occupancy models with calibration
  checks
- [`reexports`](https://provetelab.org/crywolf/reference/reexports.md)
  [`loo`](https://provetelab.org/crywolf/reference/reexports.md)
  [`as_draws_df`](https://provetelab.org/crywolf/reference/reexports.md)
  : Objects exported from other packages
