# crywolf: Bayesian false-positive occupancy models with calibration checks

Automated detectors, such as acoustic classifiers, return false
positives, and occupancy models that ignore them overestimate occupancy
and distort covariate effects. crywolf fits the multiple-methods
(site-confirmation) false-positive occupancy model of Miller et al.
(2011), in which a subset of detections is verified and therefore
certain, and asks whether the correction is calibrated for a given study
design.

The package has three parts:

- **Data and model.**
  [`fp_data()`](https://provetelab.org/crywolf/reference/fp_data.md) (or
  [`fp_data_wide()`](https://provetelab.org/crywolf/reference/fp_data_wide.md))
  assembles the detections, and
  [`fp_occu()`](https://provetelab.org/crywolf/reference/fp_occu.md)
  fits the model in Stan through 'cmdstanr'. The false-positive rate can
  be constant (`fp = ~ 1`) or depend on site covariates (`fp = ~ w`,
  site- or occasion-level), with an optional site random effect
  (`random_fp = TRUE`); the verified method can have covariates (`ver`),
  runs of detections can be modelled (`markov`), and the true-detection
  process accepts observation covariates, a recorder random effect, and
  a site random effect (`random_det = TRUE`). The
  observation-confirmation design of Chambert et al. (2015), in which an
  expert checks the detections of some automated occasions, is supported
  through the `confirmed` argument of
  [`fp_data()`](https://provetelab.org/crywolf/reference/fp_data.md).
  [`fp_read_birdnet()`](https://provetelab.org/crywolf/reference/fp_read_birdnet.md),
  [`fp_read_validation()`](https://provetelab.org/crywolf/reference/fp_read_validation.md),
  and
  [`fp_aggregate()`](https://provetelab.org/crywolf/reference/fp_aggregate.md)
  build the data from classifier output, and
  [curiango](https://provetelab.org/crywolf/reference/curiango.md) and
  [pika](https://provetelab.org/crywolf/reference/pika.md) hold real
  datasets.

- **Checking and plotting.**
  [`fp_prior_predictive()`](https://provetelab.org/crywolf/reference/fp_prior_predictive.md)
  checks the priors against the data,
  [`fp_ppc()`](https://provetelab.org/crywolf/reference/fp_ppc.md) runs
  a posterior predictive check, and
  [`plot.fp_occu()`](https://provetelab.org/crywolf/reference/plot.fp_occu.md),
  [`fp_effects()`](https://provetelab.org/crywolf/reference/fp_effects.md),
  and
  [`fp_sites()`](https://provetelab.org/crywolf/reference/fp_sites.md)
  show the coefficients, the effect of a covariate, and the probability
  that each site is occupied.

- **Simulation.**
  [`simulate_fp()`](https://provetelab.org/crywolf/reference/simulate_fp.md)
  generates data under homogeneous, unstructured, and structured
  ("confusion") false-positive regimes.

- **Calibration.**
  [`fp_calibrate()`](https://provetelab.org/crywolf/reference/fp_calibrate.md)
  and
  [`fp_verification_curve()`](https://provetelab.org/crywolf/reference/fp_verification_curve.md)
  fit the model to many simulated datasets and report the coverage of
  the 95% credible intervals and the bias of the quantities of interest,
  so that users can see whether the correction holds for their design
  and how much verification it needs.

See
[crywolf-output](https://provetelab.org/crywolf/reference/crywolf-output.md)
for the names and interpretation of model parameters and result fields.

## Installation

crywolf is distributed through R-universe, with binaries for Windows,
macOS, and Linux. 'cmdstanr' comes from the Stan R-universe, and CmdStan
itself is installed once:

    install.packages("crywolf", repos = c("https://diogoprov.r-universe.dev",
                                          "https://stan-dev.r-universe.dev",
                                          getOption("repos")))
    cmdstanr::install_cmdstan()

crywolf needs CmdStan 2.40 or later;
[`cmdstanr::cmdstan_version()`](https://mc-stan.org/cmdstanr/reference/set_cmdstan_path.html)
shows the version in use, and
[`cmdstanr::install_cmdstan()`](https://mc-stan.org/cmdstanr/reference/install_cmdstan.html)
updates it. The model is compiled the first time
[`fp_occu()`](https://provetelab.org/crywolf/reference/fp_occu.md) needs
it, or ahead of time with
[`fp_compile()`](https://provetelab.org/crywolf/reference/fp_compile.md),
and the executable is kept in the user cache directory for later
sessions.

## Getting started

[`vignette("crywolf")`](https://provetelab.org/crywolf/articles/crywolf.md)
introduces the model and the workflow. Further articles cover
simulation, calibration and how much to verify
([`vignette("calibration")`](https://provetelab.org/crywolf/articles/calibration.md)),
site and occasion effects
([`vignette("site_effects")`](https://provetelab.org/crywolf/articles/site_effects.md)),
the dynamic, multispecies and Royle-Nichols models
([`vignette("dynamic")`](https://provetelab.org/crywolf/articles/dynamic.md),
[`vignette("multispecies")`](https://provetelab.org/crywolf/articles/multispecies.md),
[`vignette("royle-nichols")`](https://provetelab.org/crywolf/articles/royle-nichols.md)),
a case study with real data
([`vignette("curiango")`](https://provetelab.org/crywolf/articles/curiango.md)),
the translation from 'unmarked'
([`vignette("unmarked")`](https://provetelab.org/crywolf/articles/unmarked.md)),
and the Stan program
([`vignette("stan_model")`](https://provetelab.org/crywolf/articles/stan_model.md)).
They are also on the package website, <https://provetelab.org/crywolf/>.

## Model

For site \\i\\, automated occasion \\k\\, and verified occasion \\m\\:
\$\$z_i \sim \mathrm{Bernoulli}(\psi_i), \quad \mathrm{logit}(\psi_i) =
X_i\beta\$\$ \$\$y^{aut}\_{ik} \sim \mathrm{Bernoulli}(z_i p\_{11,ik} +
(1 - z_i) p\_{10,i})\$\$ \$\$\mathrm{logit}(p\_{11,ik}) =
Z\_{ik}\alpha + u\_{j\[ik\]}, \quad \mathrm{logit}(p\_{10,i}) =
\alpha_1 - \Delta + W_i\gamma\$\$ \$\$y^{ver}\_{im} \sim
\mathrm{Bernoulli}(z_i r\_{11})\$\$ The latent state \\z\\ is
marginalized. The positive gap \\\Delta\\ keeps the true-detection
probability above the false-positive probability at the reference values
of the covariates, which prevents label switching. Priors are Normal on
the logit scale for intercepts and slopes, Normal truncated at zero for
\\\Delta\\, and half-Normal for the standard deviations of the random
effects;
[`fp_priors()`](https://provetelab.org/crywolf/reference/fp_priors.md)
lists the defaults and changes them without recompiling.
[`vignette("stan_model")`](https://provetelab.org/crywolf/articles/stan_model.md)
walks through the Stan program.

## Computation

By default (`threads_per_chain = "auto"`, since crywolf 2.0.0) each
chain uses its share of the physical cores; set `threads_per_chain = 1`
for draws reproduced exactly by `seed` (see
[`fp_occu()`](https://provetelab.org/crywolf/reference/fp_occu.md)). The
likelihood is summed over sites with Stan's `reduce_sum()`, so
`threads_per_chain` in
[`fp_occu()`](https://provetelab.org/crywolf/reference/fp_occu.md)
splits each chain among several cores, which pays off with many sites or
occasions. Keep `parallel_chains * threads_per_chain` at or below the
number of physical cores.
[`fp_calibrate()`](https://provetelab.org/crywolf/reference/fp_calibrate.md)
fits many models, one chain per worker; compile the model with
[`fp_compile()`](https://provetelab.org/crywolf/reference/fp_compile.md)
before starting workers.

## Relation to other implementations

crywolf does not introduce a new estimation algorithm. The
false-positive occupancy models of Miller et al. (2011) and Chambert et
al. (2015) are already fitted in R by maximum likelihood with `occuFP()`
of the 'unmarked' package, and crywolf fits the same likelihood in a
Bayesian framework with Stan's No-U-Turn sampler. It improves on that
implementation in three ways: random effects of recorder and site, which
`occuFP()` does not fit; diagnostics and posterior predictive checks of
the fit; and simulation-based checks
([`fp_calibrate()`](https://provetelab.org/crywolf/reference/fp_calibrate.md),
[`fp_sbc()`](https://provetelab.org/crywolf/reference/fp_sbc.md)) of
whether the intervals keep their nominal coverage under a given design.
[`vignette("unmarked")`](https://provetelab.org/crywolf/articles/unmarked.md)
fits one dataset with both packages and compares the estimates.

## Conventions

Character options that take one of a set of values, such as `type`,
`process` or `method`, are matched with
[`match.arg()`](https://rdrr.io/r/base/match.arg.html): they are
case-sensitive (`type = "Trace"` is an error) and accept an unambiguous
abbreviation (`type = "tr"`). Unless its documentation says otherwise
(as for `confirmed` in
[`fp_data()`](https://provetelab.org/crywolf/reference/fp_data.md),
which names two columns), every argument that is a number, a logical
flag (`TRUE` or `FALSE`, not `NA`), or the name of a column takes a
single value, and the fitting, simulation and prior functions stop with
a message when it does not.

## Citation

`citation("crywolf")` gives the reference to the package. Every release
is archived on Zenodo;
[doi:10.5281/zenodo.23385045](https://doi.org/10.5281/zenodo.23385045)
always resolves to the latest version.

## References

Miller, D. A., Nichols, J. D., McClintock, B. T., Grant, E. H. C.,
Bailey, L. L., & Weir, L. A. (2011). Improving occupancy estimation when
two types of observational error occur: non-detection and species
misidentification. *Ecology*, 92, 1422–1428.
[doi:10.1890/10-1396.1](https://doi.org/10.1890/10-1396.1)

Chambert, T., Miller, D. A. W., & Nichols, J. D. (2015). Modeling false
positive detections in species occurrence data under different study
designs. *Ecology*, 96, 332–339.
[doi:10.1890/14-1507.1](https://doi.org/10.1890/14-1507.1)

## See also

Useful links:

- <https://github.com/diogoprov/crywolf>

- <https://provetelab.org/crywolf/>

- Report bugs at <https://github.com/diogoprov/crywolf/issues>

## Author

**Maintainer**: Diogo B. Provete <dbprovete@gmail.com>
([ORCID](https://orcid.org/0000-0002-0097-0651))

Authors:

- Diogo B. Provete <dbprovete@gmail.com>
  ([ORCID](https://orcid.org/0000-0002-0097-0651))

- Liliana Piatti ([ORCID](https://orcid.org/0000-0001-6324-1723))

- Larissa Sayuri Moreira Sugai
  ([ORCID](https://orcid.org/0000-0002-6248-291X))
