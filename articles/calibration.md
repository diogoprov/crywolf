# Simulating data, checking calibration, and how much to verify

*The precomputed results on this page (`calibration-results.rds`) were
made with another version of the Stan program than the one in this
version of crywolf and may be out of date. They are refreshed by
`dev/precompute-all.R` in the source repository.*

*The precomputed results on this page (`calibration-fit-results.rds`)
were made with another version of the Stan program than the one in this
version of crywolf and may be out of date. They are refreshed by
`dev/precompute-all.R` in the source repository.*

*The precomputed results on this page (`sbc-results.rds`) were made with
another version of the Stan program than the one in this version of
crywolf and may be out of date. They are refreshed by
`dev/precompute-all.R` in the source repository.*

A 95% credible interval should contain the true value in about 95% of
datasets. When the model is misspecified, it may not, and nothing in a
single fit will warn you. Simulation-based calibration answers the
question for a given design: simulate many datasets from known
parameters, fit the model to each, and count how often the intervals
cover the truth. This is a coverage-based form of simulation-based
calibration checking, one of the steps of the Bayesian workflow (Gelman
et al., 2026, Ch. 31).

This article first describes the data that
[`simulate_fp()`](https://provetelab.org/crywolf/reference/simulate_fp.md)
generates, then uses them to check calibration and to ask how much to
verify.

## Simulating data

[`simulate_fp()`](https://provetelab.org/crywolf/reference/simulate_fp.md)
generates data from known parameters under the multiple-methods design
of Miller et al. (2011): an automated method that returns true
detections and false positives at every site, and a verified method,
free of false positives, at a random subset of sites. Simulated data
serve three purposes: to learn what a model can and cannot recover, to
check whether a model is calibrated for a planned design (the rest of
this article), and to test code before it meets real data. With the same
seed,
[`simulate_fp()`](https://provetelab.org/crywolf/reference/simulate_fp.md)
returns the same datasets as the simulator of the fpcalib research
compendium (Provete et al., 2026), so the simulation study behind the
package can be reproduced with it.

### What a simulation returns

``` r

sim <- simulate_fp(nsite = 300, nocc = 20, psi = 0.5, b1 = -0.8,
                   p11 = 0.6, p10 = 0.05, frac_verified = 0.3, seed = 1)
sim$data
#> <fp_data>
#>   sites:                  300
#>   automated occasions:    6000 (naive occupancy 0.83)
#>   verified sites:         96 (288 occasions; verified detections at 44 sites)
#>   sites known occupied:   44
#>   recorders:              5
#>   site covariates:        x, w 
#>   observation covariates: bio, aci
names(sim$truth)
#>  [1] "regime"            "psi"               "b0"               
#>  [4] "b1"                "p11"               "p10"              
#>  [7] "r11"               "p10_marginal"      "sigma_p10"        
#> [10] "p10_conc"          "conf_effect"       "conf_cor"         
#> [13] "conf_cor_realized" "a_bio"             "a_aci"            
#> [16] "sd_recorder"       "frac_confirmed"    "n_verified_sites" 
#> [19] "z"                 "p10_site"
```

`sim$data` is an `fp_data` object ready for
[`fp_occu()`](https://provetelab.org/crywolf/reference/fp_occu.md). Its
`sites` table holds the standardized occupancy covariate `x` and the
gradient `w` (all zero unless false positives are structured, see
below), and its `auto` table holds two observation covariates (`bio`,
`aci`) and a recorder identifier. `sim$truth` holds the generating
values, the latent occupancy states `z`, the false-positive rate of each
site (`p10_site`), and its mean over sites (`p10_marginal`), which is
the target of the estimated `p10_bar`.

Because `x` is standardized after it is drawn, `b1` is the true slope
exactly, and `psi` is the occupancy probability at the mean of `x`.

### Three false-positive regimes

#### Homogeneous

By default every site has the same false-positive rate, `p10`. This is
the assumption of the constant-rate model, `fp_occu(fp = ~ 1)`.

``` r

range(sim$truth$p10_site)
#> [1] 0.05 0.05
```

#### Unstructured

The rate can vary among sites at random, independently of everything
else. `sigma_p10` gives logit-normal variation around `p10`, and
`p10_conc` draws each site’s rate from a Beta distribution with mean
`p10`. With a small concentration and a small mean, most sites get a
rate near zero and a few get high ones, so that a few sites produce most
of the false positives.

``` r

sim_ln <- simulate_fp(nsite = 300, nocc = 20, sigma_p10 = 1, seed = 1)
sim_beta <- simulate_fp(nsite = 300, nocc = 20, p10_conc = 2, seed = 1)
```

``` r

p10_df <- rbind(
  data.frame(regime = "logit-normal (sigma_p10 = 1)", p10 = sim_ln$truth$p10_site),
  data.frame(regime = "Beta (p10_conc = 2)", p10 = sim_beta$truth$p10_site)
)
ggplot2::ggplot(p10_df, ggplot2::aes(p10)) +
  ggplot2::geom_histogram(bins = 40, fill = "#2DE2E6", colour = "white") +
  ggplot2::facet_wrap(~ regime, scales = "free_y") +
  ggplot2::labs(x = "False-positive rate of the site", y = "Sites") +
  ggplot2::theme_minimal()
```

![Distribution of the site-level false-positive rate under the two
unstructured regimes, both with a base rate of
0.05.](calibration_files/figure-html/fig-unstructured-1.png)

Distribution of the site-level false-positive rate under the two
unstructured regimes, both with a base rate of 0.05.

Unstructured variation makes a single rate a poor description of the
sites, but it is not related to the occupancy covariate. In the
simulation study it damaged the estimate of the false-positive rate much
more than the occupancy slope, whose intervals still covered the truth
in 81% of the Beta-regime datasets (Provete et al., in preparation). The
site random effect of `fp_occu(random_fp = TRUE)` targets this regime:
it estimates the spread of the rates among sites instead of forcing a
single value.

#### Structured

In the structured regime the false-positive rate tracks a gradient `w`
that is correlated with the occupancy covariate. This is what happens
when a soundalike species becomes more common where the target becomes
rarer, or when background noise that the classifier confuses with the
target changes along the same environmental gradient. The rate of site i
is

\begin{aligned} \text{logit}(p\_{10,i}) &= \text{logit}(p\_{10}) +
\gamma_w w_i,\\ w_i &= \rho x_i + \sqrt{1 - \rho^2}\\ \epsilon_i, \qquad
\epsilon_i \sim \text{Normal}(0, 1), \end{aligned}

where \gamma_w is `conf_effect` and \rho is `conf_cor`, so `w` has unit
variance and correlation \rho with `x`.

``` r

sim_w <- simulate_fp(nsite = 300, nocc = 20, p10 = 0.05,
                     conf_effect = 1.5, conf_cor = 0.7, seed = 1)
sim_w$truth$conf_cor_realized
#> [1] 0.6903446
sim_w$truth$p10_marginal
#> [1] 0.0957284
```

``` r

sites_w <- sim_w$data$sites
sites_w$p10 <- sim_w$truth$p10_site
ggplot2::ggplot(sites_w, ggplot2::aes(x, p10, colour = w)) +
  ggplot2::geom_point(alpha = 0.8) +
  ggplot2::scale_colour_viridis_c() +
  ggplot2::labs(x = "Occupancy covariate (x)", y = "False-positive rate (p10)",
       colour = "w") +
  ggplot2::theme_minimal()
```

![Site-level false-positive rate against the occupancy covariate in the
structured regime (effect 1.5, correlation 0.7), coloured by the
confusing gradient
w.](calibration_files/figure-html/fig-structured-1.png)

Site-level false-positive rate against the occupancy covariate in the
structured regime (effect 1.5, correlation 0.7), coloured by the
confusing gradient w.

Structured confusion is the case that matters most for inference. With a
true slope of −0.8, occupancy falls along `x`, while false positives
rise along it. A model with a constant rate attributes part of the false
detections at high `x` to presence and flattens the slope. In the
simulation study, verifying more sites did not remove this bias, while
letting the false-positive rate depend on `x` reduced it (Provete et
al., in preparation).

The pattern shows in the raw data. At unoccupied sites every automated
detection is false, and their share rises with `x`:

``` r

naive_fp <- function(s, label) {
  a <- s$data$auto
  det <- tapply(a$y, a$site, mean)
  data.frame(regime = label, x = s$data$sites$x, share = as.numeric(det),
             z = s$truth$z)[s$truth$z == 0, ]
}
nd <- rbind(naive_fp(sim, "homogeneous"), naive_fp(sim_w, "structured"))
ggplot2::ggplot(nd, ggplot2::aes(x, share, colour = regime)) +
  ggplot2::geom_point(alpha = 0.4) +
  ggplot2::geom_smooth(method = "loess", formula = y ~ x, se = FALSE) +
  ggplot2::labs(x = "Occupancy covariate (x)",
       y = "Share of occasions with a detection", colour = NULL) +
  ggplot2::theme_minimal() +
  ggplot2::theme(legend.position = "bottom")
```

![Share of automated occasions with a detection at each unoccupied site,
against the occupancy covariate, with and without structured confusion.
Lines are loess smooths.](calibration_files/figure-html/fig-naive-1.png)

Share of automated occasions with a detection at each unoccupied site,
against the occupancy covariate, with and without structured confusion.
Lines are loess smooths.

### The observation process

Further arguments shape detection and verification:

- `p11` and `r11` are the detection probabilities of the automated and
  the verified method; `frac_verified` is the probability that a site is
  verified and `nver` the number of verified occasions per verified
  site.
- `a_bio` and `a_aci` give effects of the two observation covariates on
  true detection, to be fitted with `det = ~ bio + aci`.
- `sd_recorder` adds a recorder random intercept to true detection,
  among `nrec` recorders, to be fitted with `random_recorder = TRUE`.
  With the default `sd_recorder = 0`, fit the model with
  `random_recorder = FALSE`: a variance whose true value is zero is hard
  to sample and causes divergent transitions.
- `frac_confirmed` switches to the observation-confirmation design of
  Chambert et al. (2015): a share of the automated occasions is checked,
  and each checked occasion records whether it held a true observation,
  a false one, or both (see
  [`vignette("crywolf", package = "crywolf")`](https://provetelab.org/crywolf/articles/crywolf.md)).

``` r

sim_obs <- simulate_fp(nsite = 200, nocc = 10, a_bio = 0.5, a_aci = -0.3,
                       sd_recorder = 0.5, nrec = 6, frac_confirmed = 0.2,
                       frac_verified = 0, seed = 1)
sim_obs$data
#> <fp_data>
#>   sites:                  200
#>   automated occasions:    2000 (naive occupancy 0.69)
#>   verified sites:         0 (0 occasions; verified detections at 0 sites)
#>   confirmed occasions:    408 (97 with a true observation, at 68 sites)
#>   sites known occupied:   68
#>   recorders:              6
#>   site covariates:        x, w 
#>   observation covariates: bio, aci
```

## Checking calibration

A single simulated dataset shows what a fit looks like; many of them
show how often its intervals contain the truth.
[`fp_calibrate()`](https://provetelab.org/crywolf/reference/fp_calibrate.md)
and
[`fp_verification_curve()`](https://provetelab.org/crywolf/reference/fp_verification_curve.md)
pass their design columns to
[`simulate_fp()`](https://provetelab.org/crywolf/reference/simulate_fp.md),
fit each model to every dataset, and summarize coverage and bias.

### The workflow

1.  Describe the design you can afford: number of sites, automated
    occasions, fraction of sites verified, and plausible detection and
    false-positive rates.
2.  Describe the false-positive structure you suspect: homogeneous,
    random among sites, or tracking an environmental gradient.
3.  Run
    [`fp_calibrate()`](https://provetelab.org/crywolf/reference/fp_calibrate.md)
    with the candidate models.
4.  Read the coverage and bias of the quantity you care about, usually
    the occupancy slope.

``` r

library(crywolf)
fp_compile()   # compile once before starting parallel workers

future::plan(future::multisession, workers = 8)

design <- expand.grid(
  nsite = 300, nocc = 20, p10 = 0.05, frac_verified = 0.3,
  conf_effect = c(0, 0.5, 1.5), conf_cor = 0.7
)

cal <- fp_calibrate(
  design,
  models = list(constant = ~ 1, fp_on_x = ~ x),
  occ = ~ x, reps = 50, parallel = TRUE
)
summary(cal)
```

The code above is not run when this vignette is built; the output below
comes from the same call, saved in advance.
[`summary()`](https://rdrr.io/r/base/summary.html) prints, for the
occupancy slope, the coverage of the 95% intervals, its Monte Carlo
standard error, the bias, and a verdict:

    #> Calibration summary (95% intervals)
    #> 
    #> Occupancy slope:
    #>  cell    model nsite nocc  p10 frac_verified conf_effect conf_cor  n failed
    #>     1 constant   300   20 0.05           0.3         0.0      0.7 50      0
    #>     1  fp_on_x   300   20 0.05           0.3         0.0      0.7 50      0
    #>     2 constant   300   20 0.05           0.3         0.5      0.7 50      0
    #>     2  fp_on_x   300   20 0.05           0.3         0.5      0.7 50      0
    #>     3 constant   300   20 0.05           0.3         1.5      0.7 50      0
    #>     3  fp_on_x   300   20 0.05           0.3         1.5      0.7 50      0
    #>  coverage mc_se    bias rmse prop_divergent   verdict
    #>      0.98 0.020 -0.0082 0.13           0.00        ok
    #>      0.98 0.020 -0.0081 0.13           0.00        ok
    #>      0.96 0.028  0.0094 0.13           0.00        ok
    #>      0.96 0.028 -0.0016 0.13           0.02        ok
    #>      0.22 0.059  0.4090 0.44           0.00 collapsed
    #>      0.62 0.069  0.2301 0.27           0.00 collapsed
    #> 
    #> All quantities: inspect the returned tibble.

![Coverage of the 95% interval of the occupancy slope against the
strength of the confusion, for the constant-rate model and for a
false-positive rate that depends on the occupancy covariate. Bars span
two Monte Carlo standard errors; the dashed line is the nominal
coverage.](calibration_files/figure-html/plot-confusion-1.png)

Coverage of the 95% interval of the occupancy slope against the strength
of the confusion, for the constant-rate model and for a false-positive
rate that depends on the occupancy covariate. Bars span two Monte Carlo
standard errors; the dashed line is the nominal coverage.

Each replicate costs one Stan fit per model, so this design needs 3
cells × 50 replicates × 2 models = 300 fits. With 50 replicates, the
Monte Carlo standard error of a coverage of 0.95 is about 0.03, enough
to tell a calibrated model from a broken one; raise `reps` only to pin a
borderline value. Every model is fitted to the same datasets, so
comparisons between models are paired. Inside each worker the chains of
a fit run one after another, so
`fit_args = list(chains = 2, parallel_chains = 1)` takes half the time
of four chains; two chains of 1000 draws gave an effective sample size
of about 2000 per parameter in the default design, enough to place the
bounds of a 95% interval. The fixed cost of starting CmdStan and reading
its output was 0.4 to 1.1 seconds per fit.

The column `prop_divergent` is the share of fits with at least one
divergent transition. In this run only 2 of the 800 fits had one, and
the largest R-hat was 1.01. Check `max_rhat` and `divergences` in the
returned tibble before trusting a cell whose fits had many. The
simulated designs here have no recorder effect, so the calibration fits
leave the recorder random intercept out; fitting a random effect whose
true variance is zero is a common source of divergent transitions.

## How much to verify

Verification anchors the false-positive rate. It is natural to think
that verifying more sites will rescue a model that is not calibrated,
and
[`fp_verification_curve()`](https://provetelab.org/crywolf/reference/fp_verification_curve.md)
tests that directly:

``` r

fp_verification_curve(
  nsite = 300, nocc = 20, p10 = 0.05, conf_effect = 1.5, conf_cor = 0.7,
  frac_verified = c(0.1, 0.3, 0.5, 0.7, 0.9),
  models = list(constant = ~ 1, fp_on_x = ~ x),
  reps = 50, parallel = TRUE
)
```

    #> Calibration summary (95% intervals)
    #> 
    #> Occupancy slope:
    #>  cell    model frac_verified nsite nocc  p10 conf_effect conf_cor  n failed
    #>     1 constant           0.1   300   20 0.05         1.5      0.7 50      0
    #>     1  fp_on_x           0.1   300   20 0.05         1.5      0.7 50      0
    #>     2 constant           0.3   300   20 0.05         1.5      0.7 50      0
    #>     2  fp_on_x           0.3   300   20 0.05         1.5      0.7 50      0
    #>     3 constant           0.5   300   20 0.05         1.5      0.7 50      0
    #>     3  fp_on_x           0.5   300   20 0.05         1.5      0.7 50      0
    #>     4 constant           0.7   300   20 0.05         1.5      0.7 50      0
    #>     4  fp_on_x           0.7   300   20 0.05         1.5      0.7 50      0
    #>     5 constant           0.9   300   20 0.05         1.5      0.7 50      0
    #>     5  fp_on_x           0.9   300   20 0.05         1.5      0.7 50      0
    #>  coverage mc_se bias rmse prop_divergent   verdict
    #>      0.08 0.038 0.46 0.48           0.02 collapsed
    #>      0.46 0.070 0.28 0.31           0.00 collapsed
    #>      0.12 0.046 0.43 0.44           0.00 collapsed
    #>      0.48 0.071 0.27 0.30           0.00 collapsed
    #>      0.22 0.059 0.39 0.42           0.00 collapsed
    #>      0.66 0.067 0.21 0.26           0.00 collapsed
    #>      0.12 0.046 0.40 0.42           0.00 collapsed
    #>      0.68 0.066 0.21 0.24           0.00 collapsed
    #>      0.20 0.057 0.39 0.42           0.00 collapsed
    #>      0.64 0.068 0.21 0.25           0.00 collapsed
    #> 
    #> All quantities: inspect the returned tibble.

![Coverage of the 95% interval of the occupancy slope against the
fraction of sites verified, under structured confusion (effect 1.5,
correlation
0.7).](calibration_files/figure-html/plot-verification-1.png)

Coverage of the 95% interval of the occupancy slope against the fraction
of sites verified, under structured confusion (effect 1.5, correlation
0.7).

## What to expect

In the simulation study that motivated this package (Provete et al., in
preparation), at a base false-positive rate of 0.05:

- When false positives were homogeneous, the constant-rate model kept
  nominal coverage of the occupancy slope. When they varied at random
  among sites, the estimate of the false-positive rate became
  unreliable, but coverage of the slope fell only to 0.81 (across all
  cells of that regime).
- When the false-positive rate tracked a gradient correlated with the
  occupancy covariate (effect 1.5 on the logit scale, correlation 0.7),
  coverage of the slope fell to 0.08–0.20, and verifying up to 90% of
  the sites did not restore it.
- Letting the false-positive rate depend on the occupancy covariate
  (`fp = ~ x`) recovered part of the coverage (0.48–0.66) and improved
  with verification; with the true gradient (`fp = ~ w`), coverage
  returned to 0.90–0.97.
- Weak confusion (effects of 0.5 or less) left the constant-rate model
  calibrated at every correlation, including when false positives
  depended on the occupancy covariate itself.

So, if
[`fp_verification_curve()`](https://provetelab.org/crywolf/reference/fp_verification_curve.md)
shows the constant-rate model stuck below nominal coverage, verifying
more is not the remedy. Model the false-positive rate instead, and
verify enough to tell its effect apart from the occupancy effect.

## Calibrating a fitted model

The checks above describe a planned design with simulated covariates.
Once a model has been fitted to real data,
[`fp_calibrate_fit()`](https://provetelab.org/crywolf/reference/fp_calibrate_fit.md)
asks the same question for data like the real ones: it simulates
datasets from the fit with
[`simulate()`](https://rdrr.io/r/stats/simulate.html), keeping the
sites, covariates, occasions, recorders, and verification of the real
data, refits each candidate model to every dataset, and scores the
coverage and bias of their intervals. The cost is that of refitting the
real data `reps` times per model.

A typical use pits the model you fitted against a simpler one. If a
model in which the false-positive rate depends on a measured gradient
found a clear effect, data simulated from it show whether a constant
rate would have biased the occupancy effects at your sample size and
verification effort. Here the “real” data are one simulated dataset with
structured confusion (300 sites, 20 occasions, 30% of sites verified),
and the model of interest lets the false-positive rate depend on the
gradient `w` (`dev/precompute-calibration-fit.R`):

``` r

sim <- simulate_fp(nsite = 300, nocc = 20, p10 = 0.05, frac_verified = 0.3,
                   conf_effect = 1.5, conf_cor = 0.7, seed = 1)
m_w <- fp_occu(sim$data, occ = ~ x, fp = ~ w, random_recorder = FALSE,
               threads_per_chain = 1, seed = 1)
cal_fit <- fp_calibrate_fit(m_w, models = list(constant = ~ 1, fp_w = ~ w),
                            reps = 50, parallel = TRUE)
summary(cal_fit)
plot(cal_fit, parameter = "occ_x")
```

    #> Calibration summary (95% intervals)
    #> 
    #> Occupancy slope:
    #>  cell    model  n failed coverage mc_se   bias rmse prop_divergent   verdict
    #>     1 constant 50      0     0.18 0.054  0.410 0.44              0 collapsed
    #>     1     fp_w 50      0     0.88 0.046 -0.015 0.18              0       low
    #> 
    #> All quantities: inspect the returned tibble.

![Coverage of the 95% interval of the occupancy slope in 50 datasets
simulated from the fitted model with fp = ~ w, refitted with a constant
false-positive rate and with fp = ~ w. Bars span two Monte Carlo
standard errors; the dashed line is the nominal
coverage.](calibration_files/figure-html/calibration-fit-plot-1.png)

Coverage of the 95% interval of the occupancy slope in 50 datasets
simulated from the fitted model with fp = ~ w, refitted with a constant
false-positive rate and with fp = ~ w. Bars span two Monte Carlo
standard errors; the dashed line is the nominal coverage.

In data like these, a constant false-positive rate would have missed the
occupancy slope: its 95% interval covered the true value in 0.18 of the
datasets, with a bias of +0.41, whereas the model with `fp = ~ w`
covered it in 0.88 (bias -0.02), somewhat below the nominal 0.95 (the
Monte Carlo standard error of a coverage near 0.9 with 50 replicates is
about 0.04). The check refitted the data 100 times, two models by 50
replicates.

By default every dataset is simulated from the posterior means;
`truth = "posterior"` draws a different set of parameter values from the
posterior for each dataset, so that the check also reflects how
uncertain the fit was. Either way, the check covers only the structure
of the generating model: a dependence of the false-positive rate on a
variable that was not measured is not part of it.

## Is the computation right?

All the checks above take for granted that the sampler finds the
posterior of the model. Simulation-based calibration tests that
assumption on its own (Talts et al., 2018; Modrák et al., 2025; Gelman
et al., 2026, Ch. 31):
[`fp_sbc()`](https://provetelab.org/crywolf/reference/fp_sbc.md) draws
parameter values from the priors, simulates data with the design at
hand, fits the model, and records the rank of each true value among the
posterior draws. It also ranks the log-likelihood of the simulated data
at the true values among its values at the draws (`log_lik`), a test
quantity that depends on the data and catches problems the parameter
ranks can miss (Modrák et al., 2025). When the computation is right, the
ranks are uniform.

``` r

sim <- simulate_fp(nsite = 80, nocc = 6, seed = 1)
sbc <- fp_sbc(sim$data, occ = ~ x, fp = ~ 1, random_recorder = FALSE,
              reps = 200, parallel = TRUE)
summary(sbc)
```

    #> Simulation-based calibration
    #>   mean_rank: near 0.5 when the posterior is unbiased; p_uniform: chi-squared
    #>   test of uniform ranks (small values flag a problem).
    #> 
    #>             parameter   n mean_rank p_uniform divergent
    #>       det_(Intercept) 200     0.484    0.1969         0
    #>        fp_(Intercept) 200     0.466    0.2622         0
    #>                fp_gap 200     0.528    0.0156         0
    #>               log_lik 200     0.495    0.3753         0
    #>       occ_(Intercept) 200     0.519    0.2689         0
    #>                 occ_x 200     0.487    0.3838         0
    #>  verified_(Intercept) 200     0.480    0.3586         0

![Ranks of the true values among 99 posterior draws in 200 replicates of
simulation-based calibration (80 sites, 6 occasions, constant
false-positive rate). The grey band is the 99% range of each bin's count
under uniform ranks.](calibration_files/figure-html/plot-sbc-1.png)

Ranks of the true values among 99 posterior draws in 200 replicates of
simulation-based calibration (80 sites, 6 occasions, constant
false-positive rate). The grey band is the 99% range of each bin’s count
under uniform ranks.

The ranks look uniform for every quantity. The gap has the lowest
p-value, 0.016, which is not small once 7 quantities are tested at once
(the Bonferroni threshold for a 5% level is 0.007); a larger run would
tell whether its slight excess of high ranks is real. The chi-squared
test of binned ranks is coarse, so the histograms are worth a look as
well. This differs from the coverage checks of
[`fp_calibrate()`](https://provetelab.org/crywolf/reference/fp_calibrate.md):
there, data come from fixed parameter values that may break the model’s
assumptions; here, they come from the model itself, so only the
computation is under test.

## Plotting

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
coverage of the occupancy slope against the design column that varies
(here, the fraction of sites verified), one colour per model, with
intervals of two Monte Carlo standard errors and a dashed line at the
nominal level. `type = "bias"` plots the bias instead, and `parameter`
selects another scored quantity. The result is a ‘ggplot2’ object that
can be modified as usual.

``` r

plot(cal)
plot(cal, type = "bias")
plot(cal, parameter = "p10_bar")
```

For the verification curve above, the bias of the occupancy slope shows
why coverage stays low: the constant-rate model overestimates the slope
at every level of verification, and modelling the rate on `x` reduces,
but does not remove, the bias.

![Bias of the posterior mean of the occupancy slope against the fraction
of sites verified, under structured confusion (effect 1.5, correlation
0.7). The dashed line marks no
bias.](calibration_files/figure-html/plot-bias-1.png)

Bias of the posterior mean of the occupancy slope against the fraction
of sites verified, under structured confusion (effect 1.5, correlation
0.7). The dashed line marks no bias.

![Coverage of the 95% interval of the mean false-positive rate over
sites (\`p10_bar\`), in the same
simulations.](calibration_files/figure-html/plot-p10-1.png)

Coverage of the 95% interval of the mean false-positive rate over sites
(`p10_bar`), in the same simulations.

Neither model recovers the mean false-positive rate over sites under
this confusion. Both estimate it at about 0.077 when the truth is about
0.10, with intervals only about 0.02 wide, so coverage stays at 0.22 or
below at every level of verification. Modelling the rate on `x` reduces
the bias of the occupancy slope, but a rate that depends on the
unmeasured gradient `w` is not fully captured by `x`.

## References

Chambert, T., Miller, D. A. W., & Nichols, J. D. (2015). Modeling false
positive detections in species occurrence data under different study
designs. *Ecology*, 96, 332–339. <https://doi.org/10.1890/14-1507.1>

Gelman, A., Vehtari, A., McElreath, R., Simpson, D., Margossian, C. C.,
Yao, Y., Kennedy, L., Gabry, J., Bürkner, P.-C., Modrák, M., & Leos
Barajas, V. (2026). *Bayesian Workflow*. Chapman & Hall.
<https://avehtari.github.io/Bayesian-Workflow/>

Modrák, M., Moon, A. H., Kim, S., Bürkner, P., Huurre, N., Faltejsková,
K., Gelman, A., & Vehtari, A. (2025). Simulation-based calibration
checking for Bayesian computation: the choice of test quantities shapes
sensitivity. *Bayesian Analysis*, 20, 461–488.
<https://doi.org/10.1214/23-BA1404>

Miller, D. A., Nichols, J. D., McClintock, B. T., Grant, E. H. C.,
Bailey, L. L., & Weir, L. A. (2011). Improving occupancy estimation when
two types of observational error occur: non-detection and species
misidentification. *Ecology*, 92, 1422–1428.
<https://doi.org/10.1890/10-1396.1>

Provete, D. B., Rhinehart, T., Piatti, L., & Sugai, L. S. M. (2026).
Verifying more is not enough when false positives track the
environmental gradient in occupancy models (fpcalib research compendium,
v0.1.0). Zenodo. <https://doi.org/10.5281/zenodo.23379100>

Talts, S., Betancourt, M., Simpson, D., Vehtari, A., & Gelman, A.
(2018). Validating Bayesian inference algorithms with simulation-based
calibration. arXiv:1804.06788.
