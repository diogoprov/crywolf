# Detection and false positives that vary among sites and occasions

*The precomputed results on this page (`site-effects-scenarios.rds`)
were made with another version of the Stan program than the one in this
version of crywolf and may be out of date. They are refreshed by
`dev/precompute-all.R` in the source repository.*

*The precomputed results on this page (`sbc-random-det-results.rds`)
were made with another version of the Stan program than the one in this
version of crywolf and may be out of date. They are refreshed by
`dev/precompute-all.R` in the source repository.*

*The precomputed results on this page
(`curiango-random-det-results.rds`) were made with another version of
the Stan program than the one in this version of crywolf and may be out
of date. They are refreshed by `dev/precompute-all.R` in the source
repository.*

*The precomputed results on this page (`fp-variation-results.rds`) were
made with another version of the Stan program than the one in this
version of crywolf and may be out of date. They are refreshed by
`dev/precompute-all.R` in the source repository.*

The automated method rarely detects a species equally well at every
occupied site. Recorders placed farther from where animals call, sites
with fewer calling individuals, or louder backgrounds lower the chance
of a true detection, and covariates in `det` capture only the part of
this that was measured. False positives vary among sites in the same
way, with the sources of sound that the classifier confuses with the
target. crywolf offers a site random intercept for each process:
`random_det = TRUE` on true detection and `random_fp = TRUE` on the
false-positive rate. They can be used alone or together. The
false-positive rate can also change from one occasion to the next with
conditions measured on each recording, such as wind or rain noise, which
a covariate of the automated table captures.

This article describes the two site effects, fits `random_fp` to one
simulated dataset whose truth is known, shows in simulations what each
effect recovers and what it costs, and fits them to the `curiango` data.
It ends with false-positive rates that vary among occasions. The fitting
code is shown but not run when the article is built.

## The model

In the multiple-methods false-positive occupancy model (Miller et al.,
2011), at site i and occasion k of the automated method,

\mathrm{logit}(p\_{11,ik}) = \mathbf{z}\_{ik}^\top \boldsymbol{\alpha} +
d_i, \qquad d_i \sim \mathrm{Normal}(0, \sigma\_{\mathrm{det}}),

\mathrm{logit}(p\_{10,i}) = \gamma_0 + \mathbf{x}\_i^\top
\boldsymbol{\gamma} + e_i, \qquad e_i \sim \mathrm{Normal}(0,
\sigma\_{\mathrm{fp}}),

where p\_{11,ik} is the probability of a detection at an occupied site,
p\_{10,i} the probability of a false positive at an unoccupied one,
\mathbf{z}\_{ik} and \mathbf{x}\_i the covariates of `det` and `fp`, and
\gamma_0 = \alpha_1 - \Delta the false-positive intercept, a positive
gap \Delta below the detection intercept
([`vignette("crywolf")`](https://provetelab.org/crywolf/articles/crywolf.md)).
The site effect on true detection, d_i, is reported as `sd_det_site`
(\sigma\_{\mathrm{det}}); the one on false positives, e_i, as
`sd_fp_site` (\sigma\_{\mathrm{fp}}). Both standard deviations have
half-Normal priors with scale 1
(`fp_priors(det_site_sd = , fp_site_sd = )`). The verified method has no
site effect: its detection probability r\_{11} is the same at every
occupied site, up to the covariates of `ver`.

The two effects act on different branches of the likelihood. Each site
has a single latent state, occupied or not: d_i matters only if the site
is occupied and e_i only if it is not. The verified data, which never
contain false positives, are what tell the two branches apart.

``` r

m <- fp_occu(data, occ = ~ x, fp = ~ 1, random_det = TRUE)
m_both <- fp_occu(data, occ = ~ x, fp = ~ 1, random_det = TRUE, random_fp = TRUE)
```

With both effects on,
[`fp_occu()`](https://provetelab.org/crywolf/reference/fp_occu.md) warns
that the chains mix slowly; the simulations below show why.

## One dataset with false positives that vary among sites

Before the simulations, one simulated dataset shows what `random_fp`
does when the false-positive rate differs among sites for reasons nobody
measured, such as a stream at one site or a frog chorus at another, and
true detection does not vary.

``` r

sim <- simulate_fp(nsite = 200, nocc = 10, sigma_p10 = 1, frac_verified = 0.3,
                   seed = 1)
m_const <- fp_occu(sim$data, occ = ~ x, fp = ~ 1, random_recorder = FALSE)
m_rand <- fp_occu(sim$data, occ = ~ x, fp = ~ 1, random_recorder = FALSE,
                  random_fp = TRUE)
```

The rate of each site is drawn on the logit scale around a base rate of
0.05 with a standard deviation of 1, which gives a mean rate over sites
of 0.071. The true occupancy slope is -0.8.

``` r

fpv_tab(list(constant = fpv$among$constant, random_fp = fpv$among$random),
        c("occ_x", "fp_(Intercept)", "p10_bar", "sd_fp_site"))
#>       model       variable   mean  lower  upper  rhat
#> 1  constant          occ_x -0.461 -0.775 -0.160 1.000
#> 2  constant fp_(Intercept) -2.880 -3.245 -2.545 1.000
#> 3  constant        p10_bar  0.054  0.037  0.073 1.000
#> 4 random_fp          occ_x -0.530 -0.874 -0.224 1.000
#> 5 random_fp fp_(Intercept) -3.066 -3.686 -2.524 1.003
#> 6 random_fp        p10_bar  0.098  0.053  0.151 1.010
#> 7 random_fp     sd_fp_site  1.559  0.755  2.336 1.005
```

The constant-rate model estimates the occupancy slope at -0.46 \[-0.77,
-0.16\], which misses the true value of -0.8. With the site effect the
estimate is -0.53 \[-0.87, -0.22\], still below the truth but with an
interval that contains it, and the standard deviation of the site
effects, 1.56 \[0.75, 2.34\], covers the true value of 1. Unexplained
variation among sites is not harmless: in this dataset it pulled the
occupancy slope towards zero, as sites with a high false-positive rate
look occupied whatever their covariate. One dataset shows that it can
happen;
[`fp_calibrate()`](https://provetelab.org/crywolf/reference/fp_calibrate.md)
with `sigma_p10` in the design measures how often.

[`fp_sites()`](https://provetelab.org/crywolf/reference/fp_sites.md)
gives the rate of each site, which with the site effect is a compromise
between the site’s own data and the mean. Each site effect is informed
only by the automated detections of its own site, so with few occasions
per site the estimates are pulled towards the mean:

``` r

s <- fpv$among$random$sites
s$truth <- fpv$among$truth$p10_site
ggplot2::ggplot(s, ggplot2::aes(truth, p10)) +
  ggplot2::geom_abline(linetype = "dashed", colour = "grey50") +
  ggplot2::geom_point(alpha = 0.6, colour = "#241042") +
  ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
  ggplot2::labs(x = "True false-positive rate", y = "Estimated rate (posterior mean)") +
  ggplot2::theme_minimal()
```

![False-positive rate of each site estimated with the site effect
against the true rate used in the simulation, on log scales. The dashed
line marks equality.](site_effects_files/figure-html/among-sites-1.png)

False-positive rate of each site estimated with the site effect against
the true rate used in the simulation, on log scales. The dashed line
marks equality.

The estimates fall into two groups. The 59 sites without any automated
detection all get a low rate, between 0.033 and 0.039, whatever their
true rate; the sites with detections get higher rates, which track the
truth only loosely (correlation over all sites 0.45). Ten occasions per
site say little about one site’s rate, and at a site that may be
occupied a detection can be true or false. The site effect matters for
the occupancy slope through the sites as a whole, not as a way to rank
sites by their false-positive rate.

The fit with the site effect took 27 seconds against 9 for the constant
rate, and its smallest bulk effective sample size was 371 (largest R-hat
1.01). In 20 simulated datasets of the same kind with 300 sites and 20
occasions, 3 fits had an R-hat above 1.01 with the default settings
(`dev/profile/rejected-2026-10-21.md`). With the site effects integrated
out (see [Leave-one-site-out
comparison](#leave-one-site-out-comparison)), 0 sites have a Pareto k
above 0.7, and the difference in favour of the site effect is about 1.7
times its standard error, not a decisive one:

``` r

loo::loo_compare(list(constant = fpv$among$constant$loo,
                      random_fp = fpv$among$random$loo))
#>      model elpd_diff se_diff p_worse diag_diff diag_elpd
#>  random_fp       0.0     0.0      NA                    
#>   constant      -4.8     2.8    0.96
```

The site effect is independent of the covariates by construction. It
does not fix a false-positive rate that tracks the occupancy gradient:
for that, model the rate on the covariates
([`vignette("crywolf")`](https://provetelab.org/crywolf/articles/crywolf.md)).
A false-positive rate that changes among the occasions of a site with a
measured condition, such as background noise, is a matter for a
covariate of the automated table, not a site effect (see [False
positives that vary among occasions](#among-occasions)).

## Simulations

### Design

Each simulated dataset had 300 sites, 20 automated occasions per site,
and 30% of the sites verified on 3 occasions each. Occupancy depended on
a standardized covariate with intercept 0 (occupancy 0.5 at the mean)
and slope -0.8; at the reference, true detection was 0.6, false
positives 0.05, and verified detection 0.6. The logit of true detection
and of the false-positive rate varied among sites with standard
deviations \sigma\_{\mathrm{det}} and \sigma\_{\mathrm{fp}}, each 0 or
1, which gives four scenarios. Every dataset was fitted with four
models: no site effect (`base`), `random_det`, `random_fp`, and both,
with the default priors of
[`fp_priors()`](https://provetelab.org/crywolf/reference/fp_priors.md)
and 4 chains of 1000 warm-up and 1000 sampling iterations
(`adapt_delta = 0.95`). There were 100 replicates of each scenario, 1600
fits in all, and every model of a replicate saw the same data. The fits
used the prototype of the Stan program in `dev/random-det/`, written
before the option entered the package. The package version uses the same
likelihood functions and differs only in how it passes a switched-off
effect (as a data vector of zeros, which is faster).

### The occupancy slope

``` r

ggplot2::ggplot(summ, ggplot2::aes(model, coverage, colour = model)) +
  ggplot2::geom_hline(yintercept = 0.95, linetype = "dashed") +
  ggplot2::geom_pointrange(ggplot2::aes(ymin = coverage - 2 * coverage_se,
                                        ymax = pmin(1, coverage + 2 * coverage_se))) +
  ggplot2::facet_wrap(~ scenario, nrow = 1) +
  ggplot2::scale_colour_manual(values = colours) +
  ggplot2::labs(x = NULL, y = "Coverage of the slope") +
  panel_theme
```

![Coverage of the 95% interval of the occupancy slope in each scenario.
Bars span two Monte Carlo standard errors; the dashed line is the
nominal coverage.](site_effects_files/figure-html/coverage-1.png)

Coverage of the 95% interval of the occupancy slope in each scenario.
Bars span two Monte Carlo standard errors; the dashed line is the
nominal coverage.

``` r

ggplot2::ggplot(summ, ggplot2::aes(model, bias, colour = model)) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
  ggplot2::geom_pointrange(ggplot2::aes(ymin = bias - 2 * bias_se,
                                        ymax = bias + 2 * bias_se)) +
  ggplot2::facet_wrap(~ scenario, nrow = 1) +
  ggplot2::scale_colour_manual(values = colours) +
  ggplot2::labs(x = NULL, y = "Bias of the slope") +
  panel_theme
```

![Bias of the posterior mean of the occupancy slope (true value -0.8).
Bars span two Monte Carlo standard
errors.](site_effects_files/figure-html/bias-1.png)

Bias of the posterior mean of the occupancy slope (true value -0.8).
Bars span two Monte Carlo standard errors.

Coverage stayed between 0.89 and 0.95 in every scenario and model. With
100 replicates, its Monte Carlo standard error is 0.02 to 0.03, so
coverage alone separates the models poorly. In the scenario without any
site variation all four models gave the same coverage, 0.90, and the
same bias, -0.046, away from zero (the slope was estimated slightly
steeper than -0.8): a property of this design and its data, shared by
every model, not of the site effects. The Monte Carlo standard error of
each bias is about 0.016.

The bias is more telling. When true detection varied among sites, the
model without site effects attenuated the slope towards zero by 0.050
(detection varying alone) and 0.092 (both varying). `random_det` removed
the first, -0.016, and halved the second, 0.048; with both effects the
bias was 0.000. `random_fp` alone did not help when detection varied:
0.063 and 0.074. When only the false-positive rate varied, no model was
clearly biased. The biases are small next to the width of the intervals
in this design, which explains why the coverage barely moved.

### The standard deviations of the site effects

``` r

sds <- rbind(
  data.frame(sc[c("scenario", "model")], effect = "true detection (sd_det_site)",
             estimate = sc$sd_det_est, truth = sc$sigma_det),
  data.frame(sc[c("scenario", "model")], effect = "false positives (sd_fp_site)",
             estimate = sc$sd_fp_est, truth = sc$sigma_fp))
fits_it <- ifelse(grepl("^true", sds$effect), sds$model %in% c("random_det", "both"),
                  sds$model %in% c("random_fp", "both"))
sds <- sds[fits_it & !is.na(sds$estimate), ]
ggplot2::ggplot(sds, ggplot2::aes(model, estimate, colour = model)) +
  ggplot2::geom_hline(ggplot2::aes(yintercept = truth), linetype = "dashed") +
  ggplot2::geom_boxplot(outlier.size = 0.6) +
  ggplot2::facet_grid(effect ~ scenario) +
  ggplot2::scale_colour_manual(values = colours) +
  ggplot2::labs(x = NULL, y = "Posterior mean of the standard deviation") +
  panel_theme
```

![Posterior means of the standard deviations of the site effects, for
the models that estimate each one. Dashed lines are the true
values.](site_effects_files/figure-html/sds-1.png)

Posterior means of the standard deviations of the site effects, for the
models that estimate each one. Dashed lines are the true values.

`random_det` recovered the variation in true detection: the median
estimate of `sd_det_site` was 1.03 and 1.08 for a true value of 1.
Without such variation it stayed near zero (0.09), where the half-Normal
prior keeps the posterior mean slightly above it. Fitted together, the
two effects recovered both standard deviations: `sd_det_site` 1.02 and
`sd_fp_site` 0.98 when both were 1.

`random_fp` alone did something else. When only detection varied, it
estimated a median `sd_fp_site` of 1.77 although the false-positive rate
was the same at every site, and 2.10 when the true value was 1.
Variation in true detection makes the number of detections vary among
occupied sites more than the model allows, and without a site effect on
detection the only place to put that variation is the false-positive
rate. The estimates of `sd_fp_site` are then wrong, and so are the
false-positive rates of single sites. A large `sd_fp_site` alone is
therefore not evidence that false positives vary among sites.

### Convergence and cost

``` r

conv <- rbind(
  data.frame(summ[c("scenario", "model")], what = "R-hat > 1.01", share = summ$rhat),
  data.frame(summ[c("scenario", "model")], what = "any divergence", share = summ$divergent))
ggplot2::ggplot(conv, ggplot2::aes(model, share, fill = model)) +
  ggplot2::geom_col() +
  ggplot2::facet_grid(what ~ scenario) +
  ggplot2::scale_fill_manual(values = colours) +
  ggplot2::labs(x = NULL, y = "Share of fits") +
  panel_theme
```

![Share of fits with a largest R-hat above 1.01 or with any divergent
transition.](site_effects_files/figure-html/convergence-1.png)

Share of fits with a largest R-hat above 1.01 or with any divergent
transition.

`random_det` alone converged in nearly every fit: the largest R-hat
exceeded 1.01 in at most 4% of them. `random_fp` alone mixed poorly
whenever detection varied (60% and 40% of fits), the same symptom as its
wrong standard deviations. With both effects the share was 7% to 54%,
highest when both rates varied. Both standard deviations were recovered,
so the two effects appear identifiable in this design, but only through
the occupancy state, which is itself uncertain; our reading is that the
chains move slowly between explanations of the same detections. Run
longer chains with both effects, and check R-hat and the effective
sample sizes of `sd_det_site` and `sd_fp_site` before using the
estimates. Divergent transitions occurred in at most 6% of the fits of
any model and scenario.

A fit took about 2 minutes without site effects and 6 to 9 minutes with
them, with the four chains run one after another on one core.

## Simulation-based calibration

The simulations above use one set of parameter values. Simulation-based
calibration checks the model over the whole prior:
[`fp_sbc()`](https://provetelab.org/crywolf/reference/fp_sbc.md) draws
the parameters from the priors, simulates data, fits the model, and
records the rank of each true value among the posterior draws, which
should be uniform when the posterior is computed correctly
([`vignette("calibration")`](https://provetelab.org/crywolf/articles/calibration.md)).
With the design of the SBC in that article (80 sites, 6 occasions, 200
replicates) and `random_det = TRUE`:

``` r

sim <- simulate_fp(nsite = 80, nocc = 6, seed = 1)
sbc <- fp_sbc(sim$data, occ = ~ x, fp = ~ 1, random_recorder = FALSE,
              random_det = TRUE, reps = 200, parallel = TRUE,
              fit_args = list(chains = 2, parallel_chains = 1, iter_warmup = 400,
                              iter_sampling = 500, threads_per_chain = 1))
```

``` r

summary(sbc)
#> Simulation-based calibration
#>   mean_rank: near 0.5 when the posterior is unbiased; p_uniform: chi-squared
#>   test of uniform ranks (small values flag a problem).
#> 
#>             parameter   n mean_rank p_uniform divergent
#>       det_(Intercept) 200     0.511    0.8165      0.01
#>        fp_(Intercept) 200     0.506    0.3586      0.01
#>                fp_gap 200     0.496    0.7598      0.01
#>       occ_(Intercept) 200     0.488    0.6579      0.01
#>                 occ_x 200     0.491    0.8343      0.01
#>           sd_det_site 200     0.522    0.0882      0.01
#>  verified_(Intercept) 200     0.494    0.8343      0.01
```

``` r

plot(sbc)
```

![Ranks of the true values among 99 posterior draws in 200 replicates of
simulation-based calibration with a site effect on true detection (80
sites, 6 occasions). The grey band is the 99% range of each bin's count
under uniform ranks.](site_effects_files/figure-html/sbc-plot-1.png)

Ranks of the true values among 99 posterior draws in 200 replicates of
simulation-based calibration with a site effect on true detection (80
sites, 6 occasions). The grey band is the 99% range of each bin’s count
under uniform ranks.

No rank distribution departs clearly from uniform; the smallest p-value
of the seven tests is 0.088 (`sd_det_site`), not small once seven are
made, and 2 of the 200 fits had divergent transitions. With six
occasions per site each d_i is estimated from few detections, so this
design tests the hierarchical part of the model under weak information.

## The curiango data

The `curiango` data (Piatti et al., 2026) were fitted in
[`vignette("markov")`](https://provetelab.org/crywolf/articles/markov.md)
with and without a term for runs of detections, with the nights at each
site as the sites of the model. The run term improved the fit by far,
but the posterior predictive check of both models still gave a Bayesian
p-value of 0: the number of detections varied among nights more than
either model expected. A site effect on true detection is one
explanation, since a nightjar calling close to the recorder on one night
and farther on another changes the detection probability of the whole
night. The four combinations were fitted
(`dev/precompute-curiango-random-det.R`):

``` r

fit <- function(markov, random_det) {
  fp_occu(d, occ = ~ temp + rh + moon, det = ~ bio + aci, fp = ~ 1,
          markov = markov, random_det = random_det, random_recorder = TRUE,
          chains = 4, parallel_chains = 4, threads_per_chain = 4, seed = 1)
}
m <- list(independent = fit(NULL, FALSE), markov = fit("time", FALSE),
          random_det = fit(NULL, TRUE), random_det_markov = fit("time", TRUE))
```

where `d` is built as in
[`vignette("markov")`](https://provetelab.org/crywolf/articles/markov.md).
The fits with `random_det` took about 10 minutes each with four chains
of four threads, against 5 without it. All four converged: the largest
R-hat was at most 1.008, the smallest bulk effective sample size at
least 691, with no divergent transitions.

``` r

data.frame(model = names(cur$ppc), row.names = NULL,
           ppc_p_value = round(purrr::map_dbl(cur$ppc, "p_value"), 2),
           sd_det_site = purrr::map_chr(names(cur$summary), function(n) {
             if (any(cur$summary[[n]]$variable == "sd_det_site")) ci(n, "sd_det_site") else "-"
           }))
#>               model ppc_p_value         sd_det_site
#> 1       independent        0.00                   -
#> 2            markov        0.00                   -
#> 3        random_det        0.57 1.06 (0.93 to 1.20)
#> 4 random_det_markov        0.46 0.80 (0.69 to 0.92)
cur$loo[c("model", "elpd_diff", "se_diff")]
#>               model elpd_diff  se_diff
#> 1 random_det_markov    0.0000  0.00000
#> 2            markov -112.5801 22.16062
#> 3        random_det -284.2143 37.92443
#> 4       independent -562.0524 64.78959
```

With the site effect, the posterior predictive check no longer flags the
variation among nights: its p-value is 0.57 without the run term and
0.46 with it. This is expected rather than informative:
[`fp_ppc()`](https://provetelab.org/crywolf/reference/fp_ppc.md)
replicates each night with its own fitted effect, and its discrepancy is
computed night by night, so a night effect absorbs what the check
measures. Leave-one-site-out comparison, which predicts each night
without its own effect, is the better evidence. The estimated standard
deviation is large, 0.80 (0.69 to 0.92) on the logit scale with the run
term, so the probability of detecting a calling nightjar differs widely
among nights. Leave-one-site-out comparison, with the site effects
integrated out (no site had a Pareto k above 0.7 in any model), ranks
the model with both terms first, ahead of the run term alone by 113
(standard error 22).

The two terms describe different things. The site effect lets whole
nights be more or less detectable; the run term makes detections cluster
within a night. Only the run term reproduces the observed runs of
consecutive detections:

``` r

tab <- rbind(observed = as.numeric(cur$runs_observed),
             do.call(rbind, purrr::map(cur$runs_simulated,
                                       function(m) round(colMeans(m)))))
colnames(tab) <- names(cur$runs_observed)
tab
#>                      1   2  3  4 5+
#> observed           760 184 66 33 37
#> independent       1259 146 31  9  4
#> markov             722 182 74 32 34
#> random_det        1142 142 34 12 10
#> random_det_markov  742 173 63 28 37
```

The occupancy effects of temperature and humidity both move away from
zero, by about one posterior standard deviation: with both terms,
temperature is -0.33 (-0.50 to -0.17) and relative humidity -0.90 (-1.09
to -0.72), against -0.25 (-0.40 to -0.10) and -0.82 (-0.98 to -0.66)
with the run term alone. The intervals overlap broadly; in our reading
the ecological conclusions of
[`vignette("markov")`](https://provetelab.org/crywolf/articles/markov.md)
do not change.

## Leave-one-site-out comparison

[`loo()`](https://mc-stan.org/loo/reference/loo.html) compares models by
how well each predicts a site left out of the fit. A left-out site has
no estimate of its own site effects, so its predictive density averages
the likelihood over the distribution of the effects. With `random_det`
or `random_fp`, [`loo()`](https://mc-stan.org/loo/reference/loo.html)
computes that integral by Gauss-Hermite quadrature for every posterior
draw: 100 nodes with one site effect and a grid of 30 nodes per effect
with two (argument `nodes`). The conditional log-likelihood, with each
site’s own effect plugged in (`integrate = FALSE`), answers a different
question and gives many sites with unreliable Pareto k.

## False positives that vary among occasions

A false-positive formula can use covariates of the automated table. The
rate then varies among the occasions of a site:

\mathrm{logit}(p\_{10,ik}) = \gamma_0 + \gamma\_{\mathrm{noise}}\\
\mathrm{noise}\_{ik},

where \mathrm{noise}\_{ik} is a measurement on occasion k of site i,
standardized. The prior on \gamma\_{\mathrm{noise}} is the slope prior
of
[`fp_priors()`](https://provetelab.org/crywolf/reference/fp_priors.md).
Site and occasion covariates can be mixed in one formula.

The data were simulated with a background-noise covariate, drawn at
random for every occasion, that raises the logit of the false-positive
rate by 1 per standard deviation, from a base rate of 0.05. In practice
the covariate is a column of the automated table:

``` r

m_const <- fp_occu(d, occ = ~ x, fp = ~ 1, random_recorder = FALSE)
m_noise <- fp_occu(d, occ = ~ x, fp = ~ noise, random_recorder = FALSE)
```

``` r

fpv_tab(list(constant = fpv$within$constant, noise = fpv$within$noise),
        c("occ_x", "fp_(Intercept)", "fp_noise", "p10_bar"))
#>      model       variable   mean  lower  upper  rhat
#> 1 constant          occ_x -0.788 -1.163 -0.441 1.001
#> 2 constant fp_(Intercept) -2.265 -2.537 -2.018 1.001
#> 3 constant        p10_bar  0.095  0.073  0.117 1.001
#> 4    noise          occ_x -0.751 -1.088 -0.438 1.001
#> 5    noise fp_(Intercept) -2.687 -3.041 -2.362 1.003
#> 6    noise       fp_noise  0.898  0.635  1.186 1.001
#> 7    noise        p10_bar  0.089  0.071  0.109 1.000
```

The noise effect is estimated at 0.90 \[0.64, 1.19\] (true value 1), and
the mean rate over occasions at 0.089 \[0.071, 0.109\] (true value
0.076). Because the noise was drawn independently of the occupancy
covariate, the constant-rate model still estimates the occupancy slope
well, at -0.79 \[-1.16, -0.44\]. What it cannot do is say which
detections are suspect: under the noise model, a detection in a noisy
recording counts as weaker evidence of presence. LOO prefers the noise
model clearly:

``` r

loo::loo_compare(list(constant = fpv$within$constant$loo,
                      noise = fpv$within$noise$loo))
#>     model elpd_diff se_diff p_worse diag_diff diag_elpd
#>     noise       0.0     0.0      NA                    
#>  constant     -25.1     7.5    1.00
```

If noise were correlated with the occupancy covariate, as when noisy
sites are also those with less habitat, leaving it out would bias the
slope as in
[`vignette("calibration")`](https://provetelab.org/crywolf/articles/calibration.md).

## Which to use

- Covariates first. A measured cause of variation in detection (noise,
  distance, recorder model) belongs in `det`, and a measured cause of
  false positives in `fp`, at the site or the occasion level. A
  covariate costs one coefficient; a site effect costs one parameter per
  site. Modelling the measured cause is what restored calibrated
  intervals in the simulations of
  [`vignette("calibration")`](https://provetelab.org/crywolf/articles/calibration.md)
  when the cause was correlated with occupancy.
- `random_det = TRUE` for variation in true detection among sites that
  the covariates do not explain. In the simulations it left bias and
  coverage unchanged when there was no such variation, at about three
  times the run time, and reduced the bias of the occupancy slope when
  there was.
- `random_fp = TRUE` only together with `random_det` unless there is
  reason to think that detection does not vary among sites: alone, it
  mistakes variation in detection for variation in false positives.
- Both, when both kinds of variation are plausible, with longer chains
  and a close look at the diagnostics.
- None of them fixes false positives that follow an environmental
  gradient correlated with occupancy. That is a matter for the `fp`
  formula
  ([`vignette("crywolf")`](https://provetelab.org/crywolf/articles/crywolf.md)).
- With no site effect and no covariate, the false-positive rate is
  assumed equal everywhere. A posterior predictive check
  ([`fp_ppc()`](https://provetelab.org/crywolf/reference/fp_ppc.md))
  that flags sites with more detections than the model expects is a sign
  that this is wrong.

## References

Miller, D. A., Nichols, J. D., McClintock, B. T., Grant, E. H. C.,
Bailey, L. L., & Weir, L. A. (2011). Improving occupancy estimation when
two types of observational error occur: non-detection and species
misidentification. *Ecology*, 92, 1422–1428.
<https://doi.org/10.1890/10-1396.1>

Piatti, L., de Sousa, D. L. H., Oliveira, B. S., de Melo, A. V., Sugai,
L. S. M., & Provete, D. B. (2026). Methodological choices influence
ecological inference in passive acoustic monitoring of a Neotropical
nightjar. *Journal of Avian Biology*, 2026(6), e03737.
<https://doi.org/10.1002/jav.03737>
