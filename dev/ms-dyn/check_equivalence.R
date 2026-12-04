# Equivalence checks of the prototype dev/ms-dyn/fp_occu_ms_dyn.stan
# (dev/proposal-ms-dyn.md, section 2). The log_lik of the prototype is
# computed with generate_quantities() at parameter values taken from short
# fits of the package models, mapped onto the prototype's parameters:
#   1. one season: equals the log_lik of fp_occu_ms.stan with occ = ~ 1;
#   2. one species, species deviations at 0: equals the log_lik of
#      fp_occu_dyn.stan with intercept-only psi1, col and ext.
# Run from the package root: Rscript dev/ms-dyn/check_equivalence.R
pkgload::load_all(".", quiet = TRUE)
library(posterior)

stan_dir <- file.path(getwd(), "src", "stan")
compile <- function(f) {
  cmdstanr::cmdstan_model(f, include_paths = stan_dir, quiet = TRUE,
                          cpp_options = list(stan_threads = TRUE))
}
short <- function(mod, sd) {
  mod$sample(data = sd, chains = 1, iter_warmup = 150, iter_sampling = 20, seed = 1,
             refresh = 0, show_messages = FALSE, threads_per_chain = 1, sig_figs = 18)
}
proto <- compile("dev/ms-dyn/fp_occu_ms_dyn.stan")
# standalone generated quantities need the parameters in declaration order
gq_loglik <- function(sd, pars) {
  base <- sub("\\[.*", "", names(pars))
  cols <- unlist(lapply(names(proto$variables()$parameters), function(p) names(pars)[base == p]))
  gq <- proto$generate_quantities(fitted_params = as_draws_matrix(as_draws_df(pars[, cols])),
                                  data = sd, seed = 1, threads_per_chain = 1, sig_figs = 18)
  unclass(as_draws_matrix(gq$draws("log_lik")))
}
half <- function(n) abs(rnorm(n))

# ---- 1. one season against fp_occu_ms.stan ----
s <- simulate_fp_ms(nspecies = 5, nsite = 15, nocc = 4, frac_verified = 0.4, nver = 2,
                    seed = 11)
sd_ms <- .build_ms_stan_data(s$data, occ = ~ 1, det = ~ bio, fp = ~ 1,
                             random_recorder = TRUE, priors = fp_priors(),
                             centered = FALSE, centered_occ = FALSE)$stan_data
sd_ms$grainsize <- .grainsize(sd_ms$nunit)    # one thread, as fp_occu_ms() sets it
mod_ms <- compile(file.path(stan_dir, "fp_occu_ms.stan"))
f_ms <- short(mod_ms, sd_ms)
# parameters only (those of size zero are absent from the draws)
d_ms <- as_draws_df(f_ms$draws())
pars_ms <- names(mod_ms$variables()$parameters)
d_ms <- subset_draws(d_ms, variable = variables(d_ms)[sub("\\[.*", "", variables(d_ms)) %in% pars_ms])
nsp <- sd_ms$nspecies
nd <- ndraws(d_ms)
set.seed(2)
keep <- !grepl("^(mu_beta|sigma_beta|zb)", variables(d_ms))
p1 <- as.data.frame(d_ms)[, variables(d_ms)[keep], drop = FALSE]
p1$mu_psi1 <- d_ms[["mu_beta[1]"]]
p1$sigma_psi1 <- d_ms[["sigma_beta[1]"]]
for (k in seq_len(nsp)) p1[[sprintf("zp[%d]", k)]] <- d_ms[[sprintf("zb[1,%d]", k)]]
p1$mu_col <- rnorm(nd)
p1$mu_ext <- rnorm(nd)
p1$sigma_col <- half(nd)
p1$sigma_ext <- half(nd)
for (k in seq_len(nsp)) {
  p1[[sprintf("zc[%d]", k)]] <- rnorm(nd)
  p1[[sprintf("ze[%d]", k)]] <- rnorm(nd)
}
sd_p1 <- c(sd_ms, list(nseason = 1L, nsite_phys = sd_ms$nsite))
sd_p1$grainsize <- .grainsize(sd_ms$nsite)       # the prototype slices physical sites
gap1 <- max(abs(gq_loglik(sd_p1, p1) - unclass(as_draws_matrix(f_ms$draws("log_lik")))))
cat("1. one season vs fp_occu_ms: max |log_lik gap| =", signif(gap1, 3), "\n")

# ---- 2. one species against fp_occu_dyn.stan ----
sim2 <- simulate_fp_dyn(nsite = 30, nseason = 4, nocc = 4, frac_verified = 0.3, seed = 12)
sd_dyn <- .build_dyn_stan_data(sim2$data, psi1 = ~ 1, col = ~ 1, ext = ~ 1, det = ~ 1,
                               fp = ~ 1, random_recorder = FALSE,
                               priors = fp_priors())$stan_data
sd_dyn$grainsize <- .grainsize(sd_dyn$nsite)
f_dyn <- short(compile(file.path(stan_dir, "fp_occu_dyn.stan")), sd_dyn)
d_dyn <- as_draws_df(f_dyn$draws())
nd <- ndraws(d_dyn)
# the same data with each site-season as a site (site-major) and one species
key <- function(site, season) sprintf("%03d_%02d", site, season)
a <- sim2$data$auto
v <- sim2$data$verified
a$site <- key(a$site, a$season)
v$site <- key(v$site, v$season)
a$species <- "sp1"
v$species <- "sp1"
a$season <- NULL
v$season <- NULL
grid <- expand.grid(season = sim2$data$seasons, site0 = sim2$data$sites$site)
sites <- data.frame(site = key(grid$site0, grid$season))
d2 <- suppressWarnings(fp_data(a, sites, v, species = "species"))
stopifnot(identical(as.character(d2$sites$site), sites$site))
sd_p2 <- .build_ms_stan_data(d2, occ = ~ 1, det = ~ 1, fp = ~ 1, random_recorder = FALSE,
                             priors = fp_priors())$stan_data
sd_p2$nseason <- sd_dyn$nseason
sd_p2$nsite_phys <- sd_dyn$nsite
sd_p2$grainsize <- .grainsize(sd_dyn$nsite)
z0 <- rep(0, nd)
p2 <- data.frame(mu_psi1 = d_dyn[["beta[1]"]], sigma_psi1 = half(nd), `zp[1]` = z0,
                 mu_col = d_dyn[["beta_col[1]"]], sigma_col = half(nd), `zc[1]` = z0,
                 mu_ext = d_dyn[["beta_ext[1]"]], sigma_ext = half(nd), `ze[1]` = z0,
                 `alpha[1]` = d_dyn[["alpha[1]"]], sigma_alpha = half(nd), `za[1]` = z0,
                 mu_gap = d_dyn$fp_gap, sigma_gap = half(nd), `zg[1]` = z0,
                 `u_raw[1]` = d_dyn[["u_raw[1]"]], sigma_u = d_dyn$sigma_u,
                 delta0 = d_dyn$delta0, check.names = FALSE)
gap2 <- max(abs(gq_loglik(sd_p2, p2) - unclass(as_draws_matrix(f_dyn$draws("log_lik")))))
cat("2. one species vs fp_occu_dyn: max |log_lik gap| =", signif(gap2, 3), "\n")
stopifnot(gap1 < 1e-10, gap2 < 1e-10)
