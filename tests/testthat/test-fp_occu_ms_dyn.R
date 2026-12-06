# the dynamic multispecies model (fp_occu_ms_dyn()): data with species and
# seasons, the order of the units, the designs of psi1, col and ext, the
# likelihood of fp_occu_ms_dyn.stan against fp_occu_ms.stan (one season) and
# fp_occu_dyn.stan (one species), and the outputs of a fit

# a small data set with species and seasons, by hand
ms_dyn_toy <- function(season_covs = NULL) {
  g <- expand.grid(occasion = 1:2, season = c("2024-01-02", "2024-01-01", "2024-01-04"),
                   site = c("b", "a"), sp = c("x", "y"), stringsAsFactors = FALSE)
  g$y <- rep(c(1, 0, 0, 1), length.out = nrow(g))
  ver <- data.frame(site = "a", season = "2024-01-01", occasion = 1, sp = c("x", "y"),
                    y = c(1, 0))
  suppressWarnings(fp_data(g, data.frame(site = c("a", "b"), w = c(0.5, -0.5)), ver,
                           season = "season", species = "sp", season_covs = season_covs))
}

test_that("fp_data() combines species and seasons, and the other models refuse them", {
  d <- ms_dyn_toy()
  expect_s3_class(d, "fp_data")
  expect_equal(d$species_names, c("x", "y"))
  # dates filled in: 1, 2, 3 and 4 January
  expect_length(d$seasons, 4)
  expect_error(fp_occu_ms(d), "fp_occu_ms_dyn")
  expect_error(fp_occu_dyn(d), "fp_occu_ms_dyn")
  d_sp <- suppressWarnings(fp_data(d$auto, d$sites, species = "sp"))
  expect_error(fp_occu_ms_dyn(d_sp), "species and season columns")
  expect_error(fp_occu_mc(list(d, d)), "species and seasons")
  expect_error(fp_occu_ms_dyn(d, markov = 2), "not available")
  expect_error(fp_occu_ms_dyn(d, by_species = "occ"), "`by_species`")
  expect_error(fp_occu_ms_dyn(d, fp_group = "nope"), "column of the sites")
  expect_error(fp_occu_ms_dyn(d, random_fp = TRUE, fp = NULL), "false-positive process")
  d_nov <- suppressWarnings(fp_data(d$auto, d$sites, season = "season", species = "sp"))
  expect_error(fp_occu_ms_dyn(d_nov, random_ver = TRUE), "needs verified")
  expect_error(fp_occu_ms_dyn(d, centered = "yes"), "TRUE, FALSE")
})

test_that("centered = \"auto\" counts site-seasons for centered and sites for centered_occ", {
  # the rule runs before the sampler checks, so chains = 0 stops the call
  # after the message, without CmdStan
  auto_msg <- function(nsite, nseason) {
    s <- simulate_fp_ms_dyn(nspecies = 20, nsite = nsite, nseason = nseason, nocc = 2,
                            seed = 1)
    expect_message(expect_error(suppressWarnings(fp_occu_ms_dyn(s$data, chains = 0)),
                                "`chains`"),
                   paste0("centered = ", nsite * nseason >= 100, ", centered_occ = ",
                          nsite >= 100))
  }
  auto_msg(80, 5)
  auto_msg(100, 2)
  auto_msg(40, 2)
})

test_that("site-season units are site-major, with the seasons in order", {
  d <- ms_dyn_toy()
  md <- crywolf:::.ms_dyn_data(d)
  expect_equal(c(md$nsite, md$nseason), c(2, 4))
  u <- md$data
  # sites in the order of d$sites (a, b), each with its four seasons, the
  # site covariate copied to every season
  expect_equal(u$sites$site, rep(c("a", "b"), each = 4))
  expect_equal(as.character(u$sites$season), rep(as.character(d$seasons), 2))
  expect_equal(u$sites$w, rep(c(0.5, -0.5), each = 4))
  # every automated row lands in the site-season of its site and season
  i <- match(u$auto$.unit, u$sites$.unit)
  expect_equal(u$sites$site[i], u$auto$site)
  expect_equal(as.character(u$sites$season[i]), u$auto$season)
  # known presence only in the verified site-season (a, 1 January) of x
  kp <- u$known_present
  expect_equal(sum(kp), 1)
  expect_equal(unname(kp[u$sites$site == "a" & as.character(u$sites$season) == "2024-01-01", "x"]), 1)
  sl <- crywolf:::.build_ms_dyn_stan_data(d, ~ 1, ~ 1, ~ 1, ~ 1, ~ 1, FALSE, fp_priors())
  sd <- sl$stan_data
  expect_equal(c(sd$nsite, sd$nsite_phys, sd$nseason, sd$nspecies, sd$nunit), c(8, 2, 4, 2, 16))
  expect_equal(sd$grainsize, 1)
  expect_equal(c(sd$Kpsi1, sd$Kcol, sd$Kext), c(1, 1, 1))
  expect_equal(dim(sd$Xpsi1), c(2, 1))
  # rows of season 1 are unused (zero) in the transition designs
  expect_equal(sd$Xcol[, 1], rep(c(0, 1, 1, 1), 2))
})

test_that("psi1, col and ext take site and season covariates", {
  sc <- data.frame(season = c("2024-01-01", "2024-01-02", "2024-01-03", "2024-01-04"),
                   rain = c(0.1, 0.2, 0.3, 0.4))
  d <- ms_dyn_toy(sc)
  sl <- crywolf:::.build_ms_dyn_stan_data(d, ~ w, ~ rain, ~ w + rain, ~ 1, ~ 1, FALSE,
                                          fp_priors())
  sd <- sl$stan_data
  expect_equal(c(sd$Kpsi1, sd$Kcol, sd$Kext), c(2, 2, 3))
  # psi1 by site (a, b); col and ext by site-season, rows of season 1 at 0
  expect_equal(sd$Xpsi1[, 2], c(0.5, -0.5))
  expect_equal(sd$Xcol[, 2], rep(c(0, 0.2, 0.3, 0.4), 2))
  expect_equal(sd$Xext[, 2], c(0, 0.5, 0.5, 0.5, 0, -0.5, -0.5, -0.5))
  expect_equal(sl$design$col_names, c("(Intercept)", "rain"))
  expect_error(crywolf:::.build_ms_dyn_stan_data(d, ~ w - 1, ~ 1, ~ 1, ~ 1, ~ 1, FALSE,
                                                 fp_priors()), "intercept")
  # one season: col and ext cannot have covariates
  one <- suppressWarnings(fp_data(d$auto[d$auto$season == "2024-01-01", ], d$sites,
                                  d$verified, season = "season", species = "sp"))
  expect_error(crywolf:::.build_ms_dyn_stan_data(one, ~ 1, ~ w, ~ 1, ~ 1, ~ 1, FALSE,
                                                 fp_priors()), "one season")
})

# log_lik of fp_occu_ms_dyn.stan by standalone generated quantities at the
# given parameter values (a data frame, one row per draw, matrix columns in
# column-major order)
ms_dyn_gq <- function(stan_data, pars) {
  mod <- crywolf:::.compile_model("fp_occu_ms_dyn")
  base <- sub("\\[.*", "", names(pars))
  # standalone generated quantities need the parameters in declaration order
  cols <- unlist(lapply(crywolf:::.stan_parameters("fp_occu_ms_dyn"),
                        function(p) names(pars)[base == p]))
  out <- tempfile("gq")
  dir.create(out)
  gq <- mod$generate_quantities(
    fitted_params = posterior::as_draws_matrix(posterior::as_draws_df(pars[, cols])),
    data = stan_data, seed = 1, threads_per_chain = 1, sig_figs = 18, output_dir = out)
  unclass(posterior::as_draws_matrix(gq$draws("log_lik")))
}

test_that("with one season the likelihood equals that of fp_occu_ms()", {
  skip_if_no_cmdstan()
  s <- simulate_fp_ms(nspecies = 4, nsite = 12, nocc = 4, frac_verified = 0.4, nver = 2,
                      seed = 11)
  one <- s$data
  one$auto$season <- 1
  one$verified$season <- 1
  d1 <- suppressWarnings(fp_data(one$auto, one$sites, one$verified, recorder = one$recorder,
                                 season = "season", species = one$species))
  for (centered in c(FALSE, TRUE)) {
    m <- suppressWarnings(fp_occu_ms(s$data, occ = ~ x, det = ~ bio, random_recorder = TRUE,
                                     centered = centered, centered_occ = centered,
                                     chains = 1, iter_warmup = 100, iter_sampling = 20,
                                     threads_per_chain = 1, seed = 3, refresh = 0,
                                     show_messages = FALSE, sig_figs = 18))
    dr <- posterior::as_draws_df(m$fit$draws())
    pars <- crywolf:::.stan_parameters("fp_occu_ms")
    keep <- sub("\\[.*", "", posterior::variables(dr)) %in% setdiff(pars, c("mu_beta", "sigma_beta", "zb"))
    p <- as.data.frame(dr)[, posterior::variables(dr)[keep], drop = FALSE]
    nd <- nrow(p)
    nsp <- length(s$data$species_names)
    # psi1 takes the occupancy of fp_occu_ms(); colonization and extinction
    # are arbitrary, since they do not enter with one season
    set.seed(2)
    for (k in 1:2) {
      p[[sprintf("mu_psi1[%d]", k)]] <- dr[[sprintf("mu_beta[%d]", k)]]
      p[[sprintf("sigma_psi1[%d]", k)]] <- dr[[sprintf("sigma_beta[%d]", k)]]
    }
    p$`mu_col[1]` <- stats::rnorm(nd)
    p$`mu_ext[1]` <- stats::rnorm(nd)
    p$`sigma_col[1]` <- abs(stats::rnorm(nd))
    p$`sigma_ext[1]` <- abs(stats::rnorm(nd))
    for (sp in seq_len(nsp)) {
      for (k in 1:2) p[[sprintf("zp[%d,%d]", k, sp)]] <- dr[[sprintf("zb[%d,%d]", k, sp)]]
      p[[sprintf("zc[1,%d]", sp)]] <- stats::rnorm(nd)
      p[[sprintf("ze[1,%d]", sp)]] <- stats::rnorm(nd)
    }
    sd <- crywolf:::.build_ms_dyn_stan_data(d1, ~ x, ~ 1, ~ 1, ~ bio, ~ 1, TRUE, fp_priors(),
                                            centered = centered, centered_occ = centered)$stan_data
    a <- unclass(posterior::as_draws_matrix(m$fit$draws("log_lik")))
    b <- ms_dyn_gq(sd, p)
    expect_lt(max(abs(a - b) / pmax(1, abs(a))), 1e-12,
              label = paste("centered =", centered, "relative difference vs fp_occu_ms"))
  }
})

test_that("with one species the likelihood equals that of fp_occu_dyn()", {
  skip_if_no_cmdstan()
  sim <- simulate_fp_dyn(nsite = 20, nseason = 4, nocc = 4, frac_verified = 0.3, seed = 12)
  m <- suppressWarnings(fp_occu_dyn(sim$data, psi1 = ~ x, col = ~ rain, ext = ~ x + rain,
                                    det = ~ 1, fp = ~ 1, random_recorder = FALSE, chains = 1,
                                    iter_warmup = 100, iter_sampling = 20,
                                    threads_per_chain = 1, seed = 3, refresh = 0,
                                    show_messages = FALSE, sig_figs = 18))
  dr <- posterior::as_draws_df(m$fit$draws())
  nd <- posterior::ndraws(dr)
  one <- sim$data
  one$auto$sp <- "only"
  if (!is.null(one$verified)) one$verified$sp <- "only"
  d1 <- suppressWarnings(fp_data(one$auto, one$sites, one$verified, season = one$season,
                                 season_covs = one$season_covs, species = "sp"))
  sd <- crywolf:::.build_ms_dyn_stan_data(d1, ~ x, ~ rain, ~ x + rain, ~ 1, ~ 1, FALSE,
                                          fp_priors())$stan_data
  set.seed(2)
  half <- function() abs(stats::rnorm(nd))
  z0 <- rep(0, nd)
  # the species deviations at 0, so the community means are the values of
  # the one species; the sds are then arbitrary
  p <- data.frame(row.names = seq_len(nd))
  for (proc in list(c("psi1", "zp", "beta", 2), c("col", "zc", "beta_col", 2),
                    c("ext", "ze", "beta_ext", 3))) {
    for (k in seq_len(as.integer(proc[4]))) {
      p[[sprintf("mu_%s[%d]", proc[1], k)]] <- dr[[sprintf("%s[%d]", proc[3], k)]]
      p[[sprintf("sigma_%s[%d]", proc[1], k)]] <- half()
      p[[sprintf("%s[%d,1]", proc[2], k)]] <- z0
    }
  }
  p <- cbind(p, data.frame(`alpha[1]` = dr[["alpha[1]"]], sigma_alpha = half(), `za[1]` = z0,
                           mu_gap = dr$fp_gap, sigma_gap = half(), `zg[1]` = z0,
                           delta0 = dr$delta0, check.names = FALSE))
  # the recorder effects, which exist (with one recorder) without random_recorder
  for (v in grep("^(u_raw|sigma_u)(\\[|$)", posterior::variables(dr), value = TRUE)) p[[v]] <- dr[[v]]
  a <- unclass(posterior::as_draws_matrix(m$fit$draws("log_lik")))
  b <- ms_dyn_gq(sd, p)
  expect_lt(max(abs(a - b) / pmax(1, abs(a))), 1e-12)
})

test_that("with one species, site effects and confirmation equal fp_occu_dyn()", {
  skip_if_no_cmdstan()
  # the observation-confirmation design and a site effect on logit(p10),
  # which belongs to the site and is shared by its seasons in both models
  sim <- simulate_fp_dyn(nsite = 16, nseason = 3, nocc = 4, frac_verified = 0,
                         frac_confirmed = 0.4, seed = 13)
  m <- suppressWarnings(fp_occu_dyn(sim$data, psi1 = ~ x, col = ~ 1, ext = ~ 1,
                                    random_recorder = FALSE, random_fp = TRUE, chains = 1,
                                    iter_warmup = 100, iter_sampling = 20,
                                    threads_per_chain = 1, seed = 3, refresh = 0,
                                    show_messages = FALSE, sig_figs = 18))
  expect_equal(m$stan_data$obs_confirm, 1)
  dr <- posterior::as_draws_df(m$fit$draws())
  nd <- posterior::ndraws(dr)
  one <- sim$data
  one$auto$sp <- "only"
  d1 <- suppressWarnings(fp_data(one$auto, one$sites, season = one$season,
                                 season_covs = one$season_covs, species = "sp",
                                 confirmed = one$confirmed))
  sd <- crywolf:::.build_ms_dyn_stan_data(d1, ~ x, ~ 1, ~ 1, ~ 1, ~ 1, FALSE, fp_priors(),
                                          random_fp = TRUE)$stan_data
  expect_equal(sd$obs_confirm, 1)
  set.seed(2)
  half <- function() abs(stats::rnorm(nd))
  z0 <- rep(0, nd)
  p <- data.frame(row.names = seq_len(nd))
  for (proc in list(c("psi1", "zp", "beta", 2), c("col", "zc", "beta_col", 1),
                    c("ext", "ze", "beta_ext", 1))) {
    for (k in seq_len(as.integer(proc[4]))) {
      p[[sprintf("mu_%s[%d]", proc[1], k)]] <- dr[[sprintf("%s[%d]", proc[3], k)]]
      p[[sprintf("sigma_%s[%d]", proc[1], k)]] <- half()
      p[[sprintf("%s[%d,1]", proc[2], k)]] <- z0
    }
  }
  p <- cbind(p, data.frame(`alpha[1]` = dr[["alpha[1]"]], sigma_alpha = half(), `za[1]` = z0,
                           mu_gap = dr$fp_gap, sigma_gap = half(), `zg[1]` = z0,
                           delta0 = dr$delta0, `sigma_t[1]` = dr[["sigma_fp[1]"]],
                           check.names = FALSE))
  # one species: the site x species effects are the site effects
  for (i in seq_len(16)) p[[sprintf("t_raw[%d]", i)]] <- dr[[sprintf("e_raw[%d]", i)]]
  for (v in grep("^(u_raw|sigma_u)(\\[|$)", posterior::variables(dr), value = TRUE)) p[[v]] <- dr[[v]]
  a <- unclass(posterior::as_draws_matrix(m$fit$draws("log_lik")))
  b <- ms_dyn_gq(sd, p)
  expect_lt(max(abs(a - b) / pmax(1, abs(a))), 1e-12)
})

# the log-likelihood of each site and species in R, from the parameters of
# each species (.ms_dyn_species()), against the log_lik of the fit
expect_ms_dyn_loglik <- function(m) {
  sp <- crywolf:::.ms_dyn_species(m, NULL)
  r <- vapply(sp, function(x) crywolf:::.dyn_loglik(x$stan_data, x$pars),
              matrix(0, posterior::ndraws(m$draws), m$stan_data$nsite_phys))
  a <- unclass(posterior::as_draws_matrix(m$fit$draws("log_lik")))
  b <- matrix(aperm(r, c(1, 3, 2)), nrow(a))
  expect_lt(max(abs(a - b) / pmax(1, abs(a))), 1e-10)
}

test_that("fp_occu_ms_dyn() fits and returns readable outputs", {
  skip_if_no_cmdstan()
  s <- simulate_fp_ms(nspecies = 3, nsite = 10, nocc = 3, frac_verified = 0.4, nver = 2,
                      seed = 5)
  # two copies of the data as two seasons
  a <- rbind(transform(s$data$auto, season = 1), transform(s$data$auto, season = 2))
  v <- rbind(transform(s$data$verified, season = 1), transform(s$data$verified, season = 2))
  d <- suppressWarnings(fp_data(a, s$data$sites, v, recorder = s$data$recorder,
                                season = "season", species = s$data$species))
  expect_message(
    m <- suppressWarnings(fp_occu_ms_dyn(d, psi1 = ~ x, col = ~ x, chains = 2,
                                         iter_warmup = 100, iter_sampling = 50,
                                         threads_per_chain = 1, seed = 1, refresh = 0,
                                         show_messages = FALSE, sig_figs = 18)),
    "centered = FALSE")
  expect_s3_class(m, "fp_occu_ms_dyn")
  expect_equal(m$stan_data$nseason, 2)
  expect_false(m$centered)
  vars <- posterior::variables(as_draws_df(m))
  sp <- s$data$species_names
  expect_true(all(c("psi1_(Intercept)", "psi1_x", "sd_psi1_x", "col_x", "sd_col_x",
                    "ext_(Intercept)", "sd_ext_(Intercept)", "det_(Intercept)",
                    "sd_det_(Intercept)", "fp_gap", "p11_ref",
                    sprintf("psi1_x[%s]", sp), sprintf("ext_(Intercept)[%s]", sp),
                    sprintf("p10_ref[%s]", sp)) %in% vars))
  expect_false(any(grepl("^(occ_|sd_occ_|zp|beta_)", vars)))
  # the species values are the community mean plus sd times the deviation
  dr <- posterior::as_draws_df(m$fit$draws())
  expect_equal(as.vector(as_draws_df(m)[[sprintf("psi1_x[%s]", sp[2])]]),
               as.vector(dr[["mu_psi1[2]"]] + dr[["sigma_psi1[2]"]] * dr[["zp[2,2]"]]),
               tolerance = 1e-5)  # the draws are read from CSV with 6 significant digits
  expect_length(m$fit$draws("log_lik", format = "draws_matrix")[1, ], 30)
  out <- capture.output(print(m))
  expect_true(any(grepl("initial occupancy: ~x by species", out, fixed = TRUE)))
  expect_false(any(grepl("[", out[grepl("^ *psi1_", out)], fixed = TRUE)))
  expect_s3_class(summary(m), "summary.fp_occu")
  expect_true(all(vars %in% summary(m)$table$variable))
  # given its parameters, each species is an fp_occu_dyn() model of its rows
  # (with the recorder effects of this fit): the log-likelihoods of the
  # species, by the forward algorithm in R, are the log_lik of the site x
  # species chains (species fastest)
  expect_true(m$random_recorder)
  expect_ms_dyn_loglik(m)
})

test_that("simulate_fp_ms_dyn() returns data and truth in the shape of the model", {
  s <- simulate_fp_ms_dyn(nspecies = 3, nsite = 12, nseason = 4, nocc = 2, seed = 1)
  expect_s3_class(s, "fp_sim_ms_dyn")
  d <- s$data
  expect_equal(d$species_names, c("sp1", "sp2", "sp3"))
  expect_length(d$seasons, 4)
  expect_equal(nrow(d$auto), 12 * 4 * 2 * 3)
  expect_equal(dim(s$truth$z), c(12, 4, 3))
  # a verified detection only where the species is present
  v <- d$verified[d$verified$y == 1, ]
  expect_true(all(s$truth$z[cbind(v$site, v$season, match(v$species, d$species_names))] == 1))
  # the names of the truth are those of the output of fp_occu_ms_dyn()
  expect_true(all(c("psi1_x", "sd_psi1_x", "col_rain", "ext_(Intercept)",
                    "sd_ext_(Intercept)", "fp_gap", "col_rain[sp2]",
                    "det_(Intercept)[sp3]", "p10_ref[sp1]") %in% names(s$truth$pars)))
  expect_equal(unname(s$truth$p10_bar), unname(s$truth$pars[sprintf("p10_ref[sp%d]", 1:3)]))
  # with no spread among species, every species has the community values
  s0 <- simulate_fp_ms_dyn(nspecies = 2, nsite = 5, nseason = 2, sd_psi1 = 0, sd_col = 0,
                           sd_ext = 0, sd_b = 0, sd_p11 = 0, sd_gap = 0, seed = 1)
  expect_equal(unname(s0$truth$pars[c("psi1_x[sp1]", "psi1_x[sp2]")]), c(0, 0))
  expect_output(print(s), "3 species at 12 sites over 4 seasons")
  # ten species or more keep the order of the truth in the data
  s12 <- simulate_fp_ms_dyn(nspecies = 12, nsite = 4, nseason = 2, nocc = 1, seed = 1)
  expect_equal(s12$data$species_names, sprintf("sp%d", 1:12))
  expect_equal(dimnames(s12$truth$z)[[3]], s12$data$species_names)
  # the observation options: names of the output of fp_occu_ms_dyn() with
  # det = ~ x, fp = ~ x, by_species, fp_group, random_fp and random_ver
  so <- simulate_fp_ms_dyn(nspecies = 3, nsite = 30, nseason = 3, nocc = 3,
                           frac_verified = 0.5, b_det = 0.5, sd_b_det = 0.3, b_fp = -0.5,
                           sd_b_fp = 0.3, sd_ver = 0.5, ngroup = 5, sd_fp_group = 0.5,
                           sd_fp_site = 0.5, sd_ver_site = 1, seed = 3)
  expect_true(all(c("det_x", "sd_det_x", "fp_x", "sd_fp_x", "sd_verified_(Intercept)",
                    "sd_fp_group", "sd_fp_site", "sd_verified_site", "det_x[sp2]",
                    "fp_x[sp3]", "verified_(Intercept)[sp1]", "p_verified[sp1]") %in%
                    names(so$truth$pars)))
  expect_equal(unname(so$truth$pars[sprintf("p_verified[sp%d]", 1:3)]),
               unname(plogis(so$truth$pars[sprintf("verified_(Intercept)[sp%d]", 1:3)])))
  expect_setequal(unique(so$data$sites$group), 1:5)
  vo <- so$data$verified[so$data$verified$y == 1, ]
  expect_true(all(so$truth$z[cbind(vo$site, vo$season, as.integer(vo$species))] == 1))
  # options off: none of their names
  expect_false(any(grepl("^(det_x|fp_x|sd_fp_|sd_verified)", names(s$truth$pars))))
  # the observation-confirmation design
  sc <- simulate_fp_ms_dyn(nspecies = 2, nsite = 10, nseason = 2, frac_verified = 0,
                           frac_confirmed = 0.5, seed = 1)
  expect_equal(sc$data$confirmed, c("n_true", "n_false"))
  expect_true(all(is.na(sc$data$auto$n_true) == is.na(sc$data$auto$n_false)))
  ac <- sc$data$auto[which(sc$data$auto$n_true > 0), ]
  expect_true(all(sc$truth$z[cbind(ac$site, ac$season, as.integer(ac$species))] == 1))
  expect_false("verified_(Intercept)" %in% names(sc$truth$pars))
  # a rare first species
  sr <- simulate_fp_ms_dyn(nspecies = 3, nsite = 10, nseason = 2, psi1_rare = 0.05,
                           col_rare = 0.02, seed = 1)
  expect_equal(unname(sr$truth$pars[c("psi1_(Intercept)[sp1]", "col_(Intercept)[sp1]")]),
               qlogis(c(0.05, 0.02)))
  expect_error(simulate_fp_ms_dyn(sd_fp_group = 1), "needs `ngroup`")
  expect_error(simulate_fp_ms_dyn(sd_ver = 1, frac_verified = 0), "need verified")
  expect_error(simulate_fp_ms_dyn(nseason = 1), "nseason >= 2")
  expect_error(simulate_fp_ms_dyn(p10 = 0.6, p11 = 0.5), "p10 < p11")
  expect_error(simulate_fp_ms_dyn(nsite = NA), "single finite")
})

test_that("fp_sites(), fp_richness(), fp_ppc() and simulate() work species by species", {
  skip_if_no_cmdstan()
  s <- simulate_fp_ms_dyn(nspecies = 3, nsite = 15, nseason = 3, nocc = 3, seed = 2)
  m <- suppressMessages(suppressWarnings(
    fp_occu_ms_dyn(s$data, psi1 = ~ x, col = ~ rain, ext = ~ x, chains = 2,
                   iter_warmup = 150, iter_sampling = 50, threads_per_chain = 1, seed = 1,
                   refresh = 0, show_messages = FALSE, sig_figs = 18)))
  expect_true(all(names(s$truth$pars) %in% posterior::variables(as_draws_df(m))))
  expect_ms_dyn_loglik(m)
  sp <- s$data$species_names

  # fp_sites(): site by site, seasons in order, species in the order of the model
  fs <- fp_sites(m, ndraws = 40, seed = 1)
  expect_s3_class(fs, "fp_sites")
  expect_equal(nrow(fs), 15 * 3 * 3)
  expect_equal(fs$species, rep(sp, 15 * 3))
  expect_equal(fs$season, rep(rep(1:3, each = 3), 15))
  expect_equal(fs$site, rep(1:15, each = 9))
  expect_true(all(fs$occupied[fs$verified] == 1))
  expect_true(all(fs$psi >= 0 & fs$psi <= 1 & fs$occupied >= 0 & fs$occupied <= 1))
  # detections of each site, season and species, from the data
  a <- s$data$auto
  n <- stats::aggregate(y ~ site + season + species, a, sum)
  i <- match(paste(fs$site, fs$season, fs$species), paste(n$site, n$season, n$species))
  expect_equal(fs$detections, n$y[i])
  # same seed, same table
  expect_equal(fs, fp_sites(m, ndraws = 40, seed = 1))

  # fp_richness(): one row per site-season; the species of fp_sites() summed
  fr <- fp_richness(m, ndraws = 40, seed = 1)
  expect_equal(nrow(fr), 15 * 3)
  expect_equal(fr$season, rep(1:3, 15))
  expect_true(all(fr$richness >= fr$verified & fr$richness <= 3))
  expect_true(all(fr$verified <= fr$richness_lower & fr$richness_lower <= fr$richness_upper &
                    fr$richness_upper <= 3))
  expect_equal(fr$verified, as.vector(tapply(fs$verified, rep(seq_len(45), each = 3), sum)))
  expect_equal(fr$detected, as.vector(tapply(fs$detections > 0, rep(seq_len(45), each = 3), sum)))
  expect_equal(fr$richness_psi, as.vector(tapply(fs$psi, rep(seq_len(45), each = 3), sum)),
               tolerance = 1e-12)

  # fp_ppc(): columns are site-season x species
  pp <- fp_ppc(m, ndraws = 30, seed = 1)
  expect_s3_class(pp, "fp_ppc")
  expect_equal(ncol(pp$yrep), 15 * 3 * 3)
  expect_equal(length(pp$season), ncol(pp$yrep))
  expect_equal(names(pp$p_species), sp)
  expect_output(print(pp), "site-season x species")
  expect_s3_class(fp_ppc(m, method = "verified", ndraws = 30, seed = 1), "fp_ppc")

  # simulate(): the structure of the data, states for every species and season
  new <- simulate(m, nsim = 2, seed = 1)
  expect_length(new, 2)
  d1 <- new[[1]]$data
  expect_equal(d1$species_names, sp)
  expect_equal(nrow(d1$auto), nrow(s$data$auto))
  expect_equal(nrow(d1$verified), nrow(s$data$verified))
  expect_equal(dim(new[[1]]$truth$z), c(15, 3, 3))
  expect_equal(dim(new[[1]]$truth$p10_site), c(45, 3))
  expect_true(all(c("psi1_x[sp1]", "col_rain[sp3]", "ext_(Intercept)[sp2]") %in%
                    names(new[[1]]$truth$pars)))
  v <- d1$verified[d1$verified$y == 1, ]
  expect_true(all(new[[1]]$truth$z[cbind(v$site, v$season, match(v$species, sp))] == 1))
  post <- simulate(m, nsim = 1, seed = 1, truth = "posterior")
  expect_equal(dim(post[[1]]$truth$z), c(15, 3, 3))
})

test_that("the observation options of fp_occu_ms() fit, with effects shared by seasons", {
  skip_if_no_cmdstan()
  s <- simulate_fp_ms_dyn(nspecies = 3, nsite = 16, nseason = 3, nocc = 3,
                          frac_verified = 0.5, nver = 3, b_fp = -0.5, sd_b_fp = 0.3,
                          sd_ver = 0.5, ngroup = 4, sd_fp_group = 0.5, sd_fp_site = 0.5,
                          sd_ver_site = 1, seed = 4)
  d <- s$data
  # groups of four sites, for fp_group, in the order of the sites
  d$sites$block <- rep(c("a", "b", "c", "d"), each = 4)
  m <- suppressMessages(suppressWarnings(
    fp_occu_ms_dyn(d, psi1 = ~ x, col = ~ rain, ext = ~ x, ver = ~ x,
                   by_species = c("ver", "fp"), fp = ~ x,
                   random_fp = TRUE, fp_group = "block", random_ver = TRUE, chains = 2,
                   iter_warmup = 150, iter_sampling = 50, threads_per_chain = 1, seed = 1,
                   refresh = 0, show_messages = FALSE, sig_figs = 18)))
  sd <- m$stan_data
  expect_equal(c(sd$by_ver, sd$by_fp, sd$estimate_fp_group, sd$estimate_fp_re,
                 sd$estimate_ver_re), rep(1L, 5))
  # the groups of the site-seasons are those of their sites
  expect_equal(sd$group_site, rep(rep(1:4, each = 4), each = 3))
  # one effect per site and species, not per site-season
  expect_length(m$fit$draws("t_raw", format = "draws_matrix")[1, ], 16 * 3)
  expect_length(m$fit$draws("w_raw", format = "draws_matrix")[1, ], 16 * 3)
  vars <- posterior::variables(as_draws_df(m))
  sp <- d$species_names
  # the truth of the simulator has the names of the output
  expect_true(all(names(s$truth$pars) %in% vars))
  expect_true(all(c("sd_fp_group", "sd_fp_site", "sd_verified_site", "verified_x",
                    "sd_verified_(Intercept)", sprintf("p_verified[%s]", sp),
                    "sd_fp_x", sprintf("fp_x[%s]", sp)) %in% vars))
  # short chains: posterior caps the ESS of some summaries, with a warning
  out <- capture.output(suppressWarnings(print(m)))
  expect_true(any(grepl("(gap and slopes by species) + (1 | block:species) + (1 | site:species)",
                        out, fixed = TRUE)))
  expect_true(any(grepl("verified:          ~x (intercept by species) + (1 | site:species)",
                        out, fixed = TRUE)))
  expect_equal(m$fp_group, "block")
  expect_true(m$random_fp && m$random_ver)
  # the species of the outputs carry the effects of their sites to every season
  expect_ms_dyn_loglik(m)
  fs <- fp_sites(m, ndraws = 20, seed = 1)
  expect_equal(nrow(fs), 16 * 3 * 3)
  expect_s3_class(fp_ppc(m, method = "verified", ndraws = 20, seed = 1), "fp_ppc")
  new <- simulate(m, nsim = 1, seed = 1)
  expect_equal(nrow(new[[1]]$data$verified), nrow(d$verified))
  expect_equal(dim(new[[1]]$truth$z), c(16, 3, 3))
})

test_that("fp_occu_ms_dyn() fits the observation-confirmation design", {
  skip_if_no_cmdstan()
  s <- simulate_fp_ms_dyn(nspecies = 2, nsite = 12, nseason = 3, nocc = 4,
                          frac_verified = 0, frac_confirmed = 0.4, seed = 21)
  d <- s$data
  m <- suppressMessages(suppressWarnings(
    fp_occu_ms_dyn(d, psi1 = ~ x, col = ~ rain, ext = ~ x, random_recorder = FALSE,
                   chains = 2, iter_warmup = 150,
                   iter_sampling = 50, threads_per_chain = 1, seed = 1, refresh = 0,
                   show_messages = FALSE, sig_figs = 18)))
  expect_equal(m$stan_data$obs_confirm, 1)
  # delta0 has only its prior here, and its ESS is capped with a warning
  expect_output(suppressWarnings(print(m)), "observation-confirmation design")
  expect_ms_dyn_loglik(m)
  fr <- fp_richness(m, ndraws = 20, seed = 1)
  expect_equal(nrow(fr), 12 * 3)
  new <- simulate(m, nsim = 1, seed = 1)
  expect_equal(new[[1]]$data$confirmed, d$confirmed)
  expect_true(all(names(s$truth$pars) %in% posterior::variables(as_draws_df(m))))
})
