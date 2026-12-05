# the internal dynamic multispecies model (.fp_occu_ms_dyn()): data with
# species and seasons, the order of the units, and the likelihood of
# fp_occu_ms_dyn.stan against fp_occu_ms.stan (one season) and
# fp_occu_dyn.stan (one species)

# a small data set with species and seasons, by hand
ms_dyn_toy <- function() {
  g <- expand.grid(occasion = 1:2, season = c("2024-01-02", "2024-01-01", "2024-01-04"),
                   site = c("b", "a"), sp = c("x", "y"), stringsAsFactors = FALSE)
  g$y <- rep(c(1, 0, 0, 1), length.out = nrow(g))
  ver <- data.frame(site = "a", season = "2024-01-01", occasion = 1, sp = c("x", "y"),
                    y = c(1, 0))
  suppressWarnings(fp_data(g, data.frame(site = c("a", "b"), w = c(0.5, -0.5)), ver,
                           season = "season", species = "sp"))
}

test_that("fp_data() combines species and seasons, and fp_occu_ms() refuses them", {
  d <- ms_dyn_toy()
  expect_s3_class(d, "fp_data")
  expect_equal(d$species_names, c("x", "y"))
  # dates filled in: 1, 2, 3 and 4 January
  expect_length(d$seasons, 4)
  expect_error(fp_occu_ms(d), "seasons")
  expect_error(fp_occu_dyn(d), "several species")
  d_sp <- suppressWarnings(fp_data(d$auto, d$sites, species = "sp"))
  expect_error(crywolf:::.fp_occu_ms_dyn(d_sp), "species and season columns")
  expect_error(fp_occu_mc(list(d, d)), "species and seasons")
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
  i <- match(u$auto$.site_season, u$sites$.site_season)
  expect_equal(u$sites$site[i], u$auto$site)
  expect_equal(as.character(u$sites$season[i]), u$auto$season)
  # known presence only in the verified site-season (a, 1 January) of x
  kp <- u$known_present
  expect_equal(sum(kp), 1)
  expect_equal(unname(kp[u$sites$site == "a" & as.character(u$sites$season) == "2024-01-01", "x"]), 1)
  sl <- crywolf:::.build_ms_dyn_stan_data(d, ~ 1, ~ 1, FALSE, fp_priors())
  sd <- sl$stan_data
  expect_equal(c(sd$nsite, sd$nsite_phys, sd$nseason, sd$nspecies, sd$nunit), c(8, 2, 4, 2, 16))
  expect_equal(sd$grainsize, 1)
})

# log_lik of fp_occu_ms_dyn.stan by standalone generated quantities at the
# given parameter values (a data frame, one row per draw)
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
    m <- suppressWarnings(fp_occu_ms(s$data, occ = ~ 1, det = ~ bio, random_recorder = TRUE,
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
    p$mu_psi1 <- dr[["mu_beta[1]"]]
    p$sigma_psi1 <- dr[["sigma_beta[1]"]]
    set.seed(2)
    p$mu_col <- stats::rnorm(nd)
    p$mu_ext <- stats::rnorm(nd)
    p$sigma_col <- abs(stats::rnorm(nd))
    p$sigma_ext <- abs(stats::rnorm(nd))
    for (k in seq_len(nsp)) {
      p[[sprintf("zp[%d]", k)]] <- dr[[sprintf("zb[1,%d]", k)]]
      p[[sprintf("zc[%d]", k)]] <- stats::rnorm(nd)
      p[[sprintf("ze[%d]", k)]] <- stats::rnorm(nd)
    }
    sd <- crywolf:::.build_ms_dyn_stan_data(d1, ~ bio, ~ 1, TRUE, fp_priors(),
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
  m <- suppressWarnings(fp_occu_dyn(sim$data, psi1 = ~ 1, col = ~ 1, ext = ~ 1, det = ~ 1,
                                    fp = ~ 1, random_recorder = FALSE, chains = 1,
                                    iter_warmup = 100, iter_sampling = 20,
                                    threads_per_chain = 1, seed = 3, refresh = 0,
                                    show_messages = FALSE, sig_figs = 18))
  dr <- posterior::as_draws_df(m$fit$draws())
  nd <- posterior::ndraws(dr)
  one <- sim$data
  one$auto$sp <- "only"
  if (!is.null(one$verified)) one$verified$sp <- "only"
  d1 <- suppressWarnings(fp_data(one$auto, one$sites, one$verified, season = one$season,
                                 species = "sp"))
  sd <- crywolf:::.build_ms_dyn_stan_data(d1, ~ 1, ~ 1, FALSE, fp_priors())$stan_data
  set.seed(2)
  half <- function() abs(stats::rnorm(nd))
  z0 <- rep(0, nd)
  # the species deviations at 0, so the community means are the values of
  # the one species; the sds are then arbitrary
  p <- data.frame(mu_psi1 = dr[["beta[1]"]], sigma_psi1 = half(), `zp[1]` = z0,
                  mu_col = dr[["beta_col[1]"]], sigma_col = half(), `zc[1]` = z0,
                  mu_ext = dr[["beta_ext[1]"]], sigma_ext = half(), `ze[1]` = z0,
                  `alpha[1]` = dr[["alpha[1]"]], sigma_alpha = half(), `za[1]` = z0,
                  mu_gap = dr$fp_gap, sigma_gap = half(), `zg[1]` = z0,
                  delta0 = dr$delta0, check.names = FALSE)
  # the recorder effects, which exist (with one recorder) without random_recorder
  for (v in grep("^(u_raw|sigma_u)(\\[|$)", posterior::variables(dr), value = TRUE)) p[[v]] <- dr[[v]]
  a <- unclass(posterior::as_draws_matrix(m$fit$draws("log_lik")))
  b <- ms_dyn_gq(sd, p)
  expect_lt(max(abs(a - b) / pmax(1, abs(a))), 1e-12)
})

test_that(".fp_occu_ms_dyn() fits and returns its pieces", {
  skip_if_no_cmdstan()
  s <- simulate_fp_ms(nspecies = 3, nsite = 10, nocc = 3, frac_verified = 0.4, nver = 2,
                      seed = 5)
  # two copies of the data as two seasons
  a <- rbind(transform(s$data$auto, season = 1), transform(s$data$auto, season = 2))
  v <- rbind(transform(s$data$verified, season = 1), transform(s$data$verified, season = 2))
  d <- suppressWarnings(fp_data(a, s$data$sites, v, season = "season", species = s$data$species))
  m <- suppressWarnings(crywolf:::.fp_occu_ms_dyn(d, chains = 2, iter_warmup = 100,
                                                  iter_sampling = 50, threads_per_chain = 1,
                                                  seed = 1, refresh = 0, show_messages = FALSE))
  expect_s3_class(m, "fp_occu_ms_dyn")
  expect_equal(m$stan_data$nseason, 2)
  expect_false(m$centered)
  vars <- posterior::variables(m$draws)
  expect_true(all(c("mu_psi1", "mu_col", "mu_ext", "zp[3]", "zc[3]", "ze[3]") %in% vars))
  expect_false(any(grepl("^log_lik", vars)))
  expect_length(m$fit$draws("log_lik", format = "draws_matrix")[1, ], 30)
})
