# Pilot of a site random effect on the verified detection probability
# (roadmap, 01/12/2026), with dev/verified-site-re/fp_occu_ver_re.stan.
#
# Design like the Bocaina data: 6 automated and 6 verified occasions at every
# site, no false positives, psi = 0.5, p11 = 0.5, r11 = 0.5 at the median
# site. Scenarios:
#   - sigma: among-site SD of logit(r11), 0, 1 or 2;
#   - pheno: no detection heterogeneity, but at each occupied site the
#     verified stage (tadpoles) is present in only m_i of the 6 occasions,
#     m_i uniform on 1..6 (closure fails for the verified method).
# Sites: 12, 30 or 100. One dataset per cell; base model and model with the
# site effect. Questions: is sigma_ver recovered with 6 verified occasions
# per site? Does the effect fix the verified PPC and psi? Is it confounded
# with phenology?
#   OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
#     Rscript dev/verified-site-re/pilot.R
mod <- cmdstanr::cmdstan_model("dev/verified-site-re/fp_occu_ver_re.stan", quiet = TRUE)
nocc <- 6

sim <- function(nsite, sigma, pheno, seed) {
  set.seed(seed)
  z <- stats::rbinom(nsite, 1, 0.5)
  y2 <- stats::rbinom(nsite, nocc, 0.5 * z)
  r <- stats::plogis(stats::rnorm(nsite, 0, sigma))
  # occasions with the verified stage present
  m <- if (pheno) sample.int(nocc, nsite, replace = TRUE) else rep(nocc, nsite)
  y1 <- stats::rbinom(nsite, m, r * z)
  list(nsite = nsite, n2 = rep(nocc, nsite), y2 = y2, n1 = rep(nocc, nsite),
       y1 = y1, estimate_fp = 0L)
}

fit_one <- function(d, re, seed) {
  d$estimate_ver_re <- as.integer(re)
  t0 <- Sys.time()
  f <- mod$sample(data = d, seed = seed, chains = 4, parallel_chains = 4,
                  iter_warmup = 1000, iter_sampling = 1000, adapt_delta = 0.95,
                  refresh = 0, show_messages = FALSE)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  vars <- c("psi", "r11", if (re) "sigma_ver[1]")
  s <- posterior::summarise_draws(f$draws(vars), "mean",
                                  ~ stats::quantile(.x, c(0.05, 0.95)), "rhat", "ess_bulk")
  g <- function(v, col) if (v %in% s$variable) s[[col]][s$variable == v] else NA_real_
  ft <- posterior::as_draws_matrix(f$draws(c("ft_obs", "ft_rep")))
  dg <- f$diagnostic_summary(quiet = TRUE)
  all_s <- posterior::summarise_draws(f$draws(c("beta0", "alpha", "delta0",
                                                if (re) "sigma_ver")), "rhat", "ess_bulk")
  data.frame(psi = g("psi", "mean"), psi_lo = g("psi", "5%"), psi_hi = g("psi", "95%"),
             r11 = g("r11", "mean"),
             sigma = g("sigma_ver[1]", "mean"), sigma_lo = g("sigma_ver[1]", "5%"),
             sigma_hi = g("sigma_ver[1]", "95%"),
             p_B = mean(ft[, "ft_rep"] >= ft[, "ft_obs"]),
             max_rhat = max(all_s$rhat), min_ess = min(all_s$ess_bulk),
             divergent = sum(dg$num_divergent), secs = secs)
}

cells <- expand.grid(nsite = c(12, 30, 100),
                     scen = c("sigma0", "sigma1", "sigma2", "pheno"),
                     stringsAsFactors = FALSE)
res <- do.call(rbind, lapply(seq_len(nrow(cells)), function(k) {
  cl <- cells[k, ]
  sigma <- switch(cl$scen, sigma0 = 0, sigma1 = 1, sigma2 = 2, pheno = 0)
  d <- sim(cl$nsite, sigma, cl$scen == "pheno", seed = 100 + k)
  out <- rbind(cbind(cl, model = "base", fit_one(d, FALSE, 100 + k)),
               cbind(cl, model = "ver_re", fit_one(d, TRUE, 100 + k)))
  cat(format(Sys.time()), cl$scen, cl$nsite, "\n")
  out
}))
print(res, digits = 2, row.names = FALSE)
saveRDS(res, "dev/verified-site-re/pilot.rds")
