# Pilot of the multispecies version of the site effect on the verified
# detection probability (README.md), with
# dev/verified-site-re/fp_occu_ms_ver_re.stan.
#
# Size of the Bocaina data: 16 species x 12 sites, 6 automated and 6 verified
# occasions per site, no false positives. Species vary: logit(psi_s) ~
# Normal(0, 1), logit(p11_s) ~ Normal(0, 0.5), logit of the median r11_s ~
# Normal(0, 0.5). Scenarios:
#   - sigma0, sigma1, sigma2: SD of the site x species effect on logit(r11),
#     0, 1 or 2;
#   - pheno: no detection heterogeneity; in each occupied cell the verified
#     stage is present in all 6 occasions or in only 1, probability 0.5 each.
# REPS datasets per scenario (default 5), each fitted with and without the
# effect. Questions: is the shared SD recovered with 192 cells? Does the
# effect fix the verified PPC, overall and per species? Does it change psi_s?
#   OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
#     WORKERS=10 Rscript dev/verified-site-re/pilot_ms.R
# SMOKE=1: one dataset, short chains, timing only.
smoke <- nzchar(Sys.getenv("SMOKE"))
workers <- as.integer(Sys.getenv("WORKERS", "10"))
reps <- if (smoke) 1L else as.integer(Sys.getenv("REPS", "5"))
mod <- cmdstanr::cmdstan_model("dev/verified-site-re/fp_occu_ms_ver_re.stan", quiet = TRUE)
nsp <- 16
nsite <- 12
nocc <- 6

sim <- function(sigma, pheno, seed) {
  set.seed(seed)
  psi <- stats::plogis(stats::rnorm(nsp, 0, 1))
  p11 <- stats::plogis(stats::rnorm(nsp, 0, 0.5))
  lr <- stats::rnorm(nsp, 0, 0.5)
  z <- matrix(stats::rbinom(nsp * nsite, 1, psi), nsp, nsite)
  y2 <- matrix(stats::rbinom(nsp * nsite, nocc, p11 * z), nsp, nsite)
  r <- stats::plogis(lr + matrix(stats::rnorm(nsp * nsite, 0, sigma), nsp, nsite))
  m <- if (pheno) ifelse(stats::runif(nsp * nsite) < 0.5, nocc, 1L) else nocc
  y1 <- matrix(stats::rbinom(nsp * nsite, m, r * z), nsp, nsite)
  n <- matrix(nocc, nsp, nsite)
  list(data = list(nsp = nsp, nsite = nsite, n2 = n, y2 = y2, n1 = n, y1 = y1),
       psi = psi)
}

fit_one <- function(d, psi_true, re, seed, sigma_true) {
  d$estimate_ver_re <- as.integer(re)
  t0 <- Sys.time()
  f <- mod$sample(data = d, seed = seed, chains = 4, parallel_chains = 1,
                  iter_warmup = if (smoke) 300 else 1000,
                  iter_sampling = if (smoke) 300 else 1000, adapt_delta = 0.95,
                  refresh = 0, show_messages = FALSE)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  hyper <- c("mu_beta", "sigma_beta", "mu_alpha", "sigma_alpha", "delta0", "sigma_ver",
             if (re) "sigma_vs")
  conv <- posterior::summarise_draws(f$draws(c(hyper, "beta", "alpha")), "rhat", "ess_bulk")
  s <- posterior::summarise_draws(f$draws(c("psi", "r11", if (re) "sigma_vs")), "mean",
                                  ~ stats::quantile(.x, c(0.05, 0.95)))
  g <- function(v, col) if (v %in% s$variable) s[[col]][s$variable == v] else NA_real_
  ps <- s[startsWith(s$variable, "psi["), ]
  ft <- posterior::as_draws_matrix(f$draws(c("ft_obs", "ft_rep", "ft_obs_all", "ft_rep_all")))
  p_sp <- vapply(seq_len(nsp), function(k) {
    mean(ft[, sprintf("ft_rep[%d]", k)] >= ft[, sprintf("ft_obs[%d]", k)])
  }, numeric(1))
  sv <- "sigma_vs[1]"
  data.frame(model = if (re) "ver_re" else "base",
             psi_bias = mean(ps$mean - psi_true),
             psi_rmse = sqrt(mean((ps$mean - psi_true)^2)),
             psi_cov = mean(ps$`5%` <= psi_true & psi_true <= ps$`95%`),
             r11 = g("r11", "mean"),
             sigma = g(sv, "mean"), sigma_lo = g(sv, "5%"), sigma_hi = g(sv, "95%"),
             sigma_cov = if (re && !is.na(sigma_true) && sigma_true > 0) {
               g(sv, "5%") <= sigma_true && sigma_true <= g(sv, "95%")
             } else NA,
             p_B = mean(ft[, "ft_rep_all"] >= ft[, "ft_obs_all"]),
             sp_fail = sum(p_sp < 0.05),
             max_rhat = max(conv$rhat), min_ess = min(conv$ess_bulk),
             divergent = sum(f$diagnostic_summary(quiet = TRUE)$num_divergent),
             secs = secs)
}

cells <- expand.grid(rep = seq_len(reps), scen = c("sigma0", "sigma1", "sigma2", "pheno"),
                     stringsAsFactors = FALSE)
cells$seed <- 9000 + seq_len(nrow(cells))
if (smoke) cells <- cells[cells$scen == "sigma2", ][1, ]

run <- function(k) {
  cl <- cells[k, ]
  sigma <- switch(cl$scen, sigma0 = 0, sigma1 = 1, sigma2 = 2, pheno = NA)
  sm <- sim(if (is.na(sigma)) 0 else sigma, cl$scen == "pheno", cl$seed)
  res <- rbind(fit_one(sm$data, sm$psi, FALSE, cl$seed, sigma),
               fit_one(sm$data, sm$psi, TRUE, cl$seed, sigma))
  cbind(cl[rep(1, 2), ], res, row.names = NULL)
}

t0 <- Sys.time()
out <- parallel::mclapply(seq_len(nrow(cells)), function(k) {
  tryCatch(run(k), error = function(e) conditionMessage(e))
}, mc.cores = min(workers, nrow(cells)), mc.preschedule = TRUE)
errs <- Filter(is.character, out)
res <- do.call(rbind, Filter(is.data.frame, out))
cat(format(Sys.time()), "done:", nrow(cells), "datasets,", length(errs), "errors,",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
if (length(errs)) print(unique(unlist(errs)))
print(res, digits = 2, row.names = FALSE)
if (!smoke) saveRDS(res, "dev/verified-site-re/pilot_ms.rds")
