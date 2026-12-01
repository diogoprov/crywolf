# Grid for the site random effect on the verified detection probability
# (README.md), with dev/verified-site-re/fp_occu_ver_re.stan.
#
# Design as in pilot.R (6 automated and 6 verified occasions per site, no false
# positives, psi = 0.5, r11 = 0.5 at the median site), crossed:
#   - sites: 12, 30, 100;
#   - automated detection p11: 0.5 or 0.2 (a weak automated method leaves z
#     uncertain, so the verified detections inform psi);
#   - scenario: among-site SD of logit(r11) 0, 1 or 2, or a bimodal phenology
#     (no detection heterogeneity; at each occupied site the verified stage is
#     present in all 6 occasions or in only 1, with probability 0.5 each).
# 100 replicates per cell, each fitted with the base model and with the site
# effect: 4800 fits. One file per replicate in dev/verified-site-re/grid/, so an
# interrupted run resumes where it stopped.
#   OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
#     WORKERS=10 Rscript dev/verified-site-re/grid.R
# SMOKE=1: one replicate of two cells, short chains, in a temporary folder.
smoke <- nzchar(Sys.getenv("SMOKE"))
workers <- as.integer(Sys.getenv("WORKERS", "10"))
reps <- if (smoke) 1L else as.integer(Sys.getenv("REPS", "100"))
out_dir <- if (smoke) file.path(tempdir(), "ver-re-smoke") else "dev/verified-site-re/grid"
dir.create(out_dir, showWarnings = FALSE)
mod <- cmdstanr::cmdstan_model("dev/verified-site-re/fp_occu_ver_re.stan", quiet = TRUE)
nocc <- 6

sim <- function(nsite, p11, sigma, pheno, seed) {
  set.seed(seed)
  z <- stats::rbinom(nsite, 1, 0.5)
  y2 <- stats::rbinom(nsite, nocc, p11 * z)
  r <- stats::plogis(stats::rnorm(nsite, 0, sigma))
  m <- if (pheno) ifelse(stats::runif(nsite) < 0.5, nocc, 1L) else rep(nocc, nsite)
  y1 <- stats::rbinom(nsite, m, r * z)
  list(nsite = nsite, n2 = rep(nocc, nsite), y2 = y2, n1 = rep(nocc, nsite),
       y1 = y1, estimate_fp = 0L)
}

fit_one <- function(d, re, seed, sigma_true) {
  d$estimate_ver_re <- as.integer(re)
  f <- mod$sample(data = d, seed = seed, chains = 4, parallel_chains = 1,
                  iter_warmup = if (smoke) 200 else 1000,
                  iter_sampling = if (smoke) 200 else 1000, adapt_delta = 0.95,
                  refresh = 0, show_messages = FALSE)
  pars <- c("beta0", "alpha", "delta0", if (re) "sigma_ver")
  s <- posterior::summarise_draws(f$draws(c(pars, "psi", "r11")), "mean",
                                  ~ stats::quantile(.x, c(0.05, 0.95)), "rhat", "ess_bulk")
  g <- function(v, col) if (v %in% s$variable) s[[col]][s$variable == v] else NA_real_
  ft <- posterior::as_draws_matrix(f$draws(c("ft_obs", "ft_rep")))
  conv <- s[s$variable %in% c(pars, "sigma_ver[1]"), ]
  sv <- "sigma_ver[1]"
  data.frame(model = if (re) "ver_re" else "base",
             psi = g("psi", "mean"),
             psi_cov = g("psi", "5%") <= 0.5 && 0.5 <= g("psi", "95%"),
             r11 = g("r11", "mean"),
             sigma = g(sv, "mean"), sigma_lo = g(sv, "5%"), sigma_hi = g(sv, "95%"),
             # an interval of a positive SD cannot cover 0, so no coverage then
             sigma_cov = if (re && !is.na(sigma_true) && sigma_true > 0) {
               g(sv, "5%") <= sigma_true && sigma_true <= g(sv, "95%")
             } else NA,
             p_B = mean(ft[, "ft_rep"] >= ft[, "ft_obs"]),
             max_rhat = max(conv$rhat), min_ess = min(conv$ess_bulk),
             divergent = sum(f$diagnostic_summary(quiet = TRUE)$num_divergent))
}

cells <- expand.grid(rep = seq_len(reps), nsite = c(12, 30, 100), p11 = c(0.5, 0.2),
                     scen = c("sigma0", "sigma1", "sigma2", "pheno"),
                     stringsAsFactors = FALSE)
cells$seed <- 5000 + seq_len(nrow(cells))
if (smoke) cells <- cells[c(1, nrow(cells)), ]

run <- function(k) {
  cl <- cells[k, ]
  f <- file.path(out_dir, sprintf("%s_n%d_p%.1f_rep%03d.rds", cl$scen, cl$nsite, cl$p11, cl$rep))
  if (file.exists(f)) return(invisible(NULL))
  sigma <- switch(cl$scen, sigma0 = 0, sigma1 = 1, sigma2 = 2, pheno = NA)
  d <- sim(cl$nsite, cl$p11, if (is.na(sigma)) 0 else sigma, cl$scen == "pheno", cl$seed)
  res <- rbind(fit_one(d, FALSE, cl$seed, sigma), fit_one(d, TRUE, cl$seed, sigma))
  saveRDS(cbind(cl[rep(1, 2), ], res, row.names = NULL), f)
}

t0 <- Sys.time()
out <- parallel::mclapply(seq_len(nrow(cells)), function(k) {
  tryCatch(run(k), error = function(e) conditionMessage(e))
}, mc.cores = workers, mc.preschedule = TRUE)
errs <- Filter(is.character, out)
cat(format(Sys.time()), "done:", nrow(cells), "replicates,", length(errs), "errors,",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
if (length(errs)) print(unique(unlist(errs)))
if (smoke) print(do.call(rbind, lapply(list.files(out_dir, full.names = TRUE), readRDS)))
