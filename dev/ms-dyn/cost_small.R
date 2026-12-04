# Cost of the prototype dev/ms-dyn/fp_occu_ms_dyn.stan on the small design of
# dev/proposal-ms-dyn.md (section 6): 12 species x 80 sites x 5 seasons x 8
# automated occasions, 30% of the site-seasons verified on 3 occasions.
# Simulated data (labelled as such): species-level psi1, col, ext, p11 and
# false-positive gap drawn from community distributions.
#
# The same data are fitted twice, 4 chains of 1000 + 1000, one thread each,
# chains in parallel:
#   - "ms_dyn": the prototype;
#   - "ms":     fp_occu_ms.stan with occ = ~ 1 and each site-season as an
#               independent site (same observation model and data, no
#               dynamics), the "equivalent fp_occu_ms() fit" of the criterion.
# Continuation criterion (approved 03/12/2026): ms_dyn time up to 2x ms time.
# Both models take the grainsize that fp_occu_ms() sets for one thread
# (.grainsize(), PR #83): two slices of units (ms) or of sites (ms_dyn). The
# 04/12/2026 run in README.md used grainsize 1 in both, before PR #83.
#   OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
#     Rscript dev/ms-dyn/cost_small.R
# SMOKE=1: a tiny design and short chains, to check the script runs.
pkgload::load_all(".", quiet = TRUE)

# ⚙️ Settings ----
# ============================================================================
smoke <- nzchar(Sys.getenv("SMOKE"))
nsp <- if (smoke) 3 else 12
nsite <- if (smoke) 10 else 80
nseason <- if (smoke) 3 else 5
nocc <- 8
frac_verified <- 0.3
nver <- 3
iters <- if (smoke) 100 else 1000
seed <- 31                                  # data and sampler seed
truth_comm <- list(mu_psi1 = 0, sigma_psi1 = 1, mu_col = -1.5, sigma_col = 0.7,
                   mu_ext = -1.5, sigma_ext = 0.7, alpha = 0.4, sigma_alpha = 0.7,
                   mu_gap = 3, sigma_gap = 0.3, r11 = 0.8)
out_file <- if (smoke) file.path(tempdir(), "cost_small.rds") else "dev/ms-dyn/cost_small.rds"
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")

# 1. Simulate (labelled simulated data) ----
# ============================================================================
set.seed(seed)
tc <- truth_comm
sp <- list(lpsi1 = rnorm(nsp, tc$mu_psi1, tc$sigma_psi1),
           lcol = rnorm(nsp, tc$mu_col, tc$sigma_col),
           lext = rnorm(nsp, tc$mu_ext, tc$sigma_ext),
           alpha = rnorm(nsp, tc$alpha, tc$sigma_alpha),
           gap = tc$mu_gap * exp(rnorm(nsp, 0, tc$sigma_gap)))
z <- array(0L, c(nsite, nseason, nsp))
for (s in seq_len(nsp)) {
  z[, 1, s] <- rbinom(nsite, 1, plogis(sp$lpsi1[s]))
  for (t in 2:nseason) {
    p <- ifelse(z[, t - 1, s] == 1, 1 - plogis(sp$lext[s]), plogis(sp$lcol[s]))
    z[, t, s] <- rbinom(nsite, 1, p)
  }
}
key <- function(site, season) sprintf("%03d_%02d", site, season)
g <- expand.grid(occasion = seq_len(nocc), season = seq_len(nseason), site = seq_len(nsite),
                 s = seq_len(nsp))
zz <- z[cbind(g$site, g$season, g$s)]
p11 <- plogis(sp$alpha[g$s])
p10 <- plogis(sp$alpha[g$s] - sp$gap[g$s])
auto <- data.frame(site = key(g$site, g$season), occasion = g$occasion,
                   y = rbinom(nrow(g), 1, zz * p11 + (1 - zz) * p10),
                   species = sprintf("sp%02d", g$s))
ss <- expand.grid(season = seq_len(nseason), site = seq_len(nsite))
vsel <- ss[sample(nrow(ss), round(frac_verified * nrow(ss))), ]
gv <- merge(vsel, expand.grid(occasion = seq_len(nver), s = seq_len(nsp)))
verified <- data.frame(site = key(gv$site, gv$season), occasion = gv$occasion,
                       y = rbinom(nrow(gv), 1, z[cbind(gv$site, gv$season, gv$s)] * tc$r11),
                       species = sprintf("sp%02d", gv$s))
sites <- data.frame(site = key(ss$site, ss$season))
d <- suppressWarnings(fp_data(auto, sites, verified, species = "species"))
stopifnot(identical(as.character(d$sites$site), sites$site))
sd <- .build_ms_stan_data(d, occ = ~ 1, det = ~ 1, fp = ~ 1, random_recorder = FALSE,
                          priors = fp_priors())$stan_data
cat(stamp(), "🐸 simulated:", nsp, "species x", nsite, "sites x", nseason, "seasons;",
    sum(auto$y), "automated detections\n")

# 2. Fit both models ----
# ============================================================================
stan_dir <- file.path(getwd(), "src", "stan")
compile <- function(f) {
  cmdstanr::cmdstan_model(f, include_paths = stan_dir, quiet = TRUE,
                          cpp_options = list(stan_threads = TRUE))
}
fit_one <- function(name, file, data) {
  mod <- compile(file)
  t0 <- Sys.time()
  f <- mod$sample(data = data, chains = 4, parallel_chains = 4, threads_per_chain = 1,
                  iter_warmup = iters, iter_sampling = iters, adapt_delta = 0.95,
                  seed = seed, refresh = 0, show_messages = FALSE)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  pars <- names(mod$variables()$parameters)
  s <- f$summary()
  s <- s[sub("\\[.*", "", s$variable) %in% pars, ]
  diag <- f$diagnostic_summary(quiet = TRUE)
  cat(stamp(), "⏱️", name, round(secs / 60, 1), "min; max R-hat",
      round(max(s$rhat, na.rm = TRUE), 3), "; min ESS bulk", round(min(s$ess_bulk, na.rm = TRUE)),
      "; divergences", sum(diag$num_divergent), "\n")
  list(name = name, secs = secs, summary = s, divergent = sum(diag$num_divergent),
       # sampling time per sampling leapfrog step (the 04/12/2026 run divided
       # the total time, warmup included, by the sampling steps)
       grad_secs = sum(f$time()$chains$sampling) /
         sum(f$sampler_diagnostics(format = "df")$n_leapfrog__))
}
res <- list(
  ms_dyn = fit_one("ms_dyn", "dev/ms-dyn/fp_occu_ms_dyn.stan",
                   modifyList(sd, list(nseason = nseason, nsite_phys = nsite,
                                       grainsize = .grainsize(nsite)))),
  ms = fit_one("ms", file.path(stan_dir, "fp_occu_ms.stan"),
               modifyList(sd, list(grainsize = .grainsize(sd$nunit)))))

# 3. Ratio and recovery ----
# ============================================================================
ratio <- res$ms_dyn$secs / res$ms$secs
cat(stamp(), "📏 time ratio ms_dyn / ms:", round(ratio, 2),
    if (ratio <= 2) "✅ within the 2x criterion" else "❌ above the 2x criterion", "\n")
sm <- res$ms_dyn$summary
truth <- c(mu_psi1 = tc$mu_psi1, sigma_psi1 = tc$sigma_psi1, mu_col = tc$mu_col,
           sigma_col = tc$sigma_col, mu_ext = tc$mu_ext, sigma_ext = tc$sigma_ext)
rec <- data.frame(param = names(truth), truth = truth,
                  mean = sm$mean[match(names(truth), sm$variable)],
                  q5 = sm$q5[match(names(truth), sm$variable)],
                  q95 = sm$q95[match(names(truth), sm$variable)], row.names = NULL)
print(rec, digits = 3)
saveRDS(list(res = res, ratio = ratio, recovery = rec, species_truth = sp,
             settings = list(nsp = nsp, nsite = nsite, nseason = nseason, nocc = nocc,
                             iters = iters, seed = seed)), out_file)
cat(stamp(), "💾 saved", out_file, "\n")
