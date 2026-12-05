# Recovery of rare species by the prototype dev/ms-dyn/fp_occu_ms_dyn.stan
# (dev/proposal-ms-dyn.md, section 6, item 4): can the community hierarchy
# hold initial occupancy, colonisation and extinction of species with few
# detections and false positives?
# Simulated data (labelled as such), the small design of cost_small.R:
# 12 species x 80 sites x 5 seasons x 8 automated occasions, 30% of
# site-seasons verified on 3 occasions. Ten species are drawn from the
# community distributions of cost_small.R; species 11 and 12 are rare and
# fixed: logit psi1 = -2.5, logit col = -3.5, logit ext = -0.5, logit p11 =
# -0.85 (p11 0.30), with the same false-positive gap as the community median,
# so most of their automated detections are false positives.
# Each replicate is one dataset and one fit (4 chains of 1000 + 1000, one
# thread each). Writes dev/ms-dyn/rare_species/rep_<seed>.rds (skipped on
# rerun) and dev/ms-dyn/rare_species.rds (all replicates).
#   OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
#     Rscript dev/ms-dyn/rare_species.R
# SMOKE=1: one tiny replicate with short chains, to check the script runs.
pkgload::load_all(".", quiet = TRUE)
library(posterior)

# ⚙️ Settings ----
# ============================================================================
smoke <- nzchar(Sys.getenv("SMOKE"))
nsp <- 12
nrare <- 2                                  # the last nrare species are rare
nsite <- if (smoke) 20 else 80
nseason <- if (smoke) 3 else 5
nocc <- 8
frac_verified <- 0.3
nver <- 3
iters <- if (smoke) 100 else 1000
seeds <- if (smoke) 41 else 41:46           # one dataset and sampler seed per replicate
parallel_reps <- if (smoke) 1 else 2        # replicates at once; 4 cores each
truth_comm <- list(mu_psi1 = 0, sigma_psi1 = 1, mu_col = -1.5, sigma_col = 0.7,
                   mu_ext = -1.5, sigma_ext = 0.7, alpha = 0.4, sigma_alpha = 0.7,
                   mu_gap = 3, sigma_gap = 0.3, r11 = 0.8)
truth_rare <- list(lpsi1 = -2.5, lcol = -3.5, lext = -0.5, alpha = -0.85)
out_dir <- if (smoke) file.path(tempdir(), "rare_species") else "dev/ms-dyn/rare_species"
out_file <- if (smoke) file.path(tempdir(), "rare_species.rds") else "dev/ms-dyn/rare_species.rds"
overwrite <- FALSE                          # TRUE refits replicates already written
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
stan_dir <- file.path(getwd(), "src", "stan")
mod <- cmdstanr::cmdstan_model("dev/ms-dyn/fp_occu_ms_dyn.stan", include_paths = stan_dir,
                               quiet = TRUE, cpp_options = list(stan_threads = TRUE))

# 1. One replicate: simulate, fit, summarise ----
# ============================================================================
one_rep <- function(seed) {
  f_out <- file.path(out_dir, sprintf("rep_%d.rds", seed))
  if (file.exists(f_out) && !overwrite) return(readRDS(f_out))
  set.seed(seed)
  tc <- truth_comm
  common <- seq_len(nsp - nrare)
  rare <- setdiff(seq_len(nsp), common)
  sp <- list(lpsi1 = rnorm(nsp, tc$mu_psi1, tc$sigma_psi1),
             lcol = rnorm(nsp, tc$mu_col, tc$sigma_col),
             lext = rnorm(nsp, tc$mu_ext, tc$sigma_ext),
             alpha = rnorm(nsp, tc$alpha, tc$sigma_alpha),
             gap = tc$mu_gap * exp(rnorm(nsp, 0, tc$sigma_gap)))
  sp$lpsi1[rare] <- truth_rare$lpsi1
  sp$lcol[rare] <- truth_rare$lcol
  sp$lext[rare] <- truth_rare$lext
  sp$alpha[rare] <- truth_rare$alpha
  sp$gap[rare] <- tc$mu_gap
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
  sd <- modifyList(sd, list(nseason = nseason, nsite_phys = nsite, grainsize = .grainsize(nsite)))
  stopifnot(sd$centered_occ == 0)            # species values below are mu + sigma * z

  # what the data hold for each species: occupied site-seasons (true),
  # automated detections that are true or false, verified detections
  is_sp <- function(k) auto$species == sprintf("sp%02d", k)
  data_sp <- data.frame(
    species = seq_len(nsp), rare = seq_len(nsp) %in% rare,
    occupied = vapply(seq_len(nsp), function(k) sum(z[, , k]), 1),
    colonisations = vapply(seq_len(nsp), function(k) sum(z[, -1, k] == 1 & z[, -nseason, k] == 0), 1),
    auto_true = vapply(seq_len(nsp), function(k) sum(auto$y[is_sp(k)] == 1 & zz[is_sp(k)] == 1), 1),
    auto_false = vapply(seq_len(nsp), function(k) sum(auto$y[is_sp(k)] == 1 & zz[is_sp(k)] == 0), 1),
    verified_det = vapply(seq_len(nsp), function(k) sum(verified$y[verified$species == sprintf("sp%02d", k)]), 1))

  t0 <- Sys.time()
  f <- mod$sample(data = sd, chains = 4, parallel_chains = 4, threads_per_chain = 1,
                  iter_warmup = iters, iter_sampling = iters, adapt_delta = 0.95,
                  seed = seed, refresh = 0, show_messages = FALSE)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  pars <- names(mod$variables()$parameters)
  s_all <- f$summary()
  s_par <- s_all[sub("\\[.*", "", s_all$variable) %in% pars, ]
  diag <- f$diagnostic_summary(quiet = TRUE)

  # species-level logit psi1, col and ext from the draws (mu + sigma * z)
  dr <- as_draws_df(f$draws(c("mu_psi1", "sigma_psi1", "zp", "mu_col", "sigma_col", "zc",
                              "mu_ext", "sigma_ext", "ze")))
  rec <- do.call(rbind, lapply(seq_len(nsp), function(k) {
    do.call(rbind, lapply(c("psi1", "col", "ext"), function(par) {
      z_name <- c(psi1 = "zp", col = "zc", ext = "ze")[[par]]
      x <- dr[[paste0("mu_", par)]] + dr[[paste0("sigma_", par)]] * dr[[sprintf("%s[%d]", z_name, k)]]
      truth <- sp[[paste0("l", par)]][k]
      q <- quantile(x, c(0.05, 0.95))
      data.frame(species = k, param = par, truth = truth, mean = mean(x), q5 = q[[1]],
                 q95 = q[[2]], covered = q[[1]] <= truth && truth <= q[[2]])
    }))
  }))
  rec$rare <- rec$species %in% rare
  out <- list(seed = seed, secs = secs, max_rhat = max(s_par$rhat, na.rm = TRUE),
              min_ess = min(s_par$ess_bulk, na.rm = TRUE), divergent = sum(diag$num_divergent),
              recovery = rec, data_sp = data_sp, species_truth = sp)
  saveRDS(out, f_out)
  cat(stamp(), "🐸 seed", seed, ":", round(secs / 60, 1), "min; max R-hat", round(out$max_rhat, 3),
      "; min ESS", round(out$min_ess), "; divergences", out$divergent, "\n")
  out
}

# 2. Run the replicates ----
# ============================================================================
cat(stamp(), "▶️", length(seeds), "replicates,", parallel_reps, "at a time\n")
res <- parallel::mclapply(seeds, function(s) {
  tryCatch(one_rep(s), error = function(e) list(seed = s, error = conditionMessage(e)))
}, mc.cores = parallel_reps, mc.preschedule = FALSE)
failed <- vapply(res, function(r) !is.null(r$error), TRUE)
if (any(failed)) cat(stamp(), "❌ failed seeds:", vapply(res[failed], `[[`, 1, "seed"), "\n")
res <- res[!failed]
saveRDS(res, out_file)

# 3. Summary ----
# ============================================================================
rec <- do.call(rbind, lapply(res, function(r) cbind(seed = r$seed, r$recovery)))
rec$group <- ifelse(rec$rare, "rare", "common")
summ <- aggregate(cbind(bias = mean - truth, width = q95 - q5, covered) ~ group + param, rec, mean)
print(summ, digits = 2)
cat("\nRare species, each replicate:\n")
print(rec[rec$rare, c("seed", "species", "param", "truth", "mean", "q5", "q95", "covered")],
      digits = 2, row.names = FALSE)
dsp <- do.call(rbind, lapply(res, function(r) cbind(seed = r$seed, r$data_sp)))
cat("\nData held by the rare species (per replicate):\n")
print(dsp[dsp$rare, ], row.names = FALSE)
cat(stamp(), "✅ convergence: max R-hat", round(max(vapply(res, `[[`, 1, "max_rhat")), 3),
    "; divergences", sum(vapply(res, `[[`, 1, "divergent")), "; median minutes",
    round(median(vapply(res, `[[`, 1, "secs")) / 60, 1), "\n")
cat(stamp(), "💾 saved", out_file, "\n")
