# Pilot of the prototype dev/ms-dyn/fp_occu_ms_dyn.stan on the design of the
# curiango data (dev/proposal-ms-dyn.md, section 6, item 3): 20 simulated
# species on the real structure of curiango, to estimate the time of a full
# fit before deciding between the Mac and AWS.
# Design taken from data(curiango), as in vignette("dynamic"): the 7 sites,
# the nights from 25/11/2023 to 26/02/2025 as seasons (dates without data
# filled in), only the real site-nights with recordings, the real number of
# recordings of each site-night as automated occasions, and the real number of
# verified recordings of each site-night as verified occasions. The detections
# are simulated (labelled as such) for 20 species drawn from the community
# distributions of dev/ms-dyn/cost_small.R; the real detections are not used.
# The pilot runs short chains and reports time per leapfrog step and steps per
# iteration, from which it projects a full fit (1000 + 1000). Writes
# dev/ms-dyn/curiango_pilot.rds.
#   OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
#     Rscript dev/ms-dyn/curiango_pilot.R
# SMOKE=1: 2 sites, 30 nights, 3 species, very short chains.
pkgload::load_all(".", quiet = TRUE)

# ⚙️ Settings ----
# ============================================================================
smoke <- nzchar(Sys.getenv("SMOKE"))
nsp <- if (smoke) 3 else 20
# centred parametrisation of the species-level parameters (observation and
# psi1, col, ext): TRUE for the second pilot (04/12/2026); the first pilot
# ran non-centred with 150 warmup iterations (curiango_pilot.rds)
centered <- TRUE
pilot_warmup <- if (smoke) 30 else if (centered) 300 else 150   # 300: room to adapt the metric
pilot_sampling <- if (smoke) 30 else 100
full_iters <- 1000                          # warmup and sampling of the projected full fit
chains <- 4
threads_per_chain <- 2                      # 4 x 2 = 8 cores; reduce_sum() slices the 7 sites
seed <- 51                                  # data and sampler seed
truth_comm <- list(mu_psi1 = 0, sigma_psi1 = 1, mu_col = -1.5, sigma_col = 0.7,
                   mu_ext = -1.5, sigma_ext = 0.7, alpha = 0.4, sigma_alpha = 0.7,
                   mu_gap = 3, sigma_gap = 0.3, r11 = 0.8)
out_name <- if (centered) "curiango_pilot_centered.rds" else "curiango_pilot.rds"
out_file <- if (smoke) file.path(tempdir(), out_name) else file.path("dev/ms-dyn", out_name)
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")

# 1. Design from curiango ----
# ============================================================================
nt <- curiango$nights
min_tab <- table(curiango$minutes$site_night)
ver_tab <- table(curiango$verified$site_night)
sites_phys <- sort(unique(nt$site))
nights <- seq(min(nt$night), max(nt$night), by = "day")
if (smoke) {
  sites_phys <- sites_phys[1:2]
  nights <- nights[1:30]
}
nsite <- length(sites_phys)
nseason <- length(nights)
# one row per site-night with data: its automated and verified occasions
obs <- nt[nt$site %in% sites_phys & nt$night %in% nights, c("site_night", "site", "night")]
obs$i <- match(obs$site, sites_phys)
obs$t <- match(obs$night, nights)
obs$n_auto <- as.integer(min_tab[obs$site_night])
obs$n_ver <- as.integer(ver_tab[obs$site_night])
obs$n_ver[is.na(obs$n_ver)] <- 0L           # site-nights without verified recordings
cat(stamp(), "🗺️ design:", nsite, "sites x", nseason, "nights;", nrow(obs), "site-nights with data;",
    sum(obs$n_auto), "automated and", sum(obs$n_ver), "verified recordings per species\n")

# 2. Simulate 20 species (labelled simulated data) ----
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
key <- function(i, t) sprintf("%s_%03d", sites_phys[i], t)
ga <- data.frame(row = rep(seq_len(nrow(obs)), obs$n_auto))
ga$occasion <- sequence(obs$n_auto)
ga <- merge(ga, data.frame(s = seq_len(nsp)))
zz <- z[cbind(obs$i[ga$row], obs$t[ga$row], ga$s)]
p11 <- plogis(sp$alpha[ga$s])
p10 <- plogis(sp$alpha[ga$s] - sp$gap[ga$s])
auto <- data.frame(site = key(obs$i[ga$row], obs$t[ga$row]), occasion = ga$occasion,
                   y = rbinom(nrow(ga), 1, zz * p11 + (1 - zz) * p10),
                   species = sprintf("sp%02d", ga$s))
gv <- data.frame(row = rep(seq_len(nrow(obs)), obs$n_ver))
gv$occasion <- sequence(obs$n_ver)
gv <- merge(gv, data.frame(s = seq_len(nsp)))
verified <- data.frame(site = key(obs$i[gv$row], obs$t[gv$row]), occasion = gv$occasion,
                       y = rbinom(nrow(gv), 1, z[cbind(obs$i[gv$row], obs$t[gv$row], gv$s)] * tc$r11),
                       species = sprintf("sp%02d", gv$s))
# every site-season, site-major (the prototype's unit order); those without
# data inform only the transitions
ss <- expand.grid(t = seq_len(nseason), i = seq_len(nsite))
sites <- data.frame(site = key(ss$i, ss$t))
d <- suppressWarnings(fp_data(auto, sites, verified, species = "species"))
stopifnot(identical(as.character(d$sites$site), sites$site))
sd <- .build_ms_stan_data(d, occ = ~ 1, det = ~ 1, fp = ~ 1, random_recorder = FALSE,
                          priors = fp_priors(), centered = centered,
                          centered_occ = centered)$stan_data
sd <- modifyList(sd, list(nseason = nseason, nsite_phys = nsite,
                          grainsize = .grainsize(nsite, threads_per_chain)))
cat(stamp(), "🐸 simulated:", nsp, "species;", sum(auto$y), "automated detections;",
    sd$nunit, "units\n")

# 3. Pilot fit and projection ----
# ============================================================================
stan_dir <- file.path(getwd(), "src", "stan")
mod <- cmdstanr::cmdstan_model("dev/ms-dyn/fp_occu_ms_dyn.stan", include_paths = stan_dir,
                               quiet = TRUE, cpp_options = list(stan_threads = TRUE))
t0 <- Sys.time()
f <- mod$sample(data = sd, chains = chains, parallel_chains = chains,
                threads_per_chain = threads_per_chain, iter_warmup = pilot_warmup,
                iter_sampling = pilot_sampling, adapt_delta = 0.95, seed = seed,
                refresh = 0, show_messages = FALSE)
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
diag <- f$sampler_diagnostics(format = "df")
times <- f$time()$chains
# time per leapfrog step of the sampling phase (the draws of diag are the
# sampling iterations only, so their steps go with the sampling time);
# steps per sampling iteration after adaptation
sec_step <- sum(times$sampling) / sum(diag$n_leapfrog__)
steps_iter <- mean(diag$n_leapfrog__)
# projection: the chains run in parallel, so wall time = one chain's time;
# sampling at the pilot's steps per iteration, and warmup at the pilot's
# warmup cost per iteration relative to sampling
warm_ratio <- (sum(times$warmup) / pilot_warmup) / (sum(times$sampling) / pilot_sampling)
proj_hours <- full_iters * steps_iter * sec_step * (1 + warm_ratio) / 3600
cat(stamp(), "⏱️ pilot:", round(secs / 60, 1), "min wall;", signif(1000 * sec_step, 3),
    "ms per leapfrog step;", round(steps_iter, 1), "steps per sampling iteration;",
    "max treedepth", max(diag$treedepth__), "; divergences", sum(diag$divergent__), "\n")
cat(stamp(), "📈 projected full fit (", full_iters, "+", full_iters, "):", round(proj_hours, 1),
    "h per chain, chains in parallel,", chains * threads_per_chain, "cores\n")
saveRDS(list(secs = secs, sec_step = sec_step, steps_iter = steps_iter, warm_ratio = warm_ratio,
             proj_hours = proj_hours,
             times = times, n_auto = sum(obs$n_auto), n_ver = sum(obs$n_ver), nunit = sd$nunit,
             settings = list(nsp = nsp, nsite = nsite, nseason = nseason,
                             pilot_warmup = pilot_warmup, pilot_sampling = pilot_sampling,
                             threads_per_chain = threads_per_chain, seed = seed,
                             centered = centered)), out_file)
cat(stamp(), "💾 saved", out_file, "\n")
