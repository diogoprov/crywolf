# Cost per gradient of fp_occu_ms() with the reduce_sum() grainsize of
# crywolf <= 2.5 (1) and with .grainsize() (two slices per thread).
#
# Simulated data (labelled as such): simulate_fp_ms() with 12 species x 400
# sites (4,800 units), 8 automated occasions. The same compiled model runs
# both settings, since grainsize is data: grainsize = 1 reproduces the old
# program. Each run starts from the same point with the same step size and
# metric, adaptation off and seed fixed, so the runs take the same leapfrog
# steps and ms per gradient = sampling time / leapfrog steps.
#   OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
#     Rscript dev/profile/benchmark-grainsize.R
# Output: dev/profile/benchmark-grainsize.rds
pkgload::load_all(".", quiet = TRUE)

# ⚙️ Settings ----
# ============================================================================
nspecies <- 12
nsite <- 400
nocc <- 8
threads <- c(1, 4)
iters <- 150                                # fixed-step sampling iterations per run
seed <- 31                                  # data and sampler seed
out_file <- "dev/profile/benchmark-grainsize.rds"
stamp <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z", tz = "America/Campo_Grande")
options(cmdstanr_warn_inits = FALSE)

# 1. Data and a starting point ----
# ============================================================================
s <- simulate_fp_ms(nspecies = nspecies, nsite = nsite, nocc = nocc, seed = seed)
start <- suppressWarnings(fp_occu_ms(s$data, chains = 1, iter_warmup = 150, iter_sampling = 1,
                                     threads_per_chain = 1, seed = seed, refresh = 0,
                                     show_messages = FALSE))
sd <- start$stan_data
cat(stamp(), "🐸 simulated:", sd$nunit, "units\n")
mod <- .compile_model("fp_occu_ms")
eps <- start$fit$metadata()$step_size_adaptation
inv_metric <- start$fit$inv_metric(matrix = FALSE)[[1]]

# 2. Fixed-step runs ----
# ============================================================================
runs <- expand.grid(threads = threads, setting = c("grainsize 1", ".grainsize()"),
                    stringsAsFactors = FALSE)
lp <- list()
runs$grainsize <- NA_integer_
runs$leapfrog <- NA_real_
runs$ms_per_gradient <- NA_real_
for (i in seq_len(nrow(runs))) {
  d <- sd
  d$grainsize <- if (runs$setting[i] == "grainsize 1") 1L else .grainsize(sd$nunit, runs$threads[i])
  f <- mod$sample(data = d, chains = 1, threads_per_chain = runs$threads[i], iter_warmup = 0,
                  iter_sampling = iters, adapt_engaged = FALSE, step_size = eps,
                  inv_metric = inv_metric, metric = "diag_e", init = start$fit, seed = seed,
                  refresh = 0, show_messages = FALSE, sig_figs = 18)
  runs$grainsize[i] <- d$grainsize
  runs$leapfrog[i] <- sum(f$sampler_diagnostics(format = "df")$n_leapfrog__)
  runs$ms_per_gradient[i] <- 1000 * f$time()$chains$sampling / runs$leapfrog[i]
  lp[[i]] <- as.numeric(f$draws("lp__"))
  cat(stamp(), "⏱️", runs$setting[i], "threads", runs$threads[i], "grainsize", d$grainsize,
      "ms per gradient", signif(runs$ms_per_gradient[i], 3), "\n")
}
# the log density along the shared path: only the order of the additions differs
runs$max_abs_lp_gap <- vapply(lp, function(x) max(abs(x - lp[[1]])), numeric(1))
print(runs)
saveRDS(runs, out_file)
# RUN LOG 2026-12-04 09:49 America/Campo_Grande: 18,218 leapfrog steps per run;
#   grainsize 1: 15.9 ms (1 thread), 4.86 ms (4); .grainsize(): 0.99 ms (2400),
#   0.42 ms (600); max |lp__ gap| 1.4e-10
