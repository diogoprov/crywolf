# HISTORICAL: ran on 04/12/2026 against fp_occu_ms.stan before PR #83, which
# replaced the literal grainsize 1 by data; the one_slice() patterns no longer
# match the current models, so this script stops at its stopifnot(). Kept as
# the record of the measurement in README.md.
# Gradient cost of fp_occu_ms.stan and the prototype fp_occu_ms_dyn.stan with
# the reduce_sum() grainsize of the package (1) and with a single slice, on the
# simulated small design of dev/ms-dyn/cost_small.R (simulated data, same seed).
# Short chains (4 x 150 + 150), one thread each; prints ms per gradient
# (total chain time / leapfrog steps). Explains why the time ratio of
# cost_small.R (0.11) understates the cost of the dynamics: with grainsize 1,
# reduce_sum() copies the unit-length shared arguments of fp_occu_ms.stan
# (lpsi, e_fp, d_ver) for each of its 4800 slices.
#   OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
#     Rscript dev/ms-dyn/grainsize_test.R
src <- readLines("dev/ms-dyn/cost_small.R")
eval(parse(text = src[17:74]))        # load_all, Settings and simulated data (section 1)
stopifnot(grepl("automated detections", src[74]))   # the range must end section 1
stan_dir <- file.path(getwd(), "src", "stan")

# single-slice copies of both models, written to tempdir()
one_slice <- function(file, from, to) {
  code <- readLines(file)
  stopifnot(sum(grepl(from, code, fixed = TRUE)) == 1)
  out <- file.path(tempdir(), sub("\\.stan$", "_1slice.stan", basename(file)))
  writeLines(sub(from, to, code, fixed = TRUE), out)
  out
}
ms_file <- file.path(stan_dir, "fp_occu_ms.stan")
dyn_file <- "dev/ms-dyn/fp_occu_ms_dyn.stan"
ms_1 <- one_slice(ms_file, "unit_index, 1,", "unit_index, nunit,")
dyn_1 <- one_slice(dyn_file, "site_index, 1,", "site_index, nsite_phys,")
sd_dyn <- c(sd, list(nseason = nseason, nsite_phys = nsite))

run <- function(name, file, data) {
  mod <- cmdstanr::cmdstan_model(file, include_paths = stan_dir, quiet = TRUE,
                                 cpp_options = list(stan_threads = TRUE))
  f <- mod$sample(data = data, chains = 4, parallel_chains = 4, threads_per_chain = 1,
                  iter_warmup = 150, iter_sampling = 150, adapt_delta = 0.95, seed = seed,
                  refresh = 0, show_messages = FALSE)
  g <- sum(f$time()$chains$total) / sum(f$sampler_diagnostics(format = "df")$n_leapfrog__)
  cat(stamp(), "⏱️", name, "ms per gradient:", signif(1000 * g, 3), "\n")
}
run("ms, grainsize 1", ms_file, sd)
run("ms, one slice", ms_1, sd)
run("ms_dyn, grainsize 1", dyn_file, sd_dyn)
run("ms_dyn, one slice", dyn_1, sd_dyn)
