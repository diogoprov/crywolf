# fp_occu_ms(random_ver = TRUE) on data simulated with simulate_fp_ms(), for
# the designs the prototype did not test (README.md, "Package").
#
# 16 species x 12 sites, 6 automated occasions, verified occasions at every
# site, false positives (community p10 = 0.05), covariates on occupancy (x)
# and true detection (bio). Scenarios:
#   - unit0, unit1:  SD of the effect per site x species 0 or 1, 6 verified
#     occasions per site;
#   - unit1_nver2:   SD 1 with 2 verified occasions per site;
#   - site1:         one effect per site shared by the species (SD 1), in
#     place of one per site x species; fitted with the per-unit effect.
# REPS datasets per scenario (default 20), each fitted with random_ver FALSE
# and TRUE. One file per dataset in package_ms/ (not in git).
#   OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
#     WORKERS=10 Rscript dev/verified-site-re/package_ms.R
# On AWS, with the recipe of dev/dyn-sim/aws/ (JOBS=dev/verified-site-re/package_ms).
# SMOKE=1: one dataset of unit1, short chains, timing only.
smoke <- nzchar(Sys.getenv("SMOKE"))
workers <- as.integer(Sys.getenv("WORKERS", "10"))
reps <- if (smoke) 1L else as.integer(Sys.getenv("REPS", "20"))
out_dir <- if (smoke) file.path(tempdir(), "pkg-ms-smoke") else "dev/verified-site-re/package_ms"
dir.create(out_dir, showWarnings = FALSE)
# the checkout with pkgload; on AWS the image has crywolf installed from it
if (requireNamespace("pkgload", quietly = TRUE)) pkgload::load_all(".", quiet = TRUE) else
  library(crywolf)
nsp <- 16
nsite <- 12

sim <- function(scen, seed) {
  nver <- if (scen == "unit1_nver2") 2 else 6
  s <- simulate_fp_ms(nspecies = nsp, nsite = nsite, nocc = 6, psi = 0.5, b1 = -0.5,
                      a_bio = 0.5, r11 = 0.5, frac_verified = 1, nver = nver,
                      sd_ver_site = if (scen %in% c("unit1", "unit1_nver2")) 1 else 0,
                      seed = seed)
  if (scen == "site1") {
    # verified detections again, with one effect per site for all species
    set.seed(seed + 1e5)
    w <- stats::rnorm(nsite, 0, 1)
    v <- s$data$verified
    z <- s$truth$z[cbind(match(v$site, s$data$sites$site), match(v$species, colnames(s$truth$z)))]
    v$y <- stats::rbinom(nrow(v), 1, z * stats::plogis(stats::qlogis(0.5) + w[match(v$site, s$data$sites$site)]))
    s$data <- suppressWarnings(fp_data(s$data$auto, s$data$sites, v, recorder = s$data$recorder,
                                       species = "species"))
  }
  s
}

fit_one <- function(s, re, seed) {
  t0 <- Sys.time()
  m <- suppressWarnings(suppressMessages(
    fp_occu_ms(s$data, occ = ~ x, det = ~ bio, random_recorder = FALSE, random_ver = re,
               chains = 4, parallel_chains = 1, threads_per_chain = 1,
               iter_warmup = if (smoke) 300 else 1000, iter_sampling = if (smoke) 300 else 1000,
               seed = seed, refresh = 0, show_messages = FALSE)))
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  dr <- m$draws
  sp <- s$data$species_names
  tr <- s$truth$pars
  est <- function(v) mean(dr[[v]])
  q <- function(v) stats::quantile(dr[[v]], c(0.05, 0.95))
  occ <- sprintf("occ_(Intercept)[%s]", sp)
  cov_occ <- mean(vapply(occ, function(v) { ci <- q(v); ci[1] <= tr[[v]] && tr[[v]] <= ci[2] }, TRUE))
  p10 <- sprintf("p10_ref[%s]", sp)
  sv <- "sd_verified_site"
  pp <- fp_ppc(m, "verified", seed = seed)
  pa <- fp_ppc(m, "automated", seed = seed)
  data.frame(model = if (re) "ver_re" else "base",
             occ_bias = mean(vapply(occ, function(v) est(v) - tr[[v]], 1)),
             occ_cov = cov_occ,
             occ_x_bias = est("occ_x") - tr[["occ_x"]],
             det_bio_bias = est("det_bio") - tr[["det_bio"]],
             p10_bias = mean(vapply(p10, function(v) est(v) - tr[[v]], 1)),
             r11 = est("p_verified"),
             sigma = if (re) est(sv) else NA, sigma_lo = if (re) q(sv)[1] else NA,
             sigma_hi = if (re) q(sv)[2] else NA,
             p_ver = pp$p_value, p_ver_sp_fail = sum(pp$p_species < 0.05), p_auto = pa$p_value,
             max_rhat = m$diagnostics$max_rhat, min_ess = m$diagnostics$min_ess_bulk,
             divergent = m$diagnostics$divergences, secs = secs, row.names = NULL)
}

cells <- expand.grid(rep = seq_len(reps), scen = c("unit0", "unit1", "unit1_nver2", "site1"),
                     stringsAsFactors = FALSE)
cells$seed <- 20000 + seq_len(nrow(cells))
if (smoke) cells <- cells[cells$scen == "unit1", ][1, ]

run <- function(k) {
  cl <- cells[k, ]
  f <- file.path(out_dir, sprintf("%s_rep%03d.rds", cl$scen, cl$rep))
  if (file.exists(f)) return(invisible(NULL))
  s <- sim(cl$scen, cl$seed)
  res <- rbind(fit_one(s, FALSE, cl$seed), fit_one(s, TRUE, cl$seed))
  saveRDS(cbind(cl[rep(1, 2), ], res, row.names = NULL), f)
}

t0 <- Sys.time()
out <- parallel::mclapply(seq_len(nrow(cells)), function(k) {
  tryCatch(run(k), error = function(e) conditionMessage(e))
}, mc.cores = min(workers, nrow(cells)), mc.preschedule = TRUE)
errs <- Filter(is.character, out)
cat(format(Sys.time()), "done:", nrow(cells), "datasets,", length(errs), "errors,",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
if (length(errs)) print(unique(unlist(errs)))
if (smoke) print(do.call(rbind, lapply(list.files(out_dir, full.names = TRUE), readRDS)))
