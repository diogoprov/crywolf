# =============================================================================
# dev/ms-dyn-sim/summarise.R
# Reads the job files of run_sims.R (dev/ms-dyn-sim/jobs/) and writes
# dev/ms-dyn-sim/results.rds, the tables of dev/ms-dyn-sim/results.md and
# vignettes/multispecies-dynamic-results.rds (read by the vignette).
# Species-level values ("[sp3]") are pooled over species as "[sp]"; in the
# rare cells the first species (the rare one) is also kept apart ("[sp1]").
# Fits count as converged with R-hat < 1.01 for every parameter with a true
# value and no divergent transitions. Cells 10-13 refit the first 20
# datasets of cells 2 and 4 with other parametrizations; the table
# "Parametrizations, 20 species" compares the three on those datasets. Cells that have not ended yet are left
# out. Run from the package root:
#   Rscript dev/ms-dyn-sim/summarise.R
# =============================================================================

job_dir <- file.path("dev", "ms-dyn-sim", "jobs")
read_part <- function(part) {
  f <- list.files(job_dir, pattern = paste0("^", part, "-"), full.names = TRUE)
  if (!length(f)) return(NULL)
  d <- lapply(f, function(x) {
    x <- readRDS(x)
    # jobs of the first run predate cells 10-13 and their two columns
    if (part == "recovery" && is.null(x$parametrization)) {
      x$data_cell <- x$cell
      x$parametrization <- "auto"
    }
    x
  })
  do.call(rbind, d)
}
recovery <- read_part("recovery")
sbc <- read_part("sbc")

# one row per parameter (and grouping), with bias, RMSE, 95% coverage and width
metrics <- function(d, by) {
  key <- interaction(d[c(by, "param")], drop = TRUE, sep = "|")
  out <- lapply(split(d, key), function(x) {
    data.frame(x[1, c(by, "param")], n = nrow(x),
               bias = mean(x$mean - x$truth), rmse = sqrt(mean((x$mean - x$truth)^2)),
               coverage = mean(x$lower <= x$truth & x$truth <= x$upper),
               width = mean(x$upper - x$lower), row.names = NULL)
  })
  out <- do.call(rbind, out)
  out <- out[do.call(order, out[c(by, "param")]), ]
  rownames(out) <- NULL
  out
}
fit_keys <- c("rep", "cell")
fit_ok <- function(d) {
  bad <- !d$ok | (!is.na(d$rhat) & d$rhat >= 1.01) | (!is.na(d$divergences) & d$divergences > 0)
  !ave(bad, interaction(d[fit_keys], drop = TRUE), FUN = any)
}

res <- list()
if (!is.null(recovery)) {
  recovery$converged <- fit_ok(recovery)
  recovery$param <- sub("\\[sp\\d+\\]$", "[sp]", recovery$variable)
  # one row per fit, with its largest R-hat and smallest bulk ESS
  fits <- unique(recovery[c(fit_keys, "nspecies", "scenario", "parametrization", "ok",
                            "converged", "centered", "seconds", "divergences")])
  worst <- stats::aggregate(cbind(rhat = recovery$rhat, ess = -recovery$ess_bulk),
                            recovery[fit_keys], max, na.rm = TRUE)
  fits <- merge(fits, worst, by = fit_keys, all.x = TRUE)
  grp <- c("nspecies", "scenario", "parametrization")
  res$fits <- do.call(rbind, lapply(split(fits, interaction(fits[grp], drop = TRUE)),
    function(x) data.frame(x[1, grp], n = nrow(x),
                           failed = sum(!x$ok), converged = mean(x$converged),
                           centered = mean(x$centered),
                           with_divergences = mean(x$divergences > 0, na.rm = TRUE),
                           max_rhat = max(x$rhat), min_ess = min(-x$ess),
                           median_hours = stats::median(x$seconds) / 3600, row.names = NULL)))
  res$fits <- res$fits[do.call(order, res$fits[grp]), ]
  rownames(res$fits) <- NULL
  ok <- recovery[recovery$ok, ]
  res$recovery <- metrics(ok[ok$parametrization == "auto", ], c("nspecies", "scenario"))
  # the rare species (first species of the rare cells)
  sp1 <- ok[ok$scenario == "rare" & ok$parametrization == "auto" &
              grepl("\\[sp1\\]$", ok$variable), ]
  sp1$param <- sp1$variable
  res$sp1 <- metrics(sp1, c("nspecies", "scenario"))
  # the current default of centered = "auto", revised after the first run:
  # that run for 5 and 10 species (non-centred), and for 20 species the
  # refits with only the observation effects centred (cells 10 and 12)
  is_default <- (ok$nspecies < 20 & ok$parametrization == "auto") |
    (ok$nspecies == 20 & ok$parametrization == "obs_centred")
  res$recovery_default <- metrics(ok[is_default, ], c("nspecies", "scenario"))
  sp1 <- ok[is_default & ok$scenario == "rare" & grepl("\\[sp1\\]$", ok$variable), ]
  sp1$param <- sp1$variable
  res$sp1_default <- metrics(sp1, c("nspecies", "scenario"))
  # the three parametrizations on the same datasets: replicates 1-20 of
  # cells 2 and 4 and the cells 10-13 that refit them
  pz <- fits[fits$nspecies == 20 & fits$rep <= 20 & fits$scenario %in% c("base", "rare"), ]
  if (any(pz$parametrization != "auto")) {
    res$parametrizations <- do.call(rbind, lapply(
      split(pz, interaction(pz[c("scenario", "parametrization")], drop = TRUE)),
      function(x) data.frame(x[1, c("scenario", "parametrization")], n = nrow(x),
                             converged = mean(x$converged),
                             with_divergences = mean(x$divergences > 0),
                             median_divergences = stats::median(x$divergences),
                             max_rhat = max(x$rhat), median_min_ess = stats::median(-x$ess),
                             median_hours = stats::median(x$seconds) / 3600,
                             row.names = NULL)))
    pc <- ok[ok$nspecies == 20 & ok$rep <= 20 & !grepl("\\[sp\\d+\\]$", ok$variable), ]
    cover <- stats::aggregate(cbind(coverage = pc$lower <= pc$truth & pc$truth <= pc$upper),
                              pc[c("scenario", "parametrization")], mean)
    res$parametrizations <- merge(res$parametrizations, cover,
                                  by = c("scenario", "parametrization"))
  }
}
if (!is.null(sbc)) {
  ok <- sbc[sbc$ok, ]
  # 100 possible ranks (0 to 99) in 10 bins of 10; chi-squared test of uniformity
  res$sbc_ranks <- ok[c("rep", "variable", "truth", "rank", "max_rhat", "divergences")]
  res$sbc <- do.call(rbind, lapply(split(ok, ok$variable), function(x) {
    counts <- tabulate(floor(x$rank / 10) + 1, nbins = 10)
    data.frame(variable = x$variable[1], n = nrow(x),
               chisq_p = stats::chisq.test(counts)$p.value,
               mean_rank = mean(x$rank), row.names = NULL)
  }))
  rownames(res$sbc) <- NULL
  res$sbc_fits <- c(n = length(unique(sbc$rep)), failed = length(unique(sbc$rep[!sbc$ok])),
                    with_divergences = length(unique(ok$rep[ok$divergences > 0])),
                    rhat_over = length(unique(ok$rep[ok$max_rhat >= 1.01])),
                    median_hours = stats::median(unique(ok[c("rep", "seconds")])$seconds) / 3600)
}
saveRDS(res, file.path("dev", "ms-dyn-sim", "results.rds"))
# the tables read by vignettes/multispecies-dynamic.Rmd
saveRDS(res[c("fits", "parametrizations", "recovery_default", "sp1_default", "sbc",
              "sbc_fits")],
        file.path("vignettes", "multispecies-dynamic-results.rds"))

md <- function(x, digits = 3) {
  x[] <- lapply(x, function(v) if (is.numeric(v)) signif(v, digits) else v)
  c(paste("|", paste(names(x), collapse = " | "), "|"),
    paste("|", paste(rep("---", ncol(x)), collapse = " | "), "|"),
    apply(x, 1, function(r) paste("|", paste(r, collapse = " | "), "|")))
}
out <- c("# Simulations of the dynamic multispecies model: results", "",
         "Written by `dev/ms-dyn-sim/summarise.R`.", "")
if (!is.null(res$fits)) {
  species <- grepl("\\[sp\\]$", res$recovery$param)
  out <- c(out, "## Fits", "", md(res$fits), "",
           "## Recovery: community parameters", "", md(res$recovery[!species, ]), "",
           "## Recovery: species values, pooled over species", "",
           md(res$recovery[species, ]), "",
           "## The rare species", "", md(res$sp1), "",
           if (!is.null(res$parametrizations))
             c("## Parametrizations, 20 species (replicates 1-20 of cells 2 and 4)", "",
               "Coverage: community parameters.", "", md(res$parametrizations), ""))
}
if (!is.null(res$sbc)) {
  f <- res$sbc_fits
  out <- c(out, "## Simulation-based calibration", "",
           paste0("Fits: ", f[["n"]], ", failed: ", f[["failed"]], ", with divergences: ",
                  f[["with_divergences"]], ", with R-hat >= 1.01: ", f[["rhat_over"]],
                  ", median hours: ", signif(f[["median_hours"]], 3), "."), "",
           md(res$sbc), "")
}
writeLines(out, file.path("dev", "ms-dyn-sim", "results.md"))
