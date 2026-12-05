# Dynamic multispecies false-positive occupancy model: first, internal step
# (dev/proposal-ms-dyn.md, PR 1). Initial occupancy, colonization and
# extinction have intercepts only, drawn by species from community
# distributions; the observation model is that of fp_occu_ms(). Not exported:
# formulas for psi1, col and ext, names, print() and summary() come next.

#' The data of fp_occu_ms_dyn.stan as an fp_data whose "sites" are the
#' site-seasons, site-major with the seasons of `data$seasons` (dates without
#' data included) in order, so that .build_ms_stan_data() numbers the units
#' ((site - 1) * nseason + season - 1) * nspecies + species. Site-seasons
#' without data are kept: they enter only through the transitions. The
#' design warnings of fp_data() were given when `data` was built; those of
#' this internal rebuild (such as site-seasons without automated occasions)
#' are muffled.
#' @noRd
.ms_dyn_data <- function(data) {
  s <- data$site
  se <- data$season
  nsite <- nrow(data$sites)
  nseason <- length(data$seasons)
  # site and season indices as the key; rows are matched to the seasons as
  # fp_occu_dyn() matches them (.season_index())
  key <- function(i, t) paste(i, t, sep = ".")
  sites <- data$sites[rep(seq_len(nsite), each = nseason), , drop = FALSE]
  rownames(sites) <- NULL
  sites[[se]] <- rep(data$seasons, nsite)
  sites[[".site_season"]] <- key(rep(seq_len(nsite), each = nseason),
                                 rep(seq_len(nseason), nsite))
  relabel <- function(df) {
    if (is.null(df)) return(NULL)
    df[[".site_season"]] <- key(match(df[[s]], data$sites[[s]]),
                                .season_index(df, se, data$seasons))
    df
  }
  auto <- relabel(data$auto)
  verified <- relabel(data$verified)
  stopifnot(!anyNA(match(auto$.site_season, sites$.site_season)))
  d <- withCallingHandlers(
    fp_data(auto, sites, verified, site = ".site_season", y = data$y,
            recorder = data$recorder, confirmed = data$confirmed,
            species = data$species),
    crywolf_design_warning = function(w) invokeRestart("muffleWarning"))
  # fp_data() keeps the species order of `data` only if it is a factor
  stopifnot(identical(d$species_names, data$species_names))
  list(data = d, nsite = nsite, nseason = nseason)
}

#' The data of fp_occu_ms_dyn.stan: those of fp_occu_ms.stan for the
#' site-seasons (occupancy design intercept-only, unused by the model), plus
#' the numbers of physical sites and seasons and the grainsize over physical
#' sites
#' @noRd
.build_ms_dyn_stan_data <- function(data, det, fp, random_recorder, priors,
                                    centered = FALSE, centered_occ = FALSE,
                                    threads_per_chain = 1L) {
  md <- .ms_dyn_data(data)
  sl <- .build_ms_stan_data(md$data, occ = ~ 1, det = det, fp = fp,
                            random_recorder = random_recorder, priors = priors,
                            centered = centered, centered_occ = centered_occ)
  sl$stan_data$nseason <- md$nseason
  sl$stan_data$nsite_phys <- md$nsite
  sl$stan_data$grainsize <- .grainsize(md$nsite, threads_per_chain)
  sl$unit_data <- md$data
  sl
}

#' Names of the parameters block of a Stan program of the package, read with
#' stanc from the program itself: the model loaded from the installed
#' executable cannot report its variables
#' @noRd
.stan_parameters <- function(name) {
  src <- .stan_file(name)
  m <- cmdstanr::cmdstan_model(src, compile = FALSE, include_paths = dirname(src))
  names(m$variables()$parameters)
}

#' Fit the dynamic multispecies model (internal, intercept-only processes)
#'
#' `data` holds species and seasons (`fp_data(species = , season = )`).
#' Arguments as in fp_occu_ms(); the observation options of fp_occu_ms()
#' other than the recorder effect, the observation-confirmation design and
#' season covariates are not yet available. centered = "auto" applies
#' the rule of fp_occu_ms() to the site-seasons, dates filled in by fp_data()
#' included: centred with at least 20 species and 100 site-seasons. The rule
#' is provisional; it was calibrated on fp_occu_ms(), not on this model.
#' Returns a list of class "fp_occu_ms_dyn" with the CmdStan fit, the Stan
#' data, the data and the sampler settings; draws keep the Stan names.
#' @noRd
.fp_occu_ms_dyn <- function(data, det = ~ 1, fp = ~ 1,
                            random_recorder = !is.null(data$recorder),
                            priors = fp_priors(), centered = "auto", centered_occ = "auto",
                            chains = 4, parallel_chains = chains, threads_per_chain = "auto",
                            iter_warmup = 1000, iter_sampling = 1000, adapt_delta = 0.95,
                            seed = NULL, refresh = NULL, ...) {
  if (!inherits(data, "fp_data") || is.null(data$species) || is.null(data$season)) {
    stop("`data` must be an `fp_data` object with species and season columns; see ",
         "`fp_data(species = , season = )`.", call. = FALSE)
  }
  if (!is.null(data$season_covs)) {
    stop("Season covariates are not yet available in the dynamic multispecies ",
         "model.", call. = FALSE)
  }
  if (!is.null(data$confirmed)) {
    stop("The observation-confirmation design is not yet available in the dynamic ",
         "multispecies model.", call. = FALSE)
  }
  if (is.null(data$verified) || nrow(data$verified) == 0) {
    warning("No verified data: the false-positive rates are identified only by ",
            "the priors. Treat the estimates with caution.", call. = FALSE)
  }
  nsp <- length(data$species_names)
  n_ss <- nrow(data$sites) * length(data$seasons)
  rich <- .ms_centered_auto(nsp, n_ss)
  if (identical(centered, "auto")) centered <- rich
  if (identical(centered_occ, "auto")) centered_occ <- rich
  .check_sampler(chains, iter_warmup, iter_sampling, adapt_delta, seed)
  cores <- .sampler_cores(threads_per_chain, parallel_chains)
  sl <- .build_ms_dyn_stan_data(data, det, fp, random_recorder, priors,
                                centered = centered, centered_occ = centered_occ,
                                threads_per_chain = cores$threads_per_chain)
  if (is.null(refresh)) {
    refresh <- if (interactive()) max(1, round((iter_warmup + iter_sampling) / 10)) else 0
  }
  mod <- .compile_model("fp_occu_ms_dyn")
  fit <- mod$sample(data = sl$stan_data, chains = chains,
                    parallel_chains = cores$parallel_chains,
                    threads_per_chain = cores$threads_per_chain,
                    iter_warmup = iter_warmup, iter_sampling = iter_sampling,
                    adapt_delta = adapt_delta, seed = seed, refresh = refresh,
                    output_basename = .output_basename(), ...)
  pars <- .stan_parameters("fp_occu_ms_dyn")
  draws <- posterior::as_draws_df(fit$draws())
  draws <- posterior::subset_draws(draws, variable = posterior::variables(draws)[
    sub("\\[.*", "", posterior::variables(draws)) %in% pars])
  diag <- .diagnostics(fit, draws)
  .warn_diagnostics(diag)
  structure(
    list(fit = fit, draws = draws, stan_data = sl$stan_data, design = sl$design,
         data = data, formulas = list(det = det, fp = fp),
         random_recorder = isTRUE(sl$stan_data$estimate_re == 1), priors = priors,
         centered = centered, centered_occ = centered_occ,
         sampler = list(chains = chains, parallel_chains = cores$parallel_chains,
                        threads_per_chain = cores$threads_per_chain,
                        iter_warmup = iter_warmup, iter_sampling = iter_sampling,
                        adapt_delta = adapt_delta),
         diagnostics = diag),
    class = "fp_occu_ms_dyn")
}
