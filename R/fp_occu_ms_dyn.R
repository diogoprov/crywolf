#' Fit a dynamic multispecies false-positive occupancy model
#'
#' Fits the dynamic (multi-season) occupancy model of [fp_occu_dyn()] to
#' several species at once, with the observation model of [fp_occu_ms()].
#' The occupancy of each site and species follows a two-state chain over
#' the seasons; the coefficients of initial occupancy, colonization and
#' extinction of each species are drawn from normal distributions of the
#' community, one per coefficient, as the occupancy coefficients of
#' [fp_occu_ms()].
#'
#' @section Experimental:
#' This function is experimental (new after 2.3.0): its arguments, names and
#' results may change in a minor version. It has the observation options of
#' [fp_occu_ms()] and both designs (multiple methods and observation
#' confirmation), but not runs of detections (`markov`) or site effects on
#' true detection (`random_det`). See [crywolf-api].
#'
#' @param data An `fp_data` object with species and season columns; see the
#'   `species`, `season` and `season_covs` arguments of [fp_data()].
#' @param psi1,col,ext One-sided formulas for initial occupancy,
#'   colonization and extinction, as in [fp_occu_dyn()]: `psi1` may use site
#'   covariates and covariates of the first season, `col` and `ext` site and
#'   season covariates. Each coefficient varies by species around a
#'   community mean. All three keep their intercept.
#' @param det,fp,random_recorder,ver,priors,by_species As in [fp_occu_ms()];
#'   `det`, `fp` and `ver` may also use season covariates. The detection
#'   intercept and the false-positive gap vary by species.
#' @param random_fp,fp_group,random_ver As in [fp_occu_ms()], with sites in
#'   place of site-seasons: the effects belong to each site and species (or
#'   group of sites and species) and are shared by the seasons, as the site
#'   effects of [fp_occu_dyn()]. `fp_group` names a column of the sites
#'   table.
#' @param centered,centered_occ As in [fp_occu_ms()]; `centered_occ` applies
#'   to the coefficients of initial occupancy, colonization and extinction.
#'   `"auto"` applies the rule of [fp_occu_ms()] (centred with at least 20
#'   species and 100 sites), counting for `centered` the site-seasons (dates
#'   filled in by [fp_data()] included) and for `centered_occ` the sites:
#'   initial occupancy is informed by the first season alone, and
#'   colonization and extinction by the transitions between seasons. In
#'   simulations with 20 species, 80 sites and 5 seasons, centring the
#'   occupancy coefficients as well gave divergent transitions in 80 to 95%
#'   of the fits, and none without (`dev/ms-dyn-sim/README.md` in the source
#'   repository). With many occasions per
#'   species, the centred form took 28 leapfrog steps per iteration where the
#'   non-centred form took 812, on 20 simulated species with the design of
#'   the `curiango` data (`dev/ms-dyn/README.md` in the source repository).
#' @param chains,parallel_chains,threads_per_chain,iter_warmup,iter_sampling,adapt_delta,seed,refresh,...
#'   Passed to the sampler, as in [fp_occu()]. The likelihood is summed over
#'   sites in parallel on `threads_per_chain` threads, each site with all its
#'   species and seasons.
#'
#' @return An object of class `fp_occu_ms_dyn`, a list with `fit`, `draws`
#'   (readable names: see Details), `stan_data`, `formulas` (`psi1`, `col`,
#'   `ext`, `det`, `fp`, `ver`), `design`, `data`, `by_species`,
#'   `random_fp`, `fp_group`, `random_ver`, `random_recorder`, `priors`,
#'   `centered`, `centered_occ`, `sampler`, `diagnostics` and `call`. Its
#'   methods are `print()`, `summary()` and `as_draws_df()`.
#'
#' @details
#' **Output names.** The observation model has the names of [fp_occu_ms()].
#' The community means of the coefficients are `psi1_<term>`, `col_<term>`
#' and `ext_<term>`, as in [fp_occu_dyn()]; their standard deviations among
#' species are `sd_psi1_<term>`, `sd_col_<term>` and `sd_ext_<term>`; and
#' the coefficients of each species carry its name in brackets:
#' `psi1_<term>[species]`, `col_<term>[species]` and `ext_<term>[species]`.
#' All are on the logit scale; colonization and extinction are
#' probabilities per transition between consecutive seasons. `log_lik[i]`
#' in the backend fit is the log-likelihood of one site and species over
#' all its seasons, sites first.
#'
#' **Seasons.** As in [fp_occu_dyn()], the seasons are those of the data,
#' with the dates between them filled in when the season column holds
#' dates; site-seasons without data enter only through the transitions.
#'
#' **Rare species.** In simulations of 12 species at 80 sites over 5
#' seasons (`dev/ms-dyn/README.md`), the initial occupancy and colonization
#' of two rare species with few detections, most of them false positives,
#' were recovered, but their extinction was shrunk towards the community
#' mean (bias -0.42 on the logit scale, 90% intervals covering the truth in
#' 83% of fits).
#'
#' **Outputs.** [fp_sites()] (one row per site, season and species),
#' [fp_richness()] (one row per site-season), [fp_ppc()] and
#' [simulate()][simulate.fp_occu_ms_dyn()] run the code of [fp_occu_dyn()]
#' species by species, with the values of each species in the same
#' posterior draws: the states of each species are drawn over seasons by
#' forward filtering, backward sampling, so that richness keeps the joint
#' posterior of the species. [simulate_fp_ms_dyn()] simulates data from
#' known values.
#' @seealso [fp_occu_ms()], [fp_occu_dyn()], [fp_data()], [simulate_fp_ms_dyn()]
#' @export
#' @examplesIf instantiate::stan_cmdstan_exists()
#' \donttest{
#' s <- simulate_fp_ms_dyn(nspecies = 4, nsite = 40, nseason = 3, seed = 1)
#' m <- fp_occu_ms_dyn(s$data, psi1 = ~ x, col = ~ rain, ext = ~ x,
#'                     chains = 2, threads_per_chain = 1)
#' m
#' head(fp_richness(m))
#' }
fp_occu_ms_dyn <- function(data, psi1 = ~ 1, col = ~ 1, ext = ~ 1, det = ~ 1, fp = ~ 1,
                           random_recorder = !is.null(data$recorder),
                           ver = ~ 1, priors = fp_priors(), by_species = character(),
                           random_fp = FALSE, fp_group = NULL, random_ver = FALSE,
                           centered = "auto", centered_occ = "auto",
                           chains = 4, parallel_chains = chains, threads_per_chain = "auto",
                           iter_warmup = 1000, iter_sampling = 1000, adapt_delta = 0.95,
                           seed = NULL, refresh = NULL, ...) {
  if (!inherits(data, "fp_data") || is.null(data$species) || is.null(data$season)) {
    stop("`data` must be an `fp_data` object with species and season columns; see ",
         "`fp_data(species = , season = )`.", call. = FALSE)
  }
  na <- intersect(names(list(...)), c("markov", "random_det"))
  if (length(na)) {
    stop("`", paste(na, collapse = "` and `"), "` ", if (length(na) > 1) "are" else "is",
         " not available in fp_occu_ms_dyn().", call. = FALSE)
  }
  by_species <- .check_by_species(by_species, data)
  .check_fp_effects(random_fp, fp_group, fp, data)
  .check_ver_effect(random_ver, data)
  for (arg in c("centered", "centered_occ")) {
    x <- get(arg)
    if (!isTRUE(x) && !isFALSE(x) && !identical(x, "auto")) {
      stop("`", arg, "` must be TRUE, FALSE or \"auto\".", call. = FALSE)
    }
  }
  no_ver <- is.null(data$verified) || nrow(data$verified) == 0
  no_conf <- is.null(data$confirmed) || all(is.na(data$auto[[data$confirmed[1]]]))
  if (no_ver && no_conf) {
    warning("No verified data: the false-positive rates are identified only by ",
            "the priors. Treat the estimates with caution.", call. = FALSE)
  }
  if (identical(centered, "auto") || identical(centered_occ, "auto")) {
    nsp <- length(data$species_names)
    n_site <- nrow(data$sites)
    n_ss <- n_site * length(data$seasons)
    # the observation effects are informed by every site-season, the
    # occupancy effects by the sites of the first season and the transitions
    if (identical(centered, "auto")) centered <- .ms_centered_auto(nsp, n_ss)
    if (identical(centered_occ, "auto")) centered_occ <- .ms_centered_auto(nsp, n_site)
    message("Parametrization (", nsp, " species at ", n_site, " sites and ", n_ss,
            " site-seasons): centered = ", centered, ", centered_occ = ", centered_occ,
            "; see ?fp_occu_ms_dyn.")
  }
  .check_sampler(chains, iter_warmup, iter_sampling, adapt_delta, seed)
  cores <- .sampler_cores(threads_per_chain, parallel_chains)
  sl <- .build_ms_dyn_stan_data(data, psi1, col, ext, det, fp, random_recorder, priors,
                                ver = ver, centered = centered, centered_occ = centered_occ,
                                by_species = by_species, random_fp = random_fp,
                                fp_group = fp_group, random_ver = random_ver,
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
  draws <- .pretty_draws_ms_dyn(fit, sl)
  diag <- .diagnostics(fit, draws)
  out <- structure(
    list(fit = fit, draws = draws, stan_data = sl$stan_data, design = sl$design,
         data = data,
         formulas = list(psi1 = psi1, col = col, ext = ext, det = det, fp = fp, ver = ver),
         by_species = by_species, random_fp = isTRUE(random_fp), fp_group = fp_group,
         random_ver = isTRUE(random_ver),
         random_recorder = isTRUE(sl$stan_data$estimate_re == 1), priors = priors,
         centered = centered, centered_occ = centered_occ,
         sampler = list(chains = chains, parallel_chains = cores$parallel_chains,
                        threads_per_chain = cores$threads_per_chain,
                        iter_warmup = iter_warmup, iter_sampling = iter_sampling,
                        adapt_delta = adapt_delta),
         diagnostics = diag, call = match.call()),
    class = "fp_occu_ms_dyn")
  .warn_diagnostics(diag)
  out
}

#' @rdname fp_occu_ms_dyn
#' @param x,object An `fp_occu_ms_dyn` object.
#' @param digits Number of digits to print.
#' @export
print.fp_occu_ms_dyn <- function(x, digits = 3, ...) {
  sd <- x$stan_data
  f <- x$formulas
  cat("Dynamic multispecies Bayesian false-positive occupancy model (",
      if (isTRUE(sd$obs_confirm == 1)) "observation-confirmation" else "multiple-methods",
      " design, experimental)\n\n", sep = "")
  cat("  initial occupancy:", .fmt_formula(f$psi1), "by species\n")
  cat("  colonization:     ", .fmt_formula(f$col), "by species\n")
  cat("  extinction:       ", .fmt_formula(f$ext), "by species\n")
  by <- function(term) term %in% x$by_species
  cat("  true detection:   ", .fmt_formula(f$det),
      if (by("det") && sd$Kalpha > 1) "(intercept and slopes by species)" else
        "(intercept by species)",
      if (x$random_recorder) "+ (1 | recorder)" else "", "\n")
  cat("  false positive:   ",
      if (is.null(f$fp)) "none (standard occupancy model)" else
        paste(.fmt_formula(f$fp),
              if (by("fp") && sd$Kfp > 0) "(gap and slopes by species)" else "(gap by species)",
              if (!is.null(x$fp_group)) sprintf("+ (1 | %s:species)", x$fp_group) else "",
              if (isTRUE(x$random_fp)) "+ (1 | site:species)" else ""),
      "\n")
  if (by("ver") || isTRUE(x$random_ver) || (!is.null(f$ver) && length(all.vars(f$ver)))) {
    cat("  verified:         ", .fmt_formula(f$ver),
        if (by("ver")) "(intercept by species)" else "",
        if (isTRUE(x$random_ver)) "+ (1 | site:species)" else "", "\n")
  }
  cat(sprintf(paste0("  data:              %d species at %d sites over %d seasons, ",
                     "%d automated and %d verified occasions\n\n"),
              sd$nspecies, sd$nsite_phys, sd$nseason, sum(sd$n2) + sd$N3, sd$N1))
  tab <- summary(x)$table
  print(as.data.frame(tab[!grepl("\\[", tab$variable), ]), digits = digits, row.names = FALSE)
  cat("\n  Values of each species in summary().\n")
  .print_diag(x$diagnostics)
  invisible(x)
}

#' @rdname fp_occu_ms_dyn
#' @param prob Width of the equal-tailed credible interval.
#' @return `summary()` returns an object of class `summary.fp_occu`, as for
#'   [fp_occu()].
#' @export
summary.fp_occu_ms_dyn <- function(object, prob = 0.95, ...) {
  summary.fp_occu(object, prob = prob)
}

#' @rdname fp_occu_ms_dyn
#' @export
as_draws_df.fp_occu_ms_dyn <- function(x, ...) {
  x$draws
}

#' The data of fp_occu_ms_dyn.stan as an fp_data whose "sites" are the
#' site-seasons of .dyn_units(): site-major, with the seasons of
#' `data$seasons` (dates without data included) in order, so that
#' .build_ms_stan_data() numbers the units
#' ((site - 1) * nseason + season - 1) * nspecies + species. The table of
#' site-seasons carries the site covariates, the season and the season
#' covariates. Site-seasons without data are kept: they enter only through
#' the transitions. The design warnings of fp_data() were given when `data`
#' was built; those of this internal rebuild (such as site-seasons without
#' automated occasions) are muffled.
#' @noRd
.ms_dyn_data <- function(data) {
  u <- .dyn_units(data)
  d <- withCallingHandlers(
    fp_data(u$auto, u$sites, u$verified, site = ".unit", y = data$y,
            recorder = data$recorder, confirmed = data$confirmed,
            species = data$species),
    crywolf_design_warning = function(w) invokeRestart("muffleWarning"))
  # fp_data() keeps the species order of `data` only if it is a factor, and
  # the order of the sites table
  stopifnot(identical(d$species_names, data$species_names),
            identical(d$sites$.unit, u$sites$.unit))
  list(data = d, nsite = nrow(data$sites), nseason = length(data$seasons))
}

#' The data of fp_occu_ms_dyn.stan: those of fp_occu_ms.stan for the
#' site-seasons (occupancy design intercept-only, unused by the model), the
#' designs of initial occupancy (by site), colonization and extinction (by
#' site-season) of .dyn_process_designs(), the numbers of physical sites and
#' seasons and the grainsize over physical sites
#' @noRd
.build_ms_dyn_stan_data <- function(data, psi1, col, ext, det, fp, random_recorder, priors,
                                    ver = ~ 1, centered = FALSE, centered_occ = FALSE,
                                    by_species = character(), random_fp = FALSE,
                                    fp_group = NULL, random_ver = FALSE,
                                    threads_per_chain = 1L) {
  md <- .ms_dyn_data(data)
  # the site-seasons carry the column of fp_group from their site, so the
  # groups of site-seasons are those of their sites
  sl <- .build_ms_stan_data(md$data, occ = ~ 1, det = det, fp = fp,
                            random_recorder = random_recorder, priors = priors, ver = ver,
                            centered = centered, centered_occ = centered_occ,
                            by_species = by_species, random_fp = random_fp,
                            fp_group = fp_group, random_ver = random_ver)
  pd <- .dyn_process_designs(md$data$sites, md$nsite, md$nseason, psi1, col, ext)
  sd <- sl$stan_data
  sd$nseason <- md$nseason
  sd$nsite_phys <- md$nsite
  sd$grainsize <- .grainsize(md$nsite, threads_per_chain)
  sd$Kpsi1 <- ncol(pd$psi1$X)
  sd$Xpsi1 <- unname(pd$psi1$X)
  sd$Kcol <- ncol(pd$col$X)
  sd$Xcol <- unname(pd$col$X)
  sd$Kext <- ncol(pd$ext$X)
  sd$Xext <- unname(pd$ext$X)
  sl$stan_data <- sd
  sl$design$psi1 <- pd$psi1
  sl$design$col <- pd$col$d
  sl$design$ext <- pd$ext$d
  sl$design$psi1_names <- colnames(pd$psi1$X)
  sl$design$col_names <- colnames(pd$col$X)
  sl$design$ext_names <- colnames(pd$ext$X)
  sl$unit_data <- md$data
  sl
}

#' readable draws: the names of fp_occu_ms() for the observation model, and
#' for each process (psi1, col, ext) the community means `<proc>_<term>`, the
#' sds among species `sd_<proc>_<term>` and the species values
#' `<proc>_<term>[species]`
#' @noRd
.pretty_draws_ms_dyn <- function(fit, sd_list) {
  des <- sd_list$design
  map <- .ms_name_map(sd_list)
  # the occupancy of fp_occu_ms.stan is not in this model
  map <- map[!grepl("^(mu_beta|sigma_beta|beta_sp)\\[", names(map))]
  sp <- des$species
  nsp <- length(sp)
  for (proc in c("psi1", "col", "ext")) {
    terms <- des[[paste0(proc, "_names")]]
    k <- seq_along(terms)
    map <- c(map,
             stats::setNames(paste0(proc, "_", terms), sprintf("mu_%s[%d]", proc, k)),
             stats::setNames(paste0("sd_", proc, "_", terms), sprintf("sigma_%s[%d]", proc, k)),
             stats::setNames(sprintf("%s_%s[%s]", proc, rep(terms, nsp), rep(sp, each = length(k))),
                             sprintf("beta_%s[%d,%d]", proc, rep(k, nsp),
                                     rep(seq_len(nsp), each = length(k)))))
  }
  dr <- posterior::as_draws_df(fit$draws(variables = unique(sub("\\[.*", "", names(map)))))
  dr <- posterior::subset_draws(dr, variable = names(map))
  posterior::variables(dr) <- unname(map[posterior::variables(dr)])
  dr
}

#' Names of the parameters block of a Stan program of the package, read with
#' stanc from the program itself: the model loaded from the installed
#' executable cannot report its variables
#' @noRd
.stan_parameters <- function(name) {
  src <- .stan_file(name)
  # cmdstanr 1.0.0 dropped cmdstan_model(compile = FALSE) for
  # variables_stan_file(); keep both so older cmdstanr still works
  vars <- if (utils::packageVersion("cmdstanr") >= "1.0.0") {
    cmdstanr::variables_stan_file(src, include_paths = dirname(src))
  } else {
    cmdstanr::cmdstan_model(src, compile = FALSE,
                            include_paths = dirname(src))$variables()
  }
  names(vars$parameters)
}
