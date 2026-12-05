#' Multispecies false-positive occupancy model
#'
#' Fits the false-positive occupancy model of [fp_occu()] to several species
#' at once, with the coefficients of each species drawn from distributions
#' of the community, so that rare species borrow strength from the others.
#' Besides `print()`,
#' `summary()` and `as_draws_df()`, it works with [fp_sites()] (by site and
#' species), [fp_ppc()], [simulate()][simulate.fp_occu_ms()] and
#' [fp_richness()]; the other methods of [fp_occu()] are not available.
#'
#' Each species \eqn{s} has its own occupancy coefficients
#' \eqn{\beta_s = \mu_\beta + \sigma_\beta z_s} (all the terms of `occ`, with
#' \eqn{z_s} standard normal), its own true-detection intercept
#' \eqn{\alpha_s = \alpha + \sigma_\alpha z_s}, and its own gap between the
#' true-detection and false-positive intercepts,
#' \eqn{g_s = \mu_g \exp(\sigma_g z_s)}, which keeps the false-positive rate
#' of every species below its true-detection rate at the reference. By
#' default the slopes of `det`, `fp` and `ver`, the intercept of the verified
#' method and the recorder effect are shared by the species; `by_species`
#' gives each species its own slopes of `det` or `fp`, or its own intercept of
#' the verified method, drawn around the community value as the intercepts
#' are (\eqn{\alpha_{sk} = \alpha_k + \sigma_{\alpha k} z_{sk}}). The false positives of a
#' species are independent of those of the others: the classifier errs in
#' labelling a species, not in confusing two species. When the classifier
#' does confuse two species, the false detections of one follow the occupancy
#' of the other, and its occupancy is overestimated. In simulations with 6
#' species, 100 sites and 30% of sites verified (three datasets per level), the
#' occupancy intercepts of the confused species were not biased when a confused
#' detection had a probability of 0.15 per occasion. At 0.30 they were
#' overestimated by 0.56 to 0.96 on the logit scale. See "Confusion between
#' species" in [fp_occu()].
#'
#' Two random effects let the false-positive rate vary beyond its
#' covariates, on its logit, both with the half-Normal prior of
#' `fp_priors(fp_site_sd = )`: `fp_group` names a column of the sites that
#' groups them (for example the physical site, when each "site" of the data
#' is a site in one month), and adds an effect for each group and species,
#' \eqn{v_{gs} \sim N(0, \sigma_v)}; `random_fp = TRUE` adds an effect for
#' each site and species, \eqn{t_{is} \sim N(0, \sigma_t)}. With sites that
#' are site-months, `fp_group` lets the false-positive rate of a species
#' differ among physical sites, and `random_fp` among months of the same
#' site as well.
#'
#' `random_ver = TRUE` adds a random effect on the logit of the verified
#' detection probability for each site and species,
#' \eqn{w_{is} \sim N(0, \sigma_w)}, with one standard deviation shared by
#' the species and the half-Normal prior of `fp_priors(det_site_sd = )`. It
#' lets the reviewer, or a second method such as dip-netting tadpoles, detect
#' a species more easily at some sites than at others, which makes the
#' verified detections of a site and species more often all or none than a
#' single verified detection probability allows; `fp_ppc(method = "verified")`
#' then fails. `p_verified` is then the verified detection probability at the
#' median site. When the verified method samples a life stage present only
#' in some occasions (tadpoles in some months), the site effects and
#' `p_verified` also absorb that phenology. In simulations of 16 species at
#' 12 sites with 6 automated and 6 verified occasions (50 datasets per
#' scenario, no false positives), the effect made the verified check pass and
#' recovered a standard deviation of 1 or 2 (estimated at 1.00 and 1.89). With
#' false positives (p10 = 0.05) and covariates on occupancy and detection (20
#' datasets per scenario), a standard deviation of 1 was estimated at 1.00.
#' Without the effect, the verified check failed in 90% of these datasets and
#' the false-positive rate was overestimated by 0.016; with it, the check
#' never failed. With 2 verified occasions per site, the standard deviation
#' was poorly identified (90% interval 0.23 to 1.54 on average), and the
#' check rarely detected the heterogeneity. One effect per site shared by the
#' species was absorbed by the effect per site and species (estimated at
#' 0.94). The occupancy estimates changed little. A stage present in all or
#' in one of the 6 occasions gave the same counts as heterogeneity in
#' detection, and `p_verified` was underestimated (0.24 against 0.5).
#'
#' The species are those of the data (`fp_data(species = )`), and a species
#' is never assumed to be absent from the list: there is no data
#' augmentation for species never detected.
#'
#' @param data An `fp_data` object with a species column; see the `species`
#'   argument of [fp_data()].
#' @param occ,det,fp,random_recorder,ver,priors As in [fp_occu()]. The
#'   standard deviations among species have the half-Normal priors of
#'   `fp_priors(species_sd = )`; the community means have the priors of the
#'   intercepts, slopes and gap of [fp_priors()].
#' @param by_species Terms that vary by species besides the intercepts of
#'   `occ`, `det` and the gap: any of `"det"` (the slopes of `det`), `"fp"`
#'   (the slopes of `fp`) and `"ver"` (the intercept of the verified method,
#'   so that the reviewer may miss some species more often than others). The
#'   default, `character()`, shares them among species. A term without slopes
#'   (for example `"det"` with `det = ~ 1`) adds nothing.
#' @param random_fp Add a random effect on the logit of the false-positive
#'   rate for each site and species? See Details.
#' @param fp_group Optional name of a column of the sites table that groups
#'   the sites; adds a random effect on the logit of the false-positive rate
#'   for each group and species. See Details.
#' @param random_ver Add a random effect on the logit of the verified
#'   detection probability for each site and species? Needs verified
#'   occasions. See Details.
#' @param centered Use the centred parametrization of the detection
#'   intercepts, gaps, recorder effects, the terms of `by_species` and the
#'   random effects?
#'   `TRUE`, `FALSE` or `"auto"` (the default). The model is the same; only
#'   the sampling changes. The centred form suits data with much
#'   information on each species: many sites, or thousands of occasions per
#'   species in passive acoustic monitoring, where the non-centred form takes
#'   very small steps and reaches the maximum tree depth. With few sites the
#'   centred form samples worse.
#' @param centered_occ Use the centred parametrization of the occupancy
#'   coefficients of the species? `TRUE`, `FALSE` or `"auto"` (the default).
#'   Their posteriors narrow with the number of sites, not of occasions.
#'   `"auto"` makes `centered` and `centered_occ` `TRUE` with at least 20
#'   species and 100 sites, and `FALSE` otherwise, with a message. The rule
#'   comes from simulations of 5, 20 and 50 species at 30, 100 and 300 sites
#'   with 10 occasions (see `vignette("multispecies", package = "crywolf")`):
#'   with 20 or more species and 100 or more sites, the fits converged with
#'   both centred, and with 30 sites or 5 species they converged more often
#'   without. Other designs, for example 10 species, were not simulated.
#' @param chains,parallel_chains,threads_per_chain,iter_warmup,iter_sampling,adapt_delta,seed,refresh,...
#'   Passed to the sampler, as in [fp_occu()]. Runs of detections
#'   (`markov`) and site effects on true detection (`random_det`) are not
#'   available.
#'
#' @return An object of class `fp_occu_ms`, a list with `fit`, `draws`
#'   (readable names: see Details), `stan_data`, `formulas`, `design`,
#'   `data`, `by_species`, `random_fp`, `fp_group`, `random_ver`, `random_recorder`,
#'   `priors`, `sampler`,
#'   `diagnostics` and `call`.
#'
#' @details
#' **Output names.** The community means have the names of [fp_occu()]
#' (`occ_*`, `det_*`, `fp_*`, `fp_gap`, the median gap, and `p11_ref`,
#' `p10_ref` at the community means); the standard deviations among species
#' are `sd_occ_*`, `sd_det_(Intercept)` and `sd_log_fp_gap`; and the values
#' of each species carry its name in brackets: `occ_*[species]`,
#' `det_(Intercept)[species]`, `fp_gap[species]`, `p11_ref[species]` and
#' `p10_ref[species]`. With `by_species`, the slopes add `sd_det_*`,
#' `det_*[species]`, `sd_fp_*` and `fp_*[species]`, and the verified method
#' adds `sd_verified_(Intercept)`, `verified_(Intercept)[species]` and
#' `p_verified[species]`. The standard deviations of the random effects on
#' the false-positive rate are `sd_fp_group` (`fp_group`) and `sd_fp_site`
#' (`random_fp`), and that of the effect on the verified detection is
#' `sd_verified_site` (`random_ver`).
#'
#' **Time and threads.** Each gradient evaluates the likelihood of every
#' pair of site and species, so its cost grows with the number of species.
#' The likelihood of each chain is summed
#' over the pairs of site and species in parallel, on `threads_per_chain`
#' threads. On simulated data of 20 species with the design of the
#' `curiango` data (1753 site-nights of 56 recordings), 8 threads per chain
#' made each gradient 5 times faster than one thread, and 16 threads 7
#' times faster. Four chains of 1000 warm-up and 1000 sampling iterations,
#' side by side with 8 threads each, took about 9.5 hours on 32 cores. The default,
#' `threads_per_chain = "auto"`, divides the cores among the chains in this
#' way. See `vignette("multispecies", package = "crywolf")`.
#' @seealso [fp_data()], [fp_occu()], [simulate_fp_ms()], [fp_richness()]
#' @export
#' @examplesIf instantiate::stan_cmdstan_exists()
#' \donttest{
#' s <- simulate_fp_ms(nspecies = 4, nsite = 60, seed = 1)
#' m <- fp_occu_ms(s$data, occ = ~ x, det = ~ bio, random_recorder = FALSE,
#'                 chains = 2, threads_per_chain = 1)
#' m
#' }
fp_occu_ms <- function(data, occ = ~ 1, det = ~ 1, fp = ~ 1,
                       random_recorder = !is.null(data$recorder),
                       ver = ~ 1, priors = fp_priors(), by_species = character(),
                       random_fp = FALSE, fp_group = NULL, centered = "auto",
                       centered_occ = "auto",
                       chains = 4, parallel_chains = chains, threads_per_chain = "auto",
                       iter_warmup = 1000, iter_sampling = 1000,
                       adapt_delta = 0.95, seed = NULL, refresh = NULL,
                       random_ver = FALSE, ...) {
  if (!inherits(data, "fp_data") || is.null(data$species)) {
    stop("`data` must be an `fp_data` object with a species column; see ",
         "`fp_data(species = )`.", call. = FALSE)
  }
  if (!is.null(data$season)) {
    stop("`data` has seasons (`fp_data(season = )`), which fp_occu_ms() would ",
         "ignore; fit them with fp_occu_ms_dyn(), or keep the rows of one ",
         "season.",
         call. = FALSE)
  }
  for (arg in c("centered", "centered_occ")) {
    x <- get(arg)
    if (!isTRUE(x) && !isFALSE(x) && !identical(x, "auto")) {
      stop("`", arg, "` must be TRUE, FALSE or \"auto\".", call. = FALSE)
    }
  }
  if (identical(centered, "auto") || identical(centered_occ, "auto")) {
    nsp <- length(data$species_names)
    nsite <- nrow(data$sites)
    rich <- .ms_centered_auto(nsp, nsite)
    if (identical(centered, "auto")) centered <- rich
    if (identical(centered_occ, "auto")) centered_occ <- rich
    message("Parametrization (", nsp, " species at ", nsite, " sites): centered = ",
            centered, ", centered_occ = ", centered_occ, "; see ?fp_occu_ms.")
  }
  by_species <- .check_by_species(by_species, data)
  .check_fp_effects(random_fp, fp_group, fp, data)
  .check_ver_effect(random_ver, data)
  na <- intersect(names(list(...)), c("markov", "random_det"))
  if (length(na)) {
    stop("`", paste(na, collapse = "` and `"), "` ",
         if (length(na) > 1) "are" else "is", " not available in fp_occu_ms().",
         call. = FALSE)
  }
  no_ver <- is.null(data$verified) || nrow(data$verified) == 0
  no_conf <- is.null(data$confirmed) || all(is.na(data$auto[[data$confirmed[1]]]))
  if (no_ver && no_conf) {
    warning("No verified data: the false-positive rates are identified only by ",
            "the priors. Treat the estimates with caution.", call. = FALSE)
  }
  .check_sampler(chains, iter_warmup, iter_sampling, adapt_delta, seed)
  cores <- .sampler_cores(threads_per_chain, parallel_chains)
  threads_per_chain <- cores$threads_per_chain
  parallel_chains <- cores$parallel_chains
  sd_list <- .build_ms_stan_data(data, occ, det, fp, random_recorder, priors, ver = ver,
                                 centered = centered, centered_occ = centered_occ,
                                 by_species = by_species,
                                 random_fp = random_fp, fp_group = fp_group,
                                 random_ver = random_ver)
  sd_list$stan_data$grainsize <- .grainsize(sd_list$stan_data$nunit, threads_per_chain)
  if (is.null(refresh)) {
    refresh <- if (interactive()) max(1, round((iter_warmup + iter_sampling) / 10)) else 0
  }
  mod <- .compile_model("fp_occu_ms")
  run_sampler <- function(..., init = NULL, output_basename = .output_basename()) {
    mod$sample(..., init = .init_from_fit(init, chains),
               output_basename = output_basename)
  }
  fit <- run_sampler(data = sd_list$stan_data, chains = chains,
                     parallel_chains = parallel_chains,
                     threads_per_chain = threads_per_chain,
                     iter_warmup = iter_warmup, iter_sampling = iter_sampling,
                     adapt_delta = adapt_delta, seed = seed, refresh = refresh, ...)
  fit$draws()
  fit$sampler_diagnostics()
  draws <- .pretty_draws_ms(fit, sd_list)
  diag <- .diagnostics(fit, draws)
  out <- structure(
    list(fit = fit, draws = draws, stan_data = sd_list$stan_data,
         formulas = list(occ = occ, det = det, fp = fp, ver = ver),
         design = sd_list$design, data = data, by_species = by_species,
         random_fp = isTRUE(random_fp), fp_group = fp_group,
         random_ver = isTRUE(random_ver),
         random_recorder = isTRUE(sd_list$stan_data$estimate_re == 1),
         priors = priors,
         sampler = list(chains = chains, parallel_chains = parallel_chains,
                        threads_per_chain = threads_per_chain,
                        iter_warmup = iter_warmup, iter_sampling = iter_sampling,
                        adapt_delta = adapt_delta),
         diagnostics = diag, call = match.call()),
    class = "fp_occu_ms"
  )
  .warn_diagnostics(diag)
  out
}

#' @rdname fp_occu_ms
#' @param x,object An `fp_occu_ms` object.
#' @param digits Number of digits to print.
#' @export
print.fp_occu_ms <- function(x, digits = 3, ...) {
  sd <- x$stan_data
  f <- x$formulas
  cat("Multispecies Bayesian false-positive occupancy model (",
      if (isTRUE(sd$obs_confirm == 1)) "observation-confirmation" else "multiple-methods",
      " design)\n\n", sep = "")
  cat("  occupancy:        ", .fmt_formula(f$occ), "by species\n")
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
  cat(sprintf("  data:              %d species at %d sites, %d automated and %d verified occasions\n\n",
              sd$nspecies, sd$nsite, sum(sd$n2) + sd$N3, sd$N1))
  tab <- summary(x)$table
  print(as.data.frame(tab[!grepl("\\[", tab$variable), ]), digits = digits, row.names = FALSE)
  cat("\n  Values of each species in summary().\n")
  .print_diag(x$diagnostics)
  invisible(x)
}

#' @rdname fp_occu_ms
#' @param prob Width of the equal-tailed credible interval.
#' @return `summary()` returns an object of class `summary.fp_occu`, as for
#'   [fp_occu()].
#' @export
summary.fp_occu_ms <- function(object, prob = 0.95, ...) {
  summary.fp_occu(object, prob = prob)
}

#' @rdname fp_occu_ms
#' @export
as_draws_df.fp_occu_ms <- function(x, ...) {
  x$draws
}

#' The rule of centered = "auto" and centered_occ = "auto": both centred with
#' at least 20 species and 100 sites, from the grid of dev/ms-sim/run_sims.R.
#' @noRd
.ms_centered_auto <- function(nspecies, nsite) nspecies >= 20 && nsite >= 100

#' The data of fp_occu_ms.stan. Each site x species is a unit, numbered
#' (site - 1) * nspecies + species; the units form an fp_data whose "sites"
#' are the units, so that .build_stan_data() builds the observation model of
#' each unit as fp_occu() builds that of each site, and the occupancy design
#' of each unit from the covariates of its site.
#' @noRd
.build_ms_stan_data <- function(data, occ, det, fp, random_recorder, priors, ver = ~ 1,
                                centered = FALSE, centered_occ = FALSE,
                                by_species = character(), random_fp = FALSE,
                                fp_group = NULL, random_ver = FALSE) {
  units <- .ms_units(data)
  sl <- .build_stan_data(units, occ, det, fp, random_recorder, priors, ver = ver)
  nsp <- length(data$species_names)
  sd <- sl$stan_data
  sd$estimate_det_re <- NULL
  sd$nunit <- sd$nsite
  sd$nsite <- nrow(data$sites)
  sd$nspecies <- nsp
  sd$sp_unit <- rep(seq_len(nsp), sd$nsite)
  # priors saved before this one existed
  sd$species_sd <- if (is.null(priors$species_sd)) 1 else priors$species_sd
  sd$centered <- as.integer(centered)
  sd$centered_occ <- as.integer(centered_occ)
  sd$by_det <- as.integer("det" %in% by_species)
  sd$by_fp <- as.integer("fp" %in% by_species)
  sd$by_ver <- as.integer("ver" %in% by_species)
  # random effects on logit(p10): per group of sites x species, per unit
  groups <- if (is.null(fp_group)) rep(1L, sd$nsite) else
    as.integer(factor(data$sites[[fp_group]]))
  sd$estimate_fp_group <- as.integer(!is.null(fp_group))
  sd$ngroup <- max(groups)
  sd$group_site <- groups
  sd$estimate_fp_re <- as.integer(isTRUE(random_fp))
  # random effect on logit(r11) per unit, with the prior of det_site_sd
  sd$estimate_ver_re <- as.integer(isTRUE(random_ver))
  sl$stan_data <- sd
  sl$design$species <- data$species_names
  sl
}

#' the terms of fp_occu_ms(by_species = ), checked
#' @noRd
.check_by_species <- function(by_species, data) {
  terms <- c("det", "fp", "ver")
  if (is.null(by_species)) return(character())
  if (!is.character(by_species) || anyNA(by_species) || !all(by_species %in% terms)) {
    stop("`by_species` must name terms among \"det\", \"fp\" and \"ver\".", call. = FALSE)
  }
  if ("ver" %in% by_species && (is.null(data$verified) || nrow(data$verified) == 0)) {
    stop("`by_species = \"ver\"` needs verified occasions.", call. = FALSE)
  }
  unique(by_species)
}

#' the random effects on logit(p10) of fp_occu_ms(), checked
#' @noRd
.check_fp_effects <- function(random_fp, fp_group, fp, data) {
  if (!isTRUE(random_fp) && !isFALSE(random_fp)) {
    stop("`random_fp` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.null(fp_group)) {
    if (!is.character(fp_group) || length(fp_group) != 1 || !fp_group %in% names(data$sites)) {
      stop("`fp_group` must name a column of the sites table.", call. = FALSE)
    }
    g <- data$sites[[fp_group]]
    if (anyNA(g)) {
      stop("The column `", fp_group, "` of the sites table has missing values.", call. = FALSE)
    }
    # one group: its effect is the false-positive intercept of each species;
    # one site per group with random_fp: the two effects are the same
    if (length(unique(g)) < 2) {
      stop("`fp_group` needs at least two groups of sites.", call. = FALSE)
    }
    if (isTRUE(random_fp) && !anyDuplicated(g)) {
      stop("With one site per group of `fp_group`, the effects of `fp_group` and ",
           "`random_fp` are the same; use one of them.", call. = FALSE)
    }
  }
  if ((isTRUE(random_fp) || !is.null(fp_group)) && is.null(fp)) {
    stop("`random_fp` and `fp_group` need a false-positive process; do not use ",
         "`fp = NULL`.", call. = FALSE)
  }
  invisible(NULL)
}

#' the random effect on logit(r11) of fp_occu_ms(), checked
#' @noRd
.check_ver_effect <- function(random_ver, data) {
  if (!isTRUE(random_ver) && !isFALSE(random_ver)) {
    stop("`random_ver` must be TRUE or FALSE.", call. = FALSE)
  }
  if (isTRUE(random_ver) && (is.null(data$verified) || nrow(data$verified) == 0)) {
    stop("`random_ver = TRUE` needs verified occasions.", call. = FALSE)
  }
  invisible(NULL)
}

#' the site x species units of a multispecies data set, as an fp_data with
#' one "site" per unit (column .unit); the table of units carries the site
#' covariates and the species
#' @noRd
.ms_units <- function(data) {
  s <- data$site
  sites <- data$sites
  sp <- data$species_names
  nsp <- length(sp)
  unit_of <- function(df) {
    (match(df[[s]], sites[[s]]) - 1L) * nsp + match(as.character(df[[data$species]]), sp)
  }
  data$auto$.unit <- unit_of(data$auto)
  if (!is.null(data$verified)) data$verified$.unit <- unit_of(data$verified)
  usites <- sites[rep(seq_len(nrow(sites)), each = nsp), , drop = FALSE]
  rownames(usites) <- NULL
  usites$.unit <- seq_len(nrow(usites))
  usites[[data$species]] <- rep(sp, nrow(sites))
  data$sites <- usites
  data$site <- ".unit"
  # sites x species, unit by unit
  data$known_present <- as.vector(t(data$known_present))
  data
}

#' readable draws: the names of fp_occu() for the community means, sd_* for
#' the standard deviations among species and `[species]` for the values of
#' each species
#' @noRd
.pretty_draws_ms <- function(fit, sd_list) {
  map <- .ms_name_map(sd_list)
  dr <- posterior::as_draws_df(fit$draws(variables = unique(sub("\\[.*", "", names(map)))))
  dr <- posterior::subset_draws(dr, variable = names(map))
  posterior::variables(dr) <- unname(map[posterior::variables(dr)])
  dr
}

#' the map from Stan names to the readable names of fp_occu_ms(), also used
#' by fp_occu_ms_dyn() for its observation model
#' @noRd
.ms_name_map <- function(sd_list) {
  sd <- sd_list$stan_data
  des <- sd_list$design
  map <- .name_map(des, sd$estimate_fp == 1, sd$estimate_re == 1,
                   has_verified = sd$N1 > 0)
  map <- map[names(map) != "p10_bar"]
  names(map) <- sub("^beta\\[", "mu_beta[", names(map))
  names(map)[names(map) == "fp_gap"] <- "mu_gap"
  sp <- des$species
  nsp <- length(sp)
  occ <- des$occ_names
  by_sp <- function(stan, name) {
    stats::setNames(sprintf("%s[%s]", name, sp), sprintf("%s[%d]", stan, seq_len(nsp)))
  }
  # slopes k of each species s (stan[k,s]) and their sds among species
  slopes_by_sp <- function(slopes, prefix, stan, sd_stan) {
    k <- seq_along(slopes)
    if (!length(k)) return(NULL)
    c(stats::setNames(paste0("sd_", prefix, "_", slopes), sprintf("%s[%d]", sd_stan, k)),
      stats::setNames(sprintf("%s_%s[%s]", prefix, rep(slopes, nsp), rep(sp, each = length(k))),
                      sprintf("%s[%d,%d]", stan, rep(k, nsp), rep(seq_len(nsp), each = length(k)))))
  }
  map <- c(map,
           stats::setNames(paste0("sd_occ_", occ), sprintf("sigma_beta[%d]", seq_along(occ))),
           stats::setNames(sprintf("occ_%s[%s]", rep(occ, nsp), rep(sp, each = length(occ))),
                           sprintf("beta_sp[%d,%d]", rep(seq_along(occ), nsp),
                                   rep(seq_len(nsp), each = length(occ)))),
           c(sigma_alpha = "sd_det_(Intercept)"),
           by_sp("alpha_sp", "det_(Intercept)"),
           by_sp("p11_sp", "p11_ref"),
           if (sd$estimate_fp == 1) {
             c(c(sigma_gap = "sd_log_fp_gap"), by_sp("gap_sp", "fp_gap"),
               by_sp("p10_sp", "p10_ref"))
           },
           if (isTRUE(sd$by_det == 1)) slopes_by_sp(des$det_names[-1], "det", "alpha_sp_s", "sigma_det_s"),
           if (isTRUE(sd$by_fp == 1) && sd$estimate_fp == 1) {
             slopes_by_sp(des$fp_names[-1], "fp", "gamma_sp", "sigma_fp_s")
           },
           if (isTRUE(sd$by_ver == 1)) {
             c(c("sigma_ver[1]" = "sd_verified_(Intercept)"),
               by_sp("delta_sp", "verified_(Intercept)"), by_sp("r11_sp", "p_verified"))
           },
           if (isTRUE(sd$estimate_fp_group == 1)) c("sigma_v[1]" = "sd_fp_group"),
           if (isTRUE(sd$estimate_fp_re == 1)) c("sigma_t[1]" = "sd_fp_site"),
           if (isTRUE(sd$estimate_ver_re == 1)) c("sigma_w[1]" = "sd_verified_site"))
  map
}
