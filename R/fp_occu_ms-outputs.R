# Outputs of the multispecies model ------------------------------------------
#
# Given its parameters, each species of fp_occu_ms() is an fp_occu() model of
# its own rows (the likelihood test of tests/testthat/test-fp_occu_ms.R), so
# fp_sites(), fp_ppc(), simulate() and fp_richness() run the code of
# fp_occu() species by species, with the values of that species in each
# posterior draw. The draws are the same for every species, so that
# quantities summed over species (richness) keep their joint posterior.

#' Species richness of each site from a multispecies model
#'
#' Counts, for each site, the species of an [fp_occu_ms()] model that are
#' present, from the posterior of the occupancy state of every species at
#' the site; for an [fp_occu_ms_dyn()] model, for each site and season.
#' **In development**, as [fp_occu_ms()].
#'
#' For each posterior draw, the state of each species at each site is drawn
#' from its conditional posterior given the data of that species at that site
#' (as in [fp_sites()]), and the richness of the site is the number of
#' species drawn as present. The species are those of the model: a species
#' never detected anywhere is not in the list and is not counted.
#'
#' For an [fp_occu_ms_dyn()] model, the states of each species are drawn
#' jointly over the seasons of each site, given all its data, by forward
#' filtering, backward sampling, as in [fp_sites()]; `richness_psi` is the
#' expected number of species from initial occupancy carried forward by
#' colonization and extinction, and the result has one row per site-season,
#' with the site and season columns and the season covariates.
#'
#' @param object An `fp_occu_ms` or `fp_occu_ms_dyn` object.
#' @inheritParams fp_sites
#' @return A data frame, one row per site (per site-season for an
#'   `fp_occu_ms_dyn` model), with the site columns of the data,
#'   `richness` (posterior mean number of species present, with
#'   `richness_lower` and `richness_upper`, quantiles of its posterior
#'   distribution), `richness_psi` (expected number of species from the
#'   occupancy covariates alone, before the data of the site), `detected`
#'   (number of species with automated detections) and `verified` (number of
#'   species whose presence a verified detection proves).
#' @seealso [fp_occu_ms()], [fp_occu_ms_dyn()], [fp_sites()]
#' @export
#' @examplesIf instantiate::stan_cmdstan_exists()
#' \donttest{
#' s <- simulate_fp_ms(nspecies = 5, nsite = 60, seed = 1)
#' m <- fp_occu_ms(s$data, occ = ~ x, det = ~ bio, random_recorder = FALSE,
#'                 chains = 2, threads_per_chain = 1)
#' r <- fp_richness(m)
#' plot(rowSums(s$truth$z), r$richness)
#' }
fp_richness <- function(object, prob = 0.95, ndraws = NULL, seed = NULL) {
  dyn <- inherits(object, "fp_occu_ms_dyn")
  if (!inherits(object, "fp_occu_ms") && !dyn) {
    stop("`object` must be an `fp_occu_ms` or `fp_occu_ms_dyn` fit.", call. = FALSE)
  }
  if (!is.null(seed)) .set_seed(seed)
  if (dyn) {
    r <- .richness_ms_dyn(object, ndraws)
  } else {
    sp <- .ms_species(object, ndraws)
    r <- list(sites = object$data$sites, z = 0, psi = 0, detected = 0)
    for (x in sp) {
      pz <- .ms_pz(x)
      r$z <- r$z + matrix(stats::rbinom(length(pz), 1, pz), nrow(pz))
      r$psi <- r$psi + stats::plogis(x$pars$beta %*% t(x$stan_data$X))
      r$detected <- r$detected +
        (tabulate(rep(x$stan_data$site2, x$stan_data$y2), nbins = x$stan_data$nsite) > 0)
    }
  }
  new <- c("richness", "richness_lower", "richness_upper", "richness_psi",
           "detected", "verified")
  clash <- intersect(new, names(r$sites))
  if (length(clash)) {
    stop("The sites table already has column(s) ", paste(clash, collapse = ", "),
         "; rename them before calling fp_richness().", call. = FALSE)
  }
  a <- (1 - prob) / 2
  # quantiles that are counts of species, not interpolated between them
  count_q <- function(p) apply(r$z, 2, stats::quantile, probs = p, type = 1, names = FALSE)
  data.frame(r$sites,
             richness = colMeans(r$z), richness_lower = count_q(a),
             richness_upper = count_q(1 - a), richness_psi = colMeans(r$psi),
             detected = r$detected,
             verified = if (dyn) r$verified else
               rowSums(as.matrix(object$data$known_present) == 1),
             row.names = NULL)
}

#' Posterior probability that each site is occupied, per draw, for one
#' species of a multispecies fit (an element of .ms_species()): the state
#' given the data of the site, as in .ppc_core(), from the emissions alone
#' (no replicated detections); 1 where a verified detection proves presence
#' @noRd
.ms_pz <- function(x) {
  em <- .ppc_core(x$stan_data, x$pars, "automated", "freeman-tukey", emissions_only = TRUE)
  lpsi <- x$pars$beta %*% t(x$stan_data$X)
  pz <- stats::plogis(lpsi + em$occ - em$unocc)
  pz[, x$stan_data$known_present == 1] <- 1
  pz
}

#' Posterior draws of the occupancy states of a multispecies model
#'
#' Draws the occupancy state of every species at every site from an
#' [fp_occu_ms()] fit, one site x species matrix of 0 and 1 per posterior
#' draw, corrected for false positives. The draws can be passed to a joint
#' species distribution model of another package, such as 'gllvm' or 'Hmsc',
#' by multiple imputation: fit the model to each draw and average its
#' estimates over the draws. **Experimental**: the name, arguments and output
#' may change.
#'
#' For each posterior draw, the state of each species at each site is drawn
#' from its conditional posterior given the data of that species at that site
#' (as in [fp_sites()] and [fp_richness()]). A site where a verified
#' detection proves the species is present in every draw.
#'
#' **Limits.** Two limits matter for a joint model fitted to the draws:
#' * The strength of the associations between species is underestimated.
#'   [fp_occu_ms()] draws the state of each species independently of the
#'   others. Where the data leave a state uncertain, the draws carry no
#'   co-occurrence, and the estimated residual associations shrink towards
#'   zero. The pattern of the associations is better kept than their size.
#' * Confusion between species is not corrected (see "Confusion between
#'   species" in [fp_occu()]). When the classifier often marks one species
#'   when another calls, the draws inherit the bias of [fp_occu_ms()], and the
#'   joint model may read the confusion as a positive association.
#'
#' The joint model treats each draw as data, so the uncertainty of the
#' states enters only through the spread of its estimates among draws.
#' Average quantities that do not depend on the rotation of the latent
#' factors, such as the residual covariance or correlation between species,
#' not the loadings themselves.
#'
#' With 'gllvm', averaging the residual covariance over the draws:
#' ```r
#' z <- fp_state_draws(fit, ndraws = 20)
#' X <- data.frame(x = fit$data$sites$x)
#' ll <- lapply(seq_len(dim(z)[1]), function(k) {
#'   m <- gllvm::gllvm(z[k, , ], X = X, formula = ~ x,
#'                     family = binomial(link = "logit"), num.lv = 2)
#'   lam <- m$params$theta %*% diag(m$params$sigma.lv, 2)
#'   lam %*% t(lam)
#' })
#' Reduce(`+`, ll) / length(ll)
#' ```
#' With 'Hmsc', the residual covariance `Omega` of a site-level random effect:
#' ```r
#' units <- factor(seq_len(dim(z)[2]))
#' omega <- lapply(seq_len(dim(z)[1]), function(k) {
#'   m <- Hmsc::Hmsc(Y = z[k, , ], XData = X, XFormula = ~ x, distr = "probit",
#'                   studyDesign = data.frame(site = units),
#'                   ranLevels = list(site = Hmsc::HmscRandomLevel(units = units)))
#'   m <- Hmsc::sampleMcmc(m, samples = 1000, thin = 5, transient = 2500,
#'                         nChains = 2)
#'   Hmsc::getPostEstimate(m, "Omega")$mean
#' })
#' Reduce(`+`, omega) / length(omega)
#' ```
#' A species present at every site, or at none, in a draw cannot enter a
#' binary joint model; drop it from that draw.
#'
#' @param object An `fp_occu_ms` object.
#' @param ndraws Number of posterior draws to use, chosen at random (all by
#'   default).
#' @param seed Optional seed for the choice of draws and the draws of the
#'   states.
#' @return An integer array of 0 and 1 with dimensions draw x site x species,
#'   named by the sites (the site column of the data) and the species of the
#'   model.
#' @seealso [fp_occu_ms()], [fp_richness()], [fp_sites()];
#'   `vignette("multispecies")` for how well a joint model fitted to the
#'   draws recovers the associations
#' @export
#' @examplesIf instantiate::stan_cmdstan_exists()
#' \donttest{
#' s <- simulate_fp_ms(nspecies = 5, nsite = 60, seed = 1)
#' m <- fp_occu_ms(s$data, occ = ~ x, det = ~ bio, random_recorder = FALSE,
#'                 chains = 2, threads_per_chain = 1)
#' z <- fp_state_draws(m, ndraws = 20, seed = 1)
#' dim(z)
#' # share of draws in which each species is present, against the truth
#' plot(apply(z, c(2, 3), mean), s$truth$z)
#' }
fp_state_draws <- function(object, ndraws = NULL, seed = NULL) {
  if (!inherits(object, "fp_occu_ms")) {
    stop("`object` of fp_state_draws() must be an `fp_occu_ms` fit.", call. = FALSE)
  }
  if (!is.null(seed)) .set_seed(seed)
  sp <- .ms_species(object, ndraws)
  out <- NULL
  for (s in seq_along(sp)) {
    pz <- .ms_pz(sp[[s]])
    if (is.null(out)) {
      out <- array(NA_integer_, c(nrow(pz), ncol(pz), length(sp)),
                   dimnames = list(NULL, as.character(object$data$sites[[object$data$site]]),
                                   object$data$species_names))
    }
    out[, , s] <- matrix(stats::rbinom(length(pz), 1, pz), nrow(pz))
  }
  out
}

#' fp_sites() for the multispecies model: one row per site and species
#' @noRd
.fp_sites_ms <- function(object, prob, ndraws, seed) {
  if (!is.null(seed)) .set_seed(seed)
  data <- object$data
  sp <- .ms_species(object, ndraws)
  if (data$species %in% names(data$sites)) {
    stop("The sites table already has a column `", data$species, "`, the species ",
         "column; rename it before calling fp_sites().", call. = FALSE)
  }
  out <- purrr::imap(sp, function(x, s) {
    r <- .ppc_core(x$stan_data, x$pars, "automated", "freeman-tukey")
    sites <- data$sites
    sites[[data$species]] <- data$species_names[s]
    .sites_table(sites, x$stan_data, x$pars, r$pz, prob)
  })
  out <- do.call(rbind, out)
  # site by site, the species in the order of the model
  out <- out[order(match(out[[data$site]], data$sites[[data$site]])), , drop = FALSE]
  rownames(out) <- NULL
  structure(out, class = c("fp_sites", "data.frame"), prob = prob)
}

#' fp_ppc() for the multispecies model: the columns are site x species, the
#' discrepancy is summed over species, and p_species holds the p-value of each
#' species
#' @noRd
.fp_ppc_ms <- function(object, method, fit_stat, ndraws, seed) {
  data <- object$data
  dyn <- inherits(object, "fp_occu_ms_dyn")
  if (method == "verified" && object$stan_data$N1 == 0) {
    stop("The data of this multispecies fit have no verified occasions.", call. = FALSE)
  }
  if (!is.null(seed)) .set_seed(seed)
  sp <- if (dyn) .ms_dyn_species(object, ndraws) else .ms_species(object, ndraws)
  res <- purrr::imap(sp, function(x, s) {
    if (method == "verified" && x$stan_data$N1 == 0) return(NULL)
    if (dyn) {
      # site-seasons, with the states drawn over seasons
      fb <- .dyn_ffbs(x$stan_data, x$pars)
      r <- .ppc_core(fb$em$sd_u, fb$em$pars_u, method, fit_stat, z = fb$z)
      ids <- x$data$sites
      r$season <- ids[[data$season]][r$keep]
    } else {
      r <- .ppc_core(x$stan_data, x$pars, method, fit_stat)
      ids <- data$sites
    }
    r$site <- ids[[data$site]][r$keep]
    r$species <- rep(data$species_names[s], length(r$keep))
    r$p <- mean(r$fit_rep > r$fit_obs)
    r
  })
  names(res) <- data$species_names
  res <- purrr::compact(res)
  fit_obs <- Reduce(`+`, purrr::map(res, "fit_obs"))
  fit_rep <- Reduce(`+`, purrr::map(res, "fit_rep"))
  structure(
    list(y = unlist(purrr::map(res, "y"), use.names = FALSE),
         yrep = do.call(cbind, purrr::map(res, "yrep")),
         fit_obs = fit_obs, fit_rep = fit_rep, p_value = mean(fit_rep > fit_obs),
         site = unlist(purrr::map(res, "site"), use.names = FALSE),
         season = if (dyn) unlist(purrr::map(res, "season"), use.names = FALSE),
         species = unlist(purrr::map(res, "species"), use.names = FALSE),
         p_species = purrr::map_dbl(res, "p"),
         method = method, fit_stat = fit_stat),
    class = "fp_ppc"
  )
}

#' Predicted probabilities of a fitted multispecies model
#'
#' The occupancy probability or the false-positive rate of each species of
#' an [fp_occu_ms()] fit, from the coefficients of that species, as
#' [predict.fp_occu()] gives them for one species. Random effects on the
#' false-positive rate (`fp_group`, `random_fp`) are left out, as in
#' [predict.fp_occu()]. **In development**, as [fp_occu_ms()].
#'
#' @param object An `fp_occu_ms` object.
#' @param newdata Data frame with the covariates of the requested process.
#'   Without a column of species (the species column of the data), every row
#'   is predicted for every species in `species`; with it, each row for its
#'   own species. If missing, the sites used in the fit, for every species;
#'   for a false-positive rate with covariates measured on each occasion, the
#'   automated occasions of each species, with the covariates of their sites.
#' @param species Names of the species to predict when `newdata` has no
#'   column of species. The default, `NULL`, is every species.
#' @inheritParams predict.fp_occu
#' @return A data frame with the rows of `newdata` (repeated for each
#'   species when it has no column of species), the species column, and the
#'   posterior mean and credible interval of the probability; or, with
#'   `summary = FALSE`, the matrix of draws, with rows as draws and columns
#'   as the rows of that data frame.
#' @seealso [fp_occu_ms()], [predict.fp_occu()]
#' @export
#' @examplesIf instantiate::stan_cmdstan_exists()
#' \donttest{
#' s <- simulate_fp_ms(nspecies = 4, nsite = 60, seed = 1)
#' m <- fp_occu_ms(s$data, occ = ~ x, det = ~ bio, random_recorder = FALSE,
#'                 chains = 2, threads_per_chain = 1)
#' predict(m, newdata = data.frame(x = c(-1, 0, 1)))
#' }
predict.fp_occu_ms <- function(object, newdata, process = c("occ", "fp"), species = NULL,
                               prob = 0.95, summary = TRUE, ...) {
  process <- match.arg(process)
  d <- object$data
  sp_col <- d$species
  sp_names <- d$species_names
  if (process == "fp" && is.null(object$formulas$fp)) {
    stop("This multispecies model has no false-positive process.", call. = FALSE)
  }
  if (missing(newdata)) {
    newdata <- d$sites
    if (process == "fp" && isTRUE(object$stan_data$fp_by_row == 1)) {
      site_only <- setdiff(names(d$sites), names(d$auto))
      newdata <- cbind(d$auto, d$sites[match(d$auto[[d$site]], d$sites[[d$site]]),
                                       site_only, drop = FALSE])
    }
  }
  if (sp_col %in% names(newdata)) {
    if (!is.null(species)) {
      stop("Give `species` or a species column in `newdata`, not both.", call. = FALSE)
    }
    newdata[[sp_col]] <- as.character(newdata[[sp_col]])
  } else {
    species <- if (is.null(species)) sp_names else as.character(species)
    newdata <- newdata[rep(seq_len(nrow(newdata)), length(species)), , drop = FALSE]
    newdata[[sp_col]] <- rep(species, each = nrow(newdata) / length(species))
  }
  rownames(newdata) <- NULL
  s_row <- match(newdata[[sp_col]], sp_names)
  if (anyNA(s_row)) {
    stop("Unknown species: ", paste(unique(newdata[[sp_col]][is.na(s_row)]), collapse = ", "),
         ".", call. = FALSE)
  }

  des <- object$design[[process]]
  tt <- stats::delete.response(des$terms)
  mf <- stats::model.frame(tt, newdata, xlev = des$xlevels, na.action = stats::na.pass)
  if (anyNA(mf)) {
    stop("Missing values in the covariates of `newdata` for the multispecies fit.",
         call. = FALSE)
  }
  X <- stats::model.matrix(tt, mf, contrasts.arg = des$contrasts)
  dm <- .ms_draws(object, NULL)
  sd <- object$stan_data
  fl <- .ms_flags(sd)
  p <- matrix(NA_real_, nrow(dm), nrow(newdata))
  for (s in unique(s_row)) {
    rows <- which(s_row == s)
    B <- if (process == "occ") {
      dm[, sprintf("beta_sp[%d,%d]", seq_len(sd$Kbeta), s), drop = FALSE]
    } else {
      k <- seq_len(sd$Kfp)
      cbind(dm[, sprintf("alpha_sp[%d]", s)] - dm[, sprintf("gap_sp[%d]", s)],
            if (fl$fp_s) dm[, sprintf("gamma_sp[%d,%d]", k, s), drop = FALSE] else
              if (sd$Kfp > 0) dm[, sprintf("gamma_fp[%d]", k), drop = FALSE])
    }
    p[, rows] <- stats::plogis(B %*% t(X[rows, , drop = FALSE]))
  }
  if (!summary) return(p)
  a <- (1 - prob) / 2
  data.frame(
    newdata,
    estimate = colMeans(p),
    lower = apply(p, 2, stats::quantile, probs = a),
    upper = apply(p, 2, stats::quantile, probs = 1 - a),
    row.names = NULL
  )
}

#' Simulate data from a fitted multispecies model
#'
#' Generates new detections from an [fp_occu_ms()] fit, keeping the
#' structure of the original data (sites, occasions and their covariates,
#' recorders, which occasions were verified or checked), as
#' [simulate.fp_occu()] does for one species. **In development**, as
#' [fp_occu_ms()].
#'
#' @param object An `fp_occu_ms` object.
#' @inheritParams simulate.fp_occu
#' @return A list of `nsim` elements, each a list with `data` (an `fp_data`
#'   object with the structure and the species column of the original data)
#'   and `truth`: `pars`, the generating values of each species named as in
#'   [simulate.fp_occu()] with the species in brackets (`occ_x[species]`,
#'   `det_(Intercept)[species]`, `fp_(Intercept)[species]`, ...); `z`, the
#'   latent states, a matrix of sites by species; `p10_site`, the
#'   false-positive rate of each site and species, a matrix of the same
#'   shape; and `p10_bar`, its mean over sites for each species. All the
#'   species of a dataset take their values from the same posterior draw
#'   (or from the posterior means).
#' @seealso [fp_occu_ms()], [simulate_fp_ms()]
#' @export
#' @examplesIf instantiate::stan_cmdstan_exists()
#' \donttest{
#' s <- simulate_fp_ms(nspecies = 4, nsite = 60, seed = 1)
#' m <- fp_occu_ms(s$data, occ = ~ x, det = ~ bio, random_recorder = FALSE,
#'                 chains = 2, threads_per_chain = 1)
#' new <- simulate(m, nsim = 2, seed = 1)
#' new[[1]]$truth$pars
#' }
simulate.fp_occu_ms <- function(object, nsim = 1, seed = NULL,
                                truth = c("mean", "posterior"), ...) {
  truth <- match.arg(truth)
  data <- object$data
  gens <- .ms_species_gens(object)
  dm <- .ms_draws(object, NULL)
  if (!is.null(seed)) .set_seed(seed)
  purrr::map(seq_len(nsim), function(i) {
    # one posterior draw (or the means) for all the species
    row <- if (truth == "mean") .ms_mean_row(dm, object$stan_data)
           else dm[sample.int(nrow(dm), 1), , drop = FALSE]
    res <- purrr::imap(gens, function(g, s) {
      .simulate_from(g, .pick_pars(.ms_pars(row, object, g, s), "mean"))
    })
    names(res) <- data$species_names
    .ms_combine_sims(res, data)
  })
}

#' the posterior means as one draw; the random effects on logit(p10) and
#' logit(r11), whose
#' means are shrunk towards zero, drawn anew from their distributions with the
#' posterior mean of their standard deviation, as simulate.fp_occu() does
#' @noRd
.ms_mean_row <- function(dm, sd) {
  row <- matrix(colMeans(dm), 1, dimnames = list(NULL, colnames(dm)))
  for (re in list(c("v_raw", "sigma_v[1]"), c("t_raw", "sigma_t[1]"),
                 c("w_raw", "sigma_w[1]"))) {
    j <- grep(paste0("^", re[1], "\\["), colnames(row))
    if (length(j)) {
      row[, j] <- stats::rnorm(length(j), 0,
                               if (sd$centered == 1) row[, re[2]] else 1)
    }
  }
  row
}

#' the simulated data of each species (from .simulate_from()) as one
#' multispecies data set and its truth
#' @noRd
.ms_combine_sims <- function(res, data) {
  sp <- names(res)
  rows <- function(what) {
    tabs <- purrr::compact(purrr::map(res, function(r) r$data[[what]]))
    if (!length(tabs)) return(NULL)
    out <- do.call(rbind, tabs)
    rownames(out) <- NULL
    out
  }
  new <- withCallingHandlers(
    fp_data(auto = rows("auto"), sites = data$sites, verified = rows("verified"),
            site = data$site, y = data$y, recorder = data$recorder,
            confirmed = data$confirmed, species = data$species, season = data$season,
            season_covs = data$season_covs),
    crywolf_design_warning = function(w) invokeRestart("muffleWarning"))
  by_sp <- function(what) {
    m <- do.call(cbind, purrr::map(res, function(r) r$truth[[what]]))
    if (!is.null(m)) colnames(m) <- sp
    m
  }
  pars <- unlist(unname(purrr::imap(res, function(r, s) {
    stats::setNames(r$truth$pars, sprintf("%s[%s]", names(r$truth$pars), s))
  })))
  list(data = new,
       truth = list(pars = pars, z = by_sp("z"), p10_site = by_sp("p10_site"),
                    p10_bar = purrr::map_dbl(res, function(r) r$truth$p10_bar)))
}

# internal ---------------------------------------------------------------------

#' the data of species s alone, as an fp_data of fp_occu(): its rows of the
#' automated and verified tables (with the species column, kept for
#' simulate()) and its column of known presences
#' @noRd
.ms_species_data <- function(data, s) {
  sp <- data$species_names[s]
  keep <- function(df) {
    if (is.null(df)) return(NULL)
    df <- df[as.character(df[[data$species]]) == sp, , drop = FALSE]
    rownames(df) <- NULL
    df
  }
  d <- data
  d$auto <- keep(data$auto)
  d$verified <- keep(data$verified)
  d$known_present <- unname(as.matrix(data$known_present)[, s])
  d["species"] <- list(NULL)
  d["species_names"] <- list(NULL)
  d
}

#' for each species, what .simulate_from() and .ppc_core() need: its data,
#' the stan_data of fp_occu() for it, its design and occasions
#' @noRd
.ms_species_gens <- function(object) {
  f <- object$formulas
  purrr::map(seq_along(object$data$species_names), function(s) {
    d <- .ms_species_data(object$data, s)
    no_ver <- is.null(d$verified) || nrow(d$verified) == 0
    sl <- .muffle_design(.build_stan_data(d, f$occ, f$det, f$fp, object$random_recorder,
                                          object$priors, ver = if (no_ver) ~ 1 else f$ver))
    list(data = d, formulas = f, stan_data = sl$stan_data, design = sl$design,
         occasions = sl$occasions)
  })
}

#' the posterior draws of fp_occu_ms() that make the parameters of each
#' species, a matrix with one row per draw (ndraws of them, if given); `occ`
#' names the occupancy coefficients (those of fp_occu_ms_dyn() differ)
#' @noRd
.ms_draws <- function(object, ndraws, occ = "beta_sp") {
  sd <- object$stan_data
  fl <- .ms_flags(sd)
  vars <- c(occ, "alpha", "alpha_sp", "delta0",
            if (fl$fp) "gap_sp", if (sd$estimate_re == 1) "u",
            if (fl$fp && sd$Kfp > 0) "gamma_fp", if (fl$det) "alpha_sp_s",
            if (fl$fp_s) "gamma_sp", if (fl$ver) "delta_sp",
            if (isTRUE(sd$Kver_s > 0)) "delta_s",
            if (fl$group) c("sigma_v", "v_raw"), if (fl$unit) c("sigma_t", "t_raw"),
            if (fl$ver_re) c("sigma_w", "w_raw"))
  dm <- unclass(posterior::as_draws_matrix(object$fit$draws(variables = vars)))
  if (!is.null(ndraws) && ndraws < nrow(dm)) {
    dm <- dm[sort(sample.int(nrow(dm), ndraws)), , drop = FALSE]
  }
  dm
}

#' which terms vary by species and have values to vary
#' @noRd
.ms_flags <- function(sd) {
  fp <- sd$estimate_fp == 1
  list(fp = fp,
       det = isTRUE(sd$by_det == 1) && sd$Kalpha > 1,
       fp_s = isTRUE(sd$by_fp == 1) && fp && sd$Kfp > 0,
       ver = isTRUE(sd$by_ver == 1),
       group = isTRUE(sd$estimate_fp_group == 1),
       unit = isTRUE(sd$estimate_fp_re == 1),
       ver_re = isTRUE(sd$estimate_ver_re == 1))
}

#' the parameters of species s in the format of .ppc_pars(), from the draws
#' dm of fp_occu_ms(); gen is the generator of the species (.ms_species_gens()),
#' whose recorders and verified terms may be a subset of those of the model
#' @noRd
.ms_pars <- function(dm, object, gen, s) {
  sd <- object$stan_data
  des <- object$design
  fl <- .ms_flags(sd)
  S <- nrow(dm)
  cols <- function(v) dm[, grep(paste0("^", v, "(\\[|$)"), colnames(dm)), drop = FALSE]
  by_sp <- function(v, k) dm[, sprintf("%s[%d,%d]", v, k, s), drop = FALSE]
  alpha <- cols("alpha")
  alpha[, 1] <- dm[, sprintf("alpha_sp[%d]", s)]
  if (fl$det) alpha[, -1] <- by_sp("alpha_sp_s", seq_len(sd$Kalpha - 1))
  matched <- function(v, own, all) {
    j <- match(own, all)
    if (anyNA(j)) {
      stop("Species ", des$species[s], " has levels of `", v, "` the model does not have.",
           call. = FALSE)
    }
    cols(v)[, j, drop = FALSE]
  }
  gs <- gen$stan_data
  if (gs$Kalpha != sd$Kalpha || gs$Kfp != sd$Kfp) {
    stop("The rows of species ", des$species[s], " do not have every level of the ",
         "covariates of `det` or `fp`; give every species every occasion.", call. = FALSE)
  }
  list(
    beta = by_sp("beta_sp", seq_len(sd$Kbeta)),
    alpha = alpha,
    delta0 = if (fl$ver) dm[, sprintf("delta_sp[%d]", s)] else dm[, "delta0"],
    delta_s = if (isTRUE(gs$Kver_s > 0)) {
      matched("delta_s", gen$design$ver_names[-1], des$ver_names[-1])
    } else matrix(0, S, 0),
    u = if (sd$estimate_re == 1) matched("u", gen$design$recorders, des$recorders),
    gamma0 = if (fl$fp) dm[, sprintf("alpha_sp[%d]", s)] - dm[, sprintf("gap_sp[%d]", s)],
    gamma_fp = if (fl$fp_s) by_sp("gamma_sp", seq_len(sd$Kfp)) else
      if (fl$fp && sd$Kfp > 0) cols("gamma_fp") else matrix(0, S, 0),
    e_fp = .ms_fp_effects(dm, sd, s, fl),
    d_ver = if (fl$ver_re) .ms_unit_effect(dm, sd, s, "w_raw", "sigma_w")
  )
}

#' the random effects on logit(p10) of the sites of species s (S draws x
#' nsite): that of its cell (group of sites x species) plus that of its unit
#' @noRd
.ms_fp_effects <- function(dm, sd, s, fl) {
  if (!fl$group && !fl$unit) return(NULL)
  nsp <- sd$nspecies
  site <- seq_len(sd$nsite)
  e <- 0
  if (fl$group) e <- e + .ms_unit_effect(dm, sd, s, "v_raw", "sigma_v",
                                         (sd$group_site[site] - 1L) * nsp + s)
  if (fl$unit) e <- e + .ms_unit_effect(dm, sd, s, "t_raw", "sigma_t")
  unname(e)
}

#' a random effect of the sites of species s (S draws x nsite), from its raw
#' values raw[idx] (by default those of the units of species s) and its sd
#' @noRd
.ms_unit_effect <- function(dm, sd, s, raw, sigma,
                            idx = (seq_len(sd$nsite) - 1L) * sd$nspecies + s) {
  m <- dm[, sprintf("%s[%d]", raw, idx), drop = FALSE]
  unname(if (sd$centered == 1) m else m * dm[, sprintf("%s[1]", sigma)])
}

#' each species with its generator and its parameters in the same draws
#' @noRd
.ms_species <- function(object, ndraws) {
  dm <- .ms_draws(object, ndraws)
  purrr::imap(.ms_species_gens(object), function(g, s) {
    g$pars <- .ms_pars(dm, object, g, s)
    g
  })
}
