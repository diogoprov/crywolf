# Outputs of the dynamic multispecies model ------------------------------------
#
# Given its parameters, each species of fp_occu_ms_dyn() is an fp_occu_dyn()
# model of its own rows (the likelihood test of
# tests/testthat/test-fp_occu_ms_dyn.R), so fp_sites(), fp_richness(),
# fp_ppc() and simulate() run the code of fp_occu_dyn() species by species,
# with the values of that species in each posterior draw: the states of each
# species are drawn over seasons by forward filtering, backward sampling
# (.dyn_ffbs()). The draws are the same for every species, so that
# quantities summed over species (richness) keep their joint posterior.

#' Simulate data from a fitted dynamic multispecies model
#'
#' Generates new detections from an [fp_occu_ms_dyn()] fit, keeping the
#' structure of the original data (sites, seasons, occasions and their
#' covariates, recorders, which site-seasons were verified), as
#' [simulate.fp_occu_dyn()] does for one species. The states of each species
#' are drawn anew over seasons, from its initial occupancy, colonization and
#' extinction. **Experimental**, as [fp_occu_ms_dyn()].
#'
#' @param object An `fp_occu_ms_dyn` object.
#' @inheritParams simulate.fp_occu
#' @return A list of `nsim` elements, each a list with `data` (an `fp_data`
#'   object with the structure, the species and the season columns of the
#'   original data) and `truth`: `pars`, the generating values of each
#'   species named as in [simulate.fp_occu_dyn()] with the species in
#'   brackets (`psi1_(Intercept)[species]`, `col_(Intercept)[species]`, ...);
#'   `z`, the latent states, an array of sites by seasons by species;
#'   `p10_site`, the false-positive rate of each site-season (rows, site by
#'   site with the seasons in order) and species (columns); and `p10_bar`,
#'   its mean for each species. All the species of a dataset take their
#'   values from the same posterior draw (or from the posterior means).
#' @seealso [fp_occu_ms_dyn()], [simulate_fp_ms_dyn()]
#' @export
#' @examplesIf instantiate::stan_cmdstan_exists()
#' \donttest{
#' s <- simulate_fp_ms_dyn(nspecies = 4, nsite = 40, nseason = 3, seed = 1)
#' m <- fp_occu_ms_dyn(s$data, chains = 2, threads_per_chain = 1)
#' new <- simulate(m, nsim = 2, seed = 1)
#' new[[1]]$truth$pars
#' }
simulate.fp_occu_ms_dyn <- function(object, nsim = 1, seed = NULL,
                                    truth = c("mean", "posterior"), ...) {
  truth <- match.arg(truth)
  data <- object$data
  gens <- .ms_dyn_species_gens(object)
  dm <- .ms_dyn_draws(object, NULL)
  if (!is.null(seed)) .set_seed(seed)
  purrr::map(seq_len(nsim), function(i) {
    # one posterior draw (or the means) for all the species
    row <- if (truth == "mean") .ms_mean_row(dm, object$stan_data)
           else dm[sample.int(nrow(dm), 1), , drop = FALSE]
    res <- purrr::imap(gens, function(g, s) {
      p <- .pick_pars(.ms_dyn_pars(row, object, g, s), "mean")
      sd_u <- g$stan_data
      sd_u$nsite <- sd_u$nunit
      sim <- .simulate_dyn_core(list(data = g$data, stan_data = sd_u, design = g$design,
                                     occasions = g$occasions), g$stan_data, p)
      # the states in the order of the site-seasons, as p10_site
      list(data = list(auto = sim$auto, verified = sim$verified),
           truth = list(pars = sim$pars, z = as.vector(t(sim$z)),
                        p10_site = sim$p10_site, p10_bar = sim$p10_bar))
    })
    names(res) <- data$species_names
    out <- .ms_combine_sims(res, data)
    nt <- length(data$seasons)
    nsite <- nrow(data$sites)
    out$truth$z <- aperm(array(out$truth$z, c(nt, nsite, length(gens)),
                               dimnames = list(as.character(data$seasons),
                                               as.character(data$sites[[data$site]]),
                                               data$species_names)),
                         c(2, 1, 3))
    out
  })
}

#' fp_sites() for the dynamic multispecies model: one row per site, season
#' and species
#' @noRd
.fp_sites_ms_dyn <- function(object, prob, ndraws, seed) {
  if (!is.null(seed)) .set_seed(seed)
  data <- object$data
  if (data$species %in% names(data$sites)) {
    stop("The sites table already has a column `", data$species, "`, the species ",
         "column; rename it before calling fp_sites().", call. = FALSE)
  }
  sp <- .ms_dyn_species(object, ndraws)
  out <- purrr::imap(sp, function(x, s) {
    units <- x$data$sites
    units[[data$species]] <- data$species_names[s]
    .dyn_sites_table(units, x$stan_data, x$pars, .dyn_ffbs(x$stan_data, x$pars), prob,
                     "; rename them before calling fp_sites().")
  })
  out <- do.call(rbind, out)
  # site by site, the seasons in order, the species in the order of the model
  # (order() is stable, and the rows are species by species)
  out <- out[order(out$.unit), , drop = FALSE]
  out$.unit <- NULL
  rownames(out) <- NULL
  structure(out, class = c("fp_sites", "data.frame"), prob = prob)
}

#' fp_richness() for the dynamic multispecies model: the states of each
#' species drawn by FFBS, summed over species in each site-season
#' @noRd
.richness_ms_dyn <- function(object, ndraws) {
  sp <- .ms_dyn_species(object, ndraws)
  z <- psi <- detected <- verified <- 0
  for (x in sp) {
    sd <- x$stan_data
    z <- z + .dyn_ffbs(sd, x$pars)$z
    psi <- psi + .dyn_psi(sd, x$pars)
    detected <- detected + (tabulate(rep(sd$site2, sd$y2), nbins = sd$nunit) > 0)
    verified <- verified + (sd$known_present == 1)
  }
  sites <- sp[[1]]$data$sites
  sites$.unit <- NULL
  list(sites = sites, z = z, psi = psi, detected = detected, verified = verified)
}

# internal ---------------------------------------------------------------------

#' for each species, what .dyn_ffbs(), .ppc_core() and .simulate_dyn_core()
#' need: its site-season units (.dyn_units()), the stan_data of
#' fp_occu_dyn() for it, its design and occasions
#' @noRd
.ms_dyn_species_gens <- function(object) {
  f <- object$formulas
  purrr::map(seq_along(object$data$species_names), function(s) {
    d <- .ms_species_data(object$data, s)
    no_ver <- is.null(d$verified) || nrow(d$verified) == 0
    sl <- .muffle_design(.build_dyn_stan_data(d, f$psi1, f$col, f$ext, f$det, f$fp,
                                              object$random_recorder, object$priors,
                                              ver = if (no_ver || is.null(f$ver)) ~ 1 else f$ver))
    list(data = .dyn_units(d), stan_data = sl$stan_data, design = sl$design,
         occasions = sl$occasions)
  })
}

#' the posterior draws of fp_occu_ms_dyn() that make the parameters of each
#' species, with the coefficients of initial occupancy named beta_sp, as
#' those of occupancy in fp_occu_ms(), for .ms_pars()
#' @noRd
.ms_dyn_draws <- function(object, ndraws) {
  dm <- .ms_draws(object, ndraws, occ = c("beta_psi1", "beta_col", "beta_ext"))
  colnames(dm) <- sub("^beta_psi1\\[", "beta_sp[", colnames(dm))
  dm
}

#' the parameters of species s in the format of .dyn_pars(), from the draws
#' dm of .ms_dyn_draws(): those of the observation model by .ms_pars(),
#' plus the coefficients of colonization and extinction of the species. The
#' random effects on logit(p10) and logit(r11) belong to sites (shared by
#' the seasons, as in fp_occu_ms_dyn.stan), so .ms_pars() sees the sites in
#' place of the site-seasons and returns them by site, as .dyn_emissions()
#' and .simulate_dyn_core() take them.
#' @noRd
.ms_dyn_pars <- function(dm, object, gen, s) {
  sd <- object$stan_data
  ref <- object
  ref$stan_data$Kbeta <- sd$Kpsi1
  ref$stan_data$nsite <- sd$nsite_phys
  ref$stan_data$group_site <- sd$group_site[(seq_len(sd$nsite_phys) - 1L) * sd$nseason + 1L]
  p <- .ms_pars(dm, ref, gen, s)
  p$beta_col <- dm[, sprintf("beta_col[%d,%d]", seq_len(sd$Kcol), s), drop = FALSE]
  p$beta_ext <- dm[, sprintf("beta_ext[%d,%d]", seq_len(sd$Kext), s), drop = FALSE]
  p
}

#' each species with its generator and its parameters in the same draws
#' @noRd
.ms_dyn_species <- function(object, ndraws) {
  dm <- .ms_dyn_draws(object, ndraws)
  purrr::imap(.ms_dyn_species_gens(object), function(g, s) {
    g$pars <- .ms_dyn_pars(dm, object, g, s)
    g
  })
}
