#' Simulate data for a dynamic multispecies false-positive occupancy model
#'
#' Generates one dataset from known parameters for [fp_occu_ms_dyn()]:
#' several species on the same sites, seasons and occasions, each with its
#' own initial occupancy, colonization, extinction, true detection and false
#' positives drawn from distributions of the community, as in the model.
#' **Experimental**, as [fp_occu_ms_dyn()].
#'
#' The design comes from [simulate_fp_dyn()] and is shared by the species:
#' the site covariate `x` and the site-season covariate `rain` (standardized
#' normal draws, `rain` in `season_covs` of the data), the occasions, which
#' site-seasons are verified and, with `frac_confirmed > 0`, which automated
#' occasions are checked under the observation-confirmation design. Each
#' species \eqn{s} has initial occupancy, colonization and extinction
#' coefficients drawn from Normal distributions of the community: intercepts
#' with means `qlogis(psi1)`, `qlogis(col)` and `qlogis(ext)` and standard
#' deviations `sd_psi1`, `sd_col` and `sd_ext`, and slopes (of initial
#' occupancy and extinction on `x`, of colonization on `rain`) with means
#' `b_psi1`, `b_col` and `b_ext` and standard deviation `sd_b`. A transition
#' into season \eqn{t} uses the covariates of season \eqn{t}, as in
#' [fp_occu_ms_dyn()]. True detection and false positives follow
#' [simulate_fp_ms()]: true-detection intercept \eqn{\alpha_s = \alpha +
#' \sigma_\alpha z_s} and gap \eqn{g_s = \mu_g \exp(\sigma_g z_s)}, with
#' \eqn{z_s} standard normal, so that the false-positive rate of the species
#' at the reference is \eqn{\mathrm{logit}^{-1}(\alpha_s - g_s)}. Given its
#' values, the detections of each species are drawn by the code of
#' [simulate.fp_occu_dyn()].
#'
#' The observation options of [fp_occu_ms_dyn()] have their own arguments,
#' all off by default: slopes of true detection and of the false-positive
#' rate on `x` (`b_det`, `b_fp`), which vary by species with `sd_b_det` and
#' `sd_b_fp` (`by_species = c("det", "fp")`); an intercept of the verified
#' method that varies by species with `sd_ver` (`by_species = "ver"`);
#' random effects on the logit of the false-positive rate for each group of
#' sites and species (`ngroup`, `sd_fp_group`: `fp_group = "group"`) and for
#' each site and species (`sd_fp_site`: `random_fp = TRUE`); and a random
#' effect on the logit of the verified detection probability for each site
#' and species (`sd_ver_site`: `random_ver = TRUE`). As in the model, these
#' effects belong to sites and are shared by their seasons. There are no
#' recorders.
#'
#' @param nspecies Number of species.
#' @param nsite,nseason,nocc,frac_verified,nver,frac_confirmed As in
#'   [simulate_fp_dyn()]; at least two seasons, so that colonization and
#'   extinction enter.
#' @param psi1,col,ext Community mean probabilities of initial occupancy (at
#'   the mean of `x`), colonization (at the mean of `rain`) and extinction (at
#'   the mean of `x`).
#' @param sd_psi1,sd_col,sd_ext Standard deviations among species of their
#'   logits.
#' @param b_psi1,b_col,b_ext Community mean slopes of initial occupancy on
#'   `x`, colonization on `rain` and extinction on `x` (logit scale).
#' @param sd_b Standard deviation among species of the three slopes.
#' @param p11,p10,sd_p11,sd_gap As in [simulate_fp_ms()].
#' @param r11 Detection probability of the verified method (at
#'   `verified_(Intercept)` of the community).
#' @param b_det,b_fp Community slopes of true detection and of the
#'   false-positive rate on `x` (logit scale). 0 by default: no slope.
#' @param sd_b_det,sd_b_fp Standard deviations among species of these slopes.
#'   0 by default: shared by the species.
#' @param sd_ver Standard deviation among species of the intercept of the
#'   verified method. 0 by default: shared.
#' @param ngroup Optional number of groups of sites (column `group` of the
#'   sites, assigned at random in equal numbers).
#' @param sd_fp_group,sd_fp_site Standard deviations of random effects on the
#'   logit of the false-positive rate for each group and species (needs
#'   `ngroup`) and for each site and species. 0 by default.
#' @param sd_ver_site Standard deviation of a random effect on the logit of
#'   the verified detection probability for each site and species. 0 by
#'   default.
#' @param psi1_rare,col_rare Optional initial occupancy and colonization
#'   probabilities of the first species at the mean of `x` and of `rain`, in
#'   place of its draws from the community, to make it rare (its slopes and
#'   its extinction are still drawn).
#' @param seed Optional integer seed.
#'
#' @return A list of class `fp_sim_ms_dyn` with `data` (an `fp_data` object
#'   with the species column `species`, species named `sp1`, `sp2`, ..., the
#'   season column `season`, the season covariate `rain` and, with `ngroup`,
#'   the column `group` of the sites) and `truth`: `pars`, the generating
#'   values named as the output of [fp_occu_ms_dyn()] with `psi1 = ~ x`,
#'   `col = ~ rain`, `ext = ~ x`, and `det = ~ x` or `fp = ~ x` when they
#'   have slopes (community values and the values of each species,
#'   `psi1_x[sp1]`, ...); `z`, the latent states, an array of sites by
#'   seasons by species; and `p10_bar`, the mean false-positive rate of each
#'   species over its site-seasons.
#' @seealso [fp_occu_ms_dyn()], [simulate_fp_ms()], [simulate_fp_dyn()]
#' @export
#' @examples
#' s <- simulate_fp_ms_dyn(nspecies = 4, nsite = 50, nseason = 3, seed = 1)
#' s
#' # with the observation options of fp_occu_ms_dyn()
#' s2 <- simulate_fp_ms_dyn(nspecies = 4, nsite = 50, nseason = 3, sd_ver = 0.5,
#'                          ngroup = 5, sd_fp_group = 0.5, sd_ver_site = 1, seed = 1)
simulate_fp_ms_dyn <- function(nspecies = 5, nsite = 100, nseason = 5, nocc = 4,
                               psi1 = 0.4, sd_psi1 = 1, b_psi1 = 0,
                               col = 0.2, sd_col = 0.5, b_col = 0,
                               ext = 0.2, sd_ext = 0.5, b_ext = 0, sd_b = 0.3,
                               p11 = 0.5, sd_p11 = 0.5, p10 = 0.05, sd_gap = 0.3,
                               r11 = 0.8, frac_verified = 0.2, nver = 2,
                               b_det = 0, sd_b_det = 0, b_fp = 0, sd_b_fp = 0, sd_ver = 0,
                               ngroup = NULL, sd_fp_group = 0, sd_fp_site = 0,
                               sd_ver_site = 0, frac_confirmed = 0, psi1_rare = NULL,
                               col_rare = NULL, seed = NULL) {
  args <- list(nspecies = nspecies, nsite = nsite, nseason = nseason, nocc = nocc,
               psi1 = psi1, sd_psi1 = sd_psi1, b_psi1 = b_psi1, col = col, sd_col = sd_col,
               b_col = b_col, ext = ext, sd_ext = sd_ext, b_ext = b_ext, sd_b = sd_b,
               p11 = p11, sd_p11 = sd_p11, p10 = p10, sd_gap = sd_gap, r11 = r11,
               frac_verified = frac_verified, nver = nver, b_det = b_det,
               sd_b_det = sd_b_det, b_fp = b_fp, sd_b_fp = sd_b_fp, sd_ver = sd_ver,
               sd_fp_group = sd_fp_group, sd_fp_site = sd_fp_site,
               sd_ver_site = sd_ver_site, frac_confirmed = frac_confirmed)
  if (!is.null(ngroup)) args$ngroup <- ngroup
  if (!is.null(psi1_rare)) args$psi1_rare <- psi1_rare
  if (!is.null(col_rare)) args$col_rare <- col_rare
  bad <- names(args)[!vapply(args, function(v) is.numeric(v) && length(v) == 1 &&
                                       is.finite(v), logical(1))]
  if (length(bad)) {
    stop("Argument(s) ", paste0("`", bad, "`", collapse = ", "),
         " must be single finite numbers.", call. = FALSE)
  }
  stopifnot(nspecies >= 1, nsite >= 2, nseason >= 2, nocc >= 1, nver >= 1,
            psi1 > 0, psi1 < 1, col > 0, col < 1, ext > 0, ext < 1,
            p11 > 0, p11 < 1, p10 > 0, p10 < p11, r11 > 0, r11 <= 1,
            sd_psi1 >= 0, sd_col >= 0, sd_ext >= 0, sd_b >= 0, sd_p11 >= 0, sd_gap >= 0,
            sd_b_det >= 0, sd_b_fp >= 0, sd_ver >= 0, sd_fp_group >= 0, sd_fp_site >= 0,
            sd_ver_site >= 0, frac_verified >= 0, frac_verified <= 1,
            frac_confirmed >= 0, frac_confirmed <= 1,
            is.null(ngroup) || (ngroup >= 2 && ngroup <= nsite),
            is.null(psi1_rare) || (psi1_rare > 0 && psi1_rare < 1),
            is.null(col_rare) || (col_rare > 0 && col_rare < 1))
  if (sd_fp_group > 0 && is.null(ngroup)) stop("`sd_fp_group` needs `ngroup`.", call. = FALSE)
  if ((sd_ver > 0 || sd_ver_site > 0) && frac_verified == 0) {
    stop("`sd_ver` and `sd_ver_site` need verified occasions (`frac_verified > 0`).",
         call. = FALSE)
  }
  if (!is.null(seed)) .set_seed(seed)
  # the shared design (covariates, occasions, verified site-seasons, checked
  # occasions); its detections are replaced below, and the warnings of
  # fp_data() about them are not for the user
  template <- withCallingHandlers(
    simulate_fp_dyn(nsite = nsite, nseason = nseason, nocc = nocc,
                    frac_verified = frac_verified, nver = nver,
                    frac_confirmed = frac_confirmed)$data,
    crywolf_design_warning = function(w) invokeRestart("muffleWarning"))
  use_det <- b_det != 0 || sd_b_det > 0
  use_fp <- b_fp != 0 || sd_b_fp > 0
  sp <- sprintf("sp%d", seq_len(nspecies))

  # coefficients of each species: rows (Intercept) and slope, columns species
  draw <- function(p, sd_int, b) {
    rbind(stats::qlogis(p) + sd_int * stats::rnorm(nspecies), b + sd_b * stats::rnorm(nspecies))
  }
  beta_psi1 <- draw(psi1, sd_psi1, b_psi1)
  beta_col <- draw(col, sd_col, b_col)
  beta_ext <- draw(ext, sd_ext, b_ext)
  if (!is.null(psi1_rare)) beta_psi1[1, 1] <- stats::qlogis(psi1_rare)
  if (!is.null(col_rare)) beta_col[1, 1] <- stats::qlogis(col_rare)
  alpha0 <- stats::qlogis(p11)
  mu_gap <- alpha0 - stats::qlogis(p10)
  delta0 <- stats::qlogis(r11)
  alpha <- alpha0 + sd_p11 * stats::rnorm(nspecies)
  gap <- mu_gap * exp(sd_gap * stats::rnorm(nspecies))
  # the options, drawn after everything else and only when used, so that the
  # other draws do not depend on them
  a_det <- if (use_det) b_det + sd_b_det * stats::rnorm(nspecies)
  g_fp <- if (use_fp) b_fp + sd_b_fp * stats::rnorm(nspecies)
  delta <- rep(delta0, nspecies)
  if (sd_ver > 0) delta <- delta + sd_ver * stats::rnorm(nspecies)
  e_fp <- matrix(0, nsite, nspecies)
  if (!is.null(ngroup)) {
    template$sites$group <- sample(rep_len(seq_len(ngroup), nsite))
    if (sd_fp_group > 0) {
      v <- matrix(stats::rnorm(ngroup * nspecies, 0, sd_fp_group), ngroup)
      e_fp <- e_fp + v[template$sites$group, , drop = FALSE]
    }
  }
  if (sd_fp_site > 0) e_fp <- e_fp + stats::rnorm(nsite * nspecies, 0, sd_fp_site)
  d_ver <- if (sd_ver_site > 0) matrix(stats::rnorm(nsite * nspecies, 0, sd_ver_site), nsite)

  # the generator of fp_occu_dyn() for the design, as simulate.fp_occu_ms_dyn()
  # builds it for each species
  sl <- .muffle_design(.build_dyn_stan_data(template, ~ x, ~ rain, ~ x,
                                            if (use_det) ~ x else ~ 1,
                                            if (use_fp) ~ x else ~ 1, FALSE, fp_priors()))
  sd <- sl$stan_data
  sd_u <- sd
  sd_u$nsite <- sd$nunit
  gen <- list(data = .dyn_units(template), stan_data = sd_u, design = sl$design,
              occasions = sl$occasions)
  res <- purrr::map(seq_len(nspecies), function(s) {
    p <- list(beta = beta_psi1[, s], beta_col = beta_col[, s], beta_ext = beta_ext[, s],
              alpha = c(alpha[s], a_det[s]), gamma0 = alpha[s] - gap[s],
              gamma_fp = if (use_fp) g_fp[s] else numeric(0), delta0 = delta[s],
              delta_s = numeric(0), e_fp = if (any(e_fp != 0)) e_fp[, s],
              d_ver = d_ver[, s])
    sim <- .simulate_dyn_core(gen, sd, p)
    tag <- function(df) {
      if (is.null(df)) return(NULL)
      # a factor, so that fp_data() keeps the species in the order of the
      # truth (sp1, sp2, ..., sp10) rather than sorting them
      df$species <- factor(rep(sp[s], nrow(df)), levels = sp)
      df
    }
    list(data = list(auto = tag(sim$auto), verified = tag(sim$verified)),
         truth = list(pars = sim$pars, z = sim$z, p10_bar = sim$p10_bar))
  })
  names(res) <- sp
  sims <- .ms_combine_sims(purrr::map(res, function(r) {
    list(data = r$data, truth = list(pars = r$truth$pars, p10_bar = r$truth$p10_bar))
  }), utils::modifyList(template, list(species = "species")))
  z <- array(unlist(purrr::map(res, function(r) r$truth$z)), c(nsite, nseason, nspecies),
             dimnames = list(as.character(seq_len(nsite)), as.character(seq_len(nseason)), sp))

  has_ver <- !is.null(sims$data$verified) && nrow(sims$data$verified) > 0
  terms <- list(psi1 = c("(Intercept)", "x"), col = c("(Intercept)", "rain"),
                ext = c("(Intercept)", "x"))
  coefs <- list(psi1 = beta_psi1, col = beta_col, ext = beta_ext)
  means <- list(psi1 = c(stats::qlogis(psi1), b_psi1), col = c(stats::qlogis(col), b_col),
                ext = c(stats::qlogis(ext), b_ext))
  sds <- list(psi1 = c(sd_psi1, sd_b), col = c(sd_col, sd_b), ext = c(sd_ext, sd_b))
  proc <- unlist(lapply(names(terms), function(p) {
    nm <- paste0(p, "_", terms[[p]])
    c(stats::setNames(means[[p]], nm), stats::setNames(sds[[p]], paste0("sd_", nm)))
  }))
  proc_sp <- unlist(lapply(names(terms), function(p) {
    stats::setNames(as.vector(coefs[[p]]),
                    sprintf("%s_%s[%s]", p, terms[[p]], rep(sp, each = 2)))
  }))
  by_sp <- function(x, name) stats::setNames(x, sprintf("%s[%s]", name, sp))
  # as in fp_occu_ms(): under observation confirmation, p11 includes the
  # false observations at occupied sites
  p11_sp <- if (frac_confirmed > 0) 1 - (1 - stats::plogis(alpha)) * (1 - stats::plogis(alpha - gap))
            else stats::plogis(alpha)
  pars <- c(proc,
            `det_(Intercept)` = alpha0, if (use_det) c(det_x = b_det),
            `sd_det_(Intercept)` = sd_p11, if (sd_b_det > 0) c(sd_det_x = sd_b_det),
            `fp_(Intercept)` = alpha0 - mu_gap, if (use_fp) c(fp_x = b_fp),
            fp_gap = mu_gap, sd_log_fp_gap = sd_gap, if (sd_b_fp > 0) c(sd_fp_x = sd_b_fp),
            # as in the model, no verified method without verified occasions
            if (has_ver) c(`verified_(Intercept)` = delta0),
            if (has_ver && sd_ver > 0) c(`sd_verified_(Intercept)` = sd_ver),
            if (sd_fp_group > 0) c(sd_fp_group = sd_fp_group),
            if (sd_fp_site > 0) c(sd_fp_site = sd_fp_site),
            if (has_ver && sd_ver_site > 0) c(sd_verified_site = sd_ver_site),
            proc_sp,
            by_sp(alpha, "det_(Intercept)"),
            if (sd_b_det > 0) by_sp(a_det, "det_x"),
            by_sp(gap, "fp_gap"),
            if (sd_b_fp > 0) by_sp(g_fp, "fp_x"),
            if (has_ver && sd_ver > 0) c(by_sp(delta, "verified_(Intercept)"),
                              by_sp(stats::plogis(delta), "p_verified")),
            by_sp(p11_sp, "p11_ref"),
            by_sp(stats::plogis(alpha - gap), "p10_ref"))
  structure(list(data = sims$data,
                 truth = list(pars = pars, z = z, p10_bar = sims$truth$p10_bar)),
            class = "fp_sim_ms_dyn")
}

#' @export
print.fp_sim_ms_dyn <- function(x, ...) {
  z <- x$truth$z
  cat(sprintf("<fp_sim_ms_dyn> %d species at %d sites over %d seasons\n",
              dim(z)[3], dim(z)[1], dim(z)[2]))
  occ <- apply(z, c(3, 2), mean)
  colnames(occ) <- paste0("season_", colnames(occ))
  print(data.frame(species = rownames(occ), occ, p10 = unname(x$truth$p10_bar),
                   check.names = FALSE),
        digits = 3, row.names = FALSE)
  print(x$data)
  invisible(x)
}
