#' Simulate data for a dynamic multispecies false-positive occupancy model
#'
#' Generates one dataset from known parameters for [fp_occu_ms_dyn()]:
#' several species on the same sites, seasons and occasions, each with its
#' own initial occupancy, colonization, extinction, true detection and false
#' positives drawn from distributions of the community, as in the model.
#' **Experimental**, as [fp_occu_ms_dyn()].
#'
#' The site covariate `x` and the site-season covariate `rain` are
#' standardized normal draws, shared by the species; `rain` is returned in
#' `season_covs` of the data. Each species \eqn{s} has initial occupancy,
#' colonization and extinction coefficients drawn from Normal distributions
#' of the community: intercepts with means `qlogis(psi1)`, `qlogis(col)` and
#' `qlogis(ext)` and standard deviations `sd_psi1`, `sd_col` and `sd_ext`,
#' and slopes (of initial occupancy and extinction on `x`, of colonization on
#' `rain`) with means `b_psi1`, `b_col` and `b_ext` and standard deviation
#' `sd_b`. A transition into season \eqn{t} uses the covariates of season
#' \eqn{t}, as in [fp_occu_ms_dyn()]. True detection and false positives
#' follow [simulate_fp_ms()]: true-detection intercept \eqn{\alpha_s =
#' \alpha + \sigma_\alpha z_s} and gap \eqn{g_s = \mu_g \exp(\sigma_g z_s)},
#' with \eqn{z_s} standard normal, so that the false-positive rate of the
#' species is \eqn{\mathrm{logit}^{-1}(\alpha_s - g_s)}. A random subset of
#' site-seasons is verified, for every species, with detection probability
#' `r11`. There are no recorders and no detection covariates.
#'
#' @param nspecies Number of species.
#' @param nsite,nseason,nocc,frac_verified,nver As in [simulate_fp_dyn()];
#'   at least two seasons, so that colonization and extinction enter.
#' @param psi1,col,ext Community mean probabilities of initial occupancy (at
#'   the mean of `x`), colonization (at the mean of `rain`) and extinction (at
#'   the mean of `x`).
#' @param sd_psi1,sd_col,sd_ext Standard deviations among species of their
#'   logits.
#' @param b_psi1,b_col,b_ext Community mean slopes of initial occupancy on
#'   `x`, colonization on `rain` and extinction on `x` (logit scale).
#' @param sd_b Standard deviation among species of the three slopes.
#' @param p11,p10,sd_p11,sd_gap,r11 As in [simulate_fp_ms()].
#' @param seed Optional integer seed.
#'
#' @return A list of class `fp_sim_ms_dyn` with `data` (an `fp_data` object
#'   with the species column `species`, species named `sp1`, `sp2`, ..., the
#'   season column `season` and the season covariate `rain`) and `truth`:
#'   `pars`, the generating values named as the output of [fp_occu_ms_dyn()]
#'   with `psi1 = ~ x`, `col = ~ rain` and `ext = ~ x` (community values and
#'   the values of each species, `psi1_x[sp1]`, ...); `z`, the latent states,
#'   an array of sites by seasons by species; and `p10_bar`, the
#'   false-positive rate of each species.
#' @seealso [fp_occu_ms_dyn()], [simulate_fp_ms()], [simulate_fp_dyn()]
#' @export
#' @examples
#' s <- simulate_fp_ms_dyn(nspecies = 4, nsite = 50, nseason = 3, seed = 1)
#' s
simulate_fp_ms_dyn <- function(nspecies = 5, nsite = 100, nseason = 5, nocc = 4,
                               psi1 = 0.4, sd_psi1 = 1, b_psi1 = 0,
                               col = 0.2, sd_col = 0.5, b_col = 0,
                               ext = 0.2, sd_ext = 0.5, b_ext = 0, sd_b = 0.3,
                               p11 = 0.5, sd_p11 = 0.5, p10 = 0.05, sd_gap = 0.3,
                               r11 = 0.8, frac_verified = 0.2, nver = 2, seed = NULL) {
  args <- list(nspecies = nspecies, nsite = nsite, nseason = nseason, nocc = nocc,
               psi1 = psi1, sd_psi1 = sd_psi1, b_psi1 = b_psi1, col = col, sd_col = sd_col,
               b_col = b_col, ext = ext, sd_ext = sd_ext, b_ext = b_ext, sd_b = sd_b,
               p11 = p11, sd_p11 = sd_p11, p10 = p10, sd_gap = sd_gap, r11 = r11,
               frac_verified = frac_verified, nver = nver)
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
            frac_verified >= 0, frac_verified <= 1)
  if (!is.null(seed)) .set_seed(seed)
  x <- as.numeric(scale(stats::rnorm(nsite)))
  rain <- matrix(stats::rnorm(nsite * nseason), nsite, nseason)
  sp <- sprintf("sp%d", seq_len(nspecies))

  # coefficients of each species: rows (Intercept) and slope, columns species
  draw <- function(p, sd_int, b) {
    rbind(stats::qlogis(p) + sd_int * stats::rnorm(nspecies), b + sd_b * stats::rnorm(nspecies))
  }
  beta_psi1 <- draw(psi1, sd_psi1, b_psi1)
  beta_col <- draw(col, sd_col, b_col)
  beta_ext <- draw(ext, sd_ext, b_ext)
  alpha0 <- stats::qlogis(p11)
  mu_gap <- alpha0 - stats::qlogis(p10)
  alpha <- alpha0 + sd_p11 * stats::rnorm(nspecies)
  gap <- mu_gap * exp(sd_gap * stats::rnorm(nspecies))

  # occupancy states, sites x seasons x species
  z <- array(0L, c(nsite, nseason, nspecies),
             dimnames = list(as.character(seq_len(nsite)), as.character(seq_len(nseason)), sp))
  for (s in seq_len(nspecies)) {
    z[, 1, s] <- stats::rbinom(nsite, 1, stats::plogis(beta_psi1[1, s] + beta_psi1[2, s] * x))
    for (t in seq_len(nseason)[-1]) {
      p_col <- stats::plogis(beta_col[1, s] + beta_col[2, s] * rain[, t])
      p_ext <- stats::plogis(beta_ext[1, s] + beta_ext[2, s] * x)
      z[, t, s] <- stats::rbinom(nsite, 1, ifelse(z[, t - 1, s] == 1, 1 - p_ext, p_col))
    }
  }

  # automated occasions of every species
  auto <- expand.grid(site = seq_len(nsite), season = seq_len(nseason),
                      occasion = seq_len(nocc), s = seq_len(nspecies))
  zi <- z[cbind(auto$site, auto$season, auto$s)]
  auto$y <- stats::rbinom(nrow(auto), 1, ifelse(zi == 1, stats::plogis(alpha[auto$s]),
                                                stats::plogis(alpha[auto$s] - gap[auto$s])))
  # a factor, so that fp_data() keeps the species in the order of the truth
  # (sp1, sp2, ..., sp10) rather than sorting them (sp1, sp10, sp2, ...)
  auto$species <- factor(sp[auto$s], levels = sp)
  auto$s <- NULL

  # verified occasions at a random subset of site-seasons, for every species
  units <- expand.grid(site = seq_len(nsite), season = seq_len(nseason))
  units <- units[stats::runif(nrow(units)) < frac_verified, , drop = FALSE]
  verified <- units[rep(seq_len(nrow(units)), each = nver), , drop = FALSE]
  verified$occasion <- rep(seq_len(nver), nrow(units))
  verified <- verified[rep(seq_len(nrow(verified)), nspecies), , drop = FALSE]
  s_ver <- rep(seq_len(nspecies), each = nrow(verified) / nspecies)
  verified$y <- stats::rbinom(nrow(verified), 1,
                              r11 * z[cbind(verified$site, verified$season, s_ver)])
  verified$species <- factor(sp[s_ver], levels = sp)
  rownames(verified) <- NULL

  season_covs <- data.frame(site = rep(seq_len(nsite), nseason),
                            season = rep(seq_len(nseason), each = nsite),
                            rain = as.vector(rain))
  data <- withCallingHandlers(
    fp_data(auto = auto, sites = data.frame(site = seq_len(nsite), x = x),
            verified = if (nrow(verified)) verified, season = "season",
            season_covs = season_covs, species = "species"),
    crywolf_design_warning = function(w) invokeRestart("muffleWarning"))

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
  pars <- c(proc,
            `det_(Intercept)` = alpha0, `sd_det_(Intercept)` = sd_p11,
            `fp_(Intercept)` = alpha0 - mu_gap, fp_gap = mu_gap, sd_log_fp_gap = sd_gap,
            `verified_(Intercept)` = stats::qlogis(r11),
            proc_sp,
            stats::setNames(alpha, sprintf("det_(Intercept)[%s]", sp)),
            stats::setNames(gap, sprintf("fp_gap[%s]", sp)),
            stats::setNames(stats::plogis(alpha), sprintf("p11_ref[%s]", sp)),
            stats::setNames(stats::plogis(alpha - gap), sprintf("p10_ref[%s]", sp)))
  structure(list(data = data,
                 truth = list(pars = pars, z = z,
                              p10_bar = stats::setNames(stats::plogis(alpha - gap), sp))),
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
