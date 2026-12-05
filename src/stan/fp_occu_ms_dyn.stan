// ============================================================================
// Dynamic multispecies false-positive occupancy model (fp_occu_ms_dyn()).
// The occupancy of each site x species follows, over seasons, the two-state
// chain of fp_occu_dyn.stan, with the coefficients of initial occupancy,
// colonization and extinction of each species drawn from distributions of
// the community:
//
//   z_is1 ~ Bernoulli(psi1_is)
//   z_ist ~ Bernoulli(z_is,t-1 (1 - eps_ist) + (1 - z_is,t-1) gam_ist)
//   logit(psi1_is) = Xpsi1_i beta_psi1_s        (one row per site)
//   logit(gam_ist) = Xcol_it beta_col_s         (one row per site-season;
//   logit(eps_ist) = Xext_it beta_ext_s          rows of season 1 unused)
//   beta_psi1_s[k] = mu_psi1[k] + sigma_psi1[k] zp[k, s],   zp ~ Normal(0, 1)
//
// and likewise for col (zc) and ext (ze). With centered_occ = 1, zp, zc and
// ze hold the coefficients themselves, drawn from Normal(mu, sigma): the
// centred parametrization, which takes far fewer steps when every species
// has many occasions.
//
// The data are those of fp_occu_ms.stan with each site-season as a site:
// units are numbered ((site - 1) * nseason + season - 1) * nspecies + species,
// so the units of a site are contiguous, and the units of one site x species
// are nspecies apart. The observation model, its options, its
// parametrizations (centered) and its parameters are those of
// fp_occu_ms.stan; its header describes them. One difference: the random
// effects of the units on logit(p10) (t, estimate_fp_re) and on logit(r11)
// (w, estimate_ver_re) belong to each site x species and are shared by its
// seasons, as the site effects of fp_occu_dyn.stan; the groups of sites
// (fp_group) are groups of sites, so their cells too are shared by the
// seasons. The sum over sites
// runs with reduce_sum(), in slices of grainsize sites with all their species
// and seasons; within a site, the forward algorithm of fp_occu_dyn.stan runs
// for each species. With one season the log-likelihood equals that of
// fp_occu_ms.stan (psi1 in place of the occupancy); with one species and the
// species deviations at 0, that of fp_occu_dyn.stan.
// ============================================================================
functions {
#include fp_emissions.stanfunctions

  // Marginal log-likelihood of the site x species chains of sites a to b
  // (site-major, species within site), with the states summed out by the
  // forward algorithm over seasons. The logits of initial occupancy (by
  // site) and of colonization and extinction (by site-season, site-major)
  // are computed here for the sites of the slice only, from the designs
  // (data) and the coefficients of the species (columns), so that
  // reduce_sum() does not copy logits of every site into each slice.
  vector chain_loglik(int a, int b, int nseason, int nspecies, matrix Xpsi1,
                      matrix Xcol, matrix Xext, matrix beta_psi1, matrix beta_col,
                      matrix beta_ext, vector alpha, real gamma0,
                      vector gamma_fp, vector e_fp, vector u, vector d_det, real delta0,
                      vector delta_s, matrix alpha_dev, matrix gamma_dev, vector d_ver,
                      array[] int sp_unit,
                      tuple(matrix, matrix, matrix, matrix, matrix) design,
                      tuple(array[] int, array[] int, array[] int, array[] int,
                            vector, vector, array[] int, array[] int,
                            array[] int, array[] int, vector, vector, vector) automated,
                      tuple(vector, vector, array[] int, matrix, vector,
                            array[] int, array[] int) verified,
                      tuple(array[] int, array[] int, array[] int, matrix,
                            array[] int, array[] int, matrix) confirmed,
                      array[] int options) {
    int ns = b - a + 1;
    int per_site = nseason * nspecies;
    int u0 = (a - 1) * per_site + 1;
    int u1 = b * per_site;
    tuple(vector[u1 - u0 + 1], vector[u1 - u0 + 1]) em
      = unit_emissions(u0, u1, alpha, gamma0, gamma_fp, e_fp, u, d_det, delta0, delta_s,
                       alpha_dev, gamma_dev, d_ver, sp_unit, design, automated, verified,
                       confirmed, options);
    int r0 = (a - 1) * nseason + 1;          // first and last site-season of the slice
    int r1 = b * nseason;
    matrix[ns, nspecies] lpsi1 = Xpsi1[a:b] * beta_psi1;
    matrix[ns * nseason, nspecies] lcol = Xcol[r0:r1] * beta_col;
    matrix[ns * nseason, nspecies] lext = Xext[r0:r1] * beta_ext;
    vector[ns * nspecies] ll;
    for (i in 1:ns) {
      for (s in 1:nspecies) {
        // local index of the unit of season 1
        int k = (i - 1) * per_site + s;
        real l1 = log_inv_logit(lpsi1[i, s]) + em.1[k];
        real l0 = log1m_inv_logit(lpsi1[i, s])
                  + (verified.3[u0 + k - 1] == 1 ? negative_infinity() : em.2[k]);
        for (t in 2:nseason) {
          int r = (i - 1) * nseason + t;     // the site-season, within the slice
          k += nspecies;
          real n1 = log_sum_exp(l1 + log1m_inv_logit(lext[r, s]), l0 + log_inv_logit(lcol[r, s]))
                    + em.1[k];
          real n0 = log_sum_exp(l1 + log_inv_logit(lext[r, s]), l0 + log1m_inv_logit(lcol[r, s]))
                    + (verified.3[u0 + k - 1] == 1 ? negative_infinity() : em.2[k]);
          l1 = n1;
          l0 = n0;
        }
        ll[(i - 1) * nspecies + s] = log_sum_exp(l1, l0);
      }
    }
    return ll;
  }

  // partial sum over a slice of sites, for reduce_sum()
  real partial_loglik(array[] int slice, int a, int b, int nseason, int nspecies,
                      matrix Xpsi1, matrix Xcol, matrix Xext, matrix beta_psi1,
                      matrix beta_col, matrix beta_ext, vector alpha, real gamma0,
                      vector gamma_fp, vector e_fp, vector u, vector d_det,
                      real delta0, vector delta_s, matrix alpha_dev, matrix gamma_dev,
                      vector d_ver, array[] int sp_unit,
                      tuple(matrix, matrix, matrix, matrix, matrix) design,
                      tuple(array[] int, array[] int, array[] int, array[] int,
                            vector, vector, array[] int, array[] int,
                            array[] int, array[] int, vector, vector, vector) automated,
                      tuple(vector, vector, array[] int, matrix, vector,
                            array[] int, array[] int) verified,
                      tuple(array[] int, array[] int, array[] int, matrix,
                            array[] int, array[] int, matrix) confirmed,
                      array[] int options) {
    return sum(chain_loglik(a, b, nseason, nspecies, Xpsi1, Xcol, Xext, beta_psi1,
                            beta_col, beta_ext, alpha, gamma0,
                            gamma_fp, e_fp, u, d_det, delta0, delta_s, alpha_dev,
                            gamma_dev, d_ver, sp_unit, design, automated, verified,
                            confirmed, options));
  }
}

data {
  int<lower=1> nsite;                        // site-seasons (the sites of fp_occu_ms.stan)
  int<lower=1> nseason;
  int<lower=1> nsite_phys;                   // sites: nsite / nseason
  int<lower=1> grainsize;                    // physical sites per reduce_sum() slice (as in fp_occu_ms.stan, set from the threads)
  int<lower=1> Kpsi1;                        // initial occupancy design, by site
  matrix[nsite_phys, Kpsi1] Xpsi1;
  int<lower=1> Kcol;                         // colonization design, by site-season (site-major)
  matrix[nsite, Kcol] Xcol;
  int<lower=1> Kext;                         // extinction design, by site-season (site-major)
  matrix[nsite, Kext] Xext;
  int<lower=1> nspecies;
  int<lower=1> nunit;                        // site x species: nsite * nspecies
  array[nunit] int<lower=1, upper=nspecies> sp_unit;  // species of each unit
  int<lower=1> Kbeta;
  matrix[nunit, Kbeta] X;                    // occupancy design (with intercept)

  int<lower=0> N2;                           // rows of automated occasions
  array[N2] int<lower=1> n2;                 // occasions in each row
  array[N2] int<lower=0> y2;                 // detections in each row
  array[N2] int<lower=1, upper=nunit> site2;  // sorted by site
  array[nunit] int<lower=1> start2;          // first row of each site in y2
  array[nunit] int<lower=0> len2;            // number of rows of each site
  int<lower=1> Kalpha;
  matrix[N2, Kalpha] Z;                      // detection design (column 1 = intercept)
  int<lower=1> nrec;
  array[N2] int<lower=1, upper=nrec> rec2;
  int<lower=0, upper=1> estimate_re;         // recorder random intercept on p11

  int<lower=0> Kfp;
  int<lower=0, upper=1> fp_by_row;           // false-positive covariates vary by occasion
  matrix[nunit, fp_by_row == 1 ? 0 : Kfp] Xfp;  // false-positive design (no intercept)
  matrix[N2, fp_by_row == 1 ? Kfp : 0] Xfp2;    // ... by automated row
  int<lower=0, upper=1> estimate_fp;

  int<lower=0> N1;                           // verified occasions (long format)
  array[N1] int<lower=0, upper=1> y1;
  array[N1] int<lower=1, upper=nunit> site1;
  int<lower=0> Kver_s;                       // slopes of the verified detection
  matrix[N1, Kver_s] X1s;                    // their design (verified rows sorted by site)
  array[nunit] int<lower=0, upper=1> known_present;

  int<lower=0, upper=1> obs_confirm;         // observation-confirmation design
  int<lower=0> N3;                           // confirmed occasions
  array[N3] int<lower=0, upper=3> v3;        // confirmation state
  array[N3] int<lower=1, upper=nunit> site3;
  matrix[N3, Kalpha] Z3;                     // detection design of confirmed occasions
  array[N3] int<lower=1, upper=nrec> rec3;
  matrix[N3, fp_by_row == 1 ? Kfp : 0] Xfp3; // false-positive design of confirmed occasions

  real<lower=0> prior_sd_int;                // sd of Normal priors on intercepts
  real<lower=0> prior_sd_slope;              // sd of Normal priors on slopes
  real gap_mean;                             // Normal(gap_mean, gap_sd) prior on fp_gap, truncated at 0
  real<lower=0> gap_sd;
  real<lower=0> recorder_sd;                 // half-Normal(0, recorder_sd) on sigma_u
  real<lower=0> species_sd;                  // half-Normal(0, species_sd) on the sds among species
  int<lower=0, upper=1> centered;            // parametrization of alpha_sp, gap_sp, u and the species slopes
  int<lower=0, upper=1> centered_occ;        // parametrization of logit psi1, col and ext of the species
  int<lower=0, upper=1> by_det;              // detection slopes by species
  int<lower=0, upper=1> by_fp;               // false-positive slopes by species
  int<lower=0, upper=1> by_ver;              // verified intercept by species
  int<lower=0, upper=1> estimate_fp_group;   // effect on logit(p10) per group of sites x species
  int<lower=1> ngroup;                       // groups of sites (1 without them)
  array[nsite] int<lower=1, upper=ngroup> group_site;  // group of each site
  int<lower=0, upper=1> estimate_fp_re;      // effect on logit(p10) per site x species
  real<lower=0> fp_site_sd;                  // half-Normal(0, fp_site_sd) on sigma_v and sigma_t
  int<lower=0, upper=1> estimate_ver_re;     // effect on logit(r11) per site x species
  real<lower=0> det_site_sd;                 // half-Normal(0, det_site_sd) on sigma_w
}

transformed data {
  if (nunit != nsite * nspecies) reject("nunit must be nsite * nspecies");
  if (nsite != nsite_phys * nseason) reject("nsite must be nsite_phys * nseason");
  int Kds = by_det == 1 ? Kalpha - 1 : 0;    // detection slopes by species
  int Kfs = by_fp == 1 ? Kfp : 0;            // false-positive slopes by species
  int nsv = by_ver == 1 ? nspecies : 0;      // verified intercepts by species
  if ((estimate_fp_group == 1 || estimate_fp_re == 1) && estimate_fp == 0) {
    reject("random effects on p10 need a false-positive process (estimate_fp = 1)");
  }
  if (estimate_ver_re == 1 && N1 == 0) reject("random effects on r11 need verified occasions");
  // deviations of each unit from delta0 on logit(r11): by species and/or by unit
  int nd_ver = (by_ver == 1 || estimate_ver_re == 1) ? nunit : 0;
  // cell (group of sites x species) of each unit
  int ncell = ngroup * nspecies;
  array[nunit] int cell_unit;
  for (i in 1:nunit) {
    cell_unit[i] = (group_site[(i - 1) %/% nspecies + 1] - 1) * nspecies + sp_unit[i];
  }
  // site x species of each unit, (site - 1) * nspecies + species, for the
  // effects shared by the seasons
  int npair = nsite_phys * nspecies;
  array[nunit] int pair_unit;
  for (i in 1:nunit) {
    pair_unit[i] = ((i - 1) %/% (nseason * nspecies)) * nspecies + sp_unit[i];
  }
  vector[N2] y2v = to_vector(y2);
  vector[N2] n2v = to_vector(n2);
  // sites with an automated detection cannot be unoccupied without false positives
  array[nunit] int any_det2 = rep_array(0, nunit);
  for (n in 1:N2) {
    if (y2[n] > n2[n]) reject("y2 cannot exceed n2");
    if (n > 1 && site2[n] < site2[n - 1]) reject("automated rows must be sorted by site");
    if (y2[n] > 0) any_det2[site2[n]] = 1;
  }
  if (obs_confirm == 1 && estimate_fp == 0) {
    reject("the observation-confirmation design needs a false-positive process (estimate_fp = 1)");
  }
  // verified occasions and detections per site
  vector[nunit] n1v = rep_vector(0, nunit);
  vector[nunit] s1v = rep_vector(0, nunit);
  for (n in 1:N1) {
    n1v[site1[n]] += 1;
    s1v[site1[n]] += y1[n];
  }
  // with covariates on the verified detection, its rows are used one by one
  vector[N1] y1v = to_vector(y1);
  array[nunit] int len1 = rep_array(0, nunit);
  for (n in 1:N1) {
    if (Kver_s > 0 && n > 1 && site1[n] < site1[n - 1]) reject("verified occasions must be sorted by site");
    len1[site1[n]] += 1;
  }
  array[nunit] int start1;
  start1[1] = 1;
  for (i in 2:nunit) start1[i] = start1[i - 1] + len1[i - 1];
  // first row and number of rows of each site among the confirmed occasions
  array[nunit] int len3 = rep_array(0, nunit);
  for (n in 1:N3) {
    if (n > 1 && site3[n] < site3[n - 1]) reject("confirmed occasions must be sorted by site");
    len3[site3[n]] += 1;
  }
  array[nunit] int start3;
  start3[1] = 1;
  for (i in 2:nunit) start3[i] = start3[i - 1] + len3[i - 1];
  // units, sliced among threads by reduce_sum()
  array[nsite_phys] int site_index = linspaced_int_array(nsite_phys, 1, nsite_phys);
  // totals of automated occasions and detections per site (unoccupied branch)
  vector[nunit] Ysite = rep_vector(0, nunit);
  vector[nunit] Nsite = rep_vector(0, nunit);
  for (n in 1:N2) {
    Ysite[site2[n]] += y2[n];
    Nsite[site2[n]] += n2[n];
  }
  // the occupied branch uses one GLM call per site when detection has
  // covariates (otherwise the rows are already collapsed) and the design is
  // the multiple-methods one; Z_slopes is Z without its intercept column, and lchoose_site
  // the binomial constants that the GLM includes and the likelihood omits
  int use_glm = (Kalpha > 1 && obs_confirm == 0) ? 1 : 0;
  matrix[N2, Kalpha - 1] Z_slopes = rep_matrix(0, N2, Kalpha - 1);
  if (Kalpha > 1) Z_slopes = block(Z, 1, 2, N2, Kalpha - 1);
  vector[nunit] lchoose_site = rep_vector(0, nunit);
  for (n in 1:N2) lchoose_site[site2[n]] += lchoose(n2[n], y2[n]);
  // recorder of each site, when it does not change within sites
  int rec_by_site = 1;
  array[nunit] int rec_site = rep_array(1, nunit);
  for (n in 1:N2) {
    if (n == 1 || site2[n] != site2[n - 1]) rec_site[site2[n]] = rec2[n];
    else if (rec2[n] != rec_site[site2[n]]) rec_by_site = 0;
  }
  // the data of the likelihood, grouped for site_loglik() and reduce_sum();
  // the order of the fields is the order of the unpacking in site_loglik()
  tuple(matrix[nunit, Kbeta], matrix[N2, Kalpha], matrix[N2, Kalpha - 1],
        matrix[nunit, fp_by_row == 1 ? 0 : Kfp], matrix[N2, fp_by_row == 1 ? Kfp : 0])
    design = (X, Z, Z_slopes, Xfp, Xfp2);
  tuple(array[N2] int, array[N2] int, array[N2] int, array[N2] int, vector[N2],
        vector[N2], array[nunit] int, array[nunit] int, array[nunit] int,
        array[nunit] int, vector[nunit], vector[nunit], vector[nunit])
    automated = (y2, n2, site2, rec2, y2v, n2v, start2, len2, any_det2, rec_site,
                 Ysite, Nsite, lchoose_site);
  tuple(vector[nunit], vector[nunit], array[nunit] int, matrix[N1, Kver_s],
        vector[N1], array[nunit] int, array[nunit] int)
    verified = (n1v, s1v, known_present, X1s, y1v, start1, len1);
  tuple(array[N3] int, array[N3] int, array[N3] int, matrix[N3, Kalpha],
        array[nunit] int, array[nunit] int, matrix[N3, fp_by_row == 1 ? Kfp : 0])
    confirmed = (v3, site3, rec3, Z3, start3, len3, Xfp3);
  array[8] int options = {estimate_re, estimate_fp, Kfp, obs_confirm, use_glm,
                          rec_by_site, Kver_s, fp_by_row};
}

parameters {
  vector[Kpsi1] mu_psi1;                     // community means and sds among species of
  vector<lower=0>[Kpsi1] sigma_psi1;         // the coefficients of initial occupancy,
  matrix[Kpsi1, nspecies] zp;                // colonization and extinction
  vector[Kcol] mu_col;
  vector<lower=0>[Kcol] sigma_col;
  matrix[Kcol, nspecies] zc;
  vector[Kext] mu_ext;
  vector<lower=0>[Kext] sigma_ext;
  matrix[Kext, nspecies] ze;
  vector[Kalpha] alpha;                      // alpha[1]: community mean detection intercept
  real<lower=0> sigma_alpha;
  vector[nspecies] za;
  real<lower=0> mu_gap;                      // median gap of the community
  real<lower=0> sigma_gap;                   // sd of log(gap) among species
  vector[nspecies] zg;
  vector[nrec] u_raw;
  real<lower=0> sigma_u;
  vector[Kfp] gamma_fp;
  real delta0;
  vector[Kver_s] delta_s;
  vector<lower=0>[Kds] sigma_det_s;          // sds of the detection slopes among species
  matrix[Kds, nspecies] zds;
  vector<lower=0>[Kfs] sigma_fp_s;           // sds of the false-positive slopes among species
  matrix[Kfs, nspecies] zfs;
  vector<lower=0>[by_ver] sigma_ver;         // sd of the verified intercept among species
  vector[nsv] zv;
  vector<lower=0>[estimate_fp_group] sigma_v;   // sd of the effects of the cells on logit(p10)
  vector[estimate_fp_group == 1 ? ncell : 0] v_raw;
  vector<lower=0>[estimate_fp_re] sigma_t;      // sd of the effects of the site x species on logit(p10)
  vector[estimate_fp_re == 1 ? npair : 0] t_raw;
  vector<lower=0>[estimate_ver_re] sigma_w;     // sd of the effects of the site x species on logit(r11)
  vector[estimate_ver_re == 1 ? npair : 0] w_raw;
}

transformed parameters {
  vector[nrec] u = centered == 1 && estimate_re == 1 ? u_raw : sigma_u * u_raw;
  real gamma0 = alpha[1] - mu_gap;
  // coefficients of each species (columns); with centered_occ = 1, zp, zc
  // and ze hold them
  matrix[Kpsi1, nspecies] beta_psi1 = centered_occ == 1
    ? zp : rep_matrix(mu_psi1, nspecies) + diag_pre_multiply(sigma_psi1, zp);
  matrix[Kcol, nspecies] beta_col = centered_occ == 1
    ? zc : rep_matrix(mu_col, nspecies) + diag_pre_multiply(sigma_col, zc);
  matrix[Kext, nspecies] beta_ext = centered_occ == 1
    ? ze : rep_matrix(mu_ext, nspecies) + diag_pre_multiply(sigma_ext, ze);
  vector[nspecies] alpha_sp = centered == 1 ? za : alpha[1] + sigma_alpha * za;
  vector[nspecies] gap_sp = centered == 1 ? exp(zg) : mu_gap * exp(sigma_gap * zg);
  // deviations of the species from the community slopes and verified
  // intercept, one row per species
  matrix[nspecies, Kds] alpha_dev;
  matrix[nspecies, Kfs] gamma_dev;
  vector[nsv] delta_dev;
  if (Kds > 0) {
    alpha_dev = centered == 1 ? (zds - rep_matrix(alpha[2:Kalpha], nspecies))'
                              : diag_pre_multiply(sigma_det_s, zds)';
  }
  if (Kfs > 0) {
    gamma_dev = centered == 1 ? (zfs - rep_matrix(gamma_fp, nspecies))'
                              : diag_pre_multiply(sigma_fp_s, zfs)';
  }
  if (nsv > 0) delta_dev = centered == 1 ? zv - delta0 : sigma_ver[1] * zv;
}

model {
  mu_psi1[1]     ~ normal(0, prior_sd_int);
  mu_col[1]      ~ normal(0, prior_sd_int);
  mu_ext[1]      ~ normal(0, prior_sd_int);
  if (Kpsi1 > 1) mu_psi1[2:Kpsi1] ~ normal(0, prior_sd_slope);
  if (Kcol > 1) mu_col[2:Kcol] ~ normal(0, prior_sd_slope);
  if (Kext > 1) mu_ext[2:Kext] ~ normal(0, prior_sd_slope);
  sigma_psi1     ~ normal(0, species_sd);
  sigma_col      ~ normal(0, species_sd);
  sigma_ext      ~ normal(0, species_sd);
  if (centered_occ == 1) {
    for (k in 1:Kpsi1) zp[k] ~ normal(mu_psi1[k], sigma_psi1[k]);
    for (k in 1:Kcol) zc[k] ~ normal(mu_col[k], sigma_col[k]);
    for (k in 1:Kext) ze[k] ~ normal(mu_ext[k], sigma_ext[k]);
  } else {
    to_vector(zp) ~ std_normal();
    to_vector(zc) ~ std_normal();
    to_vector(ze) ~ std_normal();
  }
  alpha[1]       ~ normal(0, prior_sd_int);
  if (Kalpha > 1) alpha[2:Kalpha] ~ normal(0, prior_sd_slope);
  sigma_alpha    ~ normal(0, species_sd);
  if (centered == 1) za ~ normal(alpha[1], sigma_alpha);
  else za ~ std_normal();
  mu_gap         ~ normal(gap_mean, gap_sd);
  sigma_gap      ~ normal(0, species_sd);
  if (centered == 1 && estimate_fp == 1) zg ~ normal(log(mu_gap), sigma_gap);
  else zg ~ std_normal();
  if (centered == 1 && estimate_re == 1) u_raw ~ normal(0, sigma_u);
  else u_raw ~ std_normal();
  sigma_u        ~ normal(0, recorder_sd);
  gamma_fp       ~ normal(0, prior_sd_slope);
  delta0         ~ normal(0, prior_sd_int);
  delta_s        ~ normal(0, prior_sd_slope);
  sigma_det_s    ~ normal(0, species_sd);
  sigma_fp_s     ~ normal(0, species_sd);
  sigma_ver      ~ normal(0, species_sd);
  sigma_v        ~ normal(0, fp_site_sd);
  sigma_t        ~ normal(0, fp_site_sd);
  if (estimate_fp_group == 1) {
    if (centered == 1) v_raw ~ normal(0, sigma_v[1]);
    else v_raw ~ std_normal();
  }
  if (estimate_fp_re == 1) {
    if (centered == 1) t_raw ~ normal(0, sigma_t[1]);
    else t_raw ~ std_normal();
  }
  sigma_w        ~ normal(0, det_site_sd);
  if (estimate_ver_re == 1) {
    if (centered == 1) w_raw ~ normal(0, sigma_w[1]);
    else w_raw ~ std_normal();
  }
  if (centered == 1) {
    if (Kds > 0) to_vector(zds) ~ normal(to_vector(rep_matrix(alpha[2:Kalpha], nspecies)),
                                         to_vector(rep_matrix(sigma_det_s, nspecies)));
    if (Kfs > 0) to_vector(zfs) ~ normal(to_vector(rep_matrix(gamma_fp, nspecies)),
                                         to_vector(rep_matrix(sigma_fp_s, nspecies)));
    if (nsv > 0) zv ~ normal(delta0, sigma_ver[1]);
  } else {
    to_vector(zds) ~ std_normal();
    to_vector(zfs) ~ std_normal();
    zv ~ std_normal();
  }
  {
    vector[nunit] d_det = (alpha_sp - alpha[1])[sp_unit];
    vector[nunit] e_fp = (alpha_sp - alpha[1] - gap_sp + mu_gap)[sp_unit];
    if (estimate_fp_group == 1) e_fp += (centered == 1 ? v_raw : sigma_v[1] * v_raw)[cell_unit];
    if (estimate_fp_re == 1) e_fp += (centered == 1 ? t_raw : sigma_t[1] * t_raw)[pair_unit];
    vector[nd_ver] d_ver = rep_vector(0, nd_ver);
    if (nsv > 0) d_ver += delta_dev[sp_unit];
    if (estimate_ver_re == 1) d_ver += (centered == 1 ? w_raw : sigma_w[1] * w_raw)[pair_unit];
    target += reduce_sum(partial_loglik, site_index, grainsize, nseason, nspecies, Xpsi1, Xcol,
                         Xext, beta_psi1, beta_col, beta_ext, alpha, gamma0, gamma_fp,
                         e_fp, u, d_det, delta0, delta_s, alpha_dev, gamma_dev, d_ver,
                         sp_unit, design, automated, verified, confirmed, options);
  }
}

generated quantities {
  vector[nsite_phys * nspecies] log_lik;     // per site x species chain
  // detection and false-positive rates of each species at the reference
  // (all covariates at 0), and of the community (species effects at 0)
  vector[nspecies] p11_sp = inv_logit(alpha_sp);
  vector[nspecies] p10_sp = estimate_fp == 1 ? inv_logit(alpha_sp - gap_sp) : rep_vector(0, nspecies);
  real p11_ref = inv_logit(alpha[1]);
  real p10_ref = estimate_fp == 1 ? inv_logit(gamma0) : 0.0;
  real r11 = inv_logit(delta0);
  // slopes and verified detection of each species
  matrix[Kds, nspecies] alpha_sp_s;
  matrix[Kfs, nspecies] gamma_sp;
  vector[nsv] r11_sp;
  vector[nsv] delta_sp;
  if (Kds > 0) alpha_sp_s = rep_matrix(alpha[2:Kalpha], nspecies) + alpha_dev';
  if (Kfs > 0) gamma_sp = rep_matrix(gamma_fp, nspecies) + gamma_dev';
  if (nsv > 0) {
    delta_sp = delta0 + delta_dev;
    r11_sp = inv_logit(delta_sp);
  }
  if (obs_confirm == 1) {
    p11_sp = 1 - (1 - p11_sp) .* (1 - p10_sp);
    p11_ref = 1 - (1 - p11_ref) * (1 - p10_ref);
  }
  {
    vector[nunit] d_det = (alpha_sp - alpha[1])[sp_unit];
    vector[nunit] e_fp = (alpha_sp - alpha[1] - gap_sp + mu_gap)[sp_unit];
    if (estimate_fp_group == 1) e_fp += (centered == 1 ? v_raw : sigma_v[1] * v_raw)[cell_unit];
    if (estimate_fp_re == 1) e_fp += (centered == 1 ? t_raw : sigma_t[1] * t_raw)[pair_unit];
    vector[nd_ver] d_ver = rep_vector(0, nd_ver);
    if (nsv > 0) d_ver += delta_dev[sp_unit];
    if (estimate_ver_re == 1) d_ver += (centered == 1 ? w_raw : sigma_w[1] * w_raw)[pair_unit];
    log_lik = chain_loglik(1, nsite_phys, nseason, nspecies, Xpsi1, Xcol, Xext, beta_psi1,
                           beta_col, beta_ext, alpha,
                           gamma0, gamma_fp, e_fp, u, d_det, delta0,
                          delta_s, alpha_dev, gamma_dev, d_ver, sp_unit, design,
                          automated, verified, confirmed, options);
  }
}
