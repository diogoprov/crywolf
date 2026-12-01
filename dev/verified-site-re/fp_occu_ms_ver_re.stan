// PROTOTYPE (not part of the package): the multispecies version of
// fp_occu_ver_re.stan. Species effects on occupancy, automated detection and
// verified detection are random (non-centred), as in fp_occu_ms() with
// by_det = 1 and by_ver = 1; no false positives. The site effect on the
// verified detection is one effect per site x species cell, with one SD shared
// by all species, switched on by estimate_ver_re.
// For dev/verified-site-re/pilot_ms.R. Detection is constant within sites, so
// each cell enters as totals of occasions and detections per method.
//
//   z_si  ~ Bernoulli(psi_s),             logit(psi_s) = mu_beta + sigma_beta zb_s
//   y2_si ~ Binomial(n2_si, z_si p11_s),  logit(p11_s) = mu_alpha + sigma_alpha za_s
//   y1_si ~ Binomial(n1_si, z_si r11_si), logit(r11_si) = delta0 + sigma_ver zv_s + d_si
//   d_si  ~ Normal(0, sigma_vs)
//
// Priors as the package defaults (fp_priors()): Normal(0, 1.5) on the
// intercepts, half-Normal(0, 1) on the SDs among species (species_sd) and on
// sigma_vs.
data {
  int<lower=1> nsp;
  int<lower=1> nsite;
  array[nsp, nsite] int<lower=0> n2;
  array[nsp, nsite] int<lower=0> y2;
  array[nsp, nsite] int<lower=0> n1;
  array[nsp, nsite] int<lower=0> y1;
  int<lower=0, upper=1> estimate_ver_re;
}
parameters {
  real mu_beta;
  real<lower=0> sigma_beta;
  vector[nsp] zb;
  real mu_alpha;
  real<lower=0> sigma_alpha;
  vector[nsp] za;
  real delta0;
  real<lower=0> sigma_ver;
  vector[nsp] zv;
  array[estimate_ver_re] real<lower=0> sigma_vs;
  matrix[estimate_ver_re ? nsp : 0, estimate_ver_re ? nsite : 0] d_raw;
}
transformed parameters {
  vector[nsp] beta = mu_beta + sigma_beta * zb;
  vector[nsp] alpha = mu_alpha + sigma_alpha * za;
  matrix[nsp, nsite] lr11 = rep_matrix(delta0 + sigma_ver * zv, nsite);
  if (estimate_ver_re == 1) lr11 += sigma_vs[1] * d_raw;
}
model {
  mu_beta ~ normal(0, 1.5);
  mu_alpha ~ normal(0, 1.5);
  delta0 ~ normal(0, 1.5);
  sigma_beta ~ normal(0, 1);
  sigma_alpha ~ normal(0, 1);
  sigma_ver ~ normal(0, 1);
  sigma_vs ~ normal(0, 1);
  zb ~ std_normal();
  za ~ std_normal();
  zv ~ std_normal();
  to_vector(d_raw) ~ std_normal();
  for (s in 1:nsp) {
    for (i in 1:nsite) {
      real occ = log_inv_logit(beta[s]) + binomial_logit_lpmf(y2[s, i] | n2[s, i], alpha[s])
                 + binomial_logit_lpmf(y1[s, i] | n1[s, i], lr11[s, i]);
      real unocc = (y2[s, i] > 0 || y1[s, i] > 0) ? negative_infinity()
                                                   : log1m_inv_logit(beta[s]);
      target += log_sum_exp(occ, unocc);
    }
  }
}
generated quantities {
  vector[nsp] psi = inv_logit(beta);
  real r11 = inv_logit(delta0);   // community median species at the median cell
  // Freeman-Tukey PPC of the verified detections, z drawn from its
  // conditional posterior, as fp_ppc(method = "verified"): totals over the
  // community and per species
  vector[nsp] ft_obs = rep_vector(0, nsp);
  vector[nsp] ft_rep = rep_vector(0, nsp);
  for (s in 1:nsp) {
    for (i in 1:nsite) {
      real occ = log_inv_logit(beta[s]) + binomial_logit_lpmf(y2[s, i] | n2[s, i], alpha[s])
                 + binomial_logit_lpmf(y1[s, i] | n1[s, i], lr11[s, i]);
      real unocc = (y2[s, i] > 0 || y1[s, i] > 0) ? negative_infinity()
                                                   : log1m_inv_logit(beta[s]);
      int z = bernoulli_rng(exp(occ - log_sum_exp(occ, unocc)));
      real r = inv_logit(lr11[s, i]);
      real e = z * n1[s, i] * r;
      int yrep = binomial_rng(n1[s, i], z * r);
      ft_obs[s] += square(sqrt(y1[s, i]) - sqrt(e));
      ft_rep[s] += square(sqrt(yrep) - sqrt(e));
    }
  }
  real ft_obs_all = sum(ft_obs);
  real ft_rep_all = sum(ft_rep);
}
