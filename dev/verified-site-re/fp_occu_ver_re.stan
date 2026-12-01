// PROTOTYPE (not part of the package): a single-species occupancy model with
// an automated method (optionally with false positives) and a verified method,
// plus a site random intercept on the logit of the verified detection
// probability, d_i ~ Normal(0, sigma_ver), switched on by estimate_ver_re.
// For dev/verified-site-re/pilot.R. Detection is constant within sites, so
// each site enters as totals of occasions and detections per method.
//
//   z_i   ~ Bernoulli(psi)
//   y2_i  ~ Binomial(n2_i, z_i p11 + (1 - z_i) p10)
//           logit(p11) = alpha, logit(p10) = alpha - fp_gap
//   y1_i  ~ Binomial(n1_i, z_i r11_i),  logit(r11_i) = delta0 + d_i
//
// Priors as the package defaults (fp_priors()): Normal(0, 1.5) on the
// intercepts, Normal(2, 1.5) on fp_gap, half-Normal(0, 1) on sigma_ver.
data {
  int<lower=1> nsite;
  array[nsite] int<lower=0> n2;
  array[nsite] int<lower=0> y2;
  array[nsite] int<lower=0> n1;
  array[nsite] int<lower=0> y1;
  int<lower=0, upper=1> estimate_fp;
  int<lower=0, upper=1> estimate_ver_re;
}
parameters {
  real beta0;
  real alpha;
  array[estimate_fp] real<lower=0> fp_gap;
  real delta0;
  array[estimate_ver_re] real<lower=0> sigma_ver;
  vector[estimate_ver_re ? nsite : 0] d_raw;
}
transformed parameters {
  vector[nsite] lr11 = rep_vector(delta0, nsite);
  if (estimate_ver_re == 1) lr11 += sigma_ver[1] * d_raw;
}
model {
  beta0 ~ normal(0, 1.5);
  alpha ~ normal(0, 1.5);
  fp_gap ~ normal(2, 1.5);
  delta0 ~ normal(0, 1.5);
  sigma_ver ~ normal(0, 1);
  d_raw ~ std_normal();
  for (i in 1:nsite) {
    real occ = log_inv_logit(beta0) + binomial_logit_lpmf(y2[i] | n2[i], alpha)
               + binomial_logit_lpmf(y1[i] | n1[i], lr11[i]);
    real unocc = log1m_inv_logit(beta0);
    if (estimate_fp == 1) {
      unocc += binomial_logit_lpmf(y2[i] | n2[i], alpha - fp_gap[1]);
    } else if (y2[i] > 0) {
      unocc = negative_infinity();
    }
    if (y1[i] > 0) unocc = negative_infinity();
    target += log_sum_exp(occ, unocc);
  }
}
generated quantities {
  real psi = inv_logit(beta0);
  real r11 = inv_logit(delta0);   // at the median site
  // replicated verified detections for a PPC over sites with z drawn from
  // its conditional posterior, as fp_ppc(method = "verified")
  real ft_obs = 0;
  real ft_rep = 0;
  {
    for (i in 1:nsite) {
      real occ = log_inv_logit(beta0) + binomial_logit_lpmf(y2[i] | n2[i], alpha)
                 + binomial_logit_lpmf(y1[i] | n1[i], lr11[i]);
      real unocc = log1m_inv_logit(beta0);
      if (estimate_fp == 1) {
        unocc += binomial_logit_lpmf(y2[i] | n2[i], alpha - fp_gap[1]);
      } else if (y2[i] > 0) {
        unocc = negative_infinity();
      }
      if (y1[i] > 0) unocc = negative_infinity();
      int z = bernoulli_rng(exp(occ - log_sum_exp(occ, unocc)));
      real e = z * n1[i] * inv_logit(lr11[i]);
      int yrep = binomial_rng(n1[i], z * inv_logit(lr11[i]));
      ft_obs += square(sqrt(y1[i]) - sqrt(e));
      ft_rep += square(sqrt(yrep) - sqrt(e));
    }
  }
}
