# Site random effect on the verified detection probability

Prototype for the roadmap item of 01/12/2026 (`dev/roadmap-v2.md`). Origin:
the Bocaina data (tadpoles as the verified method, calling males as the
automated one), where `fp_ppc(method = "verified")` fails (p_B = 0) and the
verified detections per pool × species are bimodal (many 6 of 6 months,
many 1 of 6).

## Files

- `fp_occu_ver_re.stan`: single species, automated method (false positives
  optional), verified method with logit(r11_i) = delta0 + d_i,
  d_i ~ Normal(0, sigma_ver), half-Normal(0, 1) on sigma_ver; other priors as
  `fp_priors()`. Its generated quantities give the Freeman–Tukey PPC of the
  verified detections, as `fp_ppc(method = "verified")`.
- `pilot.R`, `pilot.rds`: the pilot below.

## Pilot (01/12/2026)

Design like the Bocaina data: 6 automated and 6 verified occasions at every
site, no false positives, psi = 0.5, p11 = 0.5, r11 = 0.5 at the median site.
Among-site SD of logit(r11) 0, 1 or 2, plus a phenology scenario (no detection
heterogeneity, the verified stage present in only m_i of the 6 occasions,
m_i uniform on 1..6). 12, 30 or 100 sites; **one dataset per cell**, so the
numbers below are single draws, not bias or coverage.

All 24 fits converged: R-hat at most 1.01, no divergences, smallest bulk
ESS 973, about 1 s per fit.

| Sites | True SD | sigma_ver: mean (90% interval) | PPC p_B: base / with effect |
|---|---|---|---|
| 12 | 0 | 0.70 (0.08–1.52) | 0.15 / 0.41 |
| 12 | 1 | 0.93 (0.14–1.86) | 0.07 / 0.30 |
| 12 | 2 | 0.95 (0.13–1.97) | 0.07 / 0.38 |
| 30 | 0 | 0.32 (0.02–0.78) | 0.64 / 0.70 |
| 30 | 1 | 0.94 (0.38–1.57) | 0.09 / 0.53 |
| 30 | 2 | 1.37 (0.71–2.17) | 0.01 / 0.44 |
| 100 | 0 | 0.31 (0.03–0.66) | 0.46 / 0.63 |
| 100 | 1 | 0.72 (0.33–1.10) | 0.01 / 0.31 |
| 100 | 2 | 1.96 (1.46–2.54) | 0.00 / 0.37 |

- **Recovery.** With 30 or more sites the posterior of sigma_ver separates
  from zero when the true SD is 1 or 2. With 12 sites it stays close to the
  prior (means near 1 whatever the truth). In one species of the Bocaina
  data (12 pools) the effect would be weakly identified; in `fp_occu_ms()`,
  with one SD shared by the species, the information would come from all
  pool × species cells (192 in the Bocaina data). That is an expectation, not
  yet tested.
- **PPC.** Without the effect, the verified PPC failed with SD 2 and 30 or
  more sites (p_B 0.00–0.01), as in the Bocaina data. With the effect, p_B
  was 0.30–0.70 in every cell.
- **Occupancy.** psi was the same with and without the effect in every
  cell. Here the automated method almost fixes z (6 occasions with p11 = 0.5
  miss an occupied site with probability 0.016), so the verified detections
  carry little information on z. With a weaker automated method the effect
  could matter for psi; the pilot did not test this.
- **Phenology.** The phenology scenario did not make the base PPC fail (p_B
  0.05–0.58), and sigma_ver stayed small with 100 sites (0.26). r11 was
  biased low (about 0.3 against 0.5 when the stage is present), because it
  absorbs the occasions without the stage. With uniform m_i the counts are
  not bimodal; a bimodal phenology (a stage present in all months at some
  pools and in one month at others) would give the same counts as a large
  sigma_ver. The counts alone do not separate the two; the months of the
  detections do.

## Next step (to decide)

A grid with replicates, for bias and coverage of sigma_ver and psi: the
cells above, plus a weaker automated method (p11 = 0.2) and a bimodal
phenology scenario. Then a multispecies version (one SD shared by species)
in the size of the Bocaina data.

## Run

```
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  Rscript dev/verified-site-re/pilot.R
```
