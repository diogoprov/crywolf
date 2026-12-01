# Summary of grid.R: all fits in grid_results.rds (the per-replicate files of
# grid/ are not kept in git) and one row per cell and model in grid_summary.rds.
#   Rscript dev/verified-site-re/grid_summary.R
r <- do.call(rbind, lapply(list.files("dev/verified-site-re/grid", full.names = TRUE), readRDS))
saveRDS(r, "dev/verified-site-re/grid_results.rds")
key <- interaction(r$scen, r$nsite, r$p11, r$model, drop = TRUE)
s <- do.call(rbind, lapply(split(r, key), function(d) {
  data.frame(scen = d$scen[1], nsite = d$nsite[1], p11 = d$p11[1], model = d$model[1],
             n = nrow(d),
             psi_bias = mean(d$psi) - 0.5, psi_cov = mean(d$psi_cov),
             r11 = mean(d$r11),
             sigma = mean(d$sigma), sigma_med = stats::median(d$sigma),
             sigma_cov = mean(d$sigma_cov),
             sigma_lo_gt_0.1 = mean(d$sigma_lo > 0.1),
             ppc_fail = mean(d$p_B < 0.05),
             conv_ok = mean(d$max_rhat <= 1.01 & d$min_ess >= 400),
             any_div = mean(d$divergent > 0))
}))
s <- s[order(s$scen, s$p11, s$nsite, s$model), ]
rownames(s) <- NULL
saveRDS(s, "dev/verified-site-re/grid_summary.rds")
print(s, digits = 2)
