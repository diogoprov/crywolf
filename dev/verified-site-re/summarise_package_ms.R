# Summary of dev/verified-site-re/package_ms.R (files in package_ms/).
# Writes package_ms.rds (all rows) and prints one table per model x scenario.
#   Rscript dev/verified-site-re/summarise_package_ms.R
files <- list.files("dev/verified-site-re/package_ms", full.names = TRUE)
res <- do.call(rbind, lapply(files, readRDS))
saveRDS(res, "dev/verified-site-re/package_ms.rds")
res$ok <- res$max_rhat <= 1.02 & res$divergent == 0
res$sigma_cov <- ifelse(res$scen %in% c("unit1", "unit1_nver2"),
                        res$sigma_lo <= 1 & 1 <= res$sigma_hi, NA)
agg <- function(d) {
  data.frame(n = nrow(d), conv_ok = mean(d$ok), occ_bias = mean(d$occ_bias),
             occ_cov = mean(d$occ_cov), occ_x_bias = mean(d$occ_x_bias),
             det_bio_bias = mean(d$det_bio_bias), p10_bias = mean(d$p10_bias),
             r11 = mean(d$r11), sigma = mean(d$sigma), sigma_lo = mean(d$sigma_lo),
             sigma_hi = mean(d$sigma_hi), sigma_cov = mean(d$sigma_cov),
             ppc_ver_fail = mean(d$p_ver < 0.05), ppc_auto_fail = mean(d$p_auto < 0.05),
             min_ess = median(d$min_ess), minutes = median(d$secs) / 60)
}
tab <- do.call(rbind, lapply(split(res, list(res$model, res$scen), drop = TRUE), function(d) {
  cbind(scen = d$scen[1], model = d$model[1], agg(d))
}))
tab <- tab[order(match(tab$scen, c("unit0", "unit1", "unit1_nver2", "site1")), tab$model), ]
rownames(tab) <- NULL
print(tab, digits = 2)
