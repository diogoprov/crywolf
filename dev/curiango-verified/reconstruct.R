# Reconstrução do processo de seleção do conjunto teste do curiango (verificados)
# a partir de curiango$minutes e curiango$verified. Ver README.md.
# Rodar da raiz do pacote: Rscript dev/curiango-verified/reconstruct.R
load("data/curiango.rda")
m <- curiango$minutes
v <- curiango$verified
m$mon <- factor(as.integer(format(m$time, "%m")))
m$hr <- factor(as.integer(format(m$time, "%H")))
m$ver <- as.integer(paste(m$site_night, m$time) %in% paste(v$site_night, v$time))
m$bn <- m$conf_birdnet > 0
m$lbn <- ifelse(m$bn, qlogis(pmin(m$conf_birdnet, 0.999)), 0)
m$lcus <- qlogis(pmin(pmax(m$conf_custom, 1e-3), 0.999))

# janela descrita pela Liliana: meses 7-11 e horas 18-3
win <- m$mon %in% 7:11 & as.integer(as.character(m$hr)) %in% c(18:23, 0:3)
cat("fração dos minutos na janela:", round(mean(win), 3),
    "| fração dos verificados na janela:", round(mean(m$ver[win]) * sum(win) / sum(m$ver), 3), "\n")

# modelo de seleção sobre o observável
g0 <- glm(ver ~ mon + hr + site + bn + bn:lbn, binomial, m)
gA <- glm(ver ~ mon + hr + site * bn + bn:lbn, binomial, m)   # BirdNET por sítio (cotas)
gB <- update(gA, . ~ . + lcus)                                 # resíduo do classificador custom
print(anova(g0, gA, test = "LRT"))
print(anova(gA, gB, test = "LRT"))
print(round(cbind(coef = coef(gA), se = sqrt(diag(vcov(gA)))), 2))

# pesos de Hájek: métricas com e sem peso
k <- merge(v, m, by = c("site_night", "time", "site"))
k$wA <- 1 / predict(gA, k, type = "response")
k$wB <- 1 / predict(gB, k, type = "response")
hj <- function(x, w) sum(w * x) / sum(w)
met <- function(score, th) {
  s <- k[[score]] >= th
  data.frame(score = score, threshold = th,
             precision_unw = mean(k$y[s]), precision_wA = hj(k$y[s], k$wA[s]),
             precision_wB = hj(k$y[s], k$wB[s]),
             recall_unw = mean(s[k$y == 1]), recall_wA = hj(s[k$y == 1], k$wA[k$y == 1]),
             recall_wB = hj(s[k$y == 1], k$wB[k$y == 1]))
}
res <- rbind(met("conf_custom", 0.1), met("conf_custom", 0.4), met("conf_custom", 0.95),
             met("conf_birdnet", 0.1), met("conf_birdnet", 0.95))
print(res, digits = 3)
cat("prevalência: sem peso", round(mean(k$y), 3), "| peso A", round(hj(k$y, k$wA), 3),
    "| peso B", round(hj(k$y, k$wB), 3), "\n")
cat("Kish ESS A:", round(sum(k$wA)^2 / sum(k$wA^2)), "de", nrow(k), "\n")
