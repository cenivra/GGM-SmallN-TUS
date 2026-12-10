## Figures for the manuscript. Every figure is derived from a verified artefact;
## no illustrative numbers. Output: manuscript/redaccion oficial/figuras/*.pdf
DRV4 <- "./results unidad (zarakaeldiosdelcaos@gmail.com)/GGM_SmallN_TUS/iteraciones_experimentales/ITER_2026-11-26_01"
FIG  <- "./results unidad (zarakaeldiosdelcaos@gmail.com)/GGM_SmallN_TUS/manuscript/redaccion oficial/figuras"
dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
setwd(DRV4)
suppressMessages(library(data.table))
d <- fread("02_resultados_EXP026_stage1.csv")

## ---- Fig 1: empty-graph rate vs n, by method (target regime) --------------
pdf(file.path(FIG, "fig1_empty_rate.pdf"), width = 7.5, height = 4.9)
e <- d[method %in% c("AIC","BIC","EBIC_g010","EBIC_g025","EBIC_g050","AICc")]
agg <- e[, .(rate = mean(empty), se = sqrt(mean(empty)*(1-mean(empty))/.N)),
         by = .(method, n, p)]
cols <- c(AIC="black", BIC="blue", EBIC_g010="darkgreen",
          EBIC_g025="orange", EBIC_g050="red", AICc="purple")
labs <- c("AIC", "BIC", "EBIC (0.10)", "EBIC (0.25)", "EBIC (0.50)", "AICc")
op <- par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.5, 0.8),
          mgp = c(2.4, 0.6, 0), oma = c(5.0, 0, 0, 0))
for (pp in c(20, 30)) {
  sub <- agg[p == pp]
  plot(NA, xlim = range(sub$n), ylim = c(0, 1.05), xlab = "n",
       ylab = if (pp == 20) "Empty-graph rate" else "",
       main = bquote(p == .(pp)), xaxt = "n")
  axis(1, at = sort(unique(sub$n)))
  abline(h = c(0, 1), col = "grey88", lty = 2)
  for (m in unique(sub$method)) {
    s <- sub[method == m][order(n)]
    lines(s$n, s$rate, col = cols[m], lwd = 2, type = "b", pch = 15, cex = 0.9)
  }
}
par(xpd = NA)
legend(x = grconvertX(0.5, "npc"), y = grconvertY(-0.13, "npc"),
       xjust = 0.5, legend = labs, col = cols,
       lwd = 2, pch = 15, bty = "n", cex = 0.8, ncol = 3, seg.len = 1.4,
       x.intersp = 0.8, y.intersp = 0.8)
par(op)
dev.off()

## ---- Fig 2: the inclusion-sign dissociation (H4 file) --------------------
ff <- file.path(DRV4, "02_resultados_EXP026_h4.csv")
if (file.exists(ff)) {
  f <- fread(ff)
  h <- unique(f[, .(cond_id, rep, n, p, esp_pi_mean, esp_kappa_c_mean)])
  h <- h[!is.na(esp_pi_mean) & !is.na(esp_kappa_c_mean)]
  if (nrow(h) > 0) {
    pdf(file.path(FIG, "fig2_dissociation.pdf"), width = 5.6, height = 5)
    par(mar = c(4.4, 4.4, 1.2, 1), mgp = c(2.6, 0.7, 0))
    plot(h$esp_pi_mean, h$esp_kappa_c_mean, pch = 19,
         col = rgb(0, 0, 0.75, 0.14), cex = 0.55,
         xlab = expression("Inclusion persistence " * hat(pi)),
         ylab = expression("Sign consistency " * hat(kappa)[c]),
         xlim = c(0, 1), ylim = c(0.45, 1.02))
    abline(a = 0, b = 1, lty = 2, col = "red", lwd = 1.6)
    text(0.62, 0.55, "identity", col = "red", cex = 0.75, srt = 33)
    dev.off()
  }
}

## ---- Fig 3: sensitivity-specificity frontier ------------------------------
pdf(file.path(FIG, "fig3_tradeoff.pdf"), width = 5.8, height = 5.2)
t3 <- d[n <= 15 & method %in% c("AIC","BIC","EBIC_g010","EBIC_g025","EBIC_g050"),
        .(sens = mean(sens, na.rm = TRUE), spec = mean(spec, na.rm = TRUE)),
        by = .(method, p)]
t3[, lab := c(AIC="AIC", BIC="BIC", EBIC_g010="EBIC 0.10",
              EBIC_g025="EBIC 0.25", EBIC_g050="EBIC 0.50")[method]]
par(mar = c(4.4, 4.4, 1.2, 1), mgp = c(2.6, 0.7, 0))
plot(t3$sens, t3$spec, pch = 19, cex = 1.7, type = "n",
     xlab = "Sensitivity", ylab = "Specificity",
     xlim = c(-0.02, 1.0), ylim = c(0.3, 1.03))
# connect the EBIC family and the AIC/BIC points for readability
for (pp in c(20, 30)) {
  s <- t3[p == pp][order(sens)]
  lines(s$sens, s$spec, col = if (pp == 20) "grey35" else "grey65", lwd = 1.6)
  points(s$sens, s$spec, pch = if (pp == 20) 19 else 21, cex = 1.6,
         col = "black", bg = "white")
}
text(t3[p == 20]$sens, t3[p == 20]$spec, labels = t3[p == 20]$lab,
     pos = 4, cex = 0.72, offset = 0.55)
legend("bottomleft", legend = c("p = 20 (filled)", "p = 30 (open)"),
       pch = c(19, 21), pt.bg = c("black", "white"),
       col = "black", bty = "n", cex = 0.8)
dev.off()

## ---- Fig 4: the likelihood degeneracy (conceptual, derived) ---------------
## Computed, not illustrative: reproduces the profile deviance along the path.
Sys.setenv(EXP026_BOOT = "0")
source("02_script_EXP026_UHD001.R")
pdf(file.path(FIG, "fig4_degeneracy.pdf"), width = 6, height = 4)
set.seed(11); p <- 20
Th <- make_graph(p, .05, .40, "er"); Sig <- solve(Th)
plot(NA, xlim = c(0, 180), ylim = c(-300, 750), xlab = "Number of edges retained",
     ylab = expression(-2 * log ~ "likelihood"))
for (nn in c(10, 15, 30)) {
  X <- MASS::mvrnorm(nn, rep(0, p), Sig); S <- cov(X)
  pt <- glasso_path(S, nn, L = 50)
  ll <- vapply(pt$wi, gauss_loglik, numeric(1), S = S, n = nn)
  col <- switch(as.character(nn), "10" = "red", "15" = "orange", "30" = "black")
  lines(pt$nedge, -2 * ll, col = col, lwd = 2)
}
abline(h = 0, lty = 2, col = "grey40")
legend("topright", legend = c("n = 10", "n = 15", "n = 30 (identified)"),
       col = c("red", "orange", "black"), lwd = 2, bty = "n", cex = 0.8)
dev.off()

## ---- Fig 5: empirical subsampling distribution (bfi) ---------------------
empf <- file.path(DRV4, "05_empirico_EXP026.csv")
if (file.exists(empf)) {
  e5 <- fread(empf)
  pdf(file.path(FIG, "fig5_empirical.pdf"), width = 7, height = 3.6)
  op <- par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2.5, 1), mgp = c(2.4, 0.6, 0))
  for (nn in c(10, 15)) {
    s <- e5[n == nn & method %in% c("AIC","BIC","EBIC_g010")]
    hist(s[method == "BIC"]$n_edges, breaks = seq(0, 300, by = 10),
         col = rgb(0,0,1,0.45), border = "white",
         main = bquote(italic(n) == .(nn) * ", bfi (p = 25)"),
         xlab = "Edges retained", ylim = c(0, 200))
    hist(s[method == "AIC"]$n_edges, breaks = seq(0, 300, by = 10),
         col = rgb(0,0,0,0.45), border = "white", add = TRUE)
    hist(s[method == "EBIC_g010"]$n_edges, breaks = seq(0, 300, by = 10),
         col = rgb(1,0,0,0.55), border = "white", add = TRUE)
    if (nn == 10)
      legend("topleft", legend = c("AIC","BIC","EBIC 0.10"),
             fill = c(rgb(0,0,0,0.45), rgb(0,0,1,0.45), rgb(1,0,0,0.55)),
             border = "white", bty = "n", cex = 0.8)
  }
  par(op); dev.off()
}

cat("figuras escritas en:", FIG, "\n")
cat(paste(list.files(FIG), collapse = "\n"), "\n")
