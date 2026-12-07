## FINAL QC: re-derive every number that appears in the manuscript, from the
## primary CSVs, in one pass. Any mismatch is printed loudly.
setwd("./results unidad (zarakaeldiosdelcaos@gmail.com)/GGM_SmallN_TUS/iteraciones_experimentales/ITER_2026-11-26_01")
suppressMessages(library(data.table))
ok <- TRUE
chk <- function(label, got, want, tol = 5e-4) {
  good <- length(got) == length(want) && all(abs(got - want) <= tol)
  cat(sprintf("%-58s got=%-22s want=%-18s %s\n", label,
      paste(sprintf("%.3f", got), collapse=","), paste(sprintf("%.3f", want), collapse=","),
      if (good) "OK" else { ok <<- FALSE; "*** MISMATCH ***" }))
}

d <- fread("02_resultados_EXP026_stage1.csv")
cat("### stage1 primary: ", nrow(d), "rows,", length(unique(d$cond_id)), "conditions\n\n")

## Table 2 (positive control)
cp <- d[n==30 & p==20]
g <- function(m, col) mean(cp[method==m][[col]], na.rm=TRUE)
chk("Ctrl BIC F1",        g("BIC","f1"),       0.357)
chk("Ctrl EBIC010 F1",    g("EBIC_g010","f1"), 0.332)
chk("Ctrl AIC F1",        g("AIC","f1"),       0.331)
chk("Ctrl Oracle F1",     g("Oraculo_F1max","f1"), 0.561)
chk("Ctrl BIC empty",     g("BIC","empty"),    0.287)
chk("Ctrl AIC empty",     g("AIC","empty"),    0.102)

## Table 4 (empty rates)
a <- d[n<=15]
er <- function(m, nn, pp) mean(a[method==m & n==nn & p==pp]$empty)
chk("empty EBIC050 (10,20,10,30,15,20,15,30)",
    c(er("EBIC_g050",10,20), er("EBIC_g050",10,30), er("EBIC_g050",15,20), er("EBIC_g050",15,30)),
    c(0.909, 0.923, 0.758, 0.728))
chk("empty BIC (10,20,10,30,15,20,15,30)",
    c(er("BIC",10,20), er("BIC",10,30), er("BIC",15,20), er("BIC",15,30)),
    c(0.000, 0.000, 0.407, 0.083))

## BIC mean edges 113.0 / 14.0
chk("BIC edges n=10 p=20", mean(d[method=="BIC" & n==10 & p==20]$n_edges_sel), 113.0, 0.05)
chk("BIC edges n=15 p=20", mean(d[method=="BIC" & n==15 & p==20]$n_edges_sel), 14.0, 0.05)

## Table 5 (sens/spec)
ss <- function(m, pp, col) mean(a[method==m & p==pp][[col]], na.rm=TRUE)
chk("AIC sens p20,p30 / spec p20,p30",
    c(ss("AIC",20,"sens"), ss("AIC",30,"sens"), ss("AIC",20,"spec"), ss("AIC",30,"spec")),
    c(0.859, 0.740, 0.373, 0.575))
chk("EBIC050 sens p20,p30 / spec p20,p30",
    c(ss("EBIC_g050",20,"sens"), ss("EBIC_g050",30,"sens"),
      ss("EBIC_g050",20,"spec"), ss("EBIC_g050",30,"spec")),
    c(0.094, 0.067, 0.991, 0.996))

## Jaccard 0.352
j <- unique(d[, .(cond_id, mean_jaccard)])
chk("mean Jaccard", mean(j$mean_jaccard, na.rm=TRUE), 0.352, 1e-3)

## --- H4 ---
f <- fread("02_resultados_EXP026_h4.csv")
h <- unique(f[, .(cond_id, rep, n, esp_pi_mean, esp_kappa_c_mean, esp_pi_kappa_gap)])
h <- h[!is.na(esp_pi_mean) & !is.na(esp_kappa_c_mean)]
cat("\n### H4 primary: ", nrow(h), "replicates\n")
chk("H4 pi pooled",    mean(h$esp_pi_mean), 0.220, 1e-3)
chk("H4 kappa pooled", mean(h$esp_kappa_c_mean), 0.989, 1e-3)
chk("H4 gap pooled",   mean(h$esp_pi_kappa_gap), -0.769, 1e-3)
cat(sprintf("%-58s got=%d/%d %s\n", "H4 reps kappa>pi",
    sum(h$esp_kappa_c_mean > h$esp_pi_mean), nrow(h),
    if (sum(h$esp_kappa_c_mean > h$esp_pi_mean) == nrow(h)) "OK" else "*** MISMATCH ***"))
for (nn in c(10,15,30))
  chk(sprintf("H4 gap n=%d", nn), mean(h[n==nn]$esp_pi_kappa_gap),
      c("10"=-0.773,"15"=-0.774,"30"=-0.759)[as.character(nn)], 1e-3)

## Table 6 (H5)
pr <- function(m, nn) mean(f[method==m & n==nn]$prec, na.rm=TRUE)
chk("H5 prec n=10: ESP,BIC,EBIC010,AIC",
    c(pr("ESP_core",10), pr("BIC",10), pr("EBIC_g010",10), pr("AIC",10)),
    c(0.225, 0.070, 0.133, 0.059))
chk("H5 prec n=15: ESP,BIC,EBIC010,AIC",
    c(pr("ESP_core",15), pr("BIC",15), pr("EBIC_g010",15), pr("AIC",15)),
    c(0.298, 0.244, 0.212, 0.082))

## --- empirical ---
e <- fread("05_empirico_EXP026.csv")
cat("\n### empirical primary: ", nrow(e), "rows\n")
em <- function(m, nn) mean(e[method==m & n==nn]$n_edges)
chk("bfi AIC edges n=10,n=15", c(em("AIC",10), em("AIC",15)), c(195.8, 235.8), 0.05)
chk("bfi BIC edges n=10", em("BIC",10), 195.8, 0.05)
chk("bfi EBIC050 edges n=10", em("EBIC_g050",10), 0.0, 1e-9)
b15 <- e[method=="BIC" & n==15]$n_edges
chk("bfi BIC n=15 share non-empty",   mean(b15 > 0),   0.935, 5e-3)
chk("bfi BIC n=15 share empty",       mean(b15 == 0),  0.065, 5e-3)
chk("bfi BIC n=15 share in [221,251]", mean(b15 >= 221 & b15 <= 251), 0.755, 5e-3)

cat("\n==================================================\n")
cat(if (ok) "ALL CHECKS PASSED\n" else "SOME CHECKS FAILED — ver arriba\n")
