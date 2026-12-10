## H4 analysis: inclusion (pi) vs sign consistency (kappa_c).
DIRH <- "./results unidad (zarakaeldiosdelcaos@gmail.com)/GGM_SmallN_TUS/iteraciones_experimentales/ITER_2026-11-26_01"
setwd(DIRH)
suppressMessages(library(data.table))
f <- file.path(DIRH, "02_resultados_EXP026_h4.csv")
if (!file.exists(f)) stop("Falta ", f, "; la fase H4 no ha consolidado.")
d <- fread(f)

cat("== primary file ==\n")
cat("rows:", nrow(d), " conditions:", length(unique(d$cond_id)),
    " methods:", paste(sort(unique(d$method)), collapse=", "), "\n\n")

cat("== integrity ==\n")
cat("NA f1:", sum(is.na(d$f1)), " Inf:", sum(is.infinite(d$f1)), "\n")
cat("NA esp_pi:", sum(is.na(d$esp_pi_mean)), "\n")
cat("BOOT methods present:", paste(sort(unique(d$method)), collapse=", "), "\n\n")

## one row per (cond, rep) carries the ESP summary; take unique
h <- unique(d[, .(cond_id, rep, n, p, dens, rho, topo,
                  esp_pi_mean, esp_kappa_c_mean, esp_pi_kappa_gap, esp_n_any)])
h <- h[!is.na(esp_pi_mean)]

cat("== H4 by cell: inclusion pi vs sign consistency kappa_c ==\n")
tab <- h[, .(
  pi_mean      = mean(esp_pi_mean),
  kappa_mean   = mean(esp_kappa_c_mean, na.rm = TRUE),
  gap_mean     = mean(esp_pi_kappa_gap, na.rm = TRUE),
  reps_kappa_gt_pi = sum(esp_kappa_c_mean > esp_pi_mean, na.rm = TRUE),
  reps_valid   = sum(!is.na(esp_kappa_c_mean)),
  share_valid  = round(mean(!is.na(esp_kappa_c_mean)), 3)
), by = .(n, p)][order(n, p)]
print(tab, digits = 3)

cat("\n== H4 overall (pooled) ==\n")
cat("pi mean      :", round(mean(h$esp_pi_mean), 4), "\n")
cat("kappa_c mean :", round(mean(h$esp_kappa_c_mean, na.rm = TRUE), 4), "\n")
cat("gap mean     :", round(mean(h$esp_pi_kappa_gap, na.rm = TRUE), 4), "\n")
cat("reps with kappa > pi :", sum(h$esp_kappa_c_mean > h$esp_pi_mean, na.rm = TRUE),
    " / ", sum(!is.na(h$esp_kappa_c_mean)), "\n")
cat("one-sided sign test p :",
    binom.test(sum(h$esp_kappa_c_mean > h$esp_pi_mean, na.rm = TRUE),
               sum(!is.na(h$esp_kappa_c_mean)), alternative = "greater")$p.value, "\n\n")

cat("== distribution of the gap ==\n")
print(summary(h$esp_pi_kappa_gap))

cat("\n== ESP core performance (pi>=.75 & kappa_c>=.75) ==\n")
esp <- d[method == "ESP_core"]
print(esp[, .(F1 = round(mean(f1), 3), sens = round(mean(sens, na.rm=TRUE),3),
              spec = round(mean(spec, na.rm=TRUE),3), prec = round(mean(prec, na.rm=TRUE),3),
              empty = round(mean(empty),3), R = uniqueN(rep)), by = .(n, p)][order(n,p)])

cat("\n== comparison: best single criterion vs ESP core at n in {10,15} ==\n")
cmp <- d[n <= 15 & method %in% c("BIC","AIC","EBIC_g010","ESP_core")]
print(cmp[, .(F1 = round(mean(f1),3), prec = round(mean(prec,na.rm=TRUE),3),
              sens = round(mean(sens,na.rm=TRUE),3)), by = .(method, n)][order(n,-F1)])
