## Consolidation + summary for EXP-026 stage 1.
## Produces 03_resumen_EXP026_por_condicion.csv, 04_consenso_EXP026.csv,
## and prints every table that will go into the manuscript (so each number is
## recalculated from the primary file, per the QC protocol).
DRV2 <- "./results unidad (zarakaeldiosdelcaos@gmail.com)/GGM_SmallN_TUS/iteraciones_experimentales/ITER_2026-11-26_01"
setwd(DRV2)
suppressMessages(library(data.table))

f <- file.path(DRV2, "02_resultados_EXP026_stage1.csv")
if (!file.exists(f)) stop("falta ", f)
d <- fread(f)
cat("== primary file ==", basename(f), "\n")
cat("rows:", nrow(d), " cols:", ncol(d), "\n")
cat("conditions:", length(unique(d$cond_id)), "\n")
cat("reps x cond:", paste(range(table(paste(d$cond_id, d$rep))), collapse=" .. "), "\n")
cat("methods:", paste(sort(unique(d$method)), collapse=", "), "\n\n")

cat("== integrity ==\n")
cat("NA f1:", sum(is.na(d$f1)), " Inf f1:", sum(is.infinite(d$f1)), "\n")
cat("NA sens:", sum(is.na(d$sens)), " (expected: empty networks have undefined sens)\n")
cat("oracle rows:", sum(d$oracle == 1), "\n")
cat("df_ident values:", paste(sort(unique(d$df_ident)), collapse=", "), "\n")
cat("diag_shift > 0:", sum(d$diag_shift > 1e-12), " / ", nrow(d), "\n")
cat("monotone violations mean:", round(mean(d$mono_viol), 3), "\n\n")

# ---------- aggregate by (n,p,method) ----------
agg <- d[, .(
  R            = uniqueN(rep),
  empty_rate   = mean(empty),
  F1           = mean(f1, na.rm = TRUE),
  F1_sd        = sd(f1, na.rm = TRUE),
  sens         = mean(sens, na.rm = TRUE),
  spec         = mean(spec, na.rm = TRUE),
  prec         = mean(prec, na.rm = TRUE),
  mcc          = mean(mcc, na.rm = TRUE),
  n_edges      = mean(n_edges_sel),
  sign_err     = mean(sign_err, na.rm = TRUE),
  mag_err      = mean(mag_err, na.rm = TRUE),
  n_R          = .N
), by = .(n, p, df_ident, method)]

predens <- d[, .(obs_per_edge = mean(n / (p * (p - 1) / 2))), by = .(n, p)]

# Monte Carlo SE for the empty rate
agg[, empty_se := sqrt(empty_rate * (1 - empty_rate) / R)]

fwrite(agg, file.path(DRV2, "03_resumen_EXP026_por_condicion.csv"))
cat("== 03_resumen written:", nrow(agg), "rows ==\n\n")

# ---------- Table A: F1 by method x (n,p), n<=15, operational only ----------
cat("== A. F1 medio por metodo y (n,p)  (n in {10,15}; ORACLE excluido) ==\n")
a <- agg[n <= 15 & method != "Oraculo_F1max"]
a[, np := paste0("n", n, "_p", p)]
print(dcast(a, method ~ np, value.var = "F1"), digits = 3)

cat("\n== B. Tasa de redes vacias por metodo y (n,p) (n in {10,15}) ==\n")
print(dcast(a, method ~ np, value.var = "empty_rate"), digits = 3)

cat("\n== B2. EE Monte Carlo de la tasa de vacias (n in {10,15}) ==\n")
print(dcast(a, method ~ np, value.var = "empty_se"), digits = 3)

cat("\n== C1. Sensibilidad, n in {10,15} ==\n")
print(dcast(a, method ~ np, value.var = "sens"), digits = 3)
cat("\n== C2. Especificidad, n in {10,15} ==\n")
print(dcast(a, method ~ np, value.var = "spec"), digits = 3)

cat("\n== C3. MCC, n in {10,15} ==\n")
print(dcast(a, method ~ np, value.var = "mcc"), digits = 3)

cat("\n== C4. Error de signo condicional (aristas verdaderas retenidas) ==\n")
print(dcast(a, method ~ np, value.var = "sign_err"), digits = 3)

cat("\n== C5. Error absoluto de magnitud condicional ==\n")
print(dcast(a, method ~ np, value.var = "mag_err"), digits = 3)

cat("\n== D. CONTROL POSITIVO n=30 p=20 (df=+9) ==\n")
cp <- agg[n == 30 & p == 20]
print(cp[order(-F1), .(method, R, F1, sens, spec, prec, empty_rate)], digits = 3)

cat("\n== E. H4: inclusion (pi) vs sign consistency (kappa_c) ==\n")
h4 <- unique(d[, .(cond_id, rep, n, p, esp_pi_mean, esp_kappa_c_mean,
                   esp_pi_kappa_gap, esp_n_any, mean_jaccard)])
h4s <- h4[, .(
  pi_mean      = mean(esp_pi_mean, na.rm = TRUE),
  kappa_mean   = mean(esp_kappa_c_mean, na.rm = TRUE),
  gap_mean     = mean(esp_pi_kappa_gap, na.rm = TRUE),
  reps_kappa_gt_pi = sum(esp_kappa_c_mean > esp_pi_mean, na.rm = TRUE),
  reps_total   = sum(!is.na(esp_kappa_c_mean)),
  jaccard_mean = mean(mean_jaccard, na.rm = TRUE)
), by = .(n, p)]
print(h4s[order(n, p)], digits = 3)

cat("\n== F. H3: Jaccard entre criterios (global) ==\n")
cat("mean:", round(mean(h4$mean_jaccard, na.rm = TRUE), 4),
    " median:", round(median(h4$mean_jaccard, na.rm = TRUE), 4),
    " range:", paste(round(range(h4$mean_jaccard, na.rm = TRUE), 3), collapse=" .. "), "\n")

cat("\n== G. Densidad observada por condicion (control de generacion) ==\n")
print(predens[order(n, p)], digits = 4)
