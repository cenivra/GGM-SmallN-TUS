## FAST focal phase focused on H4 (inclusion-sign dissociation).
## Smaller, complete, verifiable: n in {10,15,30}, p=20, 2 topologies, B=30.
## Rationale: H4 is the confirmatory hypothesis; it does not need the full grid.
DRF <- "./results unidad (zarakaeldiosdelcaos@gmail.com)/GGM_SmallN_TUS/iteraciones_experimentales/ITER_2026-11-26_01"
setwd(DRF)
Sys.setenv(EXP026_BOOT = "30")
source("02_script_EXP026_UHD001.R")
cat("BOOT_B =", BOOT_B, "\n")

OUTF2 <- file.path(DRF, "resultados_h4")
dir.create(OUTF2, showWarnings = FALSE)

h4grid <- expand.grid(n = c(10L, 15L, 30L), p = 20L,
                      dens = c(0.02, 0.05), rho = c(0.25, 0.40, 0.55),
                      topo = c("er", "hub"), stringsAsFactors = FALSE)
h4grid <- h4grid[order(h4grid$n, h4grid$dens, h4grid$rho, h4grid$topo), ]
h4grid$cond_id <- 20000L + seq_len(nrow(h4grid))
cat("H4 conditions:", nrow(h4grid), "\n")

R_H4 <- as.integer(Sys.getenv("R_H4", "60"))
cat("R_H4 =", R_H4, "\n")

cl <- parallel::makeCluster(3, outfile = "")
parallel::clusterEvalQ(cl, {suppressMessages({library(glasso); library(MASS)}); NULL})
parallel::clusterExport(cl, ls(), envir = environment())

t0 <- Sys.time()
for (i in seq_len(nrow(h4grid))) {
  cf <- file.path(OUTF2, sprintf("h4_cond_%03d.csv", i))
  if (file.exists(cf)) { cat("skip", i, "\n"); next }
  cond <- h4grid[i, ]
  # 'cond' es una variable LOCAL del bucle: parLapply no la ve. Se pasa
  # explícitamente como argumento (error detectado 2026-11-26: "objeto 'cond'
  # no encontrado", 8/8 réplicas fallidas y 36 condiciones vacías en 2 s).
  res <- parallel::parLapplyLB(cl, seq_len(R_H4), function(r, cd)
    tryCatch(run_rep(cd, r), error = function(e) NULL), cd = cond)
  res <- Filter(Negate(is.null), res)
  if (length(res)) data.table::fwrite(do.call(rbind, res), cf)
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("[%s] cond %2d/%d (n=%d rho=%.2f %s) | %.1f min | ETA %.1f min\n",
              format(Sys.time(), "%H:%M:%S"), i, nrow(h4grid), cond$n, cond$rho,
              cond$topo, el, el / i * (nrow(h4grid) - i)))
}
parallel::stopCluster(cl)

fs <- list.files(OUTF2, pattern = "^h4_cond_.*csv$", full.names = TRUE)
if (length(fs)) {
  all <- do.call(rbind, lapply(fs, data.table::fread))
  data.table::fwrite(all, file.path(DRF, "02_resultados_EXP026_h4.csv"))
  cat("H4 consolidated rows:", nrow(all), "\n")
}
