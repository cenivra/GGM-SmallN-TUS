## Focal bootstrap phase: ESP (H4), StARS_adapt, Stability Selection.
## Runs a declared subset where the bootstrap is affordable.
DRV3 <- "./results unidad (zarakaeldiosdelcaos@gmail.com)/GGM_SmallN_TUS/iteraciones_experimentales/ITER_2026-11-26_01"
setwd(DRV3)
Sys.setenv(EXP026_BOOT = "50")
source("02_script_EXP026_UHD001.R")

OUTF <- file.path(DRV3, "resultados_focal")
dir.create(OUTF, showWarnings = FALSE)

# Subconjunto focal declarado: n in {10,15,30} x p in {20,30} x dens {0.02,0.05}
# x rho {0.25,0.40,0.55} x topo {er,hub}  = 3*2*2*3*2 = 72 condiciones
focal <- expand.grid(n = c(10L, 15L, 30L), p = c(20L, 30L),
                     dens = c(0.02, 0.05), rho = c(0.25, 0.40, 0.55),
                     topo = c("er", "hub"), stringsAsFactors = FALSE)
focal <- focal[order(focal$n, focal$p, focal$dens, focal$rho, focal$topo), ]
focal$cond_id <- 10000L + seq_len(nrow(focal))
cat("focal conditions:", nrow(focal), " BOOT_B:", BOOT_B, "\n")

NC <- as.integer(Sys.getenv("NC", "3"))
CHUNK <- 6L
R_FOCAL <- as.integer(Sys.getenv("R_FOCAL", "100"))
cat("R_FOCAL =", R_FOCAL, "\n")
cl <- parallel::makeCluster(NC, outfile = "")
parallel::clusterEvalQ(cl, {suppressMessages({library(glasso); library(MASS)}); NULL})
parallel::clusterExport(cl, ls(), envir = environment())
t0 <- Sys.time()
for (start in seq(1, nrow(focal), by = CHUNK)) {
  end <- min(start + CHUNK - 1, nrow(focal))
  cf <- file.path(OUTF, sprintf("focal_%04d_%04d.csv", start, end))
  if (file.exists(cf)) { cat("skip", basename(cf), "\n"); next }
  res <- parallel::parLapplyLB(cl, start:end, function(i) {
    cond <- focal[i, ]
    out <- lapply(seq_len(R_FOCAL), function(r)
      tryCatch(run_rep(cond, r), error = function(e) NULL))
    out <- Filter(Negate(is.null), out)
    if (!length(out)) return(NULL)
    do.call(rbind, out)
  })
  res <- Filter(Negate(is.null), res)
  if (length(res)) data.table::fwrite(do.call(rbind, res), cf)
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("[%s] focal %d-%d | %.1f min | ETA %.1f min\n",
              format(Sys.time(), "%H:%M:%S"), start, end, el,
              if (end < nrow(focal)) el / end * (nrow(focal) - end) else 0))
}
parallel::stopCluster(cl)

fs <- list.files(OUTF, pattern = "^focal_.*csv$", full.names = TRUE)
if (length(fs)) {
  all <- do.call(rbind, lapply(fs, data.table::fread))
  data.table::fwrite(all, file.path(DRV3, "02_resultados_EXP026_focal.csv"))
  cat("consolidated focal rows:", nrow(all), "\n")
}
