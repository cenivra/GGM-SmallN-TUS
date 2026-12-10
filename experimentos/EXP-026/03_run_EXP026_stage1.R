## Driver: runs EXP-026 stage 1 by chunks, writing incrementally so nothing is lost.
## Windows: mclapply no funciona; se usa un cluster PSOCK con parLapply.
## NOTA: source() define ROOT/OUT dentro del script; por eso aqui se usan
## nombres propios (DRV_ROOT, DRV_OUT) para no colisionar.
DRV_ROOT <- "./results unidad (zarakaeldiosdelcaos@gmail.com)/GGM_SmallN_TUS/iteraciones_experimentales/ITER_2026-11-26_01"
setwd(DRV_ROOT)
source("02_script_EXP026_UHD001.R")

DRV_OUT <- file.path(DRV_ROOT, "resultados")
dir.create(DRV_OUT, showWarnings = FALSE)

grid <- build_grid("1")   # n in {10,15,30} x p in {20,30} -> 162 conditions
cat("stage1 conditions:", nrow(grid), "\n")
cat("writing chunks to:", DRV_OUT, "\n")

NC    <- as.integer(Sys.getenv("NC", "3"))
CHUNK <- as.integer(Sys.getenv("CHUNK", "6"))
SMOKE <- nzchar(Sys.getenv("SMOKE"))
cat("BOOT_B =", BOOT_B, " | NC =", NC, " | CHUNK =", CHUNK,
    if (SMOKE) " | SMOKE" else "", "\n")

cl <- parallel::makeCluster(NC, outfile = "")
on.exit(parallel::stopCluster(cl), add = TRUE)
parallel::clusterEvalQ(cl, {
  suppressMessages({library(glasso); library(MASS)})
  NULL
})
# exportar todo el entorno de funciones al cluster
parallel::clusterExport(cl, varlist = ls(), envir = environment())

t_start <- Sys.time()
for (start in seq(1, nrow(grid), by = CHUNK)) {
  end <- min(start + CHUNK - 1, nrow(grid))
  chunk_file <- file.path(DRV_OUT, sprintf("stage1_chunk_%04d_%04d.csv", start, end))
  if (file.exists(chunk_file)) { cat("skip", basename(chunk_file), "\n"); next }

  res <- parallel::parLapplyLB(cl, start:end, function(i) {
    cond <- grid[i, ]
    R <- reps_for(cond, "1")
    if (SMOKE) R <- min(R, 5L)
    out <- lapply(seq_len(R), function(r) tryCatch(run_rep(cond, r), error = function(e) NULL))
    out <- Filter(Negate(is.null), out)
    if (!length(out)) return(NULL)
    do.call(rbind, out)
  })

  res <- Filter(Negate(is.null), res)
  if (length(res)) {
    df <- do.call(rbind, res)
    data.table::fwrite(df, chunk_file)
  }
  el <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))
  done <- end
  cat(sprintf("[%s] chunk %d-%d | elapsed %.1f min | ETA %.1f min\n",
              format(Sys.time(), "%H:%M:%S"), start, end, el,
              if (done < nrow(grid)) el / done * (nrow(grid) - done) else 0))
}

cat("\n=== consolidating ===\n")
fs <- list.files(DRV_OUT, pattern = "^stage1_chunk_.*csv$", full.names = TRUE)
if (length(fs)) {
  all <- do.call(rbind, lapply(fs, data.table::fread))
  data.table::fwrite(all, file.path(DRV_ROOT, "02_resultados_EXP026_stage1.csv"))
  nd <- length(unique(paste(all$cond_id, all$rep)))
  cat("total rows:", nrow(all), " | condition-replicates:", nd, "\n")
  cat("written 02_resultados_EXP026_stage1.csv\n")
}
