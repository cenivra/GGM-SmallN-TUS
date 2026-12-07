## Generate the SHA-256 manifest for EXP-026 artefacts.
DIR <- "./results unidad (zarakaeldiosdelcaos@gmail.com)/GGM_SmallN_TUS/iteraciones_experimentales/ITER_2026-11-26_01"
setwd(DIR)

files <- c(
  "01_protocolo_EXP026_UHD001.md",
  "02_script_EXP026_UHD001.R",
  "03_run_EXP026_stage1.R",
  "04_analisis_EXP026.R",
  "05_run_EXP026_focal.R",
  "05b_run_EXP026_H4.R",
  "05c_analisis_H4.R",
  "09_qc_final_EXP026.R",
  "06_figuras_EXP026.R",
  "07_empirico_EXP026.R",
  "02_resultados_EXP026_stage1.csv",
  "03_resumen_EXP026_por_condicion.csv",
  "02_resultados_EXP026_h4.csv",
  "05_empirico_EXP026.csv",
  "07_informe_EXP026.md",
  "INDEX.md"
)

out <- c(
  "# MANIFIESTO SHA-256 — EXP-026 (UHD-001)",
  paste0("# Generado: ", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")),
  paste0("# R: ", R.version.string),
  paste0("# glasso: ", as.character(packageVersion("glasso"))),
  paste0("# data.table: ", as.character(packageVersion("data.table"))),
  "#",
  "# Regla: este manifiesto NO certifica reproducibilidad por si mismo;",
  "# certifica que estos bytes existian en esta fecha. Un archivo ausente",
  "# se registra como AUSENTE, no se omite en silencio.",
  ""
)

for (f in files) {
  if (file.exists(f)) {
    h <- unname(tools::md5sum(f))
    # tools::md5sum no da SHA-256; se usa openssl via digest si esta disponible
    if (requireNamespace("digest", quietly = TRUE)) {
      h <- digest::digest(file = f, algo = "sha256")
    } else {
      # fallback: sha256sum del sistema
      h <- tryCatch(
        system2("sha256sum", f, stdout = TRUE, stderr = FALSE),
        error = function(e) NA_character_)
      if (!is.na(h[1])) h <- strsplit(h[1], " ")[[1]][1]
    }
    sz <- file.info(f)$size
    out <- c(out, sprintf("%s  %12d  %s", h, sz, f))
  } else {
    out <- c(out, sprintf("%-64s  %12s  %s", "AUSENTE", "-", f))
  }
}

writeLines(out, "MANIFIESTO_SHA256_EXP026.txt")
cat(paste(out, collapse = "\n"), "\n")

