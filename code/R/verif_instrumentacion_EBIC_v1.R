# ==============================================================================
# verif_instrumentacion_EBIC_v1.R  —  evidencia COMPLETA del modo diagnóstico
#
# Motivo: en la corrida de regresion_motor_EBIC_v1.R la tabla del PASO 3 salió
# TRUNCADA por `max.print` («omitted 5 rows»), y los CSV intermedios del grid se
# perdieron al borrarse el tempdir() de R al salir. El veredicto del test no
# depende de eso, pero la evidencia del modo diagnóstico quedaba incompleta.
#
# Este script recomputa EXACTAMENTE la misma configuración que el PASO 2 del test
# (n=30/p=30, las dos estructuras, diagnostics=TRUE, mismas semillas) y guarda:
#   - results/verif_instrumentacion_EBIC_v1.csv : la tabla COMPLETA, 17 columnas
#     diagnósticas + las científicas de contexto.
#   - results/verif_instrumentacion_EBIC_v1.txt : el volcado legible completo.
#
# NO modifica el motor. NO modifica el test de regresión.
# ==============================================================================
M   <- "./results unidad/GGM_SmallN_TUS/src/GGM_SMALL_n_PSICOMETRICO.R"
RES <- "./results unidad/GGM_SmallN_TUS/results"
suppressWarnings(suppressMessages(invisible(capture.output(source(M, local = FALSE)))))
setwd(tempdir())
options(max.print = 1e6)          # causa raíz del truncado anterior

.salida <- file.path(RES, "verif_instrumentacion_EBIC_v1.txt")
.sink_con <- file(.salida, open = "w", encoding = "UTF-8")
sink(.sink_con, split = TRUE)

cat("sha256 motor:", digest::digest(file = M, algo = "sha256"), "\n")
cat("fecha:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("R:", R.version.string, "| qgraph:", as.character(packageVersion("qgraph")), "\n\n")

INST8 <- c("BIS11","STAXI2","BSL23","BADS","GAD7","URICA","EROS","OCIR")
INST3 <- c("STAXI2","BIS11","OCIR")

correr <- function(n, p, est, diagnostics) {
  cfg <- crear_config_psicometrica_small_n_v3_1()
  cfg$config_bootstrap$n_bootstrap <- 0; cfg$config_bootstrap$paralelo <- FALSE
  cfg$interruptores <- list(usar_reporte_integral = FALSE, usar_diagnostico_simulacion = FALSE)
  cfg$diagnostics <- diagnostics
  gp <- list(n = n, p = p, tipo_datos = "ordinales", n_categorias = 5, densidad_objetivo = 0.15,
             fuerza_maxima = 0.35,
             instrumentos_seleccionados = list(if (est == "distribuida") INST8 else INST3),
             generador = "items", estructura = est)
  as.data.frame(run_experiment_grid(grid_params = gp, pipelines = c("dificil","conservadora"),
        repeticiones = 3, config_base = cfg, semilla_base = 20250215, verbose = FALSE,
        guardar_resultados = file.path(tempdir(), sprintf("verif_on_%s_%s.csv", n, est)),
        n_cores_paralelo = 1, pre_generar = FALSE, timeout_segundos = 600))
}

acum <- list()
for (est in c("distribuida", "concentrada")) {
  d <- correr(30, 30, est, TRUE)
  acum[[length(acum)+1]] <- d
  cat(sprintf("[verif] n=30 p=30 %-12s -> %d filas\n", est, nrow(d)))
}
g <- do.call(rbind, acum)

NUEVAS <- c("n_candidatos_ebic","n_evaluables_ebic","n_no_evaluables_ebic","n_EBIC_no_finito","n_K_noPD",
            "n_logdet_no_finito","n_logdet_NaN","lambda_ganador_ebic","EBIC_ganador_ebic",
            "aristas_ganador_ebic","empty_network_selected","ebic_selection_valid","estado_ebic",
            "umbral_interno_qgraph","n_warning_R","n_message_R","n_error")
CIENT <- c("exito","fail_stage","F1","MCC","Hamming_Norm","Jaccard","Sensibilidad","Especificidad",
           "Precision","Densidad_Estimada","Densidad_Verdadera","Error_Densidad","Sesgo_Densidad",
           "Sensibilidad_Intra","Sensibilidad_Inter","Grado_Promedio","Densidad_Intra_Red",
           "Densidad_Inter_Red","N_Hubs","n","p","estructura","replica","pipeline")

cat("\n=== TABLA COMPLETA (todas las filas, columnas nuevas presentes:",
    length(intersect(NUEVAS, names(g))), "/", length(NUEVAS), ") ===\n")
print(g[, intersect(c("n","p","estructura","replica","pipeline", NUEVAS, "F1","Densidad_Estimada"), names(g))])

cat("\n=== COHERENCIA ARITMÉTICA (diagnóstico) ===\n")
chk <- data.frame(
  fila          = seq_len(nrow(g)),
  candidatos    = g$n_candidatos_ebic,
  evaluables    = g$n_evaluables_ebic,
  no_evaluables = g$n_no_evaluables_ebic,
  suma_ok       = (g$n_evaluables_ebic + g$n_no_evaluables_ebic) == g$n_candidatos_ebic,
  EBIC_no_finito= g$n_EBIC_no_finito,
  cuadra        = (g$n_evaluables_ebic + g$n_EBIC_no_finito) == g$n_candidatos_ebic,
  K_noPD        = g$n_K_noPD,
  logdet_no_fin = g$n_logdet_no_finito,
  vacia         = g$empty_network_selected,
  valida        = g$ebic_selection_valid,
  estado        = g$estado_ebic,
  msg           = g$n_message_R,
  warn          = g$n_warning_R,
  err           = g$n_error)
print(chk)

cat("\n=== REGLA de estado_ebic ===\n")
print(table(g$estado_ebic, useNA = "ifany"))

cat("\n=== FLAG vs REALIDAD: la red vacía NO es un error ===\n")
cat("  filas con empty_network_selected=TRUE y n_error>0 :",
    sum(g$empty_network_selected & g$n_error > 0), "\n")
cat("  filas con empty_network_selected=TRUE y fail_stage no vacío :",
    sum(g$empty_network_selected & !is.na(g$fail_stage) & g$fail_stage != ""), "\n")

write.csv(g, file.path(RES, "verif_instrumentacion_EBIC_v1.csv"), row.names = FALSE, fileEncoding = "UTF-8")
cat("\n[VERIF] FIN — filas escritas:", nrow(g), "| columnas:", ncol(g), "\n")
sink(); close(.sink_con)
