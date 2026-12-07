# ==============================================================================
# DRIVER_oct.R — driver ejecutable de la iteración _oct
# ==============================================================================
# Corre, de punta a punta y con una config PEQUEÑA (para que sea rápido):
#   1. source() del motor _oct (con `install.packages` neutralizado, como hacen los workers).
#   2. run_experiment_grid con `generador = "auto"` -> subescalas en p<=22 e ítems en p>22.
#   3. calibrar_mapa_regimen()     sobre la tabla del grid  (antes huérfana).
#   4. resumen_aprendizaje_v4()    si hay memoria de agente  (antes huérfana).
#
# Uso:
#   Rscript --vanilla DRIVER_oct.R
#   Rscript --vanilla DRIVER_oct.R <ruta_motor>   # para apuntar a otro motor
#
# Ejecuta desde cualquier lugar: resuelve el motor como hermano de ESTE script.
# ==============================================================================

`%||%` <- function(a, b) if (!is.null(a) && length(a) > 0) a else b

.ruta_driver <- tryCatch({
  of <- vapply(sys.frames(), function(fr) {
    o <- fr$ofile
    if (is.null(o) || !length(o) || !nzchar(o[1])) "" else as.character(o[1])
  }, character(1))
  of <- of[nzchar(of)]
  cands <- c(of, sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
  cands <- cands[grepl("DRIVER_oct\\.R$", basename(cands))]
  if (length(cands)) normalizePath(cands[1], mustWork = FALSE) else getwd()
}, error = function(e) getwd())

.motor <- local({
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) >= 1 && file.exists(args[1])) return(normalizePath(args[1]))
  p <- file.path(dirname(.ruta_driver), "GGM_SMALL_n_PSICOMETRICO_oct.R")
  if (file.exists(p)) return(normalizePath(p))
  stop("No se encontró GGM_SMALL_n_PSICOMETRICO_oct.R. Pásalo como argumento 1.")
})

cat(sprintf("[DRIVER_oct] motor: %s\n", .motor))

# Neutralizar install.packages durante la carga (evita llamadas de red por 'agraph').
.ip_original <- install.packages
assign("install.packages", function(...) invisible(NULL), envir = globalenv())
suppressWarnings(suppressMessages(source(.motor, local = FALSE)))
assign("install.packages", .ip_original, envir = globalenv())

cat("[DRIVER_oct] motor cargado.\n")

# ------------------------------------------------------------------------------
# Grid PEQUEÑO con generador = "auto": subescalas hasta el tope y ítems por encima.
# ------------------------------------------------------------------------------
grid_params <- list(
  n = c(30, 60),                 # pequeño: n/p exige estrategias conservadoras
  p = c(12, 22, 45, 60),         # <=22 -> subescalas ; >22 -> items (AUTO)
  tipo_datos = "ordinales",
  n_categorias = 5,
  densidad_objetivo = 0.15,
  fuerza_maxima = 0.35,
  instrumentos_seleccionados = list(c("BIS11", "STAXI2", "OCIR")),
  generador = "auto",
  estructura = "distribuida"
)

cat("[DRIVER_oct] ejecutando grid mixto (generador=auto)...\n")
resultados <- run_experiment_grid(
  grid_params = grid_params,
  pipelines = c("moderada", "conservadora"),
  repeticiones = 1,
  n_cores_paralelo = 1,
  verbose = TRUE,
  guardar_resultados = "resultados_driver_oct.csv"
)

# Comprobación del despacho por fila (p<=22 -> subescalas ; p>22 -> items)
if (!is.null(resultados) && nrow(resultados) > 0 && "generador" %in% names(resultados)) {
  cat("\n[DRIVER_oct] despacho por fila (p -> generador):\n")
  print(unique(resultados[, c("n", "p", "generador")]))
}

# ------------------------------------------------------------------------------
# Post-hoc: calibrar_mapa_regimen (antes huérfana)
# ------------------------------------------------------------------------------
if (!is.null(resultados) && nrow(resultados) > 0) {
  tryCatch({
    mapa <- calibrar_mapa_regimen(resultados, metrica = "MCC", n_boot = 500,
                                  guardar = TRUE, dir_salida = ".")
    cat("\n[DRIVER_oct] calibrar_mapa_regimen -> mapa regimen (n/p):\n")
    print(mapa$mapa[, c("banda", "celda_optima", "metrica_media", "n_replicas")])
  }, error = function(e) warning("[DRIVER_oct] calibrar_mapa_regimen falló: ", e$message))
}

# ------------------------------------------------------------------------------
# resumen_aprendizaje_v4 (antes huérfana) si existe memoria de agente
# ------------------------------------------------------------------------------
if (!is.null(resultados) && !is.null(attr(resultados, "agente"))) {
  tryCatch({
    cat("\n[DRIVER_oct] resumen_aprendizaje_v4(memoria del agente):\n")
    print(resumen_aprendizaje_v4(attr(resultados, "agente")))
  }, error = function(e) warning("[DRIVER_oct] resumen_aprendizaje_v4 falló: ", e$message))
} else {
  cat("\n[DRIVER_oct] sin memoria de agente en esta corrida (resumen_aprendizaje_v4 no aplica).\n")
}

# ------------------------------------------------------------------------------
# ejecutar_episodio_aprendizaje (antes huérfana): episodio con k réplicas promediadas.
# OJO: espera un ESCENARIO (n/p/densidad/instrumentos), no la config del estimador.
# ------------------------------------------------------------------------------
esc_episodio <- list(
  n = 60, p = 8, tipo_datos = "ordinales", n_categorias = 5,
  densidad_objetivo = 0.15, fuerza_maxima = 0.35,
  instrumentos = c("BIS11", "STAXI2", "OCIR")
)
tryCatch({
  ep <- ejecutar_episodio_aprendizaje(
    config = esc_episodio, estrategia = "moderada",
    parametros = list(gamma = 0.25, lambda_min_ratio = 0.01, umbral = 0.12),
    k_replicas = 2, verbose = TRUE)
  cat(sprintf("[DRIVER_oct] ejecutar_episodio_aprendizaje: recompensa media = %.3f (k_efectivas=%s).\n",
              ep$recompensa_media %||% NA_real_, ep$k_efectivas %||% NA))
}, error = function(e) warning("[DRIVER_oct] ejecutar_episodio_aprendizaje falló: ", e$message))

cat("\n[DRIVER_oct] listo.\n")
