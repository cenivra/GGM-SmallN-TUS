
args <- commandArgs(trailingOnly = TRUE)
motor <- args[1]; out <- args[2]; nvals <- as.integer(strsplit(args[3], ",")[[1]])
.ip <- install.packages
assign("install.packages", function(...) invisible(NULL), envir = globalenv())
suppressWarnings(suppressMessages(source(motor, local = FALSE)))
assign("install.packages", .ip, envir = globalenv())
cb <- crear_config_psicometrica_small_n_v3_1()
cb$interruptores <- list(usar_reporte_integral = FALSE, usar_diagnostico_simulacion = FALSE,
                         usar_validacion_interna = FALSE, usar_analisis_error = FALSE)
cb$config_bootstrap$n_bootstrap <- 0   # OCT-7: sin bootstrap en el grid

# Activar explícitamente el ciclo PRE/POST de registro solicitado por el usuario
cb$REGISTRO_CONFIG <- list(activo = TRUE)

gp <- list(n = nvals, p = c(8, 22, 45, 60), tipo_datos = "ordinales", n_categorias = 5,
           densidad_objetivo = 0.15, fuerza_maxima = 0.35,
           instrumentos_seleccionados = list(c("BIS11", "STAXI2", "OCIR")),
           generador = "auto", estructura = "distribuida")
set.seed(20250215, kind = "L'Ecuyer-CMRG")
res <- run_experiment_grid(grid_params = gp, pipelines = c("moderada", "conservadora"),
                           repeticiones = 2, semilla_base = 20250215, config_base = cb,
                           n_cores_paralelo = 1, verbose = FALSE, pre_generar = TRUE)
write.csv(res, out, row.names = FALSE)
cat("OK", nrow(res), "\n")
