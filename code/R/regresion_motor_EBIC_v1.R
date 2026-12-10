# ==============================================================================
# regresion_motor_EBIC_v1.R  —  Objetivos 8, 9 y 17: el motor nuevo reproduce el viejo
#
#  1) re-ejecuta celdas del piloto con diagnostics = FALSE y compara con el CSV histórico
#  2) re-ejecuta con diagnostics = TRUE y comprueba que las columnas científicas NO cambian
#  3) verifica que las columnas diagnósticas nuevas aparecen y son coherentes
# ==============================================================================
M <- "./results unidad/GGM_SmallN_TUS/src/GGM_SMALL_n_PSICOMETRICO.R"
RES <- "./results unidad/GGM_SmallN_TUS/results"
suppressWarnings(suppressMessages(invisible(capture.output(source(M, local = FALSE)))))
setwd(tempdir())
cat("sha256 motor NUEVO:", digest::digest(file = M, algo = "sha256"), "\n")
cat("PILOTO histórico:", digest::digest(file = file.path(RES, "grid_diseno_6x2_piloto_20261007.csv"), algo = "sha256"), "\n\n")

# [ROBUSTEZ] La salida se escribe TAMBIÉN a un archivo propio. Motivo: el stdout de un
# proceso desprendido se pierde si el padre que abrió el handle muere — pasó el 2026-10-07
# y se perdió la corrida entera. La salida va al archivo desde R.
.salida <- file.path(RES, "regresion_motor_EBIC_v1_salida.txt")
.sink_con <- file(.salida, open = "w", encoding = "UTF-8")
sink(.sink_con, split = TRUE)
options(max.print = 1e6)   # [FIX] la tabla del PASO 3 salió truncada por max.print el 2026-10-07

INST8 <- c("BIS11","STAXI2","BSL23","BADS","GAD7","URICA","EROS","OCIR")
INST3 <- c("STAXI2","BIS11","OCIR")
# OJO: list(), NO c(). `c(30, 30, "distribuida")` coacciona TODO a character, y entonces
# `combinaciones$p > max_vars` compara lexicograficamente ("30" > "190" es TRUE) y el grid
# se descarta solo. Aprendido a golpes el 2026-10-07.
CELLS <- list(list(30,30,"distribuida"), list(30,30,"concentrada"),
              list(30,60,"distribuida"), list(30,60,"concentrada"),
              list(200,60,"distribuida"), list(200,60,"concentrada"))
CIENT <- c("exito","fail_stage","F1","MCC","Hamming_Norm","Jaccard","Sensibilidad","Especificidad",
           "Precision","Densidad_Estimada","Densidad_Verdadera","Error_Densidad","Sesgo_Densidad",
           "Sensibilidad_Intra","Sensibilidad_Inter","Grado_Promedio","Densidad_Intra_Red",
           "Densidad_Inter_Red","N_Hubs","semilla","n","p","estructura","replica","pipeline")

correr <- function(n, p, est, diagnostics, etq) {
  cfg <- crear_config_psicometrica_small_n_v3_1()
  cfg$config_bootstrap$n_bootstrap <- 0; cfg$config_bootstrap$paralelo <- FALSE
  cfg$interruptores <- list(usar_reporte_integral = FALSE, usar_diagnostico_simulacion = FALSE)
  cfg$diagnostics <- diagnostics
  gp <- list(n = n, p = p, tipo_datos = "ordinales", n_categorias = 5, densidad_objetivo = 0.15,
             fuerza_maxima = 0.35,
             instrumentos_seleccionados = list(if (est == "distribuida") INST8 else INST3),
             generador = "items", estructura = est)
  r <- run_experiment_grid(grid_params = gp, pipelines = c("dificil","conservadora"),
        repeticiones = 3, config_base = cfg, semilla_base = 20250215, verbose = FALSE,
        guardar_resultados = file.path(tempdir(), paste0(etq, ".csv")),
        n_cores_paralelo = 1, pre_generar = FALSE, timeout_segundos = 600)
  as.data.frame(r)
}

viejo <- read.csv(file.path(RES, "grid_diseno_6x2_piloto_20261007.csv"), stringsAsFactors = FALSE,
                  fileEncoding = "UTF-8")
clave <- function(d) paste(d$n, d$p, d$estructura, d$replica, d$pipeline, sep = "|")

cat("=== PASO 1: diagnostics = FALSE contra el piloto histórico ===\n")
acum <- list()
for (c3 in CELLS) {
  d <- correr(c3[[1]], c3[[2]], c3[[3]], FALSE, sprintf("reg_off_%s_%s_%s", c3[[1]], c3[[2]], c3[[3]]))  # [FIX] incluir p: antes p=30 y p=60 colisionaban
  acum[[length(acum)+1]] <- d
  cat(sprintf("  celda n=%s p=%s %-12s -> %d filas\n", c3[[1]], c3[[2]], c3[[3]], nrow(d)))
}
nuevo_off <- do.call(rbind, acum)
# el piloto se re-ejecutó con i=1 por celda: mismo mapeo de claves
v <- viejo[clave(viejo) %in% clave(nuevo_off), ]
n <- nuevo_off[clave(nuevo_off) %in% clave(v), ]
v <- v[order(clave(v)), ]; n <- n[order(clave(n)), ]
cat(sprintf("  filas comparables: viejo=%d nuevo=%d\n", nrow(v), nrow(n)))
if (nrow(v) != nrow(n)) { cat("  [FALLO] no coinciden las filas\n"); quit(status = 2) }

dif <- character(0)
for (cc in intersect(CIENT, intersect(names(v), names(n)))) {
  a <- v[[cc]]; b <- n[[cc]]
  if (is.numeric(a) && is.numeric(b)) {
    if (!isTRUE(all.equal(a, b, tolerance = 1e-12))) dif <- c(dif, cc)
  } else if (!identical(as.character(a), as.character(b))) dif <- c(dif, cc)
}
cat(sprintf("  columnas científicas comparadas: %d\n", length(intersect(CIENT, names(v)))))
cat("  COLUMNAS QUE DIFIEREN:", if (length(dif)) paste(dif, collapse = ", ") else "(ninguna)\n")
tab <- data.frame(n = v$n, p = v$p, estructura = v$estructura, replica = v$replica,
                  pipeline = v$pipeline, F1_viejo = v$F1, F1_nuevo = n$F1,
                  aristas_est = n$Densidad_Estimada, igual = v$F1 == n$F1)
cat("\n  tabla antes/después (primeras 8 filas):\n"); print(head(tab, 8))

cat("\n=== PASO 2: diagnostics = TRUE no debe cambiar lo científico ===\n")
acum2 <- list()
for (c3 in CELLS[1:2]) {
  d <- correr(c3[[1]], c3[[2]], c3[[3]], TRUE, sprintf("reg_on_%s_%s_%s", c3[[1]], c3[[2]], c3[[3]]))  # [FIX] incluir p (misma colisión)
  acum2[[length(acum2)+1]] <- d
}
nuevo_on <- do.call(rbind, acum2)
sub_off <- nuevo_off[nuevo_off$n == 30 & nuevo_off$p == 30, ]
# [FIX] el PASO 2 comparaba por POSICIÓN sin comprobar que hubiera el mismo número de filas
if (nrow(sub_off) != nrow(nuevo_on)) { cat("  [FALLO] PASO 2: distinto numero de filas\n"); quit(status = 3) }
k2 <- clave(sub_off); k3 <- clave(nuevo_on)
a <- sub_off[order(k2), ]; b <- nuevo_on[order(k3), ]
dif2 <- character(0)
for (cc in intersect(CIENT, names(a))) {
  x <- a[[cc]]; y <- b[[cc]]
  if (is.numeric(x) && is.numeric(y)) { if (!isTRUE(all.equal(x, y, tolerance = 1e-12))) dif2 <- c(dif2, cc) }
  else if (!identical(as.character(x), as.character(y))) dif2 <- c(dif2, cc)
}
cat("  diagnostics=TRUE vs FALSE -> columnas científicas que difieren:",
    if (length(dif2)) paste(dif2, collapse = ", ") else "(ninguna)", "\n")

cat("\n=== PASO 3: la instrumentación nueva existe y es coherente ===\n")
nuevas <- c("n_candidatos_ebic","n_evaluables_ebic","n_no_evaluables_ebic","n_EBIC_no_finito","n_K_noPD",
            "n_logdet_no_finito","n_logdet_NaN","lambda_ganador_ebic","EBIC_ganador_ebic",
            "aristas_ganador_ebic","empty_network_selected","ebic_selection_valid","estado_ebic",
            "umbral_interno_qgraph","n_warning_R","n_message_R","n_error")
falta <- setdiff(nuevas, names(nuevo_on))
cat("  columnas nuevas que FALTAN:", if (length(falta)) paste(falta, collapse=", ") else "(ninguna)", "\n")
print(nuevo_on[, c("n","p","estructura","pipeline","estado_ebic","n_candidatos_ebic",
                   "n_evaluables_ebic","n_EBIC_no_finito","n_K_noPD","empty_network_selected",
                   "n_message_R","n_error","n_warnings")])
cat("\n=== VEREDICTO ===\n")
cat("  PASO 1 (reproduce el histórico):", if (length(dif)==0) "IDENTICO" else "DIFIERE", "\n")
cat("  PASO 2 (diagnóstico no altera):", if (length(dif2)==0) "IDENTICO" else "DIFIERE", "\n")
cat("  PASO 3 (instrumentación)      :", if (length(falta)==0) "COMPLETA" else "INCOMPLETA", "\n")
cat("\n[REGRESION] FIN\n")
sink(); close(.sink_con)   # [ROBUSTEZ] cerrar el archivo de salida
