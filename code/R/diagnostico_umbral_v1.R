# ==============================================================================
# diagnosticar_umbral_v1.R  —  FASE 1 + FASE 2
# ¿DÓNDE DESAPARECEN LAS ARISTAS?  n=30/100/200 con p=60.
#
# NO modifica el motor: reproduce su cadena paso a paso y captura los objetos
# intermedios. No cambia la lógica científica ni sustituye el método.
#   datos -> asociación -> nearPD -> GGM (EBICglasso) -> previos a umbral ->
#   umbral -> adyacencia -> métricas
# ==============================================================================
M <- "./results unidad/GGM_SmallN_TUS/src/GGM_SMALL_n_PSICOMETRICO.R"
suppressWarnings(suppressMessages(invisible(capture.output(source(M, local = FALSE)))))
setwd(tempdir())
cat("sha256 del motor:", digest::digest(file = M, algo = "sha256"), "\n")
cat("fecha:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

INST8 <- c("BIS11","STAXI2","BSL23","BADS","GAD7","URICA","EROS","OCIR")
PIPELINES <- c("dificil","conservadora")
cuant <- function(v, q) as.numeric(quantile(v, q, na.rm = TRUE, names = FALSE))

analizar <- function(n, p, estructura, pipeline, rep = 1L) {
  # misma derivación de semilla que el grid (i=1 porque el piloto llamó una condición por vez)
  semilla <- 20250215 + 1000L + rep * 100L + which(PIPELINES == pipeline)
  cond <- list(n = n, p = p, tipo_datos = "ordinales", n_categorias = 5,
               densidad_objetivo = 0.15, fuerza_maxima = 0.35,
               instrumentos = list(if (estructura == "distribuida") INST8 else c("STAXI2","BIS11","OCIR")),
               generador = "items", estructura = estructura)
  verdad <- .generar_estructura_condicion(cond, semilla)
  sim <- simular_datos_psicometricos_v3_1(estructura = verdad, n = n, tipo_datos = "ordinales",
                                          n_categorias = 5, semilla = semilla + 100L, verbose = FALSE)
  datos <- sim$datos; p_real <- ncol(datos)

  # (1)(2)(3) asociación antes / después de nearPD
  S0 <- calcular_correlaciones_robustas_psicometricas_v3_1(datos, "ordinales", n, p_real, verbose = FALSE)
  eig0 <- min(eigen(S0, symmetric = TRUE, only.values = TRUE)$values)
  S1 <- S0; nearpd <- FALSE
  if (eig0 < 1e-6) { S1 <- as.matrix(Matrix::nearPD(S0, corr = TRUE, keepDiag = TRUE)$mat); nearpd <- TRUE }
  dist_rel <- if (nearpd) sqrt(sum((S1 - S0)^2)) / sqrt(sum(S0^2)) else NA_real_

  # (4)(5)(6)(7)(8) el estimador, SIN umbral y CON umbral
  args <- list(S = S1, n = n, verbose = FALSE)
  args$gamma <- if (pipeline == "dificil") 0.1 else 0.2
  # `dificil` fija lambda.min.ratio = 0.005; `conservadora` lo deja en el valor por omisión de
  # EBICglasso (así lo hace el motor). No se pasa el argumento en ese caso.
  if (pipeline == "dificil") args$lambda.min.ratio <- 0.005
  crudo <- tryCatch(do.call(qgraph::EBICglasso, c(args, list(threshold = FALSE))), error = function(e) NULL)
  qg    <- tryCatch(do.call(qgraph::EBICglasso, c(args, list(threshold = TRUE))),  error = function(e) NULL)

  resumen <- function(Theta) {
    if (is.null(Theta)) return(list(off_cero = NA, off_no_cero = NA, q = rep(NA, 6)))
    off <- Theta[upper.tri(Theta)]
    list(off_cero = sum(off == 0), off_no_cero = sum(off != 0),
         q = c(cuant(abs(off), .50), cuant(abs(off), .75), cuant(abs(off), .90),
               cuant(abs(off), .95), cuant(abs(off), .99), max(abs(off), na.rm = TRUE)))
  }
  r_crudo <- resumen(crudo); r_qg <- resumen(qg)

  # (9)(10)(11)(12)(13) umbral del motor y su efecto, sobre las parciales
  umbral_de <- function(Theta) {
    pc <- calcular_correlaciones_parciales_robustas_v3(normalizar_matriz_precision_v3_1(Theta), p_real, verbose = FALSE)
    v <- abs(pc[upper.tri(pc)]); vp <- v[v > 0]
    u_crudo <- if (length(vp)) cuant(vp, .75) else NA_real_
    u <- if (is.na(u_crudo)) 0.08 else max(0.06, min(0.15, u_crudo))
    list(pc = pc, u_crudo = u_crudo, u = u,
         aristas_antes = sum(v > 0), aristas_despues = sum(v > u),
         densidad_antes = sum(v > 0)/(p_real*(p_real-1)/2),
         densidad_despues = sum(v > u)/(p_real*(p_real-1)/2),
         prop_p75 = mean(v > u))
  }
  u_crudo <- umbral_de(crudo); u_qg <- umbral_de(qg)

  # el motor completo, para anclar contra el piloto
  cfg <- crear_config_psicometrica_small_n_v3_1(n = n, p = p_real,
    instrumentos_seleccionados = cond$instrumentos[[1]], tipo_datos = "ordinales")
  cfg$config_bootstrap$n_bootstrap <- 0; cfg$config_bootstrap$paralelo <- FALSE
  motor <- suppressWarnings(suppressMessages(estimar_red_psicometrica_small_n_v3_1(
    datos = datos, n = n, p = p_real, tipo_datos = "ordinales",
    instrumentos = cond$instrumentos[[1]], config = cfg, estrategia = pipeline,
    semilla = semilla + 200L, verbose = FALSE)))

  list(n = n, p = p_real, est = estructura, pipe = pipeline, semilla = semilla,
       noPD = eig0 < 1e-6, eig_min = eig0, nearpd = nearpd, dist_rel = dist_rel,
       crudo = r_crudo, qg = r_qg, u_crudo = u_crudo, u_qg = u_qg,
       motor_aristas = motor$n_aristas, motor_dens = motor$densidad,
       verd_aristas = verdad$n_aristas, verd_dens = verdad$densidad)
}

FILAS <- list()
for (n in c(30L, 50L, 100L, 200L)) for (pl in PIPELINES) {
  cat(sprintf("  analizando n=%3d p=60 %-13s ... ", n, pl)); flush.console()
  r <- tryCatch(analizar(n, 60L, "distribuida", pl), error = function(e) e)
  if (inherits(r, "error")) { cat("ERROR:", conditionMessage(r), "\n"); next }
  FILAS[[length(FILAS)+1]] <- r; cat("ok\n")
}
cat("\n")
cat("================= FASE 1/2: DÓNDE DESAPARECEN LAS ARISTAS =================\n\n")
for (r in FILAS) {
  cat(sprintf("### n=%d p=%d %s [%s]  semilla=%d\n", r$n, r$p, r$est, r$pipe, r$semilla))
  cat(sprintf("  asociación : PD=%s eigen_min=%.3e  nearPD=%s dist_rel=%.3e\n",
              !r$noPD, r$eig_min, r$nearpd, r$dist_rel))
  cat(sprintf("  GGM crudo  : off-diag cero=%s  no-cero=%s  |off| P50=%.4f P75=%.4f P90=%.4f P95=%.4f P99=%.4f max=%.4f\n",
              r$crudo$off_cero, r$crudo$off_no_cero, r$crudo$q[1], r$crudo$q[2], r$crudo$q[3],
              r$crudo$q[4], r$crudo$q[5], r$crudo$q[6]))
  cat(sprintf("  GGM qgraph : off-diag cero=%s  no-cero=%s  |off| P50=%.4f P75=%.4f P90=%.4f max=%.4f\n",
              r$qg$off_cero, r$qg$off_no_cero, r$qg$q[1], r$qg$q[2], r$qg$q[3], r$qg$q[6]))
  cat(sprintf("  umbral     : P75_crudo=%.4f -> umbral aplicado=%.4f\n", r$u_crudo$u_crudo, r$u_crudo$u))
  cat(sprintf("     sobre crudo: aristas antes=%d despues=%d | densidad %.4f -> %.4f\n",
              r$u_crudo$aristas_antes, r$u_crudo$aristas_despues, r$u_crudo$densidad_antes, r$u_crudo$densidad_despues))
  cat(sprintf("     sobre qgraph: P75=%.4f umbral=%.4f | antes=%d despues=%d\n",
              r$u_qg$u_crudo, r$u_qg$u, r$u_qg$aristas_antes, r$u_qg$aristas_despues))
  cat(sprintf("  MOTOR      : aristas=%d densidad=%.4f  (verdad: %d aristas, %.4f)\n\n",
              r$motor_aristas, r$motor_dens, r$verd_aristas, r$verd_dens))
}
saveRDS(FILAS, "./results unidad/GGM_SmallN_TUS/results/diagnostico_umbral_20261007.rds")
cat("[FASE1-2] FIN\n")
