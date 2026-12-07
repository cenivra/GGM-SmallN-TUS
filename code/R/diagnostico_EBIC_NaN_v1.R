# ==============================================================================
# diagnostico_EBIC_NaN_v1.R — TAREA: AUDITORÍA DEL CRITERIO EBIC BAJO MUESTRA PEQUEÑA
#
# NO modifica el motor de producción, ni el generador, ni las 72 corridas del piloto.
# Usa la instrumentación QUE LA PROPIA qgraph OFRECE (`returnAllResults = TRUE`), así
# que la trayectoria no se reimplementa: se lee de la fuente.
#
# Hallazgos del código fuente (qgraph::EBICglassoCore) que guían el diagnóstico:
#   · lambda.max = max(max(S-diag), -min(S-diag));  lambda.min = ratio*lambda.max
#   · lambda = exp(seq(log(lmin), log(lmax), length = nlambda))       [ASCENDENTE]
#   · si threshold=TRUE: a CADA candidato se le aplica  thresh = log(C(p,2))/sqrt(n)
#     sobre la matriz de precisión ANTES de calcular su EBIC
#   · EBIC = -2*L + E*log(n) + 4*E*gamma*log(p),  L = logGaus(S,K,n)  [contiene log(det K)]
#   · opt <- which.min(EBICs)   <-- which.min DESCARTA NaN
# ==============================================================================
M <- "./results unidad/GGM_SmallN_TUS/src/GGM_SMALL_n_PSICOMETRICO.R"
DIR <- "./results unidad/GGM_SmallN_TUS/results"
suppressWarnings(suppressMessages(invisible(capture.output(source(M, local = FALSE)))))
setwd(tempdir())
HASH_MOTOR <- digest::digest(file = M, algo = "sha256")
cat("sha256 motor:", HASH_MOTOR, "\n")
cat("sha256 script:", digest::digest(file = "./results unidad/GGM_SmallN_TUS/src/diagnostico_EBIC_NaN_v1.R", algo = "sha256"), "\n")
cat("fecha:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n\n")

INST8 <- c("BIS11","STAXI2","BSL23","BADS","GAD7","URICA","EROS","OCIR")
PIPES <- c("dificil","conservadora")

# ---- un candidato = una fila -------------------------------------------------
metricas_candidato <- function(K, lambda, gamma, n, S, ebic_oficial) {
  p <- ncol(K)
  offK <- K[lower.tri(K)]
  detK <- tryCatch(det(K), error = function(e) NA_real_)
  # log(det) SIN enmascarar: det>0 -> finito | det==0 -> -Inf | det<0 -> NaN | det NA -> NA
  logdet <- tryCatch(suppressWarnings(log(detK)), error = function(e) NA_real_)
  eigmin <- tryCatch(min(eigen(K, symmetric = TRUE, only.values = TRUE)$values), error = function(e) NA_real_)
  eb <- ebic_oficial                                   # el EBIC lo calcula qgraph, no yo
  eb_recalc <- tryCatch(qgraph::EBIC(S, K, n, gamma, countDiagonal = FALSE), error = function(e) NA_real_)
  pc <- tryCatch(qgraph:::wi2net(K), error = function(e) NULL)
  n_ar_pc <- if (is.null(pc)) NA_integer_ else sum(pc[upper.tri(pc)] != 0)
  data.frame(lambda = lambda, gamma = gamma, n_par = p*(p-1)/2,
             aristas_K = sum(offK != 0), aristas_pc = n_ar_pc,
             K_vacia = all(offK == 0),
             det_K = detK, log_det_K = logdet, log_det_finito = is.finite(logdet),
             log_det_es_NaN = is.nan(logdet), det_K_negativo = is.finite(detK) && detK < 0,
             eigen_min_K = eigmin, K_PD = !is.na(eigmin) && eigmin > 0,
             EBIC = eb, EBIC_finito = is.finite(eb),
             EBIC_recalculado = eb_recalc,
             EBIC_coincide = isTRUE(all.equal(eb, eb_recalc)), stringsAsFactors = FALSE)
}

analizar <- function(n, p, estructura, pipeline, rep = 1L) {
  semilla <- 20250215 + 1000L + rep*100L + which(PIPES == pipeline)
  cond <- list(n = n, p = p, tipo_datos = "ordinales", n_categorias = 5,
               densidad_objetivo = 0.15, fuerza_maxima = 0.35,
               instrumentos = list(if (estructura == "distribuida") INST8 else c("STAXI2","BIS11","OCIR")),
               generador = "items", estructura = estructura)
  verdad <- .generar_estructura_condicion(cond, semilla)
  sim <- simular_datos_psicometricos_v3_1(estructura = verdad, n = n, tipo_datos = "ordinales",
                                          n_categorias = 5, semilla = semilla + 100L, verbose = FALSE)
  p_real <- ncol(sim$datos)
  S0 <- calcular_correlaciones_robustas_psicometricas_v3_1(sim$datos, "ordinales", n, p_real, verbose = FALSE)
  eig0 <- min(eigen(S0, symmetric = TRUE, only.values = TRUE)$values)
  S1 <- S0; nearpd <- FALSE; drel <- NA_real_
  if (eig0 < 1e-6) { S1 <- as.matrix(Matrix::nearPD(S0, corr = TRUE, keepDiag = TRUE)$mat); nearpd <- TRUE
                     drel <- sqrt(sum((S1-S0)^2))/sqrt(sum(S0^2)) }

  gamma_v <- if (pipeline == "dificil") 0.1 else 0.2
  ratio_v <- if (pipeline == "dificil") 0.005 else 0.01

  # contadores separados y SIN nombres ambiguos (Objetivo 8)
  cont <- list(n_warning_R = 0L, n_message_R = 0L, n_empty_network_messages = 0L, n_errors = 0L,
               msg_error = NA_character_)
  ejecutar <- function(thr) {
    withCallingHandlers(
      tryCatch(qgraph::EBICglasso(S = S1, n = n, gamma = gamma_v,
                 lambda.min.ratio = ratio_v, nlambda = 100, threshold = thr,
                 # [CORRECCION 2026-10-07] Se instrumenta por `EBICglasso`, NO por
                 # `EBICglassoCore`: el Core tiene valores por omisión distintos (refit, etc.)
                 # y NO reproduce al motor. Comprobado: con la misma S, el Core aborta con
                 # «Valores infinitos o faltantes en 'x'» y `EBICglasso` (la vía real) devuelve
                 # OK. `returnAllResults = TRUE` es una opción pública de EBICglasso.
                 returnAllResults = TRUE, verbose = FALSE),
               error = function(e) { cont$n_errors <<- cont$n_errors + 1L; cont$msg_error <<- conditionMessage(e); NULL }),
      warning = function(w) { cont$n_warning_R <<- cont$n_warning_R + 1L; invokeRestart("muffleWarning") },
      message = function(m) { cont$n_message_R <<- cont$n_message_R + 1L
        if (grepl("empty network", conditionMessage(m))) cont$n_empty_network_messages <<- cont$n_empty_network_messages + 1L
        invokeRestart("muffleMessage") })
  }
  raw <- ejecutar(FALSE)   # camino crudo (sin el umbral interno)
  thr <- ejecutar(TRUE)    # camino del MOTOR (threshold = TRUE)
  if (is.null(thr) || is.null(raw)) {
    cat(sprintf("  [FALLO REAL] n=%d %s: raw=%s thr=%s error=%s\n", n, pipeline,
                is.null(raw), is.null(thr), cont$msg_error))
    return(NULL)
  }

  tray <- do.call(rbind, lapply(seq_along(thr$lambda), function(i)
    cbind(config = "MOTOR_thresholdTRUE", indice = i,
          metricas_candidato(thr$results$wi[,,i], thr$lambda[i], gamma_v, n, S1, thr$ebic[i]))))
  tray_raw <- do.call(rbind, lapply(seq_along(raw$lambda), function(i)
    cbind(config = "crudo_thresholdFALSE", indice = i,
          metricas_candidato(raw$results$wi[,,i], raw$lambda[i], gamma_v, n, S1, raw$ebic[i]))))

  # --- regla original vs contrafactual (Objetivo 3/4)
  decidir <- function(t) {
    fin <- which(t$EBIC_finito)
    orig <- if (all(!t$EBIC_finito)) NA_integer_ else which.min(t$EBIC)   # which.min descarta NaN
    alt  <- if (!length(fin)) NA_integer_ else fin[which.min(t$EBIC[fin])]
    list(orig = orig, alt = alt,
         ar_orig = if (is.na(orig)) NA_integer_ else t$aristas_pc[orig],
         ar_alt  = if (is.na(alt))  NA_integer_ else t$aristas_pc[alt],
         ebic_orig = if (is.na(orig)) NA_real_ else t$EBIC[orig],
         ebic_alt  = if (is.na(alt))  NA_real_ else t$EBIC[alt],
         n_validos = length(fin), n_no_validos = sum(!t$EBIC_finito),
         cambia = !is.na(orig) && !is.na(alt) && orig != alt)
  }
  d_motor <- decidir(tray); d_crudo <- decidir(tray_raw)
  clase <- if (is.na(d_motor$orig)) "C_no_evaluable"
           else if (!d_motor$cambia) "A_vacia_robusta"
           else "B_sensible_a_candidatos_no_evaluables"
  # etiqueta de reportabilidad (reglas explícitas, no dependen de F1)
  rep_lab <- if (cont$n_errors > 0) "EBIC_NO_EVALUABLE"
             else if (d_motor$n_no_validos == 0) "EBIC_EVALUABLE"
             else if (!d_motor$cambia) "SELECCION_VACIA_ROBUSTA"
             else "SELECCION_VACIA_SENSIBLE_A_NAN"

  res <- data.frame(
    seed = semilla, n = n, p = p_real, estructura = estructura, pipeline = pipeline,
    asociacion_PD = !(eig0 < 1e-6), eigen_min_asociacion = eig0, nearPD = nearpd, dist_rel_nearPD = drel,
    lambda_min = min(thr$lambda), lambda_max = max(thr$lambda), n_candidatos = length(thr$lambda),
    n_nan_logdet = sum(!tray$log_det_finito), n_K_noPD = sum(!tray$K_PD),
    n_candidatos_K_vacia = sum(tray$K_vacia), n_EBIC_no_finito = sum(!tray$EBIC_finito),
    n_EBIC_no_finito_crudo = sum(!tray_raw$EBIC_finito),
    n_empty_network_messages = cont$n_empty_network_messages,
    n_warning_R = cont$n_warning_R, n_message_R = cont$n_message_R, n_errors = cont$n_errors,
    msg_error = cont$msg_error,
    umbral_interno = log(p_real*(p_real-1)/2)/sqrt(n),
    aristas_ganador_original = d_motor$ar_orig, EBIC_ganador = d_motor$ebic_orig,
    # --- hasta dónde llega la cadena DEL MOTOR: su umbral P75 acotado sobre el ganador ---
    aristas_antes_umbral_motor = {
      pcw <- tryCatch(qgraph:::wi2net(thr$optwi), error = function(e) NULL)
      if (is.null(pcw)) NA_integer_ else sum(abs(pcw[upper.tri(pcw)]) > 0) },
    umbral_motor = {
      pcw <- tryCatch(qgraph:::wi2net(thr$optwi), error = function(e) NULL)
      if (is.null(pcw)) NA_real_ else { v <- abs(pcw[upper.tri(pcw)]); vp <- v[v > 0]
        if (length(vp)) max(0.06, min(0.15, quantile(vp, .75))) else 0.08 } },
    aristas_tras_umbral_motor = {
      pcw <- tryCatch(qgraph:::wi2net(thr$optwi), error = function(e) NULL)
      if (is.null(pcw)) NA_integer_ else { v <- abs(pcw[upper.tri(pcw)]); vp <- v[v > 0]
        u <- if (length(vp)) max(0.06, min(0.15, quantile(vp, .75))) else 0.08; sum(v > u) } },
    candidatos_evaluables = d_motor$n_validos, candidatos_no_evaluables = d_motor$n_no_validos,
    aristas_ganador_sin_invalidos = d_motor$ar_alt, EBIC_ganador_alternativo = d_motor$ebic_alt,
    cambia_la_seleccion = d_motor$cambia, clase = clase, reportabilidad = rep_lab,
    aristas_ganador_crudo = d_crudo$ar_orig, aristas_ganador_crudo_sin_invalidos = d_crudo$ar_alt,
    n_EBIC_no_finito_crudo_ = d_crudo$n_no_validos,
    verdad_aristas = verdad$n_aristas, stringsAsFactors = FALSE)
  list(res = res, tray = rbind(tray, tray_raw))
}

apilar <- function(lst, etiqueta) {
  cols <- unique(unlist(lapply(lst, names)))
  for (k in seq_along(lst)) {
    faltan <- setdiff(cols, names(lst[[k]]))
    if (length(faltan)) cat(sprintf("  [apilar:%s] entrada %d SIN columnas: %s\n", etiqueta, k, paste(faltan, collapse = ", ")))
    for (cc in faltan) lst[[k]][[cc]] <- NA
    lst[[k]] <- lst[[k]][, cols, drop = FALSE]
  }
  do.call(rbind, lst)
}
TAB <- list(); TRAY <- list()
for (n in c(30L, 50L, 100L, 200L)) for (pl in PIPES) {
  cat(sprintf("[cond] n=%3d p=60 %-13s ... ", n, pl)); flush.console()
  r <- tryCatch(analizar(n, 60L, "distribuida", pl), error = function(e) e)
  if (inherits(r, "error") || is.null(r)) { cat("  [cond] SALTADA (ver motivo arriba)\n"); next }
  r$res$condicion <- sprintf("n%d_%s", n, pl)
  r$tray$condicion <- sprintf("n%d_%s", n, pl)
  TAB[[length(TAB)+1]] <- r$res; TRAY[[length(TRAY)+1]] <- r$tray
  cat(sprintf("candidatos=%s cols=%d | NaN_logdet=%s K_noPD=%s EBIC_noFinito=%s | ganador=%s (%s)\n",
      paste(r$res$n_candidatos, collapse=""), ncol(r$res),
      paste(r$res$n_nan_logdet, collapse=""), paste(r$res$n_K_noPD, collapse=""),
      paste(r$res$n_EBIC_no_finito, collapse=""),
      paste(r$res$aristas_ganador_original, collapse=""), paste(r$res$clase, collapse="")))
}
RES <- apilar(TAB, "condiciones"); TRAY <- apilar(TRAY, "trayectorias")
write.csv(RES, file.path(DIR, "diagnostico_EBIC_NaN_v1_condiciones.csv"), row.names = FALSE, fileEncoding = "UTF-8")
write.csv(TRAY, file.path(DIR, "diagnostico_EBIC_NaN_v1_trayectorias.csv"), row.names = FALSE, fileEncoding = "UTF-8")
saveRDS(list(condiciones = RES, trayectorias = TRAY), file.path(DIR, "diagnostico_EBIC_NaN_v1.rds"))
cat("\n=== TABLA POR CONDICIÓN (Objetivo 9A) ===\n"); print(RES[, c("condicion","asociacion_PD","n_candidatos","n_nan_logdet","n_K_noPD",
      "n_EBIC_no_finito","n_EBIC_no_finito_crudo","candidatos_evaluables","aristas_ganador_original",
      "aristas_ganador_sin_invalidos","cambia_la_seleccion","clase","reportabilidad")], row.names = FALSE)
cat("\n[EBIC-NaN] FIN\n")
