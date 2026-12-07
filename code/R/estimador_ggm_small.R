# =============================================================================
# 02_estimador_actual.R — Implementación candidata del procedimiento GGM ACTUAL
#
# Reimplementación independiente de la lógica de EXP-025
# (iteraciones_experimentales/ITER_2026-10-28_01/01_calibracion_EXP025.R),
# con EXACTAMENTE tres parches documentados y ningún otro cambio.
#
#   PARCHE 1 (aic_vals): EXP-025:249 usa `numeric(nlambda)` = ceros.
#                        Aquí: `rep(Inf, nlambda)`. Un paso con det(K)<=0
#                        queda en Inf y NO puede ganar el which.min.
#   PARCHE 2 (AICc):     si n - (p+|E|) - 1 <= 0 el criterio NO es evaluable.
#                        Se marca NA y se EXCLUYE de which.min (en EXP-025
#                        quedaba NA dentro de un vector y el mínimo podía
#                        ser espurio).
#   PARCHE 3 (oráculo):  bandera `oracle` explícita; se excluye de toda
#                        agregación operativa. Sigue calculándose, pero sólo
#                        como cota retrospectiva.
#
# LO QUE *NO* SE CAMBIA (verificado contra EXP-025):
#   - Alineación lambda <-> matrices: EXP-025:242-243 ya lo hace bien
#     (`path_lambdas <- rev(gp$rholist)`, `path_wi <- gp$wi[,,nlambda:1]`).
#     Se reproduce literalmente.
#   - penalize.diagonal = FALSE  (EXP-025:234).
#   - glassopath() ordena rholist ASCENDENTE internamente: por eso se pide
#     el camino con `lambdas_asc` y luego se invierte.
#   - Criterios BIC / EBIC(gamma) / AIC: mismas fórmulas.
#
# -----------------------------------------------------------------------------
# ADAPTACIONES OBLIGATORIAS PARA DATOS EMPÍRICOS (documentadas, no silenciosas)
#
# A1 — MATRIZ DE ENTRADA: `cov(X)` + `diag(S) <- 1` NO es la correlación
#   cuando las variables tienen varianzas distintas. Es sólo la diagonal de
#   cov puesta a 1, lo que NO garantiza definida positiva.
#   Verificado 2026-11-27 (n=10, p=30, datos N(0,1)):
#       cov(X); diag(S)<-1   -> lambda_min(S) = -0.7907, 13 autovalores < 0
#       cor(X)               -> lambda_min(S) = -1.1e-15, PSD
#   Con S indefinida, `glassopath()` ENTRA EN BUCLE INFINITO en el código
#   Fortran y NO responde a setTimeLimit() (hay que matar el proceso).
#   => Se usa `cor(X)` (equivalente a estandarizar y luego cov, que es lo que
#      EXP-025 hacía implícitamente al simular con Sigma de escala 1).
#   Es la MISMA matriz que EXP-025 pretendía usar; no cambia el método.
#
# A2 — COSTE EN p GRANDE: con p=240 y L=100, glassopath excede 5 min por
#   réplica (>300 s medidos). Se reduce L según p: L = 100 si p<=60,
#   50 si 60<p<=120, 30 si p>120. Se declara en la tabla de resultados.
# A3 — COLUMNAS CONSTANTES EN LA SUBMUESTRA: con datos ordinales y n=10, es
#   frecuente que una variable tome el mismo valor en los 10 casos. Entonces
#   su varianza es 0 y cor(X) es indefinida (NA). Verificado 2026-11-27 en la
#   base clínica v1: 131/200 réplicas a n=10 fallaban por esta causa.
#   => Con drop_constant=TRUE se EXCLUYEN esas columnas de la réplica y se
#      REGISTRA cuántas se excluyeron (p_used vs p_total). No es un cambio del
#      estimador: una variable sin varianza no aporta información de correlación.
# A4 — PROFUNDIDAD DEL CAMINO DEPENDE DE n: con lambda_min = 0.01*lambda_max,
#   cuando N es grande (p.ej. DASS N=39775) el óptimo de TODOS los criterios
#   cae en el extremo denso del camino y queda TRUNCADO: los seis criterios
#   devolvían el mismo punto con 525 aristas (verificado 2026-11-27).
#   Al extender a 1e-4 los criterios se separan: BIC 617, AIC 806, EBIC0.50 532.
#   => El ratio se escala con n: ratio = 0.01 si n<=100 (régimen small-N para
#      el que fue diseñado EXP-025), y 1e-4 si n>100 (referencias empíricas).
#   Se registra el ratio usado en cada fila de resultados.
# =============================================================================

suppressMessages({
  library(glasso)
})

# Objeto de fallo tipado (no un NULL con atributos, que en R pierde el atributo)
new_ggm_failure <- function(cls, reason) {
  structure(list(ok = FALSE, cls = cls, reason = reason),
            class = c(cls, "ggm_failure"))
}

# ¿Es un fallo? (para usar en los drivers)
is_ggm_failure <- function(x) inherits(x, "ggm_failure")

# ---------------------------------------------------------------------------
# Camino GLASSO con alineación verificada
# ---------------------------------------------------------------------------
ggm_path <- function(S, n, p, nlambda = 100L, ratio = 0.01,
                     penalize.diagonal = FALSE) {
  ut <- upper.tri(S)

  # GUARDA: glassopath() cuelga indefinidamente con S no definida positiva.
  # Se comprueba ANTES de llamar y se devuelve NULL (fallo documentado).
  ev <- tryCatch(eigen(S, symmetric = TRUE, only.values = TRUE)$values,
                 error = function(e) NULL)
  if (is.null(ev) || min(ev) < -1e-8) {
    return(new_ggm_failure("ggm_nonpd",
      sprintf("matriz no definida positiva (lambda_min=%.3e)",
              if (is.null(ev)) NA_real_ else min(ev))))
  }

  lambda_max <- max(abs(S[ut]))
  if (!is.finite(lambda_max) || lambda_max < 1e-8) return(new_ggm_failure("ggm_degenerate_lambda", "lambda_max no finito o < 1e-8"))
  lambda_min <- lambda_max * ratio

  lambdas_desc <- exp(seq(log(lambda_max), log(lambda_min), length.out = nlambda))
  lambdas_asc  <- rev(lambdas_desc)   # glassopath ordena ascendente

  gp <- tryCatch(
    glassopath(S, rholist = lambdas_asc, trace = 0,
               penalize.diagonal = penalize.diagonal),
    error = function(e) NULL
  )
  if (is.null(gp) || is.null(gp$wi)) return(new_ggm_failure("ggm_glassopath_null", "glassopath devolvio NULL o sin wi"))

  # EXP-025:242-243 — invertir para dejar lambda DECRECIENTE
  path_lambdas <- rev(gp$rholist)
  path_wi      <- gp$wi[, , nlambda:1]

  # Verificación explícita de alineación (no se asume)
  ne <- vapply(seq_len(nlambda),
               function(k) sum(path_wi[, , k][ut] != 0), numeric(1))
  aligned <- !is.unsorted(ne)   # lambda decreciente => aristas no decrecientes

  list(lambda = path_lambdas, wi = path_wi, nedge = ne, aligned = aligned)
}

# Elección de L, R y profundidad del camino en función de p y n (A2, A4)
ggm_budget <- function(p, n = 10) {
  b <- if (p <= 60)       list(L = 100L, R = 200L)
       else if (p <= 120) list(L = 50L,  R = 200L)
       else if (p <= 200) list(L = 30L,  R = 100L)
       # p > 200 (sólo HEXACO, p=240): medido 227-262 s/réplica a L=30, es decir
       # ~2 h por n con 3 workers y ~4.5 h en total. Se reduce R a 50
       # (EE = sqrt(p(1-p)/50) <= 0.071 para una proporción) porque el hallazgo
       # que HEXACO aporta es cualitativo (¿se mantiene el patrón vacío/denso a
       # p=240?), no una estimación fina de una tasa. Se declara en la tabla.
       else               list(L = 30L,  R = 50L)
  # A4: referencias con N grande necesitan camino más profundo
  b$ratio <- if (!is.null(n) && n > 100) 1e-4 else 0.01
  b
}

# ---------------------------------------------------------------------------
# Verosimilitud gaussiana (idéntica a EXP-025)
# ---------------------------------------------------------------------------
gauss_ll <- function(K, S, n) {
  d <- tryCatch(determinant(K, logarithm = TRUE),
                error = function(e) list(modulus = -Inf, sign = 1))
  if (!is.finite(d$modulus[1]) || d$sign <= 0) return(NA_real_)
  (n / 2) * (as.numeric(d$modulus[1]) - sum(diag(K %*% S)))
}

# ---------------------------------------------------------------------------
# Criterios de selección: todos sobre el MISMO camino (varianza MC cruzada = 0)
# ---------------------------------------------------------------------------
ggm_criteria <- function(path, S, n, p, gammas = c(0.10, 0.25, 0.50)) {
  L <- length(path$lambda)
  ut <- upper.tri(S)

  ll <- vapply(seq_len(L), function(k) gauss_ll(path$wi[, , k], S, n), numeric(1))
  e  <- path$nedge
  k  <- p + e

  # PARCHE 1: inicializar en Inf, no en 0
  aic  <- rep(Inf, L)
  aicc <- rep(NA_real_, L)   # PARCHE 2: NA = no evaluable, no un valor grande
  bic  <- rep(Inf, L)
  ebic <- matrix(Inf, nrow = length(gammas), ncol = L)

  for (s in seq_len(L)) {
    if (!is.finite(ll[s])) next            # ll NA => Inf, no puede ganar
    bic[s] <- -2 * ll[s] + k[s] * log(n)
    aic[s] <- -2 * ll[s] + 2 * k[s]
    denom  <- n - (p + e[s]) - 1
    if (is.finite(denom) && denom > 0) {   # PARCHE 2
      aicc[s] <- aic[s] + (2 * k[s] * (k[s] + 1)) / denom
    }
    for (gi in seq_along(gammas)) {
      ebic[gi, s] <- -2 * ll[s] + k[s] * log(n) + 4 * gammas[gi] * e[s] * log(p)
    }
  }

  # which.min que EXCLUYE no-finitos y NA de forma explícita
  pick <- function(v) {
    ok <- which(is.finite(v))
    if (!length(ok)) return(NA_integer_)
    ok[which.min(v[ok])]
  }

  out <- list(
    BIC  = pick(bic),
    AIC  = pick(aic),
    AICc = pick(aicc)        # NA si ningún paso evaluable
  )
  for (gi in seq_along(gammas)) {
    out[[sprintf("EBIC_g%03d", round(gammas[gi] * 100))]] <- pick(ebic[gi, ])
  }
  attr(out, "loglik") <- ll
  attr(out, "aicc_evaluable") <- any(is.finite(aicc))
  out
}

# ---------------------------------------------------------------------------
# Estimador del procedimiento ACTUAL
#   Devuelve, por criterio, el conjunto de aristas seleccionado y su lambda.
#   NO devuelve oráculo salvo que se pida explícitamente con `with_oracle`.
# ---------------------------------------------------------------------------
ggm_current_estimator <- function(dat, n = NULL, nlambda = NULL,
                                  gammas = c(0.10, 0.25, 0.50),
                                  penalize.diagonal = FALSE,
                                  with_oracle = FALSE,
                                  truth = NULL,
                                  drop_constant = FALSE,
                                  lambda_ratio = NULL) {
  dat <- as.matrix(dat)
  if (!is.null(n)) {
    if (n > nrow(dat)) stop("n > nrow(dat)")
    dat <- dat[seq_len(n), , drop = FALSE]
  }
  p_total <- ncol(dat)
  n_eff <- nrow(dat)

  # ADAPTACIÓN A3: excluir columnas constantes (documentado en cabecera)
  n_dropped <- 0L
  if (isTRUE(drop_constant)) {
    v <- apply(dat, 2, function(x) {
      xx <- x[!is.na(x)]; length(xx) < 2 || stats::var(xx) < 1e-12
    })
    n_dropped <- sum(v)
    if (all(v)) {
      return(new_ggm_failure("ggm_all_constant",
                             "todas las columnas constantes en la submuestra"))
    }
    dat <- dat[, !v, drop = FALSE]
  }
  p <- ncol(dat)
  if (p < 3) {
    return(new_ggm_failure("ggm_too_few_vars",
                           sprintf("solo %d variables no constantes", p)))
  }

  budget <- ggm_budget(p, n_eff)
  if (is.null(nlambda)) nlambda <- budget$L
  if (is.null(lambda_ratio)) lambda_ratio <- budget$ratio

  S <- tryCatch(stats::cor(dat), error = function(e) NULL)
  if (is.null(S) || anyNA(S)) {
    return(new_ggm_failure("ggm_fail",
                           "cor(X) no calculable (varianza cero o NA)"))
  }

  path <- ggm_path(S, n_eff, p, nlambda = nlambda, ratio = lambda_ratio,
                   penalize.diagonal = penalize.diagonal)
  if (is_ggm_failure(path)) return(path)      # motivo documentado
  if (is.null(path)) {
    return(new_ggm_failure("ggm_fail", "camino GLASSO no construible"))
  }

  crit <- ggm_criteria(path, S, n_eff, p, gammas)
  ut <- upper.tri(S)

  # Conjunto de aristas por criterio
  sets <- lapply(crit, function(idx) {
    if (is.na(idx)) return(rep(FALSE, sum(ut)))
    path$wi[, , idx][ut] != 0
  })

  res <- list(
    p = p, p_total = p_total, p_dropped_const = n_dropped,
    n = n_eff, L = nlambda, lambda_ratio = lambda_ratio,
    path = path, criteria = crit, sets = sets,
    n_edges = vapply(sets, sum, numeric(1)),
    aicc_evaluable = attr(crit, "aicc_evaluable"),
    lambda_sel = vapply(crit, function(idx)
      if (is.na(idx)) NA_real_ else path$lambda[idx], numeric(1)),
    S = S
  )

  # PARCHE 3: oráculo separado, con bandera; nunca en `sets` operativo
  if (with_oracle) {
    if (is.null(truth)) stop("with_oracle=TRUE requiere `truth` (matriz o vector)")
    tv <- if (is.matrix(truth)) truth[ut] != 0 else as.logical(truth)
    f1 <- vapply(seq_len(length(path$lambda)), function(kk) {
      a <- path$wi[, , kk][ut] != 0
      TP <- sum(a & tv); FP <- sum(a & !tv); FN <- sum(!a & tv)
      pr <- if (TP + FP > 0) TP / (TP + FP) else 0
      sn <- if (TP + FN > 0) TP / (TP + FN) else 0
      if (pr + sn > 0) 2 * pr * sn / (pr + sn) else 0
    }, numeric(1))
    kbest <- which.max(f1)
    res$oracle <- list(
      oracle = 1L, label = "ORACLE_RETROSPECTIVO",
      step = kbest, lambda = path$lambda[kbest],
      A = path$wi[, , kbest][ut] != 0, n_edges = sum(path$wi[, , kbest][ut] != 0)
    )
  }
  res
}

# ---------------------------------------------------------------------------
# Prueba de humo integrada (se ejecuta al cargar; falla ruidosamente)
# ---------------------------------------------------------------------------
ggm_smoke_test <- function(verbose = TRUE) {
  set.seed(1)
  p <- 8; n <- 20
  X <- matrix(rnorm(n * p), n, p)
  r <- ggm_current_estimator(X, nlambda = 20)
  stopifnot(!is.null(r), r$path$aligned,
            all(c("BIC","AIC","AICc") %in% names(r$criteria)),
            all(r$n_edges >= 0))

  # AICc no evaluable cuando p >= n
  set.seed(2)
  X2 <- matrix(rnorm(10 * 30), 10, 30)
  r2 <- ggm_current_estimator(X2, nlambda = 20)
  stopifnot(!is.null(r2), isFALSE(r2$aicc_evaluable),
            is.na(r2$criteria$AICc))

  # Determinismo
  r3a <- ggm_current_estimator(X, nlambda = 20)
  r3b <- ggm_current_estimator(X, nlambda = 20)
  stopifnot(identical(r3a$sets, r3b$sets))

  # Guarda no-PD: matriz indefinida debe devolver ggm_nonpd, NO colgar
  Si <- diag(5); Si[1, 1] <- -1
  g <- ggm_path(Si, 10, 5, nlambda = 5)
  stopifnot(inherits(g, "ggm_nonpd"))

  if (verbose) cat("[smoke] estimador OK: alineacion, AICc NA, determinismo, guarda no-PD\n")
  invisible(TRUE)
}
