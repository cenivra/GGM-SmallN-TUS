# =============================================================================
# EXP-026 (UHD-001) — Consenso estructural e incertidumbre por arista
#                   en el régimen ultra-small-n / high-dimensional
# Iteración: ITER_2026-11-26_01
# Protocolo: 01_protocolo_EXP026_UHD001.md
#
# EJECUCIÓN POR BLOQUES.  Uso:
#   Rscript 02_script_EXP026_UHD001.R --stage=1
#   Rscript 02_script_EXP026_UHD001.R --stage=2
#   Rscript 02_script_EXP026_UHD001.R --stage=emp
#
# ADVERTENCIAS METODOLÓGICAS APLICADAS EN ESTE CÓDIGO
#  * glassopath ordena rholist ASCENDENTE internamente. Aquí el camino se
#    REORDENA explícitamente por lambda decreciente (disperso -> denso) y se
#    verifica que el número de aristas sea monótono. Esto evita el error de
#    correspondencia rholist<->matrices detectado en EXP-020.
#  * El Oráculo se etiqueta [ORACLE-RETROSPECTIVO] y nunca se usa como
#    desempeño desplegable.
#  * StARS se ejecuta con b = floor(n/2), que NO es el procedimiento original
#    de Liu et al. (2010). Se registra como "StARS-adaptado".
#  * qgraph::EBICglasso con threshold=TRUE poda sobre la matriz de PRECISIÓN.
#  * La diagonal de Theta es dominante por construcción: NO se usa nearPD.
# =============================================================================

suppressMessages({
  library(glasso)
  library(Matrix)
  library(MASS)
})

`%||%` <- function(a, b) if (is.null(a)) b else a

# ---------------------------------------------------------------- CLI --------
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(key, default) {
  hit <- grep(paste0("^--", key, "="), args, value = TRUE)
  if (!length(hit)) return(default)
  sub(paste0("^--", key, "="), "", hit[1])
}
STAGE     <- get_arg("stage", "1")
N_CORES   <- as.integer(get_arg("cores", max(1L, parallel::detectCores() - 1L)))
LAMBDA_L  <- as.integer(get_arg("L", "50"))
SEED_BASE <- as.integer(get_arg("seed", "20261126"))
# BOOT: numero de submuestras bootstrap por replica. BOOT=0 desactiva las
# propuestas basadas en remuestreo (StARS, Stability Selection, ESP), que
# dominan el coste. Se controla por variable de entorno para que `source()`
# no la reinicialice (comprobado 2026-11-26: source() reseteaba un BOOT_B
# definido antes, y el coste se multiplicaba por 4 sin avisar).
BOOT_B <- as.integer(Sys.getenv("EXP026_BOOT", get_arg("boot", "50")))

# El directorio de salida se resuelve con cuidado: sys.frame(1)$ofile es NULL
# bajo `source()`, y en ese caso se usa el directorio de trabajo. NO se define
# ninguna variable llamada ROOT/OUT que pueda colisionar con el driver; se usan
# nombres con prefijo EXP026_.
.exp026_script_dir <- tryCatch({
  of <- sys.frame(1)$ofile
  if (!is.null(of)) dirname(normalizePath(of)) else getwd()
}, error = function(e) getwd())
if (!dir.exists(.exp026_script_dir)) .exp026_script_dir <- getwd()
EXP026_DIR <- .exp026_script_dir

log_msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

# ============================================================ GENERACIÓN =====
# Theta con diagonal estrictamente dominante -> definida positiva garantizada
# (Gershgorin): theta_ii = sum_j |theta_ij| + delta.  No requiere nearPD.
make_graph <- function(p, dens, rho, topo, signs_mixed = TRUE) {
  A <- matrix(0, p, p)
  m <- max(1L, round(dens * p * (p - 1) / 2))
  m <- min(m, p * (p - 1) / 2)

  if (topo == "er") {
    idx <- sample(which(upper.tri(A)), m)
  } else if (topo == "hub") {
    k_hub <- max(2L, round(sqrt(p)))
    hubs  <- sample.int(p, k_hub)
    cand  <- which(upper.tri(A), arr.ind = TRUE)
    w_hub <- (cand[, 1] %in% hubs) | (cand[, 2] %in% hubs)
    pool  <- which(w_hub)
    take  <- min(m, length(pool))
    idx   <- if (take > 0) sample(pool, take) else integer(0)
    if (length(idx) < m) {
      rest <- setdiff(which(upper.tri(A)), idx)
      idx  <- c(idx, sample(rest, min(m - length(idx), length(rest))))
    }
  } else { # comunidad: bloques de tamano ~sqrt(p)
    cand <- which(upper.tri(A), arr.ind = TRUE)
    g    <- ceiling(sqrt(p))
    blk  <- ((cand[, 1] - 1) %/% g == (cand[, 2] - 1) %/% g)
    pool <- which(blk)
    take <- min(m, length(pool))
    idx  <- if (take > 0) sample(pool, take) else integer(0)
    if (length(idx) < m) {
      rest <- setdiff(which(upper.tri(A)), idx)
      idx  <- c(idx, sample(rest, min(m - length(idx), length(rest))))
    }
  }

  if (!length(idx)) {
    A[1, 2] <- A[2, 1] <- rho
  } else {
    sgn <- if (signs_mixed) sample(c(-1, 1), length(idx), TRUE) else rep(1, length(idx))
    A[idx] <- sgn * rho
  }
  A <- A + t(A)

  # --- IMPORTANTE: la diagonal se fija a 1, NO a la suma de |fuera de diagonal|.
  # Con diagonal dominante, la correlacion parcial resultante seria
  # -theta_ij / sqrt(theta_ii theta_jj), muy inferior al valor nominal `rho`
  # (p. ej. 0.55 -> 0.34). Eso debilitaba la senal sin avisar.
  # Con theta_ii = 1, la correlacion parcial es exactamente -theta_ij, de modo
  # que `rho` significa lo que declara. La definida positividad se fuerza con
  # el minimo desplazamiento de la diagonal, que se REGISTRA (no se oculta).
  diag(A) <- 1
  ev <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
  shift <- 0
  if (min(ev) <= 0.01) {
    shift <- 0.01 - min(ev)
    diag(A) <- diag(A) + shift
  }
  attr(A, "diag_shift") <- shift
  A
}

# ========================================================== CAMINO GLASSO ====
# Devuelve matrices de precisión ORDENADAS POR lambda DECRECIENTE (disperso->denso).
glasso_path <- function(S, n, L = LAMBDA_L) {
  offmax <- max(abs(S[upper.tri(S)]))
  lam <- exp(seq(log(offmax * 1.15), log(offmax * 0.01), length.out = L))
  gp <- glassopath(S, rholist = lam, penalize.diagonal = FALSE, trace = 0)
  # --- reordenar por gp$rholist ASCENDENTE, y luego invertir para dejar
  #     lambda decreciente (indice 1 = mas disperso). Verificación explícita.
  ord <- order(gp$rholist)                       # ascendente por lambda
  lam_sorted <- gp$rholist[ord]
  wi <- lapply(ord, function(k) gp$wi[, , k])
  # invertir -> lambda decreciente
  lam_dec <- rev(lam_sorted); wi <- rev(wi)
  nedge <- vapply(wi, function(W) sum(W[upper.tri(W)] != 0), numeric(1))
  # lam decreciente => nedge debe ser NO DECRECIENTE a lo largo del indice.
  # El descenso por coordenadas produce violaciones de +/-1 arista por ruido
  # numerico; NO es un error de alineacion. Se cuantifica, no se aborta.
  d <- diff(nedge)
  viol <- sum(d < 0); worst <- if (viol) min(d) else 0L
  if (worst < -1L) warning("violacion de monotonia > 1 arista: revisar alineacion")
  list(lam = lam_dec, wi = wi, nedge = nedge,
       monotone = as.integer(viol == 0), mono_viol = viol, mono_worst = as.integer(worst))
}

# log-verosimilitud gaussiana (constantes irrelevantes para comparación)
gauss_loglik <- function(W, S, n) {
  d <- determinant(W, logarithm = TRUE)
  if (d$sign <= 0) return(-Inf)
  as.numeric(0.5 * n * (d$modulus - sum(S * W)))
}

# ============================================================== CRITERIOS ====
criteria_sel <- function(path, S, n, p) {
  L <- length(path$wi)
  ll <- vapply(path$wi, gauss_loglik, numeric(1), S = S, n = n)
  e  <- path$nedge
  k  <- p + e
  out <- list()

  sel <- function(crit) {
    ok <- is.finite(crit)
    if (!any(ok)) return(NA_integer_)
    which(ok)[which.min(crit[ok])]
  }
  bic  <- -2 * ll + k * log(n)
  aic  <- -2 * ll + 2 * k
  aicc <- ifelse(n - k - 1 > 0, aic + 2 * k * (k + 1) / (n - k - 1), Inf)
  out$BIC  <- sel(bic)
  out$AIC  <- sel(aic)
  out$AICc <- sel(aicc)
  for (g in c(0.10, 0.25, 0.50)) {
    ebic <- -2 * ll + k * log(n) + 4 * g * e * log(p)
    out[[paste0("EBIC_g", sprintf("%03d", round(g * 100)))]] <- sel(ebic)
  }
  attr(out, "loglik") <- ll
  out
}


# ================================================================ MÉTRICAS ===
edge_metrics <- function(sel, true, p) {
  ut <- upper.tri(matrix(0, p, p))
  a <- as.numeric(sel[ut]); b <- as.numeric(true[ut])
  TP <- sum(a == 1 & b == 1); FP <- sum(a == 1 & b == 0)
  FN <- sum(a == 0 & b == 1); TN <- sum(a == 0 & b == 0)
  sens <- if (TP + FN > 0) TP / (TP + FN) else NA_real_
  spec <- if (TN + FP > 0) TN / (TN + FP) else NA_real_
  prec <- if (TP + FP > 0) TP / (TP + FP) else 0
  f1   <- if (!is.na(prec) && !is.na(sens) && (prec + sens) > 0)
            2 * prec * sens / (prec + sens) else 0
  # MCC: los cuatro conteos se convierten a double ANTES de multiplicar.
  # Con p=100 (4950 aristas) el producto de cuatro enteros desborda el rango
  # de integer y produce NA (detectado en la prueba del 2026-11-26).
  TP <- as.numeric(TP); FP <- as.numeric(FP); FN <- as.numeric(FN); TN <- as.numeric(TN)
  denom <- sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
  mcc <- if (is.finite(denom) && denom > 0) (TP * TN - FP * FN) / denom else 0
  c(sens = sens, spec = spec, prec = prec, f1 = f1, mcc = mcc,
    n_sel = sum(a), empty = as.numeric(sum(a) == 0))
}

# Errores de signo y magnitud CONDICIONALES a que la arista exista realmente.
# Una arista falsa positiva NO es un "error de signo": su signo no está definido
# porque la arista no existe en la verdad. Mezclarlos confundiría precisión con
# signo, que es exactamente lo que la propuesta separa.
sign_mag_error <- function(What, Theta, p) {
  ut <- upper.tri(Theta)
  w <- as.numeric(What[ut]); t <- as.numeric(Theta[ut])
  true_on <- t != 0
  kept    <- w != 0
  both    <- true_on & kept
  if (!any(both)) return(c(sign_err = NA_real_, mag_err = NA_real_,
                           n_on = sum(kept), n_true_kept = 0L))
  c(sign_err = mean(sign(w[both]) != sign(t[both])),
    mag_err  = mean(abs(w[both] - t[both])),
    n_on     = sum(kept),
    n_true_kept = sum(both))
}

# ============================================================ BOOTSTRAP COMÚN =
# Un ÚNICO conjunto de B submuestras se usa para StARS, Stability Selection y
# ESP. Motivos: (a) eficiencia computacional (~4x menos caminos por réplica);
# (b) coherencia metodológica: los tres procedimientos se comparan sobre el
# MISMO mecanismo de remuestreo, de modo que sus diferencias no se confunden con
# diferencias de realización bootstrap (el mismo principio de "cero varianza
# Monte Carlo cruzada" ya usado en EXP-018). Las submuestras se sortean una vez.
#
# PROPUESTA A — Perfil de estabilidad por arista (ESP)
#   pi      = frecuencia de INCLUSION bajo submuestreo (persistencia)
#   kappa_c = consistencia de SIGNO *condicional a inclusion*
#             = max(n+, n-) / (n+ + n-)      (en [0,1], solo si hubo inclusion)
#   mu      = mediana de la magnitud condicional a inclusion
#
# Corrección respecto a la primera versión (prueba de humo 2026-11-26): antes
# kappa = max(n+,n-)/B, que es SIEMPRE <= pi porque max(a,b) <= a+b; la
# hipótesis H4 era entonces irrealizable por construcción. Condicionar a la
# inclusión hace las dos componentes comparables.
#
# Anclaje: el perfil se evalúa en el lambda que retiene una densidad de
# referencia REF_DENS. Es una elección OPERATIVA fija (no oracle, no depende de
# la verdad) e idéntica para todas las condiciones. Se registra el lambda usado.
REF_DENS <- 0.05

boot_ensemble <- function(X, n, p, B = 50, L = LAMBDA_L) {
  b <- max(3L, floor(n / 2))        # adaptación declarada; NO es 10*sqrt(n)
  ut <- upper.tri(matrix(0, p, p))
  Sfull <- cov(X)
  lam <- {
    om <- max(abs(Sfull[upper.tri(Sfull)]))
    exp(seq(log(om * 1.15), log(om * 0.01), length.out = L))
  }
  edges <- vector("list", B)
  lam_sorted <- NULL
  for (r in seq_len(B)) {
    ii <- sample.int(n, b, replace = FALSE)
    S  <- cov(X[ii, , drop = FALSE])
    gp <- glassopath(S, rholist = lam, penalize.diagonal = FALSE, trace = 0)
    # gp$rholist es ASCENDENTE: se conserva ese orden (lambda crece => disperso)
    if (is.null(lam_sorted)) lam_sorted <- sort(gp$rholist)
    edges[[r]] <- vapply(seq_along(gp$rholist),
                         function(k) gp$wi[, , k][ut], numeric(sum(ut)))
  }
  list(lam = lam_sorted, edges = edges, b = b, B = B)
}

# StARS adaptado a partir del ensamble (beta sobre inestabilidad total)
stars_from_ens <- function(ens, p, beta = 0.05) {
  B <- length(ens$edges); M <- p * (p - 1) / 2
  theta <- Reduce(`+`, lapply(ens$edges, function(W) (W != 0) * 1)) / B
  xi <- 2 * theta * (1 - theta)
  D  <- colMeans(xi)                # lambda ASCENDENTE
  Dstar <- cummax(D)
  hit <- which(Dstar <= beta)
  if (!length(hit)) return(ens$lam[1])   # lambda mínimo
  ens$lam[max(hit)]
}

# Stability Selection a partir del ensamble: frecuencia máxima sobre lambda
stab_from_ens <- function(ens, pi_thr) {
  B <- length(ens$edges)
  theta <- Reduce(`+`, lapply(ens$edges, function(W) (W != 0) * 1)) / B
  as.numeric(apply(theta, 1, max) >= pi_thr)
}

# Perfil ESP a partir del ensamble, anclado en un lambda de densidad de referencia
esp_from_ens <- function(ens, p, ref_dens = REF_DENS) {
  B <- length(ens$edges); L <- length(ens$lam)
  nE <- p * (p - 1) / 2
  target <- max(1L, round(ref_dens * nE))
  # nº de aristas retenidas por lambda, promediado sobre las B submuestras
  nedge_l <- numeric(L)
  for (k in seq_len(L)) {
    nedge_l[k] <- mean(vapply(ens$edges, function(W) sum(W[, k] != 0), numeric(1)))
  }
  k_ref <- which.min(abs(nedge_l - target))
  Wk <- vapply(seq_len(B), function(r) ens$edges[[r]][, k_ref], numeric(nE))
  if (is.null(dim(Wk))) Wk <- matrix(Wk, ncol = 1)
  pos <- rowSums(Wk > 0); neg <- rowSums(Wk < 0)
  n_incl <- pos + neg
  data.frame(
    pi      = n_incl / B,
    kappa_c = ifelse(n_incl > 0, pmax(pos, neg) / n_incl, NA_real_),
    mu      = apply(Wk, 1, function(v) { v <- v[v != 0]; if (!length(v)) 0 else median(v) }),
    n_incl  = n_incl,
    lam_ref = ens$lam[k_ref])
}
mean_jaccard <- function(list_of_sets) {
  m <- length(list_of_sets)
  if (m < 2) return(NA_real_)
  js <- c()
  for (i in 1:(m - 1)) for (j in (i + 1):m) {
    a <- list_of_sets[[i]]; b <- list_of_sets[[j]]
    u <- sum(a | b)
    js <- c(js, if (u == 0) 1 else sum(a & b) / u)
  }
  mean(js)
}

# Núcleo e incertidumbre del consenso a partir de una matriz de frecuencias
# criterios x aristas.
consensus_sets <- function(freq_mat, tau = 0.75, q = 3) {
  pass <- rowSums(freq_mat >= tau)     # nº de criterios que superan tau, por arista
  list(core = which(pass >= q), unc = which(pass > 0 & pass < q))
}


run_rep <- function(cond, rep_id) {
  set.seed(SEED_BASE + cond$cond_id * 100000L + rep_id)
  p <- cond$p; n <- cond$n
  Theta <- make_graph(p, cond$dens, cond$rho, cond$topo)
  diag_shift <- attr(Theta, "diag_shift")
  Sigma <- tryCatch(solve(Theta), error = function(e) NULL)
  if (is.null(Sigma)) return(NULL)
  evS <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
  if (min(evS) <= 0) return(NULL)
  cond_num <- max(evS) / min(evS)
  X <- MASS::mvrnorm(n, rep(0, p), Sigma)
  S <- cov(X)

  t0 <- Sys.time()
  path <- glasso_path(S, n)
  crit <- criteria_sel(path, S, n, p)
  true <- (Theta[upper.tri(Theta)] != 0)

  rows <- list()
  add <- function(method, selidx, extra = NULL) {
    if (is.null(extra)) {
      # deltas contra la verdad
      selA <- matrix(0, p, p)
      if (!is.na(selidx)) selA[upper.tri(selA)] <- path$wi[[selidx]][upper.tri(selA)] != 0
      selA <- selA + t(selA)
      m <- edge_metrics(selA != 0, Theta != 0, p)
      sm <- if (!is.na(selidx)) sign_mag_error(path$wi[[selidx]], Theta, p)
            else c(sign_err = NA_real_, mag_err = NA_real_,
                   n_on = 0L, n_true_kept = 0L)
      data.frame(cond_id = cond$cond_id, rep = rep_id, n = n, p = p,
                 dens = cond$dens, rho = cond$rho, topo = cond$topo,
                 method = method, n_edges_sel = m[["n_sel"]],
                 sens = m[["sens"]], spec = m[["spec"]], prec = m[["prec"]],
                 f1 = m[["f1"]], mcc = m[["mcc"]], empty = m[["empty"]],
                 sign_err = sm[["sign_err"]], mag_err = sm[["mag_err"]],
                 oracle = as.integer(grepl("Oraculo", method)),
                 stringsAsFactors = FALSE)
    } else {
      ua <- upper.tri(matrix(0, p, p))
      selA <- matrix(0, p, p); selA[ua] <- extra; selA <- selA + t(selA)
      m <- edge_metrics(selA != 0, Theta != 0, p)
      data.frame(cond_id = cond$cond_id, rep = rep_id, n = n, p = p,
                 dens = cond$dens, rho = cond$rho, topo = cond$topo,
                 method = method, n_edges_sel = m[["n_sel"]],
                 sens = m[["sens"]], spec = m[["spec"]], prec = m[["prec"]],
                 f1 = m[["f1"]], mcc = m[["mcc"]], empty = m[["empty"]],
                 sign_err = NA_real_, mag_err = NA_real_,
                 oracle = if (grepl("Oraculo", method)) 1 else 0,
                 stringsAsFactors = FALSE)
    }
  }

  for (nm in names(crit)) rows[[length(rows) + 1]] <- add(nm, crit[[nm]])

  # ---------------- ORACLE-RETROSPECTIVO (cota superior, NO desplegable) ----
  f1p <- vapply(seq_along(path$wi), function(k) {
    W <- path$wi[[k]]
    edge_metrics((W != 0), Theta != 0, p)[["f1"]]
  }, numeric(1))
  rows[[length(rows) + 1]] <- add("Oraculo_F1max", which.max(f1p))

  # ---------------- Ensamble bootstrap ÚNICO (StARS, Stability, ESP) -------
  # BOOT_B = 0 => solo criterios de información (grid completo, coste bajo).
  # BOOT_B > 0 => añade los métodos de remuestreo (fase focal, coste alto).
  ens <- if (BOOT_B > 0) tryCatch(boot_ensemble(X, n, p, B = BOOT_B),
                                  error = function(e) NULL) else NULL

  if (!is.null(ens)) {
    lam_stars <- tryCatch(stars_from_ens(ens, p), error = function(e) NA_real_)
    if (is.finite(lam_stars)) {
      k <- which.min(abs(path$lam - lam_stars))
      rows[[length(rows) + 1]] <- add("StARS_adapt", k)
    }
    for (pi in c(0.60, 0.75, 0.90)) {
      v <- tryCatch(stab_from_ens(ens, pi), error = function(e) NULL)
      if (!is.null(v))
        rows[[length(rows) + 1]] <- add(paste0("Stab_pi", sprintf("%02d", round(pi * 100))),
                                        NA, extra = v)
    }
  }

  # ---------------- Propuesta A: perfil de estabilidad por arista (ESP) -----
  # Se evalua el nucleo ESP (pi>=.75 y kappa_c>=.75) como selector operativo,
  # y se registran las componentes para H4 (signo mas estable que inclusion).
  esp <- if (!is.null(ens)) tryCatch(esp_from_ens(ens, p), error = function(e) NULL) else NULL
  if (!is.null(esp)) {
    # nucleo ESP: inclusion persistente Y signo consistente condicional
    core_esp <- as.numeric(esp$pi >= 0.75 & !is.na(esp$kappa_c) & esp$kappa_c >= 0.75)
    rows[[length(rows) + 1]] <- add("ESP_core", NA, extra = core_esp)
    # H4: comparar inclusion (pi) con consistencia de signo CONDICIONAL (kappa_c)
    # sobre las aristas que alguna vez fueron incluidas.
    any_e <- esp$n_incl > 0
    kc <- esp$kappa_c[any_e]
    diss <- data.frame(
      esp_pi_mean      = if (any(any_e)) mean(esp$pi[any_e]) else NA_real_,
      esp_kappa_c_mean = if (any(!is.na(kc))) mean(kc, na.rm = TRUE) else NA_real_,
      esp_pi_kappa_gap = if (any(!is.na(kc))) mean(esp$pi[any_e], na.rm = TRUE) - mean(kc, na.rm = TRUE) else NA_real_,
      esp_n_any        = sum(any_e),
      esp_lam_ref      = esp$lam_ref[1])
  } else {
    diss <- data.frame(esp_pi_mean = NA_real_, esp_kappa_c_mean = NA_real_,
                       esp_pi_kappa_gap = NA_real_, esp_n_any = 0L,
                       esp_lam_ref = NA_real_)
  }

  # ---------------- Propuesta B: CIC sobre los criterios de informacion -----
  # Frecuencias por criterio: se aproximan por la seleccion determinista del
  # criterio en la replica (1/0 por arista). La frecuencia bootstrap real por
  # criterio requeriria B ajustes por criterio; aqui se usa la interseccion
  # directa entre los 6 criterios de informacion como caso base declarado.
  crit_names <- grep("^(BIC|AIC|AICc|EBIC_)", names(crit), value = TRUE)
  ut <- upper.tri(matrix(0, p, p))
  sets <- lapply(crit_names, function(nm) {
    k <- crit[[nm]]
    if (is.na(k)) rep(FALSE, sum(ut)) else path$wi[[k]][ut] != 0
  })
  names(sets) <- crit_names
  mj <- mean_jaccard(sets)
  freq_mat <- do.call(rbind, sets) * 1
  # q=3 de 6 criterios, tau=1 (seleccion determinista)
  cs <- consensus_sets(freq_mat, tau = 1, q = 3)
  cic_core <- numeric(sum(ut)); if (length(cs$core)) cic_core[cs$core] <- 1
  rows[[length(rows) + 1]] <- add("CIC_core_q3", NA, extra = cic_core)
  cic_unc <- rep(0, sum(ut)); cic_unc[cs$unc] <- 1
  rows[[length(rows) + 1]] <- add("CIC_uncertain_q3", NA, extra = cic_unc)
  cons <- data.frame(mean_jaccard = mj, n_core_q3 = length(cs$core),
                     n_unc_q3 = length(cs$unc),
                     n_any_criterion = sum(rowSums(freq_mat) > 0))

  el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  df <- do.call(rbind, rows)
  df$time_s <- el
  df$monotone <- path$monotone
  df$mono_viol <- path$mono_viol
  df$df_ident <- n - p - 1
  df$diag_shift <- diag_shift
  df$cond_num <- cond_num
  df <- cbind(df, cons[rep(1, nrow(df)), ], diss[rep(1, nrow(df)), ])
  df
}

# ================================================================ GRID =======
build_grid <- function(stage) {
  ns <- c(10L, 15L, 30L)
  ps <- switch(stage,
    "1"   = c(20L, 30L),
    "2"   = c(50L, 100L),
    "all" = c(20L, 30L, 50L, 100L),
    c(20L))
  dens <- c(0.02, 0.05, 0.10)
  rho  <- c(0.25, 0.40, 0.55)
  topo <- c("er", "hub", "com")
  g <- expand.grid(n = ns, p = ps, dens = dens, rho = rho, topo = topo,
                   stringsAsFactors = FALSE)
  g <- g[order(g$n, g$p, g$dens, g$rho, g$topo), ]
  g$cond_id <- seq_len(nrow(g))
  g
}

reps_for <- function(cond, stage) {
  # R=100 global; el subconjunto focal usa 200
  if (stage == "focal") return(200L)
  if (cond$n %in% c(10, 15) && cond$p %in% c(20, 50) &&
      abs(cond$dens - 0.05) < 1e-9 && cond$rho %in% c(0.25, 0.40) &&
      cond$topo %in% c("er", "hub")) return(200L)
  100L
}

# ================================================================ MAIN =======
main <- function() {
  if (STAGE == "emp") return(run_empirical())

  grid <- build_grid(STAGE)
  log_msg("STAGE ", STAGE, " | condiciones: ", nrow(grid),
          " | cores: ", N_CORES, " | L=", LAMBDA_L)

  all_rows <- list()
  t_start <- Sys.time()
  for (i in seq_len(nrow(grid))) {
    cond <- grid[i, ]
    R <- reps_for(cond, STAGE)
    res <- parallel::mclapply(seq_len(R), function(r) {
      tryCatch(run_rep(cond, r), error = function(e) NULL)
    }, mc.cores = N_CORES, mc.preschedule = FALSE)
    res <- Filter(Negate(is.null), res)
    if (length(res)) {
      df <- do.call(rbind, res)
      all_rows[[length(all_rows) + 1]] <- df
    }
    if (i %% 5 == 0 || i == nrow(grid)) {
      el <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))
      log_msg(sprintf("cond %d/%d  (n=%d p=%d dens=%.2f rho=%.2f %s)  R=%d  ok=%d  %.1f min",
                      i, nrow(grid), cond$n, cond$p, cond$dens, cond$rho,
                      cond$topo, R, length(res), el))
    }
  }
  out <- do.call(rbind, all_rows)
  f <- file.path(EXP026_DIR, paste0("02_resultados_EXP026_stage", STAGE, ".csv"))
  data.table::fwrite(out, f)
  log_msg("escrito: ", f, "  filas: ", nrow(out))
  invisible(out)
}

run_empirical <- function() {
  log_msg("Fase empírica: psych::bfi")
  data(bfi, package = "psych")
  items <- bfi[, 1:25]
  items <- items[complete.cases(items), ]
  log_msg("bfi completo: ", nrow(items), " x ", ncol(items))
  # referencia empírica con muestra completa (NO es "verdad")
  items <- as.data.frame(scale(items))
  Sfull <- cov(items)
  p <- ncol(items); p
  out <- list()
  for (nn in c(10L, 15L)) {
    R <- 100L
    rr <- parallel::mclapply(seq_len(R), function(r) {
      set.seed(SEED_BASE + 900000L + r)
      ii <- sample.int(nrow(items), nn)
      X <- as.matrix(items[ii, ])
      S <- cov(X)
      path <- glasso_path(S, nn)
      cr <- criteria_sel(path, S, nn, p)
      data.frame(rep = r, n = nn, mod = names(cr),
                 n_edges = vapply(cr, function(k)
                   if (is.na(k)) 0 else path$nedge[k], numeric(1)),
                 stringsAsFactors = FALSE)
    }, mc.cores = N_CORES)
    out[[length(out) + 1]] <- do.call(rbind, Filter(Negate(is.null), rr))
  }
  res <- do.call(rbind, out)
  f <- file.path(EXP026_DIR, "05_empirico_EXP026.csv")
  data.table::fwrite(res, f)
  log_msg("escrito: ", f, " filas: ", nrow(res))
  invisible(res)
}

if (sys.nframe() == 0L) main()


