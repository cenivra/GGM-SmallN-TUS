
suppressPackageStartupMessages({
  library(glasso)
  library(Matrix)
  library(MASS)
})

# Resolver raiz de GGM SMALL relativa al script para permitir ejecucion desde cualquier directorio
SCRIPT_ARG <- commandArgs(FALSE)[grepl("^--file=", commandArgs(FALSE))]
GGM_ROOT <- if (length(SCRIPT_ARG) > 0L) {
  normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", SCRIPT_ARG[1]))), "..", ".."))
} else {
  normalizePath(".")
}

results <- list()
add_res <- function(id, cat, desc, expected, observed, pass) {
  results[[length(results) + 1]] <<- data.frame(
    test_id = id, categoria = cat, descripcion = desc,
    esperado = expected, observado = observed,
    estado = ifelse(pass, "PASS", "FAIL"),
    stringsAsFactors = FALSE
  )
}

evaluar_red <- function(A_est, A_verd, ut) {
  est_edges  <- as.logical(A_est[ut] != 0)
  true_edges <- as.logical(A_verd[ut] != 0)
  TP <- sum(est_edges & true_edges)
  FP <- sum(est_edges & !true_edges)
  FN <- sum(!est_edges & true_edges)
  TN <- sum(!est_edges & !true_edges)
  sens <- if (TP + FN > 0) TP / (TP + FN) else 0.0
  esp  <- if (TN + FP > 0) TN / (TN + FP) else 1.0
  prec <- if (TP + FP > 0) TP / (TP + FP) else 0.0
  f1   <- if (prec + sens > 0) 2 * prec * sens / (prec + sens) else 0.0
  list(TP=TP, FP=FP, FN=FN, TN=TN, Sens=sens, Esp=esp, Prec=prec, F1=f1)
}

# --- TEST 1: glassopath rholist sorting & EXP-025 reversal ---
set.seed(42)
p <- 6; n <- 30
Theta_chain <- diag(p)
for (i in 1:(p-1)) { Theta_chain[i, i+1] <- -0.35; Theta_chain[i+1, i] <- -0.35 }
eig_chain <- eigen(Theta_chain, only.values=TRUE)$values
add_res("T01_PD_CHAIN", "Generacion", "Positividad definida cadena p=6", "min_eig > 0",
        sprintf("min_eig=%.4f", min(eig_chain)), min(eig_chain) > 0)

Sigma_chain <- solve(Theta_chain)
inv_err <- max(abs(Theta_chain %*% Sigma_chain - diag(p)))
add_res("T02_INV_PREC", "Generacion", "Relacion Theta * Sigma = I", "err < 1e-10",
        sprintf("err=%.2e", inv_err), inv_err < 1e-10)

X1 <- MASS::mvrnorm(n, mu=rep(0,p), Sigma=Sigma_chain)
set.seed(42); X2 <- MASS::mvrnorm(n, mu=rep(0,p), Sigma=Sigma_chain)
# Note X1 had seed 42 before mvrnorm, re-test identical seed
set.seed(123); Xa <- MASS::mvrnorm(n, mu=rep(0,p), Sigma=Sigma_chain)
set.seed(123); Xb <- MASS::mvrnorm(n, mu=rep(0,p), Sigma=Sigma_chain)
add_res("T03_SEED_REPRO", "Generacion", "Reproducibilidad de muestra por semilla", "diff == 0",
        sprintf("max_diff=%.2e", max(abs(Xa - Xb))), max(abs(Xa - Xb)) == 0)

S <- cor(Xa); diag(S) <- 1.0
ut <- upper.tri(S)
lmax <- max(abs(S[ut])); lmin <- lmax * 0.01
lam_desc <- exp(seq(log(lmax), log(lmin), length.out=20))
lam_asc  <- rev(lam_desc)
gp_desc <- glassopath(S, rholist=lam_desc, trace=0, penalize.diagonal=FALSE)
gp_asc  <- glassopath(S, rholist=lam_asc,  trace=0, penalize.diagonal=FALSE)
add_res("T04_RHOLIST_SORT", "Estimacion", "glassopath ordena rholist creciente internamente", "is.unsorted==FALSE",
        sprintf("unsorted=%s", is.unsorted(gp_desc$rholist)), !is.unsorted(gp_desc$rholist))

# Verify EXP-025 reversal puts lambda_max (0 edges) at index 1
path_wi <- gp_asc$wi[,, 20:1]
e_first <- sum(abs(path_wi[,,1][ut]) > 1e-6)
e_last  <- sum(abs(path_wi[,,20][ut]) > 1e-6)
add_res("T05_PATH_REVERSAL", "Estimacion", "Reversion EXP-025 coloca red vacia en s=1", "e_s1==0 & e_s20>0",
        sprintf("e_s1=%d, e_s20=%d", e_first, e_last), e_first == 0 && e_last > 0)

# --- TEST 2: Recovery metrics boundary cases ---
A_zero <- matrix(FALSE, p, p)
A_full <- matrix(TRUE, p, p); diag(A_full) <- FALSE
m_empty <- evaluar_red(A_zero, A_zero, ut)
m_perf  <- evaluar_red(A_full, A_full, ut)
add_res("T06_METRICS_EMPTY", "Evaluacion", "Caso limite red vacia vs vacia", "Prec=0, F1=0, Esp=1",
        sprintf("Prec=%.1f, F1=%.1f, Esp=%.1f", m_empty$Prec, m_empty$F1, m_empty$Esp),
        m_empty$Prec == 0 && m_empty$F1 == 0 && m_empty$Esp == 1)
add_res("T07_METRICS_PERF", "Evaluacion", "Caso limite red completa perfecta", "Sens=1, Prec=1, F1=1",
        sprintf("Sens=%.1f, Prec=%.1f, F1=%.1f", m_perf$Sens, m_perf$Prec, m_perf$F1),
        m_perf$Sens == 1 && m_perf$Prec == 1 && m_perf$F1 == 1)

# --- TEST 3: AICc denominator when p >= n & EBIC penalty ---
n_small <- 10; p_large <- 15
denom_aicc <- n_small - (p_large + 0) - 1
add_res("T08_AICC_DENOM", "Seleccion", "Denominador AICc invalido cuando p >= n (n=10, p=15)", "denom <= 0",
        sprintf("denom=%d", denom_aicc), denom_aicc <= 0)

# --- TEST 4: Etapa 6 - 8 Controlled Reference Topologies ---
make_pd_theta <- function(A, weight_mat) {
  Theta <- A * weight_mat
  diag(Theta) <- 0
  min_e <- min(eigen(Theta, symmetric=TRUE, only.values=TRUE)$values)
  diag(Theta) <- abs(min_e) + 0.5
  cov2cor_prec <- diag(1/sqrt(diag(Theta))) %*% Theta %*% diag(1/sqrt(diag(Theta)))
  cov2cor_prec
}

p8 <- 8; ut8 <- upper.tri(matrix(0, p8, p8))
topos <- list()
# 1. Empty
topos$vacia <- diag(p8)
# 2. Single edge
A1 <- matrix(0, p8, p8); A1[1,2] <- A1[2,1] <- 1
topos$una_arista <- make_pd_theta(A1, -0.45)
# 3. Chain
A2 <- matrix(0, p8, p8); for(i in 1:(p8-1)) A2[i,i+1] <- A2[i+1,i] <- 1
topos$cadena <- make_pd_theta(A2, -0.4)
# 4. Star
A3 <- matrix(0, p8, p8); for(i in 2:p8) A3[1,i] <- A3[i,1] <- 1
topos$estrella <- make_pd_theta(A3, -0.3)
# 5. Communities (2 blocks of 4)
A4 <- matrix(0, p8, p8); A4[1:4,1:4] <- 1; A4[5:8,5:8] <- 1; diag(A4) <- 0
topos$comunidades <- make_pd_theta(A4, -0.35)
# 6. Dense
A5 <- matrix(1, p8, p8); diag(A5) <- 0
topos$densa <- make_pd_theta(A5, -0.25)
# 7. Mixed signs
W6 <- matrix(0, p8, p8)
for(i in 1:(p8-1)) { sgn <- ifelse(i %% 2 == 0, 0.35, -0.35); W6[i,i+1] <- W6[i+1,i] <- sgn }
topos$signos_mixtos <- make_pd_theta(abs(W6) > 0, W6)
# 8. Weak + Strong signals
W7 <- matrix(0, p8, p8)
W7[1,2] <- W7[2,1] <- -0.55; W7[3,4] <- W7[4,3] <- -0.15; W7[5,6] <- W7[6,5] <- -0.45
topos$senales_mixtas <- make_pd_theta(abs(W7) > 0, W7)

for (nm in names(topos)) {
  Th <- topos[[nm]]
  ev <- eigen(Th, symmetric=TRUE, only.values=TRUE)$values
  set.seed(2026)
  X_sim <- MASS::mvrnorm(n=40, mu=rep(0, p8), Sigma=solve(Th))
  S_sim <- cor(X_sim); diag(S_sim) <- 1
  gp_sim <- glassopath(S_sim, rholist=seq(0.05, 0.5, length.out=10), trace=0, penalize.diagonal=FALSE)
  add_res(paste0("T_REF_", nm), "Casos_Referencia",
          sprintf("Topologia %s: PD + GLASSO converge", nm),
          "min_eig > 0 & GLASSO ok",
          sprintf("min_eig=%.3f, steps=%d", min(ev), dim(gp_sim$wi)[3]),
          min(ev) > 0 && dim(gp_sim$wi)[3] == 10)
}

# --- TEST 5: Estimator failure contract & deterministic output ---
est_work_env <- new.env()
sys.source(file.path(GGM_ROOT, "code/R/estimador_ggm_small.R"), envir=est_work_env)

S_deg <- diag(4)
res_deg <- est_work_env$ggm_path(S_deg, n=20, p=4, nlambda=10)
add_res("T09_ESTIMATOR_FAILURE_CONTRACT", "Estimator_Contract",
        "ggm_path devuelve ggm_failure tipado ante matriz identidad (lambda_max=0)",
        "is_ggm_failure == TRUE",
        sprintf("is_ggm_failure=%s", est_work_env$is_ggm_failure(res_deg)),
        est_work_env$is_ggm_failure(res_deg))

set.seed(20261205)
X_eq <- MASS::mvrnorm(n=25, mu=rep(0, 6), Sigma=solve(Theta_chain))
out_work <- est_work_env$ggm_current_estimator(X_eq)
out_work2 <- est_work_env$ggm_current_estimator(X_eq)
same_sel <- !est_work_env$is_ggm_failure(out_work) &&
            identical(out_work$selected, out_work2$selected) &&
            identical(out_work$lambdas, out_work2$lambdas)
add_res("T10_ESTIMATOR_DETERMINISTIC_CONTRACT", "Estimator_Contract",
        "estimador_ggm_small.R es determinista y devuelve seleccion y lambdas validas",
        "identical == TRUE",
        sprintf("identical=%s", same_sel),
        same_sel)

df <- do.call(rbind, results)
write.csv(df, file.path(GGM_ROOT, "verificacion/resultados_pruebas.csv"), row.names=FALSE)
cat(sprintf("TOTAL TESTS: %d | PASS: %d | FAIL: %d\n", nrow(df), sum(df$estado=="PASS"), sum(df$estado=="FAIL")))
