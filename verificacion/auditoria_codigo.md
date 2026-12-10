# Auditoría de Código Existente — GGM Small-N TUS

## 1. Arquitectura reconstruida
- **Núcleo histórico (`src/`):** `GGM_SMALL_n_PSICOMETRICO.R` (9,954 líneas, 85 funciones), `GGM_SMALL_n_PSICOMETRICO_V_Aprendizaje_automatico.R` (7,927 líneas, 67 funciones), `GGM_SMALL_n_PSICOMETRICO_V3_1_LINAJE_RECUPERADO_v1.R` (2,219 líneas), `GGM_SMALL_n_IA_extensiones_v1.R` (541 líneas) y scripts de diagnóstico EBIC (`diagnostico_EBIC_NaN_v1.R`, etc.).
- **Iteraciones auditadas (`EXP-018` a `EXP-025`):**
  - `EXP-020` (`ITER_2026-10-25_02`): Se confirmó en `11_auditoria_correctiva_EXP019_EXP020_EXP021.md` el desacoplamiento histórico entre `lambdas` (decreciente) y `gp$wi` (creciente por `sort(rholist)` interno de `glasso::glassopath`).
  - `EXP-024` (`ITER_2026-10-26_01`): Corrigió el orden (`lambdas_asc <- rev(lambdas_desc)` y `gp$wi[,,nlambda:1]`), pero **omitió** `penalize.diagonal = FALSE` en `glassopath()`.
  - `EXP-025` (`ITER_2026-10-28_01`): Corrigió tanto la ordenación como `penalize.diagonal = FALSE`, e implementó `BIC`, `EBIC (0.10, 0.25, 0.50)`, `AIC`, `AICc`, `Oraculo_F1max` y `Historico_qgraph`.

## 2. Hallazgos e incidencias detectadas (sin modificar archivos históricos)
1. **Inicialización de `aic_vals` en `EXP-025` (`01_calibracion_EXP025.R:249`):** `aic_vals <- numeric(nlambda)` inicializa en `0.0` en lugar de `Inf`. Si `det_K$sign <= 0` en algún paso, `0.0` podría ganar a valores AIC positivos en `which.min(aic_vals)`. (Contrasta con `ebic_vals`, correctamente inicializado en `Inf`).
2. **Conteo de parámetros `AIC`/`AICc` vs `BIC`/`EBIC` en `EXP-025`:** `AIC`/`AICc` usan `k_total <- p_val + k_s`, mientras `BIC`/`EBIC` usan `k_s` (solo aristas). Para `BIC`/`EBIC` con $p$ fijo esto no altera el $\arg\min$, pero para `AICc` es crítico porque el denominador `n_val - (p_val + k_s) - 1` se vuelve $\le 0$ cuando $p \ge n$ (demostrado formalmente en Lean 4).
3. **Omisión de `penalize.diagonal = FALSE` en `EXP-024` (`15_script_evaluacion_EXP024.R:76`):** A diferencia de `EXP-020` y `EXP-025`, `EXP-024` usó el valor por defecto `TRUE`.
