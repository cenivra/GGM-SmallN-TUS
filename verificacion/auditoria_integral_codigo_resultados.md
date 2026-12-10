# Auditoría Integral de Código, Resultados y Reproducibilidad (`EXP-018` a `EXP-025`)

## 1. Verificación Formal en Lean 4.28.0 (`#print axioms`)
Se ejecutó `#print axioms` sobre los **14 teoremas** compilados en `verification/formalizacion_lean/` (`AxiomAudit.lean`, `rc = 0`):
- **Axiomas utilizados:** únicamente axiomas estándar del núcleo de Lean (`propext`, `Quot.sound`, o ninguno).
- **`sorryAx` / axiomas personalizados:** **0**.
- **Alcance y límites:** Las demostraciones cubren grafos simples finitos, positividad definida $2\times 2$, cotas y casos límite de `F1`, invalidez del denominador de `AICc` cuando $p \ge n$, monotonía de la penalización `EBIC` en $\gamma$ y la cota StARS $4c(B-c) \le B^2$. No incluyen álgebra lineal general $p\times p$ sobre $\mathbb{R}$ ni garantías asintóticas en $n=10, 15$.

## 2. Recálculo Independiente desde CSVs Crudos
- **`EXP-025` (`02_resultados_EXP025.csv`, 64,000 filas, 0 `Inf`):** `Oraculo_F1max` obtiene $F_1 = 0.7992$ ($0.06\%$ vacías), mientras `AIC` ($0.4564$), `BIC` ($0.4254$), `Historico_qgraph` ($0.4283$), `EBIC_g010` ($0.3908$), `AICc` ($0.3645$), `EBIC_g025` ($0.3348$) y `EBIC_g050` ($0.2609$, $68.37\%$ vacías) muestran la brecha operativa esperada. `04_bootstrap_EXP025.csv` (480 filas) y `05_BGGM_EXP025.csv` (80 filas) no presentan `NA` ni `Inf`.
- **`EXP-024` (`16_resultados_EXP024_por_replicacion.csv`, 4,800 filas, 0 `Inf`):** `Oraculo_F1max` ($0.5042$), `BIC_g000` ($0.2079$), `EBIC_g050` ($0.0711$, $75.5\%$ vacías), `StARS_b005` ($0.0094$, $95.83\%$ vacías) y **`Stability_pi075`** (`Sens=0.9983`, `Esp=0.0032`, `Vacia=0.0`).

## 3. Evidencia Experimental de Auditoría (`verification/tests/auditoria_seccion5.R`)
- **5A (`aic_vals <- numeric(nlambda)`):** En **240** datasets representativos de `EXP-025` (`24,000` pasos GLASSO), `invalid_det_steps = 0` y `aic_diff_datasets = 0`. El defecto no contaminó las simulaciones gaussianas auditadas, pero debe corregirse a `rep(Inf, nlambda)` antes de usar datos empíricos.
- **5C (`penalize.diagonal = TRUE` vs `FALSE`):** En **60** comparaciones pareadas, `46.7%` (`28/60`) difirieron en el conteo de aristas en el paso medio y `100%` (`60/60`) tuvieron discrepancias matriciales $> 10^{-4}$. **`EXP-024` y `EXP-025` no son directamente comparables.**
- **5E (`Stability_pi075` en `EXP-024:145-146`):** Tomó `max` de frecuencia sobre los 100 pasos hasta $\lambda_{\min} = 0.01\lambda_{\max}$ sin acotar PFER, saturando el grafo (`Esp = 0.0032`).
