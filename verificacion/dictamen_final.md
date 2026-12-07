# Dictamen Final de Auditoría Integral — GGM Small-N TUS

## Dictamen por Experimento
- **`EXP-018`, `EXP-020`, `EXP-021`, `EXP-025`:** *Íntegro con limitaciones documentadas* (en `EXP-020/021` el desacoplamiento de etiquetas `lambda` ya fue resuelto en `11_auditoria`; en `EXP-025` `aic_vals` en `0.0` no afectó las corridas auditadas).
- **`EXP-019`, `EXP-022`, `EXP-023`:** *Íntegro y reproducible*.
- **`EXP-024`:** *Requiere repetición parcial* si se desea comparar directamente contra `EXP-025` (por `penalize.diagonal = TRUE`) o reportar `Stability_pi075` (saturado al tomar el máximo sobre todo el camino sin control de PFER).

## Respuestas a las 10 Preguntas de Cierre
1. **¿Es correcto el código que genera las redes?** Sí. `generar_precision_gma` y `generar_datos` producen matrices simétricas estrictamente definidas positivas ($\lambda_{\min} > 0$) con inversa exacta $\Theta\Sigma = I$ y reproducibilidad por semilla.
2. **¿Son correctos los criterios de selección?** `BIC` y `EBIC` ($\gamma \in \{0.10, 0.25, 0.50\}$) están correctamente implementados. `AIC` en `EXP-025` tiene inicialización en `0.0` (riesgo latente si `det_K <= 0`) y `AICc` es inválido cuando $p \ge n$. `Stability_pi075` en `EXP-024` está mal calibrado al maximizar sobre todo el camino.
3. **¿Son correctas las métricas?** Sí (`evaluar_red` verificado formalmente en Lean 4 y computacionalmente en casos límite).
4. **¿Son reproducibles los experimentos?** Sí en el entorno R 4.6.1 con las semillas registradas (`recalculo_independiente_resultados.csv` y `estado_reproducibilidad.csv`).
5. **¿Qué resultados históricos son confiables?** `EXP-019`, `EXP-022`, `EXP-023`, `EXP-025` (incluyendo Bootstrap y BGGM) y las métricas de `BIC`/`EBIC`/`Oráculo` de `EXP-024` (bajo su convención `penalize.diagonal = TRUE`).
6. **¿Qué resultados deben recalcularse?** Ninguno por error aritmético en CSVs (`0 Inf`); los resúmenes recalculados coinciden con los CSVs crudos.
7. **¿Qué experimentos deben repetirse?** Solo `EXP-024` parcialmente si se requiere comparar `Stability_pi075` (con PFER acotado) o unificar `penalize.diagonal = FALSE` frente a `EXP-025`.
8. **¿Qué afirmaciones metodológicas están respaldadas?** La brecha severa entre el techo `Oráculo` y `EBIC` en muestras pequeñas, el colapso a red vacía de `EBIC (g=0.50)` (~68%–75% vacías), la superioridad de `BIC`/`EBIC(0.10)` frente a `0.50` en $n$ pequeño y la invalidez de `AICc` cuando $p \ge n$.
9. **¿Qué limitaciones deben declararse en el manuscrito?** La diferencia de `penalize.diagonal` entre `EXP-024` y `EXP-025`, la no comparabilidad directa con `Stability_pi075` sin cota PFER y la restricción de `AICc` a $n > p + |E| + 1$.
10. **¿Podemos congelar una implementación candidata para los ensayos empíricos y TUS?** **Sí**, congelando una implementación candidata basada en `EXP-025` (`lambdas_asc` + reversión `gp$wi[,,nlambda:1]` + `penalize.diagonal = FALSE`) con dos parches obligatorios en el nuevo script: `aic_vals <- rep(Inf, nlambda)` y exclusión explícita de `AICc` cuando $p \ge n$.
