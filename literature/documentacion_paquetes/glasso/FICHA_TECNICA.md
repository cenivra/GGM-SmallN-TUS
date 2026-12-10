# Ficha Técnica de Paquete: glasso

## 1. Identificación y Metadatos
- **Paquete:** `glasso`
- **Versión auditada:** 1.11 (CRAN)
- **Autores:** Jerome Friedman, Trevor Hastie y Robert Tibshirani
- **Mantenedor:** Trevor Hastie
- **Licencia:** GPL-2
- **Enlace CRAN:** https://CRAN.R-project.org/package=glasso
- **Repositorio:** https://github.com/cran/glasso

---

## 2. Descripción General y Alcance
`glasso` es el paquete fundacional en R que implementa el algoritmo Graphical Lasso propuesto por Friedman, Hastie & Tibshirani (2008). Proporciona rutinas computacionales de bajo nivel escritas en Fortran para estimar la matriz de covarianza y su inversa (matriz de precisión) bajo penalización de norma $L_1$ sobre los coeficientes fuera de la diagonal.

---

## 3. Funciones Principales y Parámetros
- `glasso(s, rho, zero = NULL, thr = 1e-4, maxit = 1e4, approx = FALSE, penalize.diagonal = FALSE, start = c("cold", "warm"), w.init = NULL, wi.init = NULL, trace = FALSE)`
  - `s`: Matriz de covarianza o correlación muestral ($p \times p$). Debe ser simétrica y positiva definida (o semidefinida con diagonal estrictamente positiva).
  - `rho`: Parámetro de penalización escalar no negativo $\lambda$. Si es una matriz, permite penalizaciones diferenciadas elemento a elemento.
  - `penalize.diagonal`: Booleano (por defecto `FALSE`). Determina si los términos diagonales de la matriz de precisión son penalizados.
  - `thr`: Umbral de convergencia para el descenso por coordenadas cíclico.
  - `approx`: Si es `TRUE`, utiliza una aproximación rápida basada en regresión sin garantizar definida positividad exacta.
- `glassopath(s, rholist, ...)`: Computa la solución para un vector ordenado de valores de penalización $\lambda$ utilizando arranques en caliente (*warm starts*) para acelerar drásticamente el tiempo de cálculo.

---

## 4. Limitaciones y Comportamiento en Muestras Pequeñas
1. **Ausencia de criterio de selección:** `glasso` es estrictamente un algoritmo de optimización numérica; no incluye rutinas para seleccionar $\lambda$ (la selección debe ser realizada externamente mediante BIC, EBIC, StARS o validación cruzada).
2. **Condicionamiento numérico:** En muestras pequeñas ($n < p$), la matriz de covarianza $S$ es de rango deficiente ($\text{rango}(S) \le n$). Para valores pequeños de $\lambda$, la matriz estimada puede volverse mal condicionada. `glasso` requiere $\lambda > 0$ para garantizar invertibilidad y definida positividad estricta.
3. **Sesgo de atenuación ($L_1$ Shrinkage):** Como todo estimador Lasso, penaliza proporcionalmente a la magnitud del parámetro, introduciendo un sesgo de atenuación severo sobre las correlaciones parciales fuertes.
