# Ficha de Lectura 05: Friedman, Hastie & Tibshirani (2008)

## 1. Identificación y Metadatos
- **ID:** `FRIEDMAN2008`
- **Autores:** Jerome Friedman, Trevor Hastie & Robert Tibshirani
- **Año:** 2008
- **Título:** *Sparse inverse covariance estimation with the graphical lasso*
- **Publicación:** *Biostatistics*, 9(3), pp. 432–441
- **DOI:** https://doi.org/10.1093/biostatistics/kxm045
- **Tipo de documento:** Artículo en revista científica
- **Disponibilidad local:** `articulos/02_GLASSO_GGM/Friedman_Hastie_Tibshirani_2008_Graphical_Lasso.pdf`
- **Integridad SHA-256:** `ed2bb87b840b4ac9bbc3692f7c27f71a8f9520ba1dec15443c7e36e762c37781`
- **Prioridad:** Prioridad 0 (Crítica / Fundacional)

---

## 2. Objetivo Principal
Desarrollar un algoritmo numérico extraordinariamente eficiente y rápido para maximizar la log-verosimilitud gaussiana penalizada con norma $L_1$ sobre la matriz de precisión, resolviendo el problema de optimización convexa mediante descenso por coordenadas cíclico columna por columna.

---

## 3. Formulación Matemática y Aportes Clave
1. **Problema de Optimización GLASSO:**
   Dada la matriz de covarianza muestral $S \in \mathbb{R}^{p \times p}$, maximizar sobre matrices simétricas definidas positivas $\Theta \succ 0$:
   $$\max_{\Theta \succ 0} \left[ \log \det(\Theta) - \text{tr}(S \Theta) - \lambda \|\Theta\|_1 \right]$$
   donde $\|\Theta\|_1 = \sum_{j \neq k} |\theta_{jk}|$ penaliza únicamente los elementos fuera de la diagonal.
2. **Equivalencia con Regresión Lasso Columna por Columna:**
   Friedman et al. demuestran que particionando $W = \Theta^{-1}$ en submatrices de tamaño $(p-1) \times (p-1)$, vector fila y escalar de esquina:
   $$W = \begin{pmatrix} W_{11} & w_{12} \\ w_{12}^T & w_{22} \end{pmatrix}, \quad S = \begin{pmatrix} S_{11} & s_{12} \\ s_{12}^T & s_{22} \end{pmatrix}$$
   el subproblema para actualizar la columna $w_{12}$ es exactamente equivalente a un problema de regresión Lasso clásico:
   $$\min_{\beta} \left\{ \frac{1}{2} \beta^T W_{11} \beta - s_{12}^T \beta + \lambda \|\beta\|_1 \right\}$$
   el cual puede resolverse a velocidades masivas mediante descenso por coordenadas unidimensional.

---

## 4. Preguntas de EXP-022 a EXP-024 que Resuelve
- **Desvinculación entre estimador puntual y regla de selección:** Confirma que el algoritmo GLASSO genera una familia continua de soluciones monótonas en esparsidad. El hecho de que el estimador Oráculo obtenga un $\text{F1} \approx 0.60 - 0.79$ sobre este mismo camino generado por GLASSO demuestra de manera irrefutable que **el optimizador no falla en muestras pequeñas**.
- **Comprobación de convergencia:** GLASSO garantiza convergencia a la solución óptima única del problema convexo para cualquier $\lambda > 0$ siempre que $S$ tenga diagonal estrictamente positiva ($S_{ii} > 0$), condición que se cumplió en todas las realizaciones de la serie experimental.
