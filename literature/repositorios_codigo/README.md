# Repositorios de Código Abierto — Ecosistema GGM Small-N TUS

Este directorio documenta los repositorios oficiales de código abierto que implementan los algoritmos de estimación, remuestreo, selección y evaluación de redes gráficas gaussianas auditados en el proyecto.

---

## 1. Repositorios de Algoritmos Base y Selección de Modelos

### 1.1. `huge` — High-Dimensional Undirected Graph Estimation
- **URL oficial:** https://github.com/cran/huge (Espejo CRAN) / Repositorio original: https://github.com/tourzhao/huge
- **Mantenedores:** Tuo Zhao, Han Liu, Kathryn Roeder, John Lafferty, Larry Wasserman
- **Licencia:** GPL-2
- **Lenguajes:** C (motor de optimización) y R (interfaz)
- **Componentes críticos auditados:**
  - `src/glasso.c`: Implementación de descenso por coordenadas y detección de bloques diagonales.
  - `R/huge.select.R`: Implementación canónica del algoritmo StARS, incluyendo cálculo de $\theta_e(\lambda)$, monotonización $D^*(\lambda)$ y corte por $\beta$.
- **Relevancia experimental:** Sirvió como referencia matemática y estructural para contrastar la implementación en Python de StARS utilizada en EXP-022, EXP-023 y EXP-024.

### 1.2. `glasso` — Graphical Lasso
- **URL oficial:** https://github.com/cran/glasso
- **Mantenedores:** Jerome Friedman, Trevor Hastie, Robert Tibshirani
- **Licencia:** GPL-2
- **Lenguajes:** Fortran 77/90 y R
- **Componentes críticos auditados:**
  - `src/glasso.f`: Rutina Fortran del optimizador columnar Lasso para covarianza inversa.
  - `R/glasso.R`: Wrapper de verificación de simetría y condicionamiento de la diagonal.

---

## 2. Repositorios del Ecosistema Psicométrico y Clínico

### 2.1. `qgraph` — Visualización y EBICglasso
- **URL oficial:** https://github.com/cran/qgraph / https://github.com/SachaEpskamp/qgraph
- **Mantenedor:** Sacha Epskamp
- **Licencia:** GPL-2
- **Componentes críticos auditados:**
  - `R/EBICglassoCore.R`: Rutina principal que orquesta la grilla logarítmica de $\lambda$ (`lambda.min.ratio`), el cálculo de log-verosimilitud perfilada y la fórmula $\text{EBIC} = -2\ell + |E|\log(n) + 4\gamma |E|\log(p)$.
- **Relevancia experimental:** Es el estimador de referencia exacto contra el cual se contrastaron todos los resultados experimentales del proyecto.

### 2.2. `bootnet` — Bootstrap Methods for Networks
- **URL oficial:** https://github.com/cran/bootnet / https://github.com/SachaEpskamp/bootnet
- **Mantenedor:** Sacha Epskamp
- **Licencia:** GPL-2
- **Componentes críticos auditados:**
  - `R/bootnet.R`: Remuestreo no paramétrico de datos y casos para calcular la estabilidad de parámetros y centralidad.

---

## 3. Repositorios de Métodos Alternativos y Avanzados

### 3.1. `GGMncv` — Regularización No Convexa (SCAD / MCP)
- **URL oficial:** https://github.com/cran/GGMncv / https://github.com/donaldRwilliams/GGMncv
- **Mantenedor:** Donald R. Williams
- **Licencia:** GPL-3
- **Lenguajes:** C++ (Rcpp, RcppArmadillo) y R
- **Componentes clave:**
  - Algoritmo LLA (*Locally Lyapunov Approximation*) y DC programming para optimización no convexa en matrices de precisión.

### 3.2. `BGGM` — Bayesian Gaussian Graphical Models
- **URL oficial:** https://github.com/cran/BGGM / https://github.com/donaldRwilliams/BGGM
- **Mantenedor:** Donald R. Williams, Joris Mulder
- **Licencia:** GPL-3
- **Lenguajes:** C++ y R
- **Componentes clave:**
  - Muestreadores Gibbs para Wishart inversa y cálculo de Factores de Bayes en modelos no dirigidos.

### 3.3. `powerly` — Sample Size Planning for Networks
- **URL oficial:** https://github.com/cran/powerly / https://github.com/mihaiconstantin/powerly
- **Mantenedor:** M. A. Constantin
- **Licencia:** GPL-3
- **Lenguajes:** R
- **Componentes clave:**
  - Simulador adaptativo de curvas de potencia muestral mediante splines y regresión logística.

---

## 4. Guía de Instalación y Replicación Local en R

Para instalar y cargar la suite completa de paquetes de referencia en un entorno local de R:

```r
# Instalación de paquetes auditados desde CRAN
paquetes <- c("glasso", "qgraph", "huge", "bootnet", "GGMncv", "BGGM", "powerly")
install.packages(paquetes, repos = "https://cloud.r-project.org")

# Verificación de carga
lapply(paquetes, require, character.only = TRUE)
```
