# Ficha Técnica de Paquete: qgraph

## 1. Identificación y Metadatos
- **Paquete:** `qgraph`
- **Versión auditada:** 1.9.8 (CRAN)
- **Autores:** Sacha Epskamp, Angelique O. J. Cramer, Lourens J. Waldorp, Verena D. Schmittmann y Denny Borsboom
- **Mantenedor:** Sacha Epskamp
- **Licencia:** GPL-2
- **Enlace CRAN:** https://CRAN.R-project.org/package=qgraph
- **Repositorio:** https://github.com/cran/qgraph

---

## 2. Descripción General y Alcance
`qgraph` es el paquete estándar en psicometría para la visualización gráfica de redes y la estimación de modelos gráficos gaussianos. Su función `EBICglasso` es la rutina más empleada en la literatura de psicología clínica y psiquiatría computacional para estimar redes de síntomas a partir de datos transversales.

---

## 3. Funciones Principales y Parámetros
- `EBICglasso(S, n, gamma = 0.5, penalize.diagonal = FALSE, nlambda = 100, lambda.min.ratio = 0.01, returnAllResults = FALSE, checkPD = TRUE, count.unique = FALSE, refit = FALSE, ...)`
  - `S`: Matriz de correlación muestral ($p \times p$).
  - `n`: Tamaño de la muestra ($N$). Utilizado directamente en la función de coste EBIC.
  - `gamma`: Parámetro de penalización combinatoria $\gamma \in [0, 1]$. Por defecto `gamma = 0.5`.
  - `nlambda`: Número de valores de $\lambda$ evaluados en la grilla logarítmica (por defecto 100).
  - `lambda.min.ratio`: Razón entre el valor mínimo y máximo de la grilla de penalización ($\lambda_{\min} / \lambda_{\max}$, por defecto 0.01).
  - `refit`: Si es `TRUE`, refabrica el modelo sin penalización Lasso sobre las aristas seleccionadas para eliminar el sesgo de encogimiento.
- `qgraph(input, layout = "spring", ...)`: Motor de renderizado visual y cálculo de medidas de centralidad (fuerza, cercanía, intermediación).

---

## 4. Limitaciones Críticas en Muestras Pequeñas ($n \le 30$)
1. **Colapso Sistemático por $\gamma=0.50$:** La implementación fija por defecto $\gamma=0.50$. En muestras pequeñas ($n \le 30$), la penalización $4\gamma |E|\log(p)$ domina totalmente la log-verosimilitud, haciendo que `EBICglasso` seleccione con altísima frecuencia el grafo completamente vacío (100% en EXP-022 con $N=10$; 83% en EXP-024 con $N=100$ en $n=15, p=6$; y 78% en $n=30, p=6$).
2. **Dependencia de la Grilla Predeterminada:** La grilla logarítmica predeterminada con `lambda.min.ratio = 0.01` genera puntos de corte que en muestras pequeñas no son suficientemente densos en la región de transición crítica.
3. **Advertencia de Uso:** En muestras pequeñas, `qgraph::EBICglasso` no debe ejecutarse con sus valores por defecto sin una reducción supervisada de $\gamma$ ($\gamma=0.0$ o $\gamma=0.10$) o la adopción de métodos alternativos.
