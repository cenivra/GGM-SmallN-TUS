# Ficha Técnica de Paquete: huge

## 1. Identificación y Metadatos
- **Paquete:** `huge` (*High-Dimensional Undirected Graph Estimation*)
- **Versión auditada:** 1.3.5 (CRAN)
- **Autores:** Tuo Zhao, Han Liu, Kathryn Roeder, John Lafferty y Larry Wasserman
- **Mantenedor:** Tuo Zhao
- **Licencia:** GPL-2
- **Enlace CRAN:** https://CRAN.R-project.org/package=huge
- **Repositorio:** https://github.com/cran/huge

---

## 2. Descripción General y Alcance
`huge` proporciona un conjunto de herramientas estadísticas de alto rendimiento implementadas en C para la estimación de grafos no dirigidos. Ofrece alternativas al GLASSO estándar, incluyendo el método de selección de vecindades de Meinshausen & Bühlmann (2006) y el estimador TIGER (*Tuning-Insensitive Graph Estimation and Regression*), además de soportar transformaciones no paranormale para datos con distribuciones no gaussianas.

---

## 3. Funciones Principales y Parámetros
- `huge(x, lambda = NULL, nlambda = NULL, lambda.min.ratio = NULL, method = "glasso", scr = NULL, verbose = TRUE, ...)`
  - `x`: Matriz de datos continua ($n \times p$) o matriz de correlación muestral.
  - `method`: Algoritmo base (`"glasso"`, `"mb"` o `"tiger"`).
  - `scr`: *Screening* previo para acelerar la computación en dimensiones ultra-altas.
- `huge.select(est, criterion = "stars", ebic.gamma = 0.5, stars.thresh = 0.1, stars.subsample.ratio = NULL, rep.num = 20, ...)`
  - `criterion`: Criterio de selección (`"stars"`, `"ebic"`, `"ric"`).
  - `stars.thresh`: Umbral de corte de inestabilidad $\beta$. Nótese que `huge` usa por defecto $\beta = 0.10$, a diferencia de $\beta = 0.05$ propuesto por Liu et al. (2010).
  - `rep.num`: Número de réplicas de remuestreo bootstrap (por defecto 20).

---

## 4. Comportamiento en Muestras Pequeñas ($n \le 30$)
1. **Patología de StARS en grafos pequeños:** Al igual que se demostró en EXP-022 y EXP-023, la función de cuasimonotonización en `huge.select(..., criterion = "stars")` congela la solución en el grafo vacío si $p$ es pequeño ($p \le 6$) y $\beta$ no es recalibrado.
2. **Estimador TIGER como alternativa:** `method = "tiger"` no requiere calibrar $\lambda$ mediante búsqueda exhaustiva sobre grillas, lo que ofrece ventajas computacionales prometedoras cuando el tamaño muestral es reducido.
