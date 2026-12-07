# Ficha Técnica de Paquete: GGMncv

## 1. Identificación y Metadatos
- **Paquete:** `GGMncv` (*Nonconvex Penalized Estimation of Gaussian Graphical Models*)
- **Versión auditada:** 2.1.2 (CRAN)
- **Autores:** Donald R. Williams
- **Mantenedor:** Donald R. Williams
- **Licencia:** GPL-3
- **Enlace CRAN:** https://CRAN.R-project.org/package=GGMncv
- **Repositorio:** https://github.com/cran/GGMncv

---

## 2. Descripción General y Alcance
`GGMncv` implementa algoritmos de optimización para estimar modelos gráficos gaussianos mediante familias de penalizaciones **no convexas**, incluyendo:
- **SCAD** (*Smoothly Clipped Absolute Deviation*)
- **MCP** (*Minimax Concave Penalty*)
- Penalizaciones hiperbólicas y logarítmicas (Atan, Log, Lq).

Estas funciones de penalización satisfacen la propiedad matemática del *oráculo* (Fan & Li, 2001), eliminando el sesgo de atenuación intrínseco de Lasso sobre aristas de gran magnitud mientras preservan la capacidad de anular aristas de ruido.

---

## 3. Funciones Principales y Parámetros
- `ggmncv(Y, method = c("scad", "mcp", "lasso", "atan"), penalty = "scad", ic = "bic", ebic_gamma = 0.5, select = TRUE, ...)`
  - `Y`: Matriz de datos de respuesta continua ($n \times p$).
  - `penalty`: Función de penalización a aplicar (`"scad"` o `"mcp"` recomendadas).
  - `ic`: Criterio de información para la selección del parámetro de sintonización (`"bic"`, `"ebic"` o `"aic"`).
  - `select`: Booleano para forzar selección de modelo discreto.

---

## 4. Ventajas Críticas y Desafíos en Muestras Pequeñas ($n \le 30$)
1. **Reducción del Sesgo de Encogimiento:** Al no penalizar las aristas verdaderas una vez superado un umbral crítico, SCAD y MCP preservan la magnitud real de las correlaciones parciales fuertes, permitiendo que la verosimilitud gane más terreno frente a la penalización.
2. **Mayor Sensibilidad con Muestras Pequeñas:** En simulaciones comparativas (Williams, 2020), SCAD supera a GLASSO en F1-score en muestras intermedias y pequeñas.
3. **No Convejidad:** La superficie de coste posee mínimos locales. En muestras muy pequeñas ($n=15$), los algoritmos de aproximación por diferencias de funciones convexas (DC programming) o descenso por coordenadas local pueden ser sensibles al punto de inicialización.
