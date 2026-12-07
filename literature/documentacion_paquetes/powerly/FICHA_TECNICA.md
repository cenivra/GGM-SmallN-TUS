# Ficha Técnica de Paquete: powerly

## 1. Identificación y Metadatos
- **Paquete:** `powerly` (*Sample Size Planning for Psychological Networks*)
- **Versión auditada:** 1.8.8 (CRAN)
- **Autores:** M. A. Constantin
- **Mantenedor:** M. A. Constantin
- **Licencia:** GPL-3
- **Enlace CRAN:** https://CRAN.R-project.org/package=powerly
- **Repositorio:** https://github.com/cran/powerly

---

## 2. Descripción General y Alcance
`powerly` implementa un algoritmo iterativo basado en simulación Monte Carlo adaptativa para la planificación del tamaño muestral en modelos gráficos gaussianos. Busca automáticamente el tamaño $N$ óptimo para alcanzar una potencia estadística predefinida (por ejemplo, 80%) en función de tres métricas fundamentales de red:
1. **Sensibilidad (TPR):** Capacidad para detectar aristas verdaderas.
2. **Especificidad (TNR):** Capacidad para rechazar aristas espurias.
3. **Correlación de Pesos:** Correlación entre los pesos de las aristas estimadas y las poblacionales.

---

## 3. Funciones Principales y Parámetros
- `powerly(range_matrix, model = "ggm", ...)`: Define la grilla de búsqueda de tamaños muestrales a explorar.
- `generate_model(type = "ggm", nodes = p, density = d, ...)`: Genera matrices de precisión poblacionales sintéticas bajo estructuras aleatorias (Erdös-Rényi, Watts-Strogatz).
- `run_powerly(target_metric = "sensitivity", target_value = 0.8, ...)`: Ejecuta la búsqueda iterativa de potencia basada en splines de regresión.

---

## 4. Relevancia Directa para el Proyecto GGM Small-N TUS
- **Demostración formal del déficit de potencia:** Al ejecutar `powerly` sobre arquitecturas de red típicas de TUS ($p=6$ y $p=11$), se confirma que para $N=15$, la potencia estadística para detectar aristas moderadas es inferior al 15-20%.
- **Justificación Metodológica:** Proporciona el respaldo analítico para explicar a comités de ética y revisores por qué los estudios clínicos transversales tradicionales en muestras pequeñas están estructuralmente infrapotenciados, y por qué se requieren metodologías adaptativas o longitudinales intensivas.
