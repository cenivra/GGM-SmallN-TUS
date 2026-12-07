# Ficha Técnica de Paquete: BGGM

## 1. Identificación y Metadatos
- **Paquete:** `BGGM` (*Bayesian Gaussian Graphical Models*)
- **Versión auditada:** 2.1.0 (CRAN)
- **Autores:** Donald R. Williams y Joris Mulder
- **Mantenedor:** Donald R. Williams
- **Licencia:** GPL-3
- **Enlace CRAN:** https://CRAN.R-project.org/package=BGGM
- **Repositorio:** https://github.com/cran/BGGM

---

## 2. Descripción General y Alcance
`BGGM` proporciona un marco riguroso para la inferencia bayesiana completa sobre modelos gráficos gaussianos. Permite estimar correlaciones parciales continuas, realizar selección de hipótesis mediante Factores de Bayes (BF), implementar distribuciones a priori de pico y losa (*Spike-and-Slab*) o a prioris de Wishart inversa conjugadas, y comparar redes entre grupos clínicos.

---

## 3. Funciones Principales y Parámetros
- `explore(Y, iter = 5000, type = "continuous", prior_sd = 0.5, ...)`: Genera muestras de la distribución posterior de las correlaciones parciales sin forzar esparsidad a priori.
- `select.explore(object, BF_cut = 3, ...)`: Selecciona aristas utilizando Factores de Bayes (por defecto $BF \ge 3$ para evidencia sustancial de presencia, y $BF \le 1/3$ para evidencia de ausencia).
- `estimate(Y, analytic = FALSE, iter = 5000, ...)`: Inferencia puntual y de credibilidad bayesiana para matrices de correlación parcial.

---

## 4. Relevancia Metodológica para Muestras Pequeñas ($n \le 30$)
1. **Superación del Colapso Binario:** A diferencia de EBICglasso, que toma decisiones dicotómicas de inclusión/exclusión que colapsan en el grafo vacío, `BGGM` reporta distribuciones de credibilidad completas (intervalos de credibilidad del 95%). El investigador puede cuantificar explícitamente el grado de incertidumbre epistémica sin verse forzado a reportar una red vacía.
2. **Capacidad de Cuantificar Evidencia de Ausencia:** Mediante el Factor de Bayes, `BGGM` puede distinguir entre:
   - "Los datos proporcionan evidencia positiva de ausencia de asociación" ($BF_{10} < 1/3$).
   - "Los datos son insuficientes y no concluyentes para determinar si existe asociación" ($1/3 \le BF_{10} \le 3$).
   Esta distinción es fundamental para la honestidad intelectual en estudios clínicos con $n=15$ o $n=30$.
