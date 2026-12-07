# Guía de Lectura Priorizada — Biblioteca Científica GGM Small-N TUS

**Proyecto:** GGM Small-N TUS  
**Fecha de consolidación:** 26 de octubre de 2026  
**Iteración experimental de referencia:** `iteraciones_experimentales/ITER_2026-10-26_01/`  
**Directorio de la biblioteca:** `literatura/`

---

## 1. Estructura y Criterios de Priorización

Esta guía organiza las referencias científicas de la biblioteca en tres niveles de prioridad funcional, diseñados para auditar, interpretar y fundamentar metodológicamente las decisiones experimentales derivadas de EXP-022, EXP-023 y EXP-024.

- **Prioridad 0 (Crítica e Inmediata):** Fundamentos matemáticos del colapso de selección. Obras que demuestran formalmente los supuestos asintóticos de EBIC, la discretización de la inestabilidad en StARS, las condiciones de esparsidad de Stability Selection y la mecánica del camino de regularización en GLASSO.
- **Prioridad 1 (Metodológica y Aplicada):** Implementaciones computacionales en R (`huge`, `qgraph`), literatura psicométrica estándar, extensiones de pares complementarios (CPSS) y limitaciones empíricas documentadas en muestras clínicas pequeñas.
- **Prioridad 2 (Alternativas y Extensiones Epistémicas):** Métodos de regularización no convexa (SCAD/MCP con `GGMncv`), modelado probabilístico bayesiano (`BGGM`), planificación formal de potencia muestral (`powerly`) y derivaciones clásicas de criterios de información (BIC, EBIC original).

---

## 2. Nivel Prioridad 0: Lecturas Críticas Fundacionales

### 2.1. Foygel & Drton (2010) — Extended Bayesian Information Criteria for Gaussian Graphical Models
- **Archivo local:** `articulos/01_EBIC_BIC/Foygel_Drton_2010_EBIC_GGM.pdf`
- **Ficha analítica:** `fichas_lectura/FICHA_01_Foygel_Drton_2010_EBIC.md`
- **Secciones prioritarias:**
  1. *Section 1: Introduction* (definición formal de EBIC para GGMs).
  2. *Section 2: Asymptotic Consistency* (Teorema 1 y condición $\gamma > 1 - \frac{1}{2\delta}$).
  3. *Section 3: Numerical Experiments* (nótese que las simulaciones mínimas parten de $n=100$, nunca $n=15$).
- **Preguntas de EXP-022 a EXP-024 que resuelve:**
  - Explica por qué $\text{EBIC}_{\gamma=0.50}$ produce una elevada tasa de redes vacías (100% en EXP-022 con $N=10$; 83% en EXP-024 con $N=100$ en $n=15, p=6$; y 78% en $n=30$).
  - Demuestra analíticamente que la penalización adicional $4\gamma |E|\log(p)$ sumada a $|E|\log(n)$ impone un costo por arista ($\approx 6.29$ en $n=15, p=6$) que supera la devianza aportada por efectos parciales moderados ($\approx 2.50$).
- **Qué afirmaciones NO sustenta (Límites epistémicos):**
  - **NO** respalda el uso de EBIC en muestras ultra-pequeñas ($n \le 30$). Toda la demostración matemática es asintótica ($n \to \infty, p_n = O(n^\delta)$).
  - **NO** afirma que una red vacía seleccionada por EBIC implique ausencia de dependencias condicionales reales; solo indica que el tamaño muestral es insuficiente para compensar la penalización combinatoria.

---

### 2.2. Liu, Roeder & Wasserman (2010) — Stability Approach to Regularization Selection (StARS)
- **Archivo local:** `articulos/03_StARS/Liu_Roeder_Wasserman_2010_StARS.pdf`
- **Ficha analítica:** `fichas_lectura/FICHA_02_Liu_et_al_2010_StARS.md`
- **Secciones prioritarias:**
  1. *Section 2: The StARS Algorithm* (definición de inestabilidad de arista $\psi_{st}(\lambda)$ y global $D(\lambda)$).
  2. *Section 3: Theoretical Properties* (monotonicidad y Teorema 1 sobre consistencia en grafos grandes).
  3. *Section 4: Monotonization Procedure* ($D^*(\lambda) = \sup_{\lambda' \ge \lambda} D(\lambda')$).
- **Preguntas de EXP-022 a EXP-024 que resuelve:**
  - Explica el congelamiento de StARS en $\lambda_{\max}$ (grafo vacío, F1 = 0.000) en $p=6$.
  - Resuelve la paradoja observada en EXP-023: en $p=6$, hay únicamente $\binom{6}{2} = 15$ aristas posibles. La inestabilidad de una sola arista fluctuante aporta $2(0.5)(0.5)/15 \approx 0.0333$. Si dos aristas fluctúan, la inestabilidad instantánea salta a $0.0667$, excediendo inmediatamente el umbral de corte estándar $\beta = 0.05$. La monotonización obligatoria fuerza a seleccionar el grafo vacío en el extremo derecho del camino.
- **Qué afirmaciones NO sustenta (Límites epistémicos):**
  - **NO** garantiza control de error en grafos pequeños ($p < 20$). StARS fue formulado explícitamente para regímenes de alta dimensión ($p \gg n, p \sim 10^2 - 10^4$) donde el promedio sobre miles de aristas suaviza la función $D(\lambda)$.
  - **NO** demuestra que variar $\beta$ sea un procedimiento libre de calibración ad-hoc en muestras pequeñas.

---

### 2.3. Meinshausen & Bühlmann (2010) — Stability Selection
- **Archivo local:** `articulos/04_Stability_Selection/Meinshausen_Buhlmann_2010_Stability_Selection.pdf`
- **Ficha analítica:** `fichas_lectura/FICHA_03_Meinshausen_Buhlmann_2010_Stability_Selection.md`
- **Secciones prioritarias:**
  1. *Section 2: Stability Selection* (definición de probabilidades de estabilidad $\hat{\Pi}_k^\lambda$).
  2. *Section 3: Error Control* (Teorema 1, cota formal PFER: $\mathbb{E}[V] \le \frac{1}{2\pi_{\text{thr}} - 1} \frac{q^2}{p}$).
  3. *Section 4: Choice of Parameters* (relación estricta entre la cota de error, el umbral $\pi_{\text{thr}}$ y el número promedio de aristas seleccionadas $q$).
- **Preguntas de EXP-022 a EXP-024 que resuelve:**
  - Explica por qué Stability Selection con $\pi_{\text{thr}} = 0.75$ seleccionó el 100% de aristas (densidad = 1.000, 15/15 aristas) en la grilla profunda ($\lambda_{\min} = 0.01 \lambda_{\max}$).
  - Demuestra que la cota matemática PFER requiere que el camino de regularización se restrinja a la región esparsa donde $q \ll \binom{p}{2}$. Al barrer hasta $\lambda$ muy pequeños, la red se satura, $q \to 15$, y la cota PFER se vuelve matemáticamente inoperante ($\mathbb{E}[V] \le 15$), destruyendo el control de falsos positivos.
- **Qué afirmaciones NO sustenta (Límites epistémicos):**
  - **NO** garantiza selección robusta si la grilla de $\lambda$ penetra en el régimen denso sin acotar formalmente $q$.
  - **NO** asume que la frecuencia de selección bootstrap sea equivalente a una probabilidad bayesiana posterior.

---

### 2.4. Friedman, Hastie & Tibshirani (2008) — Sparse Inverse Covariance Estimation with the Graphical Lasso
- **Archivo local:** `articulos/02_GLASSO_GGM/Friedman_Hastie_Tibshirani_2008_Graphical_Lasso.pdf`
- **Ficha analítica:** `fichas_lectura/FICHA_05_Friedman_et_al_2008_GLASSO.md`
- **Secciones prioritarias:**
  1. *Section 2: The Graphical Lasso Algorithm* (formulación columnar y optimización Lasso).
  2. *Section 3: Connected Components and Speedups* (descomposición en bloques diagonales).
- **Preguntas de EXP-022 a EXP-024 que resuelve:**
  - Confirma que el algoritmo GLASSO converge determinísticamente y produce soluciones válidas a lo largo de todo el camino $\lambda \in [\lambda_{\min}, \lambda_{\max}]$.
  - Separa formalmente el *optimizador* (GLASSO, que genera la familia paramétrica) del *criterio de selección* (EBIC/StARS, que selecciona un punto de corte). El colapso observado en los experimentos es atribuible al criterio de decisión, no a un fallo computacional del estimador puntual.
- **Qué afirmaciones NO sustenta (Límites epistémicos):**
  - **NO** garantiza que la solución de mínima penalización sea no singular si $n < p$ sin regularización estrictamente positiva ($\lambda > 0$).
  - **NO** corrige el sesgo intrínseco de encogimiento ($L_1$ shrinkage bias) que atenúa la magnitud de las correlaciones parciales fuertes.

---

## 3. Nivel Prioridad 1: Contexto Metodológico y Práctica en Psicometría

### 3.1. Shah & Samworth (2013) — Complementary Pairs Stability Selection (CPSS)
- **Archivo local:** `articulos/04_Stability_Selection/Shah_Samworth_2013_Complementary_Pairs_Stability_Selection.pdf`
- **Ficha analítica:** `fichas_lectura/FICHA_04_Shah_Samworth_2013_CPSS.md`
- **Aporte fundamental:** Modifica el remuestreo tradicional dividiendo la muestra en subconjuntos disjuntos complementarios de tamaño $\lfloor n/2 \rfloor$. Demuestra cotas de error sustancialmente más ajustadas sin asumir intercambiabilidad perfecta. Crucial para futuras iteraciones de remuestreo en $n=15$ y $n=30$.

### 3.2. Zhao, Liu, Roeder, Lafferty & Wasserman (2012) — The huge Package in R
- **Archivo local:** `articulos/06_Alternativas_Estimacion/Zhao_et_al_2012_huge_R_Package.pdf`
- **Ficha analítica:** `fichas_lectura/FICHA_09_Zhao_et_al_2012_huge.md`
- **Aporte fundamental:** Implementación de referencia para StARS y GLASSO rápido en C. Permite auditar el código fuente del algoritmo de cuasimonotonización y la parametrización de la grilla logarítmica frente a la implementación de `qgraph`.

### 3.3. Epskamp, Borsboom & Fried (2018) / Epskamp & Fried (2018) — Tutoriales de Psicometría de Redes
- **Archivos de registro:** `articulos/05_Psicometria_Redes_Muestras_Pequenas/`
- **Fichas analíticas:** `fichas_lectura/FICHA_06_Epskamp_et_al_2018_Psychological_Networks.md`
- **Aporte fundamental:** Documenta el origen histórico de la recomendación estándar $\gamma=0.50$ y $\gamma=0.25$ en psicometría. Establece que las guías de aplicación recomendaban $N \ge 250-500$, reconociendo explícitamente que en muestras pequeñas la red estimada sufre grave pérdida de potencia y alta inestabilidad.

### 3.4. Avalos-Tejeda & Calderon (2025) — Network Structure Recovery in Small Samples
- **Archivo de registro:** `articulos/05_Psicometria_Redes_Muestras_Pequenas/AvalosTejeda_Calderon_2025_Recovery.md`
- **Ficha analítica:** `fichas_lectura/FICHA_07_AvalosTejeda_Calderon_2025_Recovery.md`
- **Aporte fundamental:** Evidencia empírica directa de que EBICglasso colapsa en muestras clínicas pequeñas ($N \in [15, 60]$), reportando tasas de grafos vacíos del 80% al 100%, lo cual valida externamente los hallazgos de EXP-018 a EXP-024.

---

## 4. Nivel Prioridad 2: Alternativas Estadísticas y Extensiones

### 4.1. Constantin, Schuurman & Vermunt (2023) — powerly
- **Archivo de registro:** `articulos/07_Diseno_Simulacion_Monte_Carlo/Constantin_2023_Powerly.md`
- **Ficha analítica:** `fichas_lectura/FICHA_08_Constantin_et_al_2023_Powerly.md`
- **Aporte:** Proporciona el marco formal para determinar el tamaño muestral necesario para alcanzar una sensibilidad de red predefinida (demostrando que $N=15$ y $N=30$ operan muy por debajo del umbral de potencia del 80%).

### 4.2. Williams (2020) — GGMncv (Penalizaciones No Convexas)
- **Ficha analítica:** `documentacion_paquetes/GGMncv/FICHA_TECNICA.md`
- **Aporte:** Demuestra que penalizaciones no convexas como SCAD y MCP eliminan el sesgo de atenuación de Lasso, mejorando la recuperación de aristas moderadas y fuertes en tamaños de muestra moderados.

### 4.3. Williams & Rast (2020) — BGGM (Redes Gaussianas Bayesianas)
- **Ficha analítica:** `documentacion_paquetes/BGGM/FICHA_TECNICA.md`
- **Aporte:** Sustituye la selección determinista puntual por distribuciones posteriores completas e inferencia mediante factores de Bayes, evitando el dilema de cortes binarios abruptos en muestras reducidas.

---

## 5. Matriz de Preguntas Experimentales y Respuestas Bibliográficas

| Fenómeno Experimental Observado | Pregunta Concreta | Referencia Clave | Justificación Teórica Demostrada |
| :--- | :--- | :--- | :--- |
| **Colapso de EBIC en $n=15$ ($100\%$ vacías)** | ¿Por qué EBIC descarta aristas reales? | Foygel & Drton (2010); Chen & Chen (2008) | Penalización combinatoria $4\gamma\|E\|\log(p)$ domina la ganancia marginal de verosimilitud en $n$ ultra-pequeño. |
| **Inutilidad de StARS en $p=6$ (F1 = 0.000)** | ¿Por qué StARS se congela en grafo vacío? | Liu, Roeder & Wasserman (2010) | En $p=6$, $\binom{6}{2}=15$. Una sola arista inestable aporta $\xi=0.033$; dos aportan $0.067 > \beta=0.05$. La monotonización bloquea en $\lambda_{\max}$. |
| **Saturación de Stability ($\text{densidad} = 1.0$)** | ¿Por qué $\pi_{\text{thr}}=0.75$ retiene todo? | Meinshausen & Bühlmann (2010) | Explorar hasta $\lambda_{\min}=0.01$ viola el supuesto de esparsidad media $q \ll \binom{p}{2}$; la cota PFER se anula matemáticamente. |
| **Oráculo vs. Algoritmos Autónomos** | ¿Hay señal en el camino de regularización? | Friedman et al. (2008); EXP-024 | Sí: el Oráculo alcanza F1 = 0.60 a 0.65. La información existe en el camino, pero los criterios autónomos no pueden seleccionarla sin supervisión. |
| **Diferencia entre $p=6$ y $p=11$** | ¿Por qué $p=11$ mitiga el colapso de StARS? | Liu et al. (2010); Zhao et al. (2012) | En $p=11$, $\binom{11}{2}=55$. Cada arista aporta $0.5/55 \approx 0.009$, permitiendo promediar variabilidad continua sin saltos discretos abruptos. |
