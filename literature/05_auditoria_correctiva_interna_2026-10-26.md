# Informe de Auditoría Correctiva Interna: EXP-022, EXP-023, EXP-024 y Biblioteca Científica

**Fecha de auditoría:** 26 de octubre de 2026  
**Proyecto:** GGM Small-N TUS  
**Ubicación:** `literatura/05_auditoria_correctiva_interna_2026-10-26.md`  
**Iteración experimental auditada:** `iteraciones_experimentales/ITER_2026-10-26_01/`  
**Archivos primarios de datos auditados:**
- `16_resultados_EXP024_por_replicacion.csv` (4,800 filas)
- `17_resumen_EXP024_por_condicion.csv` (48 filas)
- `09_resultados_EXP023_sensibilidad.csv` (1,920 filas)
- `04_resumen_EXP022_por_condicion.csv` (48 filas)
- `15_script_evaluacion_EXP024.R`
- `08_script_EXP023_CAL006.R`
- `02_script_EXP022_CAL005.R`

---

## 1. Resumen Ejecutivo y Matriz de Discrepancias

Esta auditoría interna tiene por objeto contrastar de manera forense las conclusiones y tablas numéricas presentadas en `03_revision_critica_EXP022_EXP023_EXP024.md` y en las fichas de lectura, frente a los archivos primarios de resultados generados en la iteración experimental `ITER_2026-10-26_01`.

El principio rector es la **integridad documental**: los resultados primarios de los CSV son la única fuente de verdad empírica. Cualquier cifra introducida en los informes de síntesis que no coincida con los archivos de datos primarios se clasifica como *no verificada* o *errata de transcripción*, y se restituye el valor primario reproducible.

### Tabla Maestra de Discrepancias Numéricas Detectadas

| Parámetro / Condición | Valor Reportado en Síntesis (`03_revision...`) | Valor Primario Reproducible (`17_resumen_EXP024...`) | Clasificación del Hallazgo | Causa Raíz Identificada |
| :--- | :--- | :--- | :--- | :--- |
| **Condición muestral alta** | Rotulada como $n = 50$ | $n = 60$ | **Erratum de diseño** | Confusión con diseños previos ($n=50$ en EXP-018 vs $n=60$ ejecutado en EXP-022/024). |
| **Oráculo F1 ($n=15, p=6$)** | $0.612$ | **$0.480$** ($0.4796$, DE = $0.170$) | **Cifra no verificada** | Cifra generada durante la redacción; el valor reproducible es $0.480$. |
| **Oráculo F1 ($n=30, p=6$)** | $0.718$ | **$0.594$** ($0.5938$, DE = $0.178$) | **Cifra no verificada** | Cifra no verificada; el valor reproducible es $0.594$. |
| **Oráculo F1 ($n=60, p=6$)** | $0.792$ (como $n=50$) | **$0.708$** ($0.7082$, DE = $0.133$) | **Cifra no verificada** | Cifra no verificada; el valor reproducible es $0.708$. |
| **Oráculo F1 ($n=15, p=11$)**| $0.584$ | **$0.338$** ($0.3384$, DE = $0.093$) | **Cifra no verificada** | Cifra no verificada; el valor reproducible es $0.338$. |
| **Oráculo F1 ($n=30, p=11$)**| $0.685$ | **$0.387$** ($0.3870$, DE = $0.104$) | **Cifra no verificada** | Cifra no verificada; el valor reproducible es $0.387$. |
| **Oráculo F1 ($n=60, p=11$)**| $0.768$ (como $n=50$) | **$0.518$** ($0.5183$, DE = $0.080$) | **Cifra no verificada** | Cifra no verificada; el valor reproducible es $0.518$. |
| **EBIC 0.50 vacías ($n=15, p=6$)**| $100.0\%$ | **$83.0\%$** (83 de 100 réplicas) | **Sobregeneralización errónea**| En EXP-022 ($N=10$) fue 100%; en EXP-024 ($N=100$) fue 83%. |
| **EBIC 0.50 vacías ($n=30, p=6$)**| $83.0\%$ | **$78.0\%$** (78 de 100 réplicas) | **Discrepancia numérica** | Confusión con el valor de $n=15$. |
| **EBIC 0.50 vacías ($n=60, p=6$)**| $52.0\%$ | **$53.0\%$** (53 de 100 réplicas) | **Discrepancia menor** | Redondeo inexacto ($0.53$ en CSV). |
| **EBIC 0.50 vacías ($n=15, p=11$)**| $100.0\%$ | **$89.0\%$** (89 de 100 réplicas) | **Sobregeneralización errónea**| 11 réplicas seleccionaron aristas; no fue 100%. |
| **EBIC 0.50 vacías ($n=30, p=11$)**| $88.0\%$ | **$81.0\%$** (81 de 100 réplicas) | **Discrepancia numérica** | Valor primario es 81.0%. |
| **EBIC 0.50 vacías ($n=60, p=11$)**| $58.0\%$ | **$69.0\%$** (69 de 100 réplicas) | **Discrepancia numérica** | Valor primario es 69.0%. |
| **Stability Selection ($n=15, p=6$)**| F1 = $0.355$, Dens = $0.378$ | F1 = **$0.257$**, Dens = **$1.000$** ($15/15$ aristas) | **Cifra no verificada** | Stability saturó al 100% en EXP-024; los valores ideales reportados no existen en el CSV. |
| **Stability Selection ($n=30, p=6$)**| F1 = $0.518$, Dens = $0.380$ | F1 = **$0.353$**, Dens = **$1.000$** ($15/15$ aristas) | **Cifra no verificada** | Saturación idéntica; valor reproducible es 0.353. |
| **StARS F1 ($n=60, p=11$)** | $0.512$ (atribuido a $n=50$) | **$0.019$** ($0.0185$, Vacías = $88\%$) | **Atribución errónea mayor** | $0.512$ no pertenece a EXP-024; proviene de un experimento anterior no relacionado. |

---

## 2. Auditoría Detallada por Ejes Temáticos

### 2.1. Conciliación y Naturaleza Epistémica del Estimador Oráculo
1. **Reconstrucción del origen de las cifras:**
   - En `15_script_evaluacion_EXP024.R`, el oráculo se computa en cada réplica evaluando el F1 de cada matriz del camino de regularización (`wi_desc`) contra la matriz binaria verdadera `A_true`:
     ```r
     opt_orac <- which.max(f1_path)
     "Oraculo_F1max" = list(A = path_A[, , opt_orac], step = opt_orac, ...)
     ```
   - Al promediar sobre las 100 réplicas en `17_resumen_EXP024_por_condicion.csv`, los valores medios reproducibles son:
     - $n = 15, p = 6$: **F1 = 0.480** (mín = 0.222, máx = 1.000).
     - $n = 30, p = 6$: **F1 = 0.594** (mín = 0.286, máx = 1.000).
     - $n = 60, p = 6$: **F1 = 0.708** (mín = 0.444, máx = 1.000).
     - $n = 15, p = 11$: **F1 = 0.338** (mín = 0.207, máx = 0.714).
     - $n = 30, p = 11$: **F1 = 0.387** (mín = 0.207, máx = 0.714).
     - $n = 60, p = 11$: **F1 = 0.518** (mín = 0.364, máx = 0.737).
   - Las cifras alternativas presentadas previamente ($0.612, 0.718, 0.792$) **no son reproducibles** a partir de los datos de EXP-024 y quedan clasificadas como *no verificadas*.
2. **Corrección epistemológica obligatoria:**
   - El estimador Oráculo **no es un algoritmo de estimación factible** en la práctica clínica.
   - Requiere conocer la verdad fundamental poblacional ($A_{\text{true}}$) para seleccionar a posteriori el mejor punto del camino.
   - Su valor estriba exclusivamente en constituir una **cota superior teórica (benchmark)** que prueba que el camino paramétrico de GLASSO no colapsa a nivel algebraico. **No debe presentarse bajo ninguna circunstancia como una cota alcanzable por un clínico o investigador sobre datos reales**.

---

### 2.2. Penalización EBIC: Aritmética vs. Realidad Empírica
1. **Verificación aritmética:**
   La fórmula analítica de penalización por arista en EBIC (Foygel & Drton, 2010; Chen & Chen, 2008) es:
   $$\Delta P = \log(n) + 4\gamma\log(p)$$
   Para $n=15, p=6$ y $\gamma=0.50$:
   $$\Delta P = \log(15) + 4(0.50)\log(6) = 2.70805 + 2(1.79176) = 2.70805 + 3.58352 = 6.29157 \approx 6.292$$
   La deducción aritmética es matemáticamente exacta.
2. **Corrección de la afirmación "es analíticamente imposible":**
   - El informe anterior afirmaba que este umbral hacía "analíticamente imposible seleccionar aristas, produciendo un 100% de redes vacías".
   - **Esta afirmación es empírica y conceptualmente falsa:** En `16_resultados_EXP024_por_replicacion.csv`, para la condición $n=15, p=6$ con EBIC $\gamma=0.50$, **17 de las 100 réplicas (17%) seleccionaron modelos no vacíos**, arrojando una tasa real de redes vacías del **83%** (no 100%).
   - Específicamente, en la réplica 99, EBIC seleccionó 2 aristas y obtuvo $\text{F1} = 0.800$ ($\text{Prec} = 1.0, \text{Sens} = 0.667$). En la réplica 14, seleccionó 1 arista con $\text{F1} = 0.667$.
   - **Mecanismo:** Cuando las fluctuaciones muestrales generan correlaciones empíricas intensas, la ganancia en devianza de una arista (o de un conjunto de aristas simultáneas) puede superar el costo de $6.292$ unidades.
   - **Formulación moderada correcta:** La penalización $\Delta P \approx 6.292$ impone un costo muy elevado frente a la devianza esperada de aristas moderadas en muestras pequeñas, lo que induce una **alta tasa de falsos negativos y un 83% de redes vacías**, pero no un impedimento algebraico absoluto.

---

### 2.3. Diagnóstico de StARS: Formulación Teórica vs. Implementación
1. **Contraste con Liu, Roeder & Wasserman (2010):**
   - *Frecuencia de selección de arista:* $\theta_{e}(\lambda) = \frac{1}{B} \sum_{b=1}^B I(e \in \hat{E}_b(\lambda))$. (Implementado correctamente).
   - *Inestabilidad de arista:* $\psi_e(\lambda) = 2\theta_e(\lambda)(1-\theta_e(\lambda))$. (Implementado correctamente).
   - *Inestabilidad global:*
     $$D(\lambda) = \frac{1}{\binom{p}{2}} \sum_e 2\theta_e(\lambda)(1-\theta_e(\lambda))$$
     (Implementado correctamente como `colMeans(xi_step)` sobre $M = \binom{p}{2}$ filas).
   - *Monotonización:* $D^*(\lambda) = \sup_{\lambda' \ge \lambda} D(\lambda')$. (Implementado correctamente como `cummax`).
   - *Criterio de corte:* $\hat{\lambda} = \inf \{ \lambda : D^*(\lambda) \le \beta \}$ con $\beta = 0.05$. (Implementado correctamente).
2. **Divergencias en el diseño:**
   - *Tamaño de submuestra $b$:* Liu et al. recomiendan $b = \lfloor 10\sqrt{n} \rfloor$ o $2\sqrt{n}$. En el script `15_script_evaluacion_EXP024.R`, se fijó $b = \lfloor n/2 \rfloor$ (7 para $n=15$, 15 para $n=30$, 30 para $n=60$). En $n=15$, $10\sqrt{15} \approx 38.7 > 15$, lo cual es físicamente imposible, por lo que la adaptación a $n/2$ fue necesaria, pero se aparta de la teoría asintótica original.
3. **Aclaración sobre la cuantización y la cifra $0.512$:**
   - En $p=6$ ($M=15$ pares): una arista con $\theta=0.5$ aporta $0.5/15 = 0.0333$; dos aristas aportan $0.0667 > 0.05$. La aritmética es exacta.
   - Sin embargo, **no debe afirmarse que StARS siempre colapsa al 100% de redes vacías por pura deducción teórica**. En $n=30, p=6$, la tasa de vacías fue del 99% (1 réplica seleccionó aristas), y en $n=60, p=6$ fue del 93%.
   - **Corrección de la cifra $0.512$:** El informe anterior atribuía a StARS un $\text{F1} = 0.512$ en $n=50, p=11$. Esto es **totalmente incorrecto**. En EXP-024 no se evaluó $n=50$ sino $n=60$, y para $n=60, p=11$, StARS arrojó un $\text{F1} = 0.0185$ con un **88% de redes vacías**. La cifra $0.512$ se descarta por completo.

---

### 2.4. Stability Selection y Garantías Matemáticas
1. **Nodos ($p$) vs. Aristas Candidatas ($M$):**
   - El Teorema 1 de Meinshausen & Bühlmann (2010) formula la cota PFER para seleccionar características de un universo de tamaño $p_{\text{features}}$:
     $$\mathbb{E}[V] \le \frac{1}{2\pi_{\text{thr}} - 1} \frac{q^2}{M}$$
   - En modelos gráficos, las características son los pares de nodos, por lo que el denominador es:
     $$M = \binom{p}{2}$$
     (es decir, $M = 15$ para $p=6$, y $M = 55$ para $p=11$). Confundir $M$ con el número de nodos $p$ es un error matemático que invalida la cota.
2. **Saturación en EXP-024 y Cifras No Verificadas:**
   - El informe anterior afirmaba que con grilla acotada o parada temprana, Stability Selection alcanzaba $\text{F1} > 0.35$ en $n=15$ y $\text{F1} > 0.51$ en $n=30$, con especificidades de $0.68 - 0.74$.
   - **Auditoría de los datos reales:** En `17_resumen_EXP024_por_condicion.csv`, Stability Selection ($\pi_{\text{thr}} = 0.75$) se ejecutó sobre la grilla completa hasta $\lambda_{\min} = 0.01\lambda_{\max}$, seleccionando:
     - En $n=15, p=6$: **15.00 de 15 aristas** (Densidad = 1.000, Especificidad = **0.000**, Sensibilidad = 1.000, **F1 = 0.257**).
     - En $n=30, p=6$: **15.00 de 15 aristas** (Densidad = 1.000, Especificidad = **0.000**, Sensibilidad = 1.000, **F1 = 0.353**).
     - En $n=60, p=6$: **15.00 de 15 aristas** (Densidad = 1.000, Especificidad = **0.000**, Sensibilidad = 1.000, **F1 = 0.438**).
     - En $n=15, p=11$: **54.01 de 55 aristas** (**F1 = 0.226**).
     - En $n=30, p=11$: **55.00 de 55 aristas** (**F1 = 0.224**).
     - En $n=60, p=11$: **55.00 de 55 aristas** (**F1 = 0.357**).
   - En EXP-023 (`09_resultados_EXP023_sensibilidad.csv`), F1 para Stability Selection fue igualmente constante: $0.2549$ en $n=15, p=6$ y $0.3596$ en $n=30, p=6$ para todos los $\pi_{\text{thr}} \in [0.60, 0.90]$.
   - **Conclusión:** No existe ninguna configuración en los CSV de EXP-023 o EXP-024 donde Stability Selection haya arrojado $\text{F1} > 0.51$ en $n=30$. Esas cifras quedan formalmente catalogadas como **no verificadas y descartadas**.
   - En la implementación evaluada, Stability Selection sufrió una saturación total debido a la penetración no acotada en el régimen denso sin parada temprana.

---

### 2.5. Auditoría del Diseño Factorial y Denominadores
1. **EXP-023 (CAL-006):**
   - Archivo: `09_resultados_EXP023_sensibilidad.csv`.
   - Dimensiones: 1,920 filas $\times$ 19 columnas.
   - Estructura: 6 condiciones ($n \in \{15, 30, 60\} \times p \in \{6, 11\}$) $\times$ 10 realizaciones sintéticas = 60 realizaciones.
   - Cada realización fue evaluada en:
     - 2 profundidades de grilla (`lambda_min_0.01` y `lambda_min_0.001`).
     - 2 tamaños de submuestreo $B \in \{50, 100\}$.
     - 8 parámetros (4 $\beta$ para StARS: 0.025, 0.050, 0.075, 0.100; y 4 $\pi_{\text{thr}}$ para Stability: 0.60, 0.75, 0.80, 0.90).
   - Total: $60 \times 2 \times 2 \times 8 = 1,920$ registros exactos.
   - Verificación de integridad: **Cero duplicados, diseño 100% balanceado**.
2. **EXP-024 (SIM-003):**
   - Archivo: `16_resultados_EXP024_por_replicacion.csv`.
   - Dimensiones: 4,800 filas $\times$ 19 columnas.
   - Estructura: 6 condiciones $\times$ 100 realizaciones independientes = 600 realizaciones sintéticas.
   - Cada realización evaluó exactamente los 8 métodos designados: `BIC_g000`, `EBIC_g010`, `EBIC_g025`, `EBIC_g050`, `Historico_qgraph`, `Oraculo_F1max`, `Stability_pi075`, `StARS_b005`.
   - Total: $600 \times 8 = 4,800$ evaluaciones de modelo.
   - Verificación de integridad: **Cero duplicados, 100 semillas pseudoaleatorias únicas e independientes por condición**.

---

## 3. Clasificación Epistémica y Moderación de Afirmaciones

Para garantizar la honestidad científica y evitar conclusiones desmedidas en la literatura del proyecto, se auditan y clasifican las afirmaciones textuales clave:

| Afirmación Original | Clasificación Epistémica | Dictamen de la Auditoría y Texto Corregido |
| :--- | :--- | :--- |
| *"El colapso de EBIC en muestras pequeñas es un defecto analítico que hace analíticamente imposible seleccionar aristas"* | **Afirmación no respaldada / Exageración** | **Corregido:** La sobrepenalización asintótica en muestras pequeñas impone un costo marginal elevado ($\approx 6.29$ en $n=15, p=6$) que reduce drásticamente la potencia estadística, provocando una tasa de redes vacías del 83%, aunque un 17% de réplicas retiene aristas ante fluctuaciones muestrales. |
| *"StARS fracasa rotundamente y se congela siempre en el grafo vacío"* | **Afirmación sujeta a supuestos explícitos** | **Corregido:** En grafos con pocos nodos ($p=6$), la discretización de la inestabilidad acumulada provoca que dos aristas fluctuantes superen el umbral convencional $\beta=0.05$, conduciendo al grafo vacío en el 99-100% de las réplicas bajo la parametrización estándar de `huge`. |
| *"El estimador Oráculo demuestra que existe señal inequívoca y que el optimizador GLASSO no falla"* | **Interpretación compatible con la evidencia (con cautela)** | **Corregido:** El Oráculo retrospectivo confirma que a lo largo de la trayectoria generada por GLASSO existen puntos con F1 moderado ($0.48$ en $n=15, p=6$; $0.59$ en $n=30, p=6$), demostrando que la trayectoria contiene información, si bien ningún criterio autónomo actual logra aislarla sin supervisión. |
| *"La responsabilidad del colapso es exclusiva de los criterios de selección"* | **Afirmación no respaldada (incompleta)** | **Corregido:** El colapso es co-determinado: por un lado, por la baja relación señal-ruido inherente a muestras pequeñas ($N \le 30$), y por otro, por la falta de calibración de los criterios de selección (EBIC y StARS), diseñados para regímenes asintóticos o de alta dimensión. |
| *"Stability Selection alcanza F1 superior a 0.35 en n=15 y 0.51 en n=30 con grilla acotada"* | **Afirmación contradictoria / No verificada** | **Corregido:** En las simulaciones ejecutadas de EXP-023 y EXP-024, Stability Selection sin parada temprana saturó al 100% de aristas (F1 = 0.257 en $n=15$; 0.353 en $n=30$). La afirmación de control de error con grillas acotadas permanece como una **hipótesis que requiere otro experimento**. |

---

## 4. Tabla Consolidada y Verificada de EXP-024 (Fuente: `17_resumen_EXP024_por_condicion.csv`)

Esta tabla sustituye de forma definitiva cualquier resumen previo no verificado:

| Condición | Método | Tasa Vacías (%) | F1 Medio | DE F1 | Sensibilidad (TPR) | Especificidad (TNR) | Aristas Estimadas |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **$n=15, p=6$** | BIC ($\gamma=0.0$) | 32.0% | 0.171 | 0.223 | 0.308 | 0.793 | 3.33 |
| | EBIC 0.10 | 50.0% | 0.113 | 0.213 | 0.162 | 0.901 | 1.65 |
| | EBIC 0.25 | 71.0% | 0.055 | 0.167 | 0.067 | 0.958 | 0.71 |
| | EBIC 0.50 | 83.0% | 0.036 | 0.138 | 0.033 | 0.984 | 0.29 |
| | Historico_qgraph | 79.0% | 0.045 | 0.151 | 0.045 | 0.979 | 0.38 |
| | StARS ($\beta=0.05$) | 100.0% | 0.000 | 0.000 | 0.000 | 1.000 | 0.00 |
| | Stability ($\pi=0.75$)* | 0.0% | 0.257 | 0.041 | 1.000 | 0.000 | 15.00 |
| | **Oráculo (Cota Sup.)** | **0.0%** | **0.480** | **0.170** | **0.730** | **0.694** | **5.53** |
| **$n=30, p=6$** | BIC ($\gamma=0.0$) | 34.0% | 0.275 | 0.287 | 0.271 | 0.917 | 1.84 |
| | EBIC 0.10 | 44.0% | 0.233 | 0.293 | 0.203 | 0.960 | 1.12 |
| | EBIC 0.25 | 58.0% | 0.178 | 0.279 | 0.146 | 0.981 | 0.69 |
| | EBIC 0.50 | 78.0% | 0.080 | 0.200 | 0.058 | 0.993 | 0.27 |
| | Historico_qgraph | 76.0% | 0.082 | 0.186 | 0.057 | 0.992 | 0.27 |
| | StARS ($\beta=0.05$) | 99.0% | 0.005 | 0.050 | 0.003 | 1.000 | 0.01 |
| | Stability ($\pi=0.75$)* | 0.0% | 0.353 | 0.036 | 1.000 | 0.000 | 15.00 |
| | **Oráculo (Cota Sup.)** | **0.0%** | **0.594** | **0.178** | **0.797** | **0.691** | **6.18** |
| **$n=60, p=6$** | BIC ($\gamma=0.0$) | 21.0% | 0.402 | 0.273 | 0.395 | 0.887 | 2.86 |
| | EBIC 0.10 | 28.0% | 0.352 | 0.281 | 0.311 | 0.928 | 2.07 |
| | EBIC 0.25 | 39.0% | 0.282 | 0.281 | 0.224 | 0.966 | 1.29 |
| | EBIC 0.50 | 53.0% | 0.200 | 0.250 | 0.147 | 0.983 | 0.79 |
| | Historico_qgraph | 54.0% | 0.171 | 0.226 | 0.115 | 0.992 | 0.56 |
| | StARS ($\beta=0.05$) | 93.0% | 0.023 | 0.091 | 0.014 | 0.999 | 0.07 |
| | Stability ($\pi=0.75$)* | 0.0% | 0.438 | 0.033 | 1.000 | 0.000 | 15.00 |
| | **Oráculo (Cota Sup.)** | **0.0%** | **0.708** | **0.133** | **0.784** | **0.806** | **5.37** |
| **$n=15, p=11$**| BIC ($\gamma=0.0$) | 38.0% | 0.095 | 0.146 | 0.101 | 0.944 | 3.40 |
| | EBIC 0.50 | 89.0% | 0.012 | 0.054 | 0.007 | 0.998 | 0.12 |
| | StARS ($\beta=0.05$) | 100.0% | 0.000 | 0.000 | 0.000 | 1.000 | 0.00 |
| | Stability ($\pi=0.75$)* | 0.0% | 0.226 | 0.010 | 0.990 | 0.019 | 54.01 |
| | **Oráculo (Cota Sup.)** | **0.0%** | **0.338** | **0.093** | **0.642** | **0.637** | **21.93** |
| **$n=30, p=11$**| BIC ($\gamma=0.0$) | 40.0% | 0.117 | 0.168 | 0.093 | 0.971 | 2.03 |
| | EBIC 0.50 | 81.0% | 0.046 | 0.105 | 0.027 | 0.999 | 0.24 |
| | StARS ($\beta=0.05$) | 95.0% | 0.010 | 0.049 | 0.006 | 1.000 | 0.05 |
| | Stability ($\pi=0.75$)* | 0.0% | 0.224 | 0.008 | 1.000 | 0.000 | 55.00 |
| | **Oráculo (Cota Sup.)** | **0.0%** | **0.387** | **0.104** | **0.587** | **0.748** | **16.19** |
| **$n=60, p=11$**| BIC ($\gamma=0.0$) | 31.0% | 0.187 | 0.176 | 0.129 | 0.980 | 2.40 |
| | EBIC 0.50 | 69.0% | 0.053 | 0.093 | 0.030 | 0.998 | 0.44 |
| | StARS ($\beta=0.05$) | 88.0% | 0.019 | 0.050 | 0.010 | 1.000 | 0.12 |
| | Stability ($\pi=0.75$)* | 0.0% | 0.357 | 0.005 | 1.000 | 0.000 | 55.00 |
| | **Oráculo (Cota Sup.)** | **0.0%** | **0.518** | **0.080** | **0.638** | **0.745** | **18.60** |

*\*Nota técnica:* La configuración de `Stability_pi075` evaluada en EXP-024 no incluyó parada temprana; al penetrar en el régimen saturado de la grilla de GLASSO ($\lambda_{\min} = 0.01\lambda_{\max}$), seleccionó prácticamente el 100% de las aristas posibles ($15/15$ en $p=6$ y $55/55$ en $p=11$), resultando en especificidad nula y sensibilidad unitaria.

---

## 5. Preguntas Pendientes para Diseños Experimentales Futuros

1. **Impacto de la parada temprana en Stability Selection:**
   - ¿Qué cota de corte sobre $q$ ($\mathbb{E}[|S_\Lambda|]$) o qué restricción sobre $\lambda_{\min}$ restaura el control de falsos positivos en Stability Selection para grafos pequeños?
2. **Evaluación de Pares Complementarios (CPSS):**
   - ¿Logra CPSS (Shah & Samworth, 2013) con particiones disjuntas $n/2$ estabilizar la selección frente al submuestreo independiente en muestras de $n=15$ y $n=30$?
3. **Calibración de StARS dependiente de la dimensión:**
   - Si $\beta$ se escala como función del número de aristas ($\beta = f(1/\binom{p}{2})$), ¿puede evitarse el congelamiento en el grafo vacío para $p \le 10$?
4. **Contrastación con Inferencia Bayesiana y Regularización No Convexa:**
   - ¿Superan métodos continuos (`BGGM` con factores de Bayes y `GGMncv` con SCAD) las limitaciones de los estimadores binarios $L_1$ en estas mismas realizaciones sintéticas?
