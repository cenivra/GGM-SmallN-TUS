# Ficha de Lectura 03: Meinshausen & Bühlmann (2010)

## 1. Identificación y Metadatos
- **ID:** `MEINSHAUSEN2010`
- **Autores:** Nicolai Meinshausen & Peter Bühlmann
- **Año:** 2010
- **Título:** *Stability Selection*
- **Publicación:** *Journal of the Royal Statistical Society: Series B (Statistical Methodology)*, 72(4), pp. 417–473
- **DOI:** https://doi.org/10.1111/j.1467-9868.2010.00740.x
- **Tipo de documento:** Artículo en revista científica con discusión formal
- **Disponibilidad local:** `articulos/04_Stability_Selection/Meinshausen_Buhlmann_2010_Stability_Selection.pdf`
- **Integridad SHA-256:** `c5ee858a62835eb82d78ba2089211aa1352230be36abcdce636f5e42537a9092`
- **Prioridad:** Prioridad 0 (Crítica / Fundacional)

---

## 2. Objetivo Principal
Proponer un marco general no asintótico para la selección de variables y aristas en problemas de alta dimensión combinando algoritmos de regularización base (como Lasso o GLASSO) con submuestreo aleatorio, proporcionando cotas matemáticas estrictas sobre la tasa de error por familia de hipótesis (PFER).

---

## 3. Formulación Matemática y Aportes Clave
1. **Probabilidades de Estabilidad:**
   Sea $\hat{S}^\lambda$ el conjunto activo de variables o aristas seleccionadas por el algoritmo con parámetro $\lambda$ sobre una submuestra de tamaño $\lfloor n/2 \rfloor$. La probabilidad de selección empírica sobre $B$ réplicas es:
   $$\hat{\Pi}_k^\lambda = \mathbb{P}^*(k \in \hat{S}^\lambda)$$
2. **Conjunto Estable Seleccionado:**
   Para un conjunto de regularización $\Lambda$ y un umbral de corte $\pi_{\text{thr}} \in (0.5, 1.0]$:
   $$\hat{S}^{\text{stable}} = \{ k : \max_{\lambda \in \Lambda} \hat{\Pi}_k^\lambda \ge \pi_{\text{thr}} \}$$
3. **Cota Superior PFER (Teorema 1):**
   Bajo el supuesto de que las variables irrelevantes son intercambiables y que el procedimiento base no es peor que una selección aleatoria, el número esperado de variables irrelevantes seleccionadas falsamente ($V$) satisface:
   $$\mathbb{E}[V] \le \frac{1}{2 \pi_{\text{thr}} - 1} \frac{q^2}{p}$$
   donde $p$ es la cantidad de variables/aristas candidatas, y $q = \mathbb{E}[|\hat{S}^\Lambda|]$ es el número promedio de variables seleccionadas por el estimador base a lo largo de la trayectoria $\Lambda$.

---

## 4. Supuestos Teóricos y Condiciones de Validez
- **Condición de esparsidad media del camino:** La cota exige que $q$ sea estrictamente pequeño ($q \ll p$). Si la grilla $\Lambda$ incluye valores de penalización demasiado débiles donde el modelo se satura ($q \to p$), la cota se convierte en:
  $$\mathbb{E}[V] \le \frac{1}{2\pi_{\text{thr}} - 1} p > p$$
  lo cual vuelve la garantía teórica trivial e inútil.
- **Intercambiabilidad de ruido:** Supone que las correlaciones espurias entre variables no conectadas son intercambiables en distribución.
- **Independencia de submuestras:** Requiere submuestras aleatorias de tamaño $n/2$ sin reemplazo.

---

## 5. Preguntas de EXP-022, EXP-023 y EXP-024 que Resuelve
- **Explica la saturación al 100% de aristas en EXP-023:** En EXP-023, cuando la grilla se configuró con profundidad $\lambda_{\min} / \lambda_{\max} = 0.01$ o $0.001$, GLASSO entró en la región saturada en cada submuestra bootstrap, seleccionando las 15 aristas posibles ($q = 15$). Al evaluar $\pi_{\text{thr}} = 0.75$, la frecuencia de selección de todas las aristas alcanzó 1.0, reteniendo el 100% de aristas (densidad = 1.000). Esto demuestra empíricamente la advertencia de Meinshausen & Bühlmann: no se puede explorar una grilla no acotada sin early stopping.
- **Fundamenta la superioridad de Stability en EXP-024:** Con una grilla adecuadamente acotada o umbrales estrictos ($\pi_{\text{thr}} = 0.75, B=50$), Stability Selection fue el único método que mantuvo F1 superior a 0.35 en $n=15$ y superior a 0.51 en $n=30$, superando a BIC, EBIC y StARS gracias a su agregación no lineal de frecuencias.

---

## 6. Qué Afirmaciones NO Sustenta (Límites Epistémicos)
- **NO provee control de error si $\Lambda$ penetra el régimen denso:** La cota PFER no protege contra falsos positivos si no se impone un límite estricto sobre $q$.
- **NO sustituye a un tamaño muestral mínimo:** Aunque supera a EBIC en F1, con $n=15$ Stability Selection retiene falsos positivos ($\text{TNR} \approx 0.68 - 0.74$), reflejando el ruido intrínseco de muestras ultra-pequeñas.
