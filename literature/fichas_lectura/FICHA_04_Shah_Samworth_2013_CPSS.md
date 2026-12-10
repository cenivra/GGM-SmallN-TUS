# Ficha de Lectura 04: Shah & Samworth (2013)

## 1. Identificación y Metadatos
- **ID:** `SHAH2013`
- **Autores:** Rajen Dinesh Shah & Richard J. Samworth
- **Año:** 2013
- **Título:** *Variable selection with error control: another look at stability selection*
- **Publicación:** *Journal of the Royal Statistical Society: Series B (Statistical Methodology)*, 75(1), pp. 55–80
- **DOI:** https://doi.org/10.1111/j.1467-9868.2012.01034.x
- **Tipo de documento:** Artículo en revista científica con discusión formal
- **Disponibilidad local:** `articulos/04_Stability_Selection/Shah_Samworth_2013_Complementary_Pairs_Stability_Selection.pdf`
- **Integridad SHA-256:** `1d2139c2f3d93dbc47421b8de349a6770fa1b87c089e8bd20e20b6c8818516c5`
- **Prioridad:** Prioridad 1 (Metodológica / Refinamiento Teórico)

---

## 2. Objetivo Principal
Superar las limitaciones del esquema original de Stability Selection de Meinshausen & Bühlmann (2010), en particular la suposición restrictiva de intercambiabilidad de variables irrelevantes y la holgura excesiva de su cota de error, proponiendo el método de Selección de Estabilidad por Pares Complementarios (CPSS, *Complementary Pairs Stability Selection*).

---

## 3. Formulación Matemática y Aportes Clave
1. **Esquema de Pares Complementarios:**
   En cada réplica de remuestreo $b = 1, \dots, B$, se divide aleatoriamente el conjunto de índices $\{1, \dots, n\}$ en dos subconjuntos disjuntos complementarios de tamaño igual $A_b$ y $A_b^c = \{1, \dots, n\} \setminus A_b$, con $|A_b| = \lfloor n/2 \rfloor$.
   El estimador base se ejecuta simultáneamente en ambas mitades, calculando la frecuencia de selección combinada:
   $$\hat{\Pi}_k = \frac{1}{2B} \sum_{b=1}^B \left( \mathbb{I}_{\{k \in \hat{S}(A_b)\}} + \mathbb{I}_{\{k \in \hat{S}(A_b^c)\}} \right)$$
2. **Nuevas Cotas de Error bajo Distribuciones $r$-cóncavas:**
   Demuestra que bajo supuestos de forma mucho más débiles y realistas (unimodalidad o concavidad de la función de distribución de selección), la cota para el error PFER mejora sustancialmente:
   $$\mathbb{E}[V] \le \frac{1}{2\tau - 1} \frac{q^2}{p} \cdot C(r)$$
   donde $C(r) < 1$ es un factor de corrección que reduce la holgura en más del 50% respecto a la cota original.

---

## 4. Relevancia Directa para el Proyecto GGM Small-N TUS
- **Mitigación de varianza en muestras pequeñas:** En muestras pequeñas como $n=15$ o $n=30$, el submuestreo independiente tradicional puede dejar observaciones informativas fuera durante varias réplicas consecutivas por puro azar. El particionamiento complementario garantiza que cada observación de la muestra participe exactamente en cada par de estimaciones, maximizando la información extraída de los escasos datos disponibles.
- **Ruta de mejora para próximas iteraciones:** Proporciona el marco matemático exacto para reemplazar el remuestreo simple de EXP-023 por un módulo CPSS formal en el algoritmo del proyecto.
