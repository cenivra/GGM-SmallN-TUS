# Ficha de Lectura 02: Liu, Roeder & Wasserman (2010)

## 1. Identificación y Metadatos
- **ID:** `LIU2010`
- **Autores:** Han Liu, Kathryn Roeder & Larry Wasserman
- **Año:** 2010
- **Título:** *Stability Approach to Regularization Selection (StARS) for High Dimensional Graphical Models*
- **Publicación:** *Advances in Neural Information Processing Systems 23 (NeurIPS 2010)*, pp. 1432–1440
- **Enlace oficial:** https://arxiv.org/abs/1006.3316
- **Tipo de documento:** Artículo en actas de conferencia revisada por pares
- **Disponibilidad local:** `articulos/03_StARS/Liu_Roeder_Wasserman_2010_StARS.pdf`
- **Integridad SHA-256:** `85ecf33555f2700b9491b2f32baa0e160923d2fb09dc16b29c8b80196e725457`
- **Prioridad:** Prioridad 0 (Crítica / Fundacional)

---

## 2. Objetivo Principal
Desarrollar un criterio no paramétrico y basado en datos para seleccionar el parámetro de regularización $\lambda$ en modelos gráficos no dirigidos de alta dimensión, basado en la premisa de que el grafo óptimo debe ser aquel que retenga la mayor densidad posible sin introducir inestabilidad en la estructura de aristas seleccionadas bajo submuestreo.

---

## 3. Formulación Matemática y Aportes Clave
1. **Definición de Inestabilidad de Arista y Grafo:**
   Para un conjunto de $N$ submuestras aleatorias de tamaño $b < n$:
   - Probabilidad empírica de selección de la arista $e$: $\hat{\theta}_e(\lambda) = \frac{1}{N} \sum_{k=1}^N \hat{A}_{e, k}(\lambda)$.
   - Inestabilidad de la arista: $\psi_e(\lambda) = 2 \hat{\theta}_e(\lambda) [1 - \hat{\theta}_e(\lambda)]$.
   - Inestabilidad global no ponderada:
     $$D(\lambda) = \frac{1}{\binom{p}{2}} \sum_{e} \psi_e(\lambda) = \frac{2}{p(p-1)} \sum_{e} 2 \hat{\theta}_e(\lambda) [1 - \hat{\theta}_e(\lambda)]$$
2. **Procedimiento de Cuasimonotonización:**
   Dado que cuando $\lambda \to 0$ el grafo se satura determinísticamente y la inestabilidad vuelve a colapsar a cero, se define la cota superior monótona:
   $$D^*(\lambda) = \sup_{\lambda' \ge \lambda} D(\lambda')$$
3. **Regla de Selección:**
   Se selecciona el $\lambda$ más pequeño (modelo más denso) cuya inestabilidad acumulada no supere un umbral prefijado $\beta$ (por defecto $\beta = 0.05$):
   $$\hat{\lambda}_{\text{StARS}} = \inf \{ \lambda : D^*(\lambda) \le \beta \}$$
4. **Propiedad de Consistencia Parcial:**
   Demuestra que StARS sobreselecciona aristas verdaderas con probabilidad tendiendo a 1 mientras acota la tasa de inclusión de falsas aristas, siempre que $p \to \infty$.

---

## 4. Supuestos Teóricos y Condiciones de Validez
- **Régimen de alta dimensión:** Concebido explícitamente para $p \gg n$, con cientos o miles de nodos ($p \sim 100 - 10,000$).
- **Tamaño de submuestreo adecuado:** Requiere $b = \lfloor 10\sqrt{n} \rfloor$ o $b = \lfloor 2\sqrt{n} \rfloor$ para garantizar que las submuestras sean asintóticamente informativas pero independientes. En $n=15$, $\lfloor 10\sqrt{15} \rfloor \approx 38 > n$, lo que obliga a usar submuestras de tamaño $b \in [10, 12]$, perdiendo la justificación asintótica.
- **Suavidad del promedio global:** Asume que $\binom{p}{2}$ es suficientemente grande para que la suma $\sum_e \psi_e(\lambda)$ se comporte como una función cuasi-continua suave de $\lambda$.

---

## 5. Preguntas de EXP-022, EXP-023 y EXP-024 que Resuelve
- **Explica la parálisis de StARS en $p=6$ (F1 = 0.000):** En $p=6$, hay únicamente 15 aristas posibles. La inestabilidad de una sola arista con $\theta=0.5$ aporta $0.5 / 15 \approx 0.0333$. La inestabilidad de dos aristas aporta $1.0 / 15 \approx 0.0667$. Como $0.0667 > \beta=0.05$, en cuanto dos aristas muestran variabilidad bootstrap, $D^*(\lambda)$ salta de inmediato por encima de $0.05$ y se congela allí. La regla de selección se retrae al grafo vacío en $\lambda_{\max}$, produciendo F1 = 0.000 en el 100% de los casos.
- **Explica por qué StARS se comporta distinto en $p=11$:** En $p=11$, hay 55 aristas. Cada arista aporta $0.5 / 55 \approx 0.0091$. Se requieren al menos 6 aristas simultáneamente inestables para superar $\beta=0.05$, lo que permite al algoritmo transicionar de forma más gradual que en $p=6$ (donde solo 2 aristas bastan para superar el umbral; véase auditoría detallada en `05_auditoria_correctiva_interna_2026-10-26.md`).

---

## 6. Qué Afirmaciones NO Sustenta (Límites Epistémicos)
- **NO es un método libre de escala:** No funciona adecuadamente en grafos pequeños ($p < 15$) con el parámetro estándar $\beta=0.05$.
- **NO garantiza control formal de falsos positivos (FDR o PFER):** StARS controla la inestabilidad de predicción del grafo, no la tasa de error por familia de hipótesis.
- **NO debe aplicarse ciegamente en psicometría:** Reemplazar EBIC por StARS en redes clínicas de 5 a 10 síntomas empeora el problema en lugar de solucionarlo si no se recalibra $\beta$ en función de $\binom{p}{2}$.
