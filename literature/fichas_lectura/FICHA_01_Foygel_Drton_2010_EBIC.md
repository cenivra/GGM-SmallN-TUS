# Ficha de Lectura 01: Foygel & Drton (2010)

## 1. Identificación y Metadatos
- **ID:** `FOYGEL2010`
- **Autores:** Rina Foygel & Mathias Drton
- **Año:** 2010
- **Título:** *Extended Bayesian Information Criteria for Gaussian Graphical Models*
- **Publicación:** *Advances in Neural Information Processing Systems 23 (NeurIPS 2010)*, pp. 604–612
- **Enlace oficial:** https://proceedings.neurips.cc/paper/2010/file/072b030ba126b2f4b2374f342be9ed44-Paper.pdf
- **Tipo de documento:** Artículo en actas de conferencia revisada por pares
- **Disponibilidad local:** `articulos/01_EBIC_BIC/Foygel_Drton_2010_EBIC_GGM.pdf`
- **Integridad SHA-256:** `10aecea6d6cc371c32018a1a41312a4583681e2992abcc6ef80e9733be268040`
- **Prioridad:** Prioridad 0 (Crítica / Fundacional)

---

## 2. Objetivo Principal
Extender el Criterio de Información Bayesiano Extendido (EBIC) —originalmente desarrollado por Chen & Chen (2008) para regresión lineal de alta dimensión— a la selección de estructuras de covarianza y precisión en Modelos Gráficos Gaussianos (GGMs), demostrando su consistencia asintótica de selección en regímenes donde la dimensión $p_n$ crece como una potencia del tamaño muestral $n$.

---

## 3. Formulación Matemática y Aportes Clave
1. **Definición de EBIC para GGMs:**
   $$\text{EBIC}_\gamma(E) = -2 \ell_n(\hat{K}_E) + |E| \log(n) + 4 \gamma |E| \log(p)$$
   donde:
   - $\ell_n(\hat{K}_E) = \frac{n}{2} [\log \det(\hat{K}_E) - \text{tr}(S \hat{K}_E) - p \log(2\pi)]$ es la log-verosimilitud evaluada en el estimador de máxima verosimilitud condicionado al soporte del grafo $E$.
   - $|E|$ es el número de aristas seleccionadas.
   - El término $|E| \log(n)$ corresponde a la penalización estándar de Schwarz (1978).
   - El término $4 \gamma |E| \log(p)$ proviene de asignar una distribución a priori uniforme sobre los modelos de igual cardinalidad, penalizando el tamaño combinatorio del espacio de grafos $\binom{\binom{p}{2}}{|E|}$.
2. **Teorema de Consistencia Asintótica (Teorema 1):**
   Bajo condiciones de esparsidad donde la dimensión crece como $p_n = O(n^\delta)$ con $\delta > 0$, el estimador EBIC identifica el grafo verdadero con probabilidad tendiendo a 1 cuando $n \to \infty$, siempre que el parámetro de penalización satisfaga:
   $$\gamma > 1 - \frac{1}{2\delta}$$
   Cuando $\delta = 1$ ($p \asymp n$), se requiere $\gamma > 0.50$ para consistencia estricta.

---

## 4. Supuestos Teóricos y Condiciones de Validez
- **Régimen asintótico estricto:** Demostrado bajo $n \to \infty$ y $p_n \to \infty$.
- **Esparsidad controlada:** El número máximo de vecinos por nodo (grado máximo $d$) debe satisfacer $d = O(1)$ o crecer a una tasa sublineal muy estricta respecto a $n$.
- **Valores propios acotados:** La matriz de precisión verdadera $K^*$ debe tener autovalores acotados lejos de cero e infinito: $0 < c_{\min} \le \lambda_{\min}(K^*) \le \lambda_{\max}(K^*) \le c_{\max} < \infty$.
- **Datos gaussianos:** Asume estricta distribución normal multivariada $\mathcal{N}_p(0, \Sigma)$.

---

## 5. Preguntas de EXP-022, EXP-023 y EXP-024 que Resuelve
- **Explica el colapso hacia redes vacías:** Proporciona la fórmula analítica del costo por arista. En $n=15, p=6$, con $\gamma=0.50$, el costo marginal es $\log(15) + 2\log(6) \approx 6.292$. La ganancia en log-verosimilitud aportada por correlaciones parciales moderadas en una muestra de 15 sujetos rara vez supera $2.5 - 3.5$. Por tanto, el criterio rechaza con altísima frecuencia la inclusión de aristas, explicando la elevada tasa de redes vacías observada empíricamente (100% en EXP-022 con $N=10$ y 83% en EXP-024 con $N=100$).
- **Distingue el rol de $\gamma$:** Muestra por qué reducir $\gamma$ de 0.50 a 0.10 o a 0.0 (BIC clásico) reduce el umbral de penalización de 6.292 a 3.425 y 2.708 respectivamente, permitiendo que la tasa de redes vacías caiga de 100% a 42% en EXP-024.

---

## 6. Qué Afirmaciones NO Sustenta (Límites Epistémicos)
- **NO respalda el uso de EBIC en $n \le 30$:** Foygel & Drton nunca validaron su método en muestras ultra-pequeñas; sus simulaciones numéricas parten de $n=100$.
- **NO afirma que una red vacía signifique independencia real:** La selección del grafo vacío indica que la muestra no tiene potencia suficiente para superar la penalización combinatoria impuesta por el criterio, no que los síntomas o variables sean independientes poblacionalmente.
- **NO respalda $\gamma=0.50$ como regla universal:** $\gamma=0.50$ fue diseñado para evitar falsos positivos en regímenes donde $p \approx n$; en situaciones con $p \ll n$ o $n$ muy pequeño, $\gamma=0.50$ sobrepenaliza masivamente.
