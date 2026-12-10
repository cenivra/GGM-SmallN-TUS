# PROTOCOLO EXP-026 (UHD-001) — Consenso estructural e incertidumbre por arista en el régimen ultra-small-n / high-dimensional

**Fecha de redacción:** 2026-11-26
**Iteración:** `ITER_2026-11-26_01`
**Código de serie:** `UHD-001` (Ultra-High-Dimensional)
**Estado:** PROSPECTIVO — protocolo pre-ejecución
**Experimentos previos que NO se tocan:** EXP-000 … EXP-025

---

## 0. Por qué este experimento es necesario (brecha que cubre)

Los experimentos previos no cubren el régimen que el manuscrito necesita. Específicamente:

| Experimento | n | p | p/n | Cubre n=10/15 con p≫n? |
|---|---|---|---|---|
| EXP-018 (SIM-002) | 15, 30, 60 | 6, 11 | 0.18 – 3.67 | **No** (p≤11) |
| EXP-022 (CAL-005) | 15, 30, 60 | 6, 11 | 0.18 – 3.67 | **No** |
| EXP-024 (SIM-003) | 15, 30, 60 | 6, 11 | 0.18 – 3.67 | **No** |
| EXP-025 (CAL-007) | 15, 20, 30, 50, 100 | **4, 6** | 0.08 – 25.0 | **No** (p≤6) |

**Ninguna condición de EXP-018…EXP-025 tiene simultáneamente n ≤ 15 y p > n.** EXP-025 tiene
el n pequeño pero con p ∈ {4, 6}; EXP-024 tiene el mayor p pero con p = 11 ≤ n en todas las celdas.
Por tanto la extrapolación al régimen p ≫ n **no está respaldada** por esos datos.

### 0.1 El hecho formal que define el régimen

Para un GGM gaussiano saturado con p variables, el número de parámetros libres es
$p(p+1)/2 + p$. La condición necesaria de identificabilidad de la verosimilitud no regularizada es

$$n - p - 1 > 0 .$$

Verificado numéricamente (probe `probe_timing.R`, 2026-11-26):

| n | p=20 | p=30 | p=50 | p=100 |
|---|---|---|---|---|
| 10 | −11 | −21 | −41 | −91 |
| 15 | −6 | −16 | −36 | −86 |
| 20 | −1 | −11 | −31 | −81 |
| 30 | **+9** | −1 | −21 | −71 |

Es decir: **todas las celdas del diseño propuesto (n∈{10,15} × p∈{20,30,50,100}) tienen
n − p − 1 < 0.** En esas celdas la matriz de covarianza muestral tiene rango ≤ n−1 < p, es
singular, y **el GGM no es identificable en el sentido clásico**. Esto no es un defecto del diseño:
es la definición del régimen que se estudia. Lo que se estima es un objeto regularizado, y la
pregunta metodológica es qué puede afirmarse sobre él.

Se incluye deliberadamente **n=30, p=20 (df = +9)** como **ancla de control positivo**: es la única
celda del grid con grados de libertad positivos para el modelo saturado, y permite comprobar que la
implementación recupera estructura cuando es identificable. Sin esa celda, un resultado negativo en
todo el grid sería ambiguo entre "el régimen no lo permite" y "la implementación está rota".

---

## 1. Pregunta científica

**Principal.** En el régimen n ∈ {10, 15}, p ≫ n, ¿qué información estructural sobre una red gráfica
gaussiana puede obtenerse, y cómo debe representarse la incertidumbre asociada, de modo que las
decisiones de selección no se interpreten como evidencia concluyente?

**Operacionalizada en tres preguntas respondibles:**

- **Q1 (Desempeño relativo).** ¿Cómo se ordenan los criterios convencionales (BIC, EBIC con γ variable,
  AIC, AICc, StARS, Stability Selection, qgraph) en términos de recuperación de aristas cuando
  p ≫ n, y ese orden coincide con el observado en EXP-025 (p ≤ 6) o se invierte?
- **Q2 (Separabilidad de la información por arista).** ¿Las tres componentes —inclusión, signo y
  magnitud— tienen el mismo comportamiento bajo perturbación muestralmente pequeña, o se disocian?
  Es decir: ¿hay aristas que se seleccionan de forma estable pero con signo inestable, o con magnitud
  cuyo intervalo cruza cero?
- **Q3 (Valor del consenso frente al mejor estimador único).** ¿La agregación multicriterio aporta
  información sobre la estructura que ningún criterio individual aporta, o es una manera más costosa
  de aproximarse al mejor criterio individual?

**Hipótesis pre-especificadas (direccionales, declaradas antes de ejecutar):**

- **H1.** En n ≤ 15 con p ≥ 20, la tasa de redes vacías de todos los criterios de información será
  ≥ 50%, y EBIC con γ≥0.25 será ≥ 90%. *Base: monotonía observada en EXP-024/025 con p menor.*
- **H2.** La especificidad será alta (> 0.95) y la sensibilidad baja (< 0.20) para todos los
  criterios de información: el régimen favorece el falso negativo, no el falso positivo.
  *Base: consistente con EXP-025 n=15.*
- **H3.** La concordancia entre criterios (Jaccard medio de los conjuntos de aristas) será < 0.30.
  *Predicción nueva, no medida antes.*
- **H4.** El signo condicional de las aristas retenidas será mucho más estable que su inclusión:
  la tasa de discordancia de signo entre submuestras será menor que la tasa de discordancia de
  inclusión. *Predicción nueva; es la que sostiene la propuesta de separar componentes.*
- **H5.** El consenso multicriterio **no** superará al mejor criterio individual en F1, pero
  identificará un conjunto de aristas "núcleo" con precisión más alta que cualquier criterio
  individual. *Predicción que, si falla, refuta la utilidad del consenso.*

**Criterio de falsación declarado:** si H4 y H5 fallan ambas, la propuesta de "consenso estructural
con separación de componentes" no se sostiene y el manuscrito debe reformularse como caracterización
negativa del régimen. **Esto se decide por los datos, no después.**

---

## 2. Diseño factorial

### 2.1 Factores

| Factor | Niveles | Justificación |
|---|---|---|
| $n$ | 10, 15, 30 | 10 y 15 son el objetivo; 30 es control positivo (df>0 con p=20) |
| $p$ | 20, 30, 50, 100 | Razones p/n de 0.67 a 10.0; p=100 es "muchas más variables que observaciones" |
| Densidad | 0.02, 0.05, 0.10 | Redes dispersas realistas (0.02·190 ≈ 4 aristas con p=20) |
| $|\rho|$ | 0.25, 0.40, 0.55 | Débil / moderado / fuerte; cubre el umbral analítico de EBIC |
| Topología | Erdős–Rényi, hub, comunidad | ER carece de estructura; hub y comunidad son las formas reales en psicopatología |
| Signos | mixto (±) | Fijo: 50% positivos, para poder medir error de signo |

**Celdas:** 3 (n) × 4 (p) × 3 (densidad) × 3 (|ρ|) × 3 (topología) = **324 condiciones**.

**Réplicas:** justificadas por precisión Monte Carlo, no por convención. Para una proporción $p$ con
$R$ réplicas, el error estándar Monte Carlo es $\sqrt{p(1-p)/R}$. Para $p=0.5$ y $R=100$, EE = 0.05
(±5 puntos porcentuales); para $R=200$, EE = 0.035. Se adopta:

- **R = 100** por celda en el grid completo (324 × 100 = **32,400 datasets**).
- Justificación: con R=100 el ancho del IC 95% para una tasa cercana a 0.5 es ±9.8 pp, suficiente
  para discriminar las diferencias de orden de magnitud que separan a los métodos (p. ej. 90% vs 50%).
  Para las celdas donde la diferencia esperada es menor (H5, consenso vs mejor criterio) se usan
  **R=200** en un subconjunto focal declarado (§2.3).

### 2.2 Generación de la matriz de precisión

Para cada celda: (1) se construye el grafo (topología, densidad); (2) se asignan pesos con signos
balanceados y magnitud $|\rho_{ij}|$ del nivel; (3) se forma $\Theta$ con diagonal dominante
($\theta_{ii} = \sum_j |\theta_{ij}| + \delta$, $\delta=0.5$) lo que garantiza definida positiva
**sin** intervención numérica (sin `nearPD`); (4) se verifica $\lambda_{\min}(\Sigma) > 0$ y se
registra el número de condición. Los datos se generan como $X \sim \mathcal{N}_p(0, \Sigma)$,
$\Sigma = \Theta^{-1}$.

**Emparejamiento:** la misma $\Theta$ verdadera se usa para todos los métodos dentro de una réplica
(varianza Monte Carlo cruzada = 0 entre criterios). Esta es la práctica ya establecida en EXP-025 y
se conserva.

### 2.3 Subconjunto focal (R=200)

Celdas donde se evalúa H3, H4 y H5 con mayor precisión: n ∈ {10, 15} × p ∈ {20, 50} × densidad 0.05
× |ρ| ∈ {0.25, 0.40} × topología {ER, hub} = **16 condiciones × 200 réplicas = 3,200 datasets**.

**Total: 32,400 + 3,200 = 35,600 datasets.** A ~0.05–7 s por camino completo (medido), el coste
estimado es de horas, no días, y se ejecutará por bloques.

---

## 3. Métodos evaluados

Se incluyen solo los que son técnicamente aplicables y se declaran sus condiciones:

| Método | Implementación | Condición / limitación declarada |
|---|---|---|
| BIC (γ=0) | GLASSO path + criterio propio | Criterio asintótico; se evalúa aunque no sea válido aquí, para caracterizar su fallo |
| EBIC γ∈{0.10,0.25,0.50} | idem | Penalización $k\log n + 4\gamma|E|\log p$ |
| AIC | idem | $2k$ fijo, $k=p+|E|$ |
| AICc | idem | Solo evaluable si $n-k-1>0$; en este grid casi nunca lo es → se registra como no evaluable |
| StARS | adaptado, $b=\lfloor n/2 \rfloor$ | **La adaptación NO es el procedimiento original** (Liu et al. requieren $b=10\sqrt n$, imposible con n=10) |
| Stability Selection | π_thr ∈ {0.60, 0.75, 0.90} | Garantías PFER **no aplican** con caminos no acotados |
| qgraph::EBICglasso | γ=0.50, threshold=TRUE | Umbral interno opera sobre precisión, no sobre correlación parcial |
| Oráculo $F_1^{\max}$ | retrospectivo | **NO es desplegable**; cota superior diagnóstica |
| **Consenso multicriterio (propuesto)** | ver §4 | Nuevo; requiere validación |

**Advertencias heredadas que se aplican estrictamente:**
`threshold=TRUE` de qgraph poda sobre la matriz de precisión; la frecuencia de selección no es PPI;
las garantías de Stability Selection dependen de supuestos que no se cumplen aquí; StARS adaptado ≠
StARS original.

---

## 4. Propuestas metodológicas originales a evaluar

### 4.1 Propuesta A — Perfil de estabilidad por arista (Edge Stability Profile, ESP)

En lugar de una matriz binaria, cada arista recibe un vector de tres componentes medibles:

$$\mathrm{ESP}_{ij} = \big(\hat\pi_{ij},\; \hat\kappa_{ij},\; \hat\mu_{ij}\big)$$

- $\hat\pi_{ij}$ = frecuencia de inclusión bajo $B$ submuestras (persistencia);
- $\hat\kappa_{ij}$ = consistencia de signo = $\max\!\big(\hat\pi^+_{ij}, \hat\pi^-_{ij}\big)$;
- $\hat\mu_{ij}$ = mediana de la magnitud estimada condicional a inclusión.

La clave: $(\hat\pi,\hat\kappa)$ **no** se colapsan en un escalar. Una arista con $\hat\pi=0.9$ pero
$\hat\kappa=0.55$ es estructuralmente distinta de una con ambas en 0.9, y ningún promedio las
distingue.

### 4.2 Propuesta B — Consenso por intersección núcleo (Core Intersection Consensus, CIC)

Dado el conjunto de criterios $C$, se define el **núcleo** como las aristas seleccionadas por al menos
$q$ criterios en al menos $\tau$ de las réplicas bootstrap:

$$\mathcal{K}(q,\tau) = \Big\{ (i,j) : \sum_{c \in C} \mathbb{1}\big[\hat\pi^{(c)}_{ij} \ge \tau\big] \ge q \Big\}$$

y el **conjunto de incertidumbre** como su complemento relativo a la unión:

$$\mathcal{U}(q,\tau) = \Big\{ (i,j) : 0 < \sum_{c}\mathbb{1}[\hat\pi^{(c)}_{ij}\ge\tau] < q \Big\}$$

Se reporta $(\mathcal{K}, \mathcal{U})$ en lugar de una sola red. La afirmación metodológica es
**condicional**: $\mathcal{K}$ es "lo que sobrevive a todo", $\mathcal{U}$ es "lo que depende de la
decisión", y no se suma ni se pondera.

**Justificación matemática de no ponderar:** los criterios no son intercambiables ni independientes
(comparten el mismo camino GLASSO), por lo que una suma ponderada $w^\top \pi$ no tiene
interpretación probabilística. La intersección con umbral $q$ sí tiene una lectura conjuntiva clara.
Se evaluará también $q$ como parámetro (q ∈ {2,3,4}) para mostrar la sensibilidad.

---

## 5. Métricas

**Separación estricta ORACLE / operativo.** Todo resultado del Oráculo se etiqueta
`[ORACLE-RETROSPECTIVO]` y no se usa como desempeño alcanzable.

Simulación (verdad conocida): sensibilidad, especificidad, precisión, F1, MCC, AUC-ROC sobre el
camino, tasa de redes vacías, tasa de redes densas (>50% de aristas posibles), error de signo,
error absoluto de magnitud en aristas retenidas, recuperación por estrato de $|\rho|$.

Incertidumbre: EE Monte Carlo por celda; IC bootstrap de la media entre réplicas; distribución
completa (no solo la media) para las métricas de cola (tasa de vacías).

Consenso: precisión de $\mathcal{K}$ vs precisión del mejor criterio individual; Jaccard entre
criterios; tamaño de $\mathcal{U}$; sensibilidad del tamaño de $\mathcal{K}$ a $q$.

---

## 6. Datos empíricos (Fase II de este experimento)

Se usan **como escenarios realistas**, no como validación:

1. **`psych::bfi`** (N=2800, 28 ítems) — público, incluido en R. Se construye una **referencia
   empírica** con la muestra completa y se extraen submuestras de n=10, 15.
2. **Bases clínicas restringidas** (v1: 141×~25; v2: 166 participantes, hasta 58 ítems en EGD) —
   **NO redistribuibles, NO se publican**. Se usan solo para caracterizar estabilidad; los resultados
   agregados (sin registros individuales) pueden reportarse.

**Denominación obligatoria:** "referencia empírica", nunca "red verdadera". No se calculan
sensibilidad/especificidad contra ella como si fuera verdad.

---

## 7. Entregables previstos

- `01_script_EXP026_UHD001.R` — generación + evaluación + consenso.
- `02_resultados_EXP026_por_replica.csv` — una fila por (condición, réplica, método).
- `03_resumen_EXP026_por_condicion.csv` — agregados con EE Monte Carlo.
- `04_consenso_EXP026.csv` — núcleo e incertidumbre por condición.
- `05_empirico_EXP026.csv` — resultados sobre bfi y bases clínicas.
- `06_diagnosticos_EXP026.csv` — tiempos, fallos, condiciones no evaluables.
- `07_informe_EXP026.md` — informe.
- `MANIFIESTO_SHA256_EXP026.txt`.

---

## 8. Registro de decisiones

| # | Decisión | Motivo |
|---|---|---|
| 1 | Incluir n=30, p=20 como control positivo | Sin él, un resultado negativo global es ambiguo |
| 2 | No usar `nearPD` en el diseño principal | Garantía por diagonal dominante; evita intervención numérica no trazada |
| 3 | R=100 global, R=200 focal | Justificado por EE Monte Carlo, no por convención |
| 4 | q como parámetro, no fijado a priori | Mostrar sensibilidad del consenso en vez de ocultarla |
| 5 | Declarar H4/H5 falsables | Evitar narrativa post-hoc |
| 6 | No llamar "verdad" a la referencia empírica | Requisito editorial explícito |
