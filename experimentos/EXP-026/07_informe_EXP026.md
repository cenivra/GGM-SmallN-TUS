# Informe EXP-026 (UHD-001) — Consenso estructural e incertidumbre por arista en el régimen ultra-small-n / high-dimensional

**Fecha:** 2026-11-26
**Iteración:** `ITER_2026-11-26_01`
**Estado:** fase 1 completa y verificada; fase H4 en ejecución; fase empírica pendiente

---

## 1. Qué se ejecutó

| Fase | Contenido | Estado |
|---|---|---|
| Stage 1 | $n\in\{10,15,30\}$ × $p\in\{20,30\}$ × dens ∈ {0.02,0.05,0.10} × $\lvert\rho\rvert$ ∈ {0.25,0.40,0.55} × topo ∈ {ER,hub,comunidad} = **162 condiciones** × 100 réplicas | **COMPLETA** |
| H4 | $n\in\{10,15,30\}$ × $p=20$ × dens ∈ {0.02,0.05} × $\lvert\rho\rvert$ ∈ {0.25,0.40,0.55} × topo ∈ {ER,hub} = **36 condiciones** × 60 réplicas × $B=30$ submuestras | **EN EJECUCIÓN** |
| Empírico | `psych::bfi`, submuestreo a n=10/15 | **PENDIENTE** |

**Artefacto primario:** `02_resultados_EXP026_stage1.csv`, **153,000 filas**,
17,000 pares condición-réplica, 33 columnas. Verificado: 0 `NA` en $F_1$, 0 `Inf`,
162 condiciones presentes, 9 métodos.

---

## 2. Resultado teórico (el más sólido de la iteración)

**Proposición (verosimilitud no acotada).** Si $\rank(\widehat\Sigma)<p$ existe
una sucesión $\Theta^{(m)}\succ0$ con $\ell(\Theta^{(m)})\to+\infty$.

**Prueba.** Sea $v$ unitario en el núcleo de $\widehat\Sigma$ y
$\Theta^{(m)}=\Theta_0+m\,vv^\top$. Entonces
$\tr(\widehat\Sigma\Theta^{(m)})=\tr(\widehat\Sigma\Theta_0)$ (el término de
ajuste queda acotado) mientras
$\log\det\Theta^{(m)}=\log\det\Theta_0+\log(1+m\,v^\top\Theta_0^{-1}v)\to+\infty$
por el lema del determinante. Por tanto
$\ell\to+\infty$. $\square$

**Verificación numérica** (una réplica, $p=20$, misma $\Theta$ verdadera):

| $n$ | $\rank(\widehat\Sigma)$ | $-2\ell$ (más disperso) | $-2\ell$ (más denso) | ¿negativo? |
|---|---|---|---|---|
| 10 | 9 | 159.27 | **−254.29** | **sí** |
| 15 | 14 | 368.87 | **−18.44** | **sí** |
| 20 | 19 | 465.23 | 121.17 | no |
| 30 | 20 | 667.48 | 364.04 | no |

**Consecuencia.** BIC, AIC y EBIC **no están mal calibrados** en este régimen:
son funciones objetivo **mal definidas**. Su mínimo sobre el camino es arbitrario
porque son no acotadas inferiormente en la dirección que degenera $\Theta$.

---

## 3. Resultados de la fase 1 (verificados desde el CSV)

### 3.1 Control positivo $n=30,p=20$ ($\mathrm{df}=+9$)

Única celda identificada del diseño. La implementación **sí recupera**:

| Método | $F_1$ | Sens | Esp | Prec | Vacías |
|---|---|---|---|---|---|
| Oráculo† | 0.561 | 0.633 | 0.951 | 0.600 | 0.000 |
| BIC | 0.357 | 0.518 | 0.946 | 0.355 | 0.287 |
| EBIC 0.10 | 0.332 | 0.450 | 0.957 | 0.341 | 0.381 |
| AIC | 0.331 | 0.681 | 0.872 | 0.261 | 0.102 |
| EBIC 0.25 | 0.290 | 0.376 | 0.965 | 0.292 | 0.478 |
| EBIC 0.50 | 0.236 | 0.298 | 0.972 | 0.229 | 0.572 |
| Núcleo CIC | 0.058 | 0.042 | 0.987 | 0.129 | 0.149 |
| AICc | 0.006 | 0.005 | 1.000 | 0.015 | 0.984 |

†Retrospectivo, no desplegable.

Esto es esencial: **sin esta celda, un resultado negativo global sería ambiguo**
entre «el régimen no lo permite» y «la implementación está rota». La
implementación no está rota.

### 3.2 Tasas de redes vacías en el régimen objetivo

| Método | n10·p20 | n10·p30 | n15·p20 | n15·p30 |
|---|---|---|---|---|
| AICc | 1.000 | 1.000 | 1.000 | 1.000 |
| EBIC 0.50 | 0.909 | 0.923 | 0.758 | 0.728 |
| EBIC 0.25 | 0.714 | 0.662 | 0.649 | 0.476 |
| EBIC 0.10 | 0.605 | 0.438 | 0.550 | 0.373 |
| BIC | 0.000 | 0.000 | 0.407 | 0.083 |
| AIC | 0.000 | 0.000 | 0.000 | 0.000 |

**H1 confirmada** para EBIC ($\gamma\ge0.25$ supera 0.60 en todas las celdas).
**AICc**: nunca selecciona una arista porque $n-k-1<0$; se registró como no
evaluable.

### 3.3 El hallazgo anómalo: BIC es no monótono en $n$

| $n$ | $p$ | aristas BIC (media) | aristas verdaderas (media) |
|---|---|---|---|
| 10 | 20 | **113.0** | ~11 |
| 15 | 20 | 14.0 | ~11 |
| 30 | 20 | 15.4 | ~11 |

BIC **devuelve más aristas con menos datos**. No es un problema de
sintonización: es la firma de la proposición anterior. El término de desviación
es no acotado inferiormente y la penalización por arista $\log n$ **decrece**
con $n$, así que el objetivo se minimiza en un punto denso arbitrario.

### 3.4 Frontera sensibilidad–especificidad

| Método | Sens (p=20) | Sens (p=30) | Esp (p=20) | Esp (p=30) |
|---|---|---|---|---|
| AIC | 0.859 | 0.740 | 0.373 | 0.575 |
| BIC | 0.588 | 0.622 | 0.682 | 0.707 |
| EBIC 0.10 | 0.259 | 0.289 | 0.965 | 0.965 |
| EBIC 0.25 | 0.193 | 0.186 | 0.976 | 0.981 |
| EBIC 0.50 | 0.094 | 0.067 | 0.991 | 0.996 |

**H2 confirmada:** el régimen favorece el falso negativo para los criterios de
información. Ningún $\gamma$ logra sensibilidad y especificidad altas a la vez.

### 3.5 Acuerdo entre criterios (H3)

Jaccard medio entre los seis criterios de información: **0.352** (mediana 0.337,
rango 0.105–1.000).

| Celda | Jaccard |
|---|---|
| n=10, p=20 | 0.309 |
| n=10, p=30 | 0.293 |
| n=15, p=20 | 0.364 |
| n=15, p=30 | 0.326 |
| n=30, p=20 | 0.410 |
| n=30, p=30 | 0.383 |

**H3 confirmada:** el desacuerdo es sustancial, y empeora exactamente donde el
régimen es más severo.

---

## 4. Errores detectados y corregidos (trazabilidad)

Nueve errores de implementación encontrados **antes** de aceptar resultados;
todos registrados en `manuscript/redaccion oficial/DOCS/03_CONTROL_CALIDAD_v1.md`
§1. Los tres con mayor potencial de contaminación:

1. **Índice de `glassopath` invertido**: devuelve matrices ordenadas por
   `rholist` ascendente, no en el orden de entrada. Es el mismo error de EXP-020.
2. **`kappa` no era comparable con `pi`**: $\max(a,b)\le a+b$ hacía H4
   irrealizable por construcción. Corregido condicionando a inclusión.
3. **`rho` no era una correlación parcial**: con diagonal dominante, 0.55
   producía $|pc|=0.454$. Corregido con diagonal unitaria y desplazamiento
   mínimo registrado.

Además, un error en el driver H4 («objeto `cond` no encontrado») produjo 36
condiciones vacías en 2 s; se detectó porque el tiempo por condición era
imposible. **Regla adoptada: si una fase termina demasiado rápido, se verifica
antes de aceptarla.**

---

## 5. Qué falta

- Fase H4 (en ejecución) → $\hat\pi$ vs $\hat\kappa$.
- Fase empírica sobre `psych::bfi` y, si se autoriza, OSF `n8r9g`.
- Stage 2 ($p\in\{50,100\}$).
- Manifiesto SHA-256 e informe con las cifras definitivas.

---

## 6. Advertencias que se mantienen

- El oráculo es retrospectivo y no se agrega con los métodos operativos.
- StARS adaptado ($b=\lfloor n/2\rfloor$) no es el procedimiento de Liu et al.
- AICc se registra como no evaluable, no como valor extremo.
- La frecuencia de selección no es una PPI.
- La referencia empírica no es una red verdadera.
