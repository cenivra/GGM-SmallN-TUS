# ÍNDICE — Iteración experimental ITER_2026-11-26_01

**Fecha:** 2026-11-26
**Experimento:** EXP-026 (UHD-001) — Ultra-small-n / High-dimensional
**Estado:** fase 1 completa y verificada; fase H4 completada; fase empírica
completada; stage 2 ($p\in\{50,100\}$) pendiente.

---

## 1. Qué es esta iteración

Primera fase experimental del proyecto que estudia **simultáneamente**
$n\in\{10,15\}$ y $p>n$. Ninguna iteración anterior lo hacía:

| Iteración | n | p | ¿$p>n$ con $n\le15$? |
|---|---|---|---|
| ITER_2026-10-22_01 | 15,30,60 | 6,11 | No |
| ITER_2026-10-25_01 | 15,30,60 | 6,11 | No |
| ITER_2026-10-25_02 | 15,30,60 | 6,11 | No |
| ITER_2026-10-26_01 | 15,30,60 | 6,11 | No |
| ITER_2026-10-28_01 | 15…100 | **4,6** | No |
| **ITER_2026-11-26_01** | **10,15,30** | **20,30,50,100** | **Sí** |

---

## 2. Entregables

| Archivo | Tipo | Estado |
|---|---|---|
| `01_protocolo_EXP026_UHD001.md` | Protocolo pre-ejecución | COMPLETO |
| `02_script_EXP026_UHD001.R` | Motor (generación, criterios, propuestas) | COMPLETO |
| `03_run_EXP026_stage1.R` | Driver stage 1 (cluster PSOCK) | COMPLETO |
| `04_analisis_EXP026.R` | Consolidación y tablas | COMPLETO |
| `05b_run_EXP026_H4.R` | Driver fase H4 (bootstrap) | COMPLETO |
| `05c_analisis_H4.R` | Análisis H4 | COMPLETO |
| `06_figuras_EXP026.R` | Figuras 1, 3, 4, 5 | COMPLETO |
| `07_empirico_EXP026.R` | Fase empírica (`psych::bfi`) | COMPLETO |
| `08_manifiesto_EXP026.R` | Manifiesto SHA-256 | COMPLETO |
| `02_resultados_EXP026_stage1.csv` | 153,000 filas × 33 cols | **GENERADO** |
| `03_resumen_EXP026_por_condicion.csv` | Agregados con EE Monte Carlo | **GENERADO** |
| `02_resultados_EXP026_h4.csv` | Fase H4 (pi, kappa_c) | **GENERADO** |
| `05_empirico_EXP026.csv` | Submuestreo sobre bfi | **GENERADO** |
| `MANIFIESTO_SHA256_EXP026.txt` | Integridad | **GENERADO** |
| `07_informe_EXP026.md` | Informe | **COMPLETO** |

---

## 3. Diseño ejecutado

**Stage 1:** $n\in\{10,15,30\}$ · $p\in\{20,30\}$ · densidad
$\in\{0.02,0.05,0.10\}$ · $|\rho|\in\{0.25,0.40,0.55\}$ · topología
$\{$ER, hub, comunidad$\}$ → **162 condiciones** × 100 réplicas = **16,200
datasets**; 9 métodos por réplica.

**Fase H4:** $n\in\{10,15,30\}$ · $p=20$ · 36 condiciones × 60 réplicas ×
$B=30$ submuestras → las componentes $\hat\pi$ y $\hat\kappa_c$.

**Fase empírica:** `psych::bfi` (N=2436, 25 ítems), $R=200$ submuestras a
$n\in\{10,15\}$.

---

## 4. Hallazgos centrales

1. **La verosimilitud es no acotada** cuando $\rank(\hat\Sigma)<p$
   (Proposición, con prueba). $-2\ell$ se vuelve **negativa** en el camino:
   $-254.29$ con $n=10,p=20$. Los criterios de información no están mal
   sintonizados: **no están bien definidos**.
2. **BIC es no monótono en $n$**: devuelve 113.0 aristas con $n=10$ y 14.0 con
   $n=15$ ($p=20$). Firma inequívoca del objetivo degenerado.
3. **Sobre datos reales** (`bfi`): AIC/BIC retienen ~196 de 300 aristas con
   $n=10$; EBIC retiene 0. Los mismos datos dan casi-grafo-completo o grafo
   vacío según la penalización. Y la distribución de BIC a $n=15$ es **bimodal**
   (93.5% denso / 6.5% vacío), no dispersa.
4. **Control positivo** ($n=30,p=20$): la implementación sí recupera
   ($F_1$ BIC = 0.357, oráculo 0.561). Sin esta celda el resultado negativo
   sería ambiguo.

---

## 5. Errores de implementación detectados y corregidos

Nueve, todos encontrados por pruebas antes de aceptar resultados. El más
instructivo: un driver devolvió 36 condiciones vacías en 2 s porque `cond` era
una variable local que `parLapply` no veía. **Regla adoptada: si una fase
termina demasiado rápido, se verifica antes de aceptarla.**

Lista completa en `manuscript/redaccion oficial/DOCS/03_CONTROL_CALIDAD_v1.md` §1.

---

## 6. Advertencias que se aplican en todos los resultados

- El oráculo $\Fone^{\max}$ va marcado `oracle=1` y **no** se agrega con los
  métodos operativos.
- StARS se etiqueta `StARS_adapt`: usa $b=\lfloor n/2\rfloor$, no $10\sqrt n$.
- AICc se registra como **no evaluable** cuando $n-k-1\le0$.
- La frecuencia de selección **no** es una PPI.
- La referencia empírica **no** es una red verdadera.

