# Informe de regresión — `_oct` vs motor original

Comparación del motor de octubre (`src/_oct/GGM_SMALL_n_PSICOMETRICO_oct.R`, SHA vigente
`d0a905bafe7c307b84ba928abd453827a797651b473938d8c3720a9687c6413a`) contra el original
(`src/GGM_SMALL_n_PSICOMETRICO.R`, SHA `0245cdab…`), con **las mismas semillas**
(`semilla_base = 20250215`) y el mismo diseño. (Los resultados de §2 se obtuvieron con `_oct`
en su estado OCT-6; OCT-7/8/9 no alteran el grid frecuentista, salvo que OCT-8 cambia
`bayesiana`/`hibrida`, ver §7.)

**Entorno:** R 4.6.1 · qgraph/glasso/huge/psych/BDgraph/BGGM disponibles · `x86_64-w64-mingw32`.
**Método:** cada motor se ejecuta en un **proceso R aparte** (definen las mismas funciones; no
pueden convivir en una sesión) escribiendo CSV; la comparación se hace por
`condicion_id|replica|pipeline`, con NA-vs-valor contado como diferencia.

---

## 1. Diseño de la regresión

| Pieza | Diseño |
|---|---|
| **Grid A (no-daño)** | `n ∈ {30,60,120}` × `p ∈ {5,7}` × ordinal × `BIS11+STAXI2` × pipelines `dificil, moderada, conservadora, estandar` × 2 réplicas = **48 celdas** |
| **Grid B (critica / OCT-2)** | `n=60, p=5` × pipeline `critica` × 2 réplicas = **2 celdas** |
| **Estrategia (OCT-1)** | 8 ratios × 2 tipos × {2,4} instrumentos = **32 resoluciones** de `determinar_estrategia_psicometrica_v3_1` |
| **Auto (OCT-1 en resultados)** | datos fijos (semilla 20250215), `estimar_red_..._v3_1(estrategia="auto")` |
| **Bootstrap (OCT-6/7)** | misma celda con `config_bootstrap$n_bootstrap` = 100 vs 0 |

Config de ambos: `usar_reporte_integral=FALSE`, `usar_diagnostico_simulacion=FALSE`,
`usar_validacion_interna=FALSE`, `usar_analisis_error=FALSE`, `n_cores_paralelo=1`.

> **Nota metodológica importante.** El primer intento usó `n_bootstrap = 100` (el valor que deja
> `crear_config_psicometrica_small_n_v3_1()`). Con ese valor el **original falla TODAS las celdas**
> (`fail_stage = "estimacion"`, `F1 = NA`) — ver §4. Para un no-daño manzana-con-manzana se
> repitió con `n_bootstrap = 0`, que es como corren los grids reales. El resultado de §2 es el de
> esa corrida limpia.

---

## 2. Resultado principal — NO hay regresión no intencionada

**Grid A (48 celdas):** diferencias = 0 en TODAS las métricas, y `exito` idéntico 48/48.

| Métrica | diffs | NA-mismatch | máx\|Δ\| |
|---|---|---|---|
| F1 | 0/48 | 0 | 0 |
| MCC | 0/48 | 0 | 0 |
| Sensibilidad | 0/48 | 0 | 0 |
| Especificidad | 0/48 | 0 | 0 |
| Precision | 0/48 | 0 | 0 |
| Densidad_Estimada | 0/48 | 0 | 0 |
| Sesgo_Densidad | 0/48 | 0 | 0 |
| Hamming_Norm | 0/48 | 0 | 0 |
| Jaccard | 0/48 | 0 | 0 |
| `exito` | — | — | 48/48 iguales |

**Grid B (critica, OCT-2):** diferencias = 0 en todas las métricas; `exito` 2/2 iguales. Es decir,
**OCT-2 (inyectar `prior_matrix` en el sub-método `glasso_prior`) NO cambió el resultado del
consenso de la estrategia crítica** en esta condición: el cambio es conservador (peso 0.05 y una
sola de 4 sub-estrategias).

**Conclusión:** con la configuración con que se corren los grids, `_oct` es **idéntico** al
original en resultados. Los cambios de comportamiento están **confinados** a las rutas que se
enumeran abajo y son los buscados.

---

## 3. OCT-1 — cambios de estrategia (los 10/32), catalogados

`determinar_estrategia_psicometrica_v3_1` cambió en **10 de 32** resoluciones; **todas** son el
efecto previsto:

| ratio | tipo | n.º instr | original | `_oct` | por qué |
|---|---|---|---|---|---|
| 4.2 | ordinales | 2 | dificil | **moderada** | bloque "pocos instrumentos" (ahora alcanzable) |
| 4.2 | continuos | 2 | dificil | **moderada** | ídem (no depende del tipo) |
| 6 | ordinales | 2/4 | moderada | **dificil** | bloque "ajuste ordinal" (guarda `>=5`) |
| 10 | ordinales | 2/4 | conservadora | **moderada** | ídem |
| 12 | ordinales | 2/4 | conservadora | **moderada** | ídem |
| 20 | ordinales | 2/4 | estandar | **conservadora** | ídem |

Sin cambios: todos los `continuos` (salvo el caso 4.2/2 instr, que es del otro bloque) y todos los
ratios < 3. Es exactamente la frontera documentada en `README_OCT_v1.md`. **Nota:** con pipelines
fijos (como el grid) la estrategia no se resuelve por `auto`, así que OCT-1 NO afecta a los grids;
solo afecta a quien llame con `estrategia="auto"` (p. ej. el pipeline clínico).

### 3.1 Efecto colateral relevante: la ruta `auto` estaba ROTA en el original

Con datos fijos y ratio 12:

- **original** → resuelve `conservadora` y `estimar_red_..._v3_1(estrategia="auto")` **falla** con
  «comparison (<) is possible only for atomic and list types».
- **`_oct`** → resuelve `moderada` (OCT-1) y **funciona** (`estrategia = moderada`, F1 = 0.5).

Es decir, la ruta `estrategia = "auto"` (usada por la carga clínica) **no era ejecutable** en el
original; `_oct` la deja utilizable. Esto es un hallazgo, no una regresión.

---

## 4. OCT-6 / OCT-7 — el bootstrap: bug que rompía el motor y coste de rendimiento

Esto explica por qué el primer intento de regresión (n_bootstrap=100) mostraba el original con
todas las celdas fallidas.

1. **El original, con `n_bootstrap > 0`, falla TODAS las celdas.** `evaluar_estabilidad_bootstrap_v3_psicometrico`
   usa `n` en su guarda `if (n < 40)` **antes** de definirlo; con `n` ausente del global, el error
   propaga y la celda queda en `fail_stage = "estimacion"` con `F1 = NA`. Medido: 48/48 celdas
   fallidas con n_bootstrap=100. La evidencia histórica lo confirma indirectamente: los grids
   reales usan `config_base_sin_bootstrap` (n_bootstrap=0), por eso nunca se vio.
2. **OCT-6** (`n`/`p` se definen primero) hace que el bootstrap **corra**. Efecto inmediato: la
   celda ya no falla → `_oct` completa los 48/48. **Pero** el grid pasó de **13 s a 462 s** (×35),
   porque el bootstrap (n=100 por celda) se ejecuta para todas las celdas **y su resultado no
   viaja a las filas del grid** (63 columnas, ninguna de estabilidad): coste puro.
3. **OCT-7** (en el grid, si `pipelines_con_bootstrap = NULL`, `n_bootstrap = 0`) elimina ese
   coste sin reintroducir el error silencioso. Medido: `_oct` vuelve a **14.1 s** (original 13.1 s),
   con resultados idénticos.

| Escenario | original | `_oct` (OCT-6) | `_oct` (OCT-6+7) |
|---|---|---|---|
| n_bootstrap=0 (grids reales) | 13.1 s, 48/48 OK | 13–14 s, 48/48 OK | 14.1 s, 48/48 OK |
| n_bootstrap=100 (config por defecto) | **462 s… pero 48/48 FALLIDAS** | 462 s, 48/48 OK | 14 s, 48/48 OK |

**Conclusión:** OCT-6 arregla un bug que **rompía el motor entero** con la config por defecto;
OCT-7 evita el coste que ese arreglo destapaba. El efecto del bootstrap cuando SÍ se pide
(`pipelines_con_bootstrap` no NULL) queda intacto y ahora correcto.

---

## 5. Síntesis

| Cambio | ¿Afecta resultados? | Verificación |
|---|---|---|
| OCT-1 (2 bloques) | **Sí**, solo con `estrategia="auto"`. 10/32 estrategias cambian, catalogado | Grid (pipelines fijos) idéntico; tabla de estrategias |
| OCT-2 (`prior_matrix`) | No en la práctica: **inerte** (el sub-método `glasso_prior` sale vacío) | §6 |
| OCT-3 (`prior_inclusion`) | No observable: `hibrida` idéntica; el spike-slab falla por bug preexistente | §7 |
| OCT-4 (`auto` p) | No por defecto (default `subescalas`) | Grid mixto p=8/45 verificado |
| OCT-5 (cableado) | Inerte si los interruptores están OFF | — |
| OCT-6 (`n` bootstrap) | **Sí**: arregla celdas que fallaban con n_bootstrap>0 | §4 |
| OCT-7 (bootstrap selectivo) | No (solo rendimiento) | §4 |

**No se observó ninguna regresión no intencionada.** Con la configuración real de los grids,
`_oct` reproduce al original **exactamente**. Los únicos deltas son los buscados (OCT-1) o
correcciones (OCT-6/7).

### Recomendaciones
1. **OCT-2 (prior teórico):** hoy es **inerte** porque `glasso_prior` (EBICglasso `gamma=0.5`,
   `lambda.min.ratio=0.3`) devuelve red vacía siempre (§6). Si se quiere que el prior influya, hay
   que **des-degenerar** ese sub-método (bajar gamma / `lambda.min.ratio`) o subir `w` — pero
   `w ≥ 0.5` rompe la PSD de `S` y EBICglasso falla. Decisión del autor.
2. **OCT-3 (prior informado):** el cableado existe, pero `estimar_spike_slab_psicometrico` (BDgraph)
   **falla** con «$ operator is invalid for atomic vectors» (defecto **preexistente**); `hibrida` cae
   al frecuentista y por eso OCT-3 no se observa. Arreglar el spike-slab antes de juzgarlo.
3. **Bootstrap en grids:** OCT-7 lo desactiva sin `pipelines_con_bootstrap`; si se quiere
   estabilidad en las filas, hay que **propagarla** a la tabla antes de pagar su coste.

---

## 6. OCT-2 — validación del `w_prior_teorico` (aislado)

Para forzar un efecto se probaron varias condiciones y se **aisló** el sub-método (desactivando
`ggmModSelect`, `stars` y `glasso`, dejando solo `ebicglasso`):

| condición | orig (`glasso_prior`) | `_oct` w=0.05 | `_oct` w=0.20/0.50 |
|---|---|---|---|
| n=30, p=12 | 0 aristas | 0 aristas | w=0.5 → error de PSD |
| n=50, p=12 | todos los métodos fallan (red vacía) | igual | — |
| n=60, p=11 | `glasso_prior` = **0 aristas** | 0 | — |
| n=100, p=11, densidad 0.30 | `glasso_prior` = **0 aristas** | 0 | — |

**Hallazgo:** el sub-método `glasso_prior` —`qgraph::EBICglasso(S, gamma=0.5, lambda.min.ratio=0.3)`—
devuelve **red vacía en todas las condiciones probadas**. Por eso OCT-2 (inyectar el prior en su
`S`) **no puede cambiar el resultado**: ese sub-método no aporta aristas al consenso. Con `w ≥ 0.5`
la matriz `S_prior` deja de ser definida positiva y `EBICglasso` falla (queda en `tryCatch`, no
rompe). El cableado es correcto y conservador; su efecto es **nulo** por degeneración del
sub-método, no por el cambio en sí.

## 7. OCT-3 / OCT-8 — corrida bayesiana (`hibrida` / `bayesiana`)

Grid real con `pipelines = c("hibrida","bayesiana")`, n=60, p=5, MCMC corto (iter=3000,
burnin=1000), mismas semillas.

### Antes de OCT-8 (bug de API de BDgraph)

| pipeline | F1 orig / `_oct` | MCC orig / `_oct` | diffs |
|---|---|---|---|
| `bayesiana` | 0.400 / 0.400 | 0.218 / 0.218 | 0 |
| `hibrida` | 0.000 / 0.000 | 0.000 / 0.000 | 0 |

Ambas **idénticas** porque ambas **fallaban igual**: `BDgraph::select()` (BDgraph 2.74) devuelve la
**matriz de adyacencia**, no una lista con `$K_hat`/`$G_hat`; `seleccion$K_hat` lanzaba «$ operator
is invalid for atomic vectors», el estimador caía a `..._fallo` y `estrategia_hibrida`/`bayesiana`
acababan en el **fallback frecuentista** (`moderada`). En el original, las pipelines "bayesianas"
**NO eran bayesianas**.

### OCT-8 (arreglo) — spike-slab y BGL ejecutables

- Extracción **compatible con las dos API** de BDgraph (matriz nueva | lista antigua); la precisión
  se toma de `resultado$K_hat`.
- BGL: `algorithm="gcgm"` (y `"bdgraph"`) fallan en BDgraph 2.74 con «objeto 'result' no
  encontrado»; se cae a `rjmcmc` (que sí funciona).

Verificación directa (n=80, p=5):

| llamada | antes | después de OCT-8 |
|---|---|---|
| `estimar_spike_slab_psicometrico` (genérico) | `SpikeSlab_fallo` | `SpikeSlab_BDgraph`, 5 aristas |
| ídem con `prior_inclusion` = 0.95 | `SpikeSlab_fallo` | `SpikeSlab_BDgraph`, **9 aristas** (prior aplicado) |
| `estimar_bgl_psicometrico` | `BGL_fallo` | `BGL_BDgraph`, 5 aristas, `convergencia=TRUE` |

→ OCT-3 **ahora sí tiene efecto observable**: el `prior_inclusion` pasado cambia la red (5 → 9).

### Consecuencia en el grid

| pipeline | F1 orig / `_oct` | MCC orig / `_oct` |
|---|---|---|
| `bayesiana` | 0.400 / **0.222** | 0.218 / **-0.356** |
| `hibrida` | 0.000 / **0.400** | 0.000 / **-0.048** |

**Es la única diferencia REAL introducida por `_oct`** (además de OCT-1): las pipelines bayesianas
dejan de correr como frecuentistas. Es una **corrección** (el original nunca ejecutó el estimador
bayesiano), pero **cambia resultados de `bayesiana`/`hibrida`** si se re-ejecutan. Decisión del
autor: adoptarla, o aislarla tras un interruptor.
