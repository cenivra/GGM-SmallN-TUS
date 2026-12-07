# Iteración `_oct` (octubre 2026) — motor GGM Small-n

Copia de trabajo del motor canónico donde se **conecta el código muerto** y se habilita el
**grid mixto p=22 (subescalas) → p=60 (ítems)**. El original queda intacto.

| | |
|---|---|
| **Archivo de trabajo** | `src/_oct/GGM_SMALL_n_PSICOMETRICO_oct.R` |
| **Origen (intacto)** | `src/GGM_SMALL_n_PSICOMETRICO.R` |
| **SHA-256 origen** | `0245CDABA5CF2C9C35A429FCBECF49C4F6351F368A6AA8FC50D6CA07A73E585B` |
| **SHA-256 `_oct`** | `D0A905BAFE7C307B84BA928ABD453827A797651B473938D8C3720A9687C6413A` |
| **R** | 4.6.1 local (los artefactos históricos son de R 4.5.2) |

El original **no se toca**: así su SHA-256 sigue alimentando el hash congelado del cuaderno
Colab/Kaggle y del registro de experimentos. Todo cambio de octubre vive en esta copia.

## Qué se cambió y por qué

Cada cambio está marcado en el código con `[OCT-n 2026-10]`.

| ID | Cambio | Efecto científico |
|---|---|---|
| **OCT-1** | `determinar_estrategia_psicometrica_v3_1`: se reparan **2 bloques inalcanzables** ("Ajuste ordinal" y "Ajuste por pocos instrumentos"). | **ALTERA** la selección de estrategia (solo si `usar_calibracion_por_ratio = FALSE`, que es el default). |
| **OCT-2** | `estrategia_critica`: `prior_matrix` ya no es código muerto; se inyecta en la matriz de asociación del sub-método `glasso_prior` (peso `w_prior_teorico`, def. 0.05). | Sesga EBICglasso hacia las aristas intra-instrumento teóricas. **ALTERA** ese sub-método. |
| **OCT-3** | `estrategia_hibrida`: `prior_inclusion` ya no es código muerto; se pasa a `estimar_spike_slab_psicometrico(prior_inclusion=)`. | **ALTERA** la estimación bayesiana del híbrido (prior informado, no genérico). |
| **OCT-4** | `run_experiment_grid` acepta `grid_params$generador = "auto"` (por fila). `validar_combinaciones_grid` aplica el tope de 4 subescalas/instrumento. | No altera resultados por defecto (`"subescalas"` sigue siendo el default); habilita el grid mixto. |
| **OCT-5** | Cableado de funciones huérfanas: `optimizar_configuracion_tiempo` (interruptor `usar_optimizacion_tiempo`, OFF), `ejecutar_episodio_aprendizaje` (driver de agente), `calibrar_mapa_regimen` y `resumen_aprendizaje_v4` (post-hoc en el driver). | Inerte salvo que se activen. |
| **OCT-6** | `evaluar_estabilidad_bootstrap_v3_psicometrico`: `n`/`p` se definen antes de la guarda `if (n < 40)` (antes leía un `n` libre del entorno global). | Corrige un acoplamiento frágil. **Efecto:** el bootstrap que ANTES fallaba en silencio ahora CORRE (ver `INFORME_REGRESION_oct.md` §4). |
| **OCT-7** | `run_experiment_grid`: si `pipelines_con_bootstrap = NULL`, se pone `n_bootstrap = 0`. | Solo rendimiento: evita el coste ×35 de un bootstrap cuyo resultado no viaja a las filas del grid. |
| **OCT-8** | Bug de API de BDgraph 2.74 en `estimar_spike_slab_psicometrico` y `estimar_bgl_psicometrico` (`select()` devuelve matriz; `gcgm`/`bdgraph` fallan) → extracción compatible + `rjmcmc`. | **SÍ cambia resultados**: `bayesiana`/`hibrida` dejan de caer al fallback frecuentista y ejecutan el estimador bayesiano real (ver `INFORME_REGRESION_oct.md` §7). |
| **OCT-9** | Registro con `script python/`: `.registro_resolver` ahora encuentra el registrador desde `src/_oct/`, y `iniciar_registro_experimento` reenvía `--parametros`/`--semillas` como JSON. | No afecta a la estimación; completa la trazabilidad del registro. |

## Detalle de OCT-1 (lo único que cambia resultados por defecto)

Los dos bloques nunca se ejecutaban con las bandas canónicas; se corrigió **solo la guarda**, sin
inventar lógica:

- **"Ajuste ordinal"**: guarda `ratio_n_p < 5` → `>= 5`. El mapeo escrito
  (`moderada→dificil`, `conservadora→moderada`, `estandar→conservadora`) solo es alcanzable con
  ratio ≥ 5; con `< 5` era código muerto.
- **"Ajuste por pocos instrumentos"**: `estrategia == "critica"` → `"dificil"`. En el rango
  `[4, 4.5)` la estrategia canónica es `dificil` (no `critica`, que vive en `[2, 3)`).

**Impacto:** en datos ordinales con ratio ≥ 5 la estrategia baja un nivel (más conservadora); y en
`[4, 4.5)` con ≤ 3 instrumentos sube un nivel (más liberal). Si se activa
`usar_calibracion_por_ratio`, `calibrar_parametros_segun_ratio` sobrescribe la estrategia y estos
ajustes quedan inertes, igual que hoy.

## Grid mixto p=22 → p=60 (OCT-4)

```r
run_experiment_grid(
  grid_params = list(
    n = c(30, 50, 100, 200),
    p = c(12, 22, 45, 60),          # <=22 usa subescalas; >22 usa ítems
    generador = "auto",             # dispatch POR FILA
    estructura = "distribuida",     # solo la usa el generador de ítems
    ...
  ), ...)
```

- `"subescalas"` (default): todas las filas con el generador de subescalas (tope p=22).
- `"items"`: todas las filas con el generador de ítems.
- `"auto"`: `p <= tope_subescalas(instrumentos) -> "subescalas"`, si no `-> "items"`.

El resto del andamiaje ya soportaba el caso mixto: `validar_combinaciones_grid` y
`.generar_estructura_condicion` leen el generador por fila, y `generador`/`estructura` viajan a
`condicion_id` y a las filas de resultados.

## Archivos de esta carpeta

- `GGM_SMALL_n_PSICOMETRICO_oct.R` — el motor con los cambios OCT-1…OCT-7.
- `DRIVER_oct.R` — driver ejecutable: grid mixto → `calibrar_mapa_regimen` → `resumen_aprendizaje_v4`.
- `EJEMPLO_pipeline_clinico_oct.R` — ejercita la API clínica (carga → estima → valida → reporta).
- `GGM_SMALL_n_PSICOMETRICO_oct_COLAB.ipynb` — orquestador Colab/Kaggle (CPU; **la GPU no aplica**).
- `GGM_SMALL_n_PSICOMETRICO_oct_GPU_experimental.ipynb` — sandbox GPU **experimental** (no alimenta el pipeline).
- `INFORME_REGRESION_oct.md` — regresión `_oct` vs original con las mismas semillas.
- `ORDEN_DE_EJECUCION_oct.md` — orden de ejecución de todos los elementos (simulación, registro, clínico, Colab).
- `DISENO_MODULARIZACION_oct.md` — frontera de módulos M0–M8 y qué puede ir a Colab.
- `README_OCT_v1.md` — este archivo.

## Verificación

`Rscript -e "invisible(parse('..._oct.R'))"` → OK. La verificación funcional (reachability,
priors, grid mixto, driver, no regresión) se describe en `DISENO_MODULARIZACION_oct.md` §Ver.
