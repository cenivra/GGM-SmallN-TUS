# Orden de ejecución — motor `_oct`

Documento de referencia: **qué se ejecuta, en qué orden y con qué dependencias**, para las piezas
de la iteración `_oct`. Todo vive en `src/_oct/`; el original en `src/` no se toca.

---

## 0. Prerrequisitos

| Pieza | Requisito |
|---|---|
| Motor R | R ≥ 4.2 · `Matrix, corpcor, glasso, huge, qgraph, psych, mvtnorm, doParallel, foreach, doRNG, digest, MASS` |
| Bayes (opcional) | `BDgraph`, `BGGM` (para `bayesiana`/`hibrida`) |
| Registro | Python en `PATH` + `script python/registrar_experimentos.py` (v2.0.0) |
| Clínico (opcional) | `readxl`/`haven`/`mice` según formato de datos |

---

## 1. Arranque del motor (`source`)

Al hacer `source("src/_oct/GGM_SMALL_n_PSICOMETRICO_oct.R")` — **esto ocurre en orden**:

1. **Resolución de rutas + `setwd`** a `<repo>/results` (o la primera carpeta existente).
2. **`set.seed(20250215, "L'Ecuyer-CMRG")`** y **`options(...)`** (efectos globales).
3. Define **dominio**: `estructura_subescalas`, `puentes_teoricos_small_n`,
   `pertenencia_items_subescalas` (+ verificadores).
4. Define **utilidades**: `%||%`, `.resumen_ebic`, `.ebicglasso_diag`, `.max_p_subescalas`, `.pool_items`.
5. Define **núcleo**: config, normalización, correlaciones robustas/parciales, **generadores**,
   `simular_datos_psicometricos_v3_1`, `evaluar_red_psicometrica_v3_1`, `validar_combinaciones_grid`.
6. Define **estrategias + estimador**: `determinar_estrategia_*`, las 9 `estrategia_*`,
   `estimar_red_psicometrica_small_n_v3_1`, `evaluar_estabilidad_bootstrap_v3_psicometrico`.
7. Define **bayes**: `generar_matriz_priors_psicometrica`, `estimar_bgl/spike_slab/horseshoe/bma`.
8. Define **rejilla/tuning/agente** y **clínico/reporte**.
9. Define **registro** (`REGISTRO_CONFIG` + funciones) — **apagado por defecto** (`activo = FALSE`).
10. `source()` del módulo IA opcional (si existe `GGM_SMALL_n_IA_extensiones_v1.R`).

> **Nota:** el arranque **cambia el WD, la semilla y `options`**. Si se integra en un pipeline,
> fijar el WD *después* de cargar y neutralizar `install.packages` (por `agraph`, que está archivado
> en CRAN).

---

## 2. Flujo de una corrida de simulación (`run_experiment_grid`)

Por cada **condición × réplica × pipeline**, en este orden:

1. **Generar la red verdadera** — `.generar_estructura_condicion(cond, semilla)`:
   - `generador = "subescalas"` → `generar_precision_psicometrica_v3_1` (un nodo por subescala, tope **p=22**).
   - `generador = "items"` → `generar_precision_psicometrica_por_items_v1` (un nodo por ítem, hasta el pool).
   - `generador = "auto"` (**OCT-4**) → por fila: `p ≤ tope_subescalas → subescalas`, si no `→ items`.
2. **Simular datos** — `simular_datos_psicometricos_v3_1` (discretiza a ordinales).
3. **Preparar config de la celda**: interruptores; `n_bootstrap = 0` si no hay
   `pipelines_con_bootstrap` (**OCT-7**).
4. **Estimar la red** — `estimar_red_psicometrica_small_n_v3_1`:
   - correlación robusta `S` + diagnóstico PD;
   - `estrategia` (fija por pipeline, o `"auto"` → `determinar_estrategia_psicometrica_v3_1` **OCT-1**);
   - `switch` a la estrategia;
   - corrección de sesgo (frecuentistas);
   - fallback si red vacía;
   - **bootstrap** (solo si `n_bootstrap > 0` y pipeline frecuentista).
5. **Evaluar** — `evaluar_red_psicometrica_v3_1` → F1, MCC, sens, espec, precisión, Hamming, Jaccard…
6. **(Opcional) rama agente** — `integrar_capa_epistemica_v4` (bandits, memoria).
7. **Registrar la fila** (éxito o `fail_stage`).
8. Al terminar el grid: `diagnosticar_problemas_simulacion` + `generar_reporte_integral`
   (según interruptores).

**Orden de ejecución recomendado (escenario simulación):**
```
source(_oct.R)
  → crear_config_psicometrica_small_n_v3_1()  (o base con n_bootstrap=0)
  → run_experiment_grid(grid_params=…, pipelines=…, generador="auto")
      (internamente: generar → simular → estimar → evaluar, por celda)
  → [post-hoc] calibrar_mapa_regimen(resultados)
  → [post-hoc] resumen_aprendizaje_v4(memoria)   (si hubo agente)
```

---

## 3. Registro de experimentos (R → Python)

Apagado por defecto. Para activarlo: `REGISTRO_CONFIG$activo <- TRUE` (y, si hace falta,
`REGISTRO_CONFIG$raiz <- ...`). La secuencia exacta es **PRE → ejecución → POST**:

```
1. iniciar_registro_experimento(comando, parametros, semillas[, experimento])
     → python registrar_experimentos.py --iniciar --comando … \
              --parametros '<json>' --semillas '<json>' [--raiz …]
     → devuelve EXP-### y escribe metadata.json + snapshot_pre.json
2. <correr el experimento: run_experiment_grid / DRIVER>
3. registro_pos_ejecucion(EXP-###)   (== registrar_experimento_python)
     → guarda sessionInfo.txt
     → python registrar_experimentos.py --cerrar --experimento EXP-### --execution-status COMPLETED
     → escribe snapshot_post.json, comparacion_pre_post.json, <EXP>_manifest.json, <EXP>.md
```

- Un **fallo del registrador NO es un fallo del experimento**: se escribe `registro_fallo.txt` y se
  sigue (separación `execution_status` vs `registration_status`).
- **OCT-9:** `iniciar_registro_experimento` ahora **reenvía** `--parametros`/`--semillas` como JSON
  (antes los declaraba y los ignoraba), y `.registro_resolver` encuentra
  `script python/registrar_experimentos.py` **desde `src/_oct/`** (añade niveles hacia arriba y
  candidatos basados en `getwd()`).

---

## 4. Flujo clínico (datos reales) — API externa

Ver `EJEMPLO_pipeline_clinico_oct.R`. Orden:

```
preparar_cargar_datos_clinicos_v4(ruta)        # carga, valida, imputa, agrega por subescala
  → estimar_red_psicometrica_small_n_v3_1(datos = prep$datos, estrategia = "auto")
  → validar_red_clinica(resultado_ggm = red, datos_reales = prep$datos)
  → generar_reporte_integral(resultado_ggm = red, preparacion_datos = prep, validacion_clinica = val)
```

---

## 5. Flujo del cuaderno Colab/Kaggle (`…_oct_COLAB.ipynb`)

```
[montar unidad / localizar repo]  → [instalar R + paquetes]
  → [escribir runner R que hace source(_oct.R)]
  → [lanzar N bloques: 1 proceso Rscript por bloque, en paralelo por CPU]
        (cada runner: run_experiment_grid(generador="auto"), escribe su CSV)
  → [consolidar CSV + figura + manifiesto]
```

El cuaderno **no reimplementa** nada: **decide y agrega**; R **calcula y firma**. La **GPU no se usa**
(ver `…_oct_GPU_experimental.ipynb`, solo exploración).

---

## 6. Resumen — orden por escenario

| Escenario | Secuencia |
|---|---|
| **Simulación simple** | `source` → `run_experiment_grid` |
| **Simulación + registro** | `source` → `REGISTRO_CONFIG$activo<-TRUE` → PRE → `run_experiment_grid` → POST |
| **Simulación + post-hoc** | … → `calibrar_mapa_regimen` → `resumen_aprendizaje_v4` |
| **Aprendizaje/agente** | `source` → config → `ejecutar_episodio_aprendizaje` (k réplicas) o `run_experiment_grid(usar_agente=TRUE)` |
| **Clínico** | `source` → `preparar_cargar_datos_clinicos_v4` → `estimar_…` → `validar_red_clinica` → `generar_reporte_integral` |
| **Colab** | bloques Rscript en paralelo → consolidar |
| **GPU (experimental)** | `…_oct_GPU_experimental.ipynb` (NO alimenta el pipeline) |

## 7. Dependencias duras entre piezas

- `estructura_subescalas` / `puentes_teoricos_small_n` deben existir **antes** de generar o de
  `ejecutar_episodio_aprendizaje` (este último lo verifica con `stop`).
- El **registro** requiere Python + `registrar_experimentos.py`; sin ellos, PRE/POST degradan a aviso.
- El **grid** requiere `estructura_subescalas` para validar/despachar `generador`.
- `bayesiana`/`hibrida` requieren `BDgraph` (y opcionalmente `BGGM`); **OCT-8** los hace ejecutables
  (antes caían al fallback frecuentista).
