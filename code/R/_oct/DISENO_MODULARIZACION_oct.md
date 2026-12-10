# Diseño de modularización y split a Colab — motor GGM Small-n (`_oct`)

Propuesta **en documento** (no se refactoriza el código todavía). Responde a: ¿conviene dividir el
monolito `GGM_SMALL_n_PSICOMETRICO.R` (≈9.7k líneas) en módulos conectados, y qué partes pueden ir
a un cuaderno Colab/Kaggle de modo que **solo los resultados alimenten al pipeline de R**?

**Veredicto:** sí, dividir por `source()` en orden (NO un paquete), y en Colab mover **solo
orquestación y post-proceso**; el cálculo estadístico se queda en R. La frontera correcta es:
**Colab decide y agrega; R calcula y firma (hash).**

---

## 1. Restricciones que fijan el diseño

1. **Estado global compartido.** Hay objetos de nivel de archivo que consumen muchas funciones:
   `estructura_subescalas`, `puentes_teoricos_small_n`, `pertenencia_items_subescalas`,
   `regimenes_psicometricos`, `tipos_fracaso`, `%||%`, `.diag_ebic_env`, `REGISTRO_CONFIG`,
   `.ruta_script_ggm`. Cualquier split debe cargarlos ANTES de quien los usa.
2. **Efectos colaterales al `source()`.** El archivo, al cargarse, hace `setwd()` (línea ~176),
   `set.seed()` (~190), `options()` (~195), `install.packages()` de `agraph` (archivado en CRAN),
   `cat()` masivo, verificación que puede `stop()`, y `source()` de `GGM_SMALL_n_IA_extensiones_v1.R`.
3. **Defaults que leen del global.** Firma con `estructura_subescalas = estructura_subescalas` y
   varios `exists("estructura_subescalas")`. Un paquete exigiría reescribirlos y **cambiaría el SHA**
   del registro → se descarta por ahora.
4. **`n` libre** en `evaluar_estabilidad_bootstrap_v3_psicometrico` (corregido en OCT-6).

Por eso: **`source()` de módulos en orden, con el dominio inyectado explícitamente**, no un paquete.

---

## 2. Frontera de módulos (por `source()` en orden)

Cada módulo asume que los anteriores ya están en `globalenv`.

| Módulo | Archivo propuesto | Contenido (funciones/objetos) |
|---|---|---|
| **M0** | `ggm_dominio.R` | `estructura_subescalas`, `puentes_teoricos_small_n`, `pertenencia_items_subescalas`, `verificar_pertenencia_items`, `.grupos_items_de_instrumento`, `.pool_items`, `.max_p_subescalas`. **Serializable a RDS** → lo consume Colab. |
| **M0b** | `ggm_utils.R` | `` `%||%` ``, `.resumen_ebic`, `.ebicglasso_diag`, contenedor `.diag_ebic_env`. |
| **M1** | `ggm_nucleo.R` | `crear_config_psicometrica_small_n_v3_1`, normalización, correlaciones robustas/parciales, `banda_ratio_np`, `calibrar_parametros_segun_ratio`, `validar_resultado_internamente`, `corregir_sesgo_small_n_v3`, ambos generadores (`v3_1` y `por_items_v1`), `.generar_estructura_condicion`, `simular_datos_psicometricos_v3_1`, `evaluar_red_psicometrica_v3_1`, `calcular_metricas_clinicas`, `validar_combinaciones_grid`. |
| **M2** | `ggm_estrategias.R` | `determinar_estrategia_psicometrica_v3_1`, las 9 `estrategia_*`, `estimar_red_psicometrica_small_n_v3_1`, `evaluar_estabilidad_bootstrap_v3_psicometrico`. |
| **M3** | `ggm_bayes.R` | `generar_matriz_priors_psicometrica`, `estimar_bgl/spike_slab/horseshoe/bma_psicometrico`, `estimar_red_bayesiana_psicometrica`. Requiere BDgraph/BGGM. |
| **M4** | `ggm_rejilla.R` | `pre_generar_datasets`, `tuning_pre_grid`, `run_experiment_grid`, `optimizar_configuracion_tiempo`, `estimar_con_control_tiempo`, `simulation_informed_tuning`, `.preparar_workers`. |
| **M5** | `ggm_agente_v4.R` | `regimenes_psicometricos`, `tipos_fracaso`, capa epistémica (`clasificar_regimen…`, `integrar_capa_epistemica_v4`, bandits, memoria), `.escenario_de_config`, `.clave_cache_episodio`, `calibrar_mapa_regimen`, `.completar_config_estimador_v3`, `ejecutar_episodio_aprendizaje`, `resumen_aprendizaje_v4`. |
| **M6** | `ggm_clinico.R` | `diagnosticar_problemas_simulacion`, `preparar_cargar_datos_clinicos_v4`, `validar_red_clinica`, `generar_reporte_integral`. |
| **M7** | `ggm_registro.R` | `REGISTRO_CONFIG`, `.registro_*`, `guardar_sessionInfo_registro`, `iniciar_registro_experimento`, `registrar_experimento_python`, `registro_pos_ejecucion`. |
| **M8** | `ggm_arranque.R` | `.ruta_script_ggm`, `.rutas_wd`, `setwd`, banner, `set.seed`, `options()`, y `source()` de M0→M7 en orden. Es lo que hace determinista el arranque (sustituible por `.onLoad`). |

**Orden de carga:** `M8` (arranque) → `M0`, `M0b` (dominio+utils) → `M1` (núcleo) → `M2`
(estrategias) → `M3` (bayes) → `M4` (rejilla) → `M5` (agente) → `M6` (clínico) → `M7` (registro).

**Grafo de dependencias de globales (resumen):**
`%||%` → casi todo · `estructura_subescalas`/`puentes_teoricos_small_n` → M1, M4, M5 · `pertenencia…`
→ M0/M1 (generador de ítems) y M4 (validación) · `.ruta_script_ggm` → M4 (`.preparar_workers`) ·
`.diag_ebic_env` → M2 · `REGISTRO_CONFIG` → M7 y el cuaderno.

---

## 3. Qué puede ir a Colab/Kaggle y qué NO

El cuaderno actual **ya es el split correcto**: no reimplementa nada, orquesta el motor R y consume
sus resultados. Lo que hay que **mantener** y lo que **nunca** debe pasar a Python:

### Sí (orquestación y post-proceso, no estadística)
- **Fan-out por bloques:** 1 bloque = 1 `Rscript --vanilla` (ya implementado con
  `ThreadPoolExecutor`). Es la aceleración real (núcleos/RAM), **no** GPU.
- **Consolidación y figuras:** unir los CSV, tabla de `fail_stage`, figura resumen.
- **Anotación de la banda canónica n/p:** se pide a R (`banda_ratio_np`), no se recopia.
- **Manifiesto con hashes** de insumos y productos (trazabilidad).
- **Registro PRE/RUN/POST** por bloque (`iniciar_registro_experimento` / `registro_pos_ejecucion`).
- **M0 serializado a RDS:** las constantes de dominio pueden publicarse a Colab como datos.

### No (cálculo estadístico: reimplementarlo = “motor paralelo sin validar”)
- **Estimación** (`glasso`/`EBICglasso`/StARS/policórica): GPU no aplica.
- **Generación de datos con semillas:** rompe el `h_datos` (el control de determinismo de
  `_experimental_v1/entornos`).
- **MCMC** (BGL/Spike-Slab/Horseshoe/BMA): reescribir en JAX/PyTorch exige re-validar contra
  BDgraph/BGGM; fuera de alcance.
- **Instrumentación EBIC** (`.diag_ebic_env`), que depende de `qgraph`.

### Condiciones de arranque a respetar en cualquier split
1. Neutralizar `install.packages("agraph")` durante el `source()` del motor.
2. Fijar el WD *después* de cargar (el motor hace `setwd`).
3. Silenciar los `cat()` del motor.
4. `n` global del bootstrap: ya corregido (OCT-6).

---

## 4. Beneficios y costos

- **Beneficio:** separa dominio (M0), motor frecuentista (M1–M2) y bayesiano (M3), que hoy comparten
  archivo; permite testear piezas y cachear M0; y deja claro qué corre en Colab.
- **Costo:** el `source()` en orden es más frágil que un paquete si el orden o el WD fallan; mitigado
  con `M8` (arranque determinista). Cambia la ruta de cada función → hay que revalidar el motor
  completo (una corrida de regresión) antes de confiar en el split.
- **Riesgo:** mover `evaluar_estabilidad_bootstrap_v3_psicometrico` (closure `funcion_estimacion` que
  usa las estrategias) a un módulo aislado rompe la cadena; por eso queda en M2 junto a las
  estrategias.

---

## 5. Verificación (del cambio _oct, no del refactor)

1. `Rscript -e "invisible(parse('<...>_oct.R'))"` → OK.
2. Reachability OCT-1: ratios {1.5, 2.5, 4.2, 6, 10, 20} sobre
   `determinar_estrategia_psicometrica_v3_1` y comparar contra el original.
3. Priors OCT-2/3: `estrategia_critica` devuelve `glasso_prior$prior_usado = TRUE`; el híbrido pasa
   su `prior_inclusion` al spike-slab (`prior_origen = "aportado_por_llamador"`).
4. Grid mixto OCT-4: `generador="auto"` con `p=c(12,22,45,60)` → p≤22 `"subescalas"`, p>22 `"items"`,
   sin filas `fail_stage="generacion_red"`, todo en un `data.frame`.
5. No regresión: con interruptores nuevos en OFF y `generador="subescalas"`, mismos resultados que
   el original para las mismas semillas.
6. Driver `DRIVER_oct.R` en mini-config → genera `resultados_driver_oct.csv` y
   `calibracion_mapa_v1.{rds,csv}`.
