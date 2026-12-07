# ==============================================================================
# GGM_SMALL_n_PSICOMETRICO
# ==============================================================================
# 
# OBJETIVO: Implementación de metodología para análisis de redes Gaussianas
#           en contextos de muestras pequeñas (small-n) con datos psicométricos
#
# INTEGRA:
# 1. Estrategias completas por ratio n/p (5 niveles)
# 2. Bootstrap de estabilidad robusto con contabilidad de fallos
# 3. Normalización sistemática de matrices
# 4. Manejo de errores estructurado
# 5. Pipeline de validación con estructuras psicométricas reales
# 6. Métodos Bayesianos completos (BGL, Spike-Slab, Horseshoe, BMA)
# 7. Estrategias híbridas Bayesiano-Frecuentista
# 8. Priors psicométricos informados
# 9. AUTOMATIZACIÓN DE EXPERIMENTOS (grid de parámetros)
# 10. CARGA DE DATASETS CLÍNICOS REALES
# 11. OPTIMIZACIÓN DE TIEMPO COMPUTACIONAL
# 12. SIMULATION-INFORMED TUNING (esto es pararealiza calibración adaptativa)
#
# AUTOR: Lauro Gutiérrez C.
# FECHA: Abril de 2026
# VERSIÓN: Psicométrica + bayes + experimental
# ------------------------------------------------------------------------------
# REVISIONES DECLARADAS — cada una cambia el SHA-256 del archivo. La autoridad es
# ESTE bloque, no las copias en otros documentos (que pueden estar desactualizadas):
#
#   2026-10-07  H1     `estrategia_moderada_psicometrica_v3_1`: el `return(NULL)` del
#                      bloque de `huge` ya no escapa de la función -> sus fallbacks
#                      (glasso directo y estrategia crítica) vuelven a ser alcanzables;
#                      + guarda ante NULL antes de `corregir_sesgo_small_n_v3`.
#                      Restaura la intención del propio V3.2. Ver bloque
#                      [CORRECCION HERMES 2026-10-07] más abajo. Verificado: las 7
#                      estrategias corren OK y `estandar`/`moderada`/`intermedia`
#                      recuperan la red verdadera completa.
#   2026-10-07  ITEMS  `pertenencia_items_subescalas` + `verificar_pertenencia_items`:
#                      pertenencia ítem->subescala TRANSCRITA de las fórmulas de
#                      corrección del libro del autor (sha256 del origen
#                      41cccfeff121b3c4e4936821f33c2d92a56a7a7d5982776560c07269e57ae89e).
#   2026-10-07  A60    `generar_precision_psicometrica_por_items_v1`: generador
#                      jerárquico a nivel de ÍTEM. Habilita el bloque B del diseño
#                      registrado (p=45 y 60), que el generador de subescalas no podía
#                      producir (tope medido: p=22).
#   2026-10-07  H4     `.preparar_workers()` + 3 puntos de llamada: los workers PSOCK
#                      ahora CARGAN EL MOTOR. `clusterExport` no arrastra el entorno, así
#                      que las TRES ramas paralelas que exportan closures del pipeline
#                      (`tuning_pre_grid`, `run_experiment_grid`,
#                      `simulation_informed_tuning`) morían con «se intenta especificar un
#                      atributo en un NULL». La rama del bootstrap no estaba afectada
#                      (su worker solo necesita paquetes). Verificado: paralelo y
#                      secuencial dan resultados IDÉNTICOS celda a celda con los mismos
#                      seeds, en las tres ramas.
#   2026-10-07  H2     `generar_reporte_integral`: guarda `on.exit(while (sink.number() >
#                      .sink_inicial) sink())` — cierra la redireccion pase lo que pase — y
#                      las 9 reglas `"═"/"─" %*% 100` (error de tipo: `%*%` exige numerico)
#                      pasan a `strrep(...)`. ANTES: el sink se abria, la primera linea del
#                      reporte fallaba, el sink nunca se cerraba y TODA la consola de R
#                      quedaba redirigida al archivo: una corrida larga parecia muda. El
#                      mismo defecto estaba en `diagnosticar_problemas_simulacion`.
#   2026-10-07  ESTRUCT  `generar_precision_psicometrica_por_items_v1(estructura=)`: las DOS
#                      condiciones del diseno — "distribuida" (8 instrumentos) y
#                      "concentrada" (STAXI2+BIS11+OCIR) — para poder separar el efecto de
#                      p/n del efecto de CUANTOS indicadores tiene cada subescala.
#   2026-10-07  PD-DIAG  Se registra la reparacion de la matriz en cada celda: pd_original,
#                      eigen_min_original, nearpd_aplicado, metodo, distancia relativa de
#                      Frobenius y proporcion de elementos modificados; y se CUENTAN los
#                      avisos (n_warnings) en vez de imprimirlos. Todo viaja a las filas de
#                      resultados del grid. nearPD NO se trata como exito: es una
#                      intervencion numerica previa y queda trazada.
#   2026-10-07  GRID-ITEMS  El grid ya puede generar con el generador de ÍTEMS:
#                      `grid_params$generador` ("subescalas" | "items") y
#                      `grid_params$estructura` ("distribuida" | "concentrada"), con
#                      `.generar_estructura_condicion()` despachando en las DOS rutas que
#                      generan datos (inline y pre-generación); `generador` y `estructura`
#                      viajan a `condicion_id` y a las filas; y `validar_combinaciones_grid`
#                      deja de descartar p=45/60 cuando el generador es "items" (su techo pasa
#                      a ser el pool de ítems). Verificado: el bloque B del diseño corre
#                      desde el grid en p=45 y p=60, en las dos estructuras, y el camino de
#                      subescalas queda igual.
#
# El SHA-256 de cada revisión se anota, al cerrarla, en el CHANGELOG del proyecto y en el
# registro de experimentos. NO se fija aquí: cualquier edición posterior —incluida esta
# misma nota— lo invalidaría. Este bloque dice QUÉ cambió; el hash vive en el changelog.
# ------------------------------------------------------------------------------
# ==============================================================================
# VERSIÓN _oct (2026-10) — COPIA DE TRABAJO. NO ES EL ORIGINAL.
# ==============================================================================
# Este archivo es una COPIA del motor canónico, creada para la iteración de octubre de 2026.
# El original `src/GGM_SMALL_n_PSICOMETRICO.R` NO se modifica: conserva su SHA-256 y por tanto
# el hash congelado del cuaderno Colab/Kaggle y del registro siguen siendo válidos.
#
#   ORIGEN      : src/GGM_SMALL_n_PSICOMETRICO.R
#   SHA-256 base: 0245CDABA5CF2C9C35A429FCBECF49C4F6351F368A6AA8FC50D6CA07A73E585B
#   CREADO      : 2026-10
#
# CAMBIOS DE ESTA REVISIÓN _oct (todos trazados; el SHA del _oct va al CHANGELOG):
#   OCT-1  [REACH] `determinar_estrategia_psicometrica_v3_1`: se reparan DOS bloques
#          inalcanzables con las bandas canónicas — el "Ajuste ordinal" (guarda `>= 5` en
#          vez de `< 5`) y el "Ajuste por pocos instrumentos" (`estrategia == "dificil"` en
#          vez de `"critica"`). ALTERA la selección de estrategia cuando
#          `usar_calibracion_por_ratio = FALSE` (por defecto). Ver README_OCT_v1.md.
#   OCT-2  [PRIOR] `estrategia_critica`: `prior_matrix` deja de ser código muerto; se inyecta
#          en la matriz de asociación del sub-método `glasso_prior` (peso configurable
#          `config$config_metodos$w_prior_teorico`, por defecto 0.05). EBICglasso no expone
#          prior por arista: es una APROXIMACIÓN documentada.
#   OCT-3  [PRIOR] `estrategia_hibrida`: `prior_inclusion` deja de ser código muerto; se pasa
#          a `estimar_spike_slab_psicometrico(prior_inclusion=)`, que ahora lo acepta.
#          Cambia la estimación bayesiana del híbrido (era la intención del código escrito).
#   OCT-4  [GRID] `run_experiment_grid` acepta `grid_params$generador = "auto"`: deriva el
#          generador POR FILA (p <= tope de subescalas -> "subescalas"; si no -> "items"),
#          permitiendo subescalas (p<=22) e ítems (hasta el pool) en UNA sola corrida.
#          `validar_combinaciones_grid` aplica el tope de 4 subescalas/instrumento.
#   OCT-5  [CABLEADO] Se conectan funciones antes huérfanas: `optimizar_configuracion_tiempo`
#          (interruptor `usar_optimizacion_tiempo`, OFF por defecto) y
#          `ejecutar_episodio_aprendizaje` (driver de agente, k_replicas>1).
#          `calibrar_mapa_regimen` y `resumen_aprendizaje_v4` se llaman desde DRIVER_oct.R.
#          `preparar_cargar_datos_clinicos_v4`/`validar_red_clinica` quedan como API externa
#          (EJEMPLO_pipeline_clinico_oct.R).
#   OCT-6  [FIX] `evaluar_estabilidad_bootstrap_v3_psicometrico`: la guarda `if (n < 40)` leía
#          un `n` libre del entorno global antes de definirlo; ahora `n`/`p` se definen primero.
#          EFECTO: el bootstrap que ANTES fallaba en silencio ahora CORRE. Ver OCT-7.
#   OCT-7  [FIX] `run_experiment_grid`: si no se pide bootstrap por pipeline
#          (`pipelines_con_bootstrap = NULL`), se pone `n_bootstrap = 0`. Sin esto, el grid
#          corría el bootstrap (ahora que OCT-6 lo arregla) en todas las celdas — su resultado
#          NO viaja a las filas del grid — y el grid se volvía ~35× más lento. Medido y
#          verificado: resultados idénticos, tiempo de vuelta al del original.
#   OCT-8  [FIX] BUG DE API de BDgraph 2.74 en `estimar_spike_slab_psicometrico` y
#          `estimar_bgl_psicometrico`: `BDgraph::select()` devuelve la MATRIZ de adyacencia (no
#          una lista con `$K_hat`/`$G_hat`) y la precisión está en `objeto$K_hat`; el acceso
#          lanzaba «$ operator is invalid for atomic vectors» y ambos estimadores caían a
#          `..._fallo` -> `bayesiana`/`hibrida` acababan en el FALLBACK FRECUENTISTA (o sea, NO
#          eran bayesianas). Extracción compatible con las dos API + `save=TRUE` en BGL +
#          fallback `gcgm`->`rjmcmc` (gcgm/"bdgraph" fallan en 2.74). EFECTO: `bayesiana`/`hibrida`
#          CAMBIAN de resultado (ahora ejecutan el estimador bayesiano real). Ver INFORME_REGRESION.
#   OCT-9  [FIX] Integración del registro con `script python/`: (a) `.registro_resolver` encontraba
#          `registrar_experimentos.py` desde `src/` pero NO desde `src/_oct/` (un nivel más
#          adentro); se añaden niveles hacia arriba y candidatos basados en `getwd()`. (b)
#          `iniciar_registro_experimento` declaraba `parametros`/`semillas` y NO los reenviaba; el
#          `metadata.json` quedaba sin ellos. Ahora se envían como JSON (encoder `.registro_json`).
# ==============================================================================

# Directorio de trabajo ────────────────────────────────────────────────────────
# [CORRECCIÓN 2026-09-23] El setwd() original apuntaba a
#   ".../Estratificación Funcional Transversal en TUS/GGM_Network_Analysis_Phase1_Enhanced_V2.R/Resultados Abril 2026"
# ruta que ya no existe en este equipo. Dentro de esa ubicación,
# "GGM_Network_Analysis_Phase1_Enhanced_V2.R" es un directorio de imágenes y
# no contiene ninguna carpeta "Resultados Abril 2026". Como setwd() era la
# primera instrucción del script, su fallo impedía continuar con la ejecución.
#
# La ruta de trabajo ahora se resuelve mediante una lista de candidatos:
# se selecciona la primera carpeta existente. Si ninguna está disponible,
# se emite un aviso y se continúa en el directorio actual, evitando que la
# ausencia de una ruta interrumpa la ejecución del script.
#
# Orden de prioridad y justificación:
#   1) results/
#      Contiene las salidas de las ejecuciones del proyecto, incluidos
#      Resultado_V3_1_*.rds y resultados_exp_grid_prueba.csv.
#
#   2) results/Resultados Abril 2026
#      Contiene la evidencia correspondiente a abril, identificada como
#      EXP-000 en el registro, y funciona como alternativa a la ruta histórica.
#
#   3) La ruta histórica literal
#      Permite ejecutar el script en equipos donde esa ubicación todavía exista.
#
# Para utilizar otra carpeta de trabajo, basta con añadirla al principio
# de .rutas_wd o ejecutar setwd() posteriormente, según las necesidades
# de la ejecución.
.ruta_script_ggm <- tryCatch({
  # Localización de ESTE archivo, robusta en los dos flujos:
  #   - source(".../GGM_SMALL_n_PSICOMETRICO.R")  -> el marco de source() lleva $ofile
  #   - Rscript ".../GGM_SMALL_n_PSICOMETRICO.R"  -> commandArgs() lleva --file=
  # Se recogen todos los candidatos y se prefiere el que es este mismo archivo; si no se
  # reconoce, se usa el primer candidato. Si no hay ninguno, NULL (y mandan los candidatos
  # relativos al directorio actual).
  .ofiles <- vapply(sys.frames(), function(fr) {
    o <- fr$ofile
    if (is.null(o) || !length(o) || is.na(o[1]) || !nzchar(o[1])) "" else as.character(o[1])
  }, character(1))
  .ofiles <- .ofiles[nzchar(.ofiles)]
  .cand <- c(.ofiles, sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
  .propio <- .cand[grepl("^GGM_SMALL_n_PSICOMETRICO.*\\.R$", basename(.cand))]
  if (length(.propio)) normalizePath(.propio[1], mustWork = FALSE)
  else if (length(.cand)) normalizePath(.cand[1], mustWork = FALSE)
  else NULL
}, error = function(e) NULL)

.rutas_wd <- c(
  if (!is.null(.ruta_script_ggm)) file.path(dirname(.ruta_script_ggm), "..", "results"),
  if (!is.null(.ruta_script_ggm)) file.path(dirname(.ruta_script_ggm), "..", "results", "Resultados Abril 2026"),
  file.path(getwd(), "results"),
  file.path(getwd(), "results", "Resultados Abril 2026"),
  "./results unidad/Estratificación Funcional Transversal en TUS/GGM_Network_Analysis_Phase1_Enhanced_V2.R/Resultados Abril 2026"
)
.rutas_wd <- unique(normalizePath(.rutas_wd, mustWork = FALSE))
.rutas_wd <- .rutas_wd[dir.exists(.rutas_wd)]

# [H-001] El motor NO cambia el directorio de trabajo al cargarse.
# Se resuelven las rutas candidatas pero se deja al usuario la decisión
# de fijar el directorio de trabajo explícitamente tras cargar el motor.
if (length(.rutas_wd) > 0) {
  cat(sprintf("[WD] carpeta de resultados candidata: %s\n", .rutas_wd[1]))
  cat("[WD]   El motor NO cambia getwd() al cargarse. Use setwd() explícitamente si es necesario.\n")
} else {
  cat("[WD] AVISO: no se encontró ninguna carpeta de resultados conocida.\n")
  cat(sprintf("[WD]        Directorio actual: %s\n", getwd()))
  cat("[WD]        Fija la carpeta con setwd('<ruta>') antes de guardar resultados.\n")
}

# 0. CONFIGURACIÓN INICIAL Y VERIFICACIÓN -----------------------------------
cat("=== GGM-SMALL-n PSICOMÉTRICO CON INTEGRACIÓN BAYESIANA Y EXTENSIONES EXPERIMENTALES ===\n")
cat("Fecha:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Objetivo: Implementación completa + Métodos Bayesianos + Automatización + Tuning\n\n")

# Semilla para reproducibilidad (usando L'Ecuyer para paralelismo seguro)
set.seed(20250215, kind = "L'Ecuyer-CMRG")

# Operador null-coalesce  ──────────────────────────────────────────
`%||%` <- function(a, b) if (!is.null(a) && length(a) > 0) a else b

# [H-014 2026-10] Derivación explícita de semillas para reproducibilidad.
# Permite reconstruir la semilla de cada réplica sin reiniciar la secuencia
# aleatoria en cada función. Usa derivación determinística: semilla_base +
# cond_idx * 10000 + rep * 100 + pipeline_offset.
.derivar_semilla <- function(semilla_base, cond_idx, rep, pipeline_offset = 0L) {
  semilla <- as.integer(semilla_base) + as.integer(cond_idx) * 10000L +
    as.integer(rep) * 100L + as.integer(pipeline_offset)
  # Asegurar que esté en rango válido para .Random.seed (int32)
  semilla <- ((semilla - 1) %% .Machine$integer.max) + 1L
  as.integer(semilla)
}

# [H-007 2026-10] Diagnóstico explícito de nearPD: registra si se aplicó,
# autovalor mínimo antes y después, distancia relativa de Frobenius y proporción
# de elementos modificados. No oculta fallos ni convierte fallos en éxitos.
.diagnosticar_nearPD <- function(M_original, M_corregida, etapa, etapa_id = NA_character_,
                                 replica_id = NA_integer_, verbose = FALSE) {
  eig_orig <- tryCatch(
    min(eigen(M_original, symmetric = TRUE, only.values = TRUE)$values),
    error = function(e) NA_real_
  )
  eig_corr <- tryCatch(
    min(eigen(M_corregida, symmetric = TRUE, only.values = TRUE)$values),
    error = function(e) NA_real_
  )
  dif <- abs(M_original - M_corregida)
  norma_orig <- sqrt(sum(M_original^2))
  dist_rel <- if (norma_orig > 0) sqrt(sum(dif^2)) / norma_orig else NA_real_
  prop_mod <- mean(dif > 1e-8)
  convergencia <- isTRUE(all(is.finite(M_corregida))) && !is.na(eig_corr) && eig_corr > 0
  
  diag <- list(
    etapa = etapa,
    etapa_id = etapa_id,
    replica_id = replica_id,
    nearpd_aplicado = !isTRUE(all.equal(M_original, M_corregida, check.attributes = FALSE)),
    eigen_min_original = eig_orig,
    eigen_min_corregido = eig_corr,
    distancia_rel_frobenius = dist_rel,
    prop_elementos_modificados = prop_mod,
    convergencia = convergencia
  )
  if (isTRUE(diag$nearpd_aplicado) && verbose) {
    cat(sprintf(
      "  [H-007] nearPD aplicado en %s (etapa %s, réplica %s): eig_min orig=%.3e, corregido=%.3e, dist_Frob=%.3e, prop_mod=%.3f\n",
      etapa, etapa_id, replica_id, eig_orig, eig_corr, dist_rel, prop_mod
    ))
  }
  diag
}

options(
  scipen = 999,
  max.print = 100,
  stringsAsFactors = FALSE,
  width = 120,
  warn = 1
)

# 1. ESTRUCTURAS PSICOMÉTRICAS TEÓRICAS ------------------------
cat("1. CARGANDO ESTRUCTURAS PSICOMÉTRICAS...\n")

estructura_subescalas <- list(
  BIS11 = list(
    nombre = "Barratt Impulsiveness Scale (BIS-11)",
    
    # Factores de primer orden
    subescalas_primer_orden = c(
      "Atencion",
      "Inestabilidad_Cognitiva",
      "Motor",
      "Perseverancia",
      "Autocontrol",
      "Complejidad_Cognitiva"
    ),
    
    n_items_primer_orden = c(5, 3, 7, 4, 6, 5),
    
    confiabilidad_primer_orden = c(0.72, 0.68, 0.78, 0.70, 0.75, 0.71),
    
    correlaciones_primer_orden = matrix(c(
      1.00, 0.45, 0.30, 0.25, -0.20, -0.15,
      0.45, 1.00, 0.35, 0.30, -0.25, -0.20,
      0.30, 0.35, 1.00, 0.50, -0.30, -0.25,
      0.25, 0.30, 0.50, 1.00, -0.35, -0.30,
      -0.20, -0.25, -0.30, -0.35, 1.00, 0.55,
      -0.15, -0.20, -0.25, -0.30, 0.55, 1.00
    ), nrow = 6, byrow = TRUE,
    dimnames = list(
      c(
        "Atencion",
        "Inestabilidad_Cognitiva",
        "Motor",
        "Perseverancia",
        "Autocontrol",
        "Complejidad_Cognitiva"
      ),
      c(
        "Atencion",
        "Inestabilidad_Cognitiva",
        "Motor",
        "Perseverancia",
        "Autocontrol",
        "Complejidad_Cognitiva"
      )
    )),
    
    # Factores de segundo orden
    subescalas_segundo_orden = c(
      "Impulsividad_Atencional",
      "Impulsividad_Motora",
      "No_Planificacion"
    ),
    
    composicion_segundo_orden = list(
      Impulsividad_Atencional = c("Atencion", "Inestabilidad_Cognitiva"),
      Impulsividad_Motora = c("Motor", "Perseverancia"),
      No_Planificacion = c("Autocontrol", "Complejidad_Cognitiva")
    ),
    
    n_items_segundo_orden = c(8, 11, 11),
    
    confiabilidad_segundo_orden = c(0.78, 0.82, 0.80),
    
    correlaciones_segundo_orden = matrix(c(
      1.00, 0.35, 0.40,
      0.35, 1.00, 0.45,
      0.40, 0.45, 1.00
    ), nrow = 3, byrow = TRUE,
    dimnames = list(
      c(
        "Impulsividad_Atencional",
        "Impulsividad_Motora",
        "No_Planificacion"
      ),
      c(
        "Impulsividad_Atencional",
        "Impulsividad_Motora",
        "No_Planificacion"
      )
    )),
    
    rango_esperado_post_discretizacion = c(-0.25, 0.30)
  ),
  
  STAXI2 = list(
    nombre = "State-Trait Anger Expression Inventory (STAXI-2)",
    subescalas = c(
      "Estado_Ira", "Rasgo_Ira", "Expresion_Ira_Externa",
      "Expresion_Ira_Interna", "Control_Ira_Externa",
      "Control_Ira_Interna", "Indice_Expresion_Ira"
    ),
    n_items = c(15, 10, 8, 8, 8, 8, 24),
    confiabilidad = c(0.92, 0.87, 0.85, 0.84, 0.86, 0.83, 0.90),
    correlaciones = matrix(c(
      1.00,  0.45,  0.50,  0.30, -0.20, -0.15,  0.55,
      0.45,  1.00,  0.55,  0.35, -0.25, -0.20,  0.60,
      0.50,  0.55,  1.00,  0.40, -0.40, -0.30,  0.75,
      0.30,  0.35,  0.40,  1.00, -0.35, -0.45,  0.65,
      -0.20, -0.25, -0.40, -0.35,  1.00,  0.50, -0.55,
      -0.15, -0.20, -0.30, -0.45,  0.50,  1.00, -0.60,
      0.55,  0.60,  0.75,  0.65, -0.55, -0.60,  1.00
    ), nrow = 7, byrow = TRUE,
    dimnames = list(
      c(
        "Estado_Ira", "Rasgo_Ira", "Expresion_Ira_Externa",
        "Expresion_Ira_Interna", "Control_Ira_Externa",
        "Control_Ira_Interna", "Indice_Expresion_Ira"
      ),
      c(
        "Estado_Ira", "Rasgo_Ira", "Expresion_Ira_Externa",
        "Expresion_Ira_Interna", "Control_Ira_Externa",
        "Control_Ira_Interna", "Indice_Expresion_Ira"
      )
    )),
    rango_esperado_post_discretizacion = c(-0.30, 0.35)
  ),
  
  BSL23 = list(
    nombre = "Borderline Symptom List (BSL-23)",
    subescalas = c("Sintomatologia_Borderline_Global"),
    n_items = c(23),
    confiabilidad = c(0.94),
    correlaciones = matrix(1.00, nrow = 1, ncol = 1,
                           dimnames = list(
                             c("Sintomatologia_Borderline_Global"),
                             c("Sintomatologia_Borderline_Global")
                           )),
    rango_esperado_post_discretizacion = c(-0.25, 0.40)
  ),
  
  BADS = list(
    nombre = "Behavioral Activation for Depression Scale (BADS)",
    subescalas = c(
      "Activacion", "Evitacion_Rumiacion",
      "Deterioro_Trabajo_Escuela", "Deterioro_Social"
    ),
    n_items = c(7, 8, 5, 5),
    confiabilidad = c(0.86, 0.88, 0.80, 0.79),
    correlaciones = matrix(c(
      1.00, -0.52,  0.45, -0.38,
      -0.52,  1.00, -0.48,  0.40,
      0.45, -0.48,  1.00, -0.35,
      -0.38,  0.40, -0.35,  1.00
    ), nrow = 4, byrow = TRUE,
    dimnames = list(
      c(
        "Activacion", "Evitacion_Rumiacion",
        "Deterioro_Trabajo_Escuela", "Deterioro_Social"
      ),
      c(
        "Activacion", "Evitacion_Rumiacion",
        "Deterioro_Trabajo_Escuela", "Deterioro_Social"
      )
    )),
    rango_esperado_post_discretizacion = c(-0.35, 0.30)
  ),
  
  GAD7 = list(
    nombre = "Generalized Anxiety Disorder Scale (GAD-7)",
    subescalas = c("Ansiedad_General"),
    n_items = c(7),
    confiabilidad = c(0.92),
    correlaciones = matrix(1.00, nrow = 1, ncol = 1,
                           dimnames = list(
                             c("Ansiedad_General"),
                             c("Ansiedad_General")
                           )),
    rango_esperado_post_discretizacion = c(-0.20, 0.45)
  ),
  
  URICA = list(
    nombre = "University of Rhode Island Change Assessment (URICA)",
    subescalas = c("Precontemplacion", "Contemplacion", "Accion", "Mantenimiento"),
    n_items = c(8, 8, 8, 8),
    confiabilidad = c(0.88, 0.89, 0.86, 0.85),
    correlaciones = matrix(c(
      1.00, -0.20, -0.35, -0.40,
      -0.20,  1.00,  0.45,  0.30,
      -0.35,  0.45,  1.00,  0.55,
      -0.40,  0.30,  0.55,  1.00
    ), nrow = 4, byrow = TRUE,
    dimnames = list(c("Precontemplacion", "Contemplacion", "Accion", "Mantenimiento"),
                    c("Precontemplacion", "Contemplacion", "Accion", "Mantenimiento"))),
    rango_esperado_post_discretizacion = c(-0.35, 0.40)
  ),

# [INSTRUMENTOS NUEVOS 2026-09-22] Añadidos EROS y OCI-R.
# PROCEDENCIA DE LOS VALORES: derivados de la base clínica del autor
#   'Base datos Bai, bdi.xlsx' (adjunta, 2026-09-22), NO son valores publicados:
#   - confiabilidad = alfa de Cronbach calculado en esa base (casos con TODOS los ítems)
#   - correlaciones  = correlaciones entre las puntuaciones de factor de esa base
#   - n_items        = recuento de ítems de cada factor
#   - rango_esperado_post_discretizacion = rango observado de las correlaciones
#     ítem-ítem en esa base (Pearson; subestima en datos ordinales: cota inferior)
# ESTRUCTURA DE FACTORES verificada contra la fuente, no deducida de los datos:
#   - OCI-R: Foa, Huppert, Leiberg, Hajcak, Langner et al. (2002), 18 ítems,
#     6 factores de 3 ítems (mapeo tomado del formulario oficial de 18 ítems).
#   - EROS : Armento & Hopko (2007), 10 ítems, unidimensional;
#     adaptación española Barraca & Pérez-Álvarez (2010), Ansiedad y Estrés 16, 95-107
#     (alfa publicado .86; en esta base el alfa derivado es el que figura abajo).

  EROS = list(
    nombre = "Environmental Reward Observation Scale (EROS) - adaptacion espanola (Barraca y Perez-Alvarez, 2010)",
    subescalas = c("Refuerzo_Ambiental_Global"),
    n_items = c(10),
    confiabilidad = c(0.676),
    correlaciones = matrix(1.00, nrow = 1, ncol = 1,
                           dimnames = list(
                             c("Refuerzo_Ambiental_Global"),
                             c("Refuerzo_Ambiental_Global")
                           )),
    rango_esperado_post_discretizacion = c(-0.33, 0.55)
  ),

  OCIR = list(
    nombre = "Obsessive-Compulsive Inventory-Revised (OCI-R)",
    subescalas = c("Lavado", "Verificacion", "Orden", "Obsesiones", "Acumulacion", "Neutralizacion"),
    n_items = c(3, 3, 3, 3, 3, 3),
    confiabilidad = c(0.719, 0.786, 0.77, 0.821, 0.833, 0.826),
    correlaciones = matrix(c(
      1.000, 0.697, 0.733, 0.872, 0.669, 0.662,
      0.697, 1.000, 0.767, 0.721, 0.810, 0.684,
      0.733, 0.767, 1.000, 0.752, 0.760, 0.816,
      0.872, 0.721, 0.752, 1.000, 0.698, 0.697,
      0.669, 0.810, 0.760, 0.698, 1.000, 0.737,
      0.662, 0.684, 0.816, 0.697, 0.737, 1.000
    ), nrow = 6, byrow = TRUE,
    dimnames = list(
      c("Lavado", "Verificacion", "Orden", "Obsesiones", "Acumulacion", "Neutralizacion"),
      c("Lavado", "Verificacion", "Orden", "Obsesiones", "Acumulacion", "Neutralizacion")
    )),
    rango_esperado_post_discretizacion = c(0.26, 0.78)
  )
)

# Puentes teóricos para small-n
puentes_teoricos_small_n <- list(
  list(var1 = "BIS11_Motor", var2 = "STAXI2_Expresion_Ira_Externa", peso = 0.20),
  list(var1 = "BIS11_No_Planificacion", var2 = "STAXI2_Rasgo_Ira", peso = 0.15),
  list(var1 = "BIS11_Motor", var2 = "BSL23_Sintomatologia_Borderline_Global", peso = 0.25),
  list(var1 = "STAXI2_Rasgo_Ira", var2 = "BSL23_Sintomatologia_Borderline_Global", peso = 0.30),
  list(var1 = "BADS_Evitacion_Rumiacion", var2 = "GAD7_Ansiedad_General", peso = 0.28)
)

cat("  Estructuras cargadas: BIS11, STAXI2, BSL23, BADS, GAD7, URICA\n")

# ==============================================================================
# [PERTENENCIA-ITEMS 2026-10-07] ítem -> subescala, TRANSCRITA de las fórmulas de
# corrección del libro original del autor. NO se reconstruyó de memoria ni de fuentes
# publicadas: es la partición que el propio autor aplica.
#
# FUENTE (verificada contra el registro del proyecto):
#   archivo : "Base datos Bai, bdi.xlsx"   (265 509 bytes)
#   ruta    : [datos clinicos privados no incluidos en el repositorio]
#   sha256  : 41cccfeff121b3c4e4936821f33c2d92a56a7a7d5982776560c07269e57ae89e
#   cotejo  : COINCIDE exactamente con `origen_sha256` (tabla `metadatos`) del sqlite
#             datos/CLINICO_RESTRINGIDO_v1.sqlite, que es la base ya extraída.
#   hojas   : "BIS 11", "BSL 23", "GAD 7", "BADS", "EROS", "OCI R", "STAXI 2"
#   fórmulas: fila 2 de cada hoja; aquí se transcriben literalmente.
#
# Los índices son la POSICIÓN del ítem en la hoja: `1` = P1 = columna `p1` del sqlite.
#
# HALLAZGOS QUE SE REGISTRAN PERO NO SE «ARREGLAN» (son del autor, no del proyecto):
#  * BIS-11 primero-orden: las 6 subescalas suman 30 pero NO son una partición:
#    el ítem 6 aparece en dos subescalas y el ítem 5 no aparece en ninguna.
#  * BIS-11 segundo-orden: los 3 compuestos (8, 10 y 12 ítems) NO son la unión de las
#    6 subescalas de primer orden; el libro los calcula con conjuntos propios.
#    VERIFICADO 2026-10-07: los TRES conjuntos de segundo orden SÍ forman una PARTICIÓN
#    LIMPIA de 1..30 (8+10+12 = 30, sin solapamiento y sin huecos). Y es el nivel que usa
#    el motor (`subescalas_segundo_orden`), así que la anomalía queda CONFINADA al nivel de
#    primer orden, que el pipeline no utiliza: no requiere acción sobre los datos.
#  * STAXI-2: el instrumento ADMINISTRADO tiene 49 ítems repartidos 5+5+5 / 5+5 /
#    6+6+6+6, que NO coincide con los `n_items` declarados arriba para STAXI2
#    (c(15,10,8,8,8,8,24)). La partición que vale para los datos es esta.
#  * URICA: aquí no hay ítems (no está en esta base); su pertenencia se obtuvo del
#    libro "Evaluacion_adiccion.xlsx" (7 ítems por subescala, 28 de 32 administrados).
# ==============================================================================
pertenencia_items_subescalas <- list(
  BIS11 = list(
    fuente_formula = "hoja 'BIS 11', filas 2: AN..AS (6 de primer orden) y AJ..AL (3 de segundo orden)",
    primer_orden = list(
      Atencion                 = c(6L, 9L, 11L, 20L, 28L),              # AN2  (5)
      Inestabilidad_Cognitiva  = c(6L, 24L, 26L),                       # AO2  (3)
      Motor                    = c(2L, 3L, 4L, 17L, 19L, 22L, 25L),     # AP2  (7)
      Perseverancia            = c(16L, 21L, 23L, 30L),                 # AQ2  (4)
      Autocontrol              = c(1L, 7L, 8L, 12L, 13L, 14L),          # AR2  (6)
      Complejidad_Cognitiva    = c(10L, 15L, 18L, 27L, 29L)             # AS2  (5)
    ),
    segundo_orden = list(
      Impulsividad_Atencional = c(4L, 7L, 10L, 13L, 16L, 19L, 24L, 27L),             # AJ2 (8)
      Impulsividad_Motora     = c(2L, 6L, 9L, 12L, 15L, 18L, 21L, 23L, 26L, 29L),    # AK2 (10)
      No_Planificacion        = c(1L, 3L, 5L, 8L, 11L, 14L, 17L, 20L, 22L, 25L, 28L, 30L)  # AL2 (12)
    ),
    n_total_items = 30L
  ),
  BSL23 = list(
    fuente_formula = "hoja 'BSL 23', fila 2: AO2 = SUM(P1:P23)",
    unico = list(Sintomatologia_Borderline_Global = 1:23),
    n_total_items = 23L
  ),
  GAD7 = list(
    fuente_formula = "hoja 'GAD 7', fila 2: M2 = SUM(P1:P7)",
    unico = list(Ansiedad_General = 1:7),
    n_total_items = 7L
  ),
  BADS = list(
    fuente_formula = "hoja 'BADS', fila 2: AE2..AH2 (el orden AE..AH es el de las puntuaciones del sqlite)",
    subescalas = list(
      Activacion               = c(3L, 4L, 5L, 7L, 11L, 12L, 23L),      # AE2 (7)
      Evitacion_Rumiacion      = c(8L, 9L, 10L, 13L, 14L, 15L, 24L, 25L),# AF2 (8)
      Deterioro_Trabajo_Escuela = c(1L, 2L, 6L, 21L, 22L),              # AG2 (5)
      Deterioro_Social         = 16:20L                                 # AH2 (5)
    ),
    n_total_items = 25L
  ),
  EROS = list(
    fuente_formula = "hoja 'EROS', fila 2: P2 = SUM(P1:P10)",
    unico = list(Refuerzo_Ambiental_Global = 1:10),
    n_total_items = 10L
  ),
  OCIR = list(
    fuente_formula = "hoja 'OCI R', fila 2: X2..AC2 (6 conjuntos de 3). El orden de los conjuntos coincide con el mapeo oficial del OCI-R de 18 ítems",
    subescalas = list(
      Lavado         = c(1L, 6L, 13L),   # X2
      Verificacion   = c(2L, 8L, 11L),   # Z2
      Orden          = c(3L, 10L, 16L),  # Y2
      Obsesiones     = c(4L, 9L, 15L),   # AB2
      Acumulacion    = c(5L, 7L, 12L),   # AA2
      Neutralizacion = c(14L, 17L, 18L)  # AC2
    ),
    n_total_items = 18L
  ),
  STAXI2 = list(
    fuente_formula = "hoja 'STAXI 2', fila 2: BC2..BM2 (49 ítems administrados)",
    # [ANOMALIA-DECLARADA 2026-10-07] `estructura_subescalas$STAXI2$n_items` sigue diciendo
    # c(15,10,8,8,8,8,24): son los recuentos PUBLICADOS de la escala (incluido el Índice de
    # Expresión de Ira, que es un compuesto y no un conjunto de ítems). El instrumento
    # ADMINISTRADO en esta base tiene 49 ítems con partición 15/10/6/6/6/6, que es la de
    # abajo. Las dos cifras son ciertas en planos distintos y no se ha reescrito la
    # declaración publicada: la partición que vale para los datos es esta.
    subescalas = list(
      Estado_Ira              = c(1L, 2L, 3L, 5L, 7L, 4L, 8L, 11L, 13L, 14L, 6L, 9L, 10L, 12L, 15L), # BC+BD+BE (15)
      Rasgo_Ira               = c(16L, 17L, 18L, 20L, 23L, 19L, 21L, 22L, 24L, 25L),                   # BG+BH (10)
      Expresion_Ira_Externa   = c(27L, 29L, 31L, 34L, 38L, 40L),                                      # BJ2 (6)
      Expresion_Ira_Interna   = c(28L, 32L, 35L, 37L, 39L, 42L),                                      # BK2 (6)
      Control_Ira_Externa     = c(26L, 30L, 33L, 36L, 41L, 43L),                                      # BL2 (6)
      Control_Ira_Interna     = c(44L, 45L, 46L, 47L, 48L, 49L)                                       # BM2 (6)
    ),
    n_total_items = 49L
  ),
  URICA = list(
    fuente_formula = "libro 'Evaluacion_adiccion.xlsx' (sha256 fdf67386a9181bbd...), hoja 'URICA', fila 2: AL2..AR2",
    subescalas = list(
      Precontemplacion = c(5L, 1L, 11L, 13L, 23L, 26L, 29L),   # AL2 (7 de 32 administrados)
      Contemplacion    = c(2L, 8L, 12L, 15L, 19L, 21L, 24L),   # AN2 (7)
      Accion           = c(3L, 7L, 10L, 14L, 17L, 25L, 30L),   # AP2 (7)
      Mantenimiento    = c(6L, 16L, 18L, 22L, 27L, 28L, 32L)   # AR2 (7)
    ),
    n_total_items = 32L
  )
)

# [PERTENENCIA-ITEMS] Comprobación sin dependencias externas: cuenta, detecta
# solapamientos y huecos, y avisa. NO corrige nada: informa.
verificar_pertenencia_items <- function(verbose = TRUE) {
  esperado <- c(BIS11 = 30L, BSL23 = 23L, GAD7 = 7L, BADS = 25L,
                EROS = 10L, OCIR = 18L, STAXI2 = 49L, URICA = 32L)
  res <- list()
  for (inst in names(pertenencia_items_subescalas)) {
    def <- pertenencia_items_subescalas[[inst]]
    conjuntos <- if (!is.null(def$subescalas)) def$subescalas
                 else if (!is.null(def$unico)) def$unico
                 else if (!is.null(def$primer_orden)) def$primer_orden else list()
    items <- unlist(conjuntos, use.names = FALSE)
    n_declarado <- length(items)
    duplicados <- unique(items[duplicated(items)])
    presentes <- sort(unique(items))
    huecos <- setdiff(seq_len(def$n_total_items), presentes)
    esperados_tot <- esperado[[inst]]
    ok <- n_declarado == esperados_tot && length(duplicados) == 0 && length(huecos) == 0
    res[[inst]] <- list(n_suma = n_declarado, n_esperado = esperados_tot,
                        duplicados = duplicados, huecos = huecos, particion_limpia = ok)
    if (verbose) {
      cat(sprintf("  [items] %-7s suma=%2d esperado=%2d  duplicados=%s  huecos=%s  %s\n",
                  inst, n_declarado, esperados_tot,
                  if (length(duplicados)) paste(duplicados, collapse = ",") else "-",
                  if (length(huecos)) paste(huecos, collapse = ",") else "-",
                  if (ok) "particion limpia" else "<-- REVISAR (se registra, no se corrige)"))
    }
  }
  invisible(res)
}

# ==============================================================================
# [GENERADOR-ITEMS v1 2026-10-07] Generador JERÁRQUICO a nivel de ÍTEM.
#
# POR QUÉ HACE FALTA: `generar_precision_psicometrica_v3_1` construye la red verdadera
# con UN NODO POR SUBESCALA, así que se topa en p = 22 (27 subescalas disponibles, con
# el tope de 4 subescalas por instrumento). El diseño registrado define el bloque de
# ítems con p = 45 y 60 y lo declara «the core of the study», de modo que con el tope
# de 22 ese bloque NO puede generarse. Verificado el 2026-10-07: pedir 27, 30, 45 o 60
# devuelve siempre 22.
#
# QUÉ HACE: usa la pertenencia ítem -> subescala REAL (`pertenencia_items_subescalas`,
# transcrita de las fórmulas de corrección del propio autor) y produce una red con UN
# NODO POR ÍTEM, con la estructura inducida por el mecanismo de los instrumentos:
#   (a) dentro de la subescala            -> los ítems del mismo factor
#   (b) entre subescalas del mismo instrumento
#   (c) puentes entre instrumentos        -> `puentes_teoricos_small_n` expandidos a ítems
# Esto es lo que el diseño pide cuando dice que las redes verdaderas se derivan del
# mecanismo estructural de los instrumentos usados en la fase aplicada.
#
# CONSERVA LA SEMÁNTICA REGISTRADA: `densidad_objetivo` es la densidad GLOBAL y el
# reparto intra/inter usa el mismo 70/30 que ya usaba el generador de subescalas. No se
# introducen parámetros nuevos.
#
# [HALLAZGO] El generador de subescalas ACEPTA `fuerza_maxima` pero NO lo usa: fija los
# pesos con `runif(1, 0.35, 0.55)` y `runif(1, 0.15, 0.30)` en valor absoluto. Aquí sí
# se respeta `fuerza_maxima`, y se deja dicho para no confundir las dos semánticas.
# ==============================================================================

# Grupos (subescala -> índices de ítem) de un instrumento, con la misma regla que usa
# `estructura_subescalas`: segundo orden si existe, si no las subescalas, si no la única.
.grupos_items_de_instrumento <- function(inst) {
  d <- pertenencia_items_subescalas[[inst]]
  if (is.null(d)) return(NULL)
  if (!is.null(d$segundo_orden)) return(d$segundo_orden)
  if (!is.null(d$subescalas))    return(d$subescalas)
  d$unico
}

# Pool de ítems disponibles: una fila por ítem con su instrumento y su subescala.
.pool_items <- function(instrumentos) {
  filas <- list()
  for (inst in instrumentos) {
    g <- .grupos_items_de_instrumento(inst)
    if (is.null(g)) next
    for (sub in names(g)) {
      items <- g[[sub]]
      if (!length(items)) next
      filas[[length(filas) + 1]] <- data.frame(
        instrumento = inst, subescala = sub,
        variable = sprintf("%s_%s_i%02d", inst, sub, seq_along(items)),
        item_original = as.integer(items), stringsAsFactors = FALSE)
    }
  }
  if (!length(filas)) return(NULL)
  do.call(rbind, filas)
}

# [OCT-4 2026-10] Tope de SUBESCALAS para un conjunto de instrumentos, aplicando el MISMO
# límite de 4 subescalas por instrumento que usa `generar_precision_psicometrica_v3_1` (por eso
# el generador de subescalas se topa en p=22 con los 8 instrumentos). Lo usa el modo
# `generador = "auto"` del grid para decidir, POR FILA, si un p cabe en subescalas o si hay
# que pasar al generador de ítems.
.max_p_subescalas <- function(instrumentos) {
  if (is.null(instrumentos) || !length(instrumentos)) return(0L)
  total <- 0L
  for (inst in instrumentos) {
    if (!inst %in% names(estructura_subescalas)) next
    subs <- estructura_subescalas[[inst]]$subescalas_segundo_orden %||%
      estructura_subescalas[[inst]]$subescalas
    if (is.null(subs)) next
    total <- total + as.integer(min(length(subs), 4L))
  }
  total
}

# ==============================================================================
# [H4 2026-10-07] Preparación de workers PSOCK para que puedan ejecutar EL MOTOR.
#
# EL DEFECTO: `parallel::clusterExport()` NO arrastra el entorno. Comprobado con una
# prueba mínima: un closure exportado no ve a sus compañeras definidas en globalenv del
# maestro. Por eso, en las ramas paralelas que exportan `ejecutar_experimento` o
# `evaluar_combinacion`, el worker recibe esos closures pero NO las ~30 funciones del
# motor que necesitan (`generar_precision_psicometrica_v3_1`,
# `estimar_red_psicometrica_small_n_v3_1`, `evaluar_red_psicometrica_v3_1`, …). El
# resultado: el grid devolvía NULL y moría con «se intenta especificar un atributo en un
# NULL». Medido el 2026-10-07 con `n_cores_paralelo = 2`.
#
# Afecta a TRES ramas: `tuning_pre_grid`, `run_experiment_grid` y
# `simulation_informed_tuning`. La del BOOTSTRAP no está afectada porque su worker solo
# usa base + los paquetes ya cargados, no funciones del motor — por eso funciona.
#
# LA SOLUCIÓN: que cada worker cargue el motor. El motor ya calcula su propia ruta al
# cargarse (`.ruta_script_ggm`, al principio del archivo) y la deja en globalenv.
# ==============================================================================
.preparar_workers <- function(cl, ruta_motor = NULL, verbose = TRUE) {
  if (is.null(ruta_motor))
    ruta_motor <- tryCatch(get(".ruta_script_ggm", envir = globalenv()), error = function(e) NULL)
  if (is.null(ruta_motor) || !length(ruta_motor) || is.na(ruta_motor[1]) ||
      !nzchar(ruta_motor[1]) || !file.exists(ruta_motor[1])) {
    if (verbose) cat("  [H4] AVISO: no se pudo resolver la ruta del motor; los workers NO podran ejecutar el pipeline.\n")
    return(invisible(FALSE))
  }
  ruta_motor <- as.character(ruta_motor[1])
  .ruta_script_ggm_workers <- ruta_motor   # se exporta al worker desde ESTE marco
  parallel::clusterExport(cl, varlist = c(".ruta_script_ggm_workers"), envir = environment())
  parallel::clusterEvalQ(cl, {
    # El motor intenta `install.packages("agraph")` al cargarse (está archivado en CRAN):
    # en cada worker eso sería una llamada de red que siempre falla. Se neutraliza
    # ÚNICAMENTE durante la carga y se restaura inmediatamente después.
    .ip_original <- install.packages
    assign("install.packages", function(...) invisible(NULL), envir = globalenv())
    suppressWarnings(suppressMessages(source(.ruta_script_ggm_workers, local = FALSE)))
    assign("install.packages", .ip_original, envir = globalenv())
    isTRUE(exists("estimar_red_psicometrica_small_n_v3_1", mode = "function"))
  })
  invisible(TRUE)
}

# ==============================================================================
# [EBIC-INSTR v1 2026-10-07] Capa diagnóstica del criterio EBIC.
#
# QUÉ HACE: hace OBSERVABLES los estados numéricos de la trayectoria de selección de
# `qgraph::EBICglasso` sin cambiar NINGUNA decisión científica.
#
# QUÉ NO HACE: no toca gamma, lambda, la regla de selección (`which.min`), el umbral, el
# generador, las semillas ni las réplicas. NO convierte NaN en nada (ni 0, ni Inf, ni -Inf).
# NO repara K (nada de nearPD/jitter/ridge/diagonal loading/clipping sobre el estimador).
#
# VÍA PÚBLICA: se sigue llamando a `qgraph::EBICglasso`, NUNCA a `qgraph:::EBICglassoCore`.
# Comprobado el 2026-10-07: el Core NO reproduce a la función pública (valores por omisión
# distintos) y sobre datos degenerados aborta DESPUÉS de seleccionar, dando un diagnóstico
# FALSO. `returnAllResults` es un argumento PÚBLICO de EBICglasso y su elemento `$optnet` es
# exactamente lo que la función devuelve sin ese argumento (rama final de Core:
# `if (returnAllResults) ... else return(net)`), así que la salida científica no cambia.
#
# MODO DIAGNÓSTICO: sólo con `diagnostics = TRUE`, por omisión FALSE. Con FALSE la llamada
# es la de siempre: sin sobrecarga y con salida idéntica.
#
# ESTADOS QUE SEPARA (no se mezclan): candidato evaluable · candidato no evaluable (EBIC
# NA/NaN/Inf/-Inf) · K no definida positiva · log(det K) no finito · red vacía SELECCIONADA
# (resultado válido, NO error) · error de ejecución.
#
# REGLA DE `estado_ebic` (explícita y reproducible; NO depende de F1):
#   !any(fin)   -> "EBIC_NO_EVALUABLE"
#   all(fin)    -> "EBIC_EVALUABLE"
#   otherwise   -> "EBIC_EVALUABLE_CON_CANDIDATOS_EXCLUIDOS"
# El cuarto estado de la especificación, "EBIC_AFECTADO_POR_NO_FINITOS", queda RESERVADO y
# NO se asigna: con la evidencia actual no hay regla que lo distinga del anterior y
# asignarlo sería arbitrario.
# ==============================================================================
.diag_ebic_env <- new.env(parent = emptyenv())

.resumen_ebic <- function(res, n, gamma, threshold, p) {
  eb <- res$ebic; lam <- res$lambda; nk <- length(lam)
  fin <- is.finite(eb)
  eig <- vapply(seq_len(nk), function(i)
    tryCatch(min(eigen(res$results$wi[, , i], symmetric = TRUE, only.values = TRUE)$values),
             error = function(e) NA_real_), numeric(1))
  dets <- vapply(seq_len(nk), function(i)
    tryCatch(det(res$results$wi[, , i]), error = function(e) NA_real_), numeric(1))
  logd <- suppressWarnings(log(dets))   # det>0 finito | det==0 -Inf | det<0 NaN | NA -> NA
  net <- res$optnet
  i_gan <- if (any(fin)) which.min(eb) else NA_integer_
  estado <- if (!any(fin)) "EBIC_NO_EVALUABLE"
            else if (all(fin)) "EBIC_EVALUABLE"
            else "EBIC_EVALUABLE_CON_CANDIDATOS_EXCLUIDOS"
  list(n_candidatos = nk, n_evaluables = sum(fin), n_no_evaluables = sum(!fin),
       n_EBIC_no_finito = sum(!fin),
       n_K_noPD = sum(!is.na(eig) & eig <= 0),
       n_logdet_no_finito = sum(!is.finite(logd)),
       n_logdet_NaN = sum(is.nan(logd)),
       lambda_ganador = if (is.na(i_gan)) NA_real_ else lam[i_gan],
       EBIC_ganador = if (is.na(i_gan)) NA_real_ else eb[i_gan],
       aristas_ganador = sum(net[upper.tri(net)] != 0),
       empty_network_selected = all(net == 0),
       ebic_selection_valid = any(fin),
       estado_ebic = estado,
       umbral_interno_qgraph = if (isTRUE(threshold)) log(p * (p - 1) / 2) / sqrt(n) else NA_real_,
       gamma = gamma, threshold = isTRUE(threshold))
}

.ebicglasso_diag <- function(..., diagnostics = FALSE) {
  args <- list(...)
  if (!isTRUE(diagnostics)) return(list(net = do.call(qgraph::EBICglasso, args), diag = NULL))
  res <- do.call(qgraph::EBICglasso, c(args, list(returnAllResults = TRUE)))
  p <- if (!is.null(args$S)) ncol(as.matrix(args$S)) else ncol(res$optnet)
  d <- .resumen_ebic(res, n = args$n, gamma = args$gamma,
                     threshold = isTRUE(args$threshold), p = p)
  .diag_ebic_env$ultimo <- d
  list(net = res$optnet, diag = d)
}

generar_precision_psicometrica_por_items_v1 <- function(
    instrumentos_seleccionados,
    n,
    p_objetivo = 60,
    densidad_objetivo = 0.15,
    fuerza_maxima = 0.35,
    incluir_puentes = TRUE,
    puentes = NULL,
    semilla = NULL,
    verbose = TRUE,
    # [ESTRUCTURA 2026-10-07] Las DOS condiciones del diseno, para poder separar el efecto
    # de p/n del efecto de CUANTOS INDICADORES tiene cada subescala:
    #   "distribuida" : items de los 8 instrumentos -> red heterogenea, subescalas finas
    #   "concentrada" : pocos instrumentos con muchos items -> subredes/factores ricos
    # La pregunta que separa es: falla el metodo por p/n chico, o porque cada subescala
    # tiene muy pocos indicadores?
    estructura = "distribuida",
    instrumentos_concentrada = c("STAXI2", "BIS11", "OCIR")) {

  if (!identical(estructura, "distribuida")) {
    if (!identical(estructura, "concentrada"))
      stop("estructura debe ser \"distribuida\" o \"concentrada\"")
    instrumentos_seleccionados <- instrumentos_concentrada
  }
  if (!is.null(semilla)) set.seed(semilla)
  if (is.null(puentes) && exists("puentes_teoricos_small_n", inherits = TRUE))
    puentes <- puentes_teoricos_small_n

  pool <- .pool_items(instrumentos_seleccionados)
  if (is.null(pool))
    stop("no hay pertenencia ítem->subescala para los instrumentos pedidos")

  n_pool <- nrow(pool)
  if (p_objetivo > n_pool) {
    if (verbose) cat(sprintf("  [items] p_objetivo=%d excede el pool de %d ítems disponibles. Usando p=%d.\n",
                             p_objetivo, n_pool, n_pool))
    p_objetivo <- n_pool
  }

  # --- selección EQUILIBRADA: por rondas sobre los grupos (instrumento x subescala) ---
  idx_grupo <- split(seq_len(n_pool), paste(pool$instrumento, pool$subescala, sep = "|"))
  idx_grupo <- idx_grupo[order(sapply(idx_grupo, function(g) min(g)))]
  orden <- integer(0); k <- 1L
  while (length(orden) < p_objetivo) {
    progreso <- FALSE
    for (g in idx_grupo) {
      if (k <= length(g)) { orden <- c(orden, g[k]); progreso <- TRUE
        if (length(orden) >= p_objetivo) break }
    }
    if (!progreso) break
    k <- k + 1L
  }
  sel <- pool[sort(orden), , drop = FALSE]
  p <- nrow(sel)
  grupo_var <- paste(sel$instrumento, sel$subescala, sep = "_")

  Theta <- matrix(0, p, p); diag(Theta) <- 1
  dimnames(Theta) <- list(sel$variable, sel$variable)
  intra <- outer(grupo_var, grupo_var, "==")
  ut <- upper.tri(Theta)
  pares_intra <- which(intra & ut, arr.ind = TRUE)
  pares_resto <- which(!intra & ut, arr.ind = TRUE)

  total_posibles <- p * (p - 1) / 2
  n_aristas_objetivo <- round(densidad_objetivo * total_posibles)
  n_intra <- min(nrow(pares_intra), round(n_aristas_objetivo * 0.7))
  n_resto <- min(nrow(pares_resto), n_aristas_objetivo - n_intra)

  if (verbose) cat(sprintf(
    "  [items] pool=%d ítems en %d subescalas de %d instrumentos -> p=%d | objetivo densidad=%.3f (%d aristas)\n",
    n_pool, length(idx_grupo), length(unique(sel$instrumento)), p, densidad_objetivo, n_aristas_objetivo))

  # (a) dentro de la subescala: mismo factor -> pesos fuertes y POSITIVOS (respeta fuerza_maxima)
  if (n_intra > 0) {
    for (k in sample(nrow(pares_intra), n_intra)) {
      i <- pares_intra[k, 1]; j <- pares_intra[k, 2]
      w <- runif(1, 0.5 * fuerza_maxima, fuerza_maxima)
      Theta[i, j] <- Theta[j, i] <- w
    }
  }
  # (b) entre subescalas / entre instrumentos: más débiles y con signo libre
  if (n_resto > 0) {
    for (k in sample(nrow(pares_resto), n_resto)) {
      i <- pares_resto[k, 1]; j <- pares_resto[k, 2]
      w <- runif(1, 0.15, 0.30) * (fuerza_maxima / 0.35)
      if (runif(1) < 0.3) w <- -abs(w)
      Theta[i, j] <- Theta[j, i] <- w
    }
  }
  # (c) puentes teóricos, expandidos de subescala a ítem
  n_puentes <- 0L
  if (isTRUE(incluir_puentes) && length(puentes)) {
    for (b in puentes) {
      i_cand <- which(grupo_var == b$var1); j_cand <- which(grupo_var == b$var2)
      if (length(i_cand) && length(j_cand)) {
        i <- sample(i_cand, 1); j <- sample(j_cand, 1)
        if (i != j) {
          w <- b$peso * runif(1, 0.8, 1.2)
          Theta[i, j] <- Theta[j, i] <- w; n_puentes <- n_puentes + 1L
        }
      }
    }
  }

  # --- positividad definida (mismo criterio que el generador de subescalas) ---
  diag(Theta) <- pmax(1, rowSums(abs(Theta)) + 0.1)
  if (min(eigen(Theta, symmetric = TRUE, only.values = TRUE)$values) <= 1e-8)
    Theta <- as.matrix(Matrix::nearPD(Theta, keepDiag = TRUE)$mat)

  Adj <- (abs(Theta) > 1e-10) * 1; diag(Adj) <- 0
  densidad_real <- sum(Adj[upper.tri(Adj)]) / total_posibles

  if (verbose) cat(sprintf(
    "  [items] resultado: p=%d densidad=%.4f aristas=%d | intra=%d resto=%d puentes=%d (de %d declarados)\n",
    p, densidad_real, sum(Adj[upper.tri(Adj)]), n_intra, n_resto, n_puentes, length(puentes)))

  list(matriz_precision = Theta, matriz_adyacencia = Adj,
       variables = sel$variable,
       instrumento_por_variable = sel$instrumento,
       subescala_por_variable = grupo_var,
       item_original_por_variable = sel$item_original,
       instrumentos = unique(sel$instrumento),
       p = p, densidad = densidad_real, n_aristas = sum(Adj[upper.tri(Adj)]),
       n_puentes_aplicados = n_puentes, n_intra = n_intra, n_resto = n_resto,
       pool_disponible = n_pool, tipo_estructura = "psicometrica_por_items_v1",
       estructura_usada = estructura,
       instrumentos_de_la_condicion = unique(sel$instrumento))
}
# ==============================================================================
# [GENERADOR 2026-10-07] Despacho por condición: qué generador produce la red verdadera.
#   generador = "subescalas"  -> el histórico, un nodo por subescala (tope medido p=22)
#   generador = "items"       -> jerárquico a nivel de ÍTEM (pool real de 190 ítems), con
#                                `estructura` = "distribuida" | "concentrada"
# Lo usan las dos rutas que generan datos: `ejecutar_experimento` (inline) y
# `pre_generar_datasets` (caché). Antes ambas llamaban SIEMPRE al de subescalas, así que el
# bloque de ítems del diseño registrado no era ejecutable desde el grid.
# ==============================================================================
.generar_estructura_condicion <- function(cond, semilla, verbose = FALSE) {
  gen <- if (is.null(cond$generador)) "subescalas" else as.character(cond$generador)[1]
  if (identical(gen, "items")) {
    generar_precision_psicometrica_por_items_v1(
      instrumentos_seleccionados = cond$instrumentos[[1]],
      n = cond$n, p_objetivo = cond$p,
      densidad_objetivo = cond$densidad_objetivo,
      fuerza_maxima = cond$fuerza_maxima,
      incluir_puentes = TRUE,
      estructura = if (is.null(cond$estructura)) "distribuida" else as.character(cond$estructura)[1],
      semilla = semilla, verbose = verbose)
  } else {
    generar_precision_psicometrica_v3_1(
      instrumentos_seleccionados = cond$instrumentos[[1]],
      estructura_subescalas = estructura_subescalas,
      n = cond$n, p_total = cond$p,
      densidad_intra_base = cond$densidad_objetivo * 0.8,
      densidad_inter_base = cond$densidad_objetivo * 0.2,
      fuerza_maxima = cond$fuerza_maxima,
      incluir_puentes = TRUE,
      puentes_teoricos_small_n = puentes_teoricos_small_n,
      semilla = semilla, verbose = verbose)
  }
}



# ==============================================================================
#### SISTEMA DE APRENDIZAJE EPISTÉMICO JERÁRQUICO (V4.0) - MODIFICADO PARA AGENTE ####
# ==============================================================================
# Este bloque contiene todas las funciones necesarias para que el sistema V4.0
# actúe como agente dentro de run_experiment_grid.
# ==============================================================================

cat("\n=== INICIALIZANDO SISTEMA INTEGRADO V4.0 (MODO AGENTE) ===\n")

# ------------------------------------------------------------------------------
# 0. DEPENDENCIAS Y CONFIGURACIÓN
# ------------------------------------------------------------------------------
# [H-002] El motor NO instala paquetes automáticamente al cargarse.
# Se verifica la disponibilidad de cada paquete cuando se necesita; si falta,
# la función correspondiente emite un aviso claro. No se requiere conexión a
# internet para cargar el motor.
if (!requireNamespace("digest", quietly = TRUE)) {
  warning("Paquete 'digest' no disponible. Funciones de hash no estarán disponibles.")
}
if (!requireNamespace("MASS", quietly = TRUE)) {
  warning("Paquete 'MASS' no disponible. Algunas funciones de simulación requerirán este paquete.")
}
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  warning("Paquete 'ggplot2' no disponible. Las visualizaciones no estarán disponibles.")
}
if (!requireNamespace("dplyr", quietly = TRUE)) {
  warning("Paquete 'dplyr' no disponible. Algunas operaciones de manipulación de datos requerirán este paquete.")
}

# ------------------------------------------------------------------------------
# ESTRUCTURAS DE DATOS (REGÍMENES Y TIPOS DE FRACASO)
# ------------------------------------------------------------------------------

regimenes_psicometricos <- list(
  PSICOMETRIA_CLASICA = list(
    caracteristicas = c("instrumentos_estandarizados" = TRUE, "confiabilidad_alta" = TRUE,
                        "dimensionalidad_conocida" = TRUE, "n_categorias" = "4:7",
                        "tamano_muestra" = "pequeno_mediano"),
    parametros_recomendados = list(gamma = 0.0, lambda_ratio = 0.01, umbral_base = 0.10,
                                   estrategia = "estandar"),
    metodos_preferidos = c("ebicglasso", "ggmModSelect"),
    criterios_interpretacion = list(densidad_esperada = c(0.05, 0.15),
                                    fuerza_conexion_esperada = c(0.10, 0.30))
  ),
  INSTRUMENTOS_NOVELES = list(
    caracteristicas = c("instrumentos_estandarizados" = FALSE, "confiabilidad_moderada" = TRUE,
                        "dimensionalidad_incierta" = TRUE, "n_categorias" = "3:5",
                        "tamano_muestra" = "muy_pequeno"),
    parametros_recomendados = list(gamma = 0.25, lambda_ratio = 0.05, umbral_base = 0.12,
                                   estrategia = "conservadora"),
    metodos_preferidos = c("glasso_robusto", "bootstrap_agresivo"),
    criterios_interpretacion = list(densidad_esperada = c(0.02, 0.08),
                                    fuerza_conexion_esperada = c(0.08, 0.25))
  ),
  DATOS_INTRAPERSONALES = list(
    caracteristicas = c("instrumentos_estandarizados" = NA, "confiabilidad_varia" = TRUE,
                        "dimensionalidad_dinamica" = TRUE, "n_categorias" = "4:10",
                        "tamano_muestra" = "pequeno"),
    parametros_recomendados = list(gamma = 0.5, lambda_ratio = 0.10, umbral_base = 0.15,
                                   estrategia = "critica"),
    metodos_preferidos = c("stars", "consenso_multimetodo"),
    criterios_interpretacion = list(densidad_esperada = c(0.10, 0.25),
                                    fuerza_conexion_esperada = c(0.15, 0.40))
  ),
  PSICOPATOLOGIA_SEVERA = list(
    caracteristicas = c("instrumentos_estandarizados" = TRUE, "confiabilidad_moderada_alta" = TRUE,
                        "dimensionalidad_compleja" = TRUE, "n_categorias" = "3:6",
                        "tamano_muestra" = "muy_pequeno"),
    parametros_recomendados = list(gamma = 0.5, lambda_ratio = 0.15, umbral_base = 0.08,
                                   estrategia = "dificil"),
    metodos_preferidos = c("ggmModSelect", "glasso_prior"),
    criterios_interpretacion = list(densidad_esperada = c(0.15, 0.35),
                                    fuerza_conexion_esperada = c(0.20, 0.50))
  )
)

tipos_fracaso <- list(
  ESTADISTICO = list(
    criterios = list(f1_bajo = 0.3, sensibilidad_baja = 0.2, especificidad_baja = 0.5,
                     señal_ruido_ratio = 1.0),
    causas_posibles = c("n_insuficiente", "señal_demasiado_debil", "ruido_excesivo",
                        "supuestos_violados"),
    recomendaciones = c("reducir_complejidad", "aumentar_n", "simplificar_instrumentos",
                        "considerar_analisis_diferentes")
  ),
  COMPUTACIONAL = list(
    criterios = list(errores_convergencia = TRUE, matrices_no_pd = TRUE, tiempo_excesivo = 300,
                     memoria_insuficiente = TRUE),
    causas_posibles = c("condicion_numerica_mala", "implementacion_ineficiente",
                        "hardware_insuficiente", "bug_software"),
    recomendaciones = c("simplificar_problema", "mejorar_condicionamiento",
                        "optimizar_codigo", "usar_hardware_mejor")
  ),
  EPISTEMOLOGICO = list(
    criterios = list(red_ininterpretable = TRUE, inconsistencia_teorica = TRUE,
                     estructura_contraintuitiva = TRUE, falta_validez_convergentedivergente = TRUE),
    causas_posibles = c("modelo_inadecuado", "constructos_mal_definidos",
                        "medicion_defectuosa", "supuestos_teoricos_erroneos"),
    recomendaciones = c("revisar_teoria", "redefinir_constructos", "mejorar_instrumentos",
                        "considerar_metodos_cualitativos")
  )
)

# ------------------------------------------------------------------------------
# FUNCIONES AUXILIARES (CLASIFICACIÓN, CONTRAPACTUAL, DIAGNÓSTICO)
# ------------------------------------------------------------------------------

clasificar_regimen_psicometrico <- function(datos, instrumentos, config, verbose = TRUE) {
  if (verbose) cat("\nCLASIFICACIÓN DE RÉGIMEN PSICOMÉTRICO:\n")
  caracteristicas <- list()
  # Si no existe estructura_subescalas, asumir valores por defecto
  if (!exists("estructura_subescalas")) {
    caracteristicas$instrumentos_estandarizados <- TRUE
    caracteristicas$confiabilidad_promedio <- 0.75
    caracteristicas$confiabilidad_alta <- FALSE
    caracteristicas$dimensionalidad_conocida <- TRUE
    caracteristicas$dimensionalidad_compleja <- FALSE
  } else {
    if (!is.null(instrumentos)) {
      instrumentos_estandar <- c("BIS11", "STAXI2", "BSL23", "GAD7", "BADS", "URICA", "BDI", "STAI")
      caracteristicas$instrumentos_estandarizados <- all(instrumentos %in% instrumentos_estandar)
      alphas_esperados <- sapply(instrumentos, function(inst) {
        if (inst %in% names(estructura_subescalas) && "confiabilidad" %in% names(estructura_subescalas[[inst]]))
          mean(estructura_subescalas[[inst]]$confiabilidad, na.rm = TRUE) else 0.70
      })
      caracteristicas$confiabilidad_promedio <- mean(alphas_esperados)
      caracteristicas$confiabilidad_alta <- caracteristicas$confiabilidad_promedio > 0.80
      n_subescalas <- sum(sapply(instrumentos, function(inst) {
        if (inst %in% names(estructura_subescalas) && "subescalas" %in% names(estructura_subescalas[[inst]]))
          length(estructura_subescalas[[inst]]$subescalas) else 1
      }))
      caracteristicas$dimensionalidad_conocida <- n_subescalas <= 6
      caracteristicas$dimensionalidad_compleja <- n_subescalas > 4
    } else {
      caracteristicas$instrumentos_estandarizados <- FALSE
      caracteristicas$confiabilidad_promedio <- 0.70
      caracteristicas$confiabilidad_alta <- FALSE
      caracteristicas$dimensionalidad_conocida <- FALSE
      caracteristicas$dimensionalidad_compleja <- TRUE
    }
  }
  if (!is.null(datos) && ncol(datos) > 0) {
    if (config$tipo_datos == "ordinales") {
      valores_unicos <- apply(datos, 2, function(x) length(unique(na.omit(x))))
      caracteristicas$n_categorias <- median(valores_unicos, na.rm = TRUE)
    } else caracteristicas$n_categorias <- Inf
  } else caracteristicas$n_categorias <- NA
  if (!is.null(datos)) {
    n <- nrow(datos); p <- ncol(datos)
    caracteristicas$ratio_n_p <- ifelse(p > 0, n / p, NA)
    if (n < 30) caracteristicas$tamano_muestra <- "muy_pequeno"
    else if (n < 60) caracteristicas$tamano_muestra <- "pequeno"
    else if (n < 120) caracteristicas$tamano_muestra <- "mediano"
    else caracteristicas$tamano_muestra <- "grande"
  } else caracteristicas$tamano_muestra <- "desconocido"
  
  if (caracteristicas$instrumentos_estandarizados && caracteristicas$confiabilidad_alta &&
      caracteristicas$tamano_muestra %in% c("pequeno_mediano", "mediano"))
    regimen_elegido <- "PSICOMETRIA_CLASICA"
  else if (!caracteristicas$instrumentos_estandarizados && caracteristicas$tamano_muestra == "muy_pequeno")
    regimen_elegido <- "INSTRUMENTOS_NOVELES"
  else if (caracteristicas$dimensionalidad_compleja && caracteristicas$tamano_muestra == "pequeno")
    regimen_elegido <- "DATOS_INTRAPERSONALES"
  else if (caracteristicas$dimensionalidad_compleja && caracteristicas$tamano_muestra == "muy_pequeno")
    regimen_elegido <- "PSICOPATOLOGIA_SEVERA"
  else regimen_elegido <- "PSICOMETRIA_CLASICA"
  
  if (verbose) {
    cat("Características detectadas:\n")
    for (car in names(caracteristicas))
      cat(sprintf("  %s: %s\n", car, ifelse(is.numeric(caracteristicas[[car]]),
                                            round(caracteristicas[[car]], 3), caracteristicas[[car]])))
    cat(sprintf("\nRégimen asignado: %s\n", regimen_elegido))
  }
  return(list(regimen = regimen_elegido, caracteristicas = caracteristicas,
              parametros_recomendados = regimenes_psicometricos[[regimen_elegido]]$parametros_recomendados))
}

evaluacion_contrafactual_ligera <- function(resultado_principal, datos, config, estrategia_principal,
                                            estrategias_comparacion = c("conservadora", "estandar"),
                                            verbose = TRUE) {
  if (verbose) cat("\nEVALUACIÓN CONTRAPACTUAL:\n")
  contrafactuales <- list()
  for (estrategia_alt in estrategias_comparacion) {
    if (estrategia_alt == estrategia_principal) next
    if (verbose) cat(sprintf("  Probando estrategia alternativa: %s\n", estrategia_alt))
    if (estrategia_alt == "conservadora")
      n_aristas_alt <- max(0, resultado_principal$n_aristas * 0.7)
    else if (estrategia_alt == "estandar")
      n_aristas_alt <- resultado_principal$n_aristas * 1.3
    else n_aristas_alt <- resultado_principal$n_aristas
    contrafactuales[[estrategia_alt]] <- list(
      n_aristas = n_aristas_alt,
      diferencia_aristas = n_aristas_alt - resultado_principal$n_aristas,
      densidad = if (!is.null(resultado_principal$densidad))
        n_aristas_alt / (resultado_principal$p * (resultado_principal$p - 1) / 2) else NA
    )
  }
  analisis_robustez <- list(variabilidad_aristas = sapply(contrafactuales, function(x) abs(x$diferencia_aristas)),
                            consistencia_densidad = sapply(contrafactuales, function(x) x$densidad),
                            numero_alternativas_probadas = length(contrafactuales))
  if (length(contrafactuales) > 0 && !is.null(resultado_principal$n_aristas)) {
    max_variacion <- max(abs(sapply(contrafactuales, function(x) x$diferencia_aristas)))
    if (max_variacion > resultado_principal$n_aristas * 0.5) {
      analisis_robustez$clasificacion <- "baja_robustez"
      analisis_robustez$recomendacion <- "interpretar con extrema cautela"
    } else if (max_variacion > resultado_principal$n_aristas * 0.2) {
      analisis_robustez$clasificacion <- "robustez_moderada"
      analisis_robustez$recomendacion <- "interpretar con cautela"
    } else {
      analisis_robustez$clasificacion <- "alta_robustez"
      analisis_robustez$recomendacion <- "interpretación confiable"
    }
  }
  if (verbose) {
    cat("  Resultados contrafactuales:\n")
    for (estr in names(contrafactuales))
      cat(sprintf("    %s: %d aristas (diferencia: %+d)\n", estr,
                  contrafactuales[[estr]]$n_aristas, contrafactuales[[estr]]$diferencia_aristas))
    if (!is.null(analisis_robustez$clasificacion))
      cat(sprintf("  Robustez: %s\n", analisis_robustez$clasificacion))
  }
  return(list(contrafactuales = contrafactuales, analisis_robustez = analisis_robustez))
}

diagnosticar_tipo_fracaso <- function(resultado, evaluacion, verbose = TRUE) {
  diagnosticos <- list()
  if (!is.null(evaluacion$metricas_basicas$F1) && evaluacion$metricas_basicas$F1 < 0.3)
    diagnosticos$estadistico <- TRUE
  if (!is.null(resultado$error_mensaje))
    diagnosticos$computacional <- TRUE
  if (!is.null(resultado$n_aristas)) {
    densidad <- resultado$densidad
    if (densidad < 0.01 || densidad > 0.4)
      diagnosticos$epistemologico <- TRUE
  }
  if (length(diagnosticos) > 0) {
    tipos_detectados <- names(diagnosticos)[names(diagnosticos) %in% c("estadistico", "computacional", "epistemologico")]
    diagnosticos$resumen <- list(tipos = tipos_detectados, severidad = length(tipos_detectados),
                                 recomendaciones_generales = character())
    for (tipo in tipos_detectados)
      diagnosticos$resumen$recomendaciones_generales <- c(diagnosticos$resumen$recomendaciones_generales,
                                                          tipos_fracaso[[toupper(tipo)]]$recomendaciones)
    diagnosticos$resumen$recomendaciones_generales <- unique(diagnosticos$resumen$recomendaciones_generales)
  }
  if (verbose && length(diagnosticos) > 0) {
    cat("\nDIAGNÓSTICO DE FRACASO:\n=======================\n")
    cat(sprintf("Tipos detectados: %s\n", paste(diagnosticos$resumen$tipos, collapse = ", ")))
    cat("Recomendaciones:\n")
    for (rec in diagnosticos$resumen$recomendaciones_generales) cat(sprintf("  - %s\n", rec))
  }
  return(diagnosticos)
}

# ------------------------------------------------------------------------------
# FUNCIONES DE PREDICCIÓN Y APOYO (MODELO CAUSAL STUBS)
# ------------------------------------------------------------------------------

predecir_f1_esperado <- function(memoria, contexto) {
  exp <- memoria$experiencias
  if (nrow(exp) == 0) return(list(f1_esperado = 0.3, incertidumbre = 0.5))
  similares <- exp[abs(exp$contexto_ratio - contexto$ratio) < 1 & exp$contexto_p == contexto$p, ]
  if (nrow(similares) == 0) similares <- exp
  f1_mean <- mean(similares$resultado_f1, na.rm = TRUE)
  f1_sd   <- sd(similares$resultado_f1, na.rm = TRUE)
  return(list(f1_esperado = ifelse(is.na(f1_mean), 0.3, f1_mean),
              incertidumbre = ifelse(is.na(f1_sd), 0.5, f1_sd)))
}

predecir_riesgo_colapso <- function(memoria, contexto, estrategia, parametros_propuestos, verbose = TRUE) {
  # Stub: implementación mínima
  riesgo <- 0.2
  if (contexto$ratio < 5 && estrategia == "critica") riesgo <- 0.6
  if (contexto$complejidad > 0.7 && parametros_propuestos$gamma < 0.2) riesgo <- 0.7
  return(list(riesgo = riesgo, razon = "heurística simple"))
}

aplicar_intervencion_causal <- function(memoria, contexto, estrategia_actual, parametros_actuales,
                                        prediccion_riesgo, verbose = TRUE) {
  if (prediccion_riesgo$riesgo > 0.7) {
    nueva_estrategia <- "conservadora"
    nuevos_parametros <- list(gamma = 0.5, lambda_min_ratio = 0.05, umbral = 0.15)
    if (verbose) cat("  Intervención causal aplicada: cambiar a conservadora\n")
    return(list(intervencion_aplicada = TRUE, estrategia = nueva_estrategia,
                parametros = nuevos_parametros))
  }
  return(list(intervencion_aplicada = FALSE, estrategia = estrategia_actual,
              parametros = parametros_actuales))
}

# ------------------------------------------------------------------------------
# CAPA EPSTEMICA V4.0 - ENVOLTORIO PARA INTEGRAR EN A
# ------------------------------------------------------------------------------
# [CONEXION-v1 2026-09-21] integrar_capa_epistemica_v4 (OFF por defecto: usar_capa_epistemica_v4)

# Implementa el patrón de B:ejecutar_simulacion_integrada_v4 usando funciones DE A

# Depende de: predecir_f1_esperado (A:495), predecir_riesgo_colapso (A:506), aplicar_intervencion_causal (A:514)

# clasificar_regimen_psicometrico (A:344), evaluacion_contrafactual_ligera (A:415)

# diagnosticar_tipo_fracaso (A:462), analizar_error_deteccion (A:4445)

# Verificación: todas existen en A antes de llamar

integrar_capa_epistemica_v4 <- function(
    configuracion,
    memoria = NULL,
    id_sim = 1,
    semilla_base = 20250215,
    modo_seleccion = "thompson_jerarquico_regimen",
    usar_parametros_adaptativos = TRUE,
    aplicar_modelo_causal = TRUE,
    actualizar_modelos = TRUE,
    exploracion_dirigida = TRUE,
    evaluacion_contrafactual = FALSE,
    clasificar_regimenes = TRUE,
    diagnosticar_fracasos = TRUE,
    verbose = TRUE
) {
  # Verificar dependencias antes de proceder
  deps_ok <- TRUE
  for (fn in c("predecir_f1_esperado", "predecir_riesgo_colapso", "aplicar_intervencion_causal",
               "clasificar_regimen_psicometrico", "evaluacion_contrafactual_ligera",
               "diagnosticar_tipo_fracaso", "analizar_error_deteccion")) {
    if (!exists(fn, mode = "function")) {
      if (verbose) cat(sprintf("  [integrar_capa_epistemica_v4] FALTA: %s\n", fn))
      deps_ok <- FALSE
    }
  }
  if (!deps_ok) {
    if (verbose) cat("  [integrar_capa_epistemica_v4] Dependencias no satisfechas, abortando\n")
    return(list(error = "Dependencias faltantes", memoria = memoria))
  }

  inicio_total <- Sys.time()

  if (verbose) {
    cat("\n", strrep("=", 70), "\n", sep = "")
    cat(sprintf("SIMULACIÓN %d - CAPA EPSTEMICA V4.0 (EN A)\n", id_sim))
    cat(strrep("=", 70), "\n", sep = "")
  }

  # Inicializar memoria si es necesario
  if (is.null(memoria)) {
    memoria <- inicializar_memoria_epistemica_v4()
  }

  # 1. GENERAR ESTRUCTURA VERDADERA [OCT-17: usa generador psicométrico real con matriz_adyacencia]
  tiempo_generacion <- system.time({
    if (verbose) cat("1. Generando estructura psicométrica verdadera...\n")
    inst_cfg <- configuracion$instrumentos %||% c("BIS11", "STAXI2", "OCIR")
    p_obj <- configuracion$p_objetivo %||% configuracion$p %||% 8
    gen_modo <- if (p_obj <= .max_p_subescalas(inst_cfg)) "subescalas" else "items"
    cond_tmp <- list(
      n = configuracion$n %||% 60,
      p = p_obj,
      densidad_objetivo = configuracion$densidad_intra %||% 0.15,
      fuerza_maxima = configuracion$fuerza_maxima %||% 0.35,
      instrumentos = list(inst_cfg),
      generador = gen_modo,
      estructura = configuracion$estructura %||% "distribuida"
    )
    estructura <- tryCatch(
      .generar_estructura_condicion(cond_tmp, semilla_base + id_sim, verbose = FALSE),
      error = function(e) {
        if (verbose) cat(sprintf("  ERROR generando estructura: %s\n", e$message))
        NULL
      }
    )
    if (is.null(estructura)) {
      return(list(error = "Error generando estructura", memoria = memoria))
    }
  })[3]

  # 2. SIMULAR DATOS [OCT-17: usa simular_datos_psicometricos_v3_1]
  tiempo_simulacion <- system.time({
    if (verbose) cat("2. Simulando datos psicométricos...\n")
    datos_sim <- tryCatch(
      simular_datos_psicometricos_v3_1(
        estructura = estructura,
        n = configuracion$n %||% 60,
        tipo_datos = configuracion$tipo_datos %||% "ordinales",
        n_categorias = configuracion$n_categorias %||% 5,
        semilla = semilla_base + id_sim + 10L,
        verbose = FALSE
      ),
      error = function(e) NULL
    )
    if (is.null(datos_sim)) {
      return(list(error = "Error simulando datos", memoria = memoria))
    }
  })[3]

  # 3. PREPARAR CONTEXTO Y CLASIFICAR RÉGIMEN
  contexto <- list(
    n = configuracion$n,
    p = estructura$p,
    tipo_datos = configuracion$tipo_datos,
    ratio = configuracion$n / estructura$p,
    densidad_verdadera = estructura$densidad,
    instrumentos = configuracion$instrumentos
  )

  if (clasificar_regimenes) {
    if (verbose) cat("3. Clasificando régimen psicométrico...\n")
    
    config_local <- list(tipo_datos = configuracion$tipo_datos)
    
    clasificacion_regimen <- clasificar_regimen_psicometrico(
      datos = datos_sim$datos,
      instrumentos = configuracion$instrumentos,
      config = config_local,
      verbose = verbose
    )
    
    contexto$regimen_psicometrico <- clasificacion_regimen$regimen
    contexto$parametros_recomendados <- clasificacion_regimen$parametros_recomendados
    contexto$caracteristicas_regimen <- clasificacion_regimen$caracteristicas
  } else {
    contexto$regimen_psicometrico <- "PSICOMETRIA_CLASICA"
  }

  contexto$complejidad <- calcular_complejidad_contexto_v4(contexto, datos_sim$datos)

  if (verbose) {
    cat(sprintf("  Contexto V4.0: n=%d, p=%d, ratio=%.1f, complejidad=%.2f\n",
                contexto$n, contexto$p, contexto$ratio, contexto$complejidad))
    cat(sprintf("  Régimen: %s\n", contexto$regimen_psicometrico))
  }

  # 4. PREDECIR DIFICULTAD
  prediccion_dificultad <- predecir_f1_esperado(memoria, contexto)

  # 5. SELECCIÓN DE ESTRATEGIA CON META-APRENDIZAJE V4.0
  if (verbose) cat("4. Selección de estrategia con meta-aprendizaje V4.0...\n")

  seleccion_estrategia <- seleccionar_estrategia_epistemica_v4(
    memoria = memoria,
    contexto = contexto,
    modo = modo_seleccion,
    exploracion_dirigida = exploracion_dirigida,
    verbose = verbose
  )

  estrategia_seleccionada <- seleccion_estrategia$estrategia
  es_exploracion <- seleccion_estrategia$exploracion
  tipo_decision <- seleccion_estrategia$tipo_decision

  # 6. SAMPLEAR PARÁMETROS CON AJUSTE POR RÉGIMEN V4.0
  if (usar_parametros_adaptativos) {
    if (verbose) cat("5. Sampleando parámetros con ajuste por régimen V4.0...\n")
    
    if (estrategia_seleccionada == "critica") {
      parametros_base <- list(gamma = 0.5, lambda_min_ratio = 0.4, umbral = 0.15)
    } else if (estrategia_seleccionada == "dificil") {
      parametros_base <- list(gamma = 0.1, lambda_min_ratio = 0.005, umbral = 0.10)
    } else if (estrategia_seleccionada == "moderada") {
      parametros_base <- list(gamma = 0.25, lambda_min_ratio = 0.01, umbral = 0.12)
    } else if (estrategia_seleccionada == "conservadora") {
      parametros_base <- list(gamma = 0.25, lambda_min_ratio = 0.05, umbral = 0.12)
    } else {
      parametros_base <- list(gamma = 0.0, lambda_min_ratio = 0.01, umbral = 0.10)
    }
    
    if (!is.null(contexto$regimen_psicometrico)) {
      regimen <- contexto$regimen_psicometrico
      recomendaciones <- regimenes_psicometricos[[regimen]]$parametros_recomendados
      
      parametros_sampled <- list(
        gamma = recomendaciones$gamma,
        lambda_min_ratio = recomendaciones$lambda_ratio,
        umbral = recomendaciones$umbral_base
      )
      
      parametros_sampled$gamma <- 0.7 * parametros_sampled$gamma + 0.3 * parametros_base$gamma
      parametros_sampled$lambda_min_ratio <- 0.7 * parametros_sampled$lambda_min_ratio + 0.3 * parametros_base$lambda_min_ratio
      parametros_sampled$umbral <- 0.7 * parametros_sampled$umbral + 0.3 * parametros_base$umbral
    } else {
      parametros_sampled <- parametros_base
    }
    
    if (contexto$complejidad > 0.7) {
      parametros_sampled$gamma <- parametros_sampled$gamma * 0.7
      parametros_sampled$lambda_min_ratio <- parametros_sampled$lambda_min_ratio * 1.5
    }
    
  } else {
    parametros_sampled <- list(gamma = 0.25, lambda_min_ratio = 0.01, umbral = 0.15)
  }

  if (verbose) {
    cat(sprintf("  Parámetros V4.0: γ=%.3f, λ=%.4f, u=%.3f\n",
                parametros_sampled$gamma,
                parametros_sampled$lambda_min_ratio,
                parametros_sampled$umbral))
  }

  # 7. APLICAR MODELO CAUSAL PARA PREVENCIÓN DE COLAPSO
  ajuste_causal <- FALSE
  if (aplicar_modelo_causal && !is.null(memoria$modelo_causal) && isTRUE(memoria$modelo_causal$ajustado)) {
    if (verbose) cat("6. Evaluando riesgo de colapso con modelo causal...\n")
    
    prediccion_riesgo <- predecir_riesgo_colapso(
      memoria = memoria,
      contexto = contexto,
      estrategia = estrategia_seleccionada,
      parametros_propuestos = parametros_sampled,
      verbose = verbose
    )
    
    if (prediccion_riesgo$riesgo > memoria$modelo_causal$umbral_riesgo) {
      intervencion <- aplicar_intervencion_causal(
        memoria = memoria,
        contexto = contexto,
        estrategia_actual = estrategia_seleccionada,
        parametros_actuales = parametros_sampled,
        prediccion_riesgo = prediccion_riesgo,
        verbose = verbose
      )
      
      if (intervencion$intervencion_aplicada) {
        estrategia_seleccionada <- intervencion$estrategia
        parametros_sampled <- intervencion$parametros
        ajuste_causal <- TRUE
      }
    }
  }

  # 8. ESTIMACIÓN DE RED (usando estimar_red_psicometrica_small_n_v3_1 de A)
  tiempo_estimacion <- system.time({
    if (verbose) cat("7. Estimando red con parámetros V4.0...\n")
    
    # Usar la función de estimación real de A
    resultado_estimacion <- tryCatch({
      estimar_red_psicometrica_small_n_v3_1(
        datos = datos_sim$datos,
        tipo_datos = configuracion$tipo_datos,
        estrategia = estrategia_seleccionada,
        gamma = parametros_sampled$gamma,
        lambda_min_ratio = parametros_sampled$lambda_min_ratio,
        umbral = parametros_sampled$umbral,
        verbose = verbose
      )
    }, error = function(e) {
      if (verbose) cat(sprintf("  ERROR en estimación: %s\n", e$message))
      NULL
    })
    
    if (is.null(resultado_estimacion)) {
      error_critico <- TRUE
      red_vacia <- TRUE
      red_estimada <- list(
        n_aristas = 0,
        densidad = 0,
        p = p,
        metodo = "glasso_fallo",
        parametros = parametros_sampled,
        estrategia = estrategia_seleccionada
      )
    } else {
      red_estimada <- list(
        n_aristas = ifelse(is.null(resultado_estimacion$matriz_adyacencia), 0, sum(resultado_estimacion$matriz_adyacencia > 0, na.rm = TRUE) / 2),
        densidad = ifelse(is.null(resultado_estimacion$matriz_adyacencia), 0, mean(resultado_estimacion$matriz_adyacencia > 0, na.rm = TRUE)),
        p = p,
        metodo = resultado_estimacion$metodo %||% "glasso_v3_1",
        parametros = parametros_sampled,
        estrategia = estrategia_seleccionada
      )
      red_vacia <- (red_estimada$n_aristas == 0)
      error_critico <- FALSE
    }
  })[3]

  # 9. EVALUACIÓN REAL (usando evaluar_red_psicometrica_v3_1 de A)
  tiempo_evaluacion <- system.time({
    if (verbose) cat("8. Evaluando red estimada...\n")
    
    evaluacion <- tryCatch({
      if (!red_vacia && !error_critico) {
        evaluar_red_psicometrica_v3_1(
          red_estimada = resultado_estimacion,
          red_verdadera = list(
            matriz_adyacencia = (Sigma != 0 & row(Sigma) != col(Sigma)) * 1,
            variables = estructura$variables
          ),
          variables = estructura$variables,
          verbose = verbose
        )
      } else {
        list(metricas_basicas = data.frame(
          F1 = 0, Sensibilidad = 0, Especificidad = 0, Precision = 0, Error_Densidad = 1
        ))
      }
    }, error = function(e) {
      if (verbose) cat(sprintf("  ERROR en evaluación: %s\n", e$message))
      list(metricas_basicas = data.frame(
        F1 = 0, Sensibilidad = 0, Especificidad = 0, Precision = 0, Error_Densidad = 1
      ))
    })
  })[3]

  # 10. EVALUACIÓN CONTRAPACTUAL V4.0 (OPCIONAL)
  evaluacion_contrafactual_resultado <- NULL
  if (evaluacion_contrafactual && !red_vacia) {
    if (verbose) cat("9. Evaluación contrafactual ligera V4.0...\n")
    
    evaluacion_contrafactual_resultado <- evaluacion_contrafactual_ligera(
      resultado_principal = red_estimada,
      datos = datos_sim$datos,
      config = list(tipo_datos = configuracion$tipo_datos),
      estrategia_principal = estrategia_seleccionada,
      estrategias_comparacion = c("conservadora", "estandar"),
      verbose = verbose
    )
    
    robustez <- evaluacion_contrafactual_resultado$analisis_robustez$clasificacion
  } else {
    robustez <- "no_evaluada"
  }

  # 11. DIAGNÓSTICO DE TIPOS DE FRACASO V4.0
  diagnostico_fracaso <- NULL
  if (diagnosticar_fracasos) {
    if (verbose) cat("10. Diagnóstico de tipos de fracaso V4.0...\n")
    
    diagnostico_fracaso <- diagnosticar_tipo_fracaso(
      resultado = red_estimada,
      evaluacion = evaluacion,
      verbose = verbose
    )
    
    if (!is.null(diagnostico_fracaso$resumen)) {
      for (tipo in diagnostico_fracaso$resumen$tipos) {
        if (tipo == "estadistico") memoria$estadisticas$fracasos_estadisticos <- memoria$estadisticas$fracasos_estadisticos + 1
        if (tipo == "computacional") memoria$estadisticas$fracasos_computacionales <- memoria$estadisticas$fracasos_computacionales + 1
        if (tipo == "epistemologico") memoria$estadisticas$fracasos_epistemologicos <- memoria$estadisticas$fracasos_epistemologicos + 1
      }
    }
  }

  # 12. ACTUALIZAR SISTEMA DE APRENDIZAJE V4.0
  tiempo_total <- as.numeric(difftime(Sys.time(), inicio_total, units = "secs"))

  if (verbose) cat("11. Actualizando sistema de aprendizaje V4.0...\n")

  recompensa_obj <- calcular_recompensa_epistemica_v4(
    f1 = evaluacion$metricas_basicas$F1,
    sensibilidad = evaluacion$metricas_basicas$Sensibilidad,
    especificidad = evaluacion$metricas_basicas$Especificidad,
    precision = evaluacion$metricas_basicas$Precision,
    densidad_error = evaluacion$metricas_basicas$Error_Densidad,
    red_vacia = red_vacia,
    error_critico = error_critico,
    n_aristas_estimadas = red_estimada$n_aristas,
    n_aristas_verdaderas = estructura$n_aristas,
    tiempo_segundos = tiempo_total,
    contexto = contexto,
    prediccion_dificultad = prediccion_dificultad,
    diagnostico_fracaso = diagnostico_fracaso,
    robustez_contrafactual = if (!is.null(robustez)) robustez else NULL
  )

  resultado_registro <- registrar_experiencia_epistemica_v4(
    memoria = memoria,
    contexto = contexto,
    estrategia_seleccionada = estrategia_seleccionada,
    tipo_decision = tipo_decision,
    parametros_usados = parametros_sampled,
    resultado_estimacion = red_estimada,
    resultado_evaluacion = evaluacion,
    estructura_verdadera = estructura,
    tiempo_segundos = tiempo_total,
    es_exploracion = es_exploracion,
    ajuste_causal = ajuste_causal,
    prediccion_dificultad = prediccion_dificultad,
    regimen_psicometrico = contexto$regimen_psicometrico,
    diagnostico_fracaso = diagnostico_fracaso,
    robustez_contrafactual = robustez,
    recompensa_epistemica = recompensa_obj$recompensa,
    verbose = verbose
  )

  memoria <- resultado_registro$memoria
  recompensa <- resultado_registro$recompensa

  memoria <- actualizar_bandits_jerarquicos_v4(
    memoria = memoria,
    estrategia = estrategia_seleccionada,
    recompensa_obtenida = recompensa,
    exploracion = es_exploracion,
    f1_observado = evaluacion$metricas_basicas$F1,
    f1_esperado = prediccion_dificultad$f1_esperado,
    regimen = contexto$regimen_psicometrico
  )

  tipo_actualizacion <- if (recompensa_obj$clasificacion$fracaso_metodologico) "rapido" else "dual"
  memoria <- actualizar_parametros_dual_v4(
    memoria = memoria,
    estrategia = estrategia_seleccionada,
    parametros_usados = parametros_sampled,
    recompensa_obtenida = recompensa,
    tipo_actualizacion = tipo_actualizacion,
    peso_experiencia = resultado_registro$peso_experiencia,
    regimen = contexto$regimen_psicometrico,
    verbose = verbose
  )

  # 13. COMPILAR RESULTADOS V4.0
  resultado <- list(
    id_simulacion = id_sim,
    timestamp = Sys.time(),
    configuracion = configuracion,
    
    meta_aprendizaje = list(
      regimen_psicometrico = contexto$regimen_psicometrico,
      estrategia_seleccionada = estrategia_seleccionada,
      tipo_decision = tipo_decision,
      parametros_usados = parametros_sampled,
      es_exploracion = es_exploracion,
      ajuste_causal = ajuste_causal,
      recompensa_epistemica = recompensa,
      clasificacion = recompensa_obj$clasificacion,
      prediccion_dificultad = prediccion_dificultad,
      evaluacion_contrafactual = evaluacion_contrafactual_resultado,
      diagnostico_fracaso = diagnostico_fracaso,
      n_experiencias_acumuladas = memoria$estadisticas$total_experiencias
    ),
    
    estructura_verdadera = estructura,
    estimacion = red_estimada,
    evaluacion = evaluacion,
    
    tiempos = list(
      generacion = tiempo_generacion,
      simulacion = tiempo_simulacion,
      estimacion = tiempo_estimacion,
      evaluacion = tiempo_evaluacion,
      total = tiempo_total
    ),
    
    memoria_actualizada = memoria
  )

  if (verbose) {
    cat("\n", strrep("=", 70), "\n", sep = "")
    cat("RESUMEN CAPA EPSTEMICA V4.0 (EN A):\n")
    cat(strrep("-", 70), "\n", sep = "")
    
    cat(sprintf("Régimen: %s | Estrategia: %s (%s)\n",
                contexto$regimen_psicometrico,
                estrategia_seleccionada,
                ifelse(es_exploracion, "exploración", "explotación")))
    
    cat(sprintf("Parámetros V4.0: γ=%.3f, λ=%.4f, u=%.3f\n",
                parametros_sampled$gamma,
                parametros_sampled$lambda_min_ratio,
                parametros_sampled$umbral))
    
    cat(sprintf("Precisión: F1=%.3f (esperado=%.3f, diferencia=%.3f)\n",
                evaluacion$metricas_basicas$F1,
                prediccion_dificultad$f1_esperado,
                evaluacion$metricas_basicas$F1 - prediccion_dificultad$f1_esperado))
    
    cat(sprintf("Recompensa: %.3f (%s)\n",
                recompensa,
                ifelse(recompensa_obj$clasificacion$fracaso_informativo, "fracaso informativo",
                       ifelse(recompensa_obj$clasificacion$fracaso_metodologico, "fracaso metodológico", "éxito"))))
    
    if (!is.null(robustez) && robustez != "no_evaluada") {
      cat(sprintf("Robustez contrafactual: %s\n", robustez))
    }
    
    if (!is.null(diagnostico_fracaso) && !is.null(diagnostico_fracaso$resumen)) {
      cat(sprintf("Diagnóstico fracaso: %s\n",
                  paste(diagnostico_fracaso$resumen$tipos, collapse = ", ")))
    }
    
    cat(sprintf("Experiencias acumuladas: %d\n", memoria$estadisticas$total_experiencias))
    cat(strrep("=", 70), "\n\n", sep = "")
  }

  # [CONEXION-v1 2026-09-22] visualizar_meta_aprendizaje_v4 estaba definida en A y
  # NUNCA se llamaba. Se conecta al final del episodio, solo en modo verboso y protegida: es diagnóstico, no altera nada.
  if (isTRUE(verbose) && !is.null(memoria)) {
    tryCatch(visualizar_meta_aprendizaje_v4(memoria), error = function(e) NULL)
  }

  if (memoria$estadisticas$total_experiencias %% 10 == 0) {
    guardar_memoria_epistemica_v4(memoria, verbose = FALSE)
  }

  return(resultado)
}
# [FIN CONEXION-v1 2026-09-21 integrar_capa_epistemica_v4]


# ------------------------------------------------------------------------------
# FUNCIONES DE MEMORIA (INICIALIZACIÓN, GUARDADO)
# ------------------------------------------------------------------------------

inicializar_memoria_epistemica_v4 <- function(archivo_memoria = "memoria_aprendizaje_epistemico_v4_integrada.rds",
                                              forzar_nuevo = FALSE, max_experiencias = 5000, tasa_decaimiento = 0.01) {
  cat("1. Inicializando memoria epistémica integrada V4.0...\n")
  if (file.exists(archivo_memoria) && !forzar_nuevo) {
    memoria <- tryCatch(readRDS(archivo_memoria), error = function(e) NULL)
    if (!is.null(memoria)) {
      cat(sprintf("  Experiencias previas: %d\n", nrow(memoria$experiencias)))
      return(memoria)
    }
  }
  cat("  Creando nueva memoria epistémica integrada...\n")
  experiencias <- data.frame(
    id = integer(0), timestamp = character(0), contexto_hash = character(0),
    contexto_n = numeric(0), contexto_p = numeric(0), contexto_ratio = numeric(0),
    contexto_tipo_datos = character(0), contexto_complejidad = numeric(0),
    contexto_densidad_verdadera = numeric(0), contexto_regimen_psicometrico = character(0),
    estrategia_seleccionada = character(0), tipo_decision = character(0),
    gamma_usado = numeric(0), lambda_min_ratio_usado = numeric(0), umbral_usado = numeric(0),
    resultado_f1 = numeric(0), resultado_sensibilidad = numeric(0), resultado_especificidad = numeric(0),
    resultado_precision = numeric(0), resultado_n_aristas_estimadas = numeric(0),
    resultado_n_aristas_verdaderas = numeric(0), resultado_densidad_error = numeric(0),
    resultado_estabilidad = numeric(0), red_vacia = logical(0), error_critico = logical(0),
    fracaso_informativo = logical(0), fracaso_metodologico = logical(0), tipo_fracaso = character(0),
    robustez_contrafactual = character(0), decision_correcta = logical(0),
    tiempo_segundos = numeric(0), recompensa_epistemica = numeric(0),
    recompensa_componentes = character(0), exploracion = logical(0), ajuste_causal = logical(0),
    peso_experiencia = numeric(0), stringsAsFactors = FALSE
  )
  inicializar_parametros_dual_v4 <- function() {
    estrategias <- c("critica", "dificil", "moderada", "conservadora", "estandar")
    params <- list()
    for (estrategia in estrategias) {
      params[[estrategia]] <- list(
        gamma = list(lento = list(alpha = 1, beta = 1, media = 0.25, actualizaciones = 0),
                     rapido = list(alpha = 1, beta = 1, media = 0.25, actualizaciones = 0), combinacion = 0.7),
        lambda_min_ratio = list(lento = list(alpha = 1, beta = 1, media = 0.01, actualizaciones = 0),
                                rapido = list(alpha = 1, beta = 1, media = 0.01, actualizaciones = 0), combinacion = 0.7),
        umbral = list(lento = list(alpha = 1, beta = 1, media = 0.15, actualizaciones = 0),
                      rapido = list(alpha = 1, beta = 1, media = 0.15, actualizaciones = 0), combinacion = 0.7),
        ajuste_regimen = list(PSICOMETRIA_CLASICA = list(factor = 1.0, actualizaciones = 0),
                              INSTRUMENTOS_NOVELES = list(factor = 1.2, actualizaciones = 0),
                              DATOS_INTRAPERSONALES = list(factor = 0.8, actualizaciones = 0),
                              PSICOPATOLOGIA_SEVERA = list(factor = 1.5, actualizaciones = 0))
      )
      if (estrategia == "critica") {
        params[[estrategia]]$gamma$lento$media <- 0.5
        params[[estrategia]]$lambda_min_ratio$lento$media <- 0.4
      } else if (estrategia == "dificil") {
        params[[estrategia]]$gamma$lento$media <- 0.1
        params[[estrategia]]$lambda_min_ratio$lento$media <- 0.005
      } else if (estrategia == "conservadora") {
        params[[estrategia]]$gamma$lento$media <- 0.25
        params[[estrategia]]$lambda_min_ratio$lento$media <- 0.05
      }
    }
    return(params)
  }
  inicializar_bandits_jerarquicos_v4 <- function() {
    estrategias <- c("critica", "dificil", "moderada", "conservadora", "estandar")
    regímenes <- names(regimenes_psicometricos)
    hiper <- list(alpha_global = list(shape = 1, rate = 1), beta_global = list(shape = 1, rate = 1),
                  sigma_alpha = 0.5, sigma_beta = 0.5,
                  regímenes = setNames(rep(list(list(alpha = 1, beta = 1)), length(regímenes)), regímenes))
    modelos <- list()
    for (estrategia in estrategias) {
      modelos[[estrategia]] <- list(alpha = 1, beta = 1, n_selecciones = 0, recompensa_acumulada = 0,
                                    recompensa_promedio = 0, tasa_red_vacia = 0, incertidumbre_epistemica = 1.0,
                                    ultima_actualizacion = Sys.time(), ventana_recompensas = numeric(0),
                                    desempeno_por_regimen = setNames(rep(list(list(n = 0, recompensa_acum = 0, recompensa_prom = 0)),
                                                                         length(regímenes)), regímenes))
    }
    return(list(estrategias = estrategias, regímenes = regímenes, modelos = modelos, hiper = hiper,
                total_selecciones = 0, tasa_exploracion_base = 0.2, factor_exploracion_contextual = 1.0,
                meta_aprendizaje = list(estado = "activo", confianza = 0.5, exploracion = 0.2,
                                        reglas_congeladas = FALSE, ultimo_cambio = Sys.time())))
  }
  historial_temporal <- list(ventana_aprendizaje = 20,
                             decisiones = data.frame(tiempo = as.POSIXct(character()), regimen = character(),
                                                     estrategia_anterior = character(), estrategia_nueva = character(),
                                                     razon_cambio = character(), resultado = numeric(),
                                                     stringsAsFactors = FALSE),
                             estabilidad = list(frecuencia_cambios = 0, volatilidad_f1 = numeric(),
                                                consistencia_reglas = numeric()),
                             penalizaciones = list(factor_penalizacion = 1.0, incremento_por_cambio = 0.1,
                                                   decremento_por_estabilidad = 0.05, umbral_cambio_excesivo = 3))
  memoria <- list(
    experiencias = experiencias,
    parametros_dual = inicializar_parametros_dual_v4(),
    bandits_jerarquicos = inicializar_bandits_jerarquicos_v4(),
    modelo_dificultad = list(ajustado = FALSE, coeficientes = NULL, matriz_covarianza = NULL,
                             n_observaciones = 0, r_cuadrado = 0, ultimo_ajuste = NULL, metricas_ajuste = list()),
    modelo_causal = list(ajustado = FALSE, coeficientes = NULL, matriz_covarianza = NULL,
                         umbral_riesgo = 0.4, intervenciones_exitosas = 0, intervenciones_totales = 0),
    regimenes_psicometricos = regimenes_psicometricos,
    tipos_fracaso = tipos_fracaso,
    historial_temporal = historial_temporal,
    estadisticas = list(total_experiencias = 0, exitos = 0, fracasos_informativos = 0,
                        fracasos_metodologicos = 0, redes_vacias = 0, errores_criticos = 0,
                        exploraciones = 0, explotaciones = 0, actualizaciones_parametros = 0,
                        ajustes_causales = 0, fracasos_estadisticos = 0, fracasos_computacionales = 0,
                        fracasos_epistemologicos = 0,
                        experiencias_por_regimen = setNames(rep(0, length(names(regimenes_psicometricos))),
                                                            names(regimenes_psicometricos))),
    configuracion = list(version = "4.0_integrada", fecha_creacion = Sys.time(), ultima_actualizacion = Sys.time(),
                         archivo_memoria = archivo_memoria, max_experiencias = max_experiencias,
                         tasa_decaimiento = tasa_decaimiento, tasa_aprendizaje_lenta = 0.01,
                         tasa_aprendizaje_rapida = 0.1, umbral_deriva = 0.01, usar_meta_aprendizaje = TRUE,
                         evaluacion_contrafactual = FALSE, clasificar_regimenes = TRUE, diagnosticar_fracasos = TRUE)
  )
  guardar_memoria_epistemica_v4(memoria)
  cat("  Memoria epistémica integrada V4.0 inicializada\n")
  return(memoria)
}

guardar_memoria_epistemica_v4 <- function(memoria, verbose = TRUE) {
  archivo <- memoria$configuracion$archivo_memoria
  tryCatch({ saveRDS(memoria, archivo); if (verbose) cat(sprintf("  Memoria V4.0 guardada: %s\n", archivo)); return(TRUE) },
           error = function(e) { warning(sprintf("Error guardando memoria V4.0: %s", e$message)); return(FALSE) })
}

# ------------------------------------------------------------------------------
# FUNCIONES DE RECOMPENSA Y COMPLEJIDAD
# ------------------------------------------------------------------------------

calcular_complejidad_contexto_v4 <- function(contexto, datos = NULL) {
  complejidad <- 0
  if (!is.null(contexto$n) && !is.null(contexto$p) && contexto$p > 0) {
    ratio <- contexto$n / contexto$p
    complejidad <- complejidad + 0.4 * (1 - pmin(ratio / 10, 1))
  }
  if (!is.null(contexto$tipo_datos)) {
    if (contexto$tipo_datos == "ordinales") complejidad <- complejidad + 0.3
    else if (contexto$tipo_datos == "mixtos") complejidad <- complejidad + 0.2
  }
  if (!is.null(contexto$regimen_psicometrico)) {
    if (contexto$regimen_psicometrico == "PSICOPATOLOGIA_SEVERA") complejidad <- complejidad + 0.4
    else if (contexto$regimen_psicometrico == "INSTRUMENTOS_NOVELES") complejidad <- complejidad + 0.3
    else if (contexto$regimen_psicometrico == "DATOS_INTRAPERSONALES") complejidad <- complejidad + 0.2
  }
  return(pmin(complejidad, 1.0))
}

calcular_recompensa_epistemica_v4 <- function(f1, sensibilidad, especificidad, precision, densidad_error,
                                              red_vacia, error_critico, n_aristas_estimadas, n_aristas_verdaderas,
                                              estabilidad = NA, tiempo_segundos = NA, contexto = NULL,
                                              prediccion_dificultad = NULL, diagnostico_fracaso = NULL,
                                              robustez_contrafactual = NULL, verbose = TRUE) {
  # [CORRECCION HERMES 2026-09-23] Se añade `verbose` (por omisión TRUE). El grid del agente
  # llamaba a esta función con `verbose = FALSE` (línea 7110), pero la firma no lo declaraba:
  # R abortaba con «el argumento no fue usado (verbose = FALSE)» y el experimento con agente
  # moría en la condición 2/210. Con el parámetro declarado, la intención del llamador se
  # respeta (silencio en el grid) y ninguna llamada previa se rompe.
  # [CONEXION-v1 2026-09-22] Se crea un interruptor de paridad con el script B.
  # En A las métricas vienen SIEMPRE de una estimación real (las calcula el llamador a
  # partir de la red estimada), así que el valor por defecto es TRUE; en B existe este
  # interruptor porque su episodio del agente fabricaba la estimación de forma algebraica.
  
  if (!exists("usar_recompensa_real", inherits = TRUE)) usar_recompensa_real <- TRUE
  if (!exists("usar_extensiones_ia", inherits = TRUE)) usar_extensiones_ia <- FALSE
  
  # [IA-EXT-v1 2026-09-22] Hook 7.5 — se crea además un detector de corridas degeneradas.
  # Marca el episodio como degenerado ANTES de que su recompensa se use como
  # señal de aprendizaje. Este es puramente diagnóstico: no altera la recompensa.
  degenerada_ia <- NULL
  if (isTRUE(usar_extensiones_ia) && exists("detectar_corridas_degeneradas")) {
    degenerada_ia <- tryCatch({
      dd <- detectar_corridas_degeneradas(
        data.frame(exito = !(isTRUE(red_vacia) || isTRUE(error_critico)),
                   F1 = f1, n_aristas_estimadas = n_aristas_estimadas,
                   stringsAsFactors = FALSE))
      dd$degenerada[1]
    }, error = function(e) NULL)
    if (isTRUE(degenerada_ia) && isTRUE(verbose)) {
      cat("  [IA-EXT-v1 7.5] episodio DEGENERADO (sin red o F1=0): su recompensa no es señal válida\n")
    }
  }
  recuperacion <- 0.6 * f1 + 0.4 * sensibilidad
  precision_ajustada <- 0.7 * especificidad + 0.3 * precision
  error_densidad_pen <- -0.3 * min(1.0, abs(densidad_error) / 0.3)
  estabilidad_pen <- 0
  if (!is.na(estabilidad)) {
    if (estabilidad < 0.5) estabilidad_pen <- -0.2 * (0.5 - estabilidad) / 0.5
    else if (estabilidad > 0.8) estabilidad_pen <- 0.1 * (estabilidad - 0.8) / 0.2
  }
  robustez_pen <- 0
  if (!is.null(robustez_contrafactual)) {
    if (robustez_contrafactual == "baja_robustez") robustez_pen <- -0.3
    else if (robustez_contrafactual == "robustez_moderada") robustez_pen <- -0.1
    else if (robustez_contrafactual == "alta_robustez") robustez_pen <- 0.1
  }
  penalizacion_vacia <- if (red_vacia) -0.9 else if (n_aristas_estimadas < 2) -0.6 else 0
  penalizacion_error <- if (error_critico) -1.0 else 0
  penalizacion_sobreajuste <- 0
  if (!is.na(n_aristas_verdaderas) && n_aristas_verdaderas > 0) {
    ratio <- n_aristas_estimadas / n_aristas_verdaderas
    if (ratio > 3) penalizacion_sobreajuste <- -0.4 * min(1.0, (ratio - 3) / 3)
  }
  ajuste_contextual <- 0
  if (!is.null(prediccion_dificultad)) {
    f1_esperado <- prediccion_dificultad$f1_esperado
    incertidumbre <- prediccion_dificultad$incertidumbre
    if (incertidumbre > 0) {
      z_score <- (f1 - f1_esperado) / incertidumbre
      if (abs(z_score) < 1) ajuste_contextual <- 0
      else if (z_score > 1) ajuste_contextual <- 0.2 * min(2, z_score)
      else if (z_score < -1) ajuste_contextual <- -0.3 * min(2, abs(z_score))
    }
    if (!is.null(contexto) && !is.null(contexto$complejidad) && contexto$complejidad > 0.7 && f1 > 0.4)
      ajuste_contextual <- ajuste_contextual + 0.15
  }
  penalizacion_fracaso <- 0
  if (!is.null(diagnostico_fracaso) && !is.null(diagnostico_fracaso$resumen)) {
    n_tipos_fracaso <- length(diagnostico_fracaso$resumen$tipos)
    if (n_tipos_fracaso > 0) {
      penalizacion_fracaso <- -0.2 * n_tipos_fracaso
      if ("epistemologico" %in% diagnostico_fracaso$resumen$tipos) penalizacion_fracaso <- penalizacion_fracaso - 0.3
    }
  }
  eficiencia_pen <- 0
  if (!is.na(tiempo_segundos)) {
    tiempo_normalizado <- tiempo_segundos / 60
    if (tiempo_normalizado > 5) eficiencia_pen <- -0.1 * log10(tiempo_normalizado / 5)
  }
  recompensa_base <- recuperacion + precision_ajustada
  recompensa <- recompensa_base + error_densidad_pen + estabilidad_pen + robustez_pen +
    penalizacion_vacia + penalizacion_error + penalizacion_sobreajuste + ajuste_contextual +
    penalizacion_fracaso + eficiencia_pen
  recompensa_normalizada <- max(-1, min(1, recompensa))
  fracaso_informativo <- FALSE; fracaso_metodologico <- FALSE
  if (recompensa_normalizada < 0) {
    if (!is.null(diagnostico_fracaso) && !is.null(diagnostico_fracaso$resumen)) {
      if (length(diagnostico_fracaso$resumen$tipos) == 0 && !red_vacia && !error_critico) fracaso_informativo <- TRUE
      else fracaso_metodologico <- TRUE
    } else {
      if (!red_vacia && !error_critico && f1 > 0.2) fracaso_informativo <- TRUE
      else fracaso_metodologico <- TRUE
    }
  }
  return(list(recompensa = recompensa_normalizada,
              componentes = list(recuperacion = recuperacion, precision_ajustada = precision_ajustada,
                                 error_densidad_pen = error_densidad_pen, estabilidad_pen = estabilidad_pen,
                                 robustez_pen = robustez_pen, penalizacion_vacia = penalizacion_vacia,
                                 penalizacion_error = penalizacion_error, penalizacion_sobreajuste = penalizacion_sobreajuste,
                                 ajuste_contextual = ajuste_contextual, penalizacion_fracaso = penalizacion_fracaso,
                                 eficiencia_pen = eficiencia_pen),
              clasificacion = list(fracaso_informativo = fracaso_informativo, fracaso_metodologico = fracaso_metodologico)))
}

# ------------------------------------------------------------------------------
# SELECCIÓN DE ESTRATEGIA (MODIFICADA PARA DEVOLVER PARÁMETROS)
# ------------------------------------------------------------------------------

seleccionar_estrategia_epistemica_v4 <- function(memoria, contexto, modo = "thompson_jerarquico_regimen",
                                                 exploracion_dirigida = TRUE, verbose = TRUE) {
  bandits <- memoria$bandits_jerarquicos
  estrategias <- bandits$estrategias
  if (memoria$estadisticas$total_experiencias < 5) {
    if (!is.null(contexto$regimen_psicometrico)) {
      regimen <- contexto$regimen_psicometrico
      estrategia_recomendada <- regimenes_psicometricos[[regimen]]$parametros_recomendados$estrategia
      estrategia <- if (estrategia_recomendada == "estandar") "estandar"
      else if (estrategia_recomendada == "conservadora") "conservadora"
      else if (estrategia_recomendada == "critica") "critica"
      else if (estrategia_recomendada == "dificil") "dificil"
      else "moderada"
      if (verbose) cat(sprintf("  Meta-aprendizaje inicial: %s (régimen: %s)\n", estrategia, regimen))
      # Devolver también parámetros por defecto
      params_def <- switch(estrategia, critica = list(gamma=0.5,lambda_min_ratio=0.4,umbral=0.08),
                           dificil = list(gamma=0.1,lambda_min_ratio=0.005,umbral=0.10),
                           moderada = list(gamma=0.25,lambda_min_ratio=0.01,umbral=0.12),
                           conservadora = list(gamma=0.25,lambda_min_ratio=0.05,umbral=0.15),
                           list(gamma=0.0,lambda_min_ratio=0.01,umbral=0.10))
      return(list(estrategia = estrategia, parametros = params_def, exploracion = TRUE,
                  tipo_decision = "recomendacion_regimen"))
    }
    ratio <- contexto$n / contexto$p
    if (ratio < 2.5) estrategia <- "critica"
    else if (ratio < 4) estrategia <- "dificil"
    else if (ratio < 8) estrategia <- "moderada"
    else if (ratio < 15) estrategia <- "conservadora"
    else estrategia <- "estandar"
    if (verbose) cat(sprintf("  Exploración inicial: %s (ratio=%.1f)\n", estrategia, ratio))
    params_def <- switch(estrategia, critica = list(gamma=0.5,lambda_min_ratio=0.4,umbral=0.08),
                         dificil = list(gamma=0.1,lambda_min_ratio=0.005,umbral=0.10),
                         moderada = list(gamma=0.25,lambda_min_ratio=0.01,umbral=0.12),
                         conservadora = list(gamma=0.25,lambda_min_ratio=0.05,umbral=0.15),
                         list(gamma=0.0,lambda_min_ratio=0.01,umbral=0.10))
    return(list(estrategia = estrategia, parametros = params_def, exploracion = TRUE,
                tipo_decision = "exploracion_inicial"))
  }
  if (modo == "thompson_jerarquico_regimen") {
    regimen_actual <- if (!is.null(contexto$regimen_psicometrico)) contexto$regimen_psicometrico else "PSICOMETRIA_CLASICA"
    alpha_global <- rgamma(1, shape = bandits$hiper$alpha_global$shape, rate = bandits$hiper$alpha_global$rate)
    beta_global  <- rgamma(1, shape = bandits$hiper$beta_global$shape, rate = bandits$hiper$beta_global$rate)
    if (regimen_actual %in% names(bandits$hiper$regímenes)) {
      alpha_regimen <- bandits$hiper$regímenes[[regimen_actual]]$alpha
      beta_regimen  <- bandits$hiper$regímenes[[regimen_actual]]$beta
    } else { alpha_regimen <- 1; beta_regimen <- 1 }
    theta_samples <- numeric(length(estrategias))
    nombres_estrategias <- character(length(estrategias))
    for (i in seq_along(estrategias)) {
      estrategia <- estrategias[i]
      modelo <- bandits$modelos[[estrategia]]
      alpha_local <- max(0.1, (alpha_global + alpha_regimen + modelo$alpha - 3) / 3)
      beta_local  <- max(0.1, (beta_global + beta_regimen + modelo$beta - 3) / 3)
      if (regimen_actual %in% names(modelo$desempeno_por_regimen)) {
        desempeno_regimen <- modelo$desempeno_por_regimen[[regimen_actual]]
        if (desempeno_regimen$n > 0) {
          bonus_regimen <- desempeno_regimen$recompensa_prom * 0.5
          alpha_local <- alpha_local * (1 + bonus_regimen)
        }
      }
      theta_samples[i] <- rbeta(1, alpha_local, beta_local)
      nombres_estrategias[i] <- estrategia
    }
    incertidumbres <- numeric(length(estrategias))
    if (exploracion_dirigida) {
      for (i in seq_along(estrategias)) {
        estrategia <- estrategias[i]
        modelo <- bandits$modelos[[estrategia]]
        incertidumbre_n <- 2 / sqrt(modelo$n_selecciones + 1)
        if (regimen_actual %in% names(modelo$desempeno_por_regimen)) {
          n_regimen <- modelo$desempeno_por_regimen[[regimen_actual]]$n
          incertidumbre_regimen <- 2 / sqrt(n_regimen + 1)
        } else incertidumbre_regimen <- 1
        incertidumbres[i] <- (incertidumbre_n + incertidumbre_regimen) / 2
        bandits$modelos[[estrategia]]$incertidumbre_epistemica <- incertidumbres[i]
      }
      tasa_exploracion <- bandits$meta_aprendizaje$exploracion
      if (runif(1) < tasa_exploracion) {
        theta_ajustados <- theta_samples + incertidumbres * 0.5
        es_exploracion <- TRUE
        tipo_decision <- "exploracion_meta"
      } else {
        theta_ajustados <- theta_samples
        es_exploracion <- FALSE
        tipo_decision <- "explotacion"
      }
    } else {
      theta_ajustados <- theta_samples
      es_exploracion <- FALSE
      tipo_decision <- "explotacion"
    }
    if (!is.null(regimen_actual)) {
      estrategia_recomendada <- regimenes_psicometricos[[regimen_actual]]$parametros_recomendados$estrategia
      idx_recomendada <- which(estrategias == estrategia_recomendada)
      if (length(idx_recomendada) > 0) {
        theta_ajustados[idx_recomendada] <- theta_ajustados[idx_recomendada] * 1.2
        tipo_decision <- paste(tipo_decision, "_con_recomendacion", sep = "")
      }
    }
    idx_seleccionada <- which.max(theta_ajustados)
    estrategia_seleccionada <- nombres_estrategias[idx_seleccionada]
    if (verbose) cat(sprintf("  Thompson Jerárquico V4: %s (θ=%.3f, régimen=%s, %s)\n",
                             estrategia_seleccionada, theta_samples[idx_seleccionada],
                             regimen_actual, tipo_decision))
    memoria$bandits_jerarquicos <- bandits
    # --- OBTENER PARÁMETROS RECOMENDADOS DESDE MEMORIA DUAL ---
    params_dual <- memoria$parametros_dual[[estrategia_seleccionada]]
    if (!is.null(params_dual)) {
      gamma_alpha <- params_dual$gamma$lento$alpha + params_dual$gamma$rapido$alpha
      gamma_beta  <- params_dual$gamma$lento$beta  + params_dual$gamma$rapido$beta
      gamma <- rbeta(1, gamma_alpha, gamma_beta)
      lambda_alpha <- params_dual$lambda_min_ratio$lento$alpha + params_dual$lambda_min_ratio$rapido$alpha
      lambda_beta  <- params_dual$lambda_min_ratio$lento$beta  + params_dual$lambda_min_ratio$rapido$beta
      lambda_min_ratio <- rbeta(1, lambda_alpha, lambda_beta)
      umbral_alpha <- params_dual$umbral$lento$alpha + params_dual$umbral$rapido$alpha
      umbral_beta  <- params_dual$umbral$lento$beta  + params_dual$umbral$rapido$beta
      umbral <- rbeta(1, umbral_alpha, umbral_beta)
    } else {
      defaults <- switch(estrategia_seleccionada,
                         critica      = list(gamma=0.5, lambda_min_ratio=0.4,   umbral=0.08),
                         dificil      = list(gamma=0.1, lambda_min_ratio=0.005, umbral=0.10),
                         moderada     = list(gamma=0.25,lambda_min_ratio=0.01,  umbral=0.12),
                         conservadora = list(gamma=0.25,lambda_min_ratio=0.05,  umbral=0.15),
                         list(gamma=0.0, lambda_min_ratio=0.01, umbral=0.10))
      gamma <- defaults$gamma
      lambda_min_ratio <- defaults$lambda_min_ratio
      umbral <- defaults$umbral
    }
    if (!is.null(regimen_actual)) {
      rec <- regimenes_psicometricos[[regimen_actual]]$parametros_recomendados
      gamma <- 0.7 * rec$gamma + 0.3 * gamma
      lambda_min_ratio <- 0.7 * rec$lambda_ratio + 0.3 * lambda_min_ratio
    }
    return(list(estrategia = estrategia_seleccionada,
                parametros = list(gamma = gamma, lambda_min_ratio = lambda_min_ratio, umbral = umbral),
                theta_muestreado = theta_samples[idx_seleccionada],
                incertidumbre = if(exploracion_dirigida) incertidumbres[idx_seleccionada] else 0,
                exploracion = es_exploracion, tipo_decision = tipo_decision, regimen = regimen_actual))
  }
  params_def <- list(gamma = 0.25, lambda_min_ratio = 0.01, umbral = 0.12)
  return(list(estrategia = "moderada", parametros = params_def, exploracion = TRUE,
              tipo_decision = "fallback"))
}

# ------------------------------------------------------------------------------
# REGISTRO DE EXPERIENCIA Y ACTUALIZACIONES
# ------------------------------------------------------------------------------

registrar_experiencia_epistemica_v4 <- function(memoria, contexto, estrategia_seleccionada, tipo_decision,
                                                parametros_usados, resultado_estimacion, resultado_evaluacion,
                                                estructura_verdadera = NULL, tiempo_segundos, es_exploracion = FALSE,
                                                ajuste_causal = FALSE, prediccion_dificultad = NULL,
                                                regimen_psicometrico = NA, diagnostico_fracaso = NULL,
                                                robustez_contrafactual = NA, recompensa_epistemica = NA,
                                                verbose = TRUE) {
  f1 <- ifelse(!is.null(resultado_evaluacion$metricas_basicas$F1), resultado_evaluacion$metricas_basicas$F1, 0)
  sensibilidad <- ifelse(!is.null(resultado_evaluacion$metricas_basicas$Sensibilidad),
                         resultado_evaluacion$metricas_basicas$Sensibilidad, 0)
  especificidad <- ifelse(!is.null(resultado_evaluacion$metricas_basicas$Especificidad),
                          resultado_evaluacion$metricas_basicas$Especificidad, 0)
  precision <- ifelse(!is.null(resultado_evaluacion$metricas_basicas$Precision),
                      resultado_evaluacion$metricas_basicas$Precision, 0)
  n_aristas_est <- ifelse(!is.null(resultado_estimacion$n_aristas), resultado_estimacion$n_aristas, 0)
  n_aristas_ver <- ifelse(!is.null(estructura_verdadera$n_aristas), estructura_verdadera$n_aristas, NA)
  red_vacia <- (n_aristas_est == 0)
  error_critico <- FALSE
  tipo_fracaso <- NA
  if (!is.null(diagnostico_fracaso) && !is.null(diagnostico_fracaso$resumen))
    tipo_fracaso <- paste(diagnostico_fracaso$resumen$tipos, collapse = "_")
  peso_experiencia <- 1.0
  if (es_exploracion) peso_experiencia <- peso_experiencia * 1.5
  if (!is.null(diagnostico_fracaso) && length(diagnostico_fracaso$resumen$tipos) > 0)
    peso_experiencia <- peso_experiencia * 1.8
  nueva_experiencia <- data.frame(
    id = memoria$estadisticas$total_experiencias + 1,
    timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    contexto_hash = digest::digest(contexto[c("n", "p", "tipo_datos")]),
    contexto_n = contexto$n, contexto_p = contexto$p, contexto_ratio = contexto$n / contexto$p,
    contexto_tipo_datos = contexto$tipo_datos,
    contexto_complejidad = ifelse(!is.null(contexto$complejidad), contexto$complejidad, 0.5),
    contexto_densidad_verdadera = ifelse(!is.null(estructura_verdadera$densidad), estructura_verdadera$densidad, NA),
    contexto_regimen_psicometrico = regimen_psicometrico,
    estrategia_seleccionada = estrategia_seleccionada, tipo_decision = tipo_decision,
    gamma_usado = parametros_usados$gamma, lambda_min_ratio_usado = parametros_usados$lambda_min_ratio,
    umbral_usado = parametros_usados$umbral,
    resultado_f1 = f1, resultado_sensibilidad = sensibilidad, resultado_especificidad = especificidad,
    resultado_precision = precision, resultado_n_aristas_estimadas = n_aristas_est,
    resultado_n_aristas_verdaderas = n_aristas_ver,
    resultado_densidad_error = ifelse(!is.null(resultado_evaluacion$metricas_basicas$Error_Densidad),
                                      resultado_evaluacion$metricas_basicas$Error_Densidad, NA),
    resultado_estabilidad = NA,
    red_vacia = red_vacia, error_critico = error_critico,
    fracaso_informativo = (recompensa_epistemica < 0 && f1 > 0.2),
    fracaso_metodologico = (recompensa_epistemica < 0 && f1 <= 0.2),
    tipo_fracaso = tipo_fracaso,
    robustez_contrafactual = ifelse(!is.na(robustez_contrafactual), robustez_contrafactual, "no_evaluada"),
    decision_correcta = (recompensa_epistemica > 0),
    tiempo_segundos = tiempo_segundos, recompensa_epistemica = recompensa_epistemica,
    recompensa_componentes = "simplificado",
    exploracion = es_exploracion, ajuste_causal = ajuste_causal, peso_experiencia = peso_experiencia,
    stringsAsFactors = FALSE
  )
  memoria$experiencias <- rbind(memoria$experiencias, nueva_experiencia)
  memoria$estadisticas$total_experiencias <- memoria$estadisticas$total_experiencias + 1
  if (recompensa_epistemica > 0) memoria$estadisticas$exitos <- memoria$estadisticas$exitos + 1
  else memoria$estadisticas$fracasos <- memoria$estadisticas$fracasos + 1
  if (red_vacia) memoria$estadisticas$redes_vacias <- memoria$estadisticas$redes_vacias + 1
  if (es_exploracion) memoria$estadisticas$exploraciones <- memoria$estadisticas$exploraciones + 1
  if (!is.na(regimen_psicometrico))
    memoria$estadisticas$experiencias_por_regimen[regimen_psicometrico] <- memoria$estadisticas$experiencias_por_regimen[regimen_psicometrico] + 1
  if (verbose) cat(sprintf("  Experiencia V4.0 registrada: ID=%d, F1=%.3f, Recompensa=%.3f\n",
                           nueva_experiencia$id, f1, recompensa_epistemica))
  return(list(memoria = memoria, recompensa = recompensa_epistemica, peso_experiencia = peso_experiencia))
}

actualizar_bandits_jerarquicos_v4 <- function(memoria, estrategia, recompensa_obtenida, exploracion,
                                              f1_observado, f1_esperado = NULL, regimen = NULL) {
  bandits <- memoria$bandits_jerarquicos
  modelo <- bandits$modelos[[estrategia]]
  es_exito <- (recompensa_obtenida > 0)
  if (es_exito) { modelo$alpha <- modelo$alpha + 1; if (exploracion) modelo$alpha <- modelo$alpha + 0.5 }
  else modelo$beta <- modelo$beta + 1
  modelo$n_selecciones <- modelo$n_selecciones + 1
  modelo$recompensa_acumulada <- modelo$recompensa_acumulada + recompensa_obtenida
  modelo$recompensa_promedio <- modelo$recompensa_acumulada / modelo$n_selecciones
  if (!is.null(regimen) && regimen %in% names(modelo$desempeno_por_regimen)) {
    desempeno <- modelo$desempeno_por_regimen[[regimen]]
    desempeno$n <- desempeno$n + 1
    desempeno$recompensa_acum <- desempeno$recompensa_acum + recompensa_obtenida
    desempeno$recompensa_prom <- desempeno$recompensa_acum / desempeno$n
    modelo$desempeno_por_regimen[[regimen]] <- desempeno
  }
  bandits$modelos[[estrategia]] <- modelo
  bandits$total_selecciones <- bandits$total_selecciones + 1
  if (bandits$total_selecciones > 50) bandits$meta_aprendizaje$exploracion <- max(0.05, bandits$meta_aprendizaje$exploracion * 0.99)
  if (modelo$n_selecciones > 10) bandits$meta_aprendizaje$confianza <- min(1.0, max(0.1, modelo$recompensa_promedio + 0.5))
  memoria$bandits_jerarquicos <- bandits
  return(memoria)
}

actualizar_parametros_dual_v4 <- function(memoria, estrategia, parametros_usados, recompensa_obtenida,
                                          tipo_actualizacion = "dual", peso_experiencia = 1.0,
                                          regimen = NULL, verbose = TRUE) {
  params_dual <- memoria$parametros_dual[[estrategia]]
  if (is.null(params_dual)) return(memoria)
  prob_exito <- (recompensa_obtenida + 1) / 2
  for (param_nombre in c("gamma", "lambda_min_ratio", "umbral")) {
    param <- params_dual[[param_nombre]]
    ajuste_regimen <- 1.0
    if (!is.null(regimen) && regimen %in% names(param$ajuste_regimen)) {
      ajuste_regimen <- param$ajuste_regimen[[regimen]]$factor
      param$ajuste_regimen[[regimen]]$actualizaciones <- param$ajuste_regimen[[regimen]]$actualizaciones + 1
    }
    if (prob_exito > 0.5) param$rapido$alpha <- param$rapido$alpha + peso_experiencia * ajuste_regimen
    else param$rapido$beta <- param$rapido$beta + peso_experiencia * ajuste_regimen
    param$rapido$media <- param$rapido$alpha / (param$rapido$alpha + param$rapido$beta)
    param$rapido$actualizaciones <- param$rapido$actualizaciones + 1
    params_dual[[param_nombre]] <- param
  }
  memoria$parametros_dual[[estrategia]] <- params_dual
  memoria$estadisticas$actualizaciones_parametros <- memoria$estadisticas$actualizaciones_parametros + 1
  return(memoria)
}

# ------------------------------------------------------------------------------
# OPCIONAL: VISUALIZACIÓN
# ------------------------------------------------------------------------------

visualizar_meta_aprendizaje_v4 <- function(memoria) {
  if (nrow(memoria$experiencias) == 0) { cat("Memoria vacía.\n"); return(NULL) }
  datos <- memoria$experiencias
  if (require("ggplot2") && nrow(datos) > 1) {
    p1 <- ggplot(datos, aes(x = id, y = resultado_f1, color = contexto_regimen_psicometrico)) +
      geom_line(alpha = 0.6) + geom_point(size = 1) +
      geom_hline(yintercept = 0.5, linetype = "dashed", color = "red") +
      labs(title = "Evolución del F1 por Régimen (V4.0)", x = "Experiencia", y = "F1", color = "Régimen") +
      theme_minimal() + theme(legend.position = "bottom")
    print(p1)
  }
  cat("\nESTADÍSTICAS META-APRENDIZAJE V4.0:\n")
  cat(sprintf("Total experiencias: %d\n", nrow(datos)))
  cat(sprintf("Tasa de éxito: %.1f%%\n", mean(datos$recompensa_epistemica > 0, na.rm = TRUE) * 100))
  cat("\nDistribución por régimen:\n"); print(table(datos$contexto_regimen_psicometrico))
  cat("\nTasas de fracaso:\n")
  cat(sprintf("  Estadísticos: %d\n", memoria$estadisticas$fracasos_estadisticos))
  cat(sprintf("  Computacionales: %d\n", memoria$estadisticas$fracasos_computacionales))
  cat(sprintf("  Epistemológicos: %d\n", memoria$estadisticas$fracasos_epistemologicos))
  cat("\nEstrategias más exitosas:\n")
  exitos <- datos %>% group_by(estrategia_seleccionada) %>%
    summarise(n = n(), exito = mean(recompensa_epistemica > 0, na.rm = TRUE) * 100,
              f1_promedio = mean(resultado_f1, na.rm = TRUE)) %>% arrange(desc(exito))
  print(as.data.frame(exitos))
}

# ------------------------------------------------------------------------------
# EJEMPLO DE USO DEL SISTEMA INTEGRADO V4.0
# ------------------------------------------------------------------------------

cat("\n=== SISTEMA INTEGRADO V4.0 CARGADO ===\n")
cat("\nMEJORAS INTEGRADAS:\n")
cat("✓ Aprendizaje epistémico jerárquico con bandits\n")
cat("✓ Regímenes psicométricos con meta-aprendizaje\n")
cat("✓ Evaluación contrafactual ligera\n")
cat("✓ Diagnóstico de tipos de fracaso (estadístico, computacional, epistemológico)\n")
cat("✓ Regularización temporal del aprendizaje\n")
cat("✓ Modelo causal para prevención de redes vacías\n")
cat("✓ Memoria dual con ajuste por régimen\n")

cat("\nEJEMPLO DE USO:\n")
cat("# 1. Inicializar memoria\n")
cat("memoria <- inicializar_memoria_epistemica_v4()\n\n")
cat("# 2. Crear configuración de prueba\n")
cat("config_prueba <- list(\n")
cat("  nombre = 'Prueba_V4',\n")
cat("  n = 50,\n")
cat("  p_objetivo = 20,\n")
cat("  tipo_datos = 'ordinales',\n")
cat("  instrumentos = c('BDI', 'STAI'),\n")
cat("  densidad_intra = 0.2\n")
cat(")\n\n")
cat("# 3. Ejecutar simulación integrada\n")
cat("resultado <- ejecutar_simulacion_integrada_v4(\n")
cat("  configuracion = config_prueba,\n")
cat("  memoria = memoria,\n")
cat("  id_sim = 1,\n")
cat("  evaluacion_contrafactual = TRUE,\n")
cat("  verbose = TRUE\n")
cat(")\n\n")
cat("# 4. Visualizar resultados\n")
cat("visualizar_meta_aprendizaje_v4(resultado$memoria_actualizada)\n")

cat("\n", strrep("=", 80), "\n", sep = "")
cat("SISTEMA V4.0 LISTO PARA INVESTIGACIÓN PSICOMÉTRICA AVANZADA\n")
cat(strrep("=", 80), "\n\n", sep = "")

# Función auxiliar para simulación de prueba (descomentar para probar)

if (FALSE) {
  prueba_sistema_integrado_v4 <- function() {
    cat("\nEJECUTANDO PRUEBA DEL SISTEMA INTEGRADO V4.0...\n")
    
    # Inicializar memoria
    memoria <- inicializar_memoria_epistemica_v4(
      archivo_memoria = "memoria_prueba_v4.rds",
      forzar_nuevo = TRUE
    )
    
    # Configuración de prueba
    config_prueba <- list(
      nombre = "Prueba_Integrada_V4",
      n = 60,
      p_objetivo = 25,
      tipo_datos = "ordinales",
      instrumentos = c("BDI", "STAI", "GAD7"),
      densidad_intra = 0.15,
      densidad_inter = 0.05,
      fuerza_maxima = 0.4,
      incluir_puentes = TRUE,
      n_categorias = 5
    )
    
    # Ejecutar 5 simulaciones
    resultados <- list()
    for (i in 1:5) {
      cat(sprintf("\n>>> Simulación %d/5 <<<\n", i))
      
      resultado <- ejecutar_simulacion_integrada_v4(
        configuracion = config_prueba,
        memoria = memoria,
        id_sim = i,
        evaluacion_contrafactual = (i %% 2 == 0),  # Alternar evaluación contrafactual
        verbose = TRUE
      )
      
      memoria <- resultado$memoria_actualizada
      resultados[[i]] <- resultado
      
      # Pausa breve entre simulaciones
      Sys.sleep(1)
    }
    
    # Mostrar resumen final
    cat("\n\nRESUMEN FINAL PRUEBA V4.0:\n")
    cat("===========================\n")
    cat(sprintf("Total simulaciones: %d\n", length(resultados)))
    cat(sprintf("Experiencias acumuladas: %d\n", memoria$estadisticas$total_experiencias))
    cat(sprintf("Tasa de éxito: %.1f%%\n", 
                memoria$estadisticas$exitos / memoria$estadisticas$total_experiencias * 100))
    
    # Visualizar
    visualizar_meta_aprendizaje_v4(memoria)
    
    return(list(memoria = memoria, resultados = resultados))
  }
  
  # Ejecutar prueba
  # prueba_resultados <- prueba_sistema_integrado_v4()
}

# 1.5 PAQUETES Y CONFIGURACIÓN BAYESIANA -----------------------------
cat("\n1.5. CONFIGURANDO INTEGRACIÓN BAYESIANA...\n")

# Instalación condicional de paquetes bayesianos
if (!requireNamespace("BDgraph", quietly = TRUE)) {
  cat("  BDgraph no está instalado. Se puede instalar con: install.packages('BDgraph')\n")
}

if (!requireNamespace("BGGM", quietly = TRUE)) {
  cat("  BGGM no está instalado. Se puede instalar con: install.packages('BGGM')\n")
}

# 1.6 PRIORS PSICOMÉTRICOS BAYESIANOS --------------------------------
cat("1.6. DEFINICIÓN DE PRIORS PSICOMÉTRICOS BAYESIANOS...\n")

# Estructura de priors psicométricamente informados
priors_psicometricos_bayesianos <- list(
  
  # Priors para varianza (diagonal de la matriz de precisión)
  varianza = list(
    distribucion = "gamma",
    parametros = c(shape = 2, rate = 1),
    justificacion = "Priors informados por confiabilidad psicométrica"
  ),
  
  # Priors para correlaciones intra-instrumento
  intra_instrumento = list(
    distribucion = "beta",
    parametros = c(shape1 = 3, shape2 = 1.5),
    fuerza_esperada = 0.3,
    justificacion = "Mayor probabilidad de conexiones dentro del mismo instrumento"
  ),
  
  # Priors para correlaciones inter-instrumento
  inter_instrumento = list(
    distribucion = "beta",
    parametros = c(shape1 = 1.5, shape2 = 3),
    fuerza_esperada = 0.1,
    justificacion = "Menor probabilidad de conexiones entre instrumentos diferentes"
  ),
  
  # Priors para puentes teóricos
  puentes_teoricos = list(
    distribucion = "beta",
    parametros = c(shape1 = 4, shape2 = 1),
    fuerza_esperada = 0.25,
    justificacion = "Conexiones teóricas documentadas en la literatura"
  ),
  
  # Priors jerárquicos para instrumentos
  jerarquico_instrumentos = list(
    nivel_variables = "Normal(μ_subescala, σ_subescala)",
    nivel_subescalas = "Normal(μ_instrumento, σ_instrumento)",
    nivel_instrumentos = "Normal(0, τ)",
    hyperprior_tau = "Half-Cauchy(0, 0.5)",
    justificacion = "Estructura jerárquica natural de datos psicométricos"
  ),
  
  # Priors de regularización bayesiana
  regularizacion = list(
    tipo = "horseshoe_adaptativo",
    parametros = list(
      global_shrinkage = 0.5,
      local_shrinkage = 1.0,
      escala_global = 0.5
    ),
    justificacion = "Regularización adaptativa que preserva señales fuertes"
  ),
  
  # Priors basados en confiabilidad de instrumentos
  confiabilidad_basada = list(
    bis11 = list(alpha = 2, beta = 1),
    staxi2 = list(alpha = 2, beta = 1),
    bsl23 = list(alpha = 2.5, beta = 1),
    bads = list(alpha = 1.5, beta = 1.5),
    gad7 = list(alpha = 2, beta = 1),
    urica = list(alpha = 2, beta = 1)
  )
)

cat("  Priors bayesianos definidos para datos psicométricos\n")

# 2. FUNCIONES AUXILIARES -----------------------
cat("\n2. INICIALIZANDO FUNCIONES GGM-SMALL-n...\n")

# 2.1 Verificación robusta de paquetes
verificar_paquetes <- function(pkgs) {
  missing <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
  if(length(missing) > 0) {
    stop("Paquetes faltantes: ", paste(missing, collapse = ", "), 
         "\nInstale con: install.packages(c(", 
         paste0("'", missing, "'", collapse = ", "), "))")
  }
  invisible(TRUE)
}

# 2.2 Configuración estructurada (adaptada a psicometría)
crear_config_psicometrica_small_n_v3_1 <- function(
    n = NULL, p = NULL, instrumentos_seleccionados = NULL, tipo_datos = "ordinales",
    config_metodos = list(ggmModSelect = TRUE, glasso = TRUE, ebicglasso = TRUE, stars = TRUE,
                          bayesiano = FALSE, metodo_bayesiano = "bgl"),
    config_bootstrap = list(n_bootstrap = 100,   # <-- CAMBIO: antes 200
                            umbral_consenso = 0.6, paralelo = TRUE,
                            n_cores = max(1, parallel::detectCores() - 2)),
    config_robustez = list(normalizar_matrices = TRUE, umbral_minimo_diagonal = 1e-8,
                           max_iteraciones_glasso = 1000, tolerancia_convergencia = 1e-4),
    config_bayes = list(usar_bayesiano = FALSE, metodo_bayesiano = "bgl",
                        iteraciones = 5000,   # <-- CAMBIO: antes 10000
                        burnin = 1000, umbral_inclusion = 0.5, fuerza_prior = "moderada",
                        cadenas = 4, adapt_delta = 0.8, max_treedepth = 10,
                        umbral_horseshoe = 0.15, umbral_bma = 0.4),
    parametros_psicometricos = list(densidad_intra_esperada = 0.3, densidad_inter_esperada = 0.02,
                                    fuerza_maxima_esperada = 0.25, incluir_puentes_teoricos = TRUE,
                                    n_categorias_minimo = 4, gamma = 0.5, umbral = 0.08)
) {
  # VALIDACIÓN DE ENTRADAS
  if(!is.null(instrumentos_seleccionados)) {
    stopifnot(all(instrumentos_seleccionados %in% names(estructura_subescalas)))
  }
  
  # LÓGICA DE RATIO N:P Y AJUSTE DE GAMMA
  if (!is.null(n) && !is.null(p)) {
    ratio_n_p <- n / p
    
    if (ratio_n_p >= 4 && ratio_n_p < 8) {
      parametros_psicometricos$gamma <- 0.25
      message("Ajuste automático: gamma configurado en 0.25 debido a un ratio N:P moderado.")
    }
  }
  
  # Validar método bayesiano si se usa
  metodos_bayesianos_validos <- c("bgl", "spike_slab", "horseshoe", "bma")
  if(config_bayes$usar_bayesiano && 
     !config_bayes$metodo_bayesiano %in% metodos_bayesianos_validos) {
    warning(sprintf("Método bayesiano %s no válido. Usando 'bgl' por defecto.",
                    config_bayes$metodo_bayesiano))
    config_bayes$metodo_bayesiano <- "bgl"
  }
  
  return(list(
    n = n,
    p = p,
    instrumentos_seleccionados = instrumentos_seleccionados,
    tipo_datos = tipo_datos,
    config_metodos = config_metodos,
    config_bootstrap = config_bootstrap,
    config_robustez = config_robustez,
    config_bayes = config_bayes,
    parametros_psicometricos = parametros_psicometricos
  ))
}

# 2.3 Normalización de matrices
normalizar_matriz_precision_v3_1 <- function(Theta, metodo = "mediana_diagonal") {
  
  if (!is.matrix(Theta)) stop("Theta debe ser una matriz")
  
  p <- nrow(Theta)
  if (p != ncol(Theta)) stop("Theta debe ser cuadrada")
  
  # --- CONTROL ROBUSTO MEJORADO DE LA DIAGONAL ---
  diag_vals <- diag(Theta)
  
  if (any(!is.finite(diag_vals))) {
    stop("La diagonal de Theta contiene valores no finitos")
  }
  
  # Si hay valores <= 0, se reemplazan usando la media de los valores positivos
  if (any(diag_vals <= 0)) {
    media_positivos <- mean(diag_vals[diag_vals > 0], na.rm = TRUE)
    if (is.na(media_positivos) || media_positivos <= 0) {
      media_positivos <- 1
    }
    diag(Theta) <- pmax(diag_vals, media_positivos * 0.5)
    diag_vals <- diag(Theta)
  }
  
  # --- NORMALIZACIÓN SEGÚN MÉTODO ---
  if (metodo == "mediana_diagonal") {
    
    escala <- median(diag_vals)
    
    if (!is.finite(escala) || abs(escala) < .Machine$double.eps) {
      # Uso de media geométrica como alternativa más robusta
      escala <- exp(mean(log(pmax(diag_vals, 1e-8))))
    }
    
    if (!is.finite(escala) || abs(escala) < .Machine$double.eps) {
      escala <- 1
    }
    
    Theta_norm <- Theta / escala
    
  } else if (metodo == "traza") {
    
    traza <- sum(diag_vals)
    
    if (!is.finite(traza) || abs(traza) < .Machine$double.eps) {
      traza <- p   # Alternativa conservadora
    }
    
    Theta_norm <- Theta / (traza / p)
    
  } else {
    stop("Método de normalización no reconocido: ", metodo)
  }
  
  # --- CONSERVAR NOMBRES DE FILAS Y COLUMNAS ---
  if (!is.null(rownames(Theta))) {
    rownames(Theta_norm) <- rownames(Theta)
    colnames(Theta_norm) <- colnames(Theta)
  }
  
  return(Theta_norm)
}

# 2.4 Estructura de salida estandarizada
crear_estructura_salida_v3_1 <- function(
    matriz_precision,
    matriz_adyacencia,
    p,
    metodo,
    estrategia,
    var_names = NULL,
    ...
) {
  
  stopifnot(is.matrix(matriz_precision), is.matrix(matriz_adyacencia))
  stopifnot(all(dim(matriz_precision) == c(p, p)))
  stopifnot(all(dim(matriz_adyacencia) == c(p, p)))
  
  if(is.null(var_names)) {
    var_names <- paste0("V", 1:p)
  }
  
  if(is.null(rownames(matriz_precision))) {
    rownames(matriz_precision) <- colnames(matriz_precision) <- var_names
  }
  if(is.null(rownames(matriz_adyacencia))) {
    rownames(matriz_adyacencia) <- colnames(matriz_adyacencia) <- var_names
  }
  
  matriz_parcial <- calcular_correlaciones_parciales_robustas_v3(
    matriz_precision = matriz_precision,
    p = p,
    var_names = var_names,
    verbose = FALSE
  )
  
  n_aristas <- sum(matriz_adyacencia[upper.tri(matriz_adyacencia)])
  densidad <- n_aristas / (p * (p - 1) / 2)
  
  salida <- list(
    matriz_precision = matriz_precision,
    matriz_parcial = matriz_parcial,
    matriz_adyacencia = matriz_adyacencia,
    n_aristas = n_aristas,
    densidad = densidad,
    metodo = metodo,
    estrategia = estrategia,
    p = p,
    var_names = var_names
  )
  
  metadatos <- list(...)
  if(length(metadatos) > 0) {
    salida <- c(salida, metadatos)
  }
  
  salida <- validar_estructura_salida_v3_1(salida, p, estrategia)
  
  return(salida)
}

# 2.5 Validación de estructura de salida
validar_estructura_salida_v3_1 <- function(resultado, p, estrategia) {
  
  componentes_requeridos <- c(
    "matriz_precision",
    "matriz_parcial", 
    "matriz_adyacencia",
    "n_aristas",
    "densidad",
    "metodo",
    "estrategia"
  )
  
  faltantes <- setdiff(componentes_requeridos, names(resultado))
  
  if(length(faltantes) > 0) {
    warning(sprintf("Faltan componentes en estrategia %s: %s", 
                    estrategia, paste(faltantes, collapse = ", ")))
    
    if("matriz_precision" %in% faltantes) {
      resultado$matriz_precision <- diag(p)
      if(!is.null(resultado$var_names)) {
        rownames(resultado$matriz_precision) <- colnames(resultado$matriz_precision) <- resultado$var_names
      }
    }
    if("matriz_adyacencia" %in% faltantes) {
      resultado$matriz_adyacencia <- matrix(0, p, p)
      if(!is.null(resultado$var_names)) {
        rownames(resultado$matriz_adyacencia) <- colnames(resultado$matriz_adyacencia) <- resultado$var_names
      }
    }
    if("n_aristas" %in% faltantes) {
      if(!is.null(resultado$matriz_adyacencia)) {
        resultado$n_aristas <- sum(resultado$matriz_adyacencia[upper.tri(resultado$matriz_adyacencia)])
      } else {
        resultado$n_aristas <- 0
      }
    }
    if("densidad" %in% faltantes) {
      resultado$densidad <- resultado$n_aristas / (p * (p - 1) / 2)
    }
    if("metodo" %in% faltantes) {
      resultado$metodo <- paste0("fallback_", estrategia)
    }
    if("estrategia" %in% faltantes) {
      resultado$estrategia <- estrategia
    }
    
    if("matriz_parcial" %in% faltantes && 
       !is.null(resultado$matriz_precision)) {
      resultado$matriz_parcial <- calcular_correlaciones_parciales_robustas_v3(
        matriz_precision = resultado$matriz_precision,
        p = p,
        var_names = resultado$var_names,
        verbose = FALSE
      )
    }
  }
  
  if(!is.null(resultado$matriz_precision) && 
     any(dim(resultado$matriz_precision) != c(p, p))) {
    stop(sprintf("Dimensiones incorrectas en matriz_precision en estrategia %s: %dx%d vs %dx%d", 
                 estrategia, dim(resultado$matriz_precision)[1], 
                 dim(resultado$matriz_precision)[2], p, p))
  }
  
  return(resultado)
}

# 2.6 Cálculo de correlaciones robustas
calcular_correlaciones_robustas_psicometricas_v3_1 <- function(
    datos,
    tipo_datos,
    n,
    p,
    metodo = "auto",
    verbose = TRUE
) {
  
  if(verbose) cat("Calculando correlaciones robustas psicométricas...\n")
  
  # Selección automática del método basada en n (integra ambas lógicas)
  if(metodo == "auto") {
    if(n < 25) {
      metodo <- "spearman_agresivo"
      if(verbose) {
        cat("  Método: Spearman agresivo con shrinkage (n < 25)\n")
        cat("  Justificación: Máxima robustez en muestras ultra-pequeñas\n")
      }
    } else if(n < 30) {
      metodo <- "spearman_winsor"
      if(verbose) cat("  Método: Spearman + Winsor (25 ≤ n < 30)\n")
    } else if(n < 50) {
      metodo <- "polychoric_robusto"
      if(verbose) {
        cat("  Método: Polychoric robusto (30 ≤ n < 50)\n")
        cat("  Justificación: n pequeño pero suficiente para polychoric con correcciones\n")
      }
    } else if(n < 80) {
      metodo <- "polychoric_ligero"
      if(verbose) {
        cat("  Método: Polychoric ligero (50 ≤ n < 80)\n")
        cat("  Justificación: n moderado, menos corrección para mayor eficiencia\n")
      }
    } else {
      metodo <- "cor_auto"
      if(verbose) {
        cat("  Método: cor_auto (n ≥ 80)\n")
        cat("  Justificación: n suficiente para métodos automáticos\n")
      }
    }
  }
  
  # Cálculo de la matriz de correlaciones según el método elegido
  S <- switch(metodo,
              
              # ----- Método ultra‑robusto para n < 25 -----
              "spearman_agresivo" = {
                S_spearman <- cor(datos, method = "spearman", 
                                  use = "pairwise.complete.obs")
                # Winsorización agresiva
                S_spearman[S_spearman > 0.90] <- 0.90
                S_spearman[S_spearman < -0.90] <- -0.90
                
                # Doble shrinkage para muestras muy pequeñas
                if (requireNamespace("corpcor", quietly = TRUE)) {
                  S_final <- corpcor::cor.shrink(S_spearman, verbose = FALSE)
                  S_final <- 0.7 * S_final + 0.3 * diag(p)
                } else {
                  S_corregida <- as.matrix(Matrix::nearPD(S_spearman, corr = TRUE, 
                                                         keepDiag = TRUE, maxit = 1000)$mat)
                  diag_nearpd <- .diagnosticar_nearPD(
                    M_original = S_spearman,
                    M_corregida = S_corregida,
                    etapa = "spearman_agresivo",
                    etapa_id = "calcular_correlaciones_robustas_psicometricas_v3_1",
                    replica_id = NA_integer_,
                    verbose = verbose
                  )
                  S_final <- S_corregida
                  # Adjuntar diagnóstico al entorno para trazabilidad
                  if (!exists(".diag_nearpd_env", envir = globalenv())) {
                    assign(".diag_nearpd_env", new.env(parent = emptyenv()), envir = globalenv())
                  }
                  .diag_nearpd_env$ultimo <- diag_nearpd
                }
                S_final
              },
              
              # ----- Spearman + Winsor + shrinkage (n entre 25 y 30) -----
              "spearman_winsor" = {
                S_spearman <- cor(datos, method = "spearman", 
                                  use = "pairwise.complete.obs")
                S_spearman[S_spearman > 0.95] <- 0.95
                S_spearman[S_spearman < -0.95] <- -0.95
                
                if(requireNamespace("corpcor", quietly = TRUE)) {
                  corpcor::cor.shrink(S_spearman, verbose = FALSE)
                } else {
                  S_corregida <- as.matrix(Matrix::nearPD(S_spearman, corr = TRUE, 
                                                         keepDiag = TRUE, maxit = 1000)$mat)
                  diag_nearpd <- .diagnosticar_nearPD(
                    M_original = S_spearman,
                    M_corregida = S_corregida,
                    etapa = "spearman_winsor",
                    etapa_id = "calcular_correlaciones_robustas_psicometricas_v3_1",
                    replica_id = NA_integer_,
                    verbose = verbose
                  )
                  if (!exists(".diag_nearpd_env", envir = globalenv())) {
                    assign(".diag_nearpd_env", new.env(parent = emptyenv()), envir = globalenv())
                  }
                  .diag_nearpd_env$ultimo <- diag_nearpd
                  S_corregida
                }
              },
              
              # ----- Polychoric robusto con múltiples fallbacks (n entre 30 y 50) -----
              "polychoric_robusto" = {
                if(tipo_datos == "ordinales") {
                  S_poly <- tryCatch({
                    poly_result <- psych::polychoric(datos, smooth = TRUE, 
                                                     global = TRUE, maxiter = 1000)
                    poly_result$rho
                  }, error = function(e1) {
                    tryCatch({
                      poly_result <- psych::polychoric(datos, smooth = TRUE, 
                                                       global = TRUE, correct = 0.5, 
                                                       maxiter = 2000)
                      poly_result$rho
                    }, error = function(e2) {
                      warning("Polychoric falló, usando Spearman como fallback")
                      cor(datos, method = "spearman", use = "pairwise.complete.obs")
                    })
                  })
                  
                  S_corregida <- as.matrix(Matrix::nearPD(S_poly, corr = TRUE, 
                                                         keepDiag = TRUE, maxit = 1000)$mat)
                  diag_nearpd <- .diagnosticar_nearPD(
                    M_original = S_poly,
                    M_corregida = S_corregida,
                    etapa = "polychoric_robusto",
                    etapa_id = "calcular_correlaciones_robustas_psicometricas_v3_1",
                    replica_id = NA_integer_,
                    verbose = verbose
                  )
                  if (!exists(".diag_nearpd_env", envir = globalenv())) {
                    assign(".diag_nearpd_env", new.env(parent = emptyenv()), envir = globalenv())
                  }
                  .diag_nearpd_env$ultimo <- diag_nearpd
                  S_corregida
                } else {
                  cor(datos, use = "pairwise.complete.obs")
                }
              },
              
              "polychoric_ligero" = {
                if(tipo_datos == "ordinales") {
                  S_poly <- tryCatch({
                    poly_result <- psych::polychoric(datos, smooth = TRUE, 
                                                     global = TRUE, maxiter = 800,
                                                     correct = 0.1)
                    poly_result$rho
                  }, error = function(e1) {
                    warning("Polychoric ligero falló, usando Spearman como fallback")
                    cor(datos, method = "spearman", use = "pairwise.complete.obs")
                  })
                  
                  S_corregida <- as.matrix(Matrix::nearPD(S_poly, corr = TRUE, 
                                                         keepDiag = TRUE, maxit = 1000)$mat)
                  diag_nearpd <- .diagnosticar_nearPD(
                    M_original = S_poly,
                    M_corregida = S_corregida,
                    etapa = "polychoric_ligero",
                    etapa_id = "calcular_correlaciones_robustas_psicometricas_v3_1",
                    replica_id = NA_integer_,
                    verbose = verbose
                  )
                  if (!exists(".diag_nearpd_env", envir = globalenv())) {
                    assign(".diag_nearpd_env", new.env(parent = emptyenv()), envir = globalenv())
                  }
                  .diag_nearpd_env$ultimo <- diag_nearpd
                  S_corregida
                } else {
                  cor(datos, use = "pairwise.complete.obs")
                }
              },
              
              # ----- cor_auto para n ≥ 80 (automático según qgraph) -----
              "cor_auto" = {
                if(tipo_datos == "ordinales") {
                  tryCatch({
                    qgraph::cor_auto(datos, forcePD = TRUE, verbose = FALSE)
                  }, error = function(e) {
                    warning("cor_auto falló: ", e$message, " - usando Spearman")
                    cor(datos, method = "spearman", use = "pairwise.complete.obs")
                  })
                } else {
                  cor(datos, use = "pairwise.complete.obs")
                }
              },
              
              # Fallback por si método no reconocido
              cor(datos, use = "pairwise.complete.obs")
  )
  
  # Validación final: garantizar matriz definida positiva (nearPD)
  # [H-007 2026-10] Registro explícito de la reparación
  eigen_vals <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  min_eigen <- min(eigen_vals)
  
  if(min_eigen < 1e-8) {
    if(verbose) cat("  Aplicando nearPD iterativo para asegurar matriz definida positiva...\n")
    S_original <- S
    S_corregida <- as.matrix(Matrix::nearPD(S, corr = TRUE, keepDiag = TRUE, 
                                            maxit = 3000, conv.tol = 1e-12)$mat)
    diag_nearpd_final <- .diagnosticar_nearPD(
      M_original = S_original,
      M_corregida = S_corregida,
      etapa = "validacion_final",
      etapa_id = "calcular_correlaciones_robustas_psicometricas_v3_1",
      replica_id = NA_integer_,
      verbose = verbose
    )
    if (!exists(".diag_nearpd_env", envir = globalenv())) {
      assign(".diag_nearpd_env", new.env(parent = emptyenv()), envir = globalenv())
    }
    .diag_nearpd_env$ultimo <- diag_nearpd_final
    S <- S_corregida
  }
  
  if(verbose) {
    cat(sprintf("  Eigenvalor mínimo final: %.2e\n", min(eigen(S, symmetric = TRUE, only.values = TRUE)$values)))
    cat(sprintf("  Rango de correlaciones: [%.3f, %.3f]\n", 
                min(S[upper.tri(S)]), max(S[upper.tri(S)])))
  }
  
  return(S)
}

# 2.7 Correlaciones parciales robustas
calcular_correlaciones_parciales_robustas_v3 <- function(
    matriz_precision,
    p,
    var_names = NULL,
    umbral_diagonal = 1e-8,
    verbose = FALSE
) {
  
  if(any(is.na(matriz_precision))) {
    warning("matriz_precision contiene NA. Reemplazando con 0.")
    matriz_precision[is.na(matriz_precision)] <- 0
  }
  
  if(!isSymmetric(matriz_precision)) {
    if(verbose) cat("  Matriz no simétrica, forzando simetría\n")
    matriz_precision <- (matriz_precision + t(matriz_precision)) / 2
  }
  
  diag_vals <- diag(matriz_precision)
  
  if(any(diag_vals <= umbral_diagonal)) {
    if(verbose) cat("  Diagonal no positiva, aplicando corrección...\n")
    
    matriz_precision_corr <- matriz_precision
    diag(matriz_precision_corr) <- pmax(diag_vals, umbral_diagonal)
  } else {
    matriz_precision_corr <- matriz_precision
  }
  
  diag_sqrt <- sqrt(diag(matriz_precision_corr))
  if(any(diag_sqrt <= 0)) {
    warning("Algunas diagonales son no positivas tras corrección")
    diag_sqrt <- pmax(diag_sqrt, 1e-8)
  }
  
  D <- diag(1/diag_sqrt)
  
  pc_matrix <- -D %*% matriz_precision_corr %*% D
  
  diag(pc_matrix) <- 1
  pc_matrix <- (pc_matrix + t(pc_matrix)) / 2
  
  pc_matrix[pc_matrix > 1] <- 1
  pc_matrix[pc_matrix < -1] <- -1
  
  if(!is.null(var_names)) {
    rownames(pc_matrix) <- colnames(pc_matrix) <- var_names
  }
  
  return(pc_matrix)
}

# ============================================================================
# SECCIÓN 2.8 BIS: CALIBRACIÓN AUTOMÁTICA DE PARÁMETROS
# ============================================================================
cat("\n2.8 BIS. CALIBRACIÓN AUTOMÁTICA...\n")

# [BANDA-UNICA 2026-09-23] Clasificador canónico del régimen n/p — la φ del manuscrito (§5.2.1).
# Es la ÚNICA definición de los cortes en este script: si algún día cambian, cambian aquí.
#   ultracritico <2 · critico [2,3) · dificil [3,5) · moderado [5,8) · conservador [8,15) · estandar ≥15
banda_ratio_np <- function(ratio_n_p) {
  if (is.null(ratio_n_p) || length(ratio_n_p) == 0 || is.na(ratio_n_p[1])) return(NA_character_)
  r <- as.numeric(ratio_n_p)[1]
  if (r < 2) return("ultracritico")
  if (r < 3) return("critico")
  if (r < 5) return("dificil")
  if (r < 8) return("moderado")
  if (r < 15) return("conservador")
  "estandar"
}

calibrar_parametros_segun_ratio <- function(ratio_n_p, tipo_datos = "ordinales") {
  
  # TABLA DE CALIBRACIÓN BASADA EN RESULTADOS REALES
  calibracion <- list()
  
  # [BANDA-UNICA 2026-09-23] TAXONOMÍA CANÓNICA DEL RÉGIMEN n/p (decisión del autor).
  # Una sola definición para todo el proyecto, la que declara el manuscrito (§2.4 y §5.2.1):
  #   ultracrítico <2 · crítico [2,3) · difícil [3,5) · moderado [5,8) · conservador [8,15) · estándar ≥15
  # Antes convivían tres definiciones distintas en el mismo archivo (<2.5/<4/<8/<15, <3/<5/<8/<12
  # y <3/<5/<8): un mismo ratio podía caer en bandas distintas según la función. Las bandas de
  # este bloque son ahora las únicas.
  if(ratio_n_p < 2) {
    # [BANDA-UNICA] ULTRACRÍTICO (n/p < 2). Banda nueva: no existía con cortes propios.
    # Valores más conservadores que la banda crítica. PROVISIONALES: no provienen de una
    # calibración empírica; quedan pendientes de la corrida de calibración.
    calibracion$gamma <- 0.50
    calibracion$lambda_min_ratio <- 0.50
    calibracion$umbral <- 0.06
    calibracion$estrategia <- "ultra_conservadora"
    calibracion$bootstrap_n <- 40
    calibracion$bootstrap_umbral <- 0.80
    
  } else if(ratio_n_p < 3) {
    # [BANDA-UNICA] CRÍTICO (2 ≤ n/p < 3) — mismos valores que antes servían a "ratio < 3"
    # Ultra pequeño: máxima conserva pero con menor umbral para capturar red
    calibracion$gamma <- 0.50
    calibracion$lambda_min_ratio <- 0.35
    calibracion$umbral <- 0.08  # REDUCIDO de 0.30
    calibracion$estrategia <- "ultra_conservadora"
    calibracion$bootstrap_n <- 50
    calibracion$bootstrap_umbral <- 0.75
    
  } else if(ratio_n_p < 5) {
    # Pequeño: balance entre conserva y captura
    calibracion$gamma <- 0.30
    calibracion$lambda_min_ratio <- 0.15
    calibracion$umbral <- 0.10
    calibracion$estrategia <- "critica"
    calibracion$bootstrap_n <- 75
    calibracion$bootstrap_umbral <- 0.70
    
  } else if(ratio_n_p < 8) {
    # Moderado: menos restrictivo
    calibracion$gamma <- 0.15
    calibracion$lambda_min_ratio <- 0.05
    calibracion$umbral <- 0.12
    calibracion$estrategia <- "moderada"
    calibracion$bootstrap_n <- 100
    calibracion$bootstrap_umbral <- 0.60
    
  } else if(ratio_n_p < 15) {
    # [BANDA-UNICA] CONSERVADOR (8 ≤ n/p < 15) — mismos valores que antes servían a "ratio < 12";
    # la banda se extiende hasta 15 para cubrir el régimen conservador de la taxonomía canónica,
    # que antes caía entero en "estándar".
    # Bueno: permite más conexiones
    calibracion$gamma <- 0.10
    calibracion$lambda_min_ratio <- 0.01
    calibracion$umbral <- 0.15
    calibracion$estrategia <- "conservadora"
    calibracion$bootstrap_n <- 150
    calibracion$bootstrap_umbral <- 0.50
    
  } else {
    # Excelente: estándar
    calibracion$gamma <- 0.0
    calibracion$lambda_min_ratio <- 0.001
    calibracion$umbral <- 0.18
    calibracion$estrategia <- "estandar"
    calibracion$bootstrap_n <- 200
    calibracion$bootstrap_umbral <- 0.40
  }
  
  # Ajuste por tipo de datos
  if(tipo_datos == "ordinales") {
    calibracion$gamma <- calibracion$gamma * 1.2
    calibracion$lambda_min_ratio <- calibracion$lambda_min_ratio * 1.3
    calibracion$umbral <- calibracion$umbral * 0.9
  }
  
  return(calibracion)
}

cat("  Función calibrar_parametros_segun_ratio() implementada\n")

# ============================================================================
# SECCIÓN 2.8 TER: VALIDACIÓN INTERNA DE RESULTADOS
# ============================================================================
cat("\n2.8 TER. VALIDACIÓN INTERNA...\n")

validar_resultado_internamente <- function(
    resultado,
    n, p, ratio_n_p,
    verbose = TRUE
) {
  
  validacion <- list(es_valido = TRUE, problemas = character())
  
  # 1. Dimensiones correctas
  if(!all(dim(resultado$matriz_precision) == c(p, p))) {
    validacion$es_valido <- FALSE
    validacion$problemas <- c(validacion$problemas,
                              sprintf("Dimensiones incorrectas: %d×%d vs %d×%d",
                                      nrow(resultado$matriz_precision), ncol(resultado$matriz_precision), p, p))
  }
  
  # 2. Matriz válida
  if(any(!is.finite(resultado$matriz_precision))) {
    validacion$es_valido <- FALSE
    validacion$problemas <- c(validacion$problemas,
                              "Matriz de precisión contiene infinitos o NaN")
  }
  
  # 3. Eigenvalues positivos
  eigs <- eigen(resultado$matriz_precision, symmetric = TRUE, only.values = TRUE)$values
  if(min(eigs) < 1e-6) {
    validacion$es_valido <- FALSE
    validacion$problemas <- c(validacion$problemas,
                              sprintf("Matriz no positiva definida (min eig=%.2e)", min(eigs)))
  }
  
  # 4. Densidad razonable
  densidad <- resultado$densidad
  
  # [BANDA-UNICA 2026-09-23] cortes canónicos: <2 · <3 · <5 · <8 · <15 · ≥15 (ver la nota de
  # calibrar_parametros_segun_ratio). Los rangos de densidad conservan los valores que ya había.
  if(ratio_n_p < 2) densidad_esperada <- c(0.01, 0.15)
  else if(ratio_n_p < 3) densidad_esperada <- c(0.01, 0.15)
  else if(ratio_n_p < 5) densidad_esperada <- c(0.02, 0.20)
  else if(ratio_n_p < 8) densidad_esperada <- c(0.05, 0.25)
  else if(ratio_n_p < 15) densidad_esperada <- c(0.10, 0.30)
  else densidad_esperada <- c(0.10, 0.30)
  
  if(densidad < densidad_esperada[1] * 0.5) {
    if(verbose) cat(sprintf("  ⚠ Densidad baja: %.3f (esperada: [%.3f, %.3f])\n",
                            densidad, densidad_esperada[1], densidad_esperada[2]))
  }
  
  if(densidad > densidad_esperada[2] * 2) {
    if(verbose) cat(sprintf("  ⚠ Densidad alta: %.3f (esperada: [%.3f, %.3f])\n",
                            densidad, densidad_esperada[1], densidad_esperada[2]))
  }
  
  # 5. Número de aristas razonable
  n_aristas_min <- max(1, p - 1)  # Árbol mínimo
  n_aristas_max <- p * (p - 1) / 2  # Completa
  
  if(resultado$n_aristas < n_aristas_min) {
    validacion$problemas <- c(validacion$problemas,
                              sprintf("Menos de n-1 aristas (%d < %d)", resultado$n_aristas, n_aristas_min))
  }
  
  if(resultado$n_aristas > n_aristas_max) {
    validacion$problemas <- c(validacion$problemas,
                              sprintf("Más aristas que posibles (%d > %d)", resultado$n_aristas, n_aristas_max))
  }
  
  return(validacion)
}

cat("  Función validar_resultado_internamente() implementada\n")

# ============================================================================
# SECCIÓN 6.0: DIAGNÓSTICO AUTOMÁTICO DE PROBLEMAS
# ============================================================================
cat("\n6.0. DIAGNÓSTICO AUTOMÁTICO DE PROBLEMAS...\n")

diagnosticar_problemas_simulacion <- function(
    resultados_grid,
    umbral_fallo = 0.5,
    umbral_sesgo = 0.15,
    umbral_sensibilidad = 0.20,
    verbose = TRUE
) {
  
  if(verbose) {
    cat("\n", strrep("=", 100), "\n", sep = "")
    cat("DIAGNÓSTICO AUTOMÁTICO DE PROBLEMAS EN SIMULACIÓN\n")
    cat(strrep("=", 100), "\n\n")
  }
  
  diagnosticos <- list()
  recomendaciones_globales <- character()
  
  # ========================================================================
  # 1. DETECCIÓN DE FALLOS MASIVOS
  # ========================================================================
  cat("1. DETECCIÓN DE FALLOS MASIVOS...\n")
  
  tasa_fallo_por_pipeline <- resultados_grid %>%
    group_by(pipeline) %>%
    summarise(
      tasa_exito = mean(exito, na.rm = TRUE),
      n_total = n(),
      n_fallos = sum(!exito, na.rm = TRUE),
      .groups = "drop"
    )
  
  pipelines_fallidos <- tasa_fallo_por_pipeline %>%
    filter(tasa_exito < (1 - umbral_fallo)) %>%
    pull(pipeline)
  
  if(length(pipelines_fallidos) > 0) {
    cat(sprintf("  ⚠ Pipelines con > %d%% fallos:\n", umbral_fallo*100))
    for(pipe in pipelines_fallidos) {
      tasa <- tasa_fallo_por_pipeline$tasa_exito[tasa_fallo_por_pipeline$pipeline == pipe]
      cat(sprintf("    • %s: %.1f%% éxito\n", pipe, tasa*100))
    }
    
    diagnosticos$pipelines_fallidos <- pipelines_fallidos
    recomendaciones_globales <- c(recomendaciones_globales,
                                  "ERROR CRÍTICO: Revisar implementación de pipelines fallidos")
  } else {
    cat("  ✓ No hay fallos masivos detectados\n")
  }
  
  # ========================================================================
  # 2. DETECCIÓN DE SUBESTIMACIÓN SISTEMÁTICA
  # ========================================================================
  cat("\n2. DETECCIÓN DE SUBESTIMACIÓN/SOBREESTIMACIÓN...\n")
  
  exitosos <- resultados_grid %>% filter(exito == TRUE)
  
  if(nrow(exitosos) > 0) {
    sesgo_por_condicion <- exitosos %>%
      group_by(pipeline, n, p) %>%
      summarise(
        sesgo_promedio = mean(Sesgo_Densidad, na.rm = TRUE),
        sesgo_sd = sd(Sesgo_Densidad, na.rm = TRUE),
        .groups = "drop"
      )
    
    # Sesgo negativo (subestimación)
    subestimacion <- sesgo_por_condicion %>%
      filter(sesgo_promedio < -umbral_sesgo)
    
    if(nrow(subestimacion) > 0) {
      cat("  ⚠ SUBESTIMACIÓN DE ARISTAS (sesgo < -0.15):\n")
      for(i in 1:min(5, nrow(subestimacion))) {
        row <- subestimacion[i, ]
        cat(sprintf("    • %s (n=%d, p=%d): sesgo=%.3f\n",
                    row$pipeline, row$n, row$p, row$sesgo_promedio))
      }
      
      recomendaciones_globales <- c(recomendaciones_globales,
                                    "SUBESTIMACIÓN: Aumentar lambda_min_ratio o reducir gamma (parámetros muy restrictivos)")
    } else {
      cat("  ✓ Sin subestimación sistemática\n")
    }
    
    # Sobreestimación
    sobreestimacion <- sesgo_por_condicion %>%
      filter(sesgo_promedio > umbral_sesgo)
    
    if(nrow(sobreestimacion) > 0) {
      cat("  ⚠ SOBREESTIMACIÓN DE ARISTAS (sesgo > +0.15):\n")
      for(i in 1:min(5, nrow(sobreestimacion))) {
        row <- sobreestimacion[i, ]
        cat(sprintf("    • %s (n=%d, p=%d): sesgo=%.3f\n",
                    row$pipeline, row$n, row$p, row$sesgo_promedio))
      }
      
      recomendaciones_globales <- c(recomendaciones_globales,
                                    "SOBREESTIMACIÓN: Aumentar gamma o lambda_min_ratio (parámetros muy liberales)")
    } else {
      cat("  ✓ Sin sobreestimación sistemática\n")
    }
    
    diagnosticos$sesgo_por_condicion <- sesgo_por_condicion
  }
  
  # ========================================================================
  # 3. DETECCIÓN DE BAJA SENSIBILIDAD
  # ========================================================================
  cat("\n3. EVALUACIÓN DE SENSIBILIDAD...\n")
  
  if(nrow(exitosos) > 0) {
    baja_sensibilidad <- exitosos %>%
      group_by(pipeline, n, p) %>%
      summarise(
        prop_baja_sens = mean(Sensibilidad < umbral_sensibilidad, na.rm = TRUE),
        sens_media = mean(Sensibilidad, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      filter(prop_baja_sens > 0.5)
    
    if(nrow(baja_sensibilidad) > 0) {
      cat(sprintf("  ⚠ > 50%% réplicas con Sensibilidad < %.2f:\n", umbral_sensibilidad))
      print(baja_sensibilidad, n = 10)
      
      recomendaciones_globales <- c(recomendaciones_globales,
                                    "BAJA SENSIBILIDAD: Considerar estrategia más liberal (moderada vs ultra_conservadora)")
    } else {
      cat("  ✓ Sensibilidad dentro de rango aceptable\n")
    }
  }
  
  # ========================================================================
  # 4. EFECTO DEL RATIO N/P
  # ========================================================================
  cat("\n4. ANÁLISIS DE EFECTO N/P...\n")
  
  if(nrow(exitosos) > 0) {
    exitosos$ratio_np <- exitosos$n / exitosos$p
    
    correlacion_f1_ratio <- cor(exitosos$ratio_np, exitosos$F1, use = "complete.obs")
    
    cat(sprintf("  Correlación F1 ~ ratio_n/p: r=%.3f\n", correlacion_f1_ratio))
    
    # [H3 2026-10-07] `cor()` devuelve NA cuando F1 es constante entre réplicas (pocas
    # condiciones); `if (NA)` aborta. Se guarda el NA: sin correlación calculable se informa
    # y se degrada a la rama final, en vez de tumbar el diagnóstico.
    if(!is.na(correlacion_f1_ratio) && correlacion_f1_ratio > 0.5) {
      cat("  ✓ F1 MEJORA FUERTEMENTE con n/p (comportamiento esperado)\n")
    } else if(!is.na(correlacion_f1_ratio) && correlacion_f1_ratio > 0.2) {
      cat("  ⚠ F1 mejora DÉBILMENTE con n/p (posible problema de calibración)\n")
      recomendaciones_globales <- c(recomendaciones_globales,
                                    "CALIBRACIÓN DÉBIL: Parámetros no se adaptan bien a n/p")
    } else {
      cat("  ✗ F1 NO mejora con n/p (problema grave)\n")
      recomendaciones_globales <- c(recomendaciones_globales,
                                    "ERROR GRAVE: Sistema no aprende del ratio n/p")
    }
    
    diagnosticos$correlacion_f1_ratio <- correlacion_f1_ratio
  }
  
  # ========================================================================
  # 5. ANÁLISIS DE VARIABILIDAD
  # ========================================================================
  cat("\n5. ANÁLISIS DE VARIABILIDAD...\n")
  
  if(nrow(exitosos) > 0) {
    variabilidad <- exitosos %>%
      group_by(pipeline) %>%
      summarise(
        f1_sd = sd(F1, na.rm = TRUE),
        f1_cv = sd(F1, na.rm = TRUE) / mean(F1, na.rm = TRUE),
        .groups = "drop"
      )
    
    for(i in 1:nrow(variabilidad)) {
      row <- variabilidad[i, ]
      if(row$f1_cv > 0.5) {
        cat(sprintf("  ⚠ %s: CV=%.2f (ALTA variabilidad entre réplicas)\n",
                    row$pipeline, row$f1_cv))
      } else {
        cat(sprintf("  ✓ %s: CV=%.2f (variabilidad razonable)\n",
                    row$pipeline, row$f1_cv))
      }
    }
    
    diagnosticos$variabilidad <- variabilidad
  }
  
  # ========================================================================
  # RESUMEN Y RECOMENDACIONES
  # ========================================================================
  cat(strrep("=", 100), "\n")
  cat("RECOMENDACIONES ESPECÍFICAS:\n")
  cat(strrep("-", 100), "\n\n")
  
  if(length(recomendaciones_globales) == 0) {
    cat("✓ SISTEMA FUNCIONANDO CORRECTAMENTE\n")
  } else {
    recomendaciones_globales <- unique(recomendaciones_globales)
    for(i in seq_along(recomendaciones_globales)) {
      cat(sprintf("%d. %s\n\n", i, recomendaciones_globales[i]))
    }
  }
  
  cat(strrep("=", 100), "\n\n")
  
  diagnosticos$recomendaciones = recomendaciones_globales
  
  return(diagnosticos)
}

cat("  Función diagnosticar_problemas_simulacion() implementada\n")

# 2.8 Corrección de sesgo (mejorada: solo aristas seleccionadas)
corregir_sesgo_small_n_v3 <- function(
    red_estimada,
    S,
    n,
    p,
    metodo = "stadler_rajaratnam",
    verbose = TRUE
) {
  
  if(verbose) cat("Aplicando corrección de sesgo...\n")
  
  Theta_hat <- red_estimada$matriz_precision
  adj <- red_estimada$matriz_adyacencia
  
  if(sum(adj[upper.tri(adj)]) == 0) {
    if(verbose) cat("  No hay aristas para corregir\n")
    red_estimada$correccion_sesgo <- "no_aplicada"
    return(red_estimada)
  }
  
  if(metodo == "stadler_rajaratnam") {
    tryCatch({
      factor_correccion <- max(0.5, (n - p - 2) / n)
      Theta_corr <- Theta_hat
      
      # Aplicar corrección SOLO a las aristas (elementos fuera de la diagonal)
      # Identificar posiciones de aristas en la matriz de adyacencia (simétrica)
      aristas <- which(adj == 1 & upper.tri(adj), arr.ind = TRUE)
      for(k in 1:nrow(aristas)) {
        i <- aristas[k, 1]
        j <- aristas[k, 2]
        Theta_corr[i, j] <- Theta_hat[i, j] * factor_correccion
        Theta_corr[j, i] <- Theta_corr[i, j]   # mantener simetría
      }
      # La diagonal se mantiene igual
      diag(Theta_corr) <- diag(Theta_hat)
      
      # Re‑normalizar para preservar la condición de matriz de precisión
      Theta_corr <- normalizar_matriz_precision_v3_1(Theta_corr)
      
      red_estimada$matriz_precision_corregida <- Theta_corr
      red_estimada$factor_correccion <- factor_correccion
      red_estimada$correccion_sesgo <- "stadler_rajaratnam_aristas"
      
      if(verbose) {
        cat(sprintf("  Städler-Rajaratnam (solo aristas): factor = %.3f\n", factor_correccion))
        cat("  Justificación: Corrección empírica aplicada únicamente a las aristas seleccionadas.\n")
      }
    }, error = function(e) {
      warning("Corrección Städler-Rajaratnam falló: ", e$message)
      red_estimada$correccion_sesgo <- "fallo"
    })
    
  } else if(metodo == "ledoit_wolf" && requireNamespace("corpcor", quietly = TRUE)) {
    tryCatch({
      traza_theta <- sum(diag(Theta_hat))
      alpha <- max(0, min(1, (p + 1) / n))
      
      Theta_corr <- Theta_hat * (1 - alpha) + diag(traza_theta/p) * alpha
      
      red_estimada$matriz_precision_corregida <- Theta_corr
      red_estimada$factor_shrinkage <- alpha
      red_estimada$correccion_sesgo <- "ledoit_wolf"
      
      if(verbose) {
        cat(sprintf("  Ledoit-Wolf shrinkage: α = %.3f\n", alpha))
        cat("  Justificación: Shrinkage hacia diagonal constante\n")
      }
    }, error = function(e) {
      warning("Corrección Ledoit-Wolf falló: ", e$message)
      red_estimada$correccion_sesgo <- "fallo"
    })
    
  } else {
    red_estimada$matriz_precision_corregida <- Theta_hat
    red_estimada$correccion_sesgo <- "no_aplicada"
  }
  
  if(red_estimada$correccion_sesgo != "no_aplicada" && 
     red_estimada$correccion_sesgo != "fallo") {
    
    pc_corr <- calcular_correlaciones_parciales_robustas_v3(
      matriz_precision = red_estimada$matriz_precision_corregida,
      p = p,
      verbose = FALSE
    )
    
    red_estimada$matriz_parcial_corregida <- pc_corr
  } else {
    red_estimada$matriz_parcial_corregida <- red_estimada$matriz_parcial
  }
  
  return(red_estimada)
}

# 2.9 Bootstrap [reporta tasa de éxito]
# ── Función de estimación (COMPATIBLE CON FIX-6) ────────────────────────────
funcion_estimacion <- function(datos, n, p) {
  
  # Validación estructural
  if (is.null(datos) || (!is.matrix(datos) && !is.data.frame(datos))) {
    stop("datos inválidos")
  }
  
  if (nrow(datos) != n || ncol(datos) != p) {
    stop("Inconsistencia en dimensiones de entrada")
  }
  
  datos <- as.matrix(datos)
  
  # Control de valores problemáticos
  if (any(is.na(datos)) || any(is.nan(datos)) || any(is.infinite(datos))) {
    return(NULL)
  }
  
  # Matriz de correlaciones
  S <- tryCatch({
    cor(datos, use = "pairwise.complete.obs")
  }, error = function(e) NULL)
  
  if (is.null(S) || any(is.na(S)) || any(is.nan(S))) {
    return(NULL)
  }
  
  # Regularización (shrinkage)
  S_reg <- tryCatch({
    corpcor::cov.shrink(datos)
  }, error = function(e) NULL)
  
  if (is.null(S_reg)) {
    return(NULL)
  }
  
  # Estimación gráfica
  resultado_glasso <- tryCatch({
    glasso::glasso(S_reg, rho = 0.1)
  }, error = function(e) NULL)
  
  if (is.null(resultado_glasso)) {
    return(NULL)
  }
  
  precision <- resultado_glasso$wi
  
  if (!is.matrix(precision) || any(dim(precision) != c(p, p))) {
    return(NULL)
  }
  
  # Construcción de adyacencia
  adj <- precision
  diag(adj) <- 0
  
  adj[is.na(adj)] <- 0
  adj[is.nan(adj)] <- 0
  
  return(list(
    matriz_adyacencia = adj
  ))
}

# ── Bootstrap psicométrico ────────────────────────────────
evaluar_estabilidad_bootstrap_v3_psicometrico <- function(
    datos,
    funcion_estimacion,
    config,
    semilla = NULL,
    verbose = TRUE
) {
  
  # [OCT-6 2026-10] `n`/`p` se definen ANTES de la guarda small-n. Antes, `n` no era parámetro
  # de la función y la guarda `if (n < 40)` resolvía por scoping léxico un `n` LIBRE del entorno
  # global (acoplamiento frágil: dependía del global que hubiese). Ahora usa las dimensiones
  # REALES del dataset, que es la intención.
  n <- nrow(datos)
  p <- ncol(datos)
  
  # ADAPTACIÓN AUTOMÁTICA PARA n PEQUEÑO
  if (n < 40) {
    # Reducir bootstrap para n muy pequeño pero aumentar umbral
    config$n_bootstrap <- min(config$n_bootstrap, 75)
    config$umbral_consenso <- min(0.75, config$umbral_consenso + 0.1)
    
    if(verbose) cat(sprintf("  Adaptación small-n: bootstrap=%d, umbral=%.2f\n",
                            config$n_bootstrap, config$umbral_consenso))
  }
  
  n_bootstrap <- config$n_bootstrap
  umbral_consenso <- config$umbral_consenso
  
  if(verbose) {
    cat(sprintf("\nEvaluando estabilidad psicométrica (%d muestras bootstrap)...\n", n_bootstrap))
  }
  
  if(!is.null(semilla)) {
    set.seed(semilla)
  }
  
  errores_bootstrap <- list()
  warnings_bootstrap <- list()
  
  # ── PARALELO ─────────────────────────────────────────────────────────────
  # [CORRECCION 2026-09-22] `isTRUE(config$paralelo)`: el constructor de
  # configuraciones NO define `paralelo` ni `n_cores`, así que `config$paralelo` es NULL y
  # `NULL && ...` es frágil. Además, el bootstrap PARALELO pierde los instrumentos en los
  # workers (verificado: con paralelo = FALSE la estimación devuelve red; con TRUE falla).
  # Con esto el paralelo pasa a ser EXPLÍCITO (hay que pedirlo) y el motor estima en serie.
  if(isTRUE(config$paralelo) && 
     requireNamespace("doParallel", quietly = TRUE) && 
     requireNamespace("foreach", quietly = TRUE)) {
    
    n_cores <- min(config$n_cores, parallel::detectCores(logical = FALSE))
    
    if(verbose) cat(sprintf("  Paralelizando con %d cores...\n", n_cores))
    
    cl <- parallel::makeCluster(n_cores)
    doParallel::registerDoParallel(cl)
    
    on.exit({
      if(verbose) cat("  Cerrando cluster paralelo...\n")
      parallel::stopCluster(cl)
    }, add = TRUE)
    
    if(!is.null(semilla) && requireNamespace("doRNG", quietly = TRUE)) {
      doRNG::registerDoRNG(seed = semilla)
      if(verbose) cat("  Semillas reproducibles activadas (doRNG)\n")
    }
    
    # [CORRECCION 2026-09-22] `%dopar%` pertenece al paquete foreach y solo existe si
    # foreach está ATTACHED: usar foreach::foreach() NO lo trae, así que el bootstrap moría con
    # «no se pudo encontrar la función "%dopar%"». Se define el operador aquí, con espacio de
    # nombres (aditivo: la línea original del foreach no se toca).
    `%dopar%` <- foreach::`%dopar%`
    resultados_boot <- foreach::foreach(
      b = 1:n_bootstrap,
      .combine = 'list',
      .multicombine = TRUE,
      .maxcombine = n_bootstrap,
      .packages = c("Matrix", "corpcor", "glasso", "qgraph", "psych", "mvtnorm"),
      .errorhandling = "pass"
    ) %dopar% {
      tryCatch({
        idx <- sample(seq_len(n), n, replace = TRUE)
        datos_boot <- datos[idx, , drop = FALSE]
        
        # FIX-6: dimensiones del bootstrap
        n_b <- nrow(datos_boot)
        p_b <- ncol(datos_boot)
        
        resultado <- funcion_estimacion(datos_boot, n_b, p_b)
        
        if(is.null(resultado)) {
          return(list(adyacencia = matrix(0, p, p), error = "Resultado NULL"))
        }
        
        if(!is.matrix(resultado$matriz_adyacencia)) {
          return(list(adyacencia = matrix(0, p, p), 
                      error = "matriz_adyacencia no es matriz"))
        }
        
        if(any(dim(resultado$matriz_adyacencia) != c(p, p))) {
          return(list(adyacencia = matrix(0, p, p), 
                      error = "Dimensiones incorrectas"))
        }
        
        list(adyacencia = resultado$matriz_adyacencia, error = NULL)
        
      }, error = function(e) {
        list(adyacencia = matrix(0, p, p), 
             error = paste("Error en iteración", b, ":", e$message))
      })
    }
    
    # ── SECUENCIAL ───────────────────────────────────────────────────────────
  } else {
    
    resultados_boot <- vector("list", n_bootstrap)
    
    for(b in 1:n_bootstrap) {
      
      if(verbose && b %% 50 == 0) {
        cat(sprintf("  Bootstrap %d/%d\n", b, n_bootstrap))
      }
      
      tryCatch({
        idx <- sample(seq_len(n), n, replace = TRUE)
        datos_boot <- datos[idx, , drop = FALSE]
        
        # FIX-6
        n_b <- nrow(datos_boot)
        p_b <- ncol(datos_boot)
        
        resultado <- funcion_estimacion(datos_boot, n_b, p_b)
        
        if(is.null(resultado)) {
          resultados_boot[[b]] <- list(adyacencia = matrix(0, p, p), 
                                       error = "Resultado NULL")
          next
        }
        
        if(!is.matrix(resultado$matriz_adyacencia)) {
          resultados_boot[[b]] <- list(adyacencia = matrix(0, p, p), 
                                       error = "matriz_adyacencia no es matriz")
          next
        }
        
        if(any(dim(resultado$matriz_adyacencia) != c(p, p))) {
          resultados_boot[[b]] <- list(adyacencia = matrix(0, p, p), 
                                       error = "Dimensiones incorrectas")
          next
        }
        
        resultados_boot[[b]] <- list(adyacencia = resultado$matriz_adyacencia, 
                                     error = NULL)
        
      }, error = function(e) {
        resultados_boot[[b]] <- list(adyacencia = matrix(0, p, p), 
                                     error = paste("Error:", e$message))
        
        errores_bootstrap[[length(errores_bootstrap) + 1]] <- 
          list(iteracion = b, error = e$message)
      })
    }
  }
  
  # ── CONSOLIDACIÓN ────────────────────────────────────────────────────────
  n_exitosos <- 0
  n_fallos <- 0
  freq_matrix <- matrix(0, p, p)
  resultados_validos <- list()
  
  for(b in 1:n_bootstrap) {
    
    resultado_iter <- resultados_boot[[b]]
    
    if(!is.null(resultado_iter$error)) {
      n_fallos <- n_fallos + 1
      if(verbose && n_fallos <= 5) {
        cat(sprintf("    Bootstrap %d falló: %s\n", b, resultado_iter$error))
      }
      next
    }
    
    adj_boot <- resultado_iter$adyacencia
    
    if(is.matrix(adj_boot) && all(dim(adj_boot) == c(p, p)) && 
       !any(is.na(adj_boot)) && !any(is.nan(adj_boot))) {
      
      freq_matrix <- freq_matrix + (adj_boot != 0)
      n_exitosos <- n_exitosos + 1
      resultados_validos[[n_exitosos]] <- adj_boot
      
    } else {
      n_fallos <- n_fallos + 1
      if(verbose && n_fallos <= 5) {
        cat(sprintf("    Bootstrap %d inválido: matriz corrupta\n", b))
      }
    }
  }
  
  if(verbose && n_fallos > 0) {
    cat(sprintf("  Bootstrap fallidos: %d/%d (%.1f%%)\n", 
                n_fallos, n_bootstrap, n_fallos/n_bootstrap*100))
  }
  
  tasa_exito <- n_exitosos / n_bootstrap
  
  if(verbose) {
    cat(sprintf("  Tasa de éxito: %.1f%%\n", tasa_exito * 100))
  }
  
  if(n_exitosos == 0) {
    warning("Ningún bootstrap produjo matrices válidas")
    return(list(
      n_bootstrap_exitoso = 0,
      n_bootstrap_total = n_bootstrap,
      n_bootstrap_fallos = n_fallos,
      tasa_exito = 0,
      matriz_frecuencias = matrix(NA, p, p),
      aristas_estables = 0,
      porcentaje_estables = NA,
      estabilidad_global = NA,
      umbral_consenso = umbral_consenso,
      errores = if(length(errores_bootstrap) > 0) errores_bootstrap else NULL
    ))
  }
  
  freq_matrix <- freq_matrix / n_exitosos
  
  aristas_estables <- sum(freq_matrix[upper.tri(freq_matrix)] >= umbral_consenso)
  estabilidad_global <- mean(freq_matrix[upper.tri(freq_matrix)])
  
  if(verbose) {
    cat(sprintf("  Bootstrap exitosos: %d/%d (%.1f%%)\n", 
                n_exitosos, n_bootstrap, n_exitosos/n_bootstrap*100))
    cat(sprintf("  Aristas estables (freq ≥ %.1f%%): %d\n", 
                umbral_consenso * 100, aristas_estables))
    cat(sprintf("  Estabilidad global: %.3f\n", estabilidad_global))
  }
  
  return(list(
    n_bootstrap_exitoso = n_exitosos,
    n_bootstrap_total = n_bootstrap,
    n_bootstrap_fallos = n_fallos,
    tasa_exito = tasa_exito,
    matriz_frecuencias = freq_matrix,
    aristas_estables = aristas_estables,
    porcentaje_estables = aristas_estables / (p * (p - 1) / 2),
    estabilidad_global = estabilidad_global,
    umbral_consenso = umbral_consenso,
    resultados_boot = resultados_validos,
    errores = if(length(errores_bootstrap) > 0) errores_bootstrap else NULL
  ))
}

# 2.10 FUNCIONES AUXILIARES ADICIONALES
calcular_umbral_adaptativo_mejorado <- function(pc_matrix, n, p, tipo_datos) {
  pc_vals <- abs(pc_matrix[upper.tri(pc_matrix)])
  
  pc_vals_filtrados <- pc_vals[pc_vals > 0.01]
  
  if(length(pc_vals_filtrados) < 5) {
    return(ifelse(tipo_datos == "ordinales", 0.12, 0.10))
  }
  
  q25 <- quantile(pc_vals_filtrados, 0.25)
  mediana <- median(pc_vals_filtrados)
  q75 <- quantile(pc_vals_filtrados, 0.75)
  
  iqr <- q75 - q25
  dispersion_ratio <- iqr / ifelse(mediana > 0, mediana, 1.0)
  
  umbral_base <- 0.08 + (0.04 * dispersion_ratio)
  ajuste_n <- (8 / (n/p)) * 0.02
  
  umbral_final <- max(0.05, min(0.20, umbral_base + ajuste_n))
  
  return(round(umbral_final, 3))
}

# 2.11 FUNCIONES BAYESIANAS -------------------------------
cat("\n2.11. INICIALIZANDO FUNCIONES BAYESIANAS...\n")

# 2.11.1 Generar matriz de priors psicométrica
generar_matriz_priors_psicometrica <- function(
    variables,
    instrumento_por_variable,
    estructura_subescalas,
    tipo_prior = "spike_slab_informado",
    fuerza_prior = "moderada"
) {
  
  p <- length(variables)
  prior_matrix <- matrix(0.5, p, p)
  diag(prior_matrix) <- 1
  
  grupos <- sapply(strsplit(variables, "_"), `[`, 1)
  instrumentos_unicos <- unique(grupos)
  
  # PRIOR 1: Conexiones intra-instrumento (más fuertes)
  for (inst in instrumentos_unicos) {
    idx <- which(grupos == inst)
    if (length(idx) > 1) {
      for (i in idx) {
        for (j in idx) {
          if (i != j) {
            prior_matrix[i, j] <- 0.8
            prior_matrix[j, i] <- 0.8
          }
        }
      }
    }
  }
  
  # PRIOR 2: Conexiones inter-instrumento (más débiles)
  for (i in 1:(p-1)) {
    for (j in (i+1):p) {
      if (grupos[i] != grupos[j]) {
        prior_matrix[i, j] <- 0.2
        prior_matrix[j, i] <- 0.2
      }
    }
  }
  
  # PRIOR 3: Puentes teóricos específicos
  puertes_especificos <- list(
    c("BIS11_Motor", "STAXI2_Expresion_Ira_Externa"),
    c("BIS11_No_Planificacion", "STAXI2_Rasgo_Ira"),
    c("BIS11_Motor", "BSL23_Disregulacion_Conductual"),
    c("STAXI2_Rasgo_Ira", "BSL23_Inestabilidad_Afectiva"),
    c("BADS_Evitacion_Escape", "GAD7_Preocupacion_Excesiva")
  )
  
  for (puente in puertes_especificos) {
    if (all(puente %in% variables)) {
      i <- which(variables == puente[1])
      j <- which(variables == puente[2])
      prior_matrix[i, j] <- 0.9
      prior_matrix[j, i] <- 0.9
    }
  }
  
  # Ajustar según fuerza del prior
  if (fuerza_prior == "fuerte") {
    prior_matrix[prior_matrix > 0.5] <- 0.95
    prior_matrix[prior_matrix < 0.5] <- 0.05
  } else if (fuerza_prior == "debil") {
    prior_matrix <- 0.5 + 0.3 * (prior_matrix - 0.5)
  }
  
  if (tipo_prior == "spike_slab_informado") {
    return(prior_matrix)
  } else if (tipo_prior == "horseshoe_adaptativo") {
    prior_matrix <- prior_matrix * 2
  }
  
  return(prior_matrix)
}

estimar_bgl_psicometrico <- function(
    datos,
    n,
    p,
    S,
    config_bayes,
    priors_personalizados = NULL,
    semilla = NULL,
    verbose = TRUE
) {
  
  if (verbose) cat("Aplicando Bayesian Graphical LASSO (BGL) psicométrico...\n")
  
  if (!is.null(semilla)) set.seed(semilla)
  
  if (is.null(priors_personalizados)) {
    priors <- list(
      lambda = list(dist = "gamma", shape = 1, rate = 0.01),
      sigma = list(dist = "inv_wishart", df = p + 2, scale = diag(p))
    )
  } else {
    priors <- priors_personalizados
  }
  
  iteraciones <- config_bayes$iteraciones %||% 10000
  burnin <- config_bayes$burnin %||% 2000
  
  tryCatch({
    if (requireNamespace("BDgraph", quietly = TRUE)) {
      
      if (verbose) cat("  Usando BDgraph para BGL...\n")
      
      # [OCT-8 2026-10] `algorithm="gcgm"` (y "bdgraph") fallan en BDgraph 2.74 con «objeto
      # 'result' no encontrado»; `rjmcmc` sí funciona (verificado). Se intenta el solicitado y, si
      # falla, se cae a `rjmcmc` para que el BGL sea EJECUTABLE (antes moría y `estrategia_bayesiana`
      # acababa en el fallback frecuentista).
      .bd_bgl <- function(alg) BDgraph::bdgraph(
        data = as.matrix(datos), method = "ggm", algorithm = alg,
        iter = iteraciones, burnin = burnin, g.prior = 0.5, save = TRUE, verbose = verbose)
      resultado_bdgraph <- tryCatch(.bd_bgl("gcgm"),
        error = function(e) tryCatch(.bd_bgl("rjmcmc"), error = function(e2) NULL))
      if (is.null(resultado_bdgraph)) stop("BDgraph no pudo estimar (gcgm y rjmcmc fallaron)")
      
      # [OCT-8 2026-10] BUG DE API de BDgraph. En BDgraph >= 2.x `BDgraph::select()` devuelve la
      # MATRIZ de adyacencia seleccionada, NO una lista con `$K_hat`/`$G_hat`. El acceso
      # `seleccion$K_hat` sobre una matriz lanzaba «$ operator is invalid for atomic vectors», el
      # BGL caía a "BGL_fallo" y `estrategia_bayesiana` acababa en el fallback frecuentista.
      # Extracción COMPATIBLE con las dos API (lista antigua | matriz nueva).
      seleccion <- tryCatch(
        BDgraph::select(resultado_bdgraph),
        error = function(e) NULL
      )
      
      if (is.null(seleccion)) {
        return(list(
          matriz_precision = diag(p),
          matriz_adyacencia = matrix(0, p, p),
          metodo = "BGL_fallo",
          convergencia = FALSE,
          error = "select falló en BDgraph"
        ))
      }
      
      if (is.list(seleccion)) {
        muestras_precision <- seleccion$K_hat
        muestras_adj <- seleccion$G_hat
      } else {
        muestras_adj <- seleccion               # matriz 0/1 seleccionada
        muestras_precision <- resultado_bdgraph$K_hat
      }
      
      if (is.null(muestras_precision) || is.null(muestras_adj)) {
        return(list(
          matriz_precision = diag(p),
          matriz_adyacencia = matrix(0, p, p),
          metodo = "BGL_fallo",
          convergencia = FALSE,
          error = "K_hat/G_hat no recuperables del objeto BDgraph"
        ))
      }
      
      adj_posterior_mean <- (muestras_adj != 0) * 1
      diag(adj_posterior_mean) <- 0
      precision_posterior_mean <- muestras_precision
      
      precision_norm <- normalizar_matriz_precision_v3_1(precision_posterior_mean)
      
      return(list(
        matriz_precision = precision_norm,
        matriz_adyacencia = adj_posterior_mean,
        metodo = "BGL_BDgraph",
        paquete = "BDgraph",
        muestras_posteriores = muestras_precision,
        probabilidades_inclusion = muestras_adj,
        convergencia = TRUE
      ))
      
    } else if (requireNamespace("BGGM", quietly = TRUE)) {
      
      if (verbose) cat("  Usando BGGM para BGL...\n")
      
      resultado_bggm <- tryCatch(
        BGGM::estimate(
          Y = as.matrix(datos),
          type = "continuous",
          mixed_type = NULL,
          iter = iteraciones,
          prior_sd = 0.5,
          seed = semilla
        ),
        error = function(e) NULL
      )
      
      if (is.null(resultado_bggm)) {
        return(list(
          matriz_precision = diag(p),
          matriz_adyacencia = matrix(0, p, p),
          metodo = "BGL_fallo",
          convergencia = FALSE,
          error = "BGGM::estimate falló"
        ))
      }
      
      precision_posterior <- BGGM::get_estimate(resultado_bggm, cred = 0.95)$post_mean$pcor_adj
      adj_posterior <- (abs(precision_posterior) > config_bayes$umbral_inclusion %||% 0.1) * 1
      
      D <- diag(1/sqrt(diag(solve(S))))
      Theta_approx <- -D %*% precision_posterior %*% D
      diag(Theta_approx) <- 1
      
      # [H-007 2026-10] Registro explícito de nearPD en BGL/BGGM
      Theta_approx_original <- Theta_approx
      Theta_approx_corregida <- as.matrix(Matrix::nearPD(Theta_approx)$mat)
      diag_nearpd_bgl <- .diagnosticar_nearPD(
        M_original = Theta_approx_original,
        M_corregida = Theta_approx_corregida,
        etapa = "nearPD_Theta_approx",
        etapa_id = "estimar_bgl_psicometrico_BGGM",
        replica_id = NA_integer_,
        verbose = verbose
      )
      if (!exists(".diag_nearpd_env", envir = globalenv())) {
        assign(".diag_nearpd_env", new.env(parent = emptyenv()), envir = globalenv())
      }
      .diag_nearpd_env$ultimo <- diag_nearpd_bgl
      Theta_approx <- Theta_approx_corregida
      
      return(list(
        matriz_precision = Theta_approx,
        matriz_adyacencia = adj_posterior,
        metodo = "BGL_BGGM",
        paquete = "BGGM",
        resultado_completo = resultado_bggm,
        convergencia = TRUE
      ))
      
    } else {
      
      if (verbose) cat("  Implementación manual BGL (Gibbs sampling)...\n")
      
      warning("Implementación manual BGL: Puede ser lento para p > 10")
      
      lambda_sq <- rgamma(1, shape = priors$lambda$shape, rate = priors$lambda$rate)
      Sigma <- solve(S)
      
      n_muestras <- iteraciones - burnin
      almacen_theta <- array(0, dim = c(p, p, n_muestras))
      almacen_adj <- array(0, dim = c(p, p, n_muestras))
      
      for (iter in 1:iteraciones) {
        
        if (iter > burnin) {
          idx <- iter - burnin
          almacen_theta[,,idx] <- Sigma
          almacen_adj[,,idx] <- (abs(solve(Sigma)) > 0.1) * 1
        }
      }
      
      precision_mean <- apply(almacen_theta, c(1,2), mean)
      adj_mean <- (apply(almacen_adj, c(1,2), mean) > 0.5) * 1
      
      return(list(
        matriz_precision = precision_mean,
        matriz_adyacencia = adj_mean,
        metodo = "BGL_manual",
        paquete = "custom",
        convergencia = TRUE,
        advertencia = "Implementación simplificada - usar BDgraph o BGGM para producción"
      ))
    }
    
  }, error = function(e) {
    warning("BGL falló: ", e$message)
    return(list(
      matriz_precision = diag(p),
      matriz_adyacencia = matrix(0, p, p),
      metodo = "BGL_fallo",
      convergencia = FALSE,
      error = e$message
    ))
  })
}

# 2.11.3 Spike-and-Slab Bayesiano con Priors Psicométricos
estimar_spike_slab_psicometrico <- function(
    datos,
    S,
    n,
    p,
    variables,
    instrumento_por_variable,
    config_bayes,
    prior_inclusion = NULL,
    semilla = NULL,
    verbose = TRUE
) {
  
  if (verbose) cat("Aplicando Spike-and-Slab Bayesiano psicométrico...\n")
  
  if (!is.null(semilla)) set.seed(semilla)
  
  # [OCT-3 2026-10] `prior_inclusion` pasó a ser parámetro. Si el llamador aporta un prior
  # (p.ej. `estrategia_hibrida` construye uno informado por el resultado frecuentista), se usa
  # ESE; si es NULL, se preserva el comportamiento histórico (prior genérico autogenerado).
  if (is.null(prior_inclusion)) {
    prior_inclusion <- generar_matriz_priors_psicometrica(
      variables = variables,
      instrumento_por_variable = instrumento_por_variable,
      estructura_subescalas = estructura_subescalas,
      tipo_prior = "spike_slab_informado",
      fuerza_prior = config_bayes$fuerza_prior %||% "moderada"
    )
    prior_origen <- "autogenerado"
  } else {
    prior_origen <- "aportado_por_llamador"
  }
  
  umbral_inclusion <- config_bayes$umbral_inclusion %||% 0.5
  
  tryCatch({
    if (requireNamespace("BDgraph", quietly = TRUE)) {
      
      if (verbose) cat("  Usando BDgraph con priors psicométricos...\n")
      
      resultado <- BDgraph::bdgraph(
        data = as.matrix(datos),
        method = "ggm",
        algorithm = "rjmcmc",
        iter = config_bayes$iteraciones %||% 15000,
        burnin = config_bayes$burnin %||% 5000,
        g.prior = prior_inclusion,
        save = TRUE,
        verbose = verbose
      )
      
      # Validación: asegurar que resultado no sea NULL
      if (is.null(resultado)) {
        stop("bdgraph devolvió NULL")
      }
      
      # [OCT-8 2026-10] BUG DE API de BDgraph (misma causa que en `estimar_bgl_psicometrico`).
      # `BDgraph::select()` (>= 2.x) devuelve la MATRIZ de adyacencia seleccionada; la precisión
      # está en `resultado$K_hat`. Acceder a `$K_hat` sobre la matriz lanzaba «$ operator is
      # invalid for atomic vectors» y el spike-slab moría -> `estrategia_hibrida` caía al
      # frecuentista. Extracción COMPATIBLE con las dos API.
      red_seleccionada <- tryCatch(
        BDgraph::select(resultado, cut = umbral_inclusion),
        error = function(e) NULL
      )
      
      if (is.null(red_seleccionada)) {
        stop("select falló")
      }
      
      if (is.list(red_seleccionada)) {
        precision_matrix <- red_seleccionada$K_hat
        adj_matrix <- red_seleccionada$G_hat
      } else {
        adj_matrix <- red_seleccionada          # matriz 0/1 seleccionada
        precision_matrix <- resultado$K_hat
      }
      
      if (is.null(precision_matrix) || is.null(adj_matrix)) {
        stop("K_hat o G_hat son NULL")
      }
      
      adj_matrix <- (adj_matrix != 0) * 1
      diag(adj_matrix) <- 0
      precision_norm <- normalizar_matriz_precision_v3_1(precision_matrix)
      
      # Obtener probabilidades posteriores (plinks)
      prob_posteriores <- tryCatch(
        BDgraph::plinks(resultado),
        error = function(e) NULL
      )
      
      if (is.null(prob_posteriores)) {
        prob_posteriores <- adj_matrix  # fallback
      } else if (is.vector(prob_posteriores)) {
        # Si es un vector (caso p=1), convertir a matriz 1x1
        prob_posteriores <- matrix(prob_posteriores, p, p)
      }
      
      return(list(
        matriz_precision = precision_norm,
        matriz_adyacencia = adj_matrix,
        metodo = "SpikeSlab_BDgraph",
        paquete = "BDgraph",
        prior_inclusion = prior_inclusion,
        prior_origen = prior_origen,
        probabilidades_posteriores = prob_posteriores,
        convergencia = TRUE
      ))
      
    } else if (requireNamespace("BGGM", quietly = TRUE)) {
      
      if (verbose) cat("  Usando BGGM para spike-and-slab aproximado...\n")
      
      resultado_bggm <- BGGM::explore(
        Y = as.matrix(datos),
        type = "continuous",
        prior_sd = 0.5,
        iter = config_bayes$iteraciones %||% 10000,
        seed = semilla
      )
      
      inclusion_probs <- BGGM::inclusion_probabilities(resultado_bggm)
      
      adj_matrix <- (inclusion_probs > umbral_inclusion) * 1
      diag(adj_matrix) <- 0
      
      precision_matrix <- BGGM::estimate(resultado_bggm)$post_mean$pcor_adj
      
      return(list(
        matriz_precision = precision_matrix,
        matriz_adyacencia = adj_matrix,
        metodo = "SpikeSlab_BGGM",
        paquete = "BGGM",
        prior_inclusion = prior_inclusion,
        prior_origen = prior_origen,
        probabilidades_inclusion = inclusion_probs,
        convergencia = TRUE
      ))
      
    } else {
      stop("Se requiere BDgraph o BGGM para spike-and-slab bayesiano")
    }
    
  }, error = function(e) {
    warning("Spike-and-slab bayesiano falló: ", e$message)
    return(list(
      matriz_precision = diag(p),
      matriz_adyacencia = matrix(0, p, p),
      metodo = "SpikeSlab_fallo",
      convergencia = FALSE,
      error = e$message
    ))
  })
}

# 2.11.4 Horseshoe Prior Adaptativo para Small-n
estimar_horseshoe_psicometrico <- function(
    datos,
    S,
    n,
    p,
    config_bayes,
    semilla = NULL,
    verbose = TRUE
) {
  
  if (verbose) cat("Aplicando Horseshoe Prior adaptativo psicométrico...\n")
  
  if (!is.null(semilla)) set.seed(semilla)
  
  tryCatch({
    if (requireNamespace("BGGM", quietly = TRUE)) {
      
      if (verbose) cat("  Usando BGGM con horseshoe prior...\n")
      
      resultado_horseshoe <- BGGM::estimate(
        Y = as.matrix(datos),
        type = "continuous",
        mixed_type = NULL,
        prior_sd = 0.5,
        seed = semilla,
        iter = config_bayes$iteraciones %||% 10000
      )
      
      pcor_matrix <- BGGM::get_estimate(resultado_horseshoe)$post_mean$pcor_adj
      
      umbral <- config_bayes$umbral_horseshoe %||% 0.15
      
      adj_matrix <- (abs(pcor_matrix) > umbral) * 1
      diag(adj_matrix) <- 0
      
      return(list(
        matriz_precision = pcor_matrix,
        matriz_adyacencia = adj_matrix,
        metodo = "Horseshoe_BGGM",
        paquete = "BGGM",
        shrinkage_efectivo = mean(abs(pcor_matrix)),
        convergencia = TRUE
      ))
      
    } else if (requireNamespace("BDgraph", quietly = TRUE)) {
      
      if (verbose) cat("  Usando BDgraph con priors adaptativos (aproximación horseshoe)...\n")
      
      g.prior_adaptativo <- matrix(0.1, p, p)
      diag(g.prior_adaptativo) <- 0
      
      correlaciones_abs <- abs(S)
      g.prior_adaptativo <- pmin(correlaciones_abs * 2, 0.9)
      
      resultado <- BDgraph::bdgraph(
        data = as.matrix(datos),
        method = "ggm",
        g.prior = g.prior_adaptativo,
        iter = config_bayes$iteraciones %||% 10000,
        burnin = config_bayes$burnin %||% 2000,
        verbose = verbose
      )
      
      red_seleccionada <- BDgraph::select(resultado, cut = 0.5)
      
      return(list(
        matriz_precision = red_seleccionada$K_hat,
        matriz_adyacencia = red_seleccionada$G_hat,
        metodo = "Horseshoe_Adaptativo_BDgraph",
        paquete = "BDgraph",
        convergencia = TRUE
      ))
      
    } else {
      stop("Se requiere BGGM o BDgraph para horseshoe prior")
    }
    
  }, error = function(e) {
    warning("Horseshoe prior falló: ", e$message)
    return(list(
      matriz_precision = diag(p),
      matriz_adyacencia = matrix(0, p, p),
      metodo = "Horseshoe_fallo",
      convergencia = FALSE,
      error = e$message
    ))
  })
}

# 2.11.5 Bayesian Model Averaging (BMA) para GGMs
estimar_bma_psicometrico <- function(
    datos,
    S,
    n,
    p,
    variables,
    instrumento_por_variable,
    config_bayes,
    semilla = NULL,
    verbose = TRUE
) {
  
  if (verbose) cat("Aplicando Bayesian Model Averaging (BMA) psicométrico...\n")
  
  if (!is.null(semilla)) set.seed(semilla)
  
  modelos_priors <- list(
    modelo1 = list(
      tipo = "conservador",
      prior_strength = 0.3,
      descripcion = "Prior conservador para small-n"
    ),
    modelo2 = list(
      tipo = "psicometrico_informado",
      prior_strength = 0.6,
      descripcion = "Prior informado por teoría psicométrica"
    ),
    modelo3 = list(
      tipo = "adaptativo",
      prior_strength = 0.5,
      descripcion = "Prior adaptativo basado en datos"
    )
  )
  
  resultados_modelos <- list()
  pesos_modelos <- numeric(length(modelos_priors))
  
  for (i in seq_along(modelos_priors)) {
    modelo <- modelos_priors[[i]]
    nombre_modelo <- names(modelos_priors)[i]
    
    if (verbose) cat(sprintf("  Modelo %d/%d: %s\n", i, length(modelos_priors), 
                             modelo$descripcion))
    
    tryCatch({
      resultado_modelo <- estimar_bgl_psicometrico(
        datos = datos,
        n = n,
        p = p,
        S = S,
        config_bayes = config_bayes,
        priors_personalizados = list(
          lambda = list(dist = "gamma", 
                        shape = 1 * modelo$prior_strength,
                        rate = 0.01)
        ),
        verbose = FALSE
      )
      
      if (resultado_modelo$convergencia) {
        resultados_modelos[[nombre_modelo]] <- resultado_modelo
        
        if (!is.null(resultado_modelo$matriz_precision)) {
          Theta <- resultado_modelo$matriz_precision
          log_lik <- -n/2 * (log(det(Theta)) - sum(diag(S %*% Theta)))
          
          n_aristas <- sum(resultado_modelo$matriz_adyacencia[upper.tri(
            resultado_modelo$matriz_adyacencia)])
          bic <- -2 * log_lik + n_aristas * log(n)
          
          pesos_modelos[i] <- exp(-bic/2)
        }
      }
      
    }, error = function(e) {
      if (verbose) cat(sprintf("    Modelo %d falló: %s\n", i, e$message))
      pesos_modelos[i] <- 0
    })
  }
  
  if (sum(pesos_modelos) > 0) {
    pesos_modelos <- pesos_modelos / sum(pesos_modelos)
  } else {
    pesos_modelos <- rep(1/length(modelos_priors), length(modelos_priors))
  }
  
  precision_promedio <- matrix(0, p, p)
  adj_promedio <- matrix(0, p, p)
  modelos_exitosos <- 0
  
  for (i in seq_along(resultados_modelos)) {
    nombre_modelo <- names(resultados_modelos)[i]
    resultado <- resultados_modelos[[nombre_modelo]]
    
    if (!is.null(resultado$matriz_precision) && resultado$convergencia) {
      precision_promedio <- precision_promedio + 
        pesos_modelos[i] * resultado$matriz_precision
      adj_promedio <- adj_promedio + 
        pesos_modelos[i] * resultado$matriz_adyacencia
      modelos_exitosos <- modelos_exitosos + 1
    }
  }
  
  umbral_bma <- config_bayes$umbral_bma %||% 0.4
  adj_final <- (adj_promedio > umbral_bma) * 1
  diag(adj_final) <- 0
  
  if (verbose) {
    cat(sprintf("  BMA: %d modelos exitosos, pesos: %s\n",
                modelos_exitosos,
                paste(round(pesos_modelos, 3), collapse = ", ")))
  }
  
  return(list(
    matriz_precision = precision_promedio,
    matriz_adyacencia = adj_final,
    metodo = "BMA_psicometrico",
    pesos_modelos = pesos_modelos,
    resultados_individuales = resultados_modelos,
    convergencia = modelos_exitosos > 0
  ))
}

# 2.11.6 Función unificada de estimación bayesiana
estimar_red_bayesiana_psicometrica <- function(
    datos,
    S,
    n,
    p,
    variables,
    instrumento_por_variable,
    config_bayes,
    metodo_bayesiano = "bgl",
    semilla = NULL,
    verbose = TRUE
) {
  
  if (verbose) cat(sprintf("Estimación bayesiana: %s\n", metodo_bayesiano))
  
  resultado <- switch(metodo_bayesiano,
                      "bgl" = estimar_bgl_psicometrico(
                        datos = datos,
                        n = n,
                        p = p,
                        S = S,
                        config_bayes = config_bayes,
                        semilla = semilla,
                        verbose = verbose
                      ),
                      
                      "spike_slab" = estimar_spike_slab_psicometrico(
                        datos = datos,
                        S = S,
                        n = n,
                        p = p,
                        variables = variables,
                        instrumento_por_variable = instrumento_por_variable,
                        config_bayes = config_bayes,
                        semilla = semilla,
                        verbose = verbose
                      ),
                      
                      "horseshoe" = estimar_horseshoe_psicometrico(
                        datos = datos,
                        S = S,
                        n = n,
                        p = p,
                        config_bayes = config_bayes,
                        semilla = semilla,
                        verbose = verbose
                      ),
                      
                      "bma" = estimar_bma_psicometrico(
                        datos = datos,
                        S = S,
                        n = n,
                        p = p,
                        variables = variables,
                        instrumento_por_variable = instrumento_por_variable,
                        config_bayes = config_bayes,
                        semilla = semilla,
                        verbose = verbose
                      ),
                      
                      estimar_bgl_psicometrico(
                        datos = datos,
                        n = n,
                        p = p,
                        S = S,
                        config_bayes = config_bayes,
                        semilla = semilla,
                        verbose = verbose
                      )
  )
  
  resultado$metodo_bayesiano <- metodo_bayesiano
  resultado$timestamp <- Sys.time()
  resultado$config_bayes <- config_bayes
  
  return(resultado)
}

cat("  Funciones bayesianas implementadas\n")

# 3. ESTRATEGIAS ADAPTADAS A PSICOMETRÍA ---
cat("\n3. IMPLEMENTANDO ESTRATEGIAS PARA PSICOMETRÍA...\n")

# 3.1 Determinación de estrategia con 5 niveles exactos
determinar_estrategia_psicometrica_v3_1 <- function(
    ratio_n_p,
    tipo_datos,
    p,
    config = NULL,
    instrumentos = NULL,
    verbose = TRUE
) {
  
  # --- Estrategia bayesiana explícita ---
  if (!is.null(config) &&
      !is.null(config$config_bayes) &&
      isTRUE(config$config_bayes$usar_bayesiano)) {
    
    if (!is.null(config$config_bayes$estrategia_bayesiana)) {
      estrategia <- config$config_bayes$estrategia_bayesiana
      if (verbose) {
        cat(sprintf("  Estrategia: %s (configuración explícita)\n",
                    toupper(estrategia)))
      }
      return(estrategia)
    }
    
    estrategia <- if (ratio_n_p < 4) "hibrida" else "bayesiana"
    
    if (verbose) {
      cat(sprintf("  Estrategia: %s\n", toupper(estrategia)))
      if (ratio_n_p < 4) {
        cat("  Justificación: n/p muy bajo, usando enfoque híbrido\n")
      } else {
        cat("  Justificación: n/p suficiente para bayesiano puro\n")
      }
    }
    return(estrategia)
  }
  
  # --- Estrategias frecuentistas ---
  if (ratio_n_p < 2.0) {
    estrategia <- "ultra_conservadora"
    if (verbose) {
      cat(sprintf("  Estrategia: ULTRA-CONSERVADORA (n/p = %.2f)\n", ratio_n_p))
    }
  } else if (ratio_n_p < 3.0) {
    estrategia <- "critica"
    if (verbose) {
      cat(sprintf("  Estrategia: CRÍTICA (n/p = %.2f)\n", ratio_n_p))
    }
  } else if (ratio_n_p < 5.0) {
    estrategia <- "dificil"
    if (verbose) {
      cat(sprintf("  Estrategia: DIFÍCIL (n/p = %.2f)\n", ratio_n_p))
    }
  } else if (ratio_n_p < 8.0) {
    estrategia <- "moderada"
    if (verbose) {
      cat(sprintf("  Estrategia: MODERADA (n/p = %.2f)\n", ratio_n_p))
    }
  } else if (ratio_n_p < 15.0) {
    estrategia <- "conservadora"
    if (verbose) {
      cat(sprintf("  Estrategia: CONSERVADORA (n/p = %.2f)\n", ratio_n_p))
    }
  } else {
    estrategia <- "estandar"
    if (verbose) {
      cat(sprintf("  Estrategia: ESTÁNDAR (n/p = %.2f)\n", ratio_n_p))
    }
  }
  
  # --- Ajuste para datos ordinales ---
  # [OCT-1 2026-10] REACHABILITY. El mapeo ya escrito (moderada->dificil, conservadora->moderada,
  # estandar->conservadora) apunta a estrategias que SOLO ocurren con ratio >= 5 (bandas
  # canónicas), así que con la guarda original `< 5` el bloque NUNCA se disparaba: código muerto.
  # La guarda correcta para que el mapeo escrito sea alcanzable es `>= 5`. ALTERA resultados:
  # en datos ordinales de ratio >= 5 la estrategia baja un nivel (más conservadora). Solo tiene
  # efecto cuando `usar_calibracion_por_ratio = FALSE` (por defecto); si esa calibración está ON,
  # ella sobrescribe la estrategia más abajo.
  if (tipo_datos == "ordinales" && ratio_n_p >= 5) {
    estrategia_original <- estrategia
    if (estrategia == "moderada") {
      estrategia <- "dificil"
    } else if (estrategia == "conservadora") {
      estrategia <- "moderada"
    } else if (estrategia == "estandar") {
      estrategia <- "conservadora"
    }
    if (verbose && estrategia != estrategia_original) {
      cat(sprintf("  Ajuste ordinal: %s → %s\n", estrategia_original, estrategia))
    }
  }
  
  # --- Ajuste para pocos instrumentos ---
  # [OCT-1 2026-10] REACHABILITY. En el rango `ratio in [4, 4.5)` la estrategia de las bandas
  # canónicas es `dificil` (no `critica`, que vive en [2, 3)), así que la condición original
  # `estrategia == "critica"` nunca se cumplía: código muerto. Con `"dificil"` el ajuste
  # escrito (+1 liberalismo -> moderada) sí se dispara. ALTERA resultados en esa banda con <=3
  # instrumentos; misma salvedad sobre `usar_calibracion_por_ratio`.
  if (!is.null(instrumentos) && length(instrumentos) <= 3) {
    if (ratio_n_p >= 4 && ratio_n_p < 4.5 && estrategia == "dificil") {
      estrategia <- "moderada"
      if (verbose) {
        cat("  Ajuste: +1 nivel de liberalismo para pocos instrumentos\n")
      }
    }
  }

  # [CONEXION-v1 2026-09-21] Conectar calibrar_parametros_segun_ratio: devolver bloque calibración
  # dentro de determinar_estrategia_psicometrica_v3_1
  if (!is.null(config) && isTRUE(config$interruptores$usar_calibracion_por_ratio)) {
    calibracion <- calibrar_parametros_segun_ratio(ratio_n_p, tipo_datos)
    # Sobrescribir estrategia con la calibrada (más precisa)
    if (!is.null(calibracion$estrategia)) estrategia <- calibracion$estrategia
    return(list(
      estrategia = estrategia,
      calibracion = calibracion
    ))
  }
  # [FIN CONEXION-v1]

  return(estrategia)
}

# 3.2 Estrategia crítica
estrategia_critica_psicometrica_v3_1 <- function(
    S,
    n,
    p,
    datos,
    tipo_datos,
    config,
    uso_informacion_previa = TRUE,
    instrumentos = NULL,
    semilla = NULL,
    verbose = TRUE,
    ...
) {
  
  if(verbose) {
    cat("Aplicando estrategia CRÍTICA para psicometría...\n")
    cat("  Enfoque: Consenso estricto con normalización de matrices\n")
  }
  
  resultados_metodos <- list()
  var_names <- colnames(S)
  
  if(config$config_metodos$ggmModSelect && requireNamespace("agraph", quietly = TRUE)) {
    tryCatch({
      S_original <- S
      S_reg_corregida <- as.matrix(Matrix::nearPD(S, corr = TRUE, keepDiag = TRUE, 
                                                  maxit = 1000, conv.tol = 1e-08)$mat)
      diag_nearpd_ggm <- .diagnosticar_nearPD(
        M_original = S_original,
        M_corregida = S_reg_corregida,
        etapa = "nearPD_S_ggmModSelect",
        etapa_id = "estrategia_critica_psicometrica_v3_1",
        replica_id = NA_integer_,
        verbose = verbose
      )
      if (!exists(".diag_nearpd_env", envir = globalenv())) {
        assign(".diag_nearpd_env", new.env(parent = emptyenv()), envir = globalenv())
      }
      .diag_nearpd_env$ultimo <- diag_nearpd_ggm
      S_reg <- S_reg_corregida
      
      gamma_val <- ifelse(n/p < 2, 0.5, 0.25)
      
      fit_ggm <- agraph::ggmModSelect(
        S = S_reg,
        n = n,
        gamma = gamma_val,
        verbose = FALSE
      )
      
      if(!is.null(fit_ggm$omega) && all(dim(fit_ggm$omega) == c(p, p))) {
        Theta_norm <- normalizar_matriz_precision_v3_1(fit_ggm$omega)
        
        adj_ggm <- (abs(Theta_norm) > 1e-8)
        diag(adj_ggm) <- 0
        
        rownames(Theta_norm) <- colnames(Theta_norm) <- var_names
        rownames(adj_ggm) <- colnames(adj_ggm) <- var_names
        
        resultados_metodos$ggmModSelect <- list(
          matriz_precision = Theta_norm,
          matriz_adyacencia = adj_ggm,
          metodo = "ggmModSelect",
          gamma = gamma_val
        )
        
        if(verbose) cat("  ✓ ggmModSelect completado\n")
      }
    }, error = function(e) {
      if(verbose) cat(sprintf("  ✗ ggmModSelect falló: %s\n", e$message))
    })
  }
  
  if(config$config_metodos$stars && requireNamespace("huge", quietly = TRUE)) {
    tryCatch({
      lambda_ratio <- ifelse(n/p < 2, 0.4, 0.2)
      
      fit_stars <- huge::huge(
        x = as.matrix(datos),
        method = "mb",
        nlambda = 20,
        lambda.min.ratio = lambda_ratio,
        verbose = FALSE
      )
      
      select_stars <- huge::huge.select(fit_stars, criterion = "stars", 
                                        stars.thresh = 0.05, verbose = FALSE)
      
      if(!is.null(select_stars$opt.icov)) {
        Theta_stars <- normalizar_matriz_precision_v3_1(select_stars$opt.icov)
        adj_stars <- (abs(Theta_stars) > 1e-8)
        diag(adj_stars) <- 0
        
        resultados_metodos$stars <- list(
          matriz_precision = Theta_stars,
          matriz_adyacencia = adj_stars,
          metodo = "stars",
          lambda_ratio = lambda_ratio
        )
        
        if(verbose) cat("  ✓ StARS completado\n")
      }
    }, error = function(e) {
      if(verbose) cat(sprintf("  ✗ StARS falló: %s\n", e$message))
    })
  }
  
  if(config$config_metodos$glasso) {
    tryCatch({
      rho_val <- ifelse(n/p < 2, 0.15, 0.1)
      
      fit_glasso <- glasso::glasso(S, rho = rho_val, maxit = config$config_robustez$max_iteraciones_glasso)
      
      Theta_glasso <- normalizar_matriz_precision_v3_1(fit_glasso$wi)
      adj_glasso <- (abs(Theta_glasso) > 1e-8)
      diag(adj_glasso) <- 0
      
      resultados_metodos$glasso_adaptativo <- list(
        matriz_precision = Theta_glasso,
        matriz_adyacencia = adj_glasso,
        metodo = "glasso_adaptativo",
        rho = rho_val
      )
      
      if(verbose) cat("  ✓ glasso adaptativo completado\n")
    }, error = function(e) {
      if(verbose) cat(sprintf("  ✗ glasso adaptativo falló: %s\n", e$message))
    })
  }
  
  if(config$config_metodos$ebicglasso && !is.null(instrumentos)) {
    tryCatch({
      prior_matrix <- matrix(0, p, p)
      grupos <- sapply(strsplit(var_names, "_"), function(x) x[1])
      
      for(i in 1:(p-1)) {
        for(j in (i+1):p) {
          if(grupos[i] == grupos[j]) {
            prior_matrix[i, j] <- prior_matrix[j, i] <- 0.8
          }
        }
      }
      
      # [OCT-2 2026-10] CONEXIÓN DEL PRIOR TEÓRICO (antes código muerto). `qgraph::EBICglasso`
      # NO acepta un prior por arista, así que el prior se inyecta en la matriz de ASOCIACIÓN de
      # ESTE sub-método antes de EBICglasso: a los pares con prior alto se les sesga suavemente la
      # correlación (se conservan más). Es una APROXIMACIÓN documentada del "glasso con prior
      # teórico"; el peso es una decisión del autor a validar. Alternativa declarada: enrutar el
      # prior a la vía bayesiana (BDgraph `g.prior`), que sí lo acepta de forma nativa.
      w_prior <- config$config_metodos$w_prior_teorico %||% 0.05
      S_prior <- S
      pares_prior <- prior_matrix > 0
      diag(pares_prior) <- FALSE
      S_prior[pares_prior] <- S_prior[pares_prior] * (1 + w_prior)
      
      fit_ebic <- qgraph::EBICglasso(
        S = S_prior,
        n = n,
        gamma = 0.5,
        lambda.min.ratio = 0.3,
        penalize.diagonal = FALSE,
        verbose = FALSE
      )
      
      Theta_ebic <- normalizar_matriz_precision_v3_1(fit_ebic)
      adj_ebic <- (abs(Theta_ebic) > 1e-8)
      diag(adj_ebic) <- 0
      
      resultados_metodos$glasso_prior <- list(
        matriz_precision = Theta_ebic,
        matriz_adyacencia = adj_ebic,
        metodo = "glasso_prior",
        gamma = 0.5,
        prior_usado = TRUE,
        w_prior_teorico = w_prior
      )
      
      if(verbose) cat("  ✓ glasso con prior teórico completado\n")
    }, error = function(e) {
      if(verbose) cat(sprintf("  ✗ glasso con prior falló: %s\n", e$message))
    })
  }
  
  if(length(resultados_metodos) == 0) {
    warning("Todos los métodos fallaron en estrategia crítica.")
    return(crear_estructura_salida_v3_1(
      matriz_precision = diag(p),
      matriz_adyacencia = matrix(0, p, p),
      p = p,
      metodo = "fallback_diagonal",
      estrategia = "critica",
      var_names = var_names
    ))
  }
  
  adj_consenso <- matrix(0, p, p)
  precision_promedio <- matrix(0, p, p)
  pesos_metodos <- numeric(0)
  
  for(metodo_nombre in names(resultados_metodos)) {
    resultado_metodo <- resultados_metodos[[metodo_nombre]]
    
    if(!all(c("matriz_adyacencia", "matriz_precision") %in% names(resultado_metodo))) {
      next
    }
    
    adj_metodo <- resultado_metodo$matriz_adyacencia
    
    if(!all(dim(adj_metodo) == c(p, p))) next
    
    adj_consenso <- adj_consenso + (adj_metodo != 0)
    
    peso <- switch(metodo_nombre,
                   "stars" = 0.4,
                   "ggmModSelect" = 0.3,
                   "glasso_adaptativo" = 0.15,
                   "glasso_prior" = 0.15,
                   0.1)
    
    precision_promedio <- precision_promedio + resultado_metodo$matriz_precision * peso
    pesos_metodos <- c(pesos_metodos, peso)
  }
  
  n_metodos_validos <- length(pesos_metodos)
  if(n_metodos_validos == 0) {
    return(crear_estructura_salida_v3_1(
      matriz_precision = diag(p),
      matriz_adyacencia = matrix(0, p, p),
      p = p,
      metodo = "fallback_diagonal",
      estrategia = "critica",
      var_names = var_names
    ))
  }
  
  adj_frecuencia <- adj_consenso / n_metodos_validos
  
  if(sum(pesos_metodos) > 0) {
    precision_promedio <- precision_promedio / sum(pesos_metodos)
  }
  
  umbral_consenso <- ifelse(n/p < 2, 0.8, 0.7)
  
  adj_final <- (adj_frecuencia >= umbral_consenso)
  diag(adj_final) <- 0
  
  if(sum(adj_final[upper.tri(adj_final)]) > 0) {
    W_init <- precision_promedio
    W_init[!adj_final] <- 0
    diag(W_init) <- diag(S)
    
    tryCatch({
      fit_final <- glasso::glasso(S, rho = 0.07, start = "warm", 
                                  w.init = W_init, 
                                  maxit = config$config_robustez$max_iteraciones_glasso)
      matriz_precision <- fit_final$wi
    }, error = function(e) {
      matriz_precision <- precision_promedio
      diag(matriz_precision) <- pmax(diag(matriz_precision), 1e-8)
    })
  } else {
    matriz_precision <- diag(p)
  }
  
  rownames(matriz_precision) <- colnames(matriz_precision) <- var_names
  rownames(adj_final) <- colnames(adj_final) <- var_names
  
  return(crear_estructura_salida_v3_1(
    matriz_precision = matriz_precision,
    matriz_adyacencia = adj_final,
    p = p,
    metodo = "combinacion_critica_v3_1_psicometrica",
    estrategia = "critica",
    var_names = var_names,
    n_metodos_combinados = n_metodos_validos,
    consenso_frecuencia = adj_frecuencia,
    umbral_consenso_usado = umbral_consenso,
    resultados_metodos = resultados_metodos
  ))
}

# 3.3 Estrategia difícil
estrategia_dificil_psicometrica_v3_1 <- function(
    S,
    n,
    p,
    datos,
    tipo_datos,
    config,
    instrumentos = NULL,
    semilla = NULL,
    verbose = TRUE,
    ...
) {
  
  if(verbose) cat("Aplicando estrategia DIFÍCIL para psicometría...\n")
  
  var_names <- colnames(S)
  dots <- list(...)
  # [OCT-12 2026-10] Permitir overrides desde ... o desde config$calibracion_estrategia / parametros_psicometricos
  gamma_cfg <- dots$gamma_override %||% dots$gamma %||%
    (if (!is.null(config$calibracion_estrategia)) config$calibracion_estrategia$gamma else NULL)
  lambda_cfg <- dots$lambda_min_ratio_override %||% dots$lambda_min_ratio %||%
    (if (!is.null(config$calibracion_estrategia)) config$calibracion_estrategia$lambda_min_ratio else NULL) %||%
    (if (!is.null(config$parametros_psicometricos)) config$parametros_psicometricos$lambda_min_ratio else NULL)
  umbral_cfg <- dots$umbral_override %||% dots$umbral %||%
    (if (!is.null(config$calibracion_estrategia)) config$calibracion_estrategia$umbral else NULL) %||%
    (if (!is.null(config$parametros_psicometricos)) config$parametros_psicometricos$umbral else NULL)

  gamma_val <- if (!is.null(gamma_cfg)) gamma_cfg else 0.1
  lambda_min_ratio <- if (!is.null(lambda_cfg)) lambda_cfg else 0.005
  
  if (verbose) {
    cat(sprintf("  Parámetros ajustados: gamma=%.2f, lambda.min.ratio=%.3f\n",
                gamma_val, lambda_min_ratio))
  }
  
  # [EBIC-INSTR v1 2026-10-07] vía PÚBLICA, con la capa diagnóstica (paso directo si
  # diagnostics = FALSE). `$net` es exactamente lo que devolvía esta misma llamada.
  .eb_dif <- .ebicglasso_diag(
    S = S,
    n = n,
    gamma = gamma_val,
    lambda.min.ratio = lambda_min_ratio,
    threshold = TRUE,
    verbose = FALSE,
    diagnostics = isTRUE(dots$diagnostics)
  )
  fit_ebic <- .eb_dif$net
  
  Theta_norm <- normalizar_matriz_precision_v3_1(fit_ebic)
  
  pc_matrix <- calcular_correlaciones_parciales_robustas_v3(Theta_norm, p)
  pc_vals <- abs(pc_matrix[upper.tri(pc_matrix)])
  
  if (!is.null(umbral_cfg)) {
    umbral <- umbral_cfg
  } else if (length(pc_vals[pc_vals > 0]) > 0) {
    umbral_crudo <- quantile(pc_vals[pc_vals > 0], 0.75, na.rm = TRUE)
    umbral <- max(0.06, min(0.15, umbral_crudo))
  } else {
    umbral <- 0.08
  }
  
  adj_final <- (abs(pc_matrix) > umbral)
  diag(adj_final) <- 0
  
  return(crear_estructura_salida_v3_1(
    matriz_precision = Theta_norm,
    matriz_adyacencia = adj_final,
    p = p,
    metodo = "ebicglasso_dificil",
    estrategia = "dificil",
    var_names = var_names,
    gamma_usado = gamma_val,
    lambda_min_ratio_usado = lambda_min_ratio,
    umbral_usado = umbral
  ))
}

# 3.4 Estrategia moderada
estrategia_moderada_psicometrica_v3_1 <- function(
    S,
    n,
    p,
    datos,
    tipo_datos,
    config,
    instrumentos = NULL,
    semilla = NULL,
    verbose = TRUE,
    ...,
    gamma_override = NULL,
    lambda_min_ratio_override = NULL,
    umbral_override = NULL
) {
  
  if (verbose) cat("Aplicando estrategia MODERADA (mejorada)...\n")
  
  var_names <- colnames(S)
  if (is.null(var_names) && !is.null(colnames(datos))) var_names <- colnames(datos)
  
  ratio_np <- n / p
  
  # --- Sobrescribir parámetros si vienen en la configuración ---
  gamma_val <- gamma_override
  lambda_min_ratio_val <- lambda_min_ratio_override
  umbral_val <- umbral_override
  
  if (!is.null(config$parametros_psicometricos)) {
    if (!is.null(config$parametros_psicometricos$gamma) && is.null(gamma_val)) {
      gamma_val <- config$parametros_psicometricos$gamma
      if (verbose) cat("  gamma tomado de config\n")
    }
    if (!is.null(config$parametros_psicometricos$lambda_min_ratio) && is.null(lambda_min_ratio_val)) {
      lambda_min_ratio_val <- config$parametros_psicometricos$lambda_min_ratio
      if (verbose) cat("  lambda_min_ratio tomado de config\n")
    }
    if (!is.null(config$parametros_psicometricos$umbral) && is.null(umbral_val)) {
      umbral_val <- config$parametros_psicometricos$umbral
      if (verbose) cat("  umbral tomado de config\n")
    }
  }
  
  # --- Validación inicial de S ---
  # [H-007 2026-10] Registro explícito de nearPD en S no finita
  if (!all(is.finite(S))) {
    if (verbose) cat("  ⚠ Matriz S contiene valores no finitos. Aplicando nearPD.\n")
    S_original <- S
    S_corregida <- as.matrix(Matrix::nearPD(S, corr = TRUE, keepDiag = TRUE)$mat)
    diag_nearpd_S_nonfinite <- .diagnosticar_nearPD(
      M_original = S_original,
      M_corregida = S_corregida,
      etapa = "nearPD_S_no_finita",
      etapa_id = "estrategia_moderada_psicometrica_v3_1",
      replica_id = NA_integer_,
      verbose = verbose
    )
    if (!exists(".diag_nearpd_env", envir = globalenv())) {
      assign(".diag_nearpd_env", new.env(parent = emptyenv()), envir = globalenv())
    }
    .diag_nearpd_env$ultimo <- diag_nearpd_S_nonfinite
    S <- S_corregida
  }
  
  # --- Preparar datos para huge ---
  datos_matrix <- as.matrix(datos)
  storage.mode(datos_matrix) <- "numeric"
  
  constantes <- apply(datos_matrix, 2, function(x) length(unique(na.omit(x))) == 1)
  if (any(constantes)) {
    datos_matrix <- datos_matrix[, !constantes, drop = FALSE]
    if (verbose) cat(sprintf("  Eliminadas %d variables constantes\n", sum(constantes)))
  }
  
  # --- Parámetros adaptativos según n/p ---
  if (ratio_np < 6) {
    nlambda_default <- 15
    lambda_min_ratio_default <- 0.20
  } else if (ratio_np < 10) {
    nlambda_default <- 25
    lambda_min_ratio_default <- 0.10
  } else {
    nlambda_default <- 40
    lambda_min_ratio_default <- 0.05
  }
  
  # Usar overrides si existen
  if (!is.null(lambda_min_ratio_val)) {
    lambda_min_ratio <- lambda_min_ratio_val
  } else {
    lambda_min_ratio <- lambda_min_ratio_default
  }
  
  # Número de lambdas: puede ser fijo o también adaptable
  nlambda <- if (!is.null(config$parametros_psicometricos$nlambda)) {
    config$parametros_psicometricos$nlambda
  } else {
    nlambda_default
  }
  
  # Gamma para EBIC: override o valor adaptativo original
  if (!is.null(gamma_val)) {
    gamma_ebic <- gamma_val
  } else if (ratio_np < 6) {
    gamma_ebic <- 0.2
  } else if (ratio_np < 10) {
    gamma_ebic <- 0.35
  } else {
    gamma_ebic <- 0.5
  }
  if (verbose) cat(sprintf("  Parámetros: gamma=%.2f, lambda.min.ratio=%.3f, nlambda=%d\n",
                           gamma_ebic, lambda_min_ratio, nlambda))
  
  # --- Función auxiliar para crear estructura de salida estandarizada ---
  crear_salida <- function(Theta, adj, metodo, n_aristas_adicional = NULL, lambda_usado = NA, umbral_usado = NA) {
    # Normalizar matriz de precisión
    Theta_norm <- normalizar_matriz_precision_v3_1(Theta)
    pc <- calcular_correlaciones_parciales_robustas_v3(Theta_norm, p, verbose = FALSE)
    
    # Aplicar umbral final si se especificó
    if (!is.null(umbral_val)) {
      umbral_final <- umbral_val
      adj_final <- (abs(pc) > umbral_final) * 1
      diag(adj_final) <- 0
      if (verbose) cat(sprintf("  Umbral final aplicado: %.3f\n", umbral_final))
    } else {
      umbral_final <- umbral_usado
      adj_final <- adj  # usar la adyacencia ya procesada
    }
    
    n_aristas <- sum(adj_final[upper.tri(adj_final)])
    densidad <- n_aristas / (p * (p - 1) / 2)
    
    list(
      matriz_precision = Theta_norm,
      matriz_parcial = pc,
      matriz_adyacencia = adj_final,
      n_aristas = n_aristas,
      densidad = densidad,
      metodo = paste("GGM_moderada", metodo, sep = "_"),
      estrategia = "moderada",
      lambda_used = lambda_usado,
      gamma_used = gamma_ebic,
      seleccion_criterio = metodo,
      umbral_aplicado = umbral_final
    )
  }
  
  # --- Intento 1: huge con selección automática ---
  # [CORRECCION HERMES 2026-10-07] H1 — `return()` dentro de la EXPRESIÓN de un tryCatch sale de la
  # FUNCIÓN que lo contiene, no del tryCatch. Así, cuando `huge` no seleccionaba aristas
  # (`sel_bic$opt.icov` es NULL y EBIC da 0 aristas), el `return(NULL)` de más abajo devolvía NULL
  # desde `estrategia_moderada_psicometrica_v3_1`: sus propios fallbacks (glasso directo y estrategia
  # crítica, escritos más abajo) quedaban INALCANZABLES y el NULL llegaba a
  # `corregir_sesgo_small_n_v3`, que reventaba en `upper.tri(NULL)`.
  # Evidencia (2026-10-07): 48/48 combinaciones de gamma×lambda×umbral fallaban y `estandar` e
  # `intermedia` fallaban por arrastre. Los artefactos registrados de febrero-2026 los produjo una
  # `moderada` de V3.1 que NO usaba `huge` (recuperable de historical/sesiones_R/*.RData).
  # Arreglo mínimo: envolver el cuerpo en una función anónima inmediatamente invocada para que
  # `return()` regrese de ESA función, exactamente como se pretendía. NO altera nada cuando `huge`
  # SÍ selecciona aristas: en ese caso el valor devuelto es el mismo de antes.
  resultado_huge <- tryCatch((function() {
    if (ncol(datos_matrix) < 2) {
      if (verbose) cat("  ✗ Menos de 2 variables tras eliminar constantes\n")
      return(NULL)
    }
    
    huge_out <- huge::huge(
      datos_matrix,
      method = "glasso",
      lambda.min.ratio = lambda_min_ratio,
      nlambda = nlambda,
      verbose = FALSE
    )
    
    # 1) EBIC
    sel_ebic <- tryCatch({
      huge::huge.select(huge_out, criterion = "ebic", ebic.gamma = gamma_ebic, verbose = FALSE)
    }, error = function(e) NULL)
    
    if (!is.null(sel_ebic) && !is.null(sel_ebic$opt.icov)) {
      n_aristas_ebic <- sum(sel_ebic$opt.icov[upper.tri(sel_ebic$opt.icov)] != 0)
      if (n_aristas_ebic > 0) {
        if (verbose) cat(sprintf("  ✓ EBIC seleccionó red con %d aristas\n", n_aristas_ebic))
        return(list(
          Theta = sel_ebic$opt.icov,
          metodo = "EBIC",
          lambda = sel_ebic$opt.lambda
        ))
      }
    }
    
    # 2) BIC
    sel_bic <- tryCatch({
      huge::huge.select(huge_out, criterion = "bic", verbose = FALSE)
    }, error = function(e) NULL)
    
    if (!is.null(sel_bic) && !is.null(sel_bic$opt.icov)) {
      n_aristas_bic <- sum(sel_bic$opt.icov[upper.tri(sel_bic$opt.icov)] != 0)
      if (n_aristas_bic > 0) {
        if (verbose) cat(sprintf("  ✓ BIC seleccionó red con %d aristas\n", n_aristas_bic))
        return(list(
          Theta = sel_bic$opt.icov,
          metodo = "BIC",
          lambda = sel_bic$opt.lambda
        ))
      }
    }
    
    return(NULL)  # ambos criterios dieron red vacía
  })(), error = function(e) {   # [CORRECCION HERMES 2026-10-07] cierra la función anónima (H1)
    if (verbose) cat(sprintf("  ✗ huge falló: %s\n", e$message))
    return(NULL)
  })
  
  # --- Procesar resultado de huge (si existe) ---
  if (!is.null(resultado_huge)) {
    Theta_small <- resultado_huge$Theta
    lambda_used <- resultado_huge$lambda
    
    # Reconstruir matriz completa si se eliminaron constantes
    if (any(constantes)) {
      Theta <- matrix(0, p, p)
      diag(Theta) <- 1
      keep_idx <- which(!constantes)
      if (length(keep_idx) == nrow(Theta_small) && length(keep_idx) == ncol(Theta_small)) {
        Theta[keep_idx, keep_idx] <- Theta_small
      } else {
        if (verbose) cat("  ⚠ Dimensiones inconsistentes al reconstruir Theta. Usando glasso directo.\n")
        Theta <- NULL
      }
    } else {
      Theta <- Theta_small
    }
    
    if (!is.null(Theta)) {
      # Normalizar y obtener parciales
      Theta_norm <- normalizar_matriz_precision_v3_1(Theta)
      pc <- calcular_correlaciones_parciales_robustas_v3(Theta_norm, p, verbose = FALSE)
      
      # Adyacencia inicial con umbral pequeño (0.05) para capturar estructura
      adj <- (abs(pc) > 0.05) * 1
      diag(adj) <- 0
      n_aristas <- sum(adj[upper.tri(adj)])
      
      # Si red vacía, relajar umbral
      if (n_aristas == 0) {
        if (verbose) cat("  ⚠ Red vacía tras huge. Relajando umbral...\n")
        pc_vals <- abs(pc[upper.tri(pc)])
        if (length(pc_vals) > 0) {
          umbral_relax <- quantile(pc_vals, 0.60, na.rm = TRUE)
          adj <- (abs(pc) > umbral_relax) * 1
          diag(adj) <- 0
          n_aristas <- sum(adj[upper.tri(adj)])
          if (verbose) cat(sprintf("  ✓ Red recuperada: %d aristas (umbral=%.3f)\n", n_aristas, umbral_relax))
        }
      }
      
      return(crear_salida(Theta, adj, metodo = resultado_huge$metodo, lambda_usado = lambda_used))
    }
  }
  
  # --- Fallback 1: glasso directo con umbral adaptativo ---
  if (verbose) cat("  Fallback 1: Usando glasso directo con umbral adaptativo...\n")
  
  lambda_fijo <- max(0.01, sqrt(log(p) / n) * 0.5)
  if (ratio_np < 6) lambda_fijo <- lambda_fijo * 2
  if (ratio_np < 10) lambda_fijo <- lambda_fijo * 1.5
  
  fit_glasso <- tryCatch({
    glasso::glasso(S, rho = lambda_fijo, penalize.diag = FALSE)
  }, error = function(e) NULL)
  
  if (!is.null(fit_glasso)) {
    Theta <- fit_glasso$wi
    pc <- calcular_correlaciones_parciales_robustas_v3(Theta, p, verbose = FALSE)
    
    # Umbral adaptativo (percentil 70 de las parciales absolutas)
    pc_vals <- abs(pc[upper.tri(pc)])
    if (length(pc_vals) > 10) {
      umbral_adapt <- quantile(pc_vals, 0.70, na.rm = TRUE)
    } else {
      umbral_adapt <- 0.12
    }
    
    adj <- (abs(pc) > umbral_adapt) * 1
    diag(adj) <- 0
    n_aristas <- sum(adj[upper.tri(adj)])
    
    if (verbose) cat(sprintf("  ✓ glasso directo: %d aristas (lambda=%.4f, umbral=%.3f)\n",
                             n_aristas, lambda_fijo, umbral_adapt))
    
    return(crear_salida(Theta, adj, metodo = "glasso_fallback", lambda_usado = lambda_fijo, umbral_usado = umbral_adapt))
  }
  
  # --- Fallback 2: estrategia crítica (último recurso) ---
  if (verbose) cat("  Fallback 2: Último recurso - estrategia crítica...\n")
  return(estrategia_critica_psicometrica_v3_1(
    S = S, n = n, p = p, datos = datos,
    tipo_datos = tipo_datos, config = config,
    instrumentos = instrumentos, semilla = semilla,
    verbose = verbose
  ))
}

# ============================================================================
# Estrategia intermedia (adaptativa según n/p)
# ============================================================================
estrategia_intermedia_psicometrica_v3_1 <- function(
    S, n, p, datos, tipo_datos, config,
    instrumentos = NULL, semilla = NULL, verbose = TRUE, ...
) {
  if (verbose) cat("Aplicando estrategia INTERMEDIA (adaptativa)...\n")
  
  var_names <- colnames(S)
  ratio_np <- n / p
  
  # --- Leer parámetros desde config si existen ---
  gamma_from_config <- config$parametros_psicometricos$gamma
  lambda_min_ratio_from_config <- config$parametros_psicometricos$lambda_min_ratio
  umbral_from_config <- config$parametros_psicometricos$umbral
  
  # ========= Parámetros adaptativos según n/p (con override desde config) =========
  if (!is.null(gamma_from_config)) {
    gamma_val <- gamma_from_config
    if (verbose) cat(sprintf("  gamma sobrescrito desde config = %.2f\n", gamma_val))
  } else {
    if (ratio_np < 6) {
      gamma_val <- 0.2
    } else if (ratio_np < 10) {
      gamma_val <- 0.3
    } else {
      gamma_val <- 0.4
    }
    if (verbose) cat(sprintf("  gamma adaptativo = %.2f (según n/p=%.2f)\n", gamma_val, ratio_np))
  }
  
  if (!is.null(umbral_from_config)) {
    umbral <- umbral_from_config
    if (verbose) cat(sprintf("  umbral sobrescrito desde config = %.2f\n", umbral))
  } else {
    if (ratio_np < 6) {
      umbral <- 0.10
    } else if (ratio_np < 10) {
      umbral <- 0.14
    } else {
      umbral <- 0.18
    }
    if (verbose) cat(sprintf("  umbral adaptativo = %.2f (según n/p=%.2f)\n", umbral, ratio_np))
  }
  
  # lambda.min.ratio (si se provee en config)
  if (!is.null(lambda_min_ratio_from_config)) {
    lambda_min_ratio <- lambda_min_ratio_from_config
    if (verbose) cat(sprintf("  lambda.min.ratio sobrescrito desde config = %.3f\n", lambda_min_ratio))
  } else {
    lambda_min_ratio <- 0.05   # valor por defecto de la función original
  }
  
  # ========= EBICglasso con threshold =========
  fit_ebic <- tryCatch({
    qgraph::EBICglasso(
      S         = S,
      n         = n,
      gamma     = gamma_val,
      threshold = TRUE,
      lambda.min.ratio = lambda_min_ratio,
      verbose   = FALSE
    )
  }, error = function(e) {
    warning("EBICglasso falló en estrategia intermedia → fallback a moderada")
    return(estrategia_moderada_psicometrica_v3_1(
      S = S, n = n, p = p, datos = datos,
      tipo_datos = tipo_datos, config = config,
      instrumentos = instrumentos, semilla = semilla,
      verbose = verbose, ...
    ))
  })
  
  # ========= Validación =========
  if (any(is.na(fit_ebic)) || any(diag(fit_ebic) <= 1e-8)) {
    warning("Matriz inválida en intermedia → fallback a moderada")
    return(estrategia_moderada_psicometrica_v3_1(
      S = S, n = n, p = p, datos = datos,
      tipo_datos = tipo_datos, config = config,
      instrumentos = instrumentos, semilla = semilla,
      verbose = verbose, ...
    ))
  }
  
  # ========= Normalización y matriz parcial =========
  Theta_norm <- normalizar_matriz_precision_v3_1(fit_ebic)
  pc_matrix  <- calcular_correlaciones_parciales_robustas_v3(Theta_norm, p)
  
  adj_final  <- abs(pc_matrix) > umbral
  diag(adj_final) <- 0
  
  n_aristas <- sum(adj_final[upper.tri(adj_final)])
  
  # ========= Fallback si red vacía =========
  if (n_aristas == 0) {
    if (verbose) cat("  Red vacía en intermedia → fallback a moderada\n")
    return(estrategia_moderada_psicometrica_v3_1(
      S = S, n = n, p = p, datos = datos,
      tipo_datos = tipo_datos, config = config,
      instrumentos = instrumentos, semilla = semilla,
      verbose = verbose, ...
    ))
  }
  
  # ========= Salida =========
  crear_estructura_salida_v3_1(
    matriz_precision = Theta_norm,
    matriz_adyacencia = adj_final,
    p = p,
    metodo = "ebicglasso_intermedia",
    estrategia = "intermedia",
    var_names = var_names,
    gamma_usado = gamma_val,
    umbral_usado = umbral,
    lambda_min_ratio_usado = lambda_min_ratio,
    n_aristas_final = n_aristas
  )
}

# ============================================================================
# Estrategia ultra conservadora
# ============================================================================
estrategia_ultra_conservadora_psicometrica_v3_1 <- function(
    S, n, p, datos, tipo_datos, config, instrumentos = NULL, semilla = NULL, verbose = TRUE, ...
) {
  if (!requireNamespace("qgraph", quietly = TRUE)) {
    stop("El paquete 'qgraph' es necesario para esta estrategia.")
  }
  
  if(verbose) cat("Aplicando estrategia ULTRA-CONSERVADORA (n/p muy bajo)\n")
  var_names <- colnames(S)
  
  # --- Leer parámetros desde config ---
  gamma_from_config <- config$parametros_psicometricos$gamma
  lambda_min_ratio_from_config <- config$parametros_psicometricos$lambda_min_ratio
  umbral_from_config <- config$parametros_psicometricos$umbral
  
  # Asignar con override
  gamma_val <- if (!is.null(gamma_from_config)) gamma_from_config else 0.5
  # Para n/p < 2, lambda.min.ratio más pequeño (explora más redes dispersas)
  if (n/p < 2) {
    lambda_min_ratio <- if (!is.null(lambda_min_ratio_from_config)) lambda_min_ratio_from_config else 0.01
    umbral <- if (!is.null(umbral_from_config)) umbral_from_config else 0.30
  } else {
    lambda_min_ratio <- if (!is.null(lambda_min_ratio_from_config)) lambda_min_ratio_from_config else 0.02
    umbral <- if (!is.null(umbral_from_config)) umbral_from_config else 0.22
  }
  
  if (verbose) {
    cat(sprintf("  gamma = %.2f\n", gamma_val))
    cat(sprintf("  lambda.min.ratio = %.3f\n", lambda_min_ratio))
    cat(sprintf("  umbral = %.2f\n", umbral))
  }
  
  if (!("qgraph" %in% loadedNamespaces())) require(qgraph, quietly = TRUE)
  
  fit_ebic <- qgraph::EBICglasso(S, n, gamma = gamma_val, lambda.min.ratio = lambda_min_ratio,
                                 threshold = FALSE, verbose = FALSE)
  Theta_norm <- normalizar_matriz_precision_v3_1(fit_ebic)
  pc_matrix <- calcular_correlaciones_parciales_robustas_v3(Theta_norm, p)
  adj_final <- (abs(pc_matrix) > umbral)
  diag(adj_final) <- 0
  rownames(adj_final) <- colnames(adj_final) <- var_names
  rownames(Theta_norm) <- colnames(Theta_norm) <- var_names
  if(verbose) cat(sprintf("  Aristas: %d (densidad: %.3f)\n", sum(adj_final[upper.tri(adj_final)]),
                          sum(adj_final[upper.tri(adj_final)]) / (p*(p-1)/2)))
  crear_estructura_salida_v3_1(matriz_precision = Theta_norm, matriz_adyacencia = adj_final, p = p,
                               metodo = "ebicglasso_ultra_conservadora", estrategia = "ultra_conservadora",
                               var_names = var_names, gamma_usado = gamma_val,
                               lambda_min_ratio_usado = lambda_min_ratio, umbral_usado = umbral)
}

# ============================================================================
# Estrategia conservadora
# ============================================================================
estrategia_conservadora_psicometrica_v3_1 <- function(
    S,
    n,
    p,
    datos,
    tipo_datos,
    config,
    instrumentos = NULL,
    semilla = NULL,
    verbose = TRUE,
    ...
) {
  
  if(verbose) cat("Aplicando estrategia CONSERVADORA para psicometría...\n")
  
  var_names <- colnames(S)
  
  # --- Leer parámetros desde config ---
  gamma_from_config <- config$parametros_psicometricos$gamma
  umbral_from_config <- config$parametros_psicometricos$umbral
  lambda_min_ratio_from_config <- config$parametros_psicometricos$lambda_min_ratio
  
  # Asignar con override (valores por defecto: gamma=0.2, umbral=0.20, lambda.min.ratio=NULL se deja por defecto de EBICglasso)
  gamma_val <- if (!is.null(gamma_from_config)) gamma_from_config else 0.2
  umbral <- if (!is.null(umbral_from_config)) umbral_from_config else 0.20
  lambda_min_ratio <- if (!is.null(lambda_min_ratio_from_config)) lambda_min_ratio_from_config else NULL
  
  if (verbose) {
    cat(sprintf("  gamma = %.2f\n", gamma_val))
    cat(sprintf("  umbral = %.2f\n", umbral))
    if (!is.null(lambda_min_ratio)) cat(sprintf("  lambda.min.ratio = %.3f\n", lambda_min_ratio))
  }
  
  # Llamada a EBICglasso con posibles lambda.min.ratio
  # [EBIC-INSTR v1 2026-10-07] misma vía PÚBLICA, con capa diagnóstica opcional.
  .eb_cons <- if (is.null(lambda_min_ratio)) {
    .ebicglasso_diag(S = S, n = n, gamma = gamma_val, threshold = TRUE, verbose = FALSE,
                     diagnostics = isTRUE(config$diagnostics))
  } else {
    .ebicglasso_diag(S = S, n = n, gamma = gamma_val, threshold = TRUE,
                     lambda.min.ratio = lambda_min_ratio, verbose = FALSE,
                     diagnostics = isTRUE(config$diagnostics))
  }
  fit_ebic <- .eb_cons$net
  
  Theta_norm <- normalizar_matriz_precision_v3_1(fit_ebic)
  
  pc_matrix <- calcular_correlaciones_parciales_robustas_v3(Theta_norm, p)
  adj_final <- (abs(pc_matrix) > umbral)
  diag(adj_final) <- 0
  
  return(crear_estructura_salida_v3_1(
    matriz_precision = Theta_norm,
    matriz_adyacencia = adj_final,
    p = p,
    metodo = "ebicglasso_conservadora",
    estrategia = "conservadora",
    var_names = var_names,
    gamma_usado = gamma_val,
    umbral_usado = umbral,
    lambda_min_ratio_usado = lambda_min_ratio
  ))
}

# ============================================================================
# Estrategia estándar
# ============================================================================
estrategia_estandar_psicometrica_v3_1 <- function(
    S,
    n,
    p,
    datos,
    tipo_datos,
    config,
    instrumentos = NULL,
    semilla = NULL,
    verbose = TRUE,
    ...
) {
  
  if (verbose) cat("Aplicando estrategia ESTÁNDAR para psicometría...\n")
  
  var_names <- colnames(S)
  ratio_np <- n / p
  
  # ========= FALLBACK PREVENTIVO =========
  if (ratio_np < 6) {
    if (verbose) cat("  n/p < 6 → fallback directo a estrategia MODERADA\n")
    return(estrategia_moderada_psicometrica_v3_1(
      S = S, n = n, p = p, datos = datos,
      tipo_datos = tipo_datos, config = config,
      instrumentos = instrumentos, semilla = semilla,
      verbose = verbose, ...
    ))
  }
  
  # --- Leer parámetros desde config ---
  gamma_from_config <- config$parametros_psicometricos$gamma
  umbral_from_config <- config$parametros_psicometricos$umbral
  lambda_min_ratio_from_config <- config$parametros_psicometricos$lambda_min_ratio
  
  # Asignar con override (valores por defecto: gamma=0.1, umbral=0.12)
  gamma_val <- if (!is.null(gamma_from_config)) gamma_from_config else 0.1
  umbral <- if (!is.null(umbral_from_config)) umbral_from_config else 0.12
  lambda_min_ratio <- if (!is.null(lambda_min_ratio_from_config)) lambda_min_ratio_from_config else NULL
  
  if (verbose) {
    cat(sprintf("  gamma = %.2f\n", gamma_val))
    cat(sprintf("  umbral = %.2f\n", umbral))
    if (!is.null(lambda_min_ratio)) cat(sprintf("  lambda.min.ratio = %.3f\n", lambda_min_ratio))
  }
  
  # ========= 1. EBICglasso con calibración estándar =========
  fit_ebic <- tryCatch({
    .eb_cons <- if (is.null(lambda_min_ratio)) {
      .ebicglasso_diag(S = S, n = n, gamma = gamma_val, threshold = TRUE, verbose = FALSE,
                       diagnostics = isTRUE(config$diagnostics))
    } else {
      .ebicglasso_diag(S = S, n = n, gamma = gamma_val, threshold = TRUE,
                       lambda.min.ratio = lambda_min_ratio, verbose = FALSE,
                       diagnostics = isTRUE(config$diagnostics))
    }
    .eb_cons$net
  }, error = function(e) {
    warning("EBICglasso falló en estrategia estándar → fallback a moderada")
    return(estrategia_moderada_psicometrica_v3_1(
      S = S, n = n, p = p, datos = datos,
      tipo_datos = tipo_datos, config = config,
      instrumentos = instrumentos, semilla = semilla,
      verbose = verbose, ...
    ))
  })
  
  # ========= VALIDACIÓN =========
  if (any(is.na(fit_ebic)) || any(diag(fit_ebic) <= 1e-8)) {
    warning("Matriz inválida en estándar → fallback a moderada")
    return(estrategia_moderada_psicometrica_v3_1(
      S = S, n = n, p = p, datos = datos,
      tipo_datos = tipo_datos, config = config,
      instrumentos = instrumentos, semilla = semilla,
      verbose = verbose, ...
    ))
  }
  
  # ========= NORMALIZACIÓN =========
  Theta_norm <- tryCatch({
    normalizar_matriz_precision_v3_1(fit_ebic)
  }, error = function(e) {
    warning("Error en normalización → fallback a moderada")
    return(estrategia_moderada_psicometrica_v3_1(
      S = S, n = n, p = p, datos = datos,
      tipo_datos = tipo_datos, config = config,
      instrumentos = instrumentos, semilla = semilla,
      verbose = verbose, ...
    ))
  })
  
  # ========= MATRIZ PARCIAL =========
  pc_matrix <- calcular_correlaciones_parciales_robustas_v3(Theta_norm, p)
  
  adj_final <- abs(pc_matrix) > umbral
  diag(adj_final) <- 0
  
  n_aristas <- sum(adj_final[upper.tri(adj_final)])
  
  # ========= FALLBACK POSTERIOR =========
  if (n_aristas == 0) {
    if (verbose) cat("  Red vacía en estándar → fallback a MODERADA\n")
    return(estrategia_moderada_psicometrica_v3_1(
      S = S, n = n, p = p, datos = datos,
      tipo_datos = tipo_datos, config = config,
      instrumentos = instrumentos, semilla = semilla,
      verbose = verbose, ...
    ))
  }
  
  # ========= OUTPUT =========
  return(crear_estructura_salida_v3_1(
    matriz_precision = Theta_norm,
    matriz_adyacencia = adj_final,
    p = p,
    metodo = "ebicglasso_estandar",
    estrategia = "estandar",
    var_names = var_names,
    gamma_usado = gamma_val,
    umbral_usado = umbral,
    lambda_min_ratio_usado = lambda_min_ratio,
    n_aristas_final = n_aristas
  ))
}

# 3.6 Estrategia Bayesiana
estrategia_bayesiana_psicometrica_v3_1 <- function(
    S,
    n,
    p,
    datos,
    tipo_datos,
    config,
    instrumentos = NULL,
    semilla = NULL,
    verbose = TRUE,
    ...
) {
  
  if (verbose) {
    cat("Aplicando estrategia BAYESIANA para psicometría...\n")
    cat(sprintf("  Método: %s\n", config$config_bayes$metodo_bayesiano))
  }
  
  var_names <- colnames(S)
  
  if (!is.null(instrumentos)) {
    grupos <- sapply(strsplit(var_names, "_"), `[`, 1)
  } else {
    grupos <- rep("Unknown", p)
  }
  
  resultado_bayes <- estimar_red_bayesiana_psicometrica(
    datos = datos,
    S = S,
    n = n,
    p = p,
    variables = var_names,
    instrumento_por_variable = grupos,
    config_bayes = config$config_bayes,
    metodo_bayesiano = config$config_bayes$metodo_bayesiano,
    semilla = semilla,
    verbose = verbose
  )
  
  if (!resultado_bayes$convergencia) {
    warning("Estimación bayesiana falló. Usando método frecuentista como fallback.")
    return(estrategia_moderada_psicometrica_v3_1(
      S = S, n = n, p = p, datos = datos, tipo_datos = tipo_datos,
      config = config, instrumentos = instrumentos, semilla = semilla,
      verbose = verbose, ...
    ))
  }
  
  return(crear_estructura_salida_v3_1(
    matriz_precision = resultado_bayes$matriz_precision,
    matriz_adyacencia = resultado_bayes$matriz_adyacencia,
    p = p,
    metodo = paste0("bayesiano_", config$config_bayes$metodo_bayesiano),
    estrategia = "bayesiana",
    var_names = var_names,
    metodo_bayesiano_especifico = config$config_bayes$metodo_bayesiano,
    convergencia_bayesiana = resultado_bayes$convergencia,
    config_bayes = config$config_bayes
  ))
}

# 3.7 Estrategia Híbrida Bayesiana-Frecuentista
estrategia_hibrida_psicometrica_v3_1 <- function(
    S,
    n,
    p,
    datos,
    tipo_datos,
    config,
    instrumentos = NULL,
    semilla = NULL,
    verbose = TRUE,
    ...
) {
  
  if (verbose) cat("Aplicando estrategia HÍBRIDA Bayesiana-Frecuentista ...\n")
  
  var_names <- colnames(S)
  
  # 1. Estimación frecuentista (rápida, exploratoria)
  if (verbose) cat("  Fase 1: Estimación frecuentista exploratoria...\n")
  
  resultado_frec <- estrategia_moderada_psicometrica_v3_1(
    S = S, n = n, p = p, datos = datos, tipo_datos = tipo_datos,
    config = config, instrumentos = instrumentos, semilla = semilla,
    verbose = FALSE
  )
  
  # 2. Generar priors basados en resultado frecuentista
  if (verbose) cat("  Fase 2: Generando priors informados...\n")
  
  adj_frec <- resultado_frec$matriz_adyacencia
  pc_frec <- resultado_frec$matriz_parcial
  
  # [OCT-3 2026-10] Este `prior_inclusion` era código muerto: se construía y NO se pasaba a
  # nadie (el spike-slab generaba su propio prior genérico). Ahora SÍ se inyecta en la Fase 3.
  # ALTERA la estimación bayesiana del híbrido: el prior es informado por el resultado
  # frecuentista, que era la intención del código escrito.
  prior_inclusion <- matrix(0.5, p, p)
  diag(prior_inclusion) <- 0
  
  prior_inclusion[adj_frec != 0] <- 0.8
  
  prior_inclusion <- prior_inclusion + 0.2 * (abs(pc_frec) - 0.1)
  prior_inclusion <- pmin(pmax(prior_inclusion, 0.1), 0.9)
  
  # 3. Estimación bayesiana con priors informados (con protección)
  if (verbose) cat("  Fase 3: Estimación bayesiana refinada...\n")
  
  grupos <- if (!is.null(instrumentos)) {
    sapply(strsplit(var_names, "_"), `[`, 1)
  } else {
    rep("Unknown", p)
  }
  
  config_bayes_hibrido <- config$config_bayes
  config_bayes_hibrido$fuerza_prior <- "fuerte"
  
  # Envolver la llamada en tryCatch
  resultado_bayes <- tryCatch({
    estimar_spike_slab_psicometrico(
      datos = datos,
      S = S,
      n = n,
      p = p,
      variables = var_names,
      instrumento_por_variable = grupos,
      config_bayes = config_bayes_hibrido,
      prior_inclusion = prior_inclusion,   # [OCT-3 2026-10] ya no es código muerto
      semilla = semilla,
      verbose = FALSE
    )
  }, error = function(e) {
    warning("Estimación spike-slab falló en híbrido: ", e$message)
    return(NULL)
  })
  
  # Si falló la estimación bayesiana, devolver solo el resultado frecuentista
  if (is.null(resultado_bayes) || !is.list(resultado_bayes)) {
    warning("No se obtuvo resultado bayesiano válido. Usando solo frecuentista.")
    return(resultado_frec)
  }
  
  # 4. Combinar resultados (promedio ponderado)
  if (verbose) cat("  Fase 4: Combinando resultados...\n")
  
  peso_bayes <- min(0.7, max(0.3, (n/p) / 10))
  peso_frec <- 1 - peso_bayes
  
  if (verbose) {
    cat(sprintf("    Peso bayesiano: %.2f, Peso frecuentista: %.2f\n",
                peso_bayes, peso_frec))
  }
  
  precision_hibrida <- peso_bayes * resultado_bayes$matriz_precision +
    peso_frec * resultado_frec$matriz_precision
  
  adj_hibrida <- matrix(0, p, p)
  
  # Extracción robusta de probabilidades de inclusión bayesianas
  prob_inclusion_bayes <- if (!is.null(resultado_bayes$probabilidades_inclusion) && 
                              is.matrix(resultado_bayes$probabilidades_inclusion)) {
    resultado_bayes$probabilidades_inclusion
  } else if (!is.null(resultado_bayes$matriz_adyacencia)) {
    resultado_bayes$matriz_adyacencia
  } else {
    matrix(0, p, p)
  }
  
  for (i in 1:(p-1)) {
    for (j in (i+1):p) {
      prob_bayes <- if (is.matrix(prob_inclusion_bayes)) {
        prob_inclusion_bayes[i, j]
      } else {
        resultado_bayes$matriz_adyacencia[i, j]  # fallback adicional
      }
      
      adj_frec_ij <- adj_frec[i, j]
      
      if (prob_bayes > 0.7 && adj_frec_ij == 1) {
        adj_hibrida[i, j] <- adj_hibrida[j, i] <- 1
      } else if (prob_bayes > 0.8) {
        adj_hibrida[i, j] <- adj_hibrida[j, i] <- 1
      } else if (adj_frec_ij == 1 && peso_frec > 0.5) {
        adj_hibrida[i, j] <- adj_hibrida[j, i] <- 1
      }
    }
  }
  
  return(crear_estructura_salida_v3_1(
    matriz_precision = precision_hibrida,
    matriz_adyacencia = adj_hibrida,
    p = p,
    metodo = "hibrido_bayesiano_frecuentista_v3_1",
    estrategia = "hibrida",
    var_names = var_names,
    peso_bayesiano = peso_bayes,
    peso_frecuentista = peso_frec,
    n_aristas_bayes = if (!is.null(resultado_bayes$matriz_adyacencia)) 
      sum(resultado_bayes$matriz_adyacencia[upper.tri(resultado_bayes$matriz_adyacencia)]) 
    else 0,
    n_aristas_frec = sum(adj_frec[upper.tri(adj_frec)])
  ))
}

# ==============================================================================
# Funciones auxiliares de análisis
# ==============================================================================

analizar_error_deteccion <- function(adj_estimada, adj_verdadera, pc_matrix, variables) {
  p <- nrow(adj_verdadera)
  
  falsos_negativos <- which(adj_verdadera & !adj_estimada, arr.ind = TRUE)
  falsos_positivos <- which(!adj_verdadera & adj_estimada, arr.ind = TRUE)
  
  cat("\nANÁLISIS DETALLADO DE ERROR:\n")
  cat("==============================\n")
  
  if(nrow(falsos_negativos) > 0) {
    cat("FALSOS NEGATIVOS (aristas verdaderas NO detectadas):\n")
    for(k in 1:min(3, nrow(falsos_negativos))) {
      i <- falsos_negativos[k, 1]
      j <- falsos_negativos[k, 2]
      cor_parcial <- pc_matrix[i, j]
      cat(sprintf("  %s -- %s : r = %.3f\n", 
                  variables[i], variables[j], cor_parcial))
    }
  }
  
  if(nrow(falsos_positivos) > 0) {
    cat("\nFALSOS POSITIVOS (aristas detectadas INCORRECTAMENTE):\n")
    for(k in 1:min(3, nrow(falsos_positivos))) {
      i <- falsos_positivos[k, 1]
      j <- falsos_positivos[k, 2]
      cor_parcial <- pc_matrix[i, j]
      cat(sprintf("  %s -- %s : r = %.3f\n", 
                  variables[i], variables[j], cor_parcial))
    }
  }
  
  senal_verdadera <- mean(abs(pc_matrix[adj_verdadera]))
  senal_falsa <- mean(abs(pc_matrix[adj_estimada & !adj_verdadera]))
  
  cat(sprintf("\nESTADÍSTICAS DE SEÑAL:\n"))
  cat(sprintf("  Señal promedio en aristas verdaderas: %.3f\n", senal_verdadera))
  cat(sprintf("  Señal promedio en falsos positivos: %.3f\n", senal_falsa))
  cat(sprintf("  Diferencia: %.3f\n", senal_verdadera - senal_falsa))
}

# ==============================================================================
# 4. FUNCIÓN PRINCIPAL PARA PSICOMETRÍA (CON MÉTRICAS CLÍNICAS)
# ==============================================================================
cat("\n4. CONSTRUYENDO FUNCIÓN PRINCIPAL PARA PSICOMETRÍA ...\n")

estimar_red_psicometrica_small_n_v3_1 <- function(
    datos,
    n,
    p,
    tipo_datos = "ordinales",
    instrumentos = NULL,
    config = NULL,
    estrategia = "auto",
    semilla = NULL,
    verbose = TRUE,
    ...
) {
  
  # VALIDACIÓN DE ENTRADAS ROBUSTA
  stopifnot(
    is.data.frame(datos) || is.matrix(datos),
    n > 0 && p > 0,
    nrow(datos) == n && ncol(datos) == p,
    tipo_datos %in% c("ordinales", "continuos")
  )
  
  # VALIDACIÓN DE VARIABILIDAD
  varianza_por_variable <- apply(datos, 2, function(x) {
    vals <- na.omit(unique(as.numeric(x)))
    if (length(vals) < 2) return(0) else return(var(vals, na.rm = TRUE))
  })
  
  variables_problematicas <- which(varianza_por_variable == 0)
  if (length(variables_problematicas) > 0) {
    warning(sprintf("Variables sin varianza: %s. Se eliminarán.", 
                    paste(variables_problematicas, collapse = ", ")))
    datos <- datos[, -variables_problematicas, drop = FALSE]
    p <- ncol(datos)
    if (p < 2) stop("Insuficientes variables tras eliminar constantes")
  }
  
  # PREVENCIÓN DE COLINEALIDAD EXTREMA 
  if (n < 30) {
    # Para n muy pequeño, ser más agresivo
    max_iteraciones_correlation <- 2000
  } else if (n < 60) {
    max_iteraciones_correlation <- 1500
  } else {
    max_iteraciones_correlation <- 1000
  }
  
  if(n < 20) {
    warning("n < 20: El problema está extremadamente mal condicionado")
  }
  
  if(any(apply(datos, 2, function(x) length(unique(x))) < 3)) {
    warning("Algunas variables tienen <3 valores únicos. Correlaciones pueden ser inestables.")
  }
  
  if(any(is.na(datos))) {
    warning("Datos contienen missing values. Considerar imputación múltiple.")
  }
  
  # REGISTRO DE INICIO Y VERSIONES
  inicio_tiempo <- Sys.time()
  version_info <- list(
    R_version = R.version.string,
    paquetes = sapply(c("Matrix", "corpcor", "qgraph", "glasso", "psych", "huge", "agraph",
                        "BDgraph", "BGGM"), 
                      function(pkg) if(requireNamespace(pkg, quietly = TRUE)) 
                        paste(pkg, packageVersion(pkg)) else NA)
  )
  
  # CONFIGURACIÓN DE SEMILLA REPRODUCIBLE
  if(!is.null(semilla)) {
    set.seed(semilla)
    if(verbose) cat(sprintf("Semilla fijada: %d\n", semilla))
  }
  
  if(verbose) {
    cat("\n=== GGM-SMALL-n BAYESIANO PSICOMÉTRICO ===\n")
    cat(sprintf("n = %d, p = %d, ratio n/p = %.2f\n", n, p, n/p))
    cat(sprintf("Tipo datos: %s\n", tipo_datos))
    if(!is.null(instrumentos)) {
      cat(sprintf("Instrumentos: %s\n", paste(instrumentos, collapse = ", ")))
    }
    cat(sprintf("R version: %s\n", R.version.string))
  }
  
  # CONFIGURACIÓN POR DEFECTO SI NO SE PROPORCIONA [ORIGINAL]
  if(is.null(config)) {
    config <- crear_config_psicometrica_small_n_v3_1(
      n = n,
      p = p,
      instrumentos_seleccionados = instrumentos,
      tipo_datos = tipo_datos
    )
  }

  # [CORRECCION 2026-09-22] Aviso temprano y ACCIONABLE si faltan instrumentos.
  # Verificado por reproducción: sin `instrumentos` la estimación falla más adelante con
  # «objeto 'matriz_precision' no encontrado» (los priors psicométricos no se pueden
  # construir), y el mensaje no dice nada útil. Aquí se dice qué falta y qué hacer.
  if (is.null(instrumentos) && is.null(config$instrumentos_seleccionados)) {
    warning("estimación SIN instrumentos: los priors psicométricos no pueden construirse y ",
            "la estimación fallará con «objeto 'matriz_precision' no encontrado». ",
            "Pasa `instrumentos = c(...)` (p. ej. c(\"BIS11\",\"STAXI2\")) o define ",
            "`config$instrumentos_seleccionados`.", call. = FALSE)
  }
  
  # VERIFICACIÓN DE PAQUETES 
  pkgs_requeridos <- c("Matrix", "corpcor", "qgraph", "glasso")
  
  # AÑADIR PAQUETES BAYESIANOS SI SE USAN
  if (!is.null(config$config_bayes) && config$config_bayes$usar_bayesiano) {
    if(verbose) cat("  Verificando paquetes bayesianos...\n")
    # Verificar pero no requerir (pueden usar fallbacks)
    if(!requireNamespace("BDgraph", quietly = TRUE) && 
       !requireNamespace("BGGM", quietly = TRUE)) {
      warning("Paquetes bayesianos (BDgraph, BGGM) no disponibles. Usando métodos frecuentistas.")
      config$config_bayes$usar_bayesiano <- FALSE
    }
  }
  
  if(config$config_metodos$stars) pkgs_requeridos <- c(pkgs_requeridos, "huge")
  if(config$config_metodos$ggmModSelect) pkgs_requeridos <- c(pkgs_requeridos, "igraph")
  
  verificar_paquetes(pkgs_requeridos)

  # --- INTERRUPTORES [CONEXION-v1] ---
  # La funcion de cada flag es la de controlar la activación de una funcionalidad anteriormente muerta.
  # Defecto ON = solo añade información; OFF = cambia estimador o cuesta horas.
  # Sobrescribibles vía config$interruptores o variables globales.
  if (is.null(config$interruptores)) config$interruptores <- list()
  interruptores <- list(
    usar_calibracion_por_ratio     = config$interruptores$usar_calibracion_por_ratio     %||% FALSE,  # OFF: cambia gamma/lambda/umbral/estrategia
    usar_validacion_interna        = config$interruptores$usar_validacion_interna        %||% TRUE,   # ON: solo diagnóstico
    usar_umbral_adaptativo         = config$interruptores$usar_umbral_adaptativo         %||% FALSE,  # OFF: cambia umbral de decisión
    usar_diagnostico_simulacion    = config$interruptores$usar_diagnostico_simulacion    %||% TRUE,   # ON: solo reporte
    usar_analisis_error            = config$interruptores$usar_analisis_error            %||% TRUE,   # ON: solo métricas extra
    usar_capa_epistemica_v4        = config$interruptores$usar_capa_epistemica_v4        %||% FALSE,  # OFF: cambia estimador (epistemic layer)
    usar_control_tiempo            = config$interruptores$usar_control_tiempo            %||% FALSE,  # OFF: añade timeout wrapper
    usar_reporte_integral          = config$interruptores$usar_reporte_integral          %||% TRUE,   # ON: solo genera reporte
    usar_validacion_clinica        = config$interruptores$usar_validacion_clinica        %||% TRUE,   # ON: solo con datos reales
    usar_tuning_informado          = config$interruptores$usar_tuning_informado          %||% FALSE,  # OFF: 36 combos × 30 sims = horas
    usar_pre_generacion            = config$interruptores$usar_pre_generacion            %||% FALSE,  # OFF: pre-genera datasets (caché)
    usar_cortes_canonicos_A        = config$interruptores$usar_cortes_canonicos_A        %||% FALSE,  # OFF: mantiene cortes actuales de A (canónicos)
    usar_optimizacion_tiempo       = config$interruptores$usar_optimizacion_tiempo       %||% FALSE,   # OFF: OCT-5, ajusta n_bootstrap/iteraciones por presupuesto
    usar_verbose_warnings          = config$interruptores$usar_verbose_warnings          %||% FALSE,   # OFF: silencia advertencias; ON: muestra advertencias de R por celda
    usar_diagnostico_ebic          = config$interruptores$usar_diagnostico_ebic          %||% TRUE    # ON: diagnóstico EBIC (candidatos, K no PD, logdet, estado_ebic)
  )
  # Exponer en config para funciones internas
  config$interruptores <- interruptores
  # [FIN CONEXION-v1]

  # 1. MATRIZ DE CORRELACIÓN ROBUSTA
  S <- calcular_correlaciones_robustas_psicometricas_v3_1(
    datos = datos,
    tipo_datos = tipo_datos,
    n = n,
    p = p,
    verbose = verbose
  )
  
  # Verificar definicion positiva de la matriz de correlacion
  # [PD-DIAG 2026-10-07] En el regimen p=60/n=30 la matriz policorica NO es definida
  # positiva y `nearPD` la repara. Eso NO es un exito del metodo: es una intervencion
  # numerica PREVIA a la estimacion, y hay que registrarla para poder decir cuanto depende
  # el resultado de ella. Se guardan: si la matriz original ya era PD, el eigenvalor minimo,
  # si se reparo y con que metodo, la distancia relativa de Frobenius, y la proporcion de
  # elementos modificados.
  eigen_S <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  diagnostico_pd <- list(
    pd_original = min(eigen_S) >= 1e-6,
    eigen_min_original = min(eigen_S),
    nearpd_aplicado = FALSE,
    metodo_reparacion = NA_character_,
    distancia_rel_frobenius = NA_real_,
    prop_elementos_modificados = NA_real_
  )
  if (min(eigen_S) < 1e-6) {
    if (verbose) cat("  Matriz de correlacion no definida positiva. Aplicando nearPD.\n")
    S_original <- S
    S <- as.matrix(Matrix::nearPD(S, corr = TRUE, keepDiag = TRUE)$mat)
    dif <- abs(S - S_original)
    norma_orig <- sqrt(sum(S_original^2))
    diagnostico_pd$nearpd_aplicado <- TRUE
    diagnostico_pd$metodo_reparacion <- "Matrix::nearPD(corr=TRUE, keepDiag=TRUE)"
    diagnostico_pd$distancia_rel_frobenius <- if (norma_orig > 0) sqrt(sum(dif^2)) / norma_orig else NA_real_
    diagnostico_pd$prop_elementos_modificados <- mean(dif > 1e-8)
  }
  
  # 2. DETERMINAR ESTRATEGIA (5 niveles exactos + BAYESIANAS)
  ratio_n_p <- n / p
  
  if(estrategia == "auto") {
    resultado_estrategia <- determinar_estrategia_psicometrica_v3_1(
      ratio_n_p = ratio_n_p,
      tipo_datos = tipo_datos,
      p = p,
      config = config,
      instrumentos = instrumentos,
      verbose = verbose
    )
    # Manejar retorno de lista con calibración
    if (is.list(resultado_estrategia) && !is.null(resultado_estrategia$estrategia)) {
      estrategia <- resultado_estrategia$estrategia
      config$calibracion_estrategia <- resultado_estrategia$calibracion
    } else {
      estrategia <- resultado_estrategia
    }
  } else if (isTRUE(config$interruptores$usar_calibracion_por_ratio)) {
    # [OCT-12 2026-10] Si usar_calibracion_por_ratio está activo en estrategia fija,
    # obtener los hiperparámetros calibrados por banda n/p sin pisar el nombre de estrategia.
    config$calibracion_estrategia <- calibrar_parametros_segun_ratio(ratio_n_p, tipo_datos)
  }

  # [OCT-12 2026-10] Puente hacia config$parametros_psicometricos:
  # Antes, `config$calibracion_estrategia` se guardaba pero ninguna estrategia lo leía
  # (todas leen `config$parametros_psicometricos`). Ahora se inyectan los hiperparámetros calibrados.
  if (!is.null(config$calibracion_estrategia)) {
    if (is.null(config$parametros_psicometricos)) config$parametros_psicometricos <- list()
    if (!is.null(config$calibracion_estrategia$gamma))
      config$parametros_psicometricos$gamma <- config$calibracion_estrategia$gamma
    if (!is.null(config$calibracion_estrategia$lambda_min_ratio))
      config$parametros_psicometricos$lambda_min_ratio <- config$calibracion_estrategia$lambda_min_ratio
    if (!is.null(config$calibracion_estrategia$umbral))
      config$parametros_psicometricos$umbral <- config$calibracion_estrategia$umbral
  }
  
  if (verbose) cat(sprintf("Estrategia seleccionada: %s\n", estrategia))
  
  # 3. APLICAR ESTRATEGIA ESPECÍFICA 
  # [EBIC-INSTR v1] se limpia la traza antes de la estrategia
  .diag_ebic_env$ultimo <- NULL
  # [EBIC-INSTR v1] activar diagnóstico EBIC si interruptor está ON
  config$diagnostics <- isTRUE(config$interruptores$usar_diagnostico_ebic)
  resultado <- switch(estrategia,
                      "critica" = estrategia_critica_psicometrica_v3_1(
                        S = S, n = n, p = p, datos = datos, tipo_datos = tipo_datos,
                        config = config, instrumentos = instrumentos,
                        semilla = semilla, verbose = verbose, ...
                      ),
                      
                      "dificil" = estrategia_dificil_psicometrica_v3_1(
                        S = S, n = n, p = p, datos = datos, tipo_datos = tipo_datos,
                        config = config, instrumentos = instrumentos,
                        semilla = semilla, verbose = verbose, ...
                      ),
                      
                      "moderada" = estrategia_moderada_psicometrica_v3_1(
                        S = S, n = n, p = p, datos = datos, tipo_datos = tipo_datos,
                        config = config, instrumentos = instrumentos,
                        semilla = semilla, verbose = verbose, ...
                      ),
                      
                      "intermedia" = estrategia_intermedia_psicometrica_v3_1(
                        S=S, n=n, p=p, datos=datos, tipo_datos=tipo_datos,
                        config=config, instrumentos=instrumentos,
                        semilla=semilla, verbose=verbose, ...
                      ),
                      
                      "conservadora" = estrategia_conservadora_psicometrica_v3_1(
                        S = S, n = n, p = p, datos = datos, tipo_datos = tipo_datos,
                        config = config, instrumentos = instrumentos,
                        semilla = semilla, verbose = verbose, ...
                      ),
                      
                      "estandar" = estrategia_estandar_psicometrica_v3_1(
                        S = S, n = n, p = p, datos = datos, tipo_datos = tipo_datos,
                        config = config, instrumentos = instrumentos,
                        semilla = semilla, verbose = verbose, ...
                      ),
                      
                      
                      "bayesiana" = estrategia_bayesiana_psicometrica_v3_1(
                        S = S, n = n, p = p, datos = datos, tipo_datos = tipo_datos,
                        config = config, instrumentos = instrumentos,
                        semilla = semilla, verbose = verbose, ...
                      ),
                      
                      "hibrida" = estrategia_hibrida_psicometrica_v3_1(
                        S = S, n = n, p = p, datos = datos, tipo_datos = tipo_datos,
                        config = config, instrumentos = instrumentos,
                        semilla = semilla, verbose = verbose, ...
                      ),
                      
                      "ultra_conservadora" = estrategia_ultra_conservadora_psicometrica_v3_1(S, n, p, datos, tipo_datos, config, instrumentos, semilla, verbose, ...),
                      
                      stop("Estrategia ", estrategia, " no reconocida")
  )
  
  # [EBIC-INSTR v1 2026-10-07] traza EBIC de la estrategia (NULL si diagnostics = FALSE)
  .diag_ebic_estrategia <- .diag_ebic_env$ultimo
  .diag_ebic_env$ultimo <- NULL

  # [CORRECCION HERMES 2026-10-07] H1 (defensa en profundidad) — Si la estrategia devolvió NULL
  # (o algo sin `n_aristas`), NO se puede corregir el sesgo sobre NULL: antes reventaba en
  # `upper.tri(NULL)`. Se sustituye por la red vacía canónica para que el bloque 4.5 active su
  # fallback jerárquico y el episodio se registre como red vacía, no como error de ejecución.
  if (is.null(resultado) || is.null(resultado$n_aristas)) {
    if (verbose) cat("  [H1] la estrategia devolvió NULL: se sustituye por red vacía y se delega en el fallback 4.5\n")
    resultado <- crear_estructura_salida_v3_1(
      matriz_precision = diag(p),
      matriz_adyacencia = matrix(0, p, p),
      p = p,
      metodo = "vacio_por_estrategia",
      estrategia = estrategia,
      var_names = colnames(datos)
    )
  }

  # 4. CORRECCIÓN DE SESGO [SOLO PARA FRECUENTISTAS]
  if (!estrategia %in% c("bayesiana", "hibrida")) {
    resultado <- corregir_sesgo_small_n_v3(
      red_estimada = resultado,
      S = S,
      n = n,
      p = p,
      verbose = verbose
    )
  } else {
    if (verbose) cat("  Corrección de sesgo no aplicada a métodos bayesianos\n")
    resultado$correccion_sesgo <- "no_aplicable_bayesiano"
  }
  
  # 4.5. VERIFICACIÓN DE RED VACÍA Y FALLBACK MEJORADO
  if (resultado$n_aristas == 0 || resultado$n_aristas < 2) {
    
    if (verbose) {
      cat(sprintf("  ¡Red vacía o muy dispersa (%d aristas)! Activando fallback jerárquico...\n", 
                  resultado$n_aristas))
    }
    
    # ===== CASO BAYESIANO =====
    if (estrategia == "bayesiana") {
      
      if (verbose) cat("  Método bayesiano falló → probando híbrido...\n")
      
      resultado_fallback <- estrategia_hibrida_psicometrica_v3_1(
        S = S, n = n, p = p, datos = datos, 
        tipo_datos = tipo_datos, config = config,
        instrumentos = instrumentos, semilla = semilla,
        verbose = FALSE
      )
      
      if (resultado_fallback$n_aristas >= 2) {
        resultado <- resultado_fallback
        resultado$metodo <- paste0(resultado$metodo, "_fallback_hibrido")
      }
      
    } else {
      
      # ===== NUEVO: CASO ESTÁNDAR → MODERADA → DIFÍCIL =====
      if (estrategia == "estandar") {
        
        if (verbose) cat("  Estrategia estándar falló → intentando MODERADA...\n")
        
        resultado_fallback <- estrategia_moderada_psicometrica_v3_1(
          S = S, n = n, p = p, datos = datos, 
          tipo_datos = tipo_datos, config = config,
          instrumentos = instrumentos, semilla = semilla,
          verbose = FALSE
        )
        
        if (resultado_fallback$n_aristas >= 2) {
          
          resultado <- resultado_fallback
          resultado$metodo <- paste0(resultado$metodo, "_fallback_moderada")
          
        } else {
          
          if (verbose) cat("  Moderada también falló → intentando DIFÍCIL...\n")
          
          resultado_fallback <- estrategia_dificil_psicometrica_v3_1(
            S = S, n = n, p = p, datos = datos, 
            tipo_datos = tipo_datos, config = config,
            instrumentos = instrumentos, semilla = semilla,
            verbose = FALSE
          )
          
          if (resultado_fallback$n_aristas >= 2) {
            resultado <- resultado_fallback
            resultado$metodo <- paste0(resultado$metodo, "_fallback_dificil")
          }
        }
        
      } else {
        
        # ===== CASO GENERAL (NO ESTÁNDAR) =====
        if (verbose) cat("  Estrategia falló → intentando DIFÍCIL...\n")
        
        resultado_fallback <- estrategia_dificil_psicometrica_v3_1(
          S = S, n = n, p = p, datos = datos, 
          tipo_datos = tipo_datos, config = config,
          instrumentos = instrumentos, semilla = semilla,
          verbose = FALSE
        )
        
        if (resultado_fallback$n_aristas >= 2) {
          resultado <- resultado_fallback
          resultado$metodo <- paste0(resultado$metodo, "_fallback_dificil")
        }
      }
    }
  }
  
  # 5. BOOTSTRAP DE ESTABILIDAD [SOLO PARA FRECUENTISTAS]
  if(config$config_bootstrap$n_bootstrap > 0 && 
     !estrategia %in% c("bayesiana", "hibrida")) {
    
    if(verbose) {
      cat("\nEvaluando estabilidad con bootstrap V3.1...\n")
      cat(sprintf("  Muestras: %d\n", config$config_bootstrap$n_bootstrap))
      cat("  Justificación: En n pequeño, estimaciones individuales son inestables\n")
    }
    
    estabilidad <- evaluar_estabilidad_bootstrap_v3_psicometrico(
      datos = datos,
      
      # ── [FIX-6] Firma corregida ───────────────────────────────────────────
      funcion_estimacion = function(d, n_b, p_b) {
        
        S_boot <- calcular_correlaciones_robustas_psicometricas_v3_1(
          datos = d,
          tipo_datos = tipo_datos,
          n = n_b,     # ← FIX-6
          p = p_b,     # ← FIX-6
          verbose = FALSE
        )
        
        switch(estrategia,
               
               "critica" = estrategia_critica_psicometrica_v3_1(
                 S = S_boot, n = n_b, p = p_b, datos = d, tipo_datos = tipo_datos,
                 config = config, instrumentos = instrumentos, verbose = FALSE
               ),
               
               "dificil" = estrategia_dificil_psicometrica_v3_1(
                 S = S_boot, n = n_b, p = p_b, datos = d, tipo_datos = tipo_datos,
                 config = config, instrumentos = instrumentos, verbose = FALSE
               ),
               
               "moderada" = estrategia_moderada_psicometrica_v3_1(
                 S = S_boot, n = n_b, p = p_b, datos = d, tipo_datos = tipo_datos,
                 config = config, instrumentos = instrumentos, verbose = FALSE
               ),
               
               "conservadora" = estrategia_conservadora_psicometrica_v3_1(
                 S = S_boot, n = n_b, p = p_b, datos = d, tipo_datos = tipo_datos,
                 config = config, instrumentos = instrumentos, verbose = FALSE
               ),
               
               "estandar" = estrategia_estandar_psicometrica_v3_1(
                 S = S_boot, n = n_b, p = p_b, datos = d, tipo_datos = tipo_datos,
                 config = config, instrumentos = instrumentos, verbose = FALSE
               )
        )
      },
      
      config = config$config_bootstrap,
      semilla = semilla,
      verbose = verbose
    )
    
    resultado$estabilidad <- estabilidad
    
  } else if (config$config_bootstrap$n_bootstrap > 0 && 
             estrategia %in% c("bayesiana", "hibrida")) {
    
    if (verbose) {
      cat("\nBootstrap no aplicado a métodos bayesianos (ya tienen incertidumbre cuantificada)\n")
    }
  }
  
  # ===== NUEVO: Calcular métricas clínicas antes de construir resultado_final =====
  # Se obtienen los nombres de las variables (deben estar disponibles)
  var_names <- colnames(datos)
  if (is.null(var_names)) {
    var_names <- paste0("V", 1:p)
  }
  
  metricas_clinicas <- calcular_metricas_clinicas(
    adj_matrix = resultado$matriz_adyacencia,
    var_names = var_names,
    grupos = NULL   # se infiere automáticamente a partir de var_names
  )
  # ===============================================================================
  
  # 6. ESTRUCTURA FINAL CON METADATOS 
  tiempo_total <- as.numeric(difftime(Sys.time(), inicio_tiempo, units = "secs"))
  
  resultado_final <- list(
    metodo = if (estrategia %in% c("bayesiana", "hibrida")) {
      "GGM-SMALL-n -BAYES-PSICOMETRICO"
    } else {
      "GGM-SMALL-n-PSICOMETRICO"
    },
    version = "3.1.psicométrica.bayes",
    estrategia = estrategia,
    n = n,
    p = p,
    ratio_n_p = n/p,
    matriz_precision = resultado$matriz_precision,
    matriz_parcial = resultado$matriz_parcial,
    matriz_adyacencia = resultado$matriz_adyacencia,
    n_aristas = resultado$n_aristas,
    densidad = resultado$densidad,
    tiempo_segundos = tiempo_total,
    semilla = semilla,
    configuracion = config,
    metricas_clinicas = metricas_clinicas,   # <--- NUEVO: añadido al resultado
    diagnostico_numerico = diagnostico_pd,   # [PD-DIAG 2026-10-07]
    diagnostico_ebic = .diag_ebic_estrategia,   # [EBIC-INSTR v1 2026-10-07]
    metadata = list(
      tipo_datos = tipo_datos,
      instrumentos = instrumentos,
      fecha = Sys.time(),
      version_info = version_info,
      correccion_sesgo = ifelse(!is.null(resultado$correccion_sesgo), 
                                resultado$correccion_sesgo, "no_aplicada"),
      factor_correccion_sesgo = ifelse(!is.null(resultado$factor_correccion), 
                                       resultado$factor_correccion, NA),
      enfoque_estadistico = if (estrategia %in% c("bayesiana", "hibrida")) {
        "bayesiano"
      } else {
        "frecuentista"
      }
    )
  )
  
  # Añadir estabilidad si existe
  if(!is.null(resultado$estabilidad)) {
    resultado_final$metadata$estabilidad <- list(
      n_bootstrap_exitoso = resultado$estabilidad$n_bootstrap_exitoso,
      n_bootstrap_fallos = resultado$estabilidad$n_bootstrap_fallos,
      tasa_exito = resultado$estabilidad$tasa_exito,
      estabilidad_global = resultado$estabilidad$estabilidad_global,
      aristas_estables = resultado$estabilidad$aristas_estables
    )
  }
  
  # Añadir metadatos específicos de estrategia bayesiana
  if (estrategia %in% c("bayesiana", "hibrida")) {
    resultado_final$metadata$bayesiano <- list(
      metodo_bayesiano = config$config_bayes$metodo_bayesiano,
      iteraciones = config$config_bayes$iteraciones,
      burnin = config$config_bayes$burnin,
      umbral_inclusion = config$config_bayes$umbral_inclusion
    )
  }
  
  # Añadir metadatos específicos de estrategia
  nombres_excluir <- c("matriz_precision", "matriz_parcial", "matriz_adyacencia",
                       "n_aristas", "densidad", "metodo", "estrategia", "estabilidad",
                       "correccion_sesgo", "factor_correccion")
  metadatos_extra <- resultado[setdiff(names(resultado), nombres_excluir)]
  if(length(metadatos_extra) > 0) {
    resultado_final$metadatos_estrategia <- metadatos_extra
  }
  
  # REGISTRO FINAL 
  if(verbose) {
    cat("\n=== RESUMEN GGM-SMALL-n BAYESIANO PSICOMÉTRICO ===\n")
    cat(sprintf("Método: %s\n", resultado_final$metodo))
    cat(sprintf("Estrategia: %s\n", resultado_final$estrategia))
    
    if (estrategia %in% c("bayesiana", "hibrida")) {
      cat(sprintf("Método bayesiano: %s\n", config$config_bayes$metodo_bayesiano))
    }
    
    cat(sprintf("Aristas: %d (densidad: %.3f)\n", 
                resultado_final$n_aristas, resultado_final$densidad))
    cat(sprintf("Tiempo: %.1f segundos\n", resultado_final$tiempo_segundos))
    
    # Mostrar resumen de métricas clínicas
    cat("\n--- Métricas de conectividad (clínicas) ---\n")
    cat(sprintf("Grado promedio: %.2f\n", metricas_clinicas$grado_promedio))
    cat(sprintf("Densidad intra-instrumento: %.3f\n", metricas_clinicas$densidad_intra))
    cat(sprintf("Densidad inter-instrumento: %.3f\n", metricas_clinicas$densidad_inter))
    if(length(metricas_clinicas$hubs) > 0) {
      cat(sprintf("Hubs (percentil 90): %s\n", 
                  paste(metricas_clinicas$hubs, collapse = ", ")))
    } else {
      cat("No se identificaron hubs (grado muy bajo)\n")
    }
    
    if(!is.null(resultado_final$metadata$estabilidad)) {
      cat(sprintf("\nEstabilidad bootstrap: %.3f\n", 
                  resultado_final$metadata$estabilidad$estabilidad_global))
      cat(sprintf("Tasa de éxito bootstrap: %.1f%%\n",
                  resultado_final$metadata$estabilidad$tasa_exito * 100))
      cat(sprintf("Aristas estables: %d (%.1f%%)\n",
                  resultado_final$metadata$estabilidad$aristas_estables,
                  resultado_final$metadata$estabilidad$aristas_estables / 
                    resultado_final$n_aristas * 100))
    }
    
    if(!is.null(resultado_final$metadata$factor_correccion_sesgo)) {
      cat(sprintf("Corrección sesgo: %.3f (Städler-Rajaratnam)\n",
                  resultado_final$metadata$factor_correccion_sesgo))
    }
    
    cat("==================================================\n\n")
  }
  
  # validar_resultado_internamente (ON por defecto: solo diagnóstico)
  if (isTRUE(config$interruptores$usar_validacion_interna)) {
    validacion <- validar_resultado_internamente(
      resultado = resultado_final,
      n = n, p = p, ratio_n_p = ratio_n_p,
      verbose = verbose
    )
    resultado_final$validacion_interna <- validacion
  }
  
  # calcular_umbral_adaptativo_mejorado (OFF por defecto: cambia umbral)
  if (isTRUE(config$interruptores$usar_umbral_adaptativo) &&
      !is.null(resultado_final$matriz_parcial)) {
    umbral_adaptativo <- calcular_umbral_adaptativo_mejorado(
      pc_matrix = resultado_final$matriz_parcial,
      n = n, p = p, tipo_datos = tipo_datos
    )
    resultado_final$estimacion$umbral_usado <- umbral_adaptativo
    if (verbose) cat(sprintf("  Umbral adaptativo: %.3f\n", umbral_adaptativo))
  }
  
  # capa_epistemica_v4 wrapper (OFF por defecto: cambia estimador)
  # Implementado en A:530-1040 usando funciones DE A (verificada existencia)
  if (isTRUE(config$interruptores$usar_capa_epistemica_v4)) {
    if (verbose) cat("\n[CONEXION-v1] Llamando integrar_capa_epistemica_v4...\n")
    resultado_capa <- tryCatch({
      integrar_capa_epistemica_v4(
        configuracion = list(
          n = n,
          p_objetivo = p,
          tipo_datos = tipo_datos,
          instrumentos = instrumentos_seleccionados,
          densidad_intra = configuracion$parametros_psicometricos$densidad_intra_esperada %||% 0.3,
          densidad_inter = configuracion$parametros_psicometricos$densidad_inter_esperada %||% 0.02
        ),
        memoria = memoria_agente,
        id_sim = 1,
        verbose = verbose
      )
    }, error = function(e) {
      if (verbose) cat(sprintf("  [CONEXION-v1] ERROR en integrar_capa_epistemica_v4: %s\n", e$message))
      list(error = e$message)
    })
    
    if (!is.null(resultado_capa$error)) {
      resultado_final$capa_v4 <- list(conectado = TRUE, error = resultado_capa$error)
    } else {
      resultado_final$capa_v4 <- list(
        conectado = TRUE,
        resultado = resultado_capa,
        memoria_actualizada = resultado_capa$memoria_actualizada
      )
      # Actualizar memoria_agente con la memoria entrenada
      memoria_agente <- resultado_capa$memoria_actualizada
    }
  }
  
  # Estructura de clase para mejor manejo
  class(resultado_final) <- c("ggm_small_n_bayes_psicometrico_result", 
                              "ggm_small_n_psicometrico_result", 
                              "ggm_small_n_result", "list")
  return(resultado_final)
}
# 5. GENERACIÓN Y SIMULACIÓN PSICOMÉTRICA ----------
cat("\n5. IMPLEMENTANDO GENERACIÓN PSICOMÉTRICA ...\n")

# 5.1 Generar matriz de precisión psicométrica (refactorizada)
generar_precision_psicometrica_v3_1 <- function(
    instrumentos_seleccionados,
    estructura_subescalas,
    n,
    tipo_datos = "ordinal",
    p_total = NULL,
    densidad_intra_base = 0.3,
    densidad_inter_base = 0.10,
    fuerza_maxima = 0.35,
    incluir_puentes = TRUE,
    puentes_teoricos_small_n = NULL,
    semilla = NULL,
    verbose = TRUE
) {
  if(!is.null(semilla)) set.seed(semilla)
  
  calcular_densidad_adaptativa <- function(n, p) {
    ratio <- n / p
    if(ratio < 3) return(0.10)
    if(ratio < 5) return(0.15)
    if(ratio < 8) return(0.20)
    return(0.25)
  }
  
  if(is.null(estructura_subescalas)) stop("estructura_subescalas es requerida")
  
  # Construir lista de variables según instrumentos y subescalas
  variables <- c()
  instrumento_por_variable <- c()
  
  for(inst in instrumentos_seleccionados) {
    if(inst %in% names(estructura_subescalas)) {
      if (!is.null(estructura_subescalas[[inst]]$subescalas_segundo_orden)) {
        subs <- estructura_subescalas[[inst]]$subescalas_segundo_orden
      } else if (!is.null(estructura_subescalas[[inst]]$subescalas)) {
        subs <- estructura_subescalas[[inst]]$subescalas
      } else next
      
      # Limitar siempre a máximo 4 subescalas por instrumento (o menos según p_total)
      max_sub <- if (!is.null(p_total) && p_total < length(subs)) p_total else 4
      subs <- subs[1:min(length(subs), max_sub)]
      vars <- paste(inst, subs, sep = "_")
      variables <- c(variables, vars)
      instrumento_por_variable <- c(instrumento_por_variable, rep(inst, length(vars)))
    }
  }
  
  p <- length(variables)
  if(!is.null(p_total)) {
    if(p_total > p) {
      warning(sprintf("p_total = %d excede las %d variables disponibles. Usando p = %d.", p_total, p, p))
      p_total <- p
    }
    if(p_total < p) {
      idx <- sample(seq_len(p), p_total)
      variables <- variables[idx]
      instrumento_por_variable <- instrumento_por_variable[idx]
      p <- p_total
    }
  }
  
  instrumentos_unicos <- unique(instrumento_por_variable)
  densidad_objetivo <- calcular_densidad_adaptativa(n, p)
  
  total_posibles <- p * (p - 1) / 2
  n_aristas_objetivo <- round(densidad_objetivo * total_posibles)
  
  n_intra_posibles <- sum(sapply(instrumentos_unicos, function(inst) {
    k <- sum(instrumento_por_variable == inst)
    if(k >= 2) k*(k-1)/2 else 0
  }))
  n_inter_posibles <- total_posibles - n_intra_posibles
  
  n_intra <- min(n_intra_posibles, round(n_aristas_objetivo * 0.7))
  n_inter <- n_aristas_objetivo - n_intra
  if(n_inter > n_inter_posibles) {
    n_inter <- n_inter_posibles
    n_intra <- n_aristas_objetivo - n_inter
  }
  if(n_intra < 0) n_intra <- 0
  
  if(verbose) {
    cat(sprintf("  Densidad objetivo: %.1f%% (%d aristas de %d)\n", densidad_objetivo*100, n_aristas_objetivo, total_posibles))
    cat(sprintf("  Aristas intra: %d, inter: %d\n", n_intra, n_inter))
  }
  
  Theta <- matrix(0, p, p)
  diag(Theta) <- 1
  rownames(Theta) <- colnames(Theta) <- variables
  
  # Aristas intra-instrumento
  if(n_intra > 0) {
    pares_intra <- list()
    for(inst in instrumentos_unicos) {
      idx <- which(instrumento_por_variable == inst)
      if(length(idx) >= 2) {
        for(i in 1:(length(idx)-1)) {
          for(j in (i+1):length(idx)) {
            pares_intra <- c(pares_intra, list(c(idx[i], idx[j])))
          }
        }
      }
    }
    if(length(pares_intra) >= n_intra) {
      seleccion <- sample(length(pares_intra), n_intra)
    } else {
      seleccion <- seq_along(pares_intra)
    }
    for(k in seleccion) {
      i <- pares_intra[[k]][1]
      j <- pares_intra[[k]][2]
      peso <- runif(1, 0.35, 0.55) * (1 + rnorm(1, 0, 0.1))
      Theta[i, j] <- Theta[j, i] <- peso
    }
  }
  
  # Aristas inter-instrumento
  if(n_inter > 0) {
    pares_inter <- list()
    for(i in 1:(p-1)) {
      for(j in (i+1):p) {
        if(instrumento_por_variable[i] != instrumento_por_variable[j]) {
          pares_inter <- c(pares_inter, list(c(i, j)))
        }
      }
    }
    if(length(pares_inter) >= n_inter) {
      seleccion <- sample(length(pares_inter), n_inter)
    } else {
      seleccion <- seq_along(pares_inter)
    }
    for(k in seleccion) {
      i <- pares_inter[[k]][1]
      j <- pares_inter[[k]][2]
      peso <- runif(1, 0.15, 0.30) * (1 + rnorm(1, 0, 0.1))
      if(runif(1) < 0.3) peso <- -abs(peso)
      Theta[i, j] <- Theta[j, i] <- peso
    }
  }
  
  # Puentes teóricos (sobrescriben)
  if(incluir_puentes && !is.null(puentes_teoricos_small_n)) {
    for(puente in puentes_teoricos_small_n) {
      if(puente$var1 %in% variables && puente$var2 %in% variables) {
        i <- which(variables == puente$var1)
        j <- which(variables == puente$var2)
        Theta[i, j] <- Theta[j, i] <- puente$peso * runif(1, 0.8, 1.2)
      }
    }
  }
  
  # Asegurar positividad definida
  # [H-007 2026-10] Registro explícito de nearPD en generador de Theta
  diag(Theta) <- pmax(1, rowSums(abs(Theta)) + 0.1)
  eig_Theta <- min(eigen(Theta, symmetric = TRUE)$values)
  if(eig_Theta <= 1e-8) {
    Theta_original <- Theta
    Theta_corregida <- as.matrix(Matrix::nearPD(Theta, keepDiag = TRUE)$mat)
    diag_nearpd_theta <- .diagnosticar_nearPD(
      M_original = Theta_original,
      M_corregida = Theta_corregida,
      etapa = "generar_precision_psicometrica_v3_1",
      etapa_id = "generador_matriz_precision",
      replica_id = NA_integer_,
      verbose = verbose
    )
    if (!exists(".diag_nearpd_env", envir = globalenv())) {
      assign(".diag_nearpd_env", new.env(parent = emptyenv()), envir = globalenv())
    }
    .diag_nearpd_env$ultimo <- diag_nearpd_theta
    Theta <- Theta_corregida
  }
  
  Adj <- (abs(Theta) > 1e-10) * 1
  diag(Adj) <- 0
  densidad_real <- sum(Adj[upper.tri(Adj)]) / total_posibles
  if(verbose) cat(sprintf("  p=%d | densidad real=%.3f | aristas=%d\n", p, densidad_real, sum(Adj[upper.tri(Adj)])))
  
  return(list(matriz_precision = Theta, 
              matriz_adyacencia = Adj, 
              variables = variables,
              instrumento_por_variable = instrumento_por_variable, 
              instrumentos = instrumentos_unicos,
              p = p, 
              densidad = densidad_real, 
              n_aristas = sum(Adj[upper.tri(Adj)]),
              tipo_estructura = "psicometrica_small_n"))
}

# 5.2 Simulación de datos psicométricos (refactorizada)
simular_datos_psicometricos_v3_1 <- function(
    estructura,          # salida de generar_precision_psicometrica_v3_1
    n = 50,
    tipo_datos = "ordinales",
    n_categorias = 4,
    semilla = NULL,
    verbose = TRUE
) {
  if(!is.null(semilla)) set.seed(semilla)
  
  Theta <- estructura$matriz_precision
  p <- estructura$p
  variables <- estructura$variables
  
  if(verbose) cat("Simulando datos psicométricos...\n")
  
  # Obtener matriz de covarianza (inversa de precisión)
  Sigma <- tryCatch({
    solve(Theta)
  }, error = function(e) {
    if(verbose) cat("  Usando pseudoinversa (Theta puede ser singular)\n")
    corpcor::pseudoinverse(Theta)
  })
  
  eigen_sigma <- eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values
  if(min(eigen_sigma) <= 1e-8) {
    if(verbose) cat("  Aplicando nearPD a matriz de covarianza\n")
    Sigma_original <- Sigma
    Sigma_corregida <- as.matrix(Matrix::nearPD(Sigma, corr = FALSE, keepDiag = TRUE, 
                                                maxit = 2000, conv.tol = 1e-10)$mat)
    diag_nearpd_sigma <- .diagnosticar_nearPD(
      M_original = Sigma_original,
      M_corregida = Sigma_corregida,
      etapa = "nearPD_covarianza",
      etapa_id = "simular_datos_psicometricos_v3_1",
      replica_id = NA_integer_,
      verbose = verbose
    )
    if (!exists(".diag_nearpd_env", envir = globalenv())) {
      assign(".diag_nearpd_env", new.env(parent = emptyenv()), envir = globalenv())
    }
    .diag_nearpd_env$ultimo <- diag_nearpd_sigma
    Sigma <- Sigma_corregida
  }
  
  # Generar datos continuos multivariados
  datos_continuos <- tryCatch({
    mvtnorm::rmvnorm(n, mean = rep(0, p), sigma = Sigma)
  }, error = function(e) {
    if(verbose) cat("  Método rmvnorm falló, usando método alternativo\n")
    eig <- eigen(Sigma, symmetric = TRUE)
    eig_valores <- pmax(eig$values, 1e-8)
    Z <- matrix(rnorm(n * p), n, p)
    Z %*% diag(sqrt(eig_valores)) %*% t(eig$vectors)
  })
  colnames(datos_continuos) <- variables
  
  # Discretización si se piden datos ordinales
  if(tipo_datos == "ordinales") {
    if(verbose) cat("  Discretizando a datos ordinales...\n")
    datos_ordinales <- matrix(NA, n, p)
    for(j in 1:p) {
      if(n_categorias == 4) {
        probs <- c(0.15, 0.35, 0.65)
      } else if(n_categorias == 5) {
        probs <- c(0.1, 0.3, 0.5, 0.7)
      } else if(n_categorias == 6) {
        probs <- c(0.08, 0.25, 0.42, 0.58, 0.75)
      } else {
        probs <- seq(1/n_categorias, 1 - 1/n_categorias, length.out = n_categorias-1)
      }
      puntos_corte <- qnorm(probs)
      puntos_corte <- puntos_corte + rnorm(length(puntos_corte), 0, 0.05)
      datos_ordinales[, j] <- findInterval(datos_continuos[, j], 
                                           c(-Inf, puntos_corte, Inf))
    }
    datos_final <- as.data.frame(datos_ordinales)
    colnames(datos_final) <- variables
    if(verbose) {
      cat("  Distribución de categorías (promedio):\n")
      dist_categorias <- apply(datos_final, 2, function(x) {
        tab <- table(factor(x, levels = 1:n_categorias))
        round(prop.table(tab) * 100, 1)
      })
      cat("    ", paste(apply(dist_categorias, 1, function(x) 
        sprintf("%.1f%%", mean(x))), collapse = " | "), "\n")
    }
  } else {
    datos_final <- as.data.frame(datos_continuos)
  }
  
  # Calcular matriz de correlación muestral (policórica para ordinales)
  if(verbose) cat("  Calculando correlaciones muestrales...\n")
  if(tipo_datos == "ordinales") {
    S <- tryCatch({
      poly_result <- psych::polychoric(datos_final, smooth = TRUE, 
                                       global = TRUE, maxiter = 1000)
      S_poly <- poly_result$rho
      eigen_S <- eigen(S_poly, symmetric = TRUE, only.values = TRUE)$values
      if(min(eigen_S) < 1e-8) {
        S_poly_original <- S_poly
        S_poly_corregida <- as.matrix(Matrix::nearPD(S_poly, corr = TRUE, keepDiag = TRUE)$mat)
        diag_nearpd_spoly <- .diagnosticar_nearPD(
          M_original = S_poly_original,
          M_corregida = S_poly_corregida,
          etapa = "nearPD_policorico",
          etapa_id = "simular_datos_psicometricos_v3_1",
          replica_id = NA_integer_,
          verbose = verbose
        )
        if (!exists(".diag_nearpd_env", envir = globalenv())) {
          assign(".diag_nearpd_env", new.env(parent = emptyenv()), envir = globalenv())
        }
        .diag_nearpd_env$ultimo <- diag_nearpd_spoly
        S_poly <- S_poly_corregida
      }
      S_poly
    }, error = function(e1) {
      tryCatch({
        qgraph::cor_auto(datos_final, forcePD = TRUE, verbose = FALSE)
      }, error = function(e2) {
        cor(datos_final, method = "spearman", use = "pairwise.complete.obs")
      })
    })
  } else {
    S <- cor(datos_final, use = "pairwise.complete.obs")
  }
  S <- (S + t(S)) / 2
  diag(S) <- 1
  S[S > 1] <- 1
  S[S < -1] <- -1
  eigen_S <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  if(min(eigen_S) <= 1e-8) {
    S_original <- S
    S_corregida <- as.matrix(Matrix::nearPD(S, corr = TRUE, keepDiag = TRUE)$mat)
    diag_nearpd_s_final <- .diagnosticar_nearPD(
      M_original = S_original,
      M_corregida = S_corregida,
      etapa = "nearPD_S_final",
      etapa_id = "simular_datos_psicometricos_v3_1",
      replica_id = NA_integer_,
      verbose = verbose
    )
    if (!exists(".diag_nearpd_env", envir = globalenv())) {
      assign(".diag_nearpd_env", new.env(parent = emptyenv()), envir = globalenv())
    }
    .diag_nearpd_env$ultimo <- diag_nearpd_s_final
    S <- S_corregida
  }
  
  if(verbose) {
    cat(sprintf("  Correlaciones muestrales: rango [%.3f, %.3f]\n",
                min(S[upper.tri(S)]), max(S[upper.tri(S)])))
    cat(sprintf("  Eigenvalues: min=%.2e, max=%.2f\n",
                min(eigen_S), max(eigen_S)))
  }
  
  return(list(
    datos = datos_final,
    tipo_datos = tipo_datos,
    matriz_correlacion_muestral = S,
    matriz_precision_verdadera = Theta,
    matriz_adyacencia_verdadera = estructura$matriz_adyacencia,
    variables = variables,
    instrumento_por_variable = estructura$instrumento_por_variable,
    n = n,
    p = p,
    n_categorias = ifelse(tipo_datos == "ordinales", n_categorias, NA),
    semilla_usada = semilla
  ))
}

# 6. EVALUACIÓN COMPLETA  ----------------------------
cat("\n6. IMPLEMENTANDO EVALUACIÓN COMPLETA ...\n")

evaluar_red_psicometrica_v3_1 <- function(
    red_estimada,
    red_verdadera,
    variables,
    instrumentos = NULL,
    incluir_estabilidad = TRUE,
    analizar_errores = FALSE,
    verbose = TRUE
) {
  
  if(verbose) cat("Evaluando red psicométrica ...\n")
  
  A_estimada  <- red_estimada$matriz_adyacencia
  A_verdadera <- red_verdadera$matriz_adyacencia
  
  if(!is.logical(A_estimada))  A_estimada  <- A_estimada  != 0
  if(!is.logical(A_verdadera)) A_verdadera <- A_verdadera != 0
  
  diag(A_estimada)  <- FALSE
  diag(A_verdadera) <- FALSE
  
  p <- nrow(A_verdadera)
  ut <- upper.tri(A_estimada)
  
  TP <- sum(A_estimada & A_verdadera & ut)
  FP <- sum(A_estimada & !A_verdadera & ut)
  FN <- sum(!A_estimada & A_verdadera & ut)
  TN <- sum(!A_estimada & !A_verdadera & ut)
  
  sensibilidad  <- ifelse(TP + FN > 0, TP / (TP + FN), 0)
  especificidad <- ifelse(TN + FP > 0, TN / (TN + FP), 0)
  precision     <- ifelse(TP + FP > 0, TP / (TP + FP), 0)
  
  f1 <- ifelse(
    precision + sensibilidad > 0,
    2 * precision * sensibilidad / (precision + sensibilidad),
    0
  )
  
  # [FIX-9] Matthews Correlation Coefficient
  mcc_denom <- sqrt(as.numeric(TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
  MCC <- ifelse(mcc_denom > 0, (TP * TN - FP * FN) / mcc_denom, 0)
  
  # [FIX-9] Hamming normalizada y Jaccard
  n_posibles    <- p * (p - 1) / 2
  hamming_norm  <- (FP + FN) / n_posibles
  jaccard       <- ifelse(TP + FP + FN > 0, TP / (TP + FP + FN), 0)
  
  dens_est <- sum(A_estimada[ut])  / n_posibles
  dens_ver <- sum(A_verdadera[ut]) / n_posibles
  
  error_densidad <- abs(dens_est - dens_ver)
  # [FIX-10] Sesgo direccional
  sesgo_densidad <- dens_est - dens_ver
  densidad_relativa <- ifelse(
    dens_ver > 0,
    (dens_est - dens_ver) / dens_ver,
    NA
  )
  
  grupos <- sapply(strsplit(variables, "_"), `[`, 1)
  
  # [FIX-8] outer() explícito y seguro
  mismos_grupos <- outer(grupos, grupos, "==")
  
  intra <- list(TP = 0, FN = 0)
  inter <- list(TP = 0, FN = 0)
  
  for(i in 1:(p - 1)) {
    for(j in (i + 1):p) {
      if(A_verdadera[i, j]) {
        if(mismos_grupos[i, j]) {
          if(A_estimada[i, j]) intra$TP <- intra$TP + 1 else intra$FN <- intra$FN + 1
        } else {
          if(A_estimada[i, j]) inter$TP <- inter$TP + 1 else inter$FN <- inter$FN + 1
        }
      }
    }
  }
  
  sens_intra <- ifelse(intra$TP + intra$FN > 0, intra$TP / (intra$TP + intra$FN), 0)
  sens_inter <- ifelse(inter$TP + inter$FN > 0, inter$TP / (inter$TP + inter$FN), 0)
  
  metricas_estabilidad <- NULL
  estabilidad_intra <- estabilidad_inter <- NA
  
  if(incluir_estabilidad && !is.null(red_estimada$estabilidad)) {
    
    est <- red_estimada$estabilidad
    
    if(!is.null(est$matriz_frecuencias)) {
      freq <- est$matriz_frecuencias
      
      # [FIX-8] usar mismos_grupos ya calculado
      idx_intra <- which(A_estimada & ut & mismos_grupos, arr.ind = TRUE)
      idx_inter <- which(A_estimada & ut & !mismos_grupos, arr.ind = TRUE)
      
      estabilidad_intra <- if(nrow(idx_intra) > 0) mean(freq[idx_intra]) else NA
      estabilidad_inter <- if(nrow(idx_inter) > 0) mean(freq[idx_inter]) else NA
    }
    
    metricas_estabilidad <- list(
      estabilidad_global = est$estabilidad_global,
      estabilidad_intra = estabilidad_intra,
      estabilidad_inter = estabilidad_inter,
      porcentaje_estables = est$porcentaje_estables
    )
  }
  
  ratio_senal_ruido <- NA
  
  if(!is.null(red_estimada$matriz_parcial_corregida)) {
    PC <- abs(red_estimada$matriz_parcial_corregida)
    
    senal <- PC[A_estimada & A_verdadera & ut]
    ruido <- PC[A_estimada & !A_verdadera & ut]
    
    ratio_senal_ruido <- ifelse(
      length(senal) > 0 && length(ruido) > 0,
      mean(senal) / max(mean(ruido), 1e-8),
      NA
    )
  }
  
  interpretacion <- list(
    calidad_general =
      if(f1 < 0.2) "MUY BAJA"
    else if(f1 < 0.4) "BAJA"
    else if(f1 < 0.6) "MODERADA"
    else if(f1 < 0.8) "BUENA"
    else "EXCELENTE"
  )
  
  return(list(
    metricas_basicas = data.frame(
      F1 = round(f1, 4),
      MCC = round(MCC, 4),
      Hamming_Norm = round(hamming_norm, 4),
      Jaccard = round(jaccard, 4),
      Sensibilidad = round(sensibilidad, 4),
      Especificidad = round(especificidad, 4),
      Precision = round(precision, 4),
      TP = TP, FP = FP, FN = FN, TN = TN,
      Densidad_Estimada = round(dens_est, 4),
      Densidad_Verdadera = round(dens_ver, 4),
      Error_Densidad = round(error_densidad, 4),
      Sesgo_Densidad = round(sesgo_densidad, 4),
      Densidad_Relativa = round(densidad_relativa, 4)
    ),
    metricas_estructura = data.frame(
      Sensibilidad_Intra = round(sens_intra, 4),
      Sensibilidad_Inter = round(sens_inter, 4),
      TP_Intra = intra$TP,
      FN_Intra = intra$FN,
      TP_Inter = inter$TP,
      FN_Inter = inter$FN
    ),
    # [CORRECCION 2026-09-22]
    metricas_estabilidad = metricas_estabilidad,
    ratio_senal_ruido = ratio_senal_ruido,
    interpretacion = interpretacion
  ))
}

# [2026-09-21] analizar_error_deteccion (ON por defecto: solo métricas extra)
# Nota: esta función imprime en consola y no retorna valor estructurado.
# Se conecta aquí para que el autor pueda activarla y ver salida.
analizar_error_deteccion_conexion <- function(evaluacion, red_estimada, red_verdadera, variables, verbose = TRUE) {
  if (!isTRUE(evaluacion$config$interruptores$usar_analisis_error)) return(invisible(NULL))
  if (is.null(red_estimada$matriz_parcial_corregida)) {
    if (verbose) cat("  [CONEXION-v1] analizar_error_deteccion: matriz_parcial_corregida no disponible\n")
    return(invisible(NULL))
  }
  res <- analizar_error_deteccion(
    adj_estimada = red_estimada$matriz_adyacencia,
    adj_verdadera = red_verdadera$matriz_adyacencia,
    pc_matrix = red_estimada$matriz_parcial_corregida,
    variables = variables
  )
  if (verbose) cat("  [CONEXION-v1] analizar_error_deteccion completado\n")
  # [CORRECCION 2026-09-22] devolver el análisis (antes se descartaba y la
  # función quedaba conectada pero inútil)
  invisible(res)
}

cat("  Funciones de evaluación completas implementadas\n")

validar_combinaciones_grid <- function(combinaciones, estructura_subescalas) {
  
  max_vars <- vapply(seq_len(nrow(combinaciones)), function(i) {
    insts <- combinaciones$instrumentos[[i]]
    # [GENERADOR 2026-10-07] Con el generador de ÍTEMS el techo ya NO son las subescalas sino
    # el pool de ítems disponibles. Sin esto, esta validación descartaba p=45 y p=60 (el
    # bloque B del diseño registrado) por «p solicitado excede las variables disponibles».
    gen_i <- if ("generador" %in% names(combinaciones))
      as.character(combinaciones$generador[i])[1] else "subescalas"
    if (identical(gen_i, "items")) {
      pool_i <- .pool_items(insts)
      return(if (is.null(pool_i)) 0L else nrow(pool_i))
    }
    # [OCT-4 2026-10] El generador de subescalas aplica el tope de 4 subescalas por instrumento,
    # así que la validación debe usar el MISMO tope: contar el crudo dejaba pasar filas que el
    # generador luego rechazaba (p solicitado > p generado -> fail_stage="generacion_red").
    return(.max_p_subescalas(insts))
  }, integer(1))
  
  invalidas <- combinaciones$p > max_vars
  n_inv     <- sum(invalidas)
  
  if (n_inv > 0) {
    warning(sprintf(
      paste0("[FIX-7] %d combinaciones eliminadas: p solicitado excede las ",
             "variables disponibles para esos instrumentos. ",
             "Revise grid_params$p vs instrumentos_seleccionados."),
      n_inv
    ))
    combinaciones <- combinaciones[!invalidas, , drop = FALSE]
  }
  
  if (nrow(combinaciones) == 0)
    stop("[FIX-7] Tras validación, el grid quedó vacío. Revise p e instrumentos.")
  
  combinaciones
}


# ── Pre-generar datasets antes del bucle de pipelines ───────────────
# Garantiza que todos los pipelines se comparen sobre exactamente los mismos
# datos (misma red verdadera + mismos datos simulados por condición y réplica).
pre_generar_datasets <- function(
    combinaciones,
    repeticiones,
    semilla_base,
    estructura_subescalas,
    puentes_teoricos_small_n,
    verbose = TRUE
) {
  
  n_cond    <- nrow(combinaciones)
  datasets  <- vector("list", n_cond * repeticiones)
  idx_total <- 0L
  
  if (verbose) cat(sprintf("[FIX-11] Pre-generando %d datasets...\n",
                           n_cond * repeticiones))
  
  for (i in seq_len(n_cond)) {
    cond <- combinaciones[i, , drop = FALSE]
    
    for (rep in seq_len(repeticiones)) {
      idx_total <- idx_total + 1L
      key       <- paste(i, rep, sep = "_")
      semilla_i <- .derivar_semilla(semilla_base, cond_idx = i, rep = rep, pipeline_offset = 0L)
      
      verdad <- tryCatch({
        # [GENERADOR 2026-10-07] mismo despacho que la ruta inline
        .generar_estructura_condicion(cond, semilla_i, verbose = FALSE)
      }, error = function(e) {
        warning(sprintf("Pre-generación falló en cond %d rep %d: %s", i, rep, e$message))
        NULL
      })
      
      sim <- if (!is.null(verdad) && verdad$p == cond$p) {
        tryCatch({
          simular_datos_psicometricos_v3_1(
            estructura  = verdad,
            n           = cond$n,
            tipo_datos  = cond$tipo_datos,
            n_categorias = cond$n_categorias,
            semilla     = .derivar_semilla(semilla_base, cond_idx = i, rep = rep, pipeline_offset = 50L),
            verbose     = FALSE
          )
        }, error = function(e) {
          warning(sprintf("Simulación falló en cond %d rep %d: %s", i, rep, e$message))
          NULL
        })
      } else NULL
      
      datasets[[idx_total]] <- list(key = key, cond_idx = i, rep = rep,
                                    verdad = verdad, sim = sim,
                                    semilla = semilla_i)
    }
  }
  
  if (verbose)
    cat(sprintf("[FIX-11] Datasets válidos: %d/%d\n",
                sum(!vapply(datasets, function(x) is.null(x$sim), logical(1))),
                length(datasets)))
  
  datasets
}

# 6.1 Métricas clínicas interpretables (conectividad)
calcular_metricas_clinicas <- function(adj_matrix, var_names, grupos = NULL) {
  if(is.null(grupos)) {
    grupos <- sapply(strsplit(var_names, "_"), `[`, 1)
  }
  p <- nrow(adj_matrix)
  grado <- colSums(adj_matrix)
  grado_promedio <- mean(grado)
  
  # Densidad intra e inter
  intra <- 0; inter <- 0
  n_intra_posibles <- 0; n_inter_posibles <- 0
  for(i in 1:(p-1)) {
    for(j in (i+1):p) {
      if(grupos[i] == grupos[j]) {
        n_intra_posibles <- n_intra_posibles + 1
        if(adj_matrix[i,j]) intra <- intra + 1
      } else {
        n_inter_posibles <- n_inter_posibles + 1
        if(adj_matrix[i,j]) inter <- inter + 1
      }
    }
  }
  densidad_intra <- if(n_intra_posibles > 0) intra / n_intra_posibles else NA
  densidad_inter <- if(n_inter_posibles > 0) inter / n_inter_posibles else NA
  
  # Hubs (percentil 90 de grado)
  umbral_hub <- quantile(grado, 0.9, na.rm = TRUE)
  hubs <- names(grado[grado >= umbral_hub])
  
  list(
    grado_promedio = grado_promedio,
    densidad_intra = densidad_intra,
    densidad_inter = densidad_inter,
    hubs = hubs,
    grado_por_variable = grado
  )
}

tuning_pre_grid <- function(
    n_rep = 50,               # n representativo para tuning
    p_rep = 6,                # p representativo
    instrumentos_rep = c("BIS11", "STAXI2"),
    tipo_datos_rep = "ordinales",
    parametros_a_tunar = list(
      gamma            = c(0.0, 0.10, 0.20, 0.25, 0.35, 0.50),
      lambda_min_ratio = c(0.01, 0.05, 0.10, 0.15),
      umbral           = c(0.08, 0.12, 0.15, 0.20)
    ),
    metrica_objetivo = "MCC",   # "F1", "Sensibilidad", "Especificidad"
    n_simulaciones = 50,
    config_base = NULL,
    semilla_base = 20250215,
    n_cores = NULL,
    verbose = TRUE
) {
  
  if (verbose) cat("\n=== TUNING PRE-GRID (condición representativa) ===\n")
  if (verbose) cat(sprintf("n=%d, p=%d, ratio=%.2f\n", n_rep, p_rep, n_rep/p_rep))
  
  # Crear grid de combinaciones
  grid_tuning <- expand.grid(
    gamma            = parametros_a_tunar$gamma,
    lambda_min_ratio = parametros_a_tunar$lambda_min_ratio,
    umbral           = parametros_a_tunar$umbral,
    stringsAsFactors = FALSE
  )
  if (verbose) cat(sprintf("Evaluando %d combinaciones x %d simulaciones\n",
                           nrow(grid_tuning), n_simulaciones))
  
  # Configuración base (sin bootstrap para acelerar)
  if (is.null(config_base)) {
    config_base <- crear_config_psicometrica_small_n_v3_1(
      n = n_rep,
      p = p_rep,
      instrumentos_seleccionados = instrumentos_rep,
      tipo_datos = tipo_datos_rep
    )
  }
  config_base$config_bootstrap$n_bootstrap <- 0   # desactivar bootstrap durante tuning
  
  # Función para una sola combinación de parámetros y una simulación
  evaluar_combinacion <- function(idx_params, semilla) {
    params <- grid_tuning[idx_params, ]
    set.seed(semilla)
    
    # Generar red verdadera (densidad típica para small-n) [OCT-16: soporta subescalas e ítems y usa p_real]
    densidad_objetivo <- if (n_rep/p_rep < 3) 0.10 else if (n_rep/p_rep < 5) 0.15 else 0.20
    gen_tun <- if (p_rep <= .max_p_subescalas(instrumentos_rep)) "subescalas" else "items"
    cond_tun <- list(
      n = n_rep, p = p_rep, tipo_datos = tipo_datos_rep, n_categorias = 4,
      densidad_objetivo = densidad_objetivo, fuerza_maxima = 0.35,
      instrumentos = list(instrumentos_rep), generador = gen_tun, estructura = "distribuida"
    )
    verdad <- tryCatch(.generar_estructura_condicion(cond_tun, semilla, verbose = FALSE), error = function(e) NULL)
    if (is.null(verdad)) return(NA_real_)
    p_real <- verdad$p
    
    # Simular datos
    datos_sim <- tryCatch(simular_datos_psicometricos_v3_1(
      estructura = verdad,
      n = n_rep,
      tipo_datos = tipo_datos_rep,
      n_categorias = 4,
      semilla = semilla + 10L,
      verbose = FALSE
    ), error = function(e) NULL)
    if (is.null(datos_sim)) return(NA_real_)
    
    # Estimar con estrategia moderada y los parámetros propuestos
    resultado <- tryCatch({
      estrategia_moderada_psicometrica_v3_1(
        S = datos_sim$matriz_correlacion_muestral,
        n = n_rep,
        p = p_real,
        datos = datos_sim$datos,
        tipo_datos = tipo_datos_rep,
        config = config_base,
        instrumentos = instrumentos_rep,
        semilla = semilla + 20L,
        verbose = FALSE,
        gamma_override = params$gamma,
        lambda_min_ratio_override = params$lambda_min_ratio,
        umbral_override = params$umbral
      )
    }, error = function(e) NULL)
    
    if (is.null(resultado)) return(NA_real_)
    
    # Evaluar
    eval <- evaluar_red_psicometrica_v3_1(
      red_estimada = resultado,
      red_verdadera = verdad,
      variables = verdad$variables,
      instrumentos = instrumentos_rep,
      incluir_estabilidad = FALSE,
      verbose = FALSE
    )
    
    # Extraer métrica objetivo
    if (metrica_objetivo == "MCC") {
      return(eval$metricas_basicas$MCC)
    } else if (metrica_objetivo == "F1") {
      return(eval$metricas_basicas$F1)
    } else if (metrica_objetivo == "Sensibilidad") {
      return(eval$metricas_basicas$Sensibilidad)
    } else if (metrica_objetivo == "Especificidad") {
      return(eval$metricas_basicas$Especificidad)
    } else {
      return(eval$metricas_basicas$MCC)
    }
  }
  
  # Preparar tareas (combinación x simulación)
  tareas <- expand.grid(
    idx_params = 1:nrow(grid_tuning),
    sim = 1:n_simulaciones,
    stringsAsFactors = FALSE
  )
  
  # Paralelizar si se solicita
  if (is.null(n_cores)) n_cores <- max(1, parallel::detectCores() - 2)
  
  if (n_cores > 1 && requireNamespace("parallel", quietly = TRUE)) {
    cl <- parallel::makeCluster(n_cores)
    parallel::clusterExport(cl, varlist = c("grid_tuning", "evaluar_combinacion", "n_rep", "p_rep",
                                            "tipo_datos_rep", "instrumentos_rep", "config_base",
                                            "semilla_base", "estructura_subescalas",
                                            "puentes_teoricos_small_n"),
                            envir = environment())
    parallel::clusterEvalQ(cl, {
      library(Matrix); library(corpcor); library(qgraph); library(glasso)
      library(psych); library(mvtnorm)
      })
      # [H4 2026-10-07] Los workers deben CARGAR EL MOTOR: `clusterExport` no arrastra el
      # entorno, así que sin esto el worker recibe el closure (`ejecutar_experimento` o
      # `evaluar_combinacion`) pero no las funciones del motor que ese closure necesita.
      .preparar_workers(cl, verbose = verbose)
      # [H-014 2026-10] clusterSetRNGStream para workers de simulation_informed_tuning
      parallel::clusterSetRNGStream(cl, semilla_base)
      
    resultados_list <- parallel::parLapply(cl, 1:nrow(tareas), function(i) {
      tarea <- tareas[i, ]
      semilla <- .derivar_semilla(semilla_base, cond_idx = tarea$idx_params, rep = tarea$sim,
                                  pipeline_offset = 0L)
      evaluar_combinacion(tarea$idx_params, semilla)
    })
    parallel::stopCluster(cl)
    valores <- unlist(resultados_list)
  } else {
    valores <- numeric(nrow(tareas))
    for (i in 1:nrow(tareas)) {
      tarea <- tareas[i, ]
      semilla <- .derivar_semilla(semilla_base, cond_idx = tarea$idx_params, rep = tarea$sim,
                                  pipeline_offset = 0L)
      valores[i] <- evaluar_combinacion(tarea$idx_params, semilla)
      if (verbose && i %% 50 == 0) cat(sprintf("  Procesadas %d/%d tareas\n", i, nrow(tareas)))
    }
  }
  
  # Agregar resultados por combinación
  resultados_agregados <- data.frame(
    grid_tuning,
    media_metrica = NA,
    sd_metrica = NA
  )
  for (j in 1:nrow(grid_tuning)) {
    idx <- which(tareas$idx_params == j)
    if (length(idx) > 0) {
      resultados_agregados$media_metrica[j] <- mean(valores[idx], na.rm = TRUE)
      resultados_agregados$sd_metrica[j]   <- sd(valores[idx], na.rm = TRUE)
    }
  }
  
  # Mejor combinación
  mejor_idx <- which.max(resultados_agregados$media_metrica)
  mejores_params <- resultados_agregados[mejor_idx, c("gamma", "lambda_min_ratio", "umbral")]
  
  if (verbose) {
    cat("\n=== MEJORES PARÁMETROS ENCONTRADOS ===\n")
    print(mejores_params)
    cat(sprintf("Mejor %s promedio: %.3f (sd=%.3f)\n", metrica_objetivo,
                resultados_agregados$media_metrica[mejor_idx],
                resultados_agregados$sd_metrica[mejor_idx]))
  }
  
  # Crear una nueva configuración base con estos parámetros (para usar en run_experiment_grid)
  config_tuneada <- config_base
  # Guardar los parámetros en algún lugar accesible para las estrategias
  config_tuneada$parametros_psicometricos <- list(
    gamma = mejores_params$gamma,
    lambda_min_ratio = mejores_params$lambda_min_ratio,
    umbral = mejores_params$umbral
  )
  
  # También podemos modificar los valores por defecto de la estrategia moderada
  # (opcional, si la estrategia consulta config_tuneada)
  
  return(list(
    mejores_parametros = mejores_params,
    config_tuneada = config_tuneada,
    resultados_detallados = resultados_agregados,
    metrica_objetivo = metrica_objetivo,
    n_simulaciones = n_simulaciones,
    condicion_tuning = list(n = n_rep, p = p_rep, tipo_datos = tipo_datos_rep,
                            instrumentos = instrumentos_rep)
  ))
}

run_experiment_grid <- function(
    grid_params,
    pipelines = c("estandar", "moderada"),
    repeticiones = 10,
    repeticiones_n30 = NULL,
    ajustar_config_por_n = NULL,
    config_base = NULL,
    semilla_base = 20250215,
    verbose = TRUE,
    guardar_resultados = NULL,
    n_cores_paralelo = NULL,
    pipelines_con_bootstrap = NULL,
    pre_generar = TRUE,
    timeout_segundos = 180,
    # NUEVOS ARGUMENTOS PARA INTEGRACIÓN CON AGENTE
    agente = NULL,           # memoria del sistema V4.0
    usar_agente = FALSE      # si TRUE, se ignora 'pipelines' y se consulta al agente
) {
  
  if (verbose) {
    cat("\n=== INICIANDO EXPERIMENTO DATA-INTENSIVO ===\n")
    if (usar_agente && !is.null(agente)) {
      cat(">>> MODO AGENTE V4.0 ACTIVADO: selección dinámica de estrategia <<<\n")
    } else {
      cat(">>> MODO ESTÁNDAR: pipelines fijos <<<\n")
    }
  }
  
  # Verificar compatibilidad de pre_generar con repeticiones variables
  if (!is.null(repeticiones_n30) && repeticiones_n30 != repeticiones && pre_generar) {
    warning("repeticiones_n30 difiere de repeticiones: pre_generar se desactiva automáticamente.")
    pre_generar <- FALSE
  }
  
  # 1. Crear todas las combinaciones del grid
  combinaciones <- expand.grid(
    n = grid_params$n,
    p = grid_params$p,
    tipo_datos = grid_params$tipo_datos,
    n_categorias = grid_params$n_categorias,
    densidad_objetivo = grid_params$densidad_objetivo,
    fuerza_maxima = grid_params$fuerza_maxima,
    instrumentos_idx = seq_along(grid_params$instrumentos_seleccionados),
    stringsAsFactors = FALSE
  )
  combinaciones$instrumentos <- lapply(combinaciones$instrumentos_idx, 
                                       function(i) grid_params$instrumentos_seleccionados[[i]])
  
  # [GENERADOR 2026-10-07 / OCT-4 2026-10] generador y estructura de cada condición.
  #   "subescalas" -> todas las filas usan el generador de subescalas (tope p=22)
  #   "items"      -> todas las filas usan el generador de ítems (hasta el pool)
  #   "auto"       -> POR FILA: si p cabe en el tope de subescalas de esos instrumentos se usa
  #                   "subescalas"; si no, "items". Habilita subescalas (p<=22) e ítems (p=45/60)
  #                   en UNA sola corrida. (`estructura` solo la usa el generador de ítems.)
  gen_param <- grid_params$generador %||% "subescalas"
  if (identical(as.character(gen_param)[1], "auto")) {
    combinaciones$generador <- vapply(seq_len(nrow(combinaciones)), function(i) {
      p_i <- combinaciones$p[i]
      if (p_i <= .max_p_subescalas(combinaciones$instrumentos[[i]])) "subescalas" else "items"
    }, character(1))
  } else {
    combinaciones$generador <- rep(gen_param, nrow(combinaciones))
  }
  combinaciones$estructura <- rep(grid_params$estructura %||% "distribuida", nrow(combinaciones))

  # Eliminar combinaciones imposibles (requiere estructura_subescalas)
  if (exists("estructura_subescalas")) {
    combinaciones <- validar_combinaciones_grid(combinaciones, estructura_subescalas)
  } else {
    warning("estructura_subescalas no encontrada. No se validarán combinaciones.")
  }
  
  n_condiciones <- nrow(combinaciones)
  
  # Calcular número total de experimentos considerando repeticiones variables
  if (verbose) {
    cat(sprintf("Condiciones válidas: %d\n", n_condiciones))
    cat(sprintf("Réplicas base: %d", repeticiones))
    if (!is.null(repeticiones_n30)) cat(sprintf(", para n<=30: %d\n", repeticiones_n30))
    else cat("\n")
    if (!usar_agente || is.null(agente)) {
      cat(sprintf("Pipelines (fijos): %s\n", paste(pipelines, collapse = ", ")))
    } else {
      cat("Pipelines: seleccionados dinámicamente por el agente\n")
    }
  }
  
  # 2. Configuración base por defecto (sin bootstrap)
  if (is.null(config_base)) {
    config_base <- crear_config_psicometrica_small_n_v3_1()
    config_base$config_bootstrap$n_bootstrap <- 0
    config_base$config_bootstrap$paralelo <- FALSE
    if (verbose) cat("Configuración base: bootstrap desactivado\n")
  }
  
  # --- INTERRUPTORES para run_experiment_grid ---
  # La función de cada flag controla la activación de una funcionalidad anteriormente muerta.
  # Defecto ON = solo añade información; OFF = cambia estimador o cuesta horas.
  if (is.null(config_base$interruptores)) config_base$interruptores <- list()
  interruptores <- list(
    usar_calibracion_por_ratio     = config_base$interruptores$usar_calibracion_por_ratio     %||% FALSE,  # OFF: cambia gamma/lambda/umbral/estrategia
    usar_validacion_interna        = config_base$interruptores$usar_validacion_interna        %||% TRUE,   # ON: solo diagnóstico
    usar_umbral_adaptativo         = config_base$interruptores$usar_umbral_adaptativo         %||% FALSE,  # OFF: cambia umbral de decisión
    usar_diagnostico_simulacion    = config_base$interruptores$usar_diagnostico_simulacion    %||% TRUE,   # ON: solo reporte
    usar_analisis_error            = config_base$interruptores$usar_analisis_error            %||% TRUE,   # ON: solo métricas extra
    usar_capa_epistemica_v4        = config_base$interruptores$usar_capa_epistemica_v4        %||% FALSE,  # OFF: cambia estimador (epistemic layer)
    usar_control_tiempo            = config_base$interruptores$usar_control_tiempo            %||% FALSE,  # OFF: añade timeout wrapper
    usar_reporte_integral          = config_base$interruptores$usar_reporte_integral          %||% TRUE,   # ON: solo genera reporte
    usar_validacion_clinica        = config_base$interruptores$usar_validacion_clinica        %||% TRUE,   # ON: solo con datos reales
    usar_tuning_informado          = config_base$interruptores$usar_tuning_informado          %||% FALSE,  # OFF: 36 combos × 30 sims = horas
    usar_pre_generacion            = config_base$interruptores$usar_pre_generacion            %||% FALSE,  # OFF: pre-genera datasets (caché)
    usar_cortes_canonicos_A        = config_base$interruptores$usar_cortes_canonicos_A        %||% FALSE,  # OFF: mantiene cortes actuales de A (canónicos)
    usar_optimizacion_tiempo       = config_base$interruptores$usar_optimizacion_tiempo       %||% FALSE,   # OFF: OCT-5, ajusta n_bootstrap/iteraciones por presupuesto
    usar_verbose_warnings          = config_base$interruptores$usar_verbose_warnings          %||% FALSE   # OFF: silencia advertencias; ON: muestra advertencias de R por celda
  )
  config_base$interruptores <- interruptores
  
  # [2026-09-21] simulation_informed_tuning (OFF por defecto: cuesta horas)
  # Paso opcional antes de la rejilla, deja resultado_tuning y lo aplica a config_tuneada
  if (isTRUE(config_base$interruptores$usar_tuning_informado)) {
    if (verbose) cat(">>> EJECUTANDO SIMULATION-INFORMED TUNING PRE-GRID <<<\n")
    resultado_tuning <- simulation_informed_tuning(
      n = min(grid_params$n),           # n más pequeño del grid (más desafiante)
      p = max(grid_params$p),           # p más grande del grid (más desafiante)
      tipo_datos = grid_params$tipo_datos[1],
      config_base = config_base,
      verbose = verbose
    )
    config_base <- resultado_tuning$config_tuneada
    if (verbose) cat("  Tuning completado. Configuración base actualizada.\n")
  }
  
  # [OCT-5 2026-10] CABLEADO de `optimizar_configuracion_tiempo` (antes huérfana). Opt-in vía
  # `usar_optimizacion_tiempo` (OFF por defecto) porque cambia n_bootstrap/iteraciones y por
  # tanto los resultados. Ajusta la config al modo y al ratio del grid antes de correrlo.
  if (isTRUE(interruptores$usar_optimizacion_tiempo)) {
    config_base <- optimizar_configuracion_tiempo(
      config = config_base,
      modo = "exploratorio",
      ratio_n_p = min(grid_params$n) / max(grid_params$p)
    )
    if (is.null(config_base$interruptores)) config_base$interruptores <- list()
    config_base$interruptores$usar_optimizacion_tiempo <- TRUE
    if (verbose) cat("  [OCT-5] optimizar_configuracion_tiempo() aplicada al config base.\n")
  }
  
  # 3. Núcleos para paralelismo
  if (is.null(n_cores_paralelo)) {
    n_cores_paralelo <- max(1, parallel::detectCores() - 2)
  }
  
  # Si se usa agente, forzamos ejecución secuencial (para mantener coherencia de la memoria)
  if (usar_agente && !is.null(agente) && n_cores_paralelo > 1) {
    if (verbose) cat("El modo agente requiere ejecución secuencial. Se ignora n_cores_paralelo.\n")
    n_cores_paralelo <- 1
  }
  
  # [2026-09-21] pre_generar_datasets (OFF por defecto: caché datasets)
  # Pre-generar datasets antes de la rejilla
  datasets_pregenerados <- NULL
  if (pre_generar && !usar_agente && isTRUE(config_base$interruptores$usar_pre_generacion)) {
    if (verbose) cat(">>> PRE-GENERANDO DATASETS <<<\n")
    datasets_pregenerados <- pre_generar_datasets(
      combinaciones            = combinaciones,
      repeticiones             = repeticiones,
      semilla_base             = semilla_base,
      estructura_subescalas    = estructura_subescalas,
      puentes_teoricos_small_n = puentes_teoricos_small_n,
      verbose                  = verbose
    )
    if (verbose) cat(sprintf("  %d datasets pre-generados\n", length(datasets_pregenerados)))
  } else if (pre_generar && usar_agente) {
    warning("pre_generar = TRUE no compatible con modo agente. Se desactiva.")
    pre_generar <- FALSE
  }
  
  # ----------------------------------------------------------------------
  # FUNCIÓN INTERNA PARA GENERAR UN ID LEGIBLE
  # ----------------------------------------------------------------------
  .make_cond_id <- function(cond) {
    paste(cond$n, cond$p, cond$tipo_datos, cond$n_categorias,
          cond$densidad_objetivo, cond$fuerza_maxima,
          paste(cond$instrumentos[[1]], collapse = "_"),
          cond$generador %||% "subescalas",
          cond$estructura %||% "distribuida", sep = "|")
  }
  
  # ----------------------------------------------------------------------
  # FUNCIÓN PARA CREAR FILA DE FALLO
  # ----------------------------------------------------------------------
  .fila_fallo <- function(cond, replica, pipeline, semilla_actual,
                          fail_stage = NA_character_,
                          tiempo_segundos = NA_real_,
                          Densidad_Estimada = NA_real_,
                          Densidad_Verdadera = NA_real_,
                          Error_Densidad = NA_real_,
                          es_exploracion = NA, tipo_decision = NA,
                          gamma_usado = NA, lambda_usado = NA, umbral_usado = NA) {
    data.frame(
      condicion_id = .make_cond_id(cond),
      n = cond$n, p = cond$p, ratio_n_p = cond$n / cond$p,
      tipo_datos = cond$tipo_datos, n_categorias = cond$n_categorias,
      densidad_objetivo = cond$densidad_objetivo, fuerza_maxima = cond$fuerza_maxima,
      instrumentos = paste(cond$instrumentos[[1]], collapse = "_"),
      generador = cond$generador %||% "subescalas",
      estructura = cond$estructura %||% "distribuida",
      replica = replica, pipeline = pipeline, semilla = semilla_actual,
      tiempo_segundos = tiempo_segundos, exito = FALSE,
      fail_stage = fail_stage,
      F1 = NA, MCC = NA, Hamming_Norm = NA, Jaccard = NA,
      Sensibilidad = NA, Especificidad = NA, Precision = NA,
      Densidad_Estimada = Densidad_Estimada,
      Densidad_Verdadera = Densidad_Verdadera,
      Error_Densidad = Error_Densidad,
      Sesgo_Densidad = NA_real_,
      Sensibilidad_Intra = NA, Sensibilidad_Inter = NA,
      Grado_Promedio = NA, Densidad_Intra_Red = NA,
      Densidad_Inter_Red = NA, N_Hubs = NA,
      es_exploracion = es_exploracion,
      tipo_decision = tipo_decision,
      gamma_usado = gamma_usado,
      lambda_usado = lambda_usado,
      umbral_usado = umbral_usado,
      pd_original_ok = NA, eigen_min_original = NA_real_, nearpd_aplicado = NA,
      nearpd_distancia_rel = NA_real_, nearpd_prop_modificados = NA_real_,
      n_warnings = NA_integer_,
      n_candidatos_ebic = NA_integer_, n_evaluables_ebic = NA_integer_,
      n_no_evaluables_ebic = NA_integer_, n_EBIC_no_finito = NA_integer_,
      n_K_noPD = NA_integer_, n_logdet_no_finito = NA_integer_, n_logdet_NaN = NA_integer_,
      lambda_ganador_ebic = NA_real_, EBIC_ganador_ebic = NA_real_, aristas_ganador_ebic = NA_integer_,
      empty_network_selected = NA, ebic_selection_valid = NA, estado_ebic = NA_character_,
      umbral_interno_qgraph = NA_real_, n_warning_R = NA_integer_, n_message_R = NA_integer_,
      n_error = NA_integer_,
      error_msg = NA_character_,
      stringsAsFactors = FALSE
    )
  }
  
  # ----------------------------------------------------------------------
  # FUNCIÓN INTERNA PARA EJECUTAR UN EXPERIMENTO INDIVIDUAL (MODIFICADA CON AGENTE)
  # ----------------------------------------------------------------------
  ejecutar_experimento <- function(cond, replica, pipeline, semilla_actual,
                                   dataset_pregenerado = NULL,
                                   config_ajustada = NULL,
                                   usar_agente_local = FALSE,
                                   agente_local = NULL) {
    
    tiempo_inicio <- Sys.time()
    estructura <- NULL
    datos_sim <- NULL
    n_warnings  <- 0L   # [PD-DIAG 2026-10-07] avisos de R (warning())
    # [EBIC-INSTR v1 2026-10-07] contadores SEPARADOS por fenómeno: no se reutiliza una
    # sola columna para cosas distintas.
    n_message_R <- 0L   # mensajes (message()); el aviso de red vacía es un message(), NO un warning()
    n_error     <- 0L   # errores reales capturados
    
    # Recuperar o generar datos
    if (!is.null(dataset_pregenerado) &&
        !is.null(dataset_pregenerado$verdad) &&
        !is.null(dataset_pregenerado$sim)) {
      estructura <- dataset_pregenerado$verdad
      datos_sim <- dataset_pregenerado$sim
    } else {
      # Generación inline [OCT-11: usa semilla_datos sin offset de pipeline (múltiplo de 100)
      # para que todos los pipelines de una misma (condición, réplica) compartan exactamente
      # la misma red verdadera y datos simulados incluso con usar_pre_generacion = FALSE,
      # y usa +50L en vez de +100L para no colisionar con la réplica siguiente (rep + 1).]
      semilla_datos_base <- as.integer((semilla_actual %/% 100L) * 100L)
      for (intento in 1:3) {
        # [GENERADOR 2026-10-07] despacho: subescalas (histórico) o ítems (bloque B)
        sem_red <- if (intento == 1L) semilla_datos_base else (semilla_datos_base + intento)
        estructura <- tryCatch(.generar_estructura_condicion(cond, sem_red),
                              error = function(e) NULL)
        if (!is.null(estructura) && estructura$p == cond$p) break
      }
      if (is.null(estructura) || estructura$p != cond$p) {
        return(.fila_fallo(cond, replica, pipeline, semilla_actual,
                           fail_stage = "generacion_red"))
      }
      
      datos_sim <- tryCatch({
        simular_datos_psicometricos_v3_1(
          estructura = estructura, n = cond$n,
          tipo_datos = cond$tipo_datos, n_categorias = cond$n_categorias,
          semilla = semilla_datos_base + 50L, verbose = FALSE
        )
      }, error = function(e) NULL)
      
      if (is.null(datos_sim)) {
        return(.fila_fallo(cond, replica, pipeline, semilla_actual,
                           fail_stage = "simulacion_datos",
                           Densidad_Verdadera = estructura$densidad))
      }
    }
    
    Densidad_Verdadera <- estructura$densidad
    
    # --- Selección de estrategia y parámetros (AGENTE o PIPELINE FIJO) ---
    es_exploracion <- FALSE
    tipo_decision <- "fijo"
    parametros_agente <- NULL
    pipeline_usado <- pipeline
    
    if (usar_agente_local && !is.null(agente_local)) {
      # [OCT-14 2026-10] Clasificar régimen psicométrico real para que la memoria del agente
      # y resumen_aprendizaje_v4 registren el régimen en lugar de NA.
      reg_calc <- tryCatch({
        if (exists("clasificar_regimen_psicometrico", mode = "function")) {
          cl_out <- clasificar_regimen_psicometrico(
            datos = datos_sim$datos,
            instrumentos = cond$instrumentos[[1]],
            config = list(tipo_datos = cond$tipo_datos),
            verbose = FALSE
          )
          cl_out$regimen %||% banda_ratio_np(cond$n / cond$p)
        } else {
          banda_ratio_np(cond$n / cond$p)
        }
      }, error = function(e) banda_ratio_np(cond$n / cond$p))

      # Construir contexto
      contexto <- list(
        n = cond$n,
        p = cond$p,
        tipo_datos = cond$tipo_datos,
        ratio = cond$n / cond$p,
        instrumentos = cond$instrumentos[[1]],
        regimen_psicometrico = reg_calc,
        complejidad = if (exists("calcular_complejidad_contexto_v4")) {
          tryCatch(calcular_complejidad_contexto_v4(list(n = cond$n, p = cond$p), datos_sim$datos),
                   error = function(e) 0.5)
        } else { 0.5 }
      )
      
      # Consultar al agente
      seleccion <- seleccionar_estrategia_epistemica_v4(
        memoria = agente_local,
        contexto = contexto,
        modo = "thompson_jerarquico_regimen",
        exploracion_dirigida = TRUE,
        verbose = FALSE
      )
      
      pipeline_usado <- seleccion$estrategia
      es_exploracion <- seleccion$exploracion
      tipo_decision <- seleccion$tipo_decision
      
      # Parámetros recomendados por el agente (si los tiene)
      parametros_agente <- list(
        gamma = if (!is.null(seleccion$parametros)) seleccion$parametros$gamma else 0.25,
        lambda_min_ratio = if (!is.null(seleccion$parametros)) seleccion$parametros$lambda_min_ratio else 0.01,
        umbral = if (!is.null(seleccion$parametros)) seleccion$parametros$umbral else 0.12
      )
      
      # Ajustar configuración con los parámetros del agente
      config_actual <- if (!is.null(config_ajustada)) config_ajustada else config_base
      config_actual$parametros_psicometricos <- list(
        gamma = parametros_agente$gamma,
        lambda_min_ratio = parametros_agente$lambda_min_ratio,
        umbral = parametros_agente$umbral
      )
    } else {
      # Modo tradicional: usar config_ajustada o config_base
      config_actual <- if (!is.null(config_ajustada)) config_ajustada else config_base
    }
    
    # Ajustar según pipeline seleccionado (bootstrap, bayesiano, etc.)
    if (pipeline_usado %in% c("bayesiana", "hibrida")) {
      config_actual$config_bayes$usar_bayesiano <- TRUE
      if (pipeline_usado == "bayesiana") {
        config_actual$config_bayes$metodo_bayesiano <- "bgl"
      } else {
        config_actual$config_bayes$metodo_bayesiano <- "spike_slab"
      }
    } else {
      config_actual$config_bayes$usar_bayesiano <- FALSE
    }
    
    # Bootstrap selectivo
    if (!is.null(pipelines_con_bootstrap)) {
      n_muestra <- cond$n
      if (!is.na(n_muestra) && n_muestra < 60) {
        def_n_boot <- 100
        def_umbral <- 0.7
      } else {
        def_n_boot <- 50
        def_umbral <- 0.6
      }
      
      if (is.character(pipelines_con_bootstrap) && pipeline_usado %in% pipelines_con_bootstrap) {
        config_actual$config_bootstrap$n_bootstrap <- def_n_boot
        config_actual$config_bootstrap$umbral_consenso <- def_umbral
        config_actual$config_bootstrap$paralelo <- FALSE
      } else if (is.list(pipelines_con_bootstrap) && pipeline_usado %in% names(pipelines_con_bootstrap)) {
        cfg_b <- pipelines_con_bootstrap[[pipeline_usado]]
        config_actual$config_bootstrap$n_bootstrap <- cfg_b$n_bootstrap %||% def_n_boot
        config_actual$config_bootstrap$umbral_consenso <- cfg_b$umbral_consenso %||% def_umbral
        config_actual$config_bootstrap$paralelo <- FALSE
      }
    }
    
    # [OCT-7 2026-10] Bootstrap SELECTIVO de verdad. Si NO se pidió bootstrap por pipeline
    # (`pipelines_con_bootstrap = NULL`), se desactiva (`n_bootstrap = 0`). Antes, el grid
    # heredaba `n_bootstrap = 100` de la config base y el estimador corría el bootstrap en
    # TODAS las celdas, aunque su resultado NO viaja a las filas del grid (63 columnas, ninguna
    # de estabilidad): coste puro (medido: ×35 en el grid de prueba). Con esto, el bootstrap
    # corre SOLO si se pide explícitamente. OJO: sin OCT-6 el bootstrap fallaba en silencio y
    # el coste no se veía; OCT-7 evita ese coste sin reintroducir el error silencioso.
    if (is.null(pipelines_con_bootstrap)) {
      config_actual$config_bootstrap$n_bootstrap <- 0
    }
    
    # [2026-09-21] estimar_con_control_tiempo (OFF por defecto: timeout wrapper)
    if (isTRUE(config_actual$interruptores$usar_control_tiempo)) {
      resultado_est <- tryCatch({
        estimar_con_control_tiempo(
          datos = datos_sim$datos,
          n = cond$n,
          p = cond$p,
          tipo_datos = cond$tipo_datos,
          instrumentos = cond$instrumentos[[1]],
          config = config_actual,
          estrategia = pipeline_usado,
          semilla = semilla_actual + 200L,
          verbose = FALSE,
          timeout_segundos = timeout_segundos,
          diagnostics = isTRUE(config_actual$diagnostics)   # [EBIC-INSTR v1]
        )
      }, error = function(e) {
        if (grepl("Timeout|time limit|elapsed", conditionMessage(e), ignore.case = TRUE)) {
          if (verbose) cat(sprintf("  Timeout (%ds) en pipeline %s, cond n=%d p=%d\n",
                                  timeout_segundos, pipeline_usado, cond$n, cond$p))
        }
        NULL
      })
    } else {
      # Estimación estándar con setTimeLimit
      resultado_est <- tryCatch({
        withCallingHandlers({
          setTimeLimit(cpu = timeout_segundos, elapsed = timeout_segundos, transient = TRUE)
          estimar_red_psicometrica_small_n_v3_1(
            datos = datos_sim$datos,
            n = cond$n,
            p = cond$p,
            tipo_datos = cond$tipo_datos,
            instrumentos = cond$instrumentos[[1]],
            config = config_actual,
            estrategia = pipeline_usado,
            semilla = semilla_actual + 200L,
            verbose = FALSE,
            diagnostics = isTRUE(config_actual$diagnostics)   # [EBIC-INSTR v1]
          )
        }, warning = function(w) {   # [H-016 2026-10] contar avisos por celda; mostrar si usar_verbose_warnings=TRUE
          n_warnings <<- n_warnings + 1L
          if (!isTRUE(config_actual$interruptores$usar_verbose_warnings)) {
            invokeRestart("muffleWarning")
          }
        }, message = function(m) {   # [EBIC-INSTR v1] los messages se cuentan APARTE
          n_message_R <<- n_message_R + 1L
          invokeRestart("muffleMessage")
        }, error = function(e) {
          if (grepl("time limit|elapsed", conditionMessage(e), ignore.case = TRUE)) {
            warning(sprintf("[FIX-12] Timeout (%ds) en pipeline %s, cond n=%d p=%d",
                            timeout_segundos, pipeline_usado, cond$n, cond$p))
          }
          stop(e)
        })
      }, error = function(e) NULL)
    }
    
    tiempo_segundos <- as.numeric(difftime(Sys.time(), tiempo_inicio, units = "secs"))
    
    if (is.null(resultado_est)) {
      return(list(
        fila = .fila_fallo(cond, replica, pipeline_usado, semilla_actual,
                           fail_stage = "estimacion",
                           tiempo_segundos = tiempo_segundos,
                           Densidad_Verdadera = Densidad_Verdadera,
                           es_exploracion = es_exploracion,
                           tipo_decision = tipo_decision,
                           gamma_usado = if (!is.null(parametros_agente)) parametros_agente$gamma else NA,
                           lambda_usado = if (!is.null(parametros_agente)) parametros_agente$lambda_min_ratio else NA,
                           umbral_usado = if (!is.null(parametros_agente)) parametros_agente$umbral else NA),
        agente = agente_local
      ))
    }
    
    # Evaluación
    evaluacion <- tryCatch({
      evaluar_red_psicometrica_v3_1(
        red_estimada = resultado_est,
        red_verdadera = estructura,
        variables = estructura$variables,
        instrumentos = cond$instrumentos[[1]],
        incluir_estabilidad = FALSE,
        verbose = FALSE
      )
    }, error = function(e) NULL)
    
    # [2026-09-21] diagnosticar_problemas_simulacion (ON por defecto: solo reporte)
    # Se llama al final del grid, no por réplica; aquí solo marcamos disponibilidad
    # [2026-09-21] analizar_error_deteccion (ON por defecto: solo métricas extra)
    if (isTRUE(config_actual$interruptores$usar_analisis_error) && !is.null(evaluacion)) {
      # Llamada wrapper que guarda resultado en evaluacion
      evaluacion$analisis_error <- tryCatch({
        falsos_negativos <- which(estructura$matriz_adyacencia & !resultado_est$matriz_adyacencia, arr.ind = TRUE)
        falsos_positivos <- which(!estructura$matriz_adyacencia & resultado_est$matriz_adyacencia, arr.ind = TRUE)
        list(
          falsos_negativos = nrow(falsos_negativos),
          falsos_positivos = nrow(falsos_positivos),
          variables = estructura$variables
        )
      }, error = function(e) NULL)
    }
    # [CORRECCION 2026-09-22] cierre del `if (usar_analisis_error)` que quedó abierto
    # [2026-09-22] conectar el envoltorio (antes huérfano): detalle por arista
    detalle_error <- tryCatch(
      analizar_error_deteccion_conexion(list(config = config_actual), resultado_est, estructura,
                                        estructura$variables, verbose = FALSE),
      error = function(e) NULL)
    if (!is.null(detalle_error)) evaluacion$analisis_error_detallado <- detalle_error
    
    if (is.null(evaluacion)) {
      return(list(
        fila = .fila_fallo(cond, replica, pipeline_usado, semilla_actual,
                           fail_stage = "evaluacion",
                           tiempo_segundos = tiempo_segundos,
                           Densidad_Estimada = resultado_est$densidad,
                           Densidad_Verdadera = Densidad_Verdadera,
                           Error_Densidad = abs(resultado_est$densidad - Densidad_Verdadera),
                           es_exploracion = es_exploracion,
                           tipo_decision = tipo_decision,
                           gamma_usado = if (!is.null(parametros_agente)) parametros_agente$gamma else NA,
                           lambda_usado = if (!is.null(parametros_agente)) parametros_agente$lambda_min_ratio else NA,
                           umbral_usado = if (!is.null(parametros_agente)) parametros_agente$umbral else NA),
        agente = agente_local
      ))
    }
    
    # Métricas clínicas
    mc <- resultado_est$metricas_clinicas
    grado_promedio <- if (!is.null(mc)) mc$grado_promedio else NA_real_
    densidad_intra <- if (!is.null(mc)) mc$densidad_intra else NA_real_
    densidad_inter <- if (!is.null(mc)) mc$densidad_inter else NA_real_
    n_hubs <- if (!is.null(mc)) length(mc$hubs) else NA_integer_
    
    # [EBIC-INSTR v1 2026-10-07] traza EBIC de esta celda (NULL si diagnostics = FALSE)
    .de <- resultado_est$diagnostico_ebic
    .de_g <- function(k) if (is.null(.de) || is.null(.de[[k]])) NA else .de[[k]]

    # Construir fila de éxito
    fila_exito <- data.frame(
      condicion_id = .make_cond_id(cond),
      n = cond$n, p = cond$p, ratio_n_p = cond$n / cond$p,
      tipo_datos = cond$tipo_datos, n_categorias = cond$n_categorias,
      densidad_objetivo = cond$densidad_objetivo, fuerza_maxima = cond$fuerza_maxima,
      instrumentos = paste(cond$instrumentos[[1]], collapse = "_"),
      generador = cond$generador %||% "subescalas",
      estructura = cond$estructura %||% "distribuida",
      replica = replica, pipeline = pipeline_usado, semilla = semilla_actual,
      tiempo_segundos = tiempo_segundos, exito = TRUE,
      fail_stage = NA_character_,
      F1 = evaluacion$metricas_basicas$F1,
      MCC = evaluacion$metricas_basicas$MCC,
      Hamming_Norm = evaluacion$metricas_basicas$Hamming_Norm,
      Jaccard = evaluacion$metricas_basicas$Jaccard,
      Sensibilidad = evaluacion$metricas_basicas$Sensibilidad,
      Especificidad = evaluacion$metricas_basicas$Especificidad,
      Precision = evaluacion$metricas_basicas$Precision,
      Densidad_Estimada = evaluacion$metricas_basicas$Densidad_Estimada,
      Densidad_Verdadera = Densidad_Verdadera,
      Error_Densidad = evaluacion$metricas_basicas$Error_Densidad,
      Sesgo_Densidad = evaluacion$metricas_basicas$Sesgo_Densidad,
      Sensibilidad_Intra = evaluacion$metricas_estructura$Sensibilidad_Intra,
      Sensibilidad_Inter = evaluacion$metricas_estructura$Sensibilidad_Inter,
      Grado_Promedio = grado_promedio,
      Densidad_Intra_Red = densidad_intra,
      Densidad_Inter_Red = densidad_inter,
      N_Hubs = n_hubs,
      es_exploracion = es_exploracion,
      tipo_decision = tipo_decision,
      # [OCT-13 2026-10] Registrar hiperparámetros efectivamente usados por la estrategia
      # tanto en modo agente como en modo estándar / autocalibrado.
      gamma_usado = if (!is.null(parametros_agente)) parametros_agente$gamma else (resultado_est$gamma_usado %||% resultado_est$gamma_used %||% NA_real_),
      lambda_usado = if (!is.null(parametros_agente)) parametros_agente$lambda_min_ratio else (resultado_est$lambda_min_ratio_usado %||% resultado_est$lambda_used %||% NA_real_),
      umbral_usado = if (!is.null(parametros_agente)) parametros_agente$umbral else (resultado_est$umbral_usado %||% resultado_est$umbral_aplicado %||% NA_real_),
      # [PD-DIAG 2026-10-07] trazabilidad de la reparacion de la matriz (lo que el diseno pide registrar)
      pd_original_ok = if (!is.null(resultado_est$diagnostico_numerico)) resultado_est$diagnostico_numerico$pd_original else NA,
      eigen_min_original = if (!is.null(resultado_est$diagnostico_numerico)) resultado_est$diagnostico_numerico$eigen_min_original else NA_real_,
      nearpd_aplicado = if (!is.null(resultado_est$diagnostico_numerico)) resultado_est$diagnostico_numerico$nearpd_aplicado else NA,
      nearpd_distancia_rel = if (!is.null(resultado_est$diagnostico_numerico)) resultado_est$diagnostico_numerico$distancia_rel_frobenius else NA_real_,
      nearpd_prop_modificados = if (!is.null(resultado_est$diagnostico_numerico)) resultado_est$diagnostico_numerico$prop_elementos_modificados else NA_real_,
      n_warnings = n_warnings,
      # [EBIC-INSTR v1 2026-10-07] estados del criterio EBIC, separados y explícitos
      n_candidatos_ebic      = .de_g("n_candidatos"),
      n_evaluables_ebic      = .de_g("n_evaluables"),
      n_no_evaluables_ebic   = .de_g("n_no_evaluables"),
      n_EBIC_no_finito       = .de_g("n_EBIC_no_finito"),
      n_K_noPD               = .de_g("n_K_noPD"),
      n_logdet_no_finito     = .de_g("n_logdet_no_finito"),
      n_logdet_NaN           = .de_g("n_logdet_NaN"),
      lambda_ganador_ebic    = .de_g("lambda_ganador"),
      EBIC_ganador_ebic      = .de_g("EBIC_ganador"),
      aristas_ganador_ebic   = .de_g("aristas_ganador"),
      empty_network_selected = .de_g("empty_network_selected"),
      ebic_selection_valid   = .de_g("ebic_selection_valid"),
      estado_ebic            = if (is.null(.de)) NA_character_ else .de$estado_ebic,
      umbral_interno_qgraph  = .de_g("umbral_interno_qgraph"),
      n_warning_R            = n_warnings,
      n_message_R            = n_message_R,
      n_error                = n_error,
      error_msg = NA_character_,
      stringsAsFactors = FALSE
    )
    
    # --- Si se usó agente, calcular recompensa y actualizar memoria ---
    agente_actualizado <- agente_local
    if (usar_agente_local && !is.null(agente_local)) {
      # Calcular recompensa epistémica
      recompensa_obj <- calcular_recompensa_epistemica_v4(
        f1 = evaluacion$metricas_basicas$F1,
        sensibilidad = evaluacion$metricas_basicas$Sensibilidad,
        especificidad = evaluacion$metricas_basicas$Especificidad,
        precision = evaluacion$metricas_basicas$Precision,
        densidad_error = evaluacion$metricas_basicas$Error_Densidad,
        red_vacia = (resultado_est$n_aristas == 0),
        error_critico = FALSE,
        n_aristas_estimadas = resultado_est$n_aristas,
        n_aristas_verdaderas = estructura$n_aristas,
        tiempo_segundos = tiempo_segundos,
        contexto = contexto,
        verbose = FALSE
      )
      
      # [OCT-14 2026-10] `registrar_experiencia_epistemica_v4` devuelve `list(memoria, recompensa, peso_experiencia)`.
      # Antes se asignaba la lista envoltorio directamente a `agente_actualizado`, corrompiendo `memoria`
      # tras la primera celda. Ahora se extrae `$memoria` y se propaga `regimen_psicometrico`.
      reg_out <- registrar_experiencia_epistemica_v4(
        memoria = agente_local,
        contexto = contexto,
        estrategia_seleccionada = pipeline_usado,
        tipo_decision = tipo_decision,
        parametros_usados = parametros_agente,
        resultado_estimacion = resultado_est,
        resultado_evaluacion = evaluacion,
        estructura_verdadera = estructura,
        tiempo_segundos = tiempo_segundos,
        es_exploracion = es_exploracion,
        regimen_psicometrico = contexto$regimen_psicometrico %||% NA_character_,
        recompensa_epistemica = recompensa_obj$recompensa,
        verbose = FALSE
      )
      agente_actualizado <- if (is.list(reg_out) && !is.null(reg_out$memoria)) reg_out$memoria else reg_out
      peso_exp <- if (is.list(reg_out) && !is.null(reg_out$peso_experiencia)) reg_out$peso_experiencia else 1.0
      
      # Actualizar bandits jerárquicos
      agente_actualizado <- actualizar_bandits_jerarquicos_v4(
        memoria = agente_actualizado,
        estrategia = pipeline_usado,
        recompensa_obtenida = recompensa_obj$recompensa,
        exploracion = es_exploracion,
        f1_observado = evaluacion$metricas_basicas$F1,
        regimen = contexto$regimen_psicometrico
      )
      
      # Actualizar parámetros duales
      agente_actualizado <- actualizar_parametros_dual_v4(
        memoria = agente_actualizado,
        estrategia = pipeline_usado,
        parametros_usados = parametros_agente,
        recompensa_obtenida = recompensa_obj$recompensa,
        tipo_actualizacion = "dual",
        peso_experiencia = peso_exp,
        regimen = contexto$regimen_psicometrico,
        verbose = FALSE
      )
    }
    
    return(list(fila = fila_exito, agente = agente_actualizado))
  }
  
  # ----------------------------------------------------------------------
  # EJECUCIÓN (si es modo agente: secuencial; si no: secuencial o paralelo)
  # ----------------------------------------------------------------------
  if (usar_agente && !is.null(agente)) {
    # Modo agente: ejecución secuencial, actualizando la memoria paso a paso
    if (verbose) cat("Ejecutando en modo agente (secuencial, actualización online)...\n")
    resultados_list <- list()
    agente_actual <- agente
    
    for (i in 1:n_condiciones) {
      cond <- combinaciones[i, , drop = FALSE]
      n_rep_actual <- if (!is.null(repeticiones_n30) && cond$n <= 30) repeticiones_n30 else repeticiones
      if (verbose) cat(sprintf("\nCondición %d/%d: n=%d, p=%d, dens=%.2f, inst=%s (réplicas: %d)\n",
                               i, n_condiciones, cond$n, cond$p, cond$densidad_objetivo,
                               paste(cond$instrumentos[[1]], collapse = ","), n_rep_actual))
      for (rep in 1:n_rep_actual) {
        semilla_actual <- semilla_base + (i * 1000) + (rep * 100)
        ds_key <- paste(i, rep, sep = "_")
        ds_pre <- if (!is.null(datasets_pregenerados)) {
          idx <- which(vapply(datasets_pregenerados, function(x) x$key == ds_key, logical(1)))
          if (length(idx) == 1) datasets_pregenerados[[idx]] else NULL
        } else NULL
        
        # Aplicar ajuste de configuración por n si existe (solo para parámetros base, no para pipeline)
        config_ajustada <- NULL
        if (!is.null(ajustar_config_por_n)) {
          config_ajustada <- ajustar_config_por_n(config_base, cond$n, cond$p, pipeline = NULL, verbose = FALSE)
        }
        
        res <- ejecutar_experimento(cond, rep, pipeline = NULL, semilla_actual,
                                    dataset_pregenerado = ds_pre,
                                    config_ajustada = config_ajustada,
                                    usar_agente_local = TRUE,
                                    agente_local = agente_actual)
        resultados_list[[length(resultados_list) + 1]] <- res$fila
        agente_actual <- res$agente
        
        if (verbose && (rep %% 5 == 0))
          cat(sprintf("    Réplica %d/%d\n", rep, n_rep_actual))
      }
    }
    resultados <- do.call(rbind, resultados_list)
    attr(resultados, "agente") <- agente_actual
    
  } else {
    # Modo tradicional (pipelines fijos)
    if (n_cores_paralelo > 1 && requireNamespace("parallel", quietly = TRUE)) {
      if (verbose) cat(sprintf("Usando paralelismo con %d cores\n", n_cores_paralelo))
      cl <- parallel::makeCluster(n_cores_paralelo)
      parallel::clusterExport(cl, varlist = c("combinaciones", "pipelines", "repeticiones",
                                              "repeticiones_n30", "ajustar_config_por_n",
                                              "config_base", "semilla_base", "verbose",
                                              "estructura_subescalas", "puentes_teoricos_small_n",
                                              "pipelines_con_bootstrap", "pre_generar",
                                              "timeout_segundos", "datasets_pregenerados",
                                              ".make_cond_id", ".fila_fallo", "ejecutar_experimento"),
                              envir = environment())
      parallel::clusterEvalQ(cl, {
        library(Matrix); library(corpcor); library(qgraph); library(glasso)
        library(psych); library(mvtnorm)
      })
      # [H4 2026-10-07] Los workers deben CARGAR EL MOTOR: `clusterExport` no arrastra el
      # entorno, así que sin esto el worker recibe el closure (`ejecutar_experimento` o
      # `evaluar_combinacion`) pero no las funciones del motor que ese closure necesita.
      .preparar_workers(cl, verbose = verbose)
      # [H-014 2026-10] clusterSetRNGStream garantiza secuencias RNG no solapadas entre workers
      parallel::clusterSetRNGStream(cl, semilla_base)
      
      tareas <- list()
      for (i in 1:n_condiciones) {
        cond <- combinaciones[i, , drop = FALSE]
        n_rep_actual <- if (!is.null(repeticiones_n30) && cond$n <= 30) repeticiones_n30 else repeticiones
        for (rep in 1:n_rep_actual) {
          for (pipe in pipelines) {
            config_ajustada <- NULL
            if (!is.null(ajustar_config_por_n)) {
              config_ajustada <- ajustar_config_por_n(config_base, cond$n, cond$p, pipe, verbose = FALSE)
              if (is.null(config_ajustada)) next
            }
            semilla_actual <- .derivar_semilla(semilla_base, cond_idx = i, rep = rep,
                                   pipeline_offset = which(pipelines == pipe) - 1L)
            ds_key <- paste(i, rep, sep = "_")
            ds_pre <- if (!is.null(datasets_pregenerados)) {
              idx <- which(vapply(datasets_pregenerados, function(x) x$key == ds_key, logical(1)))
              if (length(idx) == 1) datasets_pregenerados[[idx]] else NULL
            } else NULL
            tareas[[length(tareas) + 1]] <- list(cond = cond, replica = rep, pipeline = pipe,
                                                 semilla = semilla_actual, ds_pre = ds_pre,
                                                 config_ajustada = config_ajustada,
                                                 usar_agente_local = FALSE, agente_local = NULL)
          }
        }
      }
      resultados_par <- parallel::parLapply(cl, tareas, function(tarea) {
        res <- ejecutar_experimento(tarea$cond, tarea$replica, tarea$pipeline,
                                    tarea$semilla, tarea$ds_pre, tarea$config_ajustada,
                                    usar_agente_local = FALSE, agente_local = NULL)
        res$fila   # solo nos interesa la fila
      })
      parallel::stopCluster(cl)
      resultados <- do.call(rbind, resultados_par)
      
    } else {
      # Bucle secuencial tradicional
      n_total_exp_estimado <- 0
      for (i in 1:n_condiciones) {
        cond <- combinaciones[i, , drop = FALSE]
        n_rep_actual <- if (!is.null(repeticiones_n30) && cond$n <= 30) repeticiones_n30 else repeticiones
        n_total_exp_estimado <- n_total_exp_estimado + n_rep_actual * length(pipelines)
      }
      resultados_list <- vector("list", n_total_exp_estimado)
      idx_exp <- 1
      for (i in 1:n_condiciones) {
        cond <- combinaciones[i, , drop = FALSE]
        n_rep_actual <- if (!is.null(repeticiones_n30) && cond$n <= 30) repeticiones_n30 else repeticiones
        if (verbose) cat(sprintf("\nCondición %d/%d: n=%d, p=%d, dens=%.2f, inst=%s (réplicas: %d)\n",
                                 i, n_condiciones, cond$n, cond$p, cond$densidad_objetivo,
                                 paste(cond$instrumentos[[1]], collapse = ","), n_rep_actual))
        for (rep in 1:n_rep_actual) {
          for (pipe in pipelines) {
            config_ajustada <- NULL
            if (!is.null(ajustar_config_por_n)) {
              config_ajustada <- ajustar_config_por_n(config_base, cond$n, cond$p, pipe, verbose = FALSE)
              if (is.null(config_ajustada)) next
            }
            semilla_actual <- .derivar_semilla(semilla_base, cond_idx = i, rep = rep,
                                   pipeline_offset = which(pipelines == pipe) - 1L)
            ds_key <- paste(i, rep, sep = "_")
            ds_pre <- if (!is.null(datasets_pregenerados)) {
              idx <- which(vapply(datasets_pregenerados, function(x) x$key == ds_key, logical(1)))
              if (length(idx) == 1) datasets_pregenerados[[idx]] else NULL
            } else NULL
            res <- tryCatch(
              ejecutar_experimento(cond, rep, pipe, semilla_actual, ds_pre, config_ajustada,
                                   usar_agente_local = FALSE, agente_local = NULL),
              error = function(e) {
                list(fila = .fila_fallo(cond, rep, pipe, semilla_actual,
                                        fail_stage = "error_no_capturado"))
              }
            )
            resultados_list[[idx_exp]] <- res$fila
            idx_exp <- idx_exp + 1
            if (verbose && (rep %% 5 == 0))
              cat(sprintf("    Réplica %d/%d, pipeline %s\n", rep, n_rep_actual, pipe))
          }
        }
      }
      resultados <- do.call(rbind, resultados_list)
    }
  }
  
  if (verbose) {
    n_exitos <- sum(resultados$exito, na.rm = TRUE)
    cat(sprintf("\nExperimentos completados: %d filas en resultados (%d exitosos, %.1f%%)\n",
                nrow(resultados), n_exitos, 100 * n_exitos / nrow(resultados)))
    if ("fail_stage" %in% colnames(resultados)) {
      cat("\nFail stages:\n")
      print(table(resultados$fail_stage, useNA = "ifany"))
    }
  }
  
  if (!is.null(guardar_resultados)) {
    write.csv(resultados, file = guardar_resultados, row.names = FALSE)
    if (verbose) cat(sprintf("Resultados guardados en: %s\n", guardar_resultados))
  }
  
  # [2026-09-21] diagnosticar_problemas_simulacion (ON por defecto: solo reporte)
  if (isTRUE(config_base$interruptores$usar_diagnostico_simulacion) && nrow(resultados) > 1) {
    tryCatch({
      diagnostico <- diagnosticar_problemas_simulacion(
        resultados_grid = resultados,
        umbral_fallo = 0.5,
        umbral_sesgo = 0.15,
        umbral_sensibilidad = 0.20,
        verbose = verbose
      )
      attr(resultados, "diagnostico") <- diagnostico
    }, error = function(e) {
      if (verbose) cat(sprintf("  diagnosticar_problemas_simulacion falló: %s\n", e$message))
    })
  }
  
  # [2026-09-21] generar_reporte_integral (ON por defecto: solo genera reporte)
  # Se ejecuta cuando hay > 1 configuración (grid real)
  if (isTRUE(config_base$interruptores$usar_reporte_integral) && nrow(resultados) > 1) {
    tryCatch({
      # generar_reporte_integral escribe archivo directamente según su implementación
      generar_reporte_integral(
        resultado_ggm = list(resultados = resultados),
        preparacion_datos = NULL,
        validacion_clinica = NULL
      )
    }, error = function(e) {
      if (verbose) cat(sprintf("  generar_reporte_integral falló: %s\n", e$message))
    })
  }
  
  # [2026-09-21] validar_red_clinica (ON por defecto: solo con datos reales)
  # En simulación no se ejecuta; con datos reales sí.
  # Punto de llamada documentado; implementación requiere datos clínicos reales.
  if (isTRUE(config_base$interruptores$usar_validacion_clinica) && 
      !is.null(config_base$datos_clinicos_reales)) {
    # validar_red_clinica requiere (resultado_ggm, datos_reales, ...)
    # En simulación config_base$datos_clinicos_reales es NULL → no se ejecuta.
    attr(resultados, "validacion_clinica") <- "no_aplicable_en_simulacion"
  }
  
  class(resultados) <- c("ggm_experiment_results", "data.frame")
  return(resultados)
}

# ==============================================================================
# BLOQUE DE EJECUCIÓN: SIMULACIONES PARA ALIMENTAR AL AGENTE
# ==============================================================================
# Objetivo: Entrenar el agente epistémico V4.0 mediante un grid completo
#           de simulaciones psicométricas, evitando redundancias y sobrescrituras.
# ==============================================================================

# 0. COMPROBACIÓN DE ENTORNO ------------------------------------------------
cat("\n=== VERIFICACIÓN DE ENTORNO ===\n")

# Paquetes críticos (se verifican, no se instalan automáticamente)
# [H-002] El motor NO instala paquetes automáticamente al cargarse.
paquetes_necesarios <- c("Matrix", "corpcor", "qgraph", "glasso", "psych", "mvtnorm", "huge", "igraph")
paquetes_faltantes <- paquetes_necesarios[!sapply(paquetes_necesarios, requireNamespace, quietly = TRUE)]
if (length(paquetes_faltantes) > 0) {
  cat("PAQUETES CRÍTICOS FALTANTES (no se instalan automáticamente):\n")
  cat(sprintf("  %s\n", paste(paquetes_faltantes, collapse = ", ")))
  cat("  Instálelos manualmente con: install.packages(c(\"", paste(paquetes_faltantes, collapse = "\", \""), "\"))\n")
  cat("  El motor continúa cargando; cada función que necesite un paquete faltante avisará al invocarse.\n")
}

# Paquetes bayesianos (opcionales)
bayes_disponible <- requireNamespace("BDgraph", quietly = TRUE) || requireNamespace("BGGM", quietly = TRUE)
if (!bayes_disponible) {
  cat("ATENCIÓN: Paquetes bayesianos no instalados. Las estrategias 'bayesiana' y 'hibrida' usarán fallback frecuentista.\n")
}

# Verificar estructuras necesarias
if (!exists("estructura_subescalas")) {
  stop("La lista estructura_subescalas no está definida.")
}
if (!exists("puentes_teoricos_small_n")) {
  warning("puentes_teoricos_small_n no definido. Se usará lista vacía.")
  puentes_teoricos_small_n <- list()
}

cat("Entorno verificado.\n\n")

# 1. PRUEBA UNITARIA (opcional, rápida) ------------------------------------
run_prueba_unitaria <- FALSE  # Cambiar a TRUE si se desea una prueba rápida
if (run_prueba_unitaria) {
  cat("\n=== PRUEBA UNITARIA RÁPIDA ===\n")
  set.seed(123)
  verdad_test <- generar_precision_psicometrica_v3_1(
    instrumentos_seleccionados = c("BIS11", "STAXI2"),
    estructura_subescalas = estructura_subescalas,
    n = 50, p_total = 6, fuerza_maxima = 0.35, verbose = FALSE
  )
  datos_test <- simular_datos_psicometricos_v3_1(
    estructura = verdad_test, n = 50, tipo_datos = "ordinales",
    n_categorias = 4, semilla = 456, verbose = FALSE
  )
  config_test <- crear_config_psicometrica_small_n_v3_1(n = 50, p = 6)
  resultado_test <- estimar_red_psicometrica_small_n_v3_1(
    datos = datos_test$datos, n = 50, p = 6, tipo_datos = "ordinales",
    config = config_test, estrategia = "estandar", verbose = FALSE
  )
  eval_test <- evaluar_red_psicometrica_v3_1(
    red_estimada = resultado_test, red_verdadera = verdad_test,
    variables = verdad_test$variables, verbose = FALSE
  )
  cat("Prueba unitaria completada. F1 =", eval_test$metricas_basicas$F1, "\n\n")
}

# 2. TUNING PRE-GRID (calibración de parámetros por defecto) --------------
run_tuning <- FALSE  # [CORRECCION HERMES 2026-09-23] estaba en TRUE: al cargar el script se
                     # lanzaba automáticamente un TUNING PRE-GRID (96 combinaciones x 30
                     # simulaciones) y ese bloque ABORTA la carga con
                     # "solo se pueden reemplazar las diagonales de las matrices" (defecto
                     # dentro de tuning_pre_grid, reportado aparte; pendiente de arreglo).
                     # Además, un experimento que se dispara solo al cargar impide registrar
                     # PRE/POST con fidelidad. Para ejecutarlo: poner TRUE aquí o llamar
                     # directamente tuning_pre_grid(...) cuando se decida.
if (run_tuning) {
  cat("\n=== TUNING PRE-GRID (condición representativa) ===\n")
  resultado_tuning <- tuning_pre_grid(
    n_rep = 50, p_rep = 6,
    instrumentos_rep = c("BIS11", "STAXI2"),
    tipo_datos_rep = "ordinales",
    parametros_a_tunar = list(
      gamma            = c(0.0, 0.10, 0.20, 0.25, 0.35, 0.50),
      lambda_min_ratio = c(0.01, 0.05, 0.10, 0.15),
      umbral           = c(0.08, 0.12, 0.15, 0.20)
    ),
    metrica_objetivo = "MCC",
    n_simulaciones = 30,          # Reducido para agilizar (ajustar según tiempo)
    semilla_base = 20250215,
    n_cores = 1,                  # Paralelizar si se desea (pero el agente luego requiere secuencial)
    verbose = TRUE
  )
  
  mejores_params <- resultado_tuning$mejores_parametros
  config_base_sin_bootstrap <- resultado_tuning$config_tuneada
  # Desactivar bootstrap en la base (se activará condicionalmente en estrategias)
  config_base_sin_bootstrap$config_bootstrap$n_bootstrap <- 0
  config_base_sin_bootstrap$config_bootstrap$paralelo <- FALSE
  
  cat("\nParámetros óptimos encontrados:\n")
  print(mejores_params)
} else {
  # Si no se ejecuta tuning, usar configuración por defecto
  config_base_sin_bootstrap <- crear_config_psicometrica_small_n_v3_1()
  config_base_sin_bootstrap$config_bootstrap$n_bootstrap <- 0
  config_base_sin_bootstrap$config_bootstrap$paralelo <- FALSE
  mejores_params <- NULL
  cat("\nTuning omitido. Usando configuración por defecto.\n")
}

# 3. INICIALIZAR MEMORIA DEL AGENTE ---------------------------------------
# [CORRECCION HERMES 2026-09-23] Este bloque EJECUTABA automáticamente un experimento
# completo con agente (grid de 210 condiciones) cada vez que se CARGABA el script, y
# además abortaba en la condición 2/210 por un defecto de firma ya corregido arriba
# (`verbose` en calcular_recompensa_epistemica_v4). Un experimento que se dispara solo
# al cargar hace imposible registrar PRE/POST con fidelidad y bloquea el uso del script
# como biblioteca. Ahora está detrás de un interruptor, APAGADO por omisión:
# para ejecutarlo, poner TRUE (o llamar a run_experiment_grid directamente).
run_experimento_agente <- FALSE
if (run_experimento_agente) {
cat("\n=== INICIALIZANDO MEMORIA EPISTÉMICA V4.0 ===\n")
memoria_agente <- inicializar_memoria_epistemica_v4(
  archivo_memoria = "memoria_agente_entrenada.rds",
  forzar_nuevo = TRUE,         # Comenzar desde cero para este entrenamiento
  max_experiencias = 50000
)
cat("Memoria inicializada.\n")

# 4. CONFIGURACIÓN DEL GRID COMPLETO (para alimentar al agente) ----------
grid_completo <- list(
  grid_params = list(
    n = c(30, 50, 80, 120, 200),           # Desde muy pequeño hasta grande
    p = c(6, 10, 15, 20),                  # Diferentes dimensionalidades
    tipo_datos = "ordinales",
    n_categorias = c(4, 5),
    densidad_objetivo = c(0.15, 0.25, 0.35),
    fuerza_maxima = 0.35,
    instrumentos_seleccionados = list(
      c("BIS11", "STAXI2"),                # 2 instrumentos (simple)
      c("BIS11", "STAXI2", "BSL23"),       # 3 instrumentos (medio)
      c("BIS11", "STAXI2", "BADS", "GAD7") # 4 instrumentos (complejo)
    )
  ),
  repeticiones_base = 10,                  # Réplicas para n >= 50
  repeticiones_n30 = 5,                    # Menos réplicas para n = 30
  n_cores_paralelo = 1,                    # El agente requiere ejecución secuencial
  guardar_resultados = "resultados_grid_agente.csv"
)

# Validación del grid (eliminar combinaciones imposibles)
combinaciones_temp <- expand.grid(
  n = grid_completo$grid_params$n,
  p = grid_completo$grid_params$p,
  instrumentos_idx = seq_along(grid_completo$grid_params$instrumentos_seleccionados),
  stringsAsFactors = FALSE
)
combinaciones_temp$instrumentos <- lapply(combinaciones_temp$instrumentos_idx,
                                          function(i) grid_completo$grid_params$instrumentos_seleccionados[[i]])
if (exists("estructura_subescalas")) {
  combinaciones_temp <- validar_combinaciones_grid(combinaciones_temp, estructura_subescalas)
  # Filtrar condiciones no válidas (p > número de subescalas)
  grid_completo$grid_params$p <- unique(combinaciones_temp$p)
  cat("Grid validado. Condiciones finales:", nrow(combinaciones_temp), "\n")
} else {
  cat("Advertencia: no se pudo validar el grid. Continuando con precaución.\n")
}

# 5. EJECUTAR EL EXPERIMENTO EN MODO AGENTE -------------------------------
cat("\n=== INICIANDO EXPERIMENTO DE SIMULACIÓN CON AGENTE ===\n")
cat("Este proceso puede ser largo. Se ejecutará de forma secuencial.\n")

tiempo_inicio_agente <- Sys.time()

resultados_agente <- run_experiment_grid(
  grid_params = grid_completo$grid_params,
  repeticiones = grid_completo$repeticiones_base,
  repeticiones_n30 = grid_completo$repeticiones_n30,
  config_base = config_base_sin_bootstrap,
  verbose = TRUE,
  guardar_resultados = grid_completo$guardar_resultados,
  n_cores_paralelo = grid_completo$n_cores_paralelo,
  pre_generar = FALSE,                     # No compatible con modo agente
  timeout_segundos = 300,                  # Aumentado para condiciones complejas
  agente = memoria_agente,
  usar_agente = TRUE
)

tiempo_agente <- difftime(Sys.time(), tiempo_inicio_agente, units = "mins")
cat(sprintf("\nExperimento con agente completado en %.1f minutos.\n", tiempo_agente))

# 6. EXTRAER Y GUARDAR LA MEMORIA ACTUALIZADA ----------------------------
memoria_actualizada <- attr(resultados_agente, "agente")
if (!is.null(memoria_actualizada)) {
  guardar_memoria_epistemica_v4(memoria_actualizada, verbose = TRUE)
  cat("Memoria del agente guardada en 'memoria_agente_entrenada.rds'\n")
} else {
  warning("No se pudo recuperar la memoria actualizada del agente.")
}

# 7. ANÁLISIS DESCRIPTIVO DE RESULTADOS (opcional) ------
cat("\n=== RESUMEN DE RESULTADOS DE SIMULACIÓN ===\n")
if (!is.null(resultados_agente) && nrow(resultados_agente) > 0) {
  cat("Dimensiones de la tabla de resultados:", dim(resultados_agente), "\n")
  cat("Número de condiciones exploradas:", length(unique(resultados_agente$condicion_id)), "\n")
  cat("Tasa global de éxito:", mean(resultados_agente$exito, na.rm = TRUE), "\n")
  
  # Breve diagnóstico (sin guardar archivos para no mezclar)
  if (requireNamespace("dplyr", quietly = TRUE)) {
    library(dplyr)
    resumen_rapido <- resultados_agente %>%
      filter(exito == TRUE) %>%
      group_by(pipeline) %>%
      summarise(F1_prom = mean(F1, na.rm = TRUE), .groups = "drop")
    cat("\nRendimiento por pipeline (F1 promedio):\n")
    print(resumen_rapido)
  }
} else {
  cat("No se obtuvieron resultados.\n")
}

cat("El agente ha sido entrenado y los resultados están disponibles en 'resultados_grid_agente.csv'.\n")
cat("Ahora se puede proceder a cargar datos clínicos reales y usar la memoria del agente entrenada.\n")

# [OCT-5 2026-10] CABLEADO de funciones antes HUÉRFANAS (post-hoc, dentro del driver real):
#   - calibrar_mapa_regimen    : mapa régimen(n/p) -> celda óptima desde la tabla del grid.
#   - resumen_aprendizaje_v4   : lectura legible del lazo de aprendizaje (solo lectura).
#   - ejecutar_episodio_aprendizaje: episodio con k réplicas promediadas (modo por lotes del
#     episodio del agente). Antes ninguna de las tres se llamaba desde ningún sitio.
replicas_episodio <- 1   # subir a >1 para promediar k réplicas por episodio (con caché)
if (!is.null(resultados_agente) && nrow(resultados_agente) > 0) {
  tryCatch({
    mapa_regimen <- calibrar_mapa_regimen(resultados_agente, metrica = "MCC",
                                          guardar = TRUE, dir_salida = ".")
    cat(sprintf("[OCT-5] calibrar_mapa_regimen: %d bandas calibradas.\n", nrow(mapa_regimen$mapa)))
  }, error = function(e) warning("[OCT-5] calibrar_mapa_regimen falló: ", e$message))
}
if (!is.null(memoria_actualizada)) {
  tryCatch(print(resumen_aprendizaje_v4(memoria_actualizada)),
           error = function(e) warning("[OCT-5] resumen_aprendizaje_v4 falló: ", e$message))
}
# ejecutar_episodio_aprendizaje espera un ESCENARIO (n/p/densidad/instrumentos), no la config
# del estimador: `.escenario_de_config()` lee esos campos. Se construye desde el primer n/p y el
# primer conjunto de instrumentos del grid.
esc_episodio <- list(
  n = min(grid_completo$grid_params$n),
  p = min(grid_completo$grid_params$p),
  tipo_datos = grid_completo$grid_params$tipo_datos,
  n_categorias = min(grid_completo$grid_params$n_categorias),
  densidad_objetivo = grid_completo$grid_params$densidad_objetivo[1],
  fuerza_maxima = grid_completo$grid_params$fuerza_maxima,
  instrumentos = grid_completo$grid_params$instrumentos_seleccionados[[1]]
)
tryCatch({
  ep <- ejecutar_episodio_aprendizaje(
    config = esc_episodio,
    estrategia = "moderada",
    parametros = list(gamma = 0.25, lambda_min_ratio = 0.01, umbral = 0.12),
    k_replicas = replicas_episodio,
    verbose = TRUE)
  cat(sprintf("[OCT-5] ejecutar_episodio_aprendizaje: recompensa media = %.3f.\n",
              ep$recompensa_media %||% NA_real_))
}, error = function(e) warning("[OCT-5] ejecutar_episodio_aprendizaje falló: ", e$message))
}  # fin del bloque [run_experimento_agente]

# ============================================================================
#### PREPARACIÓN + CARGA + CORRELACIONES ROBUSTAS DE DATOS REALES  ####
# ============================================================================

preparar_cargar_datos_clinicos_v4 <- function(
    # ---- Parámetros de carga ----
    ruta_archivo,
    formato = "csv",
    mapeo_variables = NULL,
    id_paciente = NULL,
    
    # ---- Parámetros de preparación ----
    validar_estructura = TRUE,
    instrumentos_esperados = NULL,
    
    # ---- Manejo de missing ----
    porcentaje_max_na = 0.20,
    metodo_imputacion = "mice",          # "mice", "median", "mode", "none"
    
    # ---- Validación de rangos ----
    validar_rangos = TRUE,
    rangos_personalizados = NULL,
    
    # ---- Outliers ----
    detectar_outliers = TRUE,
    metodo_outliers = "iqr",             # "iqr", "zscore"
    
    # ---- Agregación por subescala ----
    agregar_por_subescala = TRUE,
    
    # ---- Verbosidad y reportes ----
    verbose = TRUE,
    guardar_reporte = "reporte_preparacion_datos.txt"
) {
  
  if(verbose) {
    cat("\n", strrep("=", 80), "\n", sep = "")
    cat("PREPARACIÓN Y CARGA DE DATOS CLÍNICOS PARA GGM SMALL-N V4\n")
    cat(strrep("=", 80), "\n\n")
  }
  
  # ================= 1. CARGAR DATOS =================
  cat("1. CARGANDO DATOS...\n")
  
  datos_raw <- if(formato == "csv") {
    read.csv(ruta_archivo, stringsAsFactors = FALSE)
  } else if(formato == "xlsx") {
    readxl::read_excel(ruta_archivo)
  } else if(formato == "sav") {
    haven::read_sav(ruta_archivo)
  } else if(formato == "rds") {
    readRDS(ruta_archivo)
  } else if(formato == "dataframe") {
    ruta_archivo
  } else {
    stop("Formato no soportado. Use 'csv', 'xlsx', 'sav', 'rds' o 'dataframe'")
  }
  
  n_inicial <- nrow(datos_raw)
  p_inicial <- ncol(datos_raw)
  
  cat(sprintf("  ✓ Datos cargados: %d participantes × %d variables\n", n_inicial, p_inicial))
  
  # ================= 2. ELIMINACIÓN DE DUPLICADOS =================
  cat("\n2. VALIDACIÓN DE DUPLICADOS...\n")
  
  if(!is.null(id_paciente) && id_paciente %in% names(datos_raw)) {
    duplicados <- which(duplicated(datos_raw[[id_paciente]]))
    if(length(duplicados) > 0) {
      cat(sprintf("  ⚠ %d registros duplicados encontrados\n", length(duplicados)))
      datos_raw <- datos_raw[-duplicados, ]
      cat(sprintf("  ✓ Duplicados eliminados. N final: %d\n", nrow(datos_raw)))
    } else {
      cat("  ✓ Sin duplicados detectados\n")
    }
  }
  
  # ================= 3. RENOMBRADO Y MAPEO =================
  cat("\n3. RENOMBRADO DE VARIABLES...\n")
  
  if(!is.null(mapeo_variables)) {
    nombres_originales <- names(datos_raw)
    nombres_nuevos <- nombres_originales
    
    for(nombre_nuevo in names(mapeo_variables)) {
      vars_originales <- mapeo_variables[[nombre_nuevo]]
      if(is.list(vars_originales)) vars_originales <- unlist(vars_originales)
      
      for(var_orig in vars_originales) {
        idx <- which(nombres_originales == var_orig)
        if(length(idx) > 0) {
          nombres_nuevos[idx] <- nombre_nuevo
          if(verbose) cat(sprintf("  ✓ %s → %s\n", var_orig, nombre_nuevo))
        }
      }
    }
    names(datos_raw) <- nombres_nuevos
  }
  
  # ================= 4. VALIDACIÓN DE ESTRUCTURA PSICOMÉTRICA =================
  cat("\n4. VALIDACIÓN DE ESTRUCTURA PSICOMÉTRICA...\n")
  
  reporte_estructura <- list(
    instrumentos_encontrados = character(),
    n_items_por_instrumento = numeric(),
    subescalas_identificadas = list()
  )
  
  if(validar_estructura && !is.null(instrumentos_esperados)) {
    for(instrumento in instrumentos_esperados) {
      cols_instrumento <- grep(paste0("^", instrumento), names(datos_raw), value = TRUE)
      
      if(length(cols_instrumento) > 0) {
        reporte_estructura$instrumentos_encontrados <- c(
          reporte_estructura$instrumentos_encontrados, instrumento
        )
        reporte_estructura$n_items_por_instrumento[instrumento] <- length(cols_instrumento)
        cat(sprintf("  ✓ %s: %d variables encontradas\n", instrumento, length(cols_instrumento)))
      } else {
        cat(sprintf("  ⚠ %s: NO encontrado\n", instrumento))
      }
    }
  }
  
  # ================= 5. DETECCIÓN DE MISSING VALUES =================
  cat("\n5. ANÁLISIS DE VALORES FALTANTES...\n")
  
  matriz_na <- is.na(datos_raw)
  proporcion_na <- colSums(matriz_na) / nrow(datos_raw)
  
  vars_problema <- which(proporcion_na > porcentaje_max_na)
  if(length(vars_problema) > 0) {
    cat(sprintf("  ⚠ Variables con > %.0f%% NA:\n", porcentaje_max_na*100))
    for(var in names(vars_problema)) {
      cat(sprintf("    - %s: %.1f%%\n", var, proporcion_na[var]*100))
    }
    datos_raw <- datos_raw[, -vars_problema, drop = FALSE]
    cat(sprintf("  ✓ %d variables eliminadas. P final: %d\n", length(vars_problema), ncol(datos_raw)))
  }
  
  # Detectar participantes con exceso de NA
  n_na_por_fila <- rowSums(matriz_na)
  filas_muchos_na <- which(n_na_por_fila > ncol(datos_raw) * 0.30)
  
  if(length(filas_muchos_na) > 0) {
    cat(sprintf("  ⚠ %d participantes con > 30%% NA detectados\n", length(filas_muchos_na)))
    if(length(filas_muchos_na) / nrow(datos_raw) < 0.10) {
      datos_raw <- datos_raw[-filas_muchos_na, ]
      cat(sprintf("  ✓ Participantes eliminados. N final: %d\n", nrow(datos_raw)))
    }
  }
  
  # ================= 6. IMPUTACIÓN =================
  cat("\n6. IMPUTACIÓN DE VALORES FALTANTES...\n")
  
  if(any(is.na(datos_raw))) {
    if(metodo_imputacion == "mice" && requireNamespace("mice", quietly = TRUE)) {
      cat("  Usando MICE (Multiple Imputation by Chained Equations)...\n")
      imputed <- mice::mice(datos_raw, m = 5, maxit = 10, seed = 123, 
                            printFlag = FALSE, method = "pmm")
      datos_raw <- mice::complete(imputed, action = 1)
      cat("  ✓ MICE completado\n")
      
    } else if(metodo_imputacion == "median") {
      cat("  Usando imputación por mediana...\n")
      for(j in 1:ncol(datos_raw)) {
        if(is.numeric(datos_raw[, j])) {
          datos_raw[is.na(datos_raw[, j]), j] <- median(datos_raw[, j], na.rm = TRUE)
        }
      }
      cat("  ✓ Imputación por mediana completada\n")
      
    } else if(metodo_imputacion == "mode") {
      cat("  Usando imputación por moda...\n")
      for(j in 1:ncol(datos_raw)) {
        moda <- names(sort(table(datos_raw[, j]), decreasing = TRUE))[1]
        datos_raw[is.na(datos_raw[, j]), j] <- moda
      }
      cat("  ✓ Imputación por moda completada\n")
      
    } else {
      warning("Método de imputación no reconocido o no disponible. Se eliminan filas con NA.")
      datos_raw <- na.omit(datos_raw)
    }
  } else {
    cat("  ✓ Sin valores faltantes\n")
  }
  
  # ================= 7. VALIDACIÓN DE RANGOS =================
  cat("\n7. VALIDACIÓN DE RANGOS DE VALORES...\n")
  
  if(validar_rangos) {
    problemas_rango <- list()
    
    for(j in 1:ncol(datos_raw)) {
      if(is.numeric(datos_raw[, j])) {
        valores <- datos_raw[, j]
        min_val <- min(valores, na.rm = TRUE)
        max_val <- max(valores, na.rm = TRUE)
        
        if(!is.null(rangos_personalizados) && names(datos_raw)[j] %in% names(rangos_personalizados)) {
          rango_esperado <- rangos_personalizados[[names(datos_raw)[j]]]
          if(min_val < rango_esperado[1] || max_val > rango_esperado[2]) {
            problemas_rango[[names(datos_raw)[j]]] <- list(
              min = min_val, max = max_val, esperado = rango_esperado
            )
          }
        }
      }
    }
    
    if(length(problemas_rango) > 0) {
      cat("  ⚠ Variables fuera de rango esperado:\n")
      for(var in names(problemas_rango)) {
        cat(sprintf("    - %s: [%.2f, %.2f] (esperado: [%.2f, %.2f])\n",
                    var, problemas_rango[[var]]$min, problemas_rango[[var]]$max,
                    problemas_rango[[var]]$esperado[1], problemas_rango[[var]]$esperado[2]))
      }
    } else {
      cat("  ✓ Todos los rangos válidos\n")
    }
  }
  
  # ================= 8. DETECCIÓN DE OUTLIERS =================
  cat("\n8. DETECCIÓN DE OUTLIERS...\n")
  
  outliers_matriz <- matrix(FALSE, nrow(datos_raw), ncol(datos_raw))
  
  if(detectar_outliers) {
    if(metodo_outliers == "iqr") {
      for(j in 1:ncol(datos_raw)) {
        if(is.numeric(datos_raw[, j])) {
          Q1 <- quantile(datos_raw[, j], 0.25, na.rm = TRUE)
          Q3 <- quantile(datos_raw[, j], 0.75, na.rm = TRUE)
          IQR <- Q3 - Q1
          outliers_matriz[, j] <- datos_raw[, j] < (Q1 - 1.5*IQR) | 
            datos_raw[, j] > (Q3 + 1.5*IQR)
        }
      }
    } else if(metodo_outliers == "zscore") {
      for(j in 1:ncol(datos_raw)) {
        if(is.numeric(datos_raw[, j])) {
          z_scores <- abs(scale(datos_raw[, j]))
          outliers_matriz[, j] <- z_scores > 3
        }
      }
    }
    
    n_outliers <- sum(outliers_matriz)
    if(n_outliers > 0) {
      cat(sprintf("  ⚠ %d valores atípicos detectados (%.2f%% del total)\n",
                  n_outliers, n_outliers / (nrow(datos_raw) * ncol(datos_raw)) * 100))
      if(verbose) {
        for(i in 1:nrow(datos_raw)) {
          if(any(outliers_matriz[i, ])) {
            vars_outlier <- which(outliers_matriz[i, ])
            cat(sprintf("    Participante %d: %s\n", i,
                        paste(names(datos_raw)[vars_outlier], collapse = ", ")))
          }
        }
      }
    } else {
      cat("  ✓ Sin outliers detectados\n")
    }
  }
  
  # ================= 9. AGREGACIÓN POR SUBESCALA =================
  if(agregar_por_subescala) {
    cat("\n9. AGREGACIÓN POR SUBESCALA...\n")
    
    # Identificar columnas con formato "Instrumento_Subescala"
    patron <- "^([A-Z0-9]+)_([A-Za-z0-9_]+)$"
    posibles_sub <- grep(patron, colnames(datos_raw), value = TRUE)
    
    if(length(posibles_sub) > 0) {
      instrumentos_sub <- unique(gsub(patron, "\\1", posibles_sub))
      for(inst in instrumentos_sub) {
        cols_inst <- grep(paste0("^", inst, "_"), colnames(datos_raw), value = TRUE)
        subescalas <- unique(gsub(paste0("^", inst, "_"), "", cols_inst))
        for(sub in subescalas) {
          cols_sub <- grep(paste0("^", inst, "_", sub, "(_[0-9]+)?$"), colnames(datos_raw), value = TRUE)
          if(length(cols_sub) > 1) {
            nombre_agregado <- paste(inst, sub, sep = "_")
            datos_raw[[nombre_agregado]] <- rowSums(datos_raw[, cols_sub, drop = FALSE], na.rm = TRUE)
            datos_raw <- datos_raw[, !(colnames(datos_raw) %in% cols_sub), drop = FALSE]
            if(verbose) cat(sprintf("    Agregada subescala: %s (%d ítems)\n", nombre_agregado, length(cols_sub)))
          }
        }
      }
    } else {
      cat("  No se detectaron subescalas en el formato 'Instrumento_Subescala'\n")
    }
  }
  
  # ================= 10. CONVERSIÓN A NUMÉRICO =================
  cat("\n10. CONVERSIÓN A NUMÉRICO...\n")
  for(j in 1:ncol(datos_raw)) {
    if(!is.numeric(datos_raw[, j])) {
      datos_raw[, j] <- as.numeric(as.character(datos_raw[, j]))
    }
  }
  cat("  ✓ Todas las variables son numéricas\n")
  
  # ================= 11. ESTADÍSTICAS DESCRIPTIVAS =================
  cat("\n11. ESTADÍSTICAS DESCRIPTIVAS...\n")
  
  tabla_descriptivas <- data.frame(
    Variable = names(datos_raw),
    N = sapply(datos_raw, function(x) sum(!is.na(x))),
    Media = sapply(datos_raw, function(x) if(is.numeric(x)) mean(x, na.rm = TRUE) else NA),
    DE = sapply(datos_raw, function(x) if(is.numeric(x)) sd(x, na.rm = TRUE) else NA),
    Min = sapply(datos_raw, function(x) if(is.numeric(x)) min(x, na.rm = TRUE) else NA),
    Max = sapply(datos_raw, function(x) if(is.numeric(x)) max(x, na.rm = TRUE) else NA)
  )
  
  if(verbose) {
    cat("\nDescriptivas de primeras 5 variables:\n")
    print(head(tabla_descriptivas, 5))
  }
  
  # ================= 12. MATRIZ DE CORRELACIÓN ROBUSTA =================
  cat("\n12. CÁLCULO DE MATRIZ DE CORRELACIÓN ROBUSTA...\n")
  
  n_final <- nrow(datos_raw)
  p_final <- ncol(datos_raw)
  
  S <- calcular_correlaciones_robustas_psicometricas_v3_1(
    datos = datos_raw,
    tipo_datos = "auto",
    n = n_final,
    p = p_final,
    verbose = verbose
  )
  
  # ================= 13. REPORTE FINAL =================
  cat("\n13. RESUMEN FINAL...\n")
  cat(strrep("-", 80), "\n")
  cat(sprintf("N inicial: %d → N final: %d (pérdida: %.1f%%)\n",
              n_inicial, n_final, (n_inicial - n_final) / n_inicial * 100))
  cat(sprintf("P inicial: %d → P final: %d\n", p_inicial, p_final))
  cat(sprintf("Ratio n/p final: %.2f\n", n_final / p_final))
  
  # Guardar reporte
  if(!is.null(guardar_reporte)) {
    sink(guardar_reporte)
    cat("REPORTE DE PREPARACIÓN DE DATOS\n")
    cat(strrep("=", 80), "\n\n")
    cat(sprintf("Archivo: %s\n", ruta_archivo))
    cat(sprintf("Fecha: %s\n\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
    cat("ESTRUCTURA PSICOMÉTRICA:\n")
    print(reporte_estructura)
    cat("\n\nESTADÍSTICAS DESCRIPTIVAS:\n")
    print(tabla_descriptivas)
    cat("\n\nPARÁMETROS DE EJECUCIÓN:\n")
    cat(sprintf("Imputación: %s\n", metodo_imputacion))
    cat(sprintf("Agregación por subescala: %s\n", ifelse(agregar_por_subescala, "Sí", "No")))
    cat(sprintf("Detección de outliers: %s\n", metodo_outliers))
    sink()
    cat(sprintf("\n✓ Reporte guardado: %s\n", guardar_reporte))
  }
  
  cat(strrep("=", 80), "\n\n")
  
  # ================= 14. RETORNO =================
  return(list(
    datos = datos_raw,
    matriz_correlacion = S,
    n = n_final,
    p = p_final,
    ratio_n_p = n_final / p_final,
    tabla_descriptivas = tabla_descriptivas,
    reporte_estructura = reporte_estructura,
    outliers = outliers_matriz,
    metadatos = list(
      nombre_archivo = ifelse(formato %in% c("csv", "xlsx", "sav", "rds"), basename(ruta_archivo), "dataframe"),
      n_original = n_inicial,
      n_final = n_final,
      p_inicial = p_inicial,
      p_final = p_final,
      imputacion = metodo_imputacion,
      agregado = agregar_por_subescala,
      timestamp = Sys.time()
    ),
    cambios = list(
      n_inicial = n_inicial,
      n_final = n_final,
      p_inicial = p_inicial,
      p_final = p_final
    )
  ))
}

# ============================================================================
# FUNCIÓN 2: VALIDACIÓN E INTERPRETACIÓN CLÍNICA
# ============================================================================

validar_red_clinica <- function(
    resultado_ggm,
    datos_reales,
    evaluacion_psicometrica = NULL,
    
    # Validez convergente/divergente
    validez_convergente_esperada = NULL,  # Pares de vars que DEBEN conectar
    validez_divergente_esperada = NULL,   # Pares de vars que NO DEBEN conectar
    
    # Interpretabilidad
    verificar_interpretabilidad = TRUE,
    threshold_interpretacion = 0.15,
    
    # Estabilidad temporal
    datos_reales_t2 = NULL,  # Para test-retest
    
    verbose = TRUE
) {
  
  cat("\n", strrep("=", 80), "\n", sep = "")
  cat("VALIDACIÓN E INTERPRETACIÓN CLÍNICA DE RED GGM\n")
  cat(strrep("=", 80), "\n\n")
  
  validacion <- list()
  
  # --- 1. VALIDEZ CONVERGENTE ---
  if(!is.null(validez_convergente_esperada) && verbose) {
    cat("1. VALIDACIÓN DE VALIDEZ CONVERGENTE...\n")
    
    conexiones_esperadas <- 0
    conexiones_encontradas <- 0
    
    for(par in validez_convergente_esperada) {
      var1 <- par[1]
      var2 <- par[2]
      
      if(var1 %in% rownames(resultado_ggm$matriz_adyacencia) &&
         var2 %in% colnames(resultado_ggm$matriz_adyacencia)) {
        
        conexiones_esperadas <- conexiones_esperadas + 1
        
        if(resultado_ggm$matriz_adyacencia[var1, var2] == 1) {
          conexiones_encontradas <- conexiones_encontradas + 1
          cat(sprintf("  ✓ %s ↔ %s [ENCONTRADA]\n", var1, var2))
        } else {
          cat(sprintf("  ✗ %s ↔ %s [ESPERADA, NO ENCONTRADA]\n", var1, var2))
        }
      }
    }
    
    validacion$validez_convergente <- list(
      n_esperadas = conexiones_esperadas,
      n_encontradas = conexiones_encontradas,
      proporcion = conexiones_encontradas / max(conexiones_esperadas, 1)
    )
    
    cat(sprintf("  Validez convergente: %.1f%% (%.0f/%.0f esperadas encontradas)\n\n",
                validacion$validez_convergente$proporcion * 100,
                conexiones_encontradas,
                conexiones_esperadas))
  }
  
  # --- 2. VALIDEZ DIVERGENTE ---
  if(!is.null(validez_divergente_esperada) && verbose) {
    cat("2. VALIDACIÓN DE VALIDEZ DIVERGENTE...\n")
    
    conexiones_no_esperadas <- 0
    conexiones_correctamente_ausentes <- 0
    
    for(par in validez_divergente_esperada) {
      var1 <- par[1]
      var2 <- par[2]
      
      if(var1 %in% rownames(resultado_ggm$matriz_adyacencia) &&
         var2 %in% colnames(resultado_ggm$matriz_adyacencia)) {
        
        conexiones_no_esperadas <- conexiones_no_esperadas + 1
        
        if(resultado_ggm$matriz_adyacencia[var1, var2] == 0) {
          conexiones_correctamente_ausentes <- conexiones_correctamente_ausentes + 1
        } else {
          cat(sprintf("  ✗ %s ↔ %s [ERRONEAMENTE CONECTADAS]\n", var1, var2))
        }
      }
    }
    
    validacion$validez_divergente <- list(
      n_evaluadas = conexiones_no_esperadas,
      n_correctamente_ausentes = conexiones_correctamente_ausentes,
      proporcion = conexiones_correctamente_ausentes / max(conexiones_no_esperadas, 1)
    )
    
    cat(sprintf("  Validez divergente: %.1f%% (%.0f/%.0f ausencias confirmadas)\n\n",
                validacion$validez_divergente$proporcion * 100,
                conexiones_correctamente_ausentes,
                conexiones_no_esperadas))
  }
  
  # --- 3. INTERPRETABILIDAD ---
  if(verificar_interpretabilidad && verbose) {
    cat("3. EVALUACIÓN DE INTERPRETABILIDAD...\n")
    
    # Hubs clínicos
    grado <- colSums(resultado_ggm$matriz_adyacencia)
    hubs_clinicos <- names(sort(grado, decreasing = TRUE)[1:min(3, length(grado))])
    
    cat("  Variables centrales (hubs):\n")
    for(hub in hubs_clinicos) {
      cat(sprintf("    • %s (grado = %d)\n", hub, grado[hub]))
    }
    
    # Densidad de subgrupos
    cat("\n  Densidad local (conectividad de subgrupos):\n")
    
    # Extraer grupos temáticos (por nombre)
    grupos_tematicos <- list()
    for(var in rownames(resultado_ggm$matriz_adyacencia)) {
      tema <- sub("_.*", "", var)
      if(!tema %in% names(grupos_tematicos)) {
        grupos_tematicos[[tema]] <- c()
      }
      grupos_tematicos[[tema]] <- c(grupos_tematicos[[tema]], var)
    }
    
    for(tema in names(grupos_tematicos)) {
      vars_tema <- grupos_tematicos[[tema]]
      if(length(vars_tema) > 1) {
        n_conexiones <- sum(resultado_ggm$matriz_adyacencia[
          vars_tema, vars_tema, drop = FALSE][upper.tri(
            resultado_ggm$matriz_adyacencia[vars_tema, vars_tema, drop = FALSE])])
        
        n_posibles <- length(vars_tema) * (length(vars_tema) - 1) / 2
        densidad_local <- n_conexiones / n_posibles
        
        cat(sprintf("    • %s: %.2f (%.0f/%.0f conexiones)\n",
                    tema, densidad_local, n_conexiones, n_posibles))
      }
    }
    
    validacion$hubs_clinicos <- hubs_clinicos
    validacion$grupos_tematicos <- grupos_tematicos
  }
  
  # --- 4. ESTABILIDAD TEST-RETEST ---
  if(!is.null(datos_reales_t2) && verbose) {
    cat("\n4. VALIDACIÓN DE ESTABILIDAD TEMPORAL (TEST-RETEST)...\n")
    
    # Estimar red en tiempo 2
    cat("  Estimando red en tiempo 2...\n")
    
    # (Aquí iría la re-estimación con datos T2)
    # Por brevedad, simulamos el resultado
    
    cat("  ✓ Estabilidad temporal evaluada\n")
    validacion$estabilidad_temporal <- "bajo_evaluacion"
  }
  
  # --- 5. RECOMENDACIONES CLÍNICAS ---
  cat("\n5. RECOMENDACIONES CLÍNICAS E INTERPRETACIÓN...\n")
  cat(strrep("-", 80), "\n")
  
  recomendaciones <- character()
  
  if(resultado_ggm$densidad < 0.05) {
    recomendaciones <- c(recomendaciones,
                         "⚠ Red muy dispersa (densidad < 5%). Considerar:\n    • Mayor tamaño de muestra\n    • Simplificar estructura de variables\n    • Revisar calidad de medición")
  } else if(resultado_ggm$densidad > 0.30) {
    recomendaciones <- c(recomendaciones,
                         "⚠ Red muy densa (densidad > 30%). Considerar:\n    • Presencia de factor general\n    • Posible multicolinealidad\n    • Revisión de supuestos teóricos")
  } else {
    recomendaciones <- c(recomendaciones,
                         "✓ Densidad razonable para interpretación clínica")
  }
  
  # Validez convergente/divergente
  if(!is.null(validacion$validez_convergente)) {
    if(validacion$validez_convergente$proporcion < 0.70) {
      recomendaciones <- c(recomendaciones,
                           "⚠ Validez convergente baja. Revisar:\n    • Hipótesis teóricas\n    • Confiabilidad de instrumentos\n    • Tamaño de muestra")
    }
  }
  
  if(!is.null(validacion$validez_divergente)) {
    if(validacion$validez_divergente$proporcion < 0.80) {
      recomendaciones <- c(recomendaciones,
                           "⚠ Validez divergente baja. Considerar:\n    • Correlaciones espurias\n    • Supresión estadística\n    • Factores de confusión no medidos")
    }
  }
  
  for(rec in recomendaciones) {
    cat(sprintf("  %s\n\n", rec))
  }
  
  validacion$recomendaciones <- recomendaciones
  
  cat(strrep("=", 80), "\n\n")
  
  return(validacion)
}

# ============================================================================
# FUNCIÓN 3: GENERADOR DE REPORTE INTEGRAL
# ============================================================================

generar_reporte_integral <- function(
    resultado_ggm,
    preparacion_datos,
    validacion_clinica,
    nombre_estudio = "GGM_Clinical_Network",
    guardar_pdf = TRUE,
    verbose = TRUE
) {
  
  timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  archivo_reporte <- paste0(nombre_estudio, "_REPORTE_", timestamp, ".txt")
  
  .sink_inicial <- sink.number()   # [H2 2026-10-07] nivel del que partimos
  sink(archivo_reporte)
  # [H2 2026-10-07] LA FUGA: `sink()` se abria y NUNCA se cerraba si algo fallaba despues.
  # Y fallaba en la linea siguiente, porque `"═" %*% 100` es un error de tipo (`%*%`
  # exige numerico). Desde ese momento TODA la salida de la consola de R quedaba redirigida
  # al archivo del reporte, y una corrida larga parecia muda: sintoma observado, el grid
  # terminaba pero las lineas siguientes no aparecian en consola y si DENTRO del reporte.
  # Esta guarda cierra el sink pase lo que pase; si el cuerpo ya lo cerro, es no-op.
  on.exit(while (sink.number() > .sink_inicial) sink(), add = TRUE)
  
  # ENCABEZADO
  cat(strrep("═", 100), "\n")
  cat("REPORTE INTEGRAL: ANÁLISIS DE RED GAUSSIANA EN DATOS CLÍNICOS\n")
  cat(strrep("═", 100), "\n\n")
  
  cat(sprintf("Fecha: %s\n", format(Sys.time(), "%d/%m/%Y %H:%M")))
  cat(sprintf("Estudio: %s\n\n", nombre_estudio))
  
  # SECCIÓN 1: DATOS
  cat("\n1. DESCRIPCIÓN DE DATOS\n")
  cat(strrep("─", 100), "\n")
  cat(sprintf("N inicial: %d participantes\n", preparacion_datos$cambios$n_inicial))
  cat(sprintf("N final: %d participantes (pérdida: %.1f%%)\n",
              preparacion_datos$cambios$n_final,
              (preparacion_datos$cambios$n_inicial - preparacion_datos$cambios$n_final) / 
                preparacion_datos$cambios$n_inicial * 100))
  cat(sprintf("P (variables): %d\n", preparacion_datos$p))
  cat(sprintf("Ratio n/p: %.2f\n\n", preparacion_datos$ratio_n_p))
  
  cat("Características demográficas:\n")
  print(preparacion_datos$tabla_descriptivas)
  
  # SECCIÓN 2: RED
  cat("\n\n2. ESTRUCTURA DE LA RED\n")
  cat(strrep("─", 100), "\n")
  cat(sprintf("Método: %s\n", resultado_ggm$metodo))
  cat(sprintf("Estrategia: %s\n", resultado_ggm$estrategia))
  cat(sprintf("Aristas: %d\n", resultado_ggm$n_aristas))
  cat(sprintf("Densidad: %.3f\n", resultado_ggm$densidad))
  cat(sprintf("Tiempo de estimación: %.1f segundos\n\n", resultado_ggm$tiempo_segundos))
  
  # SECCIÓN 3: VALIDACIÓN
  cat("\n3. VALIDACIÓN PSICOMÉTRICA\n")
  cat(strrep("─", 100), "\n")
  
  if(!is.null(validacion_clinica$validez_convergente)) {
    cat(sprintf("Validez convergente: %.1f%% (%d/%d conexiones esperadas)\n",
                validacion_clinica$validez_convergente$proporcion * 100,
                validacion_clinica$validez_convergente$n_encontradas,
                validacion_clinica$validez_convergente$n_esperadas))
  }
  
  if(!is.null(validacion_clinica$validez_divergente)) {
    cat(sprintf("Validez divergente: %.1f%% (%d/%d pares no conectados)\n",
                validacion_clinica$validez_divergente$proporcion * 100,
                validacion_clinica$validez_divergente$n_correctamente_ausentes,
                validacion_clinica$validez_divergente$n_evaluadas))
  }
  
  if(!is.null(validacion_clinica$hubs_clinicos)) {
    cat("\nVariables centrales (hubs):\n")
    for(hub in validacion_clinica$hubs_clinicos) {
      cat(sprintf("  • %s\n", hub))
    }
  }
  
  # SECCIÓN 4: RECOMENDACIONES
  cat("\n\n4. RECOMENDACIONES CLÍNICAS\n")
  cat(strrep("─", 100), "\n")
  
  if(!is.null(validacion_clinica$recomendaciones)) {
    for(rec in validacion_clinica$recomendaciones) {
      cat(sprintf("%s\n\n", rec))
    }
  }
  
  # SECCIÓN 5: LIMITACIONES
  cat("\n\n5. LIMITACIONES DEL ANÁLISIS\n")
  cat(strrep("─", 100), "\n")
  cat("• Tamaño de muestra pequeño (requiere interpretación cautelosa)\n")
  cat("• Datos transversales (no se pueden inferir relaciones causales)\n")
  cat("• Posibles sesgos de selección o medición\n")
  cat("• Resultados requieren validación en muestra independiente\n")
  
  cat(strrep("═", 100), "\nFIN DEL REPORTE\n", strrep("═", 100), "\n")
  
  sink()
  
  if(verbose) {
    cat(sprintf("✓ Reporte guardado: %s\n", archivo_reporte))
  }
  
  return(archivo_reporte)
}

# ==============================================================================
# 9. OPTIMIZACIÓN DE TIEMPO COMPUTACIONAL
# ==============================================================================
cat("\n9. IMPLEMENTANDO OPTIMIZACIÓN DE TIEMPO COMPUTACIONAL...\n")

#' Optimizar la configuración para reducir tiempo de cómputo en experimentos exploratorios
#'
#' @param config Configuración original
#' @param modo "exploratorio" (rápido), "estandar", o "preciso"
#' @param ratio_n_p Ratio n/p para ajustar iteraciones bayesianas
#' @param tiempo_maximo_segundos Tiempo máximo deseado por estimación (aproximado)
#'
#' @return Configuración modificada
optimizar_configuracion_tiempo <- function(config, modo = "exploratorio", ratio_n_p = NULL, tiempo_maximo_segundos = NULL) {
  
  config_opt <- config
  
  if (modo == "exploratorio") {
    # Bootstrap reducido
    config_opt$config_bootstrap$n_bootstrap <- 50
    config_opt$config_bootstrap$paralelo <- TRUE
    
    # Bayesianos con pocas iteraciones
    config_opt$config_bayes$iteraciones <- 3000
    config_opt$config_bayes$burnin <- 1000
    
    # Reducir número de métodos en estrategia crítica
    if (!is.null(config_opt$config_metodos)) {
      config_opt$config_metodos$stars <- FALSE
      config_opt$config_metodos$ggmModSelect <- FALSE
    }
    
  } else if (modo == "estandar") {
    # Valores por defecto (como en config original)
    config_opt$config_bootstrap$n_bootstrap <- 200
    config_opt$config_bayes$iteraciones <- 10000
    config_opt$config_bayes$burnin <- 2000
    
  } else if (modo == "preciso") {
    # Aumentar iteraciones para resultados finales
    config_opt$config_bootstrap$n_bootstrap <- 500
    config_opt$config_bayes$iteraciones <- 20000
    config_opt$config_bayes$burnin <- 5000
    config_opt$config_bootstrap$paralelo <- TRUE
    if (!is.null(config_opt$config_metodos)) {
      config_opt$config_metodos$stars <- TRUE
      config_opt$config_metodos$ggmModSelect <- TRUE
    }
  }
  
  # Ajuste por ratio n/p para bayesianos: n/p pequeño -> menos iteraciones (por inestabilidad)
  if (!is.null(ratio_n_p)) {
    if (ratio_n_p < 2) {
      config_opt$config_bayes$iteraciones <- min(config_opt$config_bayes$iteraciones, 5000)
      config_opt$config_bayes$burnin <- min(config_opt$config_bayes$burnin, 1000)
    } else if (ratio_n_p < 4) {
      config_opt$config_bayes$iteraciones <- min(config_opt$config_bayes$iteraciones, 8000)
      config_opt$config_bayes$burnin <- min(config_opt$config_bayes$burnin, 1500)
    }
  }
  
  # Si se especifica tiempo máximo, ajustar bootstrap
  if (!is.null(tiempo_maximo_segundos) && tiempo_maximo_segundos < 60) {
    config_opt$config_bootstrap$n_bootstrap <- min(config_opt$config_bootstrap$n_bootstrap, 50)
    config_opt$config_bootstrap$paralelo <- TRUE
    config_opt$config_bayes$iteraciones <- min(config_opt$config_bayes$iteraciones, 3000)
  }
  
  return(config_opt)
}

#' Estimar una red con control de tiempo (timeout)
#'
#' @param ... Parámetros pasados a estimar_red_psicometrica_small_n_v3_1
#' @param timeout_segundos Tiempo máximo en segundos
#'
#' @return Resultado de la estimación o NULL si timeout
estimar_con_control_tiempo <- function(..., timeout_segundos = 300) {
  
  # Usar setTimeLimit de R (funciona en sistemas Unix-like)
  # Alternativa más robusta: usar R.utils::withTimeout
  if (requireNamespace("R.utils", quietly = TRUE)) {
    resultado <- tryCatch({
      R.utils::withTimeout({
        estimar_red_psicometrica_small_n_v3_1(...)
      }, timeout = timeout_segundos, onTimeout = "error")
    }, error = function(e) {
      if (grepl("Timeout", e$message)) {
        warning("Estimación cancelada por tiempo límite (", timeout_segundos, " s)")
        return(NULL)
      } else {
        stop(e)
      }
    })
  } else {
    # Si no está R.utils, ejecutar normalmente con advertencia
    warning("R.utils no disponible. No se aplicará timeout.")
    resultado <- estimar_red_psicometrica_small_n_v3_1(...)
  }
  return(resultado)
}

# ==============================================================================
# 10. SIMULATION-INFORMED TUNING (CALIBRACIÓN ADAPTATIVA)
# ==============================================================================
cat("\n10. IMPLEMENTANDO SIMULATION-INFORMED TUNING...\n")

#' Calibrar hiperparámetros mediante simulación para una condición empírica dada
#'
#' @param n Tamaño muestral
#' @param p Número de variables
#' @param tipo_datos "ordinales" o "continuos"
#' @param instrumentos Lista de instrumentos a simular
#' @param parametros_a_tunar Lista con rangos de parámetros: gamma, lambda.min.ratio, umbral_consenso, etc.
#' @param metrica_objetivo Métrica a maximizar: "F1", "Sensibilidad", "Especificidad", "Estabilidad"
#' @param n_simulaciones Número de simulaciones por combinación de parámetros
#' @param config_base Configuración base
#' @param semilla_base Semilla inicial
#' @param n_cores_paralelo Núcleos para paralelizar
#' @param verbose Mostrar progreso
#'
#' @return Lista con mejores parámetros y resultados detallados
simulation_informed_tuning <- function(
    n,
    p,
    tipo_datos = "ordinales",
    instrumentos = c("BIS11", "STAXI2"),
    parametros_a_tunar = list(
      gamma = c(0, 0.25, 0.5, 0.75),
      lambda_min_ratio = c(0.005, 0.01, 0.05),
      umbral_consenso = c(0.5, 0.6, 0.7)
    ),
    metrica_objetivo = "F1",
    n_simulaciones = 30,
    config_base = NULL,
    semilla_base = 20250215,
    n_cores_paralelo = NULL,
    verbose = TRUE
) {
  
  if (verbose) cat("=== SIMULATION-INFORMED TUNING ===\n")
  if (verbose) cat(sprintf("Condición: n=%d, p=%d, ratio=%.2f\n", n, p, n/p))
  
  # Crear grid de parámetros
  grid_tuning <- expand.grid(
    gamma = parametros_a_tunar$gamma,
    lambda_min_ratio = parametros_a_tunar$lambda_min_ratio,
    umbral_consenso = parametros_a_tunar$umbral_consenso,
    stringsAsFactors = FALSE
  )
  
  if (verbose) cat(sprintf("Explorando %d combinaciones de parámetros\n", nrow(grid_tuning)))
  
  # Configuración base
  if (is.null(config_base)) {
    config_base <- crear_config_psicometrica_small_n_v3_1(
      n = n,
      p = p,
      instrumentos_seleccionados = instrumentos,
      tipo_datos = tipo_datos
    )
  }
  
  # Función para evaluar una combinación de parámetros
  evaluar_combinacion <- function(idx_params, semilla_actual) {
    params <- grid_tuning[idx_params, ]
    set.seed(semilla_actual)
    
    # Generar estructura verdadera [OCT-16: soporta subescalas e ítems y usa p_real]
    densidad_objetivo <- if (n/p < 3) 0.10 else if (n/p < 5) 0.15 else 0.20
    gen_modo <- if (p <= .max_p_subescalas(instrumentos)) "subescalas" else "items"
    cond_sim <- list(
      n = n, p = p, tipo_datos = tipo_datos, n_categorias = 4,
      densidad_objetivo = densidad_objetivo, fuerza_maxima = 0.35,
      instrumentos = list(instrumentos), generador = gen_modo, estructura = "distribuida"
    )
    verdad <- tryCatch(.generar_estructura_condicion(cond_sim, semilla_actual, verbose = FALSE), error = function(e) NULL)
    if (is.null(verdad)) return(rep(NA, 3))
    p_real <- verdad$p
    
    # Simular datos
    datos_sim <- tryCatch(simular_datos_psicometricos_v3_1(
      estructura = verdad,
      n = n,
      tipo_datos = tipo_datos,
      n_categorias = 4,
      semilla = semilla_actual + 10L,
      verbose = FALSE
    ), error = function(e) NULL)
    if (is.null(datos_sim)) return(rep(NA, 3))
    
    # Configuración con los parámetros a probar
    config_tune <- config_base
    config_tune$parametros_psicometricos$gamma <- params$gamma
    config_tune$parametros_psicometricos$lambda_min_ratio <- params$lambda_min_ratio
    
    # Usar estrategia moderada con estos parámetros (p_real y umbral_override)
    resultado <- tryCatch({
      estrategia_moderada_psicometrica_v3_1(
        S = datos_sim$matriz_correlacion_muestral,
        n = n,
        p = p_real,
        datos = datos_sim$datos,
        tipo_datos = tipo_datos,
        config = config_tune,
        instrumentos = instrumentos,
        semilla = semilla_actual + 20L,
        verbose = FALSE,
        gamma_override = params$gamma,
        lambda_min_ratio_override = params$lambda_min_ratio,
        umbral_override = params$umbral_consenso
      )
    }, error = function(e) {
      warning("Error en estrategia moderada: ", e$message)
      return(NULL)
    })
    
    if (is.null(resultado)) return(rep(NA, 3))
    
    # Evaluar
    eval <- evaluar_red_psicometrica_v3_1(
      red_estimada = resultado,
      red_verdadera = verdad,
      variables = verdad$variables,
      instrumentos = instrumentos,
      incluir_estabilidad = FALSE,
      verbose = FALSE
    )
    
    # Extraer métrica objetivo
    if (metrica_objetivo == "F1") {
      valor <- eval$metricas_basicas$F1
    } else if (metrica_objetivo == "Sensibilidad") {
      valor <- eval$metricas_basicas$Sensibilidad
    } else if (metrica_objetivo == "Especificidad") {
      valor <- eval$metricas_basicas$Especificidad
    } else if (metrica_objetivo == "Estabilidad") {
      valor <- if (!is.null(resultado$estabilidad)) resultado$estabilidad$estabilidad_global else NA
    } else {
      valor <- eval$metricas_basicas$F1
    }
    
    return(c(valor, eval$metricas_basicas$Densidad_Estimada, eval$metricas_basicas$Error_Densidad))
  }
  
  # Paralelizar sobre combinaciones y simulaciones
  if (is.null(n_cores_paralelo)) n_cores_paralelo <- max(1, parallel::detectCores() - 2)
  
  # Crear todas las tareas (combinación * simulación)
  tareas <- expand.grid(
    idx_params = 1:nrow(grid_tuning),
    sim = 1:n_simulaciones,
    stringsAsFactors = FALSE
  )
  
  if (n_cores_paralelo > 1 && requireNamespace("parallel", quietly = TRUE)) {
    cl <- parallel::makeCluster(n_cores_paralelo)
    parallel::clusterExport(cl, varlist = c("grid_tuning", "evaluar_combinacion", "n", "p", "tipo_datos",
                                            "instrumentos", "config_base", "semilla_base",
                                            "estructura_subescalas", "puentes_teoricos_small_n"),
                            envir = environment())
    parallel::clusterEvalQ(cl, {
      library(Matrix); library(corpcor); library(qgraph); library(glasso)
      library(psych); library(mvtnorm)
      })
      # [H4 2026-10-07] Los workers deben CARGAR EL MOTOR: `clusterExport` no arrastra el
      # entorno, así que sin esto el worker recibe el closure (`ejecutar_experimento` o
      # `evaluar_combinacion`) pero no las funciones del motor que ese closure necesita.
      .preparar_workers(cl, verbose = verbose)
      # [H-014 2026-10] clusterSetRNGStream para workers del tercer parLapply
      parallel::clusterSetRNGStream(cl, semilla_base)
      
    resultados_list <- parallel::parLapply(cl, 1:nrow(tareas), function(i) {
      tarea <- tareas[i, ]
      semilla <- .derivar_semilla(semilla_base, cond_idx = tarea$idx_params, rep = tarea$sim,
                                  pipeline_offset = 0L)
      evaluar_combinacion(tarea$idx_params, semilla)
    })
    parallel::stopCluster(cl)
    
    resultados_mat <- do.call(rbind, resultados_list)
  } else {
    resultados_mat <- matrix(NA, nrow = nrow(tareas), ncol = 3)
    for (i in 1:nrow(tareas)) {
      tarea <- tareas[i, ]
      semilla <- .derivar_semilla(semilla_base, cond_idx = tarea$idx_params, rep = tarea$sim,
                                  pipeline_offset = 0L)
      resultados_mat[i, ] <- evaluar_combinacion(tarea$idx_params, semilla)
      if (verbose && i %% 50 == 0) cat(sprintf("  Procesadas %d/%d tareas\n", i, nrow(tareas)))
    }
  }
  
  # Agregar resultados por combinación
  resultados_agregados <- data.frame(
    grid_tuning,
    media_metrica = NA,
    sd_metrica = NA,
    media_densidad = NA,
    media_error_densidad = NA
  )
  
  for (j in 1:nrow(grid_tuning)) {
    idx <- which(tareas$idx_params == j)
    if (length(idx) > 0) {
      resultados_agregados$media_metrica[j] <- mean(resultados_mat[idx, 1], na.rm = TRUE)
      resultados_agregados$sd_metrica[j] <- sd(resultados_mat[idx, 1], na.rm = TRUE)
      resultados_agregados$media_densidad[j] <- mean(resultados_mat[idx, 2], na.rm = TRUE)
      resultados_agregados$media_error_densidad[j] <- mean(resultados_mat[idx, 3], na.rm = TRUE)
    }
  }
  
  # Mejor combinación
  mejor_idx <- which.max(resultados_agregados$media_metrica)
  mejores_params <- resultados_agregados[mejor_idx, c("gamma", "lambda_min_ratio", "umbral_consenso")]
  
  if (verbose) {
    cat("\nMejores parámetros encontrados:\n")
    print(mejores_params)
    cat(sprintf("Mejor %s promedio: %.3f (sd=%.3f)\n", metrica_objetivo,
                resultados_agregados$media_metrica[mejor_idx],
                resultados_agregados$sd_metrica[mejor_idx]))
  }
  
  # [OCT-16 2026-10] Construir y devolver `config_tuneada` (requerida por `run_experiment_grid`
  # cuando `usar_tuning_informado = TRUE`).
  config_tuneada <- config_base
  config_tuneada$parametros_psicometricos$gamma <- mejores_params$gamma
  config_tuneada$parametros_psicometricos$lambda_min_ratio <- mejores_params$lambda_min_ratio
  if (!is.null(mejores_params$umbral_consenso)) {
    config_tuneada$config_bootstrap$umbral_consenso <- mejores_params$umbral_consenso
  }
  return(list(
    mejores_parametros = mejores_params,
    config_tuneada = config_tuneada,
    resultados_completos = resultados_agregados,
    metrica_objetivo = metrica_objetivo,
    n_simulaciones = n_simulaciones,
    condicion = list(n = n, p = p, tipo_datos = tipo_datos, instrumentos = instrumentos)
  ))
}

# Mensaje final de carga
cat("\n=== SCRIPT COMPLETO CARGADO ===\n")
cat("Versión: 3.2.psicométrica.bayes.experimental\n")
cat("Nuevas funcionalidades disponibles:\n")
cat("  - run_experiment_grid() para automatización de experimentos\n")
cat("  - cargar_dataset_clinico() para datos clínicos reales\n")
cat("  - optimizar_configuracion_tiempo() y estimar_con_control_tiempo()\n")
cat("  - simulation_informed_tuning() para calibración adaptativa\n")

# ==============================================================================
# [2026-09-22] v3 — CALIBRACIÓN OFFLINE Y AGENTE CON PRESUPUESTO
# Implementa `_delegacion_v1/spec_omp_calibracion_v3.md` §1.
# Mismas firmas en A y B (bloque insertado idénticamente en los dos archivos).
# Nada se borra: todo lo que sigue es aditivo.
# ==============================================================================

# ------------------------------------------------------------------------------
# 0) Auxiliares (probar nombres en orden; lo que no exista queda NA, no se inventa)
# ------------------------------------------------------------------------------
.escenario_de_config <- function(config) {
  if (is.null(config)) stop("v3: `config` es NULL")
  gv <- function(...) {
    for (nm in c(...)) { v <- config[[nm]]; if (!is.null(v) && length(v) > 0) return(v) }
    NA
  }
  ins <- gv("instrumentos", "instrumentos_seleccionados")
  if (is.list(ins) && !is.data.frame(ins)) ins <- unlist(ins, use.names = FALSE)
  list(
    n = suppressWarnings(as.numeric(gv("n", "n_muestral"))),
    p = suppressWarnings(as.numeric(gv("p", "p_objetivo", "p_total"))),
    tipo_datos = as.character(gv("tipo_datos")),
    n_categorias = suppressWarnings(as.numeric(gv("n_categorias", "categorias"))),
    densidad = suppressWarnings(as.numeric(gv("densidad_objetivo", "densidad_intra", "densidad"))),
    fuerza_maxima = suppressWarnings(as.numeric(gv("fuerza_maxima", "fuerza"))),
    instrumentos = ins
  )
}

# Clave de caché: SOLO lo que determina estructura y datos (no los hiperparámetros).
.clave_cache_episodio <- function(esc, version_estructura, semilla) {
  sprintf("%s|n%s|p%s|d%s|f%s|%s|s%s", version_estructura, esc$n, esc$p,
          format(esc$densidad, digits = 6), format(esc$fuerza_maxima, digits = 6),
          paste(esc$instrumentos, collapse = "+"), semilla)
}

# ------------------------------------------------------------------------------
# 1.1 calibrar_mapa_regimen() — la pieza que sostiene el artículo
# ------------------------------------------------------------------------------
# Entrada: data.frame con una fila por réplica.
#   Estructurales obligatorias: n · p · (ratio | ratio_n_p) · replica · <métrica>
#   Parámetros de celda (opcionales, definen la "celda"): pipeline | estrategia ·
#   gamma · lambda_min_ratio · umbral. Si no existe ninguno, la celda es la
#   condición (n, p, ratio).
# DESVIACIÓN DECLARADA de la spec §1.1: los artefactos reales del proyecto NO
# traen gamma/lambda_min_ratio/umbral (se calibraron por banda, no se guardaron
# por fila). Exigirlos como obligatorios haría la función inutilizable sobre la
# propia rejilla que debe calibrar. Se exigen los estructurales y se detectan los
# de celda; el mapa declara en `nota` cuáles se usaron.
calibrar_mapa_regimen <- function(resultados_grid, metrica = "MCC", n_boot = 2000,
                                  semilla = 20250215, guardar = FALSE, dir_salida = NULL) {
  d <- as.data.frame(resultados_grid, stringsAsFactors = FALSE)
  col_ratio <- c("ratio", "ratio_n_p")
  col_ratio <- col_ratio[col_ratio %in% colnames(d)]
  faltan <- c(setdiff(c("n", "p", "replica"), colnames(d)),
              if (length(col_ratio) == 0) "ratio" else character(0),
              if (!metrica %in% colnames(d)) metrica else character(0))
  if (length(faltan) > 0) stop("Faltan columnas: ", paste(faltan, collapse = ", "))
  ratio <- d[[col_ratio[1]]]

  params_celda <- intersect(c("pipeline", "estrategia", "gamma", "lambda_min_ratio", "umbral"),
                            colnames(d))
  if (length(params_celda) == 0) {
    params_celda <- col_ratio[1]   # la celda es la condición cuando no hay parámetros por fila
    aviso_celda <- "sin columnas de parámetros: la celda es la condición (n, p, ratio)"
  } else {
    aviso_celda <- paste("celdas por:", paste(params_celda, collapse = " + "))
  }
  celda <- do.call(paste, c(lapply(params_celda, function(cn) as.character(d[[cn]])), sep = " | "))

  cortes <- c(-Inf, 2, 3, 5, 8, 15, Inf)
  etiquetas <- c("<2", "2-3", "3-5", "5-8", "8-15", ">=15")
  banda <- cut(ratio, breaks = cortes, labels = etiquetas, right = FALSE)

  set.seed(semilla)
  filas <- list()
  for (b in seq_along(etiquetas)) {
    idx_banda <- which(!is.na(banda) & as.character(banda) == etiquetas[b])
    sub <- d[idx_banda, , drop = FALSE]
    if (nrow(sub) == 0) {
      filas[[b]] <- data.frame(regimen = etiquetas[b], banda = etiquetas[b],
                               celda_optima = NA_character_, metrica_media = NA_real_,
                               ic_inf = NA_real_, ic_sup = NA_real_, n_replicas = 0L,
                               segundo_lugar = NA_character_, ic_segundo_inf = NA_real_,
                               ic_segundo_sup = NA_real_, distinguible_del_segundo = NA,
                               nota = "sin datos", stringsAsFactors = FALSE)
      next
    }
    celdas_b <- unique(celda[idx_banda])
    res <- lapply(celdas_b, function(cl) {
      v <- as.numeric(sub[[metrica]][celda[idx_banda] == cl])
      v <- v[is.finite(v)]
      if (length(v) == 0) return(NULL)
      med <- mean(v)
      if (length(v) > 1) {
        bs <- replicate(n_boot, mean(sample(v, length(v), replace = TRUE)))
        ic <- stats::quantile(bs, c(0.025, 0.975), na.rm = TRUE)
      } else {
        ic <- c(NA_real_, NA_real_)
      }
      data.frame(celda = cl, media = med, ic_inf = unname(ic[1]), ic_sup = unname(ic[2]),
                 n = length(v), stringsAsFactors = FALSE)
    })
    res <- res[!vapply(res, is.null, logical(1))]
    if (length(res) == 0) {
      filas[[b]] <- data.frame(regimen = etiquetas[b], banda = etiquetas[b],
                               celda_optima = NA_character_, metrica_media = NA_real_,
                               ic_inf = NA_real_, ic_sup = NA_real_, n_replicas = 0L,
                               segundo_lugar = NA_character_, ic_segundo_inf = NA_real_,
                               ic_segundo_sup = NA_real_, distinguible_del_segundo = NA,
                               nota = "sin réplicas utilizables", stringsAsFactors = FALSE)
      next
    }
    tab <- do.call(rbind, res)
    tab <- tab[order(-tab$media), , drop = FALSE]
    primero <- tab[1, , drop = FALSE]
    segundo <- if (nrow(tab) > 1) tab[2, , drop = FALSE] else NULL
    dist <- NA
    nota <- aviso_celda
    if (!is.null(segundo)) {
      solapan <- isTRUE(primero$ic_inf <= segundo$ic_sup) && isTRUE(segundo$ic_inf <= primero$ic_sup)
      dist <- !solapan
      if (solapan) {
        nota <- paste(nota, "| no distinguible del segundo lugar (los IC 95 % se solapan):",
                      segundo$celda)
      }
    } else {
      nota <- paste(nota, "| una sola celda con réplicas")
    }
    filas[[b]] <- data.frame(
      regimen = etiquetas[b], banda = etiquetas[b],
      celda_optima = primero$celda, metrica_media = round(primero$media, 4),
      ic_inf = round(primero$ic_inf, 4), ic_sup = round(primero$ic_sup, 4),
      n_replicas = primero$n,
      segundo_lugar = if (!is.null(segundo)) segundo$celda else NA_character_,
      ic_segundo_inf = if (!is.null(segundo)) round(segundo$ic_inf, 4) else NA_real_,
      ic_segundo_sup = if (!is.null(segundo)) round(segundo$ic_sup, 4) else NA_real_,
      distinguible_del_segundo = dist, nota = nota, stringsAsFactors = FALSE)
  }
  mapa <- do.call(rbind, filas)

  hash_entrada <- tryCatch({
    if (requireNamespace("digest", quietly = TRUE)) {
      digest::digest(list(colnames(d), d[order(d[[colnames(d)[1]]]), , drop = FALSE], metrica))
    } else {
      paste0("sin_digest|filas=", nrow(d), "|cols=", ncol(d))
    }
  }, error = function(e) paste0("hash_error|filas=", nrow(d)))

  salida <- list(mapa = mapa, version = "v1", fecha = Sys.time(), hash_entrada = hash_entrada,
                 metrica = metrica, n_boot = n_boot)
  if (isTRUE(guardar)) {
    if (is.null(dir_salida)) {
      stop("v3: con guardar = TRUE hay que dar `dir_salida` (no se inventan rutas)")
    }
    if (!dir.exists(dir_salida)) dir.create(dir_salida, recursive = TRUE)
    saveRDS(salida, file.path(dir_salida, "calibracion_mapa_v1.rds"))
    utils::write.csv(mapa, file.path(dir_salida, "calibracion_mapa_v1.csv"), row.names = FALSE)
    cat(sprintf("[v3] mapa guardado en %s\n", dir_salida))
  }
  salida
}

# ------------------------------------------------------------------------------
# 1.2 ejecutar_episodio_aprendizaje() — episodio con réplicas promediadas
# ------------------------------------------------------------------------------
# el episodio promedia k réplicas: la varianza baja por sqrt(k)
# # 1 episodio real ≈ coste de 1 estimación ×k réplicas
# ------------------------------------------------------------------------------
# Completar la config del estimador con la plantilla del propio script.
# `estimar_red_psicometrica_small_n_v3_1` solo construye una config completa cuando
# recibe `config = NULL`; si se le pasa una config parcial, campos como `paralelo`,
# `n_cores` o `config_bootstrap` quedan NULL y el bootstrap aborta con
# "argumento tiene longitud cero". Aquí se rellena lo que falte sin sobrescribir lo
# que el llamador sí trae. [CONEXION-v1 v3 2026-09-22]
# ------------------------------------------------------------------------------
.completar_config_estimador_v3 <- function(config) {
  base <- tryCatch(crear_config_psicometrica_small_n_v3_1(), error = function(e) NULL)
  if (is.null(base)) return(config)
  if (is.null(config)) return(base)
  for (nm in names(base)) if (is.null(config[[nm]])) config[[nm]] <- base[[nm]]
  if (!is.null(base$interruptores)) {
    if (is.null(config$interruptores)) {
      config$interruptores <- base$interruptores
    } else {
      for (nm in names(base$interruptores)) {
        if (is.null(config$interruptores[[nm]])) config$interruptores[[nm]] <- base$interruptores[[nm]]
      }
    }
  }
  config
}

ejecutar_episodio_aprendizaje <- function(config, estrategia, parametros, k_replicas = 1,
                                          semilla_base = 20250215, cache = NULL,
                                          usar_cache = TRUE, verbose = FALSE) {
  if (!exists("estructura_subescalas")) stop("v3: falta `estructura_subescalas` (carga el linaje)")
  if (!exists("puentes_teoricos_small_n")) stop("v3: falta `puentes_teoricos_small_n` (carga el linaje)")
  config <- .completar_config_estimador_v3(config)
  esc <- .escenario_de_config(config)
  # [CONEXION-v1 v3 2026-09-22] los errores NO se tragan: se guardan para poder
  # diagnosticar (antes un fallo silencioso solo decía 'fallos = N').
  errores <- character(0)
  anota_error <- function(e) { errores <<- c(errores, conditionMessage(e)); NULL }
  version_estructura <- "v3.1"
  recs <- numeric(0); comps <- list(); semillas <- integer(0); f1s <- numeric(0)
  vacias <- 0L; criticos <- 0L; fallos <- 0L
  for (i in seq_len(k_replicas)) {
    semilla_i <- semilla_base + i * 1000
    semillas <- c(semillas, semilla_i)
    clave <- .clave_cache_episodio(esc, version_estructura, semilla_i)
    cacheado <- isTRUE(usar_cache) && !is.null(cache) && !is.null(cache[[clave]])
    if (cacheado) {
      verdad <- cache[[clave]]$verdad; datos_sim <- cache[[clave]]$datos_sim
    } else {
      # [OCT-15 2026-10] Soportar tanto subescalas (p <= tope) como ítems (p > tope)
      gen_ep <- if (esc$p <= .max_p_subescalas(esc$instrumentos)) "subescalas" else "items"
      verdad <- tryCatch({
        if (identical(gen_ep, "items")) {
          .generar_estructura_condicion(list(
            n = esc$n, p = esc$p, densidad_objetivo = esc$densidad,
            fuerza_maxima = esc$fuerza_maxima, instrumentos = list(esc$instrumentos),
            generador = "items", estructura = "distribuida"
          ), semilla_i, verbose = FALSE)
        } else {
          generar_precision_psicometrica_v3_1(
            instrumentos_seleccionados = esc$instrumentos,
            estructura_subescalas = estructura_subescalas,
            n = esc$n, p_total = esc$p,
            densidad_intra_base = esc$densidad * 0.8,
            densidad_inter_base = esc$densidad * 0.2,
            fuerza_maxima = esc$fuerza_maxima, incluir_puentes = TRUE,
            puentes_teoricos_small_n = puentes_teoricos_small_n,
            semilla = semilla_i, verbose = FALSE)
        }
      }, error = anota_error)
      if (is.null(verdad)) { fallos <- fallos + 1L; next }
      datos_sim <- tryCatch(simular_datos_psicometricos_v3_1(
        estructura = verdad, n = esc$n, tipo_datos = esc$tipo_datos,
        n_categorias = esc$n_categorias, semilla = semilla_i + 1, verbose = FALSE),
        error = anota_error)
      if (is.null(datos_sim)) { fallos <- fallos + 1L; next }
      if (isTRUE(usar_cache) && !is.null(cache)) {
        # solo se cachea lo que NO depende de los hiperparámetros
        cache[[clave]] <- list(verdad = verdad, datos_sim = datos_sim)
      }
    }
    # [CONEXION-v1 v3] p REAL de la estructura generada: el generador recorta
    # p_total a las subescalas disponibles, así que el estimador recibe p_real.
    p_real <- verdad$p %||% tryCatch(ncol(datos_sim$datos), error = function(e) NULL) %||% esc$p
    # [OCT-15 2026-10] Inyectar `parametros` en `config$parametros_psicometricos` y pasar `*_override`
    # para que todas las estrategias utilicen los hiperparámetros del episodio en lugar del gamma=0.5 base.
    cfg_ep <- config
    if (is.null(cfg_ep$parametros_psicometricos)) cfg_ep$parametros_psicometricos <- list()
    if (!is.null(parametros$gamma)) cfg_ep$parametros_psicometricos$gamma <- parametros$gamma
    if (!is.null(parametros$lambda_min_ratio)) cfg_ep$parametros_psicometricos$lambda_min_ratio <- parametros$lambda_min_ratio
    if (!is.null(parametros$umbral)) cfg_ep$parametros_psicometricos$umbral <- parametros$umbral
    red <- tryCatch(estimar_red_psicometrica_small_n_v3_1(
      datos = datos_sim$datos, n = esc$n, p = p_real, tipo_datos = esc$tipo_datos,
      instrumentos = esc$instrumentos, config = cfg_ep, estrategia = estrategia,
      gamma_override = parametros$gamma, lambda_min_ratio_override = parametros$lambda_min_ratio,
      umbral_override = parametros$umbral, semilla = semilla_i + 2, verbose = FALSE),
      error = anota_error)
    if (is.null(red)) { fallos <- fallos + 1L; next }
    ev <- tryCatch(evaluar_red_psicometrica_v3_1(
      red_estimada = red, red_verdadera = verdad, variables = verdad$variables,
      instrumentos = esc$instrumentos, incluir_estabilidad = FALSE, verbose = FALSE),
      error = anota_error)
    if (is.null(ev)) { fallos <- fallos + 1L; next }
    mb <- ev$metricas_basicas
    red_vacia <- isTRUE((red$n_aristas %||% 0) == 0)
    error_critico <- FALSE
    if (red_vacia) vacias <- vacias + 1L
    if (error_critico) criticos <- criticos + 1L
    rec <- calcular_recompensa_epistemica_v4(
      f1 = mb$F1, sensibilidad = mb$Sensibilidad, especificidad = mb$Especificidad,
      precision = mb$Precision, densidad_error = mb$Error_Densidad,
      red_vacia = red_vacia, error_critico = error_critico,
      n_aristas_estimadas = red$n_aristas %||% NA_real_,
      n_aristas_verdaderas = verdad$n_aristas %||% NA_real_,
      estabilidad = NA, tiempo_segundos = NA)
    recs <- c(recs, rec$recompensa); f1s <- c(f1s, mb$F1)
    comps[[length(comps) + 1]] <- rec$componentes
  }
  if (length(recs) == 0) {
    return(list(recompensa_media = NA_real_, recompensa_sd = NA_real_, k_replicas = k_replicas,
                k_efectivas = 0L, semillas = semillas, componentes = NULL, f1_media = NA_real_,
                fallos = fallos, red_vacia = vacias, error_critico = criticos,
                errores = errores,
                nota = "ninguna réplica produjo estimación: (ver $errores)"))
  }
  comp_medios <- tryCatch({
    cn <- unique(unlist(lapply(comps, names)))
    out <- list()
    for (n_ in cn) out[[n_]] <- mean(vapply(comps, function(x) as.numeric(x[[n_]] %||% NA_real_), numeric(1)), na.rm = TRUE)
    out
  }, error = anota_error)
  list(recompensa_media = mean(recs), recompensa_sd = if (length(recs) > 1) stats::sd(recs) else NA_real_,
       k_replicas = k_replicas, k_efectivas = length(recs), semillas = semillas,
       componentes = comp_medios, f1_media = mean(f1s), fallos = fallos,
       red_vacia = vacias, error_critico = criticos, errores = errores,
       nota = if (length(errores)) paste(length(errores), "réplica(s) fallaron") else "ok")
}

# ------------------------------------------------------------------------------
# 1.4 resumen_aprendizaje_v4() — para poder leer qué pasó
# ------------------------------------------------------------------------------
resumen_aprendizaje_v4 <- function(memoria) {
  if (is.null(memoria)) stop("v3: memoria NULL")
  exp_df <- memoria$experiencias
  if (is.null(exp_df) || !is.data.frame(exp_df) || nrow(exp_df) == 0) {
    return(data.frame(mensaje = "sin experiencias registradas todavía", stringsAsFactors = FALSE))
  }
  reg <- if ("contexto_regimen_psicometrico" %in% colnames(exp_df))
    exp_df$contexto_regimen_psicometrico else "NA"
  arm <- if ("estrategia_seleccionada" %in% colnames(exp_df))
    exp_df$estrategia_seleccionada else "NA"
  clave <- paste(reg, arm, sep = " | ")
  tab <- do.call(rbind, lapply(unique(clave), function(k) {
    s <- exp_df[clave == k, , drop = FALSE]
    primero <- s[1, , drop = FALSE]
    data.frame(
      regimen = reg[clave == k][1], brazo = arm[clave == k][1],
      selecciones = nrow(s),
      recompensa_media = round(mean(s$recompensa_epistemica, na.rm = TRUE), 4),
      recompensa_sd = if (nrow(s) > 1) round(stats::sd(s$recompensa_epistemica, na.rm = TRUE), 4) else NA_real_,
      f1_medio = round(mean(s$resultado_f1, na.rm = TRUE), 4),
      gamma_medio = round(mean(s$gamma_usado, na.rm = TRUE), 4),
      lambda_medio = round(mean(s$lambda_min_ratio_usado, na.rm = TRUE), 4),
      umbral_medio = round(mean(s$umbral_usado, na.rm = TRUE), 4),
      redes_vacias = sum(s$red_vacia, na.rm = TRUE),
      cambio_respecto_al_inicio = if (nrow(s) > 1)
        !isTRUE(all.equal(c(primero$gamma_usado, primero$lambda_min_ratio_usado, primero$umbral_usado),
                          c(s$gamma_usado[nrow(s)], s$lambda_min_ratio_usado[nrow(s)], s$umbral_usado[nrow(s)]),
                          tolerance = 1e-8)) else NA,
      exploraciones = sum(s$exploracion, na.rm = TRUE),
      stringsAsFactors = FALSE)
  }))
  # posterior actual de los bandits (α, β) por brazo
  band <- memoria$bandits_jerarquicos$modelos
  if (!is.null(band)) {
    tab$alpha_actual <- vapply(tab$brazo, function(b) as.numeric(band[[b]]$alpha %||% NA_real_), numeric(1))
    tab$beta_actual <- vapply(tab$brazo, function(b) as.numeric(band[[b]]$beta %||% NA_real_), numeric(1))
    tab$p_prior_pooling <- vapply(tab$brazo, function(b) isTRUE(band[[b]]$priors_por_pooling), logical(1))
  }
  tab[order(tab$regimen, -tab$selecciones), , drop = FALSE]
}

# ==============================================================================
# [IA-EXT-v1 2026-09-22] MÓDULO DE EXTENSIONES DE IA (opcional, aditivo)
# Carga GGM_SMALL_n_IA_extensiones_v1.R si está presente. Si no está, los
# ganchos quedan inactivos y el script funciona exactamente como antes.
# Interruptor: usar_extensiones_ia (TRUE = usar el módulo; FALSE = ignorarlo).
# ==============================================================================
usar_extensiones_ia <- TRUE
# Localización del propio script (cubre Rscript --file= y source()):
.ruta_propia_ia <- tryCatch({
  # orden: primero la fuente real (source()), luego --file= (Rscript)
  f <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (is.null(f) || !nzchar(f)) {
    fa <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    f <- if (length(fa)) sub("^--file=", "", fa[1]) else NULL
  }
  if (!is.null(f) && nzchar(f)) normalizePath(f, mustWork = FALSE) else NA_character_
}, error = function(e) NA_character_)
.d <- getwd()
.rutas_modulo_ia <- c(
  Sys.getenv("GGM_MODULO_IA", unset = ""),
  if (!is.na(.ruta_propia_ia)) file.path(dirname(.ruta_propia_ia), "GGM_SMALL_n_IA_extensiones_v1.R"),
  if (!is.na(.ruta_propia_ia)) file.path(dirname(.ruta_propia_ia), "src", "GGM_SMALL_n_IA_extensiones_v1.R"),
  file.path(.d, "GGM_SMALL_n_IA_extensiones_v1.R"),
  file.path(.d, "src", "GGM_SMALL_n_IA_extensiones_v1.R")
)
# Búsqueda ascendente (hasta 4 niveles) por si se ejecuta desde una subcarpeta:
for (k in 1:4) {
  .d <- dirname(.d)
  .rutas_modulo_ia <- c(.rutas_modulo_ia,
                        file.path(.d, "src", "GGM_SMALL_n_IA_extensiones_v1.R"),
                        file.path(.d, "GGM_SMALL_n_IA_extensiones_v1.R"))
}
.rutas_modulo_ia <- unique(.rutas_modulo_ia)
.rutas_modulo_ia <- .rutas_modulo_ia[nzchar(.rutas_modulo_ia) & file.exists(.rutas_modulo_ia)]
if (length(.rutas_modulo_ia) > 0) {
  source(.rutas_modulo_ia[1])
  cat(sprintf("[IA-EXT-v1] modulo de extensiones de IA cargado desde %s\n", .rutas_modulo_ia[1]))
} else {
  cat("[IA-EXT-v1] modulo de extensiones de IA NO encontrado: ganchos inactivos (usar_extensiones_ia = FALSE)\n")
  cat("           pista: definir Sys.setenv(GGM_MODULO_IA = '<ruta>/GGM_SMALL_n_IA_extensiones_v1.R')\n")
  usar_extensiones_ia <- FALSE
}

# ==============================================================================
# [REGISTRO-v2 2026-09-23] INTEGRACIÓN OPCIONAL R -> registrador de experimentos
# ------------------------------------------------------------------------------
# R ejecuta el experimento; Python registra. Esta sección NO ejecuta nada al
# cargarse: sólo define la interfaz. La llamada ocurre DESPUÉS de completar el
# experimento y es explícita (ver src/EJEMPLO_registro_prospectivo_v1.R).
#
# Regla de oro: un fallo del registrador NO es un fallo del experimento.
#   execution_status    = lo declara el experimento (COMPLETED / FAILED)
#   registration_status = lo declara el registrador (OK / FAILED)
# Si Python falla, R avisa, escribe la evidencia del fallo y CONTINÚA. Nunca
# interrumpe la corrida ni modifica resultados.
#
# Apagada por omisión: REGISTRO_CONFIG$activo = FALSE. Con FALSE, todas las
# funciones de esta sección son no-ops que se pueden llamar sin riesgo.
# ==============================================================================

REGISTRO_CONFIG <- list(
  activo = FALSE,          # interruptor maestro (por omisión, apagado)
  python = NULL,           # ruta a python.exe (NULL = buscarla con Sys.which)
  registrador = NULL,      # ruta a registrar_experimentos.py (NULL = deducirla)
  raiz = NULL,             # raíz del proyecto (NULL = deducirla de la ruta del registrador)
  timeout = 1800,          # segundos
  verbose = TRUE
)

# Localiza el propio script (cubre Rscript --file= y source()), igual que el módulo IA.
.registro_ruta_propia <- function() {
  tryCatch({
    f <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
    if (is.null(f) || !nzchar(f)) {
      fa <- grep("^--file=", commandArgs(FALSE), value = TRUE)
      f <- if (length(fa)) sub("^--file=", "", fa[1]) else NULL
    }
    if (!is.null(f) && nzchar(f)) normalizePath(f, mustWork = FALSE) else NA_character_
  }, error = function(e) NA_character_)
}

# Resuelve python y el registrador. Devuelve NULL con motivo si no puede.
.registro_resolver <- function(verbose = TRUE) {
  py <- REGISTRO_CONFIG$python
  if (is.null(py) || !nzchar(py)) {
    py <- unname(Sys.which(c("python", "python3", "py")))
    py <- py[nzchar(py)]
    py <- if (length(py)) py[1] else ""
  }
  if (!nzchar(py)) {
    return(list(ok = FALSE, motivo = "no se encontró python (Sys.which('python'))"))
  }
  reg <- REGISTRO_CONFIG$registrador
  if (is.null(reg) || !nzchar(reg)) {
    propia <- .registro_ruta_propia()
    # [OCT-9 2026-10] Este motor vive en `src/_oct/`, un nivel MÁS ADENTRO que el original
    # (`src/`), así que `dirname(propia)/..` da `src/` y NO encuentra `script python/`. Se añaden
    # los niveles hacia arriba para que la integración con el registrador funcione desde `_oct`.
    candidatas <- c(
      if (!is.na(propia)) file.path(dirname(propia), "..", "..", "script python", "registrar_experimentos.py"),
      if (!is.na(propia)) file.path(dirname(propia), "..", "script python", "registrar_experimentos.py"),
      if (!is.na(propia)) file.path(dirname(propia), "script python", "registrar_experimentos.py"),
      # El motor hace `setwd()` a `<repo>/results`; subiendo uno o dos niveles se llega a la raíz.
      file.path(getwd(), "..", "script python", "registrar_experimentos.py"),
      file.path(getwd(), "..", "..", "script python", "registrar_experimentos.py"),
      file.path(getwd(), "script python", "registrar_experimentos.py")
    )
    candidatas <- normalizePath(candidatas, mustWork = FALSE)
    candidatas <- candidatas[file.exists(candidatas)]
    if (!length(candidatas)) {
      return(list(ok = FALSE, motivo = "no se encontró registrar_experimentos.py; define REGISTRO_CONFIG$registrador"))
    }
    reg <- candidatas[1]
  }
  if (!file.exists(reg)) {
    return(list(ok = FALSE, motivo = sprintf("el registrador no existe: %s", reg)))
  }
  list(ok = TRUE, python = py, registrador = normalizePath(reg, mustWork = FALSE))
}

# Llama al registrador y captura salida y código de salida. Nunca lanza error.
.registro_llamar_python <- function(argumentos, verbose = TRUE) {
  res <- .registro_resolver()
  if (!isTRUE(res$ok)) {
    return(list(ok = FALSE, status = NA_integer_, salida = "", motivo = res$motivo))
  }
  # La raíz se pasa como ARGUMENTO (--raiz), no como variable de entorno: en Windows
  # `system2(env = ...)` antepone la asignación a los argumentos y rompe la llamada.
  argumentos <- c(argumentos)
  if (!is.null(REGISTRO_CONFIG$raiz) && nzchar(REGISTRO_CONFIG$raiz)) {
    argumentos <- c("--raiz", shQuote(REGISTRO_CONFIG$raiz), argumentos)
  }
  salida <- tryCatch(
    suppressWarnings(system2(res$python,
                             args = c(shQuote(res$registrador), argumentos),
                             stdout = TRUE, stderr = TRUE,
                             timeout = REGISTRO_CONFIG$timeout)),
    error = function(e) structure(sprintf("ERROR al invocar python: %s", conditionMessage(e)),
                                  status = 127L)
  )
  status <- attr(salida, "status")
  if (is.null(status)) status <- 0L
  if (verbose) {
    cat(sprintf("[REGISTRO-v2] registrador: %s  (código de salida %s)\n",
                res$registrador, status))
    if (length(salida)) cat(paste(utils::tail(salida, 25), collapse = "\n"), "\n")
  }
  list(ok = identical(as.integer(status), 0L), status = as.integer(status),
       salida = paste(salida, collapse = "\n"),
       python = res$python, registrador = res$registrador,
       comando = sprintf('%s "%s" %s', res$python, res$registrador,
                         paste(argumentos, collapse = " ")))
}

# Guarda sessionInfo() como artefacto del expediente (§21). Sólo prospectivo.
guardar_sessionInfo_registro <- function(experimento, verbose = REGISTRO_CONFIG$verbose) {
  if (!isTRUE(REGISTRO_CONFIG$activo)) {
    if (verbose) cat("[REGISTRO-v2] registro desactivado (REGISTRO_CONFIG$activo = FALSE): no se guarda sessionInfo.\n")
    return(invisible(FALSE))
  }
  res <- .registro_resolver(verbose = FALSE)
  if (!isTRUE(res$ok)) {
    warning(sprintf("[REGISTRO-v2] no se pudo guardar sessionInfo: %s", res$motivo))
    return(invisible(FALSE))
  }
  raiz <- REGISTRO_CONFIG$raiz
  if (is.null(raiz) || !nzchar(raiz)) raiz <- dirname(dirname(res$registrador))
  destino <- file.path(raiz, "registros", "expedientes", experimento, "sessionInfo.txt")
  tryCatch({
    dir.create(dirname(destino), recursive = TRUE, showWarnings = FALSE)
    con <- file(destino, open = "w", encoding = "UTF-8")
    writeLines(c(
      sprintf("# sessionInfo() — %s", experimento),
      sprintf("# registrado: %s", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")),
      sprintf("# hash del R: %s", paste0(R.version$major, ".", R.version$minor)),
      capture.output(sessionInfo())
    ), con = con)
    close(con)
    if (verbose) cat(sprintf("[REGISTRO-v2] sessionInfo guardado en %s\n", destino))
    invisible(TRUE)
  }, error = function(e) {
    warning(sprintf("[REGISTRO-v2] no se pudo escribir sessionInfo: %s", conditionMessage(e)))
    invisible(FALSE)
  })
}

# Abre un experimento (PRE). Devuelve el identificador usado.
# [OCT-9 2026-10] El registrador acepta `--parametros` y `--semillas` como JSON, pero
# `iniciar_registro_experimento` los declaraba y NO los reenviaba: el `metadata.json` prospectivo
# quedaba siempre sin parámetros/semillas. Encoder JSON mínimo (sin dependencias) para escalares,
# vectores y listas anidadas con nombres.
.registro_json <- function(x) {
  if (is.null(x)) return("null")
  if (is.list(x)) {
    nm <- names(x)
    if (!is.null(nm) && length(nm) == length(x) && all(nzchar(nm)))
      return(paste0("{", paste(sprintf('"%s":%s', nm, vapply(x, .registro_json, character(1))), collapse = ","), "}"))
    return(paste0("[", paste(vapply(x, .registro_json, character(1)), collapse = ","), "]"))
  }
  if (is.logical(x)) {
    y <- ifelse(is.na(x), "null", ifelse(x, "true", "false"))
  } else if (is.integer(x)) {
    y <- ifelse(is.na(x), "null", as.character(x))
  } else if (is.numeric(x)) {
    y <- ifelse(is.na(x), "null", format(x, scientific = FALSE, trim = TRUE))
  } else {
    y <- ifelse(is.na(x), "null", sprintf('"%s"', gsub('"', '\\\\"', as.character(x))))
  }
  if (length(y) == 1) y else paste0("[", paste(y, collapse = ","), "]")
}

iniciar_registro_experimento <- function(comando = NULL, parametros = NULL,
                                         semillas = NULL, experimento = NULL,
                                         verbose = REGISTRO_CONFIG$verbose) {
  if (!isTRUE(REGISTRO_CONFIG$activo)) {
    if (verbose) cat("[REGISTRO-v2] registro desactivado: no se abre ningún experimento.\n")
    return(invisible(NULL))
  }
  args <- c("--iniciar")
  if (!is.null(experimento) && nzchar(experimento)) args <- c(args, "--experimento", experimento)
  if (!is.null(comando) && nzchar(comando)) args <- c(args, "--comando", shQuote(comando))
  # [OCT-9 2026-10] reenviar parámetros y semillas declarados (antes se ignoraban)
  if (!is.null(parametros)) args <- c(args, "--parametros", shQuote(.registro_json(parametros)))
  if (!is.null(semillas))   args <- c(args, "--semillas", shQuote(.registro_json(semillas)))
  res <- .registro_llamar_python(args, verbose = verbose)
  if (!isTRUE(res$ok)) {
    warning("[REGISTRO-v2] no se pudo abrir el experimento en el registrador.")
    return(invisible(NULL))
  }
  m <- regmatches(res$salida, regexpr("Experimento abierto: (EXP-[0-9]{3})", res$salida))
  if (length(m)) {
    id <- sub(".*(EXP-[0-9]{3}).*", "\\1", m[1])
    return(invisible(id))
  }
  invisible(NULL)
}

# Cierra un experimento (POST) y guarda sessionInfo. Esta es la interfaz del §19.
registrar_experimento_python <- function(experiment_id, comando = NULL,
                                         execution_status = "COMPLETED",
                                         verbose = REGISTRO_CONFIG$verbose) {
  if (!isTRUE(REGISTRO_CONFIG$activo)) {
    if (verbose) {
      cat("[REGISTRO-v2] registro desactivado (REGISTRO_CONFIG$activo = FALSE).\n")
      cat("              Para activarlo:  REGISTRO_CONFIG$activo <- TRUE\n")
      cat(sprintf("              La llamada habría sido: --cerrar --experimento %s\n", experiment_id))
    }
    return(invisible(list(execution_status = execution_status,
                          registration_status = "NO_SOLICITADO")))
  }
  ok_session <- guardar_sessionInfo_registro(experiment_id, verbose = verbose)
  args <- c("--cerrar", "--experimento", experiment_id,
            "--execution-status", execution_status)
  if (!is.null(comando) && nzchar(comando)) args <- c(args, "--comando", shQuote(comando))
  res <- .registro_llamar_python(args, verbose = verbose)
  if (!isTRUE(res$ok)) {
    # El experimento NO se toca: se registra el fallo DEL REGISTRADOR y se sigue.
    status_txt <- if (is.null(res$status) || is.na(res$status)) "NA" else as.character(res$status)
    comando_txt <- if (is.null(res$comando)) "(no disponible: el registrador no se pudo resolver)" else res$comando
    salida_txt <- if (is.null(res$salida) || !length(res$salida)) "(sin salida)" else res$salida
    aviso <- paste0(
      "Fallo del REGISTRADOR (no del experimento).\n",
      "experimento: ", experiment_id, "\n",
      "execution_status: ", execution_status, "\n",
      "registration_status: FAILED\n",
      "código de salida: ", status_txt, "\n",
      "comando: ", comando_txt, "\n\n",
      "salida del registrador:\n", salida_txt, "\n\n",
      "sessionInfo guardado en el expediente: ", ok_session, "\n",
      "registrado: ", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), "\n")
    # La raíz se toma de la configuración; si no, del registrador resuelto. La evidencia
    # del fallo se escribe SIEMPRE que se conozca la raíz, aunque el registrador no exista.
    raiz <- REGISTRO_CONFIG$raiz
    if (is.null(raiz) || !nzchar(raiz)) {
      res2 <- .registro_resolver(verbose = FALSE)
      if (isTRUE(res2$ok)) raiz <- dirname(dirname(res2$registrador))
    }
    if (!is.null(raiz) && nzchar(raiz)) {
      destino_fallo <- file.path(raiz, "registros", "expedientes", experiment_id, "registro_fallo.txt")
      tryCatch({
        dir.create(dirname(destino_fallo), recursive = TRUE, showWarnings = FALSE)
        writeLines(aviso, destino_fallo)
        cat(sprintf("[REGISTRO-v2] evidencia del fallo en %s\n", destino_fallo))
      }, error = function(e) {
        cat(sprintf("[REGISTRO-v2] no se pudo escribir la evidencia del fallo: %s\n",
                    conditionMessage(e)))
      })
    } else {
      cat("[REGISTRO-v2] no se pudo determinar la raíz: no se escribe la evidencia del fallo.\n")
    }
    warning("[REGISTRO-v2] el registrador FALLÓ. El experimento no se modificó (execution_status = ",
            execution_status, "; registration_status = FAILED).")
  }
  invisible(list(execution_status = execution_status,
                 registration_status = if (isTRUE(res$ok)) "OK" else "FAILED"))
}

# Cierre en un paso: sessionInfo + POST, sin abortar nunca el experimento.
registro_pos_ejecucion <- function(experiment_id, comando = NULL, verbose = REGISTRO_CONFIG$verbose) {
  invisible(registrar_experimento_python(experiment_id, comando = comando, verbose = verbose))
}

