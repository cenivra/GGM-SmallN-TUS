# GGM Small-n — Redes psicométricas en muestras pequeñas

![Estado: reproducible](https://img.shields.io/badge/estado-reproducible-brightgreen)
![Lean 4.28.0](https://img.shields.io/badge/Lean-4.28.0%20%2B%20Mathlib-blue)
![Datos clínicos: no incluidos](https://img.shields.io/badge/datos%20cl%C3%ADnicos-no%20incluidos-lightgrey)

Repositorio público y reproducible de **GGM SMALL**, proyecto metodológico sobre estimación penalizada, colapso de selección de modelos y estabilidad estructural en Modelos Gráficos Gaussianos (GGM) cuando el cociente entre observaciones y variables es desfavorable ($n \ll p$ o $n$ ultra-pequeño).

## Qué problema aborda

En psicometría de redes y psicología clínica suelen estimarse redes gaussianas con muestras pequeñas frente a la dimensión del instrumento. Este proyecto demuestra formal y empíricamente que:

1. Cuando $n - p - 1 < 0$, el modelo gaussiano saturado no es identificable y la verosimilitud perfilada es no acotada inferiormente.
2. Incluso con grados de libertad nominales positivos ($n - p - 1 > 0$), matrices de correlación empíricas pueden ser deficientes de rango.
3. Los criterios de selección estándar (EBIC, AICc, AIC, BIC) se bifurcan entre colapso a grafos vacíos o redes densas inestables.
4. Condicional a la inclusión de una arista, la consistencia de signo es marcadamente más estable que la inclusión misma (*disociación inclusión–signo*).

## Qué contiene el repositorio

- **`code/`** — Código fuente completo de **GGM SMALL**:
  - `code/R/GGM_SMALL_n_PSICOMETRICO.R` (motor principal `V3.1`), `code/R/estimador_ggm_small.R` (estimador consolidado con contrato de fallo tipado), módulos de diagnóstico de EBIC y rama modular `code/R/_oct/`.
  - `code/python/registrar_experimentos.py` e `inspeccionar_resultados.py` (registrador criptográfico SHA-256).
- **`formalizacion_lean/`** — Proyecto Lake reproducible en **Lean 4.28.0** con dependencia **Mathlib** fijada por commit en `lake-manifest.json` y los 6 módulos formales en `GGMSmall/`.
- **`experimentos/`** — Protocolos, scripts, entradas de laboratorio y registro maestro (`registro.csv`) de `EXP-015` a `EXP-026`.
- **`results/`** — Resultados sintéticos abiertos (`results/simulacion/`, incluyendo `EXP-018` a `EXP-026`) y resultados empíricos agregados no identificables (`results/evaluacion_empirica_agregada/`).
- **`tests/`** — Suites de verificación en R (`tests/R/run_verification_tests.R`, 18 pruebas), Python (`tests/python/tests_infraestructura_registrador_v2.py`, 76 pruebas; `tests/verificar_experimentos.py`) e integridad SHA-256 (`tests/generar_manifiesto.py`, `tests/check_hashes.sh`).
- **`verificacion/`** — Dictamen final, auditorías de código y tablas de trazabilidad/reproducibilidad.
- **`literature/`** — Guías de lectura, matriz bibliográfica `.bib`/`.csv` y fichas técnicas de paquetes (sin PDFs con derechos de autor).
- **`docs/` y `data_spec/`** — Especificación de variables, notas de privacidad, requisitos del entorno y plan de publicaciones.
- **`manuscript/`** — Estado editorial (retenido localmente durante revisión doble ciego; ver `manuscript/README.md`).

## Qué datos NO se distribuyen

Por protección de privacidad de participantes, **no se incluyen bases clínicas individuales**, ni archivos `.sqlite`, `.db`, `.RData`, `.rds` o `.xlsx` con registros de personas. Las evaluaciones clínicas se reportan únicamente como métricas agregadas sin identificadores en `results/evaluacion_empirica_agregada/`.

## Instalación y ejecución rápida

### 1. Pruebas en R (requiere R 4.x y `glasso`, `Matrix`, `MASS`)
```bash
Rscript tests/R/run_verification_tests.R
```

### 2. Pruebas en Python y verificación de integridad
```bash
python tests/python/tests_infraestructura_registrador_v2.py
python tests/verificar_experimentos.py
bash tests/check_hashes.sh
```

### 3. Formalización Lean 4.28.0 + Mathlib
```bash
cd formalizacion_lean
lake exe cache get
lake build
```

## Cómo citar

Ver `CITATION.cff` para los metadatos de cita en formato CFF (v0.2.0, licencia MIT).
