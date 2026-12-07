# Requisitos del entorno

## R (análisis, estimación y suite de verificación)

Versión verificada: **R 4.6.1** (`renv.lock` disponible en la raíz del repositorio cuando aplica).

Paquetes principales utilizados por el motor y los experimentos:
- `glasso` (1.11)
- `qgraph` (1.9.8)
- `huge` (1.6)
- `BDgraph` (2.74)
- `BGGM` (2.1.6)
- `bootnet` (1.8)
- `Matrix` (1.7-5), `igraph` (2.3.2), `psych` (2.6.5), `MASS` (7.3-65), `mvtnorm` (1.4-1), `corpcor` (1.6.10), `jsonlite` (2.0.0), `data.table` (1.18.4), `testthat` (3.3.2), `renv` (1.3.1).

## Python (registrador de experimentos y verificación)

- **Python 3.11+** (verificado en Python 3.13.18).
- Biblioteca estándar para `code/python/registrar_experimentos.py` y `tests/generar_manifiesto.py`.
- `pandas` para `tests/verificar_experimentos.py`.

## Lean 4 y Mathlib (`formalizacion_lean/`)

- **Toolchain exacto:** `leanprover/lean4:v4.28.0` (Lake 5.0.0).
- **Dependencia externa:** `mathlib4` fijada en `formalizacion_lean/lake-manifest.json` (no se incluye `.lake/` ni el repositorio completo de Mathlib).
- Compilación reproducible:
  ```bash
  cd formalizacion_lean
  lake exe cache get
  lake build
  ```

## Notas operativas

- Todos los scripts públicos resuelven sus rutas de forma relativa a la raíz del repositorio.
- Un archivo `.RData` de sesión no es respaldo del código ni se versiona en el repositorio.
