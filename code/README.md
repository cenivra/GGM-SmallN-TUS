# Código fuente de GGM SMALL

Este directorio contiene la implementación real y completa de **GGM SMALL** para estimación, diagnóstico de colapso, selección de modelos y análisis de estabilidad en Modelos Gráficos Gaussianos (GGM) bajo regímenes *small-n / high-p*.

## Estructura

- `code/R/GGM_SMALL_n_PSICOMETRICO.R`: motor principal de estimación y simulación (`V3.1`), sanitizado para resolver rutas relativas al repositorio.
- `code/R/estimador_ggm_small.R`: estimador consolidado con manejo tipado de fallos (`new_ggm_failure()` / `is_ggm_failure()`) para matrices degeneradas o caminos vacíos.
- `code/R/diagnostico_EBIC_NaN_v1.R`, `diagnostico_umbral_v1.R`, `regresion_motor_EBIC_v1.R`, `verif_instrumentacion_EBIC_v1.R`: módulos de diagnóstico y regresión sobre inestabilidad numérica y colapso de EBIC.
- `code/R/_oct/`: evolución modular `_oct` (`GGM_SMALL_n_PSICOMETRICO_oct.R`, `DRIVER_oct.R`, `_runner_oct_grid.R` y notas técnicas).
- `code/python/registrar_experimentos.py` e `inspeccionar_resultados.py`: registrador criptográfico de experimentos (hashes SHA-256) e inspector de resultados.

## Ejecución básica

Desde la raíz del repositorio:

```bash
Rscript tests/R/run_verification_tests.R
```

Para pruebas sobre datos sintéticos sin dependencias de bases clínicas privadas, utilizar los scripts de simulación en `experimentos/EXP-026/` y la suite de verificación en `tests/R/`.
