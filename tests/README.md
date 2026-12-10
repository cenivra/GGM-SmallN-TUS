# Pruebas

Este directorio contiene las suites automatizadas de integridad y reproducibilidad (sin dependencias de datos clínicos privados):

1. **Suite de verificación en R (`tests/R/run_verification_tests.R`)**: 18 pruebas unitarias y de contrato que verifican el ordenamiento de `glassopath`, la no-acotación de criterios en régimen saturado, el contrato de fallo tipado (`new_ggm_failure()` / `is_ggm_failure()`) en `code/R/estimador_ggm_small.R` y el determinismo de las salidas.
   ```bash
   Rscript tests/R/run_verification_tests.R
   ```
2. **Suite de infraestructura del registrador en Python (`tests/python/tests_infraestructura_registrador_v2.py`)**: 76 pruebas automatizadas sobre `code/python/registrar_experimentos.py` (inventarios, hashing SHA-256, manejo UTF-8, estados de falla y prevención de sobrescritura).
   ```bash
   python tests/python/tests_infraestructura_registrador_v2.py
   ```
3. **Reproducibilidad científica de experimentos (`tests/verificar_experimentos.py`)**: valida el emparejamiento estricto de condiciones, invarianza paramétrica y consistencia de métricas sobre `results/simulacion/` (EXP-018 a EXP-025).
   ```bash
   python tests/verificar_experimentos.py
   ```
4. **Integridad SHA-256 (`tests/generar_manifiesto.py` y `tests/check_hashes.sh`)**: generan y verifican `manifests/SHA256_REPO.txt`.
   ```bash
   bash tests/check_hashes.sh
   ```
