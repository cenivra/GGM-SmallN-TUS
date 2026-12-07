# Formalización en Lean 4.28.0 (`formalizacion_lean/`)

Este proyecto Lake formaliza las propiedades estructurales y de identificabilidad utilizadas en **GGM SMALL**:

- `GGMSmall/AxiomAudit.lean`: auditoría de axiomas empleados.
- `GGMSmall/CriteriosYEstabilidad.lean`: propiedades de criterios de selección y perfiles de estabilidad.
- `GGMSmall/GrafosYMatrices.lean`: propiedades de grafos no dirigidos y matrices simétricas.
- `GGMSmall/IdentificabilidadYCorrelaciones.lean`: no-identificabilidad cuando $n - p - 1 \le 0$, invalidez de AICc y dominancia diagonal $2\times 2$.
- `GGMSmall/MetricasRecuperacion.lean`: propiedades de métricas de recuperación estructural.
- `GGMSmall/SmokeLocal.lean`: prueba mínima de compilación local.

## Dependencias y compilación reproducible

- **Lean:** `leanprover/lean4:v4.28.0` (definido en `lean-toolchain`).
- **Mathlib:** fijado por commit exacto en `lake-manifest.json` (`mathlib4` `v4.28.0`). No se versiona `.lake/`.

Para compilar localmente tras clonar el repositorio:

```bash
cd formalizacion_lean
lake exe cache get
lake build
```

> Nota: `formalizacion_lean/` formaliza exclusivamente proposiciones matemáticas y estructurales. Ningún resultado estadístico empírico se declara demostrado únicamente por la existencia de un módulo Lean.
