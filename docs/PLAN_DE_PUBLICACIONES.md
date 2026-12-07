# Plan de publicaciones — GGM SMALL

> **Actualización (2026-12-07):** Este plan reemplaza la asignación editorial previa (que proponía *Psychometrika*) para reflejar la estrategia independiente de **GGM SMALL**. Las decisiones previas se conservan en `CHANGELOG.md`.

## Artículo principal de GGM SMALL

- **Título de trabajo:** *Edge-Level Consensus and Structured Uncertainty in Gaussian Graphical Models When Observations Are Scarce and Variables Are Many*
- **Contribución:** Demostración formal (con verificación en Lean 4) y empírica de los límites de identificabilidad ($n - p - 1 < 0$), la no-acotación de criterios de información en régimen saturado, la bifurcación de criterios de selección (colapso de EBIC / inevaluabilidad de AICc frente a densidad de AIC y BIC), la disociación inclusión–signo, y una descomposición descriptiva núcleo–incertidumbre sin reclamar recuperación del grafo verdadero.
- **Evaluación de revistas candidatas (6 evaluadas):**
  1. **Opción principal:** *Behavior Research Methods* (Springer Nature) — revisión doble ciego; audiencia directa de psicometría cuantitativa y métodos computacionales; admite declaración de datos clínicos no redistribuibles con código y simulaciones abiertas.
  2. **Segunda opción:** *Multivariate Behavioral Research* (Taylor & Francis) — revisión doble ciego; enfoque en modelado multivariado y psicometría.
  3. **Tercera opción (respaldo):** *Journal of Statistical Computation and Simulation* (Taylor & Francis) — enfoque en simulación Monte Carlo y comparación de estimadores.
  - Otras evaluadas y descartadas como primera opción: *Psychological Methods* (mayor orientación tutorial sustantiva), *Journal of Applied Statistics* (límite estricto de 20 páginas), *Journal of Multivariate Analysis* (perfil asintótico-teórico).

## Política de publicación del manuscrito en el repositorio

Dado que la revista objetivo principal (*Behavior Research Methods*) y la alternativa (*Multivariate Behavioral Research*) utilizan **revisión por pares doble ciego** y el manuscrito se encuentra en preparación previa al envío formal, el PDF compilado y las fuentes LaTeX completas se mantienen preparados en el entorno local sin publicarse abiertamente en este repositorio hasta completar la etapa editorial correspondiente. Todos los artefactos reproducibles (código, simulaciones, pruebas y formalización Lean 4) sí se publican íntegramente aquí.
