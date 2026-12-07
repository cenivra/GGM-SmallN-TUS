# Biblioteca Científica GGM Small-N TUS

**Proyecto:** GGM Small-N TUS  
**Fecha de consolidación:** 26 de octubre de 2026  
**Iteración experimental de referencia:** `iteraciones_experimentales/ITER_2026-10-26_01/`  
**Informe integrado auditado:** `iteraciones_experimentales/ITER_2026-10-26_01/20_informe_integrado_jornada_2026-10-26.md`

---

## 1. Propósito y Alcance

Esta biblioteca científica proporciona la base teórica, matemática y empírica necesaria para auditar, interpretar y fundamentar metodológicamente las decisiones experimentales del proyecto GGM Small-N TUS, con especial énfasis en los resultados de la jornada experimental del 26 de octubre de 2026 (EXP-022, EXP-023 y EXP-024).

La biblioteca resuelve la pregunta central planteada por la serie experimental:
> **¿A qué se debe el colapso sistemático de la estimación de redes gaussianas gráficas en muestras clínicas pequeñas ($n \le 30$)? ¿Es una ausencia de señal empírica, un fallo del algoritmo GLASSO, o una patología intrínseca de los criterios de selección de hiperparámetros (EBIC y StARS)?**

---

## 2. Mapa de Navegación de Documentos Maestros

La biblioteca se estructura en torno a cinco documentos maestros en la raíz del directorio `literatura/`:

```
literatura/
├── README.md                                  # Mapa global y visión de conjunto de la biblioteca
├── 00_guia_lectura_priorizada.md              # Plan de lectura estructurado en Prioridades 0, 1 y 2
├── 01_matriz_bibliografica.csv                # Matriz consolidada de obras, metadatos, hashes y preguntas que resuelven
├── 02_bibliografia.bib                        # Archivo BibTeX maestro con entradas verificadas
├── 03_revision_critica_EXP022_EXP023_EXP024.md# Auditoría epistémica y matemática de los experimentos
├── 04_estrategia_busqueda.md                  # Protocolo formal de búsqueda, queries booleanas y criterios
├── 05_auditoria_correctiva_interna_2026-10-26.md # Auditoría forense de cifras primarias, erratas y moderación epistémica
├── articulos/                                 # Textos completos en acceso abierto y registros temáticos
│   ├── 01_EBIC_BIC/                           # Foygel & Drton (2010), Chen & Chen (2008), Schwarz (1978)
│   ├── 02_GLASSO_GGM/                         # Friedman et al. (2008), Banerjee et al. (2008)
│   ├── 03_StARS/                              # Liu, Roeder & Wasserman (2010)
│   ├── 04_Stability_Selection/                # Meinshausen & Bühlmann (2010), Shah & Samworth (2013)
│   ├── 05_Psicometria_Redes_Muestras_Pequenas/# Epskamp et al. (2018), Avalos-Tejeda & Calderon (2025)
│   ├── 06_Alternativas_Estimacion/            # Zhao et al. (2012, huge), Williams (2020, GGMncv/BGGM)
│   └── 07_Diseno_Simulacion_Monte_Carlo/      # Constantin et al. (2023, powerly)
├── fichas_lectura/                            # Fichas técnicas analíticas individuales (9 obras clave)
├── documentacion_paquetes/                    # Fichas técnicas de paquetes en R (glasso, qgraph, huge, etc.)
└── repositorios_codigo/                       # Enlaces, versiones y módulos de repositorios de código abierto
```

---

## 3. Síntesis de los Hallazgos de la Auditoría Científica (Conciliados con EXP-024)

1. **La penalización de EBIC en $n \le 30$ impone un costo muy severo:**
   - La descomposición analítica de la penalización muestra que el término combinado $\Delta \text{Pen} = \log(n) + 4\gamma\log(p)$ impone un costo marginal por arista de $6.292$ unidades de devianza en $n=15, p=6$ con $\gamma=0.50$.
   - En la replicación masiva de EXP-024 ($N=100$ realizaciones), esto indujo una **tasa de redes vacías del 83.0%** en $n=15, p=6$ y del **89.0%** en $n=15, p=11$. No es una imposibilidad matemática absoluta (un 17% retuvo aristas ante fluctuaciones muestrales fuertes), pero sí una sobrepenalización asintótica severa.
2. **StARS sufre de una patología de granularidad en grafos pequeños ($p \le 6$):**
   - En $p=6$, hay solo 15 aristas posibles. La inestabilidad aportada por una sola arista fluctuante es $0.0333$; dos aristas inestables aportan $0.0667$, superando de inmediato el umbral estándar $\beta=0.05$.
   - La cuasimonotonización $D^*(\lambda)$ congela la selección en $\lambda_{\max}$ (grafo vacío) en el **99% al 100% de las réplicas**. En $p=11$ ($\binom{11}{2}=55$), la granularidad más fina mitiga este efecto.
3. **Stability Selection satura si la grilla de regularización no tiene parada temprana:**
   - La cota formal de error PFER de Meinshausen & Bühlmann (2010) exige que el número promedio de aristas seleccionadas sea pequeño ($q \ll M = \binom{p}{2}$). Al descender a $\lambda_{\min} = 0.01 \lambda_{\max}$, las redes se vuelven densas, $q \to 15$, y la cota PFER se anula matemáticamente, explicando por qué $\pi_{\text{thr}}=0.75$ seleccionó el 100% de aristas en EXP-023 y EXP-024 (F1 = $0.257$ en $n=15$; $0.353$ en $n=30$).
4. **El Estimador Oráculo retrospectivo confirma la presencia de señal en la trayectoria:**
   - En las 600 realizaciones independientes de EXP-024, el estimador Oráculo sobre el camino de GLASSO alcanzó un F1 medio de **0.480 en $n=15, p=6$**, **0.594 en $n=30, p=6$**, y **0.708 en $n=60, p=6$**, con una tasa del **0.0% de redes vacías**.
   - Esto prueba que la trayectoria generada por GLASSO contiene modelos con precisión y sensibilidad, si bien se trata de un benchmark teórico retrospectivo que ningún criterio no supervisado actual logra seleccionar automáticamente sin supervisión.
5. **Transición metodológica necesaria:**
   - La evidencia teórica y empírica descarta el uso de EBIC $\gamma=0.50$ y StARS $\beta=0.05$ como soluciones automáticas en muestras pequeñas. Se recomienda explorar formalmente esquemas de particiones complementarias (CPSS, Shah & Samworth 2013), regularización no convexa (`GGMncv`) e inferencia bayesiana con cuantificación continua de incertidumbre (`BGGM`).

---

## 4. Estándares de Integridad y Reproducibilidad

- **Verificación criptográfica:** Todos los archivos PDF locales incorporados a la biblioteca cuentan con su hash SHA-256 verificado y registrado en `01_matriz_bibliografica.csv`.
- **Cumplimiento legal y ético:** Los documentos provienen exclusivamente de repositorios abiertos oficiales. Para obras bajo suscripción comercial, se preservaron resúmenes y metadatos sin vulnerar mecanismos de acceso.
- **Rutas relativas estrictas:** Toda la documentación utiliza rutas relativas respecto a la raíz del proyecto para asegurar portabilidad y reproducibilidad entre distintos entornos computacionales.
