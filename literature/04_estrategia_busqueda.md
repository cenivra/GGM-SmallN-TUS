# Estrategia de Búsqueda y Protocolo de Auditoría Bibliográfica

**Proyecto:** GGM Small-N TUS  
**Fecha de corte:** 26 de octubre de 2026  
**Ámbito metodológico:** Estimación de redes gaussianas gráficas en muestras pequeñas  
**Repositorio de literatura:** `literatura/`

---

## 1. Objetivo y Alcance

Este documento describe el protocolo formal de búsqueda, selección, verificación de integridad y documentación de la literatura científica utilizada para auditar metodológicamente los experimentos EXP-022, EXP-023 y EXP-024 del proyecto GGM Small-N TUS.

El objetivo fue identificar la literatura seminal y contemporánea capaz de responder con rigor matemático y estadístico a las siguientes cuestiones:
1. Las propiedades asintóticas y no asintóticas del criterio EBIC en dimensiones pequeñas y muestras reducidas ($n \in [15, 50], p \in [6, 11]$).
2. La mecánica de la inestabilidad en el método StARS y su dependencia del orden del grafo ($\binom{p}{2}$).
3. Las condiciones teóricas de esparsidad exigidas por la cota de error PFER en Stability Selection.
4. El comportamiento empírico documentado de la psicometría de redes en muestras clínicas pequeñas.
5. Las alternativas computacionales existentes (penalizaciones no convexas, modelos bayesianos, cálculo prospectivo de potencia).

---

## 2. Fuentes y Bases de Datos Consultadas

El proceso de búsqueda abarcó cuatro tipos principales de repositorios científicos:

1. **Bases de datos bibliográficas internacionales y biomédicas:**
   - **PubMed / MEDLINE / PubMed Central (PMC):** Enfocado en aplicaciones biomédicas, bioestadística y tutoriales psicométricos.
   - **Europe PMC:** Localización de textos completos en acceso abierto bajo licencias CC-BY.
2. **Servidores de Preprints y Repositorios Abiertos:**
   - **arXiv (stat.ME, stat.ML, math.ST):** Literatura estadística fundacional, preprints contemporáneos y versiones de autor.
   - **PsyArXiv:** Preprints de metodología psicométrica y análisis de redes en psicología clínica.
3. **Plataformas de Machine Learning y Estadística Matemática:**
   - **NeurIPS Proceedings / JMLR:** Actas formales de conferencias de primer nivel donde se publicaron EBIC (Foygel & Drton, 2010), StARS (Liu et al., 2010), GLASSO eficiente y `huge` (Zhao et al., 2012).
   - **JSTOR / Project Euclid / Oxford Academic:** Publicaciones del *Annals of Statistics*, *Biometrika*, *Biostatistics* y *JRSS-B*.
4. **Repositorios de Software y Documentación Oficial de Paquetes:**
   - **The Comprehensive R Archive Network (CRAN):** Manuales técnicos de referencia, viñetas oficiales y archivos fuente de paquetes R (`glasso`, `qgraph`, `huge`, `bootnet`, `GGMncv`, `BGGM`, `powerly`).
   - **GitHub:** Repositorios oficiales de código y código fuente de algoritmos en C/Fortran subyacentes.

---

## 3. Ecuaciones de Búsqueda Booleanas y Términos Clave

Las consultas se estructuraron de manera temática con sintaxis booleana estricta:

### Eje A: Fundamentos de EBIC y Criterios de Selección en GGMs
- **Consulta PubMed / arXiv:**
  ```text
  ("Extended Bayesian Information Criterion" OR "EBIC" OR "EBICglasso") AND 
  ("Gaussian Graphical Models" OR "inverse covariance" OR "precision matrix") AND 
  ("small sample" OR "asymptotics" OR "consistency" OR "sparsity")
  ```
- **Foco de recuperación:** Foygel & Drton (2010), Chen & Chen (2008), Schwarz (1978).

### Eje B: StARS y Métodos de Selección Basados en Estabilidad
- **Consulta Google Scholar / arXiv:**
  ```text
  ("StARS" OR "Stability Approach to Regularization Selection") AND 
  ("graphical models" OR "network estimation") AND 
  ("instability" OR "monotonization" OR "small sample" OR "graph size")
  ```
- **Foco de recuperación:** Liu, Roeder & Wasserman (2010), Zhao et al. (2012).

### Eje C: Stability Selection, Cotas de Error y Pares Complementarios
- **Consulta Europe PMC / JRSS-B:**
  ```text
  ("Stability Selection" OR "Complementary Pairs Stability Selection" OR "CPSS") AND 
  ("per-family error rate" OR "PFER" OR "subsampling") AND 
  ("Meinshausen" OR "Shah" OR "Samworth")
  ```
- **Foco de recuperación:** Meinshausen & Bühlmann (2010), Shah & Samworth (2013).

### Eje D: Psicometría de Redes y Muestras Clínicas Pequeñas
- **Consulta PubMed / PsyArXiv:**
  ```text
  ("psychological networks" OR "psychometric networks" OR "qgraph" OR "bootnet") AND 
  ("small sample size" OR "sample size planning" OR "power" OR "empty networks" OR "structure recovery")
  ```
- **Foco de recuperación:** Epskamp et al. (2018), Epskamp & Fried (2018), Constantin et al. (2023), Avalos-Tejeda & Calderon (2025).

### Eje E: Alternativas de Estimación (No Convexa y Bayesiana)
- **Consulta CRAN / JMLR / Psychometrika:**
  ```text
  ("Gaussian graphical model" OR "partial correlation network") AND 
  ("nonconvex" OR "SCAD" OR "MCP" OR "GGMncv" OR "Bayesian" OR "BGGM" OR "Spike-and-Slab")
  ```
- **Foco de recuperación:** Williams (2020), Williams & Rast (2020), Banerjee et al. (2008).

---

## 4. Criterios de Inclusión y Exclusión

### 4.1. Criterios de Inclusión
1. Publicaciones que abordan formalmente la formulación matemática de modelos gráficos gaussianos no dirigidos.
2. Artículos seminales que introducen o modifican criterios de selección de hiperparámetros (EBIC, StARS, Stability Selection).
3. Estudios teóricos o de simulación Monte Carlo que examinen el impacto del tamaño muestral ($n$) y la dimensión ($p$) en la recuperación del grafo.
4. Documentación y manuales oficiales de paquetes en CRAN utilizados en el ecosistema analítico de R.
5. Investigaciones empíricas psicométricas que documenten la tasa de falsos positivos, falsos negativos o redes vacías en condiciones de muestra reducida.

### 4.2. Criterios de Exclusión
1. Trabajos puramente descriptivos que aplican redes en psicología o psiquiatría sin discutir la metodología de regularización o estabilidad.
2. Modelos dirigidos (redes bayesianas causales, DAGs) no extrapolables a matrices de covarianza inversa simétricas.
3. Literatura sobre redes de covarianza de dimensión masiva ($p > 10,000$) donde los supuestos no aplican al contexto psicométrico ($p \le 20$).

---

## 5. Protocolo de Gestión de Accesos, Legalidad e Integridad de Archivos

Para garantizar el cumplimiento de normativas de propiedad intelectual y los estándares de reproducibilidad computacional:

1. **Textos Completos en Acceso Abierto (Open Access / Green OA):**
   - Se descargaron copias locales exclusivamente de repositorios abiertos oficiales, archivos institucionales de autores (por ejemplo, actas de NeurIPS, repositorios arXiv, sitios web académicos de Stanford y JMLR).
   - Para cada archivo PDF descargado, se calculó y verificó de forma automatizada su hash criptográfico **SHA-256**, registrándose formalmente en `01_matriz_bibliografica.csv` y en los manifiestos de reproducibilidad.
2. **Publicaciones con Restricción de Suscripción:**
   - En estricto apego a las directrices éticas y legales, **no se intentó vulnerar muros de pago ni utilizar mecanismos elusivos**.
   - Para estas obras, se consolidó en la biblioteca una ficha de registro exhaustiva que incluye metadatos completos, identificador DOI permanente, enlace formal a la editorial, resumen técnico analítico y vinculación directa con las hipótesis del proyecto.
3. **Privacidad y Rutas Relativas:**
   - Todo el sistema de referencias y enlaces de la biblioteca utiliza rutas relativas estandarizadas respecto al directorio raíz del proyecto (`literatura/articulos/...`), suprimiendo absolutamente cualquier ruta personal o absoluta.

---

## 6. Registro Cronológico de Auditoría y Verificación

| Fecha de Consulta | Base / Fuente | Identificador Clave | Acción Ejecutada | Integridad Verificada |
| :--- | :--- | :--- | :--- | :--- |
| **2026-10-26** | NeurIPS Proceedings | Foygel & Drton (2010) | Descarga PDF legal | SHA-256 verificado (`10aecea...`) |
| **2026-10-26** | arXiv.org | Liu et al. (2010) | Descarga PDF legal | SHA-256 verificado (`85ecf33...`) |
| **2026-10-26** | Oxford / Stanford | Friedman et al. (2008) | Descarga PDF legal | SHA-256 verificado (`ed2bb87...`) |
| **2026-10-26** | JRSS-B / Zurich | Meinshausen & Bühlmann (2010) | Descarga PDF legal | SHA-256 verificado (`c5ee858...`) |
| **2026-10-26** | JRSS-B / Cambridge | Shah & Samworth (2013) | Descarga PDF legal | SHA-256 verificado (`1d2139c...`) |
| **2026-10-26** | JMLR | Zhao et al. (2012) | Descarga PDF legal | SHA-256 verificado (`b07c9c3...`) |
| **2026-10-26** | CRAN Archive | Paquetes R (7 paquetes) | Auditoría de manuales y fuentes | Documentación estructurada |
| **2026-10-26** | PubMed / PsyArXiv | Epskamp (2018), Constantin (2023), Avalos (2025) | Extracción de metadatos y fichas | Fichas técnicas completas |
