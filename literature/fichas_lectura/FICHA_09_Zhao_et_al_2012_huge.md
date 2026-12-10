# Ficha de Lectura 09: Zhao, Liu, Roeder, Lafferty & Wasserman (2012)

## 1. Identificación y Metadatos
- **ID:** `ZHAO2012`
- **Autores:** Tuo Zhao, Han Liu, Kathryn Roeder, John Lafferty & Larry Wasserman
- **Año:** 2012
- **Título:** *The huge Package for High-dimensional Undirected Graph Estimation in R*
- **Publicación:** *Journal of Machine Learning Research (JMLR)*, 13, pp. 1059–1062
- **Enlace oficial:** https://jmlr.org/papers/volume13/zhao12a/zhao12a.pdf
- **Tipo de documento:** Artículo en revista científica / Paquete de software R
- **Disponibilidad local:** `articulos/06_Alternativas_Estimacion/Zhao_et_al_2012_huge_R_Package.pdf`
- **Integridad SHA-256:** `b07c9c3b17faf9605e5af0bd967055c1e4cb7f5729b7941654cac8ed19fc9d0f`
- **Prioridad:** Prioridad 1 (Implementación Computacional de Referencia)

---

## 2. Objetivo Principal
Presentar el paquete R `huge` (*High-dimensional Undirected Graph Estimation*), un entorno computacional modular y altamente optimizado en C para la estimación de grafos no dirigidos en alta dimensión, que integra estimación penalizada (GLASSO, Meinshausen-Bühlmann, TIGER), transformaciones no paranormale y métodos de selección de hiperparámetros (StARS, RIC y EBIC).

---

## 3. Aportes Técnicos y Estructura del Software
1. **Motor Computacional Optimizado:**
   Implementa un solver GLASSO en C que supera en velocidad al paquete `glasso` tradicional mediante filtrado previo de componentes conexas y esquemas de descenso por coordenadas adaptativos.
2. **Implementación Canónica de StARS:**
   La función `huge.select(..., criterion = "stars")` constituye la implementación canónica y más citada del algoritmo StARS en el ecosistema de R. Incorpora de manera nativa:
   - Control de submuestreo aleatorio ($N=20$ réplicas por defecto).
   - Cálculo matricial vectorizado de las probabilidades $\theta_e(\lambda)$ e inestabilidades $\psi_e(\lambda)$.
   - Cuasimonotonización $D^*(\lambda) = \sup_{\lambda' \ge \lambda} D(\lambda')$.
   - Selección del $\lambda$ óptimo según el umbral de corte $\beta$ (por defecto $\beta = 0.10$ en `huge`, a diferencia de $\beta = 0.05$ en el paper original).

---

## 4. Relevancia Directa para el Proyecto GGM Small-N TUS
- **Auditoría de código de StARS:** Permitió verificar que la implementación interna de StARS desarrollada en Python en el proyecto reproduce con fidelidad matemática el comportamiento del código C de `huge`.
- **Explicación del impacto de $\beta$:** La divergencia entre el $\beta=0.05$ recomendado teóricamente por Liu et al. (2010) y el $\beta=0.10$ implementado por defecto en `huge` corrobora la necesidad documentada en EXP-023 de realizar análisis de sensibilidad sobre este parámetro en lugar de considerarlo una constante universal.
