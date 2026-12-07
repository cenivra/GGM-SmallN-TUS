# Ficha de Lectura 08: Constantin, Schuurman & Vermunt (2023)

## 1. Identificación y Metadatos
- **ID:** `CONSTANTIN2023`
- **Autores:** M. A. Constantin, Noémi K. Schuurman & Jeroen K. Vermunt
- **Año:** 2023
- **Título:** *powerly: Sample Size Planning for Psychological Networks*
- **Publicación:** *Behavior Research Methods*, 55(4), pp. 1832–1849
- **DOI:** https://doi.org/10.3758/s13428-022-01878-w
- **Tipo de documento:** Artículo en revista científica / Paquete de software R
- **Registro en biblioteca:** `articulos/07_Diseno_Simulacion_Monte_Carlo/`
- **Prioridad:** Prioridad 1 (Diseño Metodológico y Potencia)

---

## 2. Objetivo Principal
Desarrollar y validar un marco computacional y un paquete de software en R (`powerly`) para la planificación prospectiva del tamaño muestral en modelos gráficos gaussianos psicológicos, optimizando el tamaño $N$ necesario para alcanzar niveles predefinidos de potencia estadística para la recuperación de aristas (sensibilidad, especificidad y correlación de pesos).

---

## 3. Aportes Clave y Hallazgos Metodológicos
1. **Curvas de Potencia en Redes:**
   Constantin et al. demuestran empíricamente que la recuperación de aristas mediante EBICglasso sigue curvas sigmoideas de potencia en función de $N$:
   - Para un grafo de $p=10$ nodos con densidad moderada (alrededor del 20-30% de aristas verdaderas), alcanzar una potencia nominal del **80% de sensibilidad** ($\text{TPR} \ge 0.80$) requiere comúnmente entre **$N = 250$ y $N = 400$ observaciones**.
   - Para tamaños de muestra en el rango $N \in [15, 30]$, la potencia estadística para detectar aristas con magnitud de correlación parcial típica ($|r| \in [0.15, 0.25]$) es inferior al **20%**.
2. **Impacto de la Densidad y Magnitud:**
   La potencia depende críticamente del número total de parámetros a estimar ($\binom{p}{2}$) y de la magnitud absoluta de las aristas más débiles del grafo.

---

## 4. Relevancia Directa para el Proyecto GGM Small-N TUS
- **Fundamento formal del límite de potencia:** Explica por qué en EXP-024 la sensibilidad media de los métodos autónomos en $n=15$ no superó 0.45. No se trata únicamente de un defecto del criterio de penalización, sino de una restricción fundamental impuesta por la relación señal-ruido en muestras pequeñas.
- Permite justificar en el manuscrito la necesidad de planificar estudios prospectivos con `powerly` antes de recolectar datos empíricos en poblaciones clínicas complejas.
