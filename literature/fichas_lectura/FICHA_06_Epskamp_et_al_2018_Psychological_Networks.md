# Ficha de Lectura 06: Epskamp, Borsboom & Fried (2018)

## 1. Identificación y Metadatos
- **ID:** `EPSKAMP2018`
- **Autores:** Sacha Epskamp, Denny Borsboom & Eiko I. Fried
- **Año:** 2018
- **Título:** *Estimating psychological networks and their accuracy: A tutorial paper*
- **Publicación:** *Behavior Research Methods*, 50(1), pp. 195–212
- **DOI:** https://doi.org/10.3758/s13428-017-0862-0
- **Tipo de documento:** Tutorial metodológico de referencia
- **Registro en biblioteca:** `articulos/05_Psicometria_Redes_Muestras_Pequenas/`
- **Prioridad:** Prioridad 1 (Contexto en Psicometría)

---

## 2. Objetivo Principal
Introducir a la comunidad de ciencias psicológicas y clínicas una guía paso a paso para estimar modelos gráficos gaussianos regularizados mediante EBICglasso, evaluar la precisión de los pesos de las aristas mediante bootstrap no paramétrico, y cuantificar la estabilidad del orden de centralidad de los nodos con bootstrap de remoción de casos (CS-coefficient).

---

## 3. Prácticas Metodológicas Establecidas
1. **El Workflow Estándar de Psicometría:**
   Popularizó la combinación de la matriz de correlaciones de Pearson o policóricas con GLASSO y el criterio de selección EBIC con $\gamma = 0.50$ (como valor predeterminado conservador para minimizar falsos positivos) o $\gamma = 0.25$ (para análisis exploratorios más sensibles).
2. **Recomendaciones de Tamaño Muestral:**
   Los autores enfatizan que para estimar redes estables con 10 a 20 nodos se recomiendan tamaños de muestra mínimos de **$N \ge 250$ a $N \ge 500$ sujetos**.
3. **Advertencias Explícitas sobre Muestras Pequeñas:**
   Reconocen que en muestras pequeñas ($N < 100$), los intervalos de confianza bootstrap para los pesos de las aristas son excesivamente amplios, la estabilidad de centralidad se degrada drásticamente y la potencia para detectar aristas reales cae notablemente.

---

## 4. Relevancia Directa para el Proyecto GGM Small-N TUS
- **Contexto histórico del problema:** Explica por qué el paquete `qgraph::EBICglasso` y `bootnet` se convirtieron en el estándar ubicuo en la literatura clínica sobre trastornos por uso de sustancias (TUS), y cómo la adopción acrítica de $\gamma=0.50$ fuera de los rangos muestrales recomendados condujo al colapso sistemático hacia redes vacías cuando los investigadores clínicos intentaron aplicar el método en cohortes pequeñas ($n=15, 30$).
