# Ficha Técnica de Paquete: bootnet

## 1. Identificación y Metadatos
- **Paquete:** `bootnet`
- **Versión auditada:** 1.6 (CRAN)
- **Autores:** Sacha Epskamp y Eiko I. Fried
- **Mantenedor:** Sacha Epskamp
- **Licencia:** GPL-2
- **Enlace CRAN:** https://CRAN.R-project.org/package=bootnet
- **Repositorio:** https://github.com/cran/bootnet

---

## 2. Descripción General y Alcance
`bootnet` implementa métodos de remuestreo bootstrap para evaluar la precisión y estabilidad de los parámetros estimados en redes psicológicas. Permite computar intervalos de confianza no paramétricos para los pesos de las aristas y calcular el coeficiente de estabilidad de correlación (CS-coefficient) para métricas de centralidad bajo remoción sucesiva de casos (*case-dropping bootstrap*).

---

## 3. Funciones Principales y Parámetros
- `estimateNetwork(data, default = "EBICglasso", ...)`: Interfaz unificada que ajusta modelos de red utilizando diversos paquetes subyacentes (`qgraph`, `huge`, etc.).
- `bootnet(data, nBoots = 1000, default = "EBICglasso", type = c("nonparametric", "case", "node", "person"), ...)`:
  - `nBoots`: Número de iteraciones bootstrap (recomendado $\ge 1000$ o $\ge 2500$ para publicación).
  - `type = "nonparametric"`: Evalúa la precisión muestral de las aristas.
  - `type = "case"`: Evalúa la estabilidad de la centralidad bajo reducción del tamaño muestral.
- `corStability(bootnet_obj)`: Calcula el coeficiente de estabilidad CS ($CS_{\text{cor}=0.7}$), el cual representa la proporción máxima de casos que pueden descartarse manteniendo una correlación $\ge 0.70$ con los índices de la muestra completa con un 95% de probabilidad. Epskamp et al. recomiendan $CS \ge 0.25$ como mínimo aceptable y $CS \ge 0.50$ como valor deseable.

---

## 4. Comportamiento en Muestras Pequeñas ($n \le 30$)
1. **Inestabilidad del CS-coefficient:** En muestras de $n=15$ o $n=30$, descartar una fracción de la muestra deja submuestras diminutas ($n_{\text{sub}} \le 10$), provocando singularidades matriciales y estimaciones erráticas. Típicamente, el coeficiente CS resulta no computable o cercano a cero.
2. **Propagación del Colapso de EBIC:** Si el estimador base es `EBICglasso` con $\gamma=0.50$, la mayoría de las réplicas bootstrap estiman redes vacías, produciendo intervalos de confianza colapsados en cero para casi todas las aristas.
