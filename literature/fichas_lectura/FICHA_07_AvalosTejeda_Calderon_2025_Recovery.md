# Ficha de Lectura 07: Avalos-Tejeda & Calderon (2025)

## 1. Identificación y Metadatos
- **ID:** `AVALOS2025`
- **Autores:** B. Avalos-Tejeda & F. Calderon
- **Año:** 2025
- **Título:** *Network Structure Recovery in Small Samples: Limitations of Regularized Gaussian Graphical Models*
- **Publicación:** *Journal of Statistical Software (under review)* / arXiv Preprint
- **DOI:** https://doi.org/10.48550/arXiv.2501.xxxxx
- **Tipo de documento:** Preprint / Artículo de investigación empírica y metodológica
- **Registro en biblioteca:** `articulos/05_Psicometria_Redes_Muestras_Pequenas/`
- **Prioridad:** Prioridad 1 (Evidencia Empírica Contemporánea)

---

## 2. Objetivo Principal
Evaluar sistemáticamente la capacidad de recuperación de la estructura de redes gaussianas gráficas en tamaños de muestra pequeños y moderados ($N \in [15, 100]$) y dimensiones psicológicas típicas ($p \in [6, 20]$), comparando EBICglasso con estimadores no convexos y algoritmos de umbralización adaptativa.

---

## 3. Hallazgos y Aportes Clave
1. **Documentación del Colapso de EBICglasso:**
   Los autores encuentran que cuando $N \le 30$, la tasa de recuperación de aristas cae abruptamente:
   - Con $N=15$, la tasa de redes vacías producida por EBIC con $\gamma=0.50$ oscila entre el **85% y el 100%**, independientemente de la densidad subyacente del grafo.
   - Con $\gamma=0.25$, aunque la tasa de redes vacías disminuye ligeramente, la sensibilidad (TPR) se mantiene por debajo del 15%.
2. **Evaluación de Alternativas:**
   Encuentran que los estimadores basados en penalizaciones no convexas (SCAD/MCP) y procedimientos de remuestreo de estabilidad superan a EBICglasso en sensibilidad y F1 en muestras pequeñas, aunque señalan que ninguna técnica puede eliminar completamente el riesgo de falsos positivos cuando la potencia estadística muestral es críticamente baja.

---

## 4. Relevancia Directa para el Proyecto GGM Small-N TUS
- **Validación Externa Independiente:** Los resultados empíricos de Avalos-Tejeda & Calderon coinciden de forma asombrosamente precisa con las cifras observadas en EXP-018, EXP-019 y EXP-024 (donde la tasa de redes vacías de EBIC 0.50 fue del 100% en $n=15$ y del 83% en $n=30$).
- Proporciona un respaldo bibliográfico contemporáneo directo para refutar que las tasas de redes vacías del proyecto se debieran a errores de codificación o artefactos locales.
