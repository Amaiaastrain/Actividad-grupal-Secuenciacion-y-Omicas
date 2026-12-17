# ANÁLISIS DE EXPRESIÓN DIFERENCIAL:

## 1. DESCRIPCIÓN
Este apartado contiene la información asociada al análisis de expresión diferencial de los genes a partir de dos matrices de recuentos obtenidas utilizando diferentes herramientas.  
El objetivo es identificar aquellos genes cuya expresión presenta diferencias entre los dos grupos de muestras analizados. Para ello, se emplean dos herramientas estadísticas: DESeq2 y edgeR, con el fin de comparar los resultados obtenidos mediante ambos métodos. 

## 2. CONTENIDO
- **Datos (matrices).** Contiene las dos matrices de recuento de entrada ("matriz_counts_1.csv" y "matriz_counts_2.csv").
- **Código R.** Contiene el script completo del análisis ("expresiondiferencial_volcanoplots.R"), en el que se incluye tanto el análisis de expresión diferencial como la visualización de los volcano plots. Es un único script que debe ejecutarse dos veces, una para cada matriz de recuentos.
- **Resultados.** Contiene tablas (.csv) y gráficos (.png) generados por el script. Cada archivo termina en "matriz1" o "matriz2", según la matriz de la que procede.

## 3. ANÁLISIS DE EXPRESIÓN DIFERENCIAL
El análisis se realiza en RStudio utilizando los paquetes ya mencionados DESeq2 y edgeR.  
Se parte de dos matrices de recuentos, que contienen el número de lecturas asignadas a cada gen en las distintas muestras. No se utilizan las matrices normalizadas, ya que DESeq2 y edgeR normalizan internamente (mediana de cocientes y TMM, respectivamente). Los posibles valores decimales de las matrices se redondean a enteros.

Hay que mencionar varios aspectos relevantes del análisis:
- Para el **filtrado**, conservamos los genes con al menos 10 recuentos en al menos tres muestras.
- La variabilidad entre réplicas del mismo grupo es prácticamente nula. Por este motivo, para cada herramienta se ha realizado lo siguiente:
  - **DESeq2:** El ajuste de la curva de dispersión no es viable. Se han utilizado las dispersiones estimadas gen a gen y el test de Wald.
  - **edgeR:** Se ha llevado a cabo la normalización TMM y el test de razón de verosimilitud ("glmFit" y "glmLRT"), ya que el test quasi-likelihood no es fiable con tan poca variabilidad.
- Se ha utilizado como criterio para considerar un gen diferencialmente expresado que el p-valor ajustado (padj, FDR) sea inferior a 0.05 y que el valor absoluto de log2FC sea superior a 1.

### Cómo ejecutar el script
1. Al inicio del script, se elige una matriz con las variables "archivo_matriz" y "nombre_analisis".
2. Ejecutamos el script de principio a fin y repetimos el proceso con la otra matriz, cambiando de nuevo esas dos variables. 

## 4. INTERPRETACIÓN DE LOS RESULTADOS
Los resultados obtenidos a partir de las dos matrices de recuentos muestran una elevada concordancia, observándose patrones similares de expresión diferencial. 

Asimismo, los métodos DESeq2 y edgeR identifican los mismos genes diferencialmente expresados, mostrando una concordancia tanto en la significación estadística como en la dirección del cambio de expresión.   
Entre los genes identificados, ***MC4R*** presenta una mayor expresión en el grupo Obeso2 respecto a Obeso1, mientras que ***LEPR*** muestra una menor expresión en Obeso2. 

En conjunto, la similitud entre los resultados obtenidos con ambas matrices y ambos métodos aporta consistencia a los resultados del análisis.
