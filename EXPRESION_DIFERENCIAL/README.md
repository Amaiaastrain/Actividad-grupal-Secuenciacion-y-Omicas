# ANÁLISIS DE EXPRESIÓN DIFERENCIAL:

## 1. DESCRIPCIÓN
Este apartado contiene la información asociada al análisis de expresión diferencial de los genes a partir de dos matrices de recuentos obtenidas utilizando diferentes herramientas.  
El objetivo es identificar aquellos genes cuya expresión presenta diferencias entre los dos grupos de muestras analizados. Para ello, se emplean dos herramientas estadísticas: DESeq2 y edgeR, con el fin de comparar los resultados obtenidos mediante ambos métodos. 

## 2. ANÁLISIS DE EXPRESIÓN DIFERENCIAL
El análisis se realiza en RStudio utilizando los paquetes ya mencionados DESeq2 y edgeR.  
Se parte de dos matrices de recuentos, que contienen el número de lecturas asignadas a cada gen en las distintas muestras.   
Se llevan a cabo los análisis, obteniendo para cada gen valores de cambio de expresión (log2FoldChange/logFC) y valores de significación estadística ajustados (padj/FDR).

## 3. CONTENIDO
- **Datos (matrices).** Contiene las dos matrices de recuento de entrada ("matriz_counts_1.csv" y "matriz_counts_2.csv").
- **Código R.** Contiene el script completo del análisis ("expresiondiferencial_volcanoplots.R"), en el que se incluye tanto el análisis de expresión diferencial como la visualización de los volcano plots. Es un único script que debe ejecutarse dos veces, una para cada matriz de recuentos.
- **Resultados.** Contiene tablas (.csv) y gráficos (.png) generados por el script. Cada archivo termina en "matriz1" o "matriz2", según la matriz de la que procede. 

El código empleado, junto con los resultados obtenidos, se encuentra en el archivo de la carpeta *Código R*.

## 3. RESULTADOS
En la carpeta *Resultados* se incluyen los archivos .csv con las tablas de resultados obtenidas mediante DESeq2 y edgeR, así como los gráficos generados durante el análisis. 
