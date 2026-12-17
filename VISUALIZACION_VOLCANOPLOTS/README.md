# VISUALIZACIÓN DE LOS RESULTADOS: VOLCANO PLOTS:

## 1. DESCRIPCIÓN
Este apartado contiene la información asociada a la representación gráfica mediante volcano plots de los resultados del análisis de expresión diferencial.  

El objetivo es visualizar las diferencias de expresión entre los dos grupos de muestras (Obeso1 y Obeso2), identificando de forma sencilla los genes sobreexpresados, infraexpresados y aquellos que no presentan diferencias estadísticamente significativas. 

Para ello, se utilizan dos herramientas de representación en R: **EnhancedVolcano** y **ggplot2**.

## 2. CONTENIDO
- **Datos (matrices).** Contiene las dos matrices de recuento utilizadas en el análisis ("matriz_counts_1.csv" y "matriz_counts_2.csv").
- **Código R.** Contiene el script completo ("expresiondiferencial_volcanoplots.R"), que incluye tanto el análisis de expresión diferencial como la generación de los volcano plots. Es un único script que debe ejecutarse dos veces, una para cada matriz de recuentos.
- **Resultados.** Contiene los gráficos (.png) generados por el script. Se incluyen dos volcano plots para cada matriz, identificados como "matriz1" o "matriz2", según los datos utilizados.

## 3. VISUALIZACIÓN DE LOS RESULTADOS
La representación gráfica se realiza en RStudio utilizando los paquetes EnhancedVolcano y ggplot2, a partir de los resultados obtenidos mediante el análisis por DESeq2. Se generan dos volcano plots diferentes. 

### 3.1. EnhancedVolcano
Se utiliza la función EnhancedVolcano() para representar los resultados de expresión diferencial, mostrando la relación entre el cambio de expresión (log2FoldChange) y la significación estadística (padj).

Esta representación permite identificar los genes que presentan mayores diferencias de expresión y destacar aquellos con mayor significación estadística. 

### 3.2. ggplot2
Se genera un segundo volcano plot utilizando la función ggplot() del paquete ggplot2. 

En este caso, los genes se clasifican en tres categorías según los criterios establecidos:
- **Sobreexpresados (Up)**: padj < 0.05 y log2FoldChange > 1.
- **Infraexpresados (Down)**: padj < 0.05 y log2FoldChange < -1.
- **No significativos (NS)**: genes que no cumplen los criterios anteriores.

Se utilizan colores diferentes para distinguir las tres categorías: rojo para los genes sobreexpresados, azul para los infraexpresados y gris para los no significativos. 

En ambos gráficos, el eje x representa el cambio de expresión (log2FoldChange), mientras que el eje Y representa la significación estadística mediante el valor -log10(padj).

### Cómo ejecutar el script
1. Al inicio del script, se selecciona una matriz mediante las variables "archivo_matriz" y "nombre_analisis".
2. Ejecutamos el script de principio a fin y repetimos el proceso con la otra matriz, cambiando de nuevo esas dos variables. 

## 4. INTERPRETACIÓN DE LOS RESULTADOS
Los volcano plots permiten visualizar de forma conjunta la magnitud del cambio de expresión y la significación estadística de cada gen. 

En las representaciones obtenidas destacan dos genes:
- ***MC4R:*** Se localiza en la zona derecha del gráfico, indicando un aumento de expresión en el grupo Obeso2 respecto a Obeso1.
- ***LEPR:*** Se localiza en la zona izquierda, indicando una disminución de expresión en el grupo Obeso2 respecto a Obeso1.

Ambos genes presentan diferencias estadísticamente significativas y cumplen los criterios establecidos para considerarse diferencialmente expresados. 

Los dos métodos de representación permiten identificar los mismos patrones generales, facilitando la interpretación visual de los resultados del análisis.
