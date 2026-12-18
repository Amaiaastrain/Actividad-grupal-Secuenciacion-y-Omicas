# VISUALIZACIÓN DE LOS RESULTADOS: VOLCANO PLOTS:

## 1. DESCRIPCIÓN
Este apartado contiene la información asociada a la representación gráfica mediante volcano plots de los resultados del análisis de expresión diferencial (Obeso2 frente a Obeso1) obtenidos con DESeq2 a partir de las matrices de recuentos analizadas.  

El objetivo es visualizar las diferencias de expresión entre los dos grupos de muestras (Obeso1 y Obeso2), identificando de forma sencilla los genes sobreexpresados, infraexpresados y aquellos que no presentan diferencias estadísticamente significativas. 

Para ello, se utilizan dos herramientas de representación en R: **EnhancedVolcano** y **ggplot2**.

## 2. CONTENIDO
- **Código R.** Contiene el script completo ("expresiondiferencial_volcanoplots.R"), que incluye tanto el análisis de expresión diferencial como la generación de los volcano plots. Es un único script que debe ejecutarse tres veces, una por cada conjunto de datos de entrada. 
- **Datos (matrices).** Contiene los datos utilizados en el análisis: la matriz 1 ("matriz1_individual.csv") y los dos objetos de la matriz 2 ("dds_para_DE.rds" con corrección por longitud efectiva, y "dds_sin_longitud.rds").
- **Resultados.** Contiene los gráficos (.png) generados por el script. Se incluyen dos volcano plots por cada análisis, es decir, seis archivos: "volcano1_..." (EnhancedVolcano) y "volcano2_..." (ggplot2), seguidos de "matriz1_individual", "matriz2_con_longitud" o "matriz2_sin_longitud", según los datos utilizados. 


## 3. VISUALIZACIÓN DE LOS RESULTADOS
La representación gráfica se realiza en RStudio utilizando los paquetes EnhancedVolcano y ggplot2, a partir de los resultados obtenidos mediante el análisis por DESeq2. Se generan dos volcano plots diferentes, y en los dos se aplican los mismos criterios que en el análisis de expresión diferencial: padj < 0.05 y |log2FoldChange| > 1. 

### 3.1. EnhancedVolcano
Se utiliza la función EnhancedVolcano() para representar los resultados de expresión diferencial, mostrando la relación entre el cambio de expresión (log2FoldChange) y la significación estadística (padj). Indicamos los umbrales de significación (pCutoff = 0.05 y FCcutoff = 1).

Esta representación permite identificar los genes que presentan mayores diferencias de expresión y destacar aquellos con mayor significación estadística. 

### 3.2. ggplot2
Se genera un segundo volcano plot utilizando la función ggplot() del paquete ggplot2. 

En este caso, los genes se clasifican en tres categorías según los criterios establecidos:
- **Sobreexpresados (Up)**: padj < 0.05 y log2FoldChange > 1.
- **Infraexpresados (Down)**: padj < 0.05 y log2FoldChange < -1.
- **No significativos (NS)**: genes que no cumplen los criterios anteriores.

Se utilizan colores diferentes para distinguir las tres categorías: rojo para los genes sobreexpresados, azul para los infraexpresados y gris para los no significativos.  
Las líneas discontinuas indican los umbrales de log2FoldChange (-1 y 1) y de significación (padj = 0.05).

En ambos gráficos, el eje x representa el cambio de expresión (log2FoldChange), mientras que el eje Y representa la significación estadística mediante el valor -log10(padj).

### Cómo ejecutar el script
1. Colocamos el script y los archivos de entrada en la misma carpeta y la establecemos como carpeta de trabajo. 
2. Al inicio del script, elegimos los datos con tres variables: "fuente" ("csv" o "rds"), "archivo" y "nombre_analisis".
3. Reiniciamos la sesión de R, ejecutamos el script de principio a fin y repetimos el proceso para los otros dos conjuntos de datos, cambiando de nuevo esas tres variables. 

## 4. RESULTADOS
Los volcano plots permiten visualizar de forma conjunta la magnitud del cambio de expresión (log2FC) y la significación estadística de cada gen (padj). Cada punto representa un gen, cuya posición depende de ambos parámetros. 

Mantenemos el análisis de las dos matrices para comparar los resultados. Consideramos como análisis principal el de la matriz 2 con corrección por longitud efectiva. Los gráficos correspondientes a los otros dos análisis permiten comparar visualmente los resultados obtenidos al utilizar distintas matrices y aplicar o no la corrección por longitud. 

Se incluyen a continuación los volcano plots generados con EnhancedVolcano. Las representaciones equivalentes obtenidas mediante ggplot2 están disponibles en la carpeta de Resultados. 

### Matriz 2 con corrección por longitud (análisis principal).

![Volcano plot de la matriz 2 con corrección por longitud](Resultados/volcano1_matriz2_con_longitud.png)

*Figura 1. Volcano plot correspondiente al análisis de expresión diferencial de la matriz 2 (lecturas emparejadas) con corrección por longitud efectiva. Cada punto representa un gen y su posición refleja la magnitud del cambio de expresión y la significación estadística. Los genes representados en rojo cumplen ambos criterios de selección establecidos y los representados en azul cumplen únicamente el criterio de significación estadística (padj < 0.05). La línea discontinua de la izquierda marca el límite log2FC = -1, a partir del cual se consideran genes con menor expresión en Obeso2 respecto a Obeso1, mientras que la línea discontinua de la derecha marca el límite log2FC = +1, a partir del cual se consideran genes que presentan mayor expresión en Obeso2.*


### Matriz 2 sin corrección por longitud.

![Volcano plot de la matriz 2 sin corrección por longitud](Resultados/volcano1_matriz2_sin_longitud.png)

*Figura 2. Volcano plot correspondiente al análisis de expresión diferencial de la matriz 2 (lecturas emparejadas) sin corrección por longitud efectiva. Cada punto representa un gen y su posición refleja la magnitud del cambio de expresión y la significación estadística. Los genes representados en rojo cumplen ambos criterios de selección establecidos y los representados en azul cumplen únicamente el criterio de significación estadística (padj < 0.05). La línea discontinua de la izquierda marca el límite log2FC = -1, a partir del cual se consideran genes con menor expresión en Obeso2 respecto a Obeso1, mientras que la línea discontinua de la derecha marca el límite log2FC = +1, a partir del cual se consideran genes que presentan mayor expresión en Obeso2.*

### Matriz 1: lecturas cuantificadas individualmente.

![Volcano plot de la matriz 1 con lecturas individuales](Resultados/volcano1_matriz1_individual.png)

*Figura 3. Volcano plot correspondiente al análisis de expresión diferencial de la matriz 1 (lecturas individuales). Cada punto representa un gen y su posición refleja la magnitud del cambio de expresión y la significación estadística. Los genes representados en rojo cumplen ambos criterios de selección establecidos y los representados en azul cumplen únicamente el criterio de significación estadística (padj < 0.05). La línea discontinua de la izquierda marca el límite log2FC = -1, a partir del cual se consideran genes con menor expresión en Obeso2 respecto a Obeso1, mientras que la línea discontinua de la derecha marca el límite log2FC = +1, a partir del cual se consideran genes que presentan mayor expresión en Obeso2.*

En conjunto, los volcano plots permiten visualizar los resultados obtenidos en los tres análisis de expresión diferencial, mostrando tanto la magnitud de los cambios de expresión como su significación estadística. Se observa una elevada concordancia entre los análisis realizados con las distintas matrices, destacando especialmente los genes ***MC4R*** y ***LEPR***, identificados en los tres casos. *MC4R* presenta una mayor expresión en Obeso2, mientras que *LEPR* muestra una menor expresión en este grupo respecto a Obeso1. 

Por otro lado, en el análisis de la matriz 2 con corrección por longitud efectiva también se identifican ***FTO*** y ***UBR2*** como genes diferencialmente expresados. Estos genes no superaban el umbral de magnitud del cambio establecido en el análisis sin corrección por longitud, por lo que su selección varía al aplicar dicha corrección. 

En general, las representaciones gráficas permiten apreciar cómo la aplicación de la corrección por longitud efectiva influye en la magnitud de los cambios de expresión estimados y, por tanto, en la selección final de genes diferencialmente expresados. 
