# **VISUALIZACIÓN DE LOS RESULTADOS: MAPA DE CALOR (HEATMAP)**
## **1. DESCRIPCIÓN.**
En este apartado se recoge el procedimiento seguido para representar gráficamente los resultados del análisis de expresión génica mediante un mapa de calor (hiatal), realizado a partir de la comparación entre los grupos Obeso1 y Obeso2.
El objetivo principal es comparar de forma visual los patrones de expresión de los genes seleccionados en los distintos pacientes, permitiendo observar así, las diferencias entre cada grupo y detectar también posibles similitudes en su comportamiento.
Para llevar a cabo la representación, se han utilizado los valores normalizados y el paquete pheatmap, para generar los mapas de calor y representar las relaciones entre los genes.
## **2. CONTENIDO.** 
- **Código R:** incluye el script utilizado para elaborar el mapa de calor, desde la carga de los datos normalizados hasta la selección de los genes, el escalado de los valores de expresión y la obtención del gráfico.
- **Datos (matrices):** se utiliza el archivo “vsd_para_heatmap.rds”, el cual contiene los datos de expresión transformados mediante VST a partir del análisis realizado con DESeq2.
- **Resultados:** incluye el mapa de calor generado en forma de gráfico, en el que se representan los patrones de expresión de los cuatro genes seleccionados para los pacientes de ambos grupos experimentales.
## **3. VISUALIZACIÓN DE LOS RESULTADOS.**
La generación del mapa de calor se realiza en RStudio utilizando el paquete pheatmap, a partir de los datos normalizados previamente mediante DESeq2.
En primer lugar, se cargan los datos de expresión génica que ya han sido normalizados mediante DESeq2. Después, se calcula cuánto varía la expresión de cada gen entre los pacientes y se eliminan aquellos que presentan una variación muy baja (varianza inferior a 0.05), para así, poder centrarnos en los genes que muestran diferencias más destacadas.
A continuación, se seleccionan los 4 genes de interés identificados durante el análisis de expresión diferencial: *MC45,* *FTO,* *UBR2* y *LEPR*.
Posteriormente, para poder comparar los genes, se estandarizan sus valores de expresión mediante el Z-score. Así, se puede ver si la expresión de cada gen está por encima o por debajo de su propio promedio.
El mapa de calor se genera utilizando una escala de colores que va desde un verde agua para los valores con menor expresión, hasta el amarillo para los valores con mayor expresión, pasando por el blanco como punto intermedio.
Además, se incorpora una anotación en la parte superior del gráfico para poder diferenciar a los pacientes del grupo Obeso1 y Obeso2 mediante colores específicos (naranja para el XXXXX, y morado para el XXXX).
Por último, se agrupan los genes según sus patrones de expresión en tres grupos, mientras que los pacientes mantienen su orden original.
Cómo interpretar el mapa de calor
- **Filas:** representan los cuatro genes seleccionados (*MC4R*, *FTO*, *UBR2* y *LEPR*).
- **Columnas:** corresponden a los distintos pacientes, separados en los grupos Obeso1 y Obeso2.
- **Escala de colores:** el verde agua indica valores de expresión bajos, el blanco valores próximos a la media, y el amarillo indica valores de expresión altos.
- **Z-score:** realizado mediante la función ‘scale’, permite ver si la expresión de cada gen es mayor o menos que su valor medio.
- **Agrupamiento jerárquico:** agrupa los genes que tienen patrones de expresión similares.
## **4. RESULTADOS.**
La representación gráfica permite observar de forma conjunta los patrones de expresión de los genes y comparar las variaciones entre los dos grupos. Además, permite observar las posibles similitudes y diferencias en la expresión génica.

<img width="700" height="520" alt="image" src="https://github.com/user-attachments/assets/ef5dea82-25a0-4138-a0f6-f5fbad028c25" />

*Figura 1. Mapa de calor (heatmap) para la matriz con corrección de longitud.*

<img width="700" height="520" alt="image" src="https://github.com/user-attachments/assets/44603125-9e5f-4570-839c-890f9cc6490c" />

*Figura 2. Mapa de calor (heatmap) para la matriz sin corrección de longitud*

<img width="700" height="520" alt="image" src="https://github.com/user-attachments/assets/62d6b5c3-1513-4828-a8eb-58b3893cab26" />

*Fitura 3. Mapa de calor (heatmap) para la matriz1*

<img width="862" height="520" alt="image" src="https://github.com/user-attachments/assets/3fd1571e-3b60-4b66-91c3-5c5b7378666a" />

*Figura 4. Mapa de calor (heatmap) para los genes diferencialmente expresados*



