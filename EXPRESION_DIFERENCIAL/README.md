# ANÁLISIS DE EXPRESIÓN DIFERENCIAL:

## 1. DESCRIPCIÓN
Este apartado contiene la información asociada al análisis de expresión diferencial de los genes a partir de dos matrices de recuentos obtenidas con la herramienta Salmon, con un procesamiento distinto de las lecturas: en la que se indica como **"matriz 1"** se cuantificaron en modo individual, y en la **"matriz 2"** se emparejaron previamente y se cuantificaron en modo pareado.  
El objetivo es identificar aquellos genes cuya expresión presenta diferencias entre los dos grupos de muestras analizados (Obeso2 frente a Obeso1). Para ello, se emplean dos herramientas estadísticas, DESeq2 y edgeR, con el fin de comparar los resultados obtenidos mediante ambos métodos. En ambas se aplican los mismos criterios: p-valor ajustado (padj en DESeq2, FDR en edgeR) < 0.05 y |log2FC| > 1.


## 2. CONTENIDO
- **Código R.** Contiene el script completo del análisis ("expresiondiferencial_volcanoplots.R"), en el que se incluye tanto el análisis de expresión diferencial como la generación de los volcano plots. Es un único script que debe ejecutarse tres veces, una por cada conjunto de datos de entrada. 
- **Datos (matrices).** Contiene tres archivos:
    - **Matriz 1 ("matriz1_individual.csv"):** Recuentos obtenidos con Salmon en modo individual.
    - **Matriz 2 con corrección por longitud ("dds_para_DE.rds"):** Objeto de DESeq2 con los recuentos de la matriz 2 (modo pareado) y la corrección por longitud efectiva. **Es el análisis principal.**
    - **Matriz 2 sin corrección por longitud ("dds_sin_longitud.rds"):** Objeto de DESeq2 con los mismos recuentos y sin dicha corrección, que utilizamos para comprobar los resultados. 
- **Resultados.** Contiene tablas (.csv) y gráficos (.png) generados por el script. Cada archivo termina en el nombre del análisis ("matriz1_individual", "matriz2_con_longitud" o "matriz2_sin_longitud"), según los datos de los que procede. 


## 3. ANÁLISIS DE EXPRESIÓN DIFERENCIAL
El análisis se realiza en RStudio utilizando los paquetes DESeq2 y edgeR.  
Se parte de dos matrices de recuentos obtenidas con Salmon, que contienen el número de lecturas asignadas a cada gen en las distintas muestras. La matriz 2 se analiza a partir de dos objetos de DESeq2 ("dds_para_DE.rds", con corrección por longitud efectiva, y "dds_sin_longitud.rds"), por lo que en total se realizan tres análisis: matriz 1, matriz 2 con corrección por longitud (análisis principal) y matriz 2 sin corrección por longitud (comprobación).  
No se utilizan las matrices normalizadas, ya que DESeq2 y edgeR normalizan internamente. Los posibles valores decimales de las matrices en CSV se redondean a enteros.

Aspectos relevantes del análisis:
- **Filtrado.** Conservamos los genes con al menos 10 recuentos en al menos tres muestras.
- **Normalización.** DESeq2 utiliza la mediana de cocientes y, en el objeto con corrección por longitud, los factores de normalización por gen y muestra que incluye. En edgeR se utiliza TMM y, en el análisis con corrección por longitud, los factores de normalización del objeto como offsets, de modo que ambos métodos aplican la misma corrección. 
- **Variabilidad entre réplicas.** Es prácticamente nula en la mayoría de genes. Por este motivo, para cada herramienta se ha realizado lo siguiente:
  - **DESeq2:** Se ejecuta DESeq() con normalidad y, cuando el ajuste de la curva de dispersión no es viable, se utilizan las dispersiones estimadas gen a gen y el test de Wald.
  - **edgeR:** Se ha utilizado el test de razón de verosimilitud ("glmFit" y "glmLRT"), ya que el test quasi-likelihood no es fiable con tan poca variabilidad.
- **Criterio de gen diferencialmente expresado.** En ambas herramientas, el p-valor ajustado (padj en DESeq2, FDR en edgeR) inferior a 0.05 y el valor absoluto de log2FC superior a 1.

### Cómo ejecutar el script
1. Colocamos el script y los archivos de entrada en la misma carpeta y la establecemos como carpeta de trabajo.
2. Al inicio del script, elegimos los datos con tres variables: "fuente" ("csv" o "rds"), "archivo" y "nombre_analisis".
3. Reiniciamos la sesión de R, ejecutamos el script de principio a fin y repetimos el proceso para los otros dos conjuntos de datos, cambiando de nuevo esas tres variables.  


## 4. RESULTADOS
Mantenemos el análisis de las dos matrices para comparar los resultados. Consideramos como análisis principal el de la matriz 2 con corrección por longitud, ya que las lecturas se emparejaron antes de cuantificar y se aplicó una corrección por la longitud efectiva de los genes.
- **Matriz 2 con corrección por longitud (análisis principal):** DESeq2 y edgeR identificaron cuatro genes diferencialmente expresados: ***FTO, LEPR, MC4R*** y ***UBR2***. ***FTO, MC4R*** y ***UBR2*** presentaron mayor expresión en el grupo Obeso2 respecto a Obeso1, mientras que ***LEPR*** mostró una menor expresión en Obeso2.
Ambos métodos mostraron resultados muy similares en cuanto a la magnitud y dirección del cambio de expresión.

| Gen | log2FC (DESeq2) | padj (DESeq2) | logFC (edgeR) | FDR (edgeR) |
|:---:|---:|---:|---:|---:|
| *FTO*  | +1,470 | 1,48E-10 | +1,465 | 4,02E-12 |
| *LEPR* | -2,613 | 3,16E-05 | -2,604 | 2,84E-06 |
| *MC4R* | +2,807 | 3,27E-06 | +2,788 | 3,32E-20 |
| *UBR2* | +1,420 | 3,82E-10 | +1,416 | 1,78E-11 |


*Tabla 1. Genes diferencialmente expresados identificados mediante DESeq2 y edgeR en la matriz 2 (obtenida mediante cuantificación de lecturas emparejadas) con corrección por longitud efectiva. Se muestran los valores de log2FC y significación estadística ajustada (padj y FDR) para cada método. Se consideran genes diferencialmente expresados aquellos con padj/FDR < 0,05 y |log2FC| > 1. Los valores positivos indican mayor expresión en Obeso2 respecto a Obeso1, meintras que los negativos indican menor expresión.*

- **Matriz 2 sin corrección por longitud.** Ambos métodos identificaron dos genes diferencialmente expresados: ***MC4R***, con mayor expresión en Obeso2, y ***LEPR***, con menor expresión en Obeso2 respecto a Obeso1. Otros genes presentaron significación estadística, pero no alcanzaron el umbral de magnitud de cambio establecido.

| Gen | log2FC (DESeq2) | padj (DESeq2) | logFC (edgeR) | FDR (edgeR) |
|:---:|---:|---:|---:|---:|
| *LEPR* | -2,070 | 2,46E-13 | -2,060 | 7,71E-16 |
| *MC4R* | +2,807 | 1,90E-12 | +2,788 | 3,26E-20 |

*Tabla 2. Genes diferencialmente expresados identificados mediante DESeq2 y edgeR en la matriz 2 (obtenida mediante cuantificación de lecturas emparejadas) sin corrección por longitud efectiva. Se muestran los valores de log2FC y significación estadística ajustada (padj y FDR) para cada método. Se consideran genes diferencialmente expresados aquellos con padj/FDR < 0,05 y |log2FC| > 1. Los valores positivos indican mayor expresión en Obeso2 respecto a Obeso1, meintras que los negativos indican menor expresión.*


- **Matriz 1.** Se identificaron los mismos dos genes diferencialmente expresados, ***MC4R***, con mayor expresión en Obeso2, y ***LEPR***, con menor expresión en Obeso2. Los resultados fueron concordantes entre DESeq2 y edgeR.

| Gen | log2FC (DESeq2) | padj (DESeq2) | logFC (edgeR) | FDR (edgeR) |
|:---:|---:|---:|---:|---:|
| *LEPR* | -2,064 | 2,67E-10 | -2,059 | 6,04E-12 |
| *MC4R* | +2,790 | 1,53E-14 | +2,780 | 1,73E-39 |

*Tabla 3. Genes diferencialmente expresados identificados mediante DESeq2 y edgeR en la matriz 1 (obtenida mediante cuantificación de lecturas individuales, sin emparejamiento previo). Se muestran los valores de log2FC y significación estadística ajustada (padj y FDR) para cada método. Se consideran genes diferencialmente expresados aquellos con padj/FDR < 0,05 y |log2FC| > 1. Los valores positivos indican mayor expresión en Obeso2 respecto a Obeso1, meintras que los negativos indican menor expresión.*


En conjunto, ambos métodos mostraron una elevada concordancia en los tres análisis, coincidiendo tanto en los genes identificados como en la dirección y magnitud aproximada de los cambios de expresión. En los análisis de la matriz 1 (lecturas individuales) y de la matriz 2 (lecturas emparejadas) sin corrección por longitud, se identificaron dos genes diferencialmente expresados (*MC4R* y *LEPR*). Sin embargo, al aplicar la corrección por longitud a la matriz 2, el número de genes seleccionados aumentó a cuatro, incorporándose *FTO* y *UBR2*.

Este cambio se debe a que la corrección por longitud modificó las estimaciones de expresión de estos dos genes, haciendo que sus valores de log2FC superasen el umbral de magnitud establecido (|log2FC| > 1). Por tanto, aunque los resultados generales fueron similares entre los análisis, la aplicación de esta corrección influyó en la selección final de genes diferencialmente expresados. Estos resultados ponen de manifiesto la importancia de considerar tanto la significación estadística como la magnitud del cambio de expresión al interpretar los resultados del análisis. 
