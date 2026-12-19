#===============================================================================
#VISUALIZACIÓN A TRAVÉS DE HEATMAP
#===============================================================================

#-------------------------------------------------------------------------------
#CÓDIGO PARA MATRIZ 1
#-------------------------------------------------------------------------------
#Instalación de los paquetes necesarios
install.packages(c("BiocManager", "pheatmap"))
BiocManager::install("DESeq2")

#Cargamos las librerías
library(pheatmap)
library(DESeq2)

#Lectura de la tabla de recuentos crudos (filas = genes, columnas = pacientes)
recuento <- read.delim("datos/matrices/matriz_recuentos_amaia.tsv", row.names = 1)

#Convertimos el data frame en matriz númerica,formato que pide DESeq2
recuento <- as.matrix(recuento)

#Data frame con el grupo de cada paciente (2 en Obeso1 y 3 en Obeso2)
coldata <- data.frame (condicion = factor(c("Obeso1", "Obeso1", "Obeso2", 
                       "Obeso2", "Obeso2"),levels = c("Obeso1", "Obeso2")), 
                       row.names = colnames(recuento))

#Realizamos la normalización de los datos
dds <- DESeqDataSetFromMatrix(countData = recuento, colData = coldata, 
                              design = ~ condicion)
dds <- estimateSizeFactors

#Aplicamos la transformación estabilizadora de la varianza
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)

#Extraemos la matriz de expresión transormada 
mat_exp <- assay(vsd)

#Calculamos la varianza de cada gen
variabilidad <- apply(mat_exp, 1, var, na.rm = TRUE)

#Eliminamos los genes que no presentan a penas variabilidad
matexp_lim <- mat_exp[variabilidad > 0.05, , drop = FALSE]

#Transponemos la matriz y escalamos los datos
matexp_esc <- t(scale(t(matexp_lim)))

#Establecemos los colores para cada grupo (Obeso1 morado y Obeso2 naranja)
colores <- list(Grupo = c(Obeso1 = "#6A4C93", Obeso2 = "#E07A5F"))

#Data frame con el grupo de cada paciente, se usa para establecer la barra de 
#color sobre las columnas.
anotacion_col <- data.frame(Grupo = colData(vsd)$condicion, 
                            row.names = colnames(matexp_esc))

#Fijamos la semilla
set.seed(1995)

#Obtenemos el gráfico pheatmap 
pheatmap::pheatmap(
  matexp_esc,
  main = "Expresión génica (z-score): Obeso1 vs Obeso2",
  color = colorRampPalette(c("#1B9AAA", "white", "#FFC914"))(100),  
  breaks = seq(-2, 2, length.out = 101),
  annotation_col = anotacion_col,
  annotation_colors = colores,
  cluster_rows = TRUE, cluster_cols = FALSE, 
  gaps_col = 2,                                 
  fontsize_row = 10,
  fontsize_col = 11,
  angle_col = 0,
  cellwidth = 45,
  cellheight = 14
)


#-------------------------------------------------------------------------------
#CÓDIGO PARA MATRIZ 2: CON CORRECCIÓN Y SIN CORRECCIÓN DE LONGITUD
#------------------------------------------------------------------------------- 
#Instalación de los paquetes necesarios (solo necesario la primera vez)
install.packages(c("BiocManager", "pheatmap"))
BiocManager::install("DESeq2")

#Cargamos las librerías
library(pheatmap)
library(DESeq2)

#Cargamos los datos:
#Para la matriz con corrección de longitud cargamos: 
#     -resultados/normalizacion/vsd_para_heatmap.rds
#Para la matriz sin corrección de longitud cargamos:
#     -resultados/normalizacion/dds_sin_longitud.rds
vsd <- readRDS("resultados/normalizacion/vsd_para_heatmap.rds")


#Extracción de la matriz de expresión (filas = genes, columnas = muestras)
mat_exp <- assay(vsd)

#Comprobamos las dimensiones de la matriz
dim(mat_exp)

#Calculamos la varianza de cada gen
variabilidad <- apply(mat_exp, 1, var, na.rm = TRUE)

#Eliminamos los genes que no presentan a penas variabilidad
matexp_lim <- mat_exp[variabilidad > 0.05, , drop = FALSE]

#Transponemos la matriz y escalamos los datos
matexp_esc <- t(scale(t(matexp_lim)))

#Establecemos los colores para cada grupo (Obeso1 morado y Obeso2 naranja)
colores <- list(Grupo = c(Obeso1 = "#6A4C93", Obeso2 = "#E07A5F"))

#Data frame con el grupo de cada paciente, se usa para establecer la barra de 
#color sobre las columnas.
anotacion_col <- data.frame(Grupo = colData(vsd)$condicion, 
                            row.names = colnames(matexp_esc))

#Fijamos la semilla
set.seed(1995)

#Obtenemos el gráfico pheatmap 
pheatmap::pheatmap(
  matexp_esc, #matriz
  main = "Expresión génica (z-score): Obeso1 vs Obeso2", 
  color = colorRampPalette(c("#1B9AAA", "white", "#FFC914"))(100),  
  breaks = seq(-2, 2, length.out = 101), 
  annotation_col = anotacion_col,
  annotation_colors = colores, 
  cluster_rows = TRUE, cluster_cols = FALSE, 
  gaps_col = 2,                                  
  fontsize_row = 10,
  fontsize_col = 11,
  angle_col = 0,
  cellwidth = 45,
  cellheight = 14
)

#-------------------------------------------------------------------------------
#CÓDIGO PARA MATRIZ 2 SELECCIONANDO LOS GENES DIFERENCIALMENTE EXPRESADOS
#-------------------------------------------------------------------------------
#Instalación de paquetes (sólo necesario la primera vez)
install.packages(c("BiocManager", "pheatmap"))
BiocManager::install("DESeq2")

#Cargamos las librerías
library(pheatmap)
library(DESeq2)

#Cargamos los datos:
vsd <- readRDS("resultados/normalizacion/vsd_para_heatmap.rds")

#Extracción de la matriz de expresión (filas = genes, columnas = muestras)
mat_exp <- assay(vsd)

#Comprobamos las dimensiones de la matriz
dim(mat_exp)

#Vector con los genes diferencialmente expresados que deseamos representar
genes <- c("MC4R", "LEPR", "UBR2", "FTO")

#Nos quedamos solo con las filas de estos genes
matexp_lim<- mat_exp[genes, , drop = FALSE]

#Transponemos la matriz y escalamos los datos
matexp_esc <- t(scale(t(matexp_lim)))

#Establecemos los colores para cada grupo (Obeso1 morado y Obeso2 naranja)
colores <- list(Grupo = c(Obeso1 = "#6A4C93", Obeso2 = "#E07A5F"))

#Data frame con el grupo de cada paciente, se usa para establecer la barra de 
#color sobre las columnas.
anotacion_col <- data.frame(Grupo = colData(vsd)$condicion, 
                            row.names = colnames(matexp_esc))

#Fijamos la semilla
set.seed(1995)

#Obtenemos el gráfico pheatmap 
pheatmap::pheatmap(
  matexp_esc,
  main = "Expresión génica (z-score): Obeso1 vs Obeso2",
  color = colorRampPalette(c("#1B9AAA", "white", "#FFC914"))(100),
  breaks = seq(-2, 2, length.out = 101),
  annotation_col = anotacion_col,
  annotation_colors = colores,
  cluster_rows = TRUE, cluster_cols = FALSE, 
  gaps_col = 2,                                  
  fontsize_row = 10,
  fontsize_col = 11,
  angle_col = 0,
  cellwidth = 45,
  cellheight = 14
)

