#------------------------------------------------------------------------------------------------------------------------------------------------------------------------

### ACTIVIDAD 2. 
### ANÁLISIS DE EXPRESIÓN DIFERENCIAL Y VOLCANO PLOTS. 

#------------------------------------------------------------------------------------------------------------------------------------------------------------------------

### INSTALACIÓN Y CARGA DE PAQUETES ###
# Instalamos los paquetes DESeq2, edgeR y EnhancedVolcano mediante la función install() del paquete BiocManager.
# BiocManager::install("DESeq2")
# BiocManager::install("edgeR")
# BiocManager::install("EnhancedVolcano")

# Cargamos los paquetes para poder utilizar sus funciones. 
library(DESeq2)
library(edgeR)
library(ggplot2)
library(EnhancedVolcano)

#------------------------------------------------------------------------------------------------------------------------------------------------------------------------

### CARGA Y PREPARACIÓN DE DATOS ###

# Necesitamos dos elementos: matriz de recuentos y una tabla con el grupo al que pertenece cada individuo. 

## 1. Matriz de recuentos. 

### IMPORTANTE: Este código se ha ejecutado dos veces para las dos matrices de recuentos obtenidas mediante dos herramientas diferentes.
### Se ejecuta una vez para la matriz 1 (matriz_counts_1.csv) y la segunda para la matriz 2 (matriz_counts_2.csv).
archivo_matriz <- "matriz_counts_1.csv" # El archivo que queremos analizar.
nombre_analisis <- "matriz1" # Nombre para los archivos de los resultados.

# Creamos el objeto matriz a partir de la matriz de recuentos que ha obtenido nuestra compañera. 
matriz <- read.csv2("matriz_counts_1.csv", row.names = 1, dec = ".")

# Comprobamos las dimensiones de la matriz de recuentos. 
dim(matriz)

# Comprobamos que no haya valores ausentes (NA).
sum(is.na(matriz))

# Comprobamos si hay valores decimales.Si devuelve FALSE hay decimales.
all(matriz == round(matriz)) # El resultado es FALSE. 

# Como hay decimales, redondeamos. DESeq2, que utilizaremos a continuación, necesita recuentos enteros. 
matriz <- round(matriz)

# Comprobamos que los valores de expresión son numéricos.
str(matriz)

## 2. Metadatos. 
# Creamos una tabla con el grupo al que pertenece cada individuo. 
metadatos <- data.frame(
  grupo = c("Obeso1", "Obeso1", "Obeso2", "Obeso2", "Obeso2"),
  row.names = c("Abraham", "Homer", "Marge", "Patty", "Selma")
)

# Es importante comprobar que los nombres de las columnas de la matriz coincidan con los nombres de las filas de metadatos.
colnames(matriz) == rownames(metadatos)

# Convertimos la variable grupo en un factor para indicar que representa una variable categórica. 
metadatos$grupo <- factor(metadatos$grupo)

# Establecemos Obeso1 como grupo de referencia. 
metadatos$grupo <- relevel(metadatos$grupo, ref = "Obeso1")

#------------------------------------------------------------------------------------------------------------------------------------------------------------------------

### ANÁLISIS DIFERENCIAL CON DESEQ2 ###

## 1. Preparación de los datos para el análisis con DESeq2. 

# Tenemos que crear un objeto que contenga la información de la matriz de recuentos y la información de los grupos. 
# Especificamos el grupo como diseño experimental.
ddataset <- DESeqDataSetFromMatrix(countData=matriz, colData=metadatos, design= ~ grupo)

# Filtramos genes con bajo conteo (menos de 10 conteos), en al menos 3 muestras, para mejorar la calidad del análisis.
n_antes <- nrow(ddataset)
ddataset <- ddataset[rowSums(counts(ddataset) >= 10) >= 3, ]
cat("Genes antes del filtro:", n_antes, "| después:", nrow(ddataset), "\n") # Todos los genes superan el umbral en al menos tres muestras.

## 2. Análisis de componentes principales (PCA).
# Transformación VST para el análisis de calidad (PCA).
# Usamos fitType = "mean" porque la mayoría de genes no varían. El ajuste por defecto "parametric" no es viable con estos datos. 
# blind = TRUE para QC sin sesgo por el diseño y como solo hay 37 genes, utilizamos varianceStabilizingTransformation().
vsd <- varianceStabilizingTransformation(ddataset, blind = TRUE, fitType = "mean")

# Calculamos el PCA utilizando los 37 genes y agrupamos las muestras según la condición experimental. 
datos_pca <- plotPCA(vsd, intgroup = "grupo", ntop = 37, returnData = TRUE)

# Mostramos los resultados del PCA. 
datos_pca

# Calculamos y mostramos el porcentaje de varianza explicado por cada componente principal.
var_pca <- round(100 * attr(datos_pca, "percentVar"), 1)
var_pca

# Representamos las muestras en los dos primeros componentes principales. 
# Cada punto corresponde a un individuo y se colorea según su grupo. 
grafico_pca <- ggplot(datos_pca, aes(PC1, PC2, colour = grupo, label = name)) +
  geom_point(size = 3) +
  geom_text(vjust = -1, size = 3, show.legend = FALSE) +
  xlab(paste0("PC1: ", var_pca[1], "% varianza")) +
  ylab(paste0("PC2: ", var_pca[2], "% varianza")) +
  ggtitle("PCA de las muestras (Transformación VST)")
grafico_pca

## 3. Ejecutamos DESeq2.
# Con esta matriz, DESeq() falla porque la variabilidad entre las réplicas del mismo grupo es prácticamente nula y no se puede ajustar la curva de dispersión.
# Por eso, ejecutamos por separado sus pasos y usamos como dispersión final la estimada gen a gen, sin ajustar la curva. 

# Calculamos los factores de normalización de cada muestra.
ddataset <- estimateSizeFactors(ddataset)

# Estimamos la dispersión de cada gen por separado. 
ddataset <- estimateDispersionsGeneEst(ddataset)

# Indicamos que esas dispersiones gen a gen son las dispersiones finales. 
dispersions(ddataset) <- mcols(ddataset)$dispGeneEst

# Hacemos el test estadístico para comparar los grupos (test de Wald).
ddataset <- nbinomWaldTest(ddataset)

# Extraemos los resultados de expresión diferencial comparando Obeso2 frente a Obeso1. 
# Establecemos alpha = 1e-5 como umbral de significancia para los valores ajustados. 
res = results(ddataset, contrast=c("grupo", "Obeso2", "Obeso1"), alpha = 1e-5) 

# Mostramos los resultados completos. 
res

# Mostramos un resumen de los resultados obtenidos. 
summary(res)

# Representamos la distribución de los valores p de los genes con baseMean > 1. 
histograma_p <- hist(res$pvalue[res$baseMean > 1], breaks = 20, main = "Distribución de p-valores", xlab = "p-valor")
histograma_p

# Convertimos los resultados en una tabla. 
res_df <- as.data.frame(res)

# Añadimos los nombres de los genes como una columna. 
res_df$gene <- rownames(res_df)

# Contamos los genes que no tienen un p valor ajustado (padj = NA).
cat("Genes con padj = NA:", sum(is.na(res_df$padj)), "\n")

# Seleccionamos los genes diferencialmente expresados.
# Deben cumplir un padj < 0.05 y un cambio de expresión absoluto > 1. 
deg <- res_df[which(res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 1), ]

# Contamos los genes sobreexpresados y los infraexpresados. 
n_up   <- sum(deg$log2FoldChange > 0)
n_down <- sum(deg$log2FoldChange < 0)

# Mostramos el número total de genes diferencialmente expresados. 
cat("DEGs totales:", nrow(deg), "| sobreexpresados:", n_up, "| infraexpresados:", n_down, "\n")

# Mostramos los nombres de los genes sobreexpresados e infraexpresados. 
cat("Genes sobreexpresados:", paste(deg$gene[deg$log2FoldChange > 0], collapse = ","), "\n")
cat("Genes infraexpresados:", paste(deg$gene[deg$log2FoldChange < 0], collapse = ","), "\n")

# Ordenamos los genes por significación estadística. 
res_ordered <- res_df[order(res_df$padj, -abs(res_df$log2FoldChange)), ]

# Seleccionamos los 10 genes con menor padj. 
topN <- head(res_ordered, 10)

# Mostramos los resultados de los 10 genes seleccionados. 
topN[, c("gene", "baseMean", "log2FoldChange", "padj")]

# Mostramos el gen con menor valor p ajustado y su cambio de expresión. 
cat("Gen con menor padj:", topN$gene[1], "| log2FC =", topN$log2FoldChange[1],
    "| padj =", topN$padj[1], "\n")

# De los 10 genes con menor padj, seleccionamos los significativos (padj < 0.05).
topN_sig <- topN[which(topN$padj < 0.05),]

# Contamos cuántos de ellos están sobreexpresados. 
cat("De los", nrow(topN_sig), "genes top significativos, sobreexpresados:", sum(topN_sig$log2FoldChange > 0), "\n")

#------------------------------------------------------------------------------------------------------------------------------------------------------------------------

### ANÁLISIS DIFERENCIAL CON EDGER ###

# Creamos un objeto DGEList que contenga la matriz de recuentos con la información de los grupos. 
dge <- DGEList(counts = matriz, group = metadatos$grupo)

# edgeR necesita tener en cuenta que las muestras pueden tener cantidades totales de lecturas diferentes. 
# Para ello, utilizamos el método TMM para calcular los factores de normalización.
dge <- normLibSizes(dge)

# Mostramos los factores de normalización calculados. 
dge$samples

# Estimamos la dispersión de los recuentos para cada gen.
dge <- estimateDisp(dge, design = model.matrix(~ grupo, data = metadatos))

# Mostramos un resumen de las dispersiones estimadas. 
summary(dge$tagwise.dispersion)

# Creamos la matriz de diseño para comparar los dos grupos. 
matriz_diseño <- model.matrix(~ grupo, data = metadatos)

# Ajustamos el modelo estadístico para cada gen. 
# Usamos glmFIT() en vez de glmQLFit() por la variabilidad prácticamente nula entre las réplicas del mismo grupo.
ajuste <- glmFit(dge, matriz_diseño)

# Hacemos el test de razón de verosimilitud para comparar Obeso2 frente a Obeso1.
# coef = "grupoObeso2" es el coeficiente del modelo que mide la diferencia entre grupos. 
prueba <- glmLRT(ajuste, coef = "grupoObeso2")

# Extraemos la tabla de los resultados de todos los genes (n = Inf), ordenada por p-valor. 
res_edger <- topTags(prueba, n = Inf)$table
res_edger

# Seleccionamos los genes diferencialmente expresados. 
deg_edger <- res_edger[which(res_edger$FDR < 0.05 & abs(res_edger$logFC) > 1), ]

# Contamos los genes sobreexpresados e infraexpresados. 
n_up_edger <- sum(deg_edger$logFC > 0)
n_down_edger <- sum(deg_edger$logFC < 0)

# Mostramos el número total de genes diferencialmente expresados. 
cat("Genes diferencialmente expresados:", nrow(deg_edger), "| sobreexpresados:", n_up_edger, "| infraexpresados:", n_down_edger, "\n")

# Extramos los nombres de los genes identificados por cada método. 
genes_deseq2 <- deg$gene
genes_edger <- rownames(deg_edger)

# Comparamos los genes identificados por ambos metodos.
genes_comunes <- intersect(genes_deseq2, genes_edger)

# Mostramos los genes comunes.
cat("Genes identificados por ambos metodos:", paste(genes_comunes, collapse = ", "), "\n") # Se obtienen los mismos genes.

# Creamos una tabla para comparar los resultados de ambos métodos. 
comparacion <- data.frame(
  gene = genes_comunes,
  log2FC_DESeq2 = res_df$log2FoldChange[match(genes_comunes, res_df$gene)],
  padj_DESeq2 = res_df$padj[match(genes_comunes, res_df$gene)],
  logFC_edgeR = res_edger[genes_comunes, "logFC"],
  FDR_edgeR = res_edger[genes_comunes, "FDR"]
)

# Mostramos la tabla comparativa. 
comparacion

#------------------------------------------------------------------------------------------------------------------------------------------------------------------------

### Visualización de los resultados. Volcano plots. ###

# Primero comprobamos que la tabla de resultados tiene los datos necesarios. 
head(res_df)

## 1. Creamos el primer volcano plot utilizando el paquete EnhancedVolcano. 
volcano1 <- EnhancedVolcano(res_df, lab = res_df$gene, x='log2FoldChange', y='padj', labSize = 3, axisLabSize = 10, title = "Expresión diferencial: Obeso 2 vs Obeso1")
volcano1

## 2. Creamos un segundo volcano plot utilizando el paquete ggplot2
# Antes hemos comprobado todos los genes tienen un valor de padj.
# Creamos un nuevo objeto con una copia de los resultados de DESeq2. 
vol <- res_df

# Creamos una columna para clasificar los genes. 
vol$categoria <- "NS"

# Identificamos los genes sobreexpresados.
vol$categoria[vol$padj < 0.05 & vol$log2FoldChange >  1] <- "Up"

# Identificamos los genes infraexpresados. 
vol$categoria[vol$padj < 0.05 & vol$log2FoldChange < -1] <- "Down"

# Contamos los genes de cada categoría.
table(vol$categoria)

# Creamos el plot usando la función ggplot().
volcano2 <- ggplot(vol, aes(log2FoldChange, -log10(padj), colour = categoria)) +
  geom_point(alpha = 0.5) +
  scale_colour_manual(values = c(Down = "blue", NS = "grey70", Up = "red")) +
  geom_vline(xintercept = c(-1, 1), linetype = 2) +
  geom_hline(yintercept = -log10(0.05), linetype = 2) +
  ggtitle("Expresión diferencial: Obeso 2 vs Obeso 1")

# Mostramos el segundo volcano plot. 
volcano2

#------------------------------------------------------------------------------------------------------------------------------------------------------------------------

### GUARDADO DE RESULTADOS Y GRÁFICOS ###

# Creamos una carpeta para los resultados. 
dir.create("resultados", showWarnings = FALSE)

## 1. Tabla de resultados (CSV).

# Resultados completos de DESeq2 y edgeR.
write.csv(res_df, paste0("resultados/deseq2_completo_", nombre_analisis, ".csv"), row.names = FALSE)
write.csv(as.data.frame(res_edger), paste0("resultados/edger_completo_", nombre_analisis, ".csv"))

# Genes diferencialmente expresados de cada método. 
write.csv(deg, paste0("resultados/deseq2_DEGs_", nombre_analisis, ".csv"), row.names = FALSE)
write.csv(as.data.frame(deg_edger), paste0("resultados/edger_DEGs_", nombre_analisis, ".csv"))

# Tabla comparativa de ambos métodos. 
write.csv(comparacion, paste0("resultados/comparacion_", nombre_analisis, ".csv"), row.names = FALSE)

## 2. Gráficos (PNG). 

# PCA. Guardamos el gráfico con ggsave().
ggsave(paste0("resultados/pca_", nombre_analisis, ".png"), plot = grafico_pca, 
       width = 7, height = 5, dpi = 300)

# Histograma de p-valores. 
png(paste0("resultados/histograma_pvalores_", nombre_analisis, ".png"), 
    width = 1800, height = 1400, res = 300)
plot(histograma_p, main = "Distribución de p-valores", xlab = "p-valor")
dev.off()

# Volcano plot 1 (EnhancedVolcano).
ggsave(paste0("resultados/volcano1_", nombre_analisis, ".png"), plot = volcano1,
       width = 7, height = 6, dpi = 300)

# Volcano plot 2 (ggplot2).
ggsave(paste0("resultados/volcano2_", nombre_analisis, ".png"), plot = volcano2,
       width = 7, height = 6, dpi = 300)
