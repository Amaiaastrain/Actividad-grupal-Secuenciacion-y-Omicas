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

## Estas líneas son las únicas que hay que cambiar en las ejecuciones. 
fuente <- "csv" # "csv" si partimos de una matriz en CSV, rds si partimos de un objeto .rds.
archivo <- "matriz1_individual.csv" # Nombre del archivo de entrada, que tiene que estar en la carpeta de trabajo.
nombre_analisis <- "matriz1_individual" # Nombre que llevarán los archivos que guardemos. 

# Para la matriz 1 (individual). En fuente: "csv", en archivo: "matriz1_individual.csv" y en nombre_analisis: "matriz1_individual".
# Para la matriz 2 (pareada) con las correcciones de longitud. En fuente: "rds", en archivo: "dds_para_DE.rds" y en nombre_analisis: "matriz2_con_longitud".
# Para la matriz 2 (pareada) sin las correcciones de longitud. En fuente: "rds", en archivo: "dds_sin_longitud.rds" y en nombre_analisis: "matriz2_sin_longitud".


# El if/else elige como cargar los archivos según el valor de "fuente".
if (fuente == "csv") {
  # Caso 1: Matriz de recuentos (CSV)
  # Leemos la matriz (columnas separadas por ";", decimales con "." y genes en la primera columna).
  matriz <- read.csv2(archivo, row.names = 1, dec = ".")
  
  # Redondeamos para tener valores enteros (DESeq2 los necesita).
  matriz <- round(matriz)
  
  # Creamos la tabla de metadatos: a qué grupo pertenece cada individuo. 
  metadatos <- data.frame(
    grupo = c("Obeso1", "Obeso1", "Obeso2", "Obeso2", "Obeso2"),
    row.names = c("Abraham", "Homer", "Marge", "Patty", "Selma")
  )
  
  # Comprobamos que las muestras de la matriz y de los metadatos coinciden y están en el mismo orden.
  stopifnot(all(colnames(matriz) == rownames(metadatos)))
  
  # Convertimos el grupo en factor y fijamos Obeso1 como referencia. 
  metadatos$grupo <- factor(metadatos$grupo)
  metadatos$grupo <- relevel(metadatos$grupo, ref = "Obeso1")
  
  # Creamos el objeto de DESeq2 a partir de la matriz y los metadatos. 
  dds <- DESeqDataSetFromMatrix(countData=matriz, colData=metadatos, design= ~ grupo)
  
} else {
  # Caso 1: Objeto de DESeq2 ya prepardo (.rds).
  # Cargamos el objeto, que contiene los recuentos sin normalizar y la información de las muestras.
  dds <- readRDS(archivo)
  
  # En el objeto, el grupo se llama "condición". Lo copiamos como "grupo" para que sea igual al de la matriz CSV.
  dds$grupo <- relevel(factor(dds$condicion), ref = "Obeso1")
  
  # Indicamos que el diseño del análisis es comparar por grupo. 
  design(dds) <-  ~ grupo
  
  # Sacamos los metadatos del objeto porque el resto del script los usa. 
  metadatos <- as.data.frame(colData(dds))
  
  # Sacamos la matriz de recuentos del objeto, porque edgeR la usa más adelante.
  matriz <- counts(dds)
  
}

# Hacemos una serie de comprobaciones (vale tanto para el CSV como para los .rds).
dim(dds) # Debe salir 37 genes x 5 muestras.
colData(dds) # Muestras y grupo.
design(dds) # Debe salir ~ grupo.

#------------------------------------------------------------------------------------------------------------------------------------------------------------------------

### ANÁLISIS DE EXPRESIÓN DIFERENCIAL CON DESEQ2 ###

## 1. Preparación de los datos para DESeq2.
# Filtramos genes con bajo conteo (menos de 10 conteos), en al menos 3 muestras, para mejorar la calidad del análisis.
n_antes <- nrow(dds)
dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
cat("Genes antes del filtro:", n_antes, "| después:", nrow(dds), "\n") # Todos los genes superan el umbral en al menos tres muestras.


## 2. Análisis de componentes principales (PCA).
# Transformación VST para el análisis de calidad (PCA).
# Usamos fitType = "mean" porque la mayoría de genes no varían. El ajuste por defecto "parametric" no es viable con estos datos. 
# blind = TRUE para QC sin sesgo por el diseño y como solo hay 37 genes, utilizamos varianceStabilizingTransformation().
vsd <- varianceStabilizingTransformation(dds, blind = TRUE, fitType = "mean")

# Comprobamos que no hay valores infinitos o NaN (debe salir 0).
sum(is.infinite(assay(vsd)))

# ntop = nrow(vsd) usa todos los genes que quedan tras el filtro. 
# Calculamos el PCA y agrupamos las muestras según el grupo. 
datos_pca <- plotPCA(vsd, intgroup = "grupo", ntop = nrow(vsd), returnData = TRUE)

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
# Probamos el método normal de DESeq2 (plan A) y solo usamos los pasos por separado (plan B) si falla. 
# Ejecutamos DESeq2. tryCatch() intenta el método normal y, si da error, ejecuta el plan B. 
dds <- tryCatch(
  # Plan A: método normal de DESeq2. 
  DESeq(dds),
  
  # Plan B: Se usa si el plan A da error por la poca variación entre réplicas.
  error = function(e) {
    message("DESeq() ha fallado; usamos la dispersión estimada gen a gen.")
    
    # Si el objeto no trae factores de normalización (caso del CSV), los calculamos. 
    if(is.null(normalizationFactors(dds))) dds <- estimateSizeFactors(dds)
    
    # Estimamos la dispersión de cada gen por separado. 
    dds <- estimateDispersionsGeneEst(dds)
    
    # Usamos esas estimaciones como dispersiones finales (sin ajustar la curva).
    dispersions(dds) <- mcols(dds)$dispGeneEst
    
    # Hacemos el test de Wald para comparar los grupos. 
    nbinomWaldTest(dds)
  }
  
)

# Anotamos qué plan se ha usado e cada ejecución: si ha salido el mensaje "DEseq() a fallado", se ha usado el plan B. 

# Extraemos los resultados de expresión diferencial comparando Obeso2 frente a Obeso1.
# Establecemos alpha = 0.05 como umbral de significación para los valores ajustados. 
res <- results(dds, contrast=c("grupo", "Obeso2", "Obeso1"), alpha = 0.05) 

# Mostramos los resultados completos. 
res

# Mostramos un resumen de los resultados obtenidos. 
summary(res)

# Representamos la distribución de los valores p de los genes con baseMean > 1. 
histograma_p <- hist(res$pvalue[res$baseMean > 1], breaks = 20, main = "Distribución de p-valores", xlab = "p-valor")

# Convertimos los resultados en una tabla. 
res_df <- as.data.frame(res)

# Añadimos los nombres de los genes como una columna. 
res_df$gene <- rownames(res_df)

# Contamos los genes que no tienen un p valor ajustado (padj = NA).
cat("Genes con padj = NA:", sum(is.na(res_df$padj)), "\n")

# Seleccionamos los genes diferencialmente expresados.
# Deben cumplir un padj < 0.05 y un cambio de expresión absoluto (log2FC) > 1. 
deg <- res_df[which(res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 1), ]

# Mostramos los genes seleccionados. 
deg

# Contamos los genes sobreexpresados y los infraexpresados. 
n_up   <- sum(deg$log2FoldChange > 0)
n_down <- sum(deg$log2FoldChange < 0)

# Mostramos el número total de genes diferencialmente expresados. 
cat("DEGs totales:", nrow(deg), "| sobreexpresados:", n_up, "| infraexpresados:", n_down, "\n")

# Mostramos los nombres de los genes sobreexpresados e infraexpresados. 
cat("Genes sobreexpresados:", paste(deg$gene[deg$log2FoldChange > 0], collapse = ", "), "\n")
cat("Genes infraexpresados:", paste(deg$gene[deg$log2FoldChange < 0], collapse = ", "), "\n")

# Ordenamos los genes por significación estadística (menor padj primero). 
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


## 1. Hacemos el análisis con edgeR. 
# Partimos del objeto dds (ya filtrado), así edgeR analiza los mismos genes que DESeq2 y funciona igual con el CSV y con el .rds. 
# counts(dds) son los recuentos sin normalizar y dds$grupo es el grupo de cada muestra.
dge <- DGEList(counts = counts(dds), group = dds$grupo)

# Para la normalización, hay dos casos:
if (!is.null(normalizationFactors(dds))) {
  # Caso A (.rds con corrección por longitud): el objeto trae un factor de normalización para cada gen y cada muestra. 
  # Se lo pasamos a edgeR como "offsets" (en escala logarítmica), para que tenga en cuenta la misma corrección por longitud que DESeq2.
  dge <- scaleOffset(dge, log(normalizationFactors(dds)))
  cat("edgeR: usamos los factores de normalización del objeto dds (corrección por longitud).\n")
  
} else {
  # Caso B(CSV o .rds sin longitud): no hay factores por gen, así que usamos el método TMM para calcular un factor de normalización por muestra.
  # Las muestras pueden tener cantidades totales de lecturas diferentes. 
  dge <- normLibSizes(dge)
  cat("edgeR: usamos la normalización TMM.\n")
  
  # Mostramos los factores de normalización calculados. 
  print(dge$samples)
  
}

# Creamos la matriz de diseño para comparar los dos grupos. 
matriz_diseño <- model.matrix(~ grupo, data = as.data.frame(colData(dds)))

# Estimamos la dispersión de los recuentos para cada gen. 
dge <- estimateDisp(dge, design = matriz_diseño)

# Mostramos un resumen de las dispersiones estimadas. 
summary(dge$tagwise.dispersion)

# Ajustamos el modelo estadístico para cada gen. 
# Usamos glmFit() en vez de glmQLFit() por la variabilidad prácticamente nula entre las réplicas del mismo grupo.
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
cat("Genes diferencialmente expresados:", nrow(deg_edger), "| sobreexpresados:", n_up_edger, 
    "| infraexpresados:", n_down_edger, "\n")


tabla <- data.frame(DESeq2 = res_df$log2FoldChange,
                    edgeR  = res_edger[res_df$gene, "logFC"],
                    row.names = res_df$gene)
round(tabla[order(-abs(tabla$DESeq2)), ], 2)[1:10, ]
cor(tabla$DESeq2, tabla$edgeR)

## 2. Comparación de resultados de DESeq2 y edgeR.
# Extraemos los nombres de los genes identificados por cada método. 
genes_deseq2 <- deg$gene
genes_edger <- rownames(deg_edger)

# Comprobamos si ambos métodos identifican exactamente los mismos genes. 
# Sale TRUE si son igaules y FALSE si no.
setequal(genes_deseq2, genes_edger)

#Genes identificados por ambos metodos.
genes_comunes <- intersect(genes_deseq2, genes_edger)

# Mostramos los genes comunes.
cat("Genes identificados por ambos metodos:", paste(genes_comunes, collapse = ", "), "\n") # Se obtienen los mismos genes.

# Reunimos los genes identificados por al menos uno de los dos métodos. 
# Con los .rds, los dos métodos podrían no coincidir y no queremos perder ningún gen en la tabla. 
genes_todos <- union(genes_deseq2, genes_edger)

# Creamos una tabla para comparar los resultados de ambos métodos. 
comparacion <- data.frame(
  gene = genes_todos,
  log2FC_DESeq2 = res_df$log2FoldChange[match(genes_todos, res_df$gene)],
  padj_DESeq2 = res_df$padj[match(genes_todos, res_df$gene)],
  logFC_edgeR = res_edger[genes_todos, "logFC"],
  FDR_edgeR = res_edger[genes_todos, "FDR"]
)

# Mostramos la tabla comparativa. 
comparacion

#------------------------------------------------------------------------------------------------------------------------------------------------------------------------

### Visualización de los resultados. Volcano plots. ###

# Primero comprobamos que la tabla de resultados tiene los datos necesarios. 
head(res_df)

## 1. Creamos el primer volcano plot utilizando el paquete EnhancedVolcano. 
# pCutoff y FCcutoff indican los umbrales de significación: los mismos que usamos para seleccionar los DEGs (padj < 0.05 y |log2FC| > 1). 
# Indicamos en subtitle con qué datos se ha hecho el gráfico.
volcano1 <- EnhancedVolcano(res_df, lab = res_df$gene, x='log2FoldChange', y='padj', 
                            pCutoff = 0.05, FCcutoff = 1,
                            labSize = 3, axisLabSize = 10, 
                            title = "Expresión diferencial: Obeso 2 vs Obeso 1",
                            subtitle = nombre_analisis, 
                            drawConnectors = TRUE,
                            widthConnectors = 0.5,
                            max.overlaps = Inf)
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
  labs(title = "Expresión diferencial: Obeso 2 vs Obeso 1", 
       subtitle = nombre_analisis)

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

