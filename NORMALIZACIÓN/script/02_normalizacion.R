# ACTIVIDAD 2: Comparación Obeso1 vs Obeso2
# Apartado: Normalización
# Script 02 parte 2
# Responsable: Amanda 

# Contenido: normalización y análisis exploratorio.

# Requisitos: Ejecutar prmero el script 02_cuantificacion

# 1. Preparación de datos ------------------------------------------------------

# Instalar los paquetes de Bioconductor
# BiocManager::install(c("DESeq2"), update = FALSE, ask = FALSE)

# Instalar el paquete de CRAN
# install.packages("ggplot2")

# Cargar los paquetes necesarios:

library(DESeq2)     # normalización y transformación estabilizadora de la varianza
library(ggplot2)    # representación gráfica del PCA

# Crear carpetas de salida (si no existen)

dir_norm     <- "resultados/normalizacion"
for (d in c(dir_norm)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# 7. Evaluación de la necesidad de normalización -------------------------------

# Describir las bibliotecas mediante el total de recuentos estimados, la mediana 
#  y la media por muestra.

resumen_bibliotecas <- data.frame(
  muestra = muestras,
  total   = round(colSums(txi$counts), 1),
  mediana = round(apply(txi$counts, 2, median), 2),
  media   = round(colMeans(txi$counts), 2)
)
print(resumen_bibliotecas, row.names = FALSE)
write.csv(resumen_bibliotecas, file.path(dir_cuant, "resumen_bibliotecas.csv"), row.names = FALSE)

# Los tamaños de biblioteca oscilaron entre 1256 y 1264 recuentos estimados 
# (diferencia máxima inferior al 1 %), la mediana fue idéntica en todas las
# muestras (32 recuentos) y las medias mostraron únicamente pequeñas
# diferencias (33,95-34,16). Estos resultados indican una elevada homogeneidad
# entre las muestras.

# Aunque estas diferencias no hacen estrictamente necesaria una normalización por
# profundidad, se aplica igualmente por ser una buena práctica antes del análisis
# de expresión diferencial y porque el tamaño total no informa de posibles
# diferencias de composición ni de longitud efectiva de los genes.

# 8. Normalización -------------------------------------------------------------

# Se utiliza DESeq2 porque está diseñado para datos de recuentos y se integra  
# directamente con tximport. Con DESeqDataSetFromTximport() la normalización
# incorpora tanto la profundidad de secuenciación como la longitud efectiva
# de cada gen en cada muestra.

dds <- DESeqDataSetFromTximport(txi, colData = coldata, design = ~ condicion)
dds <- estimateSizeFactors(dds)

# Extraer los factores de normalización (uno por gen y muestra) y los recuentos
# normalizados.

nf <- normalizationFactors(dds)
norm_counts <- counts(dds, normalized = TRUE)

# Calcular para cada gen la razón máx./mín. de sus factores de normalización y 
# la de su longitud efectiva.

razones <- data.frame(
  gen             = rownames(nf),
  razon_factor    = round(apply(nf, 1, function(x) max(x) / min(x)), 2),
  razon_longitud  = round(apply(txi$length, 1, function(x) max(x) / min(x)), 2)
)
razones <- razones[order(razones$razon_longitud, decreasing = TRUE), ]
print(head(razones, 10), row.names = FALSE)
write.csv(razones, file.path(dir_norm, "variacion_factores_longitud.csv"), row.names = FALSE)

# Los genes con mayor variación entre muestras fueron KSR2, GIPR, LEPR y FTO
# (razones máx./mín. de longitud efectiva de 2,63, 2,31, 2,20 y 2,16). Las razones
# de los factores de normalización coinciden con las de longitud, por lo que la
# variación de los factores en estos genes se explica por la corrección por
# longitud efectiva, compatible con diferencias en la composición de transcritos
# entre individuos.

# Se genera un segundo objeto sin corrección por longitud efectiva debido a que 
# la corrección asume que los genes (transcritos) más largos generan más lecturas, 
# algo que podría no cumplirse.

dds_sin_longitud <- DESeqDataSetFromMatrix(
  countData = round(txi$counts),
  colData   = coldata,
  design    = ~ condicion
)
dds_sin_longitud <- estimateSizeFactors(dds_sin_longitud)

round(sizeFactors(dds_sin_longitud), 3)

# Sin corrección por longitud, los factores de tamaño fueron iguales a 1 en las
# cinco muestras, lo que indica que no existen diferencias apreciables de
# profundidad de secuenciación entre bibliotecas.

# 9. Análisis exploratorio -----------------------------------------------------

# Se realiza un análisis de componentes principales (PCA) para comprobar cómo se
# agrupan las muestras y detectar posibles outliers o errores de etiquetado antes
# del análisis diferencial.

vsd <- tryCatch(
  varianceStabilizingTransformation(dds, blind = TRUE),
  error = function(e) {
    message("Falló el ajuste por defecto (", conditionMessage(e), "). Se prueba fitType = 'mean'.")
    varianceStabilizingTransformation(dds, blind = TRUE, fitType = "mean")
  }
)

# Se aplica una transformación estabilizadora de la varianza, ya que en datos 
# de recuentos la varianza depende del nivel de expresión. Se utiliza
# varianceStabilizingTransformation() en lugar de vst() porque vst() toma por
# defecto 1000 genes para el ajuste y nuestro panel tiene 37. Con blind = TRUE la
# transformación no tiene en cuenta los grupos, como corresponde a un análisis
# exploratorio.

# Calcular las coordenadas del PCA y el porcentaje de varianza de cada componente

pca_datos <- plotPCA(vsd, intgroup = "condicion", returnData = TRUE)
varianza  <- round(100 * attr(pca_datos, "percentVar"), 1)

# Representar y guardar el PCA, con el nombre de cada individuo

p_pca <- ggplot(pca_datos, aes(PC1, PC2, colour = condicion)) +
  geom_point(size = 3) +
  geom_text(aes(label = name), vjust = -1, show.legend = FALSE) +
  scale_x_continuous(expand = expansion(mult = 0.2)) +
  scale_y_continuous(expand = expansion(mult = 0.2)) +
  coord_cartesian(clip = "off") +
  labs(x = paste0("PC1: ", varianza[1], " % de la varianza"),
       y = paste0("PC2: ", varianza[2], " % de la varianza"),
       colour = "Grupo") +
  theme_bw()

print(p_pca)
ggsave(file.path(dir_norm, "PCA.png"), p_pca, width = 7, height = 4.5, dpi = 300, bg = "white")

# El primer componente (81,3 % de la varianza) separa claramente las muestras
# Obeso1 (Abraham y Homer) de las Obeso2 (Marge, Patty y Selma), mientras que
# el segundo (12,1 %) refleja principalmente variabilidad intragrupo.
# No se observan muestras atípicas evidentes.

# Los grupos coinciden por completo con el sexo y el parentesco de los individuos
# (dos hombres, padre e hijo, frente a tres mujeres, hermanas entre sí) y el
# tamaño muestral es muy reducido, por lo que esta separación no puede atribuirse
# de forma inequívoca al tipo de obesidad.

# 10. Exportación ---------------------------------------------------------------

write.csv(norm_counts, file.path(dir_norm, "matriz_normalizada.csv"))
saveRDS(dds,              file.path(dir_norm, "dds_para_DE.rds"))
saveRDS(dds_sin_longitud, file.path(dir_norm, "dds_sin_longitud.rds"))
saveRDS(vsd,              file.path(dir_norm, "vsd_para_heatmap.rds"))

# Se guardan los archivos que necesitan los siguientes apartados:
# - Ana (expresión diferencial): dds_para_DE.rds como análisis principal y
#   dds_sin_longitud.rds como análisis de sensibilidad. Ambos conservan los
#   recuentos sin normalizar, porque DESeq() aplica la normalización internamente.
# - Ana Belén (heatmap): vsd_para_heatmap.rds, ya que para visualización y
#   agrupamiento son preferibles los valores con la varianza estabilizada.
# - matriz_normalizada.csv: para consulta y tablas. No debe usarse como entrada
#   de DESeq().

# Nota: el gen KIAA1109 aparece con este nombre en la anotación; su símbolo
# oficial actual es BLTP1. Tenerlo en cuenta en el enriquecimiento funcional.
