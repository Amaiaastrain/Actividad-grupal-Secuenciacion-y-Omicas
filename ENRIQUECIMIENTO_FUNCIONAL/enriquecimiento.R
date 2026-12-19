#===============================================================================
#ENRIQUECIMIENTO FUNCIONAL
#===============================================================================
#-------------------------------------------------------------------------------
#CÓDIGO PARA GENES CON PDAJ < 0.05
#-------------------------------------------------------------------------------
##Instalamos los paquetes necesarios (sólo la primera vez)
BiocManager::install("enrichplot")
BiocManager::install("org.Hs.eg.db")
BiocManager::install("clusterProfiler")

#Cargamos las librerías
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(dplyr)
library(AnnotationDbi)

#Cargamos los datos (resultados de DESeq2 con todos los genes analizados)
universo <- read.csv("C:/Users/manue/Downloads/ProyectoR_Obeso1_vs_Obeso2/ProyectoR_Obeso1_vs_Obeso2/datos/deseq2_completo_matriz2_con_longitud.csv")

#Revisamos y comprobamos todos los datos cargados
View(universo)
head(universo)
colnames(universo)
dim(universo) 

#Comprobamos si KIAA1109 está en los datos originales
"KIAA1109" %in% universo$gene

#Comprobamos en la base de datos que KIAA1109 es un alias de BLTP1
AnnotationDbi::select(org.Hs.eg.db, "KIAA1109", keytype = "ALIAS", columns = "SYMBOL")

#Extraemos los genes
genes <- universo$gene

#Actualizamos el nombre KIAA1109 por su símbolo BLTP1
genes[genes == "KIAA1109"] <- "BLTP1"

#Seleccionamos los genes con un padj < 0.05
genes_intereses <- genes[!is.na(universo$padj) & universo$padj < 0.05]

#Realizamos el enriquecimiento GO (Biological Process)
enriq <- enrichGO(
  gene = as.character(genes_id$ENTREZID),
  universe = as.character(universo_id$ENTREZID),
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pvalueCutoff = 1,
  qvalueCutoff = 1,
  readable = TRUE
)

#Preparamos los resultados del enriquecimiento para representarlos
datos_plot <- as.data.frame(enriq)

datos_plot <- datos_plot %>%
  arrange(p.adjust) %>%
  slice_head(n = 15) %>%
  mutate(Description = factor(Description, levels = rev(Description)))

ggplot(datos_plot, aes(x = GeneRatio, y = Description)) +
  geom_point(aes(size = Count, color = pvalue)) +
  scale_color_gradient(
    low = "#1B9AAA",
    high = "#FFC914",
    name = "p-value"
  ) +
  scale_size(range = c(3, 8), name = "Número de genes") +
  labs(
    title = "Enriquecimiento funcional",
    x = "Proporción de genes (GeneRatio)",
    y = NULL
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(size = 9)
  )

#-------------------------------------------------------------------------------
#CÓDIGO PARA GENES DIFERENCIALMENTE EXPRESADOS
#-------------------------------------------------------------------------------
#Instalación de los paquetes necesarios
BiocManager::install("enrichplot")
BiocManager::install("org.Hs.eg.db")
BiocManager::install("clusterProfiler")

#Cargamos las librerías
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(dplyr)
library(AnnotationDbi)

#Cargamos los datos (resultados de DESeq2 con todos los genes analizados)
universo <- read.csv("C:/Users/manue/Downloads/ProyectoR_Obeso1_vs_Obeso2/ProyectoR_Obeso1_vs_Obeso2/datos/deseq2_completo_matriz2_con_longitud.csv")

#Revisamos y comprobamos todos los datos cargados
View(universo)
head(universo)
colnames(universo)
dim(universo) 

#Comprobamos si KIAA1109 está en los datos originales
"KIAA1109" %in% universo$gene

#Comprobamos en la base de datos que KIAA1109 es un alias de BLTP1
AnnotationDbi::select(org.Hs.eg.db, "KIAA1109", keytype = "ALIAS", columns = "SYMBOL") 

#Extraemos los genes
genes <- universo$gene

#Actualizamos el nombre KIAA1109 por su símbolo BLTP1
genes[genes == "KIAA1109"] <- "BLTP1"

#Seleccionamos los genes de interés
genes_sel <- c("MC4R", "FTO", "UBR2", "LEPR")
genes_intereses <- genes[genes %in% genes_sel]

#Realizamos el enriquecimiento GO (Biological Process)
enriq <- enrichGO (
  gene = genes_intereses,
  universe = genes,
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff= 1,
  qvalueCutoff = 1, minGSSize = 1
)

#Preparamos los resultados del enriquecimiento para representarlos
datos_plot <- as.data.frame(enriq)

datos_plot <- datos_plot %>%
  arrange(p.adjust) %>%
  slice_head(n = 15) %>%
  mutate(Description = factor(Description, levels = rev(Description)))

#Obtenemos el gráfico de puntos para el enriquecimiento
ggplot(datos_plot, aes(x = GeneRatio, y = Description)) +
  geom_point(aes(size = Count, color = pvalue)) +
  scale_color_gradient(
    low = "#1B9AAA",
    high = "#FFC914",
    name = "p-value"
  ) +
  scale_size(range = c(3, 8), name = "Número de genes") +
  labs(
    title = "Enriquecimiento funcional",
    x = "Proporción de genes (GeneRatio)",
    y = NULL
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(size = 9)
  )



