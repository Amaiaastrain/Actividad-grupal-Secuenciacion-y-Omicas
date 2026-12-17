# ACTIVIDAD 2: Comparación Obeso1 vs Obeso2
# Apartado: Cuantificación
# Script 02 parte 1
# Responsable: Amanda 

# Contenido: diagnóstico y emparejamiento de las lecturas paired-end, 
# cuantificación con Salmon y agregación a nivel de gen.

# Requisitos: en el directorio de trabajo debe estar creada la carpera datos 
# con la misma estructura de subcarpetas que en el github. 
# La cuantificación (sección 3) se ejecuta en Google Colab; el resto del script en R.

# 1. Preparación de datos ------------------------------------------------------

rm(list = ls())   # Limpiar entorno

# Instalar BiocManager si no está instalado
# if (!requireNamespace("BiocManager", quietly = TRUE)) {
#   install.packages("BiocManager")
# }

# Instalar los paquetes de Bioconductor
# BiocManager::install(c("tximport"), update = FALSE, ask = FALSE)

# Cargar los paquetes necesarios:

library(tximport)   # importa los resultados de Salmon y los resume a nivel de gen

# Crear carpetas de salida (si no existen)

dir_matrices <- "datos/matrices"
dir_cuant    <- "resultados/cuantificacion"
dir_salmon   <- "resultados/salmon_out_PE"

for (d in c(dir_matrices, dir_cuant)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# Cargar la anotación transcrito-gen y verificar que sus genes coinciden con los proporcionados.

tx2gene <- read.delim("datos/anotacion/Transcrito_a_Gen.tsv",
                      header = FALSE, sep = "\t", stringsAsFactors = FALSE)
colnames(tx2gene) <- c("transcript_id", "gene")
stopifnot(setequal(list.files("datos/genes"), unique(tx2gene$gene)))

# La anotación contiene 706 transcritos únicos agrupados en 37 genes, que coinciden 
# con los 37 genes del panel de estudio. Durante la indexación, Salmon eliminó  
# 27 transcritos que eran duplicados exactos de secuencia, por lo que el índice 
# contiene 679 referencias.

# Definición de muestras y grupos de comparación.

muestras  <- c("Abraham", "Homer", "Marge", "Patty", "Selma")
condicion <- factor(c("Obeso1", "Obeso1", "Obeso2", "Obeso2", "Obeso2"),
                    levels = c("Obeso1", "Obeso2"))
coldata <- data.frame(condicion, row.names = muestras)

# Se establece Obeso1 como nivel de referencia del factor, de modo que en el
# análisis de expresión diferencial un log2FC positivo indique mayor expresión
# en Obeso2 y uno negativo, mayor expresión en Obeso1.

# Lectura de los identificadores de los FASTQ (R1 y R2) de cada muestra. Se conserva
# el sufijo /1 o /2, que indica a qué extremo del fragmento corresponde cada lectura.

prefijos <- c("AbrahamSimpson", "HomerSimpson", "MargeSimpson", "PattyBouvier", "SelmaBouvier")

leer_ids <- function(prefijo, par) {
  x <- readLines(file.path("datos/fastq", paste0(prefijo, "_", par, ".fastq.gz")))
  sub("\\s.*$", "", sub("^@", "", x[seq(1, length(x), by = 4)]))
}

lecturas <- lapply(setNames(prefijos, muestras), function(p) {
  list(R1 = leer_ids(p, "R1"), R2 = leer_ids(p, "R2"))
})

# 2. Diagnóstico paired-end ----------------------------------------------------

# El control de calidad por base o por secuencia no detecta problemas de
# emparejamiento, así que se verifica la integridad de los archivos. Para cada
# muestra se cuentan las lecturas "intrusas" (lecturas /2 dentro de R1 y lecturas
# /1 dentro de R2) y los pares válidos que se obtienen tras excluirlas.

diagnostico <- do.call(rbind, lapply(muestras, function(m) {
  r1 <- lecturas[[m]]$R1
  r2 <- lecturas[[m]]$R2
  ok1 <- grepl("/1$", r1)
  ok2 <- grepl("/2$", r2)
  pares <- intersect(sub("/1$", "", r1[ok1]), sub("/2$", "", r2[ok2]))
  data.frame(
    muestra = m, R1 = length(r1), R2 = length(r2),
    intrusas_R1 = sum(!ok1), intrusas_R2 = sum(!ok2),
    pares_validos = length(pares),
    pct_retenido_R1 = round(100 * length(pares) / length(r1), 2),
    pct_retenido_R2 = round(100 * length(pares) / length(r2), 2)
  )
}))

print(diagnostico, row.names = FALSE)
write.csv(diagnostico, file.path(dir_cuant, "diagnostico_paired_end.csv"), row.names = FALSE)

# Identificar a qué genes pertenecen las lecturas intrusas (el ID de cada lectura
# contiene el transcrito del que procede).

genes <- sort(unique(tx2gene$gene))
intrusas_gen <- sapply(muestras, function(m) {
  r1 <- lecturas[[m]]$R1
  r2 <- lecturas[[m]]$R2
  ids <- c(r1[!grepl("/1$", r1)], r2[!grepl("/2$", r2)])
  tx  <- sub("_\\d+_\\d+/[12]$", "", ids)
  as.vector(table(factor(tx2gene$gene[match(tx, tx2gene$transcript_id)], levels = genes)))
})
rownames(intrusas_gen) <- genes
intrusas_gen <- intrusas_gen[rowSums(intrusas_gen) > 0, , drop = FALSE]

cat("\nLecturas intrusas por gen:\n")
print(intrusas_gen)
write.csv(intrusas_gen, file.path(dir_cuant, "lecturas_intrusas_por_gen.csv"))

# Los archivos R1 y R2 no estaban sincronizados. Además, contenían lecturas
# colocadas en el archivo equivocado: lecturas /2 de CNR1 y GPR151 dentro de R1 y
# lecturas /1 de KSR2 y UBR2 dentro de R2. Esto generaba identificadores repetidos
# si se ignoraba el sufijo y diferencias en el número de lecturas entre R1 y R2.

# Por ello, en las cinco muestras por igual: se conservan en R1 solo las lecturas
# /1 y en R2 solo las /2, y se emparejan ambos archivos por identificador.
# Se obtienen entre 1256 y 1264 pares por muestra, sin perder ningún gen del panel.

# 3. Emparejamiento y cuantificación (Google Colab) ----------------------------

# Comandos ejecutados fuera de R, con seqkit y Salmon 2.13.0, teniendo
# Referencia.fasta y los 10 FASTQ originales en la carpeta de trabajo de Colab:

#   %%bash
#   set -e -o pipefail
#   salmon index -t Referencia.fasta -i salmon_index
#   mkdir -p clean
#   for x in Abraham:AbrahamSimpson Homer:HomerSimpson Marge:MargeSimpson Patty:PattyBouvier Selma:SelmaBouvier; do
#     p=${x%:*}; f=${x#*:}
#     seqkit grep -r -p '/1$' ${f}_R1.fastq.gz | seqkit replace -p '/1$' -r '' -o clean/${f}_R1.fastq.gz
#     seqkit grep -r -p '/2$' ${f}_R2.fastq.gz | seqkit replace -p '/2$' -r '' -o clean/${f}_R2.fastq.gz
#     seqkit pair -1 clean/${f}_R1.fastq.gz -2 clean/${f}_R2.fastq.gz -O sync/$p
#     salmon quant -i salmon_index -l A -1 sync/$p/${f}_R1.fastq.gz -2 sync/$p/${f}_R2.fastq.gz -p 2 -o salmon_out_PE/$p
#   done
# shutil.make_archive("salmon_out_PE", "zip", root_dir=".", base_dir="salmon_out_PE")
# files.download("salmon_out_PE.zip")

# Descomprimir el resultado en resultados/, de forma que exista
# resultados/salmon_out_PE/Abraham/quant.sf (y equivalentes).

# Se sigue la estrategia recomendada por el profesor: sincronizar los FASTQ por
# identificador en todas las muestras y cuantificar las parejas recuperadas en
# modo paired-end. Los resultados se guardan en resultados/salmon_out_PE/.

# 4. Comprobación de la cuantificación de Salmon -------------------------------

# Verificar que Salmon haya procesado exactamente los pares válidos de cada
# muestra y revisar el porcentaje de fragmentos mapeados.

leer_meta <- function(m, campo) {
  x <- readLines(file.path(dir_salmon, m, "aux_info", "meta_info.json"), warn = FALSE)
  as.numeric(sub(".*:\\s*([0-9.]+).*", "\\1", grep(paste0('"', campo, '"'), x, value = TRUE)[1]))
}

control_salmon <- data.frame(
  muestra         = muestras,
  pares_esperados = diagnostico$pares_validos,
  num_processed   = sapply(muestras, leer_meta, campo = "num_processed"),
  pct_mapeo       = round(sapply(muestras, leer_meta, campo = "percent_mapped"), 2)
)
print(control_salmon, row.names = FALSE)
stopifnot(all(control_salmon$pares_esperados == control_salmon$num_processed))
write.csv(control_salmon, file.path(dir_cuant, "control_salmon_PE.csv"), row.names = FALSE)

# Salmon procesó la totalidad de los pares válidos (1256-1264 por muestra), con
# un porcentaje de mapeo del 100 % en las cinco muestras. La proporción de pares
# retenidos es similar entre muestras y no se aprecia un desequilibrio relevante
# entre grupos.

# 5. Importación y agregación de la cuantificación mediante tximport -----------

# Salmon realiza la cuantificación a nivel de transcrito. tximport no vuelve a
# cuantificar: importa esas estimaciones y las agrega a nivel de gen utilizando
# la tabla transcrito-gen.

files <- setNames(file.path(dir_salmon, muestras, "quant.sf"), muestras)
if (!all(file.exists(files))) {
  stop("Faltan archivos quant.sf:\n", paste(files[!file.exists(files)], collapse = "\n"))
}

txi <- tximport(files, type = "salmon", tx2gene = tx2gene)

# Comprobar que la matriz tiene 37 genes x 5 muestras y que el orden de las
# muestras coincide con el de los metadatos. Un orden distinto podría asignar
# muestras al grupo equivocado.

stopifnot(
  identical(dim(txi$counts), c(37L, 5L)),
  identical(colnames(txi$counts), rownames(coldata))
)

# Comprobar que ningún gen del panel se haya quedado sin recuentos.

sin_recuentos <- rownames(txi$counts)[rowSums(txi$counts) == 0]
if (length(sin_recuentos) > 0) {
  warning("Genes sin recuentos en ninguna muestra: ", paste(sin_recuentos, collapse = ", "))
}

# Interpretación: se obtuvo una matriz de 37 genes x 5 muestras y todos los
# genes del panel presentan recuentos.

# Guardar la matriz obtenida

write.csv(txi$counts, file.path(dir_cuant, "matriz_counts_tximport.csv"))
write.csv(txi$counts, file.path(dir_matrices, "matriz_counts_tximport.csv"))

# 6. Comparación con la cuantificación inicial (single-end) --------------------

# Antes de normalizar se comprueba la concordancia con la primera cuantificación.
# Se comparan proporciones por gen, ya que en la corrida single-end R1 y R2 se
# contaron por separado y los recuentos brutos no son directamente comparables.

local({
  f <- list.files("datos/matrices", pattern = "^matriz_single_end", full.names = TRUE)
  stopifnot(length(f) == 1)
  l1  <- readLines(f, n = 1, warn = FALSE)
  sep <- if (grepl("\t", l1)) "\t" else if (grepl(";", l1)) ";" else ","
  
  se <- read.table(f, header = TRUE, sep = sep, row.names = 1, check.names = FALSE)
  pe <- txi$counts
  
  muestras <- c("Abraham", "Homer", "Marge", "Patty", "Selma")
  ordenar <- function(m) {
    idx <- sapply(muestras, function(x) {
      i <- grep(x, colnames(m), ignore.case = TRUE)
      if (length(i) != 1) stop("Revisar la columna de ", x)
      i
    })
    m <- as.matrix(m[, idx])
    colnames(m) <- muestras
    rownames(m)[rownames(m) == "KIAA1109"] <- "BLTP1"  # mismo gen, nombre antiguo
    m
  }
  se <- ordenar(se)
  pe <- ordenar(pe)
  
  if (!setequal(rownames(se), rownames(pe))) {
    print(setdiff(rownames(se), rownames(pe)))
    print(setdiff(rownames(pe), rownames(se)))
    stop("Los genes no coinciden")
  }
  se <- se[rownames(pe), ]
  
  p_se <- prop.table(se, 2) * 100
  p_pe <- prop.table(pe, 2) * 100
  
  resumen <- data.frame(
    muestra      = muestras,
    total_single = colSums(se),
    total_paired = colSums(pe),
    pearson      = sapply(muestras, function(x) cor(p_se[, x], p_pe[, x])),
    spearman     = sapply(muestras, function(x) cor(p_se[, x], p_pe[, x], method = "spearman")),
    dif_max_pp   = apply(abs(p_se - p_pe), 2, max),
    row.names = NULL
  )
  print(resumen)
  
  lfc <- function(p) log2(rowMeans(p[, 3:5]) / rowMeans(p[, 1:2]))
  genes_de <- c("MC4R", "LEPR", "FTO", "UBR2")
  cambios <- data.frame(
    gene        = genes_de,
    log2_single = round(lfc(p_se)[genes_de], 2),
    log2_paired = round(lfc(p_pe)[genes_de], 2),
    row.names = NULL
  )
  print(cambios)
  
  write.csv(resumen, "resultados/cuantificacion/comparacion_single_vs_paired.csv", row.names = FALSE)
  write.csv(cambios, "resultados/cuantificacion/comparacion_genes_DE.csv", row.names = FALSE)
})

# Los recuentos totales de la corrida single-end son aproximadamente el doble
# (2623-2676 frente a 1256-1264), como cabía esperar al contar R1 y R2 por
# separado. Por ello la comparación se realiza sobre proporciones por gen.

# La correlación de Pearson entre ambas cuantificaciones es alta (0,85-0,86) y la
# diferencia máxima en la proporción de un gen es de 1,10-1,86 puntos porcentuales. 
# La correlación de Spearman es menor (0,46-0,64); este coeficiente es sensible a 
# cambios pequeños de orden cuando muchos genes tienen valores iguales o muy 
# próximos, como ocurre en este panel. Por tanto, las matrices son similares a  
# nivel general, pero no idénticas gen a gen.

# En resumen:
# 1. Los datos proceden de una secuenciación pareada, siendo R1 y R2 los dos extremos 
# de un mismo fragmento. 
# 2. En modo single-end cada extremo se trata como una lectura independiente, de forma
# que un mismo fragmento se cuenta dos veces y se pierde la información conjunta
# del par (orientación y distancia entre lecturas), que ayuda a asignarlo al
# transcrito correcto. 
# 3. Los FASTQ originales estaban desincronizados y contenían lecturas en el 
# archivo equivocado, problema que se corrigió antes de la cuantificación paired-end.
# 4. La matriz paired-end representa de forma más fiel los fragmentos secuenciados 
# y se toma como definitiva.