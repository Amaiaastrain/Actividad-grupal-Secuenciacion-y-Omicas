# CUANTIFICACIÓN: METODOLOGÍA EMPLEADA Y RESULTADOS

## 1. DESCRIPCIÓN

Este archivo describe la verificación y el emparejamiento de los archivos FASTQ, la cuantificación de la expresión con Salmon, la obtención de la matriz de recuentos por gen y su comparación con la cuantificación inicial single-end, para la comparación **Obeso1** (Abraham y Homer) frente a **Obeso2** (Marge, Patty y Selma).

El código completo está en `scripts/02_cuantificacion.R` (secciones 1 a 6).

## 2. CUANTIFICACIÓN

### 2.1. VERIFICACIÓN DE LOS ARCHIVOS PAIRED-END

El control de calidad por base o por secuencia no detecta problemas de emparejamiento, por lo que antes de cuantificar se comprobó la integridad de los archivos. Se observó que:

- R1 y R2 no están sincronizados (las lecturas de un mismo fragmento no ocupan la misma posición en ambos archivos).
- Hay lecturas colocadas en el archivo equivocado: lecturas `/2` de **CNR1** y **GPR151** dentro de R1 y lecturas `/1` de **KSR2** y **UBR2** dentro de R2.

### 2.2. ESTRATEGIA EMPLEADA

Siguiendo la recomendación del profesor de sincronizar los FASTQ y trabajar con las parejas recuperadas, se aplicó el mismo procedimiento a las cinco muestras:

1. Conservar en R1 solo las lecturas `/1` y en R2 solo las lecturas `/2`.
2. Emparejar ambos archivos por identificador con `seqkit pair`.
3. Cuantificar los pares recuperados con Salmon en modo paired-end.
4. Importar los resultados en R con `tximport` y agregarlos a nivel de gen.

### 2.3. HERRAMIENTAS EMPLEADAS

- Google Colab
- seqkit
- Salmon 2.13.0
- R 4.6.1 con el paquete tximport

### 2.4. CÓDIGO

Se ejecutó en Google Colab, con `Referencia.fasta` y los 10 archivos `.fastq.gz` en la carpeta de trabajo.

## Instalación de Salmon y seqkit
```bash
%%bash
set -e
curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xvj bin/micromamba
./bin/micromamba create -y -p /content/env -c conda-forge -c bioconda salmon=2.13.0 seqkit
```

## Indexado, emparejamiento y cuantificación
```bash
%%bash
set -e -o pipefail
export PATH=/content/env/bin:$PATH

# Indexar el transcriptoma de referencia
salmon index -t Referencia.fasta -i salmon_index

mkdir -p clean
for x in Abraham:AbrahamSimpson Homer:HomerSimpson Marge:MargeSimpson Patty:PattyBouvier Selma:SelmaBouvier; do
  p=${x%:*}; f=${x#*:}

  # Excluir las lecturas situadas en el archivo equivocado y quitar el sufijo
  seqkit grep -r -p '/1$' ${f}_R1.fastq.gz | seqkit replace -p '/1$' -r '' -o clean/${f}_R1.fastq.gz
  seqkit grep -r -p '/2$' ${f}_R2.fastq.gz | seqkit replace -p '/2$' -r '' -o clean/${f}_R2.fastq.gz

  # Emparejar por identificador
  seqkit pair -1 clean/${f}_R1.fastq.gz -2 clean/${f}_R2.fastq.gz -O sync/$p

  # Cuantificar en modo paired-end
  salmon quant -i salmon_index -l A -1 sync/$p/${f}_R1.fastq.gz -2 sync/$p/${f}_R2.fastq.gz -p 2 -o salmon_out_PE/$p
done
```

## Agregación a nivel de gen (R)
```r
library(tximport)

tx2gene <- read.delim("datos/anotacion/Transcrito_a_Gen.tsv", header = FALSE)
colnames(tx2gene) <- c("transcript_id", "gene")

muestras <- c("Abraham", "Homer", "Marge", "Patty", "Selma")
files <- setNames(file.path("resultados/salmon_out_PE", muestras, "quant.sf"), muestras)

txi <- tximport(files, type = "salmon", tx2gene = tx2gene)
write.csv(txi$counts, "resultados/cuantificacion/matriz_counts_tximport.csv")
```

## 3. RESULTADOS

### 3.1. EMPAREJAMIENTO Y MAPEO

| Muestra | Lecturas R1 | Lecturas R2 | Intrusas en R1 | Intrusas en R2 | Pares válidos | % retenido R1 | % retenido R2 | % mapeo |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Abraham | 1320 | 1320 | 64 | 64 | 1256 | 95,15 | 95,15 | 100 |
| Homer | 1320 | 1320 | 64 | 64 | 1256 | 95,15 | 95,15 | 100 |
| Marge | 1328 | 1352 | 64 | 88 | 1264 | 95,18 | 93,49 | 100 |
| Patty | 1320 | 1344 | 64 | 88 | 1256 | 95,15 | 93,45 | 100 |
| Selma | 1328 | 1352 | 64 | 88 | 1264 | 95,18 | 93,49 | 100 |

La proporción de lecturas retenidas es similar entre muestras y el porcentaje de mapeo es del 100 % en todas ellas.

El índice contiene 679 referencias: de los 706 transcritos, Salmon eliminó 27 que eran duplicados exactos de secuencia.

### 3.2. MATRIZ DE RECUENTOS

Recuentos estimados por gen (redondeados), 37 genes x 5 muestras. El archivo se guarda en `resultados/cuantificacion/matriz_counts_tximport.csv`.

| Gen | Abraham | Homer | Marge | Patty | Selma |
|---|---:|---:|---:|---:|---:|
| ADCY3 | 32 | 32 | 32 | 32 | 32 |
| AGRP | 32 | 32 | 32 | 32 | 32 |
| ANKRD27 | 32 | 32 | 32 | 32 | 32 |
| ANO4 | 32 | 32 | 32 | 32 | 32 |
| BDNF | 32 | 32 | 32 | 32 | 32 |
| CADM1 | 32 | 32 | 32 | 32 | 32 |
| CADM2 | 32 | 32 | 32 | 32 | 32 |
| CALCR | 32 | 32 | 32 | 32 | 32 |
| CNR1 | 32 | 32 | 32 | 32 | 32 |
| CREBRF | 32 | 32 | 32 | 32 | 32 |
| DPP9 | 32 | 32 | 32 | 32 | 32 |
| FTO | 32 | 32 | 56 | 56 | 56 |
| GIPR | 32 | 32 | 32 | 32 | 32 |
| GPR151 | 32 | 32 | 32 | 32 | 32 |
| GPR75 | 32 | 32 | 32 | 32 | 32 |
| KIAA0586 | 32 | 32 | 32 | 32 | 32 |
| KIAA1109 | 32 | 32 | 32 | 32 | 32 |
| KSR2 | 32 | 32 | 32 | 32 | 32 |
| LEP | 32 | 32 | 32 | 32 | 32 |
| LEPR | 56 | 56 | 16 | 8 | 16 |
| MC4R | 8 | 8 | 56 | 56 | 56 |
| MRAP2 | 32 | 32 | 32 | 32 | 32 |
| NRP1 | 32 | 32 | 32 | 32 | 32 |
| NRP2 | 32 | 32 | 32 | 32 | 32 |
| NTRK2 | 32 | 32 | 32 | 32 | 32 |
| PCSK1 | 56 | 56 | 32 | 32 | 32 |
| PDE3B | 32 | 32 | 32 | 32 | 32 |
| PHIP | 32 | 32 | 32 | 32 | 32 |
| POMC | 56 | 56 | 32 | 32 | 32 |
| PPARG | 32 | 32 | 32 | 32 | 32 |
| ROBO1 | 32 | 32 | 32 | 32 | 32 |
| SH2B1 | 56 | 56 | 32 | 32 | 32 |
| SIM1 | 32 | 32 | 56 | 56 | 56 |
| SPARC | 32 | 32 | 32 | 32 | 32 |
| TMEM18 | 32 | 32 | 32 | 32 | 32 |
| UBR2 | 32 | 32 | 56 | 56 | 56 |
| UHMK1 | 32 | 32 | 32 | 32 | 32 |

### 3.3. IDENTIFICACIÓN DE GENES DISTINTIVOS

Observación preliminar a partir de los recuentos, sin aplicar todavía métodos estadísticos. La significación se evalúa en el análisis de expresión diferencial.

| Gen | Media Obeso1 | Media Obeso2 | Obeso2 / Obeso1 | Tendencia en Obeso2 |
|---|---:|---:|---:|---|
| FTO | 32,00 | 56,00 | x1,75 | Más expresión |
| LEPR | 56,00 | 13,33 | x0,24 | Menos expresión |
| MC4R | 8,00 | 56,00 | x7,00 | Más expresión |
| PCSK1 | 56,00 | 32,00 | x0,57 | Menos expresión |
| POMC | 56,00 | 32,00 | x0,57 | Menos expresión |
| SH2B1 | 56,00 | 32,00 | x0,57 | Menos expresión |
| SIM1 | 32,00 | 56,00 | x1,75 | Más expresión |
| UBR2 | 32,00 | 56,00 | x1,75 | Más expresión |

### 3.4. COMPARACIÓN CON LA CUANTIFICACIÓN SINGLE-END

La matriz definitiva se comparó con la de la cuantificación inicial en modo single-end (`datos/matrices/matriz_single_end`). Como en esa corrida R1 y R2 se contaron por separado, se compararon las proporciones de cada gen sobre el total.

| Muestra | Total single-end | Total paired-end | Pearson | Spearman | Diferencia máx. (puntos porcentuales) |
|---|---:|---:|---:|---:|---:|
| Abraham | 2623 | 1256 | 0,86 | 0,46 | 1,11 |
| Homer | 2634 | 1256 | 0,86 | 0,46 | 1,10 |
| Marge | 2673 | 1264 | 0,85 | 0,64 | 1,85 |
| Patty | 2659 | 1256 | 0,86 | 0,54 | 1,86 |
| Selma | 2676 | 1264 | 0,86 | 0,62 | 1,85 |

Las dos cuantificaciones se parecen a nivel general (Pearson alto) y conservan cambios entre grupos como los de **MC4R** (log2FC 2,77 y 2,80) y **LEPR** (-2,09 y -2,08), pero no ordenan igual todos los genes (Spearman menor).

Se toma como definitiva la **paired-end**, porque R1 y R2 son los dos extremos de un mismo fragmento: en modo single-end ese fragmento se cuenta dos veces y se pierde la información del par.

### 3.5. ARCHIVOS GENERADOS

- `resultados/salmon_out_PE/`: salida de Salmon por muestra
- `resultados/cuantificacion/matriz_counts_tximport.csv`: matriz de recuentos por gen
- `resultados/cuantificacion/diagnostico_paired_end.csv`: lecturas, intrusas y pares por muestra
- `resultados/cuantificacion/lecturas_intrusas_por_gen.csv`: genes afectados
- `resultados/cuantificacion/control_salmon_PE.csv`: pares procesados y % de mapeo
- `resultados/cuantificacion/comparacion_single_vs_paired.csv`: totales, correlaciones y diferencias por muestra
- `resultados/cuantificacion/comparacion_genes_DE.csv`: log2FC con ambas cuantificaciones en MC4R, LEPR, FTO y UBR2
