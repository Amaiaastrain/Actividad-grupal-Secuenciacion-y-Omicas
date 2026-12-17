# NORMALIZACIÓN: METODOLOGÍA EMPLEADA Y RESULTADOS

## 1. DESCRIPCIÓN

Este archivo describe la normalización de la matriz de recuentos por gen y el análisis exploratorio de las muestras, como paso previo al análisis de expresión diferencial entre **Obeso1** (Abraham y Homer) y **Obeso2** (Marge, Patty y Selma).

El código completo está en `script/02_normalizacion.R` (secciones 7 a 10).

## 2. NORMALIZACIÓN

Los tamaños de biblioteca son muy similares, por lo que no se esperaban grandes diferencias por profundidad de secuenciación. Aun así se normaliza, por ser una buena práctica y porque el tamaño total no informa de posibles diferencias de composición ni de longitud efectiva de los genes.

### 2.1. PARÁMETROS ANALIZADOS

1. Tamaño de biblioteca, mediana y media de recuentos por muestra
2. Factores de normalización y variación de la longitud efectiva
3. Factores de tamaño sin corrección por longitud (análisis de sensibilidad)
4. Agrupamiento de las muestras mediante análisis de componentes principales (PCA)

### 2.2. HERRAMIENTAS EMPLEADAS

- R 4.6.1
- DESeq2: normalización y transformación estabilizadora de la varianza
- ggplot2: representación del PCA

### 2.3. CÓDIGO

El código parte del objeto `txi` obtenido en la cuantificación.

## Definición de los grupos (Obeso1 como referencia)
```r
library(DESeq2)
library(ggplot2)

condicion <- factor(c("Obeso1", "Obeso1", "Obeso2", "Obeso2", "Obeso2"),
                    levels = c("Obeso1", "Obeso2"))
coldata <- data.frame(condicion, row.names = muestras)
```

## Normalización principal (profundidad y longitud efectiva)
```r
dds <- DESeqDataSetFromTximport(txi, colData = coldata, design = ~ condicion)
dds <- estimateSizeFactors(dds)
norm_counts <- counts(dds, normalized = TRUE)
```

## Análisis de sensibilidad (sin corrección por longitud)
```r
dds_sin_longitud <- DESeqDataSetFromMatrix(
  countData = round(txi$counts),
  colData   = coldata,
  design    = ~ condicion
)
dds_sin_longitud <- estimateSizeFactors(dds_sin_longitud)
```

## Análisis exploratorio
```r
# Se usa varianceStabilizingTransformation() porque vst() toma por defecto
# 1000 genes para el ajuste y el panel tiene 37
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
pca_datos <- plotPCA(vsd, intgroup = "condicion", returnData = TRUE)
```

## Exportación
```r
write.csv(norm_counts, "resultados/normalizacion/matriz_normalizada.csv")
saveRDS(dds,              "resultados/normalizacion/dds_para_DE.rds")
saveRDS(dds_sin_longitud, "resultados/normalizacion/dds_sin_longitud.rds")
saveRDS(vsd,              "resultados/normalizacion/vsd_para_heatmap.rds")
```

## 3. RESULTADOS

### 3.1. TAMAÑO DE LAS BIBLIOTECAS

| Muestra | Recuentos totales | Mediana | Media |
|---|---:|---:|---:|
| Abraham | 1256 | 32 | 33,95 |
| Homer | 1256 | 32 | 33,95 |
| Marge | 1264 | 32 | 34,16 |
| Patty | 1256 | 32 | 33,95 |
| Selma | 1264 | 32 | 34,16 |

Las bibliotecas son muy homogéneas, con una diferencia máxima inferior al 1 %.

### 3.2. FACTORES DE NORMALIZACIÓN

Sin corrección por longitud, los factores de tamaño son iguales a 1 en las cinco muestras: no hay diferencias apreciables de profundidad de secuenciación.

Con corrección por longitud efectiva, los genes con mayor variación entre muestras son:

| Gen | Razón máx./mín. del factor de normalización | Razón máx./mín. de la longitud efectiva |
|---|---:|---:|
| KSR2 | 2,63 | 2,63 |
| GIPR | 2,31 | 2,31 |
| LEPR | 2,20 | 2,20 |
| FTO | 2,16 | 2,16 |
| UBR2 | 1,79 | 1,79 |

Ambas razones coinciden, por lo que la variación de los factores en estos genes se explica por la corrección por longitud efectiva, compatible con diferencias en la composición de transcritos entre individuos.

### 3.3. ANÁLISIS DE COMPONENTES PRINCIPALES

- **PC1 (81,3 % de la varianza)** separa claramente las muestras Obeso1 de las Obeso2.
- **PC2 (12,1 % de la varianza)** refleja principalmente variabilidad intragrupo.
- No se observan muestras atípicas evidentes.

<img width="2100" height="1350" alt="PCA" src="https://github.com/user-attachments/assets/52bf633a-475a-4670-bf39-b19f15330852" />
Figura 1. PCA de la expresión de los 37 genes del panel tras transformación estabilizadora de la varianza. Obeso1, n = 2; Obeso2, n = 3.
