# Actividad Grupal: Secuenciación y Ómicas de Próxima Generación
 Comparación Obeso 1 vs. Obeso 2

## 1. Descripción

Este repositorio contiene la descripción de la metodología empleada para el desarrollo de la actividad grupal de la asignatura **Secuenciación y Ómicas de Próxima Generación**, así como los archivos generados durante el análisis.

### 1.1. Objetivo de la actividad

Aplicar un flujo de análisis de datos de RNA-seq para estudiar la expresión génica en un conjunto de muestras simuladas, comparando dos grupos de individuos (Obeso 1 y Obeso 2).

### 1.2. Condiciones e individuos de estudio
  
       Obeso 1.
       AbrahamSimpson    Sobrepeso/Obeso1  80  Masculino
       HomerSimpson	     Sobrepeso/Obeso1  40  Masculino
       
       Obeso 2. 
       MargeSimpson	     Sobrepeso/Obeso2  38  Femenino
       PattyBouvier	     Sobrepeso/Obeso2  40  Femenino
       SelmaBouvier	     Sobrepeso/Obeso2  40  Femenino
   
## 2. Contenido del repositorio

La información del trabajo se presenta de forma visual y resumida en un **póster**, disponible en la carpeta `Documentación`, junto con una versión ampliada en forma de memoria de la actividad y el reparto de tareas entre las integrantes del grupo (Hoja de Control).

Las pautas de análisis seguidas y los informes generados se organizan en las siguientes carpetas:

1. **QC:** ánalisis y resultados del control de calidad de las secuencias de partida mediante FastQC y MultiQC

2. **Mapeo y cuantificación de las lecturas:** pseudoalineamiento con el genoma de referencia y cuantificación de las lecuturas organizadas por genes mediante Salmon 2.13.0

3. **Emparejamiento y cuantificación:** diagnóstico y sincronización de las lecturas paired-end mediante seqkit, cuantificación con Salmon 2.13.0 y agregación de los recuentos a nivel de gen mediante tximport. Incluye la comparación entre las cuantificaciones single-end y paired-end.

4. **Normalización:** evaluación y normalización de los recuentos mediante DESeq2, considerando la profundidad de secuenciación y la longitud efectiva de los genes. Incluye el análisis exploratorio mediante PCA y los archivos necesarios para los posteriores análisis de expresión diferencial, visualización y enriquecimiento.

5. **Expresión diferencial:** análisis estadístico de la expresión génica mediante DESeq2 y edgeR, utilizando dos matrices de recuentos obtenidas con diferentes herramientas. Incluye la comparación de los resultados obtenidos mediante ambos métodos

6. **Visualización (Volcano plots):** representación gráfica de los resultados de expresión diferencial mediante EnhancedVolcano y ggplot2, permitiendo identificar los genes sobreexpresados, infraexpresados y no significativos

## 3. Autores

**Grupo 20**

- Amaia Astrain López
- Amanda Reyes Herrera
- Ana Belén Liébena Vilches
- Ana Martín Sánchez
