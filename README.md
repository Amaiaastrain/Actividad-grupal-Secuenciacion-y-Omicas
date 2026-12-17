# Actividad Grupal Secuenciacion y Ómicas de Próxima Generación
## Grupo 20: Comparación Obeso 1 y Obeso 2

1. DESCRIPCIÓN:
 
 Este repositorio contiene la descripción de la metodología empleada para el desarrollo de la actividad grupal de la asignatura Secuenciación y Ómicas de Próxima Generación, así como los archivos generados durante el análisis. 
 
 1.1. Integrantes:
       
       Amaia Astrain López
       Amanda Reyes Herrera
       Ana Belén Liébena Vilches
       Ana Martín Sánchez 
       
  1.2. Condiciones e individuos de estudio:
  
       Obeso 1.
       AbrahamSimpson	Sobrepeso/Obeso1	80	Masculino
       HomerSimpson	Sobrepeso/Obeso1	40	Masculino
       
       Obeso 2. 
       MargeSimpson	Sobrepeso/Obeso2	38	Femenino
       PattyBouvier	Sobrepeso/Obeso2	40	Femenino
       SelmaBouvier	Sobrepeso/Obeso2	40	Femenino
 
 2. OBJETIVO: 

  El objetivo del presente repositorio es recopilar las pautas de análisis seguidas y los informes generados.
  La información contenida se representa de forma visual y resumida en formato poster, el cual se podrá encontrar en la carpeta ´´Documentación´´ junto a una versión ampliada como memoria de la actividad y el reparto de tareas entre las integrantes (Hoja de Control).
   
 3. CONTENIDO:
    
  La información se organiza en las siguientes carpetas:
  - QC: ánalisis y resultados del control de calidad de las secuencias de partida mediante FastQC y MultiQC
  - Mapeo y cuantificación de las lecturas: pseudoalineamiento con el genoma de referencia y cuantificación de las lecuturas organizadas por genes mediante Salmon 2.13.0
  - Emparejamiento y cuantificación: diagnóstico y sincronización de las lecturas paired-end mediante seqkit, cuantificación con Salmon 2.13.0 y agregación de los recuentos a nivel de gen mediante tximport. Incluye la comparación entre las cuantificaciones single-end y paired-end.
  - Normalización: evaluación y normalización de los recuentos mediante DESeq2, considerando la profundidad de secuenciación y la longitud efectiva de los genes. Incluye el análisis exploratorio mediante PCA y los archivos necesarios para los posteriores análisis de expresión diferencial, visualización y enriquecimiento.
  - Expresión diferencial: análisis estadístico de la expresión génica mediante DESeq2 y edgeR, utilizando dos matrices de recuentos obtenidas con diferentes herramientas. Incluye la comparación de los resultados obtenidos mediante ambos métodos
  - Visualización (Volcano plots): representación gráfica de los resultados de expresión diferencial mediante EnhancedVolcano y ggplot2, permitiendo identificar los genes sobreexpresados, infraexpresados y no significativos

      


  
          
