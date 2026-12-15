CONTROL DE CALIDAD: METODOLOGÍA EMPLEADA Y RESULTADOS

1. DESCRIPCIÓN:
   
   Este archivo contiene la descripción de la metodología empleada en controles de calidad así como los resultados obtenidos.

2. ANÁLISIS DE CALIDAD:

   Los datos crudos pueden contener errores, contaminaciones o lecturas de baja calidad, sin embargo, para el análisis de control de calidad hay que tener en cuenta de que los archivos FastQ de partida son lecturas simuladas in silico a partir de genes relacionados con la obesidad, simulando diferentes condiciones. 
   Por ello las secuencias son de alta calidad aunque pueden contener errores.
   La alta calidad de las secuencias puede no requerir de filtrados.

   2.1. PARÁMETOS ANALIZADOS: 

     Se establece un umbral de Q>= 30
     i) Control de calidad por base
     ii) Calidad por secuencia
     iii) Distribución de complementariedad
     iv) Contenido de adaptadores (primers, cebadores)
  
   2.2. HERRAMIENTAS EMPLEADAS:
  
     A continuación se describen las herramientas empleadas: 
     
     FastQC y MultiQC

   2.3. CÓDIGO: 
         
   ## Creación del entorno de control de calidad (qc): fastqc multiqc fastp
   ```bash
   conda create -n qc -c conda-forge -c bioconda fastqc multiqc fastp
   conda activate qc 
   ```
   ## Creación directorio de trabajo:
   ```bash
    mkdir -p ~/actividad_grupal # En ese directorio se guardan las secuencias fastqc
   cd ~/actividad_grupal # Copiar las secuencias fastaqc
   ls # Verificar el contenido del directorio
   # AbrahamSimpson-FTO_R1.fastq   HomerSimpson-GIPR_R2.fastq  PattyBouvier-FTO_R1.fastq  SelmaBouvier-FTO_R2.fastq
   # AbrahamSimpson-GIPR_R2.fastq  MargeSimpson-FTO_R1.fastq   PattyBouvier-FTO_R2.fastq
   # HomerSimpson-FTO_R1.fastq     MargeSimpson-FTO_R2.fastq   SelmaBouvier-FTO_R1.fastq
   ```
   
   ## Ejecución de control de calidad
   ```bash
    mkdir -p Quality/Raw # Creación carpeta de resultados
    fastqc *.fastq --outdir Quality/Raw/ # Ejecución de QC con FastQC
    multiqc Quality/Raw -o Quality/Raw # Ejecución QC con MultiQC
    ```
    
   2.4.  INTERPRETACIÓN DE RESULTADOS:  

     La ejecución de FastQC y MultiQC generan una serie de informes en formato HTML que permiten interpretar de manera visual los resultados.     
     Resultados FastQC:
     - Cada secuencia tienen una longitud de 151 pb y se han realizado entorno a 1320 lecturas/secuencia.
     - Calidad por base superior a Q35
     - Calidad por secuencia superior a Q35
     - Contenido GC: las graficas muestran una campana de gauss que se adapta a la linea de lo esperado. los picos se deben al bajo numero de lecturas 
     - Número de adaptadores: muy limitado (0-2%)
     
     Resultados MultiQC:
     - Las secuencias tienen una longitud de 151 pb
     - Calidad por base: en todos los casos supera Q35, por lo que supera el umbral de calidad establecido (Q30)
     - Número de adaptadores: muy limitado, inferior al 2%.
     - Contenido GC: la gráfica muestra una campana de gauss centrada entorno a 42%. que la gráfica presente picos se debe al bajo número de muestras analizadas
       
   Los resultados porporcionados por ambas herramientas indican una calidad elevada para las secuencias analizadas.
   Los archivos FastQ de partida son lecturas simuladas in silico, y es por ello que la calidad inicial es optima y no requiere filtrar las secuencias.  
       
