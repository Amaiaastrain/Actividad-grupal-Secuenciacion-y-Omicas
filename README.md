# Actividad-grupal-Secuenciacion-y-Omicas
Actividad secuenciacion y omicas Grupo 20 Comparación obeso 1 y obeso 2

DESCRIPCIÓN:

 
 0. ÍNDICE:
   1. Descripción 
   2. Análisis de calidad y alineamiento de lecturas RNA-seq.
   3. Cuantificación de niveles de expresión génica y normalización de los datos.
   4. Identificación de genes diferencialmente expresados entre grupos de individuos.
   5. Interpretación de perfiles de expresión en función del fenotipo o condición.
   6. Representación los resultados en un póster científico.

 1. DESCRIPCIÓN

   Este docuemnto resume las actividades llevadas a cabo por el grupo 20 en el desarrollo de la actividad grupal de la asignatura secuenciación y ómicas.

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
      
2. ANÁLISIS DE CALIDAD Y ALINEAMIENTO DE LECTURAS DE RNA-SEQ

  2.1. ANÁLISIS DE CALIDAD:

       Los datos crudos pueden contener errores, contaminaciones o lecturas de baja calidad, sin embargo, para el análisis de control de calidad hay que tener en cuenta de que los archivos FastQ de partida son lecturas simuladas in silico a partir de genes relacionados con la obesidad, simulando diferentes condiciones. 
       Por ello las secuencias son de alta calidad aunque pueden contener errores. La alta calidad de las secuencias puede no requerir de filtrados.  
       
       A continuación se describen las herramientas empleadas: 
       
       **FastQC y MultiQC** 
       Se establece un umbral de Q>= 30
       i) Control de calidad por base
       ii) Calidad por secuencia
       iii) Distribución de complementariedad
       iv) Contenido de adaptadores (primers, cebadores)

      Se ha ejecutado desde conda empleando el siguiente código:
       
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
        
       4. Inerpretación:
       El control de calidad se realizó con FastQC y MultiQC. 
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
       
  
       Se decide no aplicar filtrado.

  2.2. MAPEO/ALINEAMIENTO:

     Se realiza un pseudoalineamiento con Salmon. A continuación se muestra el código empleado:

     ## Creación del entorno
     ```bash
     conda create -n align -c conda-forge -c bioconda salmon star samtools subread
     conda activate align
     salmon --version   # Versión empleada: salmon 2.13.0
      ```
     ## Indexar genoma de referencia (archivo Referencia.fasta)
     ```bash
     salmon index -t Referencia.fasta -i salmon_index # indexed 679 references (k=31, m=19)
     ```
     ## Mapeo:
     ```bash
     # Porcentaje de lectura
     grep -H "percent_mapped" salmon_out/*/aux_info/meta_info.json # Porcentaje de lecturas
     # salmon_out/Abraham/aux_info/meta_info.json:  "percent_mapped": 99.35606060606061,
     # salmon_out/Homer/aux_info/meta_info.json:  "percent_mapped": 99.77272727272727,
     # salmon_out/Marge/aux_info/meta_info.json:  "percent_mapped": 99.73880597014926,
     # salmon_out/Patty/aux_info/meta_info.json:  "percent_mapped": 99.81231231231232,
     # salmon_out/Selma/aux_info/meta_info.json:  "percent_mapped": 99.85074626865672,  
     ```
     
     # Generación de la matriz de cuantificación
     ```bash
     echo -e "gene\tAbraham\tHomer\tMarge\tPatty\tSelma" > matriz_recuentos.tsv
     awk -F'\t' 'FILENAME=="tx2gene.tsv"{g[$1]=$2; genes[$2]=1; next} FNR==1{n++; next} {c[g[$1],n]+=$5} END{for(x in genes) {printf "%s",x; for(i=1;i<=5;i++) printf "\t%.0f", c[x,i]; printf "\n"}}' tx2gene.tsv salmon_out/Abraham/quant.sf salmon_out/Homer/quant.sf salmon_out/Marge/quant.sf salmon_out/Patty/quant.sf salmon_out/Selma/quant.sf | sort >> matriz_recuentos.tsv
     ```
      
     ## Interpretación de los resultados: matriz de cuantificaci´n 
     cat matriz_recuentos.tsv
     gene    Abraham Homer   Marge   Patty   Selma
     ADCY3   64      64      64      64      63
     AGRP    64      64      62      63      64
     ANKRD27 64      63      64      64      64
     ANO4    63      64      64      63      64
     BDNF    64      64      64      64      64
     BLTP1   64      64      64      64      64
     CADM1   64      64      64      64      64
     CADM2   64      64      64      64      64
     CALCR   63      64      64      64      64
     CNR1    96      96      96      96      94
     CREBRF  64      64      64      64      64
     DPP9    64      64      64      64      64
     FTO     64      64      112     112     112
     GIPR    63      64      64      64      64
     GPR151  90      95      96      96      96
     GPR75   64      64      62      64      64
     KIAA0586        64      64      64      64      64
     KSR2    96      95      96      96      96
     LEP     64      64      64      64      64
     LEPR    111     112     32      16      32
     MC4R    16      16      109     111     112
     MRAP2   64      64      64      64      63
     NRP1    63      64      64      63      64
     NRP2    64      64      64      64      64
     NTRK2   64      64      64      64      64
     PCSK1   110     110     64      64      64
     PDE3B   64      64      64      63      64
     PHIP    64      64      64      64      64
     POMC    109     111     64      64      64
     PPARG   63      64      64      64      64
     ROBO1   64      64      64      64      64
     SH2B1   112     112     64      64      64
     SIM1    64      64      112     112     112
     SPARC   64      64      64      64      64
     TMEM18  64      64      64      64      64
     UBR2    96      96      168     168     168
     UHMK1   64      64      64      64      64
          
          
