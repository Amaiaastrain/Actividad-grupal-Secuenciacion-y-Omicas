MAPEO/ALINEAMIENTO Y CUANTIFICACIÓN:

1. DESCRIPCIÓN

   Este repositorio contiene la información asociada al mapeo y cuantificación de las secuencias.
   Se describe el código empleado y la matriz resultante en la que se muestran para cada individuo el número de observaciones de cada gen.
   
2. MAPEO Y CUANTIFICACIÓN 

   Se realiza un pseudoalineamiento con Salmon 2.13.0. A continuación se muestra el código empleado:

   ## Creación del entorno
     ```bash
     conda create -n align -c conda-forge -c bioconda salmon star samtools subread
     conda activate align
     salmon --version   # Versión empleada: salmon 2.13.0
     ```
     
     ## Indexar transcriptoma de referencia (archivo Referencia.fasta)
     ```bash
     salmon index -t Referencia.fasta -i salmon_index # indexed 679 references (k=31, m=19)
     ```
     
     ## Mapeo:
     ```bash
     # Tabla transcrito-gen: para organziar las lecturas por genes 
      grep ">" Referencia.fasta | sed 's/>//' | awk '{print $1"\t"$2}' > tx2gene.tsv
     
     # Cuantificación:
     
     mkdir -p salmon_out
      for p in Abraham Homer Marge Patty Selma; do
      r1=$(ls ${p}*_R1.fastq); r2=$(ls ${p}*_R2.fastq)
      salmon quant -i salmon_index -l A -r $r1 $r2 -p 4 --validateMappings -o salmon_out/$p
      done
     
     # Porcentaje de lectura
     grep -H "percent_mapped" salmon_out/*/aux_info/meta_info.json 
     # salmon_out/Abraham/aux_info/meta_info.json:  "percent_mapped": 99.35606060606061,
     # salmon_out/Homer/aux_info/meta_info.json:  "percent_mapped": 99.77272727272727,
     # salmon_out/Marge/aux_info/meta_info.json:  "percent_mapped": 99.73880597014926,
     # salmon_out/Patty/aux_info/meta_info.json:  "percent_mapped": 99.81231231231232,
     # salmon_out/Selma/aux_info/meta_info.json:  "percent_mapped": 99.85074626865672,  
     ```
     
     ## Generación de la matriz de cuantificación
     ```bash
     echo -e "gene\tAbraham\tHomer\tMarge\tPatty\tSelma" > matriz_recuentos.tsv
     awk -F'\t' 'FILENAME=="tx2gene.tsv"{g[$1]=$2; genes[$2]=1; next} FNR==1{n++; next} {c[g[$1],n]+=$5} END{for(x in genes) {printf "%s",x; for(i=1;i<=5;i++) printf "\t%.0f", c[x,i]; printf "\n"}}' tx2gene.tsv salmon_out/Abraham/quant.sf salmon_out/Homer/quant.sf salmon_out/Marge/quant.sf salmon_out/Patty/quant.sf salmon_out/Selma/quant.sf | sort >> matriz_recuentos.tsv
     cat matriz_recuentos.tsv
     ```
3. RESULTADOS:
   3.1. MATRIZ
                    ## OBESO 1 ##   ###### OBESO 2 #####
           # gene    Abraham Homer  Marge   Patty   Selma
         
          # ADCY3   64      64      64      64      63   
          # AGRP    64      64      62      63      64
          # ANKRD27 64      63      64      64      64
          # ANO4    63      64      64      63      64
          # BDNF    64      64      64      64      64
          # BLTP1   64      64      64      64      64
          # CADM1   64      64      64      64      64
          # CADM2   64      64      64      64      64
          # CALCR   63      64      64      64      64
          # CNR1    96      96      96      96      94
          # CREBRF  64      64      64      64      64
          # DPP9    64      64      64      64      64
          # FTO     64      64      112     112     112  # Obeso 2+
          # GIPR    63      64      64      64      64
          # GPR151  90      95      96      96      96
          # GPR75   64      64      62      64      64
          # KIAA0586 64      64      64      64      64
          # KSR2    96      95      96      96      96
          # LEP     64      64      64      64      64
          # LEPR    111     112     32      16      32  # Obeso 2-
          # MC4R    16      16      109     111     112 # Obeso 2+
          # MRAP2   64      64      64      64      63
          # NRP1    63      64      64      63      64
          # NRP2    64      64      64      64      64
          # NTRK2   64      64      64      64      64
          # PCSK1   110     110     64      64      64 # Obeso 2-
          # PDE3B   64      64      64      63      64
          # PHIP    64      64      64      64      64
          # POMC    109     111     64      64      64 # Obeso 2- 
          # PPARG   63      64      64      64      64
          # ROBO1   64      64      64      64      64
          # SH2B1   112     112     64      64      64 # Obeso 2-
          # SIM1    64      64      112     112     112 # Obeso 2+
          # SPARC   64      64      64      64      64
          # TMEM18  64      64      64      64      64
          # UBR2    96      96      168     168     168  # Obeso 2+
          # UHMK1   64      64      64      64      64

  3.2. IDENTIFICACIÓN DE GENES DISTINTIVOS:
  A contniación se muestra un análsis preeliminar, al que todavía no se le han aplicado métodos estadísticos.
  Este análisis simplemente se utiliza para identificar los genes con mayor diferencia en cuanto a lecturas:
  
    FTO     64      64      112     112     112  # Obeso 2 x1.75 (más expresión) 
    LEPR    111     112     32      16      32  # Obeso 2 x0.23 (menos expresión)
    MC4R    16      16      109     111     112 # Obeso 2 x6.91 (más expresión)
    PCSK1   110     110     64      64      64 # Obeso 2 x0.58 (menos expresíon)
    POMC    109     111     64      64      64 # Obeso 2 x0.58 (menos expresíon)
    SH2B1   112     112     64      64      64 # Obeso 2 x0.57 (menos expresíon)
    SIM1    64      64      112     112     112 # Obeso 2 x1.75 (más expresión) 
    UBR2    96      96      168     168     168  # Obeso 2 x1.75 (más expresión) 
