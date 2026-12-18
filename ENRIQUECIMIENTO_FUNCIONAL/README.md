## ENRIQUECIMIENTO FUNCIONAL
# 1. DESCRIPCIÓN.
El enriquecimiento funcional permite identificar los procesos biológicos en los que participan los genes seleccionados y conocer qué funciones pueden estar relacionadas con ellos.
# 2. CONTENIDO.
Para realizar el análisis se utilizan matrices distintas. Por un lado, los resultantes de la expresión diferencial que son los genes *MC4R*, *FTO*, *UBR2* y *LEPR*. Por otro lado, los ocho genes que presentan diferencias de expresión significativas según el criterio de padj < 0.05.
En ambos casos, los genes se convierten de sus nombres habituales (SYMBOL) a identificadores Entrez, necesarios para realizar el análisis con la base de datos org.Hs.eg.db.
Además, se revisa la anotación del gen *KIAA1109* y se actualiza su nombre a *BLTP1* para facilitar su identificación.
# 3. ANÁLISIS DE ENRIQUECIMIENTO.
El análisis de enriquecimiento se realiza mediante la función ‘enrichGO’ del paquete clusterProfiler, utilizando la base de datos Gene Ontology (GO).
Se selecciona la categoría Biological Process (BP), que va a permitir estudiar los procesos biológicos en los que participan los genes sometidos a análisis.
Asimismo, como universo de referencia se emplea el conjunto completo de genes, para así poder comparar los genes de interés con el resto de genes del estudio.
# 4. RESULTADOS.
Por último, se muestran los resultados obtenidos del análisis de enriquecimiento funcional para los dos conjuntos de genes estudiados.

<img width="862" height="520" alt="image" src="https://github.com/user-attachments/assets/51d4d040-b9a2-46c9-a24e-91fa7bff8bf6" />

*Figura 1. Enriquecimiento funcional para los genes que presentan diferencias de expresión significativa según el criterio padj <0.05, donde cada punto representa un proceso biológico, el tamaño indica el número de genes asociados y el color el valor de p*

<img width="862" height="520" alt="image" src="https://github.com/user-attachments/assets/42b9f70b-2e18-4486-b20d-9777c06636d3" />

*Figura 2. Enriquecimiento funcional para los genes resultantes de la expresión diferencial, donde cada punto representa un proceso biológico, el tamaño indica el número de genes asociados y el color el valor de p.*
