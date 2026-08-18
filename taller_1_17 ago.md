# # Taller 1: Evolución y Conservación de Dominios Funcionales en la Serina Racemasa Humana (SRR)
*Autores:
- *Jose Luis Buitrago Castaño - Github: JoseLBC97*
- *Estefany Castillo Betancur - Github:EstefyCastillo*

---

## Resumen
En este estudio se evaluó la conservación evolutiva de los dominios funcionales de la proteína Serina Racemasa (SRR). Mediante el uso de herramientas bioinformáticas de consola (`ncbi-datasets`, `seqkit`, `mafft`, `trimal`), se descargaron secuencias ortólogas, se realizó un alineamiento múltiple y se analizó la variabilidad de la secuencia en 25 especies diferentes. Los resultados confirman la alta conservación de los dominios responsables de la actividad enzimática a lo largo de la escala evolutiva.

---

## Introducción

En el artículo el gen de interés es la serina racemasa humana (SR) es una proteína encargada de convertir la L-Serina en D-Serina, modulando señales moleculares neuronales. La D-serina es un co-agonista del receptor NMDA (NMDAR), el cual permite el paso de sodio y calcio, un mecanismo fundamental para el aprendizaje, la memoria y la plasticidad sináptica[incuir cita]. La SR tiene un papel dual en el cual se encarga tanto de la producción de D-Serina (racemación) como de piruvato ($\beta$-eliminación).

El mecanismo por el cual la SR cataliza tanto la racemación como la eliminación, se describe de la siguiente manera según el artículo citado.
![Figura1](/imagenes/https___www.frontiersin.org_files_Articles_435803_xml-images_fmolb-06-00008-g0002.webp)

El mecanismo por el cual la SR cataliza ambas reacciones depende de dominios funcionales y aminoácidos clave que se encuentran conservados. Estos dominios son vitales ya que se relacionan con los sitios de unión a cationes (siendo el Mn el catión que produce el mayor aumento en la actividad catalítica), el sitio de unión al ATP y el sitio de unión a la Serina. La hipótesis central de este análisis es que el sitio de unión al ATP (típicamente caracterizado por bucles ricos en glicina) se mantiene estrictamente conservado en los ortólogos de la proteína.[^1]

---

## Metodología

## Selección del artículo

**Human Serine Racemase: Key Residues/Active Site Motifs and Their Relation to Enzyme Function**
doi: https://doi.org/10.3389/fmolb.2019.00008.

## Flujo de trabajo bioinformático

El flujo de trabajo bioinformático empleado se describe en el siguiente diagrama:


```mermaid
graph TD
    A["1. Obtención de Ortólogos"] --> B["2. Filtrado de Isoformas"]
    B --> C["3. Extracción de Secuencias(Seqkit)"]
    C --> D["4. Generación de Metadatos(Dataformat TSV)"]
    C --> E["5. Reconstrucción Filogenética(Standard FastTree ETE3)"]
    E --> F["6. Exploración y Análisis(Árbol filogenético)"]
    F --> G["7. Publicación y Respaldos(Repositorio GitHub)"]
    D --> G
```

## Descargar e instalar los datasets del NCBI

```bash
conda install -c conda-forge ncbi-datasets-cli
```
```bash
conda install -c bioconda seqkit
``` 

## Obtención de la información

Para iniciar el análisis evolutivo, se descargaron las secuencias ortólogas del gen de interés (SRR - Serina Racemasa) tomando como referencia la especie Homo sapiens, empleando la herramienta ncbi-datasets:

```bash
datasets download gene symbol SRR --taxon "Homo sapiens" --ortholog all
```
```bash
unzip ncbi_dataset.zip
```
A partir del archivo proteico obtenido (protein.faa), se realizó un conteo inicial para determinar el universo total de ortólogos disponibles:

```bash
grep -c "^>" ncbi_dataset/data/protein.faa
```
Este comando arrojó un total de 1,899 secuencias. Dado que trabajar con la totalidad del set de datos excede los requerimientos del ejercicio práctico, se procedió a seleccionar una porción representativa de 25 secuencias que permitiera evaluar la variabilidad entre distintas especies. El procedimiento se realizó en las siguientes fases:  
MD
1. Extracción de la secuencia de referencia: Se aisló el identificador correspondiente a *Homo sapiens* para asegurarlo como la secuencia base del análisis:

```bash
 grep "^>" ncbi_dataset/data/protein.faa | grep -i "Homo sapiens" | head -n 1 | cut -d ' ' -f1 | tr -d '>' > ids_25.txt
```
2. Depuración de isoformas y selección de especies únicas: Inicialmente, un muestreo de las primeras 25 secuencias demostró la presencia de múltiples isoformas para una misma especie. Para corregir este sesgo y asegurar una diversidad taxonómica real, se implementó un filtro mediante expresiones regulares y comandos de consola (awk) para retener estrictamente una única secuencia proteica por especie:

```bash
grep "^>" ncbi_dataset/data/protein.faa | grep -v -i "Homo sapiens" | awk -F'[' '{print $2}' | awk -F']' '{print $1}' | awk '!seen[$0]++' | head -n 24 | while read -r org; do
    grep "^>" ncbi_dataset/data/protein.faa | grep -F "[$org]" | head -n 1 | cut -d ' ' -f1 | tr -d '>'
done >> ids_25.txt
```
3. Recuperación y verificación del conjunto de datos: Utilizando la herramienta seqkit, se filtraron y extrajeron las secuencias completas correspondientes a los identificadores seleccionados en un nuevo archivo en formato FASTA (srr_25_especies.faa):

```bash
seqkit grep -f ids_25.txt ncbi_dataset/data/protein.faa > srr_25_especies.faa
```
Se comprobó la integridad del archivo resultante confirmando el número exacto de secuencias mediante:

```bash
grep -c "^>" srr_25_especies.faa 
```
Finalmente, para asociar cada identificador con su respectiva taxonomía y metadatos, se generó una tabla tabulada (especies_25.tsv) con los nombres de las especies y los IDs de los genes correspondientes mediante dataformat:

```bash
datasets summary gene accession --inputfile ids_25.txt --as-json-lines | dataformat tsv gene --fields tax-name,gene-id,symbol > especies_25.tsv
```

## Ejecución comparativa de múltiples algoritmos de alineamiento con ETE3
Para poder trabajar con ete3 se debe primero crear un ambiente e instalar allí todos los paquetes necesarios para realizar el análisis de la siguiente manera:
```bash
conda env remove -n ete3

sudo apt install python3-pip
```

```bash
conda create -n ete3 python=3.6

conda activate ete3

pip install ete3

conda install -c etetoolkit ete3 ete_toolchain

ete3 build check

pip install nbconvert

```

Se realizó el flujo de trabajo con **standard_fasttree** que es un  flujo de trabajo predefinido (workflow/model) diseñado para automatizar el alineamiento de secuencias y la inferencia filogenética rápida.

Esta funciona con los siguientes pasos:

| Paso | Herramienta utilizada | Función |
| :--- | :--- | :--- |
| **1. Alineamiento múltiple (MSA)** | **ClustalO** / **MAFFT** | Alinea las secuencias de entrada (aminoácidos o nucleótidos). |
| **2. Limpieza del alineamiento** | **Trimal** | Remueve columnas ambiguas o regiones con demasiados *gaps*. |
| **3. Inferencia del árbol** | **FastTree** | Reconstruye el árbol filogenético usando máxima verosimilitud aproximada. |

Solo se requieren tres parámetros:

Utiliza -a para proporcionar un archivo de secuencia de aminoácidos (o -n para nucleótidos)
- -o para definir el directorio de salida (no debe existir; de lo contrario, serán necesarias las opciones --resume o --clearall)  
- -w para establecer el nombre del flujo de trabajo que se va a ejecutar. Para este ejemplo utilizaremos el flujo de trabajo standard_fasttree.

Ver resultados en el archivo test.ipynb

## Publicación y respaldos a Github
Para realizar esto desde la terminal se
```bash
git config --global user.name "JoseLBC97"
```
Nos dirigimos a la carpeta que contiene los archivos que necesitamos subir e inicializamos git desde esa carpeta
```bash
git init
```
Luego agregamos todos los archivos que allí se contienen
```bash
git add .
```
Guardamos el archivo y realizamos el primer commit
```bash
git commit -m "Entrega taller 1 se suben archivo .md con introducción, descripciòn, metodologìa, flujo, conclusiones y un archivo .ipynb con el desarrollo del análisis filogenético en ete3 subido el 2026-08-16"
```
Luego designamos la rama principal main y conectamos la carpeta local con el repositorio en github
```bash
git branch -M main
git remote add origin https://github.com/JoseLBC97/Taller__BS.git
```
Finalmente se suben los archivos a github
```bash
git push -u origin main
```
---

## Resultados

La ejecución del pipeline filogenético y de alineamiento en ETE3 permitió integrar la reconstrucción topológica con la visualización directa de las secuencias proteicas ortólogas de la Serina Racemasa (`SRR`). A partir de la inspección del alineamiento múltiple de secuencias (MSA) acoplado al árbol filogenético, se destacan los siguientes hallazgos:

* **Bloques de alta conservación estructural:** Se identifican extensas regiones a lo largo de las secuencias con una alta densidad de color y uniformidad en las columnas, lo que denota una estricta conservación de residuos de aminoácidos esenciales. Estas zonas corresponden a los dominios funcionales críticos y sitios activos de la enzima compartidos por las 25 especies.
* **Presencia de regiones variables e *Indels*:** Se aprecian tramos específicos caracterizados por la presencia de *gaps* (espacios discontinuos) y variaciones en la alineación, ubicados principalmente en las regiones terminales o en asas conectoras de la proteína. Estas diferencias reflejan la divergencia evolutiva en tramos no esenciales para la catálisis básica.
* **Congruencia filogenética:** La visualización conjunta del árbol filogenético y el alineamiento muestra una distribución ordenada de los ortólogos, donde las agrupaciones reflejan la proximidad taxonómica y evolutiva esperada entre los diferentes linajes analizados, validando la calidad del conjunto de datos filtrado mediante `seqkit` y `ncbi-datasets`.

---

## Discusión

El desarrollo de este taller permitió evidenciar el gran potencial de las herramientas bioinformáticas actuales en el manejo de grandes volúmenes de información biológica. A partir de la plataforma *NCBI Datasets*, es posible recopilar y estructurar diferentes tipos de bases de datos ajustadas a los requerimientos específicos de cada investigación, optimizando la obtención de secuencias ortólogas. Del mismo modo, el uso de la herramienta `ETE3` representa un recurso de altísimo valor para los análisis genéticos y evolutivos, ya que automatiza y simplifica procesos complejos, permitiendo a los investigadores optimizar sustancialmente los tiempos en la gestión y el procesamiento de los datos.

A pesar de que el alineamiento múltiple y la reconstrucción filogenética preliminar de los 25 ortólogos de la Serina Racemasa (`SRR`) mostraron una notable consistencia y bloques de conservación asociados a la presión de selección purificadora, es importante señalar que no se completaron etapas más profundas de análisis evolutivo (como el cálculo de modelos de sustitución avanzados o tasas de selección) debido a los tiempos cortos de entrega establecidos para esta práctica. No obstante, esta fase inicial sienta bases sólidas y genera información sumamente valiosa que podría ejecutarse y profundizarse en las siguientes etapas del curso.

Para mejorar el flujo metodológico y aumentar la robustez de los resultados en futuras investigaciones, se recomienda realizar nuevos alineamientos empleando diferentes algoritmos disponibles (tales como distintas variantes de MAFFT, MUSCLE o Clustal Omega). Esto permitiría comparar directamente sus topologías, evaluar métricas de congruencia y verificar de manera cuantitativa si existen similitudes estructurales significativas entre los árboles generados.

---

# Conclusiones sobre el estado filogenético y evolutivo

Basado en la observación del árbol filogenético y el alineamiento múltiple de secuencias, se obtienen las siguientes conclusiones sobre el estado evolutivo del gen Serina Racemasa:

*   **Alta conservación de dominios funcionales por selección purificadora:** El alineamiento múltiple acoplado al árbol filogenético revela la presencia de bloques estructurales densos y continuos (visibles como columnas sólidas de colores congruentes), lo que indica una homología estricta de aminoácidos en todos los ortólogos analizados. Evolutivamente, esto demuestra que el gen ha estado sujeto a una fuerte presión de selección purificadora; es decir, la evolución ha "penalizado" y eliminado las mutaciones en estas regiones debido a que conforman los sitios activos o de unión a cofactores (como el ATP y los cationes) que son indispensables para la viabilidad de la función enzimática.


*   **Divergencia estructural en regiones sin restricción catalítica (presencia de Indels):** A pesar de la estricta conservación en los núcleos funcionales, el mapeo topológico muestra áreas intercaladas con una alta tasa de *gaps*. Esto permite concluir que, mientras el dominio catalítico se mantiene intacto a través de la filogenia, las regiones conectoras o periféricas de la proteína presentan una mayor plasticidad evolutiva. Esta variabilidad refleja la divergencia natural entre los linajes de las especies evaluadas, permitiendo adaptaciones estructurales específicas sin comprometer la actividad neuromoduladora principal de la enzima.


[^1]: Pollegioni L., Piubelli L., Sacchi S., Mayor C. E., & Zambelli V. (2019). *Human Serine Racemase: Key Residues/Active Site Motifs and Their Relation to Enzyme Function*. Frontiers in Molecular Biosciences. DOI: [10.3389/fmolb.2019.00008](https://doi.org/10.3389/fmolb.2019.00008)