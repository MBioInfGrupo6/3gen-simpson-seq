# 3gen-Simpson-Seq · Grupo 6 · Obeso 1 frente a Normopeso

**Dos métodos, nueve genes, un corte: MC4R en la familia Simpson**

Actividad 2 de *Secuenciación y Ómicas de Próxima Generación* (Máster Universitario en Bioinformática, UNIR).
Análisis de expresión diferencial por RNA-seq entre **Obeso 1** (Abraham y Homer Simpson) y **Normopeso** (Bart, Lisa y Maggie Simpson) en un panel de 37 genes asociados a obesidad.

> **Premisa:** los FASTQ son ficticios, generados *in silico*. Las secuencias de los genes son reales (RefSeq); los individuos y sus niveles de expresión los fijó el simulador.

Integrantes: Karla Navarro, Kevin Paz, Laura Pérez, María F. Chevalier, Ruberth Rivera, Claudia Gutiérrez.

Repositorio: https://github.com/MBioInfGrupo6/3gen-simpson-seq · Historial de Galaxy: https://usegalaxy.eu/u/claudiamgutierrezv/h/grupo6-3gen-simpson-seq

## Resultado

DESeq2 y edgeR identifican los **mismos 9 genes** diferencialmente expresados (padj < 0,05), todos del circuito hipotalámico del apetito: suben **LEPR, SH2B1, POMC y PCSK1** y bajan **MC4R, LEP, BDNF, NTRK2 y CADM2**. **LEPR y MC4R** se mantienen en las 5 variantes de análisis probadas.

## Diagrama de flujo

Cada caja es uno de los 8 pasos del flujo del analisis RNA seq.

```mermaid
flowchart TD
    P1["<b>Paso 1 · Datos proporcionados y control de calidad</b><br/>RStudio: reparar pares (ShortRead)<br/>Galaxy: FastQC, fastp, MultiQC"]
    P2["<b>Paso 2 · Mapeo y cuantificación</b><br/>Galaxy: Salmon y kallisto<br/>tximport: suma de transcritos por gen"]
    P3["<b>Paso 3 · Normalización</b><br/>RStudio: median-of-ratios (DESeq2) y TMM (edgeR)"]
    P4["<b>Paso 4 · Análisis de expresión diferencial por dos vías</b><br/>RStudio: DESeq2 y edgeR · 9 genes en común"]
    P5["<b>Paso 5 · Visualización</b><br/>tabla por persona y gen, volcano, ruta"]
    P6["<b>Paso 6 · Interpretación biológica</b><br/>GeneCards, OMIM y PubMed"]
    P7["<b>Paso 7 · Síntesis en póster y código en GitHub</b><br/>plantilla oficial, README y QR"]
    P8["<b>Paso 8 · Enriquecimiento funcional y rutas (opcional)</b><br/>Reactome y STRING"]
    R[("Referencia.fasta<br/>706 transcritos RefSeq")] --> P2
    T[("Transcrito_a_Gen.tsv")] --> P2
    P1 --> P2 --> P3 --> P4 --> P5 --> P6 --> P7
    P4 -.-> P8 -.-> P6
```

## Pasos, dónde se hacen y qué sale

| Paso | Dónde | Script o herramienta | Salida principal |
| --- | --- | --- | --- |
| Paso 1 · Datos proporcionados y control de calidad | RStudio y Galaxy | `scripts/01_calidad_en_R.R` (ShortRead); FastQC, fastp y MultiQC en Galaxy | `data/repaired/`, `results/qc_R/`, informe MultiQC |
| Paso 2 · Mapeo y cuantificación | Galaxy | Salmon quant y Kallisto quant | `results/salmon/<persona>/quant.sf`, `results/kallisto/<persona>/abundance.tsv` |
| Paso 3 · Normalización | RStudio | `scripts/02_expresion_diferencial.R` (tximport, DESeq2, edgeR) | `results/conteos_normalizados_DESeq2.csv` |
| Paso 4 · Análisis de expresión diferencial por dos vías | RStudio | `scripts/02_expresion_diferencial.R` (basado en `Tema6._RNA-seq.R`) | `results/comparativa_DESeq2_edgeR.csv`, `results/sensibilidad_variantes.csv` |
| Paso 5 · Visualización | RStudio | `scripts/04_figuras.R` (R base) | `figures/` (3 figuras del póster y 1 suplementaria) |
| Paso 6 · Interpretación biológica | Web | GeneCards, OMIM, PubMed | Tabla gen a gen (en este README) |
| Paso 7 · Síntesis en póster y código en GitHub | PowerPoint y GitHub | plantilla oficial, editada a mano con las figuras de `figures/` | `poster/Poster_Grupo6_3gen-Simpson-Seq.pptx` y `.pdf` |
| Paso 8 · Enriquecimiento funcional y rutas (opcional) | RStudio (con internet) | `scripts/03_enriquecimiento_red.R`: Reactome (archivo GMT oficial) y STRING | `results/reactome_*.csv`, `results/string_red_DEG.csv` |

Versiones usadas por el grupo: R 4.6.2 con ShortRead 1.70.0, tximport 1.40.0, DESeq2 1.52.0 y edgeR 4.10.7 (`results/sessionInfo.txt`); en Galaxy, Salmon 1.10.3, kallisto 0.48.0 y MultiQC 1.35 (detalle de cada herramienta en el historial de Galaxy).

## Cómo reproducirlo (Windows: RStudio → Galaxy → RStudio)

**Historial de Galaxy con todos los pasos ejecutados por el grupo** (FastQC, fastp, MultiQC, Salmon y kallisto, con versiones y parámetros): https://usegalaxy.eu/u/claudiamgutierrezv/h/grupo6-3gen-simpson-seq

1. **RStudio:** instalar los paquetes una vez, fijar la carpeta del repositorio y reparar los pares:
   ```r
   if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")
   BiocManager::install(c("ShortRead", "tximport", "DESeq2", "edgeR"))
   setwd("C:/Users/<tu_usuario>/Downloads/3gen-simpson-seq")
   source("scripts/01_calidad_en_R.R")
   ```
2. **Galaxy (usegalaxy.eu):** subir los 10 FASTQ de `data/repaired/` y `ref/Referencia.fasta`; ejecutar FastQC, fastp (calidad mínima 20, longitud mínima 50), MultiQC, Salmon quant y Kallisto quant (referencia desde el historial, lecturas pareadas).
3. **Descargar** el `quant.sf` de cada persona en `results/salmon/<persona>/` y la tabla *abundance* de kallisto como `results/kallisto/<persona>/abundance.tsv`. kallisto es obligatorio: sin sus cinco tablas el script se detiene y dice cuál falta.
4. **RStudio:** `source("scripts/02_expresion_diferencial.R")`. Deben salir 9 genes en las dos vías, con LEPR en +1,58 y MC4R en −1,74.

Todo el código del repositorio está en R. Opcionalmente, en RStudio: `source("scripts/04_figuras.R")` regenera las figuras del póster y `source("scripts/03_enriquecimiento_red.R")` repite el Paso 8 (necesita internet).

## Decisiones del análisis

- **Comparativa:** Obeso 1 (n = 2) frente a Normopeso (n = 3, referencia). Marge, Patty y Selma (Obeso 2) no se usan.
- **Calidad:** muy alta en todas las muestras (93,6–94,8 % de bases con Q30), como corresponde a datos simulados. El único problema son 64 lecturas por archivo copiadas del mate contrario, que `repair.sh` de BBTools emparejaba mal; se eliminan con `scripts/01_calidad_en_R.R`. Quedan 1.255 a 1.264 pares por persona tras fastp.
- **Cuantificación:** Salmon asigna el 100 % de los pares (librería ISF). kallisto da conteos por gen casi idénticos (r = 0,999; diferencia máxima, 3 conteos).
- **Por gen, no por transcrito:** los transcritos se suman por gen con tximport y `Transcrito_a_Gen.tsv`. Las dos vías parten de la misma matriz de conteos, como en el script de clase.
- **Normalización:** las librerías difieren en menos de un 1 % (1.255 a 1.264 conteos), así que los factores de normalización quedan entre 0,996 y 1,003 en las dos vías.
- **Dispersión en DESeq2:** como las réplicas son casi idénticas, `DESeq()` no puede ajustar su curva de dispersión. Se sigue la alternativa que indica el propio DESeq2: usar las dispersiones gen a gen.
- **Lote:** `Design.csv` lleva la columna `Lote = 1` (todas las muestras del mismo lote, como indicó el profesor); no entra en el diseño porque no varía. Edad, sexo y parentesco están confundidos con la condición, así que el diseño es `~ condition`.

## Resultados

| Gen | log2FC DESeq2 | padj DESeq2 | log2FC edgeR | FDR edgeR | Variantes con padj < 0,05 (de 5) |
| --- | --- | --- | --- | --- | --- |
| *LEPR* | +1,58 | 7,1·10⁻¹⁰ | +1,58 | 6,1·10⁻⁴ | 5 |
| *MC4R* | −1,74 | 2,0·10⁻⁴ | −1,72 | 4,2·10⁻² | 5 |
| *SH2B1*, *POMC*, *PCSK1* | +0,81 | 4,2·10⁻⁴ | +0,80 | 1,0·10⁻²⁹ | 4 |
| *LEP*, *CADM2*, *NTRK2* | −0,81 | 6,4·10⁻⁴ | −0,80 | 4,4·10⁻²⁹ | 4 |
| *BDNF* | −0,80 | 6,8·10⁻⁴ | −0,80 | 3,1·10⁻⁸ | 4 |

Las 5 variantes de análisis son: DESeq2; edgeR con quasi-likelihood; edgeR con test exacto; DESeq2 sobre los conteos de kallisto; y DESeq2 con la corrección de longitud de tximport y dispersión media. Esta última variante, la más conservadora, solo detecta LEPR y MC4R (`results/sensibilidad_variantes.csv`). Con el umbral adicional |log2FC| > 1 del script de clase quedan LEPR y MC4R en las dos vías.

- **Rutas (Reactome, archivo GMT oficial; test hipergeométrico en `03_enriquecimiento_red.R`):** con todos los genes de Reactome como universo destacan *Signaling by Leptin* (LEP, LEPR, SH2B1; FDR 4,1·10⁻⁶) y la señalización BDNF–NTRK2 (FDR 2,1·10⁻⁵). Con el panel de 37 genes como universo ninguna ruta es significativa (FDR ≥ 0,30), porque el panel ya se eligió por su relación con la obesidad.
- **Red (STRING 12.0, puntuación ≥ 0,4):** los 9 genes forman una sola red con 27 conexiones. SH2B1 es el gen con más conexiones (8). La evidencia procede sobre todo de la literatura y de bases de datos curadas; la de coexpresión es débil.

## Tabla gen a gen

log2FC y padj de DESeq2, Obeso 1 frente a Normopeso. Positivo = más expresado en Obeso 1.

| Gen | OMIM | Función | log2FC (padj) | Relación con la obesidad | Referencia |
| --- | --- | --- | --- | --- | --- |
| *MC4R* | 155541 | Receptor de melanocortina; recibe la señal de α-MSH y reduce el apetito | −1,74 (2,0·10⁻⁴) | Sus mutaciones son la causa monogénica más frecuente de obesidad | Farooqi 2003 |
| *LEPR* | 601007 | Receptor de leptina; activa la vía JAK–STAT en el hipotálamo | +1,58 (7,1·10⁻¹⁰) | La pérdida de función causa obesidad grave de inicio precoz | Clément 1998 |
| *POMC* | 176830 | Precursor de la hormona α-MSH, agonista de MC4R | +0,81 (4,2·10⁻⁴) | Su deficiencia causa obesidad grave de inicio precoz | Krude 1998 |
| *PCSK1* | 162150 | Enzima que procesa POMC y otras prohormonas | +0,81 (4,2·10⁻⁴) | Su deficiencia causa obesidad y alteración del procesamiento de prohormonas | Jackson 1997 |
| *SH2B1* | 608937 | Adaptador que refuerza la señal de leptina e insulina | +0,81 (4,2·10⁻⁴) | Variantes de pérdida de función se asocian con obesidad | Doche 2012 |
| *LEP* | 164160 | Leptina, hormona secretada por los adipocitos que informa de las reservas de grasa | −0,81 (6,4·10⁻⁴) | Su deficiencia congénita causa obesidad grave | Montague 1997 |
| *NTRK2* | 600456 | Receptor TrkB del factor BDNF | −0,81 (6,4·10⁻⁴) | Una variante de novo se describió en un niño con obesidad grave | Yeo 2004 |
| *BDNF* | 113505 | Factor neurotrófico implicado en el control del apetito | −0,80 (6,8·10⁻⁴) | Su vía con NTRK2 se relaciona con la regulación del peso | Yeo 2004 |
| *CADM2* | 609938 | Molécula de adhesión sináptica | −0,81 (6,4·10⁻⁴) | Locus GWAS de índice de masa corporal; las variantes de riesgo se asocian con más expresión cerebral | Rathjen 2017 |

Genes sin cambio relevante en el panel (padj ≈ 1): 28 de 37, entre ellos FTO, ADCY3 y AGRP.

## Discusión

DESeq2 y edgeR coinciden en 9 genes del control hipotalámico del apetito; LEPR y MC4R resisten las 5 variantes de análisis y son los únicos con |log2FC| > 1. MC4R, la causa monogénica más frecuente de obesidad (Farooqi 2003), cae a un tercio, y también bajan LEP (Montague 1997), BDNF y NTRK2 (Yeo 2004). Suben LEPR, SH2B1, POMC y PCSK1, cuya pérdida de función causa obesidad (Clément 1998; Krude 1998; Jackson 1997; Doche 2012): podría reflejar una respuesta a la señal no transmitida en MC4R. Que LEP baje contrasta con la hiperleptinemia de la obesidad común, y CADM2 baja aunque sus variantes de riesgo se asocian con más expresión (Rathjen 2017). Reactome destaca «Signaling by Leptin» (FDR 4,1·10⁻⁶), sin significación si el universo es el panel.

## Conclusiones

Obeso 1 muestra un perfil compatible con una vía leptina–melanocortina alterada en MC4R, robusto al método estadístico. Limitaciones: datos simulados, 2 frente a 3 personas, edad, sexo y parentesco confundidos con la condición, panel de 37 genes y tejido no especificado. Propuesta: más individuos emparejados, transcriptoma completo y RT-qPCR.

### Limitaciones en detalle

- Datos simulados sin variabilidad biológica: Abraham = Homer y Bart = Maggie en casi todos los genes.
- n = 2 frente a 3.
- Edad, sexo y parentesco confundidos con la condición.
- Panel de 37 genes en lugar del transcriptoma completo.
- Tejido no especificado.

## Equipo: rol de cada participante en el flujo

| Paso del flujo | Rol o actividad | Responsable |
| --- | --- | --- |
| Paso 1 · Datos proporcionados y control de calidad | Preparar los datos, reparar los pares R1/R2 en R y medir la calidad | Karla Navarro |
| Paso 2 · Mapeo y cuantificación | Ejecutar en Galaxy el control de calidad, Salmon y kallisto, y descargar los resultados | Claudia Gutiérrez |
| Paso 3 · Normalización y Paso 4 · Análisis de expresión diferencial por dos vías | Normalizar los conteos y comparar DESeq2 con edgeR | Kevin Paz |
| Paso 5 · Visualización | Generar las figuras | Laura Pérez |
| Paso 6 · Interpretación biológica | Revisar cada gen en las bases de datos y redactar la Tabla gen a gen | María F. Chevalier |
| Paso 7 · Síntesis en póster y código en GitHub | Montar el póster (Laura) y crear el repositorio (Kevin) | Laura Pérez y Kevin Paz |
| Paso 8 · Enriquecimiento funcional y rutas (opcional) | Análisis de rutas en Reactome y red de interacciones en STRING | Ruberth Rivera |

## Estructura

```
data/      FASTQ del grupo 6 (fastq/), FASTQ reparados en R (repaired/, los que se subieron a Galaxy) y Design.csv
ref/       Referencia.fasta y Transcrito_a_Gen.tsv
scripts/   código de cada paso (todo en R)
results/   calidad, cuantificaciones, tablas de resultados
figures/   figuras del póster y suplementaria (calidad, PCA, Salmon frente a kallisto)
poster/    póster final (PPTX y PDF)
```
