# Arquitectura clonal en repertorios BCR: simulación, profundidad de secuenciación e hipermutación somática

## Descripción del proyecto

Este repositorio contiene el código de mi tesis de magíster, centrada en la simulación y el análisis de repertorios de receptores de células B (BCR). Los repertorios BCR son muy diversos y difíciles de comparar solo a partir de listas de secuencias, por lo que se resumen mediante métricas de diversidad, expansión clonal e hipermutación somática (SHM). Sin embargo, estas métricas dependen de la profundidad de secuenciación y de cómo se asignan los clones. El objetivo es evaluar cómo diferentes escenarios biológicos y profundidades de secuenciación afectan estas métricas, y definir un conjunto de ellas que sea estable y no redundante para describir la arquitectura clonal. Para esto se usan repertorios simulados, cuya composición real es conocida (*ground truth*) y permite comprobar qué tan bien se mide cada métrica.

Los repertorios se simularon con el paquete **immuneSIM** (R) y se analizaron con dos estrategias de asignación clonal:

- **Ground truth (immuneSIM):** los clones y conteos originales de la simulación, usados como referencia.
- **Inferida (Change-O / Immcantation):** IgBLAST, MakeDb, umbral con SHazaM y DefineClones.

El análisis se realizó sobre repertorios **simulados**. El flujo (FASTA → Immcantation → métricas) podría aplicarse a datos reales secuenciados, pero esto **no se hizo en este trabajo**. La etapa experimental (notebook 13) solo revisa resultados de laboratorio y de calidad de secuenciación ya disponibles.

## Flujo general

```text
 Datos simulados (usados en esta tesis)
 immuneSIM (escenarios A-E) -> FASTA
                                 |
              IgBLAST + MakeDb (asignación de genes)   [script]
                                 |
        SHazaM distToNearest + findThreshold (umbral)  [notebook 2.1]
                                 |
                  DefineClones (clones: clone-pass.tsv) [script]
                                 |
     diversidad, expansión clonal, SHM, downsampling, estadística [notebooks]
```

Las profundidades (100 a 102.400 secuencias) provienen de submuestras **del mismo repertorio simulado**. La profundidad es el número de secuencias del repertorio, independiente de su largo, de modo que la única diferencia entre profundidades es cuántas secuencias se analizan.

**Extensión posible a datos reales (no realizada aquí):** el mismo flujo puede comenzar desde un FASTA obtenido de secuenciación (basecalling, control de calidad y conversión a FASTA) y continuar igual desde la asignación de genes.

## Escenarios de simulación

Se definieron cinco escenarios con distintas distribuciones clonales y modelos de SHM.

| Escenario | Descripción | Parámetros principales (immuneSIM) | SHM |
|---|---|---|---|
| A | Control | `equal_cc = TRUE`, CDR3 de 15 aa | `none` |
| B | Naïve | `alpha = 3`, CDR3 de 6 a 20 aa | `none` |
| C | Sangre periférica | `alpha = 2`, CDR3 de 10 a 18 aa | `data`, `shm.prob = 20/350` |
| D | Folicular | `alpha = 1.5`, CDR3 de 13 a 15 aa | Se simula sin SHM y se agrega después con `shmulateSeq()` (SHazaM, modelo `HH_S5F`, frecuencia 12 %): ver `2.2` |
| E | Extrafolicular + memoria | `alpha = 2.5`, CDR3 de 13 a 17 aa | `poisson`, `shm.prob = 30/350` |

Se simularon repertorios de 102.400 secuencias por escenario, y las profundidades menores (100, 200, 400, ..., 102.400) se obtienen por *downsampling* (ver más abajo).

## Metodología

1. **Simulación de repertorios.** immuneSIM define escenarios, distribución clonal y modelo de SHM. Se exporta un FASTA por escenario.
2. **Asignación de genes y clones (Change-O).** El script `scripts/testscript.sh` ejecuta `AssignGenes.py igblast`, `MakeDb.py igblast --extended` y `DefineClones.py` (`--act set --model ham --norm len`). Es un script y no un notebook porque es un proceso largo, igual para cada muestra, que se ejecuta en terminal.
3. **Umbral de clonalidad.** SHazaM (`distToNearest` y `findThreshold`) propone el umbral de distancia en el notebook 2.1. **El umbral (`--dist`) se ajusta en cada corrida según el resultado de `findThreshold`; el valor que aparece en `testscript.sh` es el último guardado.**
4. **Diversidad.** Trece métricas (riqueza, números de Hill d1 a d4, Shannon, Simpson, Chao1, ACE, Gini, Pielou, Basharin y D50), organizadas en matrices para comparar escenarios, profundidades y estrategias de asignación.
5. **Expansión clonal.** Distribución de tamaños clonales, proporción de secuencias únicas y contribución de los cinco clones más grandes.
6. **Hipermutación somática.**
   - Frecuencia de mutaciones en CDR y FWR **por secuencia, sin colapsar clones**, porque en immuneSIM las mutaciones se asignan de forma independiente a cada secuencia y el consenso las eliminaría.
   - Modelos de *targeting* (SHazaM, modelo `"s"`) construidos **con clones colapsados** (`collapseClones`), para contar cada evento una sola vez.
   - Selección con BASELINe sobre los **cinco clones más expandidos**, calculada por secuencia y agrupada por clon y profundidad.
7. **Downsampling.** A partir del repertorio completo de 102.400 secuencias se genera un orden aleatorio (`set.seed(123)`) y se toman las primeras *n* secuencias para cada profundidad.
8. **Estadística y selección de métricas.** Correlaciones de Spearman entre las 13 métricas, para identificar cuáles son redundantes, y error relativo respecto a la profundidad máxima, con un umbral de estabilidad del 5 %, para identificar desde qué profundidad cada métrica es estable. Con ambos criterios se propone el conjunto de métricas recomendado.
9. **Etapa experimental.** Figuras con resultados de laboratorio ya disponibles: selección de kit y tubo de extracción de ARN, y calidad de lecturas a partir de informes FastQC de secuenciaciones previas (ver notebook 13). Estos datos no se procesaron con el pipeline de Immcantation.

> **Nota sobre el colapso de clones.** No colapsar es una decisión válida para datos simulados. En repertorios reales, las secuencias de un clon comparten mutaciones heredadas y el colapso sería necesario.

## Estructura del repositorio

```text
tesisbioinf-sofia/
├── notebooks/
│   ├── 1-simulation_immunesimR_A.ipynb           Simulación escenarios A-E (FASTA)
│   ├── 1.1-plots_simulados.ipynb                 Gráficos descriptivos de un repertorio simulado
│   ├── 2-similation_immunesimR_B.ipynb           Simulación con ground truth (conteos clonales)
│   ├── 2.1-threshold_calculation.ipynb           Umbral de clonalidad (SHazaM)
│   ├── 2.2-shmulatedSeq.ipynb                    Escenario D: SHM 12 % con shmulateSeq
│   ├── 3-diversity_metrics_A_changeo_downsampling.ipynb   Métricas de diversidad (Change-O)
│   ├── 3.1-plots_diversity.ipynb                 Gráficos de diversidad
│   ├── 4-diversity_metrics_B_immunesim.ipynb     Métricas de diversidad (ground truth)
│   ├── 5-matrix_diversity_A+downsampling.ipynb   Matrices de diversidad, Change-O y downsampling
│   ├── 6-matrix_diversity_B_immunesim.ipynb      Matriz de diversidad, ground truth
│   ├── 7-expansion_clonal_space.ipynb            Expansión clonal
│   ├── 7.1-clonal_tableA.ipynb                   Tabla clonal
│   ├── 7.2-clonal_plotA.ipynb                    Gráficos clonales
│   ├── 7.3-top_5.ipynb                           Cinco clones mayores por escenario y profundidad
│   ├── 8-shm_models_mutation_table.ipynb         Mutaciones en CDR/FWR por secuencia
│   ├── 8.1-signatures_motif.ipynb                Firmas y motivos de mutación
│   ├── 9-shm_targeting.ipynb                     Modelos de targeting (con colapso de clones)
│   ├── 9.1-shm_targeting_models_plot.ipynb       Gráficos de targeting
│   ├── 10-shm_baseline.ipynb                     BASELINe (selección), clones top 5
│   ├── 11-downsampling.ipynb                     Downsampling a partir de clone-pass.tsv
│   ├── 12-stadistics.ipynb                       Correlaciones y estabilidad por profundidad
│   ├── 13-experimental.ipynb                     Figuras de la etapa experimental
│   ├── signatures.R
│   ├── renv.lock, .Rprofile, renv/               Entorno de R (renv)
│   └── figuras/, sim_repertoire/
├── scripts/
│   ├── testscript.sh                             Pipeline Immcantation: IgBLAST -> MakeDb -> DefineClones
│   ├── inputtest.sh
│   └── scriptsdb/                                Construcción de las bases IMGT / IgBLAST
├── share/                                        Germlines IMGT y base de datos de IgBLAST
├── results/                                      Matrices, tablas y figuras generadas
├── README.md
└── .gitignore
```

La carpeta `data/` (FASTA de entrada y salidas intermedias de Change-O) no se incluye en el repositorio. Los notebooks esperan encontrarla en la raíz del proyecto.

## Datos reales (trabajo futuro)

Este trabajo no analizó datos reales con el pipeline. Para hacerlo, bastaría con obtener un FASTA a partir de la secuenciación (extracción de ARN y control de calidad, *basecalling* y filtrado de lecturas) y ejecutar desde ahí `scripts/testscript.sh` y los notebooks de análisis. Ten en cuenta que en datos reales las secuencias de un clon comparten mutaciones heredadas, por lo que el análisis de mutaciones debería usar clones colapsados.

## Tecnologías y herramientas

- **R:** simulación y análisis (immuneSIM, SHazaM, Alakazam, tidyverse).
- **Python:** tablas y figuras en algunos notebooks (pandas, polars, matplotlib).
- **Immcantation:** Change-O (`AssignGenes.py`, `MakeDb.py`, `DefineClones.py`), SHazaM y Alakazam.
- **IgBLAST** con referencias IMGT: alineamiento de secuencias.
- **Jupyter Notebook:** organización y ejecución del análisis.
- **renv:** entorno reproducible de paquetes de R.

## Reproducibilidad

1. **Entorno de R.** `renv.lock` y `.Rprofile` están en `notebooks/`. Abre R desde esa carpeta y ejecuta:

   ```r
   install.packages("renv")
   renv::restore()
   ```

2. **Herramientas externas.** Change-O e IgBLAST deben estar instalados y accesibles en el `PATH` (por ejemplo, con mamba/conda, canal bioconda). Las bases de datos están en `share/`; los scripts en `scripts/scriptsdb/` permiten reconstruirlas desde IMGT.
3. **Datos.** Crea `data/input` y `data/output` en la raíz del proyecto. Los FASTA se generan con los notebooks 1, 2 y 2.2.
4. **Semilla.** El submuestreo y la simulación de SHM usan `set.seed(123)`.
5. **Orden de ejecución.** Sigue la numeración de los notebooks. El procesamiento con Change-O (`scripts/testscript.sh`) se ejecuta entre las simulaciones (1, 2, 2.2) y el análisis (3 en adelante).

### Aspectos a tener en cuenta

- Algunos notebooks (por ejemplo 11, 12, 13 y 7.3) contienen **rutas absolutas** del equipo donde se desarrolló el análisis. Deben ajustarse al ejecutarlos en otro equipo.
- El umbral de distancia de `DefineClones.py` se define por corrida; revisa el valor de `--dist` en `testscript.sh` antes de ejecutar y registra el que uses.
- Las matrices de diversidad calculadas con Change-O (inferidas) y con el ground truth de immuneSIM usan definiciones equivalentes pero no idénticas del índice de Simpson (en una se calcula como 1/d2 y en la otra como 1 - Σp²). Tenlo presente al compararlas.

## Objetivo general

Evaluar cómo los escenarios biológicos simulados, la profundidad de secuenciación y la estrategia de asignación clonal influyen en las métricas utilizadas para caracterizar repertorios BCR, considerando la diversidad, la expansión clonal y la hipermutación somática, e identificar la profundidad a partir de la cual esas métricas se estabilizan y qué conjunto de ellas describe mejor la arquitectura clonal.