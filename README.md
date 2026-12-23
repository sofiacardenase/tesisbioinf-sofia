# Arquitectura clonal en repertorios BCR: simulación, profundidad de secuenciación e hipermutación somática

## Descripción del proyecto

Este repositorio contiene el código de mi tesis de magíster, centrada en la simulación y el análisis de repertorios de receptores de células B (BCR). Los repertorios BCR son muy diversos y difíciles de comparar solo a partir de listas de secuencias, por lo que se resumen mediante métricas de diversidad, expansión clonal e hipermutación somática (SHM). Sin embargo, estas métricas dependen de la profundidad de secuenciación y de cómo se asignan los clones. El objetivo es evaluar cómo diferentes escenarios biológicos y profundidades de secuenciación afectan estas métricas, y definir un conjunto de ellas que sea estable y no redundante para describir la arquitectura clonal. Para esto se usan repertorios simulados, cuya composición real es conocida (*ground truth*) y permite comprobar qué tan bien se mide cada métrica.

Los repertorios se simularon con el paquete **immuneSIM** (R) y se analizaron con dos estrategias de asignación clonal:

- **Ground truth (immuneSIM):** los clones y conteos originales de la simulación, usados como referencia.
- **Inferida (Change-O / Immcantation):** IgBLAST, MakeDb, umbral con SHazaM y DefineClones.

Además, un **ensayo de validación** compara ambas estrategias en el escenario B (naïve) a 102.400 secuencias, con y sin la abundancia de immuneSIM llegando al pipeline (notebooks 2.3, 2.4, 7.3 y 7.4).

El análisis se realizó sobre repertorios **simulados**. El flujo (FASTA → Immcantation → métricas) podría aplicarse a datos reales secuenciados, pero esto **no se hizo en este trabajo**. La etapa experimental (notebook 13) solo genera las figuras de los resultados de laboratorio y de calidad de secuenciación.

## Los tres conjuntos de datos

El análisis se hizo en tres conjuntos, que se obtienen uno después del otro:

1. **Ground truth (immuneSIM).** Para cada escenario se simuló con immuneSIM **un repertorio en cada una de las once profundidades** (100, 200, 400, ..., 102.400 secuencias), es decir, 55 repertorios (5 escenarios × 11 profundidades). De la simulación se obtienen los clones y conteos reales, que se usan como referencia. En diversidad, el escenario A se excluye de este conjunto porque `equal_cc = TRUE` asigna la misma abundancia a todos los clones.
2. **Inferido con Change-O (repertorios independientes).** Esos mismos 55 repertorios se procesaron con Immcantation (IgBLAST, MakeDb, umbral con SHazaM y DefineClones), y los clones se **infirieron** a partir de las secuencias. Como cada profundidad se simuló por separado, cada una es un repertorio distinto.
3. **Downsampling (con y sin semilla).** A partir del repertorio de **102.400 secuencias ya agrupado con Change-O**, se seleccionaron al azar y sin reemplazo submuestras de 100 a 51.200 secuencias, **conservando la asignación clonal**. Así, todas las profundidades provienen del **mismo repertorio**. Se hizo **con semilla fijada** (`set.seed(123)`) y **sin semilla fijada**, para comprobar que el resultado no depende de qué secuencias se eligen al azar.

Comparar el ground truth con el inferido muestra el efecto del agrupamiento clonal. Comparar el inferido con el downsampling separa el efecto de la profundidad del efecto de simular cada profundidad por separado. A 102.400 secuencias, el inferido y el downsampling coinciden, porque se trata del mismo repertorio.

### Ensayo de validación: ground truth vs Change-O con abundancia

Aparte de los tres conjuntos, se hizo un ensayo con el escenario B (naïve, α = 3) a 102.400 secuencias. En el pipeline principal, el FASTA guarda cada secuencia una sola vez y la abundancia (`counts`) de immuneSIM no llega a Change-O. En el ensayo se comparan tres versiones de la composición del espacio clonal:

- **Ground truth:** los clones y conteos de immuneSIM.
- **Change-O sin abundancia:** una copia por secuencia (pipeline principal).
- **Change-O con abundancia:** cada secuencia se repite según su abundancia, `(n/i)^α`. Se muestrea con reemplazo (`set.seed(123)`), se pasa cada secuencia distinta una vez por Change-O (con el mismo umbral que B) y luego el `clone-pass` se expande a 102.400 filas.

## Flujo general

```text
 1. immuneSIM: escenarios A-E x 11 profundidades (100 a 102.400)
    -> clones reales = GROUND TRUTH
                     |
                     | (los mismos 55 repertorios, en FASTA)
                     v
 2. Immcantation:
    IgBLAST + MakeDb (asignación de genes)          [script]
    SHazaM distToNearest + findThreshold (umbral)   [notebook 2.1]
    DefineClones (clone-pass.tsv)                   [script]
    -> clones inferidos = REPERTORIOS INDEPENDIENTES (CHANGE-O)
                     |
                     | (solo el repertorio de 102.400 de cada escenario)
                     v
 3. DOWNSAMPLING a 100 ... 51.200 secuencias,
    conservando los clones de Change-O
    con semilla y sin semilla                        [notebook 11]
                     |
                     v
 Diversidad, expansión clonal, SHM y estadística en los tres conjuntos [notebooks]

 Validación (escenario B, 102.400):
 FASTA plano ──► muestreo según abundancia [2.3] ──► Change-O [2.4, script] ──► clone-pass expandido
 Ground truth ─────────────────────────────┐                                         │
                                           ▼                                         ▼
                              Expansión clonal: GT vs sin abundancia vs con abundancia [7.4]
```

**Extensión posible a datos reales (no realizada aquí):** el mismo flujo puede comenzar desde un FASTA obtenido de secuenciación (basecalling, control de calidad y conversión a FASTA) y continuar igual desde la asignación de genes.

## Escenarios de simulación

Se definieron cinco escenarios con distintas distribuciones clonales y modelos de SHM.

| Escenario | Descripción | Parámetros principales (immuneSIM) | SHM |
|---|---|---|---|
| A | Control | `equal_cc = TRUE`, CDR3 de 15 aa | `none` |
| B | Naïve | `alpha = 3`, CDR3 de 6 a 20 aa | `none` |
| C | Sangre periférica | `alpha = 2`, CDR3 de 10 a 18 aa | `data`, `shm.prob = 20/350` |
| D | Folicular | `alpha = 1.5`, CDR3 de 13 a 15 aa | `motif`, `shm.prob = 40/350`. El modelo `motif` no generó mutaciones, por lo que para los análisis de SHM se creó **D-shm12**, agregando mutaciones con `shmulateSeq()` (SHazaM, modelo `HH_S5F`, frecuencia 12 %): ver `2.2` |
| E | Extrafolicular + memoria | `alpha = 2.5`, CDR3 de 13 a 17 aa | `poisson`, `shm.prob = 30/350` |

## Metodología

1. **Simulación de repertorios (ground truth).** immuneSIM define escenarios, distribución clonal y modelo de SHM. Se simula un repertorio por escenario y profundidad (55 en total), y se guardan sus clones reales como referencia y sus secuencias en FASTA.
2. **Asignación de genes y clones (Change-O).** El script `scripts/testscript.sh` ejecuta `AssignGenes.py igblast`, `MakeDb.py igblast --extended` y `DefineClones.py` (`--act set --model ham --norm len`). Es un script y no un notebook porque es un proceso largo, igual para cada muestra, que se ejecuta en terminal.
3. **Umbral de clonalidad.** SHazaM (`distToNearest` y `findThreshold`) propone el umbral de distancia en el notebook 2.1. Las distribuciones fueron unimodales, por lo que se usó el umbral del modelo Norm-Norm como criterio operacional. Se calculó un umbral por escenario con el repertorio de 102.400 secuencias y se aplicó a todas sus profundidades. **El umbral (`--dist`) se ajusta en cada corrida; el valor que aparece en `testscript.sh` es el último guardado.**
4. **Downsampling.** A partir del repertorio de 102.400 secuencias de cada escenario, ya agrupado con Change-O, se toman submuestras aleatorias de cada profundidad conservando los clones, con semilla fijada (`set.seed(123)`) y sin semilla fijada (notebook 11).
5. **Diversidad.** Trece métricas (riqueza, Chao1, ACE, Pielou, Gini, D50, Shannon, Basharin, Simpson y números de Hill D1 a D4), calculadas en tres conjuntos: ground truth, repertorios independientes y downsampling (con y sin semilla).
6. **Expansión clonal.** Clasificación de los clones según su frecuencia (pequeño ≤ 0,01 %, mediano, grande, expandido e hiperexpandido > 1 %), tamaño del clon dominante, proporción de secuencias únicas y contribución de los cinco clones más grandes.
7. **Hipermutación somática** (escenarios C, D-shm12 y E).
   - Frecuencia de mutaciones en CDR y FWR **por secuencia, sin colapsar clones**, porque en immuneSIM las mutaciones se asignan de forma independiente a cada secuencia y el consenso las eliminaría.
   - Modelos de *targeting* (SHazaM, modelo `"s"`) construidos **con clones colapsados** (`collapseClones`), para contar cada evento una sola vez.
   - Perfiles de mutación por contexto de secuencia (formato **SBS96**) y comparación entre escenarios con **distancia coseno** (notebook 8.1).
   - Selección con BASELINe sobre los **cinco clones más expandidos**, calculada por secuencia y agrupada por clon y profundidad.
8. **Estadística y selección de métricas.** Correlaciones de Spearman entre las 13 métricas, para identificar cuáles son redundantes, y error relativo respecto a la profundidad máxima en los repertorios de downsampling, con un umbral de estabilidad del 5 %, para identificar desde qué profundidad cada métrica es estable. Con ambos criterios se propone el conjunto de métricas recomendado (Pielou, Shannon y D4).
9. **Validación Change-O vs ground truth (ensayo de abundancia).** Para el escenario B a 102.400 secuencias se compara la composición del espacio clonal entre el ground truth, Change-O sin abundancia y Change-O con abundancia. El FASTA con abundancia se genera muestreando con reemplazo según `(n/i)^α` (notebook 2.3); se procesa con el mismo pipeline y umbral de Change-O (notebook 2.4, script `scripts/pipeline_B_abundancia.sh`) y el `clone-pass` se expande a 102.400 filas. La comparación usa las categorías de expansión clonal (notebooks 7.3 y 7.4). Propuesta de Lindybeth.
10. **Etapa experimental.** Figuras con resultados de laboratorio: selección de tubo y kit de extracción de ARN, estabilidad del ARN, comparación entre tipos de muestra y calidad de secuenciación de un paciente (número de lecturas y largo desde FastQC, y calidad por lectura desde NanoPlot). Ver notebook 13. Estos datos no se procesaron con el pipeline de Immcantation de este repositorio.

> **Nota sobre el colapso de clones.** No colapsar es una decisión válida para datos simulados. En repertorios reales, las secuencias de un clon comparten mutaciones heredadas y el colapso sería necesario.

## Estructura del repositorio

```text
tesisbioinf-sofia/
├── notebooks/
│   ├── 1-simulation_immunesimR_A.ipynb           Simulación escenarios A-E (FASTA)
│   ├── 1.1-plots_simulados.ipynb                 Gráficos descriptivos de un repertorio simulado
│   ├── 2-similation_immunesimR_B.ipynb           Simulación con ground truth (conteos clonales)
│   ├── 2.1-threshold_calculation.ipynb           Umbral de clonalidad (SHazaM)
│   ├── 2.2-shmulatedSeq.ipynb                    Escenario D-shm12: SHM 12 % con shmulateSeq
│   ├── 2.3-simulacion_B_abundancia.ipynb         Validación: FASTA de B con abundancia (muestreo según counts)
│   ├── 2.4-changeo_B_abundancia.ipynb            Validación: Change-O para B con abundancia y expansión del clone-pass
│   ├── 3-diversity_metrics_A_changeo_downsampling.ipynb   Métricas de diversidad (Change-O)
│   ├── 3.1-plots_diversity.ipynb                 Gráficos de diversidad
│   ├── 4-diversity_metrics_B_immunesim.ipynb     Métricas de diversidad (ground truth)
│   ├── 5-matrix_diversity_A+downsampling.ipynb   Matrices de diversidad, Change-O y downsampling
│   ├── 6-matrix_diversity_B_immunesim.ipynb      Matriz de diversidad, ground truth
│   ├── 7-expansion_clonal_space.ipynb            Expansión clonal
│   ├── 7.1-clonal_tableA.ipynb                   Tabla clonal
│   ├── 7.2-clonal_plotA.ipynb                    Gráficos clonales
│   ├── 7.3-expansion_clonal_space_ground_truth.ipynb   Expansión clonal en el ground truth (B-E, 100 a 102.400)
│   ├── 7.4-expansion_B_abundancia.ipynb          Validación: expansión de B, ground truth vs Change-O sin y con abundancia
│   ├── 7.5-top_5.ipynb                           Cinco clones mayores por escenario y profundidad
│   ├── 8-shm_models_mutation_table.ipynb         Mutaciones en CDR/FWR por secuencia
│   ├── 8.1-signatures_motif.ipynb                Perfiles SBS96 y distancia coseno
│   ├── 9-shm_targeting.ipynb                     Modelos de targeting (con colapso de clones)
│   ├── 9.1-shm_targeting_models_plot.ipynb       Gráficos de targeting
│   ├── 10-shm_baseline.ipynb                     BASELINe (selección), clones top 5
│   ├── 11-downsampling.ipynb                     Downsampling a partir de clone-pass.tsv (con y sin semilla)
│   ├── 12-stadistics.ipynb                       Correlaciones y estabilidad por profundidad
│   ├── 13-experimental.ipynb                     Figuras de la etapa experimental
│   ├── signatures.R
│   ├── renv.lock, .Rprofile, renv/               Entorno de R (renv)
│   └── figuras/, sim_repertoire/
├── scripts/
│   ├── testscript.sh                             Pipeline Immcantation: IgBLAST -> MakeDb -> DefineClones
│   ├── pipeline_B_abundancia.sh                  Mismo pipeline para el ensayo de abundancia (B)
│   ├── inputtest.sh
│   └── scriptsdb/                                Construcción de las bases IMGT / IgBLAST
├── share/                                        Germlines IMGT y base de datos de IgBLAST
├── results/                                      Matrices, tablas y figuras generadas (incluye immunesim_ground_truth/ y expansion/)
├── README.md
└── .gitignore
```

La carpeta `data/` (FASTA de entrada y salidas intermedias de Change-O, incluidas `test_abundancia_input/` y `test_abundancia_output/` del ensayo de abundancia) no se incluye en el repositorio. Los notebooks esperan encontrarla en la raíz del proyecto.

## Datos reales (trabajo futuro)

En la parte experimental de la tesis se secuenció **una sola muestra** (biblioteca de IgM de un paciente, extraída con dos kits de ARN) solo para **validar la calidad de la secuenciación**: número de lecturas, largo y calidad por lectura (FastQC y NanoPlot, notebook 13). En esa muestra **no se calcularon métricas** de diversidad, expansión clonal ni hipermutación somática, y no se procesó con el pipeline de este repositorio.

Aplicar el flujo y las métricas seleccionadas a datos reales queda como trabajo futuro. Para hacerlo, bastaría con obtener un FASTA a partir de la secuenciación (extracción de ARN y control de calidad, *basecalling* y filtrado de lecturas) y ejecutar desde ahí `scripts/testscript.sh` y los notebooks de análisis. Ten en cuenta que en datos reales las secuencias de un clon comparten mutaciones heredadas, por lo que el análisis de mutaciones debería usar clones colapsados.

## Tecnologías y herramientas

- **R:** simulación y análisis (immuneSIM v0.8.7, SHazaM, Alakazam, tidyverse). immuneSIM se instaló desde GitHub (GreiffLab/immuneSIM).
- **Python:** tablas y figuras en algunos notebooks (pandas, polars, matplotlib, seaborn).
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
4. **Semilla.** El downsampling con semilla fijada, la simulación de SHM en D-shm12 y el muestreo del ensayo de abundancia usan `set.seed(123)`.
5. **Orden de ejecución.** Sigue la numeración de los notebooks. El procesamiento con Change-O (`scripts/testscript.sh`) se ejecuta entre las simulaciones (1, 2, 2.2) y el análisis (3 en adelante). El ensayo de abundancia (2.3, 2.4, 7.3, 7.4) requiere antes el FASTA plano y el `clone-pass` de B a 102.400.

## Objetivo general

Evaluar cómo los escenarios biológicos simulados, la profundidad de secuenciación y la estrategia de asignación clonal influyen en las métricas utilizadas para caracterizar repertorios BCR, considerando la diversidad, la expansión clonal y la hipermutación somática, e identificar la profundidad a partir de la cual esas métricas se estabilizan y qué conjunto de ellas describe mejor la arquitectura clonal. Además, se valida la asignación clonal de Change-O frente al ground truth de immuneSIM, con y sin abundancia.# Arquitectura clonal en repertorios BCR: simulación, profundidad de secuenciación e hipermutación somática

## Descripción del proyecto

Este repositorio contiene el código de mi tesis de magíster, centrada en la simulación y el análisis de repertorios de receptores de células B (BCR). Los repertorios BCR son muy diversos y difíciles de comparar solo a partir de listas de secuencias, por lo que se resumen mediante métricas de diversidad, expansión clonal e hipermutación somática (SHM). Sin embargo, estas métricas dependen de la profundidad de secuenciación y de cómo se asignan los clones. El objetivo es evaluar cómo diferentes escenarios biológicos y profundidades de secuenciación afectan estas métricas, y definir un conjunto de ellas que sea estable y no redundante para describir la arquitectura clonal. Para esto se usan repertorios simulados, cuya composición real es conocida (*ground truth*) y permite comprobar qué tan bien se mide cada métrica.

Los repertorios se simularon con el paquete **immuneSIM** (R) y se analizaron con dos estrategias de asignación clonal:

- **Ground truth (immuneSIM):** los clones y conteos originales de la simulación, usados como referencia.
- **Inferida (Change-O / Immcantation):** IgBLAST, MakeDb, umbral con SHazaM y DefineClones.

Además, un **ensayo de validación** compara ambas estrategias en el escenario B (naïve) a 102.400 secuencias, con y sin la abundancia de immuneSIM llegando al pipeline (notebooks 2.3, 2.4, 7.3 y 7.4).

El análisis se realizó sobre repertorios **simulados**. El flujo (FASTA → Immcantation → métricas) podría aplicarse a datos reales secuenciados, pero esto **no se hizo en este trabajo**. La etapa experimental (notebook 13) solo genera las figuras de los resultados de laboratorio y de calidad de secuenciación.

## Los tres conjuntos de datos

El análisis se hizo en tres conjuntos, que se obtienen uno después del otro:

1. **Ground truth (immuneSIM).** Para cada escenario se simuló con immuneSIM **un repertorio en cada una de las once profundidades** (100, 200, 400, ..., 102.400 secuencias), es decir, 55 repertorios (5 escenarios × 11 profundidades). De la simulación se obtienen los clones y conteos reales, que se usan como referencia. En diversidad, el escenario A se excluye de este conjunto porque `equal_cc = TRUE` asigna la misma abundancia a todos los clones.
2. **Inferido con Change-O (repertorios independientes).** Esos mismos 55 repertorios se procesaron con Immcantation (IgBLAST, MakeDb, umbral con SHazaM y DefineClones), y los clones se **infirieron** a partir de las secuencias. Como cada profundidad se simuló por separado, cada una es un repertorio distinto.
3. **Downsampling (con y sin semilla).** A partir del repertorio de **102.400 secuencias ya agrupado con Change-O**, se seleccionaron al azar y sin reemplazo submuestras de 100 a 51.200 secuencias, **conservando la asignación clonal**. Así, todas las profundidades provienen del **mismo repertorio**. Se hizo **con semilla fijada** (`set.seed(123)`) y **sin semilla fijada**, para comprobar que el resultado no depende de qué secuencias se eligen al azar.

Comparar el ground truth con el inferido muestra el efecto del agrupamiento clonal. Comparar el inferido con el downsampling separa el efecto de la profundidad del efecto de simular cada profundidad por separado. A 102.400 secuencias, el inferido y el downsampling coinciden, porque se trata del mismo repertorio.

### Ensayo de validación: ground truth vs Change-O con abundancia

Aparte de los tres conjuntos, se hizo un ensayo con el escenario B (naïve, α = 3) a 102.400 secuencias. En el pipeline principal, el FASTA guarda cada secuencia una sola vez y la abundancia (`counts`) de immuneSIM no llega a Change-O. En el ensayo se comparan tres versiones de la composición del espacio clonal:

- **Ground truth:** los clones y conteos de immuneSIM.
- **Change-O sin abundancia:** una copia por secuencia (pipeline principal).
- **Change-O con abundancia:** cada secuencia se repite según su abundancia, `(n/i)^α`. Se muestrea con reemplazo (`set.seed(123)`), se pasa cada secuencia distinta una vez por Change-O (con el mismo umbral que B) y luego el `clone-pass` se expande a 102.400 filas.

## Flujo general

```text
 1. immuneSIM: escenarios A-E x 11 profundidades (100 a 102.400)
    -> clones reales = GROUND TRUTH
                     |
                     | (los mismos 55 repertorios, en FASTA)
                     v
 2. Immcantation:
    IgBLAST + MakeDb (asignación de genes)          [script]
    SHazaM distToNearest + findThreshold (umbral)   [notebook 2.1]
    DefineClones (clone-pass.tsv)                   [script]
    -> clones inferidos = REPERTORIOS INDEPENDIENTES (CHANGE-O)
                     |
                     | (solo el repertorio de 102.400 de cada escenario)
                     v
 3. DOWNSAMPLING a 100 ... 51.200 secuencias,
    conservando los clones de Change-O
    con semilla y sin semilla                        [notebook 11]
                     |
                     v
 Diversidad, expansión clonal, SHM y estadística en los tres conjuntos [notebooks]

 Validación (escenario B, 102.400):
 FASTA plano ──► muestreo según abundancia [2.3] ──► Change-O [2.4, script] ──► clone-pass expandido
 Ground truth ─────────────────────────────┐                                         │
                                           ▼                                         ▼
                              Expansión clonal: GT vs sin abundancia vs con abundancia [7.4]
```

**Extensión posible a datos reales (no realizada aquí):** el mismo flujo puede comenzar desde un FASTA obtenido de secuenciación (basecalling, control de calidad y conversión a FASTA) y continuar igual desde la asignación de genes.

## Escenarios de simulación

Se definieron cinco escenarios con distintas distribuciones clonales y modelos de SHM.

| Escenario | Descripción | Parámetros principales (immuneSIM) | SHM |
|---|---|---|---|
| A | Control | `equal_cc = TRUE`, CDR3 de 15 aa | `none` |
| B | Naïve | `alpha = 3`, CDR3 de 6 a 20 aa | `none` |
| C | Sangre periférica | `alpha = 2`, CDR3 de 10 a 18 aa | `data`, `shm.prob = 20/350` |
| D | Folicular | `alpha = 1.5`, CDR3 de 13 a 15 aa | `motif`, `shm.prob = 40/350`. El modelo `motif` no generó mutaciones, por lo que para los análisis de SHM se creó **D-shm12**, agregando mutaciones con `shmulateSeq()` (SHazaM, modelo `HH_S5F`, frecuencia 12 %): ver `2.2` |
| E | Extrafolicular + memoria | `alpha = 2.5`, CDR3 de 13 a 17 aa | `poisson`, `shm.prob = 30/350` |

## Metodología

1. **Simulación de repertorios (ground truth).** immuneSIM define escenarios, distribución clonal y modelo de SHM. Se simula un repertorio por escenario y profundidad (55 en total), y se guardan sus clones reales como referencia y sus secuencias en FASTA.
2. **Asignación de genes y clones (Change-O).** El script `scripts/testscript.sh` ejecuta `AssignGenes.py igblast`, `MakeDb.py igblast --extended` y `DefineClones.py` (`--act set --model ham --norm len`). Es un script y no un notebook porque es un proceso largo, igual para cada muestra, que se ejecuta en terminal.
3. **Umbral de clonalidad.** SHazaM (`distToNearest` y `findThreshold`) propone el umbral de distancia en el notebook 2.1. Las distribuciones fueron unimodales, por lo que se usó el umbral del modelo Norm-Norm como criterio operacional. Se calculó un umbral por escenario con el repertorio de 102.400 secuencias y se aplicó a todas sus profundidades. **El umbral (`--dist`) se ajusta en cada corrida; el valor que aparece en `testscript.sh` es el último guardado.**
4. **Downsampling.** A partir del repertorio de 102.400 secuencias de cada escenario, ya agrupado con Change-O, se toman submuestras aleatorias de cada profundidad conservando los clones, con semilla fijada (`set.seed(123)`) y sin semilla fijada (notebook 11).
5. **Diversidad.** Trece métricas (riqueza, Chao1, ACE, Pielou, Gini, D50, Shannon, Basharin, Simpson y números de Hill D1 a D4), calculadas en tres conjuntos: ground truth, repertorios independientes y downsampling (con y sin semilla).
6. **Expansión clonal.** Clasificación de los clones según su frecuencia (pequeño ≤ 0,01 %, mediano, grande, expandido e hiperexpandido > 1 %), tamaño del clon dominante, proporción de secuencias únicas y contribución de los cinco clones más grandes.
7. **Hipermutación somática** (escenarios C, D-shm12 y E).
   - Frecuencia de mutaciones en CDR y FWR **por secuencia, sin colapsar clones**, porque en immuneSIM las mutaciones se asignan de forma independiente a cada secuencia y el consenso las eliminaría.
   - Modelos de *targeting* (SHazaM, modelo `"s"`) construidos **con clones colapsados** (`collapseClones`), para contar cada evento una sola vez.
   - Perfiles de mutación por contexto de secuencia (formato **SBS96**) y comparación entre escenarios con **distancia coseno** (notebook 8.1).
   - Selección con BASELINe sobre los **cinco clones más expandidos**, calculada por secuencia y agrupada por clon y profundidad.
8. **Estadística y selección de métricas.** Correlaciones de Spearman entre las 13 métricas, para identificar cuáles son redundantes, y error relativo respecto a la profundidad máxima en los repertorios de downsampling, con un umbral de estabilidad del 5 %, para identificar desde qué profundidad cada métrica es estable. Con ambos criterios se propone el conjunto de métricas recomendado (Pielou, Shannon y D4).
9. **Validación Change-O vs ground truth (ensayo de abundancia).** Para el escenario B a 102.400 secuencias se compara la composición del espacio clonal entre el ground truth, Change-O sin abundancia y Change-O con abundancia. El FASTA con abundancia se genera muestreando con reemplazo según `(n/i)^α` (notebook 2.3); se procesa con el mismo pipeline y umbral de Change-O (notebook 2.4, script `scripts/pipeline_B_abundancia.sh`) y el `clone-pass` se expande a 102.400 filas. La comparación usa las categorías de expansión clonal (notebooks 7.3 y 7.4). Propuesta de Lindybeth.
10. **Etapa experimental.** Figuras con resultados de laboratorio: selección de tubo y kit de extracción de ARN, estabilidad del ARN, comparación entre tipos de muestra y calidad de secuenciación de un paciente (número de lecturas y largo desde FastQC, y calidad por lectura desde NanoPlot). Ver notebook 13. Estos datos no se procesaron con el pipeline de Immcantation de este repositorio.

> **Nota sobre el colapso de clones.** No colapsar es una decisión válida para datos simulados. En repertorios reales, las secuencias de un clon comparten mutaciones heredadas y el colapso sería necesario.

## Estructura del repositorio

```text
tesisbioinf-sofia/
├── notebooks/
│   ├── 1-simulation_immunesimR_A.ipynb           Simulación escenarios A-E (FASTA)
│   ├── 1.1-plots_simulados.ipynb                 Gráficos descriptivos de un repertorio simulado
│   ├── 2-similation_immunesimR_B.ipynb           Simulación con ground truth (conteos clonales)
│   ├── 2.1-threshold_calculation.ipynb           Umbral de clonalidad (SHazaM)
│   ├── 2.2-shmulatedSeq.ipynb                    Escenario D-shm12: SHM 12 % con shmulateSeq
│   ├── 2.3-simulacion_B_abundancia.ipynb         Validación: FASTA de B con abundancia (muestreo según counts)
│   ├── 2.4-changeo_B_abundancia.ipynb            Validación: Change-O para B con abundancia y expansión del clone-pass
│   ├── 3-diversity_metrics_A_changeo_downsampling.ipynb   Métricas de diversidad (Change-O)
│   ├── 3.1-plots_diversity.ipynb                 Gráficos de diversidad
│   ├── 4-diversity_metrics_B_immunesim.ipynb     Métricas de diversidad (ground truth)
│   ├── 5-matrix_diversity_A+downsampling.ipynb   Matrices de diversidad, Change-O y downsampling
│   ├── 6-matrix_diversity_B_immunesim.ipynb      Matriz de diversidad, ground truth
│   ├── 7-expansion_clonal_space.ipynb            Expansión clonal
│   ├── 7.1-clonal_tableA.ipynb                   Tabla clonal
│   ├── 7.2-clonal_plotA.ipynb                    Gráficos clonales
│   ├── 7.3-expansion_clonal_space_ground_truth.ipynb   Expansión clonal en el ground truth (B-E, 100 a 102.400)
│   ├── 7.4-expansion_B_abundancia.ipynb          Validación: expansión de B, ground truth vs Change-O sin y con abundancia
│   ├── 7.5-top_5.ipynb                           Cinco clones mayores por escenario y profundidad
│   ├── 8-shm_models_mutation_table.ipynb         Mutaciones en CDR/FWR por secuencia
│   ├── 8.1-signatures_motif.ipynb                Perfiles SBS96 y distancia coseno
│   ├── 9-shm_targeting.ipynb                     Modelos de targeting (con colapso de clones)
│   ├── 9.1-shm_targeting_models_plot.ipynb       Gráficos de targeting
│   ├── 10-shm_baseline.ipynb                     BASELINe (selección), clones top 5
│   ├── 11-downsampling.ipynb                     Downsampling a partir de clone-pass.tsv (con y sin semilla)
│   ├── 12-stadistics.ipynb                       Correlaciones y estabilidad por profundidad
│   ├── 13-experimental.ipynb                     Figuras de la etapa experimental
│   ├── signatures.R
│   ├── renv.lock, .Rprofile, renv/               Entorno de R (renv)
│   └── figuras/, sim_repertoire/
├── scripts/
│   ├── testscript.sh                             Pipeline Immcantation: IgBLAST -> MakeDb -> DefineClones
│   ├── pipeline_B_abundancia.sh                  Mismo pipeline para el ensayo de abundancia (B)
│   ├── inputtest.sh
│   └── scriptsdb/                                Construcción de las bases IMGT / IgBLAST
├── share/                                        Germlines IMGT y base de datos de IgBLAST
├── results/                                      Matrices, tablas y figuras generadas (incluye immunesim_ground_truth/ y expansion/)
├── README.md
└── .gitignore
```

La carpeta `data/` (FASTA de entrada y salidas intermedias de Change-O, incluidas `test_abundancia_input/` y `test_abundancia_output/` del ensayo de abundancia) no se incluye en el repositorio. Los notebooks esperan encontrarla en la raíz del proyecto.

## Datos reales (trabajo futuro)

En la parte experimental de la tesis se secuenció **una sola muestra** (biblioteca de IgM de un paciente, extraída con dos kits de ARN) solo para **validar la calidad de la secuenciación**: número de lecturas, largo y calidad por lectura (FastQC y NanoPlot, notebook 13). En esa muestra **no se calcularon métricas** de diversidad, expansión clonal ni hipermutación somática, y no se procesó con el pipeline de este repositorio.

Aplicar el flujo y las métricas seleccionadas a datos reales queda como trabajo futuro. Para hacerlo, bastaría con obtener un FASTA a partir de la secuenciación (extracción de ARN y control de calidad, *basecalling* y filtrado de lecturas) y ejecutar desde ahí `scripts/testscript.sh` y los notebooks de análisis. Ten en cuenta que en datos reales las secuencias de un clon comparten mutaciones heredadas, por lo que el análisis de mutaciones debería usar clones colapsados.

## Tecnologías y herramientas

- **R:** simulación y análisis (immuneSIM v0.8.7, SHazaM, Alakazam, tidyverse). immuneSIM se instaló desde GitHub (GreiffLab/immuneSIM).
- **Python:** tablas y figuras en algunos notebooks (pandas, polars, matplotlib, seaborn).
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
4. **Semilla.** El downsampling con semilla fijada, la simulación de SHM en D-shm12 y el muestreo del ensayo de abundancia usan `set.seed(123)`.
5. **Orden de ejecución.** Sigue la numeración de los notebooks. El procesamiento con Change-O (`scripts/testscript.sh`) se ejecuta entre las simulaciones (1, 2, 2.2) y el análisis (3 en adelante). El ensayo de abundancia (2.3, 2.4, 7.3, 7.4) requiere antes el FASTA plano y el `clone-pass` de B a 102.400.

## Objetivo general

Evaluar cómo los escenarios biológicos simulados, la profundidad de secuenciación y la estrategia de asignación clonal influyen en las métricas utilizadas para caracterizar repertorios BCR, considerando la diversidad, la expansión clonal y la hipermutación somática, e identificar la profundidad a partir de la cual esas métricas se estabilizan y qué conjunto de ellas describe mejor la arquitectura clonal. Además, se valida la asignación clonal de Change-O frente al ground truth de immuneSIM, con y sin abundancia.