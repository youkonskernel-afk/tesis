# Pipeline en R para filtrar y clasificar loci candidatos: guía paso a paso

*Para construirlo tú, en tu Mac, desde una carpeta vacía. Cada paso dice qué entra, qué sale, qué programas (esqueletos comentados; el cuerpo de las funciones principales no está: terminan en `stop("por implementar")`), qué decides tú y con qué trade-offs, y con qué medición compruebas que el paso hizo lo que crees. Reemplaza a la versión anterior de este documento (commit `8ef848d`), que era una referencia por temas: ésta se sigue en orden.*

## 0. Antes de empezar

### 0.1 Qué está verificado y qué no

| Fuente | Estado | Qué aporta a esta guía |
| :-- | :-- | :-- |
| Johnson et al. 2022, *eLife* 11:e83691 | **solo resumen y fragmentos**: el texto completo no fue alcanzable desde donde se escribió esta guía | horquilla válida = contiene la MAS propuesta, **sin estructura secundaria y sin más de 20 bases sin aparear en la región de apareamiento del dúplex**; conservación enlazada con **nhmmer, > 0.4 bits por par de bases**; jerarquía de 4 tiers; 41 especies de hongos y 1727 loci evaluados |
| Repositorio del primer autor, `NateyJay/fungal_sRNA_annotations` (commit `bb6f052`) | leído | **es un proyecto posterior del mismo autor (anotación de sRNA a escala de Fungi), no el código del paper de 2022**. De ahí salen: el comando de `cmscan` contra Rfam, la anotación de TE con EDTA (y EarlGrey en Docker en un Mac), el contexto con `bedtools closest` a 1000 nt, y la replicación entre estudios con un test de permutación |
| YASMA v1.1.1 (tag `v1.1.1`, commit `c15e19d`) | código leído | formato y significado de las columnas de `loci.txt`; y, para la Parte U, qué hacen de verdad `download`, `adapter`, `trim`, `align` y `tradeoff`: sus llamadas, sus defaults y lo que reservan en memoria. **Leído, no corrido de punta a punta**: lo que dependa de eso lleva su propia medición |
| Infernal 1.1, HMMER 3, Easel, EDTA, EarlGrey | documentación leída en sus repositorios | opciones, formatos de salida y límites citados |
| Proyectos YASMA del autor para *Fusarium*, *Sclerotinia*, *Coprinopsis* y *Arabidopsis* (`inputs.json` y `params.json` de su repositorio posterior) | leídos | qué ensamblado, qué adaptador y qué condiciones de anotación usó en cada BioProject; marcados **[autor]** |
| Tus tablas (librerías, loci, GFF, xlsx de Johnson) | **no vistas** | por eso cada lector lleva aserciones en vez de supuestos |

Marcas que vas a ver en todo el texto:

- **[paper]**: depende de Johnson 2022. Confírmalo en sus Métodos antes de fijarlo.
- **[autor]**: práctica del repositorio posterior del autor. Es la mejor aproximación disponible al criterio del grupo, no una cita del paper.
- **[Dn]**: punto de decisión tuyo. Todos están juntos, con su recomendación y su trade-off, en la §D.

Las definiciones de los tiers son **las de tu mensaje**. La §16 muestra que admiten más de una lectura y cómo usar el xlsx de Johnson para saber cuál es la correcta.

### 0.2 Qué vas a construir

```text
FUERA DE R (una vez por organismo; minutos a días)
  panel ──► ensamblado fijado (accession + sha256) ──► genoma.fa      (U1, Paso 2)
        └─► BioProjects primario + duplicado ─► corridas + adaptador  (U2)
  corridas ─► prefetch/fasterq-dump ─► cutadapt ─► bowtie1 (yasma align)
                                                   │
                                                   ├► alignment.bam   (U3-U5)
                                                   └► library_stats   ─► librerias.tsv (Paso 5)
  alignment.bam ─► yasma tradeoff, un proyecto por estudio ─► loci.txt (U6)
  genoma.fa ──┬── cmscan vs Rfam ──────────────► rfam.tblout          (Paso 3)
              ├── EDTA / EarlGrey / RepeatMasker ► te.gff3 | rmsk.txt (Paso 4)
              └── GFF de genes (NCBI / Ensembl) ─► genes.gff3          (Paso 2)
  precursores válidos ── nhmmer vs genomas afines ► conservacion.tbl  (Paso 15)

EN R
  P6  lectores con aserciones
  P7  QC de librerías ─► excluidas ─► vuelves a anotar sin ellas
  P8  perfil de reads por locus (BAM)
  P9  hebra y tamaño
  P10 ventanas + RNAfold
  P11 dúplex ─► horquilla válida / modo de falla ─► confirmado
  P12 contexto genómico
  P13 exclusiones (TE, CDS, Rfam, no confirmado)
  P14 replicación entre estudios
  P15 conservación (lectura e interpretación del nhmmer)
  P16 tier (función pura)
  P17-P20 validación contra los 45 loci de Johnson
  P21 salidas, registro y métodos
```

Lo que sale al final:

| Fichero | Grano | Contenido |
| :-- | :-- | :-- |
| `salidas/librerias_qc.tsv` | 1 fila por corrida | conteos, fracciones, estado `PASA`/`DUDOSA`/`FALLA` y motivo |
| `salidas/<org>/loci_clasificados.tsv` | 1 fila por locus | cada criterio como `_valor`, `_ok`, `_motivo`; `tier_opt`, `tier_pes`, `tier` |
| `salidas/<org>/ventanas.tsv` | 1 fila por ventana plegada | estructura, MFE, dúplex, veredicto |
| `salidas/validacion/comparacion.tsv` | referencia × criterio | valor del paper, valor tuyo, coincide, triage |
| `registro/` | | sha256 de las entradas, versiones, `config.yaml` usado, `decisiones.tsv`, sesión de R |

### 0.3 Cinco reglas que valen en todos los pasos

1. **Ninguna etapa borra filas.** Cada criterio agrega columnas; filtrar es una vista que se arma al exportar. Así siempre puedes contar cuántos loci saca cada criterio por separado, que es donde aparecen los errores que no hacen fallar a nadie.
2. **Una tabla maestra por locus; los `GRanges` son efímeros.** La verdad es un `tibble` con clave `locus_id`. Para operar con intervalos armas un `GRanges` con `locus_id` en `mcols()`, y el resultado vuelve a la tabla **por `locus_id`**, nunca por posición: `sort()`, `reduce()` y `findOverlaps()` reordenan o fusionan.
3. **Cada criterio es valor + decisión + motivo.** `<crit>_valor` (lo medido), `<crit>_ok` (`TRUE`/`FALSE`/`NA`) y `<crit>_motivo` (texto corto). `NA` significa *no evaluable* y no es `FALSE`. Un veredicto sin el número al lado esconde bugs: el umbral puede estar mirando otra columna y el veredicto sale verde igual.
4. **Los umbrales viven en `config/config.yaml`, no en el código, y `null` significa "no decidido".** El pipeline se niega a correr mientras quede un `null` (Paso 1.4). El tier es una función pura de las columnas `_ok`.
5. **Cada paso termina con un control medido**: un número que tiene que dar algo que sabes de antemano. Escribe el valor esperado **antes** de correr. Si lo escribes después, vas a encontrar una explicación para cualquier cosa.

### 0.4 En qué orden

Haz el recorrido completo con **un** organismo antes de agregar los demás: *Fusarium graminearum*. Tiene genoma chico (~36 Mb), pocos TE y 18 de los 45 loci de referencia, dos de ellos T1. Cuando sus 18 pasen la validación (Partes B y C), agrega *Sclerotinia* y *Coprinopsis*, y recién después las plantas.

El orden de los pasos no es el de los números, porque la Parte U (el upstream, fuera de R) se intercala: **1 → 2 → U1-U6 → 5 → 6 → …**, con los Pasos 3 y 4 (Rfam y TE) corriendo en paralelo durante U3-U6, que es donde se va el tiempo de cómputo. La Parte U está puesta después del Paso 5 en el texto para no partir la Parte A; el cuadro de arriba y su encabezado dicen dónde va en el tiempo.

Dentro de cada paso, el orden es: **test primero** (con datos armados a mano, donde sabes la respuesta), función después, control con datos reales al final. Cuando llegues a la validación, una discrepancia no puede venir de una pieza que ya probaste aislada.

**[D1] Qué etapas corren en los organismos de entrenamiento** (*D. rerio*, *M. musculus*, *D. melanogaster*). El QC de librerías y la confirmación por sRNA-seq deciden qué loci existen y con qué features, así que van. Los tiers no hacen falta para entrenar, pero calcularlos en animales sale barato y da un control positivo: los miRNA conocidos tendrían que caer en T1 o T2 (§20). Si los calculas, necesitas también TE y Rfam para los animales (Pasos 3 y 4).

## Parte A · Preparar

## Paso 1. Proyecto y entorno en tu Mac

**Entra:** nada. **Sale:** la carpeta del proyecto, R con sus paquetes fijados, las herramientas externas instaladas y un `config.yaml` lleno de `null`.

### 1.1 Estructura

```text
filtrado/
├── R/                      # funciones, un fichero por paso: lectores.R, qc.R, horquilla.R, ...
├── tests/testthat/         # un test por función, con datos armados a mano
├── config/
│   ├── config.yaml         # umbrales y rutas; null = sin decidir
│   ├── organismos.tsv      # un renglón por organismo (Paso 2)
│   ├── rfam_tipos.tsv      # tipo de Rfam -> categoría (Paso 3)
│   ├── te_clases.tsv       # clase de TE -> cuenta / no cuenta (Paso 4)
│   └── decisiones_librerias.tsv  # decisiones manuales de QC con evidencia (Paso 7)
├── externos/               # scripts de shell: cmscan, EDTA, nhmmer, RNAfold
├── datos/<org>/            # entradas (pesadas: fuera de git)
├── salidas/
├── registro/
├── run_all.R
└── renv.lock
```

Si lo versionas con git, entran `R/`, `tests/`, `config/`, `externos/`, `run_all.R` y `renv.lock`; `datos/` y `salidas/` van al `.gitignore`.

### 1.2 R y Bioconductor

Instala R **arm64 desde CRAN** (el `.pkg` de <https://cran.r-project.org/bin/macosx/>), no el de conda: Bioconductor y renv se llevan mejor con el R oficial. Antes, `xcode-select --install` para tener compilador.

**Antes de `renv::init()`, R tiene que estar parado en la carpeta del proyecto.** renv toma como proyecto el directorio de trabajo. Si es tu carpeta personal, recorre todo el Mac (`~/Library`, cachés del navegador, scripts de otros proyectos), avisa de miles de ficheros y te ofrece instalar lo que usan esos scripts. En `~` renv se niega a inicializar salvo con `force = TRUE`: no lo fuerces. Si te sale `refusing to initialize project in home directory`, sigues en `~` y falta abrir el proyecto (paso 1).

**Si ya corriste `renv::init()` o `renv::snapshot()` en `~`, limpia antes del paso 1.** En el menú *What do you want to do?* elige *Cancel*, y mira qué quedó con `ls -la ~ | grep -E 'renv|Rprofile|Rproj'`. Lo que renv pudo dejar es `~/renv/` (adentro: `library`, `settings.json`), `~/renv.lock` y, en `~/.Rprofile`, una línea `source("renv/activate.R")`. El `refusing to initialize…` también deja `~/renv/`: con `bioconductor = TRUE`, renv instala BiocManager en la librería del proyecto antes de revisar la carpeta (así está en renv 1.1.7, 1.2.4 y 1.3.1). Si llegó a activar la carpeta personal dentro de RStudio, además le pidió a RStudio que la abriera como proyecto, y RStudio creó `~/<usuario>.Rproj` y `~/.Rproj.user/`: cierra ese proyecto (*File → Close Project*) antes de borrarlos. Borra todo después de mirarlo: un `~/.Rprofile` puede tener cosas tuyas, y entonces se saca solo esa línea. Y no lo dejes para después: R ejecuta `~/.Rprofile` en cada sesión que arranca en una carpeta sin `.Rprofile` propio —el proyecto nuevo también, hasta que `renv::init()` le escriba el suyo—, y como esa línea busca `renv/activate.R` relativo a la carpeta, la sesión arranca con `cannot open file 'renv/activate.R'`.

1. RStudio → *File → New Project… → New Directory → New Project*, con nombre `filtrado` y `~` en *Create project as subdirectory of* (queda `~/filtrado`), **sin** marcar *Use renv with this project* (lo inicializas tú, con Bioconductor). No va dentro de `~/tesis`, donde `docs/guia_local.md` pone el clon del repo (este proyecto es aparte), ni en Documentos o el Escritorio, que iCloud puede sincronizar con la librería de renv adentro. Desde entonces, abrir el proyecto deja la sesión parada ahí.
2. En la consola de ese proyecto, `getwd()` tiene que terminar en `/filtrado`. Recién entonces, y **solo** esto:

```r
install.packages("renv")             # si ya está instalado, lo reinstala y no pasa nada
renv::init(bioconductor = TRUE)
```

3. `renv::init()` reinicia la sesión de R, y el reinicio puede cortar lo que venga después en el mismo bloque. Espera a que la consola diga que cargó el proyecto, y recién ahí corre el resto:

```r
install.packages(c("BiocManager", "dplyr", "tidyr", "readr", "readxl", "purrr", "stringr",
                   "yaml", "checkmate", "testthat", "processx", "digest",
                   "sessioninfo", "poibin"))
BiocManager::install(c("GenomicRanges", "GenomeInfoDb", "rtracklayer",
                       "txdbmaker", "GenomicFeatures", "Rsamtools",
                       "GenomicAlignments", "Biostrings", "pwalign"))
                                     # si pregunta "Update all/some/none?", contesta n
renv::settings$snapshot.type("all")  # ver abajo
renv::snapshot()
BiocManager::version()               # anótala en registro/versiones.txt
```

`snapshot.type("all")`: por defecto renv anota en `renv.lock` solo los paquetes que **usa** el código del proyecto, y al principio no hay código, así que el lockfile saldría casi vacío. Con `"all"` anota todo lo instalado en la librería del proyecto, que es aislada: lo que instalaste para esto. El costo es que también queda lo que instales para probar y no uses.

| Para qué | Paquete | Ojo |
| :-- | :-- | :-- |
| Intervalos | GenomicRanges, IRanges | `findOverlaps()` respeta la hebra por defecto, y un `*` solapa con las dos; `distance()` da **0 también para rangos adyacentes** |
| Nombres y largos de secuencia | GenomeInfoDb (`Seqinfo`) | un `Seqinfo` impide comparar contra otro ensamblado sin darte cuenta |
| GFF → modelo génico | txdbmaker (`makeTxDbFromGFF`) + GenomicFeatures (`cdsBy`, `exonsBy`, `intronsByTranscript`, `fiveUTRsByTranscript`, `threeUTRsByTranscript`) | desde Bioconductor 3.19 `makeTxDbFromGFF` vive en txdbmaker |
| GFF/BED sin jerarquía | rtracklayer `import()` | TE, Rfam convertido |
| Genoma | Rsamtools `FaFile` + `getSeq` | FASTA sin comprimir o con `bgzip`; con `gzip` plano no abre. `getSeq` con hebra `-` devuelve el reverso complementario |
| Reads | GenomicAlignments `readGAlignments` + `ScanBamParam` | el `SEQ` de un read en `-` está en la orientación del genoma |
| Secuencias | Biostrings; pwalign (`pairwiseAlignment` se mudó ahí) | |
| Tablas | dplyr + readr | joins con `relationship =` y `unmatched = "error"` |
| Excel | readxl | tipos por columna explícitos (`col_types`) |
| Programas externos | processx | argumentos como vector, sin shell; `error_on_status = TRUE` |
| Poisson-binomial | poibin (`ppoibin`) | Paso 14 |
| Configuración, aserciones, tests | yaml, checkmate, testthat | |
| Reproducibilidad | renv, digest (sha256), sessioninfo | |

### 1.3 Herramientas externas

Un entorno aparte, solo para esto:

```bash
micromamba create -n filtrado-ext -c conda-forge -c bioconda \
  viennarna infernal hmmer blast bedtools samtools
micromamba activate filtrado-ext
RNAfold --version; cmscan -h | head -3; nhmmer -h | head -3; esl-shuffle -h | head -3
```

Si algún paquete no resuelve para `osx-arm64`, crea el entorno para Intel y córrelo con Rosetta 2: `micromamba create -n filtrado-ext --platform osx-64 ...` (EDTA documenta lo mismo con `CONDA_SUBDIR=osx-64`). `esl-shuffle` es una de las miniapps de Easel que traen HMMER e Infernal: si no aparece, búscala en `$CONDA_PREFIX/bin`.

Desde R llamas a estos programas **por ruta absoluta**, tomada de `config.yaml`, para que no dependa de qué entorno esté activado en la terminal que abrió RStudio.

Y un segundo entorno para el upstream (Parte U), separado porque YASMA fija versiones
de Python y arrastra dependencias que no quieres mezclar:

```bash
micromamba create -n upstream -c conda-forge -c bioconda \
  "python>=3.12" sra-tools cutadapt bowtie samtools viennarna
micromamba activate upstream
pip install "git+https://github.com/NateyJay/YASMA@v1.1.1"
yasma --help; prefetch --version; cutadapt --version; bowtie --version | head -1
```

**YASMA se pinea por ref de git, no por número de versión.** El branch por defecto del
repositorio no es `main` y deja otra versión; y el `pyproject.toml` **dentro del tag
`v1.1.1` declara `version = "1.1.0"`**, así que los metadatos del paquete instalado no
sirven para verificar qué versión tienes. Además, `import RNA` de ViennaRNA está en el
nivel superior de uno de sus módulos, que `__init__` importa: sin ViennaRNA no arranca
**ningún** subcomando, ni los que no tocan estructura.

**EDTA y EarlGrey** (anotación de TE, Paso 4) van mejor en Docker. En un Mac con chip M, con colima y Rosetta: `brew install colima docker`, después `colima start --vm-type vz --vz-rosetta --cpu 6 --memory 16`, y las imágenes `linux/amd64` corren emuladas. Es lento; para genomas de cientos de Mb conviene una máquina Linux (servidor, clúster).

### 1.4 `config.yaml`: `null` es "no decidido"

```yaml
version: 1
rutas:
  rnafold: /Users/TU_USUARIO/micromamba/envs/filtrado-ext/bin/RNAfold
  nhmmer:  /Users/TU_USUARIO/micromamba/envs/filtrado-ext/bin/nhmmer
qc:                          # Paso 7
  min_reads_colocados: null  # [D6]
  max_frac_sin_alinear: null
  max_frac_multi: null
  min_frac_20_24_alineados: null
  max_frac_rrna_alineados: null
hebra:                       # Paso 9
  usar_solo_unicos: null     # [D8]
  umbral_frac: 0.8           # YASMA usa 0.8 / 0.2
tamano:
  rango: [20, 24]
  min_frac: null             # [D9]
horquilla:                   # Pasos 10-11
  brazo_corto_nt: null       # [D10]
  brazos_largos_nt: null     # p. ej. [60, 120, 250]
  rnafold_noLP: null         # [D11]
  max_sin_aparear_duplex: 20 # [paper]
confirmacion:
  min_reads: null            # [D13]
  exigir_estrella: null
contexto:
  distancia_intergenica_nt: null   # [D14]; [autor] usa 1000
  intervalo: null                  # locus | precursor | mas
exclusion:
  intervalo: null            # [D15]
  min_frac_solape_te: null
replicacion:
  min_estudios: 2
  hebra_neutra: 0.10         # [autor]
conservacion:
  min_bits_por_bp: 0.4       # [paper]
  min_largo_alineado_nt: null  # [D17]
  min_genomas_ajenos: null
tier:                        # Paso 16
  lectura: null              # [D18]: "A" o "B"
```

El lector junta **todas** las rutas con `null` y se niega con la lista completa; uno por vez sería un ciclo de correr-arreglar-correr por cada umbral.

```r
# R/config.R
cargar_config <- function(ruta) {
  # 1. yaml::read_yaml(ruta).
  # 2. Recorre la lista en profundidad y junta la ruta de cada hoja NULL
  #    ("qc.min_reads_colocados", ...). Ojo: read_yaml convierte `null` en NULL,
  #    y un NULL dentro de una lista de R desaparece si lo asignas con `<-`;
  #    recórrela por nombres, no por valores.
  # 3. Si hay alguna: stop() con TODAS, una por línea.
  # 4. Devuelve la lista y, aparte, su sha256 (digest) para el registro.
  stop("por implementar")
}
```

**Control.** Recién creado el proyecto, `cargar_config("config/config.yaml")` **tiene que fallar** y listar todos los `null` (19 en el ejemplo de arriba). Si no falla, el guardia no sirve. Anota en `registro/versiones.txt` la salida de `R.version.string`, `BiocManager::version()`, `RNAfold --version`, y las primeras líneas de `cmscan -h` y `nhmmer -h`, que traen la versión.

## Paso 2. Fijar las referencias de cada organismo

**Entra:** el FASTA contra el que alineaste y el GFF de genes. **Sale:** `config/organismos.tsv` con rutas y sha256, y un control de que todo está sobre el mismo ensamblado.

### 2.1 La regla

Todo (genes, TE, Rfam, loci, BAM) tiene que estar sobre **el mismo ensamblado, con la misma versión y los mismos nombres de secuencia** que el BAM con el que YASMA anotó. Un ensamblado distinto no da error: los intervalos caen en otro lugar y los solapes salen mal en silencio.

Este paso **elige** el ensamblado; el BAM aparece recién al final de U5. Así que la parte de fijar accession, sha256 y GFF se hace ahora (y la amplía U1, que agrega las columnas del upstream y el chequeo de ensamblados retirados), y la aserción contra el `seqinfo` del BAM se corre cuando el BAM existe.

```text
org    especie                  ensamblado   fasta                  gff_genes            fuente_gff  sha256_fasta  sha256_gff
fusgra Fusarium graminearum     GCF_...      datos/fusgra/genoma.fa datos/fusgra/genes.gff3 RefSeq   ...           ...
```

### 2.2 Aserciones del lector de referencias

```r
# R/referencias.R
cargar_referencias <- function(organismos_tsv, org) {
  # 1. Indexa el FASTA si falta el .fai: Rsamtools::indexFa().
  # 2. si_fa  <- seqinfo(FaFile(fasta))
  #    si_bam <- seqinfo(BamFile(bam))      # el BAM que usó YASMA
  #    Exige nombres Y largos idénticos (mismo conjunto; el orden puede variar).
  # 3. GFF: todo seqname del GFF está en si_fa; ningún end supera el largo de su
  #    secuencia. Un end fuera de rango = otro ensamblado.
  # 4. Recalcula el sha256 de FASTA y GFF y compáralo con organismos.tsv.
  # 5. Devuelve list(seqinfo = si_fa, fasta = FaFile(...), gff = ruta).
  stop("por implementar")
}
```

**Nombres distintos para la misma secuencia** (`chr1` / `1` / `NC_...`): tradúcelos **en el lector**, con el *assembly report* de NCBI del ensamblado (`*_assembly_report.txt`), que trae por cada secuencia `Sequence-Name`, `GenBank-Accn`, `RefSeq-Accn`, `UCSC-style-name` y `Sequence-Length`. La traducción tiene que ser biyectiva y, después de traducir, los largos tienen que coincidir con el `.fai`. `seqlevelsStyle()` de GenomeInfoDb solo conoce organismos modelo: para tus hongos no sirve.

### 2.3 Cuánto dice tu GFF

Antes de usarlo, mide (lo vas a necesitar en el Paso 12):

```r
txdb <- txdbmaker::makeTxDbFromGFF(gff, format = "gff3", chrominfo = si_fa)
# fracción de transcritos codificantes con UTR anotado:
utr5 <- GenomicFeatures::fiveUTRsByTranscript(txdb, use.names = TRUE)
utr3 <- GenomicFeatures::threeUTRsByTranscript(txdb, use.names = TRUE)
cds  <- GenomicFeatures::cdsBy(txdb, by = "tx", use.names = TRUE)
mean(names(cds) %in% union(names(utr5), names(utr3)))
```

En hongos es frecuente que los modelos génicos no tengan UTR (exón = CDS). Entonces un locus en un 3'UTR real aparece como intergénico o "cerca de un gen", y eso cambia el criterio de contexto del Paso 12 ([D14]).

**Control.** `registro/referencias.tsv` con, por organismo: número de secuencias, largo total, sha256, transcritos codificantes y fracción con UTR. El largo total tiene que coincidir con el que publica NCBI para ese accession. Escribe ese número antes de mirar el tuyo.

## Paso 3. RNA estructurales con Rfam (Infernal `cmscan`)

**Entra:** `genoma.fa`. **Sale:** `datos/<org>/rfam.tblout` y una tabla de hits clasificados por categoría.

### 3.1 Por qué `cmscan` y no BLAST

Tenías previsto BLAST contra Rfam. Tres motivos para cambiarlo:

1. Una familia de Rfam es un **modelo de covarianza**: secuencia más estructura. Los homólogos divergentes (snoRNA, RNasa P, SRP) conservan la estructura más que la secuencia, y BLAST no los ve.
2. Cada familia trae un **umbral de recolección (GA)** curado por Rfam, en bits. Con BLAST tendrías que inventar un E-value de corte y defenderlo; con `--cut_ga` el umbral es el de la base.
3. Los **clanes** resuelven los hits superpuestos de familias homólogas (LSU de arqueas, bacterias y eucariotas sobre el mismo locus).

**[autor]** usa exactamente esto, con los flags que recomienda Rfam.

### 3.2 Descarga y fijación de versión

Descarga una versión **numerada** del FTP de Rfam (`https://ftp.ebi.ac.uk/pub/databases/Rfam/<VERSION>/`), nunca `CURRENT`, que cambia sin avisar:

```bash
V=<VERSION>                      # p. ej. la última numerada; anótala
B=https://ftp.ebi.ac.uk/pub/databases/Rfam/$V
curl -L -O $B/Rfam.cm.gz
curl -L -O $B/Rfam.clanin
curl -L -O $B/database_files/family.txt.gz   # tipo de cada familia
curl -L -O $B/database_files/family.sql      # nombres de columna de family.txt
gunzip Rfam.cm.gz && cmpress Rfam.cm
shasum -a 256 Rfam.cm Rfam.clanin family.txt.gz > rfam.sha256
```

### 3.3 Correr `cmscan`

```bash
Z=$(esl-seqstat genoma.fa | awk '/^Total # residues/ {printf "%.6f", 2*$4/1e6}')
cmscan -Z "$Z" --cut_ga --rfam --nohmmonly --cpu 8 \
  --tblout rfam.tblout --fmt 2 --clanin Rfam.clanin \
  Rfam.cm genoma.fa > rfam.cmscan
```

- `--cut_ga`: reporta e incluye por el umbral GA de cada familia. Con esto el E-value **no decide nada**; `-Z` solo cambia el E-value que se imprime. En el ejemplo oficial de Rfam, `Z = 5.874406` para un genoma de 2.94 Mb: el doble del largo en Mb, porque se buscan las dos hebras. Fíjalo así para que los E-values sean comparables entre organismos.
- `--rfam`: filtros rápidos, los mismos que usa Rfam. `--nohmmonly`: todas las familias en modo CM, porque los GA se calibraron así.
- `--fmt 2` con `--clanin`: agrega las columnas de superposición (`olp`, etc.).
- Tiempo: el tutorial de Infernal estima de varios minutos a ~30 min para un genoma de 2.9 Mb. Escala con el largo: un hongo de ~40 Mb son horas; una planta de cientos de Mb, del orden de días; un mamífero no es viable en un portátil.

**[D2] Genoma entero o solo los loci.** Alternativa: extraer cada locus ± un flanco (p. ej. 200 nt) a un FASTA y correr `cmscan` sobre eso (con el mismo `-Z` del genoma). Es órdenes de magnitud más rápido. Pierdes la distancia al RNA estructural más cercano fuera del flanco, y los hits cortados en el borde salen como truncados (columna `trunc`): consérvalos. Recomendación: genoma entero en los tres hongos (barato, y te sirve también para el QC de rRNA del Paso 7); loci + flanco en plantas y animales, con el flanco declarado.

### 3.4 Leer el `tblout` en R

Formato 2: 27 campos separados por espacios y una descripción libre al final (que trae espacios). Ojo con el orden: **en `cmscan` el *target* es el modelo (la familia) y el *query* es tu secuencia**; en `cmsearch` es al revés.

| # | campo | uso |
| :-- | :-- | :-- |
| 2-3 | `target name`, `accession` | familia (`RF00005`, ...) |
| 4 | `query name` | tu cromosoma o scaffold |
| 6 | `clan name` | |
| 10-11 | `seq from`, `seq to` | 1-based inclusive; en hebra `-`, `seq from > seq to` |
| 12 | `strand` | |
| 13 | `trunc` | hit truncado en un borde |
| 17-18 | `score`, `E-value` | |
| 19 | `inc` | `!` = sobre el umbral de inclusión |
| 20 | `olp` | `*` sin superposición; `^` superpuesto pero el mejor; `=` superpuesto con uno mejor que es `^` |
| 27+ | `description of target` | texto libre |

```r
# R/rfam.R
leer_cmscan_tblout <- function(ruta, seqinfo) {
  # 1. readLines(); descarta las que empiezan con '#'.
  # 2. Parte cada línea en los primeros 26 tokens + el resto como descripción
  #    (no uses read.table: la descripción trae espacios).
  # 3. Aserción: ninguna línea con menos de 27 campos (un tblout cortado a mitad
  #    de escritura se ve así).
  # 4. Descarta olp == "=" (la documentación de Infernal y de Rfam lo indican:
  #    es un hit peor superpuesto a uno mejor del mismo clan).
  # 5. start = pmin(seq_from, seq_to); end = pmax(...). GRanges con strand.
  # 6. seqnames ⊆ seqinfo; end <= seqlengths.
  # 7. Devuelve GRanges con mcols: familia, acc, clan, score, evalue, trunc, olp.
  stop("por implementar")
}
```

### 3.5 Qué cuenta como "RNA estructural" [D3]

**Trampa central: Rfam tiene familias de miRNA.** Si excluyes cualquier hit de Rfam, excluyes los miRNA conocidos de plantas y animales, que son justo tus positivos. Hay que clasificar por **tipo de familia**, no por "tiene hit".

El tipo está en la tabla `family` del volcado de Rfam (`family.txt.gz`; los nombres de columna están en `family.sql`, al lado): una cadena como `Gene; rRNA;`, `Gene; tRNA;`, `Gene; snRNA; snoRNA; CD-box;`, `Gene; miRNA;`, `Cis-reg; riboswitch;`. Arma `config/rfam_tipos.tsv` asignando cada tipo **presente en tus hits** a una categoría:

| Tipo de Rfam (prefijo) | Categoría | ¿Excluye? |
| :-- | :-- | :-- |
| `Gene; rRNA;` | `rRNA` | sí |
| `Gene; tRNA;` | `tRNA` | sí |
| `Gene; snRNA;` (splicing, snoRNA CD-box, HACA-box, scaRNA) | `snRNA`/`snoRNA` | sí |
| `Gene; ribozyme;` (RNasa P, RNasa MRP, ...) | `ribozima` | sí |
| `Gene;` a secas (SRP, 7SK, Y RNA, telomerasa, ...) | revisar familia por familia | casi siempre sí |
| `Gene; miRNA;` | `miRNA` | **no**: es un control positivo |
| `Gene; lncRNA;`, `Gene; antisense;` | revisar | decide |
| `Cis-reg; ...` | elemento en un mRNA | no |
| `Intron; ...` | intrón autocatalítico | decide (en hongos: intrones de grupo I mitocondriales) |

```r
clasificar_rfam <- function(hits, family_tsv, rfam_tipos_tsv) {
  # 1. Une hits con family por accession: relationship = "many-to-one",
  #    unmatched = "error" (toda familia con hit tiene que estar en family).
  # 2. Une el tipo con rfam_tipos.tsv: si aparece un tipo sin categoría
  #    asignada, stop() nombrándolo. Así un tipo nuevo de otra versión de Rfam
  #    no cae en "no excluye" por omisión.
  # 3. Devuelve hits con columnas tipo, categoria, excluye (lógico).
  stop("por implementar")
}
```

**[autor]** clasificaba por subcadenas del nombre de la familia (`tRNA`, `rRNA`, `sno`, `snR`, `U2`-`U6`). Eso deja afuera las familias `SNORD`/`SNORA` (mayúsculas: `sno` no coincide) y mete a U3, que es un snoRNA, entre los espliceosomales. Con el campo de tipo no pasa.

En animales, los SINE derivados de tRNA y de RNA 7SL (los B1 y B2 de ratón, por ejemplo) pueden dar hits a los modelos de tRNA y de SRP: espera que esas exclusiones se superpongan con las de TE, y registra los dos motivos (Paso 13).

**Control.** Por organismo: hits por categoría. Si el GFF trae genes de tRNA (las anotaciones RefSeq los traen, hechos con tRNAscan-SE), calcula qué fracción de esos tRNA solapa un hit `tRNA` de Rfam: tiene que ser casi total. En un hongo cuyo ensamblado incluye el rDNA tienen que aparecer 5S, 5.8S, SSU y LSU. En *A. thaliana*, los hits `miRNA` tienen que caer sobre loci *MIR* conocidos, y ninguno debe quedar marcado como excluyente.

## Paso 4. Anotación de transposones

**Entra:** `genoma.fa` (y la CDS del organismo, para EDTA). **Sale:** `datos/<org>/te.gff3` (o el `rmsk` de UCSC) y su filtro de clases.

### 4.1 De dónde sacarla, por organismo [D4]

| org | genoma (≈) | recomendado | alternativa | ojo |
| :-- | :-- | :-- | :-- | :-- |
| *F. graminearum* | 36 Mb | de novo: EDTA (`--cds`) o EarlGrey | | genoma pobre en TE (atribuido a RIP): un % alto de TE es señal de que la librería trae genes |
| *S. sclerotiorum* | 39 Mb | de novo | | |
| *C. cinerea* | 37 Mb | de novo | | |
| *A. thaliana* | 120 Mb | la anotación existente de TAIR10 / Araport11, que trae `transposable_element` | EDTA | `transposable_element_gene` es un **gen** en el GFF: decide si cuenta como CDS o como TE |
| *P. persica* | 227 Mb | la existente si es **del mismo ensamblado** que usaste | EDTA (días) | |
| *P. patens* | 470 Mb | la existente del mismo ensamblado | EDTA (días) | |
| *D. melanogaster*, *D. rerio*, *M. musculus* | 0.14 / 1.4 / 2.7 Gb | RepeatMasker de UCSC (`rmsk` de dm6, danRer11, mm39) | | nombres `chr1`: tradúcelos (Paso 2.2) |

Usar anotaciones de origen distinto por organismo es una **heterogeneidad metodológica**: va declarada en métodos, con la fuente de cada una.

Un genoma *soft-masked* (minúsculas) de Ensembl o Phytozome **no** es una anotación de TE: enmascara también repeticiones simples y de baja complejidad. Sirve como máscara de repetidos, no como "este locus es un TE".

### 4.2 De novo con EDTA

```bash
# EDTA exige nombres de secuencia cortos (<= 13 caracteres) y simples.
# Los RefSeq de scaffold (NW_xxxxxxxxx.1) tienen 14: renombra y guarda la tabla.
awk '/^>/ {n++; split(substr($0, 2), a, " ")
            printf(">s%05d\n", n) > "genoma.cortos.fa"
            printf("%s\ts%05d\n", a[1], n) > "nombres.tsv"; next}
     {print > "genoma.cortos.fa"}' genoma.fa
docker run --platform linux/amd64 -v "$PWD":/in -w /in quay.io/biocontainers/edta:<tag> \
  EDTA.pl --genome genoma.cortos.fa --cds cds.fa --sensitive 1 --anno 1 --threads 6
# salida: genoma.cortos.fa.mod.EDTA.TEanno.gff3   (+ .TElib.fa, la librería)
```

- `--cds`: la CDS del organismo (sin intrones, UTR ni TE). EDTA saca de la librería lo que coincide con genes. **Sin esto, una familia multicopia de genes puede terminar anotada como TE**, y en el Paso 13 excluirías loci génicos como si fueran transposones.
- `--sensitive 1` corre RepeatModeler además de los detectores estructurales; `--anno 1` produce la anotación del genoma entero.
- En Docker solo se ve el directorio montado: los ficheros van en `$PWD` y se pasan sin ruta (ni symlinks).
- **[autor]** corrió EDTA con estos mismos flags sobre sus genomas de hongos.

### 4.3 De novo con EarlGrey (alternativa)

```bash
earlGrey -g genoma.fa -s fusgra -o te_fusgra -t 6
# salida: te_fusgra/fusgra_EarlGrey/fusgra_summaryFiles/fusgra.filteredRepeats.gff (+ .bed)
```

EarlGrey usa RepeatModeler2 + RepeatMasker con Dfam, y **hay que configurar las particiones de Dfam** antes de la primera corrida (el programa genera el script la primera vez). La versión importa: EarlGrey 7.5 usa Dfam 4.0; para reproducir análisis con Dfam 3.9, la 7.2.6. Anota versión y particiones. RepeatModeler2 es el paso lento: días en genomas grandes y repetitivos. **[autor]** lo corrió en un Mac con Docker y colima.

### 4.4 UCSC `rmsk` para los animales

`rmsk.txt.gz` de `goldenPath/<db>/database/` en UCSC. Columnas: `bin, swScore, milliDiv, milliDel, milliIns, genoName, genoStart, genoEnd, genoLeft, strand, repName, repClass, repFamily, repStart, repEnd, repLeft, id`. **`genoStart` es 0-based** (convención de tablas UCSC): el lector suma 1.

### 4.5 Qué clases cuentan [D5]

| Clase (RepeatMasker / EDTA) | ¿TE para excluir? |
| :-- | :-- |
| DNA, LTR, LINE, SINE, RC (Helitron), Retroposon | sí |
| Unknown | **decide**: en librerías de novo de hongos es mucho; incluye TE no clasificados y también genes multicopia o repetidos que no son TE |
| Simple_repeat, Low_complexity, Satellite | no (no son TE) |
| rRNA, tRNA, snRNA, scRNA, srpRNA | no aquí: eso es del Paso 3 |

Ponlo en `config/te_clases.tsv` y que el lector falle ante una clase sin asignar (mismo patrón que Rfam).

**Control.** Por organismo:

1. **Fracción del genoma cubierta por TE** (`sum(width(reduce(te)))` sobre el largo total). Busca el valor publicado para ese ensamblado y escríbelo **antes**. Si el tuyo es varias veces mayor, la librería trae algo que no es TE; si es casi cero en una planta, falló algo.
2. **Fracción de bases de CDS cubiertas por TE.** Tiene que ser baja. Si es alta, hay genes en la librería y vas a sobre-excluir.
3. **Ida y vuelta de nombres**: después de traducir con `nombres.tsv`, todo seqname está en el `.fai` y ningún `end` supera su largo.

## Paso 5. La tabla de librerías: de porcentajes a conteos

**Entra:** tu tabla (SRR, especie, profundidad cruda, % único, % multimapeo, % sin alinear, % alineado total) y los logs del alineador. **Sale:** `datos/librerias_conteos.tsv`, con **conteos** y una identidad que cierra.

Si rehiciste el alineamiento (Parte U), los conteos salen de `align/library_stats.txt` y de los conteos de cutadapt, y no hace falta inferir nada: §5.1 es para la tabla que ya tenías.

### 5.1 El problema de los porcentajes

Un porcentaje sin denominador declarado no se puede comparar entre librerías ni contra un umbral. Tus datos ya lo muestran: `SRR6516244` (*Fusarium*, Zeng2018) tiene **95.1% de multimapeo y 11.3% alineado**. Si "alineado" fuera único + multimapeado sobre el mismo total, eso es imposible. Cierra solo si los dos porcentajes usan denominadores distintos, o si "multimapeo" incluye reads que el alineador **suprimió** por superar el tope de posiciones (`bowtie -m`) y que no cuentan como alineados. Son tres lecturas distintas de la misma fila, y cada una cambia el diagnóstico.

### 5.2 La tabla canónica

Recalcula todo desde conteos, con una sola identidad:

| Columna | Definición |
| :-- | :-- |
| `n_crudo` | reads del `.sra` |
| `n_entrada` | reads que entraron al alineador (después del recorte 15-50) |
| `n_unico` | exactamente 1 alineamiento |
| `n_multi_colocado` | entre 2 y el tope, colocados en una posición |
| `n_suprimido` | más alineamientos que el tope; no colocados |
| `n_sin_alinear` | 0 alineamientos |

`n_entrada = n_unico + n_multi_colocado + n_suprimido + n_sin_alinear`, exacta, sin tolerancia.

De dónde salen:

- **bowtie1** imprime al terminar: `# reads processed`, `# reads with at least one reported alignment`, `# reads that failed to align` y `# reads with alignments suppressed due to -m`. Esas tres últimas suman la primera. Separar único de multi-colocado requiere contar desde el BAM.
- **YASMA align** deja conteos por categoría de alineamiento y por librería.
- **Desde el BAM**: cuenta **lecturas, no registros**. `samtools view -c` cuenta registros, y un read multimapeado puede tener varios (según el alineador, sin marcar como secundarios). Nombres distintos de reads alineados: `samtools view -F 0x4 lib.bam | cut -f1 | sort -u | wc -l`.

```r
# R/librerias.R
verificar_cierre <- function(lib) {
  # lib: una fila por corrida, con los conteos de 5.2.
  # 1. Exige enteros >= 0 y sin NA.
  # 2. Exige la identidad exacta; devuelve las filas que no cierran (no las arregla).
  # 3. Calcula las fracciones CON denominador explícito en el nombre:
  #    f_sin_alinear_de_entrada, f_multi_de_entrada, f_suprimido_de_entrada,
  #    f_unico_de_colocados, ...
  stop("por implementar")
}

interpretar_porcentajes <- function(tabla_pct) {
  # Solo si no hay conteos: prueba hipótesis de denominador y dice cuál cierra
  # (dentro del redondeo, +/- 0.2 puntos) para cada fila.
  #   H1: unico + multi + sin_alinear = 100            (todo sobre la entrada)
  #   H2: alineado = unico + multi; multi incluye suprimidos (no colocados)
  #   H3: multi es fracción de los alineados, no de la entrada
  # Devuelve, por fila, las hipótesis compatibles. Una fila compatible con
  # ninguna, o con dos que llevan a diagnósticos distintos, va a regenerarse
  # desde el log: no se usa con supuestos.
  stop("por implementar")
}
```

**Control.** El 100% de las filas cierra. Además, recalcula a mano dos librerías desde el BAM (una buena y una de Zeng2018) y compara con la tabla. Si alguna no coincide, la tabla de librerías no describe los BAM que tienes.

## Parte U · Del panel al BAM anotado (fuera de R)

Esta parte es el **upstream**: de la lista de organismos a `loci.txt` + BAM, que es lo
que entra al Paso 6. Va con letra (`U1`-`U6`) y no con número para no renumerar el resto
de la guía; `U` es de *upstream*.

**Dónde va en el tiempo.** Después del Paso 2 (que fija el genoma contra el que vas a
alinear) y antes del Paso 5 (cuyos conteos salen de acá). Los Pasos 3 y 4 (Rfam y TE)
solo necesitan el genoma, así que corren en paralelo mientras bajan y se alinean las
corridas. El Paso 2 pide que el `seqinfo` del FASTA coincida con el del BAM: esa
aserción recién se puede correr cuando el BAM existe, o sea al final de U5.

Nada de esto es R. Son programas de línea de comandos, y la mayoría del tiempo de la
tesis se va acá: un organismo de hongo son horas, un animal son días.

**Sobre los scripts que ya hay en este repo.** `scripts/trim.sh`, `scripts/align.sh` y
`scripts/fetch_runs.sh` automatizan U3-U5, pero están construidos para el panel anterior
y para Drive. Los comandos de acá abajo son autónomos a propósito: funcionan sin ellos, y
si decides reusarlos, revisa primero qué organismos y rutas tienen cableados.

## Paso U1. El panel y su registro

**Entra:** la decisión de qué nueve organismos. **Sale:** `config/organismos.tsv`, con un
renglón por organismo, su ensamblado fijado por accession y sha256, y el tamaño que
determina si entra en tu Mac.

### U1.1 Los nueve, y qué pide cada uno

| org | especie | reino | conjunto | genoma (≈) | RAM de `yasma align` | RAM de `yasma tradeoff` (3 libs) |
| :-- | :-- | :-- | :-- | --: | --: | --: |
| `fusgra` | *F. graminearum* | Fungi | aplicación | 36 Mb | 0.3 GB | 1.2 GB |
| `sclscl` | *S. sclerotiorum* | Fungi | aplicación | 39 Mb | 0.3 GB | 1.2 GB |
| `copcin` | *C. cinerea* | Fungi | aplicación | 37 Mb | 0.3 GB | 1.2 GB |
| `aratha` | *A. thaliana* | Plantae | aplicación | 120 Mb | 1.0 GB | 3.8 GB |
| `pruper` | *P. persica* | Plantae | aplicación | 227 Mb | 1.8 GB | 7.3 GB |
| `phypat` | *P. patens* | Plantae | aplicación | 470 Mb | 3.8 GB | 15 GB |
| `dromel` | *D. melanogaster* | Animalia | entrenamiento | 140 Mb | 1.1 GB | 4.5 GB |
| `danrer` | *D. rerio* | Animalia | entrenamiento | 1.4 Gb | 11 GB | 45 GB |
| `musmus` | *M. musculus* | Animalia | entrenamiento | 2.7 Gb | 22 GB | 86 GB |

Las dos columnas de RAM no son estimaciones a ojo: salen de leer qué reserva cada
programa **antes de leer un read**, y están justificadas en U5.3 y U6.3. Léelas ahora
porque cambian el plan: los tres hongos y *Arabidopsis* corren en cualquier portátil;
*P. patens* y los dos vertebrados no corren en un Mac de 16 GB sin tocar nada.

Como los tres de entrenamiento son justo los tres caros, decide esto antes de bajar un
solo fichero y no después de tres días de cómputo.

### U1.2 Qué ensamblado, y la trampa de los retirados

Un ensamblado se retira y nadie avisa. NCBI marca `suppressed` ensamblados que siguen
siendo descargables y siguen siendo los más citados de su especie. Bajarlo funciona sin
ningún error visible: alineas, anotas, y dos años después no puedes decir contra qué.

Antes de fijar cada uno:

```bash
datasets summary genome accession GCF_000240135.3 \
  | jq '.reports[0] | {acc: .accession, estado: .assembly_info.assembly_status,
                        nivel: .assembly_info.assembly_level,
                        cepa: .organism.infraspecific_names.strain,
                        largo: .assembly_stats.total_sequence_length,
                        n50: .assembly_stats.scaffold_n50}'
```

Un `assembly_status` distinto de `current` es un `NO`. Y la cepa puede no estar en
`.organism.infraspecific_names.strain`: NCBI también la publica en
`assembly_info.biosample.attributes[]` como `strain` o `isolate`. Una columna ausente se
lee como "no tiene cepa declarada", que es otra cosa.

**[D21] El ensamblado del paper o el vigente.** Para los tres hongos, el autor usó en su
proyecto posterior `GCF_000240135.3` (ASM24013v3) en *Fusarium*, `GCA_000146945.2`
(ASM14694v2) en *Sclerotinia* y `GCA_000182895.1` (CC3) en *Coprinopsis* **[autor]**. Usar
los mismos te ahorra el Paso 17.2 entero: las coordenadas del xlsx caen directo. Usar los
vigentes da mejor anotación pero te obliga a ubicar los 45 loci por secuencia. Recomendación:
**el del paper en los tres hongos**, porque la validación es lo que estás comprando, y el
vigente en los otros seis, donde no hay nada que reproducir. Decláralo: son dos criterios
distintos en el mismo trabajo.

### U1.3 El registro

Es el mismo `config/organismos.tsv` del Paso 2, con las columnas que el upstream necesita:

```text
org  especie  reino  conjunto  ensamblado  accession  fasta  gff  sha256_fasta  sha256_gff  fuente_gff  nota
```

`nota` dice **por qué** ese ensamblado y no otro: la frase que vas a necesitar en
métodos. Los `sha256` se calculan sobre el fichero comprimido tal como lo bajaste
(`shasum -a 256`), y ese es el ancla: el `.fna` descomprimido y los índices de bowtie son
derivados y no se respaldan.

**Control.** El largo total del FASTA (`esl-seqstat` o el `.fai`) coincide con el
`total_sequence_length` que publica NCBI para ese accession. Escribe el número de NCBI
**antes** de medir el tuyo. Y ninguno de los nueve está `suppressed`.

## Paso U2. Elegir los BioProjects

**Entra:** el panel. **Sale:** `config/proyectos.tsv` y `config/corridas.tsv`, con el
primario y el duplicado de cada organismo, y la evidencia de que cada proyecto es
sRNA-seq de verdad.

### U2.1 Dos estudios por organismo, y por qué no se mezclan

El Paso 14 (replicación) necesita **estudios independientes**: un locus replicado en dos
BioProjects distintos es mucho más defendible que uno que solo existe en un experimento.
Eso impone dos cosas:

1. **Mínimo dos BioProjects por organismo.** Con uno solo, ningún locus de ese organismo
   puede salir replicado, y su T1 es inalcanzable por construcción. Eso no es un
   resultado biológico, es una propiedad de tus datos: va declarado.
2. **Un proyecto YASMA por estudio**, en directorios separados. Si juntas las corridas de
   dos BioProjects en un solo proyecto, YASMA anota un solo conjunto de loci y la
   replicación deja de existir: pasa a ser "acordarse de filtrar por una columna", y el
   día que alguien no se acuerde, la validación es circular.

**[D22] Qué hacer cuando un organismo no tiene dos estudios usables.** Pasa, y el QC lo
empeora: si el segundo estudio de *Coprinopsis* es Lau2020 y el Paso 7 lo descarta, te
quedas con uno. Opciones: buscar un tercero, aceptar el organismo sin replicación (y
declarar que sus tiers están acotados a T2), o bajar la exigencia a "replicado entre
condiciones del mismo estudio", que es **otra cosa** y no se puede llamar igual.
Recomendación: la segunda, explícita en la tabla de salida como `replicado = NA` con
motivo, nunca como `FALSE`.

### U2.2 La etiqueta miente; el adaptador no

La ENA y el SRA declaran `library_strategy` y `library_source`, y los dos se equivocan en
las dos direcciones. Filtros que sí sirven, en orden:

| Filtro | Qué saca | Por qué |
| :-- | :-- | :-- |
| `library_source = TRANSCRIPTOMIC` | corridas GENOMIC mezcladas en el mismo BioProject | duro: un WGS no es sRNA-seq de ninguna manera |
| `library_layout = SINGLE` | el PAIRED de proyectos de RNA-Seq | un inserto de 22 nt no se secuencia en pares |
| medir dónde empieza el adaptador 3' | **mRNA etiquetado `miRNA-Seq`** | es el único que separa los dos casos |

Lo tercero es el que importa y es el que nadie hace. `avg_len` no distingue: un sRNA de
22 nt corrido en 2×150 da la misma longitud media que un mRNA. Lo único que separa un
inserto corto de uno largo es **a qué altura del read empieza el adaptador**: si el
inserto es corto, el secuenciador lee más allá y el adaptador aparece dentro del read; si
es largo, no aparece nunca.

La medición, sobre unas 20-40 mil lecturas de **una** corrida del proyecto:

```bash
fasterq-dump --concatenate-reads -Z -X 40000 SRRxxxxxxx 2>/dev/null \
  | awk 'NR % 4 == 2' > muestra.txt
```

y buscar en cada lectura la primera aparición de los prefijos de adaptador conocidos
(`TGGAATTCTCGGG` de RA3/NEBNext, `AGATCGGAAGAGC` universal de Illumina,
`TCGTATGCCGTCTTCTGCTTG` del small-RNA de 2011). La posición de ese prefijo **es** el
largo del inserto. Lo que tienes que mirar:

| Qué ves | Qué es |
| :-- | :-- |
| ≥ 80% de lecturas con adaptador, moda del inserto 20-24 nt | sRNA-seq |
| ~0% de adaptador, lecturas largas (≥ 50 nt) | **mRNA**: el inserto es más largo que el read |
| ~0% de adaptador, lecturas cortas y de largo casi fijo (30-36 nt) | **ya recortada**: el read *es* el inserto |

Los dos últimos se ven igual si solo miras el porcentaje de adaptador, y confundirlos
cuesta caro en las dos direcciones: tirar un proyecto bueno, o recortar mRNA y meterlo a
la anotación.

**Dos cosas que hacen fallar esta medición y no son de los datos:**

- **Un porcentaje sobre 5 lecturas no es una medición.** Si solo 5 de 20 000 tienen un
  prefijo, el "100% de los que tienen" es coincidencia al azar. Fija un mínimo absoluto
  (por ejemplo, ≥ 20% de las lecturas) antes de declarar que hay adaptador, y usa **el
  mismo umbral** para decir que no lo hay: si no, la tabla y el veredicto pueden
  contradecirse.
- **El prefijo que detecta no es la secuencia con la que se recorta.** `TGGAATTCTCGGG`
  identifica la familia RA3, que tiene decenas de variantes con índice; y
  `GATCGTCGGACTG` es el adaptador **5'**, así que encontrarlo significa dímero o quimera,
  no read-through, y pasárselo a cutadapt como `-a` es un error. Detecta con el prefijo,
  recorta con la secuencia completa del kit.

### U2.3 El registro de proyectos

```text
org  rol        bioproject   n_corridas  spots_M  adaptador_familia  adaptador_secuencia  adapt_pct  inserto_modal  veredicto  evidencia
fusgra primario PRJNA...     6           42.1     RA3                TGGAATTCTCGGGTGCCAAGG  0.94     22             sRNA-seq   registro/perfil/fusgra_PRJNA....txt
```

`rol` ∈ {`primario`, `duplicado`}. `evidencia` es la ruta al fichero con la medición, no
una afirmación.

**Control.** Los 18 proyectos (9 organismos × 2) tienen veredicto medido, no heredado de
la etiqueta. Y las corridas del manifiesto, sumadas por proyecto, coinciden con lo que
devolvió la ENA — no con lo que dice la página del BioProject, que es una estimación de
cuando se publicó.

## Paso U3. Descarga

**Entra:** `config/corridas.tsv`. **Sale:** un `.sra` por corrida, con su md5, y el fastq
volcado por tandas.

### U3.1 El camino, y las tres trampas

```bash
prefetch -O 80_sra/<org> SRRxxxxxxx
fasterq-dump --fasta -t "$TMPDIR" -O untrimmed/ 80_sra/<org>/SRRxxxxxxx
```

- **`prefetch` sale con código 0 sin dejar un `.sra`.** Les pasa a las corridas que no
  tienen *SRA Normalized Format*: baja un `.sralite` y termina contento. También sale 0
  cuando el resolver no encuentra nada. **No confíes en el código de salida: busca el
  fichero.** Y cuando no esté, imprime el log y lista el directorio de staging en vez de
  fallar mudo; un fallo que no se puede leer cuesta una corrida entera de diagnóstico.
- **`fasterq-dump` sin `-t` escribe temporales en el directorio actual**, y llegan a
  decenas de GB sin que nada avise hasta que se llena el disco.
- **SRA Lite guarda una sola calidad sintética para todas las bases.** Si alguna de tus
  corridas solo existe en ese formato, acéptala pero decláralo: cualquier filtro por
  calidad deja de ser comparable entre corridas. En este pipeline no molesta —`yasma trim`
  llama a cutadapt **sin `-q`** y `bowtie -v 1` cuenta desapareos e **ignora las
  calidades**— pero eso deja de ser verdad el día que alguien ponga `-q 20` o cambie a
  `bowtie -n`.

### U3.2 Cuánto disco

El fastq sin recortar de una corrida pesa, en bytes, del orden de `2 × bases + 35 ×
lecturas` (secuencia + calidades + cabeceras). Para el panel entero son centenares de GB,
y no hace falta tenerlos todos a la vez: **vuelca, recorta y borra el fastq sin recortar
por tandas**, con un presupuesto fijo (40 GB funciona bien). El `.sra` sí se guarda: es
chico comparado con el fastq, y volver a bajarlo depende de que el SRA siga sirviéndolo.

Si usas `yasma download`, ojo con dos cosas que no son obvias:

- con sra-tools ≥ 3 baja **FASTA, no FASTQ** (sin calidades) salvo `--include_quals`.
  Para este pipeline da igual, por lo de arriba, pero cambia el formato de los ficheros
  que todo lo demás espera;
- reintenta `prefetch` hasta 25 veces con espera creciente, lo que es bueno en una red
  mala y malo si la corrida sencillamente no existe: son 25 esperas antes de avisar.

**Control.** Dos, los dos baratos: el md5 de cada `.sra` guardado en un ledger, y
`vdb-dump --info SRRxxxxxxx | grep SEQ`, que da el número de lecturas del propio fichero,
comparado contra el `read_count` que declaró la ENA. Si difieren, la descarga quedó
incompleta y nada más te lo va a decir.

## Paso U4. Recorte

**Entra:** fastq/fasta sin recortar + la tabla de adaptadores de U2. **Sale:**
`trim/<RUN>.t.fq.gz` por corrida y los conteos de cutadapt.

### U4.1 Qué hace exactamente `yasma trim`

Es un envoltorio de cutadapt. La llamada, leída en v1.1.1:

```bash
cutadapt -a <adaptador> --minimum-length 15 --maximum-length 50 \
         -j <cores> -O 4 --max-n 0 --trimmed-only -o <out> <in>
```

Cuatro consecuencias que van en métodos y que **no** son las de `fastp`:

| Flag | Consecuencia |
| :-- | :-- |
| `--trimmed-only` | **descarta las lecturas sin adaptador**. La retención esperada es el `adapt_pct` que mediste en U2, no ~100% |
| `--max-n 0` | tira cualquier lectura con una `N` |
| `--minimum-length 15 --maximum-length 50` | la ventana del proyecto; coinciden con los defaults, pero pásalos explícitos: un default que cambie de versión no avisa |
| sin `-q` | **no hay filtro de calidad**, que es lo que cierra el asunto de SRA Lite |

La ventana es 15-50 y no 15-40: con 40 se truncan los tRF (30-40 nt) y los piRNA (24-32)
quedan sin margen. Como tus tres organismos de entrenamiento son animales, los piRNA
importan.

### U4.2 Los tres modos de falla silenciosa

Ninguno hace fallar a ningún programa.

1. **Adaptador equivocado → fichero casi vacío.** Con `--trimmed-only`, lo que no matchea
   se descarta: el `.t.fq.gz` sale con el 1% de las lecturas y el pipeline sigue en verde.
2. **Adaptador `"None"` → la librería desaparece.** `yasma trim` imprime *"no adapter
   identified, skipping"* y **no la suma** a `trimmed_libraries`: no hay error, y la
   corrida simplemente no está en el BAM.
3. **`PRE-TRIMMED` → no produce fichero nuevo.** Anota la ruta original como salida. O sea
   que esa librería **no pasa por la ventana 15-50** en el recorte; la aplica después
   `yasma align`, que descarta fuera de rango y con `N` al alinear (tag `XY:Z:F`). Si
   alineas con bowtie por tu cuenta, ese filtro no existe y hay que ponerlo aparte.

Por eso el adaptador **no se detecta en tiempo de corrida**: sale de la tabla de U2, y un
proyecto que no esté en la tabla tiene que hacer fallar el recorte. `yasma adapter`
existe, pero su criterio de `PRE-TRIMMED` es `read_length_freq < 0.8 and best_perc < 0.10`
—o sea, usa la **dispersión** del largo, no su magnitud—, así que una librería recortada a
un largo fijo le sale igual que mRNA: `None`, y la librería se pierde en silencio.

**[D23] Adaptador por proyecto o por corrida.** El kit es del proyecto, pero **un
BioProject puede mezclar kits**, y también puede traer un puñado de corridas ya recortadas
entre otras que no lo están. Una sola fila por proyecto las vacía sin avisar.
Recomendación: la tabla lleva columna `run`, donde `-` vale para todo el proyecto y una
fila con el RUN exacto le gana; mide por proyecto, y por corrida cuando `verificar` grite.

**Control, y es el que atrapa el caso 1.** Compara la retención **medida** (de los
conteos que imprime cutadapt) contra el `adapt_pct` que mediste en U2, corrida por
corrida. Por debajo del 5%: `VACIA`. Más de 15 puntos de diferencia: `DESVIADA`. Es el
único chequeo del recorte que distingue "este kit no era" de "este proyecto retiene poco".

Y uno más, de proceso: si el chequeo grita, **saca esas corridas del registro y vuelve a
recortarlas**. El recorte es idempotente: si no las sacas, las saltea para siempre.

## Paso U5. Alineamiento

**Entra:** librerías recortadas + el FASTA de U1. **Sale:** `align/alignment.bam`
ordenado, con `@RG` por corrida, y `align/library_stats.txt`.

### U5.1 Qué es `yasma align`

**No envuelve a ShortStack**, aunque el repositorio tenga un envoltorio con ese nombre:
está comentado en `__init__.py`, y lo que se registra es un **bowtie1 nativo con pesado
estilo ShortStack3**. Tres pasadas por librería:

| Pasada | Llamada | Qué hace con lo que no coloca |
| :-- | :-- | :-- |
| `unique` | `bowtie -v 1 -m 1 --best --strata` | lo que supera 1 posición va a `<RG>.max1.fq` |
| `multi` | `bowtie -v 1 -m 50 -a --best --strata` sobre ese fichero | lo que supera 50 va a `<RG>.max50.fq` |
| `over` | lee `<RG>.max50.fq` del disco | lo escribe al BAM como **no mapeado**, con `XY:Z:H` |

Los tags por lectura son lo que vas a leer en el Paso 5: `U` único, `P` multimapeado
colocado con peso, `R` colocado al azar sin peso, `Q` por encima de `--max_random`, `H`
por encima de `--max_multi`, `N` sin ningún alineamiento, `F` fuera de la ventana de largo
o con `N`.

**`-v 1` cuenta desapareos e ignora las calidades**, que es lo que vuelve inofensivo el
SRA Lite. Y `--max_multi` vale **50 por defecto**, así que el `-m 50` del diseño no
cuesta nada.

**[D24] `--max_multi` (50) y `--max_random` (3).** Subir `-m` inunda la anotación: medido
en un pez del panel anterior, al subirlo el 98.8% de lo que se recuperaba eran fragmentos
de tRNA de 34 nt exactos en cientos de copias génicas. Los tRF multimapean en cualquier
genoma, así que esto vale para tus tres animales. Recomendación: dejar 50, y si un
organismo da una fracción alineada anormalmente baja, **mirar la distribución de largos
antes de tocar `-m`**, no al revés.

### U5.2 Dos cosas del código que te van a morder

**(a) La etapa `over` levanta un bowtie que nadie lee.** `bowtie_generator` arma la
llamada en tres ramas, pero solo `unique` y `multi` le agregan flags; después hace el
`Popen` **sin mirar** en qué rama está. O sea que en `over` también arranca un bowtie: sin
`-v`, sin `-m`, sin `-S`, sobre la librería entera. Esa salida no se usa —la rama lee el
fichero del disco— y tampoco se espera, porque el `p.wait()` está dentro de un
`if mmap != 'over'`. El proceso queda vivo, bloqueado escribiendo a un pipe que nadie lee,
**con el índice del genoma entero en RAM, uno por librería y todos a la vez**. Con pocas
librerías y un genoma chico pasa desapercibido; con muchas librerías es un `Killed` al
96% del trabajo.

**(b) El pesado de los multimapeados no mide cobertura local.** `unique_d[ref]` es una
lista con un entero por base del cromosoma. En la pasada `unique`, por cada lectura
colocada hace:

```python
left  = a.query_alignment_start - half_locality      # half_locality = 25
right = a.query_alignment_end   + half_locality
for r in range(left, right):
    try: unique_d[a.reference_name][r] += 1
    except IndexError: pass
```

`query_alignment_start` y `query_alignment_end` de pysam son coordenadas **dentro de la
lectura** (0 y el largo, sin recorte blando), no en el genoma: comprobado. O sea que la
cobertura única se acumula siempre en las mismas posiciones del scaffold —las primeras
~46 bases— y los índices negativos de `range(-25, …)` no dan `IndexError` sino que entran
por el final de la lista. Después, en la pasada `multi`, el peso de cada alineamiento es
`max(unique_d[ref][query_alignment_start], unique_d[ref][query_alignment_end])`: el mismo
número para **todas** las posiciones de una lectura dentro de un mismo scaffold. Con pesos
iguales, si hay más de `--max_random` (3) posiciones la lectura se descarta (`XY:Z:Q`), y
si hay menos se sortea al azar (`XY:Z:R`); los pesos solo difieren cuando los
alineamientos caen en scaffolds distintos.

Esto está leído en v1.1.1 y no corrido de punta a punta, así que compruébalo en tus datos
antes de declararlo: toma del BAM las lecturas multimapeadas cuyas posiciones estén
**todas en un mismo cromosoma** y mira si alguna salió `XY:Z:P`. Si ninguna, el pesado no
está operando dentro de un cromosoma, y lo que decide a cuál locus va cada multimapeado es
el sorteo. Qué hacer con eso es tuyo —`--max_random` más alto coloca más al azar, más bajo
descarta más— pero no se puede declarar en métodos "pesado por cobertura única local" sin
haberlo verificado.

### U5.3 La RAM sale del genoma, no de los reads

```python
unique_d[ref] = [0] * int(length)      # un entero de Python por base del genoma
```

Son **8 bytes por base** (los punteros de la lista), y se arma entero **antes** de alinear
la primera lectura. No depende de cuántas lecturas haya ni de cuántas librerías: depende
solo del ensamblado. Sumale el índice de bowtie a `--offrate 3`, del orden de 1-2 GB en un
genoma de 1 Gb. De ahí sale la columna de U1.1, y de ahí sale que *M. musculus* pida ~22 GB
antes de empezar.

Tres consecuencias prácticas:

- **Un proyecto no se puede partir en varias llamadas.** `unique_d` se crea una sola vez y
  se acumula sobre **todas** las librerías del proyecto antes de que la etapa `multi` lo
  use. Partirlo no cambia la contabilidad: cambia a qué locus va cada multimapeado. La
  unidad reanudable es el proyecto entero.
- **Paralelizar dentro de una máquina no sirve.** bowtie ya corre con `-p <cores>`; dos
  proyectos a la vez se reparten los mismos núcleos y **suman las dos `unique_d`**. La
  unidad paralelizable es el proyecto entero en otra máquina.
- **Alinear contra el genoma equivocado no falla**: sale con código 0, escribe el BAM, y
  lo único que lo delata es la fracción alineada. Es el mismo modo de fallo que el
  adaptador equivocado, un paso más arriba.

### U5.4 El control, con dos columnas y no una

`align/library_stats.txt` trae los conteos por tag y por read group. Mira **dos**
fracciones, porque son diagnósticos opuestos y con una sola se leen igual:

| Fracción | Qué significa |
| :-- | :-- |
| colocado (`U` + `P` + `R`) **bajo** | algo falla, pero no dice qué: las dos filas siguientes lo separan |
| sin ningún alineamiento (`N`) **alto** | las lecturas **no son de este genoma**: huésped (experimento *in planta*), contaminación, adaptador mal recortado, o ensamblado equivocado |
| por encima de `-m` (`H`) **alto** | el genoma **es** este, pero las lecturas son de secuencia repetida: rDNA, tRF, TE |

`U + P + R + Q + H + N + F` suma el total, así que "colocado" y "sin alinear" no suman
100 y no tienen por qué. Un caso real del panel anterior: 17.2% colocado y **67.1% sin
ningún alineamiento**, que pasó como aceptable porque el único umbral miraba lo colocado.
No era el genoma —contra un ensamblado equivocado bowtie da ~0%, no 33%— sino un
experimento de tejido infectado, donde la mayoría de la librería es del huésped.

Dos chequeos más que valen lo que cuestan: que **cada corrida del manifiesto tenga su
`@RG` en el BAM** (una librería que no llegó desaparece del análisis sin ruido, y
`tradeoff` agrega por read group), y la fracción alineada por corrida y no solo por
proyecto.

## Paso U6. Anotación con YASMA

**Entra:** el BAM. **Sale:** `tradeoff*/loci.txt`, `loci.gff3`, `reads.txt`, `stats.txt`.

### U6.1 Un proyecto por estudio, y qué librerías definen los loci

El directorio de proyecto **es** la unidad de `yasma tradeoff`. Dieciocho directorios,
`<org>_<rol>/`, no nueve.

Dentro de un proyecto, las corridas se agrupan en **condiciones** (tejido, genotipo,
tiempo) y `--annotation_conditions` dice cuáles definen los loci. Si no pasas ninguna,
YASMA usa **todas**, que casi nunca es lo que quieres: un mutante de Dicer entre las
librerías de anotación define loci con el material que justamente falta.

**[D25] Qué librerías anotan.** El autor, en su proyecto posterior, anota con **una sola
condición** por proyecto (`annotation_conditions: ["A"]` o `["B"]`) y deja el resto para
medir **[autor]**. Recomendación: anotar con las silvestres / control, y declarar cuáles
fueron. Tiene un efecto que se nota en la RAM, abajo.

### U6.2 Lo que decide el conjunto de loci

Los defaults de `tradeoff` no son neutrales. Los que más mueven el resultado:

| Opción | Default | Qué hace |
| :-- | :-- | :-- |
| `--genome_scaling_factor` | 0.4 | pondera "espacio genómico anotado" contra "lecturas anotadas" al elegir el umbral de profundidad |
| `--merge_dist` | 500 | fusiona regiones a menos de esa distancia |
| `--min_abundance` | 50 | piso absoluto de lecturas por locus |
| `--min_abundance_density` | 100 | piso de lecturas por cada 1000 nt de locus |
| `--min_complexity` | 10 | piso de secuencias distintas por cada 1000 nt |
| `--max_skew` | 0.9 | descarta loci dominados por una sola secuencia… |
| `--skew_ignore_range` | `20-24` | …salvo si su clase de tamaño cae ahí (solo con `--override_skew`, que viene activado) |
| `--min_size` | 19 | descarta loci cuya clase dominante es más corta |
| `--min_length` / `--max_length` | 15 / 30 | **no filtran lecturas**: el filtro por largo está comentado en v1.1.1 y `sizecall` usa 15-30 fijo |

Esa última fila importa: parece que el default de 30 contradice tu ventana de 50, y no la
toca —las lecturas de 31-50 siguen contando para cobertura, profundidad y RNA
mayoritario—. Igual pásalo explícito como 50, porque `tradeoff` lo escribe en
`inputs.json` y en `params.json`, y un 30 ahí se lee como un filtro que no existe.

### U6.3 La RAM, otra vez, y por qué acá es peor

```python
pos_size_d[chrom] = [None] * chrom_length
pos_d[chrom]      = np.zeros((chrom_length, n_condiciones, max_libs, 2), dtype='uint32')
```

Reservado **por cromosoma y antes de leer una lectura**. En total: `8 × bases ×
condiciones_de_anotación × max_libs` bytes para `pos_d`, más 8 bytes por base para
`pos_size_d`, más un par de arreglos de cobertura. `max_libs` es el número de librerías de
la **condición más grande**, no el total: ahí está la palanca de [D25]. De ahí sale la
última columna de U1.1 — y de ahí sale que *P. patens* y los dos vertebrados no entren en
un portátil.

La salida es idéntica si guardas solo las posiciones con lecturas en vez del arreglo
denso; en este repo está `scripts/tradeoff_parche.py`, escrito justo para eso y comprobado
byte a byte contra el original. Si lo usas, compruébalo tú también: la igualdad byte a byte
sobre un BAM real es el único control que sirve.

### U6.4 Qué significa la salida, y el control

Las columnas de `loci.txt` están desmenuzadas en el Paso 6.1, que es donde vas a
necesitarlas. Acá, los tres controles de que la anotación hizo lo que crees:

1. **`stats.txt`**: qué fracción de las lecturas alineadas quedó dentro de loci. Un valor
   muy bajo dice que el umbral de profundidad se eligió sobre una librería dominada por
   otra cosa; uno del 100% dice que no filtró nada.
2. **Número de loci por organismo**, comparado entre el primario y el duplicado. Un factor
   de diez entre dos estudios del mismo organismo es profundidad o es una librería mala
   que entró, y en los dos casos hay que mirarlo antes de seguir.
3. **`loci.gff3` contra `loci.txt`**: el GFF trae **el mismo número de inicio** que el
   `.txt` (solo lo sube a 1 si es 0), así que leído como GFF cada locus mide 1 nt de más.
   Lee `loci.txt`, y si lees el GFF, comprueba `width == Length`.

**[D26] Anotar por estudio o todo junto.** Juntar da más profundidad y loci más
estables; separar es lo único que permite medir replicación. Recomendación: **separar**,
que es lo que pide el Paso 14, y usar el conjunto junto —si lo quieres— solo como
descripción, nunca como entrada de los tiers.

## Parte B · Construir

## Paso 6. Lectores con aserciones

**Regla: las conversiones de coordenadas y de nombres ocurren solo en los lectores.** Adentro del pipeline todo es 1-based cerrado (`GRanges`), con los nombres de secuencia del FASTA contra el que alineaste. Un lector que no puede afirmar algo, falla; no adivina.

| Lector | Entrada | Conversión | Aserciones mínimas |
| :-- | :-- | :-- | :-- |
| `leer_loci_yasma()` | `loci.txt` | `Locus` → `GRanges` con la base medida en 6.2 | `Name` único; `width == Length` en el 100%; seqnames ⊆ `seqinfo`; la MAS en su locus y `Reads` reproducido (6.2) |
| `leer_genes()` | `genes.gff3` | `makeTxDbFromGFF` | seqnames ⊆ `seqinfo`; número de genes codificantes dentro de lo esperado |
| `leer_te()` | GFF / BED / `rmsk` | +1 al inicio si es BED o UCSC | clases todas asignadas en `te_clases.tsv`; nombres traducidos |
| `leer_cmscan_tblout()` | `rfam.tblout` | `seq from/to` → inicio ≤ fin | 27 campos por línea; tipos todos asignados (Paso 3) |
| `leer_librerias()` | `librerias_conteos.tsv` | — | identidad del Paso 5 |
| `leer_referencia_johnson()` | xlsx | Paso 17 | Paso 17 |

### 6.1 Qué significa cada columna de `loci.txt` (YASMA v1.1.1)

Leído en el código (`generics.py`, `assessClass`). Si usas otra versión, vuelve a mirarlo: los nombres engañan.

| Columna | Qué es en realidad | Trampa |
| :-- | :-- | :-- |
| `Locus` | `cromosoma:inicio-fin`; `Length = fin − inicio` | el código sugiere 0-based semiabierto (también cuenta reads con `fetch` de pysam, que es 0-based). **Mídelo** (6.2) |
| `Reads` | reads mapeados de las librerías de la anotación que **solapan** `[inicio, fin)` (`fetch` de pysam) | incluye multimapeados colocados; un read que solapa dos loci cuenta en los dos |
| `UniqueReads` | **número de secuencias distintas** del locus | **no** son reads de mapeo único. Renómbrala al leer (`n_secuencias_distintas`) |
| `FracTop` | fracción en la hebra `+` de los reads cuyo **punto medio** cae en `[inicio, fin)` | **otro conjunto de reads que `Reads`**: un read que solapa el borde cuenta en `Reads` y puede no contar acá. Lo mismo `sizecall`. Los multimapeados la empujan a 0.5 en repeticiones invertidas (Paso 9) |
| `Strand` | `+` si `FracTop > 0.8`, `-` si `< 0.2`, si no `.` | |
| `MajorRNA` | secuencia más abundante, **en alfabeto RNA (U) y en la orientación del read** (el sRNA tal como se secuenció) | para buscarla en el genoma: U→T, y en hebra `-`, en el reverso complementario |
| `MajorRNAReads` | lecturas de esa secuencia | |
| `Complexity` | secuencias distintas / largo del locus | no es secuencias distintas / reads |
| `skew` | `MajorRNAReads / Reads` | |
| `Gap` | distancia al locus anterior | |
| `sizecall` | clase(s) de tamaño dominante(s), p. ej. `21_22`; con `N` no hay clase | YASMA no evalúa horquilla en loci sin hebra ni con `N` |

El `loci.gff3` que escribe la misma función usa **el mismo número de inicio** (salvo que lo sube a 1 si es 0). Si lo lees como GFF (1-based), cada locus sale con 1 nt de más en el extremo 5'. Lee `loci.txt`, o comprueba `width == Length` sobre lo que leas.

```r
# R/lectores.R
leer_loci_yasma <- function(ruta, org, estudio, seqinfo, base_inicio) {
  # base_inicio: 0 o 1, decidido por diagnosticar_base() (6.2), no supuesto.
  # 1. readr::read_tsv con col_types explícitos (MajorRNA character, FracTop double,
  #    sizecall character: "21_22" no es un número).
  # 2. Parte Locus con una regex anclada: ^(.+):(\d+)-(\d+)$  (el nombre del
  #    cromosoma puede traer ':'; por eso .+ codicioso y el ancla final).
  # 3. start = inicio + (1 - base_inicio); end = fin.
  # 4. locus_id = paste(org, estudio, Name, sep = ":"). Exige que sea único.
  # 5. Renombra UniqueReads -> n_secuencias_distintas; MajorRNA -> mas_rna;
  #    agrega mas_dna = chartr("U", "T", mas_rna).
  # 6. Aserciones: width == Length en el 100%; seqnames ⊆ seqinfo;
  #    end <= seqlengths.
  # 7. Devuelve un tibble (la tabla maestra empieza aquí).
  stop("por implementar")
}
```

### 6.2 Dos mediciones deciden la convención

Son dos preguntas distintas y cada una necesita su propia medición. Buscar la MAS en el locus no sirve para la base del inicio: con cualquier relleno, el nucleótido de diferencia queda adentro y las dos bases dan lo mismo.

**Orientación de la MAS**, y de paso que el FASTA es el que usó YASMA:

```r
diagnosticar_orientacion <- function(loci_crudos, fasta, relleno = 30) {
  # 1. GRanges del locus ± relleno, con cualquiera de las dos bases: el relleno
  #    absorbe la diferencia, y eso aísla la orientación.
  # 2. sec_mas   <- getSeq() en hebra "+".
  #    sec_hebra <- getSeq() en la hebra del locus (con Strand ".", las dos).
  # 3. Hipótesis "genoma": mas_dna aparece en sec_mas.
  #    Hipótesis "read":   mas_dna aparece en sec_hebra.
  #    stringi::stri_detect_fixed(secuencias, patrones), vectorizado por pares.
  # 4. Devuelve la fracción de loci donde aparece, por hipótesis Y por hebra del
  #    locus: en "+" las dos hipótesis coinciden; deciden los loci en "-".
  stop("por implementar")
}
```

**Base del inicio.** Un nucleótido no se ve buscando secuencias, pero sí contando reads. YASMA v1.1.1 calcula `Reads` con `fetch(chrom, inicio, fin)` de pysam: reads mapeados, de las librerías de la anotación, que **solapan** el intervalo. Reprodúcelo con las dos convenciones:

```r
diagnosticar_base <- function(loci_crudos, bam, libs_anotacion, n = 500, semilla) {
  # 1. Muestra n loci con set.seed(semilla); anota la semilla.
  # 2. Por convención: base 0 -> [inicio + 1, fin]; base 1 -> [inicio, fin].
  # 3. Rsamtools::countBam(bam, param = ScanBamParam(which = gr,
  #      flag = scanBamFlag(isUnmappedQuery = FALSE),
  #      tagFilter = list(RG = libs_anotacion)))
  #    countBam consulta cada rango por separado: un read que solapa dos loci
  #    cuenta en los dos, igual que en YASMA.
  # 4. Devuelve, por convención, la fracción de loci con conteo == Reads y los
  #    locus_id que no coinciden.
  stop("por implementar")
}
```

**Control.** Orientación: en los loci en `-`, una hipótesis da casi el 100% y la otra casi nada; en los loci en `+`, las dos dan casi el 100%. Si no, el FASTA no es el que usó YASMA. Base: una convención reproduce `Reads` en el 100% de la muestra y la otra falla justo en los loci con un read que termina en el nucleótido de diferencia (el `inicio` leído como 1-based). Si **las dos** dan el 100%, ningún read de la muestra toca un borde: agranda la muestra. Si **ninguna** llega, estás contando con otra regla (otras librerías, un filtro de más) o con otro BAM. Comprueba en un locus que `tagFilter` filtra de verdad, contra `readGAlignments()` con el filtro hecho en R, y guarda las dos tablas en `registro/`: son la prueba de la convención que usaste.

### 6.3 Leer el BAM

```r
param <- Rsamtools::ScanBamParam(
  which = loci_gr,                         # solo lo que solapa loci
  what  = c("qname", "flag", "seq"),
  tag   = c("RG"))                         # + la marca de único/multi que tengas
ga <- GenomicAlignments::readGAlignments(bam, param = param)
```

- Con `which`, un read que solapa dos loci viene **dos veces**. Está bien si es lo que quieres (YASMA cuenta así), pero entonces no sumes reads entre loci como si fueran disjuntos.
- **El `SEQ` de un read en hebra `-` viene en la orientación del genoma.** El nucleótido 5' del sRNA es el complemento de la **última** base de `SEQ`. Arma un test con un read sintético en `-` y comprueba que te da el nt 5' correcto: es un error que no avisa y cambia la fracción de 5'U.
- **Único o multimapeado** depende de cómo alineaste: `yasma align` lo marca por read; con bowtie1 directo no hay `NH`, y lo tienes que deducir (registros por `qname`, o una pasada con `-m 1`).
- Con miles de loci, lee por cromosoma (un `which` por cromosoma) para no cargar todo de una vez.

## Paso 7. Etapa 1 · QC de librerías

**Entra:** `librerias_conteos.tsv`, BAMs, hits de Rfam (Paso 3). **Sale:** `salidas/librerias_qc.tsv` con estado y motivo, y la lista de excluidas.

### 7.1 Va antes de anotar, y excluir obliga a volver a anotar

YASMA define los loci con los reads de **todas** las librerías de la anotación. Una librería mala que entró ya dejó su marca: loci que solo existen por ella, perfiles de tamaño deformados. Si la excluyes después, **vuelve a correr la anotación sin ella**. Además cambia la replicación (Paso 14): si sacas el único otro estudio de un organismo, ningún locus de ese organismo puede quedar replicado.

### 7.2 Tres capas de métricas

| Capa | Métrica | Definición | Para qué |
| :-- | :-- | :-- | :-- |
| 1 · cantidad | `n_colocados` | `n_unico + n_multi_colocado` | profundidad efectiva: lo que de verdad entra a la anotación |
| 2 · composición | `f_sin_alinear` | `n_sin_alinear / n_entrada` | reads que no son de este genoma |
| | `f_multi` | `(n_multi_colocado + n_suprimido) / n_entrada` | reads de secuencias repetidas |
| | `f_suprimido` | `n_suprimido / n_entrada` | más copias que el tope |
| 3 · calidad de lo alineado | `f_20_24` | reads colocados de 20-24 nt / colocados de 15-50 | pico de sRNA |
| | `f_rrna`, `f_trna` | colocados que solapan hits `rRNA` / `tRNA` de Rfam | degradación |
| | `f_5U` | 5'U entre los colocados de 20-24 nt | carga en AGO |
| | `complejidad` | secuencias distintas / reads colocados | librería dominada por pocas secuencias |

La capa 1 es absoluta; las capas 2 y 3 son proporciones. Compara cada librería con las de **su mismo estudio** (mediana y MAD) **y** con las de otros estudios del mismo organismo: un estudio entero puede ser malo, y entonces la comparación interna no lo ve.

**[D6] Umbrales** (bloque `qc:` de `config.yaml`). Absolutos donde el número tiene sentido por sí mismo (la profundidad efectiva mínima para que un locus pueda alcanzar `min_reads`); relativos al estudio y al organismo para las proporciones, que dependen del tejido y del kit. Cada umbral lleva su motivo escrito y, para cada caso conocido, su margen (7.4).

### 7.3 Sin alinear y multimapeo son dos problemas distintos

| | Mucho sin alinear | Mucho multimapeo |
| :-- | :-- | :-- |
| Qué significa | los reads **no son de este genoma**, o no en esta forma | los reads **son** de este genoma, pero de secuencias repetidas |
| Causas típicas | RNA del huésped (*in planta*, co-cultivo), contaminación, adaptador mal recortado (kits con bases aleatorias en las puntas, dímeros), ensamblado equivocado | rRNA (arreglos de rDNA: RNA degradado), tRNA (tRF), TE (siRNA de TE: biología, frecuente en mutantes de RNAi) |
| Efecto en la anotación | **no entra**: solo baja la profundidad | **sí entra** (lo colocado): puede crear loci espurios o deformar perfiles |
| Cómo se diagnostica | muestra de reads sin alinear → colapsar → las 50 más abundantes; distribución de largos; prefijos de adaptador; alinear la muestra contra el genoma del huésped | de los multimapeados, qué fracción cae en rRNA/tRNA (Paso 3) y en TE (Paso 4); distribución de largos de esos reads |
| Cuándo la librería sirve igual | si lo que **sí** alinea tiene buena capa 3 y la profundidad efectiva alcanza | casi nunca si es rRNA; si es TE, decide según la pregunta |

Consecuencia práctica: **una librería con mucho multimapeo es más peligrosa para la anotación que una con mucho sin alinear**, porque lo multimapeado colocado sí produce loci.

### 7.4 Tus casos conocidos son el banco de pruebas

| Corridas | Datos | Estado esperado |
| :-- | :-- | :-- |
| *Coprinopsis* Lau2020: SRR9972089, SRR9972090, SRR9972092, SRR9972093 | 5.5%, 7.2%, 15.2%, 15.6% alineado; ~88% sin alinear en las dos primeras | `FALLA` |
| *Fusarium* Zeng2018: SRR6516244, SRR6516245 | 95.1% y 80.8% de multimapeo (11.3% alineado en la primera) | `FALLA` |
| *Coprinopsis* Lau2018 (6 corridas) | 49.5-61.8% alineado | `PASA` |
| *Sclerotinia* Xia2020 (6 corridas) | 18.3-22.8% alineado | `DUDOSA` hasta que decidas con evidencia (7.5) |

Un umbral **solo** de % alineado no puede separar Lau2020 de Xia2020 con margen: el peor de Xia2020 (18.3%) está a 2.7 puntos del mejor de Lau2020 (15.6%). Cualquier corte entre los dos queda a 1-2 puntos de algún caso. La decisión tiene que salir de **por qué** no alinean (7.3), no del porcentaje.

```r
# tests/testthat/test-qc.R
test_that("los casos conocidos caen donde tienen que caer", {
  lib <- leer_librerias(test_path("datos", "librerias_casos.tsv"))
  qc  <- evaluar_qc(lib, cfg_qc)
  estado <- setNames(qc$estado, qc$run)
  expect_true(all(estado[c("SRR9972089", "SRR9972090", "SRR9972092", "SRR9972093")] == "FALLA"))
  expect_true(all(estado[c("SRR6516244", "SRR6516245")] == "FALLA"))
  expect_true(all(estado[lau2018] == "PASA"))
  expect_true(all(estado[xia2020] == "DUDOSA"))
  expect_true(all(nzchar(qc$motivo[qc$estado != "PASA"])))   # nunca sin motivo
})
```

**Esto no es calibración, es regresión.** Si eliges los umbrales mirando estos 18 casos y después los usas como prueba, la prueba es circular. Escribe el motivo de cada umbral (una referencia, una distribución de todas tus librerías) y reporta el **margen**: para cada caso, a qué distancia queda del umbral que lo decide. Un caso que pasa por 0.3 puntos no está resuelto, está en la frontera.

### 7.5 Xia2020: ¿librería mala u organismo con mucho RNA no genómico? [D7]

1. Lee los metadatos del estudio (BioSample, paper): ¿es tejido infectado? ¿qué huésped?
2. Toma 50 000 reads sin alinear de cada corrida y alinéalos contra el genoma del huésped con los mismos parámetros. Escribe antes el resultado que esperarías si fuera *in planta* (la mayoría alinea al huésped).
3. Mira la capa 3 de lo que **sí** alineó al hongo: ¿pico en 20-24? ¿fracción de rRNA comparable a la de las librerías buenas del mismo organismo?
4. Decide y registra en `config/decisiones_librerias.tsv`: `run`, `estado_final`, `motivo`, `evidencia` (ruta al fichero con la medición), `fecha`.

Regla de diseño: **la función de QC nunca se pisa a sí misma.** Calcula su estado automático; la decisión manual va en otra columna; el estado final es el manual si existe, y las dos quedan en la salida.

```r
# R/qc.R
evaluar_qc <- function(lib, cfg_qc, decisiones = NULL) {
  # 1. Exige que cfg_qc no tenga NULL (cargar_config ya lo garantiza).
  # 2. Calcula las métricas de las tres capas con denominador explícito.
  # 3. Por métrica: valor, ok, motivo. Compara también contra la mediana del
  #    estudio (z robusto con MAD) y del organismo.
  # 4. estado_auto: FALLA si alguna regla dura falla; DUDOSA si alguna cae en la
  #    banda gris o si las capas se contradicen (capa 2 mala, capa 3 buena);
  #    PASA si no.
  # 5. Si hay decisión manual para el run: estado_final = la manual,
  #    y exige que traiga evidencia (ruta que existe).
  # 6. motivo: TODAS las reglas que fallaron, separadas por ";", no la primera.
  stop("por implementar")
}
```

**Control.** El test de 7.4 pasa. La tabla de márgenes está en `registro/`. Ninguna librería `FALLA` o `DUDOSA` sin motivo.

## Paso 8. Perfil de reads por locus

**Entra:** loci (Paso 6), BAM, librerías que pasaron el QC. **Sale:** dos tablas largas, `perfil` y `lecturas`.

| Tabla | Grano | Columnas |
| :-- | :-- | :-- |
| `perfil` | locus × largo × hebra × nt 5' × único × librería | `locus_id, largo, hebra, nt5, unico, lib, n` |
| `lecturas` | locus × posición exacta del read | `locus_id, start, end, hebra, n` (reads colapsados por coordenada) |

`perfil` alimenta hebra, tamaño y QC de capa 3; `lecturas` alimenta la detección de la hebra estrella (Paso 11) y los análisis posicionales.

```r
# R/perfil.R
perfil_reads <- function(bam, loci_gr, libs_validas, unico_de) {
  # unico_de: función que, dado el GAlignments, dice si cada read es único
  #           (depende de tu alineador; ver 6.3).
  # 1. Por cromosoma: readGAlignments con which = loci de ese cromosoma.
  # 2. Filtra por RG ∈ libs_validas (las que pasaron el QC).
  # 3. largo = qwidth; hebra = strand del alineamiento;
  #    nt5 = primera base de seq si "+", complemento de la última si "-".
  # 4. Asigna cada read a los loci que solapa (findOverlaps, ignore.strand = TRUE),
  #    con la misma regla que usó YASMA para contar.
  # 5. Cuenta con dplyr::count() a los dos granos de la tabla de arriba.
  stop("por implementar")
}
```

**Control.** Para cada locus, la suma de `n` en `perfil` (con las librerías de la anotación) tiene que ser igual a `Reads` de `loci.txt`. Si difiere, no estás mirando lo que YASMA miró: otro BAM, otras librerías, o un filtro de más. Es la comprobación que atrapa un BAM equivocado antes de que contamine todo lo que sigue.

## Paso 9. Hebra y tamaño

### 9.1 Hebra [D8]

`FracTop` de YASMA usa **todos** los reads. En una repetición invertida casi perfecta (el precursor de una horquilla de dsRNA largo, por ejemplo), un read del brazo 5' es idéntico al reverso complementario del brazo 3': alinea en las dos hebras, se reparte por mitades y `FracTop` cae cerca de 0.5. El locus sale sin hebra, y YASMA no evalúa horquilla en loci sin hebra. O sea: **justo las horquillas más perfectas pueden quedar sin evaluar**.

Calcula dos valores: `frac_top_todos` y `frac_top_unicos` (solo reads de mapeo único). Para comparar `frac_top_todos` con `FracTop` usa la regla de YASMA (6.1): solo los reads cuyo punto medio, `start − 1 + floor(qwidth / 2)` en 0-based, cae en `[inicio, fin)`. Con la regla de solape vas a ver diferencias en los loci con reads en los bordes, y no son un bug tuyo. Trade-off: con pocos reads únicos la estimación es ruidosa; exige un mínimo de reads únicos para usarla y, si no se alcanza, `NA` con motivo.

### 9.2 Tamaño [D9]

`f_20_24` = reads de 20-24 nt / reads de 15-50 nt del locus. Escribe el denominador en el nombre de la columna. Lo que significa depende del reino:

| Reino | Clases esperables | Consecuencia para el filtro 20-24 |
| :-- | :-- | :-- |
| Hongos | milRNA ~20-22 nt (varía por especie y por Dicer) | discrimina bien |
| Plantas | miRNA 21 (y 22); siRNA heterocromático **24** | un clúster de siRNA de 24 nt pasa el filtro de tamaño: lo tiene que separar la horquilla |
| Animales | miRNA ~22; piRNA 24-32 | los piRNA quedan a medias en la ventana |

```r
evaluar_hebra_tamano <- function(perfil, cfg) {
  # Por locus: frac_top_todos, frac_top_unicos, n_unicos, f_20_24,
  # largo modal. Luego hebra_valor / hebra_ok / hebra_motivo y
  # tamano_valor / tamano_ok / tamano_motivo según cfg.
  stop("por implementar")
}
```

**Control.** `frac_top_todos`, calculado con la regla del punto medio, coincide con `FracTop` (redondeado a 3 decimales) en el 100% de los loci. Cuenta cuántos loci cambian de "sin hebra" a "con hebra" al usar solo únicos, y mira 5 a mano en un visor (IGV): tienen que verse como horquillas, no como ruido.

## Paso 10. Ventanas y plegado

**Entra:** loci con hebra (o con hebra por únicos), su MAS y su posición. **Sale:** `ventanas` (una fila por ventana) y `pliegues` (estructura y MFE).

### 10.1 Ventanas ancladas en la MAS, no en el locus

Pliega alrededor de la MAS, no el locus entero. Así el largo del locus **no importa para el plegado**, y tu decisión de no poner techo de largo al locus no cambia este paso. Por cada MAS, dos orientaciones:

```text
MAS en el brazo 5':   [ MAS_inicio − corto ............ MAS_fin + largo ]
MAS en el brazo 3':   [ MAS_inicio − largo ............ MAS_fin + corto ]
```

con `corto` del orden de 15-20 nt y varios valores de `largo` [D10]:

| Reino | Precursor típico | `largo` a probar |
| :-- | :-- | :-- |
| Animales | pre-miRNA ~60-70 nt | 50, 80 |
| Hongos | variable y poco caracterizado | 60, 120, 200 |
| Plantas | muy variable: de ~60 a más de 300 nt | 60, 120, 250, 350 |

Trade-off: ventanas más largas recuperan precursores largos de plantas, pero aumentan la probabilidad de que la MAS se aparee con otra cosa (falso "estructura en el dúplex") y, al probar más ventanas, la probabilidad de encontrar *alguna* horquilla válida por azar. Esa tasa se mide en el Paso 20 con secuencias barajadas; no la adivines.

```r
# R/ventanas.R
armar_ventanas <- function(loci, seqinfo, cfg_horquilla) {
  # Por locus con MAS ubicada (Paso 6.2):
  # 1. Coordenadas genómicas de la MAS (hebra del locus).
  # 2. Para brazo ∈ {5p, 3p} y largo ∈ cfg$brazos_largos_nt: arma el intervalo
  #    en coordenadas del TRANSCRITO (de 5' a 3' en la hebra del locus) y
  #    tradúcelo a genómicas. En hebra "-" el 5' del transcrito es el END genómico.
  # 3. Recorta en los bordes del cromosoma (trim() con seqinfo) y guarda el
  #    recorte real: la ventana deja de ser simétrica.
  # 4. m1, m2 = posición de la MAS DENTRO de la ventana, 1-based, contadas desde
  #    el 5' del transcrito. En hebra "-" se cuentan desde el end de la ventana
  #    recortada, no desde el start.
  # 5. ventana_id = paste(locus_id, brazo, largo, sep = "|").
  stop("por implementar")
}
```

**Test que no puede faltar:** un locus en hebra `-` pegado al final de un cromosoma, donde la ventana queda recortada. Comprueba que `substr(secuencia_ventana, m1, m2)` es exactamente la MAS. Con la MAS centrada, un offset mal calculado da igual por simetría y el test pasa con el bug adentro.

### 10.2 RNAfold

```bash
RNAfold --noPS --jobs=4 < ventanas.fa > pliegues.txt     # --noLP según [D11]
```

- `--noPS`: si no, escribe un `.ps` por secuencia en el directorio actual.
- La salida, por ventana: `>id`, la secuencia (en U) y `estructura ( mfe)`. Parsea con una regex anclada sobre la tercera línea: `^([().]+)\s+\(\s*(-?[0-9.]+)\)$`.
- **[D11]** `--noLP` prohíbe pares aislados. Trade-off: estructuras más limpias y conservadoras contra la posibilidad de que el criterio del paper se haya calculado sin esa opción. Si no sabes qué usó el paper, prueba las dos sobre los 18 loci de *Fusarium* y quédate con la que reproduce mejor su veredicto de horquilla. Los otros 27 quedan para medir la concordancia sin haberlos usado para decidir (19.1).
- Desde R: `processx::run(cfg$rutas$rnafold, c("--noPS", "--jobs=4"), stdin = "ventanas.fa", stdout = "pliegues.txt", error_on_status = TRUE)`.

```r
leer_rnafold <- function(ruta, ventanas) {
  # 1. Lee de a 3 líneas. Exige que el número de bloques == nrow(ventanas).
  # 2. Exige nchar(estructura) == nchar(secuencia) en el 100%.
  # 3. Exige que la secuencia devuelta (U→T) sea idéntica a la que mandaste:
  #    atrapa ventanas desalineadas con sus ids.
  # 4. Devuelve ventana_id, estructura, mfe, mfe_por_nt = mfe / largo.
  stop("por implementar")
}
```

**Control.** Uno de los loci T1 de Johnson (Paso 17) pliega en horquilla con la MAS apareada. Las MFE son negativas o cero, nunca positivas.

## Paso 11. Del dot-bracket al dúplex, y al veredicto

**Entra:** `ventanas` + `pliegues` + `lecturas`. **Sale:** por ventana, el dúplex y su veredicto; por locus, `horquilla_valida`, `modo_falla` y `confirmado`.

### 11.1 Los tres modos de falla del paper, hechos operativos [paper]

| Modo (Johnson) | Lectura operativa | Qué se mide |
| :-- | :-- | :-- |
| *no valid hairpin recovered* | en ninguna ventana la MAS forma un dúplex con un único brazo opuesto | `frac_mas_apareada` bajo el mínimo, o sin pares |
| *secondary structure in duplex* | la MAS (o su estrella) se aparea consigo misma o con una tercera región | `autoapareo`, `lados_mixtos`, `estrella_comprometida` |
| *> 20 mismatches* | dúplex formado, pero con **más de 20 bases sin aparear en la región de apareamiento** | `n_sin_aparear` |

### 11.2 Del dot-bracket a la tabla de pares

Con la estructura `s` de largo `L`, `pt[i] = j` si `i` se aparea con `j`, y `0` si no. Se arma con una pila: `(` apila `i`; `)` desapila `j` y fija `pt[i] = j`, `pt[j] = i`. La MFE de RNAfold no tiene pseudonudos, así que una pila basta. Al final la pila tiene que quedar vacía: si no, la estructura está mal leída.

### 11.3 Evaluar el dúplex en una ventana

Con la MAS en `[m1, m2]` (coordenadas de la ventana):

1. `apareadas` = posiciones de la MAS con `pt > 0`; `socios` = sus `pt`.
2. `frac_mas_apareada = length(apareadas) / (m2 − m1 + 1)`.
3. `autoapareo`: algún socio cae dentro de `[m1, m2]` (la MAS forma su propia horquilla).
4. Lado: todos los socios `> m2` → MAS en el brazo 5'; todos `< m1` → brazo 3'; mezclados → `lados_mixtos` (la MAS cruza dos hélices).
5. Estrella: `[s1, s2] = [min(socios), max(socios)]`.
6. `estrella_comprometida`: alguna posición de `[s1, s2]` se aparea con algo fuera de `[m1, m2]`.
7. `n_sin_aparear` = posiciones con `pt == 0` en `[m1, m2] ∪ [s1, s2]`.

**[D12] tres detalles que cambian el resultado:**

- **Mínimo de apareamiento.** El criterio "≤ 20 sin aparear" solo, acepta una MAS de 21 nt con 2 bases apareadas: tendría ~19 sin aparear y pasaría. Hace falta un mínimo de `frac_mas_apareada` para decir que hay dúplex; si no se alcanza, el modo es *no valid hairpin*.
- **Qué región cuenta.** MAS + estrella (como arriba), o además los 2 nt de saliente 3' de cada lado. Con 20 de umbral la diferencia es chica, pero en la frontera decide.
- **Precedencia de modos.** Una ventana puede tener estructura en el dúplex **y** más de 20 sin aparear. ¿Qué modo informas? El xlsx de Johnson trae el valor de cada criterio: mira qué modo asignó a los loci que fallan y ordena tu precedencia para reproducirlo.

```r
# R/horquilla.R
pares_desde_dotbracket <- function(estructura) {
  # Devuelve el vector pt (enteros, largo = nchar). stop() si la pila no
  # queda vacía o si aparece un carácter que no sea ( ) .
  stop("por implementar")
}

evaluar_duplex <- function(pt, m1, m2, cfg) {
  # Devuelve una lista: brazo, frac_mas_apareada, autoapareo, lados_mixtos,
  # s1, s2, estrella_comprometida, n_sin_aparear, veredicto.
  # veredicto ∈ {"valida", "sin_horquilla", "estructura_en_duplex",
  #              "exceso_sin_aparear"}, con la precedencia de [D12].
  stop("por implementar")
}

veredicto_locus <- function(duplex_por_ventana) {
  # Por locus: horquilla_valida = alguna ventana "valida".
  # Ventana elegida: la válida con menos n_sin_aparear (desempate: MFE/nt);
  # si ninguna es válida, la "menos mala" según la precedencia de [D12], y su
  # veredicto es el modo_falla del locus. Guarda qué ventana fue (ventana_id).
  stop("por implementar")
}
```

### 11.4 Tests con estructuras armadas a mano

Escríbelos **antes** de `evaluar_duplex()`. Posiciones 1-based.

| Caso | Estructura (ventana de 30 nt) | MAS | Esperado |
| :-- | :-- | :-- | :-- |
| horquilla perfecta, brazo 5' | `..((((((((((....))))))))))....` | 3-12 | `valida`, brazo 5p, estrella 17-26, 0 sin aparear |
| horquilla perfecta, brazo 3' | `....((((((((((....))))))))))..` | 19-28 | `valida`, brazo 3p, estrella 5-14 |
| MAS sin aparear | `..............................` | 3-12 | `sin_horquilla` |
| MAS que se pliega sola | `((((....))))..................` | 1-12 | `estructura_en_duplex` (autoapareo) |
| MAS que cruza dos hélices | `((((...))))((((...))))........` | 8-15 | `estructura_en_duplex` (lados mixtos) |

Y dos que tienes que construir con largo real (MAS de 21 nt): uno con exactamente 20 bases sin aparear en la región (pasa) y otro con 21 (no pasa). **La frontera es lo que suele estar mal** (`>` contra `>=`), y ningún caso lejos del umbral lo detecta.

Después rompe la función a propósito (cambia `>` por `>=`, invierte el lado, olvida la estrella comprometida) y comprueba que algún test falla con cada cambio. Un test que no falla cuando rompes lo que cubre no prueba nada.

### 11.5 Hebra estrella con reads [D13]

Con `lecturas` (Paso 8): reads en la hebra del locus cuyo extremo 5' cae a ±2 nt del 5' esperado de la estrella. `n_estrella` es la evidencia de que Dicer procesó un dúplex, que es lo que separa una horquilla procesada de un RNA que solo pliega bien. Si `confirmado` exige estrella (`exigir_estrella`), loci poco expresados van a quedar afuera por profundidad, no por biología: registra `n_estrella` aunque no lo exijas.

### 11.6 "Confirmado por sRNA-seq"

`confirmado` es la combinación que decides en [D13]: `reads ≥ min_reads` ∧ `hebra_ok` ∧ `tamano_ok` ∧ `horquilla_valida` (∧ `n_estrella ≥ 1` si lo exiges). Es el criterio cuya falla manda al locus a T4, así que su definición pesa en todos los tiers. **Confírmala con el xlsx**: para los loci de referencia que Johnson marca como no confirmados, ¿qué criterio fallaba?

Aparte, si quieres además una anotación "tipo miRNA" (más estricta: pocos desapareos en el dúplex, saliente de 2 nt, estrella observada, como los criterios de plantas que usa YASMA en `hairpin.py`), guárdala en columnas propias. No entra en los tiers de tu definición.

## Paso 12. Contexto genómico

**Entra:** loci, `TxDb` (Paso 2), hits de Rfam clasificados (Paso 3). **Sale:** `contexto_clase`, `contexto_gen`, `contexto_distancia`, `contexto_hebra`, y los dos `_ok` que usan los tiers: `intergenico_ok` (para T1) y `sin_cds_ok`.

### 12.1 Clases, con precedencia

Un locus puede tocar varias cosas a la vez (el CDS de una isoforma y el intrón de otra). Gana la primera de esta lista, que va de lo más excluyente a lo menos:

| # | Clase | Regla |
| :-- | :-- | :-- |
| 1 | `CDS` | solapa algún CDS de algún transcrito codificante |
| 2 | `UTR` | solapa un exón UTR (5' o 3'), sin CDS |
| 3 | `exon_nc` | solapa un exón de un gen no codificante anotado (lncRNA, etc.) |
| 4 | `intron` | dentro del rango de un transcrito, sin tocar exones |
| 5 | `cerca_gen` | no solapa, y está a ≤ `d` nt de un gen; distingue `aguas_arriba` / `aguas_abajo` respecto de la hebra del gen |
| 6 | `intergenico` | a más de `d` nt de cualquier gen |

Además, `contexto_hebra`: `sentido`, `antisentido` o `sin_hebra`, respecto del gen que decidió la clase.

**[autor]**: intergénico = a más de **1000 nt** del rasgo más cercano, contando como rasgos los mRNA del GFF **y** los rRNA, tRNA y espliceosomales de Rfam; `cerca` si está a ≤ 1000; con `bedtools closest -D b -t all`. En esa versión no separa intrón de exón (el código está comentado). Es decir: para el grupo, un locus a 500 nt de un tRNA no es intergénico.

### 12.2 Decisiones [D14]

- **`d`**, la distancia intergénica. Cero es la lectura literal de "intergénico"; 1000 es la del autor. Con UTR sin anotar (lo mediste en el Paso 2.3), un `d` chico clasifica como intergénicos loci que están en 3'UTR reales. Recomendación: 1000 en hongos, por coherencia con el grupo y porque sus modelos génicos suelen no traer UTR; declara `d` y muestra la sensibilidad (Paso 19).
- **Qué intervalo se clasifica**: el locus de YASMA entero, el precursor (si hay horquilla válida) o la MAS. Un locus largo que roza un gen en un extremo, con la horquilla a 2 kb, sale `CDS` si usas el locus entero. Como no pusiste techo de largo al locus, esto pesa más: recomendación, **precursor si hay horquilla válida, MAS si no**, y guarda también la clase del locus entero.
- **Antisentido**: ¿un locus en el intrón de un gen, en la hebra opuesta, es "intrónico"? Para el T2 de tu definición importa (puede solapar un gen si no es CDS). Decide y declara.
- **Qué genes cuentan**: codificantes siempre; ¿pseudogenes?, ¿genes de TE (`transposable_element_gene` de Arabidopsis)?, ¿lncRNA?

### 12.3 Cómo, en GenomicRanges

```r
# R/contexto.R
contexto_genomico <- function(intervalos, txdb, rfam_estruct, d) {
  # intervalos: GRanges con locus_id en mcols (el intervalo elegido en [D14]).
  # 1. Piezas del modelo génico (una vez por organismo, guárdalas):
  #    cds  <- unlist(cdsBy(txdb, "tx", use.names = TRUE))
  #    utr  <- c(unlist(fiveUTRsByTranscript(txdb, use.names = TRUE)),
  #              unlist(threeUTRsByTranscript(txdb, use.names = TRUE)))
  #    intr <- unlist(intronsByTranscript(txdb, use.names = TRUE))
  #    genes_cod: genes con al menos un transcrito con CDS.
  # 2. Por clase, en orden de precedencia: findOverlaps(intervalos, pieza,
  #    ignore.strand = TRUE); asigna la clase a los locus_id que aún no tienen
  #    una. Guarda el gen y la relación de hebra.
  # 3. Para los que quedan: distanceToNearest(intervalos, c(genes, rfam_estruct),
  #    ignore.strand = TRUE) -> cerca_gen si <= d, intergenico si > d.
  #    precede()/follow() te dan aguas arriba/abajo respecto de la hebra del gen.
  # 4. Vuelve a la tabla por locus_id (nunca por posición).
  stop("por implementar")
}
```

Dos trampas de GenomicRanges que no avisan:

- **`distance()` y `distanceToNearest()` dan 0 también para rangos adyacentes**, no solo para los que se solapan. "Distancia 0" no es "solapa": el solape lo decide `findOverlaps()`, siempre antes.
- **`findOverlaps()` respeta la hebra por defecto.** Un locus en `+` no solapa un gen en `-`, y un `*` solapa con las dos. Para contexto casi siempre quieres `ignore.strand = TRUE` y la relación de hebra aparte.

**Control.** Tests con rangos sintéticos: uno por clase, uno en el límite exacto de `d` (a `d` y a `d + 1`), uno adyacente a un gen sin solaparlo, uno en el intrón de una isoforma y el CDS de otra (tiene que salir `CDS`). Con datos reales: **`cci-milR-24` y `cci-milR-34` tienen que salir `intron`**, como en Johnson. Si salen otra cosa, mira primero si tu anotación de *Coprinopsis* es la misma versión que la del paper.

## Paso 13. Exclusiones

**Entra:** loci, TE (Paso 4), CDS (Paso 12), Rfam (Paso 3), `confirmado` (Paso 11). **Sale:** `excl_te`, `excl_cds`, `excl_rfam`, `excl_no_confirmado`, cada uno con `_valor` y `_motivo`, y `exclusiones` = la lista de **todos** los motivos.

### 13.1 Qué se mide

| Exclusión | `_valor` | `_ok` (= no excluido) |
| :-- | :-- | :-- |
| TE | fracción del intervalo cubierta por TE (con las clases de `te_clases.tsv`) | `< min_frac_solape_te` |
| CDS | nt del intervalo dentro de un CDS | `== 0` |
| Rfam | categoría y familia del hit de mayor solape, entre las categorías que excluyen | sin solape |
| no confirmado | qué falló del Paso 11.6 | `confirmado` |

**[D15]** Las mismas preguntas del contexto, con más peso:

- **Qué intervalo.** Locus entero, precursor o MAS. Trade-off: el locus entero excluye por algo que puede estar lejos de la horquilla; la MAS sola deja pasar una horquilla derivada de un TE cuya MAS cae justo fuera del fragmento anotado. Calcula los tres, decide cuál define el tier y muestra cuánto cambia (Paso 19).
- **Umbral de solape para TE.** Cualquier nt, o una fracción. **[autor]** usa intersecciones con fracción mínima de 0.1 (`bedtools intersect -f 0.1`) en una parte de su código.
- **CDS en la hebra opuesta**: ¿excluye? Un siRNA antisentido a un CDS es biología distinta de un fragmento de mRNA, pero tu definición no los separa.

### 13.2 Todos los motivos, no el primero

```r
# R/exclusiones.R
evaluar_exclusiones <- function(maestra, te, cds, rfam_estruct, cfg) {
  # Cada exclusión se evalúa por separado, sobre TODOS los loci.
  # exclusiones = paste(c("TE", "CDS", "Rfam", "no_confirmado")[excluido], collapse = ";")
  # Nunca un if/else encadenado: el primer motivo taparía a los demás, y el
  # conteo por motivo saldría mal sin que nada falle.
  stop("por implementar")
}
```

**Control.** Tabla de conteos por motivo **y por combinación** de motivos (por ejemplo TE ∩ Rfam: los SINE derivados de tRNA y 7SL en animales). Mira 10 loci al azar de cada motivo en un visor: tienen que verse como lo que dice el motivo.

## Paso 14. Replicación

**Entra:** loci anotados **por separado en cada estudio** (BioProject) del organismo, con solo las librerías que pasaron el QC. **Sale:** `replicado_valor` (número de otros estudios con un locus compatible), `replicado_ok`, y la probabilidad de que eso pase por azar.

### 14.1 Qué es "replicado" [D16]

Tres maneras, de más simple a más rigurosa:

1. **Solape entre estudios.** El locus del estudio A solapa un locus del estudio B. Simple, pero depende de que B haya anotado el locus (un B poco profundo no lo anota).
2. **Solape con compuertas de contenido** [autor]: además del solape, **hebra compatible** (misma hebra dominante, o alguno de los dos casi balanceado: `|FracTop − 0.5| ≤ 0.10`) y **clase de tamaño compatible** (comparten al menos una clase del `sizecall`, o la difieren en 1 nt). Tiene también una compuerta opcional por divergencia de Jensen-Shannon entre perfiles de tamaño (≤ 0.25), apagada por defecto. Los loci que se fusionan forman un *metalocus*; `k` = número de estudios distintos en él.
3. **Más allá del azar** [autor]: una permutación que mueve los loci de cada estudio a posiciones al azar **dentro del mismo cromosoma**, conservando cuántos son, su largo y su contenido, re-ejecuta la fusión con las mismas compuertas y, con 1000 permutaciones, estima cuántos metaloci con `k` estudios aparecerían por azar. De ahí sale un FDR por `k`.

Recomendación: la 2 para decidir `replicado_ok` (`k ≥ 2`), y la 3 como control de que tu replicación no es solape casual. En un genoma de hongo compacto, con miles de loci por estudio y loci largos, el azar no es despreciable.

### 14.2 La cuenta rápida, y por qué la del autor se queda corta

Para un locus de ancho `w`, la probabilidad de que el estudio `s` tenga **por azar** un locus que lo solape es aproximadamente:

```text
p_s ≈ min(1, (C_s + n_s · (w − 1)) / G)
```

con `C_s` = nt cubiertos por los `n_s` loci de `s` (después de `reduce()`) y `G` = largo del genoma (mejor: la parte alineable). Cada locus de `s` "atrapa" a los intervalos de ancho `w` que empiezan en sus `l + w − 1` posiciones. Con los `p_s` de los otros estudios, `K` sigue una Poisson-binomial, y la cola es `1 − poibin::ppoibin(k − 1, p)`.

El script del autor (`05-replication_test.py`) usa `(C_s + w) / G`: suma `w` una sola vez, no una por locus. Con 1000 loci de 100 nt en un genoma de 1 Mb (10% cubierto) y `w = 100`, eso da ~10% de probabilidad de solape casual cuando la geométrica da ~20%: **subestima el azar a la mitad** y hace parecer significativa una replicación que no lo es. La permutación no tiene este problema porque no usa fórmula; por eso es la que decide, y la cuenta rápida solo sirve como control de orden de magnitud.

Un detalle más de la permutación: barajar en todo el cromosoma supone que un locus puede caer en cualquier parte. Los loci se concentran (regiones ricas en TE, genes muy expresados), así que la permutación global **subestima** la co-localización casual. **[autor]** tiene una opción para barajar dentro de una ventana alrededor de la posición original; es más conservadora. Decide cuál y decláralo.

### 14.3 Ausencia de evidencia no es evidencia de ausencia

Un locus poco expresado que "no replica" puede no replicar porque el otro estudio es poco profundo. Antes de poner `FALSE`, mide **cuántos reads tiene el otro estudio en esa región** (aunque no haya anotado locus): si no tiene ninguno y su profundidad total es baja, el valor honesto es `NA` ("no evaluable"), no `FALSE`. Esto cambia tiers, y el Paso 16 maneja los `NA` sin esconderlos.

No exijas que la MAS sea la misma en los dos estudios: el brazo dominante de una horquilla puede cambiar entre tejidos o condiciones. Si quieres una versión por secuencia, ánclala en el 5' de la MAS y admite holgura en el 3'.

```r
# R/replicacion.R
fusionar_metaloci <- function(loci_por_estudio, cfg_rep) {
  # 1. Junta los loci de todos los estudios del organismo en un GRanges con
  #    columnas estudio, frac_top, sizecall, locus_id.
  # 2. Ordena por cromosoma e inicio; recorre armando grupos: un locus entra a un
  #    grupo si solapa su rango Y pasa las compuertas contra el miembro de más
  #    reads del grupo.
  # 3. Devuelve metalocus_id por locus_id y k = n_distinct(estudio) por metalocus.
  stop("por implementar")
}

replicacion_permutada <- function(loci_por_estudio, seqinfo, cfg_rep, B = 1000, semilla) {
  # 1. set.seed(semilla) — y anota la semilla en el registro.
  # 2. B veces: mueve cada locus a un inicio al azar en su cromosoma (o en su
  #    ventana), conservando ancho y atributos; llama a fusionar_metaloci() — LA
  #    MISMA función, no una copia, o el nulo deja de ser tu pipeline.
  # 3. Por k: esperado por azar (promedio de metaloci con >= k estudios) contra
  #    observado; FDR(k) = esperado / observado, hecho monótono.
  stop("por implementar")
}
```

**Control.** Observado contra esperado por azar, por organismo y por `k`. Si con `k = 2` el observado no supera claramente al esperado, tu criterio de replicación está midiendo solape casual. Y la interacción con el QC: si excluiste Lau2020, ¿cuántos estudios de *Coprinopsis* quedan? Si queda uno, **ningún** locus de *Coprinopsis* puede salir replicado, y eso tiene que ser consistente con lo que el xlsx dice de sus 10 loci.

## Paso 15. Conservación

**Entra:** precursores de las horquillas válidas, genomas de especies afines. **Sale:** `conservado_valor` (genomas ajenos con un hit que pasa), `conservado_ok`, y la tabla de hits.

### 15.1 Lo que hizo el paper [paper]

Enlazó horquillas conservadas con **nhmmer**, con un umbral de **> 0.4 bits por par de bases**. "Horquillas enlazadas" sugiere que comparó loci anotados con datos de sRNA en varias especies, no solo secuencia contra genomas. Con lo que tienes (genomas, no sRNA de las otras especies) mides **conservación de secuencia del precursor**, que es un criterio más débil. Decláralo así.

### 15.2 Qué genomas [D17]

La conservación depende enteramente de contra qué buscas. Las otras especies de tu panel están en otros reinos o filos: contra ellas no se conserva nada, y eso no informa. Necesitas genomas **afines**: otras *Fusarium* para *F. graminearum*; *Botrytis* y otras Sclerotiniaceae para *Sclerotinia*; otros Agaricales para *Coprinopsis*; otras Brassicaceae, otras *Prunus* y otros musgos para las plantas.

- Elige con un criterio uniforme (por ejemplo, mismo género y misma familia; o un rango de tiempo de divergencia) y decláralo: "conservado" con genomas a 10 Ma no es lo mismo que con genomas a 200 Ma.
- **Para validar contra Johnson, incluye las especies que usó el paper** para tus tres hongos (están entre sus 41 especies; el xlsx o el material suplementario las listan). Si buscas contra otras, una diferencia en conservación no dice nada de tu código.
- Fija cada genoma con accession y sha256, igual que los tuyos.

### 15.3 Correr nhmmer

```bash
nhmmer --cpu 8 --noali --tblout cons_fusgra_vs_fuspse.tbl -o /dev/null \
  precursores_fusgra.fa genoma_fuspse.fa
```

Un `.tbl` por par (organismo, genoma afín). El `tblout` de nhmmer trae 15 campos y una descripción libre: `target name`, `accession`, `query name`, `accession`, `hmmfrom`, `hmm to`, `alifrom`, `ali to`, `envfrom`, `env to`, `sq len`, `strand`, `E-value`, `score`, `bias`. En hebra `-`, `alifrom > ali to`.

### 15.4 Bits por par de bases, y por qué no alcanza solo

`bits_por_bp = score / largo_alineado`. Dos decisiones:

- **Qué largo**: sobre el blanco (`|ali to − alifrom| + 1`) o sobre la consulta (`hmm to − hmmfrom + 1`). Son casi iguales salvo con indels largos; elige uno y decláralo.
- **Un mínimo de largo o de cobertura del precursor.** Normalizar por largo hace que un hit corto pase con poco: 20 nt con 8 bits son 0.4 bits/bp. Exige, además, que el hit cubra una fracción del precursor (por ejemplo, ≥ 50%) o un largo mínimo.

Y una tercera: **el propio genoma no cuenta**. Si corres contra el genoma del mismo organismo, el hit consigo mismo (y los parálogos) no es conservación entre especies. `min_genomas_ajenos = 1` equivale a "≥ 2 genomas contando el propio"; tu definición de T1 dice "≥ 2 genomas" y es ambigua en esto: los cinco loci T1 de Johnson en el xlsx te dicen cuál es la lectura correcta (Paso 16.3).

```r
# R/conservacion.R
leer_nhmmer_tblout <- function(ruta) {
  # Igual que el de cmscan: 15 tokens + descripción libre; nunca read.table.
  stop("por implementar")
}

evaluar_conservacion <- function(hits, precursores, cfg_cons) {
  # 1. bits_por_bp y cobertura de la consulta por hit.
  # 2. pasa = bits_por_bp > min_bits_por_bp & cobertura >= ... & largo >= ...
  # 3. Por locus: genomas ajenos distintos con algún hit que pasa.
  # 4. conservado_ok = n >= min_genomas_ajenos; sin precursor (sin horquilla
  #    válida) -> NA con motivo, no FALSE.
  stop("por implementar")
}
```

**Control.** Control negativo: baraja cada precursor conservando dinucleótidos (`esl-shuffle -d precursores.fa > barajados.fa`) y corre lo mismo. La fracción de barajados que "se conservan" es tu tasa de falsos positivos con esos umbrales: tiene que ser ~0. Control positivo: los loci que Johnson da por conservados tienen que salir conservados con sus especies.

## Paso 16. El tier: una función pura

**Entra:** las columnas `_ok`. **Sale:** `tier_opt`, `tier_pes`, `tier`.

### 16.1 Tu definición, escrita como lógica

```text
excluido = excl_te ∨ excl_cds ∨ excl_rfam ∨ ¬confirmado
T4 = excluido
T1 = ¬excluido ∧ replicado ∧ intergenico ∧ conservado
T2 = ¬excluido ∧ ¬T1 ∧ (2 de 3)            ← ambiguo: ver 16.2
T3 = ¬excluido ∧ ¬T1 ∧ ¬T2
```

### 16.2 "2 de 3" admite dos lecturas que dan resultados distintos

Tu T2 dice "2 de 3 (puede solapar un gen codificante si no toca CDS)". Pero **solapar CDS ya es una exclusión** (T4). Entonces, entre los loci no excluidos, "no toca CDS" es siempre verdadero, y la frase admite dos lecturas:

| Lectura | T2 | Qué pasa con un locus intrónico |
| :-- | :-- | :-- |
| **A** (estricta) | ≥ 2 de {replicado, intergénico, conservado} | no es intergénico, así que necesita **replicado y conservado** |
| **B** (laxa) | ≥ 2 de {replicado, conservado, sin CDS}, o sea **replicado ∨ conservado** | le basta uno de los dos |

En A, la cláusula del gen sin CDS solo aclara que un locus génico no va a T4. En B, el tercer criterio deja de discriminar. Los dos loci intrónicos de *Coprinopsis* que Johnson pone en T2 (`cci-milR-24`, `cci-milR-34`) separan las lecturas: con A tienen que estar replicados **y** conservados en el xlsx; con B alcanza uno.

### 16.3 Cómo saber cuál es: la validación de la lógica, aislada [D18]

**Antes de comparar tus mediciones con el paper, comprueba tu función de tier con las mediciones del paper.** Toma los valores de cada criterio que trae el xlsx para los 45 loci, pásalos por `asignar_tier()` con la lectura A y con la B, y compara con el tier del paper. La lectura correcta da 45 de 45, y esa es la que va en `tier: lectura` del `config.yaml`. Si ninguna da 45, tu definición no es la del paper, y hay que releer sus Métodos antes de seguir: cualquier comparación posterior mezclaría un error de lógica con uno de medición.

Esto mismo resuelve las otras ambigüedades: si "≥ 2 genomas" cuenta el propio (mira el valor de conservación de los cinco T1), y si "confirmado" exige estrella (mira los no confirmados).

### 16.4 La función, y los `NA`

```r
# R/tier.R
asignar_tier <- function(confirmado, replicado, intergenico, conservado,
                         excl_te, excl_cds, excl_rfam, lectura = c("A", "B")) {
  # Vectorizada; sin leer ficheros ni umbrales: solo lógica.
  # Devuelve un entero 1-4 por locus. Con algún NA que decide, devuelve NA.
  stop("por implementar")
}

tier_con_cotas <- function(...) {
  # tier_opt: los NA de criterios positivos como TRUE y los de exclusión como FALSE.
  # tier_pes: al revés.
  # tier = tier_opt si tier_opt == tier_pes; si no, NA, y el motivo dice
  #        "entre T<opt> y T<pes> por <criterios en NA>".
  stop("por implementar")
}
```

`NA & FALSE` es `FALSE` y `NA & TRUE` es `NA` en R. Por eso un `NA` a veces "desaparece" (no decide) y a veces se propaga. Las cotas lo hacen explícito: si las dos cotas coinciden, el `NA` no importaba.

### 16.5 Tests sin circularidad

Generar la tabla de verdad con `expand.grid()` de los 7 criterios (128 filas) y calcular el esperado **con la misma lógica** es circular: probaría que el código hace lo que el código hace. En vez de eso:

1. **15-20 filas escritas a mano** desde el texto de la definición, incluidas las de borde: todo verdadero salvo una exclusión (T4); T1 menos conservado; intrónico replicado no conservado (T2 en B, T3 en A).
2. **Propiedades sobre las 128 filas**, que no necesitan esperado:
   - cualquier exclusión → T4, siempre;
   - **monotonía**: pasar un criterio positivo de `FALSE` a `TRUE` nunca empeora el tier;
   - cada fila recibe exactamente un tier entre 1 y 4;
   - T1 implica replicado, intergénico y conservado.
3. **Las cotas**: un `NA` en un criterio que no decide da `tier_opt == tier_pes`.

## Parte C · Validar

La validación tiene **dos capas**, y separarlas es lo que hace que una discrepancia sea diagnosticable:

| Capa | Entra | Sale | Si falla, el problema está en |
| :-- | :-- | :-- | :-- |
| **Lógica** (16.3) | los valores de cada criterio **del paper** | tus tiers | `asignar_tier()` o tu lectura de las definiciones |
| **Medición** (17-19) | **tus** valores de cada criterio | comparación criterio por criterio y tier por tier | el paso que mide ese criterio, o una diferencia de datos o de referencia |

Primero la lógica, hasta 45 de 45. Recién después la medición.

## Paso 17. Preparar la referencia de Johnson

**Entra:** el xlsx (coordenadas con su ensamblado, secuencias, valor de cada criterio, nombre y tier). **Sale:** `ref`, un `tibble` de 45 filas con coordenadas **en tu ensamblado**.

### 17.1 Leer sin que Excel decida por ti

```r
# R/referencia.R
leer_referencia_johnson <- function(ruta_xlsx, hoja, mapeo_tsv) {
  # 1. readxl::read_excel(ruta_xlsx, sheet = hoja, col_types = <vector explícito>):
  #    nombres y IDs como "text" (si no, un ID numérico pierde ceros o sale 1e5),
  #    coordenadas como "numeric", tier como "text" y después a entero validado.
  # 2. stringr::str_squish() en todo texto: un espacio al final rompe un join
  #    sin error (el locus queda "no encontrado").
  # 3. Renombra las columnas de criterio del paper a tus nombres con
  #    config/mapeo_criterios_johnson.tsv (columna_paper -> criterio, tipo,
  #    cómo traducir el valor a TRUE/FALSE/NA). Una columna de criterio sin
  #    mapeo -> stop().
  # 4. Aserciones (abajo).
  stop("por implementar")
}
```

Aserciones que tienen que pasar antes de usar la tabla:

- 45 filas: 18 de *Fusarium*, 17 de *Sclerotinia*, 10 de *Coprinopsis*. Nombres únicos.
- Tier ∈ {1, 2, 3, 4} en el 100%.
- T1 son exactamente `Fg-HN-milR14`, `FgmilR-7dps-87`, `Ssc-milR-8`, `Ssc-milR-72` y `Ssc-milR-73`.
- Los 10 de *Coprinopsis* son T2, y `cci-milR-24` y `cci-milR-34` figuran como intrónicos.

Si alguna falla, el problema está en la lectura o en lo que crees saber del paper, y es mejor saberlo ahora.

### 17.2 Llevar cada locus a tu ensamblado [D20]

Si el ensamblado del xlsx es **el mismo** que el tuyo (mismo accession **y** misma versión), usa las coordenadas, **después** de confirmar su convención: extrae la secuencia en esas coordenadas y compárala con la del xlsx, probando 0-based y 1-based (la misma idea que en 6.2).

Si es otro ensamblado, **no conviertas coordenadas** (un *liftover* entre ensamblados de hongos casi nunca existe, y cuando existe falla en silencio en las regiones que cambiaron). Ubica la **secuencia**:

| Secuencia | Ventaja | Riesgo | Cómo |
| :-- | :-- | :-- | :-- |
| precursor | larga: casi siempre única | difiere por SNP o indel entre ensamblados | `blastn -task blastn` contra tu genoma; exige ≥ 98% de identidad en ≥ 95% del largo |
| MAS | es lo que define el locus | ~21 nt: puede aparecer varias veces | `Biostrings::vmatchPattern()` en las dos hebras, sin desapareos |

Recomendación: ubica el precursor y comprueba que la MAS cae adentro, en la hebra correcta. Clasifica cada referencia: `única_exacta`, `única_con_diferencias`, `múltiple` o `ausente`. Las `múltiple` y `ausente` no se comparan en los criterios posicionales (contexto, exclusiones, replicación); quedan con motivo en la tabla de validación.

**Control.** Ida y vuelta: la secuencia de tu genoma en la coordenada asignada es igual (o, en `única_con_diferencias`, casi igual, con las diferencias listadas) a la del xlsx, en el 100% de las ubicadas.

## Paso 18. Emparejar y comparar

### 18.1 Referencia ↔ tus loci

Solapa cada referencia ubicada con tus loci del mismo organismo (`findOverlaps(..., ignore.strand = TRUE)`, y la concordancia de hebra como columna aparte). Cada referencia cae en una de estas categorías, y cada una se investiga distinto:

| Cardinalidad | Qué puede ser | Qué mides |
| :-- | :-- | :-- |
| 1:1 | lo normal | — |
| 1:0, **sin locus** | (a) sin reads en tus librerías en esa región: no se expresa en tus datos; (b) reads, pero bajo los umbrales de YASMA; (c) las librerías que lo mostraban quedaron excluidas por el QC; (d) falló la ubicación (17.2) | reads del BAM en la región, por librería, incluidas las excluidas |
| 1:n | tu anotación partió el locus en varios | anchos y distancias entre ellos |
| n:1 | tu anotación fusionó loci que el paper separa | |

La categoría 1:0 es la más importante: separa "mi pipeline no ve lo que el paper vio" de "mis datos no tienen lo que el paper tenía".

### 18.2 La tabla de comparación

Larga, una fila por referencia × criterio:

```text
ref_id  criterio          valor_paper  valor_tuyo  ok_paper  ok_tuyo  coincide  triage        evidencia
Fg-...  horquilla_valida  valid        valida      TRUE      TRUE      TRUE
Fg-...  contexto          intergenic   cerca_gen   TRUE      FALSE     FALSE     definicion    d = 1000 vs 0
cci-24  replicado         ...          NA          TRUE      NA        NA        datos         Lau2020 excluida
```

```r
# R/validacion.R
comparar_con_referencia <- function(ref, maestra, emparejamiento) {
  # 1. Une ref con tus loci por el emparejamiento de 18.1 (relationship explícita:
  #    con 1:n y n:1 decide antes qué locus representa a la referencia, y guárdalo).
  # 2. Pivota a largo: una fila por ref_id × criterio, con valor y _ok de cada lado.
  # 3. coincide = ok_paper == ok_tuyo (NA si alguno es NA: no lo cuentes como acuerdo).
  # 4. Agrega el tier de cada lado y la matriz de confusión 4 × 4
  #    (+ una fila "sin locus").
  stop("por implementar")
}
```

## Paso 19. Triage, criterios de aceptación y sensibilidad

### 19.1 Criterios de aceptación, escritos antes de mirar [D19]

Escríbelos en `registro/criterios_aceptacion.md`, con fecha, **antes** de correr la comparación. Si los escribes después, cualquier resultado va a parecer aceptable. Una propuesta para discutir con tu tutor:

| Qué | Criterio |
| :-- | :-- |
| Lógica (16.3) | 45 de 45, sin excepciones |
| Contexto | todas las discrepancias explicadas por una diferencia de anotación demostrada |
| Horquilla válida | los 5 T1 válidos; la concordancia global, el número que fijes |
| Tier | los 5 T1 del paper en tu T1, o con una causa demostrada; ningún T1/T2 del paper en tu T4 sin causa demostrada |
| Sin locus (1:0) | cada caso con su subcategoría (a)-(d) medida |

**Separa calibración de prueba.** Vas a ajustar decisiones mirando estos loci ([D11] y [D12] lo piden), y la concordancia medida sobre los mismos loci con los que ajustaste es optimista. Ajusta con los 18 de *Fusarium* y reporta la concordancia sobre los 27 de *Sclerotinia* y *Coprinopsis*, que no usaste para decidir. Si después tocas algo mirando esos 27, dilo.

### 19.2 Triage: una discrepancia es un bug hasta que una medición diga otra cosa

| Categoría | Ejemplo | Acción |
| :-- | :-- | :-- |
| `sin_explicar` | (estado inicial de toda discrepancia) | investigar |
| `bug` | offset de la MAS en hebra `-`; `>=` donde iba `>` | arreglar **y** agregar el test que lo habría atrapado |
| `datos` | el paper lo vio en un estudio que no está en tus datos, o que tu QC excluyó | documentar con la medición |
| `referencia` | otro ensamblado u otra versión de la anotación génica | documentar; si puedes, repetir con la del paper |
| `definicion` | una de tus [Dn] difiere de lo que hizo el paper | documentar y medir el efecto (19.3) |
| `ambiguo` | locus multicopia, ubicación `múltiple` | documentar |

Pasar una discrepancia de `sin_explicar` a otra categoría exige **evidencia** (una ruta a la medición en la columna `evidencia`), no un argumento.

### 19.3 Sensibilidad: qué tan frágil es cada umbral

Varía **un umbral a la vez** en un rango razonable y recalcula todo lo que depende de él:

| Umbral | Rango sugerido |
| :-- | :-- |
| distancia intergénica `d` | 0, 250, 500, 1000, 2000 |
| bases sin aparear en el dúplex | 15, 20, 25 |
| `--noLP` | con / sin |
| `largo` de ventana | cada conjunto de 10.1 |
| bits/bp | 0.3, 0.4, 0.5 |
| solape con TE | cualquiera, 10%, 50% |
| intervalo para contexto y exclusiones | locus / precursor / MAS |
| compuertas de replicación | con / sin hebra, con / sin tamaño |

Por cada variante: concordancia con el paper (por criterio y por tier) y la distribución de tiers en **todos** tus loci de cada organismo. Un umbral donde un cambio chico mueve muchos tiers es frágil: va con su justificación en métodos y con esta tabla en un anexo.

```r
sensibilidad <- function(maestra_base, cfg, variantes) {
  # variantes: lista de (ruta_en_cfg, valores). Para cada una: copia cfg, cambia
  # ESE valor, recalcula solo los pasos que dependen de él (o todo, si es barato),
  # y devuelve una fila por variante con concordancia y conteos por tier.
  stop("por implementar")
}
```

## Paso 20. Controles positivos y negativos

| Control | Qué es | Qué esperas | Qué te dice |
| :-- | :-- | :-- | :-- |
| Positivo: miRNA conocidos | loci de miRNA de alta confianza (MirGeneDB en animales; los *MIR* conservados en *A. thaliana*) | horquilla válida en casi todos; tiers altos | si fallan muchos, tus ventanas o tu dúplex son demasiado estrictos (precursores largos de plantas) |
| Negativo: ventanas barajadas | cada ventana con sus dinucleótidos barajados (`esl-shuffle -d`) | casi nunca horquilla válida | la **tasa de falsos positivos** de tu llamada de horquilla, por ventana y por locus (con varias ventanas por locus es mayor) |
| Negativo: ventanas genómicas al azar | mismo largo y GC que tus ventanas, fuera de loci | ídem | lo mismo, con secuencia genómica real |
| Negativo: RNA estructurales | loci sobre tRNA y rRNA de Rfam | `excl_rfam` en ~100% | que la exclusión funciona; de paso vas a ver tRNA que "pliegan en horquilla", que es por qué la exclusión existe |
| Mutaciones | romper el código a propósito | algún test falla con cada una | que tus tests prueban algo |

Para las mutaciones, arma una lista de cambios textuales sobre `R/` (invertir una comparación, cambiar `>` por `>=`, olvidar un motivo de exclusión, sumar 1 donde no va, invertir una hebra), aplica cada uno en una **copia** del proyecto, corre `testthat::test_dir()` y marca como hueco toda mutación que deja los tests en verde. Dos condiciones para que el resultado signifique algo: la copia sin mutar tiene que pasar todos los tests (línea de base en cero fallas), y un test que **revienta** con error cuenta como falla detectada, no como "cero fallas".

## Paso 21. Salidas, registro y métodos

### 21.1 La tabla final

`salidas/<org>/loci_clasificados.tsv`, una fila por locus:

```text
locus_id, org, estudio, seqnames, start, end, strand, largo, reads, mas_rna,
hebra_valor, hebra_ok, hebra_motivo, tamano_valor, tamano_ok, tamano_motivo,
horquilla_valida, modo_falla, ventana_id, n_sin_aparear, n_estrella,
confirmado, confirmado_motivo,
contexto_clase, contexto_gen, contexto_distancia, contexto_hebra,
intergenico_ok, sin_cds_ok,
excl_te_valor, excl_te, excl_cds_valor, excl_cds, excl_rfam_valor, excl_rfam,
exclusiones,
replicado_valor, replicado_ok, replicado_p_azar, metalocus_id,
conservado_valor, conservado_ok,
tier_opt, tier_pes, tier, tier_motivo
```

Y un resumen por organismo: cuántos loci tiene cada criterio en `TRUE`/`FALSE`/`NA` (por separado, no en cascada) y cuántos caen en cada tier.

### 21.2 El registro

| Fichero | Contenido |
| :-- | :-- |
| `registro/entradas.sha256` | sha256 de cada entrada (`digest::digest(file = ruta, algo = "sha256")`) |
| `registro/versiones.txt` | R, Bioconductor, `renv.lock`; RNAfold, Infernal, HMMER, EDTA/EarlGrey; versión de Rfam y de Dfam |
| `registro/config_usada.yaml` + su sha256 | la configuración exacta de la corrida |
| `registro/decisiones.tsv` | `id` (D1-D20), valor elegido, alternativa, motivo, evidencia, fecha |
| `registro/semillas.txt` | semillas de las permutaciones y de los barajados |
| `registro/sesion.txt` | `sessioninfo::session_info()` |

`run_all.R` corre los pasos en orden y escribe todo lo anterior. Si el pipeline crece, **targets** re-ejecuta solo lo que cambió; un `run_all.R` lineal también sirve.

### 21.3 Lo que va en métodos

- Fuentes y versiones: ensamblados (accession), anotaciones génicas, Rfam (versión y tipos excluidos), TE (fuente **por organismo**, con la heterogeneidad declarada), genomas usados para conservación.
- QC: métricas, umbrales con su motivo, librerías excluidas con su evidencia, y que la anotación se rehízo sin ellas.
- Horquilla: ventanas, opciones de RNAfold, definición operativa de cada modo de falla, tasa de falsos positivos medida con barajados.
- Contexto y exclusiones: intervalo usado, `d`, umbrales de solape.
- Replicación: definición, compuertas, observado contra esperado por azar.
- Conservación: nhmmer, 0.4 bits/bp, largo o cobertura mínima, que es conservación de secuencia y no de loci con sRNA.
- Tiers: la lectura (A o B) y la evidencia de que reproduce al paper con sus propios valores.
- Validación: criterios de aceptación con su fecha, resultados, triage y sensibilidad.

## D. Decisiones

| D | Qué decides | Recomendación | Trade-off | Paso |
| :-- | :-- | :-- | :-- | :-- |
| D1 | qué etapas corren en los organismos de entrenamiento | QC y confirmación sí; tiers como control positivo | tiers en animales piden TE y Rfam de genomas grandes | 0.4 |
| D2 | Rfam sobre el genoma o sobre loci ± flanco | genoma en hongos; loci ± 200 nt en plantas y animales | rapidez contra distancia a RNA estructurales lejanos | 3.3 |
| D3 | qué tipos de Rfam excluyen | rRNA, tRNA, snRNA/snoRNA, ribozimas, SRP/7SK/Y/telomerasa; nunca miRNA | lncRNA e intrones de grupo I quedan a criterio | 3.5 |
| D4 | fuente de TE por organismo | de novo con `--cds` en hongos; existentes del mismo ensamblado en el resto | heterogeneidad declarada contra semanas de cómputo | 4.1 |
| D5 | qué clases de TE cuentan | DNA, LTR, LINE, SINE, RC, Retroposon; `Unknown` según el CDS que cubra | sub- contra sobre-exclusión | 4.5 |
| D6 | umbrales de QC | absolutos para la profundidad; relativos al estudio y al organismo para las proporciones; con motivo y margen | sensibilidad contra robustez | 7.2, 7.4 |
| D7 | Xia2020 | decidir con alineamiento al huésped y capa 3 | perder un estudio contra meter uno malo | 7.5 |
| D8 | hebra con todos los reads o solo únicos | las dos; únicos con un mínimo | recuperar repeticiones invertidas contra ruido | 9.1 |
| D9 | ventana de tamaño y umbral | 20-24 sobre 15-50; umbral por reino | siRNA de 24 nt en plantas | 9.2 |
| D10 | ventanas de plegado | ancladas en la MAS; varios largos por reino | precursores largos contra falsos positivos | 10.1 |
| D11 | `--noLP` | el que mejor reproduzca al paper en *Fusarium* | estructuras limpias contra pares aislados reales | 10.2 |
| D12 | dúplex: mínimo apareado, región, precedencia | calibrar en *Fusarium* | un mínimo bajo deja pasar MAS casi sin aparear; uno alto pierde dúplex con burbujas | 11.3 |
| D13 | qué es "confirmado"; ¿estrella? | registrar `n_estrella` siempre; exigirla solo si los valores del xlsx lo muestran (16.3) | evidencia de Dicer contra profundidad | 11.5, 11.6 |
| D14 | contexto: `d`, intervalo, antisentido, qué genes | `d = 1000` en hongos; precursor o MAS | UTR sin anotar | 12.2 |
| D15 | exclusiones: intervalo, umbral de TE, CDS antisentido | calcular los tres intervalos; decidir con sensibilidad | el locus entero excluye por algo lejano a la horquilla; la MAS sola deja pasar horquillas derivadas de TE | 13.1 |
| D16 | replicación | compuertas de hebra y tamaño + permutación; `NA` sin profundidad | permutación global contra local | 14 |
| D17 | conservación | genomas afines con criterio uniforme + los del paper; cobertura mínima; el hit consigo mismo no es conservación; `min_genomas_ajenos` según el xlsx (16.3) | qué significa "conservado" | 15.2, 15.4 |
| D18 | lectura de "2 de 3" | la que dé 45/45 con los valores del paper | si ninguna da 45, la definición no es la del paper | 16.3 |
| D19 | criterios de aceptación | escritos antes; calibrar en *Fusarium*, reportar en el resto | menos loci para ajustar contra una concordancia honesta | 19.1 |
| D20 | llevar la referencia a tu ensamblado | por secuencia si cambia el ensamblado | precursor (único, con SNP) contra MAS (exacta, repetida) | 17.2 |
| D21 | qué ensamblado fija cada organismo | el del paper en los tres hongos; el vigente en los otros seis | reproducir la referencia contra anotar mejor | U1.2 |
| D22 | organismo sin dos estudios usables | aceptarlo sin replicación, con `replicado = NA` y motivo | perder T1 en ese organismo contra inventar replicación interna | U2.1 |
| D23 | adaptador por proyecto o por corrida | por proyecto, con fila por corrida cuando la retención se desvíe | un BioProject puede mezclar kits y traer corridas ya recortadas | U4.2 |
| D24 | `--max_multi` (50) y `--max_random` (3) | dejarlos; ante una fracción alineada baja, mirar largos antes de tocarlos | subirlos inunda la anotación de tRF multicopia | U5.1 |
| D25 | qué librerías definen los loci | una condición de anotación: las silvestres / control | menos profundidad contra loci definidos por un mutante de la ruta | U6.1 |
| D26 | anotar por estudio o todo junto | por estudio, 18 proyectos | profundidad contra poder medir replicación | U6.4 |

## E. Errores silenciosos más probables

Ninguno de estos hace fallar a un programa. Todos se ven solo midiendo.

### Upstream (Parte U)

- **`prefetch` sale con código 0 sin dejar un `.sra`** cuando la corrida solo existe en SRA Lite, o cuando el resolver no encuentra nada. Busca el fichero, no mires el código.
- **El adaptador equivocado no vacía ruidosamente**: con `--trimmed-only`, el `.t.fq.gz` sale casi vacío y todo sigue en verde. Lo atrapa comparar la retención medida contra la esperada, corrida por corrida.
- **Un adaptador `"None"` hace desaparecer la librería**: `yasma trim` la saltea y no la suma a `trimmed_libraries`. No hay error, y la corrida no está en el BAM.
- **`PRE-TRIMMED` no pasa por la ventana 15-50 en el recorte**; la aplica el alineador. Con un bowtie propio, ese filtro no existe.
- **Alinear contra el genoma equivocado sale con código 0** y escribe un BAM. Lo único que lo delata es la fracción alineada.
- **"Poco alineado" son dos diagnósticos opuestos**: sin ningún alineamiento (no son de este genoma) y por encima de `-m` (genoma repetitivo). Con una sola columna se leen igual.
- **Una corrida sin `@RG` en el BAM desaparece del análisis sin ruido**, porque `tradeoff` agrega por read group.
- **`--min_length` / `--max_length` de `tradeoff` no filtran lecturas** en v1.1.1, pero quedan escritos en `params.json` y se leen como un filtro que no existe.

### Coordenadas y hebra

- **Cada formato con su base**: `Locus` de YASMA (medido en 6.2), BED y tablas UCSC (0-based), GFF, `tblout` de `cmscan` y `nhmmer` y Biostrings (1-based). La conversión ocurre en el lector y en ningún otro lado.
- **El `loci.gff3` de YASMA v1.1.1 trae el inicio sin el +1**: leído como GFF, cada locus mide 1 nt de más.
- **YASMA v1.1.1 usa dos conjuntos de reads por locus**: `Reads`, `MajorRNA` y `UniqueReads` cuentan los que solapan; `FracTop` y `sizecall`, los que tienen el punto medio adentro. Un control que compara contra la columna equivocada da diferencias que no son bugs.
- **En hebra `-`, `from > to`** en `cmscan` y `nhmmer`.
- **La MAS de YASMA viene en U y en la orientación del read.**
- **El `SEQ` de un read en `-` está en la orientación del genoma**: el nt 5' del sRNA es el complemento del último.
- **El offset de la MAS en una ventana recortada en hebra `-`** se cuenta desde el final. Con la MAS centrada, el error no se ve.
- **`findOverlaps()` respeta la hebra por defecto**; `distance()` da 0 para rangos adyacentes.

### Nombres y ensamblados

- **`chr1` / `1` / `NC_...`**: traducir con el *assembly report*; `seqlevelsStyle()` no conoce tus hongos.
- **EDTA corta o rechaza nombres de más de 13 caracteres**: renombra tú, con tabla, y traduce de vuelta.
- **Misma especie no es mismo ensamblado**, ni misma versión de anotación génica.

### Rfam y TE

- **Excluir "todo lo que tiene hit en Rfam"** excluye los miRNA conocidos.
- **Hits `olp = "="` sin descartar**: el mismo locus contado dos veces con dos familias.
- **`target` y `query` invertidos** entre `cmscan` y `cmsearch`.
- **TE `Unknown` y librerías de novo sin `--cds`**: genes multicopia anotados como TE.
- **Un genoma *soft-masked* no es una anotación de TE.**

### Tablas en R

- **Un join sin `relationship =`** que resulta muchos-a-muchos duplica loci sin error. Usa `relationship = "one-to-one"` (o la que corresponda) y `unmatched = "error"`.
- **`readr` convierte en `NA` lo que no puede parsear** y solo avisa: después de cada lectura, exige `nrow(readr::problems(x)) == 0`.
- **readxl adivina tipos mirando las primeras filas**: IDs a número, ceros perdidos. `col_types` explícito.
- **Espacios al final de un nombre** rompen un join sin error.
- **`NA` en lógica**: `if (NA)` revienta, `NA & FALSE` es `FALSE`, `sum(x > t)` da `NA`, y `na.rm = TRUE` hace que los `NA` desaparezcan de los conteos. Reporta siempre `n_NA` aparte.
- **`ifelse()` pierde clases**; `dplyr::if_else()` exige tipos compatibles.
- **Desborde de enteros**: `sum(seqlengths(si))` de un genoma de más de 2.1 Gb (ratón) da `NA` con un warning. `as.numeric()` antes de sumar.
- **`reduce()` pierde las `mcols`**, `sort()` reordena, `unlist()` de un `GRangesList` cambia nombres: vuelve siempre por `locus_id`.

### Programas externos

- **Salir con código 0 no es haber hecho el trabajo**: exige que la salida tenga el número de registros esperado (un pliegue por ventana, 27 campos por línea de `cmscan`).
- **`system()` con rutas pegadas en un string** se rompe con un espacio en la ruta. `processx::run()` con argumentos en vector.

### Diseño

- **Umbrales elegidos mirando los casos de prueba** convierten la prueba en circular: declara el motivo y reporta márgenes (7.4).
- **Concordancia medida sobre los loci con los que calibraste**: optimista. Calibra con *Fusarium*, reporta con los otros 27 (19.1).
- **`FALSE` donde correspondía `NA`**: un locus sin profundidad para evaluar replicación no está refutado (14.3).

## F. Lista de control, en orden

| Paso | Control que tiene que pasar |
| :-- | :-- |
| 1 | `getwd()` en la carpeta del proyecto antes de `renv::init()`; `renv.lock` con los paquetes instalados; `cargar_config()` falla y lista todos los `null`; versiones anotadas |
| 2 | `seqinfo` del FASTA = el del BAM; GFF dentro de rango; fracción con UTR medida |
| 3 | tRNA del GFF cubiertos por Rfam casi en su totalidad; ningún miRNA excluye |
| 4 | % del genoma en TE contra el publicado (escrito antes); CDS cubierto bajo |
| 5 | identidad de conteos en el 100% de las librerías |
| U1 | largo total del FASTA = el publicado por NCBI (escrito antes); ningún ensamblado `suppressed` |
| U2 | veredicto de sRNA-seq **medido** en los 18 proyectos, con su evidencia; corridas = lo que devolvió la ENA |
| U3 | md5 de cada `.sra`; `vdb-dump --info` (SEQ) = `read_count` de la ENA |
| U4 | retención medida contra la esperada por corrida; ninguna `VACIA`; ninguna librería perdida por adaptador `None` |
| U5 | colocado y sin-alinear como dos columnas; cada corrida con su `@RG`; pesado de multimapeados comprobado en tus datos |
| U6 | fracción de lecturas dentro de loci; loci del primario contra los del duplicado; `width == Length` |
| 6 | orientación: decide en los loci `-`; base: una convención reproduce `Reads` en el 100% de la muestra; `width == Length` en el 100% |
| 7 | los 18 casos conocidos donde tienen que estar; márgenes; Xia2020 con evidencia |
| 8 | reads por locus = `Reads` de YASMA |
| 9 | `frac_top_todos` con la regla del punto medio = `FracTop` |
| 10 | la MAS está en su ventana, incluido el caso de borde en hebra `-` |
| 11 | tests de dúplex, frontera 20/21, y cada mutación los rompe |
| 12 | `cci-milR-24` y `cci-milR-34` en `intron` |
| 13 | conteos por motivo y por combinación |
| 14 | observado claramente por encima del esperado por azar |
| 15 | precursores barajados: ~0 conservados |
| 16 | 45/45 con los valores del paper (capa lógica) |
| 17 | 45 filas, 5 T1, ida y vuelta de secuencias |
| 18 | cada 1:0 con su subcategoría medida |
| 19 | criterios con fecha previa; cada discrepancia con evidencia; tabla de sensibilidad |
| 20 | tasa de falsos positivos de la horquilla, medida |
| 21 | registro completo: sha256, versiones, config, decisiones, semillas, sesión |

## G. Fuentes

- Johnson NR, Larrondo LF, Álvarez JM, Vidal EA. *Comprehensive re-analysis of hairpin small RNAs in fungi reveals loci with conserved links*. eLife 2022;11:e83691. [elifesciences.org/articles/83691](https://elifesciences.org/articles/83691) · [PubMed 36484778](https://pubmed.ncbi.nlm.nih.gov/36484778/)
- Repositorio posterior del primer autor: [github.com/NateyJay/fungal_sRNA_annotations](https://github.com/NateyJay/fungal_sRNA_annotations) (leído en el commit `bb6f052`).
- YASMA: [github.com/NateyJay/YASMA](https://github.com/NateyJay/YASMA) (tag `v1.1.1`).
- Infernal (manual, tutorial de anotación de genomas con `cmscan`): [github.com/EddyRivasLab/infernal](https://github.com/EddyRivasLab/infernal). Rfam, anotación de genomas: [docs.rfam.org/en/latest/genome-annotation.html](https://docs.rfam.org/en/latest/genome-annotation.html). FTP: [ftp.ebi.ac.uk/pub/databases/Rfam](https://ftp.ebi.ac.uk/pub/databases/Rfam/).
- HMMER (formato `tblout` de `nhmmer`): [github.com/EddyRivasLab/hmmer](https://github.com/EddyRivasLab/hmmer). Easel (`esl-shuffle -d`): [github.com/EddyRivasLab/easel](https://github.com/EddyRivasLab/easel).
- EDTA: [github.com/oushujun/EDTA](https://github.com/oushujun/EDTA). EarlGrey: [github.com/TobyBaril/EarlGrey](https://github.com/TobyBaril/EarlGrey).
- sra-tools (`prefetch`, `fasterq-dump`, `vdb-dump`): [github.com/ncbi/sra-tools](https://github.com/ncbi/sra-tools). NCBI Datasets (`datasets summary genome`): [ncbi.nlm.nih.gov/datasets](https://www.ncbi.nlm.nih.gov/datasets/).
- cutadapt: [cutadapt.readthedocs.io](https://cutadapt.readthedocs.io/). bowtie 1: [bowtie-bio.sourceforge.net/manual.shtml](https://bowtie-bio.sourceforge.net/manual.shtml). pysam: [pysam.readthedocs.io](https://pysam.readthedocs.io/).
