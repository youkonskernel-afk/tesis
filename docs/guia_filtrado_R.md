# Filtrado y clasificación de loci candidatos en R

*Guía para que lo programes tú. Trae la lógica de cada filtro, las estructuras de datos, los paquetes, esqueletos de función comentados y los puntos donde decides tú, con sus trade-offs. El cuerpo de las funciones principales no está: cada esqueleto termina en `stop("por implementar")`.*

## 0. Qué está verificado y qué no

| Fuente | Estado | Qué se usó |
| :-- | :-- | :-- |
| YASMA v1.1.1 (tag `v1.1.1`, commit `c15e19d`): `generics.py`, `tradeoff.py`, `hairpin.py` | leído | formato de `Locus`, umbrales de hebra, ventanas de plegado, estados de falla, umbrales del dúplex |
| Este repo: `docs/matriz.md`, `scripts/matriz.py`, `scripts/align.sh`, `scripts/de_quien.py` | leído | categorías `XY`, plegado ±80 nt, criterio de réplica medido en `gadmo` |
| Johnson et al. 2022, *eLife* 11:e83691 | **no leído** | la red de esta sesión no llega a eLife, Europe PMC ni doi.org |
| Tus tablas (librerías, loci, GFF, TE, BLAST-Rfam, xlsx) | no vistas | lectores con aserciones en vez de supuestos; preguntas en §11 |

- Las definiciones de los tiers son **las de tu mensaje**. Las definiciones operativas de los modos de falla salen de `hairpin.py`, que escribió el primer autor del paper: es la mejor aproximación disponible, no una cita. Lo que depende del paper lleva **[paper]**; verifícalo en Métodos antes de fijarlo.
- El `CLAUDE.md` del repo y `data/organismos.tsv` describen el panel anterior. Esta guía usa el tuyo: Animalia de entrenamiento (*D. rerio*, *M. musculus*, *D. melanogaster*), Plantae (*A. thaliana*, *P. persica*, *P. patens*) y Fungi (*F. graminearum*, *S. sclerotiorum*, *C. cinerea*) de aplicación.

## 1. Arquitectura

### 1.1 Dónde entra cada etapa

```text
.sra → perfil → cutadapt 15-50 → yasma align (bowtie1)
                                     │
              [R · Etapa 1] QC de librerías ── excluir ⇒ re-alinear el PROYECTO
                                     │
                              yasma tradeoff (loci)
                                     │
              [R · Etapa 2] hebra, tamaño, horquilla ⇒ confirmado + motivo
                                     │
                   features (Python) ⇒ PULSNAR + XGBoost
                                     │
              [R · Etapa 3] contexto, replicación, conservación,
                            exclusiones ⇒ tier
                                     │
                        validación con los 45 loci de referencia
```

La etapa 1 va **antes** de `tradeoff`, y su salida vuelve atrás: si excluyes una librería, re-alineas el proyecto entero (§4.1).

### 1.2 Cuatro reglas de diseño

1. **Ninguna etapa borra filas.** Cada criterio agrega columnas; filtrar es una vista que se hace al final, al exportar. Así siempre puedes contar cuántos loci saca cada criterio y en qué orden, que es donde aparecen los errores silenciosos.
2. **Una tabla maestra por locus; los `GRanges` son efímeros.** La verdad es un `tibble` con clave `locus_id`. Para operar con intervalos armas un `GRanges` con `locus_id` en `mcols()`, y el resultado vuelve a la tabla **por `locus_id`**, nunca por posición: `reduce()`, `sort()` y `findOverlaps()` reordenan o fusionan.
3. **Cada criterio = valor + decisión + motivo.** `<crit>_valor` (lo medido), `<crit>_ok` (`TRUE`/`FALSE`/`NA`) y `<crit>_motivo` (texto). `NA` significa *no evaluable* y es distinto de `FALSE`. Un veredicto sin el número al lado esconde bugs: en este repo, `align.sh verificar` daba `ok` a un BAM con 67% de reads sin alinear porque el único umbral miraba otra columna.
4. **El tier es una función pura** de las columnas `_ok`: sin lectura de ficheros ni umbrales adentro. Se prueba con una tabla de verdad (§6.1).

### 1.3 Estructuras de datos

| Objeto | Grano | Columnas clave | Tipo en R |
| :-- | :-- | :-- | :-- |
| `librerias` | 1 fila por corrida | `run, org, estudio, rol, U, P, R, Q, H, N, F` + métricas + `qc_*` | `tibble` |
| `loci` (maestra) | 1 fila por locus | `locus_id, org, rol, seqnames, start, end, strand, largo, reads, mas` + criterios | `tibble` |
| `perfil` | locus × largo × hebra × `XY` × nt 5′ | `locus_id, largo_read, hebra_read, xy, nt5, n` | `tibble` largo |
| `ventanas` | 1 fila por ventana de plegado | `ventana_id, locus_id, seqnames, start, end, strand, seq, m1, m2` | `tibble` (+ `DNAStringSet`) |
| `pliegues` | 1 fila por ventana | `ventana_id, estructura, mfe, motor` | `tibble` |
| `duplex` | 1 fila por ventana | `estrella_ini, estrella_fin, mm_total, mm_asim, loop_max, estr_mas, estr_estrella, estado` | `tibble` |
| modelo génico | 1 por genoma | transcritos, exones, CDS, UTR, intrones | `TxDb` → `GRangesList` |
| `ref` | 1 fila por locus de Johnson | `ref_id, org, tier_paper`, criterios del paper, secuencia | `tibble` |
| `comparacion` | referencia × criterio | `ref_id, locus_id, criterio, paper, tuyo, coincide, triage` | `tibble` largo |

`locus_id` = `"<org>_<rol>:<Name>"`, igual que en `matriz.py`, para que las dos tablas se crucen sin traducir.

### 1.4 Orden de implementación sugerido

1. Lectores con aserciones (§3) y sus tests.
2. `asignar_tier()` con su tabla de verdad (§6.1): es pura y la validación depende de ella.
3. `contexto_genomico()` con rangos sintéticos (§6.3).
4. QC de librerías sobre los casos conocidos (§4.5).
5. Plegado y dúplex con estructuras armadas a mano (§5.6).
6. Replicación, conservación, exclusiones.
7. Validación (§7).

Lo determinista primero: cuando llegues a la validación, una discrepancia no puede venir de una parte que ya probaste aislada.

## 2. Paquetes

| Tarea | Paquete | Por qué este | Ojo |
| :-- | :-- | :-- | :-- |
| Intervalos | **GenomicRanges**, IRanges | solapes, distancias y uniones con hebra y `seqinfo` | `findOverlaps()` respeta la hebra por defecto, y un `*` solapa con las dos |
| Nombres y largos | **GenomeInfoDb** | `Seqinfo` impide comparar cromosomas de ensamblados distintos | `seqlevelsStyle()` solo conoce organismos modelo, no los hongos de tu panel |
| GFF → modelo génico | **txdbmaker** (`makeTxDbFromGFF`) + **GenomicFeatures** (`cdsBy`, `exonsBy`, `intronsByTranscript`, `fiveUTRsByTranscript`, `threeUTRsByTranscript`) | la jerarquía gen → transcrito → exón/CDS ya resuelta | desde Bioconductor 3.19, `makeTxDbFromGFF` vive en txdbmaker |
| GFF/BED crudo | **rtracklayer** `import()` | TE en GFF3, features sin jerarquía | |
| Genoma | **Rsamtools** `FaFile`, `getSeq` | acceso por índice `.fai` sin cargar el genoma; `getSeq` devuelve el reverso complementario en hebra `-` | FASTA sin comprimir o con `bgzip`, no con `gzip` |
| Reads | **GenomicAlignments** `readGAlignments` + `ScanBamParam(tag = c("XY", "RG"), what = "seq")` | lee los tags de YASMA | el `SEQ` de un read en `-` viene en la orientación del genoma |
| Secuencias | **Biostrings** | `DNAStringSet`, `reverseComplement`, `vmatchPattern` | `pairwiseAlignment` se mudó a **pwalign** |
| Tablas | **dplyr** + **readr** (o **data.table**) | joins con `relationship =` y `unmatched =` | separador decimal |
| Excel | **readxl** | | tipos por columna explícitos |
| Programas externos | **processx** | `run()` con argumentos como vector, sin shell, y `error_on_status = TRUE` | |
| Plegado | ViennaRNA: `RNAfold` vía processx, o **reticulate** + módulo `RNA` | el mismo motor que YASMA y `matriz.py` | §5.5 |
| Configuración | **yaml** | umbrales fuera del código | |
| Aserciones | **checkmate** (o `stopifnot`) | | |
| Tests | **testthat** | | |
| Reproducibilidad | **renv**, **digest** (sha256), **sessioninfo** | | |
| Orquestación (opcional) | **targets** | re-ejecuta solo lo que cambió | curva de aprendizaje; un `run_all.R` también sirve |

**Instalación en tu Mac.** R de CRAN (build arm64), `BiocManager` fijado a una versión de Bioconductor y `renv` para el lockfile. Bioconda tiene cobertura parcial en `osx-arm64`, así que el camino con menos sorpresas es no mezclar R de conda con el entorno `srna2`. `RNAfold` ya está en `srna2` (YASMA lo necesita): llámalo por **ruta absoluta** desde la configuración, y R usa el mismo binario que YASMA aunque el entorno no esté activado.

## 3. Entradas: un lector por formato, con aserciones

Regla: **las conversiones de coordenadas ocurren solo en los lectores.** Adentro del pipeline todo es 1-based cerrado (`GRanges`), con los nombres de secuencia del FASTA contra el que alineaste.

### 3.1 Loci de YASMA

- Lee `tradeoff*/loci.txt` y exige que haya uno solo (es la regla de `matriz.py`).
- `Locus` es `chrom:start-stop`, con `start` = `read.reference_start` de pysam: **0-based semiabierto**, y `Length = stop − start` (verificado en `assessClass`, `generics.py`).
- Conversión: `start + 1`, `end = stop`. Aserción: `width == Length`.
- **No uses `loci.gff3` para coordenadas.** YASMA escribe ahí el mismo `start` sin sumarle 1, así que en GFF (1-based) el intervalo mide un nucleótido más que `Length`.
- `Strand` vale `+`, `-` o `.`; el último se vuelve `*`. YASMA asigna `+` si la fracción en `+` es `> 0.8` y `-` si es `< 0.2`, con la fracción **exacta**, y recién después la redondea a 3 decimales para escribir `FracTop`. No recalcules la hebra desde la columna redondeada: en el borde (`FracTop = 0.800`) puede contradecir a `Strand`.
- `sizecall` y `size_1n`…`size_3n` son las **tres clases de tamaño principales**, no conteos por nucleótido. Los conteos por largo salen del BAM (§5.2).
- El nombre del cromosoma se separa por el **último** `:`.

```r
#' Lee loci.txt de yasma tradeoff y lo lleva al esquema interno.
#'
#' @param ruta    ruta a <proyecto>/tradeoff*/loci.txt
#' @param org,rol "sclsc", "primario", ...
#' @param si      Seqinfo del FASTA alineado (Rsamtools::seqinfo(FaFile(...)))
#' @return tibble: locus_id, org, rol, seqnames, start, end (1-based cerrado),
#'   strand ('+', '-', '*'), largo, reads, rpm, reads_unicos, frac_top, mas,
#'   sizecall
leer_loci_yasma <- function(ruta, org, rol, si) {
  # 1. Leer todo como texto (readr::read_tsv(col_types = readr::cols(.default = "c")))
  #    y convertir columna por columna: un "NA" o una coma decimal no pasa en silencio.
  # 2. Exigir la cabecera exacta de assessClass (la lista está en docs/matriz.md).
  # 3. Partir Locus por el último ':' y por '-'  ->  chrom, start0, stop.
  # 4. start = start0 + 1L ; end = stop.
  # 5. Aserción: end - start + 1L == Length  (atrapa el off-by-one).
  # 6. strand: '.' -> '*'.
  # 7. locus_id = paste0(org, "_", rol, ":", Name); sin duplicados.
  # 8. chrom %in% seqlevels(si) y end <= seqlengths(si)[chrom].
  stop("por implementar")
}
```

Test mínimo: una fila con `Locus = "chr1:0-50"` y `Length = 50` da `start = 1`, `end = 50`, `width = 50`.

### 3.2 GFF del genoma

- `txdbmaker::makeTxDbFromGFF(gff, format = "gff3", chrominfo = si)`. Lee las advertencias: lo que no entiende lo **descarta** avisando una sola vez.
- Tres comprobaciones que atrapan un GFF de otra versión del ensamblado, que no hace fallar nada y corre todo unos kb:
  1. `seqlevels(txdb)` ⊆ `seqlevels(si)` y ningún feature más allá del largo de su cromosoma.
  2. Traducir una muestra de CDS (`extractTranscriptSeqs()` sobre `cdsBy(txdb, "tx")`, después `translate()`) y contar codones de parada internos. Con el GFF correcto son ~0; con uno corrido, la mayoría.
  3. Contar genes, transcritos y CDS del `TxDb` contra los del GFF crudo (`rtracklayer::import`).
- **PCG** = gen con al menos un transcrito con CDS.
- **UTR**: mide qué fracción de los transcritos codificantes trae UTR. Muchos GFF de hongos no traen UTR, y entonces la categoría «UTR-exón» queda vacía **por construcción**: un locus en un UTR real sale intergénico o cerca de PCG, y eso le regala la condición «intergénico» del Tier 1. Repórtalo por organismo.

### 3.3 Anotación de TE

- **RepeatMasker `.out`**: tres líneas de cabecera, columnas separadas por espacios, 1-based, hebra `+` o **`C`** (no `-`), clase en `clase/familia`. A veces trae un `*` en la última columna (solapa con otro hit de mayor puntaje).
- **GFF3 (EDTA u otro)**: la clase viene en un atributo (`Classification=`) o en el `type`, según la herramienta.
- Un lector por formato, que devuelva siempre el mismo esquema: `seqnames, start, end, strand, clase, familia, fuente`. Aserción: la anotación es del **mismo ensamblado** (nombres y largos dentro de `si`).

### 3.4 BLAST contra Rfam

- Exige un `-outfmt 6` con columnas explícitas, porque el de defecto no trae ni el largo de la consulta ni la hebra:
  `6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen sstrand qcovhsp`
- 1-based; en hebra menos, `sstart > send`.
- El accession (`RF00005`) se traduce a tipo con la tabla de familias de Rfam (campo `type`: `Gene; rRNA;`, `Gene; tRNA;`, `Gene; miRNA;`, `Cis-reg;`…). Fija la versión de Rfam.
- El e-value depende del tamaño de la base: fija `-dbsize` o `-searchsp`, o usa bitscore.

### 3.5 Librerías

No partas de porcentajes: lee los conteos de `align/library_stats.txt` de YASMA (§4.2). Guarda la ruta y el sha256 de cada fichero.

### 3.6 Referencia de Johnson (xlsx)

- `readxl::read_excel(ruta, sheet = ..., col_types = ...)` con tipos explícitos. Sin ellos, readxl adivina con las primeras 1000 filas, convierte IDs en números, y un porcentaje con formato de Excel llega como `0.055`, no como `5.5`.
- Guarda hoja, rango y sha256: la xlsx es un insumo de la validación igual que el genoma.

## 4. Etapa 1 · QC de librerías

### 4.1 Por qué antes de anotar, y por qué excluir obliga a re-alinear

`yasma align` pesa los multimapeados con la cobertura **única** acumulada de todas las librerías del proyecto (`unique_d`), y `tradeoff` define los loci con todas las librerías juntas: umbrales de abundancia, fusión de clusters, normalización RPM. Sacar una librería **después** no deshace lo que hizo: la colocación de los multimapeados de las demás, los bordes de los loci y los umbrales ya la incluyeron. Excluir = re-alinear y re-anotar el proyecto entero. Después, corre la etapa 1 otra vez: las fracciones `P` y `R` de las otras librerías cambian un poco, y ninguna debería cambiar de estado.

### 4.2 De porcentajes a conteos

`align/library_stats.txt` trae, por read group, los conteos de cada categoría del tag `XY`:

| `XY` | columna | qué es | ¿colocado? |
| :-- | :-- | :-- | :-- |
| `U` | `umap` | un solo lugar | sí |
| `P` | `mmap_wg` | multimapeado, colocado por peso (cobertura única local) | sí |
| `R` | `mmap_nw` | multimapeado sin información de peso, colocado al azar | sí |
| `Q` | `xmap_nw` | sin peso y con más de `--max_random` (3) candidatos | no |
| `H` | `xmap_ma` | más de `-m 50` lugares | no |
| `N` | `xmap_nv` | ningún alineamiento válido con `-v 1` | no |
| `F` | `xmap_fr` | filtrado antes de alinear (largo fuera de 15-50, `N` en la secuencia) | no |

Métricas, cada una con su denominador **explícito**:

| métrica | fórmula | qué lee |
| :-- | :-- | :-- |
| `n_eval` | total − `F` | reads que entraron al alineamiento |
| `f_alin` | (`U` + `P` + `R`) / `n_eval` | colocados |
| `f_sin` | `N` / `n_eval` | de nadie en este genoma |
| `f_multi` | (`P` + `R` + `Q` + `H`) / `n_eval` | alinean en ≥ 2 lugares, colocados o no |
| `f_multi_nocol` | (`Q` + `H`) / `n_eval` | multimapeados perdidos |
| `f_azar` | `R` / (`P` + `R`) | calidad de la colocación: sin peso |
| `D_eff` | colocados − colocados en rRNA/tRNA/organelo | profundidad que informa sobre loci |

**Tu tabla de porcentajes no es una partición**, y hay que saber cómo se calculó antes de ponerle umbrales. `SRR6516244` tiene 95.1% de multimapeo y 11.3% alineado. Eso cuadra si «multimapeo» = `f_multi` (incluye los no colocados) y «alineado» = `f_alin`: casi todo alinea en varios lugares y casi nada se coloca, que es la firma de copias idénticas (`Q`, `H`), como el rDNA en tándem y los tRNA. Si en cambio el 95.1% fuera «de los alineados», el diagnóstico sería otro. Por eso la etapa trabaja con conteos (pregunta 1 de §11).

`D_eff` necesita saber qué es rRNA/tRNA/organelo **antes** de anotar: cuenta los reads colocados que caen en features `rRNA`/`tRNA` del GFF (o de barrnap/tRNAscan-SE si el GFF no los trae) y en las secuencias de organelo. En este repo esa fracción llegó a 12-34% de los reads de una matriz, y cambia entre experimentos.

### 4.3 Sin alinear y multimapeado son dos problemas distintos

| | Mucho **sin alinear** (`N`) | Mucho **multimapeado** (`P+R+Q+H`) |
| :-- | :-- | :-- |
| Pregunta | ¿de quién son estos reads? | ¿dónde van estos reads? |
| ¿Son del genoma? | no, o no de esta versión | sí |
| Causas típicas | huésped (muestras *in planta*), contaminación, micovirus, rDNA o mitocondria ausentes del ensamblado, adaptador mal recortado, kit 4N, cepa divergente | rRNA/tRNA en copias idénticas (degradación), TEs jóvenes, baja complejidad, haplotigos o duplicaciones del ensamblado, **repeticiones invertidas perfectas** |
| Qué daña | potencia (profundidad efectiva); falsos loci por **mapeo cruzado** de reads ajenos con `-v 1` | colocación: con pocos únicos el peso no informa (`R` sube) y aparecen loci de baja profundidad repartidos entre copias; `Q` y `H` se pierden; hebra y tamaño distorsionados en repeticiones |
| Diagnóstico | composición de los `N` (§4.6) | qué son los multimapeados (`Q`/`H`/`R` contra rRNA, tRNA, TE); `f_azar` |
| Tratamiento | arreglable (adaptador, 4N, genoma) → re-procesar, no excluir. Biología ajena → conservar, usar `D_eff` y filtrar loci por mapeo cruzado. Basura → excluir | rRNA/tRNA → la librería vale por su `D_eff`. Métricas de locus también con `U` solo. Marcar los loci con mucha fracción multimapeada, **no** excluirlos: las IR perfectas son lo que buscas (§5.3) |

**El mapeo cruzado, en números.** Una secuencia de 21 nt al azar cae a ≤ 1 diferencia de una posición dada con probabilidad (1 + 21·3)/4²¹ ≈ 1.5·10⁻¹¹. En un genoma de 39 Mb (≈ 7.8·10⁷ posiciones contando las dos hebras) son ≈ 10⁻³ coincidencias esperadas por secuencia, y más en un genoma real, que no es azar. Con miles de secuencias distintas del huésped, alguna cae. Si esa es un miRNA de planta con 10⁵ reads, el resultado es un «locus» con miles de reads, de 21 nt y de una sola hebra: idéntico a lo que buscas. Si hay RNA de huésped, cruza los MAS contra los miRNAs y el genoma del huésped y marca los que coinciden.

### 4.4 Tres capas y tres estados

Salida por librería: `qc_estado_auto` ∈ {`PASA`, `REVISAR`, `FALLA`} y `qc_motivo`. La decisión final (`qc_decision`) puede diferir del estado automático **solo con evidencia escrita** (§4.7).

1. **Piso absoluto → `FALLA`.** `f_alin` por debajo de un piso (el `MUY BAJA` de `align.sh verificar` es 10%) o `D_eff` por debajo del mínimo útil. El mínimo de `D_eff` es una pregunta de potencia: un locus necesita 50 reads en el proyecto (`--min_abundance`), y un locus a 10 RPM da 10 reads por millón efectivo.
2. **Comparación relativa → `REVISAR`.** Dos niveles: la librería contra su estudio (heterogeneidad dentro del estudio = falla de librería) y el estudio contra los demás del mismo organismo (todo el estudio bajo = tipo de muestra, protocolo o genoma). Usa medianas y MAD sobre `logit(f_alin)`. Con tres estudios por organismo es descriptivo, no un test. Ojo con MAD = 0 cuando todas las librerías coinciden: divide por cero.
3. **Diagnóstico → resuelve `REVISAR`.** Se clasifica la causa: arreglable, ajena-conservar o basura-excluir (§4.6). Es manual y queda escrito.

Además, dos marcas sin umbral de falla propio, que siempre mandan a `REVISAR`: `f_sin > 0.5` y `f_multi_nocol > 0.5`. Son los avisos de `align.sh verificar` (que mira `SIN_AL` y `H` por encima del 50%).

```r
#' Métricas de QC por librería, a partir de los conteos XY.
#'
#' @param stats tibble con run, org, estudio, rol, U, P, R, Q, H, N, F (enteros)
#' @return stats + n_eval, f_alin, f_sin, f_multi, f_multi_nocol, f_azar
metricas_libreria <- function(stats) {
  # - Aserción: conteos enteros >= 0, sin NA, n_eval > 0.
  # - Cada fracción con su denominador explícito (tabla de §4.2).
  # - No redondear acá: redondear solo al imprimir.
  # - Invariante: U+P+R+Q+H+N+F == total, fila por fila.
  stop("por implementar")
}

#' Estado automático de QC.
#'
#' @param m   salida de metricas_libreria() + d_eff
#' @param cfg umbrales de config.yaml: piso_alin, piso_deff, tope_sin,
#'            tope_multi_nocol, z_rel
#' @return m + qc_estado_auto, qc_motivo (todas las razones, separadas por ';')
clasificar_qc <- function(m, cfg) {
  # 1. Capa 1: FALLA si f_alin < piso_alin o d_eff < piso_deff.
  # 2. Marcas: f_sin > tope_sin, f_multi_nocol > tope_multi_nocol.
  # 3. Capa 2: z robusto de logit(f_alin) dentro del estudio y entre estudios
  #    del organismo (cuidar MAD == 0 y estudios de una sola librería).
  # 4. Estado = el peor de las capas; motivo = TODAS las razones, no la primera.
  # 5. Nunca PASA si hay alguna marca.
  stop("por implementar")
}
```

> **D1 · Pisos y topes del QC.** `piso_alin`, `piso_deff`, `tope_sin`, `tope_multi_nocol`, `z_rel`.
> - Pisos altos: pierdes librerías con información, y con ellas potencia de réplica.
> - Pisos bajos: entran librerías cuyo aporte es sobre todo ruido de colocación o mapeo cruzado.
> - Qué mirar: `D_eff` frente a la profundidad que necesitan tus loci de interés para pasar `--min_abundance`, y cómo cae la sensibilidad de la réplica con la profundidad (§6.2).

### 4.5 Los casos conocidos son el banco de pruebas

| Corridas | Estudio | Dato | Estado esperado |
| :-- | :-- | :-- | :-- |
| SRR9972089 | *Coprinopsis* Lau2020 | 5.5% alineado, 88.2% sin alinear | `FALLA` (piso) |
| SRR9972090 | *Coprinopsis* Lau2020 | 7.2%, 88.1% | `FALLA` (piso) |
| SRR9972092, SRR9972093 | *Coprinopsis* Lau2020 | 15.2%, 15.6% | `REVISAR` o `FALLA` (relativa: 3-4× por debajo de Lau2018) |
| SRR6516244 | *Fusarium* Zeng2018 | 95.1% multimapeo, 11.3% alineado | `REVISAR` o `FALLA` (multimapeo no colocado) |
| SRR6516245 | *Fusarium* Zeng2018 | 80.8% multimapeo | `REVISAR` o `FALLA` |
| 6 de Lau2018 | *Coprinopsis* | 49.5–61.8% | `PASA` |
| 6 de Xia2020 | *Sclerotinia* | 18.3–22.8%, uniforme | `REVISAR` → §4.6 |

Escríbelos como tests de `testthat` con los **conteos**, no con los porcentajes. Lo que el banco exige:

1. Ninguna de las malas sale `PASA`.
2. Ninguna de Xia2020 sale `FALLA` sin diagnóstico.
3. Las seis de Lau2018 salen `PASA`.

Lo que **no** tiene que hacer: poner un umbral entre 15.6 y 18.3 para separar Lau2020 de Xia2020. Un corte elegido entre dos casos a 2.7 puntos es memorizar el banco, no una regla, y se cae con el primer organismo nuevo. Lo que separa a esos dos estudios no es el número sino el patrón: Lau2020 es **heterogéneo** dentro del estudio (5.5 a 15.6) y está lejos del estudio sano del mismo organismo; Xia2020 es **uniforme**. Eso lo ve la capa relativa y lo resuelve la diagnóstica.

### 4.6 Xia2020: ¿librería mala u organismo con mucho RNA no genómico?

Seis librerías entre 18.3 y 22.8% apuntan a una causa **sistemática** (tipo de muestra, protocolo o referencia), no a fallas de librería, que suelen ser dispersas, como en Lau2020. Lo sistemático puede ser bueno (RNA de huésped o de virus, rDNA fuera del ensamblado) o malo (adaptador, degradación). Diagnósticos, del más barato al más caro, y qué distingue cada uno:

| # | Diagnóstico | Si da… | …entonces |
| :-- | :-- | :-- | :-- |
| 0 | Metadatos SRA/ENA: tejido, huésped, *in planta* o cultivo, cepa, kit | infección o tejido mixto | esperas RNA del huésped en `N` |
| 1 | ¿La fracción **alineada** es una librería de sRNA? Pico en 20-24 nt, sesgo de nt 5′, loci de una sola hebra, complejidad, concordancia entre las seis (Spearman de los conteos por locus) | sí | la librería trae información; el problema, si lo hay, está en los `N` |
| 2 | Largo y nt 5′ de los `N` contra los alineados | mismo pico | sRNAs genuinos de otra fuente |
| | | corrido en +4 u +8 | kit 4N: se arregla recortando (ver `de_quien.py`) |
| | | ancho, sin pico | degradación |
| | | > 30 nt | restos de adaptador o rRNA |
| 3 | Composición de los `N`: colapsar a secuencias únicas, tomar las más abundantes hasta cubrir ~80% de los `N` y clasificarlas contra rRNA (SILVA/SortMeRNA), mitocondria, genoma y miRNAs del huésped (miRBase), micovirus, adaptadores y baja complejidad | una fuente biológica explica la mayoría | «organismo o muestra con RNA no genómico»: conservar |
| 4 | ¿Tu ensamblado tiene la unidad de rDNA y el genoma mitocondrial? (buscar 18S/28S y *cox1*) | no | parte de los `N` es estructural y afecta a **todos** los estudios del organismo |
| 5 | Re-alinear una muestra relajando: `-v 2`, cortando 4 nt por punta, contra otra cepa | sube mucho | problema de procesamiento o de referencia: arreglable |
| 6 | Comparar con los demás estudios de *Sclerotinia*, incluido tu duplicado | también ~20-30% | propiedad del organismo o del ensamblado |
| | | ~70% | propiedad del estudio |

Regla de decisión: **conservar** si (1) pasa y (3) o (4) explican el grueso de los `N`; **re-procesar** si (2) o (5) muestran un problema de procesamiento; **excluir** si (1) falla (sin pico, degradada) y los `N` quedan sin explicar.

Ojo con la circularidad. Xia2020 aporta los loci de referencia más valiosos de *Sclerotinia*, y por eso mismo **no puede ser un argumento para conservarla**: si la conservas porque ahí están los Tier 1, la validación de *Sclerotinia* deja de ser independiente. Decide con criterios que no miren los 45 loci y deja la decisión escrita **antes** de correr la validación.

> **D2 · Xia2020.** Se decide con la tabla de arriba, no con el porcentaje. Si los `N` resultan ser RNA de huésped, conservarla implica además el filtro de mapeo cruzado de §4.3.

### 4.7 Decisiones manuales con evidencia

Un ledger en git (por ejemplo `qc_decisiones.tsv`) con `run, qc_estado_auto, qc_decision, evidencia, fecha`. Reglas:

- Una fila sin `evidencia` hace fallar la lectura del ledger.
- La evidencia es un **número medido** («73% de los `N` son de micovirus, diagnóstico 3»), no una opinión.
- El estado automático se guarda al lado: si cambias un umbral y una librería cambia de estado, lo ves.
- No la mezcles con `data/excluidas.tsv`, si la conservas: esa dice «no es sRNA-seq»; ésta, «es sRNA-seq y no sirve». Son evidencias distintas, y un revisor pregunta por cada una.

```r
#' Aplica las decisiones manuales sobre el estado automático.
#'
#' @param qc     salida de clasificar_qc()
#' @param ledger ruta a qc_decisiones.tsv
#' @return qc + qc_decision, qc_evidencia, qc_origen ("auto" | "manual")
aplicar_decisiones <- function(qc, ledger) {
  # - Cada run del ledger existe en qc (si no, error: es un typo).
  # - evidencia no vacía; qc_decision en {PASA, EXCLUIR}.
  # - Sin fila en el ledger: PASA -> PASA, FALLA -> EXCLUIR, REVISAR -> error,
  #   para que ningún REVISAR llegue a la anotación sin una decisión escrita.
  # - Avisar fuerte si el ledger convierte un FALLA en PASA.
  stop("por implementar")
}
```

## 5. Etapa 2 · Validez de la horquilla

### 5.1 Qué produce

Por locus: las columnas de hebra (`hebra_*`), de tamaño (`tam_*`) y de horquilla (`horq_*`), y una decisión agregada, `confirmado` (`TRUE`/`FALSE`/`NA`), con `confirmacion_motivo`. Guarda **todas** las fallas, no solo la primera: la validación compara criterio por criterio (§7), y con la primera falla sola no sabes si los demás criterios coinciden.

### 5.2 Perfil de reads por locus, desde el BAM

```r
#' Cuenta reads por locus según largo, hebra, categoría XY y nt 5'.
#'
#' @param bam  ruta al BAM de yasma align (con índice .bai)
#' @param loci GRanges con mcols(loci)$locus_id
#' @param cfg  rango de largos, tamaño del bloque
#' @return tibble largo: locus_id, largo_read, hebra_read, xy, nt5, n
perfil_reads <- function(bam, loci, cfg) {
  # - Leer por cromosoma o por bloques de loci, no el BAM entero:
  #   ScanBamParam(which = bloque, what = "seq", tag = c("XY", "RG"),
  #                flag = scanBamFlag(isUnmappedQuery = FALSE)).
  # - 'which' devuelve un read una vez POR RANGO que lo solapa: asignar con
  #   findOverlaps() propio y exigir que ningún read caiga en dos loci.
  # - nt5: en hebra '+' es la primera base de SEQ; en '-', el complemento de
  #   la ÚLTIMA (SEQ viene en la orientación del genoma).
  # - Invariante: sum(n) por locus == Reads de loci.txt. La regla de YASMA es
  #   fetch solapado sin no mapeados; es el mismo chequeo que hace matriz.py.
  stop("por implementar")
}
```

Los reads `Q`, `H`, `N` y `F` están en el BAM como no mapeados (flag 4) con su `XY`; el filtro `isUnmappedQuery = FALSE` los deja afuera.

### 5.3 Especificidad de hebra

Un precursor en horquilla se transcribe de **una** hebra, y los dos brazos están en ella. Un locus de siRNA de dsRNA bidireccional da reads en las dos.

- `frac_top` = reads en `+` / reads (el `FracTop` de YASMA).
- `frac_top_U` = lo mismo, con `XY == "U"` solamente.
- `sesgo` = |2·frac − 1|: 0 = sin hebra, 1 = una sola (es `sesgo_hebra` de `matriz.py`).
- YASMA: `+` si `FracTop > 0.8`, `-` si `< 0.2`, si no `.`. **`yasma hairpin` ni siquiera evalúa los `.`.**

**El artefacto de las repeticiones invertidas.** En una IR perfecta, un read del brazo A (hebra `+`) es idéntico al reverso complementario del brazo B, así que alinea perfecto en dos lugares: A en `+` y B en `-`. Es un multimapeado de dos posiciones en hebras opuestas. Sin cobertura única que desempate, `yasma align` lo coloca al azar, la mitad de los reads cae en la hebra equivocada, `FracTop` ronda 0.5 y el locus sale `.`. La horquilla perfecta —la más «horquilla» de todas— queda sin hebra y sin evaluar. Si los brazos tienen ≥ 2 diferencias dentro de un read, ese read ya es único y la hebra se recupera.

`frac_top_U` separa los dos casos: en una IR, los reads únicos (del lazo, o de las diferencias entre brazos) están en una sola hebra; en un dsRNA bidireccional, los únicos también están en las dos.

Receta:

1. Si hay suficientes `U` (`n_U ≥ n_min`), decide la hebra con `frac_top_U`.
2. Si no, y la fracción multimapeada del locus es alta: `hebra_ok = NA` con motivo `IR_indeterminable`, **no** `FALSE`. El locus va al detector de IR (§5.9): autoalineamiento del locus contra su reverso complementario (EMBOSS `einverted`, o `blastn` del locus contra sí mismo en hebra menos) y plegado en las dos hebras.

> **D3 · Hebra.** Umbral (0.8 como YASMA, u otro), todos los reads o solo `U`, y `n_min`.
> - Todos los reads: comparable con YASMA y con Johnson; pierdes las IR perfectas sin ningún aviso.
> - Solo `U`: recuperas las IR; con pocos `U` el criterio queda en `NA` y hay que manejarlo.
> - Qué mirar: cuántos loci cambian de estado entre las dos opciones, y si son largos y muy multimapeados (IR) o cortos (ruido).

### 5.4 Predominio de 20-24 nt

- `tam_f20_24` = reads de 20-24 nt / reads de 15-50 nt del locus; además, `tam_modal` y `tam_f_modal`.
- En YASMA, `sizecall` usa 15-30 fijo y `hairpin` se salta los loci con `sizecall == "N"`. Y `tradeoff` ya descartó con `--min_size 19` y con `skew > 0.9` fuera de 20-24.
- Ojo con los animales de entrenamiento: los piRNAs (24-32 nt) vienen de clusters largos y de una sola hebra. Una ventana 20-24 los saca, que probablemente es lo que quieres; anota cuántos.

> **D4 · Tamaño.** Ventana fija 20-24 o por reino (plantas 21 y 24, animales ~22, hongos: medir), umbral sobre `tam_f20_24`, y si cuentas reads o secuencias únicas.
> - Ventana fija: un solo criterio para los tres reinos, comparable; castiga a los reinos cuyo pico cae en el borde.
> - Por reino: más fiel a la biología; abre la puerta a ajustar hasta que salga lo esperado. Si lo haces, fija las ventanas **antes** de mirar los 45 loci.
> - Qué mirar: la distribución de `tam_f20_24` en los positivos de entrenamiento (MirGeneDB) y en los loci marcados como rRNA/tRNA.

### 5.5 Plegado

**Qué secuencia.** Lo que hace `hairpin.py` de YASMA v1.1.1, leído en el código y no en la ayuda:

| Locus | Qué pliega |
| :-- | :-- |
| hebra `.` o `sizecall == "N"` | nada |
| ≤ 300 nt (`--max_length`, por defecto 300) | el locus entero |
| < 100 nt | además, dos ventanas de 250 nt: una que termina donde termina el locus y otra que empieza donde empieza |
| > 300 nt | ventanas de 200 nt con paso 50 a lo largo del locus, solo las que contienen el MAS (salvo `--ignore_subhairpins`) |

La ayuda de `--max_length` dice que los loci más largos no se consideran; el código los recorre en ventanas. Créele al código. `matriz.py` hace otra cosa: MAS ± 80 nt.

Consecuencias que tienes que manejar:

- **El brazo de la estrella puede estar fuera del locus.** Si la estrella casi no tiene reads, `tradeoff` no la mete en el intervalo, y plegar solo el locus no la encuentra. Por eso YASMA agrega las ventanas laterales a los loci cortos. Tus ventanas tienen que pasar los bordes del locus.
- **Ventana chica**: la estrella cae afuera → falsa «sin horquilla».
- **Ventana grande**: el MAS se aparea con segmentos lejanos o forma multi-loops → falsa «estructura secundaria». Y el MFE de una ventana más larga siempre es más negativo: no compares MFE entre ventanas de largo distinto.
- **Brazo largo**: si el compañero del MAS está a más de ~100-150 nt, ninguna ventana de 200 lo contiene. Las IR largas son invisibles para ese esquema (§5.9).

```r
#' Ventanas candidatas de plegado.
#'
#' @param loci tibble maestra (con coordenadas del MAS: mas_start, mas_end)
#' @param si   Seqinfo (para recortar en los bordes del cromosoma)
#' @param cfg  flancos a probar (p. ej. 60, 100, 150, 250), largo máximo
#' @return tibble ventanas: ventana_id, locus_id, seqnames, start, end, strand,
#'   m1, m2 (posición del MAS DENTRO de la ventana, en la orientación del
#'   transcrito)
ventanas_plegado <- function(loci, si, cfg) {
  # - Centradas en el MAS, en la hebra del locus, recortadas al cromosoma:
  #   en el borde la ventana queda asimétrica (probar ese caso).
  # - m1, m2 en coordenadas de la secuencia que se va a plegar: en hebra '-'
  #   se cuentan desde el FINAL de la ventana genómica. El bug que encontró
  #   mutar.py en matriz.py se escondía porque el banco usaba un MAS centrado,
  #   donde los dos cálculos dan lo mismo.
  # - Loci sin hebra (NA por IR): una ventana por hebra.
  stop("por implementar")
}
```

> **D5 · Ventanas.** Como YASMA (locus ≤ 300 entero, laterales de 250, ventanas de 200), MAS ± varios flancos, o plegado local (`RNALfold -L <span máximo>`).
> - Como YASMA: comparable con el oráculo (§7.5) y, si Johnson usó YASMA, con el paper; ciego a brazos lejanos.
> - Varios flancos: recupera estrellas fuera del locus; hay que elegir entre ventanas con un criterio que no sea el MFE crudo.
> - Plegado local: encuentra horquillas largas; el *span* máximo es otro parámetro, y la salida es más difícil de comparar.

**En qué hebra.** La del transcrito: reverso complementario si el locus es `-`. No da igual: un par G·U en una hebra es C·A —que no se aparea— en la otra, así que la estructura y el MFE cambian. Plegar la hebra equivocada no falla; da otra estructura. La comprobación barata es que el MAS (como RNA) esté en la secuencia plegada exactamente en `m1:m2`, que es el estado `MAS not found in hairpin sequence` de YASMA.

**Con qué motor.**

| Opción | A favor | En contra |
| :-- | :-- | :-- |
| `RNAfold` por línea de comandos (processx; FASTA por `--infile`; `--noPS`) | el mismo motor que YASMA; en lote; nada que configurar en R | parsear la salida; ruta absoluta al binario de `srna2` |
| reticulate + módulo `RNA` | **idéntico** a YASMA (`RNA.fold_compound(seq).mfe()`) y a `matriz.py`; acceso a `ptable` y `loopidx_from_ptable` | configurar reticulate contra el entorno conda; un puente más que se puede romper |
| un paquete de R/Bioconductor | — | que yo sepa, ninguno pliega con ViennaRNA sin llamar al binario: LncFinder (CRAN) envuelve `RNAfold`, y R4RNA lee y dibuja estructuras pero no pliega. Verifícalo con `BiocManager::available()` |

Recomendación: el **mismo motor y la misma versión** que YASMA, por cualquiera de las dos primeras vías. Así, si discrepas con YASMA o con Johnson, la diferencia no puede venir del motor. Parámetros por defecto (37 °C, Turner 2004, `dangles = 2`, pares aislados permitidos), que son los de `fold_compound` en YASMA; si cambias alguno (por ejemplo `--noLP`), la comparación con YASMA pasa a tener una diferencia de parámetros. Guarda `RNAfold --version` en la salida.

La línea de estructura de `RNAfold` termina en `( -12.30)`, con espacios variables: parsea con `\(\s*(-?[0-9.]+)\)\s*$`.

```r
#' Pliega un lote de ventanas con ViennaRNA.
#'
#' @param ventanas tibble con ventana_id y seq (convertir T -> U)
#' @param cfg      ruta del binario (o entorno de reticulate), parámetros
#' @return tibble: ventana_id, estructura (dot-bracket), mfe, motor (versión)
plegar <- function(ventanas, cfg) {
  # - FASTA temporal con IDs = ventana_id, sin espacios.
  # - processx::run(cfg$rnafold, c("--noPS", "--infile", fasta),
  #                 error_on_status = TRUE)   (o reticulate)
  # - Parsear de a tres líneas: >id, secuencia, estructura + (mfe).
  # - Aserciones: tantos resultados como ventanas; nchar(estructura) ==
  #   nchar(seq); los mismos IDs; mfe numérico.
  stop("por implementar")
}
```

> **D6 · Normalizar el MFE.** YASMA exige `mfe / largo < -0.2` (largo de la ventana plegada).
> - `mfe/nt`: barato y comparable con YASMA; depende del largo de la ventana y del GC del genoma.
> - z contra barajados que conservan dinucleótidos (a lo randfold): corrige el GC; multiplica el costo por el número de barajados, y hay que fijar la semilla.
> - Qué mirar: si `mfe/nt` separa distinto a los positivos de los no etiquetados en genomas de GC distinto.

### 5.6 Del dot-bracket al dúplex

**Tabla de pares.** Un vector entero `p` del largo de la secuencia: `p[i] = j` si `i` se aparea con `j`, y `0` si no. Se construye con una pila. Tests que tu función tiene que pasar:

```r
expect_equal(tabla_pares("((..))"),   c(6L, 5L, 0L, 0L, 2L, 1L))
expect_equal(tabla_pares("(.(..).)"), c(8L, 0L, 6L, 0L, 0L, 3L, 0L, 1L))
expect_error(tabla_pares("(()"))
expect_error(tabla_pares("{..}"))   # una estructura MFE solo trae ( ) .
```

**El MAS en la ventana** sale de las coordenadas (`m1`, `m2`), no de buscar la cadena: si el MAS aparece dos veces en la ventana, la búsqueda elige mal sin avisar. Después verifica que `substr(seq, m1, m2) == mas`.

**La estrella**, con la regla de YASMA (`find_star`: desplazamiento de 2 nt por los voladizos 3′ del dúplex de Dicer). Sea `a` la primera posición apareada del MAS, `b` la última, `izq = a − m1` (nt sin aparear antes) y `der = m2 − b`:

```text
estrella_fin = p[a] + izq + 2
estrella_ini = p[b] − der + 2
```

Vale con el MAS en cualquiera de los dos brazos. Comprobación a mano: con un dúplex perfecto (`izq = der = 0`), la estrella mide lo mismo que el MAS y empieza dos nucleótidos más allá del compañero del último nt del MAS. Escribe ese caso como test antes de implementar.

**Las métricas del dúplex** recorren los pares consecutivos del MAS que caen en la estrella. Entre los pares `(i_t, p[i_t])` e `(i_t+1, p[i_t+1])`, sean `gM = i_t+1 − i_t − 1` y `gS = p[i_t] − p[i_t+1] − 1` los nt sin aparear en cada brazo:

| métrica | fórmula |
| :-- | :-- |
| desapareados totales | Σ max(`gM`, `gS`) |
| asimétricos | Σ \|`gM` − `gS`\| |
| loop interno mayor | max(`gM` + `gS`) |

YASMA cuenta casi lo mismo, pero no exactamente: recorre las **columnas** de un alineamiento del dúplex extendido ± 5 nt y solo se salta las columnas donde los dos lados son flanco; y su `largest_loop` usa la descomposición en loops de ViennaRNA (`loopidx_from_ptable`), así que un nt del MAS sin aparear que cae en el loop exterior o en el terminal suma **el loop entero**. Espera diferencias de 1-2 en los extremos; una diferencia en el medio del dúplex es un bug.

```r
#' Estrella predicha y métricas del dúplex de una ventana plegada.
#'
#' @param p      tabla de pares (entero; 0 = sin pareja)
#' @param m1,m2  posición del MAS en la ventana
#' @param offset voladizo 3' (2, como YASMA)
#' @return lista: estado ("ok" o el modo de falla), estrella_ini, estrella_fin,
#'   mm_total, mm_asim, loop_max, estr_mas, estr_estrella
evaluar_duplex <- function(p, m1, m2, offset = 2L) {
  # Orden de las comprobaciones (cada una es un estado de falla, §5.7):
  # 1. ¿Algún nt del MAS apareado?                   no -> sin_horquilla
  # 2. ¿Algún nt del MAS apareado con otro del MAS?  sí -> estructura_en_mas
  # 3. Estrella con la regla de arriba.
  # 4. ¿La estrella cae dentro de la ventana?        no -> estrella_fuera
  #    (que el llamador reintente con una ventana más grande)
  # 5. ¿MAS y estrella se solapan?                   sí -> sin_horquilla
  # 6. ¿Todo nt apareado del MAS tiene su pareja en la estrella (± tolerancia)?
  #                                                  no -> estructura_en_duplex
  # 7. Lo mismo para la estrella.
  # 8. Métricas por huecos entre pares consecutivos (tabla de arriba).
  stop("por implementar")
}
```

### 5.7 Los tres modos de falla, operativos

**1. «No valid hairpin recovered».** En ninguna ventana hay un dúplex MAS-estrella geométricamente válido. Agrupa los estados de YASMA `MAS not found in hairpin sequence`, `star positioning error` (ningún nt del MAS apareado), `no star positions found`, `star expands outside of hairpin` y `mas and proposed star overlap`. Dos distinciones que YASMA no hace y tú sí deberías:

- `estrella_fuera` en todas las ventanas puede ser una **ventana chica** y no la falta de horquilla: reintenta con más flanco antes de declarar la falla.
- Un locus no evaluado (sin hebra, `sizecall == "N"`, IR indeterminable) es `NA`, no falla. **[paper]**: si Johnson cuenta los no evaluados como «no valid hairpin».

**2. «Secondary structure in duplex».** El dúplex no es una hélice simple de dos hebras. Definición operativa, la de YASMA: en el tramo del MAS (y en el de la estrella), la cadena de plegado tiene **un solo tipo de paréntesis**. Si aparecen `(` y `)` a la vez, el tramo cruza un loop y se aparea consigo mismo (`find_secondary_structures` y `get_duplex` en `hairpin.py`). Generalízalo con la tabla de pares: todo nt apareado del MAS tiene su pareja dentro de la estrella (± 2 nt de tolerancia); si alguno se aparea con otra cosa, el MAS participa en dos hélices.

**3. «Más de 20 mismatches en el dúplex».** Se cuentan con las fórmulas de §5.6. Antes, una advertencia: los umbrales de YASMA para un dúplex de tipo miRNA son ≤ 5 desapareados, ≤ 3 asimétricos y loop mayor ≤ 4, y **el 20 no aparece en su código**. En un dúplex de 20-24 nt, más de 20 desapareados es no tener dúplex, así que el umbral solo tiene sentido si «dúplex» es **el tallo completo** de la región que produce sRNAs, en una hpRNA de cientos de nt. Implementa el contador parametrizado por región y guarda el **valor**, no solo el booleano: alinear tu definición con la del paper queda en un cambio de configuración.

> **D7 · El dúplex del modo de falla 3.** **[paper]**: qué región (MAS-estrella o tallo completo), si cuenta columnas o nucleótidos, si cuenta los extremos y los voladizos.

### 5.8 Los demás criterios de YASMA (tipo miRNA)

`assess_miRNA` en `hairpin.py`, como referencia:

| criterio | definición | umbral |
| :-- | :-- | :-- |
| `mfe_per_nt` | MFE / largo de la ventana plegada | < −0.2 |
| `mismatches_total` | columnas sin aparear en el dúplex | ≤ 5 |
| `mismatches_asymm` | de esas, las que tienen hueco en un solo lado | ≤ 3 |
| `largest_loop` | mayor loop (descomposición de ViennaRNA) que toca el MAS o la estrella | ≤ 4 |
| estructuras | ni el MAS ni la estrella con estructura interna | — |
| `p_constellation` | fracción de reads que solapan el MAS o la estrella | > 0.9 |
| `precision` | reads a ≤ 1 edición del MAS o de la estrella / reads del locus | > 0.75 |
| estrella encontrada | candidatos a < 8 ediciones de la estrella canónica; se cuentan los reads a ≤ 1 | reads > 0 |

Son criterios de **procesamiento preciso**, o sea de miRNA. Una hpRNA que da siRNAs a lo largo de todo el tallo falla `precision` y `p_constellation` por naturaleza, no por defecto.

> **D8 · Qué exige `confirmado`.** Solo horquilla válida (modos de falla 1-3), o horquilla + criterios de tipo miRNA.
> - Solo horquilla: coherente con «hairpin RNAs» y con tu objetivo de descubrir hpRNA; más candidatos y más falsos positivos.
> - Horquilla + miRNA: comparable con la anotación clásica; deja afuera las hpRNA.
> - Alternativa: una columna `clase_horquilla` ∈ {`miRNA`, `hpRNA`, `ninguna`}, y que `confirmado` acepte las dos primeras. **[paper]**: qué exigió Johnson para confirmar.

### 5.9 ¿Techo de largo del locus?

Tres hechos antes de decidir:

1. **El largo del locus no es el largo de la horquilla.** `tradeoff` fusiona clusters a menos de 500 nt (`--merge_dist 500` en este repo): un locus de varios kb puede contener una horquilla de 80 nt y otras cosas.
2. **Plegar cuesta O(L³) en tiempo y O(L²) en memoria**, y el MFE global de una secuencia de kb no es confiable para las estructuras locales. Por eso YASMA pliega ventanas de 200.
3. **Con ventanas de 200 alrededor del MAS, una IR cuyo brazo complementario está lejos no se recupera nunca.** Si Johnson usó la lógica de YASMA, parte de sus «no valid hairpin» en loci largos puede ser del método. **[paper]**.

| | A · Techo 500-1000 nt | B · Sin techo, sin más | C · Sin techo como filtro, con estratos |
| :-- | :-- | :-- | :-- |
| Qué hace | descarta loci largos antes de evaluar | evalúa todo igual | evalúa todo; el largo es una columna y el método depende del estrato |
| Plegado | global, barato | global en kb: caro y poco confiable | ventanas en torno al MAS + detector de IR para los largos |
| hpRNA/IR largas | excluidas por construcción, **sin rastro** | presentes, pero el plegado global las evalúa mal | presentes y evaluadas con el método que les sirve |
| Solape con CDS/TE | menos | crece con el largo: más Tier 4 por construcción | se mide sobre el núcleo (reads u horquilla), no sobre la envolvente |
| Modelo PU | el conjunto no etiquetado pierde la clase larga | ve la clase larga con métricas sesgadas | ve la clase larga; el largo puede ser feature (decide si es fuga) |
| Comparable con la literatura de miRNA | sí | no | sí, en el estrato corto |

Tu decisión (sin techo) es **B o C**, y la diferencia importa: B sin las medidas de C hereda los tres problemas de su columna. Si lo que le preocupa a tu tutor son los falsos positivos de clusters fusionados, eso se ataca partiendo la envolvente por huecos de cobertura, no descartando lo largo. Dos cosas que ayudan a defender la decisión:

- Reporta qué habría sacado un techo: cuántos loci, y cuántos de ellos pasan los demás criterios. Hace visible el costo.
- Mira cuántos de los 45 loci de referencia miden más de 500 y más de 1000 nt. Si alguno los supera, el techo contradice tu propia validación.

> **D9 · Techo de largo.** A, B o C. Si eliges C: los estratos (por ejemplo ≤ 300 / 300-1000 / > 1000, alineados con las ventanas de YASMA), el detector de IR y qué región del locus se usa para los solapes.

## 6. Etapa 3 · Tiers

### 6.1 La función de tier

Con las definiciones de tu mensaje:

| Tier | Regla |
| :-- | :-- |
| 4 | al menos una exclusión: solape con TE, solape con CDS, hit en Rfam de RNA estructural, confirmación fallida |
| 1 | sin exclusiones y las tres condiciones: confirmado y replicado; intergénico; conservado en ≥ 2 genomas |
| 2 | sin exclusiones y dos de las tres (se permite solapar un PCG si no toca CDS) |
| 3 | sin exclusiones y menos de dos |

Las exclusiones se evalúan **primero**. Como `confirmado == FALSE` ya es exclusión, la primera condición se reduce a `replicado` en todo locus que llegue a evaluarse.

**El problema de los `NA`.** `case_when()` trata una condición `NA` como `FALSE` y pasa a la regla siguiente: un locus con la conservación sin calcular cae a Tier 2 o 3 sin aviso. Y `sum(c(TRUE, NA, TRUE), na.rm = TRUE)` da 2: «dos de tres» cuando en realidad no se sabe. La solución es calcular dos cotas:

- `tier_opt`: condiciones positivas `NA → TRUE`, exclusiones `NA → FALSE`.
- `tier_pes`: condiciones positivas `NA → FALSE`, exclusiones `NA → TRUE`.
- Si coinciden, ese es el tier. Si no, `tier = NA` y `tier_rango = "1-3"` (por ejemplo). «Indeterminado» es un resultado, y el rango dice qué falta medir.

```r
#' Tier de cada locus. Función pura y vectorizada.
#'
#' @param replicado,intergenico,conservado               lógicos con NA
#' @param excl_te,excl_cds,excl_rfam,excl_confirmacion   lógicos con NA
#' @return tibble: tier_opt, tier_pes, tier (NA si difieren), tier_rango
asignar_tier <- function(replicado, intergenico, conservado,
                         excl_te, excl_cds, excl_rfam, excl_confirmacion) {
  # - Todos los argumentos del mismo largo (checkmate).
  # - Una función interna tier_de(...) que no acepta NA, llamada dos veces
  #   con las sustituciones de las dos cotas.
  # - Ni umbrales ni lectura de ficheros acá adentro.
  stop("por implementar")
}
```

Tests: las 3⁷ = 2187 combinaciones de `TRUE`/`FALSE`/`NA` caben en un `expand.grid()`. Propiedades que tienen que valer en todas:

- `tier_opt <= tier_pes` (1 es el mejor).
- Sin ningún `NA`, `tier_opt == tier_pes`.
- Con cualquier exclusión `TRUE`, `tier_opt == tier_pes == 4`.
- Cambiar un `NA` por `TRUE` o `FALSE` nunca saca el tier del intervalo `[tier_opt, tier_pes]`.

> **D10 · Qué reportar con los indeterminados.** El rango (honesto, menos cómodo) o la cota pesimista (conservador: nunca asciende sin evidencia). La optimista, nunca.

### 6.2 Replicación

El primario es el set de descubrimiento; el duplicado, un experimento independiente del mismo organismo. Reglas posibles:

| Regla | Qué exige | Medido en `gadmo` (este repo, `matriz.py replica`) |
| :-- | :-- | :-- |
| a · locus del duplicado | un locus del duplicado que se solapa y cuyo MAS coincide con el del primario por semilla: 8 nt exactos en 5′, ≤ 1 diferencia, ± 3 nt de largo | replican el 71% de los positivos y el 18% del resto |
| b · reads del duplicado | en las coordenadas del locus primario, ≥ k reads en el BAM del duplicado, con la misma hebra y con el MAS (por semilla) presente | no medido; no depende de que `tradeoff` anote el locus en el duplicado |
| c · el mismo MAS exacto | el mayoritario idéntico | 58% de los positivos: el brazo dominante cambia entre experimentos (miR-199: 3p en uno, 5p en el otro) |

**Potencia.** Que un locus poco expresado no replique no lo refuta: en `gadmo` replicaban el 47% de los positivos con 50-200 reads y el 81% con más de 10 000. Calcula los reads esperados en el duplicado, `RPM_primario × D_eff_duplicado / 10⁶`; si quedan por debajo de `k_min`, `replicado = NA` («no comprobable»), no `FALSE`.

Dos condiciones de borde: los dos experimentos alineados contra **el mismo ensamblado** (si no, las coordenadas no se comparan, y `matriz.py replica` se niega), y **el duplicado no entra** al entrenamiento ni a la elección de umbrales, o la validación deja de ser independiente.

```r
#' Replicación de cada locus del primario en el duplicado.
#'
#' @param loci_pri tibble maestra del primario (con mas, strand, rpm)
#' @param fuente   loci del duplicado (regla a) o ruta a su BAM (regla b)
#' @param deff_dup profundidad efectiva del duplicado
#' @param cfg      regla, k_min, semilla, tolerancia de largo
#' @return tibble: locus_id, rep_esperados, rep_observados, replicado, rep_motivo
replicacion <- function(loci_pri, fuente, deff_dup, cfg) {
  # - Aserción: mismo ensamblado (Seqinfo idéntico) en las dos fuentes.
  # - Hebra: respetarla; en loci IR (hebra NA), comparar sin hebra.
  # - Semilla: comparar en ADN (T), no en ARN (U). Un MAS en U contra uno en T
  #   no comparte ninguna semilla: en este repo eso dio 0.5% de réplica de los
  #   positivos, sin ningún error.
  # - replicado = NA si rep_esperados < k_min.
  stop("por implementar")
}
```

> **D11 · Replicación.** Regla (a o b), `k_min`, y si el duplicado también tiene que pasar los criterios de horquilla (la secuencia es la misma; lo que cambia es la evidencia de procesamiento).

### 6.3 Contexto genómico

Categorías del paper: intergénico, intrón de PCG, UTR-exón, cerca de PCG y solape con CDS. Construcción con el `TxDb`:

```text
tx_cod     = names(cdsBy(txdb, "tx", use.names = TRUE))        # transcritos codificantes
cds        = reduce(unlist(cdsBy(txdb, "tx")))
exones_pcg = reduce(unlist(exonsBy(txdb, "tx", use.names = TRUE)[tx_cod]))
utr        = setdiff(exones_pcg, cds)                  # o five/threeUTRsByTranscript
intrones   = reduce(unlist(intronsByTranscript(txdb, use.names = TRUE)[tx_cod]))
genes_pcg  = rango de cada gen con algún transcrito codificante
cerca      = setdiff(trim(genes_pcg + d), genes_pcg)   # d a cada lado
```

Ojo con `flank(x, d, both = TRUE)`: no devuelve los dos flancos, devuelve un rango que cruza el borde del gen. Para los dos lados, `x + d` y restar el gen.

Precedencia: **CDS > UTR-exón > intrón > cerca de PCG > intergénico**. Un locus que toca un CDS y un intrón es CDS. La precedencia también resuelve el *splicing* alternativo: el intrón de un transcrito puede ser exón de otro.

Decisiones y trampas:

- **Hebra.** ¿Un locus antisentido a un CDS «solapa el CDS»? **[paper]**. `findOverlaps()` respeta la hebra por defecto y un rango `*` solapa con las dos: si mezclas loci con y sin hebra, el criterio cambia según el locus sin que lo hayas decidido. Pasa `ignore.strand` explícito en cada llamada.
- **Qué región del locus.** La envolvente de `tradeoff`, que fusiona a 500 nt, solapa más genes que la región que de verdad produce sRNAs. Opciones: envolvente (conservador), región de la horquilla (del MAS a la estrella) o el MAS solo.
- **Cuánto solape.** ≥ 1 nt, o ≥ una fracción del locus.
- **Distancia de «cerca».** `d` **[paper]**. `distance()` da 0 para rangos **adyacentes** que no se solapan, y `NA` entre cromosomas o hebras distintas.
- **¿«Cerca de PCG» cuenta como intergénico para el Tier 1?** **[paper]**.
- **Genes no codificantes** del GFF (tRNA, rRNA, lncRNA): no son PCG. Anota el solape aparte; lo estructural ya lo cubre Rfam.

```r
#' Categoría de contexto genómico de cada locus.
#'
#' @param loci GRanges (la región elegida en D12) con mcols(loci)$locus_id
#' @param txdb TxDb del GFF
#' @param cfg  d (cerca de PCG), ignore_strand, min_solape
#' @return tibble: locus_id, contexto (factor de 5 niveles), gen_id,
#'   distancia_pcg, intergenico (lógico)
contexto_genomico <- function(loci, txdb, cfg) {
  # - Los cinco conjuntos de rangos (arriba), una vez por genoma.
  # - Por nivel, en orden de precedencia: findOverlaps(), marcar, y sacar del
  #   resto los ya asignados.
  # - Invariante: cada locus_id con exactamente una categoría.
  # - Reportar por organismo la fracción de loci en cada categoría y la
  #   fracción del genoma que ocupa cada una (un locus «intergénico» en un
  #   genoma 90% génico es raro, y conviene verlo).
  stop("por implementar")
}
```

Tests con rangos sintéticos, uno por caso: dentro de un CDS; en un intrón; en un UTR; a `d − 1` y a `d + 1` del gen; adyacente al gen (distancia 0); antisentido a un CDS; cruzando un borde exón-intrón; sobre el intrón de un transcrito que es exón de otro.

> **D12 · Contexto.** Región del locus, hebra, solape mínimo, `d`, y si «cerca de PCG» cuenta como intergénico.

### 6.4 Conservación en ≥ 2 genomas

**[paper]**: qué cuenta. «Presente en ≥ 2 genomas» incluyendo el propio (o sea, ≥ 1 más), o ≥ 2 además del propio. Cambia el Tier 1 de cada locus.

**Contra qué genomas.** Tu panel no sirve como conjunto de comparación: *Fusarium* (Sordariomycetes), *Sclerotinia* (Leotiomycetes) y *Coprinopsis* (Agaricomycetes, Basidiomycota) se separaron hace cientos de millones de años. A esa distancia casi ninguna secuencia no codificante se conserva, y un hit entre ellos es más probablemente un TE, rRNA o una repetición compartida que una horquilla ortóloga. Necesitas, **por organismo**, genomas emparentados a nivel de género o familia (*Fusarium* spp.; Sclerotiniaceae, como *Botrytis*; Psathyrellaceae para *Coprinopsis*; lo análogo en plantas y animales), fijados con accession y sha256 como los demás genomas del proyecto.

Reglas de conteo:

- Especies, no ensamblados: varias cepas de la misma especie cuentan una vez.
- El hit en el propio genoma no cuenta, ni sus parálogos.
- Un hit que cae en un TE del genoma blanco no cuenta como conservación de la horquilla.

**Herramienta y umbrales.**

- `blastn` del **precursor** (la región de la horquilla), no del maduro. Un maduro de 22 nt idéntico en otro genoma no es azar, pero tampoco prueba una horquilla: lo puede llevar una copia de TE o una repetición. Y con diferencias permitidas el azar entra rápido: en 1 Gb se esperan ~0.2 coincidencias por secuencia con ≤ 2 diferencias y ~5 con ≤ 3. El precursor, además, permite comprobar que el homólogo se pliega.
- Fija el espacio de búsqueda (`-searchsp` o `-dbsize`) para que los e-values se comparen entre genomas de distinto tamaño, o usa bitscore.
- `-max_target_seqs 1` **no** devuelve el mejor hit: cambia la búsqueda y puede devolver uno peor. Usa un valor alto y filtra después.
- Además del hit, exige que cubra el MAS con la semilla conservada y que la región homóloga **también se pliegue** en horquilla (`RNAfold` sobre ella). Opcional y fuerte: sintenia (genes vecinos ortólogos).
- `nhmmer` es más sensible que `blastn` para ncRNA divergente, y `cmsearch` de Infernal es el estándar si armas un alineamiento. Más sensibilidad, más costo y más decisiones.

```r
#' Conservación de cada locus a partir de los hits de homología.
#'
#' @param hits tibble de blastn (outfmt 6 con columnas explícitas) por genoma
#' @param meta genomas de comparación: genoma, especie, accession, sha256
#' @param loci tibble maestra (precursor, MAS, posición del MAS en el precursor)
#' @param cfg  e-value o bitscore mínimo, cobertura mínima, exigir semilla,
#'             exigir plegado, n_genomas
#' @return tibble: locus_id, n_especies, especies, conservado, cons_motivo
conservacion <- function(hits, meta, loci, cfg) {
  # - Descartar los hits en el propio genoma (incluidos los parálogos).
  # - Filtrar por umbral y cobertura; colapsar a especie.
  # - conservado = NA si el locus no tiene precursor definido (no evaluable).
  stop("por implementar")
}
```

> **D13 · Conservación.** Definición de «≥ 2», conjunto de genomas por organismo (profundidad filogenética y tamaño), herramienta y umbrales, y si se exigen semilla y plegado en el homólogo.

### 6.5 Exclusiones

**TE.**

- Qué clases excluyen: los TE propiamente dichos (DNA, LTR, LINE, SINE, RC/Helitron). Decide aparte `Unknown`, `Simple_repeat`, `Low_complexity` y `Satellite`, que no son TE, y deja rRNA/tRNA/snRNA para Rfam, o los cuentas dos veces.
- Umbral de solape y región del locus: las mismas preguntas que en contexto. La hebra no importa: un TE produce sRNAs de las dos.
- La sensibilidad de la anotación de TE no es la misma en todos los organismos. En *Fusarium*, el RIP muta las copias repetidas, y RepeatMasker con una librería genérica detecta menos. Reporta por organismo la fracción del genoma enmascarada: con menos TE anotado, más loci derivados de TE sobreviven a la exclusión, y eso no es biología.

**CDS.** Es la categoría `CDS` de §6.3.

**Rfam.**

- Excluyen las familias de RNA **estructural**: rRNA, tRNA, snRNA, snoRNA, SRP, RNasa P/MRP y similares.
- **No** excluyen las familias de miRNA (`Gene; miRNA;`): un hit ahí es evidencia a favor, no en contra.
- Decide qué hacer con `Cis-reg;` (riboswitches, IRES).
- BLAST contra las secuencias de Rfam es una aproximación débil; lo estándar es `cmscan --rfam --cut_ga --nohmmonly --clanin Rfam.clanin`. Si Johnson usó BLAST, replica su método para la validación **[paper]** y anota la diferencia.

> **D14 · Exclusiones.** Clases de TE, umbral de solape, familias de Rfam excluidas y umbral de Rfam.

### 6.6 Interacción con el modelo PU

- Los positivos pasan por los **mismos** filtros que los no etiquetados, y se reporta cuántos saca cada filtro. Un filtro que saca muchos positivos está mal calibrado o tiene un bug.
- Si los tiers se van a usar para evaluar lo que prioriza el modelo, sus criterios (conservación, replicación) **no** pueden ser features. Si no, «el modelo coincide con los tiers» es circular.
- `confirmado` filtra el conjunto no etiquetado: declara en métodos que el modelo aprende sobre loci ya filtrados.

## 7. Validación con los 45 loci de Johnson

| Organismo | Loci | Tier 1 | Notas |
| :-- | :-- | :-- | :-- |
| *F. graminearum* | 18 | Fg-HN-milR14, FgmilR-7dps-87 | mira si alguno depende de Zeng2018 |
| *S. sclerotiorum* | 17 | Ssc-milR-8, Ssc-milR-72, Ssc-milR-73 | dependen de la decisión sobre Xia2020 |
| *C. cinerea* | 10 | — (todos Tier 2) | cci-milR-24 y cci-milR-34, intrónicos; mira cuáles dependen de Lau2020 |

### 7.1 Principios

1. **Ubicar por secuencia, no por coordenada.** Las coordenadas del paper son de su ensamblado y de su versión.
2. **Comparar criterio por criterio, no solo el tier.** Un tier distinto no dice dónde está la diferencia; un criterio distinto sí.
3. **Criterios de aceptación escritos antes de correr** (§7.4).
4. **No ajustar parámetros sobre los 45.** Se corrigen bugs —el código no hace lo que dice la especificación—, no umbrales. Cada cambio queda registrado con su motivo. Un umbral que se mueve hasta que los 45 coinciden convierte la validación en un ajuste.
5. **Los 45 pasan por el mismo código que todo lo demás.** Nada de procesarlos aparte: un camino propio esconde los bugs del camino principal.

### 7.2 Paso a paso

1. Leer la xlsx → `ref` (§3.6). Qué columnas trae decide cuánto se puede comparar por criterio (pregunta 5 de §11).
2. **Ubicar** cada referencia en tu ensamblado: búsqueda exacta del precursor en las dos hebras (`vmatchPattern` sobre el genoma, o `blastn` si hay diferencias), con U → T. Estado: `exacta_unica`, `con_diferencias`, `multiple` o `ausente`.
3. **Emparejar** con tus loci: solape, misma hebra y MAS por semilla. Puede dar 0, 1 o varios loci por referencia, porque `tradeoff` fusiona y parte distinto.
4. Correr el pipeline **sin cambios** sobre todos los loci.
5. Armar la tabla `comparacion` (referencia × criterio).
6. **Triage** de cada discrepancia (§7.3).
7. Informe: matriz de confusión de tiers (4 × 4, más una fila «no encontrado»), coincidencia por criterio, y la lista de discrepancias con su explicación.

```r
#' Ubica las referencias en el ensamblado propio, por secuencia.
#'
#' @param ref tibble de referencias (ref_id, secuencia del precursor o del maduro)
#' @param fa  FaFile del genoma alineado
#' @param cfg max_mismatch
#' @return tibble: ref_id, estado_ubicacion, seqnames, start, end, strand, n_hits
ubicar_por_secuencia <- function(ref, fa, cfg) {
  # - Normalizar: mayúsculas, U -> T.
  # - Buscar la secuencia y su reverso complementario.
  # - Un hit en '-' se informa con strand '-' y coordenadas de la hebra '+'.
  # - Nunca elegir «el primero» entre varios: estado 'multiple', y listarlos.
  stop("por implementar")
}

#' Compara criterio por criterio con el paper.
#'
#' @return tibble largo: ref_id, locus_id, criterio, paper, tuyo, coincide
comparar_criterios <- function(ref, emparejados, loci) {
  # - Un criterio sin valor en el paper: paper = NA y coincide = NA
  #   (no FALSE: no hay con qué comparar).
  # - El tier y cada criterio de §6: replicado, contexto, conservado, excl_te,
  #   excl_cds, excl_rfam, confirmado y su motivo.
  stop("por implementar")
}
```

### 7.3 Triage: esperable o bug

La regla general: una discrepancia **esperable** se explica con una diferencia de insumos que puedes nombrar y mostrar (otro GFF, otro dataset de réplica, otro conjunto de genomas). Es un **bug** cuando, con los mismos insumos, tu salida contradice la geometría o la definición, y eso se comprueba a mano. Los bugs además dejan patrón: todos los loci en `-`, todos los adyacentes a un gen, todos los indeterminados.

| Patrón | Causa probable | Cómo confirmarlo | ¿Esperable? |
| :-- | :-- | :-- | :-- |
| la referencia no se ubica | otra cepa u otro ensamblado; secuencia en U; viene en la otra hebra; la xlsx trae el maduro y no el precursor | buscar con U → T, en las dos hebras y con 1-2 diferencias | sí si es la cepa; bug si tampoco aparece la secuencia exacta |
| se ubica, pero ningún locus tuyo la cubre | el QC sacó la librería que la expresaba; `--min_abundance`; clusters fusionados o partidos distinto | contar los reads de tu BAM en esa región, por librería | sí si no hay reads; bug si los hay y no hay locus |
| posición distinta con el mismo ensamblado | conversión de coordenadas | exactamente 1 nt → 0/1-based; constante en un cromosoma → versión | 1 nt: bug |
| tu locus en la hebra opuesta | reverso complementario mal aplicado, o locus IR | ¿es sistemático?; ¿está el MAS de la referencia en tu secuencia plegada? | sistemático: bug |
| `confirmado` difiere | ventana, motor, parámetros, definición del dúplex | correr `yasma hairpin` sobre ese locus y comparar la estructura | si YASMA coincide contigo, la diferencia es de método del paper |
| el contexto difiere | otro GFF (versión, fuente), UTR ausentes, `d`, hebra | los dos modelos génicos en IGV | sí si el GFF difiere; bug si con el mismo modelo tu categoría contradice la geometría |
| la replicación difiere | otro dataset de réplica; profundidad; un `NA` tratado como `FALSE` | reads esperados y observados en el duplicado | sí con otro dataset |
| la conservación difiere | otro conjunto de genomas u otros umbrales | `blastn` a mano del precursor contra el genoma esperado | sí si el conjunto difiere; bug si el hit está y tu código no lo cuenta |
| TE o Rfam difiere | otra anotación u otra versión | ver el solape | sí |
| **el tier difiere y todos los criterios coinciden** | `asignar_tier()`: precedencia o `NA` | su tabla de verdad | **siempre bug** |

### 7.4 Criterios de aceptación (decídelos antes)

Un ejemplo, para que fijes los tuyos:

- Los 45 ubicados, o cada ausencia explicada por el ensamblado.
- Los 5 Tier 1 del paper salen Tier 1, o la diferencia se explica por un insumo distinto y documentado (conjunto de genomas, dataset de réplica).
- cci-milR-24 y cci-milR-34 salen `intron`. Es una comprobación determinista de `contexto_genomico()`: si falla, es bug o es el GFF, y se distingue mirando el modelo génico.
- Ninguna discrepancia atribuida al código queda abierta.
- La coincidencia por criterio se **reporta**. Si además le pones un mínimo (por ejemplo, 80% en contexto), escríbelo ahora y no después de verla.

> **D15 · Aceptación.** Qué cuenta como validación aprobada.

### 7.5 Oráculos y controles

- **`yasma hairpin`** sobre los mismos proyectos: es una implementación independiente de los criterios de horquilla, del primer autor del paper. Compara su estado por locus con el tuyo; recuerda que solo evalúa loci con hebra.
- **`matriz.py`** del repo: `mfe`, `sesgo_hebra` y la réplica sobre los mismos loci.
- **Positivos de entrenamiento** (MirGeneDB en *Danio*, *Mus* y *Drosophila*): la fracción de miRNAs conocidos que pasa cada filtro de la etapa 2. Hebra y tamaño deberían dejar pasar a casi todos; si un filtro saca más de un ~10%, mira qué saca antes de seguir. Es un control independiente de los 45.
- **Rangos sintéticos** para el contexto (§6.3) y tabla de verdad para el tier (§6.1).
- **Mutaciones**: rompe tu código a propósito —invierte una hebra, suma 1 a un `start`, cambia el orden de precedencia— y comprueba que algún test o la validación lo detecte. Si una mutación pasa, la validación tiene un punto ciego. Es lo que hace `tests/mutar.py` en este repo, y fue lo que mostró que varios bancos no probaban nada.
- **A ojo**: IGV con BAM, GFF y tus loci, y `RNAplot` (o forna) para las estructuras, en 3-5 loci de cada tipo.

## 8. Errores comunes

### Hebra

- El `.` de YASMA → `*` en `GRanges`; un `*` solapa con las dos hebras en `findOverlaps()`.
- `getSeq()` sobre un `FaFile` ya devuelve el reverso complementario para los rangos `-`. Si además lo complementas tú, quedas en la hebra equivocada.
- El `SEQ` de un read en `-` está en la orientación del genoma: su nt 5′ es el complemento de la última base.
- Posiciones dentro de una ventana en `-`: desde el final de la ventana genómica.
- Plegar la hebra equivocada no falla (pares G·U ↔ C·A). Comprueba que el MAS esté donde dicen `m1:m2`.
- Hits de BLAST en hebra menos: `sstart > send`.

### Coordenadas

| Formato | Convención |
| :-- | :-- |
| `Locus` de YASMA, BED, pysam `fetch(contig, start, stop)` | 0-based, semiabierto |
| `GRanges`, GFF/GTF, RepeatMasker `.out`, BLAST, `tblout` de Infernal, `POS` de SAM | 1-based, cerrado |
| región en texto (`"chr:a-b"`) en pysam o samtools | 1-based, cerrado |

- `loci.gff3` de YASMA: el intervalo mide un nt más que `Length`.
- `samtools_faidx()` de YASMA pide la secuencia con una región en texto (1-based) armada con el `start` 0-based del `Locus`: la secuencia de la horquilla puede venir corrida 1 nt hacia 5′. No cambia el plegado; sí cualquier comparación posición a posición con su salida.
- Aserción en cada lector: anchos contra el largo declarado.

### Multimapeados

- El BAM de YASMA trae **una** línea por read colocado (no hay alineamientos secundarios); `Q`, `H`, `N` y `F` son registros no mapeados con su `XY`.
- La colocación de `P` y `R` depende del conjunto de librerías: después de excluir, re-alinear.
- Para hebra y tamaño, decide entre `U` y todos (D3); las IR perfectas viven en los multimapeados colocados.
- Mucho `H` = genoma repetitivo o tRF (en este repo, `-m 50` se mantuvo por eso).

### Versiones de ensamblado

- Las coordenadas de la referencia son de otro ensamblado o de otra versión: ubica por secuencia (§7.2).
- Nombres de secuencia: RefSeq (`NC_`, `NW_`), GenBank (`CM`, `JA…`) o `1`, `2`… Traduce con el `assembly_report.txt` del ensamblado; nunca renombres ordenando.
- GFF de otra versión que el FASTA: codones de parada internos en los CDS (§3.2).
- La anotación de TE tiene que ser del mismo ensamblado.
- Que estén o no el organelo y el rDNA cambia `f_sin` (§4.6).

### Propios de R

- Separador decimal: `"5,5"` se lee como `NA` o como 55, según el lector. Fija la `locale` en readr.
- readxl adivina tipos; un porcentaje con formato de Excel llega como fracción.
- **Orden**: `sort()` y `order()` usan el *collation* del sistema, que difiere entre macOS y Linux; `dplyr::arrange()` usa la locale C desde dplyr 1.1.0. Para salidas reproducibles: `order(..., method = "radix")`.
- **Bordes**: YASMA compara con `>` y `<` estrictos sobre la fracción exacta, y escribe `FracTop` ya redondeado a 3 decimales. Si recalculas desde conteos, compara en enteros (`5 * top > 4 * total`, igual que `> 0.8`) y no desde la columna redondeada.
- **Joins**: `inner_join(..., relationship = "one-to-one", unmatched = "error")` cuando cada fila tiene que encontrar exactamente una.
- `case_when()` y los `NA` (§6.1). `ifelse()` pierde clases y atributos: usa `dplyr::if_else()`, que además exige tipos iguales.
- `reduce()` fusiona los rangos adyacentes y tira los `mcols()`; `setdiff()` respeta la hebra; `nearest()` resuelve los empates por su cuenta; `precede()` y `follow()` interpretan «aguas arriba» según la hebra.
- `makeTxDbFromGFF()`: algunos GFF de hongos van de gen a CDS sin mRNA; cuenta lo que entró (§3.2).
- `processx::run()`: argumentos como vector, sin shell; nunca armes el comando pegando texto.

## 9. Reproducibilidad y auditoría

**Configuración.** Un `config.yaml` con todos los parámetros, donde `null` significa «decídelo tú», y el lector **falla si queda algún `null`**: así ninguna decisión queda en un default silencioso. El sha256 de la configuración va en cada salida.

```yaml
version: 1
qc:              # D1
  piso_alin: null        # p. ej. 0.10, el MUY BAJA de align.sh
  piso_deff: null
  tope_sin: 0.5
  tope_multi_nocol: 0.5
  z_rel: null
hebra:           # D3
  umbral: 0.8            # como YASMA: > 0.8 / < 0.2
  solo_unicos: null
  n_min_unicos: null
tamano:          # D4
  ventana: [20, 24]
  umbral: null
plegado:         # D5, D6
  rnafold: /ruta/absoluta/a/srna2/bin/RNAfold
  flancos: null
  mfe_nt_max: -0.2
duplex:          # D7 [paper]
  region: null           # "mas_estrella" | "tallo"
  max_mm: null
confirmado:      # D8
  exige_mirna: null
largo:           # D9
  estratos: null         # p. ej. [300, 1000]
tier:            # D10
  indeterminados: null   # "rango" | "pesimista"
replicacion:     # D11
  regla: null            # "a" | "b"
  k_min: null
  semilla: 8
  max_mm: 1
  holgura_largo: 3
contexto:        # D12
  region: null           # "envolvente" | "horquilla" | "mas"
  ignore_strand: null
  min_solape_nt: 1
  d_cerca: null          # [paper]
  cerca_es_intergenico: null
conservacion:    # D13
  n_genomas: null        # [paper]
  bitscore_min: null
  cobertura_min: null
  exige_semilla: true
  exige_plegado: true
exclusiones:     # D14
  te_clases: null
  te_min_solape_nt: 1
  rfam_tipos_excluidos: null
```

**Insumos.** Un manifiesto con el sha256 de cada entrada (`digest::digest(file = ..., algo = "sha256")`): loci, BAM, GFF, TE, BLAST, xlsx, genoma. Si cambia uno, se nota.

**Versiones.** `renv.lock` en git; la versión de Bioconductor; `RNAfold --version`, `blastn -version` y el commit de YASMA; `sessioninfo::session_info()` al final de cada corrida.

**Determinismo.** `set.seed()` donde haya azar (los barajados); ordenar con `method = "radix"`.

**Invariantes que se comprueban en cada corrida**, no solo en los tests:

- loci que entran = loci que salen (ninguna etapa borra);
- `U + P + R + Q + H + N + F` = total, por librería;
- reads del perfil = `Reads` de `loci.txt`, por locus;
- una sola categoría de contexto por locus;
- todo Tier 4 tiene al menos una exclusión `TRUE`;
- `tier_opt <= tier_pes`.

**Resumen por filtro** (`filtros_resumen.tsv`): evaluados, `TRUE`, `FALSE` y `NA`, y cuantiles de la métrica, por organismo. Comparado con la corrida anterior, todo cambio de conteo se explica o es un bug.

**Dónde va cada cosa** (la regla del repo): ledgers, resúmenes y configuración, a git; las tablas por locus de los nueve organismos, a Drive (`40_features/`, o una fase nueva en `data/DRIVE.md`).

**Medir antes de creerle al veredicto.** La primera vez que corras cada etapa sobre datos reales, mira las distribuciones al lado de los estados. En este repo, los defectos más serios salieron de mirar el número junto a un `ok`.

```r
#' Registro de una corrida: insumos, configuración, versiones y conteos.
#'
#' @param insumos vector con nombre de rutas
#' @param cfg     configuración usada
#' @param loci    tabla maestra final
#' @param salida  directorio de resultados
registrar_corrida <- function(insumos, cfg, loci, salida) {
  # - sha256 de cada insumo y de la configuración serializada.
  # - Versiones de R, Bioconductor y paquetes; de RNAfold y BLAST.
  # - filtros_resumen.tsv: por organismo y criterio, TRUE/FALSE/NA.
  # - Comprobar los invariantes de arriba y fallar si alguno no vale.
  stop("por implementar")
}
```

## 10. Resumen de decisiones

| # | Decisión | Opciones | Qué cambia |
| :-- | :-- | :-- | :-- |
| D1 | pisos y topes del QC | valores | qué librerías entran a la anotación |
| D2 | Xia2020 | conservar, re-procesar o excluir, tras §4.6 | los loci de referencia más valiosos de *Sclerotinia* |
| D3 | hebra | todos o `U`; umbral; `n_min` | si las IR perfectas sobreviven |
| D4 | tamaño | 20-24 fijo o por reino; umbral | qué clases de sRNA pasan |
| D5 | ventanas de plegado | como YASMA, varios flancos o plegado local | falsas «sin horquilla» o falsas estructuras |
| D6 | normalización del MFE | `mfe/nt` o z contra barajados | sesgo por GC y por largo de la ventana |
| D7 | dúplex «> 20» **[paper]** | región y forma de contar | el modo de falla 3 |
| D8 | qué exige `confirmado` | horquilla, + miRNA, o `clase_horquilla` | hpRNA adentro o afuera |
| D9 | techo de largo | A, B o C | si las hpRNA/IR largas existen para el modelo |
| D10 | indeterminados | rango o cota pesimista | cuántos loci tienen tier |
| D11 | replicación | regla a o b; `k_min` | Tier 1 y 2 en loci poco expresados |
| D12 | contexto | región, hebra, solape, `d`, «cerca» = intergénico | condición intergénica y exclusión por CDS |
| D13 | conservación | definición, genomas, herramienta, umbrales | condición de conservación |
| D14 | exclusiones | clases de TE, solape, familias de Rfam | Tier 4 |
| D15 | aceptación de la validación | criterios | cuándo das por buena la implementación |

## 11. Preguntas abiertas sobre tus formatos

La guía no supone ninguna de estas respuestas —cada lector exige su formato y falla si no lo encuentra—, pero cambian umbrales y diseño:

1. **Tabla de librerías.** ¿De dónde salen los porcentajes y con qué denominador? ¿«Multimapeo» incluye los no colocados (`Q`, `H`)? Con `SRR6516244` (95.1% multimapeo, 11.3% alineado) no es una partición. ¿Tienes el `library_stats.txt` de cada proyecto?
2. **Conteos por clase de tamaño.** `loci.txt` trae solo las tres clases principales (`size_1n`…`size_3n`). ¿Tus conteos por nt salen del BAM o de otro lado?
3. **BLAST contra Rfam.** Programa, consulta (¿locus, precursor o MAS?), base (¿secuencias completas o semillas?, ¿qué versión de Rfam?) y columnas del `outfmt`.
4. **TE.** ¿RepeatMasker `.out` o GFF3 (EDTA u otro)? ¿Con qué librería? ¿Del mismo ensamblado que alineaste?
5. **xlsx de Johnson.** Hojas y columnas: ¿trae coordenadas (de qué ensamblado), secuencias (precursor, maduro) y los valores de cada criterio, o solo el tier?
6. **GFF.** Fuente (NCBI RefSeq, Ensembl Fungi, JGI MycoCosm), ¿trae UTR?, ¿es del mismo ensamblado que el FASTA?
7. **Conservación en el paper.** Contra qué genomas, y cómo cuenta «≥ 2».
8. **Duplicados.** El BioProject duplicado de cada organismo, ¿coincide con lo que usó Johnson para replicar? Si no, la replicación va a diferir por diseño, y conviene saberlo antes de la validación.
