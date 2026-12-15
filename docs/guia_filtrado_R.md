---
title: "Filtrar y clasificar loci de sRNA en R, en tu Mac"
subtitle: "Guía paso a paso, desde una carpeta vacía"
lang: es
---

Esta guía sirve para construir **tú mismo**, en **tu Mac**, un pipeline en R que toma los loci que anotó YASMA y decide cuáles son sRNA de horquilla confiables, clasificándolos en 4 *tiers* como en Johnson et al. 2022.

No es un script para copiar y correr. Es un plano: cada paso dice qué entra, qué sale, qué programa tienes que escribir (te damos el esqueleto comentado; las funciones principales terminan en `stop("por implementar")` para que las completes), qué decides tú y cómo compruebas que el paso hizo lo que crees.

Reemplaza a las versiones anteriores de este documento (commits `8ef848d`, `2c5e036` y siguientes). El contenido técnico es el mismo; lo nuevo es una Parte 0 para dejar el Mac listo, un glosario, un resumen corto al inicio de cada paso y los detalles propios de macOS en cada comando.

# Cómo usar esta guía

## La idea en cinco líneas

1. YASMA te dio una lista de **loci**: regiones del genoma donde se acumulan sRNA.
2. Muchos de esos loci no son lo que buscas: son pedazos de rRNA o tRNA, transposones, fragmentos de genes, o ruido de una librería mala.
3. Este pipeline mide, para cada locus, una serie de **criterios** (¿forma horquilla?, ¿está en un gen?, ¿aparece en otro estudio?, ¿se conserva en especies afines?).
4. Con esos criterios asigna un **tier** del 1 (lo más confiable) al 4 (excluido).
5. Para saber si funciona, lo comparas con los **45 loci** que Johnson 2022 ya clasificó en tus tres hongos.

## Cómo está organizada

| Parte | Qué haces | Pasos |
| :-- | :-- | :-- |
| **0 · Tu Mac** | Instalar y comprobar las herramientas. Se hace una sola vez | 0.1 a 0.7 |
| **A · Preparar** | Crear el proyecto y conseguir las entradas: genoma, genes, Rfam, transposones, tabla de librerías | 1 a 5 |
| **B · Construir** | Escribir las funciones en R que miden cada criterio y asignan el tier | 6 a 16 |
| **C · Validar** | Comparar con los 45 loci de Johnson y medir qué tan frágil es cada decisión | 17 a 21 |
| **Anexos** | Decisiones (D), errores silenciosos (E), lista de control (F), fuentes (G) | |

Cada paso empieza con un recuadro como este:

> **En simple.** Qué hace el paso, en dos o tres frases, sin jerga.
>
> **Entra / Sale.** Qué ficheros necesitas y cuáles produces.

Y termina con un **Control**: un número que tiene que dar algo que sabes de antemano. Si el control no pasa, no sigas al paso siguiente.

## Marcas que vas a ver

| Marca | Significa |
| :-- | :-- |
| **[paper]** | Sale de Johnson 2022. Confírmalo en sus Métodos antes de fijarlo. |
| **[autor]** | Sale del repositorio posterior del primer autor. Es la mejor aproximación disponible al criterio del grupo, no una cita del paper. |
| **[D7]**, **[D12]**, ... | Una decisión que tomas tú. Todas están juntas en el anexo D, con una recomendación y lo que ganas y pierdes con cada opción. |
| **En tu Mac** | Un detalle de macOS que cambia cómo se hace algo. |

## Qué está verificado y qué no

| Fuente | Estado | Qué aporta |
| :-- | :-- | :-- |
| Johnson et al. 2022, *eLife* 11:e83691 | **solo resumen y fragmentos**: el texto completo no fue alcanzable desde donde se escribió la guía | horquilla válida = contiene la MAS, **sin estructura secundaria y sin más de 20 bases sin aparear en la región del dúplex**; conservación con **nhmmer, > 0.4 bits por par de bases**; 4 tiers; 41 especies de hongos y 1727 loci |
| Repositorio del primer autor, `NateyJay/fungal_sRNA_annotations` (commit `bb6f052`) | leído | **es un proyecto posterior del mismo autor, no el código del paper de 2022**. De ahí salen: `cmscan` contra Rfam, TE con EDTA (y EarlGrey en Docker en un Mac), contexto con `bedtools closest` a 1000 nt, replicación entre estudios con permutaciones |
| YASMA v1.1.1 (tag `v1.1.1`, commit `c15e19d`) | código leído | qué significa cada columna de `loci.txt` |
| Infernal 1.1, HMMER 3, Easel, EDTA, EarlGrey | documentación leída | opciones y formatos citados |
| Tus tablas (librerías, loci, GFF, xlsx de Johnson) | **no vistas** | por eso cada lector comprueba lo que lee en vez de suponerlo |

Las definiciones de los tiers son **las que diste tú**. El Paso 16 muestra que admiten dos lecturas y cómo usar el xlsx de Johnson para saber cuál es la correcta.

## Glosario

| Término | Qué es |
| :-- | :-- |
| **locus** (plural *loci*) | Una región del genoma donde YASMA encontró una acumulación de sRNA. Es una fila de `loci.txt`. |
| **MAS** | *Most Abundant Sequence*: el sRNA más leído del locus. En YASMA es la columna `MajorRNA`. |
| **precursor / horquilla** | El RNA más largo del que sale el sRNA. Si se pliega sobre sí mismo formando un tallo, es una horquilla. |
| **dúplex** | La parte del tallo donde la MAS se aparea con su hebra complementaria. |
| **hebra estrella** | El otro lado del dúplex. Si hay reads de la estrella, Dicer cortó la horquilla: es evidencia de procesamiento. |
| **brazo 5' / 3'** | En qué lado del tallo está la MAS. |
| **hebra (+ / −)** | En qué cadena del DNA está el locus. `FracTop` es la fracción de reads en la hebra +. |
| **MFE** | Energía libre mínima del plegado (kcal/mol). Más negativa = estructura más estable. |
| **dot-bracket** | La forma en que RNAfold escribe una estructura: `(` y `)` son bases apareadas, `.` sin aparear. |
| **Rfam** | Base de datos de familias de RNA estructurales (rRNA, tRNA, snoRNA, miRNA...). |
| **TE** | Elemento transponible (transposón). |
| **CDS** | La parte de un gen que codifica proteína. |
| **UTR** | Las puntas de un mRNA que no codifican (5'UTR, 3'UTR). |
| **librería / corrida** | Un experimento de secuenciación (un `SRR`). |
| **estudio** | Un BioProject: un conjunto de librerías del mismo grupo y diseño. |
| **multimapeo** | Un read que alinea en más de un lugar del genoma. |
| **0-based / 1-based** | Dos formas de numerar posiciones. En 1-based la primera base es la 1 (GFF, R). En 0-based es la 0 (BED, tablas de UCSC, Python). Confundirlas corre todo una base. |
| **ensamblado** | Una versión concreta del genoma, con su accession (`GCF_…` o `GCA_…`) y su número de versión (`.1`, `.2`…). Dos ensamblados de la misma especie, o dos versiones del mismo, tienen coordenadas distintas. |
| **sha256** | Una huella del contenido de un fichero. Si cambia un solo byte, cambia la huella. Sirve para demostrar qué fichero usaste. |
| **tibble** | La tabla de dplyr/tidyverse. Es un `data.frame` con mejores defaults. |
| **GRanges** | El objeto de Bioconductor para intervalos genómicos (cromosoma, inicio, fin, hebra). |
| **aserción** | Una comprobación dentro del código que detiene todo con un error si algo no es como debería (p. ej. "todos los cromosomas existen en el FASTA"). |
| **test** | Un mini-programa que llama a tu función con datos armados a mano, donde sabes la respuesta, y comprueba que la dé. |
| **`null` / `NULL` / `NA`** | `null` en el YAML = "todavía no decidí este valor". `NA` en R = "no se puede evaluar". Ninguno de los dos es `FALSE`. |
| **tier** | La clase final del locus: T1 (lo más confiable) a T4 (excluido). |

## Qué vas a construir

```text
FUERA DE R (una vez por organismo; de minutos a días)
  genoma.fa ──┬── cmscan contra Rfam ────────────► rfam.tblout          (Paso 3)
              ├── EDTA / EarlGrey / RepeatMasker ► te.gff3 o rmsk.txt  (Paso 4)
              └── GFF de genes (NCBI / Ensembl) ─► genes.gff3          (Paso 2)
  logs del alineador ───────────────────────────► librerias.tsv        (Paso 5)
  YASMA ────────────────────────────────────────► loci.txt + BAM
  precursores válidos ── nhmmer contra genomas afines ► conservacion.tbl (Paso 15)

DENTRO DE R
  P6   leer todo, comprobando lo que se lee
  P7   QC de librerías ─► las malas se sacan ─► vuelves a anotar sin ellas
  P8   contar reads por locus desde el BAM
  P9   hebra y tamaño
  P10  recortar ventanas alrededor de la MAS y plegarlas con RNAfold
  P11  ¿la MAS forma un dúplex limpio? ─► horquilla válida ─► confirmado
  P12  ¿en qué parte del genoma está? (CDS, intrón, intergénico...)
  P13  exclusiones: TE, CDS, Rfam, no confirmado
  P14  ¿aparece también en otro estudio?
  P15  ¿se conserva en especies afines?
  P16  tier (una función que solo combina los criterios)
  P17-P20  comparar con los 45 loci de Johnson
  P21  tablas finales, registro y texto de métodos
```

Lo que sale al final:

| Fichero | Una fila por | Contenido |
| :-- | :-- | :-- |
| `salidas/librerias_qc.tsv` | librería | conteos, fracciones, estado `PASA`/`DUDOSA`/`FALLA` y motivo |
| `salidas/<org>/loci_clasificados.tsv` | locus | cada criterio como `_valor`, `_ok`, `_motivo`; `tier_opt`, `tier_pes`, `tier` |
| `salidas/<org>/ventanas.tsv` | ventana plegada | estructura, MFE, dúplex, veredicto |
| `salidas/validacion/comparacion.tsv` | referencia × criterio | valor del paper, valor tuyo, si coinciden, por qué no |
| `registro/` | | huellas sha256 de las entradas, versiones, `config.yaml` usado, decisiones, sesión de R |

## Cinco reglas que valen en todos los pasos

1. **Ningún paso borra filas.** Cada criterio *agrega columnas* a la tabla de loci. Filtrar se hace solo al final, al exportar. Así siempre puedes contar cuántos loci saca cada criterio por separado, y es ahí donde se ven los errores que no hacen fallar a nadie.
2. **Una sola tabla maestra, con un `locus_id` único.** Cuando necesitas operar con intervalos armas un `GRanges` temporal que lleva el `locus_id` adentro, y el resultado vuelve a la tabla **uniendo por `locus_id`**, nunca por el orden de las filas: `sort()`, `reduce()` y `findOverlaps()` reordenan o fusionan sin avisar.
3. **Cada criterio son tres columnas: valor, decisión y motivo.** `<crit>_valor` (lo medido, p. ej. `17`), `<crit>_ok` (`TRUE`, `FALSE` o `NA`) y `<crit>_motivo` (texto corto, p. ej. `"17 bases sin aparear"`). `NA` quiere decir *no se pudo evaluar*, no `FALSE`. Si guardas solo el veredicto, un umbral que mira la columna equivocada sale verde igual y no te enteras.
4. **Los umbrales viven en `config/config.yaml`, no en el código.** Un `null` ahí significa "no lo he decidido", y el pipeline se niega a correr mientras quede alguno.
5. **Escribe el resultado esperado antes de correr.** Cada paso termina con un control. Si escribes el valor esperado *después* de ver el tuyo, siempre vas a encontrar una explicación.

## En qué orden, y cuánto tarda

**Primero un organismo entero, después los demás.** Empieza con *Fusarium graminearum*: genoma chico (~36 Mb), pocos TE y 18 de los 45 loci de referencia, dos de ellos T1. Cuando sus 18 pasen la validación (Partes B y C), agrega *Sclerotinia* y *Coprinopsis*, y recién después las plantas.

**Dentro de cada paso: test, función, control.** Primero escribes el test con datos armados a mano (donde sabes la respuesta), después la función, y al final el control con datos reales. Así, cuando llegues a la validación, una discrepancia no puede venir de una pieza que ya probaste sola.

Tiempos orientativos en un Mac con chip M y 16 GB de RAM:

| Qué | Hongo (~40 Mb) | Planta (120-470 Mb) |
| :-- | :-- | :-- |
| Parte 0 (instalar) | 1-2 h, una sola vez | — |
| `cmscan` contra Rfam, genoma entero (Paso 3) | horas | días: mejor solo los loci (D2) |
| TE de novo con EDTA en Docker (Paso 4) | horas a un día | días: usa la anotación existente |
| Pasos 6-16 en R | minutos por corrida | minutos a una hora |
| `nhmmer` (Paso 15) | minutos por genoma afín | minutos a horas |

**[D1] Qué pasos corren en los organismos de entrenamiento** (*D. rerio*, *M. musculus*, *D. melanogaster*). El QC de librerías y la confirmación por sRNA-seq deciden qué loci existen y con qué features, así que van. Los tiers no hacen falta para entrenar, pero calcularlos en animales sale barato y da un control positivo: los miRNA conocidos tendrían que caer en T1 o T2 (Paso 20). Si los calculas, necesitas también TE y Rfam para los animales (Pasos 3 y 4).


# Parte 0 · Dejar tu Mac listo

> **En simple.** Antes de escribir una línea de R instalas cuatro cosas: las herramientas de compilación de Apple, Homebrew (para instalar programas), micromamba (para los programas de bioinformática) y R con RStudio. Docker solo hace falta para el Paso 4. Cada sección termina con un comando que tiene que responder lo que dice; si responde otra cosa, mira la tabla 0.7.
>
> **Si ya seguiste `docs/guia_local.md`** (la del entorno `srna2`), ya tienes Xcode, Homebrew y micromamba: salta a 0.4.

Todos los comandos de esta parte van en la app **Terminal** (Aplicaciones → Utilidades → Terminal, o Cmd+Espacio y escribes "Terminal"). macOS usa **zsh** como shell. Copia cada bloque tal cual; no copies el texto que empieza con `#`, que es un comentario.

## 0.1 Conoce tu Mac

```bash
uname -m                    # arm64 = chip M (Apple Silicon); x86_64 = Intel
sw_vers -productVersion     # versión de macOS
sysctl -n hw.ncpu           # núcleos en total
sysctl -n hw.perflevel0.physicalcpu   # solo chip M: núcleos de rendimiento
echo "$(( $(sysctl -n hw.memsize) / 1073741824 )) GB de RAM"
df -h ~                     # disco libre en tu carpeta personal
```

Anota los resultados en un papel o en `registro/maquina.txt` cuando exista la carpeta. Los vas a usar para:

- **Cuántos hilos pedir.** En los comandos de esta guía, `--cpu`, `--threads` y `--jobs` van con el número de **núcleos de rendimiento** (la cuarta línea), no con el total: los núcleos de eficiencia de un chip M son lentos y el Mac los necesita para el resto. En un Mac Intel usa `sysctl -n hw.physicalcpu`.
- **Qué entra.** Con 8 GB de RAM, EDTA y `cmscan` sobre genomas grandes no son viables; con 16 GB, un hongo entra holgado.
- **Disco.** Un hongo ocupa pocos GB entre genoma, BAM y salidas; las plantas, decenas.

> **En tu Mac.** Si `uname -m` dice `x86_64` en un Mac con chip M, la Terminal está corriendo con Rosetta (emulación Intel). Ciérrala, en Finder → Aplicaciones → Utilidades → Terminal → Cmd+I, desmarca *Abrir con Rosetta*, y vuelve a abrirla.

## 0.2 Herramientas de compilación de Apple

```bash
xcode-select --install
```

Se abre una ventana: acepta e instala (unos minutos). No hace falta Xcode completo, solo estas herramientas. Comprueba:

```bash
xcode-select -p             # tiene que responder una ruta, p. ej. /Library/Developer/CommandLineTools
```

> **En tu Mac.** Después de cada actualización grande de macOS, Apple a veces borra estas herramientas. Si un comando que antes andaba dice `xcrun: error: invalid active developer path`, vuelve a correr `xcode-select --install`.

## 0.3 Homebrew y micromamba

**Homebrew** instala programas de uso general. Copia la línea de instalación de su página oficial (<https://brew.sh>), que hoy es:

```bash
/bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
```

Al terminar, el instalador imprime **"Next steps"** con dos líneas para agregar `brew` a tu PATH. En un Mac con chip M son estas; córrelas:

```bash
echo 'eval "$(/opt/homebrew/bin/brew shellenv)"' >> ~/.zprofile
eval "$(/opt/homebrew/bin/brew shellenv)"
brew --version              # tiene que responder "Homebrew 4.x..."
```

**micromamba** instala los programas de bioinformática (RNAfold, Infernal, HMMER...) desde conda-forge y bioconda, en entornos separados que no se pisan entre sí:

```bash
brew install micromamba
micromamba shell init --shell zsh --root-prefix ~/micromamba
```

**Cierra la Terminal y abre una nueva** (el `shell init` solo toma efecto en terminales nuevas). Comprueba:

```bash
micromamba --version
```

## 0.4 R y RStudio

1. **R oficial de CRAN, no el de conda ni el de Homebrew.** Bioconductor y renv funcionan mejor con el R oficial, y CRAN ofrece paquetes ya compilados para Mac. Entra a <https://cran.r-project.org/bin/macosx/> y baja el `.pkg` que corresponde a tu chip: el que dice **arm64** para chip M, el que dice **x86_64** para Intel. Instálalo con doble clic.
2. **RStudio Desktop** desde <https://posit.co/download/rstudio-desktop/>. Arrástralo a Aplicaciones.
3. Abre RStudio y escribe en la consola (el panel de abajo a la izquierda):

```r
R.version.string            # "R version 4.x.y ..."
R.version$arch              # "aarch64" en chip M; "x86_64" en Intel
```

Si en un chip M dice `x86_64`, instalaste el R de Intel: funciona, pero emulado y más lento. Desinstálalo y pon el de arm64.

> **En tu Mac.** Algunos paquetes se compilan desde el código fuente cuando no hay versión compilada, y unos pocos necesitan **gfortran**. Si una instalación falla con `gfortran: No such file or directory` o `library not found for -lgfortran`, instala el gfortran que publica CRAN para Mac en <https://mac.r-project.org/tools/> y repite.

## 0.5 Las herramientas externas: un entorno propio

Un entorno de micromamba solo para este proyecto, separado de `srna2`:

```bash
micromamba create -n filtrado-ext -c conda-forge -c bioconda \
  viennarna infernal hmmer blast bedtools samtools
micromamba activate filtrado-ext
RNAfold --version
cmscan -h | head -3
nhmmer -h | head -3
esl-shuffle -h | head -3
```

Cada uno tiene que imprimir su nombre y versión.

- **Si algún paquete no se encuentra para `osx-arm64`** (bioconda no compila todo para chip M), crea el entorno en versión Intel, que corre con Rosetta 2 sin que hagas nada más:

```bash
micromamba create -n filtrado-ext --platform osx-64 -c conda-forge -c bioconda \
  viennarna infernal hmmer blast bedtools samtools
```

  Si macOS pide instalar Rosetta la primera vez, acepta (o `softwareupdate --install-rosetta --agree-to-license`).
- **`esl-shuffle`** es una de las mini-aplicaciones de Easel que vienen con HMMER e Infernal. Si no aparece, búscala con `ls $CONDA_PREFIX/bin | grep esl-`.

**Anota dónde quedaron los programas.** R los va a llamar por su ruta completa (Paso 1.4). Con el entorno activado:

```bash
which RNAfold nhmmer cmscan esl-shuffle
# p. ej. /Users/TU_USUARIO/micromamba/envs/filtrado-ext/bin/RNAfold
```

> **En tu Mac.** ¿Por qué ruta completa y no solo `RNAfold`? Porque **RStudio, abierto desde el Dock o Launchpad, no lee tu `~/.zshrc`**: no ve el PATH de la Terminal ni sabe qué entorno de micromamba activaste. Llamar a `RNAfold` a secas desde R da `command not found` aunque en la Terminal funcione. Con la ruta completa no depende de eso.

## 0.6 Docker (solo para el Paso 4, TE de novo)

EDTA y EarlGrey, los programas que anotan transposones desde cero, se instalan mal fuera de Docker. En un Mac lo más liviano es **colima** (una máquina virtual Linux mínima) más el cliente de Docker:

```bash
brew install colima docker
colima start --vm-type vz --vz-rosetta --cpu 6 --memory 12
docker run --rm --platform linux/amd64 hello-world   # tiene que decir "Hello from Docker!"
```

- `--vz-rosetta` deja correr imágenes de Intel (`linux/amd64`), que es como se publican EDTA y EarlGrey. Requiere macOS 13 o posterior.
- `--cpu` y `--memory`: dale a la máquina virtual tus núcleos de rendimiento y unos 4 GB menos que tu RAM total (con 16 GB, `--memory 12`). Lo que le das deja de estar disponible para el resto del Mac mientras corre.
- Cuando termines: `colima stop`, que devuelve la memoria.
- Es lento (las imágenes corren emuladas). Para genomas de cientos de Mb conviene una máquina Linux (servidor o clúster) o usar la anotación de TE que ya existe (Paso 4.1).

## 0.7 Trampas propias de macOS

| Situación | Qué pasa | Qué hacer |
| :-- | :-- | :-- |
| Proyecto en **Escritorio** o **Documentos** | iCloud puede sincronizarlos, incluida la librería de renv con miles de ficheros y los datos pesados | crea el proyecto en `~/filtrado` (Paso 1.2) |
| Datos leídos directo desde **Google Drive para escritorio** (`~/Library/CloudStorage/GoogleDrive-…/Mi unidad/…`) | Drive baja el fichero a pedazos mientras R lo lee: lento, y un BAM a medio bajar da errores raros. Además la ruta tiene espacios | copia los ficheros a `datos/<org>/` del proyecto y trabaja con la copia. Si alguna ruta tiene espacios, va siempre entre comillas en la Terminal |
| **El Mac se duerme** durante un `cmscan` o EDTA de horas | el proceso se pausa y la corrida tarda el doble o se corta | antepón `caffeinate -i` al comando: `caffeinate -i cmscan ...`. Con la tapa cerrada, deja el Mac enchufado |
| **Ficheros ocultos** (`.Rprofile`, `.gitignore`) | Finder no los muestra | en Finder, **Cmd+Shift+.** los muestra y los oculta; en la Terminal, `ls -la` |
| **Mayúsculas y minúsculas** | el disco de un Mac, por defecto, trata `Rfam.cm` y `rfam.cm` como el mismo fichero | no crees dos ficheros cuyo nombre solo difiera en mayúsculas |
| **Time Machine** | respalda cada hora los GB de `datos/` y `salidas/` | Ajustes del Sistema → General → Time Machine → Opciones → excluye `~/filtrado/datos` y `~/filtrado/salidas` |
| `xcrun: error: invalid active developer path` | una actualización de macOS borró las herramientas de Apple | `xcode-select --install` |
| `command not found: micromamba` en una Terminal nueva | el `shell init` no se aplicó | `micromamba shell init --shell zsh --root-prefix ~/micromamba` y abre otra Terminal |
| `command not found: brew` | falta el paso de "Next steps" | las dos líneas de `brew shellenv` de 0.3 |
| Desde R: `sh: RNAfold: command not found` | RStudio no ve el PATH de la Terminal | ruta completa en `config.yaml` (0.5 y 1.4) |
| `docker: Cannot connect to the Docker daemon` | colima está apagado | `colima start` (con las mismas opciones de 0.6) |
| Un programa de bioconda dice `Bad CPU type in executable` | es un binario Intel y falta Rosetta | `softwareupdate --install-rosetta --agree-to-license` |

**Control de la Parte 0.** Estos seis comandos responden sin error: `xcode-select -p`, `brew --version`, `micromamba --version`, `R --version`, la ruta completa de `RNAfold --version` (la de 0.5), y, solo si vas a hacer el Paso 4 de novo, `docker run --rm --platform linux/amd64 hello-world`.

# Parte A · Preparar

# Paso 1. El proyecto en R

> **En simple.** Creas la carpeta del proyecto, le das una librería de paquetes de R propia (con renv, para que dentro de un año instales exactamente las mismas versiones), y escribes un fichero de configuración donde vivirán todos los umbrales. Al principio todos los umbrales están "sin decidir", y el pipeline tiene que negarse a correr así.
>
> **Entra:** nada. **Sale:** `~/filtrado/` con su estructura, `renv.lock`, y un `config/config.yaml` lleno de `null`.

## 1.1 La estructura

```text
~/filtrado/
├── R/                      # funciones, un fichero por paso: lectores.R, qc.R, horquilla.R...
├── tests/testthat/         # un test por función, con datos armados a mano
├── config/
│   ├── config.yaml         # umbrales y rutas; null = sin decidir
│   ├── organismos.tsv      # una fila por organismo (Paso 2)
│   ├── rfam_tipos.tsv      # tipo de familia de Rfam -> categoría (Paso 3)
│   ├── te_clases.tsv       # clase de TE -> cuenta o no cuenta (Paso 4)
│   └── decisiones_librerias.tsv  # decisiones manuales de QC, con evidencia (Paso 7)
├── externos/               # scripts de shell: cmscan, EDTA, nhmmer, RNAfold
├── datos/<org>/            # entradas pesadas (fuera de git)
├── salidas/
├── registro/
├── run_all.R
└── renv.lock
```

Si lo versionas con git, entran `R/`, `tests/`, `config/`, `externos/`, `run_all.R` y `renv.lock`. `datos/` y `salidas/` van al `.gitignore`.

## 1.2 Crear el proyecto y su librería de paquetes

**La regla que más problemas evita:** `renv::init()` usa como proyecto **la carpeta donde está parado R en ese momento**. Si R está parado en tu carpeta personal (`~`, que es donde arranca RStudio si no abriste un proyecto), renv recorre todo el Mac buscando scripts de R (`~/Library`, cachés, otros proyectos), avisa de miles de ficheros y te ofrece instalar lo que usan. Si ves `refusing to initialize project in home directory`, es eso: **no lo fuerces** con `force = TRUE`.

**Paso a paso:**

1. En RStudio: **File → New Project… → New Directory → New Project**.
   - *Directory name:* `filtrado`
   - *Create project as subdirectory of:* `~` (tu carpeta personal; queda `~/filtrado`)
   - **No** marques *Use renv with this project*: lo inicializas tú, con Bioconductor.
   - No lo pongas dentro de `~/tesis` (el clon del repo de la tesis; este proyecto es aparte), ni en Documentos o el Escritorio (iCloud, ver 0.7).

   RStudio se reinicia dentro del proyecto. Desde ahora, abrir `~/filtrado/filtrado.Rproj` deja R parado en la carpeta correcta.

2. En la consola, comprueba dónde estás:

```r
getwd()                     # tiene que terminar en "/filtrado"
```

3. Solo si terminó en `/filtrado`, corre **solo** esto:

```r
install.packages("renv")             # si ya estaba instalado, lo reinstala y no pasa nada
renv::init(bioconductor = TRUE)
```

4. `renv::init()` **reinicia la sesión de R**, y el reinicio puede cortar lo que venga después en el mismo bloque. Espera a que la consola diga que cargó el proyecto, y recién ahí corre el resto:

```r
install.packages(c("BiocManager", "dplyr", "tidyr", "readr", "readxl", "purrr", "stringr",
                   "stringi", "yaml", "checkmate", "testthat", "processx", "digest",
                   "sessioninfo", "poibin"))
BiocManager::install(c("GenomicRanges", "GenomeInfoDb", "rtracklayer",
                       "txdbmaker", "GenomicFeatures", "Rsamtools",
                       "GenomicAlignments", "Biostrings", "pwalign"))
                                     # si pregunta "Update all/some/none?", contesta n
renv::settings$snapshot.type("all")  # ver la nota de abajo
renv::snapshot()
BiocManager::version()               # anótala en registro/versiones.txt
```

Puede tardar 10-30 minutos la primera vez.

**Por qué `snapshot.type("all")`.** Por defecto renv anota en `renv.lock` solo los paquetes que *usa* el código del proyecto. Al principio no hay código, así que el `renv.lock` saldría casi vacío y no serviría para reinstalar. Con `"all"` anota todo lo instalado en la librería del proyecto, que es aislada: o sea, lo que instalaste para esto. El costo es que también queda anotado lo que instales para probar y no uses.

### Si ya corriste `renv::init()` en tu carpeta personal

Puede haber quedado basura en `~` que rompe el proyecto nuevo. Límpiala **antes** del punto 1 de arriba.

1. Si RStudio te muestra el menú *What do you want to do?*, elige **Cancel**.
2. Si RStudio abrió tu carpeta personal como proyecto (el nombre de tu usuario aparece arriba a la derecha), ciérralo: **File → Close Project**.
3. En la Terminal, mira qué quedó:

```bash
ls -la ~ | grep -E 'renv|Rprofile|Rproj'
```

4. Lo que puede aparecer, y qué hacer con cada cosa:

| Fichero en `~` | Qué es | Qué hacer |
| :-- | :-- | :-- |
| `renv/` | la librería que renv alcanzó a crear. Aparece incluso con el `refusing to initialize`, porque con `bioconductor = TRUE` renv instala BiocManager antes de revisar la carpeta | borrar: `rm -rf ~/renv` |
| `renv.lock` | un lockfile de tu carpeta personal | borrar: `rm ~/renv.lock` |
| `.Rprofile` | un fichero que R ejecuta al arrancar. renv le agrega la línea `source("renv/activate.R")` | **ábrelo antes** (`open -e ~/.Rprofile`): si solo tiene esa línea, bórralo (`rm ~/.Rprofile`); si tiene cosas tuyas, saca solo esa línea y guarda |
| `<tu_usuario>.Rproj` y `.Rproj.user/` | RStudio abrió tu carpeta personal como proyecto | con el proyecto cerrado (paso 2): `rm -rf ~/*.Rproj ~/.Rproj.user` |

**No lo dejes para después.** R ejecuta `~/.Rprofile` en toda sesión que arranca en una carpeta sin `.Rprofile` propio, incluido el proyecto nuevo hasta que `renv::init()` le escriba el suyo. Como esa línea busca `renv/activate.R` en la carpeta actual, la sesión arranca con el error `cannot open file 'renv/activate.R'`.

## 1.3 Para qué es cada paquete

| Para qué | Paquete | Cuidado con |
| :-- | :-- | :-- |
| Intervalos genómicos | GenomicRanges, IRanges | `findOverlaps()` respeta la hebra por defecto, y la hebra `*` solapa con las dos; `distance()` da **0 también para rangos que solo se tocan** |
| Nombres y largos de cromosomas | GenomeInfoDb (`Seqinfo`) | un `Seqinfo` impide comparar contra otro ensamblado sin darte cuenta |
| GFF → modelo de genes | txdbmaker (`makeTxDbFromGFF`) + GenomicFeatures (`cdsBy`, `exonsBy`, `intronsByTranscript`, `fiveUTRsByTranscript`, `threeUTRsByTranscript`) | desde Bioconductor 3.19, `makeTxDbFromGFF` está en txdbmaker |
| GFF o BED sin jerarquía | rtracklayer `import()` | TE, Rfam convertido |
| Genoma | Rsamtools `FaFile` + `getSeq` | abre un FASTA sin comprimir o comprimido con `bgzip`; uno comprimido con `gzip` común **no abre**. `getSeq` en hebra `-` devuelve el reverso complementario |
| Reads | GenomicAlignments `readGAlignments` + `ScanBamParam` | la secuencia de un read en hebra `-` viene en la orientación del genoma |
| Secuencias | Biostrings; pwalign (`pairwiseAlignment` se mudó ahí) | |
| Tablas | dplyr, readr, tidyr, purrr, stringr, stringi | en los joins, pon siempre `relationship =` y `unmatched = "error"` |
| Excel | readxl | tipos por columna explícitos (`col_types`) |
| Programas externos | processx | argumentos como vector, sin shell; `error_on_status = TRUE` |
| Probabilidad Poisson-binomial | poibin (`ppoibin`) | Paso 14 |
| Configuración, aserciones, tests | yaml, checkmate, testthat | |
| Reproducibilidad | renv, digest (sha256), sessioninfo | |

## 1.4 `config.yaml`: `null` quiere decir "no decidido"

Crea `config/config.yaml` con este contenido. Cambia las dos rutas por las que te dio `which` en 0.5. Cada `[Dn]` es una decisión del anexo D que todavía no tomaste.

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

> **En tu Mac.** Tu carpeta personal es `/Users/<tu_usuario>`, no `/home/...` como en Linux. En YAML no uses `~`: R no lo expande dentro del YAML. Escribe la ruta completa.

La función que lee este fichero tiene que juntar **todos** los `null` y detenerse mostrando la lista completa. Si se detuviera en el primero, tendrías un ciclo de correr-arreglar-correr por cada umbral.

```r
# R/config.R
cargar_config <- function(ruta) {
  # 1. yaml::read_yaml(ruta).
  # 2. Recorre la lista en profundidad y junta la ruta de cada hoja NULL
  #    ("qc.min_reads_colocados", ...). Ojo: read_yaml convierte `null` en NULL,
  #    y un NULL dentro de una lista de R desaparece si lo asignas con `<-`;
  #    recórrela por nombres, no por valores.
  # 3. Si hay alguno: stop() con TODOS, uno por línea.
  # 4. Devuelve la lista y, aparte, su sha256 (digest) para el registro.
  stop("por implementar")
}
```

**Control.** Recién creado el proyecto, `cargar_config("config/config.yaml")` **tiene que fallar** y listar todos los `null` (19 en el ejemplo de arriba). Si no falla, el guardia no sirve. Anota en `registro/versiones.txt` la salida de `R.version.string`, `BiocManager::version()`, `RNAfold --version` y las primeras líneas de `cmscan -h` y `nhmmer -h`, que traen la versión.


# Paso 2. Fijar las referencias de cada organismo

> **En simple.** Todo lo que vas a cruzar (genes, transposones, Rfam, loci, BAM) tiene que estar sobre **exactamente el mismo genoma**, con los mismos nombres de cromosomas. Este paso lo comprueba y guarda la huella (sha256) de cada fichero para poder demostrar más adelante contra qué trabajaste.
>
> **Entra:** el FASTA contra el que alineaste y el GFF de genes. **Sale:** `config/organismos.tsv` con rutas y sha256, y un control de que todo está sobre el mismo ensamblado.

## 2.1 La regla

Todo tiene que estar sobre **el mismo ensamblado, con la misma versión y los mismos nombres de secuencia** que el BAM con el que YASMA anotó. Un ensamblado distinto **no da error**: los intervalos caen en otro lugar y los solapes salen mal en silencio.

`config/organismos.tsv`, una fila por organismo (columnas separadas por tabulador):

```text
org     especie                ensamblado  fasta                   gff_genes                fuente_gff  sha256_fasta  sha256_gff
fusgra  Fusarium graminearum   GCF_...     datos/fusgra/genoma.fa  datos/fusgra/genes.gff3  RefSeq      ...           ...
```

> **En tu Mac.** El sha256 se calcula con `shasum -a 256 datos/fusgra/genoma.fa` (en Linux sería `sha256sum`; en macOS no existe). Desde R: `digest::digest(file = ruta, algo = "sha256")`. Los dos tienen que dar lo mismo.
>
> El FASTA tiene que estar **sin comprimir** (o comprimido con `bgzip`): `gunzip -k genoma.fa.gz` deja el `.fa` al lado del `.gz`.

## 2.2 El lector de referencias comprueba, no supone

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

**Si el mismo cromosoma tiene nombres distintos** en dos ficheros (`chr1`, `1`, `NC_...`): tradúcelos **dentro del lector**, con el *assembly report* de NCBI del ensamblado (el fichero `*_assembly_report.txt`), que trae por cada secuencia `Sequence-Name`, `GenBank-Accn`, `RefSeq-Accn`, `UCSC-style-name` y `Sequence-Length`. La traducción tiene que ser uno a uno, y después de traducir los largos tienen que coincidir con el `.fai`. `seqlevelsStyle()` de GenomeInfoDb no sirve aquí: solo conoce organismos modelo.

## 2.3 Mide qué tan completo es tu GFF

Antes de usarlo, mide qué fracción de los genes trae las UTR anotadas (lo vas a necesitar en el Paso 12):

```r
txdb <- txdbmaker::makeTxDbFromGFF(gff, format = "gff3", chrominfo = si_fa)
utr5 <- GenomicFeatures::fiveUTRsByTranscript(txdb, use.names = TRUE)
utr3 <- GenomicFeatures::threeUTRsByTranscript(txdb, use.names = TRUE)
cds  <- GenomicFeatures::cdsBy(txdb, by = "tx", use.names = TRUE)
mean(names(cds) %in% union(names(utr5), names(utr3)))   # fracción con alguna UTR
```

En hongos es frecuente que los genes no tengan UTR anotada (el exón es igual al CDS). Entonces un locus que en realidad está en un 3'UTR aparece como intergénico o "cerca de un gen", y eso cambia el criterio de contexto del Paso 12 ([D14]).

**Control.** `registro/referencias.tsv` con, por organismo: número de secuencias, largo total, sha256, transcritos codificantes y fracción con UTR. El largo total tiene que coincidir con el que publica NCBI para ese accession: **escribe el número de NCBI antes de mirar el tuyo.**

# Paso 3. RNA estructurales con Rfam (Infernal `cmscan`)

> **En simple.** Buscas en el genoma los RNA estructurales conocidos (rRNA, tRNA, snoRNA...), porque sus fragmentos se confunden con sRNA. Usas `cmscan`, que compara contra los modelos de Rfam teniendo en cuenta la estructura y no solo la secuencia. Después decides qué tipos de familia excluyen un locus, con cuidado de **no** excluir los miRNA, que también están en Rfam.
>
> **Entra:** `genoma.fa`. **Sale:** `datos/<org>/rfam.tblout` y una tabla de hits clasificados por categoría.

## 3.1 Por qué `cmscan` y no BLAST

Tenías previsto BLAST contra Rfam. Tres motivos para cambiarlo:

1. **Rfam modela estructura, no solo secuencia.** Cada familia es un *modelo de covarianza*. Los homólogos lejanos (snoRNA, RNasa P, SRP) conservan la estructura más que la secuencia, y BLAST no los ve.
2. **El umbral ya viene curado.** Cada familia trae un umbral de recolección (GA) en bits. Con BLAST tendrías que inventar un E-value de corte y defenderlo; con `--cut_ga` el umbral es el de la base.
3. **Los clanes resuelven los solapes.** Cuando dos familias parientes (p. ej. LSU de arqueas, bacterias y eucariotas) pegan sobre el mismo sitio, Rfam se queda con la mejor.

**[autor]** usa exactamente esto, con los flags que recomienda Rfam.

## 3.2 Descargar Rfam y fijar la versión

En la Terminal, en una carpeta para Rfam (p. ej. `~/filtrado/datos/rfam/`). Usa una versión **numerada** del FTP (<https://ftp.ebi.ac.uk/pub/databases/Rfam/>), nunca la carpeta `CURRENT`, que cambia sin avisar:

```bash
mkdir -p ~/filtrado/datos/rfam && cd ~/filtrado/datos/rfam
micromamba activate filtrado-ext
V=15.0                            # ejemplo: pon la última versión numerada del FTP y anótala
B=https://ftp.ebi.ac.uk/pub/databases/Rfam/$V
curl -L -O $B/Rfam.cm.gz
curl -L -O $B/Rfam.clanin
curl -L -O $B/database_files/family.txt.gz   # tipo de cada familia
curl -L -O $B/database_files/family.sql      # nombres de columna de family.txt
gunzip Rfam.cm.gz && cmpress Rfam.cm
shasum -a 256 Rfam.cm Rfam.clanin family.txt.gz > rfam.sha256
```

> **En tu Mac.** `curl` viene con macOS (`wget` no). `-L` sigue redirecciones y `-O` guarda con el nombre original. Si una descarga se corta, borra el fichero a medias y repite: un `Rfam.cm.gz` truncado hace fallar a `gunzip`, que es lo que quieres.

## 3.3 Correr `cmscan`

```bash
cd ~/filtrado/datos/fusgra
N=$(sysctl -n hw.perflevel0.physicalcpu)        # núcleos de rendimiento (Intel: hw.physicalcpu)
Z=$(esl-seqstat genoma.fa | awk '/^Total # residues/ {printf "%.6f", 2*$4/1e6}')
caffeinate -i cmscan -Z "$Z" --cut_ga --rfam --nohmmonly --cpu "$N" \
  --tblout rfam.tblout --fmt 2 --clanin ../rfam/Rfam.clanin \
  ../rfam/Rfam.cm genoma.fa > rfam.cmscan
```

Qué hace cada opción:

- `--cut_ga`: usa el umbral GA de cada familia. Con esto **el E-value no decide nada**: `-Z` solo cambia el E-value que se imprime. En el ejemplo oficial de Rfam, `Z = 5.874406` para un genoma de 2.94 Mb: el doble del largo en Mb, porque se buscan las dos hebras. Fíjalo así para que los E-values sean comparables entre organismos.
- `--rfam`: los mismos filtros rápidos que usa Rfam. `--nohmmonly`: todas las familias en modo completo, porque los GA se calibraron así.
- `--fmt 2` con `--clanin`: agrega las columnas de solape entre familias del mismo clan (`olp`).
- `caffeinate -i`: que el Mac no se duerma mientras corre (0.7).
- **Tiempo:** el tutorial de Infernal estima de minutos a ~30 min para un genoma de 2.9 Mb, y escala con el largo. Un hongo de ~40 Mb son horas; una planta de cientos de Mb, días; un mamífero no es viable en un portátil.

**[D2] ¿Genoma entero o solo los loci?** La alternativa es extraer cada locus con un margen (p. ej. ± 200 nt) a un FASTA y correr `cmscan` sobre eso, con el mismo `-Z` del genoma. Es muchísimo más rápido. Pierdes saber a qué distancia está el RNA estructural más cercano fuera del margen, y los hits cortados en el borde salen marcados como truncados (columna `trunc`): consérvalos. **Recomendación:** genoma entero en los tres hongos (es barato y te sirve también para el QC de rRNA del Paso 7); loci + margen en plantas y animales, declarando el margen.

## 3.4 Leer el `tblout` en R

El formato 2 tiene 27 campos separados por espacios y una descripción libre al final (que trae espacios). **Ojo con el orden: en `cmscan` el *target* es el modelo (la familia) y el *query* es tu secuencia**; en `cmsearch` es al revés.

| # | campo | uso |
| :-- | :-- | :-- |
| 2-3 | `target name`, `accession` | familia (`RF00005`, ...) |
| 4 | `query name` | tu cromosoma o scaffold |
| 6 | `clan name` | |
| 10-11 | `seq from`, `seq to` | 1-based, ambos incluidos; en hebra `-`, `seq from > seq to` |
| 12 | `strand` | |
| 13 | `trunc` | hit truncado en un borde |
| 17-18 | `score`, `E-value` | |
| 19 | `inc` | `!` = sobre el umbral de inclusión |
| 20 | `olp` | `*` sin solape; `^` solapado pero es el mejor; `=` solapado con uno mejor |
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
  #    es un hit peor solapado a uno mejor del mismo clan).
  # 5. start = pmin(seq_from, seq_to); end = pmax(...). GRanges con strand.
  # 6. seqnames ⊆ seqinfo; end <= seqlengths.
  # 7. Devuelve GRanges con mcols: familia, acc, clan, score, evalue, trunc, olp.
  stop("por implementar")
}
```

## 3.5 Qué cuenta como "RNA estructural" [D3]

**La trampa central: Rfam también tiene familias de miRNA.** Si excluyes todo lo que tiene un hit de Rfam, excluyes los miRNA conocidos de plantas y animales, que son justo tus positivos. Hay que clasificar por **tipo de familia**, no por "tiene hit".

El tipo está en `family.txt.gz` (los nombres de columna, en `family.sql`): una cadena como `Gene; rRNA;`, `Gene; tRNA;`, `Gene; snRNA; snoRNA; CD-box;`, `Gene; miRNA;`, `Cis-reg; riboswitch;`. Arma `config/rfam_tipos.tsv` asignando cada tipo **que aparezca en tus hits** a una categoría:

| Tipo de Rfam (prefijo) | Categoría | ¿Excluye? |
| :-- | :-- | :-- |
| `Gene; rRNA;` | `rRNA` | sí |
| `Gene; tRNA;` | `tRNA` | sí |
| `Gene; snRNA;` (splicing, snoRNA CD-box, HACA-box, scaRNA) | `snRNA`/`snoRNA` | sí |
| `Gene; ribozyme;` (RNasa P, RNasa MRP, ...) | `ribozima` | sí |
| `Gene;` a secas (SRP, 7SK, Y RNA, telomerasa, ...) | revisar familia por familia | casi siempre sí |
| `Gene; miRNA;` | `miRNA` | **no**: es un control positivo |
| `Gene; lncRNA;`, `Gene; antisense;` | revisar | decides tú |
| `Cis-reg; ...` | elemento dentro de un mRNA | no |
| `Intron; ...` | intrón autocatalítico | decides tú (en hongos: intrones de grupo I mitocondriales) |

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

**[autor]** clasificaba buscando trozos de texto en el nombre de la familia (`tRNA`, `rRNA`, `sno`, `snR`, `U2`-`U6`). Eso deja afuera las familias `SNORD`/`SNORA` (en mayúsculas, `sno` no coincide) y mete a U3, que es un snoRNA, entre los espliceosomales. Con el campo de tipo no pasa.

En animales, los SINE derivados de tRNA y de RNA 7SL (los B1 y B2 de ratón, p. ej.) pueden dar hits a los modelos de tRNA y de SRP: espera que esas exclusiones coincidan con las de TE, y registra los dos motivos (Paso 13).

**Control.** Por organismo, cuenta los hits por categoría. Si el GFF trae genes de tRNA (las anotaciones RefSeq los traen, hechos con tRNAscan-SE), calcula qué fracción de esos tRNA solapa un hit `tRNA` de Rfam: tiene que ser casi total. En un hongo cuyo ensamblado incluye el rDNA tienen que aparecer 5S, 5.8S, SSU y LSU. En *A. thaliana*, los hits `miRNA` tienen que caer sobre loci *MIR* conocidos, y ninguno debe quedar marcado como excluyente.

# Paso 4. Anotación de transposones

> **En simple.** Necesitas saber dónde están los transposones (TE), porque muchos sRNA de un genoma salen de ellos y no son lo que buscas. Para los tres hongos la calculas desde cero con EDTA o EarlGrey (en Docker); para el resto usas una anotación que ya existe, siempre que sea del mismo ensamblado.
>
> **Entra:** `genoma.fa` (y la CDS del organismo, para EDTA). **Sale:** `datos/<org>/te.gff3` (o el `rmsk` de UCSC) y la lista de clases que cuentan.

## 4.1 De dónde sacarla, por organismo [D4]

| Organismo | Genoma (≈) | Recomendado | Alternativa | Cuidado |
| :-- | :-- | :-- | :-- | :-- |
| *F. graminearum* | 36 Mb | de novo: EDTA (`--cds`) o EarlGrey | | genoma pobre en TE (por RIP): un % alto de TE es señal de que la librería de TE trae genes |
| *S. sclerotiorum* | 39 Mb | de novo | | |
| *C. cinerea* | 37 Mb | de novo | | |
| *A. thaliana* | 120 Mb | la existente de TAIR10 / Araport11, que trae `transposable_element` | EDTA | `transposable_element_gene` es un **gen** en el GFF: decide si cuenta como CDS o como TE |
| *P. persica* | 227 Mb | la existente si es **del mismo ensamblado** que usaste | EDTA (días) | |
| *P. patens* | 470 Mb | la existente del mismo ensamblado | EDTA (días) | |
| *D. melanogaster*, *D. rerio*, *M. musculus* | 0.14 / 1.4 / 2.7 Gb | RepeatMasker de UCSC (`rmsk` de dm6, danRer11, mm39) | | nombres `chr1`: tradúcelos (Paso 2.2) |

Usar anotaciones de origen distinto en cada organismo es una **heterogeneidad metodológica**: va declarada en métodos, con la fuente de cada una.

Un genoma *soft-masked* (las repeticiones en minúsculas) de Ensembl o Phytozome **no** es una anotación de TE: también pone en minúsculas las repeticiones simples y de baja complejidad. Sirve como máscara de repetidos, no para decir "este locus es un TE".

## 4.2 De novo con EDTA (en Docker)

EDTA exige nombres de secuencia cortos (13 caracteres o menos) y simples. Los scaffolds de RefSeq (`NW_xxxxxxxxx.1`) tienen 14, así que primero renombras y guardas la tabla de traducción:

```bash
cd ~/filtrado/datos/fusgra
awk '/^>/ {n++; split(substr($0, 2), a, " ")
            printf(">s%05d\n", n) > "genoma.cortos.fa"
            printf("%s\ts%05d\n", a[1], n) > "nombres.tsv"; next}
     {print > "genoma.cortos.fa"}' genoma.fa
colima start --vm-type vz --vz-rosetta --cpu 6 --memory 12     # si no estaba prendido
caffeinate -i docker run --rm --platform linux/amd64 -v "$PWD":/in -w /in \
  quay.io/biocontainers/edta:<tag> \
  EDTA.pl --genome genoma.cortos.fa --cds cds.fa --sensitive 1 --anno 1 --threads 6
# salida: genoma.cortos.fa.mod.EDTA.TEanno.gff3   (+ .TElib.fa, la librería de TE)
```

- `<tag>`: la versión de la imagen, de <https://quay.io/repository/biocontainers/edta?tab=tags>. Anótala.
- `--cds`: la CDS del organismo (sin intrones, UTR ni TE). EDTA saca de su librería lo que coincide con genes. **Sin esto, una familia de genes con muchas copias puede terminar anotada como TE**, y en el Paso 13 excluirías loci de genes como si fueran transposones.
- `--sensitive 1` corre también RepeatModeler; `--anno 1` anota el genoma entero.
- **[autor]** corrió EDTA con estos mismos flags sobre sus genomas de hongos.

> **En tu Mac.** Docker solo ve la carpeta que montas con `-v`: los ficheros tienen que estar dentro de `$PWD` y se pasan por nombre, sin ruta y sin symlinks. colima, por defecto, comparte con Docker tu carpeta personal, así que `~/filtrado` funciona; un disco externo no. Si EDTA dice que no puede escribir, arranca colima con `--mount ~/filtrado:w`.

## 4.3 De novo con EarlGrey (alternativa)

```bash
earlGrey -g genoma.fa -s fusgra -o te_fusgra -t 6
# salida: te_fusgra/fusgra_EarlGrey/fusgra_summaryFiles/fusgra.filteredRepeats.gff (+ .bed)
```

EarlGrey usa RepeatModeler2 + RepeatMasker con la base Dfam, y **hay que configurar las particiones de Dfam** antes de la primera corrida (el programa genera el script la primera vez). La versión importa: EarlGrey 7.5 usa Dfam 4.0; para reproducir análisis con Dfam 3.9, la 7.2.6. Anota versión y particiones. RepeatModeler2 es el paso lento: días en genomas grandes y repetitivos. **[autor]** lo corrió en un Mac con Docker y colima.

## 4.4 El `rmsk` de UCSC para los animales

Baja `rmsk.txt.gz` de `https://hgdownload.soe.ucsc.edu/goldenPath/<db>/database/` (con `<db>` = `dm6`, `danRer11` o `mm39`). Columnas: `bin, swScore, milliDiv, milliDel, milliIns, genoName, genoStart, genoEnd, genoLeft, strand, repName, repClass, repFamily, repStart, repEnd, repLeft, id`. **`genoStart` es 0-based** (convención de las tablas de UCSC): el lector le suma 1.

## 4.5 Qué clases cuentan [D5]

| Clase (RepeatMasker / EDTA) | ¿Es un TE que excluye? |
| :-- | :-- |
| DNA, LTR, LINE, SINE, RC (Helitron), Retroposon | sí |
| Unknown | **decides tú**: en anotaciones de novo de hongos son muchos; incluye TE sin clasificar y también genes repetidos que no son TE |
| Simple_repeat, Low_complexity, Satellite | no (no son TE) |
| rRNA, tRNA, snRNA, scRNA, srpRNA | no aquí: eso es del Paso 3 |

Ponlo en `config/te_clases.tsv` y haz que el lector falle ante una clase sin asignar (el mismo patrón que con Rfam).

**Control.** Por organismo:

1. **Fracción del genoma cubierta por TE** (`sum(width(reduce(te)))` dividido por el largo total). Busca el valor publicado para ese ensamblado y escríbelo **antes**. Si el tuyo es varias veces mayor, la librería trae algo que no es TE; si es casi cero en una planta, algo falló.
2. **Fracción de bases de CDS cubiertas por TE.** Tiene que ser baja. Si es alta, hay genes en la librería y vas a excluir de más.
3. **Ida y vuelta de nombres**: después de traducir con `nombres.tsv`, todo cromosoma está en el `.fai` y ningún `end` supera su largo.

# Paso 5. La tabla de librerías: de porcentajes a conteos

> **En simple.** Tu tabla de librerías tiene porcentajes (% único, % multimapeo, % alineado) que no se pueden comparar entre sí porque no está claro sobre qué total se calculó cada uno. Aquí los reemplazas por **conteos** que suman exactamente el total, sacados de los logs del alineador o del BAM.
>
> **Entra:** tu tabla (SRR, especie, profundidad, % único, % multimapeo, % sin alinear, % alineado) y los logs del alineador. **Sale:** `datos/librerias_conteos.tsv`, con conteos que cierran.

## 5.1 El problema de los porcentajes

Un porcentaje sin denominador declarado no se puede comparar entre librerías ni contra un umbral. Tus datos ya lo muestran: `SRR6516244` (*Fusarium*, Zeng2018) tiene **95.1% de multimapeo y 11.3% alineado**. Si "alineado" fuera único + multimapeado sobre el mismo total, eso es imposible. Solo cierra si:

- los dos porcentajes usan denominadores distintos, o
- "multimapeo" incluye reads que el alineador **suprimió** por superar el tope de posiciones (`bowtie -m`) y que no cuentan como alineados.

Son lecturas distintas de la misma fila, y cada una lleva a un diagnóstico distinto.

## 5.2 La tabla canónica

Recalcula todo desde conteos:

| Columna | Definición |
| :-- | :-- |
| `n_crudo` | reads del `.sra` |
| `n_entrada` | reads que entraron al alineador (después del recorte 15-50) |
| `n_unico` | exactamente 1 alineamiento |
| `n_multi_colocado` | entre 2 y el tope, colocados en una posición |
| `n_suprimido` | más alineamientos que el tope; no colocados |
| `n_sin_alinear` | 0 alineamientos |

Y una identidad que tiene que cumplirse **exacta, sin tolerancia**:

`n_entrada = n_unico + n_multi_colocado + n_suprimido + n_sin_alinear`

De dónde salen los números:

- **bowtie1** imprime al terminar: `# reads processed`, `# reads with at least one reported alignment`, `# reads that failed to align` y `# reads with alignments suppressed due to -m`. Las tres últimas suman la primera. Separar único de multi-colocado requiere contar desde el BAM.
- **`yasma align`** deja conteos por categoría de alineamiento y por librería (`align/library_stats.txt`).
- **Desde el BAM**: cuenta **reads, no registros**. `samtools view -c` cuenta registros, y un read multimapeado puede tener varios. Reads alineados distintos:

```bash
samtools view -F 0x4 lib.bam | cut -f1 | sort -u | wc -l
```

```r
# R/librerias.R
verificar_cierre <- function(lib) {
  # lib: una fila por corrida, con los conteos de 5.2.
  # 1. Exige enteros >= 0 y sin NA.
  # 2. Exige la identidad exacta; devuelve las filas que no cierran (no las arregla).
  # 3. Calcula las fracciones CON el denominador en el nombre:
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
  # ninguna, o con dos que llevan a diagnósticos distintos, se regenera
  # desde el log: no se usa con supuestos.
  stop("por implementar")
}
```

**Control.** El 100% de las filas cierra. Además, recalcula a mano dos librerías desde el BAM (una buena y una de Zeng2018) y compáralas con la tabla. Si alguna no coincide, la tabla no describe los BAM que tienes.


# Parte B · Construir

# Paso 6. Lectores que comprueban lo que leen

> **En simple.** Escribes una función por cada tipo de fichero de entrada. Cada una lee, convierte las coordenadas al formato de R (1-based) y **comprueba** que lo leído tiene sentido; si algo no cuadra, se detiene con un error en vez de adivinar. Además mides dos cosas de YASMA que no están documentadas: desde qué número cuenta las posiciones y en qué orientación escribe la MAS.
>
> **Entra:** `loci.txt`, GFF, TE, `rfam.tblout`, tabla de librerías. **Sale:** la tabla maestra de loci.

**Regla: las conversiones de coordenadas y de nombres ocurren solo en los lectores.** Dentro del pipeline todo es 1-based con ambos extremos incluidos (como `GRanges`), con los nombres de cromosoma del FASTA contra el que alineaste.

| Lector | Entrada | Conversión | Comprobaciones mínimas |
| :-- | :-- | :-- | :-- |
| `leer_loci_yasma()` | `loci.txt` | `Locus` → `GRanges`, con la base medida en 6.2 | `Name` único; `width == Length` en el 100%; cromosomas ⊆ `seqinfo`; la MAS en su locus y `Reads` reproducido (6.2) |
| `leer_genes()` | `genes.gff3` | `makeTxDbFromGFF` | cromosomas ⊆ `seqinfo`; número de genes codificantes dentro de lo esperado |
| `leer_te()` | GFF / BED / `rmsk` | +1 al inicio si es BED o UCSC | todas las clases asignadas en `te_clases.tsv`; nombres traducidos |
| `leer_cmscan_tblout()` | `rfam.tblout` | `seq from/to` → inicio ≤ fin | 27 campos por línea; todos los tipos asignados (Paso 3) |
| `leer_librerias()` | `librerias_conteos.tsv` | — | la identidad del Paso 5 |
| `leer_referencia_johnson()` | xlsx | Paso 17 | Paso 17 |

## 6.1 Qué significa de verdad cada columna de `loci.txt` (YASMA v1.1.1)

Leído en el código de YASMA (`generics.py`, `assessClass`). Si usas otra versión, vuelve a mirarlo: **los nombres de las columnas engañan.**

| Columna | Qué es en realidad | Trampa |
| :-- | :-- | :-- |
| `Locus` | `cromosoma:inicio-fin`; `Length = fin − inicio` | el código sugiere 0-based semiabierto (cuenta reads con `fetch` de pysam, que es 0-based). **Mídelo** (6.2) |
| `Reads` | reads mapeados de las librerías de la anotación que **solapan** `[inicio, fin)` | incluye multimapeados colocados; un read que solapa dos loci cuenta en los dos |
| `UniqueReads` | **número de secuencias distintas** del locus | **no** son reads de mapeo único. Renómbrala al leer (`n_secuencias_distintas`) |
| `FracTop` | fracción en la hebra `+` de los reads cuyo **punto medio** cae en `[inicio, fin)` | **es otro conjunto de reads que `Reads`**: un read que roza el borde cuenta en `Reads` y puede no contar aquí. Lo mismo con `sizecall`. Los multimapeados la empujan a 0.5 en repeticiones invertidas (Paso 9) |
| `Strand` | `+` si `FracTop > 0.8`, `-` si `< 0.2`, si no `.` | |
| `MajorRNA` | la secuencia más abundante, **en alfabeto RNA (U) y en la orientación del read** | para buscarla en el genoma: U→T, y en hebra `-`, el reverso complementario |
| `MajorRNAReads` | lecturas de esa secuencia | |
| `Complexity` | secuencias distintas / largo del locus | no es secuencias distintas / reads |
| `skew` | `MajorRNAReads / Reads` | |
| `Gap` | distancia al locus anterior | |
| `sizecall` | clase(s) de tamaño dominante(s), p. ej. `21_22`; `N` = sin clase | YASMA no evalúa horquilla en loci sin hebra ni con `N` |

El `loci.gff3` que escribe YASMA usa **el mismo número de inicio** (salvo que lo sube a 1 si es 0). Si lo lees como GFF (1-based), cada locus sale con 1 nt de más en el extremo 5'. Lee `loci.txt`, o comprueba `width == Length` sobre lo que leas.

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

## 6.2 Dos mediciones deciden la convención

Son dos preguntas distintas y cada una necesita su propia medición. Buscar la MAS dentro del locus no sirve para saber la base del inicio: con cualquier margen, el nucleótido de diferencia queda adentro y las dos opciones dan lo mismo.

**Pregunta 1: ¿en qué orientación escribe YASMA la MAS?** (y de paso: ¿este FASTA es el que usó YASMA?)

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

**Pregunta 2: ¿`inicio` es 0-based o 1-based?** Un nucleótido no se ve buscando secuencias, pero sí contando reads. YASMA calcula `Reads` con `fetch(chrom, inicio, fin)` de pysam: reads mapeados, de las librerías de la anotación, que **solapan** el intervalo. Reprodúcelo con las dos convenciones y mira cuál da el mismo número:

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

**Control.**

- *Orientación:* en los loci en `-`, una hipótesis da casi el 100% y la otra casi nada; en los loci en `+`, las dos dan casi el 100%. Si no, el FASTA no es el que usó YASMA.
- *Base:* una convención reproduce `Reads` en el 100% de la muestra, y la otra falla justo en los loci con un read que termina en el nucleótido de diferencia. Si **las dos** dan el 100%, ningún read de la muestra toca un borde: agranda la muestra. Si **ninguna** llega, estás contando con otra regla (otras librerías, un filtro de más) o con otro BAM.
- Comprueba en un locus que `tagFilter` filtra de verdad, comparando con `readGAlignments()` y el filtro hecho en R. Guarda las dos tablas en `registro/`: son la prueba de la convención que usaste.

## 6.3 Leer el BAM

```r
param <- Rsamtools::ScanBamParam(
  which = loci_gr,                         # solo lo que solapa loci
  what  = c("qname", "flag", "seq"),
  tag   = c("RG"))                         # + la marca de único/multi que tengas
ga <- GenomicAlignments::readGAlignments(bam, param = param)
```

- Con `which`, un read que solapa dos loci viene **dos veces**. Está bien si es lo que quieres (YASMA cuenta así), pero entonces no sumes reads entre loci como si fueran disjuntos.
- **La secuencia de un read en hebra `-` viene en la orientación del genoma.** El nucleótido 5' del sRNA es el complemento de la **última** base. Arma un test con un read sintético en `-` y comprueba que te da el nt 5' correcto: es un error que no avisa y cambia la fracción de 5'U.
- **Único o multimapeado** depende de cómo alineaste: `yasma align` lo marca en cada read; con bowtie1 directo no hay etiqueta `NH`, y tienes que deducirlo (registros por `qname`, o una pasada con `-m 1`).
- Con miles de loci, lee por cromosoma (un `which` por cromosoma) para no cargar todo en memoria de una vez.
- **Para mirar loci a ojo** (lo piden varios controles), instala IGV: `brew install --cask igv`. Abre el genoma, el BAM (con su `.bai`) y los loci.

# Paso 7. QC de librerías

> **En simple.** Decides qué librerías son buenas. Una librería mala no solo aporta poco: **crea loci falsos** y deforma los perfiles de los verdaderos. Por eso este paso va antes de todo lo demás, y si sacas una librería, tienes que volver a correr YASMA sin ella.
>
> **Entra:** `librerias_conteos.tsv`, BAMs, hits de Rfam (Paso 3). **Sale:** `salidas/librerias_qc.tsv` con estado y motivo, y la lista de excluidas.

## 7.1 Va antes de anotar, y excluir obliga a volver a anotar

YASMA define los loci con los reads de **todas** las librerías de la anotación. Una librería mala que entró ya dejó su marca: loci que solo existen por ella, perfiles de tamaño deformados. Si la excluyes después, **vuelve a correr la anotación sin ella**. Además cambia la replicación (Paso 14): si sacas el único otro estudio de un organismo, ningún locus de ese organismo puede quedar replicado.

## 7.2 Tres capas de métricas

| Capa | Métrica | Definición | Para qué |
| :-- | :-- | :-- | :-- |
| 1 · cantidad | `n_colocados` | `n_unico + n_multi_colocado` | profundidad efectiva: lo que de verdad entra a la anotación |
| 2 · composición | `f_sin_alinear` | `n_sin_alinear / n_entrada` | reads que no son de este genoma |
| | `f_multi` | `(n_multi_colocado + n_suprimido) / n_entrada` | reads de secuencias repetidas |
| | `f_suprimido` | `n_suprimido / n_entrada` | reads con más copias que el tope |
| 3 · calidad de lo alineado | `f_20_24` | colocados de 20-24 nt / colocados de 15-50 | el pico de sRNA |
| | `f_rrna`, `f_trna` | colocados que solapan hits `rRNA` / `tRNA` de Rfam | degradación |
| | `f_5U` | 5'U entre los colocados de 20-24 nt | carga en AGO |
| | `complejidad` | secuencias distintas / reads colocados | librería dominada por pocas secuencias |

La capa 1 es absoluta; las capas 2 y 3 son proporciones. Compara cada librería con las de **su mismo estudio** (mediana y MAD) **y** con las de otros estudios del mismo organismo: un estudio entero puede ser malo, y la comparación dentro del estudio no lo ve.

**[D6] Umbrales** (bloque `qc:` de `config.yaml`). Absolutos donde el número tiene sentido por sí mismo (la profundidad mínima para que un locus pueda llegar a `min_reads`); relativos al estudio y al organismo para las proporciones, que dependen del tejido y del kit. Cada umbral lleva su motivo escrito y, para cada caso conocido, su margen (7.4).

## 7.3 "Sin alinear" y "multimapeo" son dos problemas distintos

| | Mucho sin alinear | Mucho multimapeo |
| :-- | :-- | :-- |
| Qué significa | los reads **no son de este genoma**, o no en esta forma | los reads **sí** son de este genoma, pero de secuencias repetidas |
| Causas típicas | RNA del huésped (*in planta*, co-cultivo), contaminación, adaptador mal recortado (kits con bases aleatorias en las puntas, dímeros), ensamblado equivocado | rRNA (RNA degradado), tRNA (tRF), TE (siRNA de TE: biología, frecuente en mutantes de RNAi) |
| Efecto en la anotación | **no entra**: solo baja la profundidad | **sí entra** (lo colocado): puede crear loci falsos o deformar perfiles |
| Cómo se diagnostica | una muestra de reads sin alinear → colapsar → las 50 más abundantes; distribución de largos; prefijos de adaptador; alinear la muestra contra el genoma del huésped | de los multimapeados, qué fracción cae en rRNA/tRNA (Paso 3) y en TE (Paso 4); largos de esos reads |
| Cuándo la librería sirve igual | si lo que **sí** alinea tiene buena capa 3 y la profundidad alcanza | casi nunca si es rRNA; si es TE, depende de la pregunta |

La consecuencia práctica: **una librería con mucho multimapeo es más peligrosa que una con mucho sin alinear**, porque lo multimapeado colocado sí produce loci.

## 7.4 Tus casos conocidos son el banco de pruebas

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

Los tests se corren desde la consola de RStudio con `testthat::test_dir("tests/testthat")`, o con **Cmd+Shift+T** si el proyecto está configurado como paquete.

**Esto no es calibración, es regresión.** Si eliges los umbrales mirando estos 18 casos y después los usas como prueba, la prueba es circular. Escribe el motivo de cada umbral (una referencia, la distribución de todas tus librerías) y reporta el **margen**: para cada caso, a qué distancia queda del umbral que lo decide. Un caso que pasa por 0.3 puntos no está resuelto, está en la frontera.

## 7.5 Xia2020: ¿librería mala u organismo con mucho RNA ajeno? [D7]

1. Lee los metadatos del estudio (BioSample, paper): ¿es tejido infectado? ¿qué huésped?
2. Toma 50 000 reads sin alinear de cada corrida y alinéalos contra el genoma del huésped con los mismos parámetros. Escribe antes el resultado que esperarías si fuera *in planta* (la mayoría alinea al huésped).
3. Mira la capa 3 de lo que **sí** alineó al hongo: ¿pico en 20-24? ¿fracción de rRNA comparable a la de las librerías buenas del mismo organismo?
4. Decide y registra en `config/decisiones_librerias.tsv`: `run`, `estado_final`, `motivo`, `evidencia` (ruta al fichero con la medición), `fecha`.

Regla de diseño: **la función de QC nunca se pisa a sí misma.** Calcula su estado automático; la decisión manual va en otra columna; el estado final es el manual si existe, y los dos quedan en la salida.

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

# Paso 8. Perfil de reads por locus

> **En simple.** Para cada locus, cuentas sus reads desde el BAM y los clasificas por largo, hebra, primer nucleótido, si son únicos o multimapeados y de qué librería vienen. Esa tabla alimenta casi todos los pasos siguientes. El control es que tu conteo coincida con el de YASMA.
>
> **Entra:** loci (Paso 6), BAM, librerías que pasaron el QC. **Sale:** dos tablas largas, `perfil` y `lecturas`.

| Tabla | Una fila por | Columnas |
| :-- | :-- | :-- |
| `perfil` | locus × largo × hebra × nt 5' × único × librería | `locus_id, largo, hebra, nt5, unico, lib, n` |
| `lecturas` | locus × posición exacta del read | `locus_id, start, end, hebra, n` (reads agrupados por coordenada) |

`perfil` alimenta hebra, tamaño y la capa 3 del QC; `lecturas` alimenta la búsqueda de la hebra estrella (Paso 11).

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
  # 5. Cuenta con dplyr::count() a los dos niveles de la tabla de arriba.
  stop("por implementar")
}
```

**Control.** Para cada locus, la suma de `n` en `perfil` (con las librerías de la anotación) tiene que ser igual a `Reads` de `loci.txt`. Si difiere, no estás mirando lo que YASMA miró: otro BAM, otras librerías o un filtro de más. Es la comprobación que atrapa un BAM equivocado antes de que contamine todo lo que sigue.

# Paso 9. Hebra y tamaño

> **En simple.** Dos criterios simples: ¿los reads del locus vienen casi todos de una hebra?, y ¿tienen el tamaño típico de un sRNA (20-24 nt)? El detalle importante es que las horquillas más perfectas pueden parecer "sin hebra" por culpa de los reads multimapeados, así que calculas la hebra de dos maneras.

## 9.1 Hebra [D8]

`FracTop` de YASMA usa **todos** los reads. En una repetición invertida casi perfecta (el precursor de una horquilla larga, p. ej.), un read del brazo 5' es idéntico al reverso complementario del brazo 3': alinea en las dos hebras, se reparte por mitades y `FracTop` cae cerca de 0.5. El locus sale sin hebra, y YASMA no evalúa horquilla en loci sin hebra. O sea: **justo las horquillas más perfectas pueden quedar sin evaluar.**

Calcula dos valores: `frac_top_todos` y `frac_top_unicos` (solo reads de mapeo único).

- Para comparar `frac_top_todos` con `FracTop`, usa la regla de YASMA (6.1): solo los reads cuyo punto medio, `start − 1 + floor(qwidth / 2)` en 0-based, cae en `[inicio, fin)`. Con la regla de solape vas a ver diferencias en los loci con reads en los bordes, y no son un bug tuyo.
- Con pocos reads únicos la estimación es ruidosa: exige un mínimo de reads únicos para usarla y, si no se alcanza, pon `NA` con motivo.

## 9.2 Tamaño [D9]

`f_20_24` = reads de 20-24 nt / reads de 15-50 nt del locus. Pon el denominador en el nombre de la columna. Lo que significa depende del reino:

| Reino | Clases esperables | Consecuencia para el filtro 20-24 |
| :-- | :-- | :-- |
| Hongos | milRNA ~20-22 nt (varía por especie y por Dicer) | discrimina bien |
| Plantas | miRNA 21 (y 22); siRNA heterocromático **24** | un grupo de siRNA de 24 nt pasa el filtro de tamaño: lo tiene que separar la horquilla |
| Animales | miRNA ~22; piRNA 24-32 | los piRNA quedan a medias en la ventana |

```r
evaluar_hebra_tamano <- function(perfil, cfg) {
  # Por locus: frac_top_todos, frac_top_unicos, n_unicos, f_20_24,
  # largo modal. Luego hebra_valor / hebra_ok / hebra_motivo y
  # tamano_valor / tamano_ok / tamano_motivo según cfg.
  stop("por implementar")
}
```

**Control.** `frac_top_todos`, calculado con la regla del punto medio, coincide con `FracTop` (redondeado a 3 decimales) en el 100% de los loci. Cuenta cuántos loci pasan de "sin hebra" a "con hebra" al usar solo únicos, y mira 5 a mano en IGV: tienen que verse como horquillas, no como ruido.

# Paso 10. Ventanas y plegado

> **En simple.** Para saber si la MAS sale de una horquilla, recortas del genoma un trozo alrededor de ella (una "ventana"), suponiendo que la MAS está en un brazo o en el otro, y con varios largos. Cada ventana se pliega con RNAfold, que devuelve la estructura más estable.
>
> **Entra:** loci con hebra, su MAS y su posición. **Sale:** `ventanas` (una fila por ventana) y `pliegues` (estructura y MFE).

## 10.1 Ventanas ancladas en la MAS, no en el locus

Pliega alrededor de la MAS, no el locus entero. Así el largo del locus **no influye en el plegado**, y no haber puesto un largo máximo a los loci no cambia este paso. Por cada MAS, dos orientaciones:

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

Lo que ganas y lo que pierdes: ventanas más largas recuperan precursores largos de plantas, pero aumentan la probabilidad de que la MAS se aparee con otra cosa y, al probar más ventanas, la de encontrar *alguna* horquilla válida por azar. Esa tasa se mide en el Paso 20 con secuencias barajadas; no la adivines.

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

**El test que no puede faltar:** un locus en hebra `-` pegado al final de un cromosoma, donde la ventana queda recortada. Comprueba que `substr(secuencia_ventana, m1, m2)` es exactamente la MAS. Con la MAS centrada, un desplazamiento mal calculado da lo mismo por simetría, y el test pasa con el bug adentro.

## 10.2 RNAfold

Escribes las ventanas a un FASTA y lo pliegas en la Terminal:

```bash
RNAfold --noPS --jobs=4 < ventanas.fa > pliegues.txt     # --noLP según [D11]
```

- `--noPS`: sin esto, RNAfold escribe un dibujo `.ps` por cada secuencia en la carpeta actual (miles de ficheros).
- `--jobs`: cuántas secuencias a la vez; pon tus núcleos de rendimiento (0.1).
- La salida, por ventana: `>id`, la secuencia (en U) y `estructura ( mfe)`. Léela con una regex anclada sobre la tercera línea: `^([().]+)\s+\(\s*(-?[0-9.]+)\)$`.
- **[D11]** `--noLP` prohíbe pares aislados. Da estructuras más limpias y conservadoras, pero puede que el paper no la haya usado. Si no sabes qué usó, prueba las dos sobre los 18 loci de *Fusarium* y quédate con la que reproduce mejor su veredicto de horquilla. Los otros 27 quedan para medir la concordancia sin haberlos usado para decidir (19.1).
- Desde R, con la ruta del `config.yaml`:

```r
processx::run(cfg$rutas$rnafold, c("--noPS", "--jobs=4"),
              stdin = "ventanas.fa", stdout = "pliegues.txt",
              error_on_status = TRUE)
```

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

# Paso 11. Del plegado al veredicto de horquilla

> **En simple.** Lees la estructura que dio RNAfold y miras qué le pasa a la MAS: ¿se aparea con un solo brazo opuesto (un dúplex limpio)?, ¿se pliega sobre sí misma?, ¿quedan demasiadas bases sueltas? Con eso decides si la horquilla es válida, y si no, por qué. Después combinas todo en "confirmado por sRNA-seq".
>
> **Entra:** `ventanas` + `pliegues` + `lecturas`. **Sale:** por ventana, el dúplex y su veredicto; por locus, `horquilla_valida`, `modo_falla` y `confirmado`.

## 11.1 Los tres modos de falla del paper, en términos medibles [paper]

| Modo (Johnson) | Qué quiere decir | Qué se mide |
| :-- | :-- | :-- |
| *no valid hairpin recovered* | en ninguna ventana la MAS forma un dúplex con un único brazo opuesto | `frac_mas_apareada` bajo el mínimo, o sin pares |
| *secondary structure in duplex* | la MAS (o su estrella) se aparea consigo misma o con una tercera región | `autoapareo`, `lados_mixtos`, `estrella_comprometida` |
| *> 20 mismatches* | hay dúplex, pero con **más de 20 bases sin aparear en la región del dúplex** | `n_sin_aparear` |

## 11.2 Del dot-bracket a la tabla de pares

Con la estructura `s` de largo `L`, armas un vector `pt` donde `pt[i] = j` si la base `i` se aparea con la `j`, y `0` si no. Se arma con una pila: cada `(` apila su posición `i`; cada `)` en la posición `j` desapila `i` y fija `pt[i] = j`, `pt[j] = i`. La estructura de RNAfold no tiene pseudonudos, así que una pila basta. Al final la pila tiene que quedar vacía: si no, la estructura está mal leída.

## 11.3 Evaluar el dúplex en una ventana

Con la MAS en `[m1, m2]` (posiciones dentro de la ventana):

1. `apareadas` = posiciones de la MAS con `pt > 0`; `socios` = sus `pt`.
2. `frac_mas_apareada = length(apareadas) / (m2 − m1 + 1)`.
3. `autoapareo`: algún socio cae dentro de `[m1, m2]` (la MAS forma su propia horquilla).
4. Lado: todos los socios `> m2` → MAS en el brazo 5'; todos `< m1` → brazo 3'; mezclados → `lados_mixtos` (la MAS cruza dos hélices).
5. Estrella: `[s1, s2] = [min(socios), max(socios)]`.
6. `estrella_comprometida`: alguna posición de `[s1, s2]` se aparea con algo fuera de `[m1, m2]`.
7. `n_sin_aparear` = posiciones con `pt == 0` en `[m1, m2] ∪ [s1, s2]`.

**[D12] Tres detalles que cambian el resultado:**

- **Un mínimo de apareamiento.** El criterio "≤ 20 sin aparear", solo, acepta una MAS de 21 nt con 2 bases apareadas: tendría ~19 sin aparear y pasaría. Hace falta un mínimo de `frac_mas_apareada` para decir que hay dúplex; si no se alcanza, el modo es *no valid hairpin*.
- **Qué región cuenta.** MAS + estrella (como arriba), o además los 2 nt que sobresalen en 3' de cada lado. Con 20 de umbral la diferencia es chica, pero en la frontera decide.
- **Qué modo se informa si hay dos.** Una ventana puede tener estructura en el dúplex **y** más de 20 sin aparear. El xlsx de Johnson trae el valor de cada criterio: mira qué modo asignó a los loci que fallan y ordena tu precedencia para reproducirlo.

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

## 11.4 Tests con estructuras armadas a mano

Escríbelos **antes** de `evaluar_duplex()`. Posiciones 1-based.

| Caso | Estructura (ventana de 30 nt) | MAS | Esperado |
| :-- | :-- | :-- | :-- |
| horquilla perfecta, brazo 5' | `..((((((((((....))))))))))....` | 3-12 | `valida`, brazo 5p, estrella 17-26, 0 sin aparear |
| horquilla perfecta, brazo 3' | `....((((((((((....))))))))))..` | 19-28 | `valida`, brazo 3p, estrella 5-14 |
| MAS sin aparear | `..............................` | 3-12 | `sin_horquilla` |
| MAS que se pliega sola | `((((....))))..................` | 1-12 | `estructura_en_duplex` (autoapareo) |
| MAS que cruza dos hélices | `((((...))))((((...))))........` | 8-15 | `estructura_en_duplex` (lados mixtos) |

Y dos que tienes que construir con largo real (MAS de 21 nt): uno con exactamente 20 bases sin aparear en la región (pasa) y otro con 21 (no pasa). **La frontera es lo que suele estar mal** (`>` contra `>=`), y ningún caso lejos del umbral lo detecta.

Después **rompe la función a propósito** (cambia `>` por `>=`, invierte el lado, olvida la estrella comprometida) y comprueba que algún test falla con cada cambio. Un test que no falla cuando rompes lo que cubre no prueba nada.

## 11.5 Hebra estrella con reads [D13]

Con `lecturas` (Paso 8): cuenta los reads en la hebra del locus cuyo extremo 5' cae a ±2 nt del 5' esperado de la estrella. `n_estrella` es la evidencia de que Dicer cortó un dúplex, que es lo que separa una horquilla procesada de un RNA que solo pliega bien. Si `confirmado` exige estrella (`exigir_estrella`), los loci poco expresados van a quedar afuera por falta de profundidad, no por biología: registra `n_estrella` aunque no lo exijas.

## 11.6 "Confirmado por sRNA-seq"

`confirmado` es la combinación que decides en [D13]: `reads ≥ min_reads` y `hebra_ok` y `tamano_ok` y `horquilla_valida` (y `n_estrella ≥ 1` si lo exiges). Es el criterio cuya falla manda al locus a T4, así que su definición pesa en todos los tiers. **Confírmala con el xlsx**: para los loci de referencia que Johnson marca como no confirmados, ¿qué criterio fallaba?

Si además quieres una anotación "tipo miRNA" (más estricta: pocos desapareos en el dúplex, 2 nt sobresalientes, estrella observada, como los criterios de plantas que usa YASMA en `hairpin.py`), guárdala en columnas propias. No entra en los tiers de tu definición.


# Paso 12. Contexto genómico

> **En simple.** Para cada locus decides en qué parte del genoma está: dentro de un CDS, en una UTR, en un intrón, cerca de un gen o lejos de todo (intergénico). Un locus T1 tiene que ser intergénico, así que esta clasificación pesa mucho, y depende de decisiones tuyas como "¿a cuántos nt de un gen deja de estar cerca?".
>
> **Entra:** loci, `TxDb` (Paso 2), hits de Rfam clasificados (Paso 3). **Sale:** `contexto_clase`, `contexto_gen`, `contexto_distancia`, `contexto_hebra`, y los dos `_ok` que usan los tiers: `intergenico_ok` (para T1) y `sin_cds_ok`.

## 12.1 Clases, con precedencia

Un locus puede tocar varias cosas a la vez (el CDS de una isoforma y el intrón de otra). Gana la primera de esta lista, que va de lo más excluyente a lo menos:

| # | Clase | Regla |
| :-- | :-- | :-- |
| 1 | `CDS` | solapa algún CDS de algún transcrito codificante |
| 2 | `UTR` | solapa una UTR (5' o 3'), sin CDS |
| 3 | `exon_nc` | solapa un exón de un gen no codificante anotado (lncRNA, etc.) |
| 4 | `intron` | dentro de un transcrito, sin tocar exones |
| 5 | `cerca_gen` | no solapa, y está a ≤ `d` nt de un gen; distingue `aguas_arriba` / `aguas_abajo` según la hebra del gen |
| 6 | `intergenico` | a más de `d` nt de cualquier gen |

Además, `contexto_hebra`: `sentido`, `antisentido` o `sin_hebra`, respecto del gen que decidió la clase.

**[autor]**: intergénico = a más de **1000 nt** del rasgo más cercano, contando como rasgos los mRNA del GFF **y** los rRNA, tRNA y espliceosomales de Rfam; `cerca` si está a ≤ 1000; con `bedtools closest -D b -t all`. En esa versión no separa intrón de exón (el código está comentado). O sea: para el grupo, un locus a 500 nt de un tRNA no es intergénico.

## 12.2 Decisiones [D14]

- **`d`, la distancia intergénica.** Cero es la lectura literal de "intergénico"; 1000 es la del autor. Si las UTR no están anotadas (lo mediste en 2.3), un `d` chico clasifica como intergénicos loci que están en 3'UTR reales. **Recomendación:** 1000 en hongos, por coherencia con el grupo y porque sus genes suelen no traer UTR; declara `d` y muestra cuánto cambia con otros valores (Paso 19).
- **Qué intervalo se clasifica**: el locus de YASMA entero, el precursor (si hay horquilla válida) o la MAS. Un locus largo que roza un gen en un extremo, con la horquilla a 2 kb, sale `CDS` si usas el locus entero. Como no pusiste un largo máximo a los loci, esto pesa más. **Recomendación:** precursor si hay horquilla válida, MAS si no; y guarda también la clase del locus entero.
- **Antisentido**: ¿un locus en el intrón de un gen, en la hebra opuesta, es "intrónico"? Para tu T2 importa (puede solapar un gen si no es CDS). Decide y declara.
- **Qué genes cuentan**: codificantes siempre; ¿pseudogenes?, ¿genes de TE (`transposable_element_gene` de Arabidopsis)?, ¿lncRNA?

## 12.3 Cómo, en GenomicRanges

```r
# R/contexto.R
contexto_genomico <- function(intervalos, txdb, rfam_estruct, d) {
  # intervalos: GRanges con locus_id en mcols (el intervalo elegido en [D14]).
  # 1. Piezas del modelo de genes (una vez por organismo, guárdalas):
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
  #    precede()/follow() dan aguas arriba/abajo respecto de la hebra del gen.
  # 4. Vuelve a la tabla por locus_id (nunca por posición).
  stop("por implementar")
}
```

Dos trampas de GenomicRanges que no avisan:

- **`distance()` y `distanceToNearest()` dan 0 también para rangos que solo se tocan**, no solo para los que se solapan. "Distancia 0" no es "solapa": el solape lo decide `findOverlaps()`, siempre antes.
- **`findOverlaps()` respeta la hebra por defecto.** Un locus en `+` no solapa un gen en `-`, y uno en `*` solapa con los dos. Para contexto casi siempre quieres `ignore.strand = TRUE` y la relación de hebra aparte.

**Control.** Tests con rangos inventados: uno por clase, uno justo en el límite de `d` (a `d` y a `d + 1`), uno pegado a un gen sin solaparlo, uno en el intrón de una isoforma y el CDS de otra (tiene que salir `CDS`). Con datos reales: **`cci-milR-24` y `cci-milR-34` tienen que salir `intron`**, como en Johnson. Si salen otra cosa, mira primero si tu anotación de *Coprinopsis* es la misma versión que la del paper.

# Paso 13. Exclusiones

> **En simple.** Marcas los loci que no pueden ser sRNA nuevos de horquilla: los que caen en un transposón, en un CDS, en un RNA estructural de Rfam, o que no quedaron confirmados en el Paso 11. Cada motivo se evalúa por separado y se guardan **todos**, no solo el primero que aplica.
>
> **Entra:** loci, TE (Paso 4), CDS (Paso 12), Rfam (Paso 3), `confirmado` (Paso 11). **Sale:** `excl_te`, `excl_cds`, `excl_rfam`, `excl_no_confirmado`, cada uno con `_valor` y `_motivo`, y `exclusiones` = la lista de **todos** los motivos.

## 13.1 Qué se mide

| Exclusión | `_valor` | `_ok` (= no excluido) |
| :-- | :-- | :-- |
| TE | fracción del intervalo cubierta por TE (clases de `te_clases.tsv`) | `< min_frac_solape_te` |
| CDS | nt del intervalo dentro de un CDS | `== 0` |
| Rfam | categoría y familia del hit con más solape, entre las categorías que excluyen | sin solape |
| no confirmado | qué falló del Paso 11.6 | `confirmado` |

**[D15]** Las mismas preguntas del contexto, con más peso:

- **Qué intervalo.** Locus entero, precursor o MAS. El locus entero excluye por algo que puede estar lejos de la horquilla; la MAS sola deja pasar una horquilla que sale de un TE si la MAS cae justo fuera del trozo anotado. Calcula los tres, decide cuál define el tier y muestra cuánto cambia (Paso 19).
- **Umbral de solape con TE.** Cualquier nt, o una fracción. **[autor]** usa una fracción mínima de 0.1 (`bedtools intersect -f 0.1`) en una parte de su código.
- **CDS en la hebra opuesta**: ¿excluye? Un siRNA antisentido a un CDS es biología distinta de un fragmento de mRNA, pero tu definición no los separa.

## 13.2 Todos los motivos, no el primero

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

**Control.** Una tabla de conteos por motivo **y por combinación** de motivos (p. ej. TE y Rfam a la vez: los SINE derivados de tRNA y 7SL en animales). Mira 10 loci al azar de cada motivo en IGV: tienen que verse como lo que dice el motivo.

# Paso 14. Replicación

> **En simple.** Un locus es más creíble si aparece también en **otro estudio** independiente del mismo organismo. Aquí cruzas los loci anotados por separado en cada estudio, exiges que además coincidan en hebra y tamaño, y mides cuántas coincidencias esperarías por puro azar.
>
> **Entra:** loci anotados **por separado en cada estudio** (BioProject) del organismo, solo con las librerías que pasaron el QC. **Sale:** `replicado_valor` (cuántos otros estudios tienen un locus compatible), `replicado_ok`, y la probabilidad de que eso pase por azar.

## 14.1 Qué es "replicado" [D16]

Tres maneras, de más simple a más rigurosa:

1. **Solape entre estudios.** El locus del estudio A solapa un locus del estudio B. Simple, pero depende de que B haya anotado el locus (un B poco profundo no lo anota).
2. **Solape con condiciones de contenido** [autor]: además del solape, **hebra compatible** (misma hebra dominante, o alguno de los dos casi balanceado: `|FracTop − 0.5| ≤ 0.10`) y **tamaño compatible** (comparten al menos una clase del `sizecall`, o difieren en 1 nt). Hay también una condición opcional por la divergencia de Jensen-Shannon entre perfiles de tamaño (≤ 0.25), apagada por defecto. Los loci que se fusionan forman un *metalocus*; `k` = número de estudios distintos en él.
3. **Más allá del azar** [autor]: una permutación que mueve los loci de cada estudio a posiciones al azar **dentro del mismo cromosoma**, conservando cuántos son, su largo y su contenido, repite la fusión con las mismas condiciones y, con 1000 permutaciones, estima cuántos metaloci con `k` estudios aparecerían por azar. De ahí sale un FDR por `k`.

**Recomendación:** la 2 para decidir `replicado_ok` (`k ≥ 2`), y la 3 como control de que tu replicación no es solape casual. En un genoma de hongo compacto, con miles de loci por estudio y loci largos, el azar no es despreciable.

## 14.2 La cuenta rápida, y por qué la del autor se queda corta

Para un locus de ancho `w`, la probabilidad de que el estudio `s` tenga **por azar** un locus que lo solape es aproximadamente:

```text
p_s ≈ min(1, (C_s + n_s · (w − 1)) / G)
```

con `C_s` = nt cubiertos por los `n_s` loci de `s` (después de `reduce()`) y `G` = largo del genoma (mejor: la parte donde se puede alinear). Cada locus de `s` "atrapa" a los intervalos de ancho `w` que empiezan en sus `l + w − 1` posiciones. Con los `p_s` de los otros estudios, el número `K` de estudios que coinciden sigue una distribución Poisson-binomial, y la probabilidad de ver `k` o más es `1 − poibin::ppoibin(k − 1, p)`.

El script del autor (`05-replication_test.py`) usa `(C_s + w) / G`: suma `w` una sola vez, no una por locus. Con 1000 loci de 100 nt en un genoma de 1 Mb (10% cubierto) y `w = 100`, eso da ~10% de probabilidad de solape casual cuando la cuenta correcta da ~20%: **subestima el azar a la mitad** y hace parecer significativa una replicación que no lo es. La permutación no tiene este problema porque no usa fórmula; por eso es la que decide, y la cuenta rápida solo sirve como control de orden de magnitud.

Un detalle más de la permutación: barajar en todo el cromosoma supone que un locus puede caer en cualquier parte. Los loci se concentran (regiones ricas en TE, genes muy expresados), así que la permutación global **subestima** la coincidencia casual. **[autor]** tiene una opción para barajar dentro de una ventana alrededor de la posición original; es más conservadora. Decide cuál y decláralo.

## 14.3 Que no replique no quiere decir que no exista

Un locus poco expresado puede "no replicar" porque el otro estudio es poco profundo. Antes de poner `FALSE`, mide **cuántos reads tiene el otro estudio en esa región** (aunque no haya anotado un locus): si no tiene ninguno y su profundidad total es baja, el valor honesto es `NA` ("no evaluable"), no `FALSE`. Esto cambia tiers, y el Paso 16 maneja los `NA` sin esconderlos.

No exijas que la MAS sea la misma en los dos estudios: el brazo dominante de una horquilla puede cambiar entre tejidos o condiciones. Si quieres una versión por secuencia, ánclala en el 5' de la MAS y admite holgura en el 3'.

```r
# R/replicacion.R
fusionar_metaloci <- function(loci_por_estudio, cfg_rep) {
  # 1. Junta los loci de todos los estudios del organismo en un GRanges con
  #    columnas estudio, frac_top, sizecall, locus_id.
  # 2. Ordena por cromosoma e inicio; recorre armando grupos: un locus entra a un
  #    grupo si solapa su rango Y pasa las condiciones contra el miembro de más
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

> **En tu Mac.** 1000 permutaciones pueden tardar. `parallel::mclapply(1:B, ..., mc.cores = <núcleos de rendimiento>)` las reparte entre núcleos y funciona en macOS (no en Windows). Fija la semilla con `RNGkind("L'Ecuyer-CMRG"); set.seed(semilla)` para que cada núcleo tenga su propia secuencia reproducible.

**Control.** Observado contra esperado por azar, por organismo y por `k`. Si con `k = 2` el observado no supera claramente al esperado, tu criterio de replicación está midiendo solape casual. Y la interacción con el QC: si excluiste Lau2020, ¿cuántos estudios de *Coprinopsis* quedan? Si queda uno, **ningún** locus de *Coprinopsis* puede salir replicado, y eso tiene que ser coherente con lo que el xlsx dice de sus 10 loci.

# Paso 15. Conservación

> **En simple.** Buscas la secuencia del precursor de cada horquilla válida en los genomas de especies cercanas. Si aparece con suficiente parecido, el locus está "conservado". Lo difícil es elegir bien contra qué genomas buscar.
>
> **Entra:** precursores de las horquillas válidas, genomas de especies afines. **Sale:** `conservado_valor` (en cuántos genomas ajenos hay un hit que pasa), `conservado_ok` y la tabla de hits.

## 15.1 Lo que hizo el paper [paper]

Enlazó horquillas conservadas con **nhmmer**, con un umbral de **> 0.4 bits por par de bases**. "Horquillas enlazadas" sugiere que comparó loci anotados con datos de sRNA en varias especies, no solo secuencia contra genomas. Con lo que tienes (genomas, no sRNA de las otras especies) mides **conservación de secuencia del precursor**, que es un criterio más débil. Decláralo así.

## 15.2 Qué genomas [D17]

La conservación depende enteramente de contra qué buscas. Las otras especies de tu panel están en otros reinos o filos: contra ellas no se conserva nada, y eso no informa. Necesitas genomas **cercanos**: otras *Fusarium* para *F. graminearum*; *Botrytis* y otras Sclerotiniaceae para *Sclerotinia*; otros Agaricales para *Coprinopsis*; otras Brassicaceae, otras *Prunus* y otros musgos para las plantas.

- Elige con un criterio uniforme (p. ej., mismo género y misma familia, o un rango de tiempo de divergencia) y decláralo: "conservado" contra genomas a 10 millones de años no es lo mismo que contra genomas a 200.
- **Para validar contra Johnson, incluye las especies que usó el paper** para tus tres hongos (están entre sus 41 especies; el xlsx o el material suplementario las listan). Si buscas contra otras, una diferencia en conservación no dice nada de tu código.
- Fija cada genoma con accession y sha256, igual que los tuyos (Paso 2).

## 15.3 Correr nhmmer

```bash
caffeinate -i nhmmer --cpu "$N" --noali --tblout cons_fusgra_vs_fuspse.tbl -o /dev/null \
  precursores_fusgra.fa genoma_fuspse.fa
```

Un `.tbl` por par (organismo, genoma afín). `$N` son tus núcleos de rendimiento (Paso 3.3). El `tblout` de nhmmer trae 15 campos y una descripción libre: `target name`, `accession`, `query name`, `accession`, `hmmfrom`, `hmm to`, `alifrom`, `ali to`, `envfrom`, `env to`, `sq len`, `strand`, `E-value`, `score`, `bias`. En hebra `-`, `alifrom > ali to`.

## 15.4 Bits por par de bases, y por qué no basta solo

`bits_por_bp = score / largo_alineado`. Dos decisiones:

- **Qué largo**: sobre el genoma buscado (`|ali to − alifrom| + 1`) o sobre el precursor (`hmm to − hmmfrom + 1`). Son casi iguales salvo con inserciones o deleciones largas; elige uno y decláralo.
- **Un mínimo de largo o de cobertura del precursor.** Dividir por el largo hace que un hit corto pase con poco: 20 nt con 8 bits son 0.4 bits/bp. Exige, además, que el hit cubra una fracción del precursor (p. ej. ≥ 50%) o un largo mínimo.

Y una tercera: **el propio genoma no cuenta**. Si buscas en el genoma del mismo organismo, el hit consigo mismo (y los parálogos) no es conservación entre especies. `min_genomas_ajenos = 1` equivale a "≥ 2 genomas contando el propio". Tu definición de T1 dice "≥ 2 genomas" y es ambigua en esto: los cinco T1 de Johnson en el xlsx te dicen cuál es la lectura correcta (Paso 16.3).

```r
# R/conservacion.R
leer_nhmmer_tblout <- function(ruta) {
  # Igual que el de cmscan: 15 tokens + descripción libre; nunca read.table.
  stop("por implementar")
}

evaluar_conservacion <- function(hits, precursores, cfg_cons) {
  # 1. bits_por_bp y cobertura del precursor por hit.
  # 2. pasa = bits_por_bp > min_bits_por_bp & cobertura >= ... & largo >= ...
  # 3. Por locus: genomas ajenos distintos con algún hit que pasa.
  # 4. conservado_ok = n >= min_genomas_ajenos; sin precursor (sin horquilla
  #    válida) -> NA con motivo, no FALSE.
  stop("por implementar")
}
```

**Control.** *Negativo:* baraja cada precursor conservando la frecuencia de pares de nucleótidos (`esl-shuffle -d precursores.fa > barajados.fa`) y corre lo mismo. La fracción de barajados que "se conservan" es tu tasa de falsos positivos con esos umbrales: tiene que ser ~0. *Positivo:* los loci que Johnson da por conservados tienen que salir conservados con sus especies.

# Paso 16. El tier: una función pura

> **En simple.** El tier se calcula con una función que **solo** combina las columnas `_ok` de los pasos anteriores: no lee ficheros ni umbrales. Antes de usarla con tus datos, la pruebas con los valores del propio paper: si no reproduce sus 45 tiers, el problema está en cómo escribiste la definición, no en tus mediciones.
>
> **Entra:** las columnas `_ok`. **Sale:** `tier_opt`, `tier_pes`, `tier`.

## 16.1 Tu definición, escrita como lógica

```text
excluido = excl_te ∨ excl_cds ∨ excl_rfam ∨ ¬confirmado
T4 = excluido
T1 = ¬excluido ∧ replicado ∧ intergenico ∧ conservado
T2 = ¬excluido ∧ ¬T1 ∧ (2 de 3)            ← ambiguo: ver 16.2
T3 = ¬excluido ∧ ¬T1 ∧ ¬T2
```

(`∨` = o, `∧` = y, `¬` = no.)

## 16.2 "2 de 3" admite dos lecturas que dan resultados distintos

Tu T2 dice "2 de 3 (puede solapar un gen codificante si no toca CDS)". Pero **solapar un CDS ya es una exclusión** (T4). Entonces, entre los loci no excluidos, "no toca CDS" es siempre verdadero, y la frase admite dos lecturas:

| Lectura | T2 | Qué pasa con un locus intrónico |
| :-- | :-- | :-- |
| **A** (estricta) | ≥ 2 de {replicado, intergénico, conservado} | no es intergénico, así que necesita **replicado y conservado** |
| **B** (laxa) | ≥ 2 de {replicado, conservado, sin CDS}, o sea **replicado o conservado** | le basta uno de los dos |

En A, la frase del gen sin CDS solo aclara que un locus dentro de un gen no va a T4. En B, el tercer criterio deja de discriminar. Los dos loci intrónicos de *Coprinopsis* que Johnson pone en T2 (`cci-milR-24`, `cci-milR-34`) separan las lecturas: con A tienen que estar replicados **y** conservados en el xlsx; con B alcanza uno.

## 16.3 Cómo saber cuál es: probar la lógica sola [D18]

**Antes de comparar tus mediciones con el paper, comprueba tu función de tier con las mediciones del paper.** Toma los valores de cada criterio que trae el xlsx para los 45 loci, pásalos por `asignar_tier()` con la lectura A y con la B, y compara con el tier del paper. La lectura correcta da 45 de 45, y esa es la que va en `tier: lectura` del `config.yaml`. Si ninguna da 45, tu definición no es la del paper, y hay que releer sus Métodos antes de seguir: cualquier comparación posterior mezclaría un error de lógica con uno de medición.

Esto mismo resuelve las otras ambigüedades: si "≥ 2 genomas" cuenta el propio (mira el valor de conservación de los cinco T1), y si "confirmado" exige estrella (mira los no confirmados).

## 16.4 La función, y los `NA`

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

Cómo se comporta `NA` en R: `NA & FALSE` es `FALSE`, pero `NA & TRUE` es `NA`. O sea, un `NA` a veces "desaparece" (no decide) y a veces se propaga. Las dos cotas lo hacen explícito: el tier optimista supone lo mejor para cada `NA` y el pesimista lo peor; si coinciden, el `NA` no importaba.

## 16.5 Tests que no se prueban a sí mismos

Generar todas las combinaciones de los 7 criterios con `expand.grid()` (128 filas) y calcular el resultado esperado **con la misma lógica** sería circular: probaría que el código hace lo que el código hace. En cambio:

1. **15-20 filas escritas a mano** desde el texto de la definición, incluidas las de borde: todo verdadero salvo una exclusión (T4); T1 menos conservado; intrónico replicado no conservado (T2 en B, T3 en A).
2. **Propiedades sobre las 128 filas**, que no necesitan un esperado:
   - cualquier exclusión → T4, siempre;
   - **monotonía**: pasar un criterio positivo de `FALSE` a `TRUE` nunca empeora el tier;
   - cada fila recibe exactamente un tier entre 1 y 4;
   - T1 implica replicado, intergénico y conservado.
3. **Las cotas**: un `NA` en un criterio que no decide da `tier_opt == tier_pes`.

# Parte C · Validar

La validación tiene **dos capas**, y separarlas es lo que permite saber de dónde viene una diferencia:

| Capa | Qué entra | Qué sale | Si falla, el problema está en |
| :-- | :-- | :-- | :-- |
| **Lógica** (16.3) | los valores de cada criterio **del paper** | tus tiers | `asignar_tier()` o tu lectura de las definiciones |
| **Medición** (17-19) | **tus** valores de cada criterio | comparación criterio por criterio y tier por tier | el paso que mide ese criterio, o una diferencia de datos o de genoma |

Primero la lógica, hasta 45 de 45. Recién después la medición.

# Paso 17. Preparar la referencia de Johnson

> **En simple.** Lees el Excel de Johnson sin dejar que adivine los tipos de las columnas, compruebas que trae lo que esperas (45 loci, 5 T1...), y ubicas cada locus en **tu** genoma buscando su secuencia, no copiando coordenadas.
>
> **Entra:** el xlsx (coordenadas con su ensamblado, secuencias, valor de cada criterio, nombre y tier). **Sale:** `ref`, una tabla de 45 filas con coordenadas **en tu ensamblado**.

## 17.1 Leer sin que Excel decida por ti

> **En tu Mac.** No abras el xlsx con Numbers ni lo guardes desde Excel antes de leerlo: los dos pueden convertir IDs en números o fechas al guardar. Léelo directo desde R, y si quieres mirarlo, abre una copia.

```r
# R/referencia.R
leer_referencia_johnson <- function(ruta_xlsx, hoja, mapeo_tsv) {
  # 1. readxl::read_excel(ruta_xlsx, sheet = hoja, col_types = <vector explícito>):
  #    nombres e IDs como "text" (si no, un ID numérico pierde ceros o sale 1e5),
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

Comprobaciones que tienen que pasar antes de usar la tabla:

- 45 filas: 18 de *Fusarium*, 17 de *Sclerotinia*, 10 de *Coprinopsis*. Nombres únicos.
- Tier ∈ {1, 2, 3, 4} en el 100%.
- Los T1 son exactamente `Fg-HN-milR14`, `FgmilR-7dps-87`, `Ssc-milR-8`, `Ssc-milR-72` y `Ssc-milR-73`.
- Los 10 de *Coprinopsis* son T2, y `cci-milR-24` y `cci-milR-34` figuran como intrónicos.

Si alguna falla, el problema está en la lectura o en lo que crees saber del paper, y es mejor saberlo ahora.

## 17.2 Llevar cada locus a tu ensamblado [D20]

Si el ensamblado del xlsx es **el mismo** que el tuyo (mismo accession **y** misma versión), usa las coordenadas, **después** de confirmar su convención: extrae la secuencia en esas coordenadas y compárala con la del xlsx, probando 0-based y 1-based (la misma idea que en 6.2).

Si es otro ensamblado, **no conviertas coordenadas** (un *liftover* entre ensamblados de hongos casi nunca existe, y cuando existe falla en silencio en las regiones que cambiaron). Ubica la **secuencia**:

| Secuencia | Ventaja | Riesgo | Cómo |
| :-- | :-- | :-- | :-- |
| precursor | larga: casi siempre única | puede diferir por SNP o indel entre ensamblados | `blastn -task blastn` contra tu genoma; exige ≥ 98% de identidad en ≥ 95% del largo |
| MAS | es lo que define el locus | ~21 nt: puede aparecer varias veces | `Biostrings::vmatchPattern()` en las dos hebras, sin desapareos |

**Recomendación:** ubica el precursor y comprueba que la MAS cae adentro, en la hebra correcta. Clasifica cada referencia: `única_exacta`, `única_con_diferencias`, `múltiple` o `ausente`. Las `múltiple` y `ausente` no se comparan en los criterios que dependen de la posición (contexto, exclusiones, replicación); quedan con su motivo en la tabla de validación.

**Control.** Ida y vuelta: la secuencia de tu genoma en la coordenada asignada es igual (o, en `única_con_diferencias`, casi igual, con las diferencias listadas) a la del xlsx, en el 100% de las ubicadas.

# Paso 18. Emparejar y comparar

> **En simple.** Buscas, para cada locus de Johnson, cuál de tus loci le corresponde, y armas una tabla que compara criterio por criterio lo que dijo el paper con lo que mediste tú.

## 18.1 Referencia ↔ tus loci

Solapa cada referencia ubicada con tus loci del mismo organismo (`findOverlaps(..., ignore.strand = TRUE)`, y la concordancia de hebra como columna aparte). Cada referencia cae en una de estas categorías, y cada una se investiga distinto:

| Caso | Qué puede ser | Qué mides |
| :-- | :-- | :-- |
| 1:1 | lo normal | — |
| 1:0, **sin locus** | (a) sin reads en tus librerías en esa región: no se expresa en tus datos; (b) con reads, pero bajo los umbrales de YASMA; (c) las librerías que lo mostraban quedaron excluidas por el QC; (d) falló la ubicación (17.2) | reads del BAM en la región, por librería, incluidas las excluidas |
| 1:n | tu anotación partió el locus en varios | anchos y distancias entre ellos |
| n:1 | tu anotación fusionó loci que el paper separa | |

El caso 1:0 es el más importante: separa "mi pipeline no ve lo que el paper vio" de "mis datos no tienen lo que el paper tenía".

## 18.2 La tabla de comparación

Una fila por referencia × criterio:

```text
ref_id  criterio          valor_paper  valor_tuyo  ok_paper  ok_tuyo  coincide  triage      evidencia
Fg-...  horquilla_valida  valid        valida      TRUE      TRUE      TRUE
Fg-...  contexto          intergenic   cerca_gen   TRUE      FALSE     FALSE     definicion  d = 1000 vs 0
cci-24  replicado         ...          NA          TRUE      NA        NA        datos       Lau2020 excluida
```

```r
# R/validacion.R
comparar_con_referencia <- function(ref, maestra, emparejamiento) {
  # 1. Une ref con tus loci por el emparejamiento de 18.1 (relationship explícita:
  #    con 1:n y n:1 decide antes qué locus representa a la referencia, y guárdalo).
  # 2. Pasa a formato largo: una fila por ref_id × criterio, con valor y _ok de cada lado.
  # 3. coincide = ok_paper == ok_tuyo (NA si alguno es NA: no lo cuentes como acuerdo).
  # 4. Agrega el tier de cada lado y la matriz de confusión 4 × 4
  #    (+ una fila "sin locus").
  stop("por implementar")
}
```

# Paso 19. Criterios de aceptación, triage y sensibilidad

> **En simple.** Antes de mirar la comparación, escribes qué resultado considerarías aceptable. Después, cada diferencia con el paper se trata como un bug hasta que una medición muestre otra causa. Y al final mides cuánto cambian los resultados si mueves cada umbral un poco.

## 19.1 Criterios de aceptación, escritos antes de mirar [D19]

Escríbelos en `registro/criterios_aceptacion.md`, con fecha, **antes** de correr la comparación. Si los escribes después, cualquier resultado va a parecer aceptable. Una propuesta para discutir con tu tutor:

| Qué | Criterio |
| :-- | :-- |
| Lógica (16.3) | 45 de 45, sin excepciones |
| Contexto | todas las diferencias explicadas por una diferencia de anotación demostrada |
| Horquilla válida | los 5 T1 válidos; la concordancia global, el número que fijes |
| Tier | los 5 T1 del paper en tu T1, o con una causa demostrada; ningún T1/T2 del paper en tu T4 sin causa demostrada |
| Sin locus (1:0) | cada caso con su subcategoría (a)-(d) medida |

**Separa calibrar de probar.** Vas a ajustar decisiones mirando estos loci ([D11] y [D12] lo piden), y la concordancia medida sobre los mismos loci con los que ajustaste es optimista. Ajusta con los 18 de *Fusarium* y reporta la concordancia sobre los 27 de *Sclerotinia* y *Coprinopsis*, que no usaste para decidir. Si después tocas algo mirando esos 27, dilo.

## 19.2 Triage: una diferencia es un bug hasta que una medición diga otra cosa

| Categoría | Ejemplo | Acción |
| :-- | :-- | :-- |
| `sin_explicar` | (estado inicial de toda diferencia) | investigar |
| `bug` | desplazamiento de la MAS en hebra `-`; `>=` donde iba `>` | arreglar **y** agregar el test que lo habría atrapado |
| `datos` | el paper lo vio en un estudio que no está en tus datos, o que tu QC excluyó | documentar con la medición |
| `referencia` | otro ensamblado u otra versión de la anotación de genes | documentar; si puedes, repetir con la del paper |
| `definicion` | una de tus [Dn] difiere de lo que hizo el paper | documentar y medir el efecto (19.3) |
| `ambiguo` | locus con muchas copias, ubicación `múltiple` | documentar |

Pasar una diferencia de `sin_explicar` a otra categoría exige **evidencia** (una ruta a la medición en la columna `evidencia`), no un argumento.

## 19.3 Sensibilidad: qué tan frágil es cada umbral

Cambia **un umbral a la vez** dentro de un rango razonable y recalcula todo lo que depende de él:

| Umbral | Rango sugerido |
| :-- | :-- |
| distancia intergénica `d` | 0, 250, 500, 1000, 2000 |
| bases sin aparear en el dúplex | 15, 20, 25 |
| `--noLP` | con / sin |
| `largo` de ventana | cada conjunto de 10.1 |
| bits/bp | 0.3, 0.4, 0.5 |
| solape con TE | cualquiera, 10%, 50% |
| intervalo para contexto y exclusiones | locus / precursor / MAS |
| condiciones de replicación | con / sin hebra, con / sin tamaño |

Por cada variante: concordancia con el paper (por criterio y por tier) y la distribución de tiers en **todos** tus loci de cada organismo. Un umbral donde un cambio chico mueve muchos tiers es frágil: va con su justificación en métodos y con esta tabla en un anexo.

```r
sensibilidad <- function(maestra_base, cfg, variantes) {
  # variantes: lista de (ruta_en_cfg, valores). Para cada una: copia cfg, cambia
  # ESE valor, recalcula solo los pasos que dependen de él (o todo, si es barato),
  # y devuelve una fila por variante con concordancia y conteos por tier.
  stop("por implementar")
}
```

# Paso 20. Controles positivos y negativos

> **En simple.** Pruebas el pipeline con casos donde sabes la respuesta: miRNA conocidos (tienen que salir bien), secuencias barajadas al azar (no deberían formar horquillas válidas), tRNA y rRNA (tienen que quedar excluidos), y tu propio código roto a propósito (los tests tienen que darse cuenta).

| Control | Qué es | Qué esperas | Qué te dice |
| :-- | :-- | :-- | :-- |
| Positivo: miRNA conocidos | loci de miRNA de alta confianza (MirGeneDB en animales; los *MIR* conservados de *A. thaliana*) | horquilla válida en casi todos; tiers altos | si fallan muchos, tus ventanas o tu dúplex son demasiado estrictos (precursores largos de plantas) |
| Negativo: ventanas barajadas | cada ventana con sus pares de nucleótidos barajados (`esl-shuffle -d`) | casi nunca horquilla válida | la **tasa de falsos positivos** de tu llamada de horquilla, por ventana y por locus (con varias ventanas por locus es mayor) |
| Negativo: ventanas genómicas al azar | mismo largo y GC que tus ventanas, fuera de loci | ídem | lo mismo, con secuencia genómica real |
| Negativo: RNA estructurales | loci sobre tRNA y rRNA de Rfam | `excl_rfam` en ~100% | que la exclusión funciona; de paso vas a ver tRNA que "pliegan en horquilla", que es justo por qué existe la exclusión |
| Mutaciones | romper el código a propósito | algún test falla con cada una | que tus tests prueban algo |

**Cómo hacer las mutaciones.** Arma una lista de cambios en el texto de `R/` (invertir una comparación, cambiar `>` por `>=`, olvidar un motivo de exclusión, sumar 1 donde no va, invertir una hebra). Aplica cada uno en una **copia** del proyecto (p. ej. `cp -R ~/filtrado /tmp/filtrado_mut`), corre `testthat::test_dir("tests/testthat")` y marca como hueco toda mutación que deja los tests en verde. Dos condiciones para que el resultado signifique algo:

- la copia sin mutar tiene que pasar todos los tests (punto de partida en cero fallas);
- un test que **revienta** con error cuenta como falla detectada, no como "cero fallas".

# Paso 21. Salidas, registro y métodos

> **En simple.** Escribes la tabla final, guardas todo lo necesario para repetir exactamente la corrida (huellas de los ficheros, versiones, configuración, decisiones, semillas) y juntas lo que va en la sección de métodos.

## 21.1 La tabla final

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

## 21.2 El registro

| Fichero | Contenido |
| :-- | :-- |
| `registro/entradas.sha256` | sha256 de cada entrada (`digest::digest(file = ruta, algo = "sha256")`) |
| `registro/versiones.txt` | R, Bioconductor, `renv.lock`; RNAfold, Infernal, HMMER, EDTA/EarlGrey; versión de Rfam y de Dfam |
| `registro/maquina.txt` | lo de la Parte 0.1: chip, macOS, núcleos, RAM |
| `registro/config_usada.yaml` + su sha256 | la configuración exacta de la corrida |
| `registro/decisiones.tsv` | `id` (D1-D20), valor elegido, alternativa, motivo, evidencia, fecha |
| `registro/semillas.txt` | semillas de las permutaciones y de los barajados |
| `registro/sesion.txt` | `sessioninfo::session_info()` |

`run_all.R` corre los pasos en orden y escribe todo lo anterior. Se lanza desde RStudio (abre el fichero y **Cmd+Shift+S**, *Source*) o desde la Terminal, parado en `~/filtrado`, con `Rscript run_all.R`. Si el pipeline crece, el paquete **targets** re-ejecuta solo lo que cambió; un `run_all.R` lineal también sirve.

## 21.3 Lo que va en métodos

- Fuentes y versiones: ensamblados (accession), anotaciones de genes, Rfam (versión y tipos excluidos), TE (fuente **por organismo**, con la heterogeneidad declarada), genomas usados para conservación.
- QC: métricas, umbrales con su motivo, librerías excluidas con su evidencia, y que la anotación se rehízo sin ellas.
- Horquilla: ventanas, opciones de RNAfold, definición operativa de cada modo de falla, tasa de falsos positivos medida con barajados.
- Contexto y exclusiones: intervalo usado, `d`, umbrales de solape.
- Replicación: definición, condiciones, observado contra esperado por azar.
- Conservación: nhmmer, 0.4 bits/bp, largo o cobertura mínima, y que es conservación de secuencia, no de loci con sRNA.
- Tiers: la lectura (A o B) y la evidencia de que reproduce al paper con sus propios valores.
- Validación: criterios de aceptación con su fecha, resultados, triage y sensibilidad.

# Anexo D. Decisiones

| D | Qué decides | Recomendación | Qué ganas y qué pierdes | Paso |
| :-- | :-- | :-- | :-- | :-- |
| D1 | qué pasos corren en los organismos de entrenamiento | QC y confirmación sí; tiers como control positivo | tiers en animales piden TE y Rfam de genomas grandes | Cómo usar |
| D2 | Rfam sobre el genoma o sobre loci ± margen | genoma en hongos; loci ± 200 nt en plantas y animales | rapidez contra distancia a RNA estructurales lejanos | 3.3 |
| D3 | qué tipos de Rfam excluyen | rRNA, tRNA, snRNA/snoRNA, ribozimas, SRP/7SK/Y/telomerasa; nunca miRNA | lncRNA e intrones de grupo I quedan a criterio | 3.5 |
| D4 | fuente de TE por organismo | de novo con `--cds` en hongos; existentes del mismo ensamblado en el resto | heterogeneidad declarada contra semanas de cómputo | 4.1 |
| D5 | qué clases de TE cuentan | DNA, LTR, LINE, SINE, RC, Retroposon; `Unknown` según cuánto CDS cubra | excluir de menos contra excluir de más | 4.5 |
| D6 | umbrales de QC | absolutos para la profundidad; relativos al estudio y al organismo para las proporciones; con motivo y margen | sensibilidad contra robustez | 7.2, 7.4 |
| D7 | Xia2020 | decidir con alineamiento al huésped y capa 3 | perder un estudio contra meter uno malo | 7.5 |
| D8 | hebra con todos los reads o solo únicos | las dos; únicos con un mínimo | recuperar repeticiones invertidas contra ruido | 9.1 |
| D9 | ventana de tamaño y umbral | 20-24 sobre 15-50; umbral por reino | siRNA de 24 nt en plantas | 9.2 |
| D10 | ventanas de plegado | ancladas en la MAS; varios largos por reino | precursores largos contra falsos positivos | 10.1 |
| D11 | `--noLP` | el que mejor reproduzca al paper en *Fusarium* | estructuras limpias contra pares aislados reales | 10.2 |
| D12 | dúplex: mínimo apareado, región, precedencia | calibrar en *Fusarium* | un mínimo bajo deja pasar MAS casi sin aparear; uno alto pierde dúplex con burbujas | 11.3 |
| D13 | qué es "confirmado"; ¿estrella? | registrar `n_estrella` siempre; exigirla solo si los valores del xlsx lo muestran (16.3) | evidencia de Dicer contra profundidad | 11.5, 11.6 |
| D14 | contexto: `d`, intervalo, antisentido, qué genes | `d = 1000` en hongos; precursor o MAS | UTR sin anotar | 12.2 |
| D15 | exclusiones: intervalo, umbral de TE, CDS antisentido | calcular los tres intervalos; decidir con sensibilidad | el locus entero excluye por algo lejano; la MAS sola deja pasar horquillas que salen de TE | 13.1 |
| D16 | replicación | condiciones de hebra y tamaño + permutación; `NA` sin profundidad | permutación global contra local | 14 |
| D17 | conservación | genomas cercanos con criterio uniforme + los del paper; cobertura mínima; el hit consigo mismo no cuenta; `min_genomas_ajenos` según el xlsx (16.3) | qué significa "conservado" | 15.2, 15.4 |
| D18 | lectura de "2 de 3" | la que dé 45/45 con los valores del paper | si ninguna da 45, la definición no es la del paper | 16.3 |
| D19 | criterios de aceptación | escritos antes; calibrar en *Fusarium*, reportar en el resto | menos loci para ajustar contra una concordancia honesta | 19.1 |
| D20 | llevar la referencia a tu ensamblado | por secuencia si cambia el ensamblado | precursor (único, con SNP) contra MAS (exacta, repetida) | 17.2 |

# Anexo E. Errores silenciosos más probables

Ninguno de estos hace fallar a un programa. Todos se ven solo midiendo.

**Coordenadas y hebra**

- **Cada formato con su base**: `Locus` de YASMA (medido en 6.2), BED y tablas de UCSC (0-based), GFF, `tblout` de `cmscan` y `nhmmer` y Biostrings (1-based). La conversión ocurre en el lector y en ningún otro lado.
- **El `loci.gff3` de YASMA v1.1.1 trae el inicio sin el +1**: leído como GFF, cada locus mide 1 nt de más.
- **YASMA v1.1.1 usa dos conjuntos de reads por locus**: `Reads`, `MajorRNA` y `UniqueReads` cuentan los que solapan; `FracTop` y `sizecall`, los que tienen el punto medio adentro. Un control que compara contra la columna equivocada da diferencias que no son bugs.
- **En hebra `-`, `from > to`** en `cmscan` y `nhmmer`.
- **La MAS de YASMA viene en U y en la orientación del read.**
- **La secuencia de un read en `-` está en la orientación del genoma**: el nt 5' del sRNA es el complemento del último.
- **El desplazamiento de la MAS en una ventana recortada en hebra `-`** se cuenta desde el final. Con la MAS centrada, el error no se ve.
- **`findOverlaps()` respeta la hebra por defecto**; `distance()` da 0 para rangos que solo se tocan.

**Nombres y ensamblados**

- **`chr1` / `1` / `NC_...`**: traducir con el *assembly report*; `seqlevelsStyle()` no conoce tus hongos.
- **EDTA corta o rechaza nombres de más de 13 caracteres**: renombra tú, con tabla, y traduce de vuelta.
- **Misma especie no es mismo ensamblado**, ni misma versión de la anotación de genes.

**Rfam y TE**

- **Excluir "todo lo que tiene hit en Rfam"** excluye los miRNA conocidos.
- **Hits con `olp = "="` sin descartar**: el mismo locus contado dos veces con dos familias.
- **`target` y `query` invertidos** entre `cmscan` y `cmsearch`.
- **TE `Unknown` y librerías de novo sin `--cds`**: genes con muchas copias anotados como TE.
- **Un genoma *soft-masked* no es una anotación de TE.**

**Tablas en R**

- **Un join sin `relationship =`** que resulta muchos-a-muchos duplica loci sin error. Usa `relationship = "one-to-one"` (o la que corresponda) y `unmatched = "error"`.
- **`readr` convierte en `NA` lo que no puede leer** y solo avisa: después de cada lectura, exige `nrow(readr::problems(x)) == 0`.
- **readxl adivina tipos mirando las primeras filas**: IDs a número, ceros perdidos. `col_types` explícito.
- **Espacios al final de un nombre** rompen un join sin error.
- **`NA` en lógica**: `if (NA)` revienta, `NA & FALSE` es `FALSE`, `sum(x > t)` da `NA`, y `na.rm = TRUE` hace que los `NA` desaparezcan de los conteos. Reporta siempre `n_NA` aparte.
- **`ifelse()` pierde clases** (las fechas, por ejemplo); `dplyr::if_else()` exige tipos compatibles.
- **Desborde de enteros**: `sum(seqlengths(si))` de un genoma de más de 2.1 Gb (ratón) da `NA` con un aviso. `as.numeric()` antes de sumar.
- **`reduce()` pierde las `mcols`**, `sort()` reordena, `unlist()` de un `GRangesList` cambia nombres: vuelve siempre por `locus_id`.

**Programas externos**

- **Terminar con código 0 no es haber hecho el trabajo**: exige que la salida tenga el número de registros esperado (un pliegue por ventana, 27 campos por línea de `cmscan`).
- **`system()` con rutas pegadas en un texto** se rompe con un espacio en la ruta, que en un Mac es común (`Mi unidad`, `Application Support`). `processx::run()` con los argumentos en un vector.
- **Un programa llamado por nombre desde RStudio** no se encuentra, porque RStudio no ve el PATH de la Terminal (0.5). Ruta completa desde `config.yaml`.

**Diseño**

- **Umbrales elegidos mirando los casos de prueba** convierten la prueba en circular: declara el motivo y reporta márgenes (7.4).
- **Concordancia medida sobre los loci con los que calibraste**: optimista. Calibra con *Fusarium*, reporta con los otros 27 (19.1).
- **`FALSE` donde correspondía `NA`**: un locus sin profundidad para evaluar replicación no está refutado (14.3).

# Anexo F. Lista de control, en orden

| Paso | Control que tiene que pasar |
| :-- | :-- |
| 0 | `xcode-select -p`, `brew`, `micromamba`, `R` y la ruta completa de `RNAfold` responden; R es `aarch64` en un chip M |
| 1 | `getwd()` en `~/filtrado` antes de `renv::init()`; nada de renv en `~`; `renv.lock` con los paquetes instalados; `cargar_config()` falla y lista los 19 `null`; versiones anotadas |
| 2 | `seqinfo` del FASTA = el del BAM; GFF dentro de rango; fracción con UTR medida |
| 3 | tRNA del GFF cubiertos por Rfam casi en su totalidad; ningún miRNA excluye |
| 4 | % del genoma en TE contra el publicado (escrito antes); CDS cubierto bajo |
| 5 | la identidad de conteos cierra en el 100% de las librerías |
| 6 | orientación: deciden los loci en `-`; base: una convención reproduce `Reads` en el 100% de la muestra; `width == Length` en el 100% |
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
| 19 | criterios con fecha previa; cada diferencia con evidencia; tabla de sensibilidad |
| 20 | tasa de falsos positivos de la horquilla, medida |
| 21 | registro completo: sha256, versiones, máquina, config, decisiones, semillas, sesión |

# Anexo G. Fuentes

- Johnson NR, Larrondo LF, Álvarez JM, Vidal EA. *Comprehensive re-analysis of hairpin small RNAs in fungi reveals loci with conserved links*. eLife 2022;11:e83691. [elifesciences.org/articles/83691](https://elifesciences.org/articles/83691) · [PubMed 36484778](https://pubmed.ncbi.nlm.nih.gov/36484778/)
- Repositorio posterior del primer autor: [github.com/NateyJay/fungal_sRNA_annotations](https://github.com/NateyJay/fungal_sRNA_annotations) (leído en el commit `bb6f052`).
- YASMA: [github.com/NateyJay/YASMA](https://github.com/NateyJay/YASMA) (tag `v1.1.1`).
- Infernal (manual y tutorial de anotación de genomas con `cmscan`): [github.com/EddyRivasLab/infernal](https://github.com/EddyRivasLab/infernal). Rfam, anotación de genomas: [docs.rfam.org/en/latest/genome-annotation.html](https://docs.rfam.org/en/latest/genome-annotation.html). FTP: [ftp.ebi.ac.uk/pub/databases/Rfam](https://ftp.ebi.ac.uk/pub/databases/Rfam/).
- HMMER (formato `tblout` de `nhmmer`): [github.com/EddyRivasLab/hmmer](https://github.com/EddyRivasLab/hmmer). Easel (`esl-shuffle -d`): [github.com/EddyRivasLab/easel](https://github.com/EddyRivasLab/easel).
- EDTA: [github.com/oushujun/EDTA](https://github.com/oushujun/EDTA). EarlGrey: [github.com/TobyBaril/EarlGrey](https://github.com/TobyBaril/EarlGrey).
- Para el Mac: Homebrew [brew.sh](https://brew.sh); R para macOS [cran.r-project.org/bin/macosx](https://cran.r-project.org/bin/macosx/) y herramientas (gfortran) [mac.r-project.org/tools](https://mac.r-project.org/tools/); RStudio [posit.co/download/rstudio-desktop](https://posit.co/download/rstudio-desktop/); colima [github.com/abiosoft/colima](https://github.com/abiosoft/colima).
