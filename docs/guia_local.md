# Guía de trabajo local: instalar, correr y resolver problemas

Escrita el 2026-11-30, para trabajar en tu propia máquina en vez de Colab.
Complementa a `docs/guia.md`, que explica **qué** es cada cosa. Esta explica
**cómo hacerla andar** y qué hacer cuando no anda.

**Todo lo que dice "probado" se corrió de verdad** el 2026-11-30 en un Linux
limpio (Ubuntu, 4 núcleos, 15 GB de RAM). Se probó la instalación de cero, los
28 bancos de pruebas y el pipeline completo con herramientas reales sobre datos
sintéticos. Lo que no se pudo probar (macOS, Windows) está marcado como tal.

[TOC]

---

## 0. Antes de empezar

### 0.1 Qué cambia respecto de Colab

| | Colab | tu máquina |
| :-- | :-- | :-- |
| instalar herramientas | cada sesión, con la celda *Herramientas* | **una vez**, en el entorno `srna2` |
| la data | Drive montado en `/content/drive` | se **trae y se sube** con `rclone` (`drive_pull.sh` y `drive_push.sh`) |
| el disco | efímero, se borra al cerrar | persistente: **vos** decidís cuándo borrar |
| la RAM | ~11.4 GB disponibles (Free) | la que tenga tu máquina; con 16 GB o más entra `galga` |
| cortes | la sesión muere a las ~12 h | no hay cortes, salvo que cierres la terminal (ver §2.4) |
| empujar a git | `colab_git.py` y un token en Secrets | `git` normal |
| las celdas | hacen de interfaz sobre los scripts | llamás a los **mismos scripts** directo |

Lo importante: **los notebooks no tienen lógica propia**. Cada celda llama a
`scripts/trim.sh`, `scripts/align.sh` o `scripts/matriz.py`. En tu máquina
llamás a esos mismos scripts desde la terminal y el resultado es idéntico.

### 0.2 Qué máquina hace falta

**Sistema operativo:**

- **Linux** (Ubuntu, Debian, Fedora…): es la referencia y lo **probado**.
- **Windows**: a través de **WSL2** con Ubuntu (§1.1). Por adentro es Linux, así
  que vale todo lo demás; **no probado en Windows mismo**.
- **macOS** (Intel o Apple Silicon): bioconda tiene todos los paquetes para los
  dos. Los scripts son de bash y usan herramientas GNU que macOS no trae, así
  que hay que agregarlas (§1.4). **No probado en Mac.**

**RAM:** la decide el genoma, no la cantidad de reads. `yasma align` arma una
lista de **8 bytes por base del genoma** antes de leer un solo read; con el
índice de bowtie son ~10 bytes por base. `yasma tradeoff`, con el parche, anda
en el mismo orden.

| org | genoma | RAM `yasma align` | proyectos (reads crudos, del manifiesto) |
| :-- | --: | --: | :-- |
| sclsc | 38 Mb | ~0.4 GB | primario 184 M · duplicado 32 M |
| cloro | 71 Mb | ~0.7 GB | primario 530 M · duplicado 1052 M |
| rhirr | 147 Mb | ~1.4 GB | primario 230 M · duplicado 128 M |
| prupe | 227 Mb | ~2.1 GB | primario 90 M · duplicado 198 M |
| phypa | 472 Mb | ~4.4 GB | primario 644 M · duplicado 86 M |
| maggi | 564 Mb | ~5.3 GB | primario 353 M · duplicado 456 M |
| maldo | 651 Mb | ~6.1 GB | primario 858 M · duplicado 348 M |
| gadmo | 670 Mb | ~6.2 GB | primario 60 M · duplicado 73 M |
| **galga** | **1053 Mb** | **~9.8 GB** | primario 972 M · duplicado **1606 M** |

- **Con 8 GB**, hasta `phypa` (4.4 GB) entra holgado. `maggi`, `maldo` y
  `gadmo` (5-6 GB) entran justo, con poco más abierto. `galga` no entra.
- **Con 16 GB** entra `galga`, siempre que no tengas mucho más abierto. En WSL
  hay que subirle el límite (§1.1).
- **Con 32 GB** sobra.
- `align.sh plan` te dice para cada proyecto cuánta RAM pide y cuánta hay
  libre (§3.3).

**Disco:** el pico de un proyecto es más o menos:

- los `.sra` del organismo (se bajan de Drive);
- más el recortado (~33 bytes por read);
- más **dos veces** el BAM (~20 bytes por read), porque `pysam.sort` escribe el
  ordenado antes de borrar el otro;
- y, mientras se recorta, hasta 2 × `PRESUPUESTO_GB` de fastq sin recortar
  (40 GB por defecto).

Para `galga_duplicado`, el más grande, son **~80 GB de pico más sus `.sra`**.
Con **200 GB libres** trabajás tranquilo. Con 100 GB alcanza si vas de a un
organismo y purgás al terminar (§3.6).

**Núcleos:** bowtie usa todos los que le des, pero partes de `yasma align`
corren en un solo hilo. Más núcleos acortan, no dividen.

**Tiempo de referencia** (Colab Free, 2 núcleos, medido en
`data/calibracion.tsv`):

- ~105-116 segundos por millón de reads recortados;
- `galga_duplicado`, el más largo, son ~25 h.

En tu máquina va a ser distinto: el primer proyecto que alinees te da tu
propio número (§3.3).

### 0.3 El orden de esta guía

| sección | qué hacés ahí | cuándo |
| :-- | :-- | :-- |
| §1 | instalar | una sola vez, ~20 minutos |
| §2 | entender cómo se organiza el trabajo local | antes de correr nada |
| §3 | correr cada etapa, con la salida que tenés que ver | cada vez que trabajes |
| §4 | escribir tu propio código sin romper lo que anda | cuando empieces a programar |
| §5 | troubleshooting, ordenado por síntoma | cuando algo falle |
| §6 | chuleta de comandos | para tenerla a mano |

---

## 1. Instalación (una sola vez)

### 1.1 Solo Windows: WSL2

En **PowerShell como administrador**:

```powershell
wsl --install -d Ubuntu
```

Reiniciá, abrí "Ubuntu" desde el menú Inicio y creá tu usuario. **Desde acá,
todo se hace adentro de esa terminal de Ubuntu.**

Tres reglas que en WSL ahorran horas:

**1. Trabajá dentro de Linux (`~/`), no en `/mnt/c/...`.** El disco de Windows
visto desde WSL es lento y no soporta bien los *hard links*. `align.sh` enlaza
el BAM con `ln`; si no puede, lo copia y lo avisa (§5.4).

**2. WSL2 usa por defecto solo la mitad de la RAM de Windows.** Para `galga`
puede no alcanzar. En Windows creá el archivo
`C:\Users\<tu usuario>\.wslconfig` con este contenido (24 GB es un ejemplo: no
pongas más de lo que tiene tu máquina menos ~4 GB para Windows):

```ini
[wsl2]
memory=24GB
swap=8GB
```

Después corré `wsl --shutdown` en PowerShell y volvé a abrir Ubuntu.
Comprobalo con `free -g`.

**3. El disco de WSL vive en `C:`** (un archivo `ext4.vhdx` que crece solo).
Fijate que `C:` tenga espacio libre para los `.sra` y los BAMs.

### 1.2 Herramientas del sistema

**Ubuntu / Debian / WSL:**

```bash
sudo apt update && sudo apt install -y git curl bzip2 tmux
```

**macOS** (con [Homebrew](https://brew.sh)):

```bash
brew install git tmux
```

`git` para el código, `curl` y `bzip2` para instalar micromamba, y `tmux` para
que una corrida larga sobreviva si cerrás la terminal (§2.4).

### 1.3 micromamba

micromamba es un gestor de entornos (como conda, pero chico y rápido). Instala
bowtie, cutadapt, sra-tools, ViennaRNA y Python 3.12 en un entorno aislado,
sin tocar el sistema.

```bash
"${SHELL}" <(curl -L micro.mamba.pm/install.sh)
```

Acepta los valores por defecto. Cuando pregunte *"Init shell?"*, respondé
**yes**. Después cerrá y volvé a abrir la terminal, y comprobá:

```bash
micromamba --version
```

En macOS también sirve `brew install micromamba`.

### 1.4 El entorno `srna2`

Este es **el comando probado**. Se llama `srna2` porque YASMA exige
Python ≥ 3.12. Tarda ~1 minuto.

```bash
micromamba create -y -n srna2 -c conda-forge -c bioconda --strict-channel-priority \
  python=3.12 bowtie=1.3.1 cutadapt samtools sra-tools \
  pysam viennarna pybigwig numpy pandas scikit-learn openpyxl \
  click click-option-group levenshtein pprintpp jq pigz
```

Qué es cada cosa:

| paquete | lo usa |
| :-- | :-- |
| `bowtie=1.3.1` | `yasma align` (bowtie **1**, no bowtie2) |
| `cutadapt` | `yasma trim` lo envuelve; `trim.sh` lo llama directo para los kits 4N |
| `sra-tools` | `fasterq-dump` vuelca los `.sra`; `latf-load` y `kar` los usa la prueba de humo |
| `viennarna` | YASMA no arranca sin él (`import RNA`), y la matriz pliega con él |
| `pysam`, `pybigwig`, `click*`, `levenshtein`, `pprintpp` | dependencias de YASMA |
| `numpy`, `pandas`, `scikit-learn`, `openpyxl` | la matriz, el Excel y el PU learning |
| `samtools` | no lo exige ningún script; sirve para mirar BAMs a mano (§5) |
| `jq`, `pigz` | `fetch_runs.sh` y la compresión de las PRE-TRIMMED |

Las versiones que quedaron instaladas en la prueba fueron: Python 3.12.16,
bowtie 1.3.1, cutadapt 5.2, sra-tools 3.4.1, ViennaRNA 2.8.0, pysam 0.24.1,
numpy 2.5.5, pandas 3.1.1 y scikit-learn 1.9.1. Con esas versiones **todo el
pipeline funcionó**: YASMA v1.1.1 no tuvo problemas con pandas 3.

**Solo en macOS**, agregá las herramientas GNU que los scripts dan por
sentadas (`sha256sum`, `nproc`, el `awk` y el `sed` de GNU):

```bash
micromamba install -y -n srna2 -c conda-forge \
  coreutils gawk sed grep findutils
```

Esos paquetes traen `awk`, `sed`, `grep`, `nproc` y `sha256sum` (comprobado en
sus versiones de Linux; en Mac no se probó). Con el entorno activado, tapan a
las versiones de macOS.

Activá el entorno. Esto se hace **cada vez que abrís una terminal para
trabajar**:

```bash
micromamba activate srna2
```

El prompt pasa a empezar con `(srna2)`.

### 1.5 YASMA v1.1.1, fijado por tag

Con el entorno activado:

```bash
pip install "git+https://github.com/NateyJay/YASMA@v1.1.1"
```

Siempre con `@v1.1.1`. Sin el tag te instala otra versión: la rama por defecto
de YASMA no es la release (ver `docs/yasma.md`).

Comprobá que arranque:

```bash
yasma --help | head -5
```

Tiene que decir `version: 1.1.1`. **`pip show yasma | grep ^Version` va a decir
1.1.0, y eso es normal**: el `pyproject.toml` del tag está mal numerado. La
versión que vale es la del `--help`. Comprobado así, con la instalación de esta
guía.

### 1.6 El código

```bash
cd ~
git clone https://github.com/youkonskernel-afk/tesis.git
cd tesis
git branch --show-current
```

**La rama que baja `git clone` es `claude/github-google-drive-setup-cwapri`**,
que es la rama por defecto del repo y la que tiene el proyecto. Ojo: en GitHub
también hay una `main` y una `master`, pero **no tienen el proyecto**: son
restos de los bancos de pruebas que llegaron al repo real el 2026-09-23.

- `main` tiene el escenario "con token y origin local" de
  `tests/test_colab_git.py`.
- `master` tiene los datos falsos de `tests/test_celda4.py`: organismos `aa` y
  `bb`, y md5 `aaaa…`.

**No partas de ellas.** Si querés que la rama principal se llame `main`, es una
decisión tuya en GitHub (*Settings → Branches*), y antes hay que sacar esa
`main` de pruebas.

**Esta guía, `tests/humo.sh` y dos arreglos** (`align.sh plan` y un banco)
llegaron en la rama `claude/festive-feynman-g6y6sr`. Mientras no esté mergeada a
la rama por defecto, traela así:

```bash
git fetch origin claude/festive-feynman-g6y6sr
git switch claude/festive-feynman-g6y6sr
```

**Si ya tenías un clon viejo en tu máquina**, mirá qué tiene que GitHub no:

```bash
git fetch origin
git status
git log --oneline origin/claude/github-google-drive-setup-cwapri..HEAD
```

`CLAUDE.md` dice que `config.sh`, `orchestrate.sh`, `verify.sh`,
`check_env.sh`, `environment.yml` y `environment_pip.txt` viven en un `main`
local que nunca se subió. Si los tenés, subirlos salda esa deuda: después hay
que sacarlos de `CITAS_SIN_FICHERO` en `scripts/check_docs.py`.

### 1.7 Los parches de YASMA (obligatorios)

YASMA v1.1.1 tiene dos problemas de memoria. Los dos se arreglan con un parche
del repo que **no cambia la salida**:

- **`yasma align`:** levanta un bowtie por librería que nadie lee. Sin el
  parche, `gadmo_duplicado` murió con `Killed`.
- **`yasma tradeoff`:** reserva 8 bytes por base **y por librería**. Sin el
  parche muere con `-9` en cualquier genoma grande.

Con el entorno activado, parado en la raíz del repo:

```bash
./scripts/yasma_parche.py
```

```bash
python3 scripts/tradeoff_parche.py
```

Salida probada:

```text
parche aplicado en .../site-packages/yasma/nativealign.py
  respaldo: .../site-packages/yasma/nativealign.py.sin_parche
parche de memoria aplicado en .../site-packages/yasma/tradeoff.py
  módulo: .../site-packages/yasma/_tesis_disperso.py
```

Son idempotentes: correrlos dos veces no hace nada. **Si reinstalás YASMA, hay
que volver a aplicarlos.** `align.sh correr` y `matriz.py anotar` se niegan a
correr sin ellos.

### 1.8 rclone (para Drive)

La guía completa está en `docs/rclone.md`. Resumen:

1. **Instalarlo** (Linux/WSL: `sudo -v && curl https://rclone.org/install.sh | sudo bash`;
   macOS: `brew install rclone`).
2. **Crear tu propio `client_id`** de Google. No te lo saltees: el compartido
   está saturado y da `403`.
3. **`rclone config`** con:
   - el remoto llamado **`gdrive-tesis`**;
   - tipo `drive`;
   - **scope `drive`** (no `drive.file`);
   - **sin** `root_folder_id`.
4. **Verificar:**

```bash
./scripts/drive_check.sh
```

Tiene que terminar en `TODO OK`. Es el único chequeo que distingue los dos
errores que **no dan error** (scope equivocado y `root_folder_id`), en los que
`drive_pull.sh` baja cero ficheros y sale con código 0.

### 1.9 Comprobar que todo anda

Cuatro comprobaciones, de la más barata a la más completa. Todas con el entorno
activado y parado en la raíz del repo.

**a) Los bancos de lógica** (sin red, con binarios falsos, ~1 minuto):

```bash
./tests/run_all.sh
```

Esperado: `28 bancos, … chequeos: … ok, 0 fallas`. Con el entorno activado
corren algunos chequeos más que sin él (los que necesitan pysam y ViennaRNA de
verdad). Para incluir también la comparación del parche de `tradeoff` contra el
original con YASMA real:

```bash
YASMA_PYTHON="$(command -v python3)" ./tests/run_all.sh
```

Probado: 1233 chequeos sin el entorno, 1244 con él y 1247 con `YASMA_PYTHON`.

**b) La prueba de humo** (herramientas reales, ~40 segundos):

```bash
./tests/humo.sh
```

Esta es la que dice si **tu instalación** funciona. Arma tres `.sra` de verdad
con datos sintéticos y los pasa por recorte, alineamiento, anotación, features,
origen, etiquetado, réplica, exportación, Excel y el self-test del PU learning.
Usa el mismo código que corre sobre la tesis, pero en un directorio aparte: no
toca tus proyectos ni el repo. Salida probada (recortada):

```text
== 1. herramientas: que estén y que ARRANQUEN
  ok   yasma
  ...
  ok   parche de yasma align aplicado
  ok   parche de memoria de tradeoff aplicado
== 3. recorte (trim.sh → yasma trim → cutadapt)
  ok   trim.sh verificar: la retención medida es la esperada
       gadmo_primario SRR9000001 retuvo 90.1%
== 4. alineamiento (align.sh → yasma align → bowtie)
  ok   las tres librerías alinean más del 90%
== 5. matriz (matriz.py → yasma tradeoff, pysam, ViennaRNA)
  ok   anotar primario: 40 loci
  ok   features primario: los reads por locus coinciden con YASMA
  ok   etiquetar primario: 13 positivos de 14 maduros
  ok   los positivos replican más que el resto
  ok   exportar deja afuera el duplicado
== 6. PU learning (loo_cv.py, scikit-learn)
  ok   loo_cv.py --self-test
(38 s)
TODO OK: la instalación de esta máquina corre el pipeline de punta a punta
```

Con `--conservar` deja el directorio de trabajo para que mires lo que produjo
cada etapa. Si falla, los logs de cada paso quedan en `<directorio>/logs/`.

**c) y d) Los docs y los notebooks:**

```bash
./scripts/check_docs.py
```

```bash
./scripts/validate_notebooks.py
```

**Si las cuatro dan verde, la instalación está completa.**

### 1.10 Dejar registrado el entorno exacto

Para la sección de métodos (y para poder reconstruirlo):

```bash
micromamba env export -n srna2 > srna2.lock.yml
```

Guardalo donde guardes las notas de métodos. Si querés versionarlo, la regla
del repo lo permite (es texto y sirve para reproducir). Fijate antes si ya
tenés un `environment.yml` en tu clon viejo (§1.6), para no tener dos fuentes
de verdad.

### 1.11 R (opcional)

Si vas a hacer el análisis en R (`docs/guia.md` §4), lo más simple es un
entorno aparte, **probado**:

```bash
micromamba create -y -n srna-r -c conda-forge \
  r-base r-ranger r-readr r-dplyr r-ggplot2
```

```bash
micromamba activate srna-r
```

Así quedó R 4.5.3. El ejemplo de bagging PU de `docs/guia.md` da exactamente
los mismos números con este R que con el de apt. Si preferís RStudio, apuntalo
al R de ese entorno, o instalá R del sistema y los paquetes con
`install.packages(c("ranger", "readr", "dplyr", "ggplot2"))`.

---

## 2. Cómo se organiza el trabajo local

### 2.1 Dónde queda cada cosa en el disco

Por defecto, **todo vive adentro del repo**, en carpetas que `.gitignore`
excluye. Nunca llegan a git:

```text
tesis/
├── scripts/  tests/  data/  docs/  notebooks/     ← código y registros (git)
├── sra_cache/<org>/<RUN>.sra                       ← drive_pull.sh sra <org>
├── genomes/<org>/<acc>.fna.gz  (+ .fna e índice)   ← drive_pull.sh genomas <org>
├── proyectos/<org>_<rol>/                          ← un proyecto YASMA por org y rol
│   ├── inputs.json          lo que YASMA lee
│   ├── recortadas.tsv       ledger del recorte (acumulativo)
│   ├── logs/tanda_NN.log    cutadapt, una por tanda
│   ├── trim/<RUN>.t.fq.gz   lecturas recortadas
│   ├── genome -> $GENOMES_DIR/<org>      (symlink: el índice se comparte)
│   ├── align/alignment.bam  + library_stats.txt, log.txt
│   └── alineado.tsv         contra qué genoma y con qué parámetros
├── bams/<org>/<rol>.bam                            ← hard link al de arriba; drive_push.sh bam
└── features/  models/  figures/                    ← otras fases de Drive
```

Si querés la data en otro disco (por ejemplo uno externo), mové la raíz con
`LOCAL_ROOT`, que usan todos los scripts:

```bash
export LOCAL_ROOT=/media/disco_grande/tesis_data
```

Ponelo en tu `~/.bashrc` si va a ser siempre así. `PROY_DIR`, `GENOMES_DIR` y
`BAM_DIR` se pueden mover por separado, pero `PROY_DIR` y `BAM_DIR` conviene
que estén **en el mismo disco**: el BAM se enlaza con `ln`, y entre discos
distintos se copia (el doble de espacio).

### 2.2 Las variables de entorno

Todas tienen un valor por defecto que sirve. Solo las tocás si querés otra
cosa.

| variable | default | quién la lee | para qué |
| :-- | :-- | :-- | :-- |
| `LOCAL_ROOT` | la raíz del repo | todos | dónde vive la data local |
| `SRA_DEST` | `$LOCAL_ROOT/sra_cache` | trim.sh | dónde buscar los `.sra` |
| `PROY_DIR` | `$LOCAL_ROOT/proyectos` | trim.sh, align.sh | los proyectos YASMA |
| `GENOMES_DIR` | `$LOCAL_ROOT/genomes` | align.sh | genomas e índices |
| `BAM_DIR` | `$LOCAL_ROOT/bams` | align.sh | de donde sube `drive_push.sh` |
| `CORES` | `nproc` | trim.sh, align.sh | hilos de cutadapt y bowtie |
| `PRESUPUESTO_GB` | 40 | trim.sh | fastq sin recortar por tanda (el pico es ~2×) |
| `SOLAPAR` | 1 | trim.sh | volcar la tanda siguiente mientras se recorta (0 = no) |
| `FORZAR` | 0 | align.sh | 1 = re-alinear aunque el BAM esté al día |
| `MANIFEST`, `ADAPTADORES_TSV`, `EXTREMOS_TSV`, `GENOMAS_LEDGER` | los de `data/` | trim.sh, align.sh | las tablas; solo se cambian para pruebas |
| `DRIVE_REMOTE`, `DRIVE_ROOT` | `gdrive-tesis`, `tesis` | drive_*.sh | el remoto de rclone |

En macOS `nproc` no existe sin coreutils, y `CORES` caería a **1**. Con el
entorno de §1.4 sí existe; si no, `export CORES=$(sysctl -n hw.ncpu)`.

### 2.3 La regla de siempre: código a git, data a Drive

Vale igual que en Colab (ver `CLAUDE.md`):

| va a git | va a Drive (con `drive_push.sh`) |
| :-- | :-- |
| scripts, tests, docs | `.sra`, genomas, BAMs |
| `data/*.tsv` (ledgers) | anotaciones YASMA |
| | matrices de features, modelos, figuras pesadas |

En tu máquina hay un riesgo que en Colab no había: **`git add -A` desde la raíz
del repo**. El `.gitignore` cubre las carpetas de data, pero una carpeta nueva
con otro nombre no. **Agregá siempre por nombre:**

```bash
git add data/alineamientos.tsv
```

y mirá `git status` antes de cada commit.

### 2.4 Corridas largas: que no mueran si cerrás la terminal

Un alineamiento de horas se corta si se cierra la terminal o se cae la conexión
SSH. Usá `tmux`:

```bash
tmux new -s alinear
micromamba activate srna2
cd ~/tesis
./scripts/align.sh correr galga/duplicado 2>&1 | tee logs_galga_dup.log
```

- **Ctrl-b** y después **d** te despega: la corrida sigue.
- Para volver: `tmux attach -t alinear`.
- Los `*.log` están en `.gitignore`.

Sin tmux, la alternativa es:

```bash
nohup ./scripts/align.sh correr galga/duplicado > galga_dup.log 2>&1 &
```

y seguís el log con `tail -f galga_dup.log`.

**Para cortar una corrida a mano**, matá también a los hijos. Si no, quedan
huérfanos escribiendo el mismo BAM (es una de las trampas de `CLAUDE.md`):

```bash
pkill -f "yasma align"; pkill -f bowtie-align-s
pkill -f fasterq-dump;  pkill -f cutadapt;  pkill -f samtools
```

Después, re-correr el mismo comando retoma: el recorte es idempotente (saltea
lo que ya está en `recortadas.tsv`) y el alineamiento rehace el proyecto
entero, porque un proyecto no se puede partir (ver `CLAUDE.md`).

### 2.5 Qué está hecho y qué falta

- **Git** sabe qué se registró: `data/alineamientos.tsv` (BAMs) y
  `data/matrices.tsv` (matrices).
- **Drive** sabe qué existe de verdad. Hubo proyectos que llegaron a Drive sin
  que su fila llegara a git. Para mirar Drive desde tu máquina:

```bash
rclone lsf gdrive-tesis:tesis/10_bam/ --recursive
```

```bash
rclone lsf gdrive-tesis:tesis/40_features/ --recursive
```

- **Tu disco**: `./scripts/trim.sh estado` y `./scripts/align.sh estado`
  dicen qué hay en **esta** máquina, no en Drive.

---

## 3. Correr el pipeline, etapa por etapa

Todos los comandos asumen el entorno activado (`micromamba activate srna2`) y
que estás parado en la raíz del repo. El filtro es un organismo (`gadmo`) o un
proyecto (`gadmo/primario`). Las salidas de ejemplo son **reales**, de la
prueba de humo.

### 3.1 Traer la data de un organismo

`drive_pull.sh` siempre muestra primero qué haría (dry-run). Recién baja con
`--go`.

```bash
./scripts/drive_pull.sh sra gadmo
```

```bash
./scripts/drive_pull.sh sra gadmo --go
```

```bash
./scripts/drive_pull.sh genomas gadmo --go
```

Los `.sra` quedan en `sra_cache/gadmo/` y el genoma en `genomes/gadmo/`, que es
justo donde los buscan `trim.sh` y `align.sh` (`tests/test_rutas.sh` lo
garantiza).

### 3.2 Recortar

```bash
./scripts/trim.sh plan gadmo/primario
```

Muestra qué va a hacer: corrida, adaptador, corte de extremos y estado.
`FALTA el .sra` quiere decir que te faltó §3.1.

```bash
./scripts/trim.sh correr gadmo/primario
```

Vuelca cada `.sra` a fastq por tandas de `PRESUPUESTO_GB`, recorta con
`yasma trim` y borra el fastq sin recortar al terminar cada tanda.

```bash
./scripts/trim.sh verificar gadmo/primario
```

**Este paso no es opcional.** Recortar con el adaptador equivocado **no falla**:
deja el fichero casi vacío y todo sigue en verde. `verificar` compara la
retención medida contra la esperada de `data/adaptadores.tsv`:

```text
PROYECTO           BIOPROJECT     CORRIDA        READS_IN  READS_OUT      MEDIDA  ESPERA  VEREDICTO
gadmo_primario     PRJDEMO1       SRR9000001        48635      42748       87.9%     89%  ok
gadmo_primario     PRJDEMO1       SRR9000002        40227      35800       89.0%     89%  ok

3 corridas verificadas, ninguna desviada
```

- **`VACIA`**: retuvo menos del 5%.
- **`DESVIADA`**: se aleja más de 15 puntos de lo esperado.
- **`EXTREMOS DESACTUALIZADOS`**: se recortó antes de que existiera su fila de
  corte 4N.

Qué hacer con cada uno está en §5.3.

```bash
./scripts/trim.sh estado
```

Muestra, para todos los proyectos, cuántas corridas hay recortadas y cuántas
faltan.

### 3.3 Alinear

```bash
./scripts/align.sh genoma gadmo
```

Hace tres cosas:

1. Verifica el sha256 del `.fna.gz` contra `data/genomas.sha256`.
2. Lo descomprime (pysam no lee gzip plano).
3. Construye el índice de bowtie con todos los núcleos.

Lo hace una vez por organismo. En `galga` el índice tarda del orden de una hora.

```text
   gadmo  DEMO_000001.1  sha256 ok
   descomprimiendo DEMO_000001.1.fna.gz (pysam no lee gzip plano)
           índice bowtie: construyendo (--offrate 3, 4 hilos)...
           RAM de yasma align: ~0.0 GB (786000 bases x 10 B)
```

```bash
./scripts/align.sh plan gadmo
```

**Miralo antes de cada proyecto grande.** La columna `RAM_GB` es lo que va a
pedir, y si no entra en la RAM libre la fila dice `NO ENTRA EN RAM`:

```text
RAM libre  : 14.8 GB

PROYECTO           GENOMA             CORRIDAS RECORTADAS  RAM_GB  ESTADO
gadmo_primario     DEMO_000001.1             2          2     0.0  por alinear
```

(Con el genoma de juguete de la prueba es 0.0; con `galga` da ~9.8.)

```bash
./scripts/align.sh correr gadmo/primario
```

Alinea con `yasma align`. Antes de arrancar se niega en cuatro casos:

- falta el parche;
- el recorte está incompleto;
- alguna librería quedó vacía;
- el índice está a medio construir.

También avisa si la RAM no alcanza.

```bash
./scripts/align.sh verificar gadmo/primario
```

**Tampoco es opcional.** Alinear contra el genoma equivocado sale con código 0
y un BAM bien escrito: lo único que lo delata es la fracción alineada.

```text
PROYECTO           CORRIDA           READS    ALIN  SIN_AL    >m50   FILTR  VEREDICTO
gadmo_primario     SRR9000001        42748  100.0%    0.0%    0.0%    0.0%  ok
```

Qué dice cada columna:

| columna | qué mide | si sale mal |
| :-- | :-- | :-- |
| `ALIN` | reads colocados | `MUY BAJA` por debajo del 10% |
| `SIN_AL` | reads que no alinean en ninguna parte | reads de otro organismo |
| `>m50` | reads que se pasan de `-m 50` | genoma repetitivo, tRFs |
| `FILTR` | reads filtrados al alinear | ventana 15-50 o reads con N |

**Mirá los números, no solo el veredicto.** Un `ok` al lado de 67% sin alinear
(`sclsc_duplicado`) es un hallazgo. Dónde mirar después está en §5.4.

```bash
./scripts/align.sh ledger
```

Junta los `alineado.tsv` de tus proyectos en `data/alineamientos.tsv`,
**conservando** las filas de sesiones anteriores. Ese fichero sí va a git: es
el único registro de contra qué genoma se alineó cada BAM.

**Tu propio s/M.** El tiempo por millón de reads de tu máquina sale de:
segundos de reloj de `correr` ÷ (reads del BAM en millones). Los reads están
en la columna `READS` de `verificar`. Anotalo: con eso estimás el resto
(`scripts/reparto.py --nucleos N` hace las cuentas si cargás la fila en
`data/calibracion.tsv`).

### 3.4 Subir a Drive y registrar en git

```bash
./scripts/drive_push.sh bam gadmo
```

```bash
./scripts/drive_push.sh bam gadmo --go
```

Sube `bams/gadmo/` a `tesis/10_bam/gadmo/`. Compara por checksum, no por
tamaño.

```bash
git add data/alineamientos.tsv
git commit -m "gadmo/primario alineado en local"
git push
```

### 3.5 Los casos especiales que ya se conocen

| proyecto | qué tiene | qué hacer |
| :-- | :-- | :-- |
| `rhirr/duplicado` | **kit 4N**: 4 bases inventadas en cada punta; sin cortar alinea 0.17% | `./scripts/align.sh prueba rhirr/duplicado` toma una muestra de cada corrida (necesita sus `.sra` y el genoma de `rhirr`, no el proyecto alineado) y escribe `data/extremos.tsv`. Después `trim.sh correr rhirr/duplicado` re-recorta solo lo que cambió, y recién ahí se alinea. Medir también `rhirr/primario` y `cloro/duplicado` (inserto modal alto). |
| `gadmo/duplicado` | **kit mixto**: 6 de 12 corridas venían ya recortadas | ya resuelto con filas por corrida en `data/adaptadores.tsv`. Si otro proyecto da `VACIA` en algunas corridas, ver §5.3. |
| `cloro/primario` | todo **PRE-TRIMMED** | `yasma trim` no lo filtra; el filtro 15-50 lo aplica `yasma align`. Su fastq no se borra (se guarda comprimido). |
| `galga/*` | **~9.8 GB de RAM** | mirá `align.sh plan` antes; en WSL subí `memory=` (§1.1). |
| `sclsc/primario` | comprobación pendiente | alinearlo dice si el 67% sin alinear del duplicado es del experimento (*in planta*) o del pipeline. |

### 3.6 Liberar disco al terminar un organismo

```bash
./scripts/drive_pull.sh purge sra gadmo --go
```

Borra la copia **local**; Drive no se toca.

- Para `sra` y `genomas` borra sin comparar contra Drive, porque Drive es la
  fuente.
- Para `bam` y lo demás, primero compara por checksum y **se niega** si Drive
  no tiene todo lo local. Los proyectos de `proyectos/` se borran a mano
(`rm -rf proyectos/gadmo_primario`) **después** de que el BAM esté en Drive y
la fila en git.

### 3.7 Alternativa: la cola, con Drive montado

`scripts/cola.py` hace todo lo anterior solo, proyecto tras proyecto (es lo
que corre §8 de `20_alinear`). Necesita **Drive montado como carpeta**:

- Google Drive para escritorio en Windows o Mac;
- o en Linux, `rclone mount gdrive-tesis:tesis ~/drive_tesis --vfs-cache-mode writes`.

Una vez montado:

```bash
export SRA_DEST=~/drive_tesis/80_sra
./scripts/cola.py --drive ~/drive_tesis --max-horas 1000
```

Coordina con las máquinas de Colab por `90_claims/` y escribe la calibración
sola. Es más cómodo, pero lee los `.sra` por la red: el flujo de §3.1-§3.6
(traer, correr y subir de a un organismo) es más predecible.

### 3.8 La matriz de features

Para un proyecto alineado (el BAM puede venir de Drive):

```bash
./scripts/drive_pull.sh bam gadmo --go
FNA=$(./scripts/align.sh fasta gadmo)
mkdir -p trabajo
./scripts/matriz.py anotar bams/gadmo/primario.bam trabajo/anot_gadmo_primario
```

`align.sh fasta` verifica el genoma e imprime su ruta, sin construir el índice.
`anotar` corre `yasma tradeoff` sobre el BAM (exige el parche) y reporta la
memoria pico:

```text
  40 loci passing activated filter(s)
  70,598 reads (89.9%) in loci
memoria pico de tradeoff: 0.08 GB
40 loci anotados -> trabajo/anot_gadmo_primario/tradeoff/loci.txt
```

```bash
./scripts/matriz.py features trabajo/anot_gadmo_primario bams/gadmo/primario.bam \
  --org gadmo --rol primario --genoma "$FNA" -o trabajo/primario.matriz.tsv
```

Arma una fila por locus. Si los reads que cuenta no coinciden con los que
contó YASMA, **sale con error**: es la garantía de que se está mirando el
mismo BAM.

**La base de rRNA** se baja una vez (146 MB, verificada por sha256). Si ya está
en Drive, se trae con `drive_pull.sh features --go` y queda en
`features/rrna/`. Si no:

```bash
python3 -c "import sys, pathlib; sys.path.insert(0, 'scripts'); import matriz; \
print(matriz.obtener_rrna(pathlib.Path('trabajo/rrna'), pathlib.Path('features/rrna')))"
```

```bash
./scripts/matriz.py origen trabajo/primario.matriz.tsv --genoma "$FNA" \
  --rrna features/rrna/smr_v4.3_default_db.fasta
```

Marca cada locus `nuclear`, `rrna` u `organelo` y recalcula `log_rpm` sin
esos reads.

```bash
./scripts/matriz.py etiquetar trabajo/primario.matriz.tsv features/maduros/gadmo.fa
```

Agrega `y`: 1 si coincide con un maduro de MirGeneDB, 0 si **no está
etiquetado** (que no es lo mismo que negativo).

```text
14 maduros; 13 de 40 loci positivos (semilla 8, ≤1 mm, ±3 nt); 0 comparten semilla pero quedan afuera del umbral
```

Con el duplicado hecho igual, la réplica:

```bash
./scripts/matriz.py replica trabajo/primario.matriz.tsv trabajo/duplicado.matriz.tsv \
  -o trabajo/primario.replica.tsv
```

```text
                           loci   en el lugar   por secuencia
  positivos (y=1)            13        100.0%          100.0%
  sin etiquetar (y=0)        27         22.2%           37.0%
```

Exportar, para el modelo:

```bash
./scripts/matriz.py exportar trabajo/*.matriz.tsv -o trabajo/features_entrenamiento.tsv
```

Saca **solo los primarios de entrenamiento**, dice qué deja afuera, y se niega
a una matriz sin `origen`.

Para mirar las matrices en Excel:

```bash
./scripts/matriz.py excel trabajo/*.matriz.tsv -o trabajo/features.xlsx
```

Las matrices van a Drive (`40_features/<org>/<rol>.matriz.tsv`). Copialas a
`features/<org>/` y subilas:

```bash
./scripts/drive_push.sh features gadmo --go
```

**Registrá en git qué matriz se armó** (lo que hace §5 de `30_matriz`):

```bash
python3 -c "import sys; sys.path.insert(0, 'scripts'); import matriz; \
print(matriz.resumen_matriz('features/gadmo/primario.matriz.tsv'))"
```

Esa línea da `loci`, `positivos`, `features` y el `sha256`. Agregala como fila
en `data/matrices.tsv` (columnas `proyecto org rol loci positivos features
sha256 fecha_utc`) y commiteá.

### 3.9 El PU learning

Con las matrices de los **tres** organismos de entrenamiento (`gadmo`, `galga`,
`maggi`) etiquetadas y exportadas juntas:

```bash
./scripts/loo_cv.py trabajo/features_entrenamiento.tsv
```

```bash
./scripts/loo_cv.py trabajo/features_entrenamiento.tsv --metodo bagging_pu
```

Con menos de tres organismos todavía no mide transferencia: `exportar` lo
avisa. Mientras tanto, `./scripts/loo_cv.py --self-test` verifica la lógica.

---

## 4. Escribir tu propio código

### 4.1 El circuito con git

Trabajá en una rama, así lo que está andando no se rompe mientras probás:

```bash
git switch -c mi-cambio
```

Después editás, probás, y cuando está:

```bash
./tests/run_all.sh && ./scripts/check_docs.py && ./scripts/validate_notebooks.py
```

```bash
git add scripts/lo_que_tocaste.py tests/test_lo_que_tocaste.py
git commit -m "qué cambia y por qué"
git push -u origin mi-cambio
```

Y en GitHub abrís un pull request contra la rama por defecto, o lo mergeás
directo si trabajás sola/o.

**Para empujar desde tu máquina**, GitHub te pide credenciales. Lo más simple
es `gh auth login` (instalá `gh` desde cli.github.com) o un *token* de acceso
personal (*Settings → Developer settings → Fine-grained tokens*, con permiso
*Contents: read and write* sobre este repo), que pegás como contraseña. **No
lo escribas en ningún fichero del repo.**

### 4.2 Las convenciones del repo (y por qué)

- **Los scripts leen `data/` con un default y una variable para cambiarlo**
  (`MANIFEST="${MANIFEST:-$ROOT/data/srr_manifest.tsv}"`). Así los bancos y la
  prueba de humo corren sobre copias, sin tocar lo real.
- **Nada de rutas absolutas cableadas.** `tests/test_rutas.sh` grita si
  aparece `/home/<alguien>`. Las rutas salen de `scripts/_drive_lib.sh`.
- **Los parámetros van explícitos aunque coincidan con el default** (`-m 50`,
  `--min_length 15`). Un default que cambia de versión no avisa.
- **Lo que se mide se registra en un ledger de `data/`**, con su sha256 cuando
  es un fichero de Drive.
- **Un chequeo afirma sobre el valor que el programa usa, no sobre el texto
  que imprime.** Es la lección de `CLAUDE.md` que más se repite: un banco que
  mira el mensaje y no el dato no prueba nada.

### 4.3 Probar lo que escribís

Los bancos de `tests/` siguen siempre el mismo molde:

1. Un directorio temporal.
2. **Binarios falsos** en el `PATH` (un `prefetch` o un `yasma` que solo anota
   con qué lo llamaron).
3. El script de verdad.
4. Chequeos con `ok`/`mal`.

Para empezar uno nuevo, copiá el más parecido (por ejemplo
`tests/test_rutas.sh` para bash o `tests/test_reparto.py` para Python). Después
agregalo a la lista `BANCOS` de `tests/run_all.sh`.

**Y comprobá que tu banco sirve**: rompé el código a propósito y mirá que se
ponga rojo. Eso es `tests/mutar.py`. Agregá una entrada en `MUTACIONES` con el
fragmento a romper y corré solo las tuyas:

```bash
./tests/mutar.py "texto del nombre de tu mutación"
```

Tienen que salir `[OK]`. Un `[HUECO]` es un chequeo que falta.

**Ojo**: cada mutación corre los 28 bancos enteros (~1 min cada una). Correr
las ~260 son horas: filtrá por nombre.

### 4.4 Usar los scripts como librería

Los `.py` de `scripts/` se pueden importar. Ejemplo con la matriz, desde
Python o Jupyter, parado en la raíz del repo:

```python
import sys; sys.path.insert(0, "scripts")
import matriz, loo_cv
import pandas as pd

m = pd.read_csv("features/gadmo/primario.matriz.tsv", sep="\t")
m["y"].value_counts()                         # positivos vs no etiquetados
m.groupby("y")[matriz.FEATURES].median().T    # ¿qué features separan?
m[m.y == 1][["mayoritario", "y_ref", "y_mm", "y_dlen"]]   # con qué coincidió
m["origen"].value_counts()                    # nuclear / rrna / organelo
```

Para Jupyter:

```bash
micromamba install -y -n srna2 -c conda-forge jupyterlab
```

```bash
jupyter lab
```

En WSL, abrí en el navegador de Windows la URL con el token que imprime.

**Los notebooks de `notebooks/` son de Colab** (montan Drive con
`google.colab`) y no corren en tu máquina tal cual. Los tuyos ponelos en otra
carpeta (por ejemplo `analisis/`). Antes de commitearlos, sacales las salidas,
que pueden pesar mucho:

```bash
jupyter nbconvert --clear-output --inplace analisis/*.ipynb
```

### 4.5 En R

El punto de contacto es el TSV. `docs/guia.md` §4 trae el bagging PU traducido
y cómo mirar una matriz con `readr` y `dplyr`. Probado sobre una matriz real de
la prueba de humo:

```r
library(readr); library(dplyr)
m <- read_tsv("features/gadmo/primario.matriz.tsv", show_col_types = FALSE)
count(m, y)
m |> group_by(y) |> summarise(across(c(log_reads, frac_22, mfe), median))
```

En la matriz sintética, `frac_22` (0.69 contra 0.17) y `mfe` (−83 contra −40)
separan a los positivos del resto, como tiene que ser con miRNAs.

---

## 5. Troubleshooting

### 5.0 El método, antes que la tabla

1. **Leé el mensaje entero.** Casi todos los errores de los scripts dicen qué
   hacer (`Traelo con: ./scripts/drive_pull.sh genomas gadmo --go`).
2. **¿Es la instalación o son los datos?** Corré `./tests/humo.sh`.
   - Si **pasa**, tu instalación está bien y el problema es del proyecto.
   - Si **falla**, es la instalación: arreglala antes de tocar nada más.
3. **¿Es el código?** Corré `./tests/run_all.sh`. Si algo cambió en el repo y
   un banco se puso rojo, el problema está ahí.
4. **Mirá los números, no solo el veredicto** (§3.2 y §3.3).
5. **Buscá la palabra clave en `CLAUDE.md`** ("Trampas conocidas"): la mayoría
   de los problemas ya pasaron una vez y están explicados.
6. **Dónde están los logs:**

| etapa | log |
| :-- | :-- |
| recorte | `proyectos/<org>_<rol>/logs/tanda_NN.log` (uno por tanda) |
| recorte, YASMA | `trim/log.txt`, solo la **última** tanda: YASMA lo pisa |
| alineamiento | `proyectos/<org>_<rol>/align/log.txt` y `align/bowtie_errors/` |
| alineamiento, conteos | `align/library_stats.txt` |
| índice | `genomes/<org>/<acc>.build.log` |
| anotación | `<dir>/tradeoff/log.txt` |
| prueba de humo | el directorio que imprime, `logs/<paso>.log` |

7. **Para pedir ayuda** (a mí en otra sesión, o a quien sea), pasá:
   - el comando exacto y **toda** la salida;
   - el resultado de `git log --oneline -1`;
   - el de `micromamba list -n srna2 | grep -E "bowtie|cutadapt|sra-tools|viennarna|pysam|pandas"`;
   - y si `./tests/humo.sh` pasa o no.

### 5.1 Instalación

| síntoma | causa | solución |
| :-- | :-- | :-- |
| `micromamba: command not found` | la terminal no se reinició tras instalar | cerrala y abrila; o `eval "$(micromamba shell hook -s bash)"` |
| `yasma: command not found`, `no está yasma en el PATH` | el entorno no está activado | `micromamba activate srna2` (en cada terminal nueva) |
| `yasma --help` falla con `ModuleNotFoundError: No module named 'RNA'` | falta ViennaRNA: YASMA lo importa al arrancar, para **cualquier** subcomando | `micromamba install -n srna2 -c conda-forge -c bioconda viennarna` |
| `pip show yasma` dice 1.1.0 | el `pyproject.toml` del tag está mal numerado | normal. Vale lo que diga `yasma --help` (1.1.1) |
| `pip install …YASMA…` dice `requires a different Python` | el entorno no tiene Python ≥ 3.12 | revisá `python3 --version` con el entorno activado; recrealo con `python=3.12` |
| `pip install …YASMA…` dice `git: command not found` | pip clona con git | `sudo apt install git` |
| `micromamba create` falla con `nothing provides …` o `PackagesNotFoundError` | canales en otro orden, o un paquete que no existe para tu plataforma | usá el comando de §1.4 tal cual (conda-forge **antes** que bioconda, `--strict-channel-priority`). En Mac con chip Apple, si un paquete no aparece: `CONDA_SUBDIR=osx-64 micromamba create …` (corre con Rosetta) |
| `parche NO aplicado` / `falta el parche de yasma` / `falta el parche de memoria de yasma tradeoff` | se reinstaló YASMA, o nunca se aplicó | `./scripts/yasma_parche.py` y `python3 scripts/tradeoff_parche.py` |
| el parche **se niega** porque el fuente cambió | YASMA no es v1.1.1 | reinstalá con `@v1.1.1` exacto (§1.5). **No** fuerces el parche: está hecho para esa versión y aplicarlo a ciegas es peor que no tenerlo |
| `run_all.sh`: `test_drive_check.sh` con 2 fallas ("lo dice", "y como instalarlo") | versiones del repo anteriores a esta guía: el banco no aislaba el `rclone` real de tu máquina | arreglado en la rama de esta guía. Con un clon viejo, ignoralo |
| `run_all.sh` da menos chequeos que en otra máquina | los chequeos que necesitan pysam, ViennaRNA o YASMA de verdad se saltean si no están | no es un error: lo dicen con `AVISO`/`salteado`. Con el entorno activado y `YASMA_PYTHON` corren todos |
| en Mac: `sha256sum: command not found`, o awk/sed con errores raros | faltan las herramientas GNU | §1.4, solo macOS |

### 5.2 Drive y rclone

| síntoma | causa | solución |
| :-- | :-- | :-- |
| `drive_pull.sh` baja **0 ficheros** y sale con código 0 | scope `drive.file`, o `root_folder_id` más `DRIVE_ROOT=tesis` | `./scripts/drive_check.sh` dice cuál de los dos es (`docs/rclone.md` §3) |
| `Error 401: invalid_client` en el navegador | `client_id` cortado, con espacios, o intercambiado con el secret | `docs/rclone.md` §4b |
| `redirect_uri_mismatch` | el cliente OAuth es *Aplicación web* | recrealo como **Aplicación de escritorio** |
| `Acceso bloqueado` | la cuenta no está en *Usuarios de prueba* | agregala en la pantalla de consentimiento |
| `Token has been expired or revoked`, a los 7 días | la app está en modo *Testing* | `rclone config reconnect gdrive-tesis:`; para que no vuelva, pasá la app a *En producción* |
| `403 rateLimitExceeded` intermitente | el `client_id` compartido de rclone | creá el tuyo (`docs/rclone.md` §2) |
| `purge` **se niega** | lo local no está entero en Drive | subilo antes con `drive_push.sh <fase> <org> --go`. Es a propósito: para `bam` la copia local puede ser la única |

### 5.3 Recorte (`trim.sh`)

| síntoma | causa | solución |
| :-- | :-- | :-- |
| `FALTA el .sra: <RUN>` | no lo bajaste, o `SRA_DEST` apunta a otro lado | `./scripts/drive_pull.sh sra <org> --go` |
| `no está fasterq-dump` / `no está cutadapt` | el entorno no está activado | `micromamba activate srna2` |
| falla porque el proyecto no está en `adaptadores.tsv` | es **a propósito**: no recorta con un adaptador adivinado | medilo con `./scripts/fetch_runs.sh perfil --proyectos` y agregá la fila con `perfil --proyectos --tsv`. Necesita red a la ENA, que en tu máquina tenés |
| `VACIA` en **todas** las corridas de un proyecto | adaptador equivocado: cutadapt con `--trimmed-only` tira todo lo que no lo tiene | revisá la fila en `data/adaptadores.tsv`; volvé a perfilar el proyecto |
| `VACIA` en **algunas** corridas | el BioProject mezcla kits, o hay corridas ya recortadas (lo de `gadmo/duplicado`) | `./scripts/fetch_runs.sh perfil --corridas <org>/<rol>` mide cada una y emite filas por corrida. Pegalas en `data/adaptadores.tsv` y `./scripts/trim.sh rehacer <org>/<rol> RUN1 RUN2 …` |
| `DESVIADA ± N pts` | la retención difiere más de 15 puntos de la estimada | mirá `READS_IN`/`READS_OUT`. Si el inserto modal es raro, perfilá esa corrida. No siempre es un error: la estimación sale de 20 000 reads |
| `EXTREMOS DESACTUALIZADOS` | se recortó antes de que existiera la fila de corte 4N | `./scripts/trim.sh correr <org>/<rol>` lo rehace solo; `align.sh` se niega hasta entonces |
| una corrida "recortada" vuelve a aparecer como pendiente | se editó `inputs.json` o `recortadas.tsv` a mano | no los edites. `recortadas.tsv` es el registro acumulativo; `trim.sh` reescribe `inputs.json` |
| el disco se llena durante el volcado | tanda grande, o temporales de `fasterq-dump` | bajá `PRESUPUESTO_GB` (`PRESUPUESTO_GB=15 ./scripts/trim.sh correr …`); el pico es ~2×. Los temporales van a `proyectos/.tmp`; si cortaste a mitad, borralo |
| `trim/log.txt` solo tiene la última tanda | YASMA abre ese log con `"w"` | normal. Las estadísticas de todas las tandas están en `logs/tanda_NN.log` |

### 5.4 Alineamiento (`align.sh`)

| síntoma | causa | solución |
| :-- | :-- | :-- |
| `falta el genoma de <org>` | no está en `genomes/<org>/` | `./scripts/drive_pull.sh genomas <org> --go` |
| `el sha256 de … no coincide con el ledger` | descarga corrupta, u otro ensamblado | volvé a bajarlo de Drive. **Nunca** edites `data/genomas.sha256` para que pase: es el registro de contra qué se alineó |
| `no alineo contra un índice incompleto` | se cortó `bowtie-build` a la mitad | `./scripts/align.sh genoma <org>` lo rehace (detecta que falta `<acc>.indice_s`) |
| `no alineo un proyecto a medio recortar` | faltan corridas recortadas | `./scripts/trim.sh estado <org>/<rol>` y terminá el recorte |
| `no alineo un proyecto con librerías vacías` | alguna corrida retuvo menos del 5% | es el guardia de `gadmo/duplicado`. Arreglá el recorte (§5.3) |
| `no alineo un recorte que no corta lo que pide …extremos.tsv` | la fila 4N llegó después del recorte | `./scripts/trim.sh correr <org>/<rol>` |
| `RAM: … ESTO SE VA A QUEDAR SIN MEMORIA` | el genoma no entra en la RAM libre | cerrá programas, corré otro proyecto, o usá una máquina con más RAM. En WSL, subí `memory=` (§1.1) |
| `yasma align sin memoria`, `Killed`, código 137 | el sistema lo mató por memoria | igual que arriba. Fijate que el parche esté aplicado (`./scripts/yasma_parche.py --verificar`). Sin el parche, los proyectos con muchas librerías mueren al 96% |
| `MUY BAJA — ¿el genoma correcto?` | genoma equivocado, o **kit 4N** | si el genoma es el del ledger, probá `./scripts/align.sh prueba <org>/<rol>`: si cortando 4+4 nt sube a ~80%, es 4N (lo de `rhirr/duplicado`) |
| `ok, pero N% no alinea en ninguna parte` | reads de otro organismo (huésped, contaminación) | `align.sh verificar` corre `de_quien.py` solo. Si da miRNAs de planta en un hongo o animal, es el huésped (hipótesis de `sclsc/duplicado`) |
| `ok, pero N% se pasa de -m 50` | genoma repetitivo, tRFs | **no toques `-m`** sin mirar antes la distribución de largos. Ver `CLAUDE.md` |
| `FALTA: no tiene @RG en el BAM` | una corrida no llegó al BAM | revisá el recorte de esa corrida. `tradeoff` agrega por read group: si falta, desaparece en silencio |
| `ValueError: … is not in the subpath of …` | `yasma align` se corrió a mano con el genoma fuera del proyecto | usá `align.sh`, que enlaza `proyectos/<org>_<rol>/genome` |
| `OSError: error when opening file` (pysam) | se le pasó un `.fna.gz` | pysam no lee gzip plano. `align.sh genoma` descomprime solo |
| aviso de que copió el BAM en vez de enlazarlo | `BAM_DIR` en otro disco que `PROY_DIR`, o `/mnt/c` en WSL | ponelos en el mismo disco Linux; si no, el BAM ocupa el doble |
| `align.sh plan` con `RAM_GB 0.0` en todo y `unbound variable` | bug de versiones anteriores a esta guía | arreglado en esta rama. Con un clon viejo, `align.sh correr` igual mide bien la RAM; `plan` no |

### 5.5 La matriz (`matriz.py`)

| síntoma | causa | solución |
| :-- | :-- | :-- |
| `falta el parche de memoria de yasma tradeoff` | YASMA reinstalado o sin parchar | `python3 scripts/tradeoff_parche.py` |
| `yasma tradeoff se quedó sin memoria (SIGKILL…)` | RAM insuficiente aun con el parche | `galga` ronda ~9 GB antes de contar reads; probalo en una máquina con más RAM |
| `… no tiene índice (.bai)` | el `.bai` no bajó con el BAM | `samtools index <bam>`, o bajá el `.bai` de Drive |
| `el genoma … no tiene N secuencias del BAM` | `--genoma` no es el ensamblado con el que se alineó | usá `FNA=$(./scripts/align.sh fasta <org>)` |
| `features` termina con error: reads distintos de YASMA | la anotación es de otro BAM, o el BAM cambió | volvé a anotar ese mismo BAM (`anotar`), o borrá la anotación vieja |
| `la cabecera no es la de YASMA v1.1.1` | otra versión de YASMA | reinstalá `@v1.1.1` (§1.5) |
| `esperaba un loci.txt en …` | el directorio de anotación está vacío o hay más de un `tradeoff*/` | usá un directorio limpio por proyecto |
| `exportar` se niega: falta `origen` | la matriz no pasó por `origen` | corré `matriz.py origen` (§3.8) y después `exportar` de nuevo |
| `etiquetar` da **0 positivos** | el FASTA de maduros no es un FASTA (una página HTML, por ejemplo) | mirá las primeras líneas del `.fa`. `matriz.validar_maduros` lo detecta (es lo que usa §3 de `30_matriz`) |
| `replica`: `AVISO: no encontré los dos ensamblados…` | no encontró `data/alineamientos.tsv` con los dos proyectos | pasá `--alineamientos data/alineamientos.tsv` con las filas de los dos (§3.3, `align.sh ledger`) |
| `replica`: `… se alineó contra A y el duplicado contra B` | los dos BAMs son de ensamblados distintos | las coordenadas no son comparables: re-alineá uno |
| `excel`: `ModuleNotFoundError: openpyxl` | no está en el entorno | `micromamba install -n srna2 -c conda-forge openpyxl` |
| `loo_cv.py`: `falta la columna 'org'` | se le pasó una matriz en vez de lo exportado | pasale `features_entrenamiento.tsv` (de `exportar`) |

### 5.6 Git

| síntoma | causa | solución |
| :-- | :-- | :-- |
| `git status` muestra cientos de ficheros nuevos | una carpeta de data con un nombre que `.gitignore` no cubre | no la agregues. Mové la data bajo `LOCAL_ROOT` o agregá la carpeta al `.gitignore` |
| `push` rechazado (`fetch first`) | hay commits en GitHub que no tenés (por ejemplo, de Colab) | `git pull --rebase` y de nuevo `git push`. Si hay conflicto en un `data/*.tsv`, conservá las filas de los dos lados |
| `Authentication failed` | GitHub no acepta tu contraseña para git | token personal o `gh auth login` (§4.1) |
| commiteaste algo pesado por error | — | si todavía no empujaste: `git reset HEAD~1` y sacalo. Si ya empujaste, avisá antes de hacer nada: reescribir historia publicada tiene consecuencias |

---

## 6. Chuleta

```bash
# cada terminal nueva
micromamba activate srna2 && cd ~/tesis

# ¿anda todo?
./tests/humo.sh                        # instalación, de punta a punta (~40 s)
./tests/run_all.sh                     # lógica (~1 min)

# un organismo, de punta a punta
./scripts/drive_pull.sh sra ORG --go
./scripts/drive_pull.sh genomas ORG --go
./scripts/trim.sh correr ORG/ROL   && ./scripts/trim.sh verificar ORG/ROL
./scripts/align.sh genoma ORG      && ./scripts/align.sh plan ORG
./scripts/align.sh correr ORG/ROL  && ./scripts/align.sh verificar ORG/ROL
./scripts/align.sh ledger
./scripts/drive_push.sh bam ORG --go
git add data/alineamientos.tsv
git commit -m "ORG/ROL alineado" && git push
./scripts/drive_pull.sh purge sra ORG --go

# la matriz de un proyecto
FNA=$(./scripts/align.sh fasta ORG)
./scripts/matriz.py anotar   bams/ORG/ROL.bam trabajo/anot_ORG_ROL
./scripts/matriz.py features trabajo/anot_ORG_ROL bams/ORG/ROL.bam \
    --org ORG --rol ROL --genoma "$FNA" -o trabajo/ROL.matriz.tsv
./scripts/matriz.py origen   trabajo/ROL.matriz.tsv --genoma "$FNA" \
    --rrna features/rrna/smr_v4.3_default_db.fasta
./scripts/matriz.py etiquetar trabajo/ROL.matriz.tsv features/maduros/ORG.fa

# estado
./scripts/trim.sh estado   ;  ./scripts/align.sh estado
rclone lsf gdrive-tesis:tesis/10_bam/ --recursive

# antes de cada push
./tests/run_all.sh && ./scripts/check_docs.py && ./scripts/validate_notebooks.py
```

ORG: `rhirr sclsc cloro phypa prupe maldo gadmo galga maggi` · ROL: `primario duplicado`
