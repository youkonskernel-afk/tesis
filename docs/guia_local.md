# Guía de trabajo local en tu Mac: instalar, correr y resolver problemas

Escrita el 2026-11-30 para trabajar en tu Mac en vez de Colab. Complementa a
`docs/guia.md`, que explica **qué** es cada cosa. Esta explica **cómo hacerla
andar** y qué hacer cuando no anda.

**Qué se probó y cómo — leelo, importa.** Esta guía se escribió sin un Mac a
mano. Lo que sí se hizo:

- **Probado de verdad, en Linux:**
    - la instalación de cero siguiendo esta guía;
    - los 28 bancos de pruebas;
    - el pipeline completo con herramientas reales sobre datos sintéticos
      (`tests/humo.sh`).
- **Verificado para Mac, sin un Mac:**
    - el entorno **resuelve** para Apple Silicon (desde macOS 11) y para Intel
      (desde 10.15), con las **mismas versiones** que se probaron;
    - los paquetes de Mac traen todos los binarios que usan los scripts;
    - con el juego de herramientas del Mac (bash 5.3 y awk, sed, grep y coreutils
      de GNU) pasan los 28 bancos y la prueba de humo.
- **Arreglado para Mac:**
    - el chequeo de RAM no existía en macOS: ahora usa `vm_stat`;
    - la memoria pico salía 1024 veces más grande;
    - la prueba de humo ahora detecta las trampas del Mac (§0.3).

**Lo primero que vas a hacer en tu Mac, después de instalar, es correr
`./tests/humo.sh` (§1.9).** Si da `TODO OK`, todo lo de esta guía vale tal
cual. Si algo falla, la §5.1 cubre lo esperable en un Mac.

[TOC]

---

## 0. Antes de empezar

### 0.1 Qué cambia respecto de Colab

| | Colab | tu Mac |
| :-- | :-- | :-- |
| instalar herramientas | cada sesión, con la celda *Herramientas* | **una vez**, en el entorno `srna2` |
| la data | Drive montado en `/content/drive` | se **trae y se sube** con `rclone` (`drive_pull.sh` y `drive_push.sh`) |
| el disco | efímero, se borra al cerrar | persistente: **vos** decidís cuándo borrar |
| la RAM | ~11.4 GB disponibles (Free) | la de tu Mac; con 16 GB entra `galga` |
| cortes | la sesión muere a las ~12 h | no hay cortes, salvo que el Mac **se duerma** (§2.4) |
| empujar a git | `colab_git.py` y un token en Secrets | `git` normal |
| las celdas | hacen de interfaz sobre los scripts | llamás a los **mismos scripts** desde la Terminal |

Lo importante: **los notebooks no tienen lógica propia**. Cada celda llama a
`scripts/trim.sh`, `scripts/align.sh` o `scripts/matriz.py`. En tu Mac llamás
a esos mismos scripts desde la Terminal y el resultado es idéntico.

### 0.2 Tu Mac: qué chip, cuánta RAM, cuánto disco

Mirá tu Mac en el menú  → **Acerca de esta Mac**, o en la Terminal:

```bash
uname -m
```

```bash
sysctl -n hw.memsize | awk '{printf "%.0f GB de RAM\n", $1/1073741824}'
```

```bash
df -h ~
```

`uname -m` dice **`arm64`** en un Mac con chip Apple (M1, M2, M3, M4) y
**`x86_64`** en uno con Intel. Los dos sirven. En Apple Silicon todo corre
nativo, sin Rosetta.

**RAM: la decide el genoma, no la cantidad de reads.** `yasma align` arma una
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

Qué entra según la RAM de tu Mac:

- **8 GB:** hasta `phypa` (4.4 GB) va holgado. `maggi`, `maldo` y `gadmo`
  (5-6 GB) entran con poco más abierto. `galga` no.
- **16 GB:** entra `galga`, con poco más abierto.
- **24 GB o más:** sobra.

**En un Mac, pasarse de RAM no suele matar el proceso como en Linux: lo vuelve
lento.** macOS comprime memoria y usa el disco como swap. Mirá **Monitor de
Actividad → Memoria → Presión de memoria**:

- **verde** está bien;
- **amarilla** es tolerable;
- **roja** sostenida quiere decir que el proyecto no entra cómodo. Va a tardar
  muchísimo más y conviene cerrar todo lo demás o correrlo en otra máquina.

`align.sh plan` te dice para cada proyecto cuánta RAM pide y cuánta hay libre
(§3.3).

**Disco.** El pico de un proyecto es más o menos:

- los `.sra` del organismo;
- más el recortado (~33 bytes por read);
- más **dos veces** el BAM (~20 bytes por read), porque se ordena antes de
  borrar el sin ordenar;
- y, mientras se recorta, hasta 2 × `PRESUPUESTO_GB` de fastq sin recortar (40
  GB por defecto).

`galga_duplicado`, el más grande, son **~80 GB de pico más sus `.sra`**. Los
Mac suelen traer 256-512 GB de disco interno, así que **un SSD externo es lo más
cómodo**, y tiene que estar formateado en **APFS** (§1.11).

**Núcleos.** bowtie usa todos (`nproc` cuenta también los de eficiencia de
Apple Silicon), pero partes de `yasma align` corren en un solo hilo: más
núcleos acortan, no dividen.

**Tiempo de referencia** (Colab Free, 2 núcleos, de `data/calibracion.tsv`):

- ~105-116 segundos por millón de reads recortados;
- `galga_duplicado` ~25 h.

En tu Mac va a ser distinto: el primer proyecto que alinees te da tu número
(§3.3).

### 0.3 Las cinco diferencias del Mac que importan

Los scripts son de bash y se escribieron para Linux. En un Mac hay cinco
cosas que cambian, y esta guía las resuelve así:

| # | qué trae macOS | qué rompe | cómo se resuelve |
| :-- | :-- | :-- | :-- |
| 1 | **bash 3.2** (de 2007) | `trim.sh` usa arreglos asociativos (`declare -A`) y muere en su primera línea | el entorno trae bash 5.3, y **el entorno tiene que estar activado** siempre (§1.4) |
| 2 | `awk`, `sed`, `grep` **de BSD**; sin `sha256sum` ni `nproc` | sin `sha256sum` no se verifica el genoma; sin `nproc` los scripts usan 1 núcleo; awk y sed de BSD fallan distinto | el entorno trae los de GNU (§1.4) |
| 3 | **zsh** como shell | pegar una línea con `# comentario` da `command not found: #` | `setopt interactivecomments` (§1.2) |
| 4 | **se duerme** solo | una corrida de horas se congela | `caffeinate` (§2.4) |
| 5 | **iCloud, Spotlight y Time Machine** | iCloud intenta subir cientos de GB; Spotlight indexa BAMs | la data va a una carpeta que ninguno de los tres toca (§1.11) |

`tests/humo.sh` comprueba los puntos 1 y 2 antes de correr nada.

### 0.4 El orden de esta guía

| sección | qué hacés ahí | cuándo |
| :-- | :-- | :-- |
| §1 | instalar en tu Mac | una sola vez, ~30 minutos |
| §2 | entender cómo se organiza el trabajo local | antes de correr nada |
| §3 | correr cada etapa, con la salida que tenés que ver | cada vez que trabajes |
| §4 | escribir tu propio código sin romper lo que anda | cuando empieces a programar |
| §5 | troubleshooting por síntoma (§5.1: lo propio del Mac) | cuando algo falle |
| §6 | chuleta de comandos | para tenerla a mano |
| Apéndice A | si algún día trabajás en Linux o Windows | — |

---

## 1. Instalación en tu Mac (una sola vez)

Todo se hace en la app **Terminal** (Aplicaciones → Utilidades → Terminal).

### 1.1 Herramientas de Apple y Homebrew

Las herramientas de línea de comandos de Apple traen `git` y el compilador:

```bash
xcode-select --install
```

Se abre una ventana: aceptá y esperá a que termine. Si dice que ya están
instaladas, seguí.

[Homebrew](https://brew.sh) es el instalador de programas de la Terminal:

```bash
/bin/bash -c "$(curl -fsSL https://raw.githubusercontent.com/Homebrew/install/HEAD/install.sh)"
```

**Al terminar imprime *Next steps* con dos comandos** para agregar `brew` al
`PATH` (en Apple Silicon queda en `/opt/homebrew`). Copialos y corrélos tal
cual; si no, `brew` no se encuentra. Comprobá:

```bash
brew --version
```

Con Homebrew, tmux (para que las corridas largas sobrevivan, §2.4) y rclone
(para Drive, §1.8):

```bash
brew install tmux rclone
```

### 1.2 zsh: un ajuste

macOS usa **zsh** como shell. Por defecto, zsh no entiende `#` como comentario
cuando pegás comandos, y varias líneas de esta guía traen uno:

```bash
echo 'setopt interactivecomments' >> ~/.zshrc
source ~/.zshrc
```

### 1.3 micromamba

micromamba es un gestor de entornos (como conda, pero chico y rápido). Instala
bowtie, cutadapt, sra-tools, ViennaRNA, Python 3.12 y las herramientas GNU en un
entorno aislado, sin tocar el sistema.

```bash
"${SHELL}" <(curl -L micro.mamba.pm/install.sh)
```

Acepta los valores por defecto y respondé **yes** a *"Init shell?"*. Después:

```bash
source ~/.zshrc
micromamba --version
```

(También existe `brew install micromamba`, pero después hay que inicializar el
shell a mano. El instalador oficial lo hace solo.)

### 1.4 El entorno `srna2`

Este es **el comando**. Se llama `srna2` porque YASMA exige Python ≥ 3.12. La
última línea es la del Mac: bash moderno y las herramientas GNU.

```bash
micromamba create -y -n srna2 -c conda-forge -c bioconda --strict-channel-priority \
  python=3.12 bowtie=1.3.1 cutadapt samtools sra-tools \
  pysam viennarna pybigwig numpy pandas scikit-learn openpyxl \
  click click-option-group levenshtein pprintpp jq pigz \
  bash coreutils gawk sed grep findutils
```

Para qué está cada cosa:

| paquete | lo usa |
| :-- | :-- |
| `bowtie=1.3.1` | `yasma align` (bowtie **1**, no bowtie2) |
| `cutadapt` | `yasma trim` lo envuelve; `trim.sh` lo llama directo para los kits 4N |
| `sra-tools` | `fasterq-dump` vuelca los `.sra`; `latf-load` y `kar` los usa la prueba de humo |
| `viennarna` | YASMA no arranca sin él (`import RNA`), y la matriz pliega con él |
| `pysam`, `pybigwig`, `click*`, `levenshtein`, `pprintpp` | dependencias de YASMA |
| `numpy`, `pandas`, `scikit-learn`, `openpyxl` | la matriz, el Excel y el PU learning |
| `samtools` | ningún script lo exige; sirve para mirar BAMs a mano (§5) |
| `jq`, `pigz` | `fetch_runs.sh` y la compresión de las PRE-TRIMMED |
| **`bash coreutils gawk sed grep findutils`** | **las diferencias 1 y 2 de §0.3**: bash 5.3, `sha256sum`, `nproc` y awk/sed/grep de GNU |

Qué se verificó de este comando:

- **Resuelve en Apple Silicon** (macOS 11 o más nuevo) **y en Intel**, con
  estas versiones, las mismas que se probaron en Linux:

  | paquete | versión |
  | :-- | :-- |
  | python | 3.12.16 |
  | bowtie | 1.3.1 |
  | cutadapt | 5.2 |
  | sra-tools | 3.4.1 |
  | viennarna | 2.8.0 |
  | pysam | 0.24.1 |
  | numpy | 2.5.5 |
  | pandas | 3.1.1 |
  | scikit-learn | 1.9.1 |
  | bash | 5.3 |
  | gawk | 5.4 |
  | sed | 4.10 |
  | grep | 3.12 |
  | coreutils | 9.12 |

- Los paquetes de Mac traen `latf-load`, `kar`, `fasterq-dump`,
  `bowtie-align-s` y `bowtie-build-s`.
- YASMA v1.1.1 funcionó sin problemas con pandas 3.

Activá el entorno. **Esto se hace cada vez que abrís una Terminal para
trabajar**:

```bash
micromamba activate srna2
```

El prompt pasa a empezar con `(srna2)`. Comprobá que el bash y el awk sean los
del entorno:

```bash
bash --version | head -1
```

```bash
awk --version | head -1
```

Tienen que decir `GNU bash, version 5.3…` y `GNU Awk 5.4…`.

**Por qué siempre activado:** los scripts empiezan con `#!/usr/bin/env bash`,
que usa el primer `bash` del `PATH`. Con el entorno activado es el 5.3; sin él,
es el 3.2 de macOS, y `trim.sh` muere con `declare: -A: invalid option`.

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
versión que vale es la del `--help`. Comprobado así con esta instalación.

### 1.6 El código

Clonalo en tu carpeta de usuario, **no** en Documentos ni en el Escritorio. Si
tenés activado *Escritorio y Documentos* de iCloud Drive, iCloud intentaría
subir todo lo que caiga ahí.

```bash
cd ~
git clone https://github.com/youkonskernel-afk/tesis.git
cd tesis
git branch --show-current
```

**La rama que baja `git clone` es `claude/github-google-drive-setup-cwapri`**,
que es la rama por defecto del repo y la que tiene el proyecto.

**Esta guía, `tests/humo.sh` y los arreglos para Mac** llegaron en la rama
`claude/festive-feynman-g6y6sr`. Mientras no esté mergeada a la rama por
defecto, traela así:

```bash
git fetch origin claude/festive-feynman-g6y6sr
git switch claude/festive-feynman-g6y6sr
```

En GitHub también hay una `main` y una `master`, pero **no tienen el
proyecto**: son restos de los bancos de pruebas que llegaron al repo real el
2026-09-23.

- `main` tiene el escenario "con token y origin local" de
  `tests/test_colab_git.py`.
- `master` tiene los datos falsos de `tests/test_celda4.py`: organismos `aa` y
  `bb`, y md5 `aaaa…`.

**No partas de ellas.** Si querés que la rama principal se llame `main`, es una
decisión tuya en GitHub (*Settings → Branches*), y antes hay que sacar esa
`main` de pruebas.

**Si ya tenías un clon viejo en tu Mac**, mirá qué tiene que GitHub no:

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
  parche muere en cualquier genoma grande.

Con el entorno activado, parado en la raíz del repo:

```bash
./scripts/yasma_parche.py
```

```bash
python3 scripts/tradeoff_parche.py
```

Salida esperada:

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

Ya lo instalaste con brew (§1.1). Configurarlo está en `docs/rclone.md`.
Resumen:

1. **Crear tu propio `client_id`** de Google. No te lo saltees: el compartido
   está saturado y da `403`.
2. **`rclone config`** con:
    - el remoto llamado **`gdrive-tesis`**;
    - tipo `drive`;
    - **scope `drive`** (no `drive.file`);
    - **sin** `root_folder_id`.
3. **Verificar:**

```bash
./scripts/drive_check.sh
```

Tiene que terminar en `TODO OK`. Es el único chequeo que distingue los dos
errores que **no dan error** (scope equivocado y `root_folder_id`), en los que
`drive_pull.sh` baja cero ficheros y sale con código 0.

### 1.9 Comprobar que todo anda

Con el entorno activado y parado en la raíz del repo, de lo más barato a lo más
completo.

**a) Los bancos de lógica** (sin red, con binarios falsos, ~1 minuto):

```bash
./tests/run_all.sh
```

Esperado: `28 bancos, … chequeos: … ok, 0 fallas`. Con el entorno activado
corren algunos más que sin él (los que necesitan pysam y ViennaRNA de verdad).
Para incluir también la comparación del parche contra el `tradeoff` original:

```bash
YASMA_PYTHON="$(command -v python3)" ./tests/run_all.sh
```

**b) La prueba de humo** (herramientas reales, ~40 segundos):

```bash
./tests/humo.sh
```

**Esta es la que dice si tu Mac está listo.** Primero comprueba las trampas
del Mac: bash ≥ 4, `sha256sum`, `nproc` y que awk, sed y grep sean los de GNU.
Después arma tres `.sra` de verdad con datos sintéticos y los pasa por:

1. recorte;
2. alineamiento;
3. anotación, features, origen y etiquetado;
4. réplica, exportación y Excel;
5. el self-test del PU learning.

Usa el mismo código que corre sobre la tesis, en un directorio aparte: no toca
tus proyectos ni el repo. Así se ve cuando sale bien (recortado):

```text
== 1. herramientas: que estén y que ARRANQUEN
  ok   bash 5.3.0
  ok   sha256sum
  ok   nproc
  ok   awk es el de GNU
  ok   sed es el de GNU
  ok   grep es el de GNU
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
(40 s)
TODO OK: la instalación de esta máquina corre el pipeline de punta a punta
```

Las líneas `awk/sed/grep es el de GNU` aparecen solo en Mac. Con `--conservar`
deja el directorio de trabajo para que mires lo que produjo cada etapa. Si
falla, los logs de cada paso quedan en `<directorio>/logs/`.

**c) y d) Los docs y los notebooks:**

```bash
./scripts/check_docs.py
```

```bash
./scripts/validate_notebooks.py
```

**Si las cuatro dan verde, tu Mac está listo.** Si `humo.sh` falla, andá a
§5.1.

### 1.10 Dejar registrado el entorno exacto

Para la sección de métodos (y para poder reconstruirlo):

```bash
micromamba env export -n srna2 > srna2.lock.yml
```

Guardalo con las notas de métodos. Si querés versionarlo, la regla del repo lo
permite (es texto y sirve para reproducir). Fijate antes si ya tenés un
`environment.yml` en tu clon viejo (§1.6), para no tener dos fuentes de verdad.

### 1.11 Dónde va la data: una carpeta que nada toque

Los `.sra`, genomas y BAMs son cientos de GB que **no** tienen que ver ni
iCloud, ni Spotlight, ni Time Machine:

- **iCloud** intentaría subirlos si caen en Documentos o el Escritorio.
- **Spotlight** gasta CPU indexándolos (el proceso `mds_stores`).
- **Time Machine** llenaría el disco del respaldo con algo que ya está en Drive.

La solución es una carpeta propia, fuera del repo, cuyo nombre termine en
**`.noindex`**: Spotlight saltea las carpetas con ese sufijo. Todos los scripts
la toman de `LOCAL_ROOT`.

**En el disco interno:**

```bash
echo 'export LOCAL_ROOT="$HOME/tesis_datos.noindex"' >> ~/.zshrc
source ~/.zshrc
mkdir -p "$LOCAL_ROOT"
tmutil addexclusion "$LOCAL_ROOT"
```

**En un SSD externo** (recomendado si tu disco es de 256-512 GB), cambiá la
primera línea por la ruta del disco:

```bash
echo 'export LOCAL_ROOT="/Volumes/NombreDelDisco/tesis_datos.noindex"' >> ~/.zshrc
```

**El disco externo tiene que estar en APFS** (o Mac OS Plus), **no en exFAT**.
Los scripts crean un *symlink* al genoma y un *hard link* al BAM, y exFAT no
soporta ninguno de los dos: el alineamiento falla con
`Operation not supported`. Para ver el formato:

```bash
diskutil info /Volumes/NombreDelDisco | grep "File System"
```

Para cambiarlo: **Utilidad de Discos → el disco → Borrar → Formato: APFS**.
Ojo: **borra todo lo que tenga**.

Si la Terminal no puede leer el disco externo (`Operation not permitted`), dale
permiso en **Configuración del Sistema → Privacidad y seguridad → Acceso total
al disco → Terminal**.

### 1.12 R (opcional)

Si vas a hacer el análisis en R (`docs/guia.md` §4), tenés dos caminos:

**Con micromamba**, un entorno aparte (verificado que resuelve en Apple
Silicon: R 4.5.3, ranger 0.18; probado en Linux):

```bash
micromamba create -y -n srna-r -c conda-forge \
  r-base r-ranger r-readr r-dplyr r-ggplot2
```

**O R de CRAN más RStudio**, que en Mac es lo más común:

1. Bajá el `.pkg` de R para tu chip desde cran.r-project.org (Apple Silicon o
   Intel).
2. Instalá RStudio Desktop.
3. En R:

```r
install.packages(c("ranger", "readr", "dplyr", "ggplot2"))
```

El ejemplo de bagging PU de `docs/guia.md` dio exactamente los mismos números
con dos instalaciones distintas de R.

---

## 2. Cómo se organiza el trabajo local

### 2.1 Dónde queda cada cosa en el disco

El código vive en el repo (`~/tesis`) y la data en `$LOCAL_ROOT` (§1.11):

```text
~/tesis/                                           ← código y registros (git)
├── scripts/  tests/  data/  docs/  notebooks/

$LOCAL_ROOT/   (p. ej. ~/tesis_datos.noindex)      ← data (nunca a git)
├── sra_cache/<org>/<RUN>.sra                      ← drive_pull.sh sra <org>
├── genomes/<org>/<acc>.fna.gz  (+ .fna e índice)  ← drive_pull.sh genomas <org>
├── proyectos/<org>_<rol>/                         ← un proyecto YASMA por org y rol
│   ├── inputs.json          lo que YASMA lee
│   ├── recortadas.tsv       ledger del recorte (acumulativo)
│   ├── logs/tanda_NN.log    cutadapt, una por tanda
│   ├── trim/<RUN>.t.fq.gz   lecturas recortadas
│   ├── genome -> $LOCAL_ROOT/genomes/<org>   (symlink: el índice se comparte)
│   ├── align/alignment.bam  + library_stats.txt, log.txt
│   └── alineado.tsv         contra qué genoma y con qué parámetros
├── bams/<org>/<rol>.bam                           ← hard link al de arriba; drive_push.sh bam
├── features/  models/  figures/                   ← otras fases de Drive
└── trabajo/                                       ← tu carpeta para la matriz (§3.8)
```

`PROY_DIR`, `GENOMES_DIR` y `BAM_DIR` se pueden mover por separado, pero
`proyectos/` y `bams/` tienen que estar **en el mismo disco**. El BAM se enlaza
con `ln`, y entre discos distintos se copia (el doble de espacio).

Sin `LOCAL_ROOT`, todo cae adentro del repo, en carpetas que `.gitignore`
excluye. Funciona, pero Spotlight y Time Machine las ven.

### 2.2 Las variables de entorno

Todas tienen un valor por defecto que sirve. Solo las tocás si querés otra
cosa.

| variable | default | quién la lee | para qué |
| :-- | :-- | :-- | :-- |
| `LOCAL_ROOT` | la raíz del repo | todos | dónde vive la data (§1.11) |
| `SRA_DEST` | `$LOCAL_ROOT/sra_cache` | trim.sh | dónde buscar los `.sra` |
| `PROY_DIR` | `$LOCAL_ROOT/proyectos` | trim.sh, align.sh, cola.py | los proyectos YASMA |
| `GENOMES_DIR` | `$LOCAL_ROOT/genomes` | align.sh, cola.py | genomas e índices |
| `BAM_DIR` | `$LOCAL_ROOT/bams` | align.sh, cola.py | de donde sube `drive_push.sh` |
| `CORES` | `nproc` | trim.sh, align.sh | hilos de cutadapt y bowtie |
| `PRESUPUESTO_GB` | 40 | trim.sh | fastq sin recortar por tanda (el pico es ~2×) |
| `SOLAPAR` | 1 | trim.sh | volcar la tanda siguiente mientras se recorta (0 = no) |
| `FORZAR` | 0 | align.sh | 1 = re-alinear aunque el BAM esté al día |
| `MANIFEST`, `ADAPTADORES_TSV`, `EXTREMOS_TSV`, `GENOMAS_LEDGER` | los de `data/` | trim.sh, align.sh | las tablas; solo para pruebas |
| `DRIVE_REMOTE`, `DRIVE_ROOT` | `gdrive-tesis`, `tesis` | drive_*.sh | el remoto de rclone |

Si tu Mac se calienta o lo necesitás para otra cosa mientras alinea, bajá
`CORES` (por ejemplo `CORES=6 ./scripts/align.sh correr …`). `nproc` cuenta
también los núcleos de eficiencia.

### 2.3 La regla de siempre: código a git, data a Drive

Vale igual que en Colab (ver `CLAUDE.md`):

| va a git | va a Drive (con `drive_push.sh`) |
| :-- | :-- |
| scripts, tests, docs | `.sra`, genomas, BAMs |
| `data/*.tsv` (ledgers) | anotaciones YASMA |
| | matrices de features, modelos, figuras pesadas |

Con la data en `$LOCAL_ROOT`, fuera del repo, es difícil commitearla por error.
Igual, **agregá siempre por nombre**, nunca `git add -A`:

```bash
git add data/alineamientos.tsv
```

y mirá `git status` antes de cada commit.

### 2.4 Corridas largas: que el Mac no se duerma ni se corte

Dos cosas pueden frenar una corrida de horas:

- **cerrar la Terminal**: lo resuelve `tmux`;
- **que el Mac se duerma**: lo resuelve `caffeinate`.

```bash
tmux new -s alinear
```

Adentro de tmux:

```bash
micromamba activate srna2
cd ~/tesis
caffeinate -is ./scripts/align.sh correr galga/duplicado 2>&1 | tee galga_dup.log
```

- `caffeinate -i` impide que el Mac se duerma por inactividad mientras corre el
  comando. Con `-s`, además, mientras esté enchufado.
- **Ctrl-b** y después **d** te despega de tmux: la corrida sigue.
- Para volver: `tmux attach -t alinear`.

**En una MacBook, con la tapa cerrada se duerme igual.** La excepción es tenerla
enchufada y con un monitor externo. Para corridas de noche, dejá la tapa
abierta (podés bajar el brillo al mínimo) y el cargador puesto.

**Para cortar una corrida a mano**, matá también a los hijos. Si no, quedan
huérfanos escribiendo el mismo BAM (es una de las trampas de `CLAUDE.md`):

```bash
pkill -f "yasma align"; pkill -f bowtie-align-s
pkill -f fasterq-dump;  pkill -f cutadapt;  pkill -f samtools
```

Volver a correr el mismo comando retoma donde quedó:

- el recorte es idempotente: saltea lo que ya está en `recortadas.tsv`;
- el alineamiento rehace el proyecto entero, porque un proyecto no se puede
  partir (ver `CLAUDE.md`).

### 2.5 Qué está hecho y qué falta

- **Git** sabe qué se registró: `data/alineamientos.tsv` (BAMs) y
  `data/matrices.tsv` (matrices).
- **Drive** sabe qué existe de verdad. Hubo proyectos que llegaron a Drive sin
  que su fila llegara a git. Para mirarlo desde tu Mac:

```bash
rclone lsf gdrive-tesis:tesis/10_bam/ --recursive
```

```bash
rclone lsf gdrive-tesis:tesis/40_features/ --recursive
```

- **Tu disco**: `./scripts/trim.sh estado` y `./scripts/align.sh estado` dicen
  qué hay en **tu Mac**, no en Drive.

---

## 3. Correr el pipeline, etapa por etapa

Todos los comandos asumen:

- el entorno activado (`micromamba activate srna2`);
- que estás parado en `~/tesis`;
- `LOCAL_ROOT` definido (§1.11).

El filtro es un organismo (`gadmo`) o un proyecto (`gadmo/primario`). Las
salidas de ejemplo son **reales**, de la prueba de humo.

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

Los `.sra` quedan en `$LOCAL_ROOT/sra_cache/gadmo/` y el genoma en
`$LOCAL_ROOT/genomes/gadmo/`, que es justo donde los buscan `trim.sh` y
`align.sh` (`tests/test_rutas.sh` lo garantiza).

### 3.2 Recortar

```bash
./scripts/trim.sh plan gadmo/primario
```

Muestra qué va a hacer: corrida, adaptador, corte de extremos y estado.
`FALTA el .sra` quiere decir que te faltó §3.1.

```bash
caffeinate -is ./scripts/trim.sh correr gadmo/primario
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

Qué hacer con cada uno está en §5.4.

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

**En un Mac, "RAM libre" se estima con `vm_stat`**: páginas libres, inactivas y
especulativas. Es **conservador**, porque macOS además comprime y usa swap. Si
dice `NO ENTRA EN RAM` por poco, cerrá aplicaciones y miralo de nuevo; si es
por mucho, creele.

```bash
caffeinate -is ./scripts/align.sh correr gadmo/primario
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
(`sclsc_duplicado`) es un hallazgo. Dónde mirar después está en §5.5.

```bash
./scripts/align.sh ledger
```

Junta los `alineado.tsv` de tus proyectos en `data/alineamientos.tsv`,
**conservando** las filas de sesiones anteriores. Ese fichero sí va a git: es
el único registro de contra qué genoma se alineó cada BAM.

**Tu propio s/M.** El tiempo por millón de reads de tu Mac sale de: segundos de
reloj de `correr` ÷ reads del BAM en millones (columna `READS` de
`verificar`). Anotalo: con eso estimás el resto. `scripts/reparto.py --nucleos
N` hace las cuentas si cargás la fila en `data/calibracion.tsv`.

### 3.4 Subir a Drive y registrar en git

```bash
./scripts/drive_push.sh bam gadmo
```

```bash
./scripts/drive_push.sh bam gadmo --go
```

Sube `$LOCAL_ROOT/bams/gadmo/` a `tesis/10_bam/gadmo/`. Compara por checksum,
no por tamaño.

```bash
git add data/alineamientos.tsv
git commit -m "gadmo/primario alineado en el Mac"
git push
```

### 3.5 Los casos especiales que ya se conocen

| proyecto | qué tiene | qué hacer |
| :-- | :-- | :-- |
| `rhirr/duplicado` | **kit 4N**: 4 bases inventadas en cada punta; sin cortar alinea 0.17% | `./scripts/align.sh prueba rhirr/duplicado` toma una muestra de cada corrida (necesita sus `.sra` y el genoma de `rhirr`, no el proyecto alineado) y escribe `data/extremos.tsv`. Después `trim.sh correr rhirr/duplicado` re-recorta solo lo que cambió, y recién ahí se alinea. Medir también `rhirr/primario` y `cloro/duplicado` (inserto modal alto). |
| `gadmo/duplicado` | **kit mixto**: 6 de 12 corridas venían ya recortadas | ya resuelto con filas por corrida en `data/adaptadores.tsv`. Si otro proyecto da `VACIA` en algunas corridas, ver §5.4. |
| `cloro/primario` | todo **PRE-TRIMMED** | `yasma trim` no lo filtra; el filtro 15-50 lo aplica `yasma align`. Su fastq no se borra (se guarda comprimido). |
| `galga/*` | **~9.8 GB de RAM** | mirá `align.sh plan` y la presión de memoria; con 16 GB, sin nada más abierto. |
| `sclsc/primario` | comprobación pendiente | alinearlo dice si el 67% sin alinear del duplicado es del experimento (*in planta*) o del pipeline. |

### 3.6 Liberar disco al terminar un organismo

```bash
./scripts/drive_pull.sh purge sra gadmo --go
```

Borra la copia **local**; Drive no se toca.

- Para `sra` y `genomas` borra sin comparar contra Drive, porque Drive es la
  fuente.
- Para `bam` y lo demás, primero compara por checksum y **se niega** si Drive
  no tiene todo lo local.

Los proyectos de `$LOCAL_ROOT/proyectos/` se borran a mano
(`rm -rf "$LOCAL_ROOT/proyectos/gadmo_primario"`), **después** de que el BAM
esté en Drive y la fila en git.

### 3.7 Alternativa: la cola, con Google Drive para escritorio

`scripts/cola.py` hace todo lo anterior solo, proyecto tras proyecto (es lo que
corre §8 de `20_alinear`). Necesita Drive **como carpeta**. En Mac eso lo da
**Google Drive para escritorio**, iniciado con la cuenta del Drive del proyecto
(la de `data/DRIVE.md`). El rclone de Homebrew no puede montar Drive.

La carpeta aparece en una ruta como
`~/Library/CloudStorage/GoogleDrive-<cuenta>/Mi unidad/tesis` (o `My Drive`).
Tiene espacios, así que va entre comillas:

```bash
DRIVE="$HOME/Library/CloudStorage/GoogleDrive-<cuenta>/Mi unidad/tesis"
export SRA_DEST="$DRIVE/80_sra"
caffeinate -is ./scripts/cola.py --drive "$DRIVE" --max-horas 1000
```

Respeta `LOCAL_ROOT`, coordina con las máquinas de Colab por `90_claims/` y
escribe la calibración sola. Ojo con dos cosas:

- **Lee los `.sra` a través de Drive para escritorio**, que los baja a medida
  que se leen. Es más lento y ocupa caché en tu disco interno.
- **La cola no saltea por RAM en un Mac** (eso lo decide con `/proc/meminfo`,
  que macOS no tiene): `galga` correla aparte.

El flujo de §3.1-§3.6 (traer, correr y subir de a un organismo) es más
predecible.

### 3.8 La matriz de features

Para un proyecto alineado (el BAM puede venir de Drive):

```bash
./scripts/drive_pull.sh bam gadmo --go
FNA=$(./scripts/align.sh fasta gadmo)
T="$LOCAL_ROOT/trabajo"; mkdir -p "$T"
./scripts/matriz.py anotar "$LOCAL_ROOT/bams/gadmo/primario.bam" "$T/anot_gadmo_primario"
```

`align.sh fasta` verifica el genoma e imprime su ruta, sin construir el índice.
`anotar` corre `yasma tradeoff` sobre el BAM (exige el parche) y reporta la
memoria pico:

```text
  40 loci passing activated filter(s)
  70,598 reads (89.9%) in loci
memoria pico de tradeoff: 0.08 GB
40 loci anotados -> .../trabajo/anot_gadmo_primario/tradeoff/loci.txt
```

```bash
./scripts/matriz.py features "$T/anot_gadmo_primario" "$LOCAL_ROOT/bams/gadmo/primario.bam" \
  --org gadmo --rol primario --genoma "$FNA" -o "$T/primario.matriz.tsv"
```

Arma una fila por locus. Si los reads que cuenta no coinciden con los que
contó YASMA, **sale con error**: es la garantía de que se está mirando el mismo
BAM.

**La base de rRNA** se baja una vez (146 MB, verificada por sha256). Si ya está
en Drive, `./scripts/drive_pull.sh features --go` la deja en
`$LOCAL_ROOT/features/rrna/`. Si no:

```bash
python3 -c "import sys, os, pathlib; sys.path.insert(0, 'scripts'); import matriz; \
r = pathlib.Path(os.environ['LOCAL_ROOT']); \
print(matriz.obtener_rrna(r / 'trabajo/rrna', r / 'features/rrna'))"
```

```bash
./scripts/matriz.py origen "$T/primario.matriz.tsv" --genoma "$FNA" \
  --rrna "$LOCAL_ROOT/features/rrna/smr_v4.3_default_db.fasta"
```

Marca cada locus `nuclear`, `rrna` u `organelo` y recalcula `log_rpm` sin
esos reads.

```bash
./scripts/matriz.py etiquetar "$T/primario.matriz.tsv" "$LOCAL_ROOT/features/maduros/gadmo.fa"
```

Agrega `y`: 1 si coincide con un maduro de MirGeneDB, 0 si **no está
etiquetado** (que no es lo mismo que negativo).

```text
14 maduros; 13 de 40 loci positivos (semilla 8, ≤1 mm, ±3 nt); 0 comparten semilla pero quedan afuera del umbral
```

Con el duplicado hecho igual, la réplica:

```bash
./scripts/matriz.py replica "$T/primario.matriz.tsv" "$T/duplicado.matriz.tsv" \
  -o "$T/primario.replica.tsv"
```

```text
                           loci   en el lugar   por secuencia
  positivos (y=1)            13        100.0%          100.0%
  sin etiquetar (y=0)        27         22.2%           37.0%
```

Exportar, para el modelo:

```bash
./scripts/matriz.py exportar "$T"/*.matriz.tsv -o "$T/features_entrenamiento.tsv"
```

Saca **solo los primarios de entrenamiento**, dice qué deja afuera, y se niega
a una matriz sin `origen`.

Para mirar las matrices en Excel o Numbers:

```bash
./scripts/matriz.py excel "$T"/*.matriz.tsv -o "$T/features.xlsx"
```

Las matrices van a Drive (`40_features/<org>/<rol>.matriz.tsv`). Copialas a
`$LOCAL_ROOT/features/<org>/` y subilas:

```bash
./scripts/drive_push.sh features gadmo --go
```

**Registrá en git qué matriz se armó** (lo que hace §5 de `30_matriz`):

```bash
python3 -c "import sys, os; sys.path.insert(0, 'scripts'); import matriz; \
print(matriz.resumen_matriz(os.environ['LOCAL_ROOT'] + '/features/gadmo/primario.matriz.tsv'))"
```

Esa línea da `loci`, `positivos`, `features` y el `sha256`. Agregala como fila
en `data/matrices.tsv` (columnas `proyecto org rol loci positivos features
sha256 fecha_utc`) y commiteá.

### 3.9 El PU learning

Con las matrices de los **tres** organismos de entrenamiento (`gadmo`, `galga`,
`maggi`) etiquetadas y exportadas juntas:

```bash
./scripts/loo_cv.py "$T/features_entrenamiento.tsv"
```

```bash
./scripts/loo_cv.py "$T/features_entrenamiento.tsv" --metodo bagging_pu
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

Editás, probás, y cuando está:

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

**En zsh, un `!` entre comillas dobles se interpreta.** `git commit -m "listo!"`
da `event not found`. Usá comillas simples: `git commit -m 'listo!'`.

**Para empujar desde tu Mac**, GitHub te pide credenciales. Dos opciones:

- **La más simple:** `brew install gh` y después `gh auth login`.
- **O un token de acceso personal:** *Settings → Developer settings →
  Fine-grained tokens*, con permiso *Contents: read and write* sobre este repo,
  que pegás como contraseña. El llavero de macOS lo recuerda. **No lo escribas
  en ningún fichero del repo.**

**Editor:** VS Code (`brew install --cask visual-studio-code`) anda bien. Para
que encuentre los módulos, elegí el intérprete del entorno: *Python: Select
Interpreter* → el que dice `srna2`.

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
- **Escribí bash para bash 4+ y herramientas GNU**, y probalo con el entorno
  activado. Si algo tiene que andar distinto en Mac, mirá cómo lo resuelve
  `ram_libre_gb` en `scripts/align.sh` (con `vm_stat`, y una variable para que
  el banco simule un Mac).

### 4.3 Probar lo que escribís

Los bancos de `tests/` siguen siempre el mismo molde:

1. Un directorio temporal.
2. **Binarios falsos** en el `PATH` (un `prefetch` o un `yasma` que solo anota
   con qué lo llamaron).
3. El script de verdad.
4. Chequeos con `ok`/`mal`.

Para empezar uno nuevo, copiá el más parecido (por ejemplo
`tests/test_rutas.sh` para bash o `tests/test_reparto.py` para Python).
Después agregalo a la lista `BANCOS` de `tests/run_all.sh`.

**Y comprobá que tu banco sirve**: rompé el código a propósito y mirá que se
ponga rojo. Eso es `tests/mutar.py`. Agregá una entrada en `MUTACIONES` con el
fragmento a romper y corré solo las tuyas:

```bash
./tests/mutar.py "texto del nombre de tu mutación"
```

Tienen que salir `[OK]`. Un `[HUECO]` es un chequeo que falta. **Ojo**: cada
mutación corre los 28 bancos enteros (~1 min cada una). Correr las ~260 son
horas: filtrá por nombre.

### 4.4 Usar los scripts como librería

Los `.py` de `scripts/` se pueden importar. Ejemplo con la matriz, desde
Python o Jupyter, parado en `~/tesis`:

```python
import os, sys; sys.path.insert(0, "scripts")
import matriz, loo_cv
import pandas as pd

m = pd.read_csv(os.environ["LOCAL_ROOT"] + "/features/gadmo/primario.matriz.tsv", sep="\t")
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

Se abre solo en el navegador.

**Los notebooks de `notebooks/` son de Colab** (montan Drive con
`google.colab`) y no corren en tu Mac tal cual. Los tuyos ponelos en otra
carpeta (por ejemplo `analisis/`). Antes de commitearlos, sacales las salidas,
que pueden pesar mucho:

```bash
jupyter nbconvert --clear-output --inplace analisis/*.ipynb
```

### 4.5 En R

El punto de contacto es el TSV. `docs/guia.md` §4 trae el bagging PU traducido.
Para mirar una matriz con `readr` y `dplyr` (probado sobre una matriz real de la
prueba de humo):

```r
library(readr); library(dplyr)
m <- read_tsv(file.path(Sys.getenv("LOCAL_ROOT"), "features/gadmo/primario.matriz.tsv"),
              show_col_types = FALSE)
count(m, y)
m |> group_by(y) |> summarise(across(c(log_reads, frac_22, mfe), median))
```

En la matriz sintética, `frac_22` (0.69 contra 0.17) y `mfe` (alrededor de −81
contra −40) separan a los positivos del resto, como tiene que ser con miRNAs.
Los decimales cambian un poco de una corrida a otra: `yasma align` reparte los
reads multimapeados por sorteo ponderado, así que dos alineamientos del mismo
proyecto no dan BAMs idénticos.

**RStudio abierto desde el Dock no ve tu `~/.zshrc`**, así que
`Sys.getenv("LOCAL_ROOT")` sale vacío. Poné la ruta escrita, o agregá
`LOCAL_ROOT=/Users/<vos>/tesis_datos.noindex` a un fichero `~/.Renviron`.

---

## 5. Troubleshooting

### 5.0 El método, antes que las tablas

1. **Leé el mensaje entero.** Casi todos los errores de los scripts dicen qué
   hacer (`Traelo con: ./scripts/drive_pull.sh genomas gadmo --go`).
2. **¿El entorno está activado?** En un Mac es la causa número uno: el prompt
   tiene que decir `(srna2)`, y `which bash` tiene que apuntar adentro de
   `micromamba/envs/srna2`.
3. **¿Es la instalación o son los datos?** Corré `./tests/humo.sh`.
    - Si **pasa**, tu instalación está bien y el problema es del proyecto.
    - Si **falla**, es la instalación: arreglala antes de tocar nada más.
4. **¿Es el código?** Corré `./tests/run_all.sh`.
5. **Mirá los números, no solo el veredicto** (§3.2 y §3.3).
6. **Buscá la palabra clave en `CLAUDE.md`** ("Trampas conocidas").
7. **Dónde están los logs:**

| etapa | log |
| :-- | :-- |
| recorte | `$LOCAL_ROOT/proyectos/<org>_<rol>/logs/tanda_NN.log` (uno por tanda) |
| recorte, YASMA | `trim/log.txt`, solo la **última** tanda: YASMA lo pisa |
| alineamiento | `proyectos/<org>_<rol>/align/log.txt` y `align/bowtie_errors/` |
| alineamiento, conteos | `align/library_stats.txt` |
| índice | `$LOCAL_ROOT/genomes/<org>/<acc>.build.log` |
| anotación | `<dir>/tradeoff/log.txt` |
| prueba de humo | el directorio que imprime, `logs/<paso>.log` |

**Para pedir ayuda** (a mí en otra sesión, o a quien sea), pasá:

- el comando exacto y **toda** la salida;
- el resultado de `git log --oneline -1`;
- el de `uname -m`;
- el de `micromamba list -n srna2 | grep -E "bowtie|cutadapt|sra-tools|viennarna|pysam|pandas|bash"`;
- y si `./tests/humo.sh` pasa o no.

### 5.1 Lo propio del Mac

| síntoma | causa | solución |
| :-- | :-- | :-- |
| `declare: -A: invalid option`, `local: -A: invalid option`, `mapfile: command not found` | corrió con el **bash 3.2 de macOS** | activá el entorno (`micromamba activate srna2`). Si sigue, `micromamba install -n srna2 -c conda-forge bash` |
| `sha256sum: command not found`, `nproc: command not found` | faltan coreutils | `micromamba install -n srna2 -c conda-forge coreutils` |
| `sed: illegal option`, `sed: 1: "…": invalid command code`, errores raros de `awk` o `grep` | están corriendo los de BSD | `micromamba install -n srna2 -c conda-forge gawk sed grep findutils`, y el entorno activado |
| `humo.sh`: `awk es el de macOS (BSD)` | ídem | ídem |
| `zsh: command not found: #` | zsh sin `interactivecomments` | §1.2 |
| `zsh: no matches found: …/*.matriz.tsv` | zsh corta si un `*` no encuentra nada (bash lo pasaba tal cual) | todavía no hay ficheros que coincidan: revisá la ruta |
| `zsh: event not found` | un `!` entre comillas dobles | comillas simples (§4.1) |
| `xcrun: error: invalid active developer path` | faltan las herramientas de Apple (pasa tras actualizar macOS) | `xcode-select --install` |
| `brew: command not found` recién instalado | no corriste los dos comandos de *Next steps* | corrélos (§1.1), o `eval "$(/opt/homebrew/bin/brew shellenv)"` |
| `python3` es 3.9 y `import pysam` falla | el `python3` de Apple, no el del entorno | activá el entorno; `which python3` tiene que estar en `envs/srna2` |
| `ln: … Operation not supported`, o el alineamiento falla al crear `genome` | el disco externo es **exFAT** | APFS (§1.11) |
| `Operation not permitted` sobre un disco externo o Descargas | macOS no le dio permiso a la Terminal | *Privacidad y seguridad → Acceso total al disco → Terminal* |
| la corrida "se colgó" de noche | **el Mac se durmió** | `caffeinate -is` y la tapa abierta (§2.4) |
| todo anda lentísimo y la presión de memoria está en rojo | el proyecto no entra cómodo en la RAM | cerrá todo lo demás; no corras dos proyectos a la vez; `galga` pide 16 GB |
| *"Tu sistema se quedó sin memoria de aplicaciones"* | ídem, en extremo | ídem; si el proceso murió, re-correlo con menos abierto |
| el ventilador al máximo y `mds_stores` usando CPU | Spotlight indexando la data | carpeta `.noindex` (§1.11) |
| iCloud sube GB, o aparecen ficheros con nube y flecha | la data o el repo están en Documentos o el Escritorio | mové el repo a `~/tesis` y la data a `LOCAL_ROOT` (§1.11) |
| `Too many open files` | macOS limita a 256 ficheros abiertos por proceso | `ulimit -n 4096` en la Terminal antes de correr (o agregalo a `~/.zshrc`) |
| `zsh: permission denied: ./scripts/…` | el script perdió el permiso de ejecución (por ejemplo, si se copió por Drive o un zip) | `chmod +x scripts/*.sh scripts/*.py tests/*.sh tests/*.py`, o mejor, cloná con git |
| `Bad CPU type in executable` | un binario Intel en Apple Silicon sin Rosetta | recreá el entorno nativo. Si la Terminal dice `uname -m` = `x86_64` en un Mac con chip Apple, está abierta con Rosetta: *Obtener información* sobre Terminal → desmarcá *Abrir con Rosetta* |
| `micromamba create` dice `nothing provides …` | un paquete sin versión para tu chip | comando tal cual de §1.4. Como último recurso, en Apple Silicon: `CONDA_SUBDIR=osx-64 micromamba create …` (usa Rosetta, más lento) |
| `RStudio`: `Sys.getenv("LOCAL_ROOT")` vacío | las apps del Dock no leen `~/.zshrc` | `~/.Renviron` (§4.5) |

### 5.2 Instalación

| síntoma | causa | solución |
| :-- | :-- | :-- |
| `micromamba: command not found` | la Terminal no se reinició tras instalar | `source ~/.zshrc`, o cerrala y abrila |
| `yasma: command not found`, `no está yasma en el PATH` | el entorno no está activado | `micromamba activate srna2` (en cada Terminal nueva) |
| `yasma --help` falla con `ModuleNotFoundError: No module named 'RNA'` | falta ViennaRNA: YASMA lo importa al arrancar, para **cualquier** subcomando | `micromamba install -n srna2 -c conda-forge -c bioconda viennarna` |
| `pip show yasma` dice 1.1.0 | el `pyproject.toml` del tag está mal numerado | normal. Vale lo que diga `yasma --help` (1.1.1) |
| `pip install …YASMA…` dice `requires a different Python` | el entorno no tiene Python ≥ 3.12 | `python3 --version` con el entorno activado; recrealo con `python=3.12` |
| `parche NO aplicado` / `falta el parche de yasma` / `falta el parche de memoria de yasma tradeoff` | se reinstaló YASMA, o nunca se aplicó | `./scripts/yasma_parche.py` y `python3 scripts/tradeoff_parche.py` |
| el parche **se niega** porque el fuente cambió | YASMA no es v1.1.1 | reinstalá con `@v1.1.1` exacto (§1.5). **No** fuerces el parche: está hecho para esa versión |
| `run_all.sh` da menos chequeos que en otra máquina | los que necesitan pysam, ViennaRNA o YASMA reales se saltean si no están | no es un error: lo dicen con `AVISO`/`salteado` |

### 5.3 Drive y rclone

| síntoma | causa | solución |
| :-- | :-- | :-- |
| `drive_pull.sh` baja **0 ficheros** y sale con código 0 | scope `drive.file`, o `root_folder_id` más `DRIVE_ROOT=tesis` | `./scripts/drive_check.sh` dice cuál de los dos es (`docs/rclone.md` §3) |
| `Error 401: invalid_client` en el navegador | `client_id` cortado, con espacios, o intercambiado con el secret | `docs/rclone.md` §4b |
| `redirect_uri_mismatch` | el cliente OAuth es *Aplicación web* | recrealo como **Aplicación de escritorio** |
| `Acceso bloqueado` | la cuenta no está en *Usuarios de prueba* | agregala en la pantalla de consentimiento |
| `Token has been expired or revoked`, a los 7 días | la app está en modo *Testing* | `rclone config reconnect gdrive-tesis:`; para que no vuelva, pasá la app a *En producción* |
| `403 rateLimitExceeded` intermitente | el `client_id` compartido de rclone | creá el tuyo (`docs/rclone.md` §2) |
| `purge` **se niega** | lo local no está entero en Drive | subilo antes con `drive_push.sh <fase> <org> --go`. Es a propósito: para `bam` la copia local puede ser la única |
| `rclone mount` no existe o falla | el rclone de Homebrew no monta en macOS | para la cola, Google Drive para escritorio (§3.7) |

### 5.4 Recorte (`trim.sh`)

| síntoma | causa | solución |
| :-- | :-- | :-- |
| `FALTA el .sra: <RUN>` | no lo bajaste, o `SRA_DEST` apunta a otro lado | `./scripts/drive_pull.sh sra <org> --go` |
| `no está fasterq-dump` / `no está cutadapt` | el entorno no está activado | `micromamba activate srna2` |
| falla porque el proyecto no está en `adaptadores.tsv` | es **a propósito**: no recorta con un adaptador adivinado | medilo con `./scripts/fetch_runs.sh perfil --proyectos` y agregá la fila con `perfil --proyectos --tsv` (necesita red a la ENA) |
| `VACIA` en **todas** las corridas de un proyecto | adaptador equivocado: cutadapt con `--trimmed-only` tira todo lo que no lo tiene | revisá la fila en `data/adaptadores.tsv`; volvé a perfilar el proyecto |
| `VACIA` en **algunas** corridas | el BioProject mezcla kits, o hay corridas ya recortadas (lo de `gadmo/duplicado`) | `./scripts/fetch_runs.sh perfil --corridas <org>/<rol>` mide cada una y emite filas por corrida. Pegalas en `data/adaptadores.tsv` y `./scripts/trim.sh rehacer <org>/<rol> RUN1 RUN2 …` |
| `DESVIADA ± N pts` | la retención difiere más de 15 puntos de la estimada | mirá `READS_IN`/`READS_OUT`. Si el inserto modal es raro, perfilá esa corrida. No siempre es un error: la estimación sale de 20 000 reads |
| `EXTREMOS DESACTUALIZADOS` | se recortó antes de que existiera la fila de corte 4N | `./scripts/trim.sh correr <org>/<rol>` lo rehace solo; `align.sh` se niega hasta entonces |
| una corrida "recortada" vuelve a aparecer como pendiente | se editó `inputs.json` o `recortadas.tsv` a mano | no los edites. `recortadas.tsv` es el registro acumulativo; `trim.sh` reescribe `inputs.json` |
| el disco se llena durante el volcado | tanda grande, o temporales de `fasterq-dump` | bajá `PRESUPUESTO_GB` (`PRESUPUESTO_GB=15 ./scripts/trim.sh correr …`); el pico es ~2×. Los temporales van a `proyectos/.tmp`; si cortaste a mitad, borralo |
| `trim/log.txt` solo tiene la última tanda | YASMA abre ese log con `"w"` | normal. Las estadísticas de todas las tandas están en `logs/tanda_NN.log` |

### 5.5 Alineamiento (`align.sh`)

| síntoma | causa | solución |
| :-- | :-- | :-- |
| `falta el genoma de <org>` | no está en `$LOCAL_ROOT/genomes/<org>/` | `./scripts/drive_pull.sh genomas <org> --go` |
| `el sha256 de … no coincide con el ledger` | descarga corrupta, u otro ensamblado | volvé a bajarlo de Drive. **Nunca** edites `data/genomas.sha256` para que pase: es el registro de contra qué se alineó |
| `no alineo contra un índice incompleto` | se cortó `bowtie-build` a la mitad | `./scripts/align.sh genoma <org>` lo rehace (detecta que falta `<acc>.indice_s`) |
| `no alineo un proyecto a medio recortar` | faltan corridas recortadas | `./scripts/trim.sh estado <org>/<rol>` y terminá el recorte |
| `no alineo un proyecto con librerías vacías` | alguna corrida retuvo menos del 5% | es el guardia de `gadmo/duplicado`. Arreglá el recorte (§5.4) |
| `no alineo un recorte que no corta lo que pide …extremos.tsv` | la fila 4N llegó después del recorte | `./scripts/trim.sh correr <org>/<rol>` |
| `RAM: … ESTO SE VA A QUEDAR SIN MEMORIA` | el genoma no entra en la RAM libre | cerrá aplicaciones y miralo de nuevo; en Mac la estimación es conservadora (§3.3) |
| `yasma align sin memoria`, `Killed`, código 137 | el sistema lo mató por memoria (raro en Mac, que antes usa swap) | ídem, y fijate que el parche esté aplicado (`./scripts/yasma_parche.py --verificar`) |
| `MUY BAJA — ¿el genoma correcto?` | genoma equivocado, o **kit 4N** | si el genoma es el del ledger, probá `./scripts/align.sh prueba <org>/<rol>`: si cortando 4+4 nt sube a ~80%, es 4N (lo de `rhirr/duplicado`) |
| `ok, pero N% no alinea en ninguna parte` | reads de otro organismo (huésped, contaminación) | `align.sh verificar` corre `de_quien.py` solo. Si da miRNAs de planta en un hongo o animal, es el huésped (hipótesis de `sclsc/duplicado`) |
| `ok, pero N% se pasa de -m 50` | genoma repetitivo, tRFs | **no toques `-m`** sin mirar antes la distribución de largos. Ver `CLAUDE.md` |
| `FALTA: no tiene @RG en el BAM` | una corrida no llegó al BAM | revisá el recorte de esa corrida. `tradeoff` agrega por read group: si falta, desaparece en silencio |
| `ValueError: … is not in the subpath of …` | `yasma align` se corrió a mano con el genoma fuera del proyecto | usá `align.sh`, que enlaza `proyectos/<org>_<rol>/genome` |
| `OSError: error when opening file` (pysam) | se le pasó un `.fna.gz` | pysam no lee gzip plano. `align.sh genoma` descomprime solo |
| aviso de que copió el BAM en vez de enlazarlo | `bams/` y `proyectos/` en discos distintos | ponelos en el mismo disco (§2.1); si no, el BAM ocupa el doble |
| `align.sh plan` con `RAM_GB 0.0` en todo y `unbound variable` | bug de versiones anteriores a esta guía | arreglado en esta rama |

### 5.6 La matriz (`matriz.py`)

| síntoma | causa | solución |
| :-- | :-- | :-- |
| `falta el parche de memoria de yasma tradeoff` | YASMA reinstalado o sin parchar | `python3 scripts/tradeoff_parche.py` |
| `yasma tradeoff se quedó sin memoria (SIGKILL…)` | RAM insuficiente aun con el parche | `galga` ronda ~9 GB antes de contar reads |
| la memoria pico sale en TB | versiones anteriores a esta guía, en Mac | arreglado en esta rama (`matriz.pico_bytes`) |
| `… no tiene índice (.bai)` | el `.bai` no bajó con el BAM | `samtools index <bam>`, o bajá el `.bai` de Drive |
| `el genoma … no tiene N secuencias del BAM` | `--genoma` no es el ensamblado con el que se alineó | usá `FNA=$(./scripts/align.sh fasta <org>)` |
| `features` termina con error: reads distintos de YASMA | la anotación es de otro BAM, o el BAM cambió | volvé a anotar ese mismo BAM (`anotar`), o borrá la anotación vieja |
| `la cabecera no es la de YASMA v1.1.1` | otra versión de YASMA | reinstalá `@v1.1.1` (§1.5) |
| `esperaba un loci.txt en …` | el directorio de anotación está vacío o hay más de un `tradeoff*/` | usá un directorio limpio por proyecto |
| `exportar` se niega: falta `origen` | la matriz no pasó por `origen` | corré `matriz.py origen` (§3.8) y después `exportar` de nuevo |
| `etiquetar` da **0 positivos** | el FASTA de maduros no es un FASTA (una página HTML, por ejemplo) | mirá las primeras líneas del `.fa`. `matriz.validar_maduros` lo detecta |
| `replica`: `AVISO: no encontré los dos ensamblados…` | no encontró en `data/alineamientos.tsv` los dos proyectos | corré `./scripts/align.sh ledger` (§3.3) o pasá `--alineamientos` con las filas de los dos |
| `replica`: `… se alineó contra A y el duplicado contra B` | los dos BAMs son de ensamblados distintos | las coordenadas no son comparables: re-alineá uno |
| `excel`: `ModuleNotFoundError: openpyxl` | no está en el entorno | `micromamba install -n srna2 -c conda-forge openpyxl` |
| `loo_cv.py`: `falta la columna 'org'` | se le pasó una matriz en vez de lo exportado | pasale `features_entrenamiento.tsv` (de `exportar`) |

### 5.7 Git

| síntoma | causa | solución |
| :-- | :-- | :-- |
| `git status` muestra muchísimos ficheros nuevos | data adentro del repo, en una carpeta que `.gitignore` no cubre | no la agregues; usá `LOCAL_ROOT` (§1.11) |
| `push` rechazado (`fetch first`) | hay commits en GitHub que no tenés (por ejemplo, de Colab) | `git pull --rebase` y de nuevo `git push`. Si hay conflicto en un `data/*.tsv`, conservá las filas de los dos lados |
| `Authentication failed` | GitHub no acepta tu contraseña para git | `gh auth login` o un token (§4.1) |
| commiteaste algo pesado por error | — | si todavía no empujaste: `git reset HEAD~1` y sacalo. Si ya empujaste, avisá antes de hacer nada: reescribir historia publicada tiene consecuencias |

---

## 6. Chuleta

```bash
# cada Terminal nueva
micromamba activate srna2 && cd ~/tesis

# ¿anda todo?
./tests/humo.sh                        # la instalación, de punta a punta (~40 s)
./tests/run_all.sh                     # la lógica (~1 min)

# un organismo, de punta a punta (adentro de tmux)
./scripts/drive_pull.sh sra ORG --go
./scripts/drive_pull.sh genomas ORG --go
caffeinate -is ./scripts/trim.sh correr ORG/ROL   && ./scripts/trim.sh verificar ORG/ROL
./scripts/align.sh genoma ORG                     && ./scripts/align.sh plan ORG
caffeinate -is ./scripts/align.sh correr ORG/ROL  && ./scripts/align.sh verificar ORG/ROL
./scripts/align.sh ledger
./scripts/drive_push.sh bam ORG --go
git add data/alineamientos.tsv
git commit -m "ORG/ROL alineado" && git push
./scripts/drive_pull.sh purge sra ORG --go

# la matriz de un proyecto
FNA=$(./scripts/align.sh fasta ORG);  T="$LOCAL_ROOT/trabajo"
./scripts/matriz.py anotar   "$LOCAL_ROOT/bams/ORG/ROL.bam" "$T/anot_ORG_ROL"
./scripts/matriz.py features "$T/anot_ORG_ROL" "$LOCAL_ROOT/bams/ORG/ROL.bam" \
    --org ORG --rol ROL --genoma "$FNA" -o "$T/ROL.matriz.tsv"
./scripts/matriz.py origen   "$T/ROL.matriz.tsv" --genoma "$FNA" \
    --rrna "$LOCAL_ROOT/features/rrna/smr_v4.3_default_db.fasta"
./scripts/matriz.py etiquetar "$T/ROL.matriz.tsv" "$LOCAL_ROOT/features/maduros/ORG.fa"

# estado
./scripts/trim.sh estado   ;  ./scripts/align.sh estado
rclone lsf gdrive-tesis:tesis/10_bam/ --recursive

# antes de cada push
./tests/run_all.sh && ./scripts/check_docs.py && ./scripts/validate_notebooks.py
```

ORG: `rhirr sclsc cloro phypa prupe maldo gadmo galga maggi` · ROL: `primario duplicado`

---

## Apéndice A. Si algún día trabajás en Linux o Windows

**Linux (Ubuntu, Debian…)** es donde se probó todo. Cambia poco:

- Las herramientas del sistema: `sudo apt update && sudo apt install -y git
  curl bzip2 tmux`.
- rclone: `sudo -v && curl https://rclone.org/install.sh | sudo bash`.
- El entorno es el mismo comando de §1.4. La última línea (`bash coreutils
  gawk sed grep findutils`) no hace falta, porque Linux ya los trae, pero no
  molesta.
- No hay `caffeinate`: si es un servidor no se duerme, y con tmux alcanza.
- En lugar de `.noindex`, `LOCAL_ROOT` donde quieras (por ejemplo
  `~/tesis_datos`). Si lo ponés en `~/.bashrc` en vez de `~/.zshrc`, es lo
  mismo.
- Pasarse de RAM en Linux sí **mata** el proceso (`Killed`, código 137).
  `align.sh` lo distingue y lo dice.

**Windows**, a través de **WSL2** (por adentro es Linux):

1. En PowerShell como administrador: `wsl --install -d Ubuntu`. Reiniciá, abrí
   "Ubuntu" y seguí las instrucciones de Linux de arriba.
2. **Trabajá dentro de Linux (`~/`), no en `/mnt/c/...`**: es lento y no
   soporta bien los *hard links*.
3. **WSL2 usa por defecto la mitad de la RAM de Windows.** Para `galga` creá
   `C:\Users\<tu usuario>\.wslconfig` con este contenido, y después corré
   `wsl --shutdown`:

```ini
[wsl2]
memory=24GB
swap=8GB
```

Y por último: el disco de WSL vive en `C:` (un `ext4.vhdx` que crece solo),
así que fijate que haya espacio.
