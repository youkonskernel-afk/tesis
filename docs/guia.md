# Guía del proyecto: dónde estás, cómo se entiende, cómo seguir

Escrita el 2026-11-30 a partir del estado del repo (git) a esa fecha. Lo que
solo existe en Drive y nunca se empujó no aparece acá; ver la sección
"Lo que git no ve".

---

## 1. Resumen: lo que llevás hasta ahora

### La pregunta

Encontrar **sRNAs no descritos** con un clasificador **PU learning**
(*positive-unlabeled*). Los miRNAs conocidos (MirGeneDB) son los positivos; el
resto de los loci son **no etiquetados**, no negativos. Por eso es PU y no
clasificación binaria: tratar lo desconocido como negativo entrenaría al modelo
justo en contra de lo que buscás.

### El dataset (cerrado)

- **9 organismos**, 3 hongos, 3 plantas, 3 animales.
- Cada uno con un BioProject **primario** (descubrir) y un **duplicado**
  (validar, nunca entra al entrenamiento).
- **417 corridas, 7.90 G spots**, todas bajadas a Drive con md5
  (`data/srr_manifest.tsv`, `data/sra_md5.tsv`).
- **9 genomas** fijados y verificados por sha256 (`data/genomas.tsv`,
  `data/genomas.sha256`).
- Los 19 BioProjects perfilados: todos son sRNA-seq, con el adaptador de cada
  uno en `data/adaptadores.tsv`.
- **Entrenamiento**: `gadmo`, `galga`, `maggi` (los 3 animales, con positivos
  curados). **Aplicación**: los otros 6.

### El pipeline

```
 .sra (Drive)
   │  trim.sh   → yasma trim (cutadapt, 15-50 nt, adaptador por proyecto/corrida)
   ▼
 .t.fq.gz
   │  align.sh  → yasma align (bowtie1 -v 1 -m 50, pesado tipo ShortStack3)
   ▼
 BAM (Drive 10_bam/)
   │  matriz.py anotar    → yasma tradeoff (con el parche de memoria) → loci
   │  matriz.py features  → una fila por locus, ~33 features
   │  matriz.py origen    → marca rRNA / organelo, recalcula log_rpm
   │  matriz.py etiquetar → y = 1 si el RNA mayoritario coincide con un maduro
   ▼
 matriz por proyecto (Drive 40_features/)
   │  matriz.py exportar  → solo primarios de entrenamiento
   ▼
 features_entrenamiento.tsv
   │  loo_cv.py           → PU learning, dejando un organismo afuera
   ▼
 ranking de candidatos → ¿reaparecen en el duplicado? (matriz.py replica)
```

### Dónde estás parado

| etapa | estado |
| :-- | :-- |
| Descarga de corridas y genomas | **Terminada** |
| Recorte + alineamiento | **5 de 18 proyectos** registrados en git: `sclsc_duplicado`, `gadmo_primario`, `gadmo_duplicado`, `phypa_duplicado`, `prupe_primario` |
| `rhirr_duplicado` | Alineó 0.17%: es un **kit 4N**. Diagnosticado (cortando 4+4 nt alinea 82%). Falta correr **§5c** de `20_alinear` para que lo registre en `data/extremos.tsv`, y después re-recortar y re-alinear |
| Matriz de features | Código listo (`matriz.py`, `30_matriz.ipynb`). Se armaron las de `gadmo` (198 y 172 positivos), pero `data/matrices.tsv` está vacío en git: **falta §5 de `30_matriz` con push** |
| PU learning | Código listo (`loo_cv.py`), probado solo con datos sintéticos (`--self-test`) |

### Lo que falta, en orden

1. **Terminar de alinear los 13 proyectos restantes** con la cola (§8 de
   `20_alinear.ipynb`). Ojo con dos casos:
   - **`galga` (los dos) no entra en la RAM de Colab Free** (~9.8 GB de ~11.4).
     Va a Colab Pro high-RAM o a la máquina local.
   - Antes de dejar `rhirr_duplicado` en la cola, correr §5c (si no, alinea
     sin cortar las puntas). §5c también mide `rhirr PRJEB29180` y
     `cloro PRJEB51338`, sospechosos de lo mismo.
2. **Comprobar lo de `sclsc`**: alinear `sclsc_primario` y ver si alinea
   80-90%. Si sí, el 67% sin alinear del duplicado es del experimento (*in
   planta*), no del pipeline.
3. **Matrices** de los tres de entrenamiento (`30_matriz.ipynb` §1-§5), y
   empujar `data/matrices.tsv`. **El cuello de botella real es que `galga` y
   `maggi` todavía no están alineados**: sin ellos no hay validación cruzada
   con tres organismos.
4. **`loo_cv.py` sobre datos reales**: ¿transfiere de pez+ave a molusco?
5. Aplicar a los 6 de plantas y hongos, medir cuántos miRNAs de miRBase
   recupera (es la medida de si la transferencia funciona), y validar
   candidatos en el duplicado.

### Lo que git no ve

Git tiene los **registros** (`data/*.tsv`); Drive tiene los **datos**. Varias
veces un proyecto llegó a Drive sin que su fila llegara a git (faltaba el
`GITHUB_TOKEN` en Colab). Para saber qué hay de verdad: `notebooks/90_estado.ipynb`
y §1 de `20_alinear.ipynb`, que miran Drive.

---

## 2. Guía para entenderlo

### Conceptos que conviene tener claros

**Primario vs duplicado.** Dos experimentos independientes del mismo
organismo. Se procesan como proyectos YASMA separados
(`proyectos/<org>_<rol>/`). Si el duplicado entra al entrenamiento, deja de
ser validación.

**Locus.** Una región del genoma donde se acumulan sRNAs. Lo define
`yasma tradeoff` a partir del BAM. Cada locus tiene un **RNA mayoritario** (la
secuencia más abundante) y es la unidad que clasifica el modelo.

**Etiquetado por secuencia.** Un locus es positivo si su RNA mayoritario
coincide con un miRNA maduro: 8 nt iniciales exactos (la semilla), a lo sumo
1 diferencia en el resto y ±3 nt de largo (isomiRs). No por coordenadas: así
no importa qué ensamblado usó la base de datos. Detalle en
`docs/positivos.md`.

**PU learning.** Tres métodos en `loo_cv.py`:

| método | qué hace | para qué |
| :-- | :-- | :-- |
| `naive` | trata los no etiquetados como negativos | la referencia de lo que **no** hay que hacer |
| `elkan_noto` | divide la probabilidad por una constante `c` | **no cambia el orden**; solo calibra |
| `bagging_pu` | muchas bolsas: todos los positivos + una submuestra de no etiquetados | **sí cambia el orden**; es el método principal |

**Métricas sin negativos.** No hay negativos conocidos, así que no se reporta
AUC ni precisión. Se usa: *recall@5%* (qué fracción de los positivos conocidos
cae en el top 5%), *enriquecimiento* (recall@5% ÷ 0.05; 1 = azar) y el
percentil mediano de los positivos (0 = arriba de todo, 0.5 = azar).

**Validación dejando un organismo afuera.** Se entrena en dos animales y se
predice en el tercero. Si no transfiere de pez a molusco, no va a transferir
de pez a musgo.

### Las features (lo que mira el modelo)

Definidas en `FEATURES` de `scripts/matriz.py`, justificadas en
`docs/matriz.md`:

| grupo | features | por qué |
| :-- | :-- | :-- |
| abundancia | `log_largo`, `log_reads`, `log_rpm`, `log_unicos`, `complejidad`, `skew`, `sesgo_hebra` | un miRNA es abundante, poco complejo, de una hebra |
| largos | `frac_15_17` … `frac_31_50` | miRNA 21-22, siRNA vegetal 24, piRNA 26-31, tRF 30-40 |
| nucleótido 5' | `frac_5A/C/G/U` | Argonautas distintos cargan según el primer nt |
| precisión | `precision_5p` | Dicer corta preciso, la degradación no |
| mapeo | `frac_multimapeo`, `frac_librerias` | repetitivo vs reproducible |
| RNA mayoritario | `largo_mayoritario`, `gc_mayoritario`, `mayoritario_5U` | |
| estructura | `mfe`, `mfe_por_nt`, `frac_pareado_mayoritario` | un miRNA vive en el tallo de una horquilla (ViennaRNA) |

### Mapa de ficheros

| qué querés saber | dónde mirar |
| :-- | :-- |
| las reglas y todas las trampas | `CLAUDE.md` |
| qué organismos y proyectos | `data/organismos.tsv` |
| qué corridas | `data/srr_manifest.tsv` |
| qué genoma | `data/genomas.tsv` |
| qué adaptador / qué corte 4N | `data/adaptadores.tsv`, `data/extremos.tsv` |
| qué está alineado | `data/alineamientos.tsv` |
| cuánto tarda alinear | `data/calibracion.tsv` |
| qué matrices hay | `data/matrices.tsv` |
| dónde está cada cosa en Drive | `data/DRIVE.md` |
| cómo funciona YASMA y dónde no confiarle | `docs/yasma.md` |
| la matriz y sus features | `docs/matriz.md` |
| los positivos | `docs/positivos.md` |
| Colab | `docs/colab.md` |

### Cómo leer `CLAUDE.md` sin ahogarse

Es largo porque cada trampa costó una corrida. Leé primero "Qué es este
proyecto", "Dataset" y "Entrenamiento vs aplicación". Las "Trampas conocidas"
consultalas cuando algo da un número raro: casi siempre ya pasó antes. Los
patrones que se repiten:

- **Un error que no falla ruidosamente** (adaptador equivocado → fastq vacío;
  genoma equivocado → 0% alineado con código de salida 0). Por eso cada paso
  tiene su `verificar`.
- **Un número estimado tratado como medido** (las columnas `runs` y `spots_M`
  de la spec, los bytes por read). Por eso todo sale de `data/` y de
  `calibracion.tsv`.
- **Mirar el número, no el veredicto**: `ok` al lado de 67% sin alinear.

---

## 3. Guía de comandos Python

Todos los scripts son de línea de comando (`argparse`) y se corren desde la
raíz del repo. En Colab los llaman los notebooks; podés correrlos también a
mano en una celda con `!`.

### Los que vas a usar para seguir

**`scripts/matriz.py`** — la matriz de features. Subcomandos en orden:

```bash
./scripts/matriz.py anotar BAM DIR
```
Corre `yasma tradeoff` sobre el BAM (exige el parche de memoria).

```bash
./scripts/matriz.py features DIR BAM --org gadmo --rol primario --genoma G.fna -o M.tsv
```
Una fila por locus. Comprueba que `reads_bam` == `Reads` de YASMA.

```bash
./scripts/matriz.py origen M.tsv --genoma G.fna --rrna DB.fasta
```
Marca `nuclear` / `rrna` / `organelo` y recalcula `log_rpm` sin esos reads.

```bash
./scripts/matriz.py etiquetar M.tsv maduros.fa
```
Columna `y` (y `y_ref`, `y_mm`, `y_dlen` para ver con qué coincidió).

```bash
./scripts/matriz.py exportar M1.tsv M2.tsv M3.tsv -o features.tsv
```
Solo primarios de entrenamiento, sin las columnas de etiqueta extra. Es lo que lee `loo_cv.py`.

```bash
./scripts/matriz.py replica primario.tsv duplicado.tsv -o replica.tsv
```
¿El locus reaparece en el duplicado? Va a un fichero aparte, nunca a la matriz.

```bash
./scripts/matriz.py excel M1.tsv M2.tsv -o features.xlsx
```
Para mirarlas, con diccionario de columnas.

**`scripts/loo_cv.py`** — el PU learning:

```bash
./scripts/loo_cv.py --self-test
```

```bash
./scripts/loo_cv.py features.tsv
```

```bash
./scripts/loo_cv.py features.tsv --metodo bagging_pu --k-frac 0.05
```

### Los del alineamiento (los llama la cola)

| comando | qué hace |
| :-- | :-- |
| `scripts/cola.py` | alinea todo lo que falta, reanudable (§8 de `20_alinear`) |
| `scripts/reparto.py --maquinas ...` | reparte proyectos entre varias máquinas |
| `scripts/de_quien.py <proy> <org>` | ¿de quién son los reads que no alinean? (huésped, 4N) |
| `scripts/extremos.py requeridos <org> <rol>` | qué corte 4N le toca a cada corrida |
| `scripts/yasma_parche.py`, `scripts/tradeoff_parche.py` | parches de memoria a YASMA, sin cambiar la salida |
| `scripts/tradeoff_control.py <bam>` | prueba que el parche de `tradeoff` da lo mismo que el original |
| `scripts/colab_git.py` | empuja `data/` a GitHub desde Colab (necesita `GITHUB_TOKEN` en Secrets) |

### Los de control (antes de cada push)

```bash
./tests/run_all.sh
```

```bash
./tests/mutar.py
```

```bash
./scripts/check_docs.py
```

```bash
./scripts/validate_notebooks.py
```

### El Python que vas a leer adentro de los scripts

Si querés modificar algo, estas son las piezas que se repiten:

| librería | para qué se usa acá | ejemplo |
| :-- | :-- | :-- |
| `argparse` | los subcomandos | `p = sub.add_parser("etiquetar")` |
| `csv` / `pandas` | leer y escribir TSV | `pd.read_csv(ruta, sep="\t", comment="#")` |
| `pathlib` | rutas | `RAIZ / "data" / "organismos.tsv"` |
| `subprocess` | llamar a `yasma`, `bowtie` | `subprocess.run([...], check=True)` |
| `pysam` | leer el BAM | `for r in bam.fetch(chrom, ini, fin): r.get_forward_sequence()` |
| `RNA` (ViennaRNA) | plegar la ventana | `estructura, mfe = RNA.fold(seq)` |
| `numpy` | matrices de features | `X = df[feats].to_numpy(float)` |
| `sklearn` | random forest | `RandomForestClassifier(n_estimators=300).fit(X, y)` |

Para explorar una matriz a mano en una celda de Colab:

```python
import pandas as pd
m = pd.read_csv("/content/drive/MyDrive/tesis/40_features/gadmo/primario.matriz.tsv", sep="\t")
m.shape                                    # loci × columnas
m["y"].value_counts()                      # positivos vs no etiquetados
m.groupby("y")[["log_reads", "frac_22", "mfe"]].median()   # ¿separan las features?
m[m.y == 1][["mayoritario", "y_ref", "y_mm"]].head()       # con qué coincidió cada positivo
m["origen"].value_counts()                 # nuclear / rrna / organelo
```

(La ruta de Drive exacta está en `data/DRIVE.md`.)

---

## 4. ¿Se puede hacer en R?

**Respuesta corta: la parte del modelo y el análisis sí, y es natural. El
pipeline hasta la matriz, no conviene.**

### Lo que conviene dejar en Python / Bash

- **Recorte y alineamiento** son `yasma` (Python), `cutadapt` y `bowtie`:
  herramientas de línea de comando. R solo las llamaría con `system()`; no
  gana nada.
- **`matriz.py`** depende de detalles medidos de YASMA (la regla exacta de qué
  read cuenta para un locus, el chequeo `reads_bam == Reads`) y tiene un banco
  de pruebas y mutaciones detrás. Se *podría* reescribir con Bioconductor
  (`Rsamtools`/`GenomicAlignments` para el BAM, `Biostrings` para las
  secuencias, `RNAfold` por `system()`), pero perderías esas garantías y
  tendrías dos implementaciones que pueden divergir — que es justo el tipo de
  error que el proyecto ya pagó varias veces.

### Lo que sí se puede hacer en R, sin perder nada

Todo lo que viene **después** de `matriz.py exportar`, porque el punto de
contacto es un TSV:

- el PU learning y la validación cruzada (`ranger` o `randomForest`),
- explorar las features, estadística y figuras (`tidyverse`, `ggplot2`),
- el análisis de réplica en el duplicado,
- las figuras de la tesis.

Paquetes: `ranger` (random forest rápido), `tidyverse`, `ggplot2`. Para nnPU
no hay un paquete de R maduro; bagging PU se escribe en 15 líneas (abajo).
Si en algún momento necesitás llamar código Python desde R, `reticulate` lo
hace.

### `loo_cv.py` traducido a R

Equivalente al método `bagging_pu` y a las métricas de `loo_cv.py`. Probado
con R 4 y `ranger` sobre datos sintéticos (3 organismos, 60 positivos de 600
cada uno): enriquecimiento de 8-9× sobre el azar, en 3 segundos.

```r
library(ranger)

# Bagging PU (Mordelet & Vert): todos los positivos + una submuestra de
# no etiquetados del mismo tamaño, tratada como negativa; se promedia.
bagging_pu <- function(X_tr, s_tr, X_te, n_bolsas = 25, seed = 0) {
  set.seed(seed)
  pos <- which(s_tr == 1); unl <- which(s_tr == 0)
  n <- min(length(pos), length(unl))
  acc <- numeric(nrow(X_te))
  for (b in seq_len(n_bolsas)) {
    idx <- c(pos, sample(unl, n))
    d <- data.frame(X_tr[idx, , drop = FALSE], y = factor(s_tr[idx], levels = c(0, 1)))
    rf <- ranger(y ~ ., data = d, num.trees = 300, min.node.size = 2,
                 probability = TRUE, seed = seed + b)
    acc <- acc + predict(rf, data.frame(X_te))$predictions[, "1"]
  }
  acc / n_bolsas
}

# Métricas sin negativos: recall en el top k%, enriquecimiento, percentil mediano
metricas <- function(y, score, k_frac = 0.05) {
  n <- length(score); k <- max(1, round(k_frac * n))
  orden <- order(-score)
  top <- seq_len(n) %in% orden[1:k]
  recall <- mean(top[y == 1])
  pctl <- numeric(n); pctl[orden] <- (seq_len(n) - 1) / (n - 1)
  c(n = n, n_pos = sum(y), recall_k = recall,
    enriquecimiento = recall / (k / n), pctl_mediano_pos = median(pctl[y == 1]))
}

# Estandarizar dentro de cada organismo (si no, el modelo aprende el organismo)
normaliza <- function(X, orgs) {
  for (o in unique(orgs)) {
    m <- orgs == o
    X[m, ] <- scale(X[m, , drop = FALSE])
  }
  X[is.na(X)] <- 0
  X
}

# Validación cruzada dejando un organismo afuera
loo_cv <- function(df) {
  feats <- setdiff(names(df), c("org", "locus_id", "y"))
  X <- normaliza(as.matrix(df[feats]), df$org)
  sapply(unique(df$org), function(o) {
    tr <- df$org != o
    metricas(df$y[!tr], bagging_pu(X[tr, ], df$y[tr], X[!tr, ]))
  })
}

df <- read.delim("features_entrenamiento.tsv")
round(loo_cv(df), 3)
```

Para mirar una matriz en R:

```r
library(tidyverse)
m <- read_tsv("primario.matriz.tsv", comment = "#")
count(m, y)
m |> group_by(y) |> summarise(across(c(log_reads, frac_22, mfe), median))
ggplot(m, aes(frac_22, mfe, colour = factor(y))) + geom_point(alpha = .4)
```

### Recomendación

Seguí corriendo el pipeline con los notebooks como hasta ahora, y si te
resulta más cómodo, hacé el modelo, el análisis y las figuras en R a partir de
`features_entrenamiento.tsv` y las matrices. Si lo hacés, corré también
`loo_cv.py` una vez sobre los mismos datos y comprobá que los dos den números
parecidos: no van a ser idénticos (el generador aleatorio y el random forest
son distintos), pero el enriquecimiento debería estar en el mismo orden. Si
no, uno de los dos tiene un error.
