---
title: "Empezar el alineamiento con el panel nuevo"
subtitle: "Qué sirve de lo ya hecho, qué se puede alinear hoy y qué falta antes"
lang: es
---

El panel de 9 organismos cambió el 2026-12-10 y el repo todavía no lo refleja. Esta guía dice, con los números del repo: **qué de lo ya alineado sigue sirviendo, qué se puede alinear esta semana sin esperar nada, y qué hay que hacer antes de poder tocar los seis organismos nuevos.**

No repite la mecánica. Para instalar, para qué hace cada comando y para resolver problemas, la referencia sigue siendo [`docs/guia_local.md`](guia_local.md); aquí solo se la cita.

# 1. Dónde estás de verdad

## 1.1 El panel nuevo contra lo que hay en el repo

El panel vigente comparte **tres organismos** con el que está en `data/organismos.tsv`:

| Reino | Organismo | ¿Estaba en el repo? |
| :-- | :-- | :-- |
| Animalia (entrenamiento) | *Danio rerio* | no (estuvo en R1) |
| | *Mus musculus* | no |
| | *Drosophila melanogaster* | no |
| Plantae (aplicación) | *Arabidopsis thaliana* | no (estuvo en R1) |
| | *Prunus persica* (`prupe`) | **sí** |
| | *Physcomitrium patens* (`phypa`) | **sí** |
| Fungi (aplicación) | *Fusarium graminearum* | no |
| | *Sclerotinia sclerotiorum* (`sclsc`) | **sí** |
| | *Coprinopsis cinerea* | no |

Los seis que salen (`rhirr`, `cloro`, `maldo`, `gadmo`, `galga`, `maggi`) se llevan consigo sus corridas, sus genomas y su trabajo.

## 1.2 Los 18 proyectos del panel nuevo, uno por uno

Un proyecto es `<org>/<rol>`: el primario descubre, el duplicado valida. Son 9 × 2.

| Proyecto | BioProject | Corridas | Spots | Estado |
| :-- | :-- | --: | --: | :-- |
| `sclsc/primario` | PRJNA477286 | 18 | 183.6 M | **listo para alinear** |
| `sclsc/duplicado` | PRJNA1135930 | 2 | 32.4 M | ✅ alineado |
| `phypa/primario` | PRJNA222997 | 30 | 644.0 M | **listo para alinear** |
| `phypa/duplicado` | PRJNA277372 | 10 | 86.4 M | ✅ alineado |
| `prupe/primario` | PRJNA929031 | 8 | 89.9 M | ✅ alineado |
| `prupe/duplicado` | PRJNA780811 | 7 | 197.5 M | **listo para alinear** |
| *D. rerio* × 2 | — | — | — | falta todo |
| *M. musculus* × 2 | — | — | — | falta todo |
| *D. melanogaster* × 2 | — | — | — | falta todo |
| *A. thaliana* × 2 | — | — | — | falta todo |
| *F. graminearum* × 2 | — | — | — | falta todo |
| *C. cinerea* × 2 | — | — | — | falta todo |

**O sea: 3 de 18 hechos, 3 que puedes empezar hoy, y 12 que no tienen ni BioProject elegido.**

"Listo para alinear" quiere decir que las cuatro cosas que hacen falta ya existen y están verificadas: el `.sra` en Drive, el genoma con su `sha256` en `data/genomas.sha256`, la fila de adaptador en `data/adaptadores.tsv`, y la fila en `data/srr_manifest.tsv`.

## 1.3 Lo que se perdió, y lo que no

**Se pierden dos BAMs:** `gadmo/primario` y `gadmo/duplicado`, alineados el 1 y 2 de octubre. *Gadus morhua* ya no está en el panel. No los borres: cuestan horas y no estorban, pero su fila en `data/alineamientos.tsv` queda fuera de panel y hay que marcarla para que nadie la cuente.

**Se salvan tres:** `sclsc/duplicado`, `phypa/duplicado` y `prupe/primario`. Están en Drive, verificados, con su fila de ledger y su fila de calibración. **Vuelven a valer enteros.**

**Quedan 342 `.sra` como peso muerto** de los 417 bajados: solo 75 corridas (sclsc 20, phypa 40, prupe 15) siguen en el panel. No los borres todavía: son ~1 TB en Drive, no molestan, y borrar algo que después resulta que se necesitaba cuesta mucho más que el espacio.

**Y hay dos restos de R1 que ahora vuelven a ser útiles.** La ronda anterior tenía `arath` (3 corridas) y `danre` (42). Las dos especies están en el panel nuevo:

- **`danre`, 42 corridas ya bajadas**, es un ahorro real de descarga. Comprueba si siguen en Drive: `rclone lsf gdrive-tesis:tesis/80_sra/ --recursive | grep -c danre`. Pero **sus BAMs no sirven**: se alinearon con el bowtie de `orchestrate.sh`, que nunca llegó a este repo, no con `yasma align`. Otro alineador, otros parámetros, y sin garantía de `@RG` por corrida. Hay que re-alinear desde el `.sra`.
- **`arath`, 3 corridas**, es demasiado poco para un primario. Dará lo mismo elegir un BioProject nuevo.

# 2. Empieza por `sclsc/primario`

De los tres que puedes alinear hoy, este va primero, y no por tamaño.

## 2.1 Por qué este

**Responde una pregunta que hoy bloquea una afirmación de métodos.** `sclsc/duplicado` salió con **67.1% de reads sin ningún alineamiento válido** y solo 17.2% colocado. Eso no se puede declarar hasta saber si es el experimento o el pipeline. La hipótesis anotada es que `PRJNA1135930` sea un experimento *in planta*: *S. sclerotiorum* es necrótrofo y su sRNA se estudia sobre todo por RNAi entre reinos, así que una librería de tejido infectado sería mayoritariamente del huésped.

`PRJNA477286` debería ser cultivo puro. **Escribe el número esperado antes de correr: 80-90% alineado.** Si da eso, el 67% es el experimento y se declara; si da otra vez ~30%, el problema es tuyo y hay que buscarlo antes de gastar 20 horas en los otros dos.

Además: completa el primer organismo del panel nuevo (ya tienes su duplicado), tiene el genoma más chico de los tres (39 Mb) y es el más barato.

## 2.2 Lo que cuesta

| | `sclsc/primario` |
| :-- | :-- |
| Corridas | 18 |
| Spots | 183.6 M |
| Retención esperada | 77% → ~141 M reads recortados |
| Genoma | `GCF_000146945.2`, 39 Mb |
| RAM del alineamiento | ~0.4 GB |
| Tiempo estimado | **~2.5 h** |
| Disco, pico | ~7 GB más los `.sra` |

El tiempo sale de `data/calibracion.tsv`: `sclsc/duplicado` midió 57.9 s por millón de reads recortados, con el mismo genoma. **Esa medición es con 2 núcleos** (Colab Free). En tu Mac va a ser más rápido, pero no proporcionalmente: en `yasma align` solo bowtie es paralelo, y el pesado de los multimapeados y la escritura del BAM son Python de un hilo.

## 2.3 Los comandos

Con el entorno activado (`micromamba activate srna2`), parado en `~/tesis` y con `LOCAL_ROOT` definido (§1.11 de `guia_local.md`).

```bash
./scripts/drive_pull.sh sra sclsc --go
```

```bash
./scripts/trim.sh plan sclsc/primario
```

```bash
caffeinate -is ./scripts/trim.sh correr sclsc/primario
```

```bash
./scripts/trim.sh verificar sclsc/primario
```

**Este `verificar` no es opcional.** Recortar con el adaptador equivocado no falla: deja el `.t.fq.gz` casi vacío y todo sigue en verde. Espera ~77% medido contra 77% esperado. Si alguna corrida sale `VACIA`, para acá y mira la sección 3.2.

```bash
./scripts/align.sh genoma sclsc
```

Verifica el `sha256` del `.fna.gz` contra el ledger, descomprime y construye el índice de bowtie con todos tus núcleos, **fuera** del reloj del alineamiento. El índice de 39 Mb es rápido.

```bash
./scripts/align.sh plan sclsc/primario
```

Te dice cuánta RAM pide y cuánta hay libre. Si no entra, no empieces.

```bash
caffeinate -is ./scripts/align.sh correr sclsc/primario
```

```bash
./scripts/align.sh verificar sclsc/primario
```

## 2.4 Qué mirar en la salida

`verificar` emite dos columnas que **no suman 100 y no tienen por qué**, porque miden cosas distintas:

| Columna | Qué es | Qué significa si es alta |
| :-- | :-- | :-- |
| `ALIN` | reads colocados en una posición | — |
| `SIN_AL` | reads sin **ningún** alineamiento válido (`XY:Z:N`) | no son de este genoma: ensamblado equivocado, contaminación, o el huésped |

Lo que queda entre las dos alineó pero no se colocó: por encima de `--max_random 3` (`XY:Z:Q`) o por encima de `-m 50` (`XY:Z:H`).

**Tu número es `ALIN`, y lo esperado es 80-90%.** Si sale así, anótalo: el 67% de `sclsc/duplicado` queda explicado como un experimento *in planta* y eso se declara en métodos.

Si en cambio `SIN_AL` vuelve a pasar del 50%, no sigas con los otros proyectos. Lo que hay que mirar entonces es si los reads son del huésped, y la herramienta es `scripts/de_quien.py`, que ya existe: alinea una muestra contra miRNAs de planta y prueba cortar bases de los extremos.

```bash
./scripts/drive_push.sh bam sclsc
```

```bash
./scripts/align.sh ledger
```

El `ledger` conserva las filas de otros proyectos y solo reemplaza la del que acabas de alinear. Después, commit de `data/alineamientos.tsv` y `data/calibracion.tsv`.

# 3. Los otros dos

## 3.1 `prupe/duplicado`, el segundo

| | |
| :-- | :-- |
| BioProject | PRJNA780811, 7 corridas, 197.5 M spots |
| Retención esperada | 90% → ~178 M reads |
| Genoma | `GCF_000346465.2`, 228 Mb (ya construido si hiciste el primario) |
| RAM | ~2.3 GB |
| Tiempo | **~5.5 h** (108 s/M medidos en `prupe/primario`) |

Mismos comandos, cambiando el filtro. Completa el segundo organismo.

## 3.2 `phypa/primario`: mide los adaptadores antes de recortar

Este es el caro (~14 h) y el que tiene un riesgo concreto. **Hay una comprobación de minutos que puede ahorrarte el día entero.**

El problema: `data/adaptadores.tsv` tiene **una fila por BioProject**, y esa fila se midió sobre **una sola corrida**. `phypa/primario` tiene **30**. Ya pasó exactamente esto con `gadmo/duplicado`: 12 corridas, la fila del proyecto medida sobre una buena, y **6 de las 12 retuvieron 0.6-2.0% contra el 51% esperado** porque venían ya recortadas y `cutadapt --trimmed-only` tiraba casi todo. El BAM salió con un tercio de los reads y pasó `verificar`.

Antes de recortar 644 M spots:

```bash
./scripts/fetch_runs.sh perfil --corridas phypa/primario
```

Mide las 30 una por una. Si todas se parecen a la fila del proyecto (RA3, 86%, inserto 21), sigue tranquilo. Si alguna sale distinta, emite su fila con el `RUN` en la clave, y esa fila **le gana** a la del proyecto: la pegas en `data/adaptadores.tsv` y recortas con lo correcto desde el principio.

| | |
| :-- | :-- |
| BioProject | PRJNA222997, 30 corridas, 644.0 M spots |
| Retención esperada | 69% → ~444 M reads |
| Genoma | `GCF_000002425.5`, 472 Mb |
| RAM | ~4.7 GB |
| Tiempo | **~14 h** más ~26 min de índice |
| Disco, pico | ~31 GB más los `.sra` |

Dos cosas que vas a ver y **son normales**, no bugs:

- **El proyecto está etiquetado `RNA-Seq`**, no miRNA-Seq. Es RNA-Seq con fraccionamiento por tamaño. `perfil` ya lo verificó: 86% de adaptador, inserto modal 21 nt. Es sRNA-seq de verdad y la etiqueta de la ENA está mal. Va declarado en métodos.
- **Mucho rRNA y cloroplasto.** El arreglo en tándem de rDNA de `phypa` (`NC_037272.2`) se lleva el 28% de los reads y el cloroplasto otro 13%. No es un problema del alineamiento; se corrige aguas abajo con `matriz.py origen`, que recalcula `log_rpm` sin esos reads.

## 3.3 Ninguno de los tres necesita corte de extremos

`data/extremos.tsv` está vacío, y para estos tres está bien. Los kits 4N —los que dejan bases aleatorias pegadas al inserto y hacen que un read no alinee aunque el recorte se vea perfecto— se delatan por un inserto modal alto: `rhirr/duplicado` tenía 32 nt. Los tres de acá tienen **21, 21 y 24 nt**, que es lo esperable. No hay nada que medir ni que cortar.

# 4. Los seis organismos nuevos

Antes de alinear uno solo de ellos hay que rehacer el upstream completo. Son siete pasos, y **los seis primeros necesitan red hacia la ENA y NCBI**, así que van en Colab (`notebooks/10_descarga_runs.ipynb` y `descarga_genomas.ipynb`): esta sesión en la nube tiene esos hosts bloqueados por política, y tu Mac puede, pero el notebook ya tiene todo el circuito armado.

| # | Paso | Comando | Dónde |
| :-- | :-- | :-- | :-- |
| 1 | Buscar proyectos candidatos de cada especie | `fetch_runs.sh buscar 'Fusarium graminearum'` | Colab |
| 2 | **Perfilar cada candidato antes de adoptarlo** | `fetch_runs.sh perfil PRJxxxxxx` | Colab |
| 3 | Escribir las 12 filas nuevas en `data/organismos.tsv` | a mano | tu Mac |
| 4 | Resolver el manifiesto contra la ENA | `fetch_runs.sh manifest` | Colab |
| 5 | Fijar los 6 genomas y verificar `sha256` | `fetch_genomes.sh resolve` / `verificar` | Colab |
| 6 | Bajar los `.sra` a Drive | `fetch_runs.sh prefetch` | Colab |
| 7 | Emitir las filas de adaptador | `fetch_runs.sh perfil --proyectos --tsv` | Colab |

**El paso 2 es el que más veces se ha saltado y el que más cuesta.** Dos BioProjects fueron adoptados y después descartados por no ser sRNA-seq: `PRJNA985401` era RNA-Seq PAIRED y caía entero en el filtro, y `PRJNA379694` estaba etiquetado `miRNA-Seq` pero `perfil` midió 1% de adaptador con insertos de 71-87 nt, o sea mRNA. La etiqueta de la ENA no sirve, y `avg_len` tampoco: un sRNA de 22 nt corrido en 2×150 da el mismo promedio que un mRNA. Lo único que separa los dos casos es **dónde empieza el adaptador**, y eso es lo que mide `perfil`.

Para elegir bien, dos criterios que ya están probados en este proyecto: que el primario y el duplicado sean experimentos **independientes** (grupos distintos, no dos tandas del mismo), y que el duplicado tenga profundidad suficiente para validar — la mediana del set anterior eran 23 corridas, y `sclsc` con 2 quedó como la validación más débil.

Una vez hechos los siete, esos organismos entran en el mismo circuito de la sección 2.

# 5. Lo que hay que arreglar en el repo

Nada de esto bloquea el alineamiento, pero cuanto más tarde se haga, más cosas quedan apoyadas en el panel viejo.

| Qué | Dónde | Por qué |
| :-- | :-- | :-- |
| 12 filas nuevas, 12 que salen | `data/organismos.tsv` | es la especificación; todo lo demás se genera de ahí |
| La tabla del dataset y la de entrenamiento/aplicación | `CLAUDE.md` | hoy describe el panel viejo, y quien lea solo eso va a suponer el equivocado |
| La tabla de organismos | `README.md` | ídem |
| Marcar las dos filas de `gadmo` como fuera de panel | `data/alineamientos.tsv` | para que no se cuenten como progreso |
| Volver a correr los chequeos | `./scripts/check_docs.py` | cruza los docs contra `data/` y va a gritar cuando el manifiesto cambie |

Y una advertencia sobre `set_modelo`: en el panel nuevo los tres de **entrenamiento** son los tres animales (*D. rerio*, *M. musculus*, *D. melanogaster*) y los seis de aplicación son plantas y hongos. Es la misma transferencia entre reinos que ya estaba declarada como la parte más frágil del diseño, así que la columna `set_modelo` de las filas nuevas tiene que quedar bien desde el principio: entrenar sobre un organismo de aplicación mete falsos positivos de miRBase en la clase que PU learning asume limpia, y eso no se deshace.

# 6. Chuleta

```bash
micromamba activate srna2
cd ~/tesis

# 1. sclsc/primario  (~2.5 h)  — escribe antes: espero ALIN 80-90%
./scripts/drive_pull.sh sra sclsc --go
./scripts/trim.sh plan sclsc/primario
caffeinate -is ./scripts/trim.sh correr sclsc/primario
./scripts/trim.sh verificar sclsc/primario          # ~77%; VACIA = para acá
./scripts/align.sh genoma sclsc
./scripts/align.sh plan sclsc/primario              # mira la RAM
caffeinate -is ./scripts/align.sh correr sclsc/primario
./scripts/align.sh verificar sclsc/primario         # ALIN y SIN_AL
./scripts/drive_push.sh bam sclsc
./scripts/align.sh ledger

# 2. prupe/duplicado  (~5.5 h)
./scripts/drive_pull.sh sra prupe --go
#    ...los mismos, con prupe/duplicado

# 3. phypa/primario  (~14 h)  — PRIMERO esto:
./scripts/fetch_runs.sh perfil --corridas phypa/primario
#    ...y recién después los mismos, con phypa/primario
```

# 7. Lista de control

| # | Tiene que pasar |
| :-- | :-- |
| 1 | Escribiste `ALIN 80-90%` para `sclsc/primario` **antes** de correr |
| 2 | `trim.sh verificar` da ~77% medido y ninguna corrida `VACIA` |
| 3 | `align.sh plan` dice que la RAM entra, antes de empezar |
| 4 | `align.sh verificar` da `ALIN` dentro de lo que escribiste; si no, para |
| 5 | El BAM está en Drive y su fila en `data/alineamientos.tsv`, commiteada |
| 6 | `data/calibracion.tsv` tiene la fila nueva, con `nucleos` correcto |
| 7 | Antes de `phypa/primario`, `perfil --corridas` midió las 30 |
| 8 | Las 12 filas del panel nuevo están en `data/organismos.tsv` antes de tocar los 6 organismos nuevos |
| 9 | Ningún organismo de aplicación quedó marcado `entrenamiento` |

# 8. Lo que no sabes todavía

Dos cosas que esta guía no puede responder y conviene tener presentes:

**Si `sclsc/primario` da ~30% alineado en vez de 80-90%**, la hipótesis *in planta* se cae y el problema está en el pipeline o en el ensamblado. Es poco probable —`sclsc/duplicado` tuvo 99% de retención en el recorte, inserto modal 22 nt y cero reads descartados por longitud, y contra un genoma equivocado bowtie da ~0%, no 33%— pero es justo la razón por la que este proyecto va primero y no `phypa`.

**Cuánto ganas con los núcleos de tu Mac** no está medido. Todas las filas de `data/calibracion.tsv` son de 2 núcleos. La primera corrida tuya con más va a ser el primer punto, y `align.sh` ya anota la columna `nucleos` para que no se mezclen. No extrapoles las horas de esta guía hacia abajo hasta tener esa fila.
