---
title: "Descargar y alinear los reads del panel nuevo"
subtitle: "De elegir BioProjects a tener el BAM en Drive, organismo por organismo"
lang: es
---

Esta guía cubre el circuito completo del upstream para los seis organismos del panel nuevo que todavía no tienen nada: elegir los BioProjects, resolver el manifiesto, fijar el genoma, bajar los `.sra`, recortar y alinear.

Para los tres que ya están listos (`sclsc`, `phypa`, `prupe`) el circuito empieza directamente en el Paso 6: eso está en [`docs/guia_alineamiento.md`](guia_alineamiento.md). Para instalar y para resolver problemas, [`docs/guia_local.md`](guia_local.md).

# 1. Antes de bajar nada: el problema de la RAM

**Léelo antes de elegir BioProjects.** Dos de los tres organismos de entrenamiento del panel nuevo no entran en un portátil, y eso hay que resolverlo antes de bajar cientos de GB, no después.

## 1.1 Por qué

`yasma align` reserva `unique_d`: **un entero de Python por cada base del genoma**, armado entero antes de alinear el primer read. Medido: 8 bytes por base, más ~1.5 estimados del índice de bowtie. O sea **~10 bytes por base del ensamblado**, y **no depende de cuántos reads haya ni de cuántas librerías**: depende solo del genoma.

## 1.2 Los nueve, ordenados por lo que piden

| Organismo | Genoma (≈) | RAM que pide | ¿Entra en un Mac de 16 GB? |
| :-- | --: | --: | :-- |
| *F. graminearum* | 36 Mb | 0.4 GB | sí |
| *S. sclerotiorum* | 39 Mb | 0.4 GB | sí |
| *C. cinerea* | 37 Mb | 0.4 GB | sí |
| *A. thaliana* | 135 Mb | 1.4 GB | sí |
| *D. melanogaster* | 143 Mb | 1.4 GB | sí |
| *P. persica* | 228 Mb | 2.3 GB | sí |
| *P. patens* | 472 Mb | 4.7 GB | sí |
| ***D. rerio*** | **1 370 Mb** | **~13.7 GB** | **no, o muy justo** |
| ***M. musculus*** | **2 720 Mb** | **~27.2 GB** | **no** |

Los tamaños son aproximados, de los ensamblados de referencia habituales; el número exacto lo da `./scripts/align.sh genoma <org>`, que imprime el `unique_d` real antes de gastar la hora.

## 1.3 Lo que eso significa

**Los dos que no entran son de entrenamiento**, y el entrenamiento no se puede recortar: son los tres que tienen positivos curados por MirGeneDB. Si te quedas solo con *D. melanogaster*, no hay validación cruzada dejando un organismo afuera, que es lo que hoy sostiene la transferencia entre reinos.

Y es peor que en el panel anterior, no mejor: ahí los de entrenamiento eran de 650 Mb a 1.05 Gb, y ya entonces `galga` (1.05 Gb, ~9.8 GB de RAM) quedaba fuera de Colab Free. Ahora son 1.37 y 2.72 Gb.

Tres salidas, en orden de lo que yo probaría:

| Dónde | RAM | Sirve para |
| :-- | :-- | :-- |
| El servidor del laboratorio | depende | las dos, y sin costo |
| Colab Pro, instancia high-RAM | ~51 GB | las dos |
| Una VM en la nube con 32 GB+ | — | las dos, con costo por hora |

**Qué hacer ahora:** averigua qué RAM tiene el servidor del laboratorio antes de seguir. No bloquea nada —los otros cuatro organismos se pueden hacer mientras— pero sí decide si *M. musculus* entra en la tesis o hay que cambiarlo por un animal de genoma más chico.

## 1.4 El orden que se sigue de esto

Haz primero los baratos, y deja *D. rerio* y *M. musculus* para cuando sepas dónde corren:

1. ***D. melanogaster*** (143 Mb). Es de **entrenamiento** y es barato: te valida el circuito entero sobre el tipo de organismo que más importa.
2. ***F. graminearum*** (36 Mb) y ***C. cinerea*** (37 Mb). Baratos, y completan los hongos junto con `sclsc`.
3. ***A. thaliana*** (135 Mb). Completa las plantas junto con `phypa` y `prupe`.
4. ***D. rerio*** y ***M. musculus***, donde haya RAM.

# 2. El circuito, por organismo

**La unidad de trabajo es un organismo entero, no una fase.** Bajar los `.sra` de los seis y después alinearlos todos no cabe en el disco de un portátil: en el panel anterior eran ~1 TB. Haciendo uno completo y purgando al terminar, el pico es el de un organismo solo.

```text
  1. elegir los dos BioProjects          red, minutos
  2. perfilar cada candidato             red, minutos      ← el paso que más se salta
  3. escribir las filas en organismos.tsv              a mano
  4. resolver el manifiesto              red, segundos
  5. fijar el genoma y verificarlo       red, minutos
  6. bajar los .sra                      red, horas
  7. recortar y alinear                  CPU, horas
  8. subir el BAM a Drive y purgar
```

Los pasos 1, 2, 4, 5 y 6 necesitan red hacia la ENA y NCBI. **Tu Mac puede hacerlos todos**; esta sesión en la nube no, porque tiene esos hosts bloqueados por política. Colab sigue siendo la alternativa para el paso 6 si no quieres decenas de GB pasando por tu disco: escribe directo a Drive.

Todo lo que sigue asume el entorno activado (`micromamba activate srna2`), que estás parado en `~/tesis` y `LOCAL_ROOT` definido (§1.11 de `guia_local.md`).

# 3. Paso 1 · Elegir los dos BioProjects

Cada organismo necesita dos experimentos **independientes**: un primario para descubrir y un duplicado para validar. Que sean independientes es el punto — dos tandas del mismo grupo con el mismo diseño no validan nada.

```bash
./scripts/fetch_runs.sh buscar 'Fusarium graminearum'
```

Lista los proyectos de sRNA-seq de esa especie. Qué mirar:

| Criterio | Por qué |
| :-- | :-- |
| Grupos distintos entre primario y duplicado | si no, la validación no es independiente |
| El duplicado, con profundidad suficiente | la mediana del set anterior eran 23 corridas; `sclsc` con 2 quedó como la validación más débil del set, y eso va en métodos |
| `SINGLE`, no `PAIRED` | `fetch_runs.sh` exige SINGLE para RNA-Seq: un proyecto PAIRED cae entero en el filtro |
| Que la etiqueta diga sRNA | pero **no le creas**: eso lo decide el paso 2 |

# 4. Paso 2 · Perfilar antes de adoptar

**Este es el paso que más veces se ha saltado en este proyecto, y el más caro de saltarse.**

```bash
./scripts/fetch_runs.sh perfil PRJNA379694
```

Baja unas 20 000 lecturas y mide **dónde empieza el adaptador 3'**. Eso es lo único que separa una librería de sRNA de un mRNA. Dos cosas que *no* sirven para distinguirlos:

- **La etiqueta de la ENA.** `PRJNA379694` decía `miRNA-Seq` y `perfil` midió 1% de adaptador con insertos de 71-87 nt: es mRNA. Se descartó antes de adoptarlo. Y al revés: tres primarios del set anterior están etiquetados `RNA-Seq` o `ncRNA-Seq` y son sRNA-seq perfectamente normales.
- **`avg_len`.** Un sRNA de 22 nt corrido en 2×150 da el mismo promedio que un mRNA.

Qué esperar de la salida:

| Veredicto | Qué quiere decir |
| :-- | :-- |
| `PARECE sRNA-seq` | adelante |
| `YA RECORTADA` | sin adaptador pero con reads cortos: el read **es** el inserto. Sirve, va marcado `PRE-TRIMMED` |
| `NO PARECE sRNA-seq` | sin adaptador y con reads largos: el inserto es mayor que el read. Es mRNA. Descártalo |

Dos cosas más de la salida, que vas a necesitar después:

- **`retencion_est`** es cuántos reads sobreviven al recorte, no `adapt_pct`. cutadapt descarta los que no tienen adaptador **y** los que quedan fuera de 15-50 nt. La brecha puede ser enorme: en el set anterior un proyecto tenía 95% de adaptador y retenía 52%, porque el 20% de sus insertos medía 6-7 nt (dímeros de adaptador).
- **El inserto modal.** Si da 30-38 nt en un proyecto de sRNA, sospecha de un **kit 4N**: adaptadores que dejan 4 bases aleatorias pegadas a cada punta del inserto. No falla en el recorte —la retención se ve normal— y después alinea 0.17%. Si lo ves, mira la sección 9.

**Perfila los dos candidatos de cada organismo antes de escribir una sola fila.** En el set anterior, dos proyectos se adoptaron y hubo que reemplazarlos: `PRJNA985401` era RNA-Seq PAIRED y caía entero en el filtro, dejando a `sclsc` sin validación, y `PRJNA379694` era mRNA.

# 5. Paso 3 · Escribir las filas

`data/organismos.tsv` es la especificación: todo lo demás se genera de ahí. Dos filas por organismo, primario y duplicado:

```text
org	especie	reino	clado	rol	bioproject	runs	spots_M	strategy	assembly	nota	set_modelo
drome	Drosophila melanogaster	Animalia	Insecto	primario	PRJNAxxxxxx	...
```

Tres advertencias:

**`set_modelo` tiene que quedar bien desde el principio.** En el panel nuevo, entrenamiento son los tres animales (*D. rerio*, *M. musculus*, *D. melanogaster*) y aplicación son las tres plantas y los tres hongos. Entrenar sobre un organismo de aplicación mete los positivos dudosos de miRBase en la clase que PU learning asume limpia, y eso no se deshace.

**`runs` y `spots_M` son estimaciones, no hechos.** Difieren del manifiesto resuelto en 7 de los 19 proyectos del set anterior. Sirven para elegir; **no las conviertas en una afirmación de métodos**. Ya pasó: se escribió tres veces que la validación de `sclsc` era débil porque la columna declaraba 1 corrida, y la ENA devolvió 2.

**`assembly` puede quedar `PENDIENTE`** hasta el Paso 5.

# 6. Paso 4 · Resolver el manifiesto

```bash
./scripts/fetch_runs.sh manifest
```

Consulta la ENA y escribe `data/srr_manifest.tsv`, que es la verdad del dataset: una fila por corrida, con `read_count` y `base_count` reales.

Filtra duro, a propósito: `library_source = TRANSCRIPTOMIC` (excluye las corridas GENOMIC que varios BioProjects mezclan) y `SINGLE` para RNA-Seq (el PAIRED de un proyecto de RNA-Seq no es sRNA-seq).

**Compara lo que devolvió contra lo que esperabas.** Si un proyecto que declaraba 20 corridas devuelve 0, cayó entero en el filtro y hay que reemplazarlo — es exactamente lo que pasó con `PRJNA985401`.

Si tienes que sacar una corrida concreta, **no edites el manifiesto a mano**: la próxima `manifest` la vuelve a agregar en silencio. Va en `data/excluidas.tsv`, con la columna `motivo` diciendo **qué se midió**. Hoy tiene una sola fila, `SRR23277331`, que salió porque `perfil` encontró 0 de 40 000 reads con adaptador.

# 7. Paso 5 · Fijar el genoma

```bash
./scripts/fetch_genomes.sh resolve drome
```

Consulta NCBI y te dice cuál es el ensamblado vigente y si el candidato de `data/genomas.tsv` coincide. **No baja nada**: confirmas a mano, cambias el estado a `verificado`, y recién entonces baja. El paso manual es a propósito — un ensamblado equivocado no falla ruidosamente, alinea peor y contamina la anotación.

Qué mirar:

- **`RETIRADO por NCBI`.** Pasa más de lo que parece: tres de los nueve ensamblados del set anterior estaban `suppressed`, y dos eran de los más citados de su especie. Descargarlos habría funcionado sin error visible.
- **La cepa.** Si los datos son de una cepa concreta, el ensamblado de esa cepa vale más que la referencia de la especie, aunque `resolve` diga `DIFIERE`.
- **Contigüidad y completitud.** Ya no hace falta que coincida con el ensamblado de MirGeneDB: con el etiquetado por secuencia, se elige por calidad.

```bash
./scripts/fetch_genomes.sh fetch drome
./scripts/fetch_genomes.sh verificar drome
./scripts/drive_push.sh genomas --go
```

`verificar` **recalcula los `sha256`** contra `data/genomas.sha256` en vez de confiar en el tamaño. Ese ledger es el único registro de contra qué se alineó: un ensamblado se puede retirar o renumerar, y dentro de dos años la ruta del fichero no dice nada.

# 8. Paso 6 · Bajar los `.sra`

```bash
./scripts/fetch_runs.sh prefetch drome
```

```bash
./scripts/fetch_runs.sh prefetch drome -n 5
```

Con `-n` baja como mucho N corridas y termina; la siguiente llamada retoma donde quedó. Útil si la conexión se corta, o en Colab, cuyas sesiones se mueren solas.

**`prefetch` puede salir con código 0 sin dejar un `.sra`.** Pasa con las corridas que solo existen en formato *SRA Lite*: baja un `.sralite` y sale contento. Por eso el script no confía en el código de salida, busca el fichero, y cuando no está imprime el log y lista el staging. Si ves el aviso de formato lite, no es un error: se aceptan a propósito, y la columna `formato` de `data/sra_md5.tsv` dice cuáles son.

```bash
./scripts/fetch_runs.sh estado
./scripts/fetch_runs.sh ledger drome
./scripts/drive_push.sh sra drome --go
```

`ledger` calcula los md5 y los escribe en `data/sra_md5.tsv`. Súbelos a Drive y commitea el ledger: un `.sra` truncado **no falla ruidosamente**, alinea de menos.

> **En tu Mac.** Los `.sra` van a `$LOCAL_ROOT/sra_cache/<org>/`. Antes de empezar mira que haya disco: `df -h ~`. Y `caffeinate -i` delante del comando, que una descarga de horas con el Mac dormido se corta.

# 9. Paso 7 · Los adaptadores

```bash
./scripts/fetch_runs.sh perfil --proyectos --tsv
```

Emite las filas de `data/adaptadores.tsv` ya formateadas: traduce la familia detectada a la secuencia completa, pone `PRE-TRIMMED` en las ya recortadas y deja `-` en las que no se pueden recortar. **Pégalas, no las transcribas**: pasar filas a mano es exactamente donde se cuela un error que después no falla ruidosamente, solo recorta con la secuencia equivocada y deja el fichero casi vacío.

**Si un proyecto tiene muchas corridas, mídelas todas.** `--proyectos` mide **una** corrida por proyecto. Un BioProject puede mezclar kits, y ya pasó: `gadmo/duplicado` tenía 12 corridas, la fila se midió sobre una buena, y 6 de las 12 retuvieron 0.6-2.0% contra el 51% esperado porque venían ya recortadas. El BAM salió con un tercio de los reads y pasó `verificar`.

```bash
./scripts/fetch_runs.sh perfil --corridas drome/primario
```

Mide todas una por una y emite filas con el `RUN` en la clave, que **le ganan** a la fila del proyecto. Para un proyecto de 20 o 30 corridas, son minutos que pueden ahorrarte el día.

**Si el inserto modal dio 30-38 nt**, es probable que sea un kit 4N. Eso no se arregla con `yasma trim`, que solo sabe pasarle a cutadapt el adaptador y la ventana. La prueba es barata y no exige alinear el proyecto:

```bash
./scripts/align.sh prueba drome/primario
```

Toma N lecturas de **cada** corrida, construye un índice y mide cuánto alinea cortando o no 4 nt de cada extremo. Si el corte sube el alineamiento de ~0% a ~80%, escribe la fila en `data/extremos.tsv` y `trim.sh` recorta esas corridas con la llamada partida en dos.

# 10. Paso 8 · Recortar, alinear, subir y purgar

De aquí en adelante es el circuito de [`docs/guia_alineamiento.md`](guia_alineamiento.md) §2.3, idéntico:

```bash
./scripts/trim.sh plan drome/primario
caffeinate -is ./scripts/trim.sh correr drome/primario
./scripts/trim.sh verificar drome/primario       # NO es opcional
./scripts/align.sh genoma drome                  # mira el unique_d que imprime
./scripts/align.sh plan drome/primario           # mira la RAM
caffeinate -is ./scripts/align.sh correr drome/primario
./scripts/align.sh verificar drome/primario      # ALIN y SIN_AL
./scripts/drive_push.sh bam drome --go
./scripts/align.sh ledger
```

Repite con `drome/duplicado`, y recién entonces:

```bash
./scripts/drive_pull.sh purge sra drome
```

`purge` corre `rclone check` contra Drive y **se niega si falta algo**, salvo en `sra` y `genomas`, donde Drive es la fuente y la copia local es descartable. Aun así, comprueba que el BAM esté arriba antes de borrar.

**Escribe el número esperado antes de correr `align.sh verificar`.** Es la disciplina que ya usa el proyecto y la que atrapó el 67% de `sclsc/duplicado`. Para un organismo en cultivo puro, espera 70-90% en `ALIN`; si `SIN_AL` pasa del 50%, para y mira de dónde son esos reads con `scripts/de_quien.py` antes de seguir con el duplicado.

# 11. Trampas de la descarga

| Síntoma | Qué pasa | Qué hacer |
| :-- | :-- | :-- |
| `manifest` devuelve 0 corridas de un proyecto | era PAIRED, o `GENOMIC`: cayó entero en el filtro | reemplaza el BioProject (Paso 1) |
| El conteo del manifiesto no cuadra con `organismos.tsv` | la columna `runs` es estimación | normal; manda el manifiesto |
| `prefetch` sale 0 y no hay `.sra` | formato SRA Lite, o el resolver no encontró nada | el script lista el staging; mira el log |
| Una corrida vuelve a aparecer tras sacarla a mano | editaste el manifiesto | va en `data/excluidas.tsv`, con motivo medido |
| `resolve` dice `RETIRADO por NCBI` | el ensamblado fue suprimido | busca su reemplazo; no lo bajes |
| El recorte deja el fichero casi vacío | adaptador equivocado, o corridas ya recortadas | `trim.sh verificar` lo grita (`VACIA`); mira el Paso 7 |
| Retención 0.6-2% en algunas corridas y normal en otras | el BioProject mezcla kits | `perfil --corridas` y filas por corrida |
| Alinea ~0% con recorte y genoma correctos | kit 4N | `align.sh prueba` y `data/extremos.tsv` |
| `align.sh correr` muere con `Killed` | sin RAM: código 137 | sección 1; no es un problema del genoma |

# 12. Lista de control, por organismo

| # | Tiene que pasar antes de seguir |
| :-- | :-- |
| 1 | Los dos BioProjects son de grupos distintos |
| 2 | `perfil` dio `PARECE sRNA-seq` o `YA RECORTADA` en los dos |
| 3 | Las dos filas están en `data/organismos.tsv`, con `set_modelo` correcto |
| 4 | `manifest` devolvió un número de corridas que tiene sentido |
| 5 | `resolve` no dice `RETIRADO`; el estado quedó en `verificado` a mano |
| 6 | `fetch_genomes.sh verificar` recalculó los `sha256` y pasan |
| 7 | `fetch_runs.sh estado` no reporta faltantes; el ledger de md5 commiteado |
| 8 | Las filas de adaptador salieron de `--tsv`, no transcritas |
| 9 | Si el proyecto tiene más de ~10 corridas, `perfil --corridas` las midió todas |
| 10 | `align.sh genoma` imprimió un `unique_d` que entra en la máquina |
| 11 | Escribiste el `ALIN` esperado **antes** de correr `verificar` |
| 12 | El BAM está en Drive y su fila en `data/alineamientos.tsv`, commiteada |
| 13 | Solo entonces: `purge` de los `.sra` |

# 13. Lo que todavía no está decidido

**Dónde corren *D. rerio* y *M. musculus*.** Es la única pieza que puede obligar a cambiar el panel. Mientras no lo sepas, los otros cuatro organismos avanzan igual, pero no bajes sus `.sra`: son los dos más pesados del set y la descarga no sirve de nada si después no hay dónde alinearlos.

**Cuánto rinde tu Mac.** Todas las filas de `data/calibracion.tsv` son de 2 núcleos, así que los tiempos de la otra guía son una cota superior. `align.sh` ya anota la columna `nucleos`; la primera corrida tuya va a ser el primer punto con otro valor.

**Si hace falta repartir entre máquinas**, `scripts/reparto.py` ya lo hace: ordena del más caro al más barato, respeta la RAM de cada máquina, y los claims en `Drive/90_claims/` evitan que dos sesiones hagan el mismo proyecto. El techo medido en el set anterior era 4×, y lo marcaba el proyecto más grande.
