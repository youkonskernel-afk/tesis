#!/usr/bin/env bash
# Alineamiento con `yasma align` (bowtie1 nativo, pesado estilo ShortStack3).
#
#   ./scripts/align.sh genoma    [<org>]            verifica y descomprime el FASTA
#   ./scripts/align.sh fasta     <org>              idem, sin índice; imprime la ruta
#   ./scripts/align.sh parche                       parcha yasma (ver yasma_parche.py)
#   ./scripts/align.sh plan      [<org>[/<rol>]]    que se haria, sin hacerlo
#   ./scripts/align.sh correr    [<org>[/<rol>]]    alinea
#   ./scripts/align.sh estado    [<org>[/<rol>]]    que esta alineado y que falta
#   ./scripts/align.sh verificar [<org>[/<rol>]]    el BAM contra el manifiesto
#   ./scripts/align.sh ledger                       junta los alineado.tsv en data/
#   ./scripts/align.sh prueba    <org>/<rol> [N]    prueba de extremos 4N sobre una
#                                                   muestra, sin alinear el proyecto
#
# El filtro es un organismo (`galga`) o un organismo y un rol (`galga/primario`),
# igual que en trim.sh. La unidad es el proyecto YASMA <org>_<rol>: un BAM por
# organismo y rol, con un @RG por corrida.
#
# Variables: PROY_DIR, GENOMES_DIR, BAM_DIR, MANIFEST, EXTREMOS_TSV, CORES,
# MAX_MULTI, MAX_RANDOM, UNIQUE_LOCALITY, OFFRATE, FORZAR, MEMINFO.
#
# POR QUE `yasma align` Y NO UN BOWTIE PROPIO
# Hasta que se leyo el codigo de v1.1.1, este repo daba por hecho que `yasma
# align` envolvia a ShortStack y que usarlo costaria el `-m 50` medido en danre.
# Las dos cosas son falsas: el wrapper de ShortStack (src/yasma/align.py) esta
# COMENTADO en __init__.py, y el comando que se registra es nativealign.py, un
# bowtie1 nativo cuyo `--max_multi` vale 50 por defecto. O sea que el -m 50 no
# se pierde: es el default, y aca va explicito igual.
#
# Lo que hace, por libreria y contra el mismo indice:
#   1. unique  bowtie -v 1 -S -m 1 --best --strata --offrate N --max <f>
#   2. multi   sobre ese fichero, -m <max_multi> -a --best --strata; pesa cada
#              posicion por la cobertura unica en una ventana de
#              unique_locality/2 y elige por sorteo ponderado. Empate con mas de
#              max_random sitios -> sin mapear (XY:Z:Q)
#   3. over    los que pasan max_multi NO se tiran: van al BAM como no mapeados
#              con XY:Z:H
#
# Tres cosas que esto nos da y que habia que construir a mano:
#   - `-v 1` cuenta mismatches e IGNORA las calidades, asi que la calidad
#     sintetica unica de las 2 corridas SRA Lite (SRR317135, SRR1066790) no
#     cambia el alineamiento. Cierra esa nota de metodos.
#   - Escribe @RG por libreria en la cabecera y por read. `yasma tradeoff` hace
#     header['RG'] sin .get(): un BAM sin read groups no degrada, tira KeyError.
#     El nombre sale de get_rg(), que pela .gz/.t/.fq -> SRR123.t.fq.gz da
#     SRR123. Un @RG por corrida, ya resuelto.
#   - Aplica la ventana 15-50 y descarta los reads con N AL ALINEAR (XY:Z:F).
#     Eso empareja a cloro PRJEB43636 —la unica PRE-TRIMMED, que sale del recorte
#     sin pasar por ninguna ventana— con las otras 18.
#
# DOS COSAS DEL GENOMA, LAS DOS MEDIDAS CONTRA EL BINARIO
#
# 1. TIENE QUE ESTAR ADENTRO DEL -o. `ic.check()` hace
#    value.relative_to(output_directory) sin protegerlo: un genoma compartido
#    fuera del proyecto no da un mensaje, tira ValueError. Se resuelve con un
#    symlink <proyecto>/genome -> <genomes>/<org>, que deja la ruta
#    lexicalmente adentro (validate_path usa .absolute(), no .resolve()) y el
#    indice .ebwt compartido entre el primario y el duplicado.
#
# 2. NO PUEDE IR COMPRIMIDO CON gzip
# make_bam_header() hace pysam.FastaFile(genome_file), y bowtie-build recibe el
# mismo fichero. Nuestros ensamblados estan en <genomes>/<org>/<acc>.fna.gz
# hechos con `gzip -c`, y pysam sobre eso tira OSError (medido). Por eso existe
# el modo `genoma`: verifica el sha256 del .gz contra data/genomas.sha256 —que
# es el ancla de reproducibilidad, el unico registro de contra que se alineo— y
# recien entonces descomprime. El .fna y el indice .ebwt son derivados: no se
# respaldan y estan en .gitignore.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MANIFEST="${MANIFEST:-$ROOT/data/srr_manifest.tsv}"
GENOMAS_LEDGER="${GENOMAS_LEDGER:-$ROOT/data/genomas.sha256}"
# shellcheck source=_drive_lib.sh
. "$ROOT/scripts/_drive_lib.sh"
PROY_DIR="${PROY_DIR:-$(ruta_proyectos)}"
GENOMES_DIR="${GENOMES_DIR:-$(ruta_local genomas)}"
# El BAM queda donde YASMA lo deja y ademas se enlaza aca, que es de donde
# drive_push.sh lo sube. Ver enlazar_bam().
BAM_DIR="${BAM_DIR:-$(ruta_local bam)}"
CORES="${CORES:-$(nproc 2>/dev/null || echo 1)}"
# Explicitos aunque coincidan con los defaults de yasma align: un default que
# cambie en una version nueva no avisa, y el -m 50 esta medido en danre — subirlo
# inunda la anotacion de fragmentos de tRNA.
MAX_MULTI="${MAX_MULTI:-50}"
MAX_RANDOM="${MAX_RANDOM:-3}"
UNIQUE_LOCALITY="${UNIQUE_LOCALITY:-50}"
OFFRATE="${OFFRATE:-3}"
FORZAR="${FORZAR:-0}"
# Lo que verificar corre cuando mas de la mitad no alinea en ninguna parte. Por
# variable para que el banco lo reemplace por uno falso.
DE_QUIEN="${DE_QUIEN:-$ROOT/scripts/de_quien.py}"
# Cuantos nt cortar de cada punta en los kits 4N. La escribe `prueba` y la lee
# trim.sh; aca se mira para no alinear lo recortado con otro corte.
EXTREMOS_TSV="${EXTREMOS_TSV:-$ROOT/data/extremos.tsv}"

LEDGER_ALIN=alineado.tsv

die() { echo "ERROR: $*" >&2; exit 1; }

# --- manifiesto (mismo criterio que trim.sh) ----------------------------------

proyectos() {
  local filtro="${1:-}" org rol=""
  [[ -f "$MANIFEST" ]] || die "no existe $MANIFEST — corré: fetch_runs.sh manifest"
  if [[ "$filtro" == */* ]]; then org="${filtro%%/*}"; rol="${filtro##*/}"; else org="$filtro"; fi
  awk -F'\t' -v o="$org" -v r="$rol" '
    NR>1 && (o=="" || $1==o) && (r=="" || $4==r) {
      k = $1 "\t" $4
      if (!(k in visto)) { visto[k]=1; print k }
    }' "$MANIFEST"
}

corridas() {
  awk -F'\t' -v o="$1" -v r="$2" 'NR>1 && $1==o && $4==r {print $2}' "$MANIFEST"
}

organismos() {
  local filtro="${1:-}"
  proyectos "$filtro" | cut -f1 | awk '!v[$0]++'
}

# --- el genoma ----------------------------------------------------------------

# org -> "<accession>\t<sha256 esperado>"
genoma_de() {
  awk -F'\t' -v o="$1" 'NR>1 && $1==o {print $2"\t"$4; exit}' "$GENOMAS_LEDGER"
}

# Deja en la salida la ruta del FASTA descomprimido, listo para bowtie.
# Verifica el sha256 del .gz ANTES de descomprimir: es lo unico que permite
# decir, dentro de dos años, contra que se alineo.
# Lo unico que va a stdout es la ruta: quien la llama hace fna=$(preparar_genoma
# ...) y cualquier mensaje que se escape ahi se le pega a la ruta. Por eso todo
# lo informativo va a stderr — se ve igual en la terminal y no contamina.
preparar_genoma() {
  local org="$1" acc esp dir gz fna real
  IFS=$'\t' read -r acc esp < <(genoma_de "$org")
  [[ -n "${acc:-}" ]] || die "$org no está en $(basename "$GENOMAS_LEDGER")"
  dir="$GENOMES_DIR/$org"; gz="$dir/$acc.fna.gz"; fna="$dir/$acc.fna"

  if [[ ! -s "$gz" && ! -s "$fna" ]]; then
    die "falta el genoma de $org: $gz
  Traelo con: ./scripts/drive_pull.sh genomas $org --go"
  fi

  if [[ -s "$gz" ]]; then
    real=$(sha256sum "$gz" | cut -d' ' -f1)
    [[ "$real" == "$esp" ]] || die "el sha256 de $gz no coincide con el ledger
  esperado: $esp
  medido  : $real
  No alineo contra un genoma que no es el que quedó registrado."
    echo "   $org  $acc  sha256 ok" >&2
  else
    echo "   $org  $acc  AVISO: solo está el .fna; sin el .gz no puedo comprobar el sha256" >&2
  fi

  if [[ ! -s "$fna" ]]; then
    echo "   descomprimiendo $acc.fna.gz (pysam no lee gzip plano)" >&2
    gzip -cd "$gz" > "$fna.parcial" || { rm -f "$fna.parcial"; die "no pude descomprimir $gz"; }
    mv "$fna.parcial" "$fna"
  fi
  echo "$fna"
}

# El indice de bowtie se construye ACA y no dentro de yasma align. Dos motivos,
# los dos medidos en gadmo_primario:
#  - yasma lo construye con UN hilo (nativealign.py:156 no pasa --threads), y
#    contra 670 Mb eso es una parte grande de la corrida.
#  - quedaba ADENTRO del reloj de §4: el s/M de gadmo_primario salio 156 contra
#    58 de sclsc, mezclando un costo fijo por organismo con uno por read. Con
#    dos puntos asi la recta extrapola galga a ~215 s/M y el cronograma se va a
#    cientos de horas por un artefacto de medicion.
# Mismo prefijo y mismo --offrate que usaria yasma (genome_file.with_suffix('')),
# asi que despues dice "index found" y no lo rehace. El tiempo queda en
# <acc>.indice_s, para que el reloj de §4 se pueda leer limpio.
# El indice esta completo si .indice_s existe: se escribe DESPUES de que
# bowtie-build sale bien, y es lo unico que lo distingue de uno cortado a la
# mitad. Mirar solo .rev.1.ebwt no alcanza: bowtie-build lo deja escrito antes
# de terminar, asi que un §2 interrumpido dejaba un indice roto que la corrida
# siguiente daba por bueno ("ya está"). Uno construido afuera de este script
# (por yasma, o a mano) no tiene .indice_s ni .build.log: vale si estan los seis.
indice_estado() {
  local pre="$1" f
  [[ -f "$pre.indice_s" ]] && { echo completo; return; }
  [[ -f "$pre.build.log" ]] && { echo cortado; return; }
  for f in 1 2 3 4 rev.1 rev.2; do
    [[ -s "$pre.$f.ebwt" ]] || { echo falta; return; }
  done
  echo completo
}

construir_indice() {
  local fna="$1" pre="${1%.fna}" t0 t1
  case "$(indice_estado "$pre")" in
    completo) echo "           índice bowtie: ya está"; return 0 ;;
    cortado)  echo "           índice bowtie: hay uno a medias (un bowtie-build que se cortó): lo rehago"
              rm -f "$pre".*.ebwt "$pre.build.log" ;;
  esac
  echo "           índice bowtie: construyendo (--offrate $OFFRATE, $CORES hilos)..."
  t0=$(date +%s)
  if ! bowtie-build --threads "$CORES" --offrate "$OFFRATE" "$fna" "$pre" >"$pre.build.log" 2>&1; then
    # bowtie viejo sin --threads: un hilo, pero igual afuera del reloj de §4.
    bowtie-build --offrate "$OFFRATE" "$fna" "$pre" >"$pre.build.log" 2>&1 \
      || die "bowtie-build falló sobre $fna (log: $pre.build.log)"
  fi
  t1=$(date +%s)
  [[ -f "$pre.rev.1.ebwt" ]] || die "bowtie-build terminó sin dejar $pre.rev.1.ebwt"
  echo $((t1 - t0)) > "$pre.indice_s"
  echo "           índice bowtie: listo en $(( (t1 - t0) / 60 )) min $(( (t1 - t0) % 60 )) s"
}

cmd_genoma() {
  local filtro="${1:-}" org fna
  echo "genomas    : $GENOMES_DIR"
  echo "ledger     : $GENOMAS_LEDGER"
  echo
  for org in $(organismos "$filtro"); do
    fna=$(preparar_genoma "$org")
    printf '   %-7s %s  (%s)\n' "$org" "$(basename "$fna")" \
      "$(du -h "$fna" 2>/dev/null | cut -f1)"
    # El indice se construye solo dentro de yasma align, pero decirlo aca evita
    # la sorpresa de una primera corrida que tarda media hora "sin hacer nada".
    construir_indice "$fna"
    # La RAM sale de las bases del genoma y de nada mas, asi que se puede decir
    # aca — antes de recortar, antes de alinear, antes de gastar una hora.
    printf '           RAM de yasma align: ~%s GB (%s bases x %s B)\n' \
      "$(ram_gb_de "$(bases_de "$fna")")" "$(bases_de "$fna")" "$B_POR_BASE"
  done
}

# Solo el FASTA verificado, sin el indice de bowtie: para lo que lee secuencia y
# no alinea (la matriz pliega una ventana alrededor de cada locus). Mismo sha256
# contra el ledger y misma descompresion que `genoma`, pero sin bowtie-build,
# que en un genoma de 1 Gb son horas para nada. A stdout va SOLO la ruta, para
# que se pueda hacer fna=$(align.sh fasta <org>).
cmd_fasta() {
  local org="${1:-}"
  [[ -n "$org" && "$org" != */* ]] || die "fasta pide un organismo: ./scripts/align.sh fasta <org>"
  preparar_genoma "$org"
}

# --- la memoria, que es lo que mata a los proyectos grandes -------------------

# Bases del ensamblado. Del .fai si esta (exacto e instantaneo), si no contando
# una vez y guardando el resultado al lado: es un fichero de 10 bytes y el
# genoma no cambia sin cambiar de sha256.
bases_de() {
  # Dos `local` y no uno: bash expande "$fna.bases" ANTES de asignar fna, asi
  # que en una sola linea leia la `fna` de quien llama. genoma y correr tienen
  # una con la misma ruta y andaban de casualidad; plan no tiene ninguna, y con
  # set -u la columna RAM_GB salia 0.0 en todas las filas.
  local fna="$1"
  local cache="$fna.bases"
  if [[ -s "$fna.fai" ]]; then awk -F'\t' '{s+=$2} END{print s+0}' "$fna.fai"; return; fi
  if [[ -s "$cache" ]]; then cat "$cache"; return; fi
  awk '!/^>/ { s += length($0) } END { print s+0 }' "$fna" > "$cache"
  cat "$cache"
}

# RAM que va a pedir `yasma align`, en GB, por proyecto.
#
# El termino que manda es `unique_d`: nativealign.py hace
# `unique_d[ref] = [0] * int(length)` por cada secuencia del .fai, o sea UN
# entero de Python por base del genoma. Medido en CPython: 8 bytes por
# elemento, que son los punteros de la lista. No depende de cuantos reads haya
# ni de cuantas librerias: depende SOLO del tamaño del ensamblado, y se arma
# entero antes de alinear el primer read.
#
# Encima va el indice de bowtie residente, que a --offrate 3 se estima en ~1.5
# bytes por base (2 bits del BWT mas la muestra del array de sufijos, mas denso
# que el default 5). Ese termino SI es una estimacion y esta declarado como tal.
#
# 8 + 1.5 = 10 B por base, redondeando para arriba.
B_POR_BASE=10
ram_gb_de() {  # bases -> GB con un decimal
  awk -v b="$1" -v k="$B_POR_BASE" 'BEGIN { printf "%.1f", b*k/1073741824 }'
}

# Lo que el sistema dice que hay disponible ahora mismo, en GB. Vacio si no se
# puede saber (contenedor sin /proc ni vm_stat): quien llama no chequea y lo dice.
#
# Linux: MemAvailable de /proc/meminfo. macOS no tiene /proc: ahi se estima con
# vm_stat, sumando las paginas libres, inactivas y especulativas —lo que el
# sistema entrega sin quitarle memoria a nadie— por el tamaño de pagina que
# vm_stat dice en su primera linea (16384 en Apple Silicon, 4096 en Intel). Es
# conservador: macOS ademas comprime memoria y usa swap, asi que pasarse en un
# Mac suele ser ir lento, no morir. Pero el orden de magnitud es el que importa
# para galga, y sin esto `plan` en un Mac no decia nada.
# MEMINFO es variable para que el banco pueda simular un Mac en Linux.
MEMINFO="${MEMINFO:-/proc/meminfo}"
ram_libre_gb() {
  if [[ -r "$MEMINFO" ]]; then
    awk '/^MemAvailable:/ { printf "%.1f", $2/1048576; exit }' "$MEMINFO"
  elif command -v vm_stat >/dev/null; then
    vm_stat 2>/dev/null | awk '
      /page size of/ { for (i = 1; i <= NF; i++) if ($i ~ /^[0-9]+$/) ps = $i }
      /^Pages (free|inactive|speculative):/ { v = $NF; gsub(/[^0-9]/, "", v); n += v }
      END { if (ps > 0 && n > 0) printf "%.1f", n * ps / 1073741824 }'
  fi
  return 0
}

# --- estado del recorte y del alineamiento ------------------------------------

recortadas_de() {
  local dir="$1"
  [[ -d "$dir" ]] || return 0
  python3 - "$dir" <<'PY'
import json, pathlib, sys
d = pathlib.Path(sys.argv[1])
rutas = []
led = d / 'recortadas.tsv'
if led.is_file():
    for ln in led.read_text().splitlines()[1:]:
        c = ln.split('\t')
        if len(c) > 2:
            rutas.append(c[2])
f = d / 'inputs.json'
if f.is_file():
    try:
        rutas += json.loads(f.read_text()).get('trimmed_libraries') or []
    except (json.JSONDecodeError, OSError):
        pass
visto = set()
for r in rutas:
    q = pathlib.Path(r)
    if not q.is_absolute():
        q = d / q
    if q.is_file() and q.stat().st_size > 0:
        run = q.name.split('.')[0]
        if run not in visto:
            visto.add(run); print(run)
PY
}

bam_de() { echo "$1/align/alignment.bam"; }

# Un BAM viejo respecto de lo recortado es un BAM que no tiene todo adentro. Es
# el caso de "recorte otra tanda y me olvide de re-alinear", que no falla: el
# alineamiento simplemente no incluye las corridas nuevas.
bam_al_dia() {
  local dir="$1" bam nuevo
  bam=$(bam_de "$dir")
  [[ -s "$bam" ]] || return 1
  nuevo=$(find "$dir/trim" "$dir/untrimmed" -newer "$bam" -type f 2>/dev/null | head -1)
  [[ -z "$nuevo" ]]
}

cmd_estado() {
  local filtro="${1:-}" org rol dir n_rec n_man bam est
  printf '%-18s %10s %10s  %s\n' PROYECTO CORRIDAS RECORTADAS BAM
  local t_bam=0 t_proy=0
  while IFS=$'\t' read -r org rol; do
    dir="$PROY_DIR/${org}_${rol}"
    n_man=$(corridas "$org" "$rol" | grep -c .)
    n_rec=$(recortadas_de "$dir" | grep -c . || true)
    bam=$(bam_de "$dir")
    if [[ ! -s "$bam" ]]; then est="falta"
    elif bam_al_dia "$dir"; then est="$(du -h "$bam" | cut -f1)"; t_bam=$((t_bam+1))
    else est="DESACTUALIZADO"; fi
    printf '%-18s %10d %10d  %s\n' "${org}_${rol}" "$n_man" "$n_rec" "$est"
    t_proy=$((t_proy+1))
  done < <(proyectos "$filtro")
  echo
  echo "total: $t_bam de $t_proy proyectos con BAM al día"
}

cmd_plan() {
  local filtro="${1:-}"
  echo "manifiesto : $MANIFEST"
  echo "proyectos  : $PROY_DIR"
  echo "genomas    : $GENOMES_DIR"
  echo "BAMs a     : $BAM_DIR  (para drive_push.sh bam <org>)"
  echo "bowtie     : -v 1, -m $MAX_MULTI, max_random $MAX_RANDOM, locality $UNIQUE_LOCALITY, offrate $OFFRATE, $CORES cores"
  echo
  local org rol dir n_man n_rec acc _esp listos=0 sin_trim=0 hechos=0 total=0
  local ram_hay; ram_hay=$(ram_libre_gb)
  [[ -z "$ram_hay" ]] || echo "RAM libre  : $ram_hay GB"
  echo
  printf '%-18s %-16s %10s %10s %7s  %s\n' PROYECTO GENOMA CORRIDAS RECORTADAS RAM_GB ESTADO
  while IFS=$'\t' read -r org rol; do
    dir="$PROY_DIR/${org}_${rol}"
    n_man=$(corridas "$org" "$rol" | grep -c .)
    n_rec=$(recortadas_de "$dir" | grep -c . || true)
    IFS=$'\t' read -r acc _esp < <(genoma_de "$org")
    local est
    if [[ -s "$(bam_de "$dir")" ]] && bam_al_dia "$dir" && [[ "$FORZAR" != "1" ]]; then
      est="ya alineado"; hechos=$((hechos+1))
    elif [[ "$n_rec" -eq 0 ]]; then
      est="NADA RECORTADO"; sin_trim=$((sin_trim+1))
    elif [[ "$n_rec" -lt "$n_man" ]]; then
      est="RECORTE INCOMPLETO ($((n_man-n_rec)) faltan)"; sin_trim=$((sin_trim+1))
    else
      est="por alinear"; listos=$((listos+1))
    fi
    # La RAM solo se puede decir si el FASTA ya esta descomprimido; si no,
    # va '?' en vez de un numero inventado. `align.sh genoma` lo llena.
    local fna_p="$GENOMES_DIR/$org/${acc}.fna" ram_p="?"
    [[ -s "$fna_p" ]] && ram_p=$(ram_gb_de "$(bases_de "$fna_p")")
    if [[ "$ram_p" != "?" && -n "$ram_hay" ]] \
       && awk -v p="$ram_p" -v h="$ram_hay" 'BEGIN{exit !(p > h)}'; then
      est="$est / NO ENTRA EN RAM"
    fi
    printf '%-18s %-16s %10d %10d %7s  %s\n' "${org}_${rol}" "${acc:-SIN GENOMA}" "$n_man" "$n_rec" "$ram_p" "$est"
    total=$((total+1))
  done < <(proyectos "$filtro")
  [[ $total -gt 0 ]] || die "el filtro '${filtro:-(todo)}' no encontró ningún proyecto"
  echo
  echo "$total proyectos: $hechos ya alineados, $listos por alinear, $sin_trim sin recorte completo"
  [[ $sin_trim -eq 0 ]] || echo "Recortá primero con: ./scripts/trim.sh correr <org>[/<rol>]" >&2
}

# El BAM se queda donde YASMA lo puso —inputs.json guarda esa ruta absoluta y
# `tradeoff` la lee— y ademas se enlaza a <bams>/<org>/<rol>.bam, que es de donde
# drive_push.sh sube. Un hard link no cuesta disco y las dos rutas quedan
# validas; si el enlace no se puede (otro filesystem) se copia y se avisa,
# porque 340 GB duplicados son una decision y no un detalle.
enlazar_bam() {
  local org="$1" rol="$2" dir="$3" bam destino f
  bam=$(bam_de "$dir")
  mkdir -p "$BAM_DIR/$org"
  for f in "$bam" "$bam.bai"; do
    [[ -s "$f" ]] || continue
    destino="$BAM_DIR/$org/$rol.bam${f##*.bam}"
    rm -f "$destino"
    if ! ln "$f" "$destino" 2>/dev/null; then
      echo "   aviso: no pude hacer hard link, copio ($(du -h "$f" | cut -f1))" >&2
      cp "$f" "$destino"
    fi
  done
  echo "   BAM en $BAM_DIR/$org/$rol.bam"
}

# Que se alineo y contra que. inputs.json guarda la RUTA del genoma, que no dice
# nada dentro de dos años; esto guarda el accession y el sha256 del .gz, que es
# lo que va en metodos, mas los parametros de bowtie que se usaron.
registrar() {
  local dir="$1" org="$2" rol="$3" acc="$4" sha="$5"
  local f="$dir/$LEDGER_ALIN"
  [[ -f "$f" ]] || printf 'proyecto\torg\trol\taccession\tsha256_gz\tmax_multi\tmax_random\tunique_locality\toffrate\tcorridas\tfecha_utc\n' > "$f"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "${org}_${rol}" "$org" "$rol" "$acc" "$sha" \
    "$MAX_MULTI" "$MAX_RANDOM" "$UNIQUE_LOCALITY" "$OFFRATE" \
    "$(recortadas_de "$dir" | grep -c . || true)" \
    "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$f"
}

cmd_correr() {
  local filtro="${1:-}"
  command -v yasma >/dev/null || die "no está yasma en el PATH (ver docs/yasma.md)"
  command -v bowtie >/dev/null || die "no está bowtie: yasma align lo llama directo"
  command -v bowtie-build >/dev/null || die "no está bowtie-build: hace falta para el índice"
  # Sin el parche, la etapa `over` levanta un bowtie por libreria y no lo espera
  # ni lee su salida: quedan todos vivos con el indice en RAM. gadmo_duplicado
  # (12 librerias, 670 Mb) murio asi con `Killed` al 96.5%. Ver yasma_parche.py.
  "$ROOT/scripts/yasma_parche.py" --verificar >/dev/null 2>&1 \
    || die "falta el parche de yasma (etapa 'over' = un bowtie huérfano por librería).
  Aplicalo con: ./scripts/yasma_parche.py
  El detalle está en ese fichero y en docs/yasma.md."

  local org rol dir n_man n_rec fna acc esp n_proy=0 n_bases ram_pide ram_hay rc
  while IFS=$'\t' read -r org rol; do
    n_proy=$((n_proy+1))
    dir="$PROY_DIR/${org}_${rol}"
    echo "== ${org}_${rol}"

    if [[ -s "$(bam_de "$dir")" ]] && bam_al_dia "$dir" && [[ "$FORZAR" != "1" ]]; then
      echo "   ya alineado (FORZAR=1 para rehacerlo)"
      continue
    fi

    # Alinear un recorte incompleto no falla: sale un BAM al que le faltan
    # corridas, y nada lo dice. Es el mismo modo de fallo que el adaptador
    # equivocado, un paso mas abajo.
    n_man=$(corridas "$org" "$rol" | grep -c .)
    n_rec=$(recortadas_de "$dir" | grep -c . || true)
    if [[ "$n_rec" -lt "$n_man" ]]; then
      echo "   recorte incompleto: $n_rec de $n_man. Corré primero:" >&2
      echo "     ./scripts/trim.sh correr $org/$rol" >&2
      die "no alineo un proyecto a medio recortar"
    fi

    # Recortado VACIO no es recortado. Pasó con gadmo_duplicado: 6 de 12 corridas
    # recortadas con la secuencia equivocada (0.6-2.0% de retención), el guardia
    # de §3 cortó, pero §4 se corrió igual y el conteo de arriba dio 12 de 12. El
    # BAM salió con 16 M reads en vez de ~53, pasó `verificar` —una librería de
    # 50 mil reads alinea perfecto— y llegó a Drive como bueno. El ledger del
    # recorte tiene la retención medida por corrida (columna 6); por debajo del
    # 5% es el mismo umbral de VACIA de `trim.sh verificar`.
    vacias=$(awk -F'\t' 'NR>1 && $6 ~ /^[0-9.]+$/ && $6+0 < 5 {printf "%s(%s%%) ", $1, $6}' \
             "$dir/recortadas.tsv" 2>/dev/null || true)
    if [[ -n "$vacias" ]]; then
      echo "   corridas recortadas casi vacías: $vacias" >&2
      echo "   Casi seguro la secuencia equivocada. Corré:" >&2
      echo "     ./scripts/trim.sh verificar $org/$rol" >&2
      echo "   y si son algunas y no todas: perfil --corridas $org/$rol, la fila de" >&2
      echo "   cada corrida en data/adaptadores.tsv, y trim.sh rehacer $org/$rol <RUNs>" >&2
      die "no alineo un proyecto con librerías vacías: el BAM saldría incompleto y pasaría verificar"
    fi

    # Recortado con otro corte de extremos que el que pide data/extremos.tsv. Es
    # rhirr_duplicado: recortado antes de saber que el kit era 4N, alinea 0.17%
    # y ~2.5 h para enterarse. La tabla manda; trim.sh rehace lo desactualizado.
    local desact
    desact=$("$ROOT/scripts/extremos.py" --tabla "$EXTREMOS_TSV" desactualizadas "$dir" "$org") \
      || die "no pude leer $EXTREMOS_TSV (ver arriba)"
    if [[ -n "$desact" ]]; then
      echo "   corridas recortadas con otro corte de extremos (corrida, aplicado, pide):" >&2
      sed 's/^/     /' <<<"$desact" >&2
      echo "   Re-recortalas con: ./scripts/trim.sh correr $org/$rol" >&2
      die "no alineo un recorte que no corta lo que pide $EXTREMOS_TSV"
    fi

    IFS=$'\t' read -r acc esp < <(genoma_de "$org")
    fna=$(preparar_genoma "$org")

    # yasma solo mira si existe .rev.1.ebwt para decidir no construirlo, y un
    # bowtie-build cortado lo deja escrito: alinearia contra un indice roto.
    if [[ "$(indice_estado "${fna%.fna}")" == cortado ]]; then
      echo "   el índice de bowtie quedó a medias (un bowtie-build que se cortó). Corré:" >&2
      echo "     ./scripts/align.sh genoma $org" >&2
      die "no alineo contra un índice incompleto"
    fi

    # La RAM, ANTES de arrancar. `unique_d` se arma entero al principio y sale
    # de las bases del genoma, no de los reads: se sabe en un segundo o a las
    # seis horas con un `Killed` que no dice nada. El aviso no corta —hay
    # maquinas con swap, y el numero del indice es estimado— pero queda escrito
    # arriba del log, que es donde se lo busca despues.
    n_bases=$(bases_de "$fna"); ram_pide=$(ram_gb_de "$n_bases"); ram_hay=$(ram_libre_gb)
    if [[ -z "$ram_hay" ]]; then
      echo "   RAM: pide ~${ram_pide} GB (no pude saber cuánta hay libre: ni /proc/meminfo ni vm_stat)"
    elif awk -v p="$ram_pide" -v h="$ram_hay" 'BEGIN{exit !(p > h)}'; then
      echo "   RAM: pide ~${ram_pide} GB y hay ${ram_hay} GB libres — ESTO SE VA A QUEDAR SIN MEMORIA" >&2
      echo "        son $B_POR_BASE B por base de $acc ($n_bases bases), casi todo unique_d" >&2
    else
      echo "   RAM: pide ~${ram_pide} GB, hay ${ram_hay} GB libres"
    fi

    # EL GENOMA TIENE QUE ESTAR ADENTRO DEL -o. `ic.check()` hace
    # value.relative_to(output_directory) SIN protegerlo, asi que un genoma
    # compartido fuera del proyecto tira ValueError y no un mensaje. Es la misma
    # trampa que las librerias de `yasma adapter`, una fase mas abajo.
    #
    # La salida es un symlink al directorio de genomas del organismo, no una
    # copia: `validate_path` hace Path(v).absolute() y NO .resolve(), asi que la
    # ruta queda lexicalmente adentro del proyecto y pasa el chequeo, mientras
    # que el fichero real —y sobre todo el indice .ebwt que yasma construye al
    # lado— siguen siendo UNO por organismo. Con un symlink por fichero en vez
    # de por directorio, bowtie-build correria dos veces por organismo (horas,
    # en un genoma de 1 Gb) y habria 18 indices en vez de 9.
    ln -sfn "$GENOMES_DIR/$org" "$dir/genome"

    # Parado adentro del directorio del proyecto, con -o absoluto: YASMA guarda
    # las rutas relativas al output_directory y despues las abre desde el CWD.
    ( cd "$dir" && yasma align -o "$dir" -g "$dir/genome/$(basename "$fna")" \
        --cores "$CORES" --max_multi "$MAX_MULTI" --max_random "$MAX_RANDOM" \
        --unique_locality "$UNIQUE_LOCALITY" --offrate "$OFFRATE" \
        --min_length 15 --max_length 50 --override </dev/null ) && rc=0 || rc=$?

    # 137 = 128+9, o sea SIGKILL, que en la practica siempre es el OOM killer:
    # el proceso no llega a imprimir un traceback, asi que el unico rastro en el
    # log es la palabra `Killed` y el % donde se corto. Sin distinguirlo, un
    # problema de MEMORIA se reporta igual que un genoma que falta, y se pierde
    # la tarde buscando en el lado equivocado.
    if [[ "$rc" -eq 137 ]]; then
      echo "   se quedó sin memoria (SIGKILL del OOM killer), no es un fallo de yasma" >&2
      echo "   pide ~${ram_pide} GB y había ${ram_hay:-?} GB libres" >&2
      echo "   opciones, en orden: aplicar ./scripts/yasma_parche.py (si no está)," >&2
      echo "   una VM con más RAM, o alinear este proyecto en la máquina local" >&2
      die "yasma align sin memoria en ${org}_${rol}"
    fi
    [[ "$rc" -eq 0 ]] || die "yasma align falló en ${org}_${rol} (código $rc, log: $dir/align/log.txt)"

    [[ -s "$(bam_de "$dir")" ]] || die "yasma align terminó sin dejar $(bam_de "$dir")"
    registrar "$dir" "$org" "$rol" "$acc" "$esp"
    enlazar_bam "$org" "$rol" "$dir"
  done < <(proyectos "$filtro")
  [[ $n_proy -gt 0 ]] || die "el filtro '${filtro:-(todo)}' no encontró ningún proyecto"
  echo
  cmd_estado "$filtro"
}

# El BAM contra el manifiesto. Alinear contra el genoma equivocado NO falla:
# bowtie alinea mal y sigue, igual que cutadapt con la secuencia equivocada un
# paso mas arriba. Lo que lo delata es la fraccion alineada.
#
# Las columnas salen de align/library_stats.txt, que YASMA escribe con los
# conteos por read group: umap(U) mmap_wg(P) mmap_nw(R) xmap_nw(Q) xmap_ma(H)
# xmap_nv(N) xmap_fr(F).
#
# ALIN y SIN_AL no son complementarias y por eso van las dos. ALIN=(U+P+R) es lo
# que quedo COLOCADO en un locus; SIN_AL=N es lo que no alineo en NINGUNA parte
# del genoma. Lo del medio —Q por encima de max_random, H por encima de -m— si
# alineo, solo que no se coloco. Son diagnosticos distintos: N alto significa
# que los reads no son de este genoma (ensamblado equivocado, contaminacion, o
# el huesped en un experimento de infeccion), mientras que H alto significa un
# genoma repetitivo, que es el fenomeno de los tRF medido en danre. Con una sola
# columna los dos casos se ven igual: "poco alineado".
cmd_verificar() {
  local filtro="${1:-}" org rol dir stats fallas=0 filas=0
  local -A diag=()
  printf '%-18s %-12s %10s %7s %7s %7s %7s  %s\n' \
    PROYECTO CORRIDA READS ALIN SIN_AL ">m$MAX_MULTI" FILTR VEREDICTO
  while IFS=$'\t' read -r org rol; do
    dir="$PROY_DIR/${org}_${rol}"
    stats="$dir/align/library_stats.txt"
    if [[ ! -f "$stats" ]]; then
      echo "   sin alinear: ${org}_${rol}" >&2; fallas=$((fallas+1)); continue
    fi
    # Las corridas del manifiesto que NO aparecen en el BAM. Un @RG que falta es
    # una libreria que se perdio en el camino y el BAM no lo dice.
    local run
    while read -r run; do
      grep -q -- "	$run	" "$stats" \
        || { printf '%-18s %-12s %10s %7s %7s %7s %7s  %s\n' "${org}_${rol}" "$run" - - - - - \
               "FALTA: no tiene @RG en el BAM"; fallas=$((fallas+1)); }
    done < <(corridas "$org" "$rol")

    while IFS=$'\t' read -r _p run u p r q h n f; do
      [[ "$run" == "library" || -z "${f:-}" ]] && continue
      filas=$((filas+1))
      local linea
      linea=$(awk -v u="$u" -v p="$p" -v r="$r" -v q="$q" -v h="$h" -v n="$n" -v f="$f" \
                  -v m="$MAX_MULTI" 'BEGIN{
        tot = u+p+r+q+h+n+f
        if (tot == 0) { print "0\t-\t-\t-\t-\tVACIA — 0 reads en el BAM"; exit }
        al = 100*(u+p+r)/tot; sa = 100*n/tot; ov = 100*h/tot; fr = 100*f/tot
        if (al < 10)       v = "MUY BAJA — ¿el genoma correcto?"
        else if (sa > 50)  v = "ok, pero " int(sa) "% no alinea en ninguna parte (¿reads de otro organismo?)"
        else if (ov > 50)  v = "ok, pero " int(ov) "% se pasa de -m " m " (mirar largos antes de tocarlo)"
        else               v = "ok"
        printf "%d\t%.1f%%\t%.1f%%\t%.1f%%\t%.1f%%\t%s", tot, al, sa, ov, fr, v }')
      IFS=$'\t' read -r tot al sa ov fr ver <<<"$linea"
      [[ "$ver" == ok* ]] || fallas=$((fallas+1))
      printf '%-18s %-12s %10s %7s %7s %7s %7s  %s\n' \
        "${org}_${rol}" "$run" "$tot" "$al" "$sa" "$ov" "$fr" "$ver"
      awk -v s="${sa%\%}" 'BEGIN { exit !(s + 0 > 50) }' && diag["$dir"]="$org"
    done < "$stats"
  done < <(proyectos "$filtro")
  echo
  # SIN_AL alto dice CUANTO no alinea, no POR QUE: el pipeline (genoma, recorte)
  # o reads que no son de este organismo. rhirr_duplicado dio 99.9% con todo
  # verificado, y lo que lo decide son los miRNAs de planta en los reads. Se
  # corre aca y no en una celda aparte porque la cola corre sola y su log es
  # lo unico que se lee al volver. Su falla no cambia el veredicto de verificar.
  # Con el indice a mano, de_quien alinea una muestra recortando o no 4 nt de
  # cada punta: es lo que distinguio el kit 4N de rhirr_duplicado de un huesped.
  local d acc_d pre_d
  local -a ind
  for d in "${!diag[@]}"; do
    echo "--- ${d##*/}: más de la mitad no alinea en ninguna parte. ¿De quién son los reads? ---"
    ind=()
    IFS=$'\t' read -r acc_d _ < <(genoma_de "${diag[$d]}") || true
    pre_d="$GENOMES_DIR/${diag[$d]}/${acc_d:-}"
    [[ -n "${acc_d:-}" && "$(indice_estado "$pre_d")" == completo ]] \
      && ind=(--indice "$pre_d" --cores "$CORES")
    "$DE_QUIEN" "$d" "${diag[$d]}" "${ind[@]}" || echo "   (de_quien.py no pudo correr: ver arriba)"
    echo
  done
  if [[ $fallas -eq 0 ]]; then
    echo "$filas librerías verificadas, ninguna fuera de lo esperado"
    return 0
  fi
  echo "$filas librerías verificadas, $fallas con problemas" >&2
  echo "Una fracción alineada muy baja es, casi siempre, el genoma equivocado:" >&2
  echo "bowtie no falla por eso, alinea mal y sigue. Comprobá el accession con" >&2
  echo "  ./scripts/align.sh genoma $filtro   y  ./scripts/fetch_genomes.sh verificar" >&2
  return 1
}

# Junta los alineado.tsv de cada proyecto en data/alineamientos.tsv.
#
# El per-proyecto vive en proyectos/<org>_<rol>/, que esta en .gitignore —es un
# directorio de trabajo— asi que no hay nada que commitear ahi. Este es el que
# va a git: es texto, es chico, y es el unico registro de contra que ensamblado
# y con que parametros se alineo cada proyecto. Mismo criterio que
# data/genomas.sha256 y data/sra_md5.tsv.
cmd_ledger() {
  local salida="${1:-$ROOT/data/alineamientos.tsv}" org rol dir f n=0 viejos=0
  local tmp; tmp=$(mktemp); trap 'rm -f "$tmp"' RETURN
  while IFS=$'\t' read -r org rol; do
    f="$PROY_DIR/${org}_${rol}/$LEDGER_ALIN"
    [[ -f "$f" ]] || continue
    # Solo la ULTIMA fila de cada proyecto: el per-proyecto acumula una por
    # corrida de align, y lo que vale es con que se alineo el BAM que quedo.
    tail -n +2 "$f" | tail -1 >> "$tmp"
    n=$((n+1))
  done < <(proyectos "")

  # LAS FILAS QUE YA ESTABAN SE CONSERVAN. En Colab la VM es efimera y cada
  # sesion tiene UN proyecto en PROY_DIR: si el ledger se reescribiera solo con
  # lo que hay en disco, el §6 de cada sesion borraria el registro de todas las
  # anteriores — y con varias maquinas en paralelo, cada push el de las otras.
  # Una fila vieja se reemplaza solo si ese proyecto se re-alineo aca.
  if [[ -f "$salida" ]]; then
    local ahora; ahora=$(cut -f1 "$tmp")
    while IFS= read -r fila; do
      [[ -z "$fila" || "$fila" == \#* || "$fila" == proyecto$'\t'* ]] && continue
      if ! grep -qxF -- "${fila%%$'\t'*}" <<<"$ahora"; then
        printf '%s\n' "$fila" >> "$tmp"; viejos=$((viejos+1))
      fi
    done < "$salida"
  fi

  # El bloque de comentarios de arriba del fichero se conserva: documenta las
  # columnas y por que existe, y regenerar el ledger no tiene por que borrarlo.
  {
    [[ -f "$salida" ]] && sed -n '/^#/p' "$salida"
    printf 'proyecto\torg\trol\taccession\tsha256_gz\tmax_multi\tmax_random\tunique_locality\toffrate\tcorridas\tfecha_utc\n'
    sort "$tmp"
  } > "$salida.nuevo" && mv "$salida.nuevo" "$salida"
  echo "$n proyecto(s) de este disco + $viejos que ya estaban -> $salida"
  [[ $((n + viejos)) -gt 0 ]] || echo "   (ninguno alineado todavía)" >&2
}

[[ $# -ge 1 ]] || { sed -n '2,14p' "$0" | sed 's/^# \{0,1\}//'; exit 1; }
# --- la prueba 4N sobre una muestra --------------------------------------------
#
# rhirr_duplicado no alinea (99.9% sin alinear) y el top de secuencias tiene la
# firma de un kit 4N. La prueba que decide —bowtie -v 1 recortando o no 4 nt de
# cada punta, en de_quien.py— solo corria dentro de `verificar`, o sea despues de
# recortar y alinear el proyecto entero: ~2.5 h para ver que no alinea. Mientras
# tanto rhirr/duplicado, rhirr/primario y cloro/duplicado quedan parados.
# Aca son minutos: N lecturas de cada corrida (`trim.sh muestra`, el mismo
# recorte que yasma), el indice del organismo, y de_quien.py sobre eso.
cmd_prueba() {
  local filtro="${1:-}" n="${2:-50000}" org rol acc pre dir nb
  [[ "$filtro" == */* ]] || die "prueba pide <org>/<rol>: ./scripts/align.sh prueba rhirr/duplicado"
  org="${filtro%%/*}"; rol="${filtro##*/}"
  cmd_genoma "$org"
  IFS=$'\t' read -r acc _ < <(genoma_de "$org") || true
  [[ -n "${acc:-}" ]] || die "$org no está en $GENOMAS_LEDGER"
  pre="$GENOMES_DIR/$org/$acc"
  [[ "$(indice_estado "$pre")" == completo ]] || die "el índice de $org no quedó completo ($pre)"
  echo
  echo "== muestra de $n lecturas por corrida de $filtro"
  "$ROOT/scripts/trim.sh" muestra "$filtro" "$n"
  dir="$PROY_DIR/_muestras/${org}_${rol}"
  nb=$(( n < 20000 ? n : 20000 ))
  echo
  # --registrar: lo que mida va a data/extremos.tsv, de donde lo toma trim.sh.
  # La muestra de `trim.sh muestra` no corta extremos, asi que lo que se mide es
  # el corte total desde el adaptador.
  "$DE_QUIEN" "$dir" "$org" --indice "$pre" --cores "$CORES" --n "$n" --n-bowtie "$nb" \
    --registrar "$EXTREMOS_TSV" --manifest "$MANIFEST"
}

case "$1" in
  genoma)    shift; cmd_genoma    "${1:-}" ;;
  fasta)     shift; cmd_fasta     "${1:-}" ;;
  parche)    shift; "$ROOT/scripts/yasma_parche.py" "$@" ;;
  plan)      shift; cmd_plan      "${1:-}" ;;
  estado)    shift; cmd_estado    "${1:-}" ;;
  correr)    shift; cmd_correr    "${1:-}" ;;
  verificar) shift; cmd_verificar "${1:-}" ;;
  ledger)    shift; cmd_ledger    "${1:-}" ;;
  prueba)    shift; cmd_prueba    "$@" ;;
  -h|--help) sed -n '2,16p' "$0" | sed 's/^# \{0,1\}//' ;;
  *) die "modo desconocido: $1 (genoma|fasta|parche|plan|correr|estado|verificar|ledger|prueba)" ;;
esac
