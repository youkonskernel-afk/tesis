#!/usr/bin/env bash
# align.sh con yasma/bowtie falsos en el PATH.
#
# Lo que este banco protege, por orden de gravedad:
#  1. Que no se alinee contra un genoma cuyo sha256 NO coincide con
#     data/genomas.sha256. Ese ledger es el unico registro de contra que se
#     alineo; si se alinea contra otra cosa, no hay forma de saberlo despues.
#  2. Que `verificar` atrape una fraccion alineada muy baja. Alinear contra el
#     genoma equivocado NO falla: bowtie alinea mal y sale con 0. Medido contra
#     el yasma real — con un genoma de otro azar, 0.0% alineado y exit 0.
#  3. Que un @RG que falta en el BAM se reporte: una libreria que se perdio en
#     el camino no la dice nadie, y `yasma tradeoff` agrega por read group.
#  4. Que el genoma que se le pasa a yasma este ADENTRO del -o. `ic.check()`
#     hace relative_to(output_directory) sin protegerlo: un genoma compartido
#     fuera del proyecto tira ValueError, no un mensaje.
#  5. Que ese "adentro" sea un symlink AL DIRECTORIO del organismo, para que el
#     indice .ebwt sea uno por organismo y no uno por proyecto: con un genoma de
#     1 Gb, bowtie-build de mas son horas.
#  6. Que no se alinee un proyecto a medio recortar: sale un BAM al que le
#     faltan corridas y nada lo dice.
#  7. Que los parametros de bowtie vayan explicitos. -m 50 esta medido en danre.
set -uo pipefail
RAIZ="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
A="$RAIZ/scripts/align.sh"
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
FALLAS=0
ok(){ printf '  ok   %s\n' "$1"; }; mal(){ printf '  MAL  %s\n' "$1"; FALLAS=$((FALLAS+1)); }
# El `--` es imprescindible: sin el, un patron que empieza con '-' (como
# "-m 50") lo toma grep como opcion, aborta, y en notiene() el exit nonzero cae
# en la rama de exito -> el chequeo pasa SIEMPRE.
tiene(){ [[ -z "$2" || "$2" == *$'\n'* ]] && { mal "$1 — patrón vacío o con salto de línea: grep lo parte en varios y uno vacío matchea todo"; return; }; grep -qF -- "$2" <<<"$3" && ok "$1" || mal "$1 — falta: $2"; }
notiene(){ grep -qF -- "$2" <<<"$3" && mal "$1 — no deberia estar: $2" || ok "$1"; }

MAN="$TMP/man.tsv"
{ printf 'org\trun\tbioproject\trol\tset_modelo\tread_count\tbase_count\tavg_len\tstrategy\tlayout\tsource\n'
  printf 'aa\tSRR_P1\tPRJ_A\tprimario\tapl\t1000\t50000\t50\tmiRNA-Seq\tSINGLE\tTRANSCRIPTOMIC\n'
  printf 'aa\tSRR_P2\tPRJ_A\tprimario\tapl\t1000\t50000\t50\tmiRNA-Seq\tSINGLE\tTRANSCRIPTOMIC\n'
  printf 'aa\tSRR_D1\tPRJ_B\tduplicado\tapl\t1000\t50000\t50\tmiRNA-Seq\tSINGLE\tTRANSCRIPTOMIC\n'
} > "$MAN"

GEN="$TMP/genomes"; mkdir -p "$GEN/aa"
printf '>chr1\nACGTACGTACGTACGTACGT\n' | gzip -c > "$GEN/aa/GCF_TEST.1.fna.gz"
SHA=$(sha256sum "$GEN/aa/GCF_TEST.1.fna.gz" | cut -d' ' -f1)
LED="$TMP/genomas.sha256"
ledger_ok(){ printf 'org\taccession\tassembly\tsha256\tfecha_utc\naa\tGCF_TEST.1\tTestAsm\t%s\t2026-09-23\n' "$SHA" > "$LED"; }
ledger_ok

# Proyectos ya recortados, como los deja trim.sh.
PROY="$TMP/proy"
sembrar_trim() {
  rm -rf "$PROY"
  local p r
  for p in aa_primario:SRR_P1,SRR_P2 aa_duplicado:SRR_D1; do
    local dir="$PROY/${p%%:*}"
    mkdir -p "$dir/trim"
    printf 'run\tbioproject\tfichero\treads_in\treads_out\tretencion_pct\tfecha_utc\n' > "$dir/recortadas.tsv"
    for r in ${p##*:}; do :; done
    local IFS=,
    for r in ${p##*:}; do
      printf 'x' | gzip -c > "$dir/trim/$r.t.fq.gz"
      printf '%s\tPRJ\ttrim/%s.t.fq.gz\t1000\t1000\t100.0\t2026-09-23T00:00:00Z\n' "$r" "$r" >> "$dir/recortadas.tsv"
    done
    printf '{"project_name":"%s","trimmed_libraries":[]}\n' "${p%%:*}" > "$dir/inputs.json"
  done
}
sembrar_trim

mkdir -p "$TMP/bin"
cat > "$TMP/bin/bowtie" <<'BW'
#!/usr/bin/env bash
echo "bowtie version 1.3.1"
BW
# bowtie-build falso: escribe el indice donde lo buscaria yasma (el ULTIMO
# argumento es el prefijo) y deja anotado como lo llamaron.
cat > "$TMP/bin/bowtie-build" <<'BB'
#!/usr/bin/env bash
echo "BUILD $*" >> "${LOG_BB:-/dev/null}"
pre="${@: -1}"
: > "$pre.1.ebwt"; : > "$pre.rev.1.ebwt"
BB
cat > "$TMP/bin/yasma" <<'YA'
#!/usr/bin/env bash
# Imita a `yasma align` de nativealign.py v1.1.1 en lo que importa:
#  - exige el genoma ADENTRO del output_directory (ic.check hace relative_to)
#  - escribe align/alignment.bam, su .bai y align/library_stats.txt con los
#    conteos por read group: umap mmap_wg mmap_nw xmap_nw xmap_ma xmap_nv xmap_fr
#  - el read group sale de get_rg(): pela .gz/.t/.fq -> SRR.t.fq.gz da SRR
echo "CWD=$PWD" >> "$LOG_YA"
echo "ARGS=$*" >> "$LOG_YA"
OUT=""; GEN=""
while [[ $# -gt 0 ]]; do
  case "$1" in -o) OUT="$2"; shift 2;; -g) GEN="$2"; shift 2;; *) shift;; esac
done
case "$GEN" in
  "$OUT"/*) echo "GENOMA_ADENTRO=$GEN" >> "$LOG_YA" ;;
  *) echo "ValueError: '$GEN' is not in the subpath of '$OUT'" >&2; exit 1 ;;
esac
[[ -e "$GEN" ]] || { echo "InputError: genome not found: $GEN" >&2; exit 1; }
mkdir -p "$OUT/align"
printf 'BAMFALSO' > "$OUT/align/alignment.bam"
printf 'BAIFALSO' > "$OUT/align/alignment.bam.bai"
{ printf 'project\tlibrary\tumap\tmmap_wg\tmmap_nw\txmap_nw\txmap_ma\txmap_nv\txmap_fr\n'
  for f in "$OUT"/trim/*.t.fq.gz; do
    [[ -e "$f" ]] || continue
    rg=$(basename "$f"); rg=${rg%%.*}
    printf '%s\t%s\t%s\n' "$(basename "$OUT")" "$rg" "${FAKE_COUNTS:-1000	0	0	0	0	0	0}"
  done
} > "$OUT/align/library_stats.txt"
YA
chmod +x "$TMP/bin"/*
export PATH="$TMP/bin:$PATH" LOG_YA="$TMP/ya.log" LOG_BB="$TMP/bb.log"
: > "$LOG_YA"

# Un paquete yasma de mentira, para que yasma_parche.py tenga que mirar. El
# binario falso del PATH no alcanza: el parche es sobre el FUENTE instalado, y
# `correr` se niega a alinear sin el. Ver el escenario 0.
PYLIB="$TMP/pylib"; mkdir -p "$PYLIB/yasma"
: > "$PYLIB/yasma/__init__.py"
nativealign_sin_parche() {
  { printf '\t\tprint(f"stage: {mmap}", file=errf)\n\n'
    printf '\t\tif ".gz" in lib.suffixes:\n\t\t\tp = 1\n\n'
    printf "\t\tif mmap != 'over':\n\t\t\tp.wait()\n"
  } > "$PYLIB/yasma/nativealign.py"
}
nativealign_sin_parche
export PYTHONPATH="$PYLIB"
"$RAIZ/scripts/yasma_parche.py" >/dev/null 2>&1

corre() {
  MANIFEST="$MAN" GENOMAS_LEDGER="$LED" GENOMES_DIR="$GEN" PROY_DIR="$PROY" \
  BAM_DIR="$TMP/bams" CORES=2 bash "$A" "$@" 2>&1
}

echo "== 1. genoma: el sha256 manda"
S=$(corre genoma); RC=$?
[[ $RC -eq 0 ]] && ok "exit 0 con el ledger al día" || mal "exit 0 (rc=$RC)"
tiene "dice que coincide"       "sha256 ok"          "$S"
tiene "y lo descomprime"        "descomprimiendo"    "$S"
[[ -s "$GEN/aa/GCF_TEST.1.fna" ]] && ok "deja el .fna (pysam no lee gzip plano)" \
  || mal "deja el .fna"

echo "== 1c. genoma construye el índice, afuera del reloj de align"
# yasma lo construia ADENTRO de §4, con un hilo: el s/M de gadmo_primario
# salio 156 contra 58 de sclsc mezclando un costo fijo por organismo con uno
# por read. Mismo prefijo y --offrate que usaria yasma, asi despues lo encuentra.
B=$(cat "$LOG_BB" 2>/dev/null)
tiene "llamó a bowtie-build"          "BUILD"                         "$B"
tiene "con hilos"                     "--threads 2"                   "$B"
tiene "con el mismo --offrate"        "--offrate 3"                   "$B"
tiene "y el prefijo de yasma"         "$GEN/aa/GCF_TEST.1"            "$B"
[[ -f "$GEN/aa/GCF_TEST.1.rev.1.ebwt" ]] && ok "deja el índice donde yasma lo busca" \
  || mal "deja el índice donde yasma lo busca"
[[ -s "$GEN/aa/GCF_TEST.1.indice_s" ]] && ok "y anota cuánto tardó" \
  || mal "y anota cuánto tardó"
: > "$LOG_BB"; S=$(corre genoma)
tiene "la segunda vez dice que ya está" "índice bowtie: ya está"      "$S"
[[ ! -s "$LOG_BB" ]] && ok "y no lo reconstruye" || mal "y no lo reconstruye"

echo "== 1b. un sha256 que no coincide no se alinea"
printf 'org\taccession\tassembly\tsha256\tfecha_utc\naa\tGCF_TEST.1\tTestAsm\tdeadbeef\t2026-09-23\n' > "$LED"
S=$(corre genoma); RC=$?
[[ $RC -ne 0 ]] && ok "exit != 0" || mal "exit != 0 (rc=$RC)"
tiene "lo dice"                 "no coincide con el ledger"  "$S"
tiene "y muestra los dos"       "deadbeef"                   "$S"
S=$(corre correr); RC=$?
[[ $RC -ne 0 ]] && ok "y correr tampoco arranca" || mal "y correr tampoco arranca (rc=$RC)"
notiene "no llamó a yasma"      "ARGS="                      "$(cat "$LOG_YA")"
ledger_ok

echo "== 1d. fasta: el FASTA verificado, sin índice, y a stdout solo la ruta"
# La matriz pliega una ventana alrededor de cada locus: necesita la secuencia
# exacta contra la que se alineo, no el indice. bowtie-build en 1 Gb son horas.
fasta_out() { MANIFEST="$MAN" GENOMAS_LEDGER="$LED" GENOMES_DIR="$GEN" PROY_DIR="$PROY" \
  BAM_DIR="$TMP/bams" CORES=2 bash "$A" fasta "$@" 2>/dev/null; }
rm -f "$GEN/aa/GCF_TEST.1.fna"; : > "$LOG_BB"
F=$(fasta_out aa); RC=$?
[[ $RC -eq 0 ]] && ok "exit 0" || mal "exit 0 (rc=$RC)"
[[ "$F" == "$GEN/aa/GCF_TEST.1.fna" ]] && ok "stdout es la ruta y nada más" || mal "stdout es la ruta y nada más: [$F]"
[[ -s "$GEN/aa/GCF_TEST.1.fna" ]] && ok "y lo descomprimió" || mal "y lo descomprimió"
[[ ! -s "$LOG_BB" ]] && ok "sin bowtie-build" || mal "sin bowtie-build: $(cat "$LOG_BB")"
printf 'org\taccession\tassembly\tsha256\tfecha_utc\naa\tGCF_TEST.1\tTestAsm\tdeadbeef\t2026-09-23\n' > "$LED"
S=$(corre fasta aa); RC=$?
[[ $RC -ne 0 ]] && ok "con el sha256 que no coincide, falla" || mal "con el sha256 que no coincide, falla (rc=$RC)"
tiene "y dice por qué"           "no coincide con el ledger"  "$S"
ledger_ok
S=$(corre fasta aa/primario); RC=$?
[[ $RC -ne 0 ]] && ok "pide un organismo, no un proyecto" || mal "pide un organismo (rc=$RC)"

echo "== 2. plan: un proyecto por organismo y rol, con su accession"
S=$(corre plan); RC=$?
[[ $RC -eq 0 ]] && ok "exit 0" || mal "exit 0 (rc=$RC)"
tiene "el primario"             "aa_primario"     "$S"
tiene "y el duplicado, aparte"  "aa_duplicado"    "$S"
tiene "nombra el genoma"        "GCF_TEST.1"      "$S"
tiene "los parámetros de bowtie" "-m 50"          "$S"
tiene "y dónde va el BAM"       "drive_push.sh bam" "$S"

echo "== 3. correr: cómo se llama a yasma"
rm -f "$GEN/aa/GCF_TEST.1.fna"   # para que el aviso de descompresión se dispare
S=$(corre correr); RC=$?
[[ $RC -eq 0 ]] && ok "exit 0" || mal "exit 0 (rc=$RC)"
LY=$(cat "$LOG_YA")
tiene "parado en el dir del proyecto" "CWD=$PROY/aa_primario"       "$LY"
tiene "con -o absoluto"               "-o $PROY/aa_primario"        "$LY"
tiene "-m 50 explícito"               "--max_multi 50"              "$LY"
tiene "max_random explícito"          "--max_random 3"              "$LY"
tiene "unique_locality explícito"     "--unique_locality 50"        "$LY"
tiene "offrate explícito"             "--offrate 3"                 "$LY"
tiene "la ventana 15-50"              "--min_length 15 --max_length 50" "$LY"

echo "== 3b. el genoma va ADENTRO del -o, por symlink al directorio"
# ic.check() hace relative_to(output_directory) sin protegerlo: un genoma de
# afuera tira ValueError. Y tiene que ser un symlink AL DIRECTORIO, o
# bowtie-build correria una vez por proyecto en vez de una por organismo.
tiene "yasma lo vio adentro" "GENOMA_ADENTRO=$PROY/aa_primario/genome/" "$LY"
[[ -L "$PROY/aa_primario/genome" ]] && ok "es un symlink" || mal "es un symlink"
[[ "$(readlink "$PROY/aa_primario/genome")" == "$GEN/aa" ]] \
  && ok "y apunta al DIRECTORIO del organismo (índice compartido)" \
  || mal "y apunta al DIRECTORIO del organismo (apunta a '$(readlink "$PROY/aa_primario/genome")')"

echo "== 3c. la ruta del genoma llega limpia, sin los avisos pegados"
# preparar_genoma imprime "sha256 ok" y "descomprimiendo"; el llamador la captura
# con fna=$(...). Si esos avisos salieran por stdout se le pegarian a la ruta y
# el -g llegaria con el texto adentro. Se afirma sobre el valor que el programa
# USA —lo que yasma recibio— y no sobre lo que se imprime al lado.
GVIO=$(grep -F -- 'GENOMA_ADENTRO=' "$LOG_YA" | head -1)
[[ "$GVIO" == "GENOMA_ADENTRO=$PROY/aa_primario/genome/GCF_TEST.1.fna" ]] \
  && ok "el -g es exactamente la ruta" \
  || mal "el -g es exactamente la ruta (recibió '${GVIO#GENOMA_ADENTRO=}')"

echo "== 4. el BAM queda enlazado donde drive_push.sh lo busca"
[[ -s "$TMP/bams/aa/primario.bam" ]] && ok "bams/aa/primario.bam" || mal "bams/aa/primario.bam"
[[ -s "$TMP/bams/aa/duplicado.bam" ]] && ok "bams/aa/duplicado.bam" || mal "bams/aa/duplicado.bam"
[[ -s "$TMP/bams/aa/primario.bam.bai" ]] && ok "y su .bai" || mal "y su .bai"
i1=$(stat -c %i "$PROY/aa_primario/align/alignment.bam")
i2=$(stat -c %i "$TMP/bams/aa/primario.bam")
[[ "$i1" == "$i2" ]] && ok "hard link: no duplica el disco" || mal "hard link: no duplica el disco"

echo "== 5. queda registrado contra QUÉ se alineó"
# inputs.json guarda la RUTA del genoma, que dentro de dos años no dice nada.
L=$(cat "$PROY/aa_primario/alineado.tsv")
tiene "el accession"  "GCF_TEST.1"  "$L"
tiene "y el sha256"   "$SHA"        "$L"
tiene "y el -m usado" "$(printf '\t50\t3\t50\t3\t')" "$L"

echo "== 6. idempotencia, y un BAM más viejo que el recorte no cuenta"
: > "$LOG_YA"
S=$(corre correr)
tiene "no rehace"            "ya alineado"   "$S"
notiene "ni llama a yasma"   "ARGS="         "$(cat "$LOG_YA")"
sleep 1; touch "$PROY/aa_primario/trim/SRR_P1.t.fq.gz"
S=$(corre estado)
tiene "un recorte nuevo lo marca" "DESACTUALIZADO" "$S"

echo "== 7. no se alinea un proyecto a medio recortar"
sembrar_trim
rm -f "$PROY/aa_primario/trim/SRR_P2.t.fq.gz"
sed -i '/SRR_P2/d' "$PROY/aa_primario/recortadas.tsv"
: > "$LOG_YA"
S=$(corre correr); RC=$?
[[ $RC -ne 0 ]] && ok "exit != 0" || mal "exit != 0 (rc=$RC)"
tiene "dice cuántas faltan"  "recorte incompleto: 1 de 2"  "$S"
tiene "y manda a trim.sh"    "trim.sh correr aa/primario"  "$S"
notiene "sin llamar a yasma" "ARGS="                       "$(cat "$LOG_YA")"

echo "== 8. verificar: todo bien"
sembrar_trim; corre correr >/dev/null 2>&1
S=$(corre verificar); RC=$?
[[ $RC -eq 0 ]] && ok "exit 0" || mal "exit 0 (rc=$RC)"
tiene "reporta la fracción alineada" "100.0%"  "$S"
tiene "las 3 librerías"              "SRR_D1"  "$S"

echo "== 9. verificar atrapa el genoma equivocado (yasma sale con 0)"
# Medido contra el yasma real: con un genoma de otro azar da 0.0% alineado y
# exit 0. Nada mas lo delata.
sembrar_trim
FAKE_COUNTS=$(printf '0\t0\t0\t0\t0\t1000\t0') corre correr >/dev/null 2>&1
S=$(corre verificar); RC=$?
[[ $RC -ne 0 ]] && ok "exit != 0" || mal "exit != 0 (rc=$RC)"
tiene "lo nombra"        "MUY BAJA"                  "$S"
tiene "y sugiere qué es" "el genoma correcto"        "$S"
tiene "y a dónde ir"     "fetch_genomes.sh verificar" "$S"

echo "== 9e. SIN_AL alto: verificar corre de_quien.py por proyecto, y nada más"
# rhirr_duplicado: 99.9% sin alinear con genoma y recorte verificados. Lo que
# decide si es el pipeline o el huesped son los reads; verificar lo corre solo,
# porque la cola no tiene a nadie mirando que vaya a correr otra celda.
cat > "$TMP/bin/de_quien_falso" <<'DQ'
#!/usr/bin/env bash
echo "DE_QUIEN $*"; echo ">>> HUESPED VEGETAL"; exit 3
DQ
chmod +x "$TMP/bin/de_quien_falso"
sembrar_trim
FAKE_COUNTS=$(printf '0\t0\t0\t0\t0\t1000\t0') corre correr >/dev/null 2>&1
S=$(DE_QUIEN="$TMP/bin/de_quien_falso" corre verificar); RC=$?
[[ $RC -ne 0 ]] && ok "sigue fallando: su salida no cambia el veredicto" || mal "sigue fallando (rc=$RC)"
tiene "lo corre sobre aa_primario"  "DE_QUIEN $PROY/aa_primario aa"   "$S"
tiene "y sobre aa_duplicado"        "DE_QUIEN $PROY/aa_duplicado aa"  "$S"
tiene "y muestra lo que dice"       ">>> HUESPED VEGETAL"             "$S"
# Con el indice completo (correr lo construyo) le pasa el prefijo, para que
# pruebe alinear recortando las puntas: lo que delato el kit 4N de rhirr.
tiene "con el índice de bowtie"     "--indice $GEN/aa/GCF_TEST.1 --cores" "$S"
[[ $(grep -c '^DE_QUIEN' <<<"$S") -eq 2 ]] && ok "una vez por proyecto, no por librería" \
  || mal "una vez por proyecto (vi $(grep -c '^DE_QUIEN' <<<"$S"))"
# Sin indice completo no se lo pasa: de_quien hace lo que puede sin alinear.
mv "$GEN/aa/GCF_TEST.1.indice_s" "$GEN/aa/GCF_TEST.1.indice_s.bak"
: > "$GEN/aa/GCF_TEST.1.build.log"
S=$(DE_QUIEN="$TMP/bin/de_quien_falso" corre verificar)
notiene "con un índice a medias, sin --indice" "--indice" "$S"
tiene   "pero lo corre igual"                  "DE_QUIEN $PROY/aa_primario aa" "$S"
mv "$GEN/aa/GCF_TEST.1.indice_s.bak" "$GEN/aa/GCF_TEST.1.indice_s"; rm -f "$GEN/aa/GCF_TEST.1.build.log"
# Con todo alineado no lo corre: un BAM bueno no necesita diagnostico.
sembrar_trim; corre correr >/dev/null 2>&1
S=$(DE_QUIEN="$TMP/bin/de_quien_falso" corre verificar)
notiene "con todo alineado no lo corre" "DE_QUIEN" "$S"
# El umbral es SIN_AL, no ALIN bajo: lo de -m 50 (9d) no es otro organismo.
sembrar_trim
FAKE_COUNTS=$(printf '300\t0\t0\t100\t600\t0\t0') corre correr >/dev/null 2>&1
S=$(DE_QUIEN="$TMP/bin/de_quien_falso" corre verificar)
notiene "con el caso de -m tampoco" "DE_QUIEN" "$S"

echo "== 9b. mucho por encima de -m 50 avisa, pero no es una falla"
# El hallazgo de danre: los tRF multimapean y -m 50 descarta el 76%. Es
# esperable, no un error — pero hay que verlo antes de tocar -m.
sembrar_trim
FAKE_COUNTS=$(printf '300\t0\t0\t0\t700\t0\t0') corre correr >/dev/null 2>&1
S=$(corre verificar); RC=$?
[[ $RC -eq 0 ]] && ok "exit 0: no es falla" || mal "exit 0: no es falla (rc=$RC)"
tiene "pero lo dice"     "se pasa de -m 50"   "$S"

echo "== 9c. mucho sin alineamiento posible avisa, pero no es una falla"
# Medido en sclsc_duplicado contra el yasma real: 17.2% colocado y 67.1% sin
# ningun alineamiento valido. Pasaba como "ok" porque el unico umbral miraba la
# fraccion colocada, y 17.2 > 10. Son diagnosticos distintos: lo que no alinea
# en ninguna parte no es un genoma repetitivo, son reads que no son de este
# genoma. No es falla —el BAM esta bien escrito— pero hay que mirarlo.
sembrar_trim
FAKE_COUNTS=$(printf '41\t129\t2\t156\t1\t671\t0') corre correr >/dev/null 2>&1
S=$(corre verificar); RC=$?
[[ $RC -eq 0 ]] && ok "exit 0: no es falla" || mal "exit 0: no es falla (rc=$RC)"
tiene "pero lo dice"        "no alinea en ninguna parte"  "$S"
tiene "con la fracción"     "67%"                         "$S"
tiene "y la columna SIN_AL" "SIN_AL"                      "$S"
# Y no se confunde con el caso de los tRF, que es el otro umbral.
notiene "no es el de -m"    "se pasa de -m"               "$S"

echo "== 9d. colocado bajo pero todo alinea en alguna parte: es el caso de -m"
# 30% colocado, 0% sin alineamiento, 60% por encima de -m. Que ALIN sea bajo no
# alcanza para decir cual de los dos problemas es.
sembrar_trim
FAKE_COUNTS=$(printf '300\t0\t0\t100\t600\t0\t0') corre correr >/dev/null 2>&1
S=$(corre verificar); RC=$?
[[ $RC -eq 0 ]] && ok "exit 0: no es falla" || mal "exit 0: no es falla (rc=$RC)"
tiene "es el de -m"      "se pasa de -m 50"            "$S"
notiene "no el de SIN_AL" "no alinea en ninguna parte" "$S"

echo "== 10. una corrida sin @RG en el BAM se reporta"
# yasma tradeoff agrega por read group: una libreria que no llego al BAM
# desaparece del analisis y nadie lo dice.
sembrar_trim; corre correr >/dev/null 2>&1
sed -i '/SRR_P2/d' "$PROY/aa_primario/align/library_stats.txt"
S=$(corre verificar); RC=$?
[[ $RC -ne 0 ]] && ok "exit != 0" || mal "exit != 0 (rc=$RC)"
tiene "nombra la corrida" "SRR_P2"                 "$S"
tiene "y qué le pasa"     "no tiene @RG en el BAM" "$S"

echo "== 10b. sin el parche de yasma no se alinea"
# La etapa `over` de nativealign.py levanta un bowtie por libreria, no lee su
# salida y no lo espera: quedan todos vivos con el indice en RAM. Eso mato a
# gadmo_duplicado (12 librerias, 670 Mb) con un `Killed` al 96.5%, y el mensaje
# de entonces decia solo "yasma align fallo". Sin el parche no se arranca.
sembrar_trim; : > "$LOG_YA"
nativealign_sin_parche
S=$(corre correr); RC=$?
[[ $RC -ne 0 ]] && ok "exit != 0" || mal "exit != 0 (rc=$RC)"
tiene "dice que falta el parche"  "falta el parche de yasma"   "$S"
tiene "y cómo aplicarlo"          "./scripts/yasma_parche.py"  "$S"
notiene "sin llamar a yasma"      "CWD="                       "$(cat "$LOG_YA")"
"$RAIZ/scripts/yasma_parche.py" >/dev/null 2>&1

echo "== 10c. la RAM se dice ANTES de alinear, no después del Killed"
# `unique_d` es un entero de Python por base del genoma (8 B medidos) y se arma
# entero al principio: el numero se sabe en cuanto existe el FASTA, sin leer un
# solo read. El fallo que esto evita no da un mensaje, da `Killed` a las horas.
S=$(corre genoma)
tiene "genoma reporta la RAM"     "RAM de yasma align"         "$S"
sembrar_trim
S=$(corre correr)
tiene "correr también"            "RAM: pide"                  "$S"
S=$(corre plan)
tiene "y plan trae la columna"    "RAM_GB"                     "$S"
# El encabezado solo no alcanza: la mutacion que sacaba el VALOR de cada fila
# dejaba la cabecera intacta y pasaba.
_ram=$(awk '$1=="aa_primario"{print $5}' <<<"$S")
[[ "$_ram" =~ ^[0-9]+([.][0-9]+)?$ ]] && ok "y cada fila trae el número ($_ram)" \
  || mal "y cada fila trae el número (dijo '$_ram')"
# Y que el número sea el de este genoma. Un formato válido no alcanza: plan
# llamaba a bases_de con una `local` que se expandía antes de asignarse, y daba
# 0.0 en todas las filas —que es un número— con un "unbound variable" en stderr.
# Con el genoma de 20 nt del banco, 0.0 es además el valor correcto, así que
# hace falta un .fai que declare un ensamblado grande: 2^31 bases x 10 B = 20.0.
printf 'chr1\t2147483648\t6\t20\t21\n' > "$GEN/aa/GCF_TEST.1.fna.fai"
S=$(corre plan)
_ram=$(awk '$1=="aa_primario"{print $5}' <<<"$S")
[[ "$_ram" == "20.0" ]] && ok "y es el de este genoma (20.0 GB por el .fai)" \
  || mal "y es el de este genoma (esperaba 20.0, dijo '$_ram')"
notiene "sin variables sin definir" "unbound variable" "$S"

echo "== 10c2. en un Mac no hay /proc/meminfo: la RAM libre sale de vm_stat"
# Sin esto, plan en un Mac no decia cuanta RAM hay ni NO ENTRA EN RAM, que es
# justo lo que decide si galga entra. Salida de vm_stat con el formato de
# macOS: tamaño de pagina en la primera linea, cuentas con punto final.
# libres + inactivas + especulativas = 327680 paginas x 16384 B = 5.0 GB.
mkdir -p "$TMP/mac"
cat > "$TMP/mac/vm_stat" <<'VM'
#!/usr/bin/env bash
cat <<'X'
Mach Virtual Memory Statistics: (page size of 16384 bytes)
Pages free:                              100000.
Pages active:                            400000.
Pages inactive:                          200000.
Pages speculative:                        27680.
Pages throttled:                              0.
Pages wired down:                        150000.
Pages purgeable:                          12345.
"Translation faults":                 987654321.
Pages stored in compressor:              300000.
X
VM
chmod +x "$TMP/mac/vm_stat"
S=$(PATH="$TMP/mac:$PATH" MEMINFO="$TMP/no_hay_meminfo" corre plan)
tiene "dice la RAM libre"        "RAM libre  : 5.0 GB"  "$S"
_fila=$(awk '$1=="aa_primario"' <<<"$S")
tiene "y con el genoma de 20 GB, no entra" "NO ENTRA EN RAM" "$_fila"
# Sin /proc/meminfo ni vm_stat (un contenedor raro): no inventa un numero.
S=$(PATH="$TMP/bin_sin_vm:$PATH" MEMINFO="$TMP/no_hay_meminfo" corre plan)
notiene "sin vm_stat no inventa la RAM" "RAM libre" "$S"
rm -f "$GEN/aa/GCF_TEST.1.fna.fai"

echo "== 10d. ledger: una sesión nueva NO borra lo que alinearon las anteriores"
# En Colab la VM es efimera: cada sesion tiene UN proyecto en PROY_DIR. Si el
# ledger se reescribiera solo con lo que hay en disco, el §6 de cada sesion
# borraria el registro de las anteriores — y con varias maquinas en paralelo,
# cada push el de las otras. Es el unico registro de contra que se alineo.
LEDG="$TMP/alineamientos.tsv"
printf '# comentario que documenta el fichero\n' > "$LEDG"
printf 'proyecto\torg\trol\taccession\tsha256_gz\tmax_multi\tmax_random\tunique_locality\toffrate\tcorridas\tfecha_utc\n' >> "$LEDG"
printf 'zz_primario\tzz\tprimario\tGCF_OTRA.1\tabc\t50\t3\t50\t3\t7\t2026-09-20T00:00:00Z\n' >> "$LEDG"
printf 'aa_primario\taa\tprimario\tGCF_VIEJA.1\tviejo\t50\t3\t50\t3\t1\t2026-09-20T00:00:00Z\n' >> "$LEDG"
sembrar_trim; corre correr >/dev/null 2>&1
S=$(corre ledger "$LEDG"); RC=$?
[[ $RC -eq 0 ]] && ok "exit 0" || mal "exit 0 (rc=$RC)"
L=$(cat "$LEDG")
tiene "conserva el de otra sesión"   "zz_primario"$'\t'"zz"      "$L"
tiene "agrega los de este disco"      "aa_duplicado"               "$L"
tiene "el re-alineado se actualiza"   "GCF_TEST.1"                 "$(grep '^aa_primario' "$LEDG")"
notiene "y no queda la fila vieja"    "GCF_VIEJA.1"                "$L"
[[ $(grep -c '^aa_primario' "$LEDG") -eq 1 ]] && ok "una sola fila por proyecto" \
  || mal "una sola fila por proyecto ($(grep -c '^aa_primario' "$LEDG"))"
tiene "conserva los comentarios"      "# comentario que documenta" "$L"
tiene "y lo dice"                     "1 que ya estaban"           "$S"

echo "== 10e. ledger: una VM vacía no borra nada"
rm -rf "$PROY"; mkdir -p "$PROY"
S=$(corre ledger "$LEDG")
[[ $(grep -vc '^#\|^proyecto' "$LEDG") -eq 3 ]] && ok "siguen las 3 filas" \
  || mal "siguen las 3 filas ($(grep -vc '^#\|^proyecto' "$LEDG"))"
sembrar_trim

echo "== 10f. no se alinea un proyecto con librerías recortadas vacías"
# gadmo_duplicado: 6 de 12 corridas al 0.6-2.0%, §4 se corrió saltando el
# guardia de §3 y el conteo dio 12 de 12. El BAM salió con 16 M reads en vez de
# ~53, pasó verificar y llegó a Drive como bueno.
sembrar_trim; : > "$LOG_YA"
sed -i 's/^SRR_P2\tPRJ\t\(.*\)\t1000\t1000\t100.0\t/SRR_P2\tPRJ\t\1\t1000\t6\t0.6\t/' "$PROY/aa_primario/recortadas.tsv"
S=$(corre correr aa/primario); RC=$?
[[ $RC -ne 0 ]] && ok "exit != 0" || mal "exit != 0 (rc=$RC)"
tiene "nombra la corrida vacía"   "SRR_P2(0.6%)"              "$S"
tiene "y manda a verificar"       "trim.sh verificar aa/primario" "$S"
notiene "sin llamar a yasma"      "CWD="                      "$(cat "$LOG_YA")"
sembrar_trim; : > "$LOG_YA"
printf 'SRR_PT\tPRJ\tuntrimmed/SRR_PT.fastq.gz\t-\t-\tPRE-TRIMMED\t2026-10-01T00:00:00Z\n' >> "$PROY/aa_primario/recortadas.tsv"
S=$(corre correr aa/primario)
notiene "una PRE-TRIMMED no cuenta como vacía" "vacías"        "$S"
sembrar_trim; : > "$LOG_YA"

echo "== 10f2. no se alinea un recorte que no corta lo que pide data/extremos.tsv"
# rhirr_duplicado: recortado antes de saber que el kit era 4N, alinea 0.17% y
# son ~2.5 h para enterarse. trim.sh lo rehace; align no lo tiene que alinear.
sembrar_trim; : > "$LOG_YA"
EXT_A="$TMP/extremos.tsv"
{ printf 'org\tbioproject\trun\tcortar_5p\tcortar_3p\talin_sin_pct\talin_con_pct\tlecturas\tfuente\tfecha_utc\n'
  printf 'aa\tPRJ\t-\t4\t4\t0.17\t82.07\t900\tbanco\t2026-10-16\n'; } > "$EXT_A"
S=$(EXTREMOS_TSV="$EXT_A" corre correr aa/primario); RC=$?
[[ $RC -ne 0 ]] && ok "exit != 0" || mal "exit != 0 (rc=$RC)"
tiene "nombra las corridas, lo que tienen y lo que piden" "$(printf 'SRR_P1\t-\t4/4')" "$S"
tiene "y manda a re-recortar"     "trim.sh correr aa/primario"   "$S"
notiene "sin llamar a yasma"      "CWD="                         "$(cat "$LOG_YA")"
cp "$EXT_A" "$TMP/ext.bak"
printf 'org\tbioproject\trun\tcortar_5p\tcortar_3p\nrhirr\tP\t-\t4\tcuatro\n' > "$EXT_A"
S=$(EXTREMOS_TSV="$EXT_A" corre correr aa/primario); RC=$?
[[ $RC -ne 0 ]] && ok "una tabla rota corta" || mal "una tabla rota corta (rc=$RC)"
tiene "por la tabla" "no pude leer $EXT_A" "$S"
mv "$TMP/ext.bak" "$EXT_A"
# Con el corte hecho (la columna 8 del ledger), pasa.
awk 'BEGIN{FS=OFS="\t"} NR==1 {print $0, "extremos"; next} {print $0, "4/4"}' \
  "$PROY/aa_primario/recortadas.tsv" > "$TMP/r8" && mv "$TMP/r8" "$PROY/aa_primario/recortadas.tsv"
S=$(EXTREMOS_TSV="$EXT_A" corre correr aa/primario)
notiene "con el corte hecho no se queja" "otro corte de extremos" "$S"
tiene "y alinea"                         "CWD="                   "$(cat "$LOG_YA")"
sembrar_trim; : > "$LOG_YA"

echo "== 10g. un índice a medias no se da por bueno"
# bowtie-build deja .rev.1.ebwt escrito antes de terminar. Un §2 cortado dejaba
# ese fichero, la corrida siguiente decia "ya está", y yasma —que mira lo mismo—
# habria alineado contra un indice roto. .indice_s es lo que marca que termino.
rm -f "$GEN/aa/GCF_TEST.1.indice_s"; : > "$GEN/aa/GCF_TEST.1.build.log"
S=$(corre correr aa/primario); RC=$?
[[ $RC -ne 0 ]] && ok "correr se niega" || mal "correr se niega (rc=$RC)"
tiene "y manda a genoma"          "align.sh genoma aa"        "$S"
notiene "sin llamar a yasma"      "CWD="                      "$(cat "$LOG_YA")"
: > "$LOG_BB"; S=$(corre genoma)
tiene "genoma lo ve a medias"     "a medias"                  "$S"
[[ -s "$LOG_BB" ]] && ok "y lo reconstruye" || mal "y lo reconstruye"
[[ -s "$GEN/aa/GCF_TEST.1.indice_s" ]] && ok "y queda marcado completo" \
  || mal "y queda marcado completo"
: > "$LOG_BB"; S=$(corre genoma)
tiene "la vez siguiente ya está"  "índice bowtie: ya está"    "$S"
[[ ! -s "$LOG_BB" ]] && ok "sin reconstruir" || mal "sin reconstruir"
sembrar_trim; : > "$LOG_YA"

echo "== 10h. prueba: muestra, índice y de_quien, sin alinear el proyecto"
# La prueba 4N de rhirr_duplicado solo corria dentro de verificar, o sea
# despues de recortar y alinear todo (~2.5 h). Aca son minutos.
mkdir -p "$TMP/sra/aa"
for r in SRR_P1 SRR_P2 SRR_D1; do head -c 64 /dev/zero > "$TMP/sra/aa/$r.sra"; done
{ printf 'org\tbioproject\trun\tfamilia\tsecuencia\tadapt_pct\tinserto_modal\tretencion_est\tveredicto\tfecha_utc\n'
  printf 'aa\tPRJ_A\t-\tRA3\tTGGAATTCTCGGGTGCCAAGG\t98\t32\t95\tPARECE sRNA-seq\t2026-09-22\n'
} > "$TMP/adapt.tsv"
cat > "$TMP/bin/fastq-dump" <<'FQD'
#!/usr/bin/env bash
n=0; while [[ $# -gt 0 ]]; do case "$1" in -X) n="$2"; shift 2 ;; *) shift ;; esac; done
for ((i = 0; i < n; i++)); do printf '@r%d\nACGTACGTACGTACGTACGTAC\n+\nIIIIIIIIIIIIIIIIIIIIII\n' "$i"; done
FQD
cat > "$TMP/bin/cutadapt" <<'CA'
#!/usr/bin/env bash
a=("$@"); o=""; for ((i = 0; i < ${#a[@]}; i++)); do [[ "${a[i]}" == -o ]] && o="${a[i+1]}"; done
gzip -c "${a[-1]}" > "$o"
CA
cat > "$TMP/bin/de_quien_args" <<'DQ'
#!/usr/bin/env bash
echo "DE_QUIEN $*"; echo ">>> EXTREMOS SIN RECORTAR: falso"
DQ
chmod +x "$TMP/bin/fastq-dump" "$TMP/bin/cutadapt" "$TMP/bin/de_quien_args"
rm -f "$GEN/aa/GCF_TEST.1".*.ebwt "$GEN/aa/GCF_TEST.1.indice_s" "$GEN/aa/GCF_TEST.1.build.log"
: > "$LOG_YA"; : > "$LOG_BB"
prueba() {
  ADAPTADORES_TSV="$TMP/adapt.tsv" SRA_DEST="$TMP/sra" DE_QUIEN="$TMP/bin/de_quien_args" \
    corre prueba "$@"
}
S=$(prueba aa/primario 8); RC=$?
[[ $RC -eq 0 ]] && ok "exit 0" || mal "exit 0 (rc=$RC): $S"
tiene "construye el índice si falta"   "BUILD"                                  "$(cat "$LOG_BB")"
tiene "toma una muestra de cada corrida" "muestra de 2 corrida(s)"              "$S"
tiene "y le pasa todo a de_quien" \
  "DE_QUIEN $PROY/_muestras/aa_primario aa --indice $GEN/aa/GCF_TEST.1 --cores 2 --n 8 --n-bowtie 8" "$S"
tiene "y muestra su veredicto"         ">>> EXTREMOS SIN RECORTAR"              "$S"
[[ ! -s "$LOG_YA" ]] && ok "sin llamar a yasma align" || mal "sin llamar a yasma align: $(cat "$LOG_YA")"
[[ ! -e "$PROY/aa_primario/align" ]] && ok "y sin tocar el proyecto de verdad" \
  || mal "y sin tocar el proyecto de verdad"
S=$(prueba aa/primario 30000)
tiene "la parte de bowtie no pasa de 20 000" "--n 30000 --n-bowtie 20000"     "$S"
tiene "y registra lo que mide en la tabla de extremos" \
  "--registrar $RAIZ/data/extremos.tsv --manifest $MAN" "$S"
S=$(prueba aa 2>&1); RC=$?
[[ $RC -ne 0 ]] && ok "sin rol corta" || mal "sin rol corta"

echo "== 11. errores"
tiene "modo desconocido"  "modo desconocido"  "$(corre nosequé 2>&1 || true)"
S=$(corre plan noexiste 2>&1 || true)
tiene "un filtro vacío falla" "no encontró ningún proyecto" "$S"
S=$(MANIFEST="$TMP/nada.tsv" GENOMAS_LEDGER="$LED" GENOMES_DIR="$GEN" PROY_DIR="$PROY" \
    bash "$A" plan 2>&1 || true)
tiene "sin manifiesto no sigue" "no existe" "$S"

echo; [[ $FALLAS -eq 0 ]] && echo "TODO OK" || { echo "$FALLAS fallas"; exit 1; }
