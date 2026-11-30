#!/usr/bin/env bash
# Prueba de humo: el pipeline de punta a punta con las herramientas REALES.
#
#     tests/humo.sh               # en un directorio temporal que se borra al final
#     tests/humo.sh --conservar   # lo deja, para mirar lo que produjo cada etapa
#
# Los bancos de tests/run_all.sh prueban la LOGICA con binarios falsos en el PATH:
# no dicen nada de si en esta maquina cutadapt, bowtie, sra-tools, YASMA y
# ViennaRNA estan instalados, se entienden entre si, y tienen los parches. Esto
# si: arma tres .sra de verdad (latf-load + kar) con datos sinteticos chicos y
# los pasa por trim.sh, align.sh, matriz.py y loo_cv.py, con el mismo codigo que
# corre sobre los datos de la tesis. Tarda alrededor de un minuto.
#
# Para que sirve, en concreto: separar "mi instalacion esta rota" de "mis datos
# son raros". Si esto pasa y un proyecto real falla, el problema es del proyecto.
#
# No toca nada del repo ni de tus proyectos: todo va a un directorio aparte, con
# su propio manifiesto, tabla de adaptadores y ledger de genomas (las mismas
# variables de entorno que usa Colab). Usa el codigo de organismo `gadmo` porque
# `exportar` decide por data/organismos.tsv que es de entrenamiento, pero el
# genoma y las corridas son inventados (DEMO_000001.1, SRR900000N).
#
# Necesita el entorno activado (micromamba activate srna2). No esta en
# run_all.sh a proposito: aquel corre sin herramientas, en cualquier maquina.
set -uo pipefail
RAIZ="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

CONSERVAR=0
[[ "${1:-}" == "--conservar" ]] && CONSERVAR=1

FALLAS=0
ok()  { printf '  ok   %s\n' "$1"; }
mal() { printf '  MAL  %s\n' "$1"; FALLAS=$((FALLAS+1)); }
paso(){ printf '\n== %s\n' "$1"; }
# Lo que corrio, para leerlo cuando algo sale MAL. Va al log y no a la pantalla.
LOG=""
corre() { local n="$1"; shift; "$@" >"$W/logs/$n.log" 2>&1; local rc=$?; LOG="$W/logs/$n.log"; return $rc; }
cola_log() { sed 's/\x1b\[[0-9;]*[A-Za-z]//g' "$LOG" | tail -"${1:-15}" | sed 's/^/       | /'; }

W=$(mktemp -d "${TMPDIR:-/tmp}/humo_tesis.XXXXXX")
mkdir -p "$W/logs" "$W/cfg" "$W/sra" "$W/genomes/gadmo"
fin() {
  echo
  if [[ $FALLAS -eq 0 ]]; then
    echo "TODO OK: la instalación de esta máquina corre el pipeline de punta a punta"
  else
    echo "$FALLAS falla(s)."
    compgen -G "$W/logs/*.log" >/dev/null && echo "Los logs de cada etapa están en $W/logs/"
  fi
  if [[ $CONSERVAR -eq 1 || $FALLAS -ne 0 ]]; then
    echo "directorio de trabajo: $W"
  else
    rm -rf "$W"
  fi
}
trap fin EXIT
T0=$SECONDS

paso "1. herramientas: que estén y que ARRANQUEN"
# bash >= 4: trim.sh, align.sh y drive_check.sh usan arreglos asociativos y
# mapfile. macOS trae bash 3.2 en /bin/bash, y con ese trim.sh muere en su
# primera declaracion (`declare -A`). El del entorno es 5.x.
if (( BASH_VERSINFO[0] >= 4 )); then ok "bash ${BASH_VERSION%%(*}"
else mal "bash ${BASH_VERSION}: hace falta 4 o más (en Mac: micromamba install -n srna2 -c conda-forge bash, y el entorno activado)"; fi
# Los scripts dan por sentado coreutils, y en un Mac las herramientas de BSD
# fallan distinto o callan: sin sha256sum align.sh no verifica el genoma, sin
# nproc CORES cae a 1. El grep de macOS dice "GNU compatible", de ahi el
# patron exacto.
for b in sha256sum nproc; do
  command -v "$b" >/dev/null && ok "$b" || mal "$b: no está (en Mac: micromamba install -n srna2 -c conda-forge coreutils)"
done
if [[ "$(uname -s)" == Darwin ]]; then
  for par in "awk:^GNU Awk" "sed:(GNU sed)" "grep:(GNU grep)"; do
    b=${par%%:*}
    if "$b" --version 2>/dev/null | head -1 | grep -q -- "${par#*:}"; then ok "$b es el de GNU"
    else mal "$b es el de macOS (BSD): micromamba install -n srna2 -c conda-forge gawk sed grep"; fi
  done
fi
for b in yasma cutadapt bowtie bowtie-build fasterq-dump latf-load kar python3; do
  command -v "$b" >/dev/null && ok "$b" || mal "$b: no está en el PATH (¿activaste el entorno? micromamba activate srna2)"
done
for m in pysam RNA numpy pandas sklearn openpyxl; do
  python3 -c "import $m" 2>/dev/null && ok "python: import $m" || mal "python: import $m falla"
done
if yasma --help >/dev/null 2>&1; then ok "yasma arranca"
else mal "yasma no arranca (casi siempre es ViennaRNA: python3 -c 'import RNA')"; fi
"$RAIZ/scripts/yasma_parche.py" --verificar >/dev/null 2>&1 \
  && ok "parche de yasma align aplicado" || mal "falta el parche de align: ./scripts/yasma_parche.py"
python3 "$RAIZ/scripts/tradeoff_parche.py" --verificar >/dev/null 2>&1 \
  && ok "parche de memoria de tradeoff aplicado" || mal "falta el parche de tradeoff: python3 scripts/tradeoff_parche.py"
if [[ $FALLAS -ne 0 ]]; then
  echo; echo "Sin las herramientas no tiene sentido seguir. Ver docs/guia_local.md, sección de instalación."
  exit 1
fi

paso "2. datos sintéticos y .sra de verdad"
if corre datos python3 "$RAIZ/tests/humo_datos.py" "$W/datos"; then ok "genoma, librerías y maduros"
else mal "humo_datos.py falló"; cola_log; exit 1; fi
for r in SRR9000001 SRR9000002 SRR9000003; do
  if corre "sra_$r" bash -c "latf-load --quality PHRED_33 -o '$W/tmp_$r' '$W/datos/$r.fq' && kar --create '$W/sra/$r.sra' -d '$W/tmp_$r'"; then
    ok "$r.sra"
  else
    mal "$r.sra: latf-load/kar fallaron"; cola_log
  fi
  rm -rf "$W/tmp_$r"
done

# La configuración aislada: las mismas variables que usa Colab.
printf 'org\trun\tbioproject\trol\tset_modelo\tread_count\tbase_count\tavg_len\tstrategy\tlayout\tsource\n' > "$W/cfg/manifest.tsv"
printf 'gadmo\tSRR9000001\tPRJDEMO1\tprimario\tentrenamiento\t61800\t3090000\t50\tmiRNA-Seq\tSINGLE\tTRANSCRIPTOMIC\n' >> "$W/cfg/manifest.tsv"
printf 'gadmo\tSRR9000002\tPRJDEMO1\tprimario\tentrenamiento\t46350\t2317500\t50\tmiRNA-Seq\tSINGLE\tTRANSCRIPTOMIC\n' >> "$W/cfg/manifest.tsv"
printf 'gadmo\tSRR9000003\tPRJDEMO2\tduplicado\tentrenamiento\t51500\t2575000\t50\tmiRNA-Seq\tSINGLE\tTRANSCRIPTOMIC\n' >> "$W/cfg/manifest.tsv"
printf 'org\tbioproject\trun\tfamilia\tsecuencia\tadapt_pct\tinserto_modal\tretencion_est\tveredicto\tfecha_utc\n' > "$W/cfg/adaptadores.tsv"
for p in PRJDEMO1 PRJDEMO2; do
  printf 'gadmo\t%s\t-\tRA3\tTGGAATTCTCGGGTGCCAAGG\t92\t22\t88\tPARECE sRNA-seq\t2026-11-30\n' "$p" >> "$W/cfg/adaptadores.tsv"
done
printf 'org\tbioproject\trun\tcortar_5p\tcortar_3p\talin_sin_pct\talin_con_pct\tlecturas\tfuente\tfecha_utc\n' > "$W/cfg/extremos.tsv"
gzip -nc "$W/datos/genoma.fna" > "$W/genomes/gadmo/DEMO_000001.1.fna.gz"
printf 'org\taccession\tassembly\tsha256\tfecha_utc\ngadmo\tDEMO_000001.1\tdemo\t%s\t2026-11-30\n' \
  "$(sha256sum "$W/genomes/gadmo/DEMO_000001.1.fna.gz" | cut -d' ' -f1)" > "$W/cfg/genomas.sha256"
export MANIFEST="$W/cfg/manifest.tsv" ADAPTADORES_TSV="$W/cfg/adaptadores.tsv" \
       EXTREMOS_TSV="$W/cfg/extremos.tsv" GENOMAS_LEDGER="$W/cfg/genomas.sha256" \
       SRA_DEST="$W/sra" PROY_DIR="$W/proyectos" GENOMES_DIR="$W/genomes" BAM_DIR="$W/bams" \
       PRESUPUESTO_GB=1 CORES="${CORES:-$(nproc 2>/dev/null || echo 2)}"

paso "3. recorte (trim.sh → yasma trim → cutadapt)"
if corre trim_correr "$RAIZ/scripts/trim.sh" correr gadmo; then ok "trim.sh correr"
else mal "trim.sh correr"; cola_log; fi
if corre trim_verificar "$RAIZ/scripts/trim.sh" verificar gadmo; then
  ok "trim.sh verificar: la retención medida es la esperada"
else mal "trim.sh verificar"; cola_log; fi
grep -E 'SRR900000[1-3]' "$W/logs/trim_verificar.log" | awk '{printf "       %s %s retuvo %s\n", $1, $3, $6}'

paso "4. alineamiento (align.sh → yasma align → bowtie)"
corre genoma "$RAIZ/scripts/align.sh" genoma gadmo && ok "align.sh genoma: sha256 e índice" \
  || { mal "align.sh genoma"; cola_log; }
corre plan "$RAIZ/scripts/align.sh" plan gadmo && ok "align.sh plan" || { mal "align.sh plan"; cola_log; }
grep -q 'unbound variable' "$W/logs/plan.log" && mal "align.sh plan: variable sin definir (la RAM sale mal)"
if corre alinear "$RAIZ/scripts/align.sh" correr gadmo; then ok "align.sh correr"
else mal "align.sh correr (rc=$?)"; cola_log 25; fi
if corre alin_verificar "$RAIZ/scripts/align.sh" verificar gadmo; then ok "align.sh verificar"
else mal "align.sh verificar"; cola_log; fi
awk '/SRR900000[1-3]/ { v=$4; sub("%","",v); printf "       %s %s alineó %s\n", $1, $2, $4; if (v+0 < 90) bajo=1 } END { exit bajo }' \
  "$W/logs/alin_verificar.log" && ok "las tres librerías alinean más del 90%" \
  || mal "alguna librería alinea menos del 90% (¿bowtie? ¿el genoma?)"
corre ledger "$RAIZ/scripts/align.sh" ledger "$W/alineamientos.tsv" || { mal "align.sh ledger"; cola_log; }

paso "5. matriz (matriz.py → yasma tradeoff, pysam, ViennaRNA)"
FNA=$("$RAIZ/scripts/align.sh" fasta gadmo 2>/dev/null)
M="$W/matriz"; mkdir -p "$M"
for rol in primario duplicado; do
  if corre "anotar_$rol" "$RAIZ/scripts/matriz.py" anotar "$W/bams/gadmo/$rol.bam" "$M/anot_$rol"; then
    n=$(grep -m1 -oE '^[0-9]+ loci anotados' "$W/logs/anotar_$rol.log" | cut -d' ' -f1)
    [[ "${n:-0}" -ge 20 ]] && ok "anotar $rol: $n loci" || mal "anotar $rol: solo ${n:-0} loci (se esperan ~40)"
  else mal "anotar $rol"; cola_log; continue; fi
  corre "features_$rol" "$RAIZ/scripts/matriz.py" features "$M/anot_$rol" "$W/bams/gadmo/$rol.bam" \
      --org gadmo --rol "$rol" --genoma "$FNA" -o "$M/$rol.matriz.tsv" \
    && ok "features $rol: los reads por locus coinciden con YASMA" || { mal "features $rol"; cola_log; }
  corre "origen_$rol" "$RAIZ/scripts/matriz.py" origen "$M/$rol.matriz.tsv" --genoma "$FNA" \
      --rrna "$W/datos/rrna.fasta" \
    && ok "origen $rol" || { mal "origen $rol"; cola_log; }
  corre "etiquetar_$rol" "$RAIZ/scripts/matriz.py" etiquetar "$M/$rol.matriz.tsv" "$W/datos/maduros.fa" \
    || { mal "etiquetar $rol"; cola_log; }
  pos=$(grep -oE '[0-9]+ de [0-9]+ loci positivos' "$W/logs/etiquetar_$rol.log" | cut -d' ' -f1)
  [[ "${pos:-0}" -ge 10 ]] && ok "etiquetar $rol: ${pos} positivos de 14 maduros" \
    || mal "etiquetar $rol: ${pos:-0} positivos (se esperan 13-14)"
done
grep -q 'organelos en el genoma: NC_DEMOMT.1' "$W/logs/origen_primario.log" \
  && ok "origen reconoce la mitocondria por la cabecera" || mal "origen no vio la mitocondria"
corre replica "$RAIZ/scripts/matriz.py" replica "$M/primario.matriz.tsv" "$M/duplicado.matriz.tsv" \
    -o "$M/primario.replica.tsv" --alineamientos "$W/alineamientos.tsv" \
  && ok "replica" || { mal "replica"; cola_log; }
awk '/positivos \(y=1\)/ {p=$4} /sin etiquetar \(y=0\)/ {s=$5} END { sub("%","",p); sub("%","",s); exit !(p+0 > s+0) }' \
  "$W/logs/replica.log" && ok "los positivos replican más que el resto" \
  || mal "los positivos no replican más que el resto"
corre exportar "$RAIZ/scripts/matriz.py" exportar "$M/primario.matriz.tsv" "$M/duplicado.matriz.tsv" \
    -o "$M/features_entrenamiento.tsv" && ok "exportar" || { mal "exportar"; cola_log; }
grep -q 'afuera gadmo/duplicado' "$W/logs/exportar.log" \
  && ok "exportar deja afuera el duplicado" || mal "exportar no dejó afuera el duplicado"
corre excel "$RAIZ/scripts/matriz.py" excel "$M/primario.matriz.tsv" "$M/duplicado.matriz.tsv" \
    -o "$M/features.xlsx" && ok "excel" || { mal "excel"; cola_log; }

paso "6. PU learning (loo_cv.py, scikit-learn)"
corre loo "$RAIZ/scripts/loo_cv.py" --self-test && ok "loo_cv.py --self-test" || { mal "loo_cv.py --self-test"; cola_log; }

echo
echo "($((SECONDS - T0)) s)"
[[ $FALLAS -eq 0 ]]
