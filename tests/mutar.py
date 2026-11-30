#!/usr/bin/env python3
"""
Rompe el codigo a proposito y verifica que algun banco se ponga rojo.

Un banco que pasa no prueba nada: prueba algo el dia que se rompe lo que cubre
y el banco se queja. En este proyecto ya aparecieron dos huecos que solo se
vieron asi — el banco de `perfil` verificaba el mensaje `>>> YA RECORTADA` pero
no la variable que decide el exit code, y `estado` no tenia banco.

    tests/mutar.py              # todas las mutaciones
    tests/mutar.py adaptador    # solo las que matcheen ese texto

Cada mutacion que salga HUECO es un chequeo que falta. Una que diga PATRON NO
ENCONTRADO es una mutacion que quedo vieja: el codigo cambio y hay que
reescribirla o sacarla (una mutacion que no se aplica tampoco prueba nada).
"""
import pathlib
import shutil
import subprocess
import sys
import tempfile

RAIZ = pathlib.Path(__file__).resolve().parent.parent

# (nombre, fichero, [(viejo, nuevo), ...]). Varios pares = mutacion combinada,
# para el caso en que dos rutas del codigo se cubren entre si.
MUTACIONES = [
    ("filtro: acepta GENOMIC", "scripts/fetch_runs.sh",
     [('[[ "$src" == "$FUENTE_OK" ]] || return 1', ': # roto')]),
    ("exclusiones: no se aplican", "scripts/fetch_runs.sh",
     [('if grep -qx -- "$run" "$excl"; then', 'if false; then')]),
    ("ledger: no poda lo que no esta en el manifiesto", "scripts/fetch_runs.sh",
     [('NR > 1 && !($2 in en) { print $2 }', 'NR > 1 && 0 { print $2 }')]),
    ("prefetch: salida a /dev/null otra vez", "scripts/fetch_runs.sh",
     [('eco_log', 'true #')]),
    # Las dos rutas al .sralite se tapan entre si, asi que hay que matar ambas.
    ("sralite: ni candidatos ni find", "scripts/fetch_runs.sh",
     [('"$dir/$org/$run.sralite" "$dir/$run/$run.sralite" "$dir/$run.sralite"',
       '"$dir/$run.NADA"'),
      ("-o -name '*.sralite'", "-o -name '*.NADA'")]),
    ("registrar_md5: sin columna formato", "scripts/fetch_runs.sh",
     [('fmt="${4:-sra}"', 'fmt=""')]),
    ("perfil: YA RECORTADA vuelve a NO PARECE", "scripts/fetch_runs.sh",
     [('        ver = "YA RECORTADA"', '        ver = "NO PARECE sRNA-seq"')]),
    ("perfil: el adaptador no se separa del nombre", "scripts/fetch_runs.sh",
     [('A[i] = substr(campo[i], 1, j - 1); NOM[i] = substr(campo[i], j + 1)',
       'A[i] = campo[i]; NOM[i] = campo[i]')]),
    ("perfil: el 5p deja de avisar que no sirve", "scripts/fetch_runs.sh",
     [('if (ad_top ~ /^5p:/) {', 'if (0) {')]),
    ("perfil: el adaptador se cae del RESUMEN", "scripts/fetch_runs.sh",
     [('ver, ad_top,\n             100*dentro/total > "/dev/stderr"',
       '100*dentro/total > "/dev/stderr"')]),
    ("estado: ruta_sra pierde una disposicion", "scripts/fetch_runs.sh",
     [('for c in "$dir/$org/$run.sra" "$dir/$run/$run.sra" "$dir/$run.sra"; do',
       'for c in "$dir/$org/$run.sra"; do')]),
    ("estado: acepta ficheros vacios", "scripts/fetch_runs.sh",
     [('for c in "$dir/$org/$run.sra" "$dir/$run/$run.sra" "$dir/$run.sra"; do\n'
       '    [[ -s "$c" ]]',
       'for c in "$dir/$org/$run.sra" "$dir/$run/$run.sra" "$dir/$run.sra"; do\n'
       '    [[ -e "$c" ]]')]),
    ("estado: sin manifiesto sigue adelante", "scripts/fetch_runs.sh",
     [('[[ -f "$MANIFEST" ]] || die "no existe $MANIFEST — corré: $0 manifest"\n'
       '  echo "manifiesto: $MANIFEST"', 'echo "manifiesto: $MANIFEST"')]),
    ("trim: recorta sin fila en la tabla", "scripts/trim.sh",
     [('if [[ -z "$sec" ]]; then', 'if false; then')]),
    ("trim: acepta un adaptador 5p", "scripts/trim.sh",
     [("5p:*|'??:'*) no_recortable+=", "xx:*) no_recortable+=")]),
    ("trim: pierde las rutas relativas de inputs.json", "scripts/trim.sh",
     [('libs.append(f"untrimmed/{nombre}")', 'libs.append(str(dir_proy / "untrimmed" / nombre))')]),
    ("trim: no le pasa -t a fasterq-dump", "scripts/trim.sh",
     [('-t "$TMP_FASTERQ" ', '')]),
    ("trim: la ventana deja de ir explicita", "scripts/trim.sh",
     [('--min_length 15 --max_length 50 </dev/null', '</dev/null')]),
    ("trim: vuelve a adivinar el nombre de salida", "scripts/trim.sh",
     [("run = q.name.split('.')[0]", "run = q.name.split('.tfq')[0]")]),
    # yasma trim v1.1.1 PISA trimmed_libraries con lo de su propia llamada. Sin
    # el ledger acumulativo, la tanda 2 desmiente a la 1 y todo se re-recorta.
    ("trim: la tanda N vuelve a pisar el registro de la N-1", "scripts/trim.sh",
     [('previas, orden = {}, []\nif led.is_file():',
       'previas, orden = {}, []\nif False:')]),
    # El duplicado es la validacion independiente: comparte directorio de
    # proyecto con el primario y deja de serlo.
    # gadmo PRJNA328800: 6 de 12 corridas con otro kit. Una fila por proyecto
    # no puede expresar eso y el fallo es el silencioso de --trimmed-only.
    ("trim: la fila de la corrida deja de ganarle a la del proyecto",
     "scripts/trim.sh",
     [('$3 == r && r != "" { print $c; hecho = 1; exit }',
       '$3 == r && 0        { print $c; hecho = 1; exit }')]),
    ("trim: sin el flag, exit imprime tambien la fila del proyecto",
     "scripts/trim.sh",
     [('END { if (!hecho && gen != "") print gen }',
       'END { if (gen != "") print gen }')]),
    ("trim: validar vuelve a deduplicar por proyecto y no mira las corridas",
     "scripts/trim.sh",
     [('      [[ " $vistos " == *" $etiqueta|"* ]] && continue\n'
       '      vistos="$vistos $etiqueta|"',
       '      [[ " $vistos " == *" $org/$proy "* ]] && continue\n'
       '      vistos="$vistos $org/$proy"')]),
    ("trim: rehacer no saca la corrida del ledger", "scripts/trim.sh",
     [("    led.write_text('\\n'.join([cab] + quedan) + '\\n')", "    pass")]),
    ("trim: rehacer borra la salida de una PRE-TRIMMED", "scripts/trim.sh",
     [("    if q.is_file() and q.parent.name == 'trim':", "    if q.is_file():")]),
    ("trim: rehacer no limpia inputs.json", "scripts/trim.sh",
     [("    datos['trimmed_libraries'] = [r for r in prev\n"
       "                                  if not any(run in r for run in runs)]",
       "    pass")]),
    ("perfil: --corridas mide una sola, como --proyectos",
     "scripts/fetch_runs.sh",
     [("""    'NR>1 && $1==o && $4==r {print $1"\\t"$3"\\t"$4"\\t"$9"\\t"$2}' "$MANIFEST")""",
       """    'NR>1 && $1==o && $4==r && !seen++ {print $1"\\t"$3"\\t"$4"\\t"$9"\\t"$2}' "$MANIFEST")""")]),
    ("perfil: la columna run sale siempre en '-'", "scripts/fetch_runs.sh",
     [('clave = (pc == "1") ? $5 : "-"', 'clave = "-"')]),
    ("trim: el primario y el duplicado vuelven a un solo directorio",
     "scripts/trim.sh",
     [('dir="$PROY_DIR/${org}_${rol}"', 'dir="$PROY_DIR/${org}"')] * 4),
    ("align: el primario y el duplicado comparten BAM", "scripts/align.sh",
     [('dir="$PROY_DIR/${org}_${rol}"', 'dir="$PROY_DIR/${org}"')] * 5),
    # maggi_primario cruza dos BioProjects con 62% y 87% de retencion esperada.
    ("trim: el ledger pone el bioproject del primero de la tanda",
     "scripts/trim.sh",
     [("de_proyecto.get(run, '-')", "list(de_proyecto.values() or ['-'])[0]")] * 2),
    # Recortar con la secuencia equivocada no da error: --trimmed-only descarta
    # todo lo que no matchea y deja un .t.fq.gz casi vacio.
    ("trim: verificar deja pasar una retencion vacia", "scripts/trim.sh",
     [('if (m < 5)       print "VACIA', 'if (0)           print "VACIA')]),
    # Para una PRE-TRIMMED el fastq sin recortar ES la salida que YASMA anoto.
    ("trim: borra el fastq de una PRE-TRIMMED", "scripts/trim.sh",
     [('        [[ "$sec" == "PRE-TRIMMED" ]] && continue\n        rm -f',
       '        rm -f')]),
    # --- align.sh ---
    # El ledger de sha256 es el unico registro de contra que se alineo.
    ("align: alinea sin comprobar el sha256 del genoma", "scripts/align.sh",
     [('[[ "$real" == "$esp" ]] || die "el sha256', '[[ 1 ]] || die "el sha256')]),
    # ic.check() hace relative_to(output_directory) sin protegerlo: un genoma de
    # afuera tira ValueError. Y el symlink tiene que ser AL DIRECTORIO, o
    # bowtie-build corre una vez por proyecto en vez de una por organismo.
    ("align: el genoma vuelve a ir de afuera del -o", "scripts/align.sh",
     [('-g "$dir/genome/$(basename "$fna")"', '-g "$fna"')]),
    ("align: el symlink del genoma apunta al fichero, no al directorio",
     "scripts/align.sh",
     [('ln -sfn "$GENOMES_DIR/$org" "$dir/genome"',
       'mkdir -p "$dir/genome" && ln -sfn "$fna" "$dir/genome/$(basename "$fna")"')]),
    # Alinear contra el genoma equivocado no falla: yasma sale con 0 y 0% alineado.
    ("align: verificar deja pasar una fraccion alineada muy baja",
     "scripts/align.sh",
     [('if (al < 10)       v = "MUY BAJA', 'if (0)             v = "MUY BAJA')]),
    # 17.2% colocado con 67.1% sin alineamiento valido pasaba como "ok": el
    # unico umbral miraba lo colocado, y 17.2 > 10. Medido en sclsc_duplicado.
    ("align: verificar no mira lo que no alinea en ninguna parte",
     "scripts/align.sh",
     [('else if (sa > 50)', 'else if (0)      ')]),
    # Y que los dos diagnosticos no se confundan: el de -m es un genoma
    # repetitivo (los tRF de danre), el de SIN_AL son reads de otro genoma.
    ("align: SIN_AL y >m se calculan del mismo conteo", "scripts/align.sh",
     [('sa = 100*n/tot', 'sa = 100*h/tot')]),
    ("align: no reporta una corrida que no llego al BAM", "scripts/align.sh",
     [('    while read -r run; do', '    while false; do')]),
    ("align: alinea un proyecto a medio recortar", "scripts/align.sh",
     [('    if [[ "$n_rec" -lt "$n_man" ]]; then', '    if false; then')]),
    ("align: el -m 50 deja de ir explicito", "scripts/align.sh",
     [('--max_multi "$MAX_MULTI" ', '')]),
    ("align: el BAM no llega a donde drive_push lo busca", "scripts/align.sh",
     [('    enlazar_bam "$org" "$rol" "$dir"', '    :')]),
    ("align: no queda registrado contra que genoma se alineo", "scripts/align.sh",
     [('    registrar "$dir" "$org" "$rol" "$acc" "$esp"', '    :')]),
    # En Colab cada sesion tiene UN proyecto en disco: un ledger que se
    # reescribe solo con eso borra el registro de todas las sesiones anteriores.
    ("align: ledger vuelve a pisar las filas de otras sesiones", "scripts/align.sh",
     [("""        printf '%s\\n' "$fila" >> "$tmp"; viejos=$((viejos+1))""",
       '        :')]),
    # El parche de yasma: sin el, la etapa `over` levanta un bowtie por
    # libreria que nadie lee ni espera y el proyecto muere por OOM a las horas.
    ("align: alinea aunque falte el parche de yasma", "scripts/align.sh",
     [('"$ROOT/scripts/yasma_parche.py" --verificar >/dev/null 2>&1 \\\n    ||',
       'true \\\n    ||')]),
    ("align: la RAM no se dice antes de alinear", "scripts/align.sh",
     [('    n_bases=$(bases_de "$fna"); ram_pide=$(ram_gb_de "$n_bases"); ram_hay=$(ram_libre_gb)',
       '    n_bases=0; ram_pide=0; ram_hay=""; if false; then')]),
    ("align: plan pierde la columna de RAM", "scripts/align.sh",
     [("%10d %10d %7s  %s\\n' \"${org}_${rol}\"", "%10d %10d %.0s  %s\\n' \"${org}_${rol}\"")]),
    # Una sola `local` expande "$fna.bases" antes de asignar fna: plan, que no
    # tiene una `fna` propia, daba 0.0 en todas las filas. Un número igual.
    ("align: bases_de vuelve a una sola local (plan da 0.0)", "scripts/align.sh",
     [('  local fna="$1"\n  local cache="$fna.bases"', '  local fna="$1" cache="$fna.bases"')]),
    # En un Mac no hay /proc/meminfo: sin vm_stat, plan no dice cuanta RAM hay
    # ni NO ENTRA EN RAM, que es lo que decide si galga entra.
    ("align: en macOS la RAM libre deja de salir de vm_stat", "scripts/align.sh",
     [('  elif command -v vm_stat >/dev/null; then', '  elif false; then')]),
    ("align: vm_stat sin el tamaño de pagina", "scripts/align.sh",
     [('printf "%.1f", n * ps / 1073741824', 'printf "%.1f", n * 4096 / 1073741824')]),
    ("matriz: la memoria pico vuelve a multiplicar por 1024 en macOS", "scripts/matriz.py",
     [('    return ru_maxrss if plataforma == "darwin" else ru_maxrss * 1024',
       '    return ru_maxrss * 1024')]),
    # --- yasma_parche.py ---
    # Un parche que aplica a ciegas sobre una version que cambio es peor que no
    # tenerlo: no falla ruidosamente, deja el fuente en cualquier estado.
    ("parche: aplica aunque el ancla no este una sola vez", "scripts/yasma_parche.py",
     [('    if n != 1:', '    if False:')]),
    ("parche: no comprueba que en 'over' no se espere al proceso", "scripts/yasma_parche.py",
     [('    if GUARDIA not in texto:', '    if False:')]),
    ("parche: saltea el Popen en todas las etapas", "scripts/yasma_parche.py",
     [("\"\\t\\tif mmap == 'over':\\n\"", "\"\\t\\tif True:\\n\"")]),
    ("parche: --verificar sale 0 sin estar aplicado", "scripts/yasma_parche.py",
     [('    if args.verificar:', '    if False:')]),
    # --- reparto.py: trabajo en paralelo entre maquinas ---
    # Los dos galga son el 33% de los reads del set y no entran en Colab Free
    # por RAM. Repartirlos igual es un `Killed` a las horas, no un error.
    ("reparto: asigna un proyecto que no entra en ninguna maquina", "scripts/reparto.py",
     [('        if not aptas:', '        if False:')]),
    ("reparto: la RAM deja de restringir", "scripts/reparto.py",
     [('if (ram == 0 or ram + MARGEN_RAM <= m[1])', 'if True or (ram == 0 or ram + MARGEN_RAM <= m[1])')]),
    ("reparto: el disco deja de restringir", "scripts/reparto.py",
     [('                 and pico + MARGEN_DISCO <= m[2]]', '                 ]')]),
    # Un genoma que no se pudo medir mandado a la maquina grande cuesta tanto
    # como uno que no entra dado por bueno.
    ("reparto: sin genoma medible lo declara imposible", "scripts/reparto.py",
     [('if (ram == 0 or ram + MARGEN_RAM <= m[1])', 'if (ram + MARGEN_RAM <= m[1])')]),
    # LPT: del mas chico al mas grande, todas terminan los baratos y una queda
    # sola con galga_duplicado 25 h al final.
    ("reparto: deja de ser LPT y empieza por los chicos", "scripts/reparto.py",
     [('    for nom, h, ram, pico in sorted(trabajos, key=lambda t: -t[1]):',
       '    for nom, h, ram, pico in sorted(trabajos, key=lambda t: t[1]):')]),
    ("reparto: no elige la maquina menos cargada", "scripts/reparto.py",
     [('        elegida = min(aptas, key=lambda m: (carga[m[0]], m[0]))[0]',
       '        elegida = aptas[0][0]')]),
    # El speedup del resumen es el numero con el que se decide cuantas
    # maquinas conseguir: decia 4.5x sin contar las 34 h de galga.
    ("reparto: el speedup vuelve a contar lo que no repartio", "scripts/reparto.py",
     [('    h_asig = tot - h_sin', '    h_asig = tot')]),
    ("reparto: no avisa de lo que quedo sin maquina", "scripts/reparto.py",
     [('    if sin_lugar:\n        print(', '    if False:\n        print(')]),
    # Los claims: dos maquinas sobre el mismo proyecto son horas perdidas, y
    # una VM muerta que no suelta bloquea el proyecto para siempre.
    ("reparto: un claim ajeno y vigente se pisa igual", "scripts/reparto.py",
     [('        elif edad is not None and edad < ttl_h:\n            return False',
       '        elif False:\n            return False')]),
    ("reparto: el claim no vence nunca", "scripts/reparto.py",
     [('        if edad is not None and edad < ttl_h:', '        if edad is not None:')]),
    ("reparto: cualquiera puede soltar el claim de otro", "scripts/reparto.py",
     [("if f.exists() and f.read_text().strip().split('\\t')[0] == quien:",
       'if f.exists():')]),
    # Un punto no sostiene una recta: el s/M plano sale de un genoma de 39 Mb
    # y galga es 1.05 Gb.
    # Con un solo guardia sacado es equivalente: el `if not den` tambien ataja
    # dos puntos sobre el mismo genoma. Se sacan los dos juntos.
    ("reparto: ajusta la recta con un solo genoma", "scripts/reparto.py",
     [('    if len({g for g, _ in pts}) < 2:', '    if False:'),
      ('    if not den:', '    if False:')]),
    # §1c del notebook: la tanda repartida.
    ("alinear1c: rehace lo que ya esta en Drive", "notebooks/20_alinear.ipynb",
     [('        if _hecho(_p):', '        if False:')]),
    ("alinear1c: pisa lo que otra maquina tiene tomado", "notebooks/20_alinear.ipynb",
     [('        elif _p in _tom and _tom[_p][0] != YO:', '        elif False:')]),
    ("alinear: arranca sin tomar el claim", "notebooks/20_alinear.ipynb",
     [('if TANDA and not reparto.tomar(CLAIMS, PROYECTO, YO):', 'if False:')]),
    # gadmo_primario: yasma construyo el indice de 670 Mb dentro del reloj de
    # §4, con un hilo, y el s/M salio 156 contra 58. Ese punto en la recta
    # inventa cientos de horas.
    ("align: genoma deja de construir el indice", "scripts/align.sh",
     [('    construir_indice "$fna"', '    :')]),
    ("alinear: la recta usa filas con el indice en el reloj", "notebooks/20_alinear.ipynb",
     [("if (r.get('indice_en_reloj') or '').strip() == 'si':", "if False:")]),
    ("reparto: la recta usa filas con el indice en el reloj", "scripts/reparto.py",
     [("                if (r.get('indice_en_reloj') or '').strip() == 'si':\n                    continue",
       "                if False:\n                    continue")]),
    ("alinear: los bytes por read ignoran lo medido", "notebooks/20_alinear.ipynb",
     [("if _mb_bam: B_BAM = max(B_BAM, max(_mb_bam))", "pass")]),
    # Con una sola clave (org, bioproject) la ultima fila por corrida pisaba a
    # las demas: gadmo_duplicado se estimaba en 73 M reads en vez de ~53.
    ("reparto: la retencion vuelve a ser por proyecto", "scripts/reparto.py",
     [("            rr = ret.get((r['org'], r['bioproject'], r['run']),",
       "            rr = ret.get((r['org'], r['bioproject'], '-'),")]),
    # gadmo_duplicado se alineo con 6 librerias vacias y llego a Drive como bueno.
    # bowtie-build deja .rev.1.ebwt antes de terminar: un §2 cortado dejaba un
    # indice roto que la corrida siguiente daba por bueno.
    ("align: un indice a medias pasa por bueno", "scripts/align.sh",
     [('  [[ -f "$pre.build.log" ]] && { echo cortado; return; }\n', '')]),
    ("align: correr alinea contra un indice a medias", "scripts/align.sh",
     [('    if [[ "$(indice_estado "${fna%.fna}")" == cortado ]]; then', '    if false; then')]),
    ("align: alinea un proyecto con librerias vacias", "scripts/align.sh",
     [('    if [[ -n "$vacias" ]]; then', '    if false; then')]),
    # --- colab_git.py: empujar a GitHub desde Colab ---
    # Una VM de Colab tiene Drive montado al lado con ~190 GB de .sra. Un
    # `add -A` desde ahi es exactamente donde se cuela lo que no va al repo.
    # §3c deja adaptadores.tsv modificado en el clon: un rebase sin
    # --autostash se niega y el push se da por perdido.
    ("colab_git: el rebase del reintento vuelve a exigir el arbol limpio", "scripts/colab_git.py",
     [('rb = _git(clon, "rebase", "--autostash", "FETCH_HEAD", tok=tok)',
       'rb = _git(clon, "rebase", "FETCH_HEAD", tok=tok)')]),
    ("colab_git: vuelve a `git add -A`", "scripts/colab_git.py",
     [('"add", "--", *limpias', '"add", "-A"')]),
    ("colab_git: deja pasar rutas fuera de data/", "scripts/colab_git.py",
     [('elif p.parts[:1] != ("data",):', 'elif False:')]),
    # git mete la URL —con el token adentro— en sus mensajes de error.
    ("colab_git: el token se filtra", "scripts/colab_git.py",
     [('return txt.replace(secreto, "***") if secreto else txt', 'return txt')]),
    # Un push rechazado que nadie mira deja el resultado en Drive y no en git,
    # que es el estado que este modulo existe para evitar.
    ("colab_git: un push rechazado no revienta", "scripts/colab_git.py",
     [('    raise RuntimeError(\n        "el push fue rechazado dos veces.',
       '    return (\n        "el push fue rechazado dos veces.')]),
    # Sin el Secret cargado, §6 decia "rechazado dos veces" y dejaba un commit
    # huerfano en el clon.
    ("colab_git: sin token commitea igual", "scripts/colab_git.py",
     [('    if not tok and "github.com" in url:', '    if False:')]),
    ("colab_git: revisar=True empuja igual", "scripts/colab_git.py",
     [('    if revisar:', '    if False:')]),
    # Con la URL cableada, cualquier clon empujaria al repo de verdad apenas
    # hubiera un GITHUB_TOKEN en el entorno.
    ("colab_git: empuja a github aunque el origin sea otro", "scripts/colab_git.py",
     [('    if tok and "github.com" in url:', '    if tok:')]),
    # La celda de clon esta copiada en todos los notebooks: si deriva, alguien
    # arregla el bug en uno y los otros siguen rotos.
    # Un drive.mount pelado dio 'mount failed' sin decir que hacer, y la persona
    # salto a §1, que revento con NameError: CLON — apuntando a otra celda.
    # §5 contaba los reads de READS_OUT, que en una PRE-TRIMMED es '-':
    # gadmo_duplicado calibro con 16 M de 55 y dio 360 s/M en vez de ~105.
    # --- cola.py: la cola corre sola horas sin que nadie mire cada paso ---
    # gadmo_duplicado se alineo con 6 librerias vacias y llego a Drive.
    ("cola: alinea un recorte que no verifica", "scripts/cola.py",
     [("    if rc_ver != 0:\n        return False, ('el recorte no verifica",
       "    if False:\n        return False, ('el recorte no verifica")]),
    ("cola: sube un BAM que no verifica", "scripts/cola.py",
     [("    if rc != 0:\n        return False, 'el BAM no paso",
       "    if False:\n        return False, 'el BAM no paso")]),
    # Con la data fuera del repo, la cola copiaba el genoma a <repo>/genomes y
    # align.sh lo buscaba en $LOCAL_ROOT/genomes.
    ("cola: vuelve a ignorar LOCAL_ROOT", "scripts/cola.py",
     [("    base = pathlib.Path(env.get('LOCAL_ROOT') or raiz)", "    base = pathlib.Path(raiz)")]),
    ("cola: no saltea lo que no entra en RAM", "scripts/cola.py",
     [("if ram_b is not None and c['ram_b']", "if False and c['ram_b']")]),
    ("cola: rehace lo que ya esta en Drive", "scripts/cola.py",
     [("if (o, r) not in hechos and", "if True and")]),
    ("cola: arranca aunque no termine antes del tope", "scripts/cola.py",
     [("if usado_h + c['horas'] > max_horas:", "if False:")]),
    ("cola: pisa lo tomado por otra maquina", "scripts/cola.py",
     [("if p in tom and tom[p][0] != yo:", "if False:")]),
    ("cola: no deja la calibracion en Drive", "scripts/cola.py",
     [("(destino / f'{rol}.calibracion.tsv').write_text(", "(destino / f'{rol}.calibracion.tmp').write_text(")]),
    ("cola: no suelta el claim", "scripts/cola.py",
     [("        reparto.soltar(claims, p, yo)", "        pass")]),
    ("cola: no limpia el disco entre proyectos", "scripts/cola.py",
     [("    shutil.rmtree(proy_dir / f'{org}_{rol}', ignore_errors=True)", "    pass")]),
    ("§5: calibra solo con las librerias recortadas", "scripts/cola.py",
     [("for r in libs if len(r) >= 9)", "for r in libs if len(r) >= 9 and r[1] < 'SRR3')")]),
    ("§5: cuenta librerias por .t.fq.gz", "scripts/cola.py",
     [("nlib = len(libs) or", "nlib = len(list((pdir / 'trim').glob('*.t.fq.gz'))) or")]),
    ("montar: no desmonta antes de reintentar", "notebooks/20_alinear.ipynb",
     [("drive.flush_and_unmount()", "pass")]),
    ("montar: el reintento no fuerza", "notebooks/20_alinear.ipynb",
     [("force_remount=True, timeout_ms=300000", "timeout_ms=300000")]),
    ("montar: el error arrastra el traceback de google.colab", "notebooks/20_alinear.ipynb",
     [(") from None", ")")]),
    ("alinear: §1 sin las celdas de arriba da NameError", "notebooks/20_alinear.ipynb",
     [("if _faltan:", "if False:")]),
    # Parado en §8, "Ejecutar anteriores" corre §1-§7: alinea un proyecto
    # suelto durante horas antes de la cola. El mensaje lo recomendaba.
    ("cola: el guardia de §8 vuelve a mandar a Ejecutar anteriores",
     "notebooks/20_alinear.ipynb",
     [("NO uses \\\"Ejecutar anteriores\\\" parado acá: ", "Usá \\\"Ejecutar anteriores\\\": ")]),
    # Y Herramientas/Configuracion las corre §8 sola: paso dos veces que el
    # Preambulo estaba y esas dos no, y la cola cortaba.
    ("cola: §8 deja de correr Herramientas y Configuración",
     "notebooks/20_alinear.ipynb",
     [("        exec(_src[0], globals())", "        pass")]),
    ("cola: §8 corre Configuración antes que Herramientas",
     "notebooks/20_alinear.ipynb",
     [("(('Herramientas', 'YASMA_REF = '),", "(('Configuración', 'ENV = dict(os.environ)'),"),
      ("                            ('Configuración', 'ENV = dict(os.environ)')):",
       "                            ('Herramientas', 'YASMA_REF = ')):")]),
    ("cola: §8 sin Preámbulo sigue de largo", "notebooks/20_alinear.ipynb",
     [("if not all(n in globals() for n in ('CLON', 'DRIVE')):", "if False:")]),
    # de_quien: un SIN_AL alto puede ser el pipeline o el huesped. rhirr_duplicado
    # dio 99.9%, y lo que lo decide son los miRNAs de planta en los reads.
    ("align: verificar no corre de_quien con SIN_AL alto", "scripts/align.sh",
     [("exit !(s + 0 > 50) }' && diag", "exit !(s + 0 > 100) }' && diag")]),
    ("align: verificar corre de_quien una vez por libreria", "scripts/align.sh",
     [('    echo "--- ${d##*/}: más de la mitad', '    "$DE_QUIEN" "$d" "${diag[$d]}"; echo "--- ${d##*/}: más de la mitad')]),
    ("align: verificar no le pasa el indice a de_quien", "scripts/align.sh",
     [('      && ind=(--indice "$pre_d" --cores "$CORES")', '      && ind=()')]),
    ("align: verificar le pasa un indice a medias", "scripts/align.sh",
     [('[[ -n "${acc_d:-}" && "$(indice_estado "$pre_d")" == completo ]]', '[[ -n "${acc_d:-}" ]]')]),
    ("de_quien: el recorte ganador es el maximo y no el mas chico", "scripts/de_quien.py",
     [("if v >= tope - max(2.0, 0.05 * tope))", "if v >= tope)")]),
    ("de_quien: bowtie no decide, manda la firma de extremos", "scripts/de_quien.py",
     [("        return None\n    aleat =", "    aleat =")]),
    ("de_quien: la firma de extremos ignora el umbral", "scripts/de_quien.py",
     [("if d is not None and d < DOMINANTE_MAX]", "if d is not None and d < 1.01]")]),
    ("de_quien: bowtie sin recortar", "scripts/de_quien.py",
     [('"--trim5", str(t5), "--trim3", str(t3), ', '')]),
    # Kits 4N: data/extremos.tsv, el corte en trim.sh y los guardias.
    ("de_quien: la prueba por corrida es la agregada", "scripts/de_quien.py",
     [("por_run[run][(t5, t3)] = 100 * cuenta[run] / n", "por_run[run][(t5, t3)] = res[(t5, t3)]")]),
    ("de_quien: nunca una fila de proyecto", "scripts/de_quien.py",
     [("if todas and todas <= set(medidas):", "if False:")]),
    ("de_quien: no borra las filas viejas del BioProject", "scripts/de_quien.py",
     [("borrar.add((org, proy))", "pass")]),
    ("de_quien: una corrida con pocas lecturas decide igual", "scripts/de_quien.py",
     [("return {run: (None if n_run.get(run, 0) < MIN_LECTURAS_RUN", "return {run: (None if False")]),
    ("extremos: la fila del proyecto le gana a la de la corrida", "scripts/extremos.py",
     [('        if f["run"] == run:\n            return', '        if f["run"] == run and False:\n            return')]),
    ("extremos: nada queda desactualizado", "scripts/extremos.py",
     [("        if ap != req:", "        if False:")]),
    ("extremos: acepta cualquier corte", "scripts/extremos.py",
     [("    if not 0 <= n <= MAX_CORTE:", "    if False:")]),
    ("trim 4N: lo recortado sin cortar no se rehace", "scripts/trim.sh",
     [('[[ "$ya" == *" $run "* && "$viejas" != *" $run "* ]] && continue   # idempotente',
       '[[ "$ya" == *" $run "* ]] && continue   # idempotente')]),
    ("trim 4N: la ventana en la primera pasada", "scripts/trim.sh",
     [('-a "$sec" -j "$CORES" -O 4 --max-n 0 --trimmed-only \\',
       '-a "$sec" -j "$CORES" -O 4 --max-n 0 --trimmed-only --minimum-length 15 --maximum-length 50 \\')]),
    ("trim 4N: lo que entra sale de la segunda pasada", "scripts/trim.sh",
     [("        if fase != 'extremos':\n            stats[cur]['in']", "        if True:\n            stats[cur]['in']")]),
    ("trim 4N: el ledger no anota el corte", "scripts/trim.sh",
     [("                s.get('extremos', '-')]", "                '-']")]),
    ("trim 4N: tanda solo 4N sin vaciar trimmed_libraries", "scripts/trim.sh",
     [('        : > "$log"\n        sin_registradas "$dir"', '        : > "$log"')]),
    ("trim 4N: verificar compara contra la retencion sin cortar", "scripts/trim.sh",
     [('      elif [[ "$ext" != "-" ]]; then', '      elif false; then')]),
    ("trim 4N: verificar no ve lo desactualizado", "scripts/trim.sh",
     [('      if [[ -n "${pide[$run]:-}" ]]; then', '      if false; then')]),
    ("trim 4N: estado cuenta lo desactualizado como hecho", "scripts/trim.sh",
     [('      if [[ "$ya" == *" $run "* && "$viejas" != *" $run "* ]]; then\n        n_ok',
       '      if [[ "$ya" == *" $run "* ]]; then\n        n_ok')]),
    ("trim 4N: una PRE-TRIMMED con corte pasa", "scripts/trim.sh",
     [('        pre_cortada+=("$org $proy $run")', '        :')]),
    ("align 4N: alinea un recorte desactualizado", "scripts/align.sh",
     [('    if [[ -n "$desact" ]]; then', '    if false; then')]),
    ("align 4N: prueba no registra", "scripts/align.sh",
     [('    --registrar "$EXTREMOS_TSV" --manifest "$MANIFEST"', '    --manifest "$MANIFEST"')]),
    ("cola 4N: no empuja extremos.tsv", "scripts/cola.py",
     [("'data/adaptadores.tsv', 'data/extremos.tsv')", "'data/adaptadores.tsv')")]),
    ("§6 4N: no empuja extremos.tsv", "notebooks/20_alinear.ipynb",
     [("           'data/extremos.tsv'],", "           ],")]),
    # Réplica primario -> duplicado (matriz.py replica, §4b de 30_matriz) y el
    # arreglo del etiquetado que comparte.
    ("replica: el solapamiento como intervalos cerrados", "scripts/matriz.py",
     [("if s < b and a < e]", "if s <= b and a <= e]")]),
    ("replica: en el lugar compara contra todo el duplicado", "scripts/matriz.py",
     [('ind = indice_maduros([(g["locus_id"], g["mayoritario"]) for g in sol], semilla)',
       'ind = indice_maduros([(g["locus_id"], g["mayoritario"]) for g in dup], semilla)')]),
    ("replica: no mira atrás del largo máximo", "scripts/matriz.py",
     [("i0 = bisect.bisect_left(inicios, a - maxlar)", "i0 = bisect.bisect_left(inicios, a)")]),
    ("replica: acepta el duplicado primero", "scripts/matriz.py",
     [("        if roles != {rol}:", "        if False:")]),
    ("replica: compara coordenadas de ensamblados distintos", "scripts/matriz.py",
     [('        if acc["primario"] != acc["duplicado"]:', '        if False:')]),
    ("etiquetar: el índice deja las referencias en U", "scripts/matriz.py",
     [("    for nombre, seq in maduros:\n        seq = adn(seq)\n", "    for nombre, seq in maduros:\n")]),
    ("etiquetar: vuelve a ganar el más parecido aunque no califique", "scripts/matriz.py",
     [("k = (not pasa, mm, abs(dlen), nombre)", "k = (mm, abs(dlen), nombre)")]),
    ("§4b: no sube la réplica a Drive", "notebooks/30_matriz.ipynb",
     [("shutil.copy2(_out, FEAT_DRIVE / _o / 'primario.replica.tsv')", "pass")]),
    # Origen: rRNA y organelos, y el log_rpm sin ellos (matriz.py origen, §2b).
    ("origen: no reconoce ningún organelo", "scripts/matriz.py",
     [("return {n for n, d in cab.items() if any(o in d.lower() for o in ORGANELO)}", "return set()")]),
    ("origen: el rRNA le gana al organelo", "scripts/matriz.py",
     [('f["origen"] = "organelo" if chrom in de_organelo else ("rrna" if i in rrna else "nuclear")',
       'f["origen"] = "rrna" if i in rrna else ("organelo" if chrom in de_organelo else "nuclear")')]),
    ("origen: busca el rRNA en una sola hebra", "scripts/matriz.py",
     [("        for q in (s, revcomp(s)):\n            for j in range(len(q) - k + 1):",
       "        for q in (s,):\n            for j in range(len(q) - k + 1):")]),
    ("origen: los k-mers cruzan de un registro de la base al siguiente", "scripts/matriz.py",
     [("                    recorrer(partes)\n                    partes = []", "                    pass")]),
    ("origen: el log_rpm no descuenta nada", "scripts/matriz.py",
     [('f["log_rpm"] = round(math.log10(int(f["reads_yasma"]) / (n - e) * 1e6 + 1), 6)',
       'f["log_rpm"] = round(math.log10(int(f["reads_yasma"]) / n * 1e6 + 1), 6)')]),
    ("origen: el denominador sale del log_rpm ya corregido", "scripts/matriz.py",
     [('rpm = 10 ** float(f["log_rpm_yasma"]) - 1', 'rpm = 10 ** float(f["log_rpm"]) - 1')]),
    ("origen: acepta un genoma que no es el del alineamiento", "scripts/matriz.py",
     [('    if faltan:\n        raise SystemExit(f"el genoma {a.genoma} no tiene {len(faltan)} secuencias de la matriz "',
       '    if False:\n        raise SystemExit(f"el genoma {a.genoma} no tiene {len(faltan)} secuencias de la matriz "')]),
    ("exportar: acepta una matriz sin origen", "scripts/matriz.py",
     [('["org", "rol", "locus_id", "y", "origen"] + FEATURES', '["org", "rol", "locus_id", "y"] + FEATURES')]),
    ("obtener_rrna: no verifica el .tar.gz", "scripts/matriz.py",
     [("    if _sha256(tar) != sha_tar:", "    if False:")]),
    ("obtener_rrna: le cree a la copia de Drive", "scripts/matriz.py",
     [("        if _sha256(local) == sha_fasta:\n            return local", "        if True:\n            return local")]),
    ("§2b: no sube la matriz con origen a Drive", "notebooks/30_matriz.ipynb",
     [("shutil.copy2(_loc, _m)", "pass")]),
    ("§2b: rehace las que ya tienen origen", "notebooks/30_matriz.ipynb",
     [("if 'origen' in _cab and not FORZAR_ORIGEN:", "if False:")]),
    # matriz: el duplicado es la validacion independiente; si entra al
    # entrenamiento deja de serlo y nada lo delata.
    ("matriz: el duplicado entra al entrenamiento", "scripts/matriz.py",
     [('            if rol != "primario":', '            if False:')]),
    ("matriz: la aplicacion entra al entrenamiento", "scripts/matriz.py",
     [('            if sm.get(org) != "entrenamiento":', '            if False:')]),
    ("matriz: el etiquetado ignora la holgura de 3'", "scripts/matriz.py",
     [("y=int(mm <= max_mm and abs(dlen) <= holgura)", "y=int(mm <= max_mm)")]),
    ("matriz: el etiquetado ignora los mismatches", "scripts/matriz.py",
     [("y=int(mm <= max_mm and abs(dlen) <= holgura)", "y=int(abs(dlen) <= holgura)")]),
    ("matriz: el 5' de la hebra - es el inicio", "scripts/matriz.py",
     [('self.pos5[hebra][ini if hebra == "+" else fin - 1] += 1', 'self.pos5[hebra][ini] += 1')]),
    ("matriz: la ventana en - no corre el offset", "scripts/matriz.py",
     [("seq, off = revcomp(seq), w_fin - fin", "seq, off = revcomp(seq), off")]),
    ("matriz: el multimapeo no cuenta los R", "scripts/matriz.py",
     [('(loc.xy["P"] + loc.xy["R"]) / colocados', 'loc.xy["P"] / colocados')]),
    ("matriz: sin mayoritario el pliegue da 0 y no NaN", "scripts/matriz.py",
     [('    nan = float("nan")', '    nan = 0.0')]),
    ("matriz: exportar acepta features NaN", "scripts/matriz.py",
     [('            malas = [c for c in FEATURES if', '            malas = [] and [c for c in FEATURES if')]),
    ("matriz: una cabecera de loci.txt distinta pasa", "scripts/matriz.py",
     [("        if r.fieldnames != CABECERA_LOCI:", "        if False:")]),
    ("matriz: tradeoff con sus defaults y no la ventana del proyecto", "scripts/matriz.py",
     [('"-o", str(d), *TRADEOFF]', '"-o", str(d)]')]),
    ("matriz: anotar no se para adentro de -o", "scripts/matriz.py",
     [("p = subprocess.Popen(cmd, cwd=d)", "p = subprocess.Popen(cmd)")]),
    ("align: fasta construye el indice", "scripts/align.sh",
     [('  preparar_genoma "$org"\n}', '  construir_indice "$(preparar_genoma "$org")"\n}')]),
    ("de_quien: ignora el umbral de planta", "scripts/de_quien.py",
     [("    if suma_pct >= UMBRAL_PCT:", "    if False:")]),
    ("de_quien: una planta sale como huesped", "scripts/de_quien.py",
     [('    if reino == "Plantae":', '    if False:')]),
    ("de_quien: muestrea solo la primera libreria", "scripts/de_quien.py",
     [("    for run, p in rutas:", "    for run, p in rutas[:1]:")]),
    ("de_quien: compara la secuencia entera y no el prefijo 5'", "scripts/de_quien.py",
     [("if q.startswith(s))", "if q == s)")]),
    ("de_quien: el tope de lecturas es global", "scripts/de_quien.py",
     [("        c = collections.Counter()\n", "        c = total\n")]),
    ("notebooks: la celda de montaje puede derivar", "scripts/validate_notebooks.py",
     [(', ("montaje", "drive.mount(")', '')]),
    ("notebooks: la celda de clon puede derivar", "scripts/validate_notebooks.py",
     [('    if len(vistas) > 1:', '    if False:')]),
    # §1 de 20_alinear: un proyecto que no entra en disco tiene que saberse en
    # un segundo, no a las seis horas.
    ("alinear: un proyecto que no entra en disco se da por bueno",
     "notebooks/20_alinear.ipynb",
     [('    cabe_disco = pico + MARGEN_DISCO < libre', '    cabe_disco = True')]),
    # unique_d son 8 B por base del genoma y se arma antes del primer read: un
    # proyecto chico contra un genoma grande entra en disco y muere por memoria
    # a las horas. Asi murio gadmo_duplicado, con `Killed` y sin traceback.
    ("alinear: la RAM deja de decidir", "notebooks/20_alinear.ipynb",
     [('    cabe_ram = True if (ram is None or nb_ == 0) else (pide + MARGEN_RAM < ram)',
       '    cabe_ram = True')]),
    # Un genoma que no se pudo medir mandado a la maquina local cuesta tanto
    # como uno que no entra dado por bueno.
    ("alinear: sin genoma medible declara que no entra",
     "notebooks/20_alinear.ipynb",
     [('True if (ram is None or nb_ == 0) else', 'False if (ram is None or nb_ == 0) else')]),
    # El cronograma salia de UN punto contra un genoma de 39 Mb, y galga es
    # 1.05 Gb. Si el s/M escala con el genoma, ~98 h es un numero equivocado.
    ("alinear: el ajuste medido se ignora y vuelve la constante",
     "notebooks/20_alinear.ipynb",
     [('    if AJUSTE is None:', '    if True:')]),
    ("alinear: no avisa cuando el ajustado se va del plano",
     "notebooks/20_alinear.ipynb",
     [('    if abs(horas_tot - horas_plano) > 0.25 * horas_plano:',
       '    if False:')]),
    # §1b: la prueba barata es el punto que mas reduce la incertidumbre POR
    # HORA, no el mas barato ni el mas grande.
    ("alinear1b: propone el mas barato en vez del mas informativo",
     "notebooks/20_alinear.ipynb",
     [('    _cand.append((salto / horas, clave, n, kept / 1e6, mb, horas, salto))',
       '    _cand.append((1 / horas, clave, n, kept / 1e6, mb, horas, salto))')]),
    ("alinear1b: propone uno que no entra en esta VM",
     "notebooks/20_alinear.ipynb",
     [('for clave in ENTRAN:', 'for clave in ENTRAN + NO_ENTRAN:')]),
    ("alinear: mide los reads crudos y no lo que sobrevive al recorte",
     "notebooks/20_alinear.ipynb",
     [("proy[k][1] += int(r['read_count']) * _r / 100",
       "proy[k][1] += int(r['read_count'])")]),
    ("alinear: la retencion vuelve a ser por proyecto", "notebooks/20_alinear.ipynb",
     [("_r = _ret.get((r['org'], r['bioproject'], r['run']),",
       "_r = _ret.get((r['org'], r['bioproject'], '-'),")]),
    # B_BAM estuvo en 45 sin haberse medido nunca: el pico de BAM salia 3x. Un
    # numero inventado en una constante no falla ruidosamente, solo manda
    # proyectos que entran a la maquina local.
    # Se perdieron 31 min re-alineando un proyecto que ya estaba en Drive: la
    # VM es efimera, asi que "que falta" no se puede leer del disco local.
    ("alinear: no mira si el proyecto ya esta en Drive",
     "notebooks/20_alinear.ipynb",
     [("hecho = (DRIVE / '10_bam' / org / f'{rol}.bam').exists()",
       "hecho = False")]),
    ("alinear: SIGUIENTE puede caer en uno que no entra",
     "notebooks/20_alinear.ipynb",
     [('    elif cabe_disco and cabe_ram:', '    elif True:')]),
    # §3b/§3c: el paso siguiente a que el recorte corte. Transcribir seis
    # accessions a mano desde una tabla formateada es donde se cuela el error.
    ("celda3b: MALAS deja de salir de la tabla", "notebooks/20_alinear.ipynb",
     [("        MALAS.append(_c[2])", "        pass")]),
    ("celda3b: una DESVIADA deja de contar", "notebooks/20_alinear.ipynb",
     [("if len(_c) > 3 and ('VACIA' in _ln or 'DESVIADA' in _ln):",
       "if len(_c) > 3 and ('VACIA' in _ln):")]),
    ("celda3b: lee mal la columna y agarra el bioproject",
     "notebooks/20_alinear.ipynb",
     [("        MALAS.append(_c[2])", "        MALAS.append(_c[1])")]),
    ("celda3b: sigue aunque no haya podido leer la tabla",
     "notebooks/20_alinear.ipynb",
     [("    assert MALAS, ('verificar falló pero no pude leer qué corridas",
       "    assert True, ('verificar falló pero no pude leer qué corridas")]),
    ("celda3c: rehace sin haber corregido la tabla", "notebooks/20_alinear.ipynb",
     [("if FILAS:", "if True:")]),
    ("alinear: B_BAM vuelve a la estimacion sin medir",
     "notebooks/20_alinear.ipynb",
     [('B_BAM  = 16', 'B_BAM    = 45')]),
    # §1 del notebook. Estuvo mal tres veces, asi que se muta igual que el
    # codigo de scripts/.
    ("celda1: vuelve a reusar la copia siempre",
     "notebooks/10_descarga_runs.ipynb",
     [('if any(visto):', 'if False:')]),
    ("celda1: no chequea las exclusiones",
     "notebooks/10_descarga_runs.ipynb",
     [('mal = [r for r in _excluidas() if r in corridas]', 'mal = []')]),
    ("celda1: no chequea los proyectos de la spec",
     "notebooks/10_descarga_runs.ipynb",
     [('faltan = sorted(_proyectos_spec() - proy_man)', 'faltan = []')]),
    ("celda1: pisa la copia de Drive aunque la ENA falle",
     "notebooks/10_descarga_runs.ipynb",
     [("raise RuntimeError('fetch_runs.sh manifest fallo; no piso la copia de Drive')",
       'pass')]),
    ("perfil --tsv: emite el prefijo en vez de la secuencia completa",
     "scripts/fetch_runs.sh",
     [('else if (fam in SEC)       sec = SEC[fam]', 'else                       sec = fam')]),
    ("perfil --tsv: una ya recortada deja de ir PRE-TRIMMED",
     "scripts/fetch_runs.sh",
     [('sec = "PRE-TRIMMED"; ret = "100"', 'ret = "100"')]),
    ("perfil: reporta familia sobre un punado de reads", "scripts/fetch_runs.sh",
     [('hay_ad = (con >= 0.2 * total)', 'hay_ad = (con > 0)')]),
    ("perfil: la retencion vuelve a ser el adapt_pct", "scripts/fetch_runs.sh",
     [('100*dentro/total > "/dev/stderr"', '100*con/total > "/dev/stderr"')]),
    ("perfil: la PRE-TRIMMED retiene 0 en vez de 100", "scripts/fetch_runs.sh",
     [('sec = "PRE-TRIMMED"; ret = "100"', 'sec = "PRE-TRIMMED"')]),
    ("perfil: deja de avisar que el inserto modal esta fuera", "scripts/fetch_runs.sh",
     [('if (modal + 0 < vmin || modal + 0 > vmax) {', 'if (0) {')]),
    ("celda4: lee el working tree en vez de git",
     "notebooks/10_descarga_runs.ipynb",
     [("'git', '-C', str(CLON), 'show', f'HEAD:{ruta_rel}'",
       "'cat', str(CLON / ruta_rel)")]),
    ("celda4: deja de pedir las filas del manifiesto",
     "notebooks/10_descarga_runs.ipynb",
     [('man_faltan = [l for l in man_uso[1:] if l not in man_git[1:]]',
       'man_faltan = []')]),
    ("celda4: ofrece filas del ledger que no estan en el manifiesto",
     "notebooks/10_descarga_runs.ipynb",
     # Es el caso de SRR23277331: excluida del manifiesto, pero su md5 sigue en
     # el ledger de Drive. Empujarla desharia la exclusion sin que nadie lo vea.
     # OJO: en un .ipynb el codigo va JSON-escapado, asi que un \t del codigo
     # Python aparece como \\t en el fichero. mutar.py muta el texto crudo.
     [(r"led_bueno = [l for l in lineas[1:] if l.split('\\t')[1] in en_manifiesto]",
       r"led_bueno = list(lineas[1:])")]),
    ("celda4: el guardia de excluidas deja de cortar",
     "notebooks/10_descarga_runs.ipynb",
     [('_mal = [r for r in _excl if r in en_manifiesto]', '_mal = []')]),
    # Las rutas locales: tres scripts tenian tres respuestas distintas.
    ("rutas: fetch_runs vuelve a su ruta propia", "scripts/fetch_runs.sh",
     [('CACHE="${SRA_CACHE:-$(ruta_local sra)}"', 'CACHE="/home/dev/sra_cache"')]),
    ("rutas: trim.sh vuelve a su ruta propia", "scripts/trim.sh",
     [('SRA_DEST="${SRA_DEST:-$(ruta_local sra)}"',
       'SRA_DEST="$HOME/tesis_data/80_sra"')]),
    ("rutas: ruta_local ignora LOCAL_ROOT", "scripts/_drive_lib.sh",
     [('raiz="${LOCAL_ROOT:-$(cd "${BASH_SOURCE[0]%/*}/.." && pwd)}"',
       'raiz="$(cd "${BASH_SOURCE[0]%/*}/.." && pwd)"')]),
    # purge borra la copia local, que para lo producido aca puede ser la unica.
    ("purge: borra sin confirmar contra Drive", "scripts/drive_pull.sh",
     [('    sra|genomas) ;;   # Drive es la fuente; nada que confirmar',
       '    sra|genomas|bam|yasma|qc|features|modelos|figuras) ;;')]),
    ("purge: deja de exigir un ORG", "scripts/drive_pull.sh",
     [('[[ -n "$ORG" ]] || { echo "purge necesita un ORG explícito" >&2; exit 2; }',
       ':')]),
    ("drive_check: deja de mirar el scope", "scripts/drive_check.sh",
     [('  drive.file)', '  drive.file_NUNCA)')]),
    ("drive_check: deja de mirar root_folder_id", "scripts/drive_check.sh",
     [('elif [[ -n "$DRIVE_ROOT" ]]; then', 'elif false; then')]),
    ("drive_check: una raiz vacia pasa desapercibida", "scripts/drive_check.sh",
     [('if [[ "$n" -eq 0 ]]; then', 'if false; then')]),
    # `Error 401: invalid_client` muere en el navegador y no vuelve a rclone,
    # que igual ofrece guardar el remoto. Queda uno sin token.
    ("drive_check: un client_id malformado pasa", "scripts/drive_check.sh",
     [("      'propio' if c.endswith('.apps.googleusercontent.com') else 'malo')",
       "      'propio')")]),
    ("drive_check: un remoto sin autorizar pasa", "scripts/drive_check.sh",
     [('if [[ "${tok_len:-0}" -eq 0 ]]; then', 'if false; then')]),
    # DRIVE_ROOT='' es una config valida; `:-` la pisaria con el default.
    ("DRIVE_ROOT vacio se pisa con el default", "scripts/drive_pull.sh",
     [('DRIVE_ROOT="${DRIVE_ROOT-tesis}"', 'DRIVE_ROOT="${DRIVE_ROOT:-tesis}"')]),
    ("push: vuelve a --size-only", "scripts/drive_push.sh",
     [('--checksum --progress --transfers 4 --drive-chunk-size 64M',
       '--size-only --progress --transfers 4 --drive-chunk-size 64M')]),
    ("cepas: vuelve a una sola pagina de 20", "scripts/fetch_genomes.sh",
     [('page_size=100${tok:+&page_token=$tok}', 'page_size=20')]),
    ("cepas: la cepa solo del campo organism", "scripts/fetch_genomes.sh",
     [('def bioattr', 'def _bioattr_sin_usar')]),
    # --- parche de memoria de tradeoff ---
    # El parche no puede cambiar la salida: cada mutacion de abajo la cambia
    # (o vuelve a dejar pasar un tradeoff.py que no corresponde).
    ("disperso: los largos salen ordenados y no por primera aparicion",
     "scripts/tradeoff_disperso.py",
     [('for j in np.argsort(self._p[i0:i1], kind="stable").tolist():',
       'for j in range(i1 - i0):')]),
    ("disperso: la fusion se queda con la ultima aparicion",
     "scripts/tradeoff_disperso.py",
     [('[np.add, np.minimum])', '[np.add, np.maximum])')]),
    ("disperso: la rebanada pierde la ultima posicion", "scripts/tradeoff_disperso.py",
     [('lo, hi = r.start * self.paso, (r.start + n) * self.paso',
       'lo, hi = r.start * self.paso, (r.start + n - 1) * self.paso')]),
    ("disperso: la cobertura sin el rpb", "scripts/tradeoff_disperso.py",
     [("            coverage = np.multiply(coverage, rpbs)\n",
       "            coverage = coverage.astype('uint32')\n")]),
    ("disperso: la cobertura con la media y no la mediana", "scripts/tradeoff_disperso.py",
     [("            coverage = np.median(coverage, axis=(2))\n",
       "            coverage = np.mean(coverage, axis=(2))\n")]),
    ("disperso: el bloque denso ignora la fila", "scripts/tradeoff_disperso.py",
     [('denso.reshape(-1)[fila * self.paso + resto[e0:e1]]',
       'denso.reshape(-1)[resto[e0:e1]]')]),
    ("disperso: la fusion de conteos no suma", "scripts/tradeoff_disperso.py",
     [('            k, (n,) = _fusionar(k, [n], [np.add])',
       '            k, (n,) = _fusionar(k, [n], [np.maximum])')]),
    ("disperso: un indice negativo no da la vuelta", "scripts/tradeoff_disperso.py",
     [('    return p + n if p < 0 else p', '    return p')]),
    ("disperso: el cromosoma anterior no se compacta", "scripts/tradeoff_disperso.py",
     [('        prev._compactar()', '        pass')]),
    ("disperso: los largos salen como enteros de numpy", "scripts/tradeoff_disperso.py",
     [('largos = (self._k[i0:i1] & ((1 << _BITS_LARGO) - 1)).tolist()',
       'largos = list(self._k[i0:i1] & ((1 << _BITS_LARGO) - 1))')]),
    ("parche: aplica aunque una linea se repita", "scripts/tradeoff_parche.py",
     [('        if n != 1:', '        if n < 1:')]),
    ("parche: no mira si el modulo esta al dia", "scripts/tradeoff_parche.py",
     [('        if mod.read_text() != FUENTE_MODULO.read_text():', '        if False:')]),
    ("parche: se olvida de un reemplazo", "scripts/tradeoff_parche.py",
     [('    ("cov_d[chrom] = coverage",\n'
       '     "cov_d[chrom] = None  # " + MARCA + ": no se lee nunca y son 4 B por base"),\n', '')]),
    ("control: log.txt se compara entero aunque cambie la hora", "scripts/tradeoff_control.py",
     [('VOLATILES = ("Start time", "elapsed", "Run completed")', 'VOLATILES = ()')]),
    ("control: un fichero de una sola corrida pasa", "scripts/tradeoff_control.py",
     [('return iguales, distintos, sorted(fa ^ fb)', 'return iguales, distintos, []')]),
    ("matriz: anota sin el parche de memoria", "scripts/matriz.py",
     [('    if r.returncode != 0:\n        raise SystemExit("falta el parche',
       '    if False:\n        raise SystemExit("falta el parche')]),
    ("matriz: un -9 se informa como un error cualquiera", "scripts/matriz.py",
     [('    if rc in (-9, 137):', '    if False:')]),
    ('control: el recorte del BAM ignora el tope', 'scripts/tradeoff_control.py',
     [('            if n >= max_reads:\n                break', '            if False:\n                break')]),
    ('control: no avisa que sigue vivo', 'scripts/tradeoff_control.py',
     [('        if time.time() - ultimo >= cada:', '        if False:')]),
    ('§1b: vuelve a retener la salida hasta el final', 'notebooks/30_matriz.ipynb',
     [('stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)', 'capture_output=True, text=True)')]),
    ('excel: los números quedan como texto', 'scripts/matriz.py',
     [('    if col in _TEXTO:\n        return v\n', '    if True:\n        return v\n')]),
    # openpyxl ya escribe un float NaN como celda vacia, asi que la regresion
    # real es que el texto "nan" del TSV llegue a la hoja como texto.
    ("excel: un NaN queda como texto 'nan'", 'scripts/matriz.py',
     [('v.strip().lower() == "nan":\n        return None', 'v.strip().lower() == "nan":\n        return v')]),
    ('excel: el diccionario pierde las fracciones por largo', 'scripts/matriz.py',
     [('    + [("feature", f"frac_{b}", f"Fracción de reads de {_LARGOS.get(b, b)} nt.") for b, _, _ in BINS]', '    + []')]),
    ('excel: el resumen cuenta sobre la columna equivocada', 'scripts/matriz.py',
     [('        loci = f"=COUNTA(\'{hoja}\'!C:C)-1"', '        loci = f"=COUNTA(\'{hoja}\'!B:B)-1"')]),
    # --- núcleos en la calibración, índice en paralelo, prueba 4N sobre muestra ---
    ('reparto: la recta mezcla filas de todos los núcleos', 'scripts/reparto.py',
     [('    for g, s, n in filas:\n        grupos[n].append((g, s))', '    for g, s, n in filas:\n        grupos[objetivo].append((g, s))')]),
    ('reparto: sin filas propias usa las de MÁS núcleos', 'scripts/reparto.py',
     [('    abajo = [n for n in sorted(grupos, reverse=True) if n < objetivo and ajustable(n)]', '    abajo = []')]),
    ('reparto: una fila sin el dato no cuenta como 2', 'scripts/reparto.py',
     [('        return NUCLEOS_REF\n    return n if n > 0', '        return 0\n    return n if n > 0')]),
    ('cola: la fila de calibración no guarda los núcleos', 'scripts/cola.py',
     [('        en_reloj, str(nuc)]))', "        en_reloj, '?']))")]),
    ("cola: las filas viejas se reescriben con '?'", 'scripts/cola.py',
     [("                fila['nucleos'] = str(reparto.nucleos_de(r.get('nucleos')))\n", '')]),
    ('cola: no dice con qué filas de calibración estima', 'scripts/cola.py',
     [("        print('   ' + reparto.aviso_nucleos(usados, nuc))", '        pass')]),
    ('§1: la recta usa las filas de todos los núcleos', 'notebooks/20_alinear.ipynb',
     [('_pts, NUCLEOS_CALIB = reparto.elegir_nucleos(_pts, NUCLEOS)', '_pts, NUCLEOS_CALIB = [(g, s) for g, s, _ in _pts], NUCLEOS')]),
    ('cola: el índice vuelve a construirse antes del recorte', 'scripts/cola.py',
     [('    try:\n        rc_trim, _ = correr(clon, dict(env, PRESUPUESTO_GB', '    gen.wait()\n    try:\n        rc_trim, _ = correr(clon, dict(env, PRESUPUESTO_GB')]),
    ('cola: un genoma que falla no frena el alineamiento', 'scripts/cola.py',
     [("    if rc_gen != 0:\n        return False, 'el genoma no se pudo preparar", "    if False:\n        return False, 'el genoma no se pudo preparar")]),
    ('cola: la salida del genoma no se muestra', 'scripts/cola.py',
     [("        print(log_gen.read_text(errors='replace').rstrip())", '        pass')]),
    ('muestra: cutadapt sin --trimmed-only', 'scripts/trim.sh',
     [('--max-n 0 --trimmed-only -o "$dir/$fich"', '--max-n 0 -o "$dir/$fich"')]),
    ('muestra: el adaptador por proyecto y no por corrida', 'scripts/trim.sh',
     [('    sec=$(secuencia_de "$org" "$proy" "$run")\n    if [[ -z "$sec" || "$sec" == "-" ]]; then', '    sec=$(secuencia_de "$org" "$proy")\n    if [[ -z "$sec" || "$sec" == "-" ]]; then')]),
    ('muestra: una PRE-TRIMMED pasa por cutadapt', 'scripts/trim.sh',
     [('    if [[ "$sec" == "PRE-TRIMMED" ]]; then\n      gzip -f "$raw"', '    if false; then\n      gzip -f "$raw"')]),
    ('muestra: solo la primera corrida', 'scripts/trim.sh',
     [('  done < <(corridas "$org" "$rol")\n  [[ $hechas -gt 0 ]]', '  done < <(corridas "$org" "$rol" | head -1)\n  [[ $hechas -gt 0 ]]')]),
    ('prueba: de_quien sin el índice', 'scripts/align.sh',
     [('"$DE_QUIEN" "$dir" "$org" --indice "$pre" --cores', '"$DE_QUIEN" "$dir" "$org" --cores')]),
    ('prueba: no construye el índice', 'scripts/align.sh',
     [('  cmd_genoma "$org"\n  IFS=', '  :\n  IFS=')]),
    ('§5c: manda a Ejecutar anteriores', 'notebooks/20_alinear.ipynb',
     [('NO uses \\"Ejecutar anteriores\\": correría §1-§5', 'usá Ejecutar anteriores: correría §1-§5')]),
]


def correr(mut_dir):
    r = subprocess.run(['./tests/run_all.sh'], cwd=mut_dir,
                       capture_output=True, text=True)
    for ln in r.stdout.splitlines():
        if 'chequeos:' in ln:
            # 'N bancos, M chequeos: X ok, Y fallas' -> Y
            return int(ln.rsplit(' ok, ', 1)[1].split()[0]), ln
    return None, '(run_all.sh no imprimio resumen)'


def main():
    filtro = sys.argv[1] if len(sys.argv) > 1 else ''
    base = tempfile.mkdtemp(prefix='mutar.')
    try:
        # El repo ENTERO (sin .git), no solo tests/ y notebooks/. Antes faltaba
        # data/, y los bancos que la leen (reparto, celda_alinear) fallaban en
        # la copia SIEMPRE: 20 chequeos rojos de piso, asi que cualquier
        # mutacion salia "detectada" aunque ningun banco la viera. Las 130 [OK]
        # de entonces no probaban nada.
        shutil.rmtree(base)
        shutil.copytree(RAIZ, base, symlinks=True,
                        ignore=shutil.ignore_patterns('.git', '__pycache__'))
        huecos = viejas = 0
        elegidas = [m for m in MUTACIONES if filtro.lower() in m[0].lower()]
        if not elegidas:
            print(f"ninguna mutacion matchea '{filtro}'", file=sys.stderr)
            return 1

        # La linea de base: sin mutar, la copia tiene que dar CERO fallas. Si
        # no, un rojo no dice nada de la mutacion y el resultado es mentira.
        piso, linea = correr(pathlib.Path(base))
        if piso != 0:
            print(f"[ERROR ] la copia SIN mutar ya falla: {linea}", file=sys.stderr)
            print("         cualquier mutacion saldria 'detectada'. Arreglá eso primero.",
                  file=sys.stderr)
            return 2

        for nombre, fich, pares in elegidas:
            # Se restauran los dos arboles mutables antes de cada mutacion:
            # las de celda1 tocan notebooks/, no scripts/.
            for sub in ('scripts', 'notebooks'):
                shutil.rmtree(pathlib.Path(base) / sub, ignore_errors=True)
                shutil.copytree(RAIZ / sub, pathlib.Path(base) / sub)
            p = pathlib.Path(base) / fich
            texto = p.read_text()
            falta = next((v for v, _ in pares if v not in texto), None)
            if falta is not None:
                print(f"[VIEJA ] {nombre}")
                print(f"          el patron ya no esta en {fich}: {falta[:60]}")
                viejas += 1
                continue
            for viejo, nuevo in pares:
                texto = texto.replace(viejo, nuevo, 1)
            p.write_text(texto)

            # Comparar contra un numero, no buscar '0 fallas' como substring:
            # '20 fallas' lo contiene y la primera version de esto lo reporto
            # como hueco. Mismo error que el resto del proyecto viene cazando.
            fallas, linea = correr(pathlib.Path(base))
            if fallas is None:
                print(f"[ERROR ] {nombre}: {linea}")
                huecos += 1
            elif fallas == 0:
                print(f"[HUECO ] {nombre}  -> ningun banco se quejo")
                huecos += 1
            else:
                print(f"[OK    ] {nombre}  -> {fallas} chequeo(s) en rojo")

        print()
        print(f"{len(elegidas)} mutaciones: {len(elegidas) - huecos - viejas} "
              f"detectadas, {huecos} huecos, {viejas} patrones viejos")
        return 1 if (huecos or viejas) else 0
    finally:
        shutil.rmtree(base, ignore_errors=True)


if __name__ == '__main__':
    sys.exit(main())
