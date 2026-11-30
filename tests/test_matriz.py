#!/usr/bin/env python3
"""scripts/matriz.py: la matriz de features por locus.

Lo que protege, por orden de gravedad:

  1. Que el duplicado NUNCA entre al entrenamiento. Es la validación
     independiente: si entra, deja de serlo, y nada lo delata.
  2. Que el etiquetado sea el de docs/positivos.md: semilla 5' exacta, holgura en
     3', sin corrimiento del 5'. Un positivo falso en PU es peor que un no
     etiquetado.
  3. Que una feature mal calculada no pase en silencio: el 5' de un read en la
     hebra - es su último nt, la ventana del pliegue va en la hebra del RNA
     mayoritario, la fracción multimapeada cuenta P y R.
  4. Que una fila sin pliegue (NaN) no llegue a loo_cv.
  5. Que tradeoff se llame con la ventana del proyecto y parado adentro de -o.

La lógica se prueba con reads de mentira. pysam y ViennaRNA solo se usan en dos
adaptadores finos; si están instalados, se prueban contra un BAM de verdad.
"""
import contextlib
import io
import math
import os
import pathlib
import random
import stat
import sys
import tempfile

RAIZ = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RAIZ / "scripts"))
import matriz  # noqa: E402

FALLAS = 0


def chk(n, ok, extra=""):
    global FALLAS
    print(("  ok   " if ok else "  MAL  ") + n + (f"  [{extra}]" if not ok and extra else ""))
    if not ok:
        FALLAS += 1


def fila_loci(**k):
    base = dict(Locus="chr1:100-200", Name="locus_1", Length="100", Reads="0", RPM="10.0",
                UniqueReads="3", FracTop="1.0", Strand="+", MajorRNA="", MajorRNAReads="0",
                Complexity="0.03", Gap="5", skew="0.8", size_1n="(22,)", size_1n_depth="80",
                size_2n="(21, 22)", size_2n_depth="85", size_3n="(21, 22, 23)",
                size_3n_depth="90", sizecall="22")
    base.update({kk: str(v) for kk, v in k.items()})
    return base


def capturar(fn, *a, **k):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        try:
            r = fn(*a, **k)
            e = None
        except SystemExit as x:
            r, e = None, x
    return r, e, buf.getvalue()


MAY = "TGAGGTAGTAGGTTGTATAGTT"            # 22 nt, empieza con U
GENOMA = "".join(random.Random(3).choice("ACGT") for _ in range(400))
LARGOS = {"chr1": len(GENOMA)}


def genoma(chrom, ini, fin):
    return GENOMA[ini:fin]


print("== 1. features de los reads")
# 80 copias del mayoritario en + (110-132), 10 de 24 nt en + con otro 5' (P),
# 10 de 21 nt en - (R). 2 de 4 librerías.
reads = ([(MAY, "+", 110, 132, "L1", "U")] * 80
         + [("A" + "C" * 23, "+", 115, 139, "L2", "P")] * 10
         + [("G" * 21, "-", 150, 171, "L1", "R")] * 10)
plegados = []


def fold_falso(seq):
    plegados.append(seq)
    return ("(" * len(seq), -30.0)


filas = matriz.construir([fila_loci(Reads=100, MajorRNA=MAY.replace("T", "U"), FracTop=0.9)],
                         lambda c, i, f: iter(reads), 4, genoma, LARGOS, fold_falso, "gadmo", "primario")
f = filas[0]
chk("reads_bam = reads leídos (100)", f["reads_bam"] == 100, f["reads_bam"])
chk("y reads_yasma de loci.txt", f["reads_yasma"] == 100, f["reads_yasma"])
chk("locus_id lleva org y rol", f["locus_id"] == "gadmo_primario:locus_1", f["locus_id"])
chk("frac_22 = 0.8", math.isclose(f["frac_22"], 0.8), f["frac_22"])
chk("frac_24 = 0.1 y frac_21 = 0.1", math.isclose(f["frac_24"], 0.1) and math.isclose(f["frac_21"], 0.1))
chk("frac_5U = 0.8 (el mayoritario empieza con U)", math.isclose(f["frac_5U"], 0.8), f["frac_5U"])
chk("frac_5A = 0.1, frac_5G = 0.1", math.isclose(f["frac_5A"], 0.1) and math.isclose(f["frac_5G"], 0.1))
chk("precision_5p: 80 de 90 en la hebra dominante", math.isclose(f["precision_5p"], 80 / 90, rel_tol=1e-4),
    f["precision_5p"])
chk("frac_multimapeo cuenta P y R (20 de 100)", math.isclose(f["frac_multimapeo"], 0.2), f["frac_multimapeo"])
chk("frac_librerias = 2 de 4", math.isclose(f["frac_librerias"], 0.5), f["frac_librerias"])
chk("sesgo_hebra = |2·0.9-1| = 0.8", math.isclose(f["sesgo_hebra"], 0.8), f["sesgo_hebra"])
chk("largo, GC y 5'U del mayoritario",
    f["largo_mayoritario"] == 22 and f["mayoritario_5U"] == 1
    and math.isclose(f["gc_mayoritario"], (MAY.count("G") + MAY.count("C")) / 22, rel_tol=1e-4))
chk("log_reads = log10(101)", math.isclose(f["log_reads"], math.log10(101), rel_tol=1e-5))
chk("todas las FEATURES están", all(c in f for c in matriz.FEATURES),
    [c for c in matriz.FEATURES if c not in f])

print("== 2. el 5' de la hebra - es su último nt")
# 3 largos distintos que terminan en el mismo nt del genoma: en la hebra - el
# 5' es ese último nt, así que la precisión es 1.0. Mirando el inicio daría 1/3.
reads_m = [("T" * 22, "-", 200, 222, "L1", "U"), ("T" * 21, "-", 201, 222, "L1", "U"),
           ("T" * 23, "-", 199, 222, "L1", "U")] * 10
f = matriz.construir([fila_loci(Locus="chr1:190-230", Reads=30, MajorRNA="U" * 22, FracTop=0.0)],
                     lambda c, i, fn: iter(reads_m), 1, genoma, LARGOS, fold_falso, "gadmo", "primario")[0]
chk("precision_5p = 1.0", math.isclose(f["precision_5p"], 1.0), f["precision_5p"])

print("== 3. el pliegue va en la hebra del RNA mayoritario, centrado en él")
plegados.clear()
apareado = {}


def fold_marca(seq):
    # Apareado SOLO donde tiene que estar el mayoritario: 80 nt de flanco a la
    # izquierda en la hebra orientada. Si la ventana o el offset se corren, la
    # fracción apareada baja de 1.
    plegados.append(seq)
    est = "." * 80 + "(" * 22 + "." * (len(seq) - 102)
    return (est, -40.0)


# en +: el mayoritario en 150-172; la ventana es 70-252
r_mas = [(GENOMA[150:172], "+", 150, 172, "L1", "U")] * 5
f = matriz.construir([fila_loci(Locus="chr1:140-180", Reads=5, MajorRNA=GENOMA[150:172])],
                     lambda c, i, fn: iter(r_mas), 1, genoma, LARGOS, fold_marca, "gadmo", "primario")[0]
chk("en +: pliega la ventana ±80", plegados[-1] == GENOMA[70:252].replace("T", "U"), len(plegados[-1]))
chk("en +: el mayoritario cae apareado", math.isclose(f["frac_pareado_mayoritario"], 1.0),
    f["frac_pareado_mayoritario"])
chk("mfe y mfe_por_nt", f["mfe"] == -40.0 and math.isclose(f["mfe_por_nt"], -40 / 182, rel_tol=1e-3))
# en -: la molécula es el complemento reverso de 150-172
rc = matriz.revcomp(GENOMA[150:172])
r_menos = [(rc, "-", 150, 172, "L1", "U")] * 5
f = matriz.construir([fila_loci(Locus="chr1:140-180", Reads=5, MajorRNA=rc, FracTop=0.0)],
                     lambda c, i, fn: iter(r_menos), 1, genoma, LARGOS, fold_marca, "gadmo", "primario")[0]
chk("en -: pliega el complemento reverso de la ventana",
    plegados[-1] == matriz.revcomp(GENOMA[70:252]).replace("T", "U"))
chk("en -: el mayoritario cae apareado (offset desde el otro lado)",
    math.isclose(f["frac_pareado_mayoritario"], 1.0), f["frac_pareado_mayoritario"])
# en - y pegado al borde: la ventana queda asimetrica (0-132), y el offset del
# mayoritario en la hebra orientada es 132-52 = 80, no 30. Centrado en la
# ventana, los dos offsets dan igual y un error en el de - no se ve.
rc_b = matriz.revcomp(GENOMA[30:52])
r_menos_b = [(rc_b, "-", 30, 52, "L1", "U")] * 5
f = matriz.construir([fila_loci(Locus="chr1:20-60", Reads=5, MajorRNA=rc_b, FracTop=0.0)],
                     lambda c, i, fn: iter(r_menos_b), 1, genoma, LARGOS, fold_marca, "gadmo", "primario")[0]
chk("en - junto al borde: ventana recortada y en complemento reverso",
    plegados[-1] == matriz.revcomp(GENOMA[0:132]).replace("T", "U"))
chk("en - junto al borde: el offset se cuenta desde el final de la ventana",
    math.isclose(f["frac_pareado_mayoritario"], 1.0), f["frac_pareado_mayoritario"])
# en el borde del cromosoma la ventana se recorta, no revienta
r_borde = [(GENOMA[10:32], "+", 10, 32, "L1", "U")] * 5
f = matriz.construir([fila_loci(Locus="chr1:0-40", Reads=5, MajorRNA=GENOMA[10:32])],
                     lambda c, i, fn: iter(r_borde), 1, genoma, LARGOS, fold_falso, "gadmo", "primario")[0]
chk("en el borde: ventana recortada a 0", plegados[-1] == GENOMA[0:112].replace("T", "U"))

print("== 4. sin el mayoritario entre los reads, el pliegue es NaN")
f = matriz.construir([fila_loci(Reads=5, MajorRNA="A" * 22)],
                     lambda c, i, fn: iter(r_mas), 1, genoma, LARGOS, fold_falso, "gadmo", "primario")[0]
chk("mfe NaN", math.isnan(f["mfe"]), f["mfe"])

print("== 5. leer loci.txt de YASMA")
with tempfile.TemporaryDirectory() as d:
    d = pathlib.Path(d)
    (d / "tradeoff").mkdir()
    loci = d / "tradeoff" / "loci.txt"
    loci.write_text("\t".join(matriz.CABECERA_LOCI) + "\n"
                    + "\t".join(fila_loci(Reads=100, MajorRNA="UGA").values()) + "\n"
                    + "\t".join(fila_loci(Name="locus_2", Reads=0, MajorRNA="NA").values()) + "\n")
    chk("encuentra tradeoff/loci.txt", matriz.encontrar_loci(d) == loci)
    chk("saltea el locus sin reads", len(matriz.leer_loci(loci)) == 1)
    (d / "tradeoff_otro").mkdir()
    (d / "tradeoff_otro" / "loci.txt").write_text("x")
    _, e, _ = capturar(matriz.encontrar_loci, d)
    chk("con dos anotaciones no adivina", e is not None and "hay 2" in str(e.code), repr(e))
    otra = d / "malo.txt"
    otra.write_text("Locus\tName\tReads\nchr1:1-2\tl\t5\n")
    _, e, _ = capturar(matriz.leer_loci, otra)
    chk("una cabecera que no es la de v1.1.1 corta", e is not None and "v1.1.1" in str(e.code), repr(e))

print("== 6. anotar: tradeoff con la ventana del proyecto, parado adentro de -o")
with tempfile.TemporaryDirectory() as d:
    d = pathlib.Path(d)
    bam = d / "x.bam"
    bam.write_bytes(b"BAM")
    falso = d / "yasma"
    CAB_TXT = "\t".join(matriz.CABECERA_LOCI)
    FILA_TXT = "\t".join(fila_loci(Reads=100, MajorRNA="UGA").values())
    falso.write_text(f"""#!/usr/bin/env python3
import os, sys, pathlib
open({str(d / 'args')!r}, 'w').write(' '.join(sys.argv[1:]) + '\\n' + os.getcwd())
o = pathlib.Path(sys.argv[sys.argv.index('-o') + 1])
(o / 'tradeoff').mkdir(exist_ok=True)
filas = int(os.environ.get('FILAS', '1'))
cab = {CAB_TXT!r}
fila = {FILA_TXT!r}
(o / 'tradeoff' / 'loci.txt').write_text(cab + '\\n' + (fila + '\\n') * filas)
rc = int(os.environ.get('RC', '0'))
if rc < 0:
    import signal
    os.kill(os.getpid(), -rc)
sys.exit(rc)
""")
    falso.chmod(falso.stat().st_mode | stat.S_IEXEC)
    out = d / "anot"
    SI, NO = ["true"], ["false"]
    _, e, _ = capturar(matriz.anotar, bam, d / "anot0", str(falso), NO)
    chk("sin el parche de memoria no anota", e is not None and "tradeoff_parche.py" in str(e.code)
        and not (d / "args").exists(), repr(e))
    r, e, txt = capturar(matriz.anotar, bam, out, str(falso), SI)
    args, cwd = (d / "args").read_text().splitlines()
    chk("llama a tradeoff", args.startswith("tradeoff"), args)
    chk("con -a absoluto", f"-a {bam.resolve()}" in args, args)
    chk("con -o absoluto", f"-o {out.resolve()}" in args, args)
    chk("con la ventana 15-50 del proyecto", "--min_length 15 --max_length 50" in args, args)
    chk("y los filtros explícitos", "--min_abundance 50" in args and "--max_skew 0.9" in args, args)
    chk("parado adentro de -o", cwd == str(out.resolve()), cwd)
    chk("devuelve el loci.txt", r == out.resolve() / "tradeoff" / "loci.txt", r)
    chk("informa la memoria pico", "memoria pico de tradeoff:" in txt, txt[-300:])
    os.environ["RC"] = "2"
    _, e, _ = capturar(matriz.anotar, bam, d / "anot2", str(falso), SI)
    chk("si yasma falla, corta", e is not None and "salió con 2" in str(e.code), repr(e))
    os.environ["RC"] = "-9"
    _, e, _ = capturar(matriz.anotar, bam, d / "anot4", str(falso), SI)
    chk("si lo mata el sistema (-9), dice que es memoria", e is not None
        and "sin memoria" in str(e.code), repr(e))
    os.environ["RC"], os.environ["FILAS"] = "0", "0"
    _, e, _ = capturar(matriz.anotar, bam, d / "anot3", str(falso), SI)
    chk("si no anotó ningún locus, corta", e is not None and "ningún locus" in str(e.code), repr(e))
    del os.environ["RC"], os.environ["FILAS"]

print("== 6b. la memoria pico: ru_maxrss es KiB en Linux y bytes en macOS")
# Multiplicar siempre por 1024 daba en un Mac un pico 1024 veces mayor: un
# tradeoff de 2 GB se reportaba como 2 TB.
chk("Linux: KiB -> bytes", matriz.pico_bytes(2_000_000, "linux") == 2_048_000_000)
chk("macOS: ya viene en bytes", matriz.pico_bytes(2_000_000_000, "darwin") == 2_000_000_000)

print("== 7. etiquetar: semilla exacta, holgura en 3', sin correr el 5'")
MIR = "UGGAAUGUAAAGAAGUAUGUAU"  # 22
maduros = [("gmo-Mir-1", matriz.adn(MIR)), ("gmo-Mir-1-b", matriz.adn(MIR[:12] + "CC" + MIR[14:]))]


def y_de(seq, **k):
    fila = {"mayoritario": seq}
    matriz.etiquetar([fila], maduros, **k)
    return fila


chk("idéntico: positivo", y_de(MIR)["y"] == 1 and y_de(MIR)["y_mm"] == 0)
chk("con T en vez de U, igual", y_de(MIR.replace("U", "T"))["y"] == 1)
chk("+2 nt en 3': positivo, dlen 2", y_de(MIR + "AA")["y"] == 1 and y_de(MIR + "AA")["y_dlen"] == 2)
chk("-3 nt en 3': positivo", y_de(MIR[:-3])["y"] == 1)
f4 = y_de(MIR + "AAAA")
chk("+4 nt en 3': NO, pero queda la referencia", f4["y"] == 0 and f4["y_ref"] == "gmo-Mir-1", f4)
m1 = MIR[:15] + ("A" if MIR[15] != "A" else "C") + MIR[16:]
chk("1 diferencia en el cuerpo: positivo", y_de(m1)["y"] == 1 and y_de(m1)["y_mm"] == 1)
m2 = m1[:18] + ("A" if m1[18] != "A" else "C") + m1[19:]
f2 = y_de(m2)
chk("2 diferencias: NO, mm=2", f2["y"] == 0 and f2["y_mm"] == 2, f2)
chk("2 diferencias con --max-mm 2: sí", y_de(m2, max_mm=2)["y"] == 1)
ms = MIR[:3] + ("C" if MIR[3] != "C" else "G") + MIR[4:]
chk("1 diferencia en la semilla: sin referencia", y_de(ms)["y"] == 0 and y_de(ms)["y_ref"] == "", y_de(ms))
chk("5' corrido una base: sin referencia", y_de(MIR[1:])["y_ref"] == "", y_de(MIR[1:]))
chk("de la familia, elige el de menos diferencias",
    y_de(MIR[:12] + "CC" + MIR[14:])["y_ref"] == "gmo-Mir-1-b")

print("== 7b. gana el maduro que PASA los umbrales, no el más parecido a secas")
# Uno exacto pero 4 nt más largo (mm 0, dlen -4) le ganaba a otro con 1
# diferencia y del mismo largo (mm 1, dlen 0): el locus quedaba sin etiquetar
# teniendo un maduro que califica.
LARGO = MIR + "ACGU"                                   # 26: exacto en la parte común
UNO = MIR[:15] + ("A" if MIR[15] != "A" else "C") + MIR[16:]   # 22, 1 diferencia
maduros_b = [("largo", matriz.adn(LARGO)), ("uno", matriz.adn(UNO))]
fb = {"mayoritario": MIR}
matriz.etiquetar([fb], maduros_b)
chk("positivo, con el que califica", fb["y"] == 1 and fb["y_ref"] == "uno" and fb["y_mm"] == 1, fb)
fb2 = {"mayoritario": MIR}
matriz.etiquetar([fb2], [("largo", matriz.adn(LARGO))])
chk("si ninguno califica, igual informa el más parecido", fb2["y"] == 0 and fb2["y_ref"] == "largo"
    and fb2["y_dlen"] == -4, fb2)
chk("el índice pasa a ADN las referencias en U (el mayoritario de una matriz viene así)",
    matriz.mejor_coincidencia(MIR, matriz.indice_maduros([("r", MIR)])) == ("r", 0, 0))

print("== 8. exportar: solo primarios de entrenamiento, nunca el duplicado")
with tempfile.TemporaryDirectory() as d:
    d = pathlib.Path(d)
    base = {c: "0.5" for c in matriz.FEATURES}
    cols = matriz.META + matriz.FEATURES + matriz.ETIQUETA + matriz.ORIGEN

    def matriz_de(nombre, org, rol, ys, **extra):
        filas = [dict(base, org=org, rol=rol, locus_id=f"{org}_{rol}:l{i}", y=y, y_ref="r" if y else "",
                      y_mm=0, y_dlen=0, reads_yasma=1, reads_bam=1, origen="nuclear", log_rpm_yasma="0.5",
                      **extra) for i, y in enumerate(ys)]
        matriz.escribir(filas, d / nombre, cols)
        return d / nombre

    mp = matriz_de("gp.tsv", "gadmo", "primario", [1, 0, 0])
    md = matriz_de("gd.tsv", "gadmo", "duplicado", [1, 1])
    ma = matriz_de("pp.tsv", "prupe", "primario", [0, 1])
    filas, afuera = matriz.exportar([mp, md, ma])
    chk("solo las 3 de gadmo primario", len(filas) == 3 and {f["locus_id"].split(":")[0] for f in filas}
        == {"gadmo_primario"}, [f["locus_id"] for f in filas])
    chk("el duplicado afuera, y dice por qué",
        afuera[("gadmo", "duplicado", "duplicado: es la validación independiente")] == 2, afuera)
    chk("la aplicación afuera, y dice por qué",
        afuera[("prupe", "primario", "aplicación: se predice, no se entrena")] == 2, afuera)
    out = d / "features.tsv"
    r, e, txt = capturar(matriz.main, ["exportar", str(mp), str(md), str(ma), "-o", str(out)])
    cab = out.read_text().splitlines()[0].split("\t")
    chk("columnas: org, locus_id, y y las FEATURES, nada más", cab == ["org", "locus_id", "y"] + matriz.FEATURES,
        cab)
    chk("sin columnas que filtren la etiqueta (y_ref, y_mm...)", not any(c.startswith("y_") for c in cab))
    chk("ni origen ni log_rpm_yasma: no son features", not any(c in cab for c in matriz.ORIGEN), cab)
    chk("avisa que con un organismo no mide transferencia", "menos de 3 organismos" in txt, txt)
    # sin etiquetar
    sin_y = d / "sin_y.tsv"
    matriz.escribir([dict(base, org="gadmo", rol="primario", locus_id="x")], sin_y, matriz.META + matriz.FEATURES)
    _, e, _ = capturar(matriz.exportar, [sin_y])
    chk("una matriz sin etiquetar corta y manda a etiquetar", e is not None and "etiquetar" in str(e.code),
        repr(e))
    # etiquetada pero sin origen: su log_rpm es el de YASMA y el de las otras no
    sin_o = d / "sin_origen.tsv"
    matriz.escribir([dict(base, org="gadmo", rol="primario", locus_id="x", y="1")], sin_o,
                    matriz.META + matriz.FEATURES + matriz.ETIQUETA)
    _, e, _ = capturar(matriz.exportar, [sin_o])
    chk("una matriz sin origen corta y manda a correrlo", e is not None and "matriz.py origen" in str(e.code),
        repr(e))
    # NaN en una feature
    con_nan = matriz_de("nan.tsv", "gadmo", "primario", [1], )
    txt_nan = con_nan.read_text().replace("\t0.5\t", "\tnan\t", 1)
    con_nan.write_text(txt_nan)
    _, e, _ = capturar(matriz.exportar, [con_nan])
    chk("una feature NaN corta, nombrando el locus", e is not None and "NaN" in str(e.code), repr(e))
    _, e, _ = capturar(matriz.exportar, [mp, mp])
    chk("la misma matriz dos veces corta", e is not None and "repetido" in str(e.code), repr(e))

print("== 8c. excel: una hoja por proyecto, con diccionario y resumen")
try:
    import openpyxl
except ImportError:
    openpyxl = None
if openpyxl is None:
    print("  (salteado: sin openpyxl)")
else:
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        base = {c: "0.5" for c in matriz.FEATURES}
        con_y = matriz.META + matriz.FEATURES + matriz.ETIQUETA
        filas = [dict(base, org="gadmo", rol="primario", locus_id=f"gadmo_primario:l{i}",
                      locus="c1:1-50", mayoritario="UGA", y=y, y_ref="r" if y else "", y_mm=0,
                      y_dlen=0, reads_yasma=10, reads_bam=10) for i, y in enumerate([1, 0, 1])]
        filas[1]["mfe"] = "nan"
        matriz.escribir(filas, d / "gp.tsv", con_y)
        sin_y = [dict(base, org="sclsc", rol="duplicado", locus_id="sclsc_duplicado:l0",
                      reads_yasma=5, reads_bam=5)]
        matriz.escribir(sin_y, d / "sd.tsv", matriz.META + matriz.FEATURES)
        out = d / "f.xlsx"
        r, e, txt = capturar(matriz.main, ["excel", str(d / "gp.tsv"), str(d / "sd.tsv"), "-o", str(out)])
        wb = openpyxl.load_workbook(out)
        chk("hojas: Resumen, Diccionario y una por proyecto",
            wb.sheetnames == ["Resumen", "Diccionario", "gadmo_primario", "sclsc_duplicado"], wb.sheetnames)
        ws = wb["gadmo_primario"]
        cab = [c.value for c in ws[1]]
        chk("columnas: identificación, etiqueta y las 31 features, en ese orden",
            cab == matriz.META + matriz.ETIQUETA + matriz.FEATURES, cab[:12])
        fila2 = {h: c.value for h, c in zip(cab, ws[2])}
        chk("los números son números, no texto",
            isinstance(fila2["log_largo"], float) and fila2["reads_bam"] == 10, fila2["log_largo"])
        chk("un NaN queda vacío, no 'nan'", {h: c.value for h, c in zip(cab, ws[3])}["mfe"] is None)
        chk("sin etiqueta no inventa la columna y",
            "y" not in [c.value for c in wb["sclsc_duplicado"][1]])
        res = wb["Resumen"]
        chk("el resumen cuenta los loci con fórmula sobre la hoja",
            res["E2"].value == "=COUNTA('gadmo_primario'!C:C)-1", res["E2"].value)
        col_y = matriz._letra(cab.index("y") + 1)
        chk("y los positivos sobre la columna y",
            res["F2"].value == f"=COUNTIF('gadmo_primario'!{col_y}:{col_y},1)", res["F2"].value)
        chk("sin etiqueta lo dice", res["F3"].value == "sin etiquetar", res["F3"].value)
        chk("con el set_modelo de organismos.tsv",
            res["D2"].value == "entrenamiento" and res["D3"].value == "aplicacion")
        dic = {r[1]: r[2] for r in wb["Diccionario"].iter_rows(min_row=2, values_only=True)}
        chk("el diccionario explica cada feature", all(dic.get(f) for f in matriz.FEATURES),
            [f for f in matriz.FEATURES if not dic.get(f)])
        chk("y dice que y = 0 no es negativo", "no negativo" in (dic.get("y") or ""))
        chk("letra Arial", ws["K2"].font.name == "Arial")
        chk("recalcula al abrir", wb.calculation.fullCalcOnLoad is True)
        _, e, _ = capturar(matriz.excel, [d / "gp.tsv", d / "gp.tsv"], d / "g2.xlsx")
        chk("dos veces el mismo proyecto corta", e is not None and "dos matrices" in str(e.code), repr(e))
        (d / "malo.tsv").write_text("a\tb\n1\t2\n")
        _, e, _ = capturar(matriz.excel, [d / "malo.tsv"], d / "g3.xlsx")
        chk("algo que no es una matriz corta", e is not None and "no es una matriz" in str(e.code), repr(e))

print("== 8b. lo que usa el notebook: estado en Drive, maduros, resumen")
with tempfile.TemporaryDirectory() as d:
    d = pathlib.Path(d)
    for org, rol in (("gadmo", "primario"), ("gadmo", "duplicado"), ("prupe", "primario")):
        (d / "10_bam" / org).mkdir(parents=True, exist_ok=True)
        (d / "10_bam" / org / f"{rol}.bam").write_bytes(b"x" * 1000)
        (d / "10_bam" / org / f"{rol}.bam.bai").write_bytes(b"x")
    (d / "20_yasma" / "gadmo" / "primario" / "tradeoff").mkdir(parents=True)
    (d / "20_yasma" / "gadmo" / "primario" / "tradeoff" / "loci.txt").write_text("x")
    (d / "40_features" / "gadmo").mkdir(parents=True)
    (d / "40_features" / "gadmo" / "primario.matriz.tsv").write_text("x")
    est = {(f["org"], f["rol"]): f for f in matriz.estado_drive(d)}
    chk("ve los 3 BAM, y no el .bai como otro proyecto", sorted(est) ==
        [("gadmo", "duplicado"), ("gadmo", "primario"), ("prupe", "primario")], sorted(est))
    chk("gadmo/primario: anotación y matriz", est[("gadmo", "primario")]["anotacion"]
        and est[("gadmo", "primario")]["matriz"])
    chk("gadmo/duplicado: ninguna de las dos", not est[("gadmo", "duplicado")]["anotacion"]
        and not est[("gadmo", "duplicado")]["matriz"])
    chk("con su set_modelo", est[("gadmo", "primario")]["set_modelo"] == "entrenamiento"
        and est[("prupe", "primario")]["set_modelo"] == "aplicacion", est)
fa = "".join(f">gmo-Mir-{i}\n{MIR}\n" for i in range(25))
chk("un FASTA de maduros pasa", matriz.validar_maduros(fa) == (25, None), matriz.validar_maduros(fa))
n, mot = matriz.validar_maduros("<!DOCTYPE html><html>no encontrado</html>")
chk("una página HTML no pasa", mot is not None and "no es un FASTA" in mot, mot)
n, mot = matriz.validar_maduros(fa + ">pre\n" + "A" * 70 + "\n")
chk("precursores mezclados no pasan", mot is not None and "precursores" in mot, mot)
n, mot = matriz.validar_maduros(">a\n" + MIR + "\n")
chk("un FASTA de una secuencia no pasa", mot is not None and "solo 1" in mot, mot)
with tempfile.TemporaryDirectory() as d:
    d = pathlib.Path(d)
    m = d / "m.tsv"
    matriz.escribir([dict({c: "0.5" for c in matriz.FEATURES}, org="gadmo", rol="primario",
                          locus_id=f"l{i}", y=str(i % 2)) for i in range(4)], m,
                    matriz.META + matriz.FEATURES + matriz.ETIQUETA)
    r = matriz.resumen_matriz(m)
    chk("resumen: loci, positivos, features", (r["loci"], r["positivos"], r["features"])
        == (4, 2, len(matriz.FEATURES)), r)
    chk("y el sha256 del fichero", len(r["sha256"]) == 64, r)

print("== 10. replica: ¿el locus del primario reaparece en el duplicado?")
# Es la validación del diseño. El criterio es el mismo del etiquetado (semilla 5'
# exacta, <=1 mm, +-3 nt) sobre un locus del duplicado que se SOLAPA; por
# secuencia en cualquier lugar va aparte. Medido en gadmo: 71% de los positivos
# contra 18% del resto en el lugar.
with tempfile.TemporaryDirectory() as d:
    d = pathlib.Path(d)
    OTRO = "UCAGUAACUGGAAUCUGUCCCU"

    def fila(rol, i, locus, may, y="0", reads=100):
        return {"org": "gadmo", "rol": rol, "locus_id": f"gadmo_{rol}:locus_{i}", "locus": locus,
                "mayoritario": may, "reads_yasma": reads, "y": y}

    prim = [fila("primario", 1, "chr1:100-200", MIR, "1"),            # idéntico, solapado
            fila("primario", 2, "chr1:300-400", MIR + "AA"),          # isomiR 3' (+2)
            fila("primario", 3, "chr1:500-600", MIR[1:]),             # 5' corrido
            fila("primario", 4, "chr1:700-800", OTRO),                # solapa otro RNA; OTRO está en chr2
            fila("primario", 5, "chr1:900-1000", MIR),                # vecino: termina donde empieza
            fila("primario", 6, "chr3:100-200", MIR),                 # mismo rango, otro cromosoma
            fila("primario", 7, "chr1:20000-20100", MIR, "1"),        # dentro de un locus largo
            fila("primario", 8, "chr1:1100-1200", MIR.replace("U", "T")),  # en ADN
            fila("primario", 9, "chr1:1300-1400", MIR)]               # vecino del otro lado
    dup = [fila("duplicado", 1, "chr1:150-250", MIR, reads=500),
           fila("duplicado", 2, "chr1:350-450", MIR),
           fila("duplicado", 3, "chr1:520-580", MIR),
           fila("duplicado", 4, "chr1:750-850", MIR),
           fila("duplicado", 5, "chr2:100-200", OTRO),
           fila("duplicado", 6, "chr1:1000-1050", MIR),
           fila("duplicado", 7, "chr1:5000-30000", MIR),
           fila("duplicado", 8, "chr1:1150-1160", MIR),
           fila("duplicado", 9, "chr3:900-950", MIR),
           fila("duplicado", 10, "chr1:1250-1300", MIR)]
    r = {f["locus_id"].split(":")[1]: f for f in matriz.replica(prim, dup)}
    chk("idéntico y solapado: replica en el lugar", r["locus_1"]["rep_lugar"] == 1, r["locus_1"])
    chk("y dice con qué locus y cuántos reads", r["locus_1"]["rep_locus"] == "gadmo_duplicado:locus_1"
        and r["locus_1"]["rep_reads"] == 500, r["locus_1"])
    chk("un isomiR 3' replica (el criterio del etiquetado)", r["locus_2"]["rep_lugar"] == 1, r["locus_2"])
    chk("un 5' corrido no: es otro RNA", r["locus_3"]["rep_lugar"] == 0 and r["locus_3"]["rep_solapan"] == 1,
        r["locus_3"])
    chk("solapa un locus con otro RNA: no en el lugar", r["locus_4"]["rep_lugar"] == 0, r["locus_4"])
    chk("pero sí por secuencia, que está en otro cromosoma", r["locus_4"]["rep_secuencia"] == 1, r["locus_4"])
    chk("vecino que empieza donde el otro termina: no solapa (semiabierto)",
        r["locus_5"]["rep_solapan"] == 0 and r["locus_5"]["rep_lugar"] == 0, r["locus_5"])
    chk("mismo rango en otro cromosoma: no solapa", r["locus_6"]["rep_solapan"] == 0, r["locus_6"])
    # Del otro lado: el del duplicado termina donde empieza el del primario. Por
    # el lado de arriba lo excluye la búsqueda binaria; por este, solo el filtro.
    chk("vecino que termina donde el otro empieza: tampoco",
        r["locus_9"]["rep_solapan"] == 0 and r["locus_9"]["rep_lugar"] == 0, r["locus_9"])
    chk("adentro de un locus largo que empieza mucho antes: solapa",
        r["locus_7"]["rep_lugar"] == 1 and r["locus_7"]["rep_locus"] == "gadmo_duplicado:locus_7", r["locus_7"])
    chk("el mayoritario en ADN contra uno en U: replica igual", r["locus_8"]["rep_lugar"] == 1, r["locus_8"])
    chk("sin coincidencia, rep_locus vacío", r["locus_3"]["rep_locus"] == "", r["locus_3"])

    # La CLI: un fichero aparte, la matriz no se toca, y los guardias.
    cols = matriz.META + matriz.FEATURES + matriz.ETIQUETA
    base = {c: "0.5" for c in matriz.FEATURES}
    mp, md = d / "gp.tsv", d / "gd.tsv"
    matriz.escribir([dict(base, **f, nombre="n", hebra="+", sizecall="22", reads_bam=f["reads_yasma"],
                          y_ref="", y_mm="", y_dlen="") for f in prim], mp, cols)
    matriz.escribir([dict(base, **f, nombre="n", hebra="+", sizecall="22", reads_bam=f["reads_yasma"],
                          y_ref="", y_mm="", y_dlen="") for f in dup], md, cols)
    antes = mp.read_bytes()
    ali = d / "alineamientos.tsv"
    ali.write_text("# x\nproyecto\torg\trol\taccession\n"
                   "gadmo_primario\tgadmo\tprimario\tGCF_1\ngadmo_duplicado\tgadmo\tduplicado\tGCF_1\n")
    out = d / "rep.tsv"
    rc, e, txt = capturar(matriz.main, ["replica", str(mp), str(md), "-o", str(out), "--alineamientos", str(ali)])
    chk("sale 0", rc == 0 and e is None, (rc, e, txt))
    cab = out.read_text().splitlines()[0].split("\t")
    chk("con las columnas de REPLICA", cab == matriz.REPLICA, cab)
    chk("una fila por locus del primario", len(out.read_text().splitlines()) == len(prim) + 1)
    chk("la matriz queda igual byte a byte (su sha256 está en data/matrices.tsv)", mp.read_bytes() == antes)
    chk("resume por etiqueta", "positivos (y=1)" in txt and "sin etiquetar (y=0)" in txt, txt)
    chk("los dos positivos replican: 100.0%", "100.0%" in txt.split("positivos (y=1)")[1].splitlines()[0], txt)
    chk("y por profundidad", "por profundidad" in txt and "50-200 reads" in txt, txt)
    _, e, _ = capturar(matriz.main, ["replica", str(md), str(mp), "-o", str(out), "--alineamientos", str(ali)])
    chk("al revés (duplicado primero) corta: la validación va del primario al duplicado",
        e is not None and "esperaba rol primario" in str(e.code), repr(e))
    ali.write_text("proyecto\torg\trol\taccession\n"
                   "gadmo_primario\tgadmo\tprimario\tGCF_1\ngadmo_duplicado\tgadmo\tduplicado\tGCF_2\n")
    _, e, _ = capturar(matriz.main, ["replica", str(mp), str(md), "-o", str(out), "--alineamientos", str(ali)])
    chk("contra ensamblados distintos corta: las coordenadas no se comparan",
        e is not None and "GCF_2" in str(e.code), repr(e))
    rc, e, txt = capturar(matriz.main, ["replica", str(mp), str(md), "-o", str(out),
                                        "--alineamientos", str(d / "no.tsv")])
    chk("sin el registro de alineamientos sigue, pero avisa", rc == 0 and "no pude" in txt, txt)
    otro_org = d / "po.tsv"
    otro_org.write_text(md.read_text().replace("gadmo\tduplicado", "galga\tduplicado"))
    _, e, _ = capturar(matriz.main, ["replica", str(mp), str(otro_org), "-o", str(out)])
    chk("dos organismos distintos corta", e is not None and "mismo organismo" in str(e.code), repr(e))
    # La réplica no es feature: nada de rep_ entra a exportar.
    chk("ninguna columna de réplica es feature", not any(c.startswith("rep_") for c in matriz.FEATURES))
    # Sin etiquetas (un organismo de aplicación): un solo grupo.
    lineas = matriz.resumen_replica([dict(f, y="") for f in matriz.replica(prim, dup)])
    chk("sin y, resume todos juntos", "todos (sin etiqueta)" in "\n".join(lineas), lineas)

print("== 10b. §4b de 30_matriz: corre sobre los que tienen las dos matrices, y sube aparte")
import json  # noqa: E402
import shutil  # noqa: E402
NB30 = RAIZ / "notebooks" / "30_matriz.ipynb"
_c = ["".join(c["source"]) for c in json.loads(NB30.read_text())["cells"]
      if c["cell_type"] == "code" and "REPLICADOS = sorted(" in "".join(c["source"])]
chk("hay una sola celda §4b", len(_c) == 1, len(_c))
C4B = _c[0] if _c else ""
try:
    exec(C4B, {})
    e = None
except Exception as x:  # noqa: BLE001
    e = x
chk("sin Configuración dice qué falta, no NameError", isinstance(e, RuntimeError) and "Configuración" in str(e),
    repr(e))
with tempfile.TemporaryDirectory() as d:
    d = pathlib.Path(d)
    drive = d / "drive"
    for org, roles in (("gadmo", ("primario", "duplicado")), ("galga", ("primario",))):
        for rol in roles:
            (drive / "10_bam" / org).mkdir(parents=True, exist_ok=True)
            (drive / "10_bam" / org / f"{rol}.bam").write_bytes(b"x")
            (drive / "40_features" / org).mkdir(parents=True, exist_ok=True)
            m = drive / "40_features" / org / f"{rol}.matriz.tsv"
            filas = prim if rol == "primario" else dup
            matriz.escribir([dict({c: "0.5" for c in matriz.FEATURES}, **dict(f, org=org,
                             locus_id=f["locus_id"].replace("gadmo", org)), nombre="n", hebra="+",
                             sizecall="22", reads_bam=1, y_ref="", y_mm="", y_dlen="") for f in filas],
                            m, matriz.META + matriz.FEATURES + matriz.ETIQUETA)
    antes = (drive / "40_features" / "gadmo" / "primario.matriz.tsv").read_bytes()
    ns = {"matriz": matriz, "DRIVE": drive, "FEAT_DRIVE": drive / "40_features", "TRABAJO": d / "t",
          "ORGANISMOS": RAIZ / "data" / "organismos.tsv", "CLON": RAIZ, "shutil": shutil}
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        exec(C4B, ns)
    rep = drive / "40_features" / "gadmo" / "primario.replica.tsv"
    chk("gadmo, que tiene las dos, queda en Drive aparte", rep.exists()
        and rep.read_text().splitlines()[0].split("\t") == matriz.REPLICA)
    chk("galga, con una sola, no", ns["REPLICADOS"] == ["gadmo"]
        and not (drive / "40_features" / "galga" / "primario.replica.tsv").exists(), ns.get("REPLICADOS"))
    chk("la matriz de Drive no se toca",
        (drive / "40_features" / "gadmo" / "primario.matriz.tsv").read_bytes() == antes)

print("== 11. origen: rRNA y organelos, y el log_rpm sin esos reads")
# Medido en las primeras matrices: el rDNA de gadmo se lleva el 24-34% de los
# reads y el de phypa el 29%, y la fracción cambia entre experimentos. Un RPM
# que la cuenta queda deprimido por algo que no es del locus.
import gzip  # noqa: E402
import hashlib  # noqa: E402
import tarfile  # noqa: E402
import types  # noqa: E402
with tempfile.TemporaryDirectory() as d:
    d = pathlib.Path(d)
    print("  -- 11a. cabeceras y organelos")
    fna = d / "g.fna"
    fna.write_text(">chr1 Gadus morhua chromosome 1\nACGT\n>chrM Gadus morhua Mitochondrion, complete genome\n"
                   "ACGT\n>cp1 Physcomitrium patens chloroplast, complete genome\nAC\n>NW_1 unplaced genomic "
                   "scaffold\nA\n>sola\nA\n")
    with gzip.open(d / "g.fna.gz", "wt") as h:
        h.write(fna.read_text())
    cab = matriz.cabeceras(fna)
    chk("lee las cabeceras", set(cab) == {"chr1", "chrM", "cp1", "NW_1", "sola"} and cab["sola"] == "", cab)
    chk("también de un .fna.gz", matriz.cabeceras(d / "g.fna.gz") == cab)
    chk("mitocondria (sin importar mayúsculas) y cloroplasto son organelos; un scaffold no",
        matriz.organelos(cab) == {"chrM", "cp1"}, matriz.organelos(cab))

    print("  -- 11b. rRNA: un 22-mer en común con la base, en cualquier hebra")
    rnd = random.Random(11)
    R1 = "".join(rnd.choice("ACGT") for _ in range(300))
    R2 = "".join(rnd.choice("ACGT") for _ in range(300))
    db = d / "rrna.fasta"
    db.write_text(f">r1 18S\n{R1[:150].lower()}\n{R1[150:]}\n>r2 28S\n{R2.replace('T', 'U')}\n")
    mays = [R1[10:35],                                   # 0: 25 nt de r1
            matriz.revcomp(R1[100:124]),                 # 1: la otra hebra
            R1[200:222],                                 # 2: 22 justos
            R1[200:221],                                 # 3: 21: más corto que k, nunca
            "".join(rnd.choice("ACGT") for _ in range(25)),  # 4: al azar
            R2[50:75],                                   # 5: de un registro en U
            R1[-11:] + R2[:11],                          # 6: cruza dos registros
            R1[140:165].replace("T", "U")]               # 7: mayoritario en U, cruza el salto de línea
    m = matriz.marcar_rrna(mays, db)
    chk("marca 0, 1, 2, 5 y 7", m == {0, 1, 2, 5, 7}, sorted(m))
    chk("un mayoritario de 21 nt no se marca con k=22", 3 not in m)
    chk("un 22-mer que cruza dos registros no es rRNA", 6 not in m)

    print("  -- 11c. el log_rpm se recalcula sin esos reads, y es idempotente")

    def fila_o(i, chrom, reads, n=1e6):
        rpm = round(reads / n * 1e6, 3)
        return {"locus": f"{chrom}:{i * 100}-{i * 100 + 50}", "reads_yasma": str(reads),
                "log_rpm": str(round(math.log10(rpm + 1), 6)), "mayoritario": "A" * 20}

    filas = [fila_o(1, "chr1", 1000), fila_o(2, "chr1", 200000), fila_o(3, "chrM", 100000),
             fila_o(4, "chr1", 5000)]
    n, e = matriz.aplicar_origen(filas, {"chrM"}, {1, 2})
    chk("el organelo le gana al rRNA", [f["origen"] for f in filas] == ["nuclear", "rrna", "organelo", "nuclear"],
        [f["origen"] for f in filas])
    chk("recupera el denominador de YASMA", abs(n - 1e6) < 1e6 * 1e-5, n)
    chk("descuenta los reads de rRNA y organelos", e == 300000, e)
    esperado = round(math.log10(1000 / 700000 * 1e6 + 1), 6)
    chk("log_rpm con el denominador sin ellos", float(filas[0]["log_rpm"]) == esperado,
        (filas[0]["log_rpm"], esperado))
    chk("el de YASMA queda en log_rpm_yasma", filas[0]["log_rpm_yasma"] == str(round(math.log10(1001), 6)),
        filas[0]["log_rpm_yasma"])
    antes = [dict(f) for f in filas]
    matriz.aplicar_origen(filas, {"chrM"}, {1, 2})
    chk("dos veces da lo mismo", filas == antes)
    todo = [fila_o(1, "chr1", 600000), fila_o(2, "chrM", 400000)]      # suman los alineados
    _, e2, _ = capturar(matriz.aplicar_origen, todo, {"chrM"}, {0})
    chk("si todo es rRNA u organelo, corta", e2 is not None and "no pueden ser todos" in str(e2.code), repr(e2))

    print("  -- 11d. la CLI: columnas, etiqueta intacta, y el genoma tiene que ser el del alineamiento")
    cols = matriz.META + matriz.FEATURES + matriz.ETIQUETA
    base = {c: "0.5" for c in matriz.FEATURES}
    mtz = d / "m.tsv"
    filas_m = [dict(base, org="gadmo", rol="primario", locus_id=f"gadmo_primario:l{i}", locus=f["locus"],
                    nombre="n", hebra="+", mayoritario=may, sizecall="22", reads_yasma=f["reads_yasma"],
                    reads_bam=f["reads_yasma"], log_rpm=f["log_rpm_yasma"], y="1" if i == 0 else "0",
                    y_ref="", y_mm="", y_dlen="")
               for i, (f, may) in enumerate(zip(antes, [R1[10:35], R2[:30], "C" * 25, "G" * 25]))]
    matriz.escribir(filas_m, mtz, cols)
    rc, e, txt = capturar(matriz.main, ["origen", str(mtz), "--genoma", str(fna), "--rrna", str(db)])
    cab_m = mtz.read_text().splitlines()[0].split("\t")
    chk("sale 0", rc == 0 and e is None, (rc, e, txt[-300:]))
    chk("agrega origen y log_rpm_yasma al final", cab_m[-2:] == matriz.ORIGEN, cab_m[-4:])
    chk("y no pierde la etiqueta", all(c in cab_m for c in matriz.ETIQUETA))
    _, filas_o = matriz.leer_tsv(mtz)
    chk("marca por el mayoritario y por la cabecera",
        [f["origen"] for f in filas_o] == ["rrna", "rrna", "organelo", "nuclear"], [f["origen"] for f in filas_o])
    chk("resume por origen y nombra los organelos", "rrna" in txt and "organelos en el genoma: chrM, cp1" in txt,
        txt)
    otro = d / "otro.fna"
    otro.write_text(">chrX algo\nA\n")
    _, e, _ = capturar(matriz.main, ["origen", str(mtz), "--genoma", str(otro), "--rrna", str(db)])
    chk("un genoma sin las secuencias de la matriz corta", e is not None and "no es el FASTA" in str(e.code),
        repr(e))
    chk("el diccionario del Excel explica origen y log_rpm_yasma",
        {"origen", "log_rpm_yasma"} <= {c for _, c, _ in matriz.DICCIONARIO})

    print("  -- 11e. la base de rRNA: fijada por sha256, de Drive o de la release")
    contenido = b">r\nACGT\n"
    (d / "src").mkdir()
    (d / "src" / "db.fasta").write_bytes(contenido)
    tgz = d / "src" / "database.tar.gz"
    with tarfile.open(tgz, "w:gz") as t:
        t.add(d / "src" / "db.fasta", arcname="db.fasta")
    sha_t = hashlib.sha256(tgz.read_bytes()).hexdigest()
    sha_f = hashlib.sha256(contenido).hexdigest()
    url = tgz.as_uri()
    kw = dict(nombre="db.fasta", sha_tar=sha_t, sha_fasta=sha_f)
    tr, dr = d / "trabajo", d / "drive"
    loc = matriz.obtener_rrna(tr, dr, url=url, **kw)
    chk("la baja, la verifica y la extrae", loc.read_bytes() == contenido)
    chk("la deja en Drive para la próxima", (dr / "db.fasta").read_bytes() == contenido)
    chk("y no deja el .tar.gz en el disco", not (tr / "database.tar.gz").exists())
    chk("la segunda vez no baja nada", matriz.obtener_rrna(tr, dr, url="file:///no/existe", **kw) == loc)
    (tr / "db.fasta").unlink()
    chk("sin copia local, la toma de Drive", matriz.obtener_rrna(tr, dr, url="file:///no/existe", **kw).exists())
    _, e, _ = capturar(matriz.obtener_rrna, d / "t2", d / "d2", url=url, nombre="db.fasta",
                       sha_tar="0" * 64, sha_fasta=sha_f)
    chk("un .tar.gz que no es el fijado no se usa", e is not None and "no la uso" in str(e.code), repr(e))
    chk("ni llega a Drive", not (d / "d2" / "db.fasta").exists())
    (dr / "db.fasta").write_bytes(b">r\nTTTT\n")
    (tr / "db.fasta").unlink()
    r, e, txt = capturar(matriz.obtener_rrna, tr, dr, url=url, **kw)
    chk("si la de Drive no coincide, la baja de nuevo y avisa", e is None and r.read_bytes() == contenido
        and "AVISO" in txt and (dr / "db.fasta").read_bytes() == contenido, (e, txt))

    print("  -- 11f. §2b de 30_matriz: corre donde falta y sube a Drive")
    _c = ["".join(c["source"]) for c in json.loads(NB30.read_text())["cells"]
          if c["cell_type"] == "code" and "RRNA = matriz.obtener_rrna(" in "".join(c["source"])]
    chk("hay una sola celda §2b", len(_c) == 1, len(_c))
    C2B = _c[0] if _c else ""
    try:
        exec(C2B, {})
        e = None
    except Exception as x:  # noqa: BLE001
        e = x
    chk("sin Configuración dice qué falta, no NameError", isinstance(e, RuntimeError)
        and "Configuración" in str(e), repr(e))
    drive = d / "drive2"
    for rol, con_origen in (("primario", False), ("duplicado", True)):
        (drive / "10_bam" / "gadmo").mkdir(parents=True, exist_ok=True)
        (drive / "10_bam" / "gadmo" / f"{rol}.bam").write_bytes(b"x")
        (drive / "40_features" / "gadmo").mkdir(parents=True, exist_ok=True)
        fm = [dict(f, rol=rol, locus_id=f["locus_id"].replace("primario", rol)) for f in filas_m]
        if con_origen:
            fm = [dict(f, origen="nuclear", log_rpm_yasma=f["log_rpm"]) for f in fm]
        matriz.escribir(fm, drive / "40_features" / "gadmo" / f"{rol}.matriz.tsv",
                        cols + (matriz.ORIGEN if con_origen else []))
    ya = (drive / "40_features" / "gadmo" / "duplicado.matriz.tsv").read_bytes()
    falso = types.SimpleNamespace(**{k: getattr(matriz, k) for k in dir(matriz) if not k.startswith("__")})
    falso.obtener_rrna = lambda trabajo, drive_: db
    pedidos = []
    ns = {"matriz": falso, "DRIVE": drive, "FEAT_DRIVE": drive / "40_features", "TRABAJO": d / "t3",
          "ORGANISMOS": RAIZ / "data" / "organismos.tsv", "shutil": shutil,
          "fasta_de": lambda org: pedidos.append(org) or fna}
    (d / "t3").mkdir()
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        exec(C2B, ns)
    cab2 = (drive / "40_features" / "gadmo" / "primario.matriz.tsv").read_text().splitlines()[0].split("\t")
    chk("la que no tenía origen ahora lo tiene, en Drive", "origen" in cab2, cab2[-3:])
    chk("la que ya lo tenía no se toca", (drive / "40_features" / "gadmo" / "duplicado.matriz.tsv").read_bytes()
        == ya)
    chk("pide el genoma una vez por organismo", pedidos == ["gadmo"], pedidos)
    chk("y avisa que hay que volver a exportar", "§4" in buf.getvalue(), buf.getvalue()[-300:])

print("== 9. con pysam y ViennaRNA: los adaptadores contra un BAM de verdad")
try:
    import pysam  # noqa: F401
    import RNA  # noqa: F401
    HAY = True
except ImportError:
    HAY = False
    print("  AVISO: sin pysam/ViennaRNA instalados, los adaptadores no se prueban acá "
          "(en Colab sí corren). pip install pysam ViennaRNA para probarlos.")

if HAY:
    import pysam
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        rnd = random.Random(11)
        g = "".join(rnd.choice("ACGT") for _ in range(600))
        (d / "g.fna").write_text(">chr1\n" + g + "\n")
        hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": len(g)}],
               "RG": [{"ID": "L1"}, {"ID": "L2"}, {"ID": "L3"}]}
        lecturas = []
        # el mayoritario en la hebra -: 300-322 del genoma
        for i in range(30):
            lecturas.append((300, g[300:322], True, "L1" if i % 2 else "L2", "U"))
        for i in range(10):
            lecturas.append((305, g[305:329], False, "L1", "P"))
        lecturas.sort(key=lambda x: x[0])
        sin_ordenar = d / "u.bam"
        with pysam.AlignmentFile(str(sin_ordenar), "wb", header=hdr) as out:
            for k, (pos, seq, rev, rg, xy) in enumerate(lecturas):
                a = pysam.AlignedSegment()
                a.query_name, a.query_sequence, a.flag = f"r{k}", seq, 16 if rev else 0
                a.reference_id, a.reference_start, a.mapping_quality = 0, pos, 255
                a.cigarstring, a.query_qualities = f"{len(seq)}M", pysam.qualitystring_to_array("I" * len(seq))
                a.set_tag("RG", rg)
                a.set_tag("XY", xy)
                out.write(a)
            # un no mapeado que cae en la región no cuenta (regla de YASMA)
            u = pysam.AlignedSegment()
            u.query_name, u.query_sequence, u.flag = "nm", "ACGT" * 5, 4
            u.reference_id, u.reference_start = 0, 310
            u.query_qualities = pysam.qualitystring_to_array("I" * 20)
            u.set_tag("RG", "L3")
            u.set_tag("XY", "N")
            out.write(u)
        bam = d / "x.bam"
        pysam.sort("-o", str(bam), str(sin_ordenar))
        pysam.index(str(bam))
        may = matriz.revcomp(g[300:322]).replace("T", "U")
        (d / "anot" / "tradeoff").mkdir(parents=True)
        (d / "anot" / "tradeoff" / "loci.txt").write_text(
            "\t".join(matriz.CABECERA_LOCI) + "\n"
            + "\t".join(fila_loci(Locus="chr1:290-340", Reads=40, MajorRNA=may, FracTop=0.25).values()) + "\n")
        salida = d / "m.tsv"
        rc, e, txt = capturar(matriz.main, ["features", str(d / "anot"), str(bam), "--org", "gadmo", "--rol",
                                            "primario", "--genoma", str(d / "g.fna"), "-o", str(salida)])
        chk("features sale 0", rc == 0 and e is None, (rc, e, txt[-300:]))
        _, filas = matriz.leer_tsv(salida)
        f = filas[0] if filas else {}
        chk("reads_bam = 40: el no mapeado no cuenta", f.get("reads_bam") == "40", f.get("reads_bam"))
        chk("y coincide con loci.txt, sin aviso", "AVISO" not in txt, txt[-300:])
        chk("encuentra el mayoritario en la hebra - (pliegue con número)",
            f.get("mfe") not in (None, "", "nan") and float(f["mfe"]) <= 0, f.get("mfe"))
        chk("frac_librerias = 2 de 3 (L3 solo tiene un no mapeado)",
            math.isclose(float(f.get("frac_librerias", -1)), 2 / 3, rel_tol=1e-4), f.get("frac_librerias"))
        chk("frac_multimapeo = 10 de 40", math.isclose(float(f.get("frac_multimapeo", -1)), 0.25),
            f.get("frac_multimapeo"))
        # el genoma equivocado se rechaza antes de calcular nada
        (d / "otro.fna").write_text(">chrX\n" + g + "\n")
        rc, e, _ = capturar(matriz.main, ["features", str(d / "anot"), str(bam), "--org", "gadmo", "--rol",
                                          "primario", "--genoma", str(d / "otro.fna"), "-o", str(salida)])
        chk("un genoma sin las secuencias del BAM corta", e is not None and "no es el FASTA" in str(e.code),
            repr(e))

print()
if FALLAS:
    print(f"{FALLAS} fallas")
    sys.exit(1)
print("TODO OK")
