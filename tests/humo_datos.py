#!/usr/bin/env python3
"""Datos sintéticos para la prueba de humo (tests/humo.sh).

    tests/humo_datos.py <dir>

Escribe en <dir>, siempre lo mismo (semillas fijas):

  genoma.fna     3 cromosomas (770 kb) + 1 mitocondria (16 kb). Adentro: 20
                 horquillas de miRNA, 15 clusters de siRNA de 400 nt, un "tRNA"
                 de 70 nt en 30 copias (lo que multimapea) y un segmento de
                 rRNA de 2 kb.
  rrna.fasta     ese segmento: la base de rRNA para `matriz.py origen`.
  maduros.fa     el 5p maduro de 14 de las 20 horquillas. Las otras 6 quedan
                 sin etiquetar: son los "no descritos" que el modelo tendría
                 que encontrar.
  SRR900000N.fq  tres librerías de 50 nt con el adaptador RA3 pegado, más
                 dímeros de adaptador y reads sin adaptador, que el recorte
                 tiene que descartar.

No es un modelo de la biología: es lo mínimo para que cada etapa del pipeline
tenga algo que hacer y un resultado que se pueda comprobar.
"""
import pathlib
import random
import sys

RA3 = "TGGAATTCTCGGGTGCCAAGG"
COLA = "ATCTCGTATGCCGTCTTCTGCTTGAAAAAAAAAA"
COMP = str.maketrans("ACGT", "TGCA")
LIBRERIAS = (("SRR9000001", 60_000, 11, (1.0, 1.0)),
             ("SRR9000002", 45_000, 12, (0.7, 1.2)),
             ("SRR9000003", 50_000, 13, (0.9, 0.8)))


def rc(s):
    return s.translate(COMP)[::-1]


def azar(rng, n, gc=0.42):
    p = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
    return "".join(rng.choices("ACGT", weights=p, k=n))


def escribir_fasta(h, nombre, seq):
    h.write(f">{nombre}\n")
    for j in range(0, len(seq), 80):
        h.write(seq[j:j + 80] + "\n")


def main(out, seed=7):
    out = pathlib.Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)
    largos = {"NC_DEMO1.1": 400_000, "NC_DEMO2.1": 250_000, "NC_DEMO3.1": 120_000}
    crom = {c: list(azar(rng, n)) for c, n in largos.items()}
    mito = azar(rng, 16_000, gc=0.38)
    ocupado = []

    def lugar(n):
        while True:
            c = rng.choice(list(crom))
            p = rng.randrange(1000, len(crom[c]) - n - 1000)
            if all(c != c2 or p + n + 500 < p2 or p2 + n2 + 500 < p for c2, p2, n2 in ocupado):
                ocupado.append((c, p, n))
                return c, p

    def poner(c, p, s):
        crom[c][p:p + len(s)] = list(s)

    # horquillas: tallo de 30 + lazo de 12 + complemento del tallo
    mirnas = []
    for i in range(20):
        tallo = azar(rng, 30, gc=0.5)
        pre = tallo + azar(rng, 12, gc=0.3) + rc(tallo)
        c, p = lugar(len(pre) + 40)
        poner(c, p + 20, pre if rng.choice("+-") == "+" else rc(pre))
        mirnas.append({"id": f"demo-mir-{i + 1}", "m5": pre[2:24], "m3": pre[48:70],
                       "lazo": pre[24:46], "ab": int(rng.lognormvariate(6.6, 0.9))})
    clusters = []
    for _ in range(15):
        s = azar(rng, 400)
        c, p = lugar(400)
        poner(c, p, s)
        clusters.append({"s": s, "ab": int(rng.lognormvariate(6.2, 0.7))})
    trna = azar(rng, 70, gc=0.55)
    for _ in range(30):
        c, p = lugar(70)
        poner(c, p, trna if rng.random() < .5 else rc(trna))
    rrna = azar(rng, 2000, gc=0.55)
    c, p = lugar(2000)
    poner(c, p, rrna)

    gen = {c: "".join(v) for c, v in crom.items()}
    with open(out / "genoma.fna", "w") as h:
        for c, s in gen.items():
            escribir_fasta(h, f"{c} Demo organismo cromosoma {c[-3]}", s)
        escribir_fasta(h, "NC_DEMOMT.1 Demo organismo mitochondrion, complete genome", mito)
    (out / "rrna.fasta").write_text(f">rRNA_demo\n{rrna}\n")
    with open(out / "maduros.fa", "w") as h:
        for m in mirnas[:14]:
            h.write(f">{m['id']}-5p\n{m['m5'].replace('T', 'U')}\n")

    todo = "".join(gen.values())

    def libreria(run, n, semilla, escala):
        r = random.Random(semilla)
        ins = []
        for m in mirnas:
            for _ in range(int(m["ab"] * escala[0] * r.uniform(.6, 1.4))):
                x = r.random()
                if x < .80:     # 5p, con isomiRs en el 3' y alguno corrido en el 5'
                    ins.append(m["m5"][:r.choice([21, 22, 22, 22, 23])] if r.random() < .9
                               else m["m5"][1:22])
                elif x < .95:   # el brazo 3' (star)
                    ins.append(m["m3"][:r.choice([21, 22])])
                else:           # el lazo
                    ins.append(m["lazo"])
        for cl in clusters:
            for _ in range(int(cl["ab"] * escala[1] * r.uniform(.5, 1.5))):
                L = r.choice([24, 24, 24, 23, 21, 22])
                p = r.randrange(0, 400 - L)
                s = cl["s"][p:p + L]
                ins.append(s if r.random() < .5 else rc(s))
        ins += [trna[:r.choice([32, 33, 34])] for _ in range(int(n * .04))]
        for _ in range(int(n * .10)):
            L = r.randint(18, 40)
            p = r.randrange(0, len(rrna) - L)
            ins.append(rrna[p:p + L])
        for _ in range(int(n * .03)):
            L = r.randint(18, 35)
            p = r.randrange(0, len(mito) - L)
            ins.append(mito[p:p + L])
        for _ in range(int(n * .03)):              # fondo disperso: degradación
            L = r.randint(15, 45)
            p = r.randrange(0, len(todo) - L)
            s = todo[p:p + L]
            ins.append(s if r.random() < .5 else rc(s))
        ins += [azar(r, r.randint(0, 8)) for _ in range(int(n * .05))]   # dímeros
        r.shuffle(ins)
        sin_ad = int(n * .03)                      # inserto más largo que el read
        with open(out / f"{run}.fq", "w") as h:
            for i, s in enumerate(ins):
                read = (s + RA3 + COLA)[:50]
                h.write(f"@{run}.{i + 1}\n{read}\n+\n{'I' * len(read)}\n")
            for j in range(sin_ad):
                p = r.randrange(0, len(todo) - 60)
                h.write(f"@{run}.{len(ins) + j + 1}\n{todo[p:p + 50]}\n+\n{'I' * 50}\n")
        return len(ins) + sin_ad

    for run, n, sem, esc in LIBRERIAS:
        print(f"   {run}: {libreria(run, n, sem, esc)} reads")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
