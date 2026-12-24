"""Pravi tabele, podatke za grafikone i slike polja u izvestaj/gen i izvestaj/images."""
import array, csv, struct, zlib
G, I = "izvestaj/gen/", "izvestaj/images/"
S = {}
for r in csv.DictReader(open("results/sazetak.csv")):
    S[r["eksperiment"], r["kernel"], int(r["nx"]), int(r["ny"]), r["oznaka"]] = r
def med(*k): return float(S[k]["medijana"])
def num(x, d=1): return f"{x:.{d}f}".replace(".", "{,}")
def save(name, text): open(G + name, "w").write(text)
def plot(style, pts): return f"\\addplot[{style}] coordinates {{" + " ".join(f"({x},{y:.4g})" for x, y in pts) + "};\n"
def table(name, cols, head, rows):
    save(name, "\\begin{tabular}{@{}" + cols + "@{}}\n\\toprule\n" + " & ".join(head) +
         " \\\\ \\midrule\n" + "".join(" & ".join(r) + " \\\\\n" for r in rows) + "\\bottomrule\n\\end{tabular}\n")

SIZES = [(128, 32), (256, 64), (512, 128), (1024, 512), (2048, 1024)]
KERN = ["aos", "scalar", "auto", "avx2", "avx2u", "avx2nt"]
BIG, SMALL = (2048, 1024), (512, 128)
mb = lambda s: s[0] * s[1] * 144 / 1e6
save("simd.tex", "".join(plot(c, [(round(mb(s), 2), med("simd", "-", *s, k)) for s in SIZES]) + f"\\addlegendentry{{\\texttt{{{k}}}}}\n"
     for c, k in (("c1", "avx2"), ("c2", "scalar"), ("c3", "auto"), ("c4", "avx2nt"), ("c5", "aos"))))
table("simd_tab.tex", "lr" + "r" * 6, ["Мрежа", "MB"] + [f"\\texttt{{{k}}}" for k in KERN],
      [[f"${s[0]}\\times{s[1]}$", f"${num(mb(s))}$"] + [f"${num(med('simd', '-', *s, k))}$" for k in KERN] for s in SIZES])
for name, s in (("mala", SMALL), ("velika", BIG)):
    out, rows = "", []
    for c, e, ws, lab in (("c1", "omp", (1, 2, 4, 8, 16), "OpenMP"), ("c2", "mpi", (1, 2, 4, 8), "MPI")):
        b = med(e, "avx2", *s, "1")
        out += plot(c, [(w, med(e, "avx2", *s, str(w)) / b) for w in ws]) + f"\\addlegendentry{{{lab}}}\n"
    save(f"skal_{name}.tex", out)
    base = med("simd", "-", *s, "scalar")
    for w in (1, 2, 4, 8, 16):
        r = [str(w)]
        for e in ("omp", "mpi"):
            if (e, "avx2", *s, str(w)) not in S:
                r += ["\\textendash"] * 4; continue
            m, m1 = med(e, "avx2", *s, str(w)), med(e, "avx2", *s, "1")
            r += [f"${num(m)}$", f"${num(m / m1, 2)}$", f"${num(100 * m / m1 / w, 0)}$", f"${num(m / base, 2)}$"]
        rows.append(r)
    table(f"skal_{name}_tab.tex", "r" + "r" * 8, ["$p$"] + ["MLUPS", "$S$", "$E$ [\\%]", "$S_{uk}$"] * 2, rows)
table("sched.tex", "lrr", ["Распоређивање", "$512\\times128$", "$2048\\times1024$"],
      [[f"\\texttt{{{k}}}"] + [f"${num(med('sched', 'avx2', *s, k))}$" for s in (SMALL, BIG)]
       for k in ("static", "static,1", "dynamic,1", "dynamic,16", "guided")])
table("hibrid.tex", "lrr", ["Процеси $\\times$ нити", "$512\\times128$", "$2048\\times1024$"],
      [[n] + [f"${num(med(*k, *s, o))}$" for s in (SMALL, BIG)] for n, k, o in
       (("$1\\times8$ (OpenMP)", ("omp", "avx2"), "8"), ("$2\\times4$", ("hibrid", "avx2"), "2x4"),
        ("$4\\times2$", ("hibrid", "avx2"), "4x2"), ("$8\\times1$ (MPI)", ("mpi", "avx2"), "8"))])
rows = []
for w in (1, 2, 4, 8):
    s = (512, 64 * w); r = [str(w), f"${s[0]}\\times{s[1]}$", f"${num(mb(s))}$"]
    for e in ("slabo_omp", "slabo_mpi"):
        m = med(e, "avx2", *s, str(w)); m1 = med(e, "avx2", 512, 64, "1")
        r += [f"${num(m)}$", f"${num(100 * m / m1 / w, 0)}$"]
    rows.append(r)
table("slabo.tex", "rlrrrrr", ["$p$", "Мрежа", "MB", "OpenMP", "$E$ [\\%]", "MPI", "$E$ [\\%]"], rows)
bw = {(r["upis"], r["niti"]): float(r["GB_s"]) for r in csv.DictReader(open("results/propusni_opseg.csv"))}
table("opseg.tex", "rrrrr", ["Нити", "Обичан [GB/s]", "Мимо кеша [GB/s]", "$P_{max}$ [MLUPS]", "Измерено [MLUPS]"],
      [[t, f"${num(bw['obican', t])}$", f"${num(bw['streaming', t])}$", f"${num(bw['obican', t] * 1000 / 216)}$",
        f"${num(med('omp', 'avx2', *BIG, t))}$"] for t in ("1", "2", "4", "8", "16")])
V = list(csv.DictReader(open("results/validacija.csv")))
table("valid.tex", "lrrr", ["", "$C_{D,max}$", "$C_{L,max}$", "$St$"],
      [[f"$D={r['D']}$"] + [f"${num(float(r[k]), n)}$" for k, n in (("cd_max", 2), ("cl_max", 2), ("st", 3))] for r in V]
      + [["Референца \\cite{schaferturek1996}", "$3{,}22$–$3{,}24$", "$0{,}99$–$1{,}01$", "$0{,}295$–$0{,}305$"]])
T = list(csv.DictReader(open("results/test.csv")))
table("test.tex", "lr", ["Верзија", "Највећа разлика"], [[r["verzija"].replace(" x ", " $\\times$ "),
      "0" if float(r["najveca_razlika"]) == 0 else "$%s\\cdot10^{%d}$" % (num(float(r["najveca_razlika"].split("e")[0])), int(r["najveca_razlika"].split("e")[1]))] for r in T])
F = [(int(r["korak"]), float(r["cl"])) for r in csv.DictReader(open("results/sile_D40.csv"))]
F = [(s / 600, c) for s, c in F if s >= 1000 and s % 200 == 0]     # t*Usr/D, D/Usr = 600 koraka
save("cl.tex", "\\addplot[s1, mark=none, line width=0.8pt] coordinates {" + " ".join(f"({a:.2f},{b:.4f})" for a, b in F) + "};\n")

# slike polja iz build/polje.bin (880 x 166; rho, ux, uy)
NX, NY = 880, 166
a = array.array("d"); a.frombytes(open("build/polje.bin", "rb").read())
def at(x, y, c): return a[3 * (y * NX + x) + c]
def lerp(stops, t):
    t = min(max(t, 0), 1) * (len(stops) - 1); i = min(int(t), len(stops) - 2); f = t - i
    return bytes(round(p + (q - p) * f) for p, q in zip(stops[i], stops[i + 1]))
hx = lambda s: tuple(int(s[i:i + 2], 16) for i in (0, 2, 4))
SEQ = [hx(h) for h in ("cce3fd", "84b9f3", "338ced", "1b64be", "0e3d7e")]
DIV = [hx(h) for h in ("0e3d7e", "338ced", "efefef", "f47230", "8a3410")]
def png(name, color):
    raw = b"".join(b"\0" + b"".join(color(x, y) for x in range(NX)) for y in range(NY - 1, -1, -1))
    ch = lambda t, d: struct.pack(">I", len(d)) + t + d + struct.pack(">I", zlib.crc32(t + d))
    open(I + name, "wb").write(b"\x89PNG\r\n\x1a\n" + ch(b"IHDR", struct.pack(">IIBBBBB", NX, NY, 8, 2, 0, 0, 0))
                               + ch(b"IDAT", zlib.compress(raw, 9)) + ch(b"IEND", b""))
DARK = bytes(hx("191919"))
solid = lambda x, y: at(x, y, 0) == 0
png("brzina.png", lambda x, y: DARK if solid(x, y) else lerp(SEQ, (at(x, y, 1) ** 2 + at(x, y, 2) ** 2) ** .5 / 0.2))
def vort(x, y):
    if solid(x, y): return DARK
    if x in (0, NX - 1) or any(solid(x + i, y + j) for i, j in ((1, 0), (-1, 0), (0, 1), (0, -1))): return bytes(DIV[2])
    w = (at(x + 1, y, 2) - at(x - 1, y, 2) - at(x, y + 1, 1) + at(x, y - 1, 1)) / 2
    return lerp(DIV, 0.5 + w / 0.02)
png("vrtloznost.png", vort)
