"""Merenja performansi. Svaka konfiguracija se meri R puta, u isprepletanim
krugovima, da kratkotrajno opterecenje racunara ne pogodi samo jednu od njih.
Rezultat: results/merenja.csv (sva merenja) i results/propusni_opseg.csv."""
import csv, os, subprocess, sys

R = 5
TARGET = 0.25                      # priblizno trajanje jednog merenja [s]
BIG, SMALL = (2048, 1024), (512, 128)

def omp_env(t, sched="static"):
    return {"OMP_NUM_THREADS": str(t), "OMP_SCHEDULE": sched,
            "OMP_PLACES": "cores", "OMP_PROC_BIND": "spread"}

def mpi_cmd(n, t=1):
    ppr = max(1, n // 2)           # dve grupe jezgara sa odvojenim L3 kesom
    return ["mpirun", "-np", str(n), "--map-by", f"ppr:{ppr}:l3cache:PE={t}",
            "--bind-to", "core", "build/lbm_mpi"]

C = []                             # (eksperiment, oznaka, komanda, env, (nx, ny), kernel)
for size in ((128, 32), (256, 64), (512, 128), (1024, 512), BIG):
    for k in ("scalar", "auto", "avx2", "avx2u", "avx2nt"):
        C.append(("simd", k, ["taskset", "-c", "2", "build/lbm_seq"], {}, size, k))
    C.append(("simd", "aos", ["taskset", "-c", "2", "build/lbm_aos"], {}, size, "scalar"))
for size in (BIG, SMALL):
    for k in ("scalar", "avx2", "avx2nt"):
        for t in (1, 2, 4, 8, 16):
            C.append(("omp", str(t), ["build/lbm_omp"], omp_env(t), size, k))
        for n in (1, 2, 4, 8):
            C.append(("mpi", str(n), mpi_cmd(n), {"OMP_NUM_THREADS": "1"}, size, k))
for s in ("static", "static,1", "dynamic,1", "dynamic,16", "guided"):
    for size in (BIG, SMALL):
        C.append(("sched", s, ["build/lbm_omp"], omp_env(8, s), size, "avx2"))
for n, t in ((2, 4), (4, 2)):
    for size in (BIG, SMALL):
        C.append(("hibrid", f"{n}x{t}", mpi_cmd(n, t), omp_env(t), size, "avx2"))
for w in (1, 2, 4, 8):
    C.append(("slabo_omp", str(w), ["build/lbm_omp"], omp_env(w), (512, 64 * w), "avx2"))
    C.append(("slabo_mpi", str(w), mpi_cmd(w), {"OMP_NUM_THREADS": "1"}, (512, 64 * w), "avx2"))

def run(c, steps):
    cmd = c[2] + ["--nx", str(c[4][0]), "--ny", str(c[4][1]), "--steps", str(steps),
                  "--kernel", c[5]]
    r = subprocess.run(cmd, env={**os.environ, **c[3]}, capture_output=True, text=True)
    if r.returncode:
        sys.exit(f"{cmd}\n{r.stderr}")
    f = r.stdout.strip().split(",")
    wait = r.stderr.split("cekanje_na_poruke_proc=")
    return float(f[7]), float(f[8]), float(wait[1].split()[0]) if len(wait) > 1 else ""

bw = []
for t in (1, 2, 4, 8, 16):
    o = subprocess.run(["build/stream"], env={**os.environ, **omp_env(t)},
                       capture_output=True, text=True, check=True).stdout
    bw += [l.split(",") for l in o.split()]
with open("results/propusni_opseg.csv", "w", newline="") as f:
    csv.writer(f).writerows([["upis", "niti", "GB_s"]] + bw)

steps = []
for c in C:                        # broj koraka prema kratkoj probi
    n = max(2, int(2e6 / (c[4][0] * c[4][1])))
    steps.append(max(4, int(n * TARGET / run(c, n)[0])))
with open("results/merenja.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow("eksperiment oznaka kernel nx ny koraci krug vreme mlups cekanje_proc".split())
    for r in range(R):
        for c, s in zip(C, steps):
            t, m, wait = run(c, s)
            w.writerow([c[0], c[1], c[5], *c[4], s, r, t, m, wait])
        print("krug", r + 1, "od", R, flush=True)
