"""Provera: sve verzije moraju dati isto polje kao sekvencijalna skalarna."""
import array, os, subprocess, sys, tempfile

ARGS = ["--nx", "403", "--ny", "101", "--steps", "3000"]
TOL = 1e-11

def run(cmd, env=None):
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "f.bin")
        subprocess.run(cmd + ARGS + ["--out", out], check=True,
                       env={**os.environ, **(env or {})}, capture_output=True)
        a = array.array("d")
        with open(out, "rb") as f:
            a.frombytes(f.read())
        return a

def mpi(n):
    return ["mpirun", "--oversubscribe", "-np", str(n), "build/lbm_mpi"]

ref = run(["build/lbm_seq", "--kernel", "scalar"])
assert len(ref) == 3 * 403 * 101 and all(x == x for x in ref)
avx = run(["build/lbm_seq", "--kernel", "avx2"])
K = ["--kernel", "avx2"]
cases = [("AoS", ["build/lbm_aos"], {}, ref, TOL), ("AVX2", None, None, ref, TOL)]
for k in ("auto", "avx2u", "avx2nt"):
    cases.append((k, ["build/lbm_seq", "--kernel", k], {}, ref, TOL))
# Isto jezgro, druga podela posla: rezultat mora biti identican do poslednjeg bita.
for t in (2, 7, 16):
    cases.append((f"OpenMP {t}", ["build/lbm_omp"] + K, {"OMP_NUM_THREADS": str(t)}, avx, 0))
for n in (1, 2, 5, 8):
    cases.append((f"MPI {n}", mpi(n) + K, {"OMP_NUM_THREADS": "1"}, avx, 0))
cases.append(("MPI 2 x OpenMP 4", mpi(2) + K, {"OMP_NUM_THREADS": "4"}, avx, 0))

bad = 0
print("verzija,najveca_razlika,prolaz")
for name, cmd, env, base, tol in cases:
    a = run(cmd, env) if cmd else avx
    diff = max(abs(x - y) for x, y in zip(a, base))
    ok = len(a) == len(base) and diff <= tol
    bad += not ok
    print(f"{name},{diff:.3e},{'da' if ok else 'NE'}")
sys.exit(bad > 0)
