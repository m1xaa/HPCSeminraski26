# Paralelizacija simulacije strujanja fluida Lattice Boltzmann metodom

Seminarski rad iz predmeta Računarski sistemi visokih performansi. 2D strujanje oko
kruga u kanalu (D2Q9, Re = 100), u sekvencijalnoj, SIMD, OpenMP i MPI (+ OpenMP) verziji.

![Vrtložnost](izvestaj/images/vrtloznost.png)

Izveštaj: [izvestaj/main.pdf](izvestaj/main.pdf)

## Pokretanje

Potrebni su GCC, Open MPI, Make, Python 3 i procesor sa AVX2 i FMA.

```bash
make          # prevodi sve u build/
make test     # poredi sve verzije sa sekvencijalnom
make bench    # merenja, oko 6 minuta

./build/lbm_seq --nx 2048 --ny 1024 --steps 100 --kernel avx2
OMP_NUM_THREADS=8 ./build/lbm_omp --nx 2048 --ny 1024 --steps 100 --kernel avx2
OMP_NUM_THREADS=1 mpirun -np 8 ./build/lbm_mpi --nx 2048 --ny 1024 --steps 100 --kernel avx2
```

Jezgra (`--kernel`): `scalar`, `auto`, `avx2`, `avx2u` (odmotana petlja), `avx2nt` (upis mimo keša).

## Struktura

- `src/` – izvorni kod: `main_*.c` su verzije, `kernel_*` računska jezgra, `common.c` zajednički deo
- `scripts/` – provera (`test.py`, `validate.py`), merenja (`bench.py`, `summary.py`) i grafici (`figures.py`)
- `results/` – rezultati merenja i provera
- `izvestaj/` – izveštaj u LaTeX-u: `cd izvestaj && latexmk -xelatex -shell-escape main.tex`

Slike i tabele za izveštaj prave se posle merenja (prva komanda traje nekoliko minuta):

```bash
./build/lbm_omp --nx 880 --ny 166 --steps 100000 --kernel avx2 --forces results/sile_D40.csv --out build/polje.bin
python3 scripts/validate.py > results/validacija.csv
python3 scripts/summary.py && python3 scripts/figures.py
```
