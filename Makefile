CC     = gcc
MPICC  = mpicc
CFLAGS = -std=gnu11 -O3 -march=native -Wall -Wextra
NOVEC  = -fno-tree-vectorize -fno-tree-slp-vectorize
B      = build
OBJ    = $(B)/common.o $(B)/kernel_scalar.o $(B)/kernel_auto.o $(B)/kernel_avx2.o

all: $(B)/lbm_seq $(B)/lbm_aos $(B)/lbm_omp $(B)/lbm_mpi $(B)/stream

$(B):
	mkdir -p $(B)
$(B)/kernel_scalar.o: src/kernel_scalar.c src/kernel_scalar.inc src/lbm.h | $(B)
	$(CC) $(CFLAGS) $(NOVEC) -c $< -o $@
$(B)/kernel_auto.o: src/kernel_auto.c src/kernel_scalar.inc src/lbm.h | $(B)
	$(CC) $(CFLAGS) -c $< -o $@
$(B)/%.o: src/%.c src/lbm.h | $(B)
	$(CC) $(CFLAGS) -c $< -o $@
$(B)/lbm_seq: src/main_seq.c $(OBJ)
	$(CC) $(CFLAGS) $(NOVEC) $^ -o $@ -lm
$(B)/lbm_aos: src/main_aos.c $(OBJ)
	$(CC) $(CFLAGS) $(NOVEC) $^ -o $@ -lm
$(B)/lbm_omp: src/main_omp.c $(OBJ)
	$(CC) $(CFLAGS) -fopenmp $^ -o $@ -lm
$(B)/lbm_mpi: src/main_mpi.c $(OBJ)
	$(MPICC) $(CFLAGS) -fopenmp $^ -o $@ -lm
$(B)/stream: src/stream.c | $(B)
	$(CC) $(CFLAGS) -fopenmp $< -o $@

test: all
	python3 scripts/test.py
bench: all
	python3 scripts/bench.py
clean:
	rm -rf $(B)
.PHONY: all test bench clean
