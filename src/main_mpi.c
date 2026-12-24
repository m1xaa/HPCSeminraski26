/* MPI verzija (i hibridna MPI + OpenMP): podela mreze na trake po y osi.
 * Hibridni rezim se ukljucuje sa OMP_NUM_THREADS > 1. */
#include "lbm.h"
#include <mpi.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>

int main(int argc, char **argv) {
    int prov, rank, size;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &prov);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    params_t p = parse_args(argc, argv);
    kernel_fn k = select_kernel(p.kernel);
    if (p.ny < 2 * size) {
        if (!rank) fprintf(stderr, "Premalo redova za %d procesa\n", size);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    int base = p.ny / size, rem = p.ny % size;
    int rows = base + (rank < rem);
    int y0 = rank * base + (rank < rem ? rank : rem);
    grid_t g;
    grid_alloc(&g, &p, y0, rows);
    #pragma omp parallel for schedule(static)
    for (int y = 0; y < rows + 2; y++) grid_init_row(&g, y);

    int down = rank > 0 ? rank - 1 : MPI_PROC_NULL;
    int up = rank < size - 1 ? rank + 1 : MPI_PROC_NULL;
    int cnt = (int)(3 * g.rs);               /* tri smera, uzastopna u memoriji */
    double wait = 0;

    MPI_Barrier(MPI_COMM_WORLD);
    double t = MPI_Wtime();
    for (int s = 0; s < p.steps; s++) {
        double *src = g.f[s & 1], *dst = g.f[!(s & 1)];
        MPI_Request r[4];
        /* smerovi 3..5 idu navise, 6..8 nanize */
        MPI_Irecv(row(&g, src, 0, 3), cnt, MPI_DOUBLE, down, 0, MPI_COMM_WORLD, &r[0]);
        MPI_Irecv(row(&g, src, rows + 1, 6), cnt, MPI_DOUBLE, up, 1, MPI_COMM_WORLD, &r[1]);
        MPI_Isend(row(&g, src, rows, 3), cnt, MPI_DOUBLE, up, 0, MPI_COMM_WORLD, &r[2]);
        MPI_Isend(row(&g, src, 1, 6), cnt, MPI_DOUBLE, down, 1, MPI_COMM_WORLD, &r[3]);

        /* unutrasnji redovi ne zavise od poruka */
        #pragma omp parallel for schedule(static)
        for (int y = 2; y < rows; y++) step_row(&g, src, dst, y, p.omega, k);

        double w = MPI_Wtime();
        MPI_Waitall(4, r, MPI_STATUSES_IGNORE);
        wait += MPI_Wtime() - w;
        step_row(&g, src, dst, 1, p.omega, k);
        if (rows > 1) step_row(&g, src, dst, rows, p.omega, k);
    }
    t = MPI_Wtime() - t;

    double *f = g.f[p.steps & 1], tmax, mass, m = fluid_mass(&g, f), wsum;
    MPI_Reduce(&t, &tmax, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(&m, &mass, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(&wait, &wsum, 1, MPI_DOUBLE, MPI_SUM, 0, MPI_COMM_WORLD);
    if (!rank) {
        report("mpi", &p, size, omp_get_max_threads(), tmax, mass);
        fprintf(stderr, "cekanje_na_poruke_proc=%.2f\n", 100 * wsum / size / tmax);
    }

    if (p.out) {                             /* svaki proces upisuje svoju traku */
        MPI_File fh;
        if (MPI_File_open(MPI_COMM_WORLD, p.out, MPI_MODE_CREATE | MPI_MODE_WRONLY,
                          MPI_INFO_NULL, &fh) != MPI_SUCCESS)
            MPI_Abort(MPI_COMM_WORLD, 1);
        size_t n = 3 * (size_t)p.nx;
        double *b = malloc(n * rows * sizeof(double));
        if (!b) MPI_Abort(MPI_COMM_WORLD, 1);
        for (int y = 1; y <= rows; y++) row_macro(&g, f, y, b + (y - 1) * n);
        MPI_File_write_at_all(fh, (MPI_Offset)(y0 * n * sizeof(double)), b,
                              (int)(n * rows), MPI_DOUBLE, MPI_STATUS_IGNORE);
        MPI_File_close(&fh);
        free(b);
    }
    grid_free(&g);
    MPI_Finalize();
    return 0;
}
