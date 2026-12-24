/* Propusni opseg memorije (triad a = b + s*c), sa obicnim i "streaming" upisom.
 * Broj bajtova ukljucuje i ucitavanje odredista kod obicnog upisa. */
#include <immintrin.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>

int main(void) {
    const long n = 12 * 1000 * 1000;          /* 96 MB po nizu */
    double *a = aligned_alloc(64, n * 8), *b = aligned_alloc(64, n * 8);
    double *c = aligned_alloc(64, n * 8);
    if (!a || !b || !c) return 1;
    #pragma omp parallel for schedule(static)
    for (long i = 0; i < n; i++) { a[i] = 0; b[i] = 1; c[i] = 2; }
    for (int nt = 0; nt < 2; nt++) {
        double best = 1e9;
        for (int r = 0; r < 12; r++) {
            double t = omp_get_wtime();
            #pragma omp parallel
            {
                __m256d s = _mm256_set1_pd(3);
                #pragma omp for schedule(static)
                for (long i = 0; i < n / 4; i++) {
                    __m256d v = _mm256_fmadd_pd(s, _mm256_load_pd(c + 4 * i),
                                                _mm256_load_pd(b + 4 * i));
                    if (nt) _mm256_stream_pd(a + 4 * i, v);
                    else    _mm256_store_pd(a + 4 * i, v);
                }
                _mm_sfence();
            }
            t = omp_get_wtime() - t;
            if (t < best) best = t;
        }
        printf("%s,%d,%.2f\n", nt ? "streaming" : "obican", omp_get_max_threads(),
               (nt ? 24.0 : 32.0) * n / best / 1e9);
    }
    fprintf(stderr, "%g\n", a[n / 2]);
    return 0;
}
