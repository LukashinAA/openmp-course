#include <math.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>

int main(int argc, char **argv)
{
    long n = (argc > 1) ? atol(argv[1]) : 4000000L;
    int sweeps = (argc > 2) ? atoi(argv[2]) : 20;
    double *u = malloc(n * sizeof *u);
    for (long i = 0; i < n; i++) u[i] = sin(0.01 * i) + ((i * 7919) % 13) * 0.1;

    double t0 = omp_get_wtime();
    for (int s = 0; s < sweeps; s++) {
        /* Порядок обновлений на месте влияет на результат. */
        for (long i = 1; i < n - 1; i++)
            u[i] = 0.25 * u[i - 1] + 0.5 * u[i] + 0.25 * u[i + 1];
    }
    double t1 = omp_get_wtime();

    double cs = 0.0;
    for (long i = 0; i < n; i++) cs += u[i] * (double)(i % 100);
    printf("контрольная сумма %.12e\nRESULT %.12e\nTIME %.6f\n", cs, cs, t1 - t0);
    free(u);
    return 0;
}
