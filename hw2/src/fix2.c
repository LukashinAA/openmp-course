#include <math.h>
#include <stdint.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>

/* Детерминированное случайное число по номеру выборки. */
static double random_at(uint64_t key)
{
    key += UINT64_C(0x9e3779b97f4a7c15);
    key = (key ^ (key >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    key = (key ^ (key >> 27)) * UINT64_C(0x94d049bb133111eb);
    return ((key ^ (key >> 31)) >> 11) * 0x1.0p-53;
}

int main(int argc, char **argv)
{
    long n = (argc > 1) ? atol(argv[1]) : 20000000L;
    long hits = 0;

    double t0 = omp_get_wtime();
    #pragma omp parallel for reduction(+ : hits)
    for (long i = 0; i < n; i++) {
        double x = random_at(2 * (uint64_t)i + 12345);
        double y = random_at(2 * (uint64_t)i + 12346);
        if (y <= exp(-x * x)) hits++;
    }
    double t1 = omp_get_wtime();

    double est = (double)hits / n;
    printf("оценка %.6f (точно 0.746824)\nRESULT %.8f\nTIME %.6f\n", est, est, t1 - t0);
    return 0;
}
