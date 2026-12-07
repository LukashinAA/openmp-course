/*
 * Адаптация схемы синхронизации по Tongsheng Geng (2018), листинг 3.1.
 * https://escholarship.org/uc/item/4sn5d067
 * Используются шаг r из ДЗ, физические границы D и общий формат массивов.
 */
static double *external_stencil(int n, int stride, int steps, double r,
                                double *input, double *output)
{
    #pragma omp parallel default(none) shared(n, stride, steps, r, input, output)
    {
        double *source = input, *destination = output;
        const double center = 1.0 - 4.0 * r;
        for (int step = 0; step < steps; step++) {
            #pragma omp for schedule(static) nowait
            for (int i = 1; i < n; i++) {
                for (int j = 1; j < n; j++) {
                    size_t k = (size_t)i * stride + j;
                    destination[k] = center * source[k] + r *
                        (source[k - stride] + source[k + stride] +
                         source[k - 1] + source[k + 1]);
                }
            }
            double *previous = source;
            source = destination;
            destination = previous;
            #pragma omp barrier
        }
    }
    return (steps % 2) ? output : input;
}
