/* Independent rows of the global fit. Keep the peer order and separate
   multiply and add operations. NumPy still reduces each row of residuals. */
#include <stddef.h>
#include <stdint.h>

void project(int n, int count, const int64_t *columns, const double *votes,
             const double *value, const double *weight, double *total,
             double *support, int threads) {
    #pragma omp parallel for num_threads(threads) schedule(static)
    for (int i = 0; i < n; ++i) {
        const size_t row = (size_t)i*n;
        double s = 0, w = 0;
        for (int j = 0; j < count; ++j) {
            size_t k = row + columns[j];
            double v = weight[k]*votes[j];
            s += value[k]*v;
            w += v;
        }
        total[i] = s;
        support[i] = w;
    }
}

static inline double clip(double x, double bound) {
    return x > bound ? bound : x < -bound ? -bound : x;
}

void residual(int n, const double *restrict value, const double *restrict weight,
              const double *restrict base, double *restrict work, double bound, int threads) {
    #pragma omp parallel for num_threads(threads) schedule(static)
    for (size_t k = 0; k < (size_t)n*n; ++k)
        work[k] = weight[k]*clip(value[k]-base[k], bound);
}

void update(int n, const double *restrict value, const double *restrict weight,
            double *restrict base, double *restrict work, const double *offset,
            int blocks, int threads) {
    #pragma omp parallel for num_threads(threads) schedule(static)
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            size_t k = (size_t)i*n+j;
            base[k] += .65*(offset[i]+offset[j]);
            if (blocks)
                work[k] = weight[k]*clip(value[k]-base[k], .12);
        }
    }
}
