#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

static uint64_t now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (uint64_t)t.tv_sec * 1000000000 + t.tv_nsec;
}

static double pieces[512][8];
static void init_table(void) {
    for (int i = 0; i < 512; ++i) {
        double x = -(i + 0.5) / 32., *c = pieces[i];
        c[0] = 0.5 * erfc(-x / sqrt(2.));
        c[1] = exp(-0.5 * x * x) / sqrt(2. * acos(-1.));
        for (int j = 2; j < 8; ++j)
            c[j] = (-x * c[j - 1] - (j - 2) * c[j - 2] / (j - 1)) / j;
    }
}
static inline double cdf(double x) {
    if (fabs(x) >= 16.)
        return 0.5 * erfc(-x / sqrt(2.));
    int i = (int)(fabs(x) * 32.);
    const double *c = pieces[i];
    double h = (i + 0.5) / 32. - fabs(x), q = h * h;
    double a = c[0] + h * c[1] + q * (c[2] + h * c[3]);
    double b = c[4] + h * c[5] + q * (c[6] + h * c[7]);
    double y = a + q * q * b;
    return x > 0. ? 1. - y : y;
}

typedef struct {
    size_t n, first, last;
    const double *f, *root, *df, *logs, *sigma;
    double *out;
} Job;

static void *price(void *ptr) {
    const Job *job = ptr;
    size_t n = job->n;
    const double *restrict f = job->f, *restrict root = job->root;
    const double *restrict df = job->df, *restrict logs = job->logs;
    for (size_t a = 0; a < n; a += 1024) {
        size_t b = a + 1024 < n ? a + 1024 : n;
        for (size_t j = job->first; j < job->last; ++j) {
            double s = job->sigma[j], inv = -1. / s;
            double *restrict out = job->out + j * n;
            for (size_t i = a; i < b; ++i) {
                double z = s * root[i], d = logs[i] * inv - z * 0.5;
                double put = z == 0. || !isfinite(inv) ? fmax(1. - f[i], 0.)
                             : !isfinite(z)            ? 1.
                                                       : fmax(cdf(d + z) - f[i] * cdf(d), 0.);
                out[i] = df[i] * put;
            }
        }
    }
    return NULL;
}

int main(int argc, char **argv) {
    if (argc != 4)
        return 1;
    size_t n = strtoul(argv[1], NULL, 10), m = strtoul(argv[2], NULL, 10);
    size_t w = strtoul(argv[3], NULL, 10);
    if (!n || !m || !w || w > m || m > SIZE_MAX / sizeof(double) / 5 ||
        n > SIZE_MAX / sizeof(double) / 5 / m)
        return 1;
    double *x = malloc((4 * n + m) * sizeof(double)), *out = malloc(n * m * sizeof(double));
    Job *jobs = calloc(w, sizeof(Job));
    pthread_t *threads = calloc(w, sizeof(pthread_t));
    if (!x || !out || !jobs || !threads ||
        fread(x, sizeof(double), 3 * n + m, stdin) != 3 * n + m)
        return 1;
    init_table();
    double *root = x + n, *logs = x + 3 * n + m;
    for (size_t i = 0; i < n; ++i) {
        root[i] = sqrt(root[i]);
        logs[i] = log(x[i]) / root[i];
    }
    size_t per = (m + w - 1) / w;
    for (size_t k = 0; k < w; ++k) {
        size_t end = (k + 1) * per;
        jobs[k] =
            (Job){n, k * per, end < m ? end : m, x, root, x + 2 * n, logs, x + 3 * n, out};
    }
    for (int r = 0; r < 11; ++r) {
        uint64_t start = now();
        if (w == 1)
            price(jobs);
        else {
            for (size_t k = 0; k < w; ++k)
                if (pthread_create(threads + k, NULL, price, jobs + k))
                    return 1;
            for (size_t k = 0; k < w; ++k)
                if (pthread_join(threads[k], NULL))
                    return 1;
        }
        printf("%" PRIu64 "\n", now() - start);
    }
    FILE *file = fopen("target/clang.bin", "wb");
    if (!file || fwrite(out, sizeof(double), n * m, file) != n * m || fclose(file))
        return 1;
    free(threads);
    free(jobs);
    free(x);
    free(out);
    return 0;
}
