#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <math.h>
#include <inttypes.h>
#include <stdio.h>
#include <time.h>

static uint64_t now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (uint64_t)t.tv_sec * 1000000000 + t.tv_nsec;
}

static void rebase(const uint32_t *restrict levels, size_t len, uint32_t base,
                   uint64_t *restrict out) {
    uint64_t d = base, inv = UINT64_MAX / d;
    for (size_t i = 0; i < len; ++i) {
        uint64_t n = (uint64_t)levels[i] * 100000 + d / 2;
        uint64_t q = ((__uint128_t)n * inv) >> 64;
        out[i] = q + (n - q*d >= d);
    }
}

int main(void) {
    uint32_t cpi[84], bases[1860], strip[713];
    uint64_t out[713];
    size_t nb = 0, ns = 0;
    for (int i = 0; i < 84; ++i) {
        if (scanf("%" SCNu32, &cpi[i]) != 1) return 1;
        cpi[i] *= 100;
    }
    const int lengths[] = {31,28,31,30,31,30,31,31,30,31,30,31};
    for (int i = 0; i < 83; ++i) {
        int m = (i+3)%12, y = 2018+(i+3)/12;
        int n = lengths[m]+(m==1 && y%4==0);
        for (int j = 0; j < n; ++j) {
            uint32_t level = ((n-j)*cpi[i]+j*cpi[i+1]+n/2)/n;
            if (i<60) bases[nb++] = level;
            else strip[ns++] = level;
        }
    }
    for (int run = 0; run < 11; ++run) {
        uint64_t start = now(), sum = 0;
        for (size_t j = 0; j < nb; ++j) {
            rebase(strip, ns, bases[j], out);
            for (size_t i = 0; i < ns; ++i) sum += out[i];
        }
        printf("%" PRIu64 " %" PRIu64 "\n", now()-start, sum);
    }
    double forwards[713], variances[48] = {0};
    for (size_t i = 0; i < ns; ++i) {
        uint32_t base = i < 365 ? bases[nb-365+i] : strip[i-365];
        forwards[i] = (double)strip[i] / base;
    }
    for (int j = 0; j < 48; ++j) {
        for (int k = j; k < j+12; ++k) {
            double r = log((double)cpi[k+1]/cpi[k]);
            variances[j] += r*r;
        }
    }
    for (int run = 0; run < 11; ++run) {
        uint64_t start = now();
        double sum = 0;
        for (int j = 0; j < 48; ++j) {
            double z = sqrt(variances[j]);
            for (size_t i = 0; i < ns; ++i) {
                double f = forwards[i], d = log(f)/z + 0.5*z;
                sum += 0.5*(erfc((d-z)/sqrt(2.0)) - f*erfc(d/sqrt(2.0)));
            }
        }
        printf("%" PRIu64 " %lld\n", now()-start, llround(sum*1e8));
    }
}
