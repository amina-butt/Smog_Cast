#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <windows.h>
#include "smog_common.h"

static double now_s(void) {
    LARGE_INTEGER freq, t;
    QueryPerformanceFrequency(&freq);
    QueryPerformanceCounter(&t);
    return (double)t.QuadPart / (double)freq.QuadPart;
}

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr, "usage: %s <n> <M> <out.txt>\n", argv[0]);
        return 1;
    }
    int n = atoi(argv[1]);
    int M = atoi(argv[2]);
    const char *outpath = argv[3];

    double t0 = now_s();

    Grid g = make_grid(n);
    int W = n + 2;
    size_t N = (size_t)W * W;

    double *C    = (double *)malloc(N * sizeof(double));
    double *Cnew = (double *)malloc(N * sizeof(double));
    double *S    = (double *)malloc(N * sizeof(double));
    double *peak = (double *)malloc(N * sizeof(double));
    if (!C || !Cnew || !S || !peak) { fprintf(stderr, "malloc failed\n"); return 1; }

    FILE *out = fopen(outpath, "w");
    if (!out) { perror("fopen"); return 1; }

    long long prob_sum = 0;
    double inv_dx2 = 1.0 / (g.dx * g.dx);
    double inv_dx  = 1.0 / g.dx;

    for (int m = 0; m < M; ++m) {
        for (size_t k = 0; k < N; ++k) {
            C[k] = CBG;
            Cnew[k] = CBG;
            peak[k] = 0.0;
        }

        for (int h = 0; h < HOURS; ++h) {
            double u, v;
            wind(m, h, &u, &v);
            fill_source(S, n, n, 1, g.dx, h);
            set_ghosts(C,    n, n, 1, 1, h);
            set_ghosts(Cnew, n, n, 1, 1, h);

            for (int s = 0; s < g.steps_per_hour; ++s) {
                for (int j = 1; j <= n; ++j) {
                    for (int i = 1; i <= n; ++i) {
                        size_t k = (size_t)j * W + i;
                        double c  = C[k];
                        double cE = C[k + 1];
                        double cW = C[k - 1];
                        double cN = C[k + W];
                        double cS = C[k - W];

                        double D  = KDIFF * (cE + cW + cN + cS - 4.0 * c) * inv_dx2;
                        double Ax = (u > 0.0) ? u * (c - cW) * inv_dx
                                              : u * (cE - c) * inv_dx;
                        double Ay = (v > 0.0) ? v * (c - cS) * inv_dx
                                              : v * (cN - c) * inv_dx;

                        Cnew[k] = c + g.dt * (D - Ax - Ay - LAMBDA * c + S[k]);
                    }
                }
                double *tmp = C; C = Cnew; Cnew = tmp;
            }

            Stats st;
            stats_zero(&st);
            accum_stats(C, n, n, 1, g.dx, &st);
            write_stats(out, m, h + 1, &st, n, g.dx);

            for (int j = 1; j <= n; ++j)
                for (int i = 1; i <= n; ++i) {
                    size_t k = (size_t)j * W + i;
                    if (C[k] > peak[k]) peak[k] = C[k];
                }
        }

        for (int j = 1; j <= n; ++j)
            for (int i = 1; i <= n; ++i) {
                size_t k = (size_t)j * W + i;
                if (peak[k] > TAU2) prob_sum++;
            }
    }

    fprintf(out, "# prob_sum %lld\n", prob_sum);
    fclose(out);

    double t_end = now_s();
    fprintf(stderr, "n=%d M=%d T_total=%.3f s prob_sum=%lld\n",
            n, M, t_end - t0, prob_sum);

    free(C); free(Cnew); free(S); free(peak);
    return 0;
}