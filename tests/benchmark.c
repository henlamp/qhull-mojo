/* Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0 */
#include <libqhull_r/qhull_ra.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>

static double seconds(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + t.tv_nsec * 1e-9;
}

static double sample(uint32_t *state) {
    *state = *state * UINT32_C(1664525) + UINT32_C(1013904223);
    return (double)(*state >> 8) / 8388608.0 - 1.0;
}

int main(void) {
    const int dimensions[] = {2, 3, 5};
    const int counts[] = {10000, 10000, 400};
    for (int k = 0; k < 3; ++k) {
        int dim = dimensions[k], count = counts[k];
        double *points = malloc((size_t)dim * count * sizeof(double));
        if (!points) return 1;
        uint32_t seed = 74;
        double samples[7], volume = 0;
        int vertices = 0, facets = 0;
        for (int i = 0; i < dim * count; ++i) points[i] = sample(&seed);
        for (int rep = -1; rep < 7; ++rep) {
            double start = seconds();
            for (int iteration = 0; iteration < 8; ++iteration) {
                qhT state, *qh = &state;
                qh_zero(qh, stderr);
                char command[] = "qhull Qt";
                if (qh_new_qhull(qh, dim, count, points, False, command, NULL, stderr)) return 2;
                qh_getarea(qh, qh->facet_list);
                if (iteration == 0 && rep == -1) {
                    volume = qh->totvol;
                    vertices = qh->num_vertices;
                    facets = qh->num_facets;
                } else if (vertices != qh->num_vertices || facets != qh->num_facets ||
                           fabs(volume - qh->totvol) > 1e-12 * fabs(volume)) return 3;
                qh_freeqhull(qh, !qh_ALL);
                int remaining, bytes;
                qh_memfreeshort(qh, &remaining, &bytes);
                if (remaining || bytes) return 4;
            }
            if (rep >= 0) samples[rep] = (seconds() - start) / 8.0;
        }
        free(points);
        for (int i = 1; i < 7; ++i) {
            double value = samples[i];
            int j = i;
            while (j > 0 && samples[j - 1] > value) { samples[j] = samples[j - 1]; --j; }
            samples[j] = value;
        }
        printf("%d %d %d %d %.17g %.9g\n", dim, count, vertices, facets, volume, samples[3]);
    }
    return 0;
}
