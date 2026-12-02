/* Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0 */
#include <libqhull_r/qhull_ra.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

int main(int argc, char **argv) {
    if (argc < 3) return 2;
    int dim = atoi(argv[1]);
    if (dim < 2 || argc < dim + 2 || (argc - 2) % dim) return 2;
    int count = (argc - 2) / dim;
    coordT *points = malloc((size_t)(argc - 2) * sizeof(*points));
    if (!points) return 2;
    for (int i = 2; i < argc; ++i) {
        uint64_t bits = strtoull(argv[i], NULL, 10);
        memcpy(&points[i - 2], &bits, sizeof bits);
    }
    qhT state, *qh = &state;
    qh_zero(qh, stderr);
    char command[] = "qhull Qt";
    int code = qh_new_qhull(qh, dim, count, points, False, command, NULL, stderr);
    if (!code) {
        code = setjmp(qh->errexit);
        if (!code) {
            qh->NOerrexit = False;
            qh_getarea(qh, qh->facet_list);
            uint64_t area, volume;
            memcpy(&area, &qh->totarea, sizeof area);
            memcpy(&volume, &qh->totvol, sizeof volume);
            printf("%" PRIu64 " %" PRIu64 "\n", area, volume);
        }
        qh->NOerrexit = True;
    }
    qh_freeqhull(qh, !qh_ALL);
    int curlong, totlong;
    qh_memfreeshort(qh, &curlong, &totlong);
    free(points);
    return code ? code : (curlong || totlong ? 3 : 0);
}
