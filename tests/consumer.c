/* Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0 */
#define _GNU_SOURCE
#include <libqhull_r/qhull_ra.h>
#include <dlfcn.h>
#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>

int main(void) {
    const char *expected = getenv("QHULL_EXPECT_LIBRARY");
    if (expected) {
        Dl_info info;
        if (!dladdr((void *)qh_new_qhull, &info)) return 12;
        char *found = realpath(info.dli_fname, NULL);
        char *wanted = realpath(expected, NULL);
        int same = found && wanted && !strcmp(found, wanted);
        free(found); free(wanted);
        if (!same) return 13;
    }
    coordT points[] = {0,0,0, 1,0,0, 0,1,0, 0,0,1, 0.1,0.1,0.1};
    for (int i = 0; i < 3; ++i) {
        qhT state, *qh = &state;
        QHULL_LIB_CHECK
        qh_zero(qh, stderr);
        char command[] = "qhull Qt";
        int code = qh_new_qhull(qh, 3, 5, points, False, command, NULL, stderr);
        if (code) return code;
        qh_getarea(qh, qh->facet_list);
        if (qh->num_vertices != 4 || qh->num_facets != 4 ||
            fabs(qh->totvol - 1.0/6.0) > 1e-13) return 10;
        coordT outside[] = {2.0, 2.0, 2.0};
        coordT inside[] = {0.1, 0.1, 0.1};
        realT dist = 0.0;
        boolT isoutside = True;
        if (!qh_findbestfacet(qh, outside, True, &dist, NULL) || dist <= 0.0) return 14;
        if (!qh_findbestfacet(qh, inside, True, &dist, &isoutside) || dist >= 0.0 || isoutside) return 15;
        printf("%d %d %.15g\n", qh->num_vertices, qh->num_facets, qh->totvol);
        qh_freeqhull(qh, !qh_ALL);
        int curlong, totlong;
        qh_memfreeshort(qh, &curlong, &totlong);
        if (curlong || totlong) return 11;
    }
    return 0;
}
