/* Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0 */
/* Exercise the public C calls used by MuJoCo mesh compilation. */
#include <libqhull_r/qhull_ra.h>
#include <fenv.h>
#include <stdint.h>
#include <string.h>

static void bits(double value) {
    uint64_t raw;
    memcpy(&raw, &value, sizeof(raw));
    printf(" %016llx", (unsigned long long)raw);
}

static int hull(double *points, int count, char *command) {
    qhT state, *qh = &state;
    FILE *errors = tmpfile();
    if (!errors) return 1;
    qh_zero(qh, errors);
    qh_init_A(qh, stdin, stdout, errors, 0, NULL);
    feclearexcept(FE_ALL_EXCEPT);
    int code = setjmp(qh->errexit);
    qh->NOerrexit = False;
    printf("status %d\n", code);
    if (!code) {
        qh_initflags(qh, command);
        qh_init_B(qh, points, count, 3, False);
        qh_qhull(qh);
        qh_triangulate(qh);
        qh_vertexneighbors(qh);
        printf("hull %d %d\n", qh->num_vertices, qh->num_facets);
        vertexT *vertex;
        facetT *facet, **facetp;
        FORALLvertices {
            printf("v %d", qh_pointid(qh, vertex->point));
            FOREACHfacet_(vertex->neighbors) printf(" %d", facet->id);
            puts("");
        }
        vertexT **vertexp;
        FORALLfacets {
            printf("f %d", facet->id);
            FOREACHvertex_(facet->vertices) printf(" %d", qh_pointid(qh, vertex->point));
            for (int i = 0; i < 3; ++i) bits(facet->normal[i]);
            bits(facet->offset);
            puts("");
        }
    }
    printf("fp exceptions %d\n", fetestexcept(FE_DIVBYZERO | FE_INVALID));
    qh->NOerrexit = True;
    qh_freeqhull(qh, !qh_ALL);
    int curlong, totlong;
    qh_memfreeshort(qh, &curlong, &totlong);
    printf("cleanup %d %d\n", curlong, totlong);
    fclose(errors);
    return curlong || totlong;
}

int main(void) {
    double tetra[] = {0,0,0, 1,0,0, 0,1,0, 0,0,1};
    double cube[] = {0,0,0, 0,0,1, 0,1,0, 0,1,1, 1,0,0, 1,0,1, 1,1,0, 1,1,1};
    double cloud[3*64], plane[] = {0,0,0, 1,0,0, 0,1,0, 1,1,0, .1,.2,0};
    double line[] = {0,0,0, 1,0,0, 2,0,0, 3,0,0, 4,0,0};
    unsigned x = 1729;
    for (int i = 0; i < 192; ++i) {
        x = 1664525u*x + 1013904223u;
        cloud[i] = (double)(x >> 8) / 16777216.0;
    }
    char full[] = "qhull Qt";
    char limited[] = "qhull Qt Q9 TA4";
    return hull(tetra, 4, full) || hull(cube, 8, full)
        || hull(cloud, 64, full) || hull(cloud, 64, limited)
        || hull(plane, 5, full) || hull(line, 5, full);
}
