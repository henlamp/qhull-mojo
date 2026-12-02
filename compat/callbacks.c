/* Mojo port: henlamp.
 * Copyright (c) 1993-2020 C.B. Barber and The Geometry Center.
 * SPDX-License-Identifier: LicenseRef-Qhull */
#include "qhull_ra.h"

extern void *qhm_default_malloc(size_t);
extern void qhm_default_free(void *);
extern void qhm_default_exit(int);
extern int qhm_compat_run_native(qhT *, int, int, coordT *, boolT, char *, FILE *);
extern void qh_rboxpoints2(qhT *, char *, double **);

/* Original Qhull permits these functions to be replaced by static consumers. */
__attribute__((weak)) void *qh_malloc(size_t n) { return qhm_default_malloc(n); }
__attribute__((weak)) void qh_free(void *p) { qhm_default_free(p); }
__attribute__((weak)) void qh_exit(int code) { qhm_default_exit(code); abort(); }

/* Foreign callbacks may longjmp. Only the optional compatibility ABI needs
 * these barriers; the native library does not link this translation unit. */
int qhm_compat_run(qhT *qh, int dim, int n, coordT *points, boolT ismalloc,
                   char *command, FILE *out) {
    int code = setjmp(qh->errexit);
    if (!code)
        code = qhm_compat_run_native(qh, dim, n, points, ismalloc, command, out);
    qh->NOerrexit = True;
    return code;
}

int qhm_compat_rboxpoints(qhT *qh, char *command) {
    double *volatile simplex = NULL;
    int code = setjmp(qh->rbox_errexit);
    if (!code)
        qh_rboxpoints2(qh, command, (double **)&simplex);
    if (simplex)
        qh_free(simplex);
    return code;
}
