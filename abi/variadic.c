/* Mojo port: henlamp.
 * Copyright (c) 1993-2020 C.B. Barber and The Geometry Center.
 * SPDX-License-Identifier: LicenseRef-Qhull */
#include "qhull_ra.h"
#include <stdarg.h>

#ifdef QHULL_CALLBACKS
#define QH_DEFAULT __attribute__((weak))
#else
#define QH_DEFAULT
#endif

const char qh_version[] = "2020.2.r 2023/01/02";
const char qh_version2[] = "qhull_r 8.1-alpha3 (2020.2.r 2023/01/02)";
const char *mergetypes[] = {"none", "coplanar", "anglecoplanar", "concave",
    "concavecoplanar", "twisted", "flip", "dupridge", "subridge", "vertices",
    "degen", "redundant", "mirror", "coplanarhorizon"};

extern void qhm_print_before(qhT *, FILE *, int, const char *);
extern void qhm_print_after(qhT *, FILE *, int);
extern void qhm_rbox_before(qhT *, FILE *, int);
extern void qhm_stderr_before(FILE *, int);

QH_DEFAULT void qh_fprintf(qhT *qh, FILE *fp, int code, const char *fmt, ...) {
    qhm_print_before(qh, fp, code, fmt);
    va_list args;
    va_start(args, fmt);
    vfprintf(fp, fmt, args);
    va_end(args);
    qhm_print_after(qh, fp, code);
}

QH_DEFAULT void qh_fprintf_rbox(qhT *qh, FILE *fp, int code, const char *fmt, ...) {
    qhm_rbox_before(qh, fp, code);
    va_list args;
    va_start(args, fmt);
    vfprintf(fp, fmt, args);
    va_end(args);
}

QH_DEFAULT void qh_fprintf_stderr(int code, const char *fmt, ...) {
    qhm_stderr_before(stderr, code);
    va_list args;
    va_start(args, fmt);
    vfprintf(stderr, fmt, args);
    va_end(args);
}
