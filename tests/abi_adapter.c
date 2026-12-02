/* Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0 */
#include <libqhull_r/qhull_ra.h>
#include <stdint.h>
#include <string.h>

static int callback_count;

static void count_ridge(qhT *qh, FILE *fp, vertexT *v, vertexT *a,
                        setT *centers, boolT unbounded) {
    (void)qh; (void)fp; (void)v; (void)a; (void)centers; (void)unbounded;
    ++callback_count;
}

static int check_callback(void) {
    qhT state, *qh = &state;
    coordT points[] = {0,0, 3,0, 0,3, 3,2, 1,1, 2,1.3};
    char command[] = "qhull v Qbb Qc Qz";
    qh_zero(qh, stderr);
    int code = qh_new_qhull(qh, 2, 6, points, False, command, NULL, stderr);
    if (code) return 1;
    boolT lower;
    int centers;
    setT *vertices = qh_markvoronoi(qh, qh->facet_list, NULL, True, &lower, &centers);
    int expected = qh_printvdiagram2(qh, NULL, NULL, vertices, qh_RIDGEall, False);
    callback_count = 0;
    int actual = qh_printvdiagram2(qh, NULL, count_ridge, vertices, qh_RIDGEall, True);
    qh_settempfree(qh, &vertices);
    qh_freeqhull(qh, !qh_ALL);
    int curlong, totlong;
    qh_memfreeshort(qh, &curlong, &totlong);
    return expected <= 0 || expected != actual || actual != callback_count || curlong || totlong;
}

int main(int argc, char **argv) {
    if (argc == 2 && !strcmp(argv[1], "--null-diagnostic")) {
        qh_fprintf(NULL, NULL, 9000, "missing state");
        return 99;
    }
    qhT state, *qh = &state;
    qh_zero(qh, stderr);
    const char *format = "%d %.4g %s %lu %c %02x %.2f %p %%\n";
    const char *word = "qhull";
    char expected[256];
    snprintf(expected, sizeof(expected), format, -7, 1.25, word, 123UL, 'Q', 15U, -3.5, (void *)qh);

    FILE *out = tmpfile();
    if (!out) return 1;
    qh_fprintf(qh, out, 9000, format, -7, 1.25, word, 123UL, 'Q', 15U, -3.5, (void *)qh);
    qh_fprintf_rbox(qh, out, 9000, format, -7, 1.25, word, 123UL, 'Q', 15U, -3.5, (void *)qh);
    int failed = 0;
    rewind(out);
    char actual[256];
    for (int i = 0; i < 2; ++i)
        if (!fgets(actual, sizeof(actual), out) || strcmp(actual, expected)) failed = 1;
    if (fgetc(out) != EOF) failed = 1;
    fclose(out);

    out = tmpfile();
    if (!out) return 1;
    qh->ANNOTATEoutput = True;
    qh->FLUSHprint = True;
    qh_fprintf(qh, out, 6123, "diagnostic %d\n", 7);
    if (qh->last_errcode != 6123) failed = 1;
    rewind(out);
    if (!fgets(actual, sizeof(actual), out) || strcmp(actual, "[QH6123]diagnostic 7\n"))
        failed = 1;
    fclose(out);
    volatile int jumped = setjmp(qh->rbox_errexit);
    if (jumped == 0) {
        qh_errexit_rbox(qh, 7);
        failed = 1;
    }
    if (jumped != 7) failed = 1;

    failed |= check_callback();
    if (!failed) puts("PASS: native variadic ABI adapter");
    return failed;
}
