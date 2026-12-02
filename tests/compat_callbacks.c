/* Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0 */
#include <libqhull_r/qhull_ra.h>
#include <stdarg.h>
#include <stdlib.h>

static int hull_messages, rbox_messages, allocations, frees, reject_hull, reject_rbox, fail_allocation;
static void *owned[4096];

/* Deliberately override a subset: qh_exit and qh_fprintf_stderr remain defaults. */
void *qh_malloc(size_t size) {
    if (fail_allocation) {
        fail_allocation = 0;
        return NULL;
    }
    void *p = malloc(size);
    if (p) {
        if (allocations >= 4096) abort();
        owned[allocations++] = p;
    }
    return p;
}
void qh_free(void *p) {
    if (p) for (int i = 0; i < allocations; ++i)
        if (owned[i] == p) {
            owned[i] = NULL;
            ++frees;
            break;
        }
    free(p);
}
void qh_fprintf(qhT *qh, FILE *fp, int code, const char *fmt, ...) {
    ++hull_messages;
    if (reject_hull && code >= 9000 && qh && !qh->NOerrexit) {
        reject_hull = 0;
        qh_errexit(qh, qh_ERRinput, NULL, NULL);
    }
    if (fp) {
        va_list args;
        va_start(args, fmt);
        vfprintf(fp, fmt, args);
        va_end(args);
    }
}
void qh_fprintf_rbox(qhT *qh, FILE *fp, int code, const char *fmt, ...) {
    (void)fp; (void)code;
    char text[1024];
    va_list args;
    va_start(args, fmt);
    vsnprintf(text, sizeof(text), fmt, args);
    va_end(args);
    ++rbox_messages;
    if (reject_rbox) {
        reject_rbox = 0;
        qh_errexit_rbox(qh, qh_ERRinput);
    }
}

static int failed_long_allocation(qhT *qh) {
    int outstanding = qh->qhmem.cntlong - qh->qhmem.freelong;
    int bytes = qh->qhmem.totlong;
    qh->NOerrexit = False;
    int code = setjmp(qh->errexit);
    if (!code) {
        fail_allocation = 1;
        (void)qh_memalloc(qh, qh->qhmem.LASTsize + 8);
    }
    int failed = code != qh_ERRmem || fail_allocation ||
        qh->qhmem.cntlong - qh->qhmem.freelong != outstanding || qh->qhmem.totlong != bytes;
    fail_allocation = 0;
    return failed;
}

static int hull(int reject, int reject_allocation) {
    qhT state, *qh = &state;
    coordT points[] = {0,0,0, 1,0,0, 0,1,0, 0,0,1};
    char command[] = "qhull Qt i";
    FILE *io = tmpfile();
    if (!io) return 1;
    qh_zero(qh, io);
    reject_hull = reject;
    int code = qh_new_qhull(qh, 3, 4, points, False, command, io, io);
    int expected = reject ? qh_ERRinput : 0;
    int failed = code != expected || (!reject && qh->num_vertices != 4);
    if (!failed && reject_allocation) failed = failed_long_allocation(qh);
    qh_freeqhull(qh, !qh_ALL);
    int remaining, bytes;
    qh_memfreeshort(qh, &remaining, &bytes);
    fclose(io);
    return failed || remaining || bytes || reject_hull;
}

static int rbox(int reject) {
    qhT state, *qh = &state;
    char command[] = "rbox c D3";
    qh_zero(qh, stderr);
    reject_rbox = reject;
    int code = qh_rboxpoints(qh, command);
    return code != (reject ? qh_ERRinput : 0) || reject_rbox;
}

static int partial_memory(void) {
    qhT state, *qh = &state;
    int allocations_before = allocations, frees_before = frees;
    qh_zero(qh, stderr);
    /* A failed initialization may leave tables even before qh_memsetup. */
    qh->qhmem.sizetable = qh_malloc(sizeof(int));
    qh->qhmem.freelists = qh_malloc(sizeof(void *));
    qh->qhmem.indextable = qh_malloc(sizeof(int));
    int incomplete = !qh->qhmem.sizetable || !qh->qhmem.freelists || !qh->qhmem.indextable;
    int count, bytes;
    qh_memfreeshort(qh, &count, &bytes);
    return incomplete || count || bytes || qh->qhmem.sizetable || qh->qhmem.freelists || qh->qhmem.indextable ||
        allocations - allocations_before != 3 || frees - frees_before != 3;
}

int main(void) {
    if (hull(0, 0) || hull(1, 0) || rbox(0) || rbox(1) || partial_memory() || hull(0, 1)) return 1;
    if (!hull_messages || !rbox_messages || !allocations || allocations != frees) return 2;
    puts("PASS: replaceable C callbacks and caller error boundaries");
    return 0;
}
