/* Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0 */
#include <libqhull_r/qhull_ra.h>
#include <pthread.h>
#include <math.h>
#include <stdio.h>

enum { THREADS = 4, REPEATS = 100 };

typedef struct { int id, failed; } Worker;

static void *work(void *arg) {
    Worker *worker = arg;
    for (int i = 0; i < REPEATS; ++i) {
        double scale = 1.0 + worker->id + 0.125 * (i % 7);
        coordT points[] = {0,0,0, scale,0,0, 0,scale,0, 0,0,scale,
                           scale/10,scale/10,scale/10};
        qhT state, *qh = &state;
        qh_zero(qh, stderr);
        char command[] = "qhull Qt";
        int code = qh_new_qhull(qh, 3, 5, points, False, command, NULL, stderr);
        if (!code) {
            qh_getarea(qh, qh->facet_list);
            double expected = scale * scale * scale / 6.0;
            if (qh->num_vertices != 4 || qh->num_facets != 4 ||
                fabs(qh->totvol - expected) > 1e-12 * expected)
                worker->failed = 1;
        } else worker->failed = 1;
        qh_freeqhull(qh, !qh_ALL);
        int current, total;
        qh_memfreeshort(qh, &current, &total);
        if (current || total) worker->failed = 1;
        if (worker->failed) return NULL;
    }
    return NULL;
}

int main(void) {
    pthread_t threads[THREADS];
    Worker workers[THREADS];
    int started = 0, failed = 0;
    for (int i = 0; i < THREADS; ++i) {
        workers[i] = (Worker){i, 0};
        if (pthread_create(&threads[i], NULL, work, &workers[i])) { failed = 1; break; }
        ++started;
    }
    for (int i = 0; i < started; ++i) {
        if (pthread_join(threads[i], NULL) || workers[i].failed) failed = 1;
    }
    if (!failed) printf("%d concurrent hulls, no outstanding Qhull allocations\n", THREADS * REPEATS);
    return failed;
}
