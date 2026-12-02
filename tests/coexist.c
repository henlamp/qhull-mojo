/* Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0 */
#include <dlfcn.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>

int main(int argc, char **argv) {
    if (argc != 3) return 1;
    void *reference = dlopen(argv[1], RTLD_NOW | RTLD_GLOBAL);
    if (!reference) { fprintf(stderr, "%s\n", dlerror()); return 2; }
    void *candidate = dlopen(argv[2], RTLD_NOW | RTLD_LOCAL);
    if (!candidate) { fprintf(stderr, "%s\n", dlerror()); return 3; }
    void *original = dlsym(reference, "qh_new_qhull");
    void *port = dlsym(candidate, "qh_new_qhull");
    if (!original || !port || original == port) return 4;
    void *(*compute)(const double *, int32_t, int32_t, int32_t *) = dlsym(candidate, "qhm_compute");
    void (*release)(void *) = dlsym(candidate, "qhm_free");
    double (*volume)(const void *) = dlsym(candidate, "qhm_volume");
    if (!compute || !release || !volume) return 5;
    double points[] = {0,0,0, 1,0,0, 0,1,0, 0,0,1};
    int32_t status;
    void *hull = compute(points, 4, 3, &status);
    if (!hull || status) return 6;
    int failed = fabs(volume(hull) - 1.0 / 6.0) > 1e-12;
    release(hull);
    dlclose(candidate);
    dlclose(reference);
    if (!failed) puts("PASS: original Qhull and Mojo API coexist");
    return failed;
}
