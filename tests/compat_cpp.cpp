/* Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0 */
#include <libqhullcpp/Qhull.h>
#include <libqhullcpp/QhullError.h>
#include <libqhullcpp/QhullUser.h>
#include <libqhullcpp/RboxPoints.h>
#include <cmath>
#include <iostream>

int main() {
    using namespace orgQhull;
    RboxPoints cube("c D3");
    if (cube.count() != 8 || cube.dimension() != 3) return 1;
    Qhull hull(cube, "Qt");
    if (hull.vertexCount() != 8 || hull.facetCount() != 12 ||
        std::abs(hull.volume() - 1.) > 1e-12) return 2;

    RboxPoints cloud("20 D2 t123");
    Qhull diagram(cloud, "v Qbb Qc Qz");
    QhullUser results(diagram.qh());
    diagram.outputQhull("Fi");
    if (results.firstCode() != 9231 || results.numResults() <= 0 ||
        results.numResults() != results.numInts() ||
        results.numResults() != results.numDoubles()) return 3;

    bool rejected_rbox = false, rejected_hull = false, rejected_abi = false;
    try { RboxPoints invalid("10 D0"); }
    catch (const QhullError&) { rejected_rbox = true; }
    try {
        double line[] = {0,0, 1,1, 2,2, 3,3};
        Qhull invalid("", 2, 4, line, "Qt");
    } catch (const QhullError&) { rejected_hull = true; }
    try {
        qh_lib_check(QHULL_LIB_TYPE, sizeof(qhT) + 1, sizeof(vertexT),
                     sizeof(ridgeT), sizeof(facetT), sizeof(setT), sizeof(qhmemT));
    } catch (const std::runtime_error&) { rejected_abi = true; }
    if (!rejected_rbox || !rejected_hull || !rejected_abi) return 4;
    std::cout << "PASS: upstream libqhullcpp Rbox, Qhull, QhullUser and errors\n";
}
