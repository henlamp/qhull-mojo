# Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0
from qhull_mojo import convex_hull
from std.collections import List


def main() raises:
    var points: List[Float64] = [0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1, 0.1, 0.1, 0.1]
    var hull = convex_hull(points, 3)
    if len(hull.vertex_indices) != 4 or hull.facet_count != 4 or len(hull.facet_indices) != 12:
        raise Error("Unexpected tetrahedron topology")
    if abs(hull.volume - 1.0 / 6.0) > 1e-13:
        raise Error("Unexpected tetrahedron volume")
    for index in hull.vertex_indices:
        if index < 0 or index >= 4:
            raise Error("Unexpected hull vertex")
    for index in hull.facet_indices:
        if index < 0 or index >= 4:
            raise Error("Unexpected facet vertex")
    print("Vertices:", len(hull.vertex_indices), "Facets:", hull.facet_count, "Volume:", hull.volume)
