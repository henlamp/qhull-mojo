# Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0
from qhull_mojo import (
    HalfspaceIntersection,
    Hull,
    HullWorkspace,
    convex_hull,
    convex_hulls,
    halfspace_intersection,
    hull_inradius,
)
from std.collections import List
from std.math import sqrt
from std.memory import Pointer


def must_reject(points: List[Float64], dim: Int) raises:
    var rejected = False
    try:
        _ = convex_hull(points, dim)
    except:
        rejected = True
    if not rejected:
        raise Error("Invalid hull was accepted")


def same_hull(a: Hull, b: Hull) raises:
    if a.dimension != b.dimension or a.facet_count != b.facet_count or a.area != b.area or a.volume != b.volume:
        raise Error("Hull measures differ")
    if a.vertex_indices != b.vertex_indices or a.facet_indices != b.facet_indices:
        raise Error("Hull topology differs")


def check_workspace() raises:
    var square: List[Float64] = [0, 0, 2, 0, 2, 2, 0, 2, 1, 1]
    var tetra: List[Float64] = [0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1]
    var ws = HullWorkspace()
    var first = ws.convex_hull(square, 2)
    for _ in range(32):
        same_hull(ws.convex_hull(tetra, 3), convex_hull(tetra, 3))
        same_hull(ws.convex_hull(square, 2), first)
    var larger = square.copy()
    for i in range(127):
        larger.append(Float64(i % 13) / 13.0)
        larger.append(Float64(i % 17) / 17.0)
    same_hull(ws.convex_hull(larger, 2), convex_hull(larger, 2))
    same_hull(ws.convex_hull(square, 2), first)
    var rejected = False
    try:
        _ = ws.convex_hull([0.0, 0.0, 1.0, 1.0, 2.0, 2.0], 2)
    except:
        rejected = True
    if not rejected:
        raise Error("Workspace accepted degenerate points")
    same_hull(ws.convex_hull(square, 2), first)
    var clouds = List[List[Float64]]()
    for i in range(37):
        var points = square.copy()
        points[2] += Float64(i) / 10.0
        clouds.append(points^)
    for workers in [1, 2, 4]:
        var batch = convex_hulls(clouds, 2, workers)
        if len(batch) != len(clouds):
            raise Error("Batch size differs")
        for i in range(len(batch)):
            same_hull(batch[i], convex_hull(clouds[i], 2))
    clouds[3] = [0.0, 0.0, 1.0, 1.0, 2.0, 2.0]
    rejected = False
    try:
        _ = convex_hulls(clouds, 2, 4)
    except:
        rejected = True
    if not rejected:
        raise Error("Batch accepted degenerate points")
    clouds[3] = square.copy()
    same_hull(convex_hulls(clouds, 2, 4)[3], first)
    var empty = List[List[Float64]]()
    if len(convex_hulls(empty, 2, 4)):
        raise Error("Nonempty result for empty batch")
    for workers in [0, 65]:
        rejected = False
        try:
            _ = convex_hulls(clouds, 2, workers)
        except:
            rejected = True
        if not rejected:
            raise Error("Batch accepted an invalid worker count")


def check_batch_dimensions() raises:
    var seed = UInt32(6409)
    for dim in [2, 3, 4, 7]:
        var clouds = List[List[Float64]]()
        var expected = List[Hull]()
        for i in range(65):
            var points = List[Float64]()
            for _ in range((dim + 1 + i % 12) * dim):
                seed = seed * UInt32(1664525) + UInt32(1013904223)
                points.append(Float64(seed >> 8) / 8388608.0 - 1.0)
            expected.append(convex_hull(points, dim))
            clouds.append(points^)
        for workers in [1, 4, 16, 64]:
            var batch = convex_hulls(clouds, dim, workers)
            for i in range(len(expected)):
                same_hull(batch[i], expected[i])


def check_halfspace_and_inradius() raises:
    # 2D unit square [-1, 1]^2: x <= 1, -x <= 1, y <= 1, -y <= 1
    var sq_halfspaces: List[Float64] = [
        1.0, 0.0, -1.0,
        -1.0, 0.0, -1.0,
        0.0, 1.0, -1.0,
        0.0, -1.0, -1.0,
    ]
    var sq = halfspace_intersection(sq_halfspaces, [0.0, 0.0], 2)
    if sq.dimension != 2 or sq.count != 4 or len(sq.intersections) != 8:
        raise Error("Wrong 2D halfspace intersection count")
    for v in range(sq.count):
        var x = sq.intersections[v * 2]
        var y = sq.intersections[v * 2 + 1]
        if abs(abs(x) - 1.0) > 1e-12 or abs(abs(y) - 1.0) > 1e-12:
            raise Error("Wrong 2D halfspace intersection vertex")

    # 3D shifted box [1, 3] x [-2, 2] x [0, 4]
    var box_halfspaces: List[Float64] = [
        1.0, 0.0, 0.0, -3.0,
        -1.0, 0.0, 0.0, 1.0,
        0.0, 1.0, 0.0, -2.0,
        0.0, -1.0, 0.0, -2.0,
        0.0, 0.0, 1.0, -4.0,
        0.0, 0.0, -1.0, 0.0,
    ]
    var box = halfspace_intersection(box_halfspaces, [2.0, 0.0, 2.0], 3)
    if box.dimension != 3 or box.count != 8 or len(box.intersections) != 24:
        raise Error("Wrong 3D halfspace intersection count")
    for v in range(box.count):
        var x = box.intersections[v * 3]
        var y = box.intersections[v * 3 + 1]
        var z = box.intersections[v * 3 + 2]
        for h in range(6):
            var val = (
                box_halfspaces[h * 4] * x
                + box_halfspaces[h * 4 + 1] * y
                + box_halfspaces[h * 4 + 2] * z
                + box_halfspaces[h * 4 + 3]
            )
            if val > 1e-12:
                raise Error("Halfspace intersection vertex violates inequality")

    # Infeasible interior point must raise
    var rejected = False
    try:
        _ = halfspace_intersection(sq_halfspaces, [2.0, 0.0], 2)
    except:
        rejected = True
    if not rejected:
        raise Error("Accepted infeasible interior point")

    # Unbounded halfspace intersection (open +y cone) must raise
    var unbounded: List[Float64] = [
        -1.0, 0.0, -1.0,
        1.0, 0.0, -1.0,
        0.0, -1.0, -1.0,
    ]
    rejected = False
    try:
        _ = halfspace_intersection(unbounded, [0.0, 1.0], 2)
    except:
        rejected = True
    if not rejected:
        raise Error("Accepted unbounded halfspace intersection")

    # 2D square [-1, 1]^2 inradius = 1.0 at origin, 0.5 at (0.5, 0), 0.0 outside/on boundary
    var square_pts: List[Float64] = [-1.0, -1.0, 1.0, -1.0, 1.0, 1.0, -1.0, 1.0]
    if abs(hull_inradius(square_pts, 2) - 1.0) > 1e-12:
        raise Error("Wrong 2D origin inradius")
    if abs(hull_inradius(square_pts, 2, [0.5, 0.0]) - 0.5) > 1e-12:
        raise Error("Wrong 2D shifted inradius")
    if hull_inradius(square_pts, 2, [1.0, 0.0]) != 0.0:
        raise Error("Boundary point must have zero inradius")
    if hull_inradius(square_pts, 2, [2.0, 0.0]) != 0.0:
        raise Error("Outside point must have zero inradius")

    # 6D Ferrari-Canny wrench-space cross-polytope (±e_0 .. ±e_5): exact inradius = 1 / sqrt(6)
    var wrench_pts = List[Float64](length=12 * 6, fill=0.0)
    for axis in range(6):
        wrench_pts[(2 * axis) * 6 + axis] = 1.0
        wrench_pts[(2 * axis + 1) * 6 + axis] = -1.0
    var expected_6d = 1.0 / sqrt(6.0)
    var r6 = hull_inradius(wrench_pts, 6)
    if abs(r6 - expected_6d) > 1e-12:
        raise Error("Wrong 6D Ferrari-Canny inradius")

    # Workspace reuse for hull_inradius + recovery after invalid input
    var ws = HullWorkspace()
    if abs(ws.hull_inradius(wrench_pts, 6) - expected_6d) > 1e-12:
        raise Error("Wrong workspace 6D inradius")
    if abs(ws.hull_inradius(square_pts, 2, [0.25, -0.5]) - 0.5) > 1e-12:
        raise Error("Wrong workspace shifted inradius")
    rejected = False
    try:
        _ = ws.hull_inradius([0.0, 0.0, 1.0, 1.0, 2.0, 2.0], 2)
    except:
        rejected = True
    if not rejected:
        raise Error("Workspace inradius accepted degenerate points")
    if abs(ws.hull_inradius(square_pts, 2) - 1.0) > 1e-12:
        raise Error("Workspace did not recover after degenerate inradius")


def main() raises:
    must_reject([0.0, 0.0], 3)
    must_reject([0.0, 0.0, 1.0, 1.0], 0)
    must_reject([0.0, 0.0, 1.0, 1.0, 2.0, 2.0], 2)
    for pattern in [UInt64(0x7FF8000000000000), UInt64(0x7FF0000000000000),
                    UInt64(0xFFF0000000000000)]:
        var bits = pattern
        var invalid = Pointer(to=bits).unsafe_bitcast[Float64]()[]
        must_reject([0.0, 0.0, 1.0, 0.0, invalid, 1.0], 2)
    # A five-dimensional simplex whose volume is above the Float64 range.
    var extreme = List[Float64](length=30, fill=0.0)
    for i in range(5):
        extreme[(i + 1) * 5 + i] = 1e100
    must_reject(extreme, 5)
    for i in range(5):
        extreme[(i + 1) * 5 + i] = 1e-100
    must_reject(extreme, 5)
    for _ in range(20):
        var points: List[Float64] = [0, 0, 2, 0, 2, 2, 0, 2, 1, 1]
        var hull = convex_hull(points, 2)
        if len(hull.vertex_indices) != 4 or hull.facet_count != 4 or len(hull.facet_indices) != 8:
            raise Error("Wrong square topology")
        if abs(hull.volume - 4.0) > 1e-12 or abs(hull.area - 8.0) > 1e-12:
            raise Error("Wrong square measures")
        for index in hull.vertex_indices:
            if index < 0 or index >= 4:
                raise Error("Wrong square vertex")
    check_workspace()
    check_batch_dimensions()
    check_halfspace_and_inradius()
    print("PASS: Mojo hull ownership, repeated calls, workspaces, batches, halfspaces, inradius and invalid input")
