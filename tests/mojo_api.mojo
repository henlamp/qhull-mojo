# Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0
from qhull_mojo import Hull, HullWorkspace, convex_hull, convex_hulls
from std.collections import List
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
    print("PASS: Mojo hull ownership, repeated calls, workspaces, batches and invalid input")
