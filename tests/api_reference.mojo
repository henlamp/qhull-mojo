# Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0
from std.collections import List
from std.sys import argv
from std.memory import Pointer
from std.ffi import external_call, c_int
from qhull_mojo import convex_hull


def main() raises:
    var args = argv()
    var dim = Int(args[1])
    var points = List[Float64]()
    var bit_input = args[2] == "--bits"
    for i in range(3 if bit_input else 2, len(args)):
        if bit_input:
            var text = String(args[i])
            var bits = external_call["strtoull", UInt64](text.as_c_string_span(), UInt64(0), c_int(10))
            points.append(Pointer(to=bits).unsafe_bitcast[Float64]()[unsafe_offset=0])
        else:
            points.append(Float64(args[i]))
    var hull = convex_hull(points, dim)
    var area = hull.area
    var volume = hull.volume
    print(hull.dimension, len(hull.vertex_indices), hull.facet_count, area, volume,
          Pointer(to=area).unsafe_bitcast[UInt64]()[unsafe_offset=0],
          Pointer(to=volume).unsafe_bitcast[UInt64]()[unsafe_offset=0])
    for vertex in hull.vertex_indices:
        print(vertex)
    for vertex in hull.facet_indices:
        print(vertex)
