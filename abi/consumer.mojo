# Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0
"""Opaque C ABI for the owning Mojo hull interface."""
from std.ffi import external_call, c_int
from std.collections import Array
from std.math import isfinite
from std.sys.info import size_of, simd_width_of
from std.memory import Pointer
from qhull import qh_malloc, cstr
from qhull_errors import QhullFailure
from qhull_user import new_qhull, new_qhull_begin, new_qhull_continue
from qhull_global import zero, freeqhull_native, initflags, init_B
from qhull_libqhull import qhull
from qhull_poly2 import check_output
from qhull_io import prepare_output
from qhull_geom import pointid
from qhull_geom2 import getarea, sethalfspace_all, divzero
from qhull_set import set_size
from qhull_mem import mem_freeshort
from refs import CBool, Ref
from structs import Facet, QhT

comptime INT_MAX = 2147483647
comptime INVALID_INPUT: Int32 = -1
comptime ALLOCATION_FAILED: Int32 = -2
comptime CLEANUP_FAILED: Int32 = -3
comptime INVALID_GEOMETRY: Int32 = -4
comptime MAX_WORKERS = 64

@fieldwise_init
struct Record(TrivialRegisterPassable):
    var vertices: Int32
    var facets: Int32
    var facet_index_count: Int32
    var area: Float64
    var volume: Float64
    var indices: Ref[Int32]

    @inline(.always)
    def facet_indices(self) -> Ref[Int32]:
        return self.indices + Int(self.vertices)


@fieldwise_init
struct Workspace(TrivialRegisterPassable):
    var qh: Ref[QhT]
    var coordinates: Ref[Float64]
    var capacity: UInt64
    var errors: Ref[NoneType]
    var command: Ref[UInt8]
    var poisoned: Bool


@export("qhm_free")
def qhm_free(handle: Ref[Record]) abi("C"):
    if handle:
        external_call["free", NoneType](handle[].indices)
        external_call["free", NoneType](handle)


def measure(qh: Ref[QhT]) -> Int32:
    qh[].NOerrexit = False
    var code: Int32 = 0
    try:
        getarea(qh, qh[].facet_list)
    except failure:
        code = failure.code
    qh[].NOerrexit = True
    return code


def copy_topology(qh: Ref[QhT], count: Int32, dim: Int32, geometry: Record) raises QhullFailure -> Bool:
    var nv = 0
    var vertex = qh[].vertex_list
    while vertex and vertex[].next:
        var id = pointid(qh, vertex[].point)
        if nv >= Int(geometry.vertices) or id < 0 or id >= Int64(count):
            return False
        geometry.indices[nv] = Int32(id)
        nv += 1
        vertex = vertex[].next
    var nf = 0
    var facet_indices = geometry.facet_indices()
    var facet = qh[].facet_list
    while facet and facet[].next:
        var members = facet[].vertices
        if nf >= Int(geometry.facets) or set_size(qh, members) != dim:
            return False
        for n in range(Int(dim)):
            var member = members[n]
            if not member:
                return False
            var id = pointid(qh, member[].point)
            if id < 0 or id >= Int64(count):
                return False
            facet_indices[nf * Int(dim) + n] = Int32(id)
        nf += 1
        facet = facet[].next
    return nv == Int(geometry.vertices) and nf == Int(geometry.facets)


def collect(qh: Ref[QhT], count: Int32, dim: Int32, status: Ref[Int32]) raises QhullFailure -> Ref[Record]:
    var area = qh[].totarea
    var volume = qh[].totvol
    if not isfinite(area) or not isfinite(volume) or area <= 0 or volume <= 0:
        status[] = INVALID_GEOMETRY
        return None
    var vertices = qh[].num_vertices
    var facets = qh[].num_facets
    if vertices <= 0 or vertices > count or facets <= 0:
        status[] = INVALID_GEOMETRY
        return None
    if facets > INT_MAX // dim:
        status[] = ALLOCATION_FAILED
        return None
    var handle = external_call["calloc", Ref[Record]](UInt64(1), UInt64(size_of[Record]()))
    if not handle:
        status[] = ALLOCATION_FAILED
        return None
    var facet_index_count = facets * dim
    var indices = external_call["malloc", Ref[Int32]]((UInt64(vertices) + UInt64(facet_index_count)) * 4)
    var geometry = Record(vertices, facets, facet_index_count, area, volume, indices)
    handle[] = geometry
    if not indices:
        status[] = ALLOCATION_FAILED
        qhm_free(handle)
        return None
    try:
        if not copy_topology(qh, count, dim, geometry):
            status[] = INVALID_GEOMETRY
            qhm_free(handle)
            return None
        status[] = 0
        return handle
    except failure:
        qhm_free(handle)
        raise failure


def validate_finite(values: Ref[Float64], size: Int) -> Bool:
    if not values or size <= 0:
        return False
    comptime width = simd_width_of[DType.uint64]()
    comptime exponent = UInt64(0x7FF0000000000000)
    var source = values.of[UInt64]().place()
    var mask = SIMD[DType.uint64, width](exponent)
    var i = 0
    while i + width <= size:
        var bits = source.unsafe_load[width=width, alignment=8](i)
        if (bits & mask).eq(mask).reduce_or():
            return False
        i += width
    for j in range(i, size):
        if (source[unsafe_offset=j] & exponent) == exponent:
            return False
    return True


def validate_points(points: Ref[Float64], count: Int32, dim: Int32) -> Int:
    if not points or dim < 2 or dim > 32 or count <= dim or count > INT_MAX // dim:
        return 0
    var size = Int(count) * Int(dim)
    if not validate_finite(points, size):
        return 0
    return size


@export("qhm_workspace_free")
def qhm_workspace_free(handle: Ref[Workspace]) abi("C"):
    if not handle:
        return
    if handle[].errors:
        _ = external_call["fclose", c_int](handle[].errors)
    external_call["free", NoneType](handle[].command)
    external_call["free", NoneType](handle[].coordinates)
    external_call["free", NoneType](handle[].qh)
    external_call["free", NoneType](handle)


@export("qhm_workspace_create")
def qhm_workspace_create() abi("C") -> Ref[Workspace]:
    var handle = external_call["calloc", Ref[Workspace]](UInt64(1), UInt64(size_of[Workspace]()))
    if not handle:
        return None
    handle[].qh = external_call["malloc", Ref[QhT]](UInt64(size_of[QhT]()))
    handle[].errors = external_call["fopen", Ref[NoneType]](cstr("/dev/null"), cstr("w"))
    handle[].command = external_call["strdup", Ref[UInt8]](cstr("qhull Qt"))
    if not handle[].qh or not handle[].errors or not handle[].command:
        qhm_workspace_free(handle)
        return None
    return handle


def compute_validated(ws: Ref[Workspace], points: Ref[Float64], count: Int32, dim: Int32,
                      size: Int, status: Ref[Int32]) -> Ref[Record]:
    if ws[].poisoned:
        status[] = CLEANUP_FAILED
        return None
    var required = UInt64(size) * 8
    if ws[].capacity < required:
        var capacity = ws[].capacity * 2
        if capacity < required:
            capacity = required
        if capacity > UInt64(INT_MAX) * 8:
            capacity = UInt64(INT_MAX) * 8
        var resized = external_call["realloc", Ref[Float64]](ws[].coordinates, capacity)
        if not resized:
            status[] = ALLOCATION_FAILED
            return None
        ws[].coordinates = resized
        ws[].capacity = capacity
    var command = ws[].command
    var qh = ws[].qh
    var errors = ws[].errors
    var coordinates = ws[].coordinates
    _ = external_call["memcpy", UInt64](coordinates, points, required)
    _ = external_call["memcpy", UInt64](command, cstr("qhull Qt"), UInt64(9))
    var handle = Ref[Record]()
    var initialized = False
    try:
        zero(qh, errors)
        initialized = True
        var code = new_qhull(qh, dim, count, coordinates, False, command, None, errors)
        if code:
            status[] = code
        else:
            code = measure(qh)
            if code:
                status[] = code
            else:
                handle = collect(qh, count, dim, status)
    except failure:
        status[] = failure.code
    if initialized:
        try:
            freeqhull_native(qh, False)
        except failure:
            qhm_free(handle)
            handle = None
            status[] = failure.code
            ws[].poisoned = True
        var curlong = Int32(0)
        var totlong = Int32(0)
        mem_freeshort(qh, curlong, totlong)
        if curlong or totlong:
            qhm_free(handle)
            handle = None
            status[] = CLEANUP_FAILED
            ws[].poisoned = True
    else:
        ws[].poisoned = True
    return handle


@export("qhm_workspace_compute")
def qhm_workspace_compute(ws: Ref[Workspace], points: Ref[Float64], count: Int32, dim: Int32,
                          status: Ref[Int32]) abi("C") -> Ref[Record]:
    status[] = INVALID_INPUT
    var size = validate_points(points, count, dim)
    if not ws or not size:
        return None
    return compute_validated(ws, points, count, dim, size, status)


@export("qhm_compute")
def qhm_compute(points: Ref[Float64], count: Int32, dim: Int32, status: Ref[Int32]) abi("C") -> Ref[Record]:
    status[] = INVALID_INPUT
    var size = validate_points(points, count, dim)
    if not size:
        return None
    var ws = qhm_workspace_create()
    if not ws:
        status[] = ALLOCATION_FAILED
        return None
    var result = compute_validated(ws, points, count, dim, size, status)
    qhm_workspace_free(ws)
    return result


@export("qhm_copy_indices")
def qhm_copy_indices(handle: Ref[Record], vertices: Ref[Int32], facets: Ref[Int32]) abi("C"):
    _ = external_call["memcpy", UInt64](vertices, handle[].indices, UInt64(handle[].vertices) * 4)
    _ = external_call["memcpy", UInt64](facets, handle[].facet_indices(), UInt64(handle[].facet_index_count) * 4)


@fieldwise_init
struct BatchTask(TrivialRegisterPassable):
    var points: Ref[Ref[Float64]]
    var counts: Ref[Int32]
    var results: Ref[Ref[Record]]
    var statuses: Ref[Int32]
    var dimension: Int32
    var count: Int
    var start: Int
    var stride: Int


def run_batch(task: BatchTask):
    var ws = qhm_workspace_create()
    for i in range(task.start, task.count, task.stride):
        var status = task.statuses + i
        var result = Ref[Record]()
        if ws:
            result = qhm_workspace_compute(ws, task.points[i],
                                           task.counts[i], task.dimension, status)
        else:
            status[] = ALLOCATION_FAILED
        task.results[i] = result
    qhm_workspace_free(ws)


def batch_worker(task: Ref[BatchTask]) -> UInt64:
    run_batch(task[])
    return 0


@export("qhm_batch_compute")
def qhm_batch_compute(points: Ref[Ref[Float64]], counts: Ref[Int32], results: Ref[Ref[Record]], statuses: Ref[Int32],
                      dimension: Int32, count: Int, workers: Int) abi("C"):
    if count <= 0:
        return
    var n = min(max(workers, 1), min(count, MAX_WORKERS))
    var serial = BatchTask(points, counts, results, statuses, dimension, count, 0, 1)
    if n == 1:
        run_batch(serial)
        return
    var tasks = external_call["malloc", Ref[BatchTask]](UInt64(n * size_of[BatchTask]()))
    if not tasks:
        run_batch(serial)
        return
    var threads = Array[UInt64, MAX_WORKERS](fill=0)
    for i in range(n):
        tasks[i] = BatchTask(points, counts, results, statuses, dimension, count, i, n)
    var callback: def(Ref[BatchTask]) thin -> UInt64 = batch_worker
    for i in range(1, n):
        if external_call["pthread_create", Int32](Ref(to=threads[i]), UInt64(0), callback, tasks + i):
            threads[i] = 0
            run_batch(tasks[i])
    run_batch(tasks[])
    for i in range(1, n):
        if threads[i] and external_call["pthread_join", Int32](threads[i], UInt64(0)):
            external_call["abort", NoneType]()
    external_call["free", NoneType](tasks)

@export("qhm_vertices")
def qhm_vertices(handle: Ref[Record]) abi("C") -> Int32:
    return handle[].vertices

@export("qhm_facets")
def qhm_facets(handle: Ref[Record]) abi("C") -> Int32:
    return handle[].facets

@export("qhm_area")
def qhm_area(handle: Ref[Record]) abi("C") -> Float64:
    return handle[].area

@export("qhm_volume")
def qhm_volume(handle: Ref[Record]) abi("C") -> Float64:
    return handle[].volume

@export("qhm_vertex")
def qhm_vertex(handle: Ref[Record], i: Int32) abi("C") -> Int32:
    return handle[].indices[Int(i)]

@export("qhm_facet_index")
def qhm_facet_index(handle: Ref[Record], i: Int32) abi("C") -> Int32:
    return handle[].facet_indices()[Int(i)]


@fieldwise_init
struct HalfspaceRecord(TrivialRegisterPassable):
    var count: Int32
    var coord_count: Int32
    var coords: Ref[Float64]


@export("qhm_halfspace_free")
def qhm_halfspace_free(handle: Ref[HalfspaceRecord]) abi("C"):
    if handle:
        external_call["free", NoneType](handle[].coords)
        external_call["free", NoneType](handle)


@export("qhm_halfspace_count")
def qhm_halfspace_count(handle: Ref[HalfspaceRecord]) abi("C") -> Int32:
    return handle[].count


@export("qhm_halfspace_copy")
def qhm_halfspace_copy(handle: Ref[HalfspaceRecord], output: Ref[Float64]) abi("C"):
    _ = external_call["memcpy", UInt64](output, handle[].coords, UInt64(handle[].coord_count) * 8)


def collect_halfspace(qh: Ref[QhT], dim: Int32, feasible: Ref[Float64], status: Ref[Int32]) -> Ref[HalfspaceRecord]:
    var facets = qh[].num_facets
    if facets <= 0 or facets > INT_MAX // dim:
        status[] = INVALID_GEOMETRY
        return None
    var handle = external_call["calloc", Ref[HalfspaceRecord]](UInt64(1), UInt64(size_of[HalfspaceRecord]()))
    if not handle:
        status[] = ALLOCATION_FAILED
        return None
    var coord_count = facets * dim
    var coords = external_call["malloc", Ref[Float64]](UInt64(coord_count) * 8)
    handle[] = HalfspaceRecord(facets, coord_count, coords)
    if not coords:
        status[] = ALLOCATION_FAILED
        qhm_halfspace_free(handle)
        return None
    var nf = 0
    var min_denom = qh[].MINdenom
    var min_denom_1 = qh[].MINdenom_1
    var facet = qh[].facet_list
    while facet and facet[].next:
        if nf >= Int(facets):
            status[] = INVALID_GEOMETRY
            qhm_halfspace_free(handle)
            return None
        var normal = facet[].normal
        var offset = facet[].offset
        if not normal or not isfinite(offset) or offset >= 0.0:
            status[] = INVALID_GEOMETRY
            qhm_halfspace_free(handle)
            return None
        var base = coords + nf * Int(dim)
        if offset < -min_denom:
            for k in range(Int(dim)):
                var val = (normal[k] / -offset) + feasible[k]
                if not isfinite(val):
                    status[] = INVALID_GEOMETRY
                    qhm_halfspace_free(handle)
                    return None
                base[k] = val
        else:
            var zerodiv = CBool(False)
            for k in range(Int(dim)):
                var q = divzero(normal[k], -offset, min_denom_1, zerodiv)
                if zerodiv:
                    status[] = INVALID_GEOMETRY
                    qhm_halfspace_free(handle)
                    return None
                var val = q + feasible[k]
                if not isfinite(val):
                    status[] = INVALID_GEOMETRY
                    qhm_halfspace_free(handle)
                    return None
                base[k] = val
        nf += 1
        facet = facet[].next
    if nf != Int(facets):
        status[] = INVALID_GEOMETRY
        qhm_halfspace_free(handle)
        return None
    status[] = 0
    return handle


@export("qhm_halfspace_compute")
def qhm_halfspace_compute(
    halfspaces: Ref[Float64], count: Int32, dim: Int32, interior: Ref[Float64], status: Ref[Int32]
) abi("C") -> Ref[HalfspaceRecord]:
    status[] = INVALID_INPUT
    var stride = dim + 1
    if not halfspaces or not interior or dim < 2 or dim > 32 or count <= dim or count > INT_MAX // stride:
        return None
    if not validate_finite(halfspaces, Int(count) * Int(stride)) or not validate_finite(interior, Int(dim)):
        return None
    var qh = external_call["malloc", Ref[QhT]](UInt64(size_of[QhT]()))
    var errors = external_call["fopen", Ref[NoneType]](cstr("/dev/null"), cstr("w"))
    var command = external_call["strdup", Ref[UInt8]](cstr("qhull H"))
    if not qh or not errors or not command:
        if errors:
            _ = external_call["fclose", c_int](errors)
        external_call["free", NoneType](command)
        external_call["free", NoneType](qh)
        status[] = ALLOCATION_FAILED
        return None
    var handle = Ref[HalfspaceRecord]()
    var initialized = False
    try:
        zero(qh, errors)
        initialized = True
        var start_code = new_qhull_begin(qh, stride, count, halfspaces, command, None, errors)
        if start_code != new_qhull_continue:
            status[] = start_code if start_code else INVALID_GEOMETRY
        else:
            qh[].NOerrexit = False
            initflags(qh, command)
            var feasible = qh_malloc[Float64](UInt64(dim) * 8)
            if not feasible:
                qh[].NOerrexit = True
                status[] = ALLOCATION_FAILED
            else:
                _ = external_call["memcpy", UInt64](feasible, interior, UInt64(dim) * 8)
                qh[].feasible_point = feasible
                var dual = sethalfspace_all(qh, stride, count, halfspaces, feasible)
                init_B(qh, dual, count, dim, True)
                qhull(qh)
                check_output(qh)
                prepare_output(qh)
                qh[].NOerrexit = True
                handle = collect_halfspace(qh, dim, feasible, status)
    except failure:
        qh[].NOerrexit = True
        status[] = failure.code
    if initialized:
        try:
            freeqhull_native(qh, False)
        except failure:
            qhm_halfspace_free(handle)
            handle = None
            status[] = failure.code
        var curlong = Int32(0)
        var totlong = Int32(0)
        mem_freeshort(qh, curlong, totlong)
        if curlong or totlong:
            qhm_halfspace_free(handle)
            handle = None
            status[] = CLEANUP_FAILED
    _ = external_call["fclose", c_int](errors)
    external_call["free", NoneType](command)
    external_call["free", NoneType](qh)
    return handle


def compute_inradius_validated(
    ws: Ref[Workspace], points: Ref[Float64], count: Int32, dim: Int32, size: Int, center: Ref[Float64], status: Ref[Int32]
) -> Float64:
    if ws[].poisoned:
        status[] = CLEANUP_FAILED
        return 0.0
    var required = UInt64(size) * 8
    if ws[].capacity < required:
        var capacity = ws[].capacity * 2
        if capacity < required:
            capacity = required
        if capacity > UInt64(INT_MAX) * 8:
            capacity = UInt64(INT_MAX) * 8
        var resized = external_call["realloc", Ref[Float64]](ws[].coordinates, capacity)
        if not resized:
            status[] = ALLOCATION_FAILED
            return 0.0
        ws[].coordinates = resized
        ws[].capacity = capacity
    var command = ws[].command
    var qh = ws[].qh
    var errors = ws[].errors
    var coordinates = ws[].coordinates
    _ = external_call["memcpy", UInt64](coordinates, points, required)
    _ = external_call["memcpy", UInt64](command, cstr("qhull"), UInt64(6))
    var radius = 0.0
    var initialized = False
    try:
        zero(qh, errors)
        initialized = True
        var code = new_qhull(qh, dim, count, coordinates, False, command, None, errors)
        if code:
            status[] = code
        else:
            var has_facet = False
            var ok = True
            var max_dist = 0.0
            var facet = qh[].facet_list
            while facet and facet[].next:
                if facet[].has(Facet.FLIPPED) or facet[].has(Facet.VISIBLE):
                    facet = facet[].next
                    continue
                var normal = facet[].normal
                if not normal:
                    ok = False
                    break
                var dist = facet[].offset
                if center:
                    for k in range(Int(dim)):
                        dist += normal[k] * center[k]
                if not isfinite(dist):
                    ok = False
                    break
                if not has_facet or dist > max_dist:
                    max_dist = dist
                    has_facet = True
                facet = facet[].next
            if not ok or not has_facet:
                status[] = INVALID_GEOMETRY
            else:
                radius = -max_dist if max_dist < 0.0 else 0.0
                status[] = 0
    except failure:
        status[] = failure.code
    if initialized:
        try:
            freeqhull_native(qh, False)
        except failure:
            radius = 0.0
            status[] = failure.code
            ws[].poisoned = True
        var curlong = Int32(0)
        var totlong = Int32(0)
        mem_freeshort(qh, curlong, totlong)
        if curlong or totlong:
            radius = 0.0
            status[] = CLEANUP_FAILED
            ws[].poisoned = True
    else:
        ws[].poisoned = True
    return radius


@export("qhm_workspace_inradius")
def qhm_workspace_inradius(
    ws: Ref[Workspace], points: Ref[Float64], count: Int32, dim: Int32, center: Ref[Float64], status: Ref[Int32]
) abi("C") -> Float64:
    status[] = INVALID_INPUT
    var size = validate_points(points, count, dim)
    if not ws or not size:
        return 0.0
    if center and not validate_finite(center, Int(dim)):
        return 0.0
    return compute_inradius_validated(ws, points, count, dim, size, center, status)


@export("qhm_inradius")
def qhm_inradius(
    points: Ref[Float64], count: Int32, dim: Int32, center: Ref[Float64], status: Ref[Int32]
) abi("C") -> Float64:
    status[] = INVALID_INPUT
    var size = validate_points(points, count, dim)
    if not size:
        return 0.0
    if center and not validate_finite(center, Int(dim)):
        return 0.0
    var ws = qhm_workspace_create()
    if not ws:
        status[] = ALLOCATION_FAILED
        return 0.0
    var result = compute_inradius_validated(ws, points, count, dim, size, center, status)
    qhm_workspace_free(ws)
    return result
