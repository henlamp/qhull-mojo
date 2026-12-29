# Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0
"""Opaque C ABI for the owning Mojo hull interface."""
from std.ffi import external_call, c_int
from std.collections import Array
from std.math import isfinite
from std.sys.info import size_of, simd_width_of
from std.memory import Pointer
from raw import at, load, store
from qhull import f64, flag, i32, ptr, qh_malloc, set_ptr, set_u32, cstr, out_ptr
from qhull_layout import (QH_SIZE, QH_NOerrexit, QH_facet_list, QH_vertex_list,
                          QH_num_vertices, QH_num_facets, QH_totarea, QH_totvol,
                          QH_feasible_point, QH_MINdenom, QH_MINdenom_1,
                          VERTEX_point, VERTEX_next, FACET_next, FACET_vertices,
                          FACET_normal, FACET_offset, FACET_flipped_BIT, FACET_visible_BIT)
from qhull_errors import QhullFailure
from qhull_user import new_qhull, new_qhull_begin, new_qhull_continue
from qhull_global import zero, freeqhull_native, initflags, init_B
from qhull_libqhull import qhull
from qhull_poly2 import check_output
from qhull_io import prepare_output
from qhull_geom import pointid, first_
from qhull_geom2 import getarea, sethalfspace_all, divzero
from qhull_set import set_size
from qhull_mem import mem_freeshort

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
    var indices: UInt64

    @inline(.always)
    def facet_indices(self) -> UInt64:
        return self.indices + UInt64(self.vertices) * 4


@fieldwise_init
struct Workspace(TrivialRegisterPassable):
    var qh: UInt64
    var coordinates: UInt64
    var capacity: UInt64
    var errors: UInt64
    var command: UInt64
    var poisoned: Bool


def record(handle: UInt64) -> Pointer[Record, MutUntrackedOrigin]:
    return at[Record](handle)


def workspace(handle: UInt64) -> Pointer[Workspace, MutUntrackedOrigin]:
    return at[Workspace](handle)


@export("qhm_free")
def qhm_free(handle: UInt64) abi("C"):
    if handle:
        external_call["free", NoneType](record(handle)[].indices)
        external_call["free", NoneType](handle)


def measure(qh: UInt64) -> Int32:
    set_u32(qh, QH_NOerrexit, 0)
    var code: Int32 = 0
    try:
        getarea(qh, ptr(qh, QH_facet_list))
    except failure:
        code = failure.code
    set_u32(qh, QH_NOerrexit, 1)
    return code


def copy_topology(qh: UInt64, count: Int32, dim: Int32, geometry: Record) raises QhullFailure -> Bool:
    var nv = 0
    var vertex = ptr(qh, QH_vertex_list)
    while vertex and ptr(vertex, VERTEX_next):
        var id = pointid(qh, ptr(vertex, VERTEX_point))
        if nv >= Int(geometry.vertices) or id < 0 or id >= Int64(count):
            return False
        store[Int32](geometry.indices + UInt64(nv) * 4, Int32(id))
        nv += 1
        vertex = ptr(vertex, VERTEX_next)
    var nf = 0
    var facet_indices = geometry.facet_indices()
    var facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        var members = ptr(facet, FACET_vertices)
        if nf >= Int(geometry.facets) or set_size(qh, members) != dim:
            return False
        var slots = first_(members)
        for n in range(Int(dim)):
            var member = load[UInt64](slots, n)
            if not member:
                return False
            var id = pointid(qh, ptr(member, VERTEX_point))
            if id < 0 or id >= Int64(count):
                return False
            store[Int32](facet_indices + UInt64(nf * Int(dim) + n) * 4, Int32(id))
        nf += 1
        facet = ptr(facet, FACET_next)
    return nv == Int(geometry.vertices) and nf == Int(geometry.facets)


def collect(qh: UInt64, count: Int32, dim: Int32, status: UInt64) raises QhullFailure -> UInt64:
    var area = f64(qh, QH_totarea)
    var volume = f64(qh, QH_totvol)
    if not isfinite(area) or not isfinite(volume) or area <= 0 or volume <= 0:
        store[Int32](status, INVALID_GEOMETRY)
        return 0
    var vertices = i32(qh, QH_num_vertices)
    var facets = i32(qh, QH_num_facets)
    if vertices <= 0 or vertices > count or facets <= 0:
        store[Int32](status, INVALID_GEOMETRY)
        return 0
    if facets > INT_MAX // dim:
        store[Int32](status, ALLOCATION_FAILED)
        return 0
    var handle = external_call["calloc", UInt64](UInt64(1), UInt64(size_of[Record]()))
    if not handle:
        store[Int32](status, ALLOCATION_FAILED)
        return 0
    var facet_index_count = facets * dim
    var indices = external_call["malloc", UInt64]((UInt64(vertices) + UInt64(facet_index_count)) * 4)
    var geometry = Record(vertices, facets, facet_index_count, area, volume, indices)
    record(handle)[unsafe_offset=0] = geometry
    if not indices:
        store[Int32](status, ALLOCATION_FAILED)
        qhm_free(handle)
        return 0
    try:
        if not copy_topology(qh, count, dim, geometry):
            store[Int32](status, INVALID_GEOMETRY)
            qhm_free(handle)
            return 0
        store[Int32](status, 0)
        return handle
    except failure:
        qhm_free(handle)
        raise failure


def validate_finite(values: UInt64, size: Int) -> Bool:
    if not values or size <= 0:
        return False
    comptime width = simd_width_of[DType.uint64]()
    comptime exponent = UInt64(0x7FF0000000000000)
    var source = at[UInt64](values)
    var mask = SIMD[DType.uint64, width](exponent)
    var i = 0
    while i + width <= size:
        var bits = source.unsafe_load[width=width, alignment=8](i)
        if (bits & mask).eq(mask).reduce_or():
            return False
        i += width
    for j in range(i, size):
        if (load[UInt64](values, j) & exponent) == exponent:
            return False
    return True


def validate_points(points: UInt64, count: Int32, dim: Int32) -> Int:
    if not points or dim < 2 or dim > 32 or count <= dim or count > INT_MAX // dim:
        return 0
    var size = Int(count) * Int(dim)
    if not validate_finite(points, size):
        return 0
    return size


@export("qhm_workspace_free")
def qhm_workspace_free(handle: UInt64) abi("C"):
    if not handle:
        return
    var state = workspace(handle)
    if state[].errors:
        _ = external_call["fclose", c_int](state[].errors)
    external_call["free", NoneType](state[].command)
    external_call["free", NoneType](state[].coordinates)
    external_call["free", NoneType](state[].qh)
    external_call["free", NoneType](handle)


@export("qhm_workspace_create")
def qhm_workspace_create() abi("C") -> UInt64:
    var handle = external_call["calloc", UInt64](UInt64(1), UInt64(size_of[Workspace]()))
    if not handle:
        return 0
    var state = workspace(handle)
    state[].qh = external_call["malloc", UInt64](UInt64(QH_SIZE))
    state[].errors = external_call["fopen", UInt64](cstr("/dev/null"), cstr("w"))
    state[].command = external_call["strdup", UInt64](cstr("qhull Qt"))
    if not state[].qh or not state[].errors or not state[].command:
        qhm_workspace_free(handle)
        return 0
    return handle


def compute_validated(ws: UInt64, points: UInt64, count: Int32, dim: Int32,
                      size: Int, status: UInt64) -> UInt64:
    var state = workspace(ws)
    if state[].poisoned:
        store[Int32](status, CLEANUP_FAILED)
        return 0
    var required = UInt64(size) * 8
    if state[].capacity < required:
        var capacity = state[].capacity * 2
        if capacity < required:
            capacity = required
        if capacity > UInt64(INT_MAX) * 8:
            capacity = UInt64(INT_MAX) * 8
        var resized = external_call["realloc", UInt64](state[].coordinates, capacity)
        if not resized:
            store[Int32](status, ALLOCATION_FAILED)
            return 0
        state[].coordinates = resized
        state[].capacity = capacity
    var command = state[].command
    var qh = state[].qh
    var errors = state[].errors
    var coordinates = state[].coordinates
    _ = external_call["memcpy", UInt64](coordinates, points, required)
    _ = external_call["memcpy", UInt64](command, cstr("qhull Qt"), UInt64(9))
    var handle: UInt64 = 0
    var initialized = False
    try:
        zero(qh, errors)
        initialized = True
        var code = new_qhull(qh, dim, count, coordinates, 0, command, 0, errors)
        if code:
            store[Int32](status, code)
        else:
            code = measure(qh)
            if code:
                store[Int32](status, code)
            else:
                handle = collect(qh, count, dim, status)
    except failure:
        store[Int32](status, failure.code)
    if initialized:
        try:
            freeqhull_native(qh, 0)
        except failure:
            qhm_free(handle)
            handle = 0
            store[Int32](status, failure.code)
            state[].poisoned = True
        var curlong = Array[Int32, 1](fill=0)
        var totlong = Array[Int32, 1](fill=0)
        mem_freeshort(qh, out_ptr(curlong), out_ptr(totlong))
        if curlong[0] or totlong[0]:
            qhm_free(handle)
            handle = 0
            store[Int32](status, CLEANUP_FAILED)
            state[].poisoned = True
    else:
        state[].poisoned = True
    return handle


@export("qhm_workspace_compute")
def qhm_workspace_compute(ws: UInt64, points: UInt64, count: Int32, dim: Int32,
                          status: UInt64) abi("C") -> UInt64:
    store[Int32](status, INVALID_INPUT)
    var size = validate_points(points, count, dim)
    if not ws or not size:
        return 0
    return compute_validated(ws, points, count, dim, size, status)


@export("qhm_compute")
def qhm_compute(points: UInt64, count: Int32, dim: Int32, status: UInt64) abi("C") -> UInt64:
    store[Int32](status, INVALID_INPUT)
    var size = validate_points(points, count, dim)
    if not size:
        return 0
    var ws = qhm_workspace_create()
    if not ws:
        store[Int32](status, ALLOCATION_FAILED)
        return 0
    var result = compute_validated(ws, points, count, dim, size, status)
    qhm_workspace_free(ws)
    return result


@export("qhm_copy_indices")
def qhm_copy_indices(handle: UInt64, vertices: UInt64, facets: UInt64) abi("C"):
    var value = record(handle)
    _ = external_call["memcpy", UInt64](vertices, value[].indices, UInt64(value[].vertices) * 4)
    _ = external_call["memcpy", UInt64](facets, value[].facet_indices(), UInt64(value[].facet_index_count) * 4)


@fieldwise_init
struct BatchTask(TrivialRegisterPassable):
    var points: UInt64
    var counts: UInt64
    var results: UInt64
    var statuses: UInt64
    var dimension: Int32
    var count: Int
    var start: Int
    var stride: Int


def run_batch(task: BatchTask):
    var ws = qhm_workspace_create()
    for i in range(task.start, task.count, task.stride):
        var status = task.statuses + UInt64(i * 4)
        var result: UInt64 = 0
        if ws:
            result = qhm_workspace_compute(ws, load[UInt64](task.points, i),
                                           load[Int32](task.counts, i), task.dimension, status)
        else:
            store[Int32](status, ALLOCATION_FAILED)
        store[UInt64](task.results + UInt64(i * 8), result)
    qhm_workspace_free(ws)


def batch_worker(raw: UInt64) -> UInt64:
    run_batch(at[BatchTask](raw)[])
    return 0


@export("qhm_batch_compute")
def qhm_batch_compute(points: UInt64, counts: UInt64, results: UInt64, statuses: UInt64,
                      dimension: Int32, count: Int, workers: Int) abi("C"):
    if count <= 0:
        return
    var n = min(max(workers, 1), min(count, MAX_WORKERS))
    var serial = BatchTask(points, counts, results, statuses, dimension, count, 0, 1)
    if n == 1:
        run_batch(serial)
        return
    var task_storage = external_call["malloc", UInt64](UInt64(n * size_of[BatchTask]()))
    if not task_storage:
        run_batch(serial)
        return
    var tasks = at[BatchTask](task_storage)
    var threads = Array[UInt64, MAX_WORKERS](fill=0)
    for i in range(n):
        tasks[unsafe_offset=i] = BatchTask(points, counts, results, statuses, dimension, count, i, n)
    var callback: def(UInt64) thin -> UInt64 = batch_worker
    for i in range(1, n):
        var task = task_storage + UInt64(i * size_of[BatchTask]())
        var thread = UInt64(Int(threads.unsafe_ptr())) + UInt64(i * 8)
        if external_call["pthread_create", Int32](thread, UInt64(0), callback, task):
            threads[i] = 0
            run_batch(tasks[unsafe_offset=i])
    run_batch(tasks[])
    for i in range(1, n):
        if threads[i] and external_call["pthread_join", Int32](threads[i], UInt64(0)):
            external_call["abort", NoneType]()
    external_call["free", NoneType](task_storage)

@export("qhm_vertices")
def qhm_vertices(handle: UInt64) abi("C") -> Int32:
    return record(handle)[unsafe_offset=0].vertices

@export("qhm_facets")
def qhm_facets(handle: UInt64) abi("C") -> Int32:
    return record(handle)[unsafe_offset=0].facets

@export("qhm_area")
def qhm_area(handle: UInt64) abi("C") -> Float64:
    return record(handle)[unsafe_offset=0].area

@export("qhm_volume")
def qhm_volume(handle: UInt64) abi("C") -> Float64:
    return record(handle)[unsafe_offset=0].volume

@export("qhm_vertex")
def qhm_vertex(handle: UInt64, i: Int32) abi("C") -> Int32:
    return load[Int32](record(handle)[].indices, Int(i))

@export("qhm_facet_index")
def qhm_facet_index(handle: UInt64, i: Int32) abi("C") -> Int32:
    return load[Int32](record(handle)[].facet_indices(), Int(i))


@fieldwise_init
struct HalfspaceRecord(TrivialRegisterPassable):
    var count: Int32
    var coord_count: Int32
    var coords: UInt64


def halfspace_record(handle: UInt64) -> Pointer[HalfspaceRecord, MutUntrackedOrigin]:
    return at[HalfspaceRecord](handle)


@export("qhm_halfspace_free")
def qhm_halfspace_free(handle: UInt64) abi("C"):
    if handle:
        external_call["free", NoneType](halfspace_record(handle)[].coords)
        external_call["free", NoneType](handle)


@export("qhm_halfspace_count")
def qhm_halfspace_count(handle: UInt64) abi("C") -> Int32:
    return halfspace_record(handle)[unsafe_offset=0].count


@export("qhm_halfspace_copy")
def qhm_halfspace_copy(handle: UInt64, output: UInt64) abi("C"):
    var value = halfspace_record(handle)
    _ = external_call["memcpy", UInt64](output, value[].coords, UInt64(value[].coord_count) * 8)


def collect_halfspace(qh: UInt64, dim: Int32, feasible: UInt64, status: UInt64) -> UInt64:
    var facets = i32(qh, QH_num_facets)
    if facets <= 0 or facets > INT_MAX // dim:
        store[Int32](status, INVALID_GEOMETRY)
        return 0
    var handle = external_call["calloc", UInt64](UInt64(1), UInt64(size_of[HalfspaceRecord]()))
    if not handle:
        store[Int32](status, ALLOCATION_FAILED)
        return 0
    var coord_count = facets * dim
    var coords = external_call["malloc", UInt64](UInt64(coord_count) * 8)
    halfspace_record(handle)[unsafe_offset=0] = HalfspaceRecord(facets, coord_count, coords)
    if not coords:
        store[Int32](status, ALLOCATION_FAILED)
        qhm_halfspace_free(handle)
        return 0
    var nf = 0
    var min_denom = f64(qh, QH_MINdenom)
    var min_denom_1 = f64(qh, QH_MINdenom_1)
    var facet = ptr(qh, QH_facet_list)
    while facet and ptr(facet, FACET_next):
        if nf >= Int(facets):
            store[Int32](status, INVALID_GEOMETRY)
            qhm_halfspace_free(handle)
            return 0
        var normal = ptr(facet, FACET_normal)
        var offset = f64(facet, FACET_offset)
        if not normal or not isfinite(offset) or offset >= 0.0:
            store[Int32](status, INVALID_GEOMETRY)
            qhm_halfspace_free(handle)
            return 0
        var base = coords + UInt64(nf * Int(dim)) * 8
        if offset < -min_denom:
            for k in range(Int(dim)):
                var val = (load[Float64](normal, k) / -offset) + load[Float64](feasible, k)
                if not isfinite(val):
                    store[Int32](status, INVALID_GEOMETRY)
                    qhm_halfspace_free(handle)
                    return 0
                store[Float64](base + UInt64(k * 8), val)
        else:
            var zerodiv = Array[UInt32, 1](fill=0)
            for k in range(Int(dim)):
                var q = divzero(load[Float64](normal, k), -offset, min_denom_1, out_ptr(zerodiv))
                if zerodiv[0]:
                    store[Int32](status, INVALID_GEOMETRY)
                    qhm_halfspace_free(handle)
                    return 0
                var val = q + load[Float64](feasible, k)
                if not isfinite(val):
                    store[Int32](status, INVALID_GEOMETRY)
                    qhm_halfspace_free(handle)
                    return 0
                store[Float64](base + UInt64(k * 8), val)
        nf += 1
        facet = ptr(facet, FACET_next)
    if nf != Int(facets):
        store[Int32](status, INVALID_GEOMETRY)
        qhm_halfspace_free(handle)
        return 0
    store[Int32](status, 0)
    return handle


@export("qhm_halfspace_compute")
def qhm_halfspace_compute(
    halfspaces: UInt64, count: Int32, dim: Int32, interior: UInt64, status: UInt64
) abi("C") -> UInt64:
    store[Int32](status, INVALID_INPUT)
    var stride = dim + 1
    if not halfspaces or not interior or dim < 2 or dim > 32 or count <= dim or count > INT_MAX // stride:
        return 0
    if not validate_finite(halfspaces, Int(count) * Int(stride)) or not validate_finite(interior, Int(dim)):
        return 0
    var qh = external_call["malloc", UInt64](UInt64(QH_SIZE))
    var errors = external_call["fopen", UInt64](cstr("/dev/null"), cstr("w"))
    var command = external_call["strdup", UInt64](cstr("qhull H"))
    if not qh or not errors or not command:
        if errors:
            _ = external_call["fclose", c_int](errors)
        external_call["free", NoneType](command)
        external_call["free", NoneType](qh)
        store[Int32](status, ALLOCATION_FAILED)
        return 0
    var handle: UInt64 = 0
    var initialized = False
    try:
        zero(qh, errors)
        initialized = True
        var start_code = new_qhull_begin(qh, stride, count, halfspaces, command, 0, errors)
        if start_code != new_qhull_continue:
            store[Int32](status, start_code if start_code else INVALID_GEOMETRY)
        else:
            set_u32(qh, QH_NOerrexit, 0)
            initflags(qh, command)
            var feasible = qh_malloc(UInt64(dim) * 8)
            if not feasible:
                set_u32(qh, QH_NOerrexit, 1)
                store[Int32](status, ALLOCATION_FAILED)
            else:
                _ = external_call["memcpy", UInt64](feasible, interior, UInt64(dim) * 8)
                set_ptr(qh, QH_feasible_point, feasible)
                var dual = sethalfspace_all(qh, stride, count, halfspaces, feasible)
                init_B(qh, dual, count, dim, 1)
                qhull(qh)
                check_output(qh)
                prepare_output(qh)
                set_u32(qh, QH_NOerrexit, 1)
                handle = collect_halfspace(qh, dim, feasible, status)
    except failure:
        set_u32(qh, QH_NOerrexit, 1)
        store[Int32](status, failure.code)
    if initialized:
        try:
            freeqhull_native(qh, 0)
        except failure:
            qhm_halfspace_free(handle)
            handle = 0
            store[Int32](status, failure.code)
        var curlong = Array[Int32, 1](fill=0)
        var totlong = Array[Int32, 1](fill=0)
        mem_freeshort(qh, out_ptr(curlong), out_ptr(totlong))
        if curlong[0] or totlong[0]:
            qhm_halfspace_free(handle)
            handle = 0
            store[Int32](status, CLEANUP_FAILED)
    _ = external_call["fclose", c_int](errors)
    external_call["free", NoneType](command)
    external_call["free", NoneType](qh)
    return handle


def compute_inradius_validated(
    ws: UInt64, points: UInt64, count: Int32, dim: Int32, size: Int, center: UInt64, status: UInt64
) -> Float64:
    var state = workspace(ws)
    if state[].poisoned:
        store[Int32](status, CLEANUP_FAILED)
        return 0.0
    var required = UInt64(size) * 8
    if state[].capacity < required:
        var capacity = state[].capacity * 2
        if capacity < required:
            capacity = required
        if capacity > UInt64(INT_MAX) * 8:
            capacity = UInt64(INT_MAX) * 8
        var resized = external_call["realloc", UInt64](state[].coordinates, capacity)
        if not resized:
            store[Int32](status, ALLOCATION_FAILED)
            return 0.0
        state[].coordinates = resized
        state[].capacity = capacity
    var command = state[].command
    var qh = state[].qh
    var errors = state[].errors
    var coordinates = state[].coordinates
    _ = external_call["memcpy", UInt64](coordinates, points, required)
    _ = external_call["memcpy", UInt64](command, cstr("qhull"), UInt64(6))
    var radius = 0.0
    var initialized = False
    try:
        zero(qh, errors)
        initialized = True
        var code = new_qhull(qh, dim, count, coordinates, 0, command, 0, errors)
        if code:
            store[Int32](status, code)
        else:
            var has_facet = False
            var ok = True
            var max_dist = 0.0
            var facet = ptr(qh, QH_facet_list)
            while facet and ptr(facet, FACET_next):
                if flag(facet, FACET_flipped_BIT) or flag(facet, FACET_visible_BIT):
                    facet = ptr(facet, FACET_next)
                    continue
                var normal = ptr(facet, FACET_normal)
                if not normal:
                    ok = False
                    break
                var dist = f64(facet, FACET_offset)
                if center:
                    for k in range(Int(dim)):
                        dist += load[Float64](normal, k) * load[Float64](center, k)
                if not isfinite(dist):
                    ok = False
                    break
                if not has_facet or dist > max_dist:
                    max_dist = dist
                    has_facet = True
                facet = ptr(facet, FACET_next)
            if not ok or not has_facet:
                store[Int32](status, INVALID_GEOMETRY)
            else:
                radius = -max_dist if max_dist < 0.0 else 0.0
                store[Int32](status, 0)
    except failure:
        store[Int32](status, failure.code)
    if initialized:
        try:
            freeqhull_native(qh, 0)
        except failure:
            radius = 0.0
            store[Int32](status, failure.code)
            state[].poisoned = True
        var curlong = Array[Int32, 1](fill=0)
        var totlong = Array[Int32, 1](fill=0)
        mem_freeshort(qh, out_ptr(curlong), out_ptr(totlong))
        if curlong[0] or totlong[0]:
            radius = 0.0
            store[Int32](status, CLEANUP_FAILED)
            state[].poisoned = True
    else:
        state[].poisoned = True
    return radius


@export("qhm_workspace_inradius")
def qhm_workspace_inradius(
    ws: UInt64, points: UInt64, count: Int32, dim: Int32, center: UInt64, status: UInt64
) abi("C") -> Float64:
    store[Int32](status, INVALID_INPUT)
    var size = validate_points(points, count, dim)
    if not ws or not size:
        return 0.0
    if center and not validate_finite(center, Int(dim)):
        return 0.0
    return compute_inradius_validated(ws, points, count, dim, size, center, status)


@export("qhm_inradius")
def qhm_inradius(
    points: UInt64, count: Int32, dim: Int32, center: UInt64, status: UInt64
) abi("C") -> Float64:
    store[Int32](status, INVALID_INPUT)
    var size = validate_points(points, count, dim)
    if not size:
        return 0.0
    if center and not validate_finite(center, Int(dim)):
        return 0.0
    var ws = qhm_workspace_create()
    if not ws:
        store[Int32](status, ALLOCATION_FAILED)
        return 0.0
    var result = compute_inradius_validated(ws, points, count, dim, size, center, status)
    qhm_workspace_free(ws)
    return result
