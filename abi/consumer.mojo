# Copyright 2026 henlamp. SPDX-License-Identifier: Apache-2.0
"""Opaque C ABI for the owning Mojo hull interface."""
from std.ffi import external_call, c_int
from std.collections import Array
from std.math import isfinite
from std.sys.info import size_of, simd_width_of
from std.memory import Pointer
from raw import load, store
from qhull import f64, i32, ptr, set_u32, cstr, out_ptr
from qhull_layout import (QH_SIZE, QH_NOerrexit, QH_facet_list, QH_vertex_list,
                          QH_num_vertices, QH_num_facets, QH_totarea, QH_totvol,
                          VERTEX_point, VERTEX_next, FACET_next, FACET_vertices)
from qhull_errors import QhullFailure
from qhull_user import new_qhull
from qhull_global import zero, freeqhull_native
from qhull_geom import pointid, first_
from qhull_geom2 import getarea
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
    return Pointer[Record, MutUntrackedOrigin](unsafe_from_address=Int(handle))


def workspace(handle: UInt64) -> Pointer[Workspace, MutUntrackedOrigin]:
    return Pointer[Workspace, MutUntrackedOrigin](unsafe_from_address=Int(handle))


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
            qhm_free(handle)
            return 0
        store[Int32](status, 0)
        return handle
    except failure:
        qhm_free(handle)
        raise failure


def validate_points(points: UInt64, count: Int32, dim: Int32) -> Int:
    if not points or dim < 2 or dim > 32 or count <= dim or count > INT_MAX // dim:
        return 0
    var size = Int(count) * Int(dim)
    comptime width = simd_width_of[DType.uint64]()
    comptime exponent = UInt64(0x7FF0000000000000)
    var source = Pointer[UInt64, MutUntrackedOrigin](unsafe_from_address=Int(points))
    var mask = SIMD[DType.uint64, width](exponent)
    var i = 0
    while i + width <= size:
        var bits = source.unsafe_load[width=width, alignment=8](i)
        if (bits & mask).eq(mask).reduce_or():
            return 0
        i += width
    for j in range(i, size):
        if (load[UInt64](points, j) & exponent) == exponent:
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
    run_batch(Pointer[BatchTask, MutUntrackedOrigin](unsafe_from_address=Int(raw))[])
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
    var tasks = Pointer[BatchTask, MutUntrackedOrigin](unsafe_from_address=Int(task_storage))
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
