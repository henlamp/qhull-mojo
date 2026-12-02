# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Facet and vertex lists, cone construction and neighbor matching (poly_r.c)."""
from cstdio import cptr, cformat
from qhull_errors import QhullFailure
from std.collections import Array
from raw import load, store
from qhull import errexit, f64, fprintf, i32, ptr, set_f64, set_i32, set_ptr, set_u32, u32, flag, \
    set_flag, out_ptr, out_at, out_addr, IntOut, BoolOut
from qhull_layout import *
from qhull_libqhull import errexit2, joggle_restart
from qhull_geom import is_true, facet_id, getid_, ferr, setfacetplane, pointid
from qhull_mem import mem_alloc_quick, mem_free, mem_free_quick
from qhull_set import elem, elem_addr, maxsize, set_append, set_append_set, set_compact, set_del, set_delnth, \
    set_equal_skip, set_free, set_index, set_new, set_new_delnthsorted, set_replace, set_size, set_truncate, \
    set_unique
from qhull_stat import zinc_, zadd_, zmax_, wval_
from qhull_user import printfacetlist
from qhull_merge import checkdelfacet, checkdelridge
from qhull_poly2 import addhash, infiniteloop, matchdupridge, newhashtable, printhashtable

comptime AS_VORONOI: Int32 = 1  # qh_ASvoronoi
comptime UINT_MAX: UInt32 = 0xFFFFFFFF
comptime ALL: UInt32 = 1  # qh_ALL
comptime NOT_ALL: UInt32 = 0


# --- fields and macros ---

@inline(.always)
def vertex_id(vertex: UInt64) -> Int64:
    return Int64(Int32(u32(vertex, VERTEX_id)))


@inline(.always)
def vgetid_(vertex: UInt64) -> Int64:
    return vertex_id(vertex) if vertex else -1


@inline(.always)
def otherfacet_(ridge: UInt64, facet: UInt64) -> UInt64:
    return ptr(ridge, RIDGE_bottom) if ptr(ridge, RIDGE_top) == facet else ptr(ridge, RIDGE_top)


@inline(.always)
def tracing(qh: UInt64, level: Int32) -> Bool:
    """traceN: level 0 prints for any nonzero qh.IStracing."""
    if level == 0:
        return i32(qh, QH_IStracing) != 0
    return i32(qh, QH_IStracing) >= level


@inline(.always)
def bool_u32(value: Bool) -> UInt32:
    return UInt32(1) if value else UInt32(0)


@inline(.always)
def zero_bytes(obj: UInt64, size: Int):
    """memset(obj, 0, size) for a size that is a multiple of 8."""
    for k in range(size // 8):
        store[UInt64](obj + UInt64(k * 8), 0)


@inline(.always)
def set_index_(set: UInt64, elemp: UInt64) -> Int32:
    """SETindex_(set, elem): the index of the element before elemp (elemp has stepped past it)."""
    return Int32((Int64(elemp) - Int64(elem_addr(set, 1))) // 8)


# --- functions of other qhull sources ---

@inline(.always)
def delridge(qh: UInt64, ridge: UInt64) raises QhullFailure:
    """qh_delridge (poly2_r.c): free a ridge's vertex set and the ridge."""
    if ridge == ptr(qh, QH_traceridge):
        set_ptr(qh, QH_traceridge, 0)
    set_free(qh, out_at[UInt64](ridge + UInt64(RIDGE_vertices)))
    mem_free(qh, ridge, Int32(RIDGE_SIZE))


def delvertex(qh: UInt64, vertex: UInt64) raises QhullFailure:
    """qh_delvertex (poly2_r.c): unlink a vertex from qh.vertex_list and free it."""
    if (flag(vertex, VERTEX_deleted_BIT) and not flag(vertex, VERTEX_partitioned_BIT)
            and not is_true(qh, QH_NOerrexit)):
        fprintf(qh, 6395, cptr(ferr(qh)), cformat("qhull internal error (qh_delvertex): vertex v%d was deleted but it was not partitioned as a coplanar point\n"), Int32(vertex_id(vertex)))
        errexit(qh, qh_ERRqhull, 0, 0)
    if vertex == ptr(qh, QH_tracevertex):
        set_ptr(qh, QH_tracevertex, 0)
    removevertex(qh, vertex)
    set_free(qh, out_at[UInt64](vertex + UInt64(VERTEX_neighbors)))
    mem_free(qh, vertex, Int32(VERTEX_SIZE))


# --- facet and vertex lists ---

def appendfacet(qh: UInt64, facet: UInt64) raises QhullFailure:
    """qh_appendfacet: appends facet to the end of qh.facet_list (before qh.facet_tail)."""
    var tail = ptr(qh, QH_facet_tail)
    if tail == ptr(qh, QH_newfacet_list):
        set_ptr(qh, QH_newfacet_list, facet)
        if tail == ptr(qh, QH_visible_list):
            set_ptr(qh, QH_visible_list, facet)
    if tail == ptr(qh, QH_facet_next):
        set_ptr(qh, QH_facet_next, facet)
    set_ptr(facet, FACET_previous, ptr(tail, FACET_previous))
    set_ptr(facet, FACET_next, tail)
    if ptr(tail, FACET_previous):
        set_ptr(ptr(tail, FACET_previous), FACET_next, facet)
    else:
        set_ptr(qh, QH_facet_list, facet)
    set_ptr(tail, FACET_previous, facet)
    set_i32(qh, QH_num_facets, i32(qh, QH_num_facets) + 1)
    if tracing(qh, 4):
        fprintf(qh, 4044, cptr(ferr(qh)), cformat("qh_appendfacet: append f%d to facet_list\n"), Int32(facet_id(facet)))


def appendvertex(qh: UInt64, vertex: UInt64) raises QhullFailure:
    """qh_appendvertex: appends vertex to the end of qh.vertex_list (before qh.vertex_tail), sets v.newfacet."""
    var tail = ptr(qh, QH_vertex_tail)
    if tail == ptr(qh, QH_newvertex_list):
        set_ptr(qh, QH_newvertex_list, vertex)
    set_flag(vertex, VERTEX_newfacet_BIT, True)
    set_ptr(vertex, VERTEX_previous, ptr(tail, VERTEX_previous))
    set_ptr(vertex, VERTEX_next, tail)
    if ptr(tail, VERTEX_previous):
        set_ptr(ptr(tail, VERTEX_previous), VERTEX_next, vertex)
    else:
        set_ptr(qh, QH_vertex_list, vertex)
    set_ptr(tail, VERTEX_previous, vertex)
    set_i32(qh, QH_num_vertices, i32(qh, QH_num_vertices) + 1)
    if tracing(qh, 4):
        fprintf(qh, 4045, cptr(ferr(qh)), cformat("qh_appendvertex: append v%d to qh.newvertex_list and set v.newfacet\n"), Int32(vertex_id(vertex)))


def removefacet(qh: UInt64, facet: UInt64) raises QhullFailure:
    """qh_removefacet: unlinks facet from qh.facet_list and updates qh.newfacet_list, facet_next, visible_list."""
    var next = ptr(facet, FACET_next)
    var previous = ptr(facet, FACET_previous)
    if facet == ptr(qh, QH_newfacet_list):
        set_ptr(qh, QH_newfacet_list, next)
    if facet == ptr(qh, QH_facet_next):
        set_ptr(qh, QH_facet_next, next)
    if facet == ptr(qh, QH_visible_list):
        set_ptr(qh, QH_visible_list, next)
    if previous:
        set_ptr(previous, FACET_next, next)
        set_ptr(next, FACET_previous, previous)
    else:
        set_ptr(qh, QH_facet_list, next)
        set_ptr(ptr(qh, QH_facet_list), FACET_previous, 0)
    set_i32(qh, QH_num_facets, i32(qh, QH_num_facets) - 1)
    if tracing(qh, 4):
        fprintf(qh, 4057, cptr(ferr(qh)), cformat("qh_removefacet: removed f%d from facet_list, newfacet_list, and visible_list\n"), Int32(facet_id(facet)))


def removevertex(qh: UInt64, vertex: UInt64) raises QhullFailure:
    """qh_removevertex: unlinks vertex from qh.vertex_list and updates qh.newvertex_list."""
    var next = ptr(vertex, VERTEX_next)
    var previous = ptr(vertex, VERTEX_previous)
    if tracing(qh, 4):
        fprintf(qh, 4058, cptr(ferr(qh)), cformat("qh_removevertex: remove v%d from qh.vertex_list\n"), Int32(vertex_id(vertex)))
    if vertex == ptr(qh, QH_newvertex_list):
        set_ptr(qh, QH_newvertex_list, next)
    if previous:
        set_ptr(previous, VERTEX_next, next)
        set_ptr(next, VERTEX_previous, previous)
    else:
        set_ptr(qh, QH_vertex_list, next)
        set_ptr(ptr(qh, QH_vertex_list), VERTEX_previous, 0)
    set_i32(qh, QH_num_vertices, i32(qh, QH_num_vertices) - 1)


# --- new facets and ridges ---

def newfacet(qh: UInt64) raises QhullFailure -> UInt64:
    """qh_newfacet: a new simplicial, good facet with an empty neighbor set of size hull_dim."""
    var facet = mem_alloc_quick(qh, Int32(FACET_SIZE))
    zero_bytes(facet, FACET_SIZE)
    if u32(qh, QH_facet_id) == u32(qh, QH_tracefacet_id):
        set_ptr(qh, QH_tracefacet, facet)
    var id = u32(qh, QH_facet_id)
    set_u32(qh, QH_facet_id, id + 1)
    set_u32(facet, FACET_id, id)
    set_ptr(facet, FACET_neighbors, set_new(qh, i32(qh, QH_hull_dim)))
    set_f64(facet, FACET_furthestdist, 0.0)  # !qh_COMPUTEfurthest
    if is_true(qh, QH_FORCEoutput) and is_true(qh, QH_APPROXhull):  # qh_MAXoutside
        set_f64(facet, FACET_maxoutside, f64(qh, QH_MINoutside))
    else:
        set_f64(facet, FACET_maxoutside, f64(qh, QH_DISTround))
    set_flag(facet, FACET_simplicial_BIT, True)
    set_flag(facet, FACET_good_BIT, True)
    set_flag(facet, FACET_newfacet_BIT, True)
    if tracing(qh, 4):
        fprintf(qh, 4055, cptr(ferr(qh)), cformat("qh_newfacet: created facet f%d\n"), Int32(facet_id(facet)))
    return facet


def newridge(qh: UInt64) raises QhullFailure -> UInt64:
    """qh_newridge: a new ridge."""
    var ridge = mem_alloc_quick(qh, Int32(RIDGE_SIZE))
    zero_bytes(ridge, RIDGE_SIZE)
    zinc_(qh, Ztotridges)
    if u32(qh, QH_ridge_id) == UINT_MAX:
        fprintf(qh, 7074, cptr(ferr(qh)), cformat("qhull warning: more than 2^32 ridges.  Qhull results are OK.  Since the ridge ID wraps around to 0, two ridges may have the same identifier.\n"))
    var id = u32(qh, QH_ridge_id)
    set_u32(qh, QH_ridge_id, id + 1)
    set_u32(ridge, RIDGE_id, id)
    if tracing(qh, 4):
        fprintf(qh, 4056, cptr(ferr(qh)), cformat("qh_newridge: created ridge r%d\n"), Int32(id))
    return ridge


def makenewfacet(qh: UInt64, vertices: UInt64, toporient: UInt32, horizon: UInt64) raises QhullFailure -> UInt64:
    """qh_makenewfacet: a new facet of vertices, with horizon as its first neighbor, appended to qh.facet_list."""
    if vertices:
        var vertexp = elem_addr(vertices, 0)
        while True:
            var vertex = load[UInt64](vertexp)
            vertexp += 8
            if not vertex:
                break
            if not flag(vertex, VERTEX_newfacet_BIT):
                removevertex(qh, vertex)
                appendvertex(qh, vertex)
    var facet = newfacet(qh)
    set_ptr(facet, FACET_vertices, vertices)
    if toporient != 0:
        set_flag(facet, FACET_toporient_BIT, True)
    if horizon:
        set_append(qh, out_at[UInt64](facet + UInt64(FACET_neighbors)), horizon)
    appendfacet(qh, facet)
    return facet


def makenewplanes(qh: UInt64) raises QhullFailure:
    """qh_makenewplanes: hyperplanes for the new facets of qh.newfacet_list (except mergehorizon facets)."""
    if tracing(qh, 4):
        fprintf(qh, 4074, cptr(ferr(qh)), cformat("qh_makenewplanes: make new hyperplanes for facets on qh.newfacet_list f%d\n"), Int32(facet_id(ptr(qh, QH_newfacet_list))))
    var facet = ptr(qh, QH_newfacet_list)
    while facet and ptr(facet, FACET_next):
        if not flag(facet, FACET_mergehorizon_BIT):
            setfacetplane(qh, facet)
        facet = ptr(facet, FACET_next)
    if f64(qh, QH_JOGGLEmax) < REALmax / 2:
        var value = -wval_(qh, Wnewvertexmax)
        if f64(qh, QH_min_vertex) > value:
            set_f64(qh, QH_min_vertex, value)


def makenew_nonsimplicial(qh: UInt64, visible: UInt64, apex: UInt64, numnew_out: IntOut) raises QhullFailure -> UInt64:
    """qh_makenew_nonsimplicial: new facets for the ridges of a non-simplicial visible facet to its horizon."""
    var numnew = out_addr(numnew_out)
    var newfacet = UInt64(0)
    var ridges = ptr(visible, FACET_ridges)
    if not ridges:
        return newfacet
    var ridgep = elem_addr(ridges, 0)
    while True:
        var ridge = load[UInt64](ridgep)
        ridgep += 8
        if not ridge:
            break
        var ridgeid = u32(ridge, RIDGE_id)
        var neighbor = otherfacet_(ridge, visible)
        if flag(neighbor, FACET_visible_BIT):
            if not is_true(qh, QH_NEWtentative):
                if u32(neighbor, FACET_visitid) == u32(qh, QH_visit_id):
                    if ptr(qh, QH_traceridge) == ridge:
                        set_ptr(qh, QH_traceridge, 0)
                    set_free(qh, out_at[UInt64](ridge + UInt64(RIDGE_vertices)))
                    mem_free_quick(qh, ridge, Int32(RIDGE_SIZE))
        else:
            var toporient = ptr(ridge, RIDGE_top) == visible
            var vertices = Array[UInt64, 1](fill=set_new(qh, i32(qh, QH_hull_dim)))
            set_append(qh, out_ptr(vertices), apex)
            set_append_set(qh, out_ptr(vertices), ptr(ridge, RIDGE_vertices))
            newfacet = makenewfacet(qh, vertices[0], bool_u32(toporient), neighbor)
            store[Int32](numnew, load[Int32](numnew) + 1)
            if flag(neighbor, FACET_coplanarhorizon_BIT):
                set_flag(newfacet, FACET_mergehorizon_BIT, True)
                if not flag(neighbor, FACET_seen_BIT):
                    set_ptr(newfacet, FACET_f, newfacet)  # f.samecycle
                    set_ptr(neighbor, FACET_f, newfacet)  # f.newcycle
                else:
                    var samecycle = ptr(neighbor, FACET_f)
                    set_ptr(newfacet, FACET_f, ptr(samecycle, FACET_f))
                    set_ptr(samecycle, FACET_f, newfacet)
            if is_true(qh, QH_NEWtentative):
                if not flag(neighbor, FACET_simplicial_BIT):
                    set_append(qh, out_at[UInt64](newfacet + UInt64(FACET_ridges)), ridge)
            else:
                if flag(neighbor, FACET_seen_BIT):
                    if flag(neighbor, FACET_simplicial_BIT):
                        fprintf(qh, 6105, cptr(ferr(qh)), cformat("qhull internal error (qh_makenew_nonsimplicial): simplicial f%d sharing two ridges with f%d\n"), Int32(facet_id(neighbor)), Int32(facet_id(visible)))
                        errexit2(qh, qh_ERRqhull, neighbor, visible)
                    set_append(qh, out_at[UInt64](neighbor + UInt64(FACET_neighbors)), newfacet)
                else:
                    set_replace(qh, ptr(neighbor, FACET_neighbors), visible, newfacet)
                if flag(neighbor, FACET_simplicial_BIT):
                    _ = set_del(ptr(neighbor, FACET_ridges), ridge)
                    delridge(qh, ridge)
                else:
                    set_append(qh, out_at[UInt64](newfacet + UInt64(FACET_ridges)), ridge)
                    if toporient:
                        set_ptr(ridge, RIDGE_top, newfacet)
                        set_flag(ridge, RIDGE_simplicialtop_BIT, True)
                    else:
                        set_ptr(ridge, RIDGE_bottom, newfacet)
                        set_flag(ridge, RIDGE_simplicialbot_BIT, True)
            if tracing(qh, 4):
                fprintf(qh, 4048, cptr(ferr(qh)), cformat("qh_makenew_nonsimplicial: created facet f%d from v%d and r%d of horizon f%d\n"), Int32(facet_id(newfacet)), Int32(vertex_id(apex)), Int32(ridgeid), Int32(facet_id(neighbor)))
        set_flag(neighbor, FACET_seen_BIT, True)
    return newfacet


def makenew_simplicial(qh: UInt64, visible: UInt64, apex: UInt64, numnew_out: IntOut) raises QhullFailure -> UInt64:
    """qh_makenew_simplicial: new facets for the horizon neighbors of a simplicial visible facet."""
    var numnew = out_addr(numnew_out)
    var newfacet = UInt64(0)
    var horizonskipcell = Array[Int32, 1](fill=0)
    var visibleskipcell = Array[Int32, 1](fill=0)
    var neighbors = ptr(visible, FACET_neighbors)
    if not neighbors:
        return newfacet
    var neighborp = elem_addr(neighbors, 0)
    while True:
        var neighbor = load[UInt64](neighborp)
        neighborp += 8
        if not neighbor:
            break
        if not flag(neighbor, FACET_seen_BIT) and not flag(neighbor, FACET_visible_BIT):
            var vertices = facetintersect(qh, neighbor, visible, out_ptr(horizonskipcell), out_ptr(visibleskipcell), 1)
            store[UInt64](elem_addr(vertices, 0), apex)
            var horizonskip = horizonskipcell[0]
            var visibleskip = visibleskipcell[0]
            var flip = (horizonskip & 1) ^ (visibleskip & 1)
            var toporient: Int32
            if flag(neighbor, FACET_toporient_BIT):
                toporient = horizonskip & 1
            else:
                toporient = (horizonskip & 1) ^ 1
            newfacet = makenewfacet(qh, vertices, UInt32(toporient), neighbor)
            store[Int32](numnew, load[Int32](numnew) + 1)
            if flag(neighbor, FACET_coplanarhorizon_BIT) and (is_true(qh, QH_PREmerge) or is_true(qh, QH_MERGEexact)):
                set_ptr(newfacet, FACET_f, newfacet)  # f.samecycle
                set_flag(newfacet, FACET_mergehorizon_BIT, True)
            if not is_true(qh, QH_NEWtentative):
                store[UInt64](elem_addr(ptr(neighbor, FACET_neighbors), horizonskip), newfacet)
            if tracing(qh, 4):
                fprintf(qh, 4049, cptr(ferr(qh)), cformat("qh_makenew_simplicial: create facet f%d top %d from v%d and horizon f%d skip %d top %d and visible f%d skip %d, flip? %d\n"), Int32(facet_id(newfacet)), Int32(toporient), Int32(vertex_id(apex)), Int32(facet_id(neighbor)), Int32(horizonskip), Int32(bool_u32(flag(neighbor, FACET_toporient_BIT))), Int32(facet_id(visible)), Int32(visibleskip), Int32(flip))
    return newfacet


def attachnewfacets(qh: UInt64) raises QhullFailure:
    """qh_attachnewfacets: deletes the interior ridges and attaches the horizon facets to the new facets."""
    if tracing(qh, 3):
        fprintf(qh, 3012, cptr(ferr(qh)), cformat("qh_attachnewfacets: delete interior ridges\n"))
    if is_true(qh, QH_CHECKfrequently):
        checkdelridge(qh)
    var visitid = u32(qh, QH_visit_id) + 1
    set_u32(qh, QH_visit_id, visitid)
    var visible = ptr(qh, QH_visible_list)
    while visible and flag(visible, FACET_visible_BIT):
        set_u32(visible, FACET_visitid, visitid)
        var ridges = ptr(visible, FACET_ridges)
        if ridges:
            var ridgep = elem_addr(ridges, 0)
            while True:
                var ridge = load[UInt64](ridgep)
                ridgep += 8
                if not ridge:
                    break
                var neighbor = otherfacet_(ridge, visible)
                if u32(neighbor, FACET_visitid) == u32(qh, QH_visit_id) or (
                        not flag(neighbor, FACET_visible_BIT) and flag(neighbor, FACET_simplicial_BIT)):
                    if not flag(neighbor, FACET_visible_BIT):
                        _ = set_del(ptr(neighbor, FACET_ridges), ridge)
                    delridge(qh, ridge)
        visible = ptr(visible, FACET_next)
    if tracing(qh, 1):
        fprintf(qh, 1017, cptr(ferr(qh)), cformat("qh_attachnewfacets: attach horizon facets to new facets\n"))
    var newfacet = ptr(qh, QH_newfacet_list)
    while newfacet and ptr(newfacet, FACET_next):
        var horizon = elem(ptr(newfacet, FACET_neighbors), 0)
        if flag(horizon, FACET_simplicial_BIT):
            var found = UInt64(0)
            var neighbors = ptr(horizon, FACET_neighbors)
            if neighbors:
                var neighborp = elem_addr(neighbors, 0)
                while True:
                    var neighbor = load[UInt64](neighborp)
                    neighborp += 8
                    if not neighbor:
                        break
                    if flag(neighbor, FACET_visible_BIT):
                        if found:
                            if set_equal_skip(ptr(newfacet, FACET_vertices), 0, ptr(horizon, FACET_vertices),
                                              set_index_(ptr(horizon, FACET_neighbors), neighborp)) != 0:
                                found = neighbor
                                break
                        else:
                            found = neighbor
            if found:
                set_ptr(found, FACET_f, newfacet)  # f.replace
                set_replace(qh, ptr(horizon, FACET_neighbors), found, newfacet)
            else:
                fprintf(qh, 6102, cptr(ferr(qh)), cformat("qhull internal error (qh_attachnewfacets): could not find visible facet for horizon f%d of newfacet f%d\n"), Int32(facet_id(horizon)), Int32(facet_id(newfacet)))
                errexit2(qh, qh_ERRqhull, horizon, newfacet)
        else:
            var neighbors = ptr(horizon, FACET_neighbors)
            if neighbors:
                var neighborp = elem_addr(neighbors, 0)
                while True:
                    var neighbor = load[UInt64](neighborp)
                    neighborp += 8
                    if not neighbor:
                        break
                    if flag(neighbor, FACET_visible_BIT):
                        set_ptr(neighbor, FACET_f, newfacet)  # f.replace
                        _ = set_delnth(qh, ptr(horizon, FACET_neighbors),
                                       set_index_(ptr(horizon, FACET_neighbors), neighborp))
                        neighborp -= 8  # repeat
            set_append(qh, out_at[UInt64](horizon + UInt64(FACET_neighbors)), newfacet)
            var ridge = elem(ptr(newfacet, FACET_ridges), 0)
            if ptr(ridge, RIDGE_top) == horizon:
                set_ptr(ridge, RIDGE_bottom, newfacet)
                set_flag(ridge, RIDGE_simplicialbot_BIT, True)
            else:
                set_ptr(ridge, RIDGE_top, newfacet)
                set_flag(ridge, RIDGE_simplicialtop_BIT, True)
        newfacet = ptr(newfacet, FACET_next)
    if tracing(qh, 4):
        fprintf(qh, 4094, cptr(ferr(qh)), cformat("qh_attachnewfacets: clear f.ridges and f.neighbors for visible facets, may become invalid before qh_deletevisible\n"))
    visible = ptr(qh, QH_visible_list)
    while visible and flag(visible, FACET_visible_BIT):
        if ptr(visible, FACET_ridges):
            store[UInt64](elem_addr(ptr(visible, FACET_ridges), 0), 0)
        store[UInt64](elem_addr(ptr(visible, FACET_neighbors), 0), 0)
        visible = ptr(visible, FACET_next)
    set_u32(qh, QH_NEWtentative, 0)
    set_u32(qh, QH_NEWfacets, 1)
    if is_true(qh, QH_PRINTstatistics):
        visible = ptr(qh, QH_visible_list)
        while visible and flag(visible, FACET_visible_BIT):
            if not ptr(visible, FACET_f):
                zinc_(qh, Zinsidevisible)
            visible = ptr(visible, FACET_next)


def delfacet(qh: UInt64, facet: UInt64) raises QhullFailure:
    """qh_delfacet: removes facet from qh.facet_list and frees it with its normal, center and sets."""
    if tracing(qh, 3):
        fprintf(qh, 3057, cptr(ferr(qh)), cformat("qh_delfacet: delete f%d\n"), Int32(facet_id(facet)))
    if is_true(qh, QH_CHECKfrequently) or is_true(qh, QH_VERIFYoutput):
        if not is_true(qh, QH_NOerrexit):
            checkdelfacet(qh, facet, ptr(qh, QH_facet_mergeset))
            checkdelfacet(qh, facet, ptr(qh, QH_degen_mergeset))
            checkdelfacet(qh, facet, ptr(qh, QH_vertex_mergeset))
    if facet == ptr(qh, QH_tracefacet):
        set_ptr(qh, QH_tracefacet, 0)
    if facet == ptr(qh, QH_GOODclosest):
        set_ptr(qh, QH_GOODclosest, 0)
    removefacet(qh, facet)
    if not flag(facet, FACET_tricoplanar_BIT) or flag(facet, FACET_keepcentrum_BIT):
        mem_free_quick(qh, ptr(facet, FACET_normal), i32(qh, QH_normal_size))
        if i32(qh, QH_CENTERtype) == AS_VORONOI:
            mem_free_quick(qh, ptr(facet, FACET_center), i32(qh, QH_center_size))
        else:
            mem_free_quick(qh, ptr(facet, FACET_center), i32(qh, QH_normal_size))
    set_free(qh, out_at[UInt64](facet + UInt64(FACET_neighbors)))
    if ptr(facet, FACET_ridges):
        set_free(qh, out_at[UInt64](facet + UInt64(FACET_ridges)))
    set_free(qh, out_at[UInt64](facet + UInt64(FACET_vertices)))
    if ptr(facet, FACET_outsideset):
        set_free(qh, out_at[UInt64](facet + UInt64(FACET_outsideset)))
    if ptr(facet, FACET_coplanarset):
        set_free(qh, out_at[UInt64](facet + UInt64(FACET_coplanarset)))
    mem_free_quick(qh, facet, Int32(FACET_SIZE))


def deletevisible(qh: UInt64) raises QhullFailure:
    """qh_deletevisible: deletes the visible facets of qh.visible_list and the vertices of qh.del_vertices."""
    var numvisible: Int32 = 0
    var numdel = set_size(qh, ptr(qh, QH_del_vertices))
    if tracing(qh, 1):
        fprintf(qh, 1018, cptr(ferr(qh)), cformat("qh_deletevisible: delete %d visible facets and %d vertices\n"), Int32(i32(qh, QH_num_visible)), Int32(numdel))
    var visible = ptr(qh, QH_visible_list)
    while visible and flag(visible, FACET_visible_BIT):
        var nextfacet = ptr(visible, FACET_next)
        numvisible += 1
        delfacet(qh, visible)
        visible = nextfacet
    if numvisible != i32(qh, QH_num_visible):
        fprintf(qh, 6103, cptr(ferr(qh)), cformat("qhull internal error (qh_deletevisible): qh->num_visible %d is not number of visible facets %d\n"), Int32(i32(qh, QH_num_visible)), Int32(numvisible))
        errexit(qh, qh_ERRqhull)
    set_i32(qh, QH_num_visible, 0)
    zadd_(qh, Zvisfacettot, numvisible)
    zmax_(qh, Zvisfacetmax, numvisible)
    zadd_(qh, Zdelvertextot, numdel)
    zmax_(qh, Zdelvertexmax, numdel)
    var del_vertices = ptr(qh, QH_del_vertices)
    if del_vertices:
        var vertexp = elem_addr(del_vertices, 0)
        while True:
            var vertex = load[UInt64](vertexp)
            vertexp += 8
            if not vertex:
                break
            delvertex(qh, vertex)
    set_truncate(qh, ptr(qh, QH_del_vertices), 0)


# --- neighbors of new facets ---

def facetintersect(qh: UInt64, facet_a: UInt64, facet_b: UInt64, skip_a_out: IntOut, skip_b_out: IntOut,
                   prepend: Int32) raises QhullFailure -> UInt64:
    """qh_facetintersect: the vertices of facet_a without the one opposite facet_b (simplicial neighbors)."""
    var skip_a = out_addr(skip_a_out)
    var skip_b = out_addr(skip_b_out)
    var dim = i32(qh, QH_hull_dim)
    var i: Int32 = 0
    var j: Int32 = 0
    var neighbors_a = elem_addr(ptr(facet_a, FACET_neighbors), 0)
    var neighbors_b = elem_addr(ptr(facet_b, FACET_neighbors), 0)
    if facet_b == load[UInt64](neighbors_a):
        store[Int32](skip_a, 0)
    elif facet_b == load[UInt64](neighbors_a + 8):
        store[Int32](skip_a, 1)
    elif facet_b == load[UInt64](neighbors_a + 16):
        store[Int32](skip_a, 2)
    else:
        neighbors_a += 24
        i = 3
        while i < dim:
            var neighbor = load[UInt64](neighbors_a)
            neighbors_a += 8
            if facet_b == neighbor:
                store[Int32](skip_a, i)
                break
            i += 1
    if facet_a == load[UInt64](neighbors_b):
        store[Int32](skip_b, 0)
    elif facet_a == load[UInt64](neighbors_b + 8):
        store[Int32](skip_b, 1)
    elif facet_a == load[UInt64](neighbors_b + 16):
        store[Int32](skip_b, 2)
    else:
        neighbors_b += 24
        j = 3
        while j < dim:
            var neighbor = load[UInt64](neighbors_b)
            neighbors_b += 8
            if facet_a == neighbor:
                store[Int32](skip_b, j)
                break
            j += 1
    if i >= dim or j >= dim:
        fprintf(qh, 6104, cptr(ferr(qh)), cformat("qhull internal error (qh_facetintersect): f%d or f%d not in other's neighbors\n"), Int32(facet_id(facet_a)), Int32(facet_id(facet_b)))
        errexit2(qh, qh_ERRqhull, facet_a, facet_b)
    var intersect = set_new_delnthsorted(qh, ptr(facet_a, FACET_vertices), dim, load[Int32](skip_a), prepend)
    if tracing(qh, 4):
        fprintf(qh, 4047, cptr(ferr(qh)), cformat("qh_facetintersect: f%d skip %d matches f%d skip %d\n"), Int32(facet_id(facet_a)), Int32(load[Int32](skip_a)), Int32(facet_id(facet_b)), Int32(load[Int32](skip_b)))
    return intersect


def gethash(qh: UInt64, hashsize: Int32, set: UInt64, size: Int32, firstindex: Int32, skipelem: UInt64) raises QhullFailure -> Int32:
    """qh_gethash: the hash of the elements of set from firstindex, without skipelem, modulo hashsize."""
    var elemp = elem_addr(set, firstindex)
    var skip = Int64(skipelem)
    var hash: Int64
    var count = size - firstindex
    if count == 1:
        hash = Int64(load[UInt64](elemp)) - skip
    elif count == 2:
        hash = Int64(load[UInt64](elemp)) + Int64(load[UInt64](elemp + 8)) - skip
    elif count == 3:
        hash = Int64(load[UInt64](elemp)) + Int64(load[UInt64](elemp + 8)) + Int64(load[UInt64](elemp + 16)) - skip
    elif count == 4:
        hash = (Int64(load[UInt64](elemp)) + Int64(load[UInt64](elemp + 8)) + Int64(load[UInt64](elemp + 16))
                + Int64(load[UInt64](elemp + 24)) - skip)
    elif count == 5:
        hash = (Int64(load[UInt64](elemp)) + Int64(load[UInt64](elemp + 8)) + Int64(load[UInt64](elemp + 16))
                + Int64(load[UInt64](elemp + 24)) + Int64(load[UInt64](elemp + 32)) - skip)
    elif count == 6:
        hash = (Int64(load[UInt64](elemp)) + Int64(load[UInt64](elemp + 8)) + Int64(load[UInt64](elemp + 16))
                + Int64(load[UInt64](elemp + 24)) + Int64(load[UInt64](elemp + 32))
                + Int64(load[UInt64](elemp + 40)) - skip)
    else:
        hash = 0
        var i: Int64 = 3
        while True:
            var e = Int64(load[UInt64](elemp))
            elemp += 8
            if e != skip:
                hash ^= (e << i) + (e >> (32 - i))
                i += 3
                if i >= 32:
                    i -= 32
            if not load[UInt64](elemp):
                break
    if hashsize < 0:
        fprintf(qh, 6202, cptr(ferr(qh)), cformat("qhull internal error: negative hashsize %d passed to qh_gethash [poly_r.c]\n"), Int32(hashsize))
        errexit2(qh, qh_ERRqhull, 0, 0)
    var uresult = hash.cast[DType.uint32]()
    uresult %= UInt32(hashsize)
    return Int32(uresult)


def getreplacement(qh: UInt64, visible: UInt64) raises QhullFailure -> UInt64:
    """qh_getreplacement: the replacement of a visible facet (f.replace until not visible)."""
    var count: UInt32 = 0
    var result = visible
    while result and flag(result, FACET_visible_BIT):
        result = ptr(result, FACET_f)  # f.replace
        var over = count > u32(qh, QH_facet_id)
        count += 1
        if over:
            infiniteloop(qh, visible)
    return result


def matchvertices(qh: UInt64, firstindex: Int32, vertices_a: UInt64, skip_a: Int32, vertices_b: UInt64,
                  skip_b_out: IntOut, same_out: BoolOut) raises QhullFailure -> UInt32:
    """qh_matchvertices: True if vertices_a without skip_a equals vertices_b without one vertex (its index in
    skip_b); same is True if both skips have the same parity."""
    var skip_b = out_addr(skip_b_out)
    var same = out_addr(same_out)
    var elem_ap = elem_addr(vertices_a, firstindex)
    var elem_bp = elem_addr(vertices_b, firstindex)
    var skip_bp = UInt64(0)
    var skip_ap = elem_addr(vertices_a, skip_a)
    while True:
        if elem_ap != skip_ap:
            while True:
                var differ = load[UInt64](elem_ap) != load[UInt64](elem_bp)
                elem_bp += 8
                if not differ:
                    break
                if skip_bp:
                    return 0
                skip_bp = elem_bp
        elem_ap += 8
        if not load[UInt64](elem_ap):
            break
    if not skip_bp:
        elem_bp += 8
        skip_bp = elem_bp
    store[Int32](skip_b, set_index_(vertices_b, skip_bp))
    var issame: UInt32 = 1 if ((skip_a & 1) ^ (load[Int32](skip_b) & 1)) == 0 else 0
    store[UInt32](same, issame)
    if tracing(qh, 4):
        fprintf(qh, 4054, cptr(ferr(qh)), cformat("qh_matchvertices: matched by skip %d(v%d) and skip %d(v%d) same? %d\n"), Int32(skip_a), Int32(vertex_id(load[UInt64](skip_ap))), Int32(load[Int32](skip_b)), Int32(vertex_id(load[UInt64](skip_bp - 8))), Int32(issame))
    return 1


def matchneighbor(qh: UInt64, newfacet: UInt64, newskip: Int32, hashsize: Int32, hashcount_out: IntOut) raises QhullFailure:
    """qh_matchneighbor: matches newfacet's ridge opposite newskip with a facet in qh.hash_table, else adds it;
    duplicate ridges are marked qh_DUPLICATEridge."""
    var hashcount = out_addr(hashcount_out)
    var newfound = False
    var skipcell = Array[Int32, 1](fill=0)
    var samecell = Array[UInt32, 1](fill=0)
    var hash = gethash(qh, hashsize, ptr(newfacet, FACET_vertices), i32(qh, QH_hull_dim), 1,
                       elem(ptr(newfacet, FACET_vertices), newskip))
    if tracing(qh, 4):
        fprintf(qh, 4050, cptr(ferr(qh)), cformat("qh_matchneighbor: newfacet f%d skip %d hash %d hashcount %d\n"), Int32(facet_id(newfacet)), Int32(newskip), Int32(hash), Int32(load[Int32](hashcount)))
    zinc_(qh, Zhashlookup)
    var scan = hash
    while True:
        var facet = elem(ptr(qh, QH_hash_table), scan)
        if not facet:
            break
        if facet == newfacet:
            newfound = True
        else:
            zinc_(qh, Zhashtests)
            if matchvertices(qh, 1, ptr(newfacet, FACET_vertices), newskip, ptr(facet, FACET_vertices),
                             out_ptr(skipcell), out_ptr(samecell)) != 0:
                var skip = skipcell[0]
                var same = samecell[0]
                if elem(ptr(newfacet, FACET_vertices), newskip) == elem(ptr(facet, FACET_vertices), skip):
                    joggle_restart(qh, "two new facets with the same vertices")
                    fprintf(qh, 7084, cptr(ferr(qh)), cformat("qhull topology warning (qh_matchneighbor): will merge vertices to undo new facets -- f%d and f%d have the same vertices (skip %d, skip %d) and same horizon ridges to f%d and f%d\n"), Int32(facet_id(facet)), Int32(facet_id(newfacet)), Int32(skip), Int32(newskip), Int32(facet_id(elem(ptr(facet, FACET_neighbors), 0))), Int32(facet_id(elem(ptr(newfacet, FACET_neighbors), 0))))
                var ismatch = same == (bool_u32(flag(newfacet, FACET_toporient_BIT))
                                       ^ bool_u32(flag(facet, FACET_toporient_BIT)))
                var matchfacet = elem(ptr(facet, FACET_neighbors), skip)
                if ismatch and not matchfacet:
                    store[UInt64](elem_addr(ptr(facet, FACET_neighbors), skip), newfacet)
                    store[UInt64](elem_addr(ptr(newfacet, FACET_neighbors), newskip), facet)
                    store[Int32](hashcount, load[Int32](hashcount) - 1)
                    if tracing(qh, 4):
                        fprintf(qh, 4051, cptr(ferr(qh)), cformat("qh_matchneighbor: f%d skip %d matched with new f%d skip %d\n"), Int32(facet_id(facet)), Int32(skip), Int32(facet_id(newfacet)), Int32(newskip))
                    return
                if not is_true(qh, QH_PREmerge) and not is_true(qh, QH_MERGEexact):
                    joggle_restart(qh, "a ridge with more than two neighbors")
                    fprintf(qh, 6107, cptr(ferr(qh)), cformat("qhull topology error: facets f%d, f%d and f%d meet at a ridge with more than 2 neighbors.  Can not continue due to no qh.PREmerge and no 'Qx' (MERGEexact)\n"), Int32(facet_id(facet)), Int32(facet_id(newfacet)), Int32(getid_(matchfacet)))
                    errexit2(qh, qh_ERRtopology, facet, newfacet)
                store[UInt64](elem_addr(ptr(newfacet, FACET_neighbors), newskip), qh_DUPLICATEridge)
                set_flag(newfacet, FACET_dupridge_BIT, True)
                addhash(newfacet, ptr(qh, QH_hash_table), hashsize, hash)
                store[Int32](hashcount, load[Int32](hashcount) + 1)
                if matchfacet != qh_DUPLICATEridge:
                    store[UInt64](elem_addr(ptr(facet, FACET_neighbors), skip), qh_DUPLICATEridge)
                    set_flag(facet, FACET_dupridge_BIT, True)
                    if matchfacet:
                        var matchskip = set_index(ptr(matchfacet, FACET_neighbors), facet)
                        if matchskip < 0:
                            fprintf(qh, 6260, cptr(ferr(qh)), cformat("qhull topology error (qh_matchneighbor): matchfacet f%d is in f%d neighbors but not vice versa.  Can not continue.\n"), Int32(facet_id(matchfacet)), Int32(facet_id(facet)))
                            errexit2(qh, qh_ERRtopology, matchfacet, facet)
                        store[UInt64](elem_addr(ptr(matchfacet, FACET_neighbors), matchskip), qh_DUPLICATEridge)
                        set_flag(matchfacet, FACET_dupridge_BIT, True)
                        addhash(matchfacet, ptr(qh, QH_hash_table), hashsize, hash)
                        store[Int32](hashcount, load[Int32](hashcount) + 2)
                if tracing(qh, 4):
                    fprintf(qh, 4052, cptr(ferr(qh)), cformat("qh_matchneighbor: new f%d skip %d duplicates ridge for f%d skip %d matching f%d ismatch %d at hash %d\n"), Int32(facet_id(newfacet)), Int32(newskip), Int32(facet_id(facet)), Int32(skip), Int32(Int64(-2) if matchfacet == qh_DUPLICATEridge else getid_(matchfacet)), Int32(bool_u32(ismatch)), Int32(hash))
                return
        scan += 1
        if scan >= hashsize:
            scan = 0
    if not newfound:
        store[UInt64](elem_addr(ptr(qh, QH_hash_table), scan), newfacet)
    store[Int32](hashcount, load[Int32](hashcount) + 1)
    if tracing(qh, 4):
        fprintf(qh, 4053, cptr(ferr(qh)), cformat("qh_matchneighbor: no match for f%d skip %d at hash %d\n"), Int32(facet_id(newfacet)), Int32(newskip), Int32(hash))


def matchnewfacets(qh: UInt64) raises QhullFailure -> Float64:
    """qh_matchnewfacets: matches the neighbors of the new facets of qh.newfacet_list through a hash table;
    returns the maximum distance of a duplicate-ridge merge."""
    var numnew: Int32 = 0
    var hashcount = Array[Int32, 1](fill=0)
    var maxdupdist: Float64 = 0.0
    var dim = i32(qh, QH_hull_dim)
    if tracing(qh, 1):
        fprintf(qh, 1019, cptr(ferr(qh)), cformat("qh_matchnewfacets: match neighbors for new facets.\n"))
    var newfacet = ptr(qh, QH_newfacet_list)
    while newfacet and ptr(newfacet, FACET_next):
        numnew += 1
        var neighbors = ptr(newfacet, FACET_neighbors)  # inline qh_setzero(qh, newfacet->neighbors, 1, hull_dim)
        store[Int32](elem_addr(neighbors, maxsize(neighbors)), dim + 1)
        zero_bytes(elem_addr(neighbors, 1), Int(dim) * 8)
        newfacet = ptr(newfacet, FACET_next)
    _ = newhashtable(qh, numnew * (i32(qh, QH_hull_dim) - 1))
    var hashsize = set_size(qh, ptr(qh, QH_hash_table))
    newfacet = ptr(qh, QH_newfacet_list)
    while newfacet and ptr(newfacet, FACET_next):
        if not flag(newfacet, FACET_simplicial_BIT):
            fprintf(qh, 6377, cptr(ferr(qh)), cformat("qhull internal error (qh_matchnewfacets): expecting simplicial facets on qh.newfacet_list f%d for qh_matchneighbors, qh_matchneighbor, and qh_matchdupridge.  Got non-simplicial f%d\n"), Int32(facet_id(ptr(qh, QH_newfacet_list))), Int32(facet_id(newfacet)))
            errexit2(qh, qh_ERRqhull, newfacet, ptr(qh, QH_newfacet_list))
        for newskip in range(1, Int(i32(qh, QH_hull_dim))):
            matchneighbor(qh, newfacet, Int32(newskip), hashsize, out_ptr(hashcount))
        newfacet = ptr(newfacet, FACET_next)
    if hashcount[0] != 0:
        joggle_restart(qh, "ridge with multiple neighbors")
        if hashcount[0] != 0:
            newfacet = ptr(qh, QH_newfacet_list)
            while newfacet and ptr(newfacet, FACET_next):
                if flag(newfacet, FACET_dupridge_BIT):
                    var neighbors = ptr(newfacet, FACET_neighbors)
                    if neighbors:  # FOREACHneighbor_i_
                        var neighbor_i: Int32 = 0
                        var neighbor = elem(neighbors, 0)
                        var neighbor_n = set_size(qh, neighbors)
                        while neighbor_i < neighbor_n:
                            if neighbor == qh_DUPLICATEridge:
                                var maxdist2 = matchdupridge(qh, newfacet, neighbor_i, hashsize, out_ptr(hashcount))
                                if maxdupdist < maxdist2:
                                    maxdupdist = maxdist2
                            neighbor_i += 1
                            neighbor = elem(ptr(newfacet, FACET_neighbors), neighbor_i)
                newfacet = ptr(newfacet, FACET_next)
    if hashcount[0] != 0:
        fprintf(qh, 6108, cptr(ferr(qh)), cformat("qhull internal error (qh_matchnewfacets): %d neighbors did not match up\n"), Int32(hashcount[0]))
        printhashtable(qh, ferr(qh))
        errexit(qh, qh_ERRqhull)
    if tracing(qh, 3):
        var numunused: Int32 = 0
        var table = ptr(qh, QH_hash_table)
        if table:  # FOREACHfacet_i_
            var facet_i: Int32 = 0
            var facet = elem(table, 0)
            var facet_n = set_size(qh, table)
            while facet_i < facet_n:
                if not facet:
                    numunused += 1
                facet_i += 1
                facet = elem(ptr(qh, QH_hash_table), facet_i)
        fprintf(qh, 3063, cptr(ferr(qh)), cformat("qh_matchnewfacets: maxdupdist %2.2g, new facets %d, unused hash entries %d, hashsize %d\n"), Float64(maxdupdist), Int32(numnew), Int32(numunused), Int32(set_size(qh, ptr(qh, QH_hash_table))))
    set_free(qh, out_at[UInt64](qh + UInt64(QH_hash_table)))
    if is_true(qh, QH_PREmerge) or is_true(qh, QH_MERGEexact):
        if tracing(qh, 4):
            printfacetlist(qh, ptr(qh, QH_newfacet_list), 0, ALL)
    return maxdupdist


# --- vertex neighbors ---

def delete_interior_vertices(qh: UInt64, msgcode: Int32, fmt: StaticString, check_neighbors: Bool) raises QhullFailure:
    """The last loop of qh_update_vertexneighbors(_cone): marks the vertices of visible facets that are not
    on a new facet (and, with check_neighbors, have only visible neighbors) as deleted."""
    var visible = ptr(qh, QH_visible_list)
    while visible and flag(visible, FACET_visible_BIT):
        var vertices = ptr(visible, FACET_vertices)
        if vertices:
            var vertexp = elem_addr(vertices, 0)
            while True:
                var vertex = load[UInt64](vertexp)
                vertexp += 8
                if not vertex:
                    break
                if not flag(vertex, VERTEX_newfacet_BIT) and not flag(vertex, VERTEX_deleted_BIT):
                    var neighbor = UInt64(0)
                    if check_neighbors:
                        var neighbors = ptr(vertex, VERTEX_neighbors)
                        if neighbors:
                            var neighborp = elem_addr(neighbors, 0)
                            while True:
                                neighbor = load[UInt64](neighborp)
                                neighborp += 8
                                if not neighbor:
                                    break
                                if not flag(neighbor, FACET_visible_BIT):
                                    break
                    if neighbor:
                        _ = set_del(ptr(vertex, VERTEX_neighbors), visible)
                    else:
                        set_flag(vertex, VERTEX_deleted_BIT, True)
                        set_append(qh, out_at[UInt64](qh + UInt64(QH_del_vertices)), vertex)
                        if tracing(qh, 2):
                            fprintf(qh, msgcode, cptr(ferr(qh)), cformat(fmt), Int32(pointid(qh, ptr(vertex, VERTEX_point))), Int32(vertex_id(vertex)), Int32(facet_id(visible)))
        visible = ptr(visible, FACET_next)


def update_vertexneighbors(qh: UInt64) raises QhullFailure:
    """qh_update_vertexneighbors: updates v.neighbors for the new facets and deletes the interior vertices."""
    if is_true(qh, QH_VERTEXneighbors):
        if tracing(qh, 3):
            fprintf(qh, 3013, cptr(ferr(qh)), cformat("qh_update_vertexneighbors: update v.neighbors for qh.newvertex_list (v%d) and qh.newfacet_list (f%d)\n"), Int32(vgetid_(ptr(qh, QH_newvertex_list))), Int32(getid_(ptr(qh, QH_newfacet_list))))
        var vertex = ptr(qh, QH_newvertex_list)
        while vertex and ptr(vertex, VERTEX_next):
            var neighborcount: Int32 = 0
            var neighbors = ptr(vertex, VERTEX_neighbors)
            if neighbors:
                var neighborp = elem_addr(neighbors, 0)
                while True:
                    var neighbor = load[UInt64](neighborp)
                    neighborp += 8
                    if not neighbor:
                        break
                    if flag(neighbor, FACET_visible_BIT):
                        neighborcount += 1
                        store[UInt64](neighborp - 8, 0)  # SETref_(neighbor)= NULL
            if neighborcount:
                if tracing(qh, 4):
                    fprintf(qh, 4046, cptr(ferr(qh)), cformat("qh_update_vertexneighbors: delete %d of %d vertex neighbors for v%d.  Removes to-be-deleted, visible facets\n"), Int32(neighborcount), Int32(set_size(qh, ptr(vertex, VERTEX_neighbors))), Int32(vertex_id(vertex)))
                set_compact(qh, ptr(vertex, VERTEX_neighbors))
            vertex = ptr(vertex, VERTEX_next)
        var newfacet = ptr(qh, QH_newfacet_list)
        while newfacet and ptr(newfacet, FACET_next):
            var first_newfacet = u32(qh, QH_first_newfacet)
            var append = first_newfacet != 0 and u32(newfacet, FACET_id) >= first_newfacet
            var vertices = ptr(newfacet, FACET_vertices)
            if vertices:
                var vertexp = elem_addr(vertices, 0)
                while True:
                    var v = load[UInt64](vertexp)
                    vertexp += 8
                    if not v:
                        break
                    if append:
                        set_append(qh, out_at[UInt64](v + UInt64(VERTEX_neighbors)), newfacet)
                    else:
                        _ = set_unique(qh, out_at[UInt64](v + UInt64(VERTEX_neighbors)), newfacet)
            newfacet = ptr(newfacet, FACET_next)
        if tracing(qh, 3):
            fprintf(qh, 3058, cptr(ferr(qh)), cformat("qh_update_vertexneighbors: delete interior vertices for qh.visible_list (f%d)\n"), Int32(getid_(ptr(qh, QH_visible_list))))
        delete_interior_vertices(qh, 2041,
                                 "qh_update_vertexneighbors: delete interior vertex p%d(v%d) of visible f%d\n", True)
    else:
        if tracing(qh, 3):
            fprintf(qh, 3058, cptr(ferr(qh)), cformat("qh_update_vertexneighbors: delete old vertices for qh.visible_list (f%d)\n"), Int32(getid_(ptr(qh, QH_visible_list))))
        delete_interior_vertices(qh, 2042,
                                 "qh_update_vertexneighbors: will delete interior vertex p%d(v%d) of visible f%d\n",
                                 False)


def update_vertexneighbors_cone(qh: UInt64) raises QhullFailure:
    """qh_update_vertexneighbors_cone: as qh_update_vertexneighbors for a cone of new facets (qh_buildcone)."""
    if is_true(qh, QH_VERTEXneighbors):
        if tracing(qh, 3):
            fprintf(qh, 3059, cptr(ferr(qh)), cformat("qh_update_vertexneighbors_cone: update v.neighbors for qh.newvertex_list (v%d) and qh.newfacet_list (f%d)\n"), Int32(vgetid_(ptr(qh, QH_newvertex_list))), Int32(getid_(ptr(qh, QH_newfacet_list))))
        var vertex = ptr(qh, QH_newvertex_list)
        while vertex and ptr(vertex, VERTEX_next):
            var delcount: Int32 = 0
            var neighbors = ptr(vertex, VERTEX_neighbors)
            if neighbors:
                var neighborp = elem_addr(neighbors, 0)
                while True:
                    var neighbor = load[UInt64](neighborp)
                    neighborp += 8
                    if not neighbor:
                        break
                    if flag(neighbor, FACET_visible_BIT):
                        delcount += 1
                        _ = set_delnth(qh, ptr(vertex, VERTEX_neighbors),
                                       set_index_(ptr(vertex, VERTEX_neighbors), neighborp))
                        neighborp -= 8  # repeat
            if delcount:
                if tracing(qh, 4):
                    fprintf(qh, 4021, cptr(ferr(qh)), cformat("qh_update_vertexneighbors_cone: deleted %d visible vertexneighbors of v%d\n"), Int32(delcount), Int32(vertex_id(vertex)))
            vertex = ptr(vertex, VERTEX_next)
        var newfacet = ptr(qh, QH_newfacet_list)
        while newfacet and ptr(newfacet, FACET_next):
            var vertices = ptr(newfacet, FACET_vertices)
            if vertices:
                var vertexp = elem_addr(vertices, 0)
                while True:
                    var v = load[UInt64](vertexp)
                    vertexp += 8
                    if not v:
                        break
                    set_append(qh, out_at[UInt64](v + UInt64(VERTEX_neighbors)), newfacet)
            newfacet = ptr(newfacet, FACET_next)
        if tracing(qh, 3):
            fprintf(qh, 3065, cptr(ferr(qh)), cformat("qh_update_vertexneighbors_cone: delete interior vertices, if any, for qh.visible_list (f%d)\n"), Int32(getid_(ptr(qh, QH_visible_list))))
        delete_interior_vertices(qh, 2102,
                                 "qh_update_vertexneighbors_cone: will delete interior vertex p%d(v%d) of visible f%d\n",
                                 True)
    else:
        if tracing(qh, 3):
            fprintf(qh, 3066, cptr(ferr(qh)), cformat("qh_update_vertexneighbors_cone: delete interior vertices for qh.visible_list (f%d)\n"), Int32(getid_(ptr(qh, QH_visible_list))))
        delete_interior_vertices(qh, 2059,
                                 "qh_update_vertexneighbors_cone: will delete interior vertex p%d(v%d) of visible f%d\n",
                                 False)
