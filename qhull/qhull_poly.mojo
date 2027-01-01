# Mojo port: henlamp.
# Copyright (c) 1993-2020 The Geometry Center.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Facet and vertex lists, cone construction and neighbor matching (poly_r.c)."""
from cstdio import cformat
from qhull_errors import QhullFailure
from qhull import errexit, fprintf
from qhull_layout import *
from qhull_libqhull import errexit2, joggle_restart
from qhull_geom import facet_id, getid_, ferr, setfacetplane, pointid
from qhull_mem import mem_alloc_quick, mem_free, mem_free_quick
from qhull_set import (
    set_append, set_append_set, set_compact, set_del, set_delnth, set_equal_skip, set_free, set_index, set_new,
    set_new_delnthsorted, set_replace, set_size, set_truncate, set_unique,
)
from qhull_stat import zinc_, zadd_, zmax_, wval_
from qhull_user import printfacetlist
from qhull_merge import checkdelfacet, checkdelridge
from qhull_poly2 import addhash, infiniteloop, matchdupridge, newhashtable, printhashtable
from refs import CBool, Ref, Set, clear
from structs import DUPLICATE_RIDGE, Facet, QhT, Ridge, Vertex

comptime AS_VORONOI: Int32 = 1  # qh_ASvoronoi
comptime UINT_MAX: UInt32 = 0xFFFFFFFF
comptime ALL = True  # qh_ALL
comptime NOT_ALL = False


# --- fields and macros ---

@inline(.always)
def vertex_id(vertex: Ref[Vertex]) -> Int64:
    return Int64(Int32(vertex[].id))


@inline(.always)
def vgetid_(vertex: Ref[Vertex]) -> Int64:
    return vertex_id(vertex) if vertex else -1


@inline(.always)
def otherfacet_(ridge: Ref[Ridge], facet: Ref[Facet]) -> Ref[Facet]:
    return ridge[].bottom if ridge[].top == facet else ridge[].top


@inline(.always)
def tracing(qh: Ref[QhT], level: Int32) -> Bool:
    """traceN: level 0 prints for any nonzero qh.IStracing."""
    if level == 0:
        return qh[].IStracing != 0
    return qh[].IStracing >= level


@inline(.always)
def bool_u32(value: Bool) -> Bool:
    return True if value else False


@inline(.always)
def set_index_[T: AnyType](set: Set[T], elemp: Ref[Ref[T]]) -> Int32:
    """SETindex_(set, elem): the index of the element before elemp (elemp has stepped past it)."""
    return Int32((Int64(elemp.address) - Int64((set.slots() + 1).address)) // 8)


# --- functions of other qhull sources ---

@inline(.always)
def delridge(qh: Ref[QhT], ridge: Ref[Ridge]) raises QhullFailure:
    """qh_delridge (poly2_r.c): free a ridge's vertex set and the ridge."""
    if ridge == qh[].traceridge:
        qh[].traceridge = None
    set_free(qh, ridge[].vertices)
    mem_free(qh, ridge, Int32(RIDGE_SIZE))


def delvertex(qh: Ref[QhT], vertex: Ref[Vertex]) raises QhullFailure:
    """qh_delvertex (poly2_r.c): unlink a vertex from qh.vertex_list and free it."""
    if (vertex[].has(Vertex.DELETED) and not vertex[].has(Vertex.PARTITIONED)
            and not qh[].NOerrexit):
        fprintf(qh, 6395, ferr(qh).address, cformat("qhull internal error (qh_delvertex): vertex v%d was deleted but it was not partitioned as a coplanar point\n"), Int32(vertex_id(vertex)))
        errexit(qh, qh_ERRqhull, None, None)
    if vertex == qh[].tracevertex:
        qh[].tracevertex = None
    removevertex(qh, vertex)
    set_free(qh, vertex[].neighbors)
    mem_free(qh, vertex, Int32(VERTEX_SIZE))


# --- facet and vertex lists ---

def appendfacet(qh: Ref[QhT], facet: Ref[Facet]) raises QhullFailure:
    """qh_appendfacet: appends facet to the end of qh.facet_list (before qh.facet_tail)."""
    var tail = qh[].facet_tail
    if tail == qh[].newfacet_list:
        qh[].newfacet_list = facet
        if tail == qh[].visible_list:
            qh[].visible_list = facet
    if tail == qh[].facet_next:
        qh[].facet_next = facet
    facet[].previous = tail[].previous
    facet[].next = tail
    if tail[].previous:
        tail[].previous[].next = facet
    else:
        qh[].facet_list = facet
    tail[].previous = facet
    qh[].num_facets = qh[].num_facets + 1
    if tracing(qh, 4):
        fprintf(qh, 4044, ferr(qh).address, cformat("qh_appendfacet: append f%d to facet_list\n"), Int32(facet_id(facet)))


def appendvertex(qh: Ref[QhT], vertex: Ref[Vertex]) raises QhullFailure:
    """qh_appendvertex: appends vertex to the end of qh.vertex_list (before qh.vertex_tail), sets v.newfacet."""
    var tail = qh[].vertex_tail
    if tail == qh[].newvertex_list:
        qh[].newvertex_list = vertex
    vertex[].put(Vertex.NEWFACET, True)
    vertex[].previous = tail[].previous
    vertex[].next = tail
    if tail[].previous:
        tail[].previous[].next = vertex
    else:
        qh[].vertex_list = vertex
    tail[].previous = vertex
    qh[].num_vertices = qh[].num_vertices + 1
    if tracing(qh, 4):
        fprintf(qh, 4045, ferr(qh).address, cformat("qh_appendvertex: append v%d to qh.newvertex_list and set v.newfacet\n"), Int32(vertex_id(vertex)))


def removefacet(qh: Ref[QhT], facet: Ref[Facet]) raises QhullFailure:
    """qh_removefacet: unlinks facet from qh.facet_list and updates qh.newfacet_list, facet_next, visible_list."""
    var next = facet[].next
    var previous = facet[].previous
    if facet == qh[].newfacet_list:
        qh[].newfacet_list = next
    if facet == qh[].facet_next:
        qh[].facet_next = next
    if facet == qh[].visible_list:
        qh[].visible_list = next
    if previous:
        previous[].next = next
        next[].previous = previous
    else:
        qh[].facet_list = next
        qh[].facet_list[].previous = None
    qh[].num_facets = qh[].num_facets - 1
    if tracing(qh, 4):
        fprintf(qh, 4057, ferr(qh).address, cformat("qh_removefacet: removed f%d from facet_list, newfacet_list, and visible_list\n"), Int32(facet_id(facet)))


def removevertex(qh: Ref[QhT], vertex: Ref[Vertex]) raises QhullFailure:
    """qh_removevertex: unlinks vertex from qh.vertex_list and updates qh.newvertex_list."""
    var next = vertex[].next
    var previous = vertex[].previous
    if tracing(qh, 4):
        fprintf(qh, 4058, ferr(qh).address, cformat("qh_removevertex: remove v%d from qh.vertex_list\n"), Int32(vertex_id(vertex)))
    if vertex == qh[].newvertex_list:
        qh[].newvertex_list = next
    if previous:
        previous[].next = next
        next[].previous = previous
    else:
        qh[].vertex_list = next
        qh[].vertex_list[].previous = None
    qh[].num_vertices = qh[].num_vertices - 1


# --- new facets and ridges ---

def newfacet(qh: Ref[QhT]) raises QhullFailure -> Ref[Facet]:
    """qh_newfacet: a new simplicial, good facet with an empty neighbor set of size hull_dim."""
    var facet = mem_alloc_quick[Facet](qh, Int32(FACET_SIZE))
    clear(facet)
    if qh[].facet_id == qh[].tracefacet_id:
        qh[].tracefacet = facet
    var id = qh[].facet_id
    qh[].facet_id = id + 1
    facet[].id = id
    facet[].neighbors = set_new[Facet](qh, qh[].hull_dim)
    facet[].furthestdist = 0.0  # !qh_COMPUTEfurthest
    if qh[].FORCEoutput and qh[].APPROXhull:  # qh_MAXoutside
        facet[].maxoutside = qh[].MINoutside
    else:
        facet[].maxoutside = qh[].DISTround
    facet[].put(Facet.SIMPLICIAL, True)
    facet[].put(Facet.GOOD, True)
    facet[].put(Facet.NEWFACET, True)
    if tracing(qh, 4):
        fprintf(qh, 4055, ferr(qh).address, cformat("qh_newfacet: created facet f%d\n"), Int32(facet_id(facet)))
    return facet


def newridge(qh: Ref[QhT]) raises QhullFailure -> Ref[Ridge]:
    """qh_newridge: a new ridge."""
    var ridge = mem_alloc_quick[Ridge](qh, Int32(RIDGE_SIZE))
    clear(ridge)
    zinc_(qh, Ztotridges)
    if qh[].ridge_id == UINT_MAX:
        fprintf(qh, 7074, ferr(qh).address, cformat("qhull warning: more than 2^32 ridges.  Qhull results are OK.  Since the ridge ID wraps around to 0, two ridges may have the same identifier.\n"))
    var id = qh[].ridge_id
    qh[].ridge_id = id + 1
    ridge[].id = id
    if tracing(qh, 4):
        fprintf(qh, 4056, ferr(qh).address, cformat("qh_newridge: created ridge r%d\n"), Int32(id))
    return ridge


def makenewfacet(qh: Ref[QhT], vertices: Set[Vertex], toporient: Bool, horizon: Ref[Facet]) raises QhullFailure -> Ref[Facet]:
    """qh_makenewfacet: a new facet of vertices, with horizon as its first neighbor, appended to qh.facet_list."""
    if vertices:
        for vertex in vertices:
            if not vertex[].has(Vertex.NEWFACET):
                removevertex(qh, vertex)
                appendvertex(qh, vertex)
    var facet = newfacet(qh)
    facet[].vertices = vertices
    if toporient:
        facet[].put(Facet.TOPORIENT, True)
    if horizon:
        set_append(qh, facet[].neighbors, horizon)
    appendfacet(qh, facet)
    return facet


def makenewplanes(qh: Ref[QhT]) raises QhullFailure:
    """qh_makenewplanes: hyperplanes for the new facets of qh.newfacet_list (except mergehorizon facets)."""
    if tracing(qh, 4):
        fprintf(qh, 4074, ferr(qh).address, cformat("qh_makenewplanes: make new hyperplanes for facets on qh.newfacet_list f%d\n"), Int32(facet_id(qh[].newfacet_list)))
    var facet = qh[].newfacet_list
    while facet and facet[].next:
        if not facet[].has(Facet.MERGEHORIZON):
            setfacetplane(qh, facet)
        facet = facet[].next
    if qh[].JOGGLEmax < REALmax / 2:
        var value = -wval_(qh, Wnewvertexmax)
        if qh[].min_vertex > value:
            qh[].min_vertex = value


def makenew_nonsimplicial(qh: Ref[QhT], visible: Ref[Facet], apex: Ref[Vertex], mut numnew: Int32) raises QhullFailure -> Ref[Facet]:
    """qh_makenew_nonsimplicial: new facets for the ridges of a non-simplicial visible facet to its horizon."""
    var newfacet = Ref[Facet]()
    var ridges = visible[].ridges
    if not ridges:
        return newfacet
    for ridge in ridges:
        var ridgeid = ridge[].id
        var neighbor = otherfacet_(ridge, visible)
        if neighbor[].has(Facet.VISIBLE):
            if not qh[].NEWtentative:
                if neighbor[].visitid == qh[].visit_id:
                    if qh[].traceridge == ridge:
                        qh[].traceridge = None
                    set_free(qh, ridge[].vertices)
                    mem_free_quick(qh, ridge, Int32(RIDGE_SIZE))
        else:
            var toporient = ridge[].top == visible
            var vertices = set_new[Vertex](qh, qh[].hull_dim)
            set_append(qh, vertices, apex)
            set_append_set(qh, vertices, ridge[].vertices)
            newfacet = makenewfacet(qh, vertices, toporient, neighbor)
            numnew = numnew + 1
            if neighbor[].has(Facet.COPLANARHORIZON):
                newfacet[].put(Facet.MERGEHORIZON, True)
                if not neighbor[].has(Facet.SEEN):
                    newfacet[].f = newfacet  # f.samecycle
                    neighbor[].f = newfacet  # f.newcycle
                else:
                    var samecycle = neighbor[].f
                    newfacet[].f = samecycle[].f
                    samecycle[].f = newfacet
            if qh[].NEWtentative:
                if not neighbor[].has(Facet.SIMPLICIAL):
                    set_append(qh, newfacet[].ridges, ridge)
            else:
                if neighbor[].has(Facet.SEEN):
                    if neighbor[].has(Facet.SIMPLICIAL):
                        fprintf(qh, 6105, ferr(qh).address, cformat("qhull internal error (qh_makenew_nonsimplicial): simplicial f%d sharing two ridges with f%d\n"), Int32(facet_id(neighbor)), Int32(facet_id(visible)))
                        errexit2(qh, qh_ERRqhull, neighbor, visible)
                    set_append(qh, neighbor[].neighbors, newfacet)
                else:
                    set_replace(qh, neighbor[].neighbors, visible, newfacet)
                if neighbor[].has(Facet.SIMPLICIAL):
                    _ = set_del(neighbor[].ridges, ridge)
                    delridge(qh, ridge)
                else:
                    set_append(qh, newfacet[].ridges, ridge)
                    if toporient:
                        ridge[].top = newfacet
                        ridge[].put(Ridge.SIMPLICIALTOP, True)
                    else:
                        ridge[].bottom = newfacet
                        ridge[].put(Ridge.SIMPLICIALBOT, True)
            if tracing(qh, 4):
                fprintf(qh, 4048, ferr(qh).address, cformat("qh_makenew_nonsimplicial: created facet f%d from v%d and r%d of horizon f%d\n"), Int32(facet_id(newfacet)), Int32(vertex_id(apex)), Int32(ridgeid), Int32(facet_id(neighbor)))
        neighbor[].put(Facet.SEEN, True)
    return newfacet


def makenew_simplicial(qh: Ref[QhT], visible: Ref[Facet], apex: Ref[Vertex], mut numnew: Int32) raises QhullFailure -> Ref[Facet]:
    """qh_makenew_simplicial: new facets for the horizon neighbors of a simplicial visible facet."""
    var newfacet = Ref[Facet]()
    var horizonskipcell = Int32(0)
    var visibleskipcell = Int32(0)
    var neighbors = visible[].neighbors
    if not neighbors:
        return newfacet
    for neighbor in neighbors:
        if not neighbor[].has(Facet.SEEN) and not neighbor[].has(Facet.VISIBLE):
            var vertices = facetintersect(qh, neighbor, visible, horizonskipcell, visibleskipcell, 1)
            vertices[0] = apex
            var horizonskip = horizonskipcell
            var visibleskip = visibleskipcell
            var flip = (horizonskip & 1) ^ (visibleskip & 1)
            var toporient: Int32
            if neighbor[].has(Facet.TOPORIENT):
                toporient = horizonskip & 1
            else:
                toporient = (horizonskip & 1) ^ 1
            newfacet = makenewfacet(qh, vertices, toporient != 0, neighbor)
            numnew = numnew + 1
            if neighbor[].has(Facet.COPLANARHORIZON) and (qh[].PREmerge or qh[].MERGEexact):
                newfacet[].f = newfacet  # f.samecycle
                newfacet[].put(Facet.MERGEHORIZON, True)
            if not qh[].NEWtentative:
                neighbor[].neighbors[Int(horizonskip)] = newfacet
            if tracing(qh, 4):
                fprintf(qh, 4049, ferr(qh).address, cformat("qh_makenew_simplicial: create facet f%d top %d from v%d and horizon f%d skip %d top %d and visible f%d skip %d, flip? %d\n"), Int32(facet_id(newfacet)), Int32(toporient), Int32(vertex_id(apex)), Int32(facet_id(neighbor)), Int32(horizonskip), Int32(neighbor[].has(Facet.TOPORIENT)), Int32(facet_id(visible)), Int32(visibleskip), Int32(flip))
    return newfacet


def attachnewfacets(qh: Ref[QhT]) raises QhullFailure:
    """qh_attachnewfacets: deletes the interior ridges and attaches the horizon facets to the new facets."""
    if tracing(qh, 3):
        fprintf(qh, 3012, ferr(qh).address, cformat("qh_attachnewfacets: delete interior ridges\n"))
    if qh[].CHECKfrequently:
        checkdelridge(qh)
    var visitid = qh[].visit_id + 1
    qh[].visit_id = visitid
    var visible = qh[].visible_list
    while visible and visible[].has(Facet.VISIBLE):
        visible[].visitid = visitid
        var ridges = visible[].ridges
        if ridges:
            for ridge in ridges:
                var neighbor = otherfacet_(ridge, visible)
                if neighbor[].visitid == qh[].visit_id or (
                        not neighbor[].has(Facet.VISIBLE) and neighbor[].has(Facet.SIMPLICIAL)):
                    if not neighbor[].has(Facet.VISIBLE):
                        _ = set_del(neighbor[].ridges, ridge)
                    delridge(qh, ridge)
        visible = visible[].next
    if tracing(qh, 1):
        fprintf(qh, 1017, ferr(qh).address, cformat("qh_attachnewfacets: attach horizon facets to new facets\n"))
    var newfacet = qh[].newfacet_list
    while newfacet and newfacet[].next:
        var horizon = newfacet[].neighbors[0]
        if horizon[].has(Facet.SIMPLICIAL):
            var found = Ref[Facet]()
            var neighbors = horizon[].neighbors
            if neighbors:
                var neighborp = neighbors.slots()
                while True:
                    var neighbor = neighborp[]
                    neighborp += 1
                    if not neighbor:
                        break
                    if neighbor[].has(Facet.VISIBLE):
                        if found:
                            if set_equal_skip(newfacet[].vertices, 0, horizon[].vertices,
                                              set_index_(horizon[].neighbors, neighborp)) != 0:
                                found = neighbor
                                break
                        else:
                            found = neighbor
            if found:
                found[].f = newfacet  # f.replace
                set_replace(qh, horizon[].neighbors, found, newfacet)
            else:
                fprintf(qh, 6102, ferr(qh).address, cformat("qhull internal error (qh_attachnewfacets): could not find visible facet for horizon f%d of newfacet f%d\n"), Int32(facet_id(horizon)), Int32(facet_id(newfacet)))
                errexit2(qh, qh_ERRqhull, horizon, newfacet)
        else:
            var neighbors = horizon[].neighbors
            if neighbors:
                var neighborp = neighbors.slots()
                while True:
                    var neighbor = neighborp[]
                    neighborp += 1
                    if not neighbor:
                        break
                    if neighbor[].has(Facet.VISIBLE):
                        neighbor[].f = newfacet  # f.replace
                        _ = set_delnth(qh, horizon[].neighbors,
                                       set_index_(horizon[].neighbors, neighborp))
                        neighborp -= 1  # repeat
            set_append(qh, horizon[].neighbors, newfacet)
            var ridge = newfacet[].ridges[0]
            if ridge[].top == horizon:
                ridge[].bottom = newfacet
                ridge[].put(Ridge.SIMPLICIALBOT, True)
            else:
                ridge[].top = newfacet
                ridge[].put(Ridge.SIMPLICIALTOP, True)
        newfacet = newfacet[].next
    if tracing(qh, 4):
        fprintf(qh, 4094, ferr(qh).address, cformat("qh_attachnewfacets: clear f.ridges and f.neighbors for visible facets, may become invalid before qh_deletevisible\n"))
    visible = qh[].visible_list
    while visible and visible[].has(Facet.VISIBLE):
        if visible[].ridges:
            visible[].ridges[0] = None
        visible[].neighbors[0] = None
        visible = visible[].next
    qh[].NEWtentative = False
    qh[].NEWfacets = True
    if qh[].PRINTstatistics:
        visible = qh[].visible_list
        while visible and visible[].has(Facet.VISIBLE):
            if not visible[].f:
                zinc_(qh, Zinsidevisible)
            visible = visible[].next


def delfacet(qh: Ref[QhT], facet: Ref[Facet]) raises QhullFailure:
    """qh_delfacet: removes facet from qh.facet_list and frees it with its normal, center and sets."""
    if tracing(qh, 3):
        fprintf(qh, 3057, ferr(qh).address, cformat("qh_delfacet: delete f%d\n"), Int32(facet_id(facet)))
    if qh[].CHECKfrequently or qh[].VERIFYoutput:
        if not qh[].NOerrexit:
            checkdelfacet(qh, facet, qh[].facet_mergeset)
            checkdelfacet(qh, facet, qh[].degen_mergeset)
            checkdelfacet(qh, facet, qh[].vertex_mergeset)
    if facet == qh[].tracefacet:
        qh[].tracefacet = None
    if facet == qh[].GOODclosest:
        qh[].GOODclosest = None
    removefacet(qh, facet)
    if not facet[].has(Facet.TRICOPLANAR) or facet[].has(Facet.KEEPCENTRUM):
        mem_free_quick(qh, facet[].normal, qh[].normal_size)
        if qh[].CENTERtype == AS_VORONOI:
            mem_free_quick(qh, facet[].center, qh[].center_size)
        else:
            mem_free_quick(qh, facet[].center, qh[].normal_size)
    set_free(qh, facet[].neighbors)
    if facet[].ridges:
        set_free(qh, facet[].ridges)
    set_free(qh, facet[].vertices)
    if facet[].outsideset:
        set_free(qh, facet[].outsideset)
    if facet[].coplanarset:
        set_free(qh, facet[].coplanarset)
    mem_free_quick(qh, facet, Int32(FACET_SIZE))


def deletevisible(qh: Ref[QhT]) raises QhullFailure:
    """qh_deletevisible: deletes the visible facets of qh.visible_list and the vertices of qh.del_vertices."""
    var numvisible: Int32 = 0
    var numdel = set_size(qh, qh[].del_vertices)
    if tracing(qh, 1):
        fprintf(qh, 1018, ferr(qh).address, cformat("qh_deletevisible: delete %d visible facets and %d vertices\n"), Int32(qh[].num_visible), Int32(numdel))
    var visible = qh[].visible_list
    while visible and visible[].has(Facet.VISIBLE):
        var nextfacet = visible[].next
        numvisible += 1
        delfacet(qh, visible)
        visible = nextfacet
    if numvisible != qh[].num_visible:
        fprintf(qh, 6103, ferr(qh).address, cformat("qhull internal error (qh_deletevisible): qh->num_visible %d is not number of visible facets %d\n"), Int32(qh[].num_visible), Int32(numvisible))
        errexit(qh, qh_ERRqhull)
    qh[].num_visible = 0
    zadd_(qh, Zvisfacettot, numvisible)
    zmax_(qh, Zvisfacetmax, numvisible)
    zadd_(qh, Zdelvertextot, numdel)
    zmax_(qh, Zdelvertexmax, numdel)
    var del_vertices = qh[].del_vertices
    if del_vertices:
        for vertex in del_vertices:
            delvertex(qh, vertex)
    set_truncate(qh, qh[].del_vertices, 0)


# --- neighbors of new facets ---

def facetintersect(qh: Ref[QhT], facet_a: Ref[Facet], facet_b: Ref[Facet], mut skip_a: Int32, mut skip_b: Int32,
                   prepend: Int32) raises QhullFailure -> Set[Vertex]:
    """qh_facetintersect: the vertices of facet_a without the one opposite facet_b (simplicial neighbors)."""
    var dim = qh[].hull_dim
    var i: Int32 = 0
    var j: Int32 = 0
    var neighbors_a = facet_a[].neighbors.slots()
    var neighbors_b = facet_b[].neighbors.slots()
    if facet_b == neighbors_a[]:
        skip_a = 0
    elif facet_b == neighbors_a[1]:
        skip_a = 1
    elif facet_b == neighbors_a[2]:
        skip_a = 2
    else:
        neighbors_a += 3
        i = 3
        while i < dim:
            var neighbor = neighbors_a[]
            neighbors_a += 1
            if facet_b == neighbor:
                skip_a = i
                break
            i += 1
    if facet_a == neighbors_b[]:
        skip_b = 0
    elif facet_a == neighbors_b[1]:
        skip_b = 1
    elif facet_a == neighbors_b[2]:
        skip_b = 2
    else:
        neighbors_b += 3
        j = 3
        while j < dim:
            var neighbor = neighbors_b[]
            neighbors_b += 1
            if facet_a == neighbor:
                skip_b = j
                break
            j += 1
    if i >= dim or j >= dim:
        fprintf(qh, 6104, ferr(qh).address, cformat("qhull internal error (qh_facetintersect): f%d or f%d not in other's neighbors\n"), Int32(facet_id(facet_a)), Int32(facet_id(facet_b)))
        errexit2(qh, qh_ERRqhull, facet_a, facet_b)
    var intersect = set_new_delnthsorted(qh, facet_a[].vertices, dim, skip_a, prepend)
    if tracing(qh, 4):
        fprintf(qh, 4047, ferr(qh).address, cformat("qh_facetintersect: f%d skip %d matches f%d skip %d\n"), Int32(facet_id(facet_a)), Int32(skip_a), Int32(facet_id(facet_b)), Int32(skip_b))
    return intersect


def gethash[T: AnyType](
    qh: Ref[QhT], hashsize: Int32, set: Set[T], size: Int32, firstindex: Int32, skipelem: Ref[T]
) raises QhullFailure -> Int32:
    """qh_gethash: the hash of the elements of set from firstindex, without skipelem, modulo hashsize."""
    var elemp = (set.slots() + Int(firstindex))
    var skip = Int64(skipelem.address)
    var hash: Int64
    var count = size - firstindex
    if count == 1:
        hash = Int64(elemp[].address) - skip
    elif count == 2:
        hash = Int64(elemp[].address) + Int64(elemp[1].address) - skip
    elif count == 3:
        hash = Int64(elemp[].address) + Int64(elemp[1].address) + Int64(elemp[2].address) - skip
    elif count == 4:
        hash = (Int64(elemp[].address) + Int64(elemp[1].address) + Int64(elemp[2].address)
                + Int64(elemp[3].address) - skip)
    elif count == 5:
        hash = (Int64(elemp[].address) + Int64(elemp[1].address) + Int64(elemp[2].address)
                + Int64(elemp[3].address) + Int64(elemp[4].address) - skip)
    elif count == 6:
        hash = (Int64(elemp[].address) + Int64(elemp[1].address) + Int64(elemp[2].address)
                + Int64(elemp[3].address) + Int64(elemp[4].address)
                + Int64(elemp[5].address) - skip)
    else:
        hash = 0
        var i: Int64 = 3
        while True:
            var e = Int64(elemp[].address)
            elemp += 1
            if e != skip:
                hash ^= (e << i) + (e >> (32 - i))
                i += 3
                if i >= 32:
                    i -= 32
            if not elemp[]:
                break
    if hashsize < 0:
        fprintf(qh, 6202, ferr(qh).address, cformat("qhull internal error: negative hashsize %d passed to qh_gethash [poly_r.c]\n"), Int32(hashsize))
        errexit2(qh, qh_ERRqhull, None, None)
    var uresult = hash.cast[DType.uint32]()
    uresult %= UInt32(hashsize)
    return Int32(uresult)


def getreplacement(qh: Ref[QhT], visible: Ref[Facet]) raises QhullFailure -> Ref[Facet]:
    """qh_getreplacement: the replacement of a visible facet (f.replace until not visible)."""
    var count: UInt32 = 0
    var result = visible
    while result and result[].has(Facet.VISIBLE):
        result = result[].f  # f.replace
        var over = count > qh[].facet_id
        count += 1
        if over:
            infiniteloop(qh, visible)
    return result


def matchvertices(qh: Ref[QhT], firstindex: Int32, vertices_a: Set[Vertex], skip_a: Int32, vertices_b: Set[Vertex],
                  mut skip_b: Int32, mut same: CBool) raises QhullFailure -> Bool:
    """qh_matchvertices: True if vertices_a without skip_a equals vertices_b without one vertex (its index in
    skip_b); same is True if both skips have the same parity."""
    var elem_ap = (vertices_a.slots() + Int(firstindex))
    var elem_bp = (vertices_b.slots() + Int(firstindex))
    var skip_bp = Ref[Ref[Vertex]]()
    var skip_ap = (vertices_a.slots() + Int(skip_a))
    while True:
        if elem_ap != skip_ap:
            while True:
                var differ = elem_ap[] != elem_bp[]
                elem_bp += 1
                if not differ:
                    break
                if skip_bp:
                    return False
                skip_bp = elem_bp
        elem_ap += 1
        if not elem_ap[]:
            break
    if not skip_bp:
        elem_bp += 1
        skip_bp = elem_bp
    skip_b = set_index_(vertices_b, skip_bp)
    same = (skip_a & 1) == (skip_b & 1)
    if tracing(qh, 4):
        fprintf(qh, 4054, ferr(qh).address, cformat("qh_matchvertices: matched by skip %d(v%d) and skip %d(v%d) same? %d\n"), Int32(skip_a), Int32(vertex_id(skip_ap[])), Int32(skip_b), Int32(vertex_id(skip_bp[-1])), Int32(same.value))
    return True


def matchneighbor(qh: Ref[QhT], newfacet: Ref[Facet], newskip: Int32, hashsize: Int32, mut hashcount: Int32) raises QhullFailure:
    """qh_matchneighbor: matches newfacet's ridge opposite newskip with a facet in qh.hash_table, else adds it;
    duplicate ridges are marked qh_DUPLICATEridge."""
    var newfound = False
    var skipcell = Int32(0)
    var samecell = CBool(False)
    var hash = gethash(qh, hashsize, newfacet[].vertices, qh[].hull_dim, 1,
                       newfacet[].vertices[Int(newskip)])
    if tracing(qh, 4):
        fprintf(qh, 4050, ferr(qh).address, cformat("qh_matchneighbor: newfacet f%d skip %d hash %d hashcount %d\n"), Int32(facet_id(newfacet)), Int32(newskip), Int32(hash), Int32(hashcount))
    zinc_(qh, Zhashlookup)
    var scan = hash
    while True:
        var facet = qh[].hash_table[Int(scan)]
        if not facet:
            break
        if facet == newfacet:
            newfound = True
        else:
            zinc_(qh, Zhashtests)
            if matchvertices(qh, 1, newfacet[].vertices, newskip, facet[].vertices,
                             skipcell, samecell):
                var skip = skipcell
                var same = Bool(samecell)
                if newfacet[].vertices[Int(newskip)] == facet[].vertices[Int(skip)]:
                    joggle_restart(qh, "two new facets with the same vertices")
                    fprintf(qh, 7084, ferr(qh).address, cformat("qhull topology warning (qh_matchneighbor): will merge vertices to undo new facets -- f%d and f%d have the same vertices (skip %d, skip %d) and same horizon ridges to f%d and f%d\n"), Int32(facet_id(facet)), Int32(facet_id(newfacet)), Int32(skip), Int32(newskip), Int32(facet_id(facet[].neighbors[0])), Int32(facet_id(newfacet[].neighbors[0])))
                var ismatch = same == (newfacet[].has(Facet.TOPORIENT)
                                       ^ facet[].has(Facet.TOPORIENT))
                var matchfacet = facet[].neighbors[Int(skip)]
                if ismatch and not matchfacet:
                    facet[].neighbors[Int(skip)] = newfacet
                    newfacet[].neighbors[Int(newskip)] = facet
                    hashcount = hashcount - 1
                    if tracing(qh, 4):
                        fprintf(qh, 4051, ferr(qh).address, cformat("qh_matchneighbor: f%d skip %d matched with new f%d skip %d\n"), Int32(facet_id(facet)), Int32(skip), Int32(facet_id(newfacet)), Int32(newskip))
                    return
                if not qh[].PREmerge and not qh[].MERGEexact:
                    joggle_restart(qh, "a ridge with more than two neighbors")
                    fprintf(qh, 6107, ferr(qh).address, cformat("qhull topology error: facets f%d, f%d and f%d meet at a ridge with more than 2 neighbors.  Can not continue due to no qh.PREmerge and no 'Qx' (MERGEexact)\n"), Int32(facet_id(facet)), Int32(facet_id(newfacet)), Int32(getid_(matchfacet)))
                    errexit2(qh, qh_ERRtopology, facet, newfacet)
                newfacet[].neighbors[Int(newskip)] = DUPLICATE_RIDGE
                newfacet[].put(Facet.DUPRIDGE, True)
                addhash(newfacet, qh[].hash_table, hashsize, hash)
                hashcount = hashcount + 1
                if matchfacet != DUPLICATE_RIDGE:
                    facet[].neighbors[Int(skip)] = DUPLICATE_RIDGE
                    facet[].put(Facet.DUPRIDGE, True)
                    if matchfacet:
                        var matchskip = set_index(matchfacet[].neighbors, facet)
                        if matchskip < 0:
                            fprintf(qh, 6260, ferr(qh).address, cformat("qhull topology error (qh_matchneighbor): matchfacet f%d is in f%d neighbors but not vice versa.  Can not continue.\n"), Int32(facet_id(matchfacet)), Int32(facet_id(facet)))
                            errexit2(qh, qh_ERRtopology, matchfacet, facet)
                        matchfacet[].neighbors[Int(matchskip)] = DUPLICATE_RIDGE
                        matchfacet[].put(Facet.DUPRIDGE, True)
                        addhash(matchfacet, qh[].hash_table, hashsize, hash)
                        hashcount = hashcount + 2
                if tracing(qh, 4):
                    fprintf(qh, 4052, ferr(qh).address, cformat("qh_matchneighbor: new f%d skip %d duplicates ridge for f%d skip %d matching f%d ismatch %d at hash %d\n"), Int32(facet_id(newfacet)), Int32(newskip), Int32(facet_id(facet)), Int32(skip), Int32(Int64(-2) if matchfacet == DUPLICATE_RIDGE else getid_(matchfacet)), Int32(ismatch), Int32(hash))
                return
        scan += 1
        if scan >= hashsize:
            scan = 0
    if not newfound:
        qh[].hash_table[Int(scan)] = newfacet
    hashcount = hashcount + 1
    if tracing(qh, 4):
        fprintf(qh, 4053, ferr(qh).address, cformat("qh_matchneighbor: no match for f%d skip %d at hash %d\n"), Int32(facet_id(newfacet)), Int32(newskip), Int32(hash))


def matchnewfacets(qh: Ref[QhT]) raises QhullFailure -> Float64:
    """qh_matchnewfacets: matches the neighbors of the new facets of qh.newfacet_list through a hash table;
    returns the maximum distance of a duplicate-ridge merge."""
    var numnew: Int32 = 0
    var hashcount = Int32(0)
    var maxdupdist: Float64 = 0.0
    var dim = qh[].hull_dim
    if tracing(qh, 1):
        fprintf(qh, 1019, ferr(qh).address, cformat("qh_matchnewfacets: match neighbors for new facets.\n"))
    var newfacet = qh[].newfacet_list
    while newfacet and newfacet[].next:
        numnew += 1
        var neighbors = newfacet[].neighbors  # inline qh_setzero(qh, newfacet->neighbors, 1, hull_dim)
        neighbors.size_slot() = dim + 1
        for k in range(1, Int(dim) + 1):
            neighbors[k] = None
        newfacet = newfacet[].next
    _ = newhashtable(qh, numnew * (qh[].hull_dim - 1))
    var hashsize = set_size(qh, qh[].hash_table)
    newfacet = qh[].newfacet_list
    while newfacet and newfacet[].next:
        if not newfacet[].has(Facet.SIMPLICIAL):
            fprintf(qh, 6377, ferr(qh).address, cformat("qhull internal error (qh_matchnewfacets): expecting simplicial facets on qh.newfacet_list f%d for qh_matchneighbors, qh_matchneighbor, and qh_matchdupridge.  Got non-simplicial f%d\n"), Int32(facet_id(qh[].newfacet_list)), Int32(facet_id(newfacet)))
            errexit2(qh, qh_ERRqhull, newfacet, qh[].newfacet_list)
        for newskip in range(1, Int(qh[].hull_dim)):
            matchneighbor(qh, newfacet, Int32(newskip), hashsize, hashcount)
        newfacet = newfacet[].next
    if hashcount != 0:
        joggle_restart(qh, "ridge with multiple neighbors")
        if hashcount != 0:
            newfacet = qh[].newfacet_list
            while newfacet and newfacet[].next:
                if newfacet[].has(Facet.DUPRIDGE):
                    var neighbors = newfacet[].neighbors
                    if neighbors:  # FOREACHneighbor_i_
                        var neighbor_i: Int32 = 0
                        var neighbor = neighbors[0]
                        var neighbor_n = set_size(qh, neighbors)
                        while neighbor_i < neighbor_n:
                            if neighbor == DUPLICATE_RIDGE:
                                var maxdist2 = matchdupridge(qh, newfacet, neighbor_i, hashsize, hashcount)
                                if maxdupdist < maxdist2:
                                    maxdupdist = maxdist2
                            neighbor_i += 1
                            neighbor = newfacet[].neighbors[Int(neighbor_i)]
                newfacet = newfacet[].next
    if hashcount != 0:
        fprintf(qh, 6108, ferr(qh).address, cformat("qhull internal error (qh_matchnewfacets): %d neighbors did not match up\n"), Int32(hashcount))
        printhashtable(qh, ferr(qh))
        errexit(qh, qh_ERRqhull)
    if tracing(qh, 3):
        var numunused: Int32 = 0
        var table = qh[].hash_table
        if table:  # FOREACHfacet_i_
            var facet_i: Int32 = 0
            var facet = table[0]
            var facet_n = set_size(qh, table)
            while facet_i < facet_n:
                if not facet:
                    numunused += 1
                facet_i += 1
                facet = qh[].hash_table[Int(facet_i)]
        fprintf(qh, 3063, ferr(qh).address, cformat("qh_matchnewfacets: maxdupdist %2.2g, new facets %d, unused hash entries %d, hashsize %d\n"), Float64(maxdupdist), Int32(numnew), Int32(numunused), Int32(set_size(qh, qh[].hash_table)))
    set_free(qh, qh[].hash_table)
    if qh[].PREmerge or qh[].MERGEexact:
        if tracing(qh, 4):
            printfacetlist(qh, qh[].newfacet_list, None, ALL)
    return maxdupdist


# --- vertex neighbors ---

def delete_interior_vertices(qh: Ref[QhT], msgcode: Int32, fmt: StaticString, check_neighbors: Bool) raises QhullFailure:
    """The last loop of qh_update_vertexneighbors(_cone): marks the vertices of visible facets that are not
    on a new facet (and, with check_neighbors, have only visible neighbors) as deleted."""
    var visible = qh[].visible_list
    while visible and visible[].has(Facet.VISIBLE):
        for vertex in visible[].vertices:
            if not vertex[].has(Vertex.NEWFACET) and not vertex[].has(Vertex.DELETED):
                var stays = False
                if check_neighbors:
                    for neighbor in vertex[].neighbors:
                        if not neighbor[].has(Facet.VISIBLE):
                            stays = True
                            break
                if stays:
                    _ = set_del(vertex[].neighbors, visible)
                else:
                    vertex[].put(Vertex.DELETED, True)
                    set_append(qh, qh[].del_vertices, vertex)
                    if tracing(qh, 2):
                        fprintf(qh, msgcode, ferr(qh).address, cformat(fmt), Int32(pointid(qh, vertex[].point)), Int32(vertex_id(vertex)), Int32(facet_id(visible)))
        visible = visible[].next


def update_vertexneighbors(qh: Ref[QhT]) raises QhullFailure:
    """qh_update_vertexneighbors: updates v.neighbors for the new facets and deletes the interior vertices."""
    if qh[].VERTEXneighbors:
        if tracing(qh, 3):
            fprintf(qh, 3013, ferr(qh).address, cformat("qh_update_vertexneighbors: update v.neighbors for qh.newvertex_list (v%d) and qh.newfacet_list (f%d)\n"), Int32(vgetid_(qh[].newvertex_list)), Int32(getid_(qh[].newfacet_list)))
        var vertex = qh[].newvertex_list
        while vertex and vertex[].next:
            var neighborcount: Int32 = 0
            var neighbors = vertex[].neighbors
            if neighbors:
                var neighborp = neighbors.slots()
                while True:
                    var neighbor = neighborp[]
                    neighborp += 1
                    if not neighbor:
                        break
                    if neighbor[].has(Facet.VISIBLE):
                        neighborcount += 1
                        neighborp[-1] = None  # SETref_(neighbor)= NULL
            if neighborcount:
                if tracing(qh, 4):
                    fprintf(qh, 4046, ferr(qh).address, cformat("qh_update_vertexneighbors: delete %d of %d vertex neighbors for v%d.  Removes to-be-deleted, visible facets\n"), Int32(neighborcount), Int32(set_size(qh, vertex[].neighbors)), Int32(vertex_id(vertex)))
                set_compact(qh, vertex[].neighbors)
            vertex = vertex[].next
        var newfacet = qh[].newfacet_list
        while newfacet and newfacet[].next:
            var first_newfacet = qh[].first_newfacet
            var append = first_newfacet != 0 and newfacet[].id >= first_newfacet
            var vertices = newfacet[].vertices
            if vertices:
                for v in vertices:
                    if append:
                        set_append(qh, v[].neighbors, newfacet)
                    else:
                        _ = set_unique(qh, v[].neighbors, newfacet)
            newfacet = newfacet[].next
        if tracing(qh, 3):
            fprintf(qh, 3058, ferr(qh).address, cformat("qh_update_vertexneighbors: delete interior vertices for qh.visible_list (f%d)\n"), Int32(getid_(qh[].visible_list)))
        delete_interior_vertices(qh, 2041,
                                 "qh_update_vertexneighbors: delete interior vertex p%d(v%d) of visible f%d\n", True)
    else:
        if tracing(qh, 3):
            fprintf(qh, 3058, ferr(qh).address, cformat("qh_update_vertexneighbors: delete old vertices for qh.visible_list (f%d)\n"), Int32(getid_(qh[].visible_list)))
        delete_interior_vertices(qh, 2042,
                                 "qh_update_vertexneighbors: will delete interior vertex p%d(v%d) of visible f%d\n",
                                 False)


def update_vertexneighbors_cone(qh: Ref[QhT]) raises QhullFailure:
    """qh_update_vertexneighbors_cone: as qh_update_vertexneighbors for a cone of new facets (qh_buildcone)."""
    if qh[].VERTEXneighbors:
        if tracing(qh, 3):
            fprintf(qh, 3059, ferr(qh).address, cformat("qh_update_vertexneighbors_cone: update v.neighbors for qh.newvertex_list (v%d) and qh.newfacet_list (f%d)\n"), Int32(vgetid_(qh[].newvertex_list)), Int32(getid_(qh[].newfacet_list)))
        var vertex = qh[].newvertex_list
        while vertex and vertex[].next:
            var delcount: Int32 = 0
            var neighbors = vertex[].neighbors
            if neighbors:
                var neighborp = neighbors.slots()
                while True:
                    var neighbor = neighborp[]
                    neighborp += 1
                    if not neighbor:
                        break
                    if neighbor[].has(Facet.VISIBLE):
                        delcount += 1
                        _ = set_delnth(qh, vertex[].neighbors,
                                       set_index_(vertex[].neighbors, neighborp))
                        neighborp -= 1  # repeat
            if delcount:
                if tracing(qh, 4):
                    fprintf(qh, 4021, ferr(qh).address, cformat("qh_update_vertexneighbors_cone: deleted %d visible vertexneighbors of v%d\n"), Int32(delcount), Int32(vertex_id(vertex)))
            vertex = vertex[].next
        var newfacet = qh[].newfacet_list
        while newfacet and newfacet[].next:
            var vertices = newfacet[].vertices
            if vertices:
                for v in vertices:
                    set_append(qh, v[].neighbors, newfacet)
            newfacet = newfacet[].next
        if tracing(qh, 3):
            fprintf(qh, 3065, ferr(qh).address, cformat("qh_update_vertexneighbors_cone: delete interior vertices, if any, for qh.visible_list (f%d)\n"), Int32(getid_(qh[].visible_list)))
        delete_interior_vertices(qh, 2102,
                                 "qh_update_vertexneighbors_cone: will delete interior vertex p%d(v%d) of visible f%d\n",
                                 True)
    else:
        if tracing(qh, 3):
            fprintf(qh, 3066, ferr(qh).address, cformat("qh_update_vertexneighbors_cone: delete interior vertices for qh.visible_list (f%d)\n"), Int32(getid_(qh[].visible_list)))
        delete_interior_vertices(qh, 2059,
                                 "qh_update_vertexneighbors_cone: will delete interior vertex p%d(v%d) of visible f%d\n",
                                 False)
