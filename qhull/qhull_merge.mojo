# Mojo port: henlamp.
# Copyright (c) 1993-2020 C.B. Barber.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Facet and vertex merging, ridge repair and convexity tests (merge_r.c).

Set iteration preserves the reference deletion and comparison order.
"""
from cstdio import cformat
from qhull_errors import QhullFailure
from qhull import Maybe, cstr, errexit, fprintf, maybe
from qhull_layout import *
from qhull_libqhull import (
    SECticks, buildtracing, cpu_clock, errexit2, local_tm, partitioncoplanar, partitionvisible, printsummary,
)
from qhull_geom2 import furthestvertex, hull_dim, outerinner, pointdist, vertex_bestdist, vertex_bestdist2
from qhull_geom import (
    distplane_value, fabs_, facet_id, ferr, fmax_, getangle, getcentrum, getdistance, getid_, next_visit_id,
    pointid, vertexneighbors,
)
from qhull_mem import mem_alloc_quick, mem_free, mem_free_quick
from qhull_poly import (
    ALL, NOT_ALL, AS_VORONOI, appendfacet, appendvertex, deletevisible, delridge, gethash, getreplacement,
    newfacet, newridge, otherfacet_, removefacet, removevertex, tracing, update_vertexneighbors, vertex_id,
    vgetid_,
)
from qhull_poly2 import (
    ALGORITHMfault, WIDEmaxoutside, addfacetvertex, checkconvex, checkfacet, checkpolygon, checkvertex, fmin_,
    infiniteloop, newhashtable, newvertex, prependfacet, printlists, qh_RESETvisible, replacefacetvertex,
    resetlists, ridge_id, vertexintersect, vertexintersect_new,
)
from qhull_set import (
    set_addnth, set_append, set_compact, set_copy, set_del, set_dellast, set_delnth, set_delnthsorted,
    set_delsorted, set_equal, set_equal_except, set_free, set_in, set_index, set_last, set_new_delnthsorted,
    set_replace, set_size, set_temp, set_tempfree, set_temppop, set_temppush, set_truncate, set_unique,
)
from qhull_stat import printallstatistics, wadd_, wmax_, zadd_, zinc_, zmax_, zval_
from qhull_sort import sort_set
from qhull_user import errprint
from qhull_io import printridge
from refs import CBool, Ref, Set
from structs import Facet, MERGE_RIDGE, Merge, QhT, Ridge, Vertex

# merge_r.h / user_r.h tuning constants
comptime RATIOpinchedsubridge: Float64 = 10.0  # qh_RATIOpinchedsubridge
comptime RATIOcoplanarapex: Float64 = 3.0  # qh_RATIOcoplanarapex
comptime RATIOtwisted: Float64 = 20.0  # qh_RATIOtwisted
comptime RATIOconcavehorizon: Float64 = 20.0  # qh_RATIOconcavehorizon
comptime RATIOconvexmerge: Float64 = 10.0  # qh_RATIOconvexmerge
comptime WIDEdupridge: Float64 = 50.0  # qh_WIDEdupridge
comptime WIDEduplicate: Float64 = 100.0  # qh_WIDEduplicate
comptime WIDEpinched: Float64 = 100.0  # qh_WIDEpinched
comptime ANGLEnone: Float64 = 2.0  # qh_ANGLEnone
comptime BESTcentrum: Int32 = 20  # qh_BESTcentrum
comptime BESTcentrum2: Int32 = 2  # qh_BESTcentrum2
comptime BESTnonconvex: Int32 = 15  # qh_BESTnonconvex
comptime MAXnewmerges: Int32 = 2  # qh_MAXnewmerges
comptime MAXnewcentrum: Int32 = 5  # qh_MAXnewcentrum
comptime MAXcoplanarcentrum = 10  # qh_MAXcoplanarcentrum
comptime DIMreduceBuild: Int32 = 5  # qh_DIMreduceBuild
comptime qh_MAXnummerge = 511  # qh_MAXnummerge (f.nummerge is 9 bits)
comptime MERGEapex = True  # qh_MERGEapex

# mergeType
comptime MRGcoplanar: Int32 = 1
comptime MRGanglecoplanar: Int32 = 2
comptime MRGconcave: Int32 = 3
comptime MRGconcavecoplanar: Int32 = 4
comptime MRGtwisted: Int32 = 5
comptime MRGflip: Int32 = 6
comptime MRGdupridge: Int32 = 7
comptime MRGsubridge: Int32 = 8
comptime MRGvertices: Int32 = 9
comptime MRGdegen: Int32 = 10
comptime MRGredundant: Int32 = 11
comptime MRGmirror: Int32 = 12
comptime MRGcoplanarhorizon: Int32 = 13

@inline(.always)
def rgetid_(ridge: Ref[Ridge]) -> Int64:
    """getid_ for a ridge: its id, or -1 for NULL."""
    return Int64(ridge[].id) if ridge else -1


@inline(.always)
def set_empty_(set: UInt64) -> Bool:
    """SETempty_(set): NULL or no elements."""
    return not set or not set[0]


@inline(.always)
def visible_(facet: Ref[Facet]) -> Bool:
    return facet[].has(Facet.VISIBLE)


@inline(.always)
def redundant_(facet: Ref[Facet]) -> Bool:
    return facet[].has(Facet.REDUNDANT)


@inline(.always)
def next_vertex_visit(qh: Ref[QhT]) -> UInt32:
    """++qh.vertex_visit."""
    var visit = qh[].vertex_visit + 1
    qh[].vertex_visit = visit
    return visit
def premerge(qh: Ref[QhT], apexpointid: Int32, maxcentrum: Float64, maxangle: Float64) raises QhullFailure:
    """qh_premerge: pre-merges the non-convex facets of qh.newfacet_list for apexpointid."""
    var othermerge = CBool(False)
    if qh[].ZEROcentrum and checkzero(qh, NOT_ALL):
        return
    if tracing(qh, 2):
        fprintf(qh, 2008, ferr(qh).address, cformat("qh_premerge: premerge centrum %2.2g angle %4.4g for apex p%d newfacet_list f%d\n"), Float64(maxcentrum), Float64(maxangle), Int32(apexpointid), Int32(getid_(qh[].newfacet_list)))
    if tracing(qh, 4) and qh[].num_facets < 100:
        printlists(qh)
    qh[].centrum_radius = maxcentrum
    qh[].cos_max = maxangle
    if hull_dim(qh) >= 3:
        mark_dupridges(qh, qh[].newfacet_list, ALL)
        mergecycle_all(qh, qh[].newfacet_list, othermerge)
        forcedmerges(qh, othermerge)
    else:
        mergecycle_all(qh, qh[].newfacet_list, othermerge)
    flippedmerges(qh, qh[].newfacet_list, othermerge)
    if not qh[].MERGEexact or zval_(qh, Ztotmerge) != 0:
        zinc_(qh, Zpremergetot)
        qh[].POSTmerging = False
        getmergeset_initial(qh, qh[].newfacet_list)
        all_merges(qh, Bool(othermerge), False)


def postmerge(qh: Ref[QhT], reason: Ref[UInt8], maxcentrum: Float64, maxangle: Float64, vneighbors: Bool) raises QhullFailure:
    """qh_postmerge: post-merges the non-convex facets of qh.facet_list with maxcentrum and maxangle."""
    var othermerges = CBool(False)
    if qh[].REPORTfreq != 0 or qh[].IStracing != 0:
        buildtracing(qh, None, None)
        printsummary(qh, ferr(qh))
        if qh[].PRINTstatistics:
            printallstatistics(qh, ferr(qh), reason)
        fprintf(qh, 8062, ferr(qh).address, cformat("\n%s with 'C%.2g' and 'A%.2g'\n"), reason.address, Float64(maxcentrum), Float64(maxangle))
    if tracing(qh, 2):
        fprintf(qh, 2009, ferr(qh).address, cformat("qh_postmerge: postmerge.  test vneighbors? %d\n"), Int32(vneighbors))
    qh[].centrum_radius = maxcentrum
    qh[].cos_max = maxangle
    qh[].POSTmerging = True
    if qh[].visible_list != qh[].facet_list:
        qh[].NEWfacets = True
        qh[].newfacet_list = qh[].facet_list
        qh[].visible_list = qh[].newfacet_list
        var newfacet = qh[].newfacet_list
        while newfacet and newfacet[].next:
            newfacet[].put(Facet.NEWFACET, True)
            if not newfacet[].has(Facet.SIMPLICIAL):
                newfacet[].put(Facet.NEWMERGE, True)
            zinc_(qh, Zpostfacets)
            newfacet = newfacet[].next
        qh[].newvertex_list = qh[].vertex_list
        var vertex = qh[].vertex_list
        while vertex and vertex[].next:
            vertex[].put(Vertex.NEWFACET, True)
            vertex = vertex[].next
        if qh[].VERTEXneighbors:
            if qh[].MERGEexact and hull_dim(qh) <= DIMreduceBuild:
                _ = reducevertices(qh)
        if not qh[].PREmerge and not qh[].MERGEexact:
            flippedmerges(qh, qh[].newfacet_list, othermerges)
    getmergeset_initial(qh, qh[].newfacet_list)
    all_merges(qh, False, vneighbors)
    var newfacet = qh[].newfacet_list
    while newfacet and newfacet[].next:
        newfacet[].put(Facet.NEWMERGE, False)
        newfacet = newfacet[].next


def all_merges(qh: Ref[QhT], othermerge_in: Bool, vneighbors: Bool) raises QhullFailure:
    """qh_all_merges: merges all non-convex facets of qh.facet_mergeset and qh.degen_mergeset."""
    var othermerge = othermerge_in
    var wasmerge: Bool
    var numcoplanar: Int32 = 0
    var numconcave: Int32 = 0
    var numconcavecoplanar: Int32 = 0
    var numdegenredun: Int32 = 0
    var numnewmerges: Int32 = 0
    var numtwisted: Int32 = 0
    if tracing(qh, 2):
        fprintf(qh, 2010, ferr(qh).address, cformat("qh_all_merges: starting to merge %d facet and %d degenerate merges for new facets f%d, othermerge? %d\n"), Int32(set_size(qh, qh[].facet_mergeset)), Int32(set_size(qh, qh[].degen_mergeset)), Int32(getid_(qh[].newfacet_list)), Int32(othermerge))
    while True:
        wasmerge = False
        while set_size(qh, qh[].facet_mergeset) > 0 or set_size(qh, qh[].degen_mergeset) > 0:
            if set_size(qh, qh[].degen_mergeset) > 0:
                numdegenredun += merge_degenredundant(qh)
                wasmerge = True
            while True:
                var merge = set_dellast(qh[].facet_mergeset)
                if not merge:
                    break
                var facet1 = merge[].facet1
                var facet2 = merge[].facet2
                var vertex = merge[].vertex1
                var mergetype = merge[].mergetype
                var angle = merge[].angle
                var distance = merge[].distance
                mem_free_quick(qh, merge, Int32(MERGE_SIZE))
                if facet1[].has(Facet.VISIBLE) or facet2[].has(Facet.VISIBLE):
                    if tracing(qh, 3):
                        fprintf(qh, 3045, ferr(qh).address, cformat("qh_all_merges: drop merge of f%d (del? %d) into f%d (del? %d) mergetype %d, dist %4.4g, angle %4.4g.  One or both facets is deleted\n"), Int32(facet_id(facet1)), Int32(Int(visible_(facet1))), Int32(facet_id(facet2)), Int32(Int(visible_(facet2))), Int32(mergetype), Float64(distance), Float64(angle))
                    continue
                elif mergetype == MRGcoplanar or mergetype == MRGanglecoplanar:
                    if qh[].MERGEindependent:
                        if ((not facet1[].has(Facet.TESTED) and facet1[].has(Facet.NEWFACET))
                                or (not facet2[].has(Facet.TESTED) and facet2[].has(Facet.NEWFACET))):
                            if tracing(qh, 3):
                                fprintf(qh, 3064, ferr(qh).address, cformat("qh_all_merges: drop merge of f%d (tested? %d) into f%d (tested? %d) mergetype %d, dist %2.2g, angle %4.4g.  Merge independent sets of coplanar merges\n"), Int32(facet_id(facet1)), Int32(Int(visible_(facet1))), Int32(facet_id(facet2)), Int32(Int(visible_(facet2))), Int32(mergetype), Float64(distance), Float64(angle))
                            continue
                if tracing(qh, 3):
                    fprintf(qh, 3047, ferr(qh).address, cformat("qh_all_merges: merge f%d and f%d type %d dist %2.2g angle %4.4g\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype), Float64(distance), Float64(angle))
                if mergetype == MRGtwisted:
                    merge_twisted(qh, facet1, facet2)
                else:
                    merge_nonconvex(qh, facet1, facet2, mergetype)
                numnewmerges += 1
                numdegenredun += merge_degenredundant(qh)
                wasmerge = True
                if mergetype == MRGconcave:
                    numconcave += 1
                elif mergetype == MRGconcavecoplanar:
                    numconcavecoplanar += 1
                elif mergetype == MRGtwisted:
                    numtwisted += 1
                elif mergetype == MRGcoplanar or mergetype == MRGanglecoplanar:
                    numcoplanar += 1
                else:
                    fprintf(qh, 6394, ferr(qh).address, cformat("qhull internal error (qh_all_merges): expecting concave, coplanar, or twisted merge.  Got merge f%d f%d v%d mergetype %d\n"), Int32(getid_(facet1)), Int32(getid_(facet2)), Int32(vgetid_(vertex)), Int32(mergetype))
                    errexit2(qh, qh_ERRqhull, facet1, facet2)
            if (qh[].POSTmerging and hull_dim(qh) <= DIMreduceBuild
                    and numnewmerges > MAXnewmerges):
                numnewmerges = 0
                othermerge = False
                wasmerge = False
                _ = reducevertices(qh)
            getmergeset(qh, qh[].newfacet_list)
        if qh[].VERTEXneighbors:
            var isreduce = False
            if qh[].POSTmerging and hull_dim(qh) >= 4:
                isreduce = True
            elif qh[].POSTmerging or not qh[].MERGEexact:
                if (wasmerge or othermerge) and hull_dim(qh) > 2 and hull_dim(qh) <= DIMreduceBuild:
                    isreduce = True
            if isreduce:
                othermerge = False
                wasmerge = False
                if reducevertices(qh):
                    getmergeset(qh, qh[].newfacet_list)
                    continue
        if vneighbors and test_vneighbors(qh):
            continue
        break
    if wasmerge or othermerge:
        if tracing(qh, 3):
            fprintf(qh, 3033, ferr(qh).address, cformat("qh_all_merges: skip qh_reducevertices due to post-merging, no qh.VERTEXneighbors (%d), or hull_dim %d ==2 or >%d\n"), Int32(qh[].VERTEXneighbors.value), Int32(hull_dim(qh)), Int32(DIMreduceBuild))
        var newfacet = qh[].newfacet_list
        while newfacet and newfacet[].next:
            newfacet[].put(Facet.NEWMERGE, False)
            newfacet = newfacet[].next
    if qh[].CHECKfrequently and not qh[].MERGEexact:
        qh[].old_randomdist = qh[].RANDOMdist
        qh[].RANDOMdist = False
        checkconvex(qh, qh[].newfacet_list, ALGORITHMfault)
        qh[].RANDOMdist = qh[].old_randomdist
    if tracing(qh, 1):
        fprintf(qh, 1009, ferr(qh).address, cformat("qh_all_merges: merged %d coplanar %d concave %d concavecoplanar %d twisted facets and %d degen or redundant facets.\n"), Int32(numcoplanar), Int32(numconcave), Int32(numconcavecoplanar), Int32(numtwisted), Int32(numdegenredun))
    if tracing(qh, 4) and qh[].num_facets < 500:
        printlists(qh)


def all_vertexmerges(qh: Ref[QhT], apexpointid: Int32, facet: Ref[Facet], retryp: Maybe[Ref[Facet]]) raises QhullFailure:
    """qh_all_vertexmerges: merges all pinched vertices of qh.vertex_mergeset; updates *retryp."""
    var numpoints = Int32(0)
    if retryp:
        retryp.value()[] = facet
    while set_size(qh, qh[].vertex_mergeset) > 0:
        if tracing(qh, 1):
            fprintf(qh, 1057, ferr(qh).address, cformat("qh_all_vertexmerges: starting to merge %d vertex merges for apex p%d facet f%d\n"), Int32(set_size(qh, qh[].vertex_mergeset)), Int32(apexpointid), Int32(getid_(facet)))
        if tracing(qh, 4) and qh[].num_facets < 1000:
            printlists(qh)
        merge_pinchedvertices(qh, apexpointid)
        update_vertexneighbors(qh)
        getmergeset(qh, qh[].newfacet_list)
        all_merges(qh, True, False)
        if qh[].CHECKfrequently:
            checkpolygon(qh, qh[].facet_list)
        partitionvisible(qh, NOT_ALL, numpoints)
        if retryp:
            retryp.value()[] = getreplacement(qh, retryp.value()[])
        deletevisible(qh)
        resetlists(qh, False, qh_RESETvisible)
        if tracing(qh, 4) and qh[].num_facets < 1000:
            printlists(qh)
            checkpolygon(qh, qh[].facet_list)


def appendmergeset(qh: Ref[QhT], facet: Ref[Facet], neighbor: Ref[Facet], mergetype: Int32, dist: Float64, angle: Float64) raises QhullFailure:
    """qh_appendmergeset: appends a merge of facet into neighbor to qh.facet_mergeset or qh.degen_mergeset."""
    if (facet[].has(Facet.REDUNDANT) and mergetype != MRGmirror) or neighbor[].has(Facet.REDUNDANT):
        if tracing(qh, 3):
            fprintf(qh, 3051, ferr(qh).address, cformat("qh_appendmergeset: f%d is already redundant (%d) or f%d is already redundant (%d).  Ignore merge f%d and f%d type %d\n"), Int32(facet_id(facet)), Int32(Int(redundant_(facet))), Int32(facet_id(neighbor)), Int32(Int(redundant_(neighbor))), Int32(facet_id(facet)), Int32(facet_id(neighbor)), Int32(mergetype))
        return
    if facet[].has(Facet.DEGENERATE) and mergetype == MRGdegen:
        if tracing(qh, 3):
            fprintf(qh, 3077, ferr(qh).address, cformat("qh_appendmergeset: f%d is already degenerate.  Ignore merge f%d type %d (MRGdegen)\n"), Int32(facet_id(facet)), Int32(facet_id(facet)), Int32(mergetype))
        return
    if not qh[].facet_mergeset or not qh[].degen_mergeset:
        fprintf(qh, 6403, ferr(qh).address, cformat("qhull internal error (qh_appendmergeset): expecting temp set defined for qh.facet_mergeset (%p) and qh.degen_mergeset (%p).  Got NULL\n"), qh[].facet_mergeset.address, qh[].degen_mergeset.address)
        errexit(qh, qh_ERRqhull)
    if neighbor[].has(Facet.FLIPPED) and not facet[].has(Facet.FLIPPED):
        if mergetype != MRGdupridge:
            fprintf(qh, 6355, ferr(qh).address, cformat("qhull internal error (qh_appendmergeset): except for MRGdupridge, cannot merge a non-flipped facet f%d into flipped f%d, mergetype %d, dist %4.4g\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)), Int32(mergetype), Float64(dist))
            errexit(qh, qh_ERRqhull)
        elif tracing(qh, 2):
            fprintf(qh, 2106, ferr(qh).address, cformat("qh_appendmergeset: dupridge will merge a non-flipped facet f%d into flipped f%d, dist %4.4g\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)), Float64(dist))
    var merge = mem_alloc_quick[Merge](qh, Int32(MERGE_SIZE))
    merge[].angle = angle
    merge[].distance = dist
    merge[].facet1 = facet
    merge[].facet2 = neighbor
    merge[].vertex1 = None
    merge[].vertex2 = None
    merge[].ridge1 = None
    merge[].ridge2 = None
    merge[].mergetype = mergetype
    var mergename = mergetype_name(mergetype)
    if mergetype < MRGdegen:
        set_append(qh, qh[].facet_mergeset, merge)
    elif mergetype == MRGdegen:
        facet[].put(Facet.DEGENERATE, True)
        var lastmerge = set_last(qh[].degen_mergeset)
        if not lastmerge or lastmerge[].mergetype == MRGdegen:
            set_append(qh, qh[].degen_mergeset, merge)
        else:
            set_addnth(qh, qh[].degen_mergeset, 0, merge)
    elif mergetype == MRGredundant:
        facet[].put(Facet.REDUNDANT, True)
        set_append(qh, qh[].degen_mergeset, merge)
    else:
        if facet[].has(Facet.REDUNDANT) or neighbor[].has(Facet.REDUNDANT):
            fprintf(qh, 6092, ferr(qh).address, cformat("qhull internal error (qh_appendmergeset): facet f%d or f%d is already a mirrored facet (i.e., 'redundant')\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            errexit2(qh, qh_ERRqhull, facet, neighbor)
        if set_equal(facet[].vertices, neighbor[].vertices) == 0:
            fprintf(qh, 6093, ferr(qh).address, cformat("qhull internal error (qh_appendmergeset): mirrored facets f%d and f%d do not have the same vertices\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            errexit2(qh, qh_ERRqhull, facet, neighbor)
        facet[].put(Facet.REDUNDANT, True)
        neighbor[].put(Facet.REDUNDANT, True)
        set_append(qh, qh[].degen_mergeset, merge)
    if merge[].mergetype >= MRGdegen:
        if tracing(qh, 3):
            fprintf(qh, 3044, ferr(qh).address, cformat("qh_appendmergeset: append merge f%d and f%d type %d (%s) to qh.degen_mergeset (size %d)\n"), Int32(facet_id(merge[].facet1)), Int32(facet_id(merge[].facet2)), Int32(merge[].mergetype), mergename.address, Int32(set_size(qh, qh[].degen_mergeset)))
    elif tracing(qh, 3):
        fprintf(qh, 3027, ferr(qh).address, cformat("qh_appendmergeset: append merge f%d and f%d type %d (%s) dist %2.2g angle %4.4g to qh.facet_mergeset (size %d)\n"), Int32(facet_id(merge[].facet1)), Int32(facet_id(merge[].facet2)), Int32(merge[].mergetype), mergename.address, Float64(merge[].distance), Float64(merge[].angle), Int32(set_size(qh, qh[].facet_mergeset)))


def appendvertexmerge(qh: Ref[QhT], vertex: Ref[Vertex], destination: Ref[Vertex], mergetype: Int32, distance: Float64,
                      ridge1: Ref[Ridge], ridge2: Ref[Ridge]) raises QhullFailure:
    """qh_appendvertexmerge: appends a merge of vertex into destination to qh.vertex_mergeset."""
    if not qh[].vertex_mergeset:
        fprintf(qh, 6387, ferr(qh).address, cformat("qhull internal error (qh_appendvertexmerge): expecting temp set defined for qh.vertex_mergeset.  Got NULL\n"))
        errexit(qh, qh_ERRqhull)
    var merge = mem_alloc_quick[Merge](qh, Int32(MERGE_SIZE))
    merge[].angle = ANGLEnone
    merge[].distance = distance
    merge[].facet1 = None
    merge[].facet2 = None
    merge[].vertex1 = vertex
    merge[].vertex2 = destination
    merge[].ridge1 = ridge1
    merge[].ridge2 = ridge2
    merge[].mergetype = mergetype
    var mergename = mergetype_name(mergetype)
    if mergetype == MRGvertices:
        if not ridge1 or not ridge2 or ridge1 == ridge2:
            fprintf(qh, 6106, ferr(qh).address, cformat("qhull internal error (qh_appendvertexmerge): expecting two distinct ridges for MRGvertices.  Got r%d r%d\n"), Int32(rgetid_(ridge1)), Int32(rgetid_(ridge2)))
            errexit(qh, qh_ERRqhull, None, ridge1)
    set_append(qh, qh[].vertex_mergeset, merge)
    if tracing(qh, 3):
        fprintf(qh, 3034, ferr(qh).address, cformat("qh_appendvertexmerge: append merge v%d into v%d r%d r%d dist %2.2g type %d (%s)\n"), Int32(vertex_id(vertex)), Int32(vertex_id(destination)), Int32(rgetid_(ridge1)), Int32(rgetid_(ridge2)), Float64(distance), Int32(merge[].mergetype), mergename.address)


def basevertices(qh: Ref[QhT], samecycle: Ref[Facet]) raises QhullFailure -> Set[Vertex]:
    """qh_basevertices: the vertices of the facets of samecycle except the apex (a temp set)."""
    var vertices = set_temp[Vertex](qh, qh[].TEMPsize)
    var apex = samecycle[].vertices[0]
    apex[].visitid = next_vertex_visit(qh)
    var same = samecycle[].f
    while same:
        if not same[].has(Facet.MERGERIDGE):
            for vertex in same[].vertices:
                if vertex[].visitid != qh[].vertex_visit:
                    set_append(qh, vertices, vertex)
                    vertex[].visitid = qh[].vertex_visit
                    vertex[].put(Vertex.SEEN, False)
        same = None if same == samecycle else same[].f
    if tracing(qh, 4):
        fprintf(qh, 4019, ferr(qh).address, cformat("qh_basevertices: found %d vertices\n"), Int32(set_size(qh, vertices)))
    return vertices


def check_dupridge(qh: Ref[QhT], facet1: Ref[Facet], dist1: Float64, facet2: Ref[Facet], dist2: Float64) raises QhullFailure:
    """qh_check_dupridge: reports a wide merge due to a dupridge between facet1 and facet2."""
    var innerplane = Float64(0)
    var outerplane = Float64(0)
    var minvertex = REALmax
    var mergedist = fmin_(dist1, dist2)
    outerinner(qh, None, maybe(outerplane), maybe(innerplane))
    for vertex in facet1[].vertices:
        for vertexA in facet1[].vertices:
            if vertex > vertexA:
                var dist = pointdist(vertex[].point, vertexA[].point, hull_dim(qh))
                minvertex = fmin_(minvertex, dist)
    var prevdist = fmax_(outerplane, innerplane)
    prevdist = fmax_(prevdist, qh[].ONEmerge + qh[].DISTround)
    prevdist = fmax_(prevdist, qh[].MINoutside + qh[].DISTround)
    var ratio = mergedist / prevdist
    var vertexratio = minvertex / prevdist
    if tracing(qh, 0):
        fprintf(qh, 16, ferr(qh).address, cformat("qh_check_dupridge: dupridge between f%d and f%d (vertex dist %2.2g), dist %2.2g, reverse dist %2.2g, ratio %2.2g while processing p%d\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Float64(minvertex), Float64(dist1), Float64(dist2), Float64(ratio), Int32(qh[].furthest_id))
    if ratio > WIDEduplicate:
        fprintf(qh, 6271, ferr(qh).address, cformat("qhull topology error (qh_check_dupridge): wide merge (%.1fx wider) due to dupridge between f%d and f%d (vertex dist %2.2g), merge dist %2.2g, while processing p%d\n- Allow error with option 'Q12'\n"), Float64(ratio), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Float64(minvertex), Float64(mergedist), Int32(qh[].furthest_id))
        if vertexratio < WIDEpinched:
            fprintf(qh, 8145, ferr(qh).address, cformat("- Experimental option merge-pinched-vertices ('Q14') may avoid this error.  It merges nearly adjacent vertices.\n"))
        if qh[].DELAUNAY:
            fprintf(qh, 8145, ferr(qh).address, cformat("- A bounding box for the input sites may alleviate this error.\n"))
        if not qh[].ALLOWwide:
            errexit2(qh, qh_ERRwide, facet1, facet2)


def checkconnect(qh: Ref[QhT]) raises QhullFailure:
    """qh_checkconnect: checks that the new facets are connected (moves them to the end of qh.facet_list)."""
    var errfacet = Ref[Facet]()
    var facet = qh[].newfacet_list
    removefacet(qh, facet)
    appendfacet(qh, facet)
    facet[].visitid = next_visit_id(qh)
    while facet and facet[].next:
        for neighbor in facet[].neighbors:
            if neighbor[].visitid != qh[].visit_id:
                removefacet(qh, neighbor)
                appendfacet(qh, neighbor)
                neighbor[].visitid = qh[].visit_id
        facet = facet[].next
    var newfacet = qh[].newfacet_list
    while newfacet and newfacet[].next:
        if newfacet[].visitid == qh[].visit_id:
            break
        fprintf(qh, 6094, ferr(qh).address, cformat("qhull internal error (qh_checkconnect): f%d is not attached to the new facets\n"), Int32(facet_id(newfacet)))
        errfacet = newfacet
        newfacet = newfacet[].next
    if errfacet:
        errexit(qh, qh_ERRqhull, errfacet, None)


def checkdelfacet(qh: Ref[QhT], facet: Ref[Facet], mergeset: Set[Merge]) raises QhullFailure:
    """qh_checkdelfacet: checks that facet is not referenced by a merge of mergeset."""
    for merge in mergeset:
        if merge[].facet1 == facet or merge[].facet2 == facet:
            fprintf(qh, 6390, ferr(qh).address, cformat("qhull internal error (qh_checkdelfacet): cannot delete f%d.  It is referenced by merge f%d f%d mergetype %d\n"), Int32(facet_id(facet)), Int32(facet_id(merge[].facet1)), Int32(getid_(merge[].facet2)), Int32(merge[].mergetype))
            errexit2(qh, qh_ERRqhull, merge[].facet1, merge[].facet2)


def checkdelridge(qh: Ref[QhT]) raises QhullFailure:
    """qh_checkdelridge: checks that qh.vertex_mergeset is empty and no new or visible ridge is nonconvex."""
    if not qh[].vertex_mergeset.is_empty():
        fprintf(qh, 6382, ferr(qh).address, cformat("qhull internal error (qh_checkdelridge): expecting empty qh.vertex_mergeset in order to avoid calling qh_delridge_merge.  Got %d merges\n"), Int32(set_size(qh, qh[].vertex_mergeset)))
        errexit(qh, qh_ERRqhull)
    var newfacet = qh[].newfacet_list
    while newfacet and newfacet[].next:
        for ridge in newfacet[].ridges:
            if ridge[].has(Ridge.NONCONVEX):
                fprintf(qh, 6313, ferr(qh).address, cformat("qhull internal error (qh_checkdelridge): unexpected 'nonconvex' flag for ridge r%d in newfacet f%d.  Otherwise need to call qh_delridge_merge\n"), Int32(ridge_id(ridge)), Int32(facet_id(newfacet)))
                errexit(qh, qh_ERRqhull, newfacet, ridge)
        newfacet = newfacet[].next
    var visible = qh[].visible_list
    while visible and visible[].has(Facet.VISIBLE):
        for ridge in visible[].ridges:
            if ridge[].has(Ridge.NONCONVEX):
                fprintf(qh, 6385, ferr(qh).address, cformat("qhull internal error (qh_checkdelridge): unexpected 'nonconvex' flag for ridge r%d in visible facet f%d.  Otherwise need to call qh_delridge_merge\n"), Int32(ridge_id(ridge)), Int32(facet_id(visible)))
                errexit(qh, qh_ERRqhull, visible, ridge)
        visible = visible[].next


def checkzero(qh: Ref[QhT], testall: Bool) raises QhullFailure -> Bool:
    """qh_checkzero: True if the new facets (or all facets) are clearly convex; may clear qh.ZEROall_ok."""
    var facetlist: Ref[Facet]
    var dist: Float64
    if testall:
        facetlist = qh[].facet_list
    else:
        facetlist = qh[].newfacet_list
        var facet = facetlist
        while facet and facet[].next:
            var horizon = facet[].neighbors[0]
            if (not horizon[].has(Facet.SIMPLICIAL) or facet[].has(Facet.FLIPPED)
                    or facet[].has(Facet.DUPRIDGE) or not facet[].normal):
                qh[].ZEROall_ok = False
                if tracing(qh, 2):
                    fprintf(qh, 2013, ferr(qh).address, cformat("qh_checkzero: qh_premerge is needed.  New facet f%d or its horizon f%d is non-simplicial, flipped, dupridge, or mergehorizon\n"), Int32(facet_id(facet)), Int32(facet_id(horizon)))
                return False
            facet = facet[].next
        if qh[].MERGEexact and qh[].ZEROall_ok:
            if tracing(qh, 2):
                fprintf(qh, 2011, ferr(qh).address, cformat("qh_checkzero: skip convexity check until first pre-merge\n"))
            return True
    var facet = facetlist
    while facet and facet[].next:
        var visit = next_vertex_visit(qh)
        var horizon = Ref[Facet]()
        var neighbors = facet[].neighbors
        var neighbor_n = set_size(qh, neighbors)
        for neighbor_i in range(Int(neighbor_n)):
            var neighbor = neighbors.first()[neighbor_i]
            if neighbor_i == 0 and not testall:
                horizon = neighbor
                continue
            var vertex = facet[].vertices.first()[neighbor_i]
            vertex[].visitid = visit
            zinc_(qh, Zdistzero)
            dist = distplane_value(qh, vertex[].point, neighbor)
            if dist >= -2 * qh[].DISTround:
                qh[].ZEROall_ok = False
                if not qh[].MERGEexact or testall or dist > qh[].DISTround:
                    if tracing(qh, 2):
                        fprintf(qh, 2014, ferr(qh).address, cformat("qh_checkzero: facet f%d and f%d are not clearly convex.  v%d dist %.2g\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)), Int32(vertex_id(vertex)), Float64(dist))
                    return False
        if not testall and horizon:
            for vertex in horizon[].vertices:
                if vertex[].visitid != visit:
                    zinc_(qh, Zdistzero)
                    dist = distplane_value(qh, vertex[].point, facet)
                    if dist >= -2 * qh[].DISTround:
                        qh[].ZEROall_ok = False
                        if not qh[].MERGEexact or dist > qh[].DISTround:
                            if tracing(qh, 2):
                                fprintf(qh, 2060, ferr(qh).address, cformat("qh_checkzero: facet f%d and horizon f%d are not clearly convex.  v%d dist %.2g\n"), Int32(facet_id(facet)), Int32(facet_id(horizon)), Int32(vertex_id(vertex)), Float64(dist))
                            return False
                    break
        facet = facet[].next
    if tracing(qh, 2):
        var what = cstr("clearly convex")
        if qh[].MERGEexact and not testall:
            what = cstr("not concave, flipped, or dupridge")
        fprintf(qh, 2012, ferr(qh).address, cformat("qh_checkzero: testall %d, facets are %s\n"), Int32(testall), what.address)
    return True


def compare_anglemerge(a: Ref[Merge], b: Ref[Merge]) -> Int32:
    """qh_compare_anglemerge: orders merges by mergetype (descending) then angle (ascending); never 0."""
    if a[].mergetype != b[].mergetype:
        return 1 if a[].mergetype < b[].mergetype else -1
    return 1 if a[].angle > b[].angle else -1


def compare_facetmerge(a: Ref[Merge], b: Ref[Merge]) -> Int32:
    """qh_compare_facetmerge: orders merges by mergetype, then angle (MRGanglecoplanar) or distance; never 0."""
    if a[].mergetype != b[].mergetype:
        return 1 if a[].mergetype < b[].mergetype else -1
    if a[].mergetype == MRGanglecoplanar:
        return 1 if a[].angle > b[].angle else -1
    return 1 if a[].distance < b[].distance else -1


def comparevisit(a: Ref[Vertex], b: Ref[Vertex]) -> Int32:
    """qh_comparevisit: orders vertices by visitid; never 0."""
    return 1 if a[].visitid > b[].visitid else -1


def copynonconvex(qh: Ref[QhT], atridge: Ref[Ridge]) raises QhullFailure:
    """qh_copynonconvex: moves the nonconvex flag of atridge to another ridge between the same facets."""
    var facet = atridge[].top
    var otherfacet = atridge[].bottom
    atridge[].put(Ridge.NONCONVEX, False)
    for ridge in facet[].ridges:
        if otherfacet == ridge[].top or otherfacet == ridge[].bottom:
            if ridge != atridge:
                ridge[].put(Ridge.NONCONVEX, True)
                if tracing(qh, 4):
                    fprintf(qh, 4020, ferr(qh).address, cformat("qh_copynonconvex: moved nonconvex flag from r%d to r%d between f%d and f%d\n"), Int32(ridge_id(atridge)), Int32(ridge_id(ridge)), Int32(facet_id(facet)), Int32(facet_id(otherfacet)))
                break


def degen_redundant_facet(qh: Ref[QhT], facet: Ref[Facet]) raises QhullFailure:
    """qh_degen_redundant_facet: appends a merge if facet is redundant (vertices in a neighbor) or degenerate."""
    if tracing(qh, 3):
        fprintf(qh, 3028, ferr(qh).address, cformat("qh_degen_redundant_facet: test facet f%d for degen/redundant\n"), Int32(facet_id(facet)))
    if facet[].has(Facet.FLIPPED):
        if tracing(qh, 2):
            fprintf(qh, 3074, ferr(qh).address, cformat("qh_degen_redundant_facet: f%d is flipped, will merge later\n"), Int32(facet_id(facet)))
        return
    for neighbor in facet[].neighbors:
        if neighbor[].has(Facet.FLIPPED):
            continue
        if neighbor[].has(Facet.VISIBLE):
            fprintf(qh, 6357, ferr(qh).address, cformat("qhull internal error (qh_degen_redundant_facet): facet f%d has deleted neighbor f%d (qh.visible_list)\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            errexit2(qh, qh_ERRqhull, facet, neighbor)
        var visit = next_vertex_visit(qh)
        for vertex in neighbor[].vertices:
            vertex[].visitid = visit
        var contained = True
        for vertex in facet[].vertices:
            if vertex[].visitid != visit:
                contained = False
                break
        if contained:
            if tracing(qh, 2):
                fprintf(qh, 2015, ferr(qh).address, cformat("qh_degen_redundant_facet: f%d is contained in f%d.  merge\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            appendmergeset(qh, facet, neighbor, MRGredundant, 0.0, 1.0)
            return
    if set_size(qh, facet[].neighbors) < hull_dim(qh):
        appendmergeset(qh, facet, facet, MRGdegen, 0.0, 1.0)
        if tracing(qh, 2):
            fprintf(qh, 2016, ferr(qh).address, cformat("qh_degen_redundant_facet: f%d is degenerate.\n"), Int32(facet_id(facet)))


def delridge_merge(qh: Ref[QhT], ridge: Ref[Ridge]) raises QhullFailure:
    """qh_delridge_merge: deletes ridge due to a merge (drops its vertex merges, unlinks and frees it)."""
    if tracing(qh, 3):
        fprintf(qh, 3036, ferr(qh).address, cformat("qh_delridge_merge: delete ridge r%d between f%d and f%d\n"), Int32(ridge_id(ridge)), Int32(facet_id(ridge[].top)), Int32(facet_id(ridge[].bottom)))
    if ridge[].has(Ridge.NONCONVEX):
        copynonconvex(qh, ridge)
    for vertex in ridge[].vertices:
        vertex[].put(Vertex.DELRIDGE, True)
    var mergeset = qh[].vertex_mergeset
    var merge_n = set_size(qh, mergeset)
    var merge_i: Int32 = 0
    while merge_i < merge_n:
        var merge = mergeset.first()[Int(merge_i)]
        if merge[].ridge1 == ridge or merge[].ridge2 == ridge:
            if tracing(qh, 3):
                fprintf(qh, 3029, ferr(qh).address, cformat("qh_delridge_merge: drop merge of v%d into v%d (dist %2.2g r%d r%d) due to deleted, duplicated ridge r%d\n"), Int32(vertex_id(merge[].vertex1)), Int32(vertex_id(merge[].vertex2)), Float64(merge[].distance), Int32(ridge_id(merge[].ridge1)), Int32(ridge_id(merge[].ridge2)), Int32(ridge_id(ridge)))
            if merge[].ridge1 == ridge:
                merge[].ridge2[].put(Ridge.MERGEVERTEX, False)
            else:
                merge[].ridge1[].put(Ridge.MERGEVERTEX, False)
            _ = set_delnth(qh, mergeset, merge_i)
            merge_i -= 1
            merge_n -= 1
        merge_i += 1
    _ = set_del(ridge[].top[].ridges, ridge)
    _ = set_del(ridge[].bottom[].ridges, ridge)
    delridge(qh, ridge)


def drop_mergevertex(qh: Ref[QhT], merge: Ref[Merge]) raises QhullFailure:
    """qh_drop_mergevertex: clears the mergevertex flags of the ridges of a vertex merge (sets mergevertex2)."""
    if merge[].mergetype == MRGvertices:
        var r1 = merge[].ridge1
        var r2 = merge[].ridge2
        r1[].put(Ridge.MERGEVERTEX, False)
        r1[].put(Ridge.MERGEVERTEX2, True)
        r2[].put(Ridge.MERGEVERTEX, False)
        r2[].put(Ridge.MERGEVERTEX2, True)
        if tracing(qh, 3):
            fprintf(qh, 3032, ferr(qh).address, cformat("qh_drop_mergevertex: unset mergevertex for r%d and r%d due to dropped vertex merge v%d to v%d.  Sets mergevertex2\n"), Int32(ridge_id(r1)), Int32(ridge_id(r2)), Int32(vertex_id(merge[].vertex1)), Int32(vertex_id(merge[].vertex2)))


def find_newvertex(qh: Ref[QhT], oldvertex: Ref[Vertex], vertices: Set[Vertex], ridges: Set[Ridge]) raises QhullFailure -> Ref[Vertex]:
    """qh_find_newvertex: a vertex of vertices to rename oldvertex as without a duplicate ridge, or NULL."""
    if qh[].IStracing >= 4:
        fprintf(qh, 8063, ferr(qh).address, cformat("qh_find_newvertex: find new vertex for v%d from "), Int32(vertex_id(oldvertex)))
        for vertex in vertices:
            fprintf(qh, 8064, ferr(qh).address, cformat("v%d "), Int32(vertex_id(vertex)))
        for ridge in ridges:
            fprintf(qh, 8065, ferr(qh).address, cformat("r%d "), Int32(ridge_id(ridge)))
        fprintf(qh, 8066, ferr(qh).address, cformat("\n"))
    for ridge in ridges:
        for vertex in ridge[].vertices:
            vertex[].put(Vertex.SEEN, False)
    for other_vertex in vertices:
        var vertex = other_vertex
        vertex[].visitid = 0
        vertex[].put(Vertex.SEEN, True)
    for ridge in ridges:
        for other_vertex in ridge[].vertices:
            var vertex = other_vertex
            if vertex[].has(Vertex.SEEN):
                vertex[].visitid = vertex[].visitid + 1
    var vp = vertices.first()
    while vp and vp[]:
        var vertex = vp[]
        if vertex[].visitid == 0:
            _ = set_delnth(qh, vertices, set_index(vertices, vertex))  # the last vertex moves here; repeat
            continue
        vp += 1
    var maxvisit = UInt32(set_size(qh, ridges))
    if qh[].vertex_visit < maxvisit:
        qh[].vertex_visit = maxvisit
    if set_size(qh, vertices) == 0:
        if tracing(qh, 4):
            fprintf(qh, 4023, ferr(qh).address, cformat("qh_find_newvertex: vertices not in ridges for v%d\n"), Int32(vertex_id(oldvertex)))
        return None
    sort_set[comparevisit](qh, vertices)
    if qh[].PRINTstatistics:
        var size = set_size(qh, vertices)
        zinc_(qh, Zintersect)
        zadd_(qh, Zintersecttot, size)
        zmax_(qh, Zintersectmax, size)
    var hashsize = newhashtable(qh, set_size(qh, ridges))
    for ridge in ridges:
        hashridge(qh, qh[].hash_table.of[Ridge](), hashsize, ridge, oldvertex)
    var hash = Int32(0)
    var found = Ref[Vertex]()
    for vertex in vertices:
        var newridges = vertexridges(qh, vertex, False)
        var duplicate = False
        for neighbor in newridges:
            if hashridge_find(qh, qh[].hash_table.of[Ridge](), hashsize, neighbor, vertex, oldvertex,
                              hash):
                zinc_(qh, Zvertexridge)
                duplicate = True
                break
        set_tempfree(qh, newridges)
        if not duplicate:
            found = vertex
            break
    if found:
        if tracing(qh, 2):
            fprintf(qh, 2020, ferr(qh).address, cformat("qh_find_newvertex: found v%d for old v%d from %d vertices and %d ridges.\n"), Int32(vertex_id(found)), Int32(vertex_id(oldvertex)), Int32(set_size(qh, vertices)), Int32(set_size(qh, ridges)))
    else:
        zinc_(qh, Zfindfail)
        if tracing(qh, 0):
            fprintf(qh, 14, ferr(qh).address, cformat("qh_find_newvertex: no vertex for renaming v%d (all duplicated ridges) during p%d\n"), Int32(vertex_id(oldvertex)), Int32(qh[].furthest_id))
    set_free(qh, qh[].hash_table)
    return found


def findbest_pinchedvertex(qh: Ref[QhT], merge: Ref[Merge], apex: Ref[Vertex], mut nearestp: Ref[Vertex], mut distp: Float64) raises QhullFailure -> Ref[Vertex]:
    """qh_findbest_pinchedvertex: the pinched vertex to rename as its nearest vertex (*nearestp, *distp)."""
    var facet1 = merge[].facet1
    var facet2 = merge[].facet2
    var bestvertex = Ref[Vertex]()
    var bestpinched = Ref[Vertex]()
    var bestdist = REALmax
    var pincheddist = (qh[].ONEmerge + qh[].DISTround) * RATIOpinchedsubridge
    if not facet1[].has(Facet.SIMPLICIAL) or not facet2[].has(Facet.SIMPLICIAL):
        fprintf(qh, 6351, ferr(qh).address, cformat("qhull internal error (qh_findbest_pinchedvertex): expecting merge of adjacent, simplicial new facets.  f%d or f%d is not simplicial\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
        errexit2(qh, qh_ERRqhull, facet1, facet2)
    var subridge = vertexintersect_new(qh, facet1[].vertices, facet2[].vertices)
    if set_size(qh, subridge) == hull_dim(qh):
        bestdist = vertex_bestdist2(qh, subridge, bestvertex, bestpinched)
        if bestvertex == apex:
            bestvertex = bestpinched
            bestpinched = apex
    else:
        _ = set_del(subridge, apex)
        if set_size(qh, subridge) != hull_dim(qh) - 2:
            fprintf(qh, 6409, ferr(qh).address, cformat("qhull internal error (qh_findbest_pinchedvertex): expecting subridge of qh.hull_dim-2 vertices for the intersection of new facets f%d and f%d minus their apex.  Got %d vertices\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(set_size(qh, subridge)))
            errexit2(qh, qh_ERRqhull, facet1, facet2)
        var vp = subridge.first()
        while vp and vp[]:
            var vertex = vp[]
            vp += 1
            var dist = pointdist(vertex[].point, apex[].point, hull_dim(qh))
            if dist < bestdist:
                bestpinched = apex
                bestvertex = vertex
                bestdist = dist
        if bestdist > pincheddist:
            for vertex in subridge:
                for vertexA in subridge:
                    if vertex_id(vertexA) > vertex_id(vertex):
                        var dist = pointdist(vertexA[].point, vertex[].point, hull_dim(qh))
                        if dist < bestdist:
                            bestpinched = vertexA
                            bestvertex = vertex
                            bestdist = dist
        if bestdist > pincheddist:
            for vertexA in subridge:
                var maybepinched = neighbor_vertices(qh, vertexA, subridge)
                for vertex in maybepinched:
                    var dist = pointdist(vertex[].point, vertexA[].point, hull_dim(qh))
                    if dist < bestdist:
                        bestvertex = vertex
                        bestpinched = vertexA
                        bestdist = dist
                set_tempfree(qh, maybepinched)
    distp = bestdist
    set_free(qh, subridge)
    if not bestvertex:
        fprintf(qh, 6274, ferr(qh).address, cformat("qhull internal error (qh_findbest_pinchedvertex): did not find best vertex for subridge of dupridge between f%d and f%d, while processing p%d\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(qh[].furthest_id))
        errexit2(qh, qh_ERRqhull, facet1, facet2)
    nearestp = bestvertex
    if tracing(qh, 2):
        fprintf(qh, 2061, ferr(qh).address, cformat("qh_findbest_pinchedvertex: best pinched p%d(v%d) and vertex p%d(v%d) are closest (%2.2g) for duplicate subridge between f%d and f%d\n"), Int32(pointid(qh, bestpinched[].point)), Int32(vertex_id(bestpinched)), Int32(pointid(qh, bestvertex[].point)), Int32(vertex_id(bestvertex)), Float64(bestdist), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
    return bestpinched


def findbest_ridgevertex(qh: Ref[QhT], ridge: Ref[Ridge], mut pinchedp: Ref[Vertex], mut distp: Float64) raises QhullFailure -> Ref[Vertex]:
    """qh_findbest_ridgevertex: the vertex/pinched-vertex pair to merge for a ridge with duplicate vertices."""
    var bestvertex = Ref[Vertex]()
    var dist = vertex_bestdist2(qh, ridge[].vertices, bestvertex, pinchedp)
    distp = dist
    if tracing(qh, 4):
        var pinched = pinchedp
        fprintf(qh, 4069, ferr(qh).address, cformat("qh_findbest_ridgevertex: best pinched p%d(v%d) and vertex p%d(v%d) are closest (%2.2g) for duplicated ridge r%d (same vertices) between f%d and f%d\n"), Int32(pointid(qh, pinched[].point)), Int32(vertex_id(pinched)), Int32(pointid(qh, bestvertex[].point)), Int32(vertex_id(bestvertex)), Float64(dist), Int32(ridge_id(ridge)), Int32(facet_id(ridge[].top)), Int32(facet_id(ridge[].bottom)))
    return bestvertex


def findbest_test(qh: Ref[QhT], testcentrum: Bool, facet: Ref[Facet], neighbor: Ref[Facet], mut bestfacet: Ref[Facet],
                  mut distp: Float64, mut mindistp: Float64, mut maxdistp: Float64) raises QhullFailure:
    """qh_findbest_test: updates *bestfacet etc. if neighbor is closer to facet (centrum or vertices)."""
    var best = bestfacet
    if (facet[].has(Facet.FLIPPED) and neighbor[].has(Facet.FLIPPED) and best
            and not best[].has(Facet.FLIPPED)):
        return
    var dist: Float64
    var mindist = Float64(0)
    var maxdist = Float64(0)
    if testcentrum:
        zinc_(qh, Zbestdist)
        dist = distplane_value(qh, facet[].center, neighbor)
        dist *= Float64(hull_dim(qh))
        if dist < 0:
            maxdist = 0
            mindist = dist
            dist = -dist
        else:
            mindist = 0
            maxdist = dist
    else:
        dist = getdistance(qh, facet, neighbor, mindist, maxdist)
    if dist < distp:
        bestfacet = neighbor
        mindistp = mindist
        maxdistp = maxdist
        distp = dist


def findbestneighbor(qh: Ref[QhT], facet: Ref[Facet], mut distp: Float64, mut mindistp: Float64, mut maxdistp: Float64) raises QhullFailure -> Ref[Facet]:
    """qh_findbestneighbor: the neighbor of facet with the least distance for merging (and its distances)."""
    var bestfacet = Ref[Facet]()
    var nonconvex = True
    var testcentrum = False
    var size = set_size(qh, facet[].vertices)
    if qh[].CENTERtype == AS_VORONOI:
        fprintf(qh, 6272, ferr(qh).address, cformat("qhull internal error: cannot call qh_findbestneighor for f%d while qh.CENTERtype is qh_ASvoronoi\n"), Int32(facet_id(facet)))
        errexit(qh, qh_ERRqhull, facet, None)
    distp = REALmax
    if size > BESTcentrum2 * hull_dim(qh) + BESTcentrum:
        testcentrum = True
        zinc_(qh, Zbestcentrum)
        if not facet[].center:
            facet[].center = getcentrum(qh, facet)
    if size > hull_dim(qh) + BESTnonconvex:
        for ridge in facet[].ridges:
            if ridge[].has(Ridge.NONCONVEX):
                var neighbor = otherfacet_(ridge, facet)
                findbest_test(qh, testcentrum, facet, neighbor, bestfacet, distp, mindistp, maxdistp)
    if not bestfacet:
        nonconvex = False
        for neighbor in facet[].neighbors:
            findbest_test(qh, testcentrum, facet, neighbor, bestfacet, distp, mindistp, maxdistp)
    if not bestfacet:
        fprintf(qh, 6095, ferr(qh).address, cformat("qhull internal error (qh_findbestneighbor): no neighbors for f%d\n"), Int32(facet_id(facet)))
        errexit(qh, qh_ERRqhull, facet, None)
    if testcentrum:
        _ = getdistance(qh, facet, bestfacet, mindistp, maxdistp)
    if tracing(qh, 3):
        fprintf(qh, 3002, ferr(qh).address, cformat("qh_findbestneighbor: f%d is best neighbor for f%d testcentrum? %d nonconvex? %d dist %2.2g min %2.2g max %2.2g\n"), Int32(facet_id(bestfacet)), Int32(facet_id(facet)), Int32(testcentrum), Int32(nonconvex), Float64(distp), Float64(mindistp), Float64(maxdistp))
    return bestfacet


def trace_merge_start(qh: Ref[QhT]):
    """if (qh->TRACEmerge-1 == zzval_(Ztotmerge)) qh->qhmem.IStracing= qh->IStracing= qh->TRACElevel."""
    if qh[].TRACEmerge - 1 == zval_(qh, Ztotmerge):
        qh[].IStracing = qh[].TRACElevel
        qh[].qhmem.IStracing = qh[].TRACElevel


def flippedmerges(qh: Ref[QhT], facetlist: Ref[Facet], mut wasmerge: CBool) raises QhullFailure:
    """qh_flippedmerges: merges the flipped facets of facetlist into their best neighbors."""
    var dist = Float64(0)
    var mindist = Float64(0)
    var maxdist = Float64(0)
    var nummerge: Int32 = 0
    var numdegen: Int32 = 0
    if tracing(qh, 4):
        fprintf(qh, 4024, ferr(qh).address, cformat("qh_flippedmerges: begin\n"))
    var facet = facetlist
    while facet and facet[].next:
        if facet[].has(Facet.FLIPPED) and not facet[].has(Facet.VISIBLE):
            appendmergeset(qh, facet, facet, MRGflip, 0.0, 1.0)
        facet = facet[].next
    var othermerges = set_temppop[Merge](qh)
    if othermerges != qh[].facet_mergeset:
        fprintf(qh, 6392, ferr(qh).address, cformat("qhull internal error (qh_flippedmerges): facet_mergeset (%d merges) not at top of tempstack (%d merges)\n"), Int32(set_size(qh, qh[].facet_mergeset)), Int32(set_size(qh, othermerges)))
        errexit(qh, qh_ERRqhull)
    qh[].facet_mergeset = set_temp[Merge](qh, qh[].TEMPsize)
    set_temppush(qh, othermerges)
    for merge in othermerges:
        var facet1 = merge[].facet1
        if merge[].mergetype != MRGflip or facet1[].has(Facet.VISIBLE):
            continue
        trace_merge_start(qh)
        var neighbor = findbestneighbor(qh, facet1, dist, mindist, maxdist)
        if tracing(qh, 0):
            fprintf(qh, 15, ferr(qh).address, cformat("qh_flippedmerges: merge flipped f%d into f%d dist %2.2g during p%d\n"), Int32(facet_id(facet1)), Int32(facet_id(neighbor)), Float64(dist), Int32(qh[].furthest_id))
        mergefacet(qh, facet1, neighbor, merge[].mergetype, maybe(mindist), maybe(maxdist),
                   not MERGEapex)
        nummerge += 1
        if qh[].PRINTstatistics:
            zinc_(qh, Zflipped)
            wadd_(qh, Wflippedtot, dist)
            wmax_(qh, Wflippedmax, dist)
    for merge in othermerges:
        if merge[].facet1[].has(Facet.VISIBLE) or merge[].facet2[].has(Facet.VISIBLE):
            mem_free(qh, merge, Int32(MERGE_SIZE))
        else:
            set_append(qh, qh[].facet_mergeset, merge)
    set_tempfree(qh, othermerges)
    numdegen += merge_degenredundant(qh)
    if nummerge != 0:
        wasmerge = True
    if tracing(qh, 1):
        fprintf(qh, 1010, ferr(qh).address, cformat("qh_flippedmerges: merged %d flipped and %d degenredundant facets into a good neighbor\n"), Int32(nummerge), Int32(numdegen))


def forcedmerges(qh: Ref[QhT], mut wasmerge: CBool) raises QhullFailure:
    """qh_forcedmerges: merges the dupridges of qh.facet_mergeset (checking for wide merges)."""
    var mindist = Float64(0)
    var maxdist = Float64(0)
    var mindist2 = Float64(0)
    var maxdist2 = Float64(0)
    var nummerge: Int32 = 0
    var numflip: Int32 = 0
    var numdegen: Int32 = 0
    var wasdupridge = False
    trace_merge_start(qh)
    if tracing(qh, 3):
        fprintf(qh, 3054, ferr(qh).address, cformat("qh_forcedmerges: merge dupridges\n"))
    var othermerges = set_temppop[Merge](qh)
    if qh[].facet_mergeset != othermerges:
        fprintf(qh, 6279, ferr(qh).address, cformat("qhull internal error (qh_forcedmerges): qh_settemppop (size %d) is not qh->facet_mergeset (size %d)\n"), Int32(set_size(qh, othermerges)), Int32(set_size(qh, qh[].facet_mergeset)))
        errexit(qh, qh_ERRqhull)
    qh[].facet_mergeset = set_temp[Merge](qh, qh[].TEMPsize)
    set_temppush(qh, othermerges)
    for merge in othermerges:
        if merge[].mergetype != MRGdupridge:
            continue
        wasdupridge = True
        trace_merge_start(qh)
        var facet1 = getreplacement(qh, merge[].facet1)
        var facet2 = getreplacement(qh, merge[].facet2)
        if facet1 == facet2:
            continue
        if not set_in(facet2[].neighbors, facet1):
            fprintf(qh, 6096, ferr(qh).address, cformat("qhull internal error (qh_forcedmerges): f%d and f%d had a dupridge but as f%d and f%d they are no longer neighbors\n"), Int32(facet_id(merge[].facet1)), Int32(facet_id(merge[].facet2)), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
            errexit2(qh, qh_ERRqhull, facet1, facet2)
        var dist = getdistance(qh, facet1, facet2, mindist, maxdist)
        var dist2 = getdistance(qh, facet2, facet1, mindist2, maxdist2)
        check_dupridge(qh, facet1, dist, facet2, dist2)
        var merging: Ref[Facet]
        var merged: Ref[Facet]
        var widedup = WIDEdupridge * (qh[].ONEmerge + qh[].DISTround)
        if dist < dist2:
            if facet2[].has(Facet.FLIPPED) and not facet1[].has(Facet.FLIPPED) and dist2 < widedup:
                merging = facet2
                merged = facet1
                dist = dist2
                mindist = mindist2
                maxdist = maxdist2
            else:
                merging = facet1
                merged = facet2
        else:
            if facet1[].has(Facet.FLIPPED) and not facet2[].has(Facet.FLIPPED) and dist < widedup:
                merging = facet1
                merged = facet2
            else:
                merging = facet2
                merged = facet1
                dist = dist2
                mindist = mindist2
                maxdist = maxdist2
        mergefacet(qh, merging, merged, merge[].mergetype, maybe(mindist), maybe(maxdist),
                   not MERGEapex)
        numdegen += merge_degenredundant(qh)
        if facet1[].has(Facet.FLIPPED):
            zinc_(qh, Zmergeflipdup)
            numflip += 1
        else:
            nummerge += 1
        if qh[].PRINTstatistics:
            zinc_(qh, Zduplicate)
            wadd_(qh, Wduplicatetot, dist)
            wmax_(qh, Wduplicatemax, dist)
    for merge in othermerges:
        if merge[].mergetype == MRGdupridge:
            mem_free(qh, merge, Int32(MERGE_SIZE))
        else:
            set_append(qh, qh[].facet_mergeset, merge)
    set_tempfree(qh, othermerges)
    if wasdupridge:
        var newfacet = qh[].newfacet_list
        while newfacet and newfacet[].next:
            if newfacet[].has(Facet.DUPRIDGE):
                newfacet[].put(Facet.DUPRIDGE, False)
                newfacet[].put(Facet.MERGERIDGE, False)
                newfacet[].put(Facet.MERGERIDGE2, False)
                if set_size(qh, newfacet[].neighbors) < hull_dim(qh):
                    appendmergeset(qh, newfacet, newfacet, MRGdegen, 0.0, 1.0)
                    if tracing(qh, 2):
                        fprintf(qh, 2107, ferr(qh).address, cformat("qh_forcedmerges: dupridge f%d is degenerate with fewer than %d neighbors\n"), Int32(facet_id(newfacet)), Int32(hull_dim(qh)))
            newfacet = newfacet[].next
        numdegen += merge_degenredundant(qh)
    if nummerge != 0 or numflip != 0:
        wasmerge = True
        if tracing(qh, 1):
            fprintf(qh, 1011, ferr(qh).address, cformat("qh_forcedmerges: merged %d facets, %d flipped facets, and %d degenredundant facets across dupridges\n"), Int32(nummerge), Int32(numflip), Int32(numdegen))


def freemergesets(qh: Ref[QhT]) raises QhullFailure:
    """qh_freemergesets: frees qh.facet_mergeset, qh.vertex_mergeset and qh.degen_mergeset (expected empty)."""
    if not qh[].facet_mergeset or not qh[].degen_mergeset or not qh[].vertex_mergeset:
        fprintf(qh, 6388, ferr(qh).address, cformat("qhull internal error (qh_freemergesets): expecting mergesets.  Got a NULL mergeset, qh.facet_mergeset (%p), qh.degen_mergeset (%p), qh.vertex_mergeset (%p)\n"), qh[].facet_mergeset.address, qh[].degen_mergeset.address, qh[].vertex_mergeset.address)
        errexit(qh, qh_ERRqhull)
    if (not qh[].facet_mergeset.is_empty() or not qh[].degen_mergeset.is_empty()
            or not qh[].vertex_mergeset.is_empty()):
        fprintf(qh, 6389, ferr(qh).address, cformat("qhull internal error (qh_freemergesets): expecting empty mergesets.  Got qh.facet_mergeset (%d merges), qh.degen_mergeset (%d merges), qh.vertex_mergeset (%d merges)\n"), Int32(set_size(qh, qh[].facet_mergeset)), Int32(set_size(qh, qh[].degen_mergeset)), Int32(set_size(qh, qh[].vertex_mergeset)))
        errexit(qh, qh_ERRqhull)
    set_tempfree(qh, qh[].facet_mergeset)
    set_tempfree(qh, qh[].vertex_mergeset)
    set_tempfree(qh, qh[].degen_mergeset)


def sort_facet_mergeset(qh: Ref[QhT]) raises QhullFailure:
    """qsort qh.facet_mergeset with qh_compare_anglemerge ('Q1') or qh_compare_facetmerge."""
    if qh[].ANGLEmerge:
        sort_set[compare_anglemerge](qh, qh[].facet_mergeset)
    else:
        sort_set[compare_facetmerge](qh, qh[].facet_mergeset)


def getmergeset(qh: Ref[QhT], facetlist: Ref[Facet]) raises QhullFailure:
    """qh_getmergeset: appends the nonconvex untested ridges of facetlist to qh.facet_mergeset (sorted)."""
    if tracing(qh, 4):
        fprintf(qh, 4026, ferr(qh).address, cformat("qh_getmergeset: started.\n"))
    var visit = next_visit_id(qh)
    var facet = facetlist
    while facet and facet[].next:
        if facet[].has(Facet.TESTED):
            facet = facet[].next
            continue
        facet[].visitid = visit
        for neighbor in facet[].neighbors:
            neighbor[].put(Facet.SEEN, False)
        for ridge in facet[].ridges:
            if ridge[].has(Ridge.TESTED) and not ridge[].has(Ridge.NONCONVEX):
                continue
            var neighbor = otherfacet_(ridge, facet)
            if neighbor[].has(Facet.SEEN):
                ridge[].put(Ridge.TESTED, True)
                ridge[].put(Ridge.NONCONVEX, False)
            elif neighbor[].visitid != visit:
                neighbor[].put(Facet.SEEN, True)
                ridge[].put(Ridge.NONCONVEX, False)
                var simplicial = ridge[].has(Ridge.SIMPLICIALBOT) and ridge[].has(Ridge.SIMPLICIALTOP)
                if test_appendmerge(qh, facet, neighbor, simplicial):
                    ridge[].put(Ridge.NONCONVEX, True)
                ridge[].put(Ridge.TESTED, True)
        facet[].put(Facet.TESTED, True)
        facet = facet[].next
    var nummerges = set_size(qh, qh[].facet_mergeset)
    sort_facet_mergeset(qh)
    nummerges += set_size(qh, qh[].degen_mergeset)
    if qh[].POSTmerging:
        zadd_(qh, Zmergesettot2, nummerges)
    else:
        zadd_(qh, Zmergesettot, nummerges)
        zmax_(qh, Zmergesetmax, nummerges)
    if tracing(qh, 2):
        fprintf(qh, 2021, ferr(qh).address, cformat("qh_getmergeset: %d merges found\n"), Int32(nummerges))


def getmergeset_initial(qh: Ref[QhT], facetlist: Ref[Facet]) raises QhullFailure:
    """qh_getmergeset_initial: tests all facet-neighbor pairs of facetlist into qh.facet_mergeset (sorted)."""
    var visit = next_visit_id(qh)
    var facet = facetlist
    while facet and facet[].next:
        facet[].visitid = visit
        for neighbor in facet[].neighbors:
            if neighbor[].visitid != visit:
                var simplicial = facet[].has(Facet.SIMPLICIAL) and neighbor[].has(Facet.SIMPLICIAL)
                if test_appendmerge(qh, facet, neighbor, simplicial):
                    for ridge in neighbor[].ridges:
                        if facet == otherfacet_(ridge, neighbor):
                            ridge[].put(Ridge.NONCONVEX, True)
                            break
        facet[].put(Facet.TESTED, True)
        for ridge in facet[].ridges:
            ridge[].put(Ridge.TESTED, True)
        facet = facet[].next
    var nummerges = set_size(qh, qh[].facet_mergeset)
    sort_facet_mergeset(qh)
    nummerges += set_size(qh, qh[].degen_mergeset)
    if qh[].POSTmerging:
        zadd_(qh, Zmergeinittot2, nummerges)
    else:
        zadd_(qh, Zmergeinittot, nummerges)
        zmax_(qh, Zmergeinitmax, nummerges)
    if tracing(qh, 2):
        fprintf(qh, 2022, ferr(qh).address, cformat("qh_getmergeset_initial: %d merges found\n"), Int32(nummerges))


def getpinchedmerges(qh: Ref[QhT], apex: Ref[Vertex], maxdupdist: Float64, mut iscoplanar: CBool) raises QhullFailure -> Bool:
    """qh_getpinchedmerges: appends the best pinched-vertex merge of the dupridges to qh.vertex_mergeset."""
    var bestmerge = Ref[Merge]()
    var bestvertex = Ref[Vertex]()
    var bestpinched = Ref[Vertex]()
    var nearest = Ref[Vertex]()
    var dist = Float64(0)
    var bestdist = REALmax / (RATIOcoplanarapex + 1.0)
    if tracing(qh, 2):
        fprintf(qh, 2062, ferr(qh).address, cformat("qh_getpinchedmerges: try to merge pinched vertices for dupridges in new facets with apex p%d(v%d) max dupdist %2.2g\n"), Int32(pointid(qh, apex[].point)), Int32(vertex_id(apex)), Float64(maxdupdist))
    iscoplanar = False
    var prevdist = fmax_(qh[].ONEmerge + qh[].DISTround, qh[].MINoutside + qh[].DISTround)
    if prevdist < qh[].max_outside:
        prevdist = qh[].max_outside
    if prevdist < -qh[].min_vertex:
        prevdist = -qh[].min_vertex
    mark_dupridges(qh, qh[].newfacet_list, NOT_ALL)
    for merge in qh[].facet_mergeset:
        if merge[].mergetype != MRGdupridge:
            fprintf(qh, 6393, ferr(qh).address, cformat("qhull internal error (qh_getpinchedmerges): expecting MRGdupridge from qh_mark_dupridges.  Got merge f%d f%d type %d\n"), Int32(getid_(merge[].facet1)), Int32(getid_(merge[].facet2)), Int32(merge[].mergetype))
            errexit(qh, qh_ERRqhull)
        var pinched = findbest_pinchedvertex(qh, merge, apex, nearest, dist)
        if pinched == apex and dist < RATIOcoplanarapex * bestdist:
            bestdist = dist / RATIOcoplanarapex
            bestmerge = merge
            bestpinched = pinched
            bestvertex = nearest
        elif dist < bestdist:
            bestdist = dist
            bestmerge = merge
            bestpinched = pinched
            bestvertex = nearest
    var result = False
    if bestmerge and bestdist < maxdupdist:
        var ratio = bestdist / prevdist
        var bf1 = bestmerge[].facet1
        var bf2 = bestmerge[].facet2
        if ratio > WIDEpinched:
            if bf1[].has(Facet.MERGEHORIZON) or bf2[].has(Facet.MERGEHORIZON):
                if tracing(qh, 1):
                    fprintf(qh, 1051, ferr(qh).address, cformat("qh_getpinchedmerges: dupridge (MRGdupridge) of coplanar horizon would produce a wide merge (%.0fx) due to pinched vertices v%d and v%d (dist %2.2g) for f%d and f%d.  qh_mergecycle_all will merge one or both facets\n"), Float64(ratio), Int32(vertex_id(bestpinched)), Int32(vertex_id(bestvertex)), Float64(bestdist), Int32(facet_id(bf1)), Int32(facet_id(bf2)))
            else:
                fprintf(qh, 7081, ferr(qh).address, cformat("qhull precision warning (qh_getpinchedmerges): pinched vertices v%d and v%d (dist %2.2g, %.0fx) would produce a wide merge for f%d and f%d.  Will merge dupridge instead\n"), Int32(vertex_id(bestpinched)), Int32(vertex_id(bestvertex)), Float64(bestdist), Float64(ratio), Int32(facet_id(bf1)), Int32(facet_id(bf2)))
        else:
            if bestpinched == apex:
                if tracing(qh, 2):
                    fprintf(qh, 2063, ferr(qh).address, cformat("qh_getpinchedmerges: will make the apex a coplanar point.  apex p%d(v%d) is the nearest vertex to v%d on dupridge.  Dist %2.2g\n"), Int32(pointid(qh, apex[].point)), Int32(vertex_id(apex)), Int32(vertex_id(bestvertex)), Float64(bestdist * RATIOcoplanarapex))
                qh[].coplanar_apex = apex[].point
                iscoplanar = True
                result = True
            elif set_in(bf1[].vertices, bestpinched) != set_in(bf2[].vertices, bestpinched):
                if tracing(qh, 2):
                    fprintf(qh, 2064, ferr(qh).address, cformat("qh_getpinchedmerges: will merge new facets to resolve dupridge between f%d and f%d with pinched v%d and v%d\n"), Int32(facet_id(bf1)), Int32(facet_id(bf2)), Int32(vertex_id(bestpinched)), Int32(vertex_id(bestvertex)))
                appendvertexmerge(qh, bestpinched, bestvertex, MRGsubridge, bestdist, None, None)
                result = True
            else:
                if tracing(qh, 2):
                    fprintf(qh, 2065, ferr(qh).address, cformat("qh_getpinchedmerges: will merge pinched v%d into v%d to resolve dupridge between f%d and f%d\n"), Int32(vertex_id(bestpinched)), Int32(vertex_id(bestvertex)), Int32(facet_id(bf1)), Int32(facet_id(bf2)))
                appendvertexmerge(qh, bestpinched, bestvertex, MRGsubridge, bestdist, None, None)
                result = True
    while True:
        var merge = set_dellast(qh[].facet_mergeset)
        if not merge:
            break
        mem_free(qh, merge, Int32(MERGE_SIZE))
    return result


def hasmerge(mergeset: Set[Merge], type: Int32, facetA: Ref[Facet], facetB: Ref[Facet]) -> Bool:
    """qh_hasmerge: True if mergeset has a merge of type between facetA and facetB."""
    for merge in mergeset:
        if merge[].mergetype == type:
            if merge[].facet1 == facetA and merge[].facet2 == facetB:
                return True
            if merge[].facet1 == facetB and merge[].facet2 == facetA:
                return True
    return False


def hashridge(qh: Ref[QhT], hashtable: Set[Ridge], hashsize: Int32, ridge: Ref[Ridge], oldvertex: Ref[Vertex]) raises QhullFailure:
    """qh_hashridge: adds ridge (hashed without oldvertex) to hashtable."""
    var hash = gethash(qh, hashsize, ridge[].vertices, hull_dim(qh) - 1, 0, oldvertex)
    while True:
        var slot = (hashtable.slots() + Int(hash))
        var ridgeA = slot[]
        if not ridgeA:
            slot[] = ridge
            break
        elif ridgeA == ridge:
            break
        hash += 1
        if hash == hashsize:
            hash = 0


def hashridge_find(qh: Ref[QhT], hashtable: Set[Ridge], hashsize: Int32, ridge: Ref[Ridge], vertex: Ref[Vertex],
                   oldvertex: Ref[Vertex], mut hashslot: Int32) raises QhullFailure -> Ref[Ridge]:
    """qh_hashridge_find: the ridge of hashtable matching ridge without vertex/oldvertex, or NULL (*hashslot)."""
    hashslot = 0
    zinc_(qh, Zhashridge)
    var hash = gethash(qh, hashsize, ridge[].vertices, hull_dim(qh) - 1, 0, vertex)
    while True:
        var ridgeA = hashtable[Int(hash)]
        if not ridgeA:
            break
        if ridgeA == ridge:
            hashslot = -1
        else:
            zinc_(qh, Zhashridgetest)
            if set_equal_except(ridge[].vertices, vertex, ridgeA[].vertices, oldvertex):
                return ridgeA
        hash += 1
        if hash == hashsize:
            hash = 0
    if hashslot == 0:
        hashslot = hash
    return None


def initmergesets(qh: Ref[QhT]) raises QhullFailure:
    """qh_initmergesets: creates the temp sets qh.degen_mergeset, qh.vertex_mergeset and qh.facet_mergeset."""
    if qh[].facet_mergeset or qh[].degen_mergeset or qh[].vertex_mergeset:
        fprintf(qh, 6386, ferr(qh).address, cformat("qhull internal error (qh_initmergesets): expecting NULL mergesets.  Got qh.facet_mergeset (%p), qh.degen_mergeset (%p), qh.vertex_mergeset (%p)\n"), qh[].facet_mergeset.address, qh[].degen_mergeset.address, qh[].vertex_mergeset.address)
        errexit(qh, qh_ERRqhull)
    qh[].degen_mergeset = set_temp[Merge](qh, qh[].TEMPsize)
    qh[].vertex_mergeset = set_temp[Merge](qh, qh[].TEMPsize)
    qh[].facet_mergeset = set_temp[Merge](qh, qh[].TEMPsize)


def makeridges(qh: Ref[QhT], facet: Ref[Facet]) raises QhullFailure:
    """qh_makeridges: creates the explicit ridges of a simplicial facet (deletes qh_MERGEridge neighbors)."""
    if not facet[].has(Facet.SIMPLICIAL):
        return
    if tracing(qh, 4):
        fprintf(qh, 4027, ferr(qh).address, cformat("qh_makeridges: make ridges for f%d\n"), Int32(facet_id(facet)))
    facet[].put(Facet.SIMPLICIAL, False)
    var mergeridge = False
    var neighbors = facet[].neighbors
    for neighbor in neighbors:
        if neighbor == MERGE_RIDGE:
            mergeridge = True
        else:
            neighbor[].put(Facet.SEEN, False)
    for ridge in facet[].ridges:
        otherfacet_(ridge, facet)[].put(Facet.SEEN, True)
    var neighbor_n = set_size(qh, neighbors)
    for neighbor_i in range(Int(neighbor_n)):
        var neighbor = neighbors.first()[neighbor_i]
        if neighbor == MERGE_RIDGE:
            continue
        elif not neighbor[].has(Facet.SEEN):
            var ridge = newridge(qh)
            ridge[].vertices = set_new_delnthsorted(qh, facet[].vertices, hull_dim(qh), Int32(neighbor_i), 0)
            var toporient = facet[].has(Facet.TOPORIENT) != ((neighbor_i & 1) != 0)
            if toporient:
                ridge[].top = facet
                ridge[].bottom = neighbor
                ridge[].put(Ridge.SIMPLICIALTOP, True)
                ridge[].put(Ridge.SIMPLICIALBOT, neighbor[].has(Facet.SIMPLICIAL))
            else:
                ridge[].top = neighbor
                ridge[].bottom = facet
                ridge[].put(Ridge.SIMPLICIALTOP, neighbor[].has(Facet.SIMPLICIAL))
                ridge[].put(Ridge.SIMPLICIALBOT, True)
            if facet[].has(Facet.TESTED) and not mergeridge:
                ridge[].put(Ridge.TESTED, True)
            set_append(qh, facet[].ridges, ridge)
            if tracing(qh, 5):
                fprintf(qh, 5005, ferr(qh).address, cformat("makeridges: appended r%d to ridges for f%d.  Next is ridges for neighbor f%d\n"), Int32(ridge_id(ridge)), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            set_append(qh, neighbor[].ridges, ridge)
            if qh[].ridge_id == qh[].traceridge_id:
                qh[].traceridge = ridge
    if mergeridge:
        while set_del(facet[].neighbors, MERGE_RIDGE):
            pass


def mark_dupridges(qh: Ref[QhT], facetlist: Ref[Facet], allmerges: Bool) raises QhullFailure:
    """qh_mark_dupridges: appends MRGdupridge merges for facets with qh_MERGEridge neighbors."""
    var nummerge = 0
    if tracing(qh, 4):
        fprintf(qh, 4028, ferr(qh).address, cformat("qh_mark_dupridges: identify dupridges in facetlist f%d, allmerges? %d\n"), Int32(facet_id(facetlist)), Int32(allmerges))
    var facet = facetlist
    while facet and facet[].next:
        facet[].put(Facet.MERGERIDGE2, False)
        facet[].put(Facet.MERGERIDGE, False)
        facet = facet[].next
    facet = facetlist
    while facet and facet[].next:
        if facet[].has(Facet.DUPRIDGE):
            for neighbor in facet[].neighbors:
                if neighbor == MERGE_RIDGE:
                    facet[].put(Facet.MERGERIDGE, True)
                    continue
                if neighbor[].has(Facet.DUPRIDGE):
                    if not set_in(neighbor[].neighbors, facet):
                        appendmergeset(qh, facet, neighbor, MRGdupridge, 0.0, 1.0)
                        facet[].put(Facet.MERGERIDGE2, True)
                        facet[].put(Facet.MERGERIDGE, True)
                        nummerge += 1
                    elif set_equal(facet[].vertices, neighbor[].vertices) != 0:
                        if tracing(qh, 3):
                            fprintf(qh, 3043, ferr(qh).address, cformat("qh_mark_dupridges): dupridge due to duplicate vertices for subridges f%d and f%d\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
                        appendmergeset(qh, facet, neighbor, MRGdupridge, 0.0, 1.0)
                        facet[].put(Facet.MERGERIDGE2, True)
                        facet[].put(Facet.MERGERIDGE, True)
                        nummerge += 1
                        break
        facet = facet[].next
    if nummerge == 0:
        return
    if not allmerges:
        if tracing(qh, 1):
            fprintf(qh, 1012, ferr(qh).address, cformat("qh_mark_dupridges: found %d duplicated ridges (MRGdupridge) for qh_getpinchedmerges\n"), Int32(nummerge))
        return
    if tracing(qh, 1):
        fprintf(qh, 1048, ferr(qh).address, cformat("qh_mark_dupridges: found %d duplicated ridges (MRGdupridge) for qh_premerge.  Prepare facets for merging\n"), Int32(nummerge))
    facet = facetlist
    while facet and facet[].next:
        if facet[].has(Facet.MERGERIDGE) and not facet[].has(Facet.MERGERIDGE2):
            makeridges(qh, facet)
        facet = facet[].next
    if tracing(qh, 3):
        fprintf(qh, 3075, ferr(qh).address, cformat("qh_mark_dupridges: restore missing neighbors and ridges due to qh_MERGEridge\n"))
    for merge in qh[].facet_mergeset:
        if merge[].mergetype == MRGdupridge:
            var f1 = merge[].facet1
            var f2 = merge[].facet2
            if f2[].has(Facet.MERGERIDGE2) and set_in(f2[].neighbors, f1):
                fprintf(qh, 6361, ferr(qh).address, cformat("qhull topological error (qh_mark_dupridges): multiple dupridges for f%d and f%d, including reverse\n"), Int32(facet_id(f1)), Int32(facet_id(f2)))
                errexit2(qh, qh_ERRtopology, f1, f2)
            else:
                set_append(qh, f2[].neighbors, f1)
            makeridges(qh, f1)


def ridges_samevertices(ridge: Ref[Ridge], ridgeA: Ref[Ridge], last: Int) -> Bool:
    """True if the middle vertices 1..last-1 of ridge and ridgeA agree (first and last checked by the caller)."""
    var a = ridge[].vertices.first()
    var b = ridgeA[].vertices.first()
    for k in range(1, last):
        if a[k] != b[k]:
            return False
    return True


def maybe_duplicateridge(qh: Ref[QhT], ridgeA: Ref[Ridge]) raises QhullFailure:
    """qh_maybe_duplicateridge: adds MRGvertices if a neighbor has another ridge with the same vertices."""
    if hull_dim(qh) < 3:
        return
    var last = Int(hull_dim(qh)) - 2
    var pinched = Ref[Vertex]()
    var dist = Float64(0)
    var neighbor = ridgeA[].top
    for i in range(2):
        if i == 1:
            neighbor = ridgeA[].bottom
        if not neighbor[].has(Facet.SIMPLICIAL) and neighbor[].nummerge() > 0:
            for ridge in neighbor[].ridges:
                var va = ridge[].vertices.first()
                var vb = ridgeA[].vertices.first()
                if ridge != ridgeA and va[] == vb[]:
                    if va[last] == vb[last]:
                        if ridges_samevertices(ridge, ridgeA, last):
                            var vertex = findbest_ridgevertex(qh, ridge, pinched, dist)
                            if tracing(qh, 2):
                                fprintf(qh, 2069, ferr(qh).address, cformat("qh_maybe_duplicateridge: will merge v%d into v%d (dist %2.2g) due to duplicate ridges r%d/r%d with the same vertices.  mergevertex set\n"), Int32(vertex_id(pinched)), Int32(vertex_id(vertex)), Float64(dist), Int32(ridge_id(ridgeA)), Int32(ridge_id(ridge)))
                            appendvertexmerge(qh, pinched, vertex, MRGvertices, dist, ridgeA, ridge)
                            ridge[].put(Ridge.MERGEVERTEX, True)
                            ridgeA[].put(Ridge.MERGEVERTEX, True)


def willmerge_(f: Ref[Facet]) -> Bool:
    return f[].has(Facet.DEGENERATE) or f[].has(Facet.REDUNDANT) or f[].has(Facet.DUPRIDGE) or f[].has(Facet.FLIPPED)


def maybe_duplicateridges(qh: Ref[QhT], facet: Ref[Facet]) raises QhullFailure:
    """qh_maybe_duplicateridges: if Q17, adds MRGvertices for ridge pairs of facet with the same vertices."""
    if hull_dim(qh) < 3 or not qh[].CHECKduplicates:
        return
    var last_v = Int(hull_dim(qh)) - 2
    var pinched = Ref[Vertex]()
    var dist = Float64(0)
    var ridges = facet[].ridges
    var ridge_n = Int(set_size(qh, ridges))
    for ridge_i in range(ridge_n):
        var ridge = ridges.first()[ridge_i]
        if willmerge_(otherfacet_(ridge, facet)):
            continue
        for i in range(ridge_i + 1, ridge_n):
            var ridge2 = ridges.first()[i]
            if willmerge_(otherfacet_(ridge2, facet)):
                continue
            var va = ridge[].vertices.first()
            var vb = ridge2[].vertices.first()
            if va[last_v] == vb[last_v]:
                if va[] == vb[]:
                    if ridges_samevertices(ridge, ridge2, last_v):
                        var vertex = findbest_ridgevertex(qh, ridge, pinched, dist)
                        if ridge[].top == ridge2[].bottom and ridge[].bottom == ridge2[].top:
                            if tracing(qh, 2):
                                fprintf(qh, 2088, ferr(qh).address, cformat("qh_maybe_duplicateridges: will merge v%d into v%d (dist %2.2g) due to opposite oriented ridges r%d/r%d for f%d and f%d\n"), Int32(vertex_id(pinched)), Int32(vertex_id(vertex)), Float64(dist), Int32(ridge_id(ridge)), Int32(ridge_id(ridge2)), Int32(facet_id(ridge[].top)), Int32(facet_id(ridge[].bottom)))
                        else:
                            if tracing(qh, 2):
                                fprintf(qh, 2083, ferr(qh).address, cformat("qh_maybe_duplicateridges: will merge v%d into v%d (dist %2.2g) due to duplicate ridges with the same vertices r%d/r%d in merged facet f%d\n"), Int32(vertex_id(pinched)), Int32(vertex_id(vertex)), Float64(dist), Int32(ridge_id(ridge)), Int32(ridge_id(ridge2)), Int32(facet_id(facet)))
                        appendvertexmerge(qh, pinched, vertex, MRGvertices, dist, ridge, ridge2)
                        ridge[].put(Ridge.MERGEVERTEX, True)
                        ridge2[].put(Ridge.MERGEVERTEX, True)


def maydropneighbor(qh: Ref[QhT], facet: Ref[Facet]) raises QhullFailure:
    """qh_maydropneighbor: drops neighbors of facet without a ridge; appends degenerate facets (MRGdegen)."""
    var visit = next_visit_id(qh)
    if tracing(qh, 4):
        fprintf(qh, 4029, ferr(qh).address, cformat("qh_maydropneighbor: test f%d for no ridges to a neighbor\n"), Int32(facet_id(facet)))
    if facet[].has(Facet.SIMPLICIAL):
        fprintf(qh, 6278, ferr(qh).address, cformat("qhull internal error (qh_maydropneighbor): not valid for simplicial f%d while adding furthest p%d\n"), Int32(facet_id(facet)), Int32(qh[].furthest_id))
        errexit(qh, qh_ERRqhull, facet)
    for other_ridge in facet[].ridges:
        var ridge = other_ridge
        ridge[].top[].visitid = visit
        ridge[].bottom[].visitid = visit
    var np = facet[].neighbors.first()
    while np and np[]:
        var neighbor = np[]
        if neighbor[].has(Facet.VISIBLE):
            fprintf(qh, 6358, ferr(qh).address, cformat("qhull internal error (qh_maydropneighbor): facet f%d has deleted neighbor f%d (qh.visible_list)\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            errexit2(qh, qh_ERRqhull, facet, neighbor)
        if neighbor[].visitid != visit:
            if tracing(qh, 2):
                fprintf(qh, 2104, ferr(qh).address, cformat("qh_maydropneighbor: facets f%d and f%d are no longer neighbors while adding furthest p%d\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)), Int32(qh[].furthest_id))
            if neighbor[].has(Facet.SIMPLICIAL):
                fprintf(qh, 6280, ferr(qh).address, cformat("qhull internal error (qh_maydropneighbor): not valid for simplicial neighbor f%d of f%d while adding furthest p%d\n"), Int32(facet_id(neighbor)), Int32(facet_id(facet)), Int32(qh[].furthest_id))
                errexit2(qh, qh_ERRqhull, neighbor, facet)
            zinc_(qh, Zdropneighbor)
            _ = set_del(neighbor[].neighbors, facet)
            if set_size(qh, neighbor[].neighbors) < hull_dim(qh):
                zinc_(qh, Zdropdegen)
                appendmergeset(qh, neighbor, neighbor, MRGdegen, 0.0, ANGLEnone)
                if tracing(qh, 2):
                    fprintf(qh, 2023, ferr(qh).address, cformat("qh_maydropneighbors: f%d is degenerate.\n"), Int32(facet_id(neighbor)))
            _ = set_del(facet[].neighbors, neighbor)
            continue
        np += 1
    if set_size(qh, facet[].neighbors) < hull_dim(qh):
        zinc_(qh, Zdropdegen)
        appendmergeset(qh, facet, facet, MRGdegen, 0.0, ANGLEnone)
        if tracing(qh, 2):
            fprintf(qh, 2024, ferr(qh).address, cformat("qh_maydropneighbors: f%d is degenerate.\n"), Int32(facet_id(facet)))


def merge_degenredundant(qh: Ref[QhT]) raises QhullFailure -> Int32:
    """qh_merge_degenredundant: merges all degenerate, redundant and mirror facets of qh.degen_mergeset."""
    var nummerges: Int32 = 0
    var dist = Float64(0)
    var mindist = Float64(0)
    var maxdist = Float64(0)
    if tracing(qh, 2):
        fprintf(qh, 2095, ferr(qh).address, cformat("qh_merge_degenredundant: merge %d degenerate, redundant, and mirror facets\n"), Int32(set_size(qh, qh[].degen_mergeset)))
    var mergedfacets = set_temp[Facet](qh, qh[].TEMPsize)
    while True:
        var merge = set_dellast(qh[].degen_mergeset)
        if not merge:
            break
        var facet1 = merge[].facet1
        var facet2 = merge[].facet2
        var mergetype = merge[].mergetype
        mem_free(qh, merge, Int32(MERGE_SIZE))
        if facet1[].has(Facet.VISIBLE):
            continue
        facet1[].put(Facet.DEGENERATE, False)
        facet1[].put(Facet.REDUNDANT, False)
        trace_merge_start(qh)
        if mergetype == MRGredundant:
            zinc_(qh, Zredundant)
            var facet3 = getreplacement(qh, facet2)
            if not facet3:
                fprintf(qh, 6097, ferr(qh).address, cformat("qhull internal error (qh_merge_degenredunant): f%d is redundant but visible f%d has no replacement\n"), Int32(facet_id(facet1)), Int32(getid_(facet2)))
                errexit2(qh, qh_ERRqhull, facet1, facet2)
            _ = set_unique(qh, mergedfacets, facet3)
            if facet1 == facet3:
                continue
            if tracing(qh, 2):
                fprintf(qh, 2025, ferr(qh).address, cformat("qh_merge_degenredundant: merge redundant f%d into f%d (arg f%d)\n"), Int32(facet_id(facet1)), Int32(facet_id(facet3)), Int32(facet_id(facet2)))
            mergefacet(qh, facet1, facet3, mergetype, None, None, not MERGEapex)
            nummerges += 1
        else:
            var size = set_size(qh, facet1[].neighbors)
            if size == 0:
                zinc_(qh, Zdelfacetdup)
                if tracing(qh, 2):
                    fprintf(qh, 2026, ferr(qh).address, cformat("qh_merge_degenredundant: facet f%d has no neighbors.  Deleted\n"), Int32(facet_id(facet1)))
                willdelete(qh, facet1, None)
                for vertex in facet1[].vertices:
                    _ = set_del(vertex[].neighbors, facet1)
                    if not vertex[].neighbors[0]:
                        zinc_(qh, Zdegenvertex)
                        if tracing(qh, 2):
                            fprintf(qh, 2027, ferr(qh).address, cformat("qh_merge_degenredundant: deleted v%d because f%d has no neighbors\n"), Int32(vertex_id(vertex)), Int32(facet_id(facet1)))
                        vertex[].put(Vertex.DELETED, True)
                        set_append(qh, qh[].del_vertices, vertex)
                nummerges += 1
            elif size < hull_dim(qh):
                var bestneighbor = findbestneighbor(qh, facet1, dist, mindist, maxdist)
                if tracing(qh, 2):
                    fprintf(qh, 2028, ferr(qh).address, cformat("qh_merge_degenredundant: facet f%d has %d neighbors, merge into f%d dist %2.2g\n"), Int32(facet_id(facet1)), Int32(size), Int32(facet_id(bestneighbor)), Float64(dist))
                mergefacet(qh, facet1, bestneighbor, mergetype, maybe(mindist), maybe(maxdist),
                           not MERGEapex)
                nummerges += 1
                if Bool(qh[].PRINTstatistics):
                    zinc_(qh, Zdegen)
                    wadd_(qh, Wdegentot, dist)
                    wmax_(qh, Wdegenmax, dist)
    set_tempfree(qh, mergedfacets)
    return nummerges


def merge_nonconvex(qh: Ref[QhT], facet1_in: Ref[Facet], facet2_in: Ref[Facet], mergetype: Int32) raises QhullFailure:
    """qh_merge_nonconvex: removes a non-convex ridge by merging the nearer facet into its best neighbor."""
    var facet1 = facet1_in
    var facet2 = facet2_in
    var dist = Float64(0)
    var mindist = Float64(0)
    var maxdist = Float64(0)
    var dist2 = Float64(0)
    var mindist2 = Float64(0)
    var maxdist2 = Float64(0)
    if mergetype < MRGcoplanar or mergetype > MRGconcavecoplanar:
        fprintf(qh, 6398, ferr(qh).address, cformat("qhull internal error (qh_merge_nonconvex): expecting mergetype MRGcoplanar..MRGconcavecoplanar.  Got merge f%d and f%d type %d\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype))
        errexit2(qh, qh_ERRqhull, facet1, facet2)
    trace_merge_start(qh)
    if tracing(qh, 3):
        fprintf(qh, 3003, ferr(qh).address, cformat("qh_merge_nonconvex: merge #%d for f%d and f%d type %d\n"), Int32(zval_(qh, Ztotmerge) + 1), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype))
    var bestfacet: Ref[Facet]
    if not facet1[].has(Facet.NEWFACET):
        bestfacet = facet2
        facet2 = facet1
        facet1 = bestfacet
    else:
        bestfacet = facet1
    var bestneighbor = findbestneighbor(qh, bestfacet, dist, mindist, maxdist)
    var neighbor = findbestneighbor(qh, facet2, dist2, mindist2, maxdist2)
    var merging: Ref[Facet]
    var merged: Ref[Facet]
    if dist < dist2:
        merging = bestfacet
        merged = bestneighbor
    elif Bool(qh[].AVOIDold) and not facet2[].has(Facet.NEWFACET) and (
        (mindist >= -qh[].MAXcoplanar and maxdist <= qh[].max_outside)
        or dist * 1.5 < dist2
    ):
        zinc_(qh, Zavoidold)
        wadd_(qh, Wavoidoldtot, dist)
        wmax_(qh, Wavoidoldmax, dist)
        if tracing(qh, 2):
            fprintf(qh, 2029, ferr(qh).address, cformat("qh_merge_nonconvex: avoid merging old facet f%d dist %2.2g.  Use f%d dist %2.2g instead\n"), Int32(facet_id(facet2)), Float64(dist2), Int32(facet_id(facet1)), Float64(dist2))
        merging = bestfacet
        merged = bestneighbor
    else:
        merging = facet2
        merged = neighbor
        dist = dist2
        mindist = mindist2
        maxdist = maxdist2
    mergefacet(qh, merging, merged, mergetype, maybe(mindist), maybe(maxdist), not MERGEapex)
    if Bool(qh[].PRINTstatistics):
        if mergetype == MRGanglecoplanar:
            zinc_(qh, Zacoplanar)
            wadd_(qh, Wacoplanartot, dist)
            wmax_(qh, Wacoplanarmax, dist)
        elif mergetype == MRGconcave:
            zinc_(qh, Zconcave)
            wadd_(qh, Wconcavetot, dist)
            wmax_(qh, Wconcavemax, dist)
        elif mergetype == MRGconcavecoplanar:
            zinc_(qh, Zconcavecoplanar)
            wadd_(qh, Wconcavecoplanartot, dist)
            wmax_(qh, Wconcavecoplanarmax, dist)
        else:
            zinc_(qh, Zcoplanar)
            wadd_(qh, Wcoplanartot, dist)
            wmax_(qh, Wcoplanarmax, dist)


def merge_pinchedvertices(qh: Ref[QhT], apexpointid: Int32) raises QhullFailure:
    """qh_merge_pinchedvertices: merges the pinched vertices of qh.vertex_mergeset, one at a time."""
    var firstmerge = True
    vertexneighbors(qh)
    if qh[].visible_list or qh[].newfacet_list or qh[].newvertex_list:
        fprintf(qh, 6402, ferr(qh).address, cformat("qhull internal error (qh_merge_pinchedvertices): qh.visible_list (f%d), newfacet_list (f%d), or newvertex_list (v%d) not empty\n"), Int32(getid_(qh[].visible_list)), Int32(getid_(qh[].newfacet_list)), Int32(vgetid_(qh[].newvertex_list)))
        errexit(qh, qh_ERRqhull)
    qh[].newfacet_list = qh[].facet_tail
    qh[].visible_list = qh[].facet_tail
    qh[].newvertex_list = qh[].vertex_tail
    qh[].isRenameVertex = True
    while True:
        var merge = next_vertexmerge(qh)
        if not merge:
            break
        trace_merge_start(qh)
        if merge[].mergetype == MRGsubridge:
            zinc_(qh, Zpinchedvertex)
            if tracing(qh, 1):
                fprintf(qh, 1050, ferr(qh).address, cformat("qh_merge_pinchedvertices: merge one of %d pinched vertices before adding apex p%d.  Try to resolve duplicate ridges in newfacets\n"), Int32(set_size(qh, qh[].vertex_mergeset) + 1), Int32(apexpointid))
            remove_mergetype(qh, qh[].vertex_mergeset, MRGsubridge)
        else:
            zinc_(qh, Zpinchduplicate)
            if firstmerge:
                if tracing(qh, 1):
                    fprintf(qh, 1056, ferr(qh).address, cformat("qh_merge_pinchedvertices: merge %d pinched vertices from dupridges in merged facets, apex p%d\n"), Int32(set_size(qh, qh[].vertex_mergeset) + 1), Int32(apexpointid))
            firstmerge = False
        var vertex = merge[].vertex1
        var vertex2 = merge[].vertex2
        var dist = merge[].distance
        mem_free(qh, merge, Int32(MERGE_SIZE))
        rename_adjacentvertex(qh, vertex, vertex2, dist)
        if qh[].IStracing >= 2:
            for mergeA in qh[].degen_mergeset:
                if mergeA[].mergetype == MRGdegen:
                    fprintf(qh, 2072, ferr(qh).address, cformat("qh_merge_pinchedvertices: merge degenerate f%d into an adjacent facet\n"), Int32(facet_id(mergeA[].facet1)))
                else:
                    fprintf(qh, 2084, ferr(qh).address, cformat("qh_merge_pinchedvertices: merge f%d into f%d mergeType %d\n"), Int32(facet_id(mergeA[].facet1)), Int32(facet_id(mergeA[].facet2)), Int32(mergeA[].mergetype))
        _ = merge_degenredundant(qh)
    qh[].isRenameVertex = False


def merge_twisted(qh: Ref[QhT], facet1: Ref[Facet], facet2: Ref[Facet]) raises QhullFailure:
    """qh_merge_twisted: removes a twisted ridge by merging the nearer facet into its best neighbor, or errors."""
    var dist = Float64(0)
    var mindist = Float64(0)
    var maxdist = Float64(0)
    var dist2 = Float64(0)
    var mindist2 = Float64(0)
    var maxdist2 = Float64(0)
    trace_merge_start(qh)
    if tracing(qh, 3):
        fprintf(qh, 3050, ferr(qh).address, cformat("qh_merge_twisted: merge #%d for twisted f%d and f%d\n"), Int32(zval_(qh, Ztotmerge) + 1), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
    var neighbor = findbestneighbor(qh, facet1, dist, mindist, maxdist)
    var neighbor2 = findbestneighbor(qh, facet2, dist2, mindist2, maxdist2)
    var mintwisted = RATIOtwisted * qh[].ONEmerge
    mintwisted = fmax_(mintwisted, facet1[].maxoutside)
    mintwisted = fmax_(mintwisted, facet2[].maxoutside)
    if dist > mintwisted and dist2 > mintwisted:
        var bestvertex = Ref[Vertex]()
        var bestpinched = Ref[Vertex]()
        var bestdist = vertex_bestdist2(qh, facet1[].vertices, bestvertex, bestpinched)
        if bestdist > mintwisted:
            fprintf(qh, 6417, ferr(qh).address, cformat("qhull precision error (qh_merge_twisted): twisted facet f%d does not contain pinched vertices.  Too wide to merge into neighbor.  mindist %2.2g maxdist %2.2g vertexdist %2.2g maxpinched %2.2g neighbor f%d mindist %2.2g maxdist %2.2g\n"), Int32(facet_id(facet1)), Float64(mindist), Float64(maxdist), Float64(bestdist), Float64(mintwisted), Int32(facet_id(facet2)), Float64(mindist2), Float64(maxdist2))
        else:
            fprintf(qh, 6418, ferr(qh).address, cformat("qhull precision error (qh_merge_twisted): twisted facet f%d with pinched vertices.  Could merge vertices, but too wide to merge into neighbor.   mindist %2.2g maxdist %2.2g vertexdist %2.2g neighbor f%d mindist %2.2g maxdist %2.2g\n"), Int32(facet_id(facet1)), Float64(mindist), Float64(maxdist), Float64(bestdist), Int32(facet_id(facet2)), Float64(mindist2), Float64(maxdist2))
        errexit2(qh, qh_ERRwide, facet1, facet2)
    var merging: Ref[Facet]
    var merged: Ref[Facet]
    if dist < dist2:
        merging = facet1
        merged = neighbor
    else:
        merging = facet2
        merged = neighbor2
        dist = dist2
        mindist = mindist2
        maxdist = maxdist2
    mergefacet(qh, merging, merged, MRGtwisted, maybe(mindist), maybe(maxdist), not MERGEapex)
    zinc_(qh, Ztwisted)
    wadd_(qh, Wtwistedtot, dist)
    wmax_(qh, Wtwistedmax, dist)


def mergecycle(qh: Ref[QhT], samecycle: Ref[Facet], newfacet: Ref[Facet]) raises QhullFailure:
    """qh_mergecycle: merges the cycle of facets at samecycle into the horizon facet newfacet."""
    var traceonce = False
    var tracerestore: Int32 = 0
    zinc_(qh, Ztotmerge)
    if qh[].REPORTfreq2 != 0 and Bool(qh[].POSTmerging):
        if zval_(qh, Ztotmerge) > qh[].mergereport + qh[].REPORTfreq2:
            tracemerging(qh)
    if qh[].TRACEmerge == zval_(qh, Ztotmerge):
        qh[].IStracing = qh[].TRACElevel
        qh[].qhmem.IStracing = qh[].TRACElevel
    if tracing(qh, 2):
        fprintf(qh, 2030, ferr(qh).address, cformat("qh_mergecycle: merge #%d for facets from cycle f%d into coplanar horizon f%d\n"), Int32(zval_(qh, Ztotmerge)), Int32(facet_id(samecycle)), Int32(facet_id(newfacet)))
    if newfacet == qh[].tracefacet:
        tracerestore = qh[].IStracing
        qh[].IStracing = 4
        fprintf(qh, 8068, ferr(qh).address, cformat("qh_mergecycle: ========= trace merge %d of samecycle %d into trace f%d, furthest is p%d\n"), Int32(zval_(qh, Ztotmerge)), Int32(facet_id(samecycle)), Int32(facet_id(newfacet)), Int32(qh[].furthest_id))
        traceonce = True
    if qh[].IStracing >= 4:
        fprintf(qh, 8069, ferr(qh).address, cformat("  same cycle:"))
        var same = samecycle[].f
        while same:
            fprintf(qh, 8070, ferr(qh).address, cformat(" f%d"), Int32(facet_id(same)))
            same = None if same == samecycle else same[].f
        fprintf(qh, 8071, ferr(qh).address, cformat("\n"))
    if qh[].IStracing >= 4:
        errprint(qh, cstr("MERGING CYCLE"), samecycle, newfacet, None, None)
    if newfacet[].has(Facet.TRICOPLANAR):
        if not qh[].TRInormals:
            fprintf(qh, 6224, ferr(qh).address, cformat("qhull internal error (qh_mergecycle): does not work for tricoplanar facets.  Use option 'Q11'\n"))
            errexit(qh, qh_ERRqhull, newfacet)
        newfacet[].put(Facet.TRICOPLANAR, False)
        newfacet[].put(Facet.KEEPCENTRUM, False)
    if Bool(qh[].CHECKfrequently):
        checkdelridge(qh)
    if not qh[].VERTEXneighbors:
        vertexneighbors(qh)
    var apex = samecycle[].vertices[0]
    makeridges(qh, newfacet)
    mergecycle_neighbors(qh, samecycle, newfacet)
    mergecycle_ridges(qh, samecycle, newfacet)
    mergecycle_vneighbors(qh, samecycle, newfacet)
    if newfacet[].vertices[0] != apex:
        set_addnth(qh, newfacet[].vertices, 0, apex)
    if not newfacet[].has(Facet.NEWFACET):
        newvertices(qh, newfacet[].vertices)
    mergecycle_facets(qh, samecycle, newfacet)
    tracemerge(qh, samecycle, newfacet, MRGcoplanarhorizon)
    if traceonce:
        fprintf(qh, 8072, ferr(qh).address, cformat("qh_mergecycle: end of trace facet\n"))
        qh[].IStracing = tracerestore


def mergecycle_all(qh: Ref[QhT], facetlist: Ref[Facet], mut wasmerge: CBool) raises QhullFailure:
    """qh_mergecycle_all: merges all samecycles of coplanar new facets into their horizon facets."""
    var cycles = 0
    var total = 0
    var numdegen: Int32 = 0
    if tracing(qh, 2):
        fprintf(qh, 2031, ferr(qh).address, cformat("qh_mergecycle_all: merge new facets into coplanar horizon facets.  Bulk merge a cycle of facets with the same horizon facet\n"))
    var facet = facetlist
    while facet:
        var nextfacet = facet[].next
        if not nextfacet:
            break
        if facet[].normal:
            facet = nextfacet
            continue
        if not facet[].has(Facet.MERGEHORIZON):
            fprintf(qh, 6225, ferr(qh).address, cformat("qhull internal error (qh_mergecycle_all): f%d without normal\n"), Int32(facet_id(facet)))
            errexit(qh, qh_ERRqhull, facet)
        var horizon = facet[].neighbors[0]
        if facet[].f == facet:
            trace_merge_start(qh)
            zinc_(qh, Zonehorizon)
            var apex = facet[].vertices[0]
            for vertex in facet[].vertices:
                if vertex != apex:
                    vertex[].put(Vertex.DELRIDGE, True)
            horizon[].f = None
            mergefacet(qh, facet, horizon, MRGcoplanarhorizon, None, None,
                       MERGEapex)
        else:
            var samecycle = facet
            var facets = 0
            var prev = facet
            var same = facet[].f
            while same:
                var nextsame = same[].f
                if same[].has(Facet.CYCLEDONE) or same[].has(Facet.VISIBLE):
                    infiniteloop(qh, same)
                same[].put(Facet.CYCLEDONE, True)
                if same[].normal:
                    prev[].f = same[].f
                    same[].f = None
                else:
                    prev = same
                    facets += 1
                same = None if same == facet else nextsame
            while nextfacet and nextfacet[].has(Facet.CYCLEDONE):
                nextfacet = nextfacet[].next
            horizon[].f = None
            mergecycle(qh, samecycle, horizon)
            var nummerge = Int(horizon[].nummerge()) + facets
            if nummerge > qh_MAXnummerge:
                horizon[].set_nummerge(UInt32(qh_MAXnummerge))
            else:
                horizon[].set_nummerge(UInt32(nummerge))
            zinc_(qh, Zcyclehorizon)
            total += facets
            zadd_(qh, Zcyclefacettot, Int32(facets))
            zmax_(qh, Zcyclefacetmax, Int32(facets))
        cycles += 1
        facet = nextfacet
    if cycles != 0:
        var newfacet = qh[].newfacet_list
        while newfacet and newfacet[].next:
            if newfacet[].has(Facet.COPLANARHORIZON):
                test_redundant_neighbors(qh, newfacet)
                maybe_duplicateridges(qh, newfacet)
                newfacet[].put(Facet.COPLANARHORIZON, False)
            newfacet = newfacet[].next
        numdegen += merge_degenredundant(qh)
        wasmerge = True
        if tracing(qh, 1):
            fprintf(qh, 1013, ferr(qh).address, cformat("qh_mergecycle_all: merged %d same cycles or facets into coplanar horizons and %d degenredundant facets\n"), Int32(cycles), Int32(numdegen))


def mergecycle_facets(qh: Ref[QhT], samecycle: Ref[Facet], newfacet: Ref[Facet]) raises QhullFailure:
    """qh_mergecycle_facets: finishes the merge of samecycle into newfacet (samecycle to qh.visible_list)."""
    if tracing(qh, 4):
        fprintf(qh, 4030, ferr(qh).address, cformat("qh_mergecycle_facets: make newfacet new and samecycle deleted\n"))
    removefacet(qh, newfacet)
    appendfacet(qh, newfacet)
    newfacet[].put(Facet.NEWFACET, True)
    newfacet[].put(Facet.SIMPLICIAL, False)
    newfacet[].put(Facet.NEWMERGE, True)
    var same = samecycle[].f
    while same:
        var next = same[].f
        willdelete(qh, same, newfacet)
        same = None if same == samecycle else next
    if newfacet[].center and set_size(qh, newfacet[].vertices) <= hull_dim(qh) + MAXnewcentrum:
        mem_free(qh, newfacet[].center, qh[].normal_size)
        newfacet[].center = None
    if tracing(qh, 3):
        fprintf(qh, 3004, ferr(qh).address, cformat("qh_mergecycle_facets: merged facets from cycle f%d into f%d\n"), Int32(facet_id(samecycle)), Int32(facet_id(newfacet)))


def mergecycle_neighbors(qh: Ref[QhT], samecycle: Ref[Facet], newfacet: Ref[Facet]) raises QhullFailure:
    """qh_mergecycle_neighbors: adds the neighbors of the samecycle facets to newfacet."""
    var delneighbors = 0
    var newneighbors = 0
    var samevisitid = next_visit_id(qh)
    var same = samecycle[].f
    while same:
        if same[].visitid == samevisitid or same[].has(Facet.VISIBLE):
            infiniteloop(qh, samecycle)
        same[].visitid = samevisitid
        same = None if same == samecycle else same[].f
    var visit = next_visit_id(qh)
    newfacet[].visitid = visit
    if tracing(qh, 4):
        fprintf(qh, 4031, ferr(qh).address, cformat("qh_mergecycle_neighbors: delete shared neighbors from newfacet\n"))
    var np = newfacet[].neighbors.first()
    while np and np[]:
        var neighbor = np[]
        if neighbor[].visitid == samevisitid:
            np[] = None
            delneighbors += 1
        else:
            neighbor[].visitid = visit
        np += 1
    set_compact(qh, newfacet[].neighbors)
    if tracing(qh, 4):
        fprintf(qh, 4032, ferr(qh).address, cformat("qh_mergecycle_neighbors: update neighbors\n"))
    same = samecycle[].f
    while same:
        for neighbor in same[].neighbors:
            if neighbor[].visitid == samevisitid:
                continue
            if neighbor[].has(Facet.SIMPLICIAL):
                if neighbor[].visitid != visit:
                    set_append(qh, newfacet[].neighbors, neighbor)
                    set_replace(qh, neighbor[].neighbors, same, newfacet)
                    newneighbors += 1
                    neighbor[].visitid = visit
                    for ridge in neighbor[].ridges:
                        if ridge[].top == same:
                            ridge[].top = newfacet
                            break
                        elif ridge[].bottom == same:
                            ridge[].bottom = newfacet
                            break
                else:
                    makeridges(qh, neighbor)
                    _ = set_del(neighbor[].neighbors, same)
            else:
                _ = set_del(neighbor[].neighbors, same)
                if neighbor[].visitid != visit:
                    set_append(qh, neighbor[].neighbors, newfacet)
                    set_append(qh, newfacet[].neighbors, neighbor)
                    neighbor[].visitid = visit
                    newneighbors += 1
        same = None if same == samecycle else same[].f
    if tracing(qh, 2):
        fprintf(qh, 2032, ferr(qh).address, cformat("qh_mergecycle_neighbors: deleted %d neighbors and added %d\n"), Int32(delneighbors), Int32(newneighbors))


def free_ridge(qh: Ref[QhT], ridge: Ref[Ridge]) raises QhullFailure:
    """Frees ridge and its vertex set (qh_setfree + qh_memfree_), clearing qh.traceridge."""
    if qh[].traceridge == ridge:
        qh[].traceridge = None
    set_free(qh, ridge[].vertices)
    mem_free_quick(qh, ridge, Int32(RIDGE_SIZE))


def mergecycle_ridges(qh: Ref[QhT], samecycle: Ref[Facet], newfacet: Ref[Facet]) raises QhullFailure:
    """qh_mergecycle_ridges: adds the ridges of the samecycle facets to newfacet."""
    var numold = 0
    var numnew = 0
    if tracing(qh, 4):
        fprintf(qh, 4033, ferr(qh).address, cformat("qh_mergecycle_ridges: delete shared ridges from newfacet\n"))
    var samevisitid = qh[].visit_id - 1
    var rp = newfacet[].ridges.first()
    while rp and rp[]:
        var neighbor = otherfacet_(rp[], newfacet)
        if neighbor[].visitid == samevisitid:
            rp[] = None
        rp += 1
    set_compact(qh, newfacet[].ridges)
    if tracing(qh, 4):
        fprintf(qh, 4034, ferr(qh).address, cformat("qh_mergecycle_ridges: add ridges to newfacet\n"))
    var same = samecycle[].f
    while same:
        for ridge in same[].ridges:
            var neighbor: Ref[Facet]
            if ridge[].top == same:
                ridge[].top = newfacet
                neighbor = ridge[].bottom
            elif ridge[].bottom == same:
                ridge[].bottom = newfacet
                neighbor = ridge[].top
            elif ridge[].top == newfacet or ridge[].bottom == newfacet:
                set_append(qh, newfacet[].ridges, ridge)
                numold += 1
                continue
            else:
                fprintf(qh, 6098, ferr(qh).address, cformat("qhull internal error (qh_mergecycle_ridges): bad ridge r%d\n"), Int32(ridge_id(ridge)))
                errexit(qh, qh_ERRqhull, None, ridge)
                neighbor = None
            if neighbor == newfacet:
                free_ridge(qh, ridge)
                numold += 1
            elif neighbor[].visitid == samevisitid:
                _ = set_del(neighbor[].ridges, ridge)
                free_ridge(qh, ridge)
                numold += 1
            else:
                set_append(qh, newfacet[].ridges, ridge)
                numold += 1
        if same[].ridges:
            set_truncate(qh, same[].ridges, 0)
        if same[].has(Facet.SIMPLICIAL):
            var neighbors = same[].neighbors
            var neighbor_n = Int(set_size(qh, neighbors))
            for neighbor_i in range(neighbor_n):
                var neighbor = neighbors.first()[neighbor_i]
                if neighbor[].visitid != samevisitid and neighbor[].has(Facet.SIMPLICIAL):
                    var ridge = newridge(qh)
                    ridge[].vertices = set_new_delnthsorted(qh, same[].vertices, hull_dim(qh), Int32(neighbor_i), 0)
                    var toporient = same[].has(Facet.TOPORIENT) != ((neighbor_i & 1) != 0)
                    if toporient:
                        ridge[].top = newfacet
                        ridge[].bottom = neighbor
                        ridge[].put(Ridge.SIMPLICIALBOT, True)
                    else:
                        ridge[].top = neighbor
                        ridge[].bottom = newfacet
                        ridge[].put(Ridge.SIMPLICIALTOP, True)
                    set_append(qh, newfacet[].ridges, ridge)
                    set_append(qh, neighbor[].ridges, ridge)
                    if qh[].ridge_id == qh[].traceridge_id:
                        qh[].traceridge = ridge
                    numnew += 1
        same = None if same == samecycle else same[].f
    if tracing(qh, 2):
        fprintf(qh, 2033, ferr(qh).address, cformat("qh_mergecycle_ridges: found %d old ridges and %d new ones\n"), Int32(numold), Int32(numnew))


def mergecycle_vneighbors(qh: Ref[QhT], samecycle: Ref[Facet], newfacet: Ref[Facet]) raises QhullFailure:
    """qh_mergecycle_vneighbors: updates the vertex neighbors of the samecycle vertices for newfacet."""
    if tracing(qh, 4):
        fprintf(qh, 4035, ferr(qh).address, cformat("qh_mergecycle_vneighbors: update vertex neighbors for newfacet\n"))
    var mergeid = qh[].visit_id - 1
    newfacet[].visitid = mergeid
    var vertices = basevertices(qh, samecycle)
    var apex = samecycle[].vertices[0]
    set_append(qh, vertices, apex)
    for vertex in vertices:
        vertex[].put(Vertex.DELRIDGE, True)
        var np = vertex[].neighbors.first()
        while np and np[]:
            if np[][].visitid == mergeid:
                np[] = None
            np += 1
        set_compact(qh, vertex[].neighbors)
        set_append(qh, vertex[].neighbors, newfacet)
        if not vertex[].neighbors.first()[1]:
            zinc_(qh, Zcyclevertex)
            if tracing(qh, 2):
                fprintf(qh, 2034, ferr(qh).address, cformat("qh_mergecycle_vneighbors: deleted v%d when merging cycle f%d into f%d\n"), Int32(vertex_id(vertex)), Int32(facet_id(samecycle)), Int32(facet_id(newfacet)))
            _ = set_delsorted(newfacet[].vertices, vertex)
            vertex[].put(Vertex.DELETED, True)
            set_append(qh, qh[].del_vertices, vertex)
    set_tempfree(qh, vertices)
    if tracing(qh, 3):
        fprintf(qh, 3005, ferr(qh).address, cformat("qh_mergecycle_vneighbors: merged vertices from cycle f%d into f%d\n"), Int32(facet_id(samecycle)), Int32(facet_id(newfacet)))


def mergetype_name(mergetype: Int32) -> Ref[UInt8]:
    """mergetypes[mergetype] as a C string; "none" when out of range."""
    if mergetype == MRGcoplanar:
        return cstr("coplanar")
    elif mergetype == MRGanglecoplanar:
        return cstr("anglecoplanar")
    elif mergetype == MRGconcave:
        return cstr("concave")
    elif mergetype == MRGconcavecoplanar:
        return cstr("concavecoplanar")
    elif mergetype == MRGtwisted:
        return cstr("twisted")
    elif mergetype == MRGflip:
        return cstr("flip")
    elif mergetype == MRGdupridge:
        return cstr("dupridge")
    elif mergetype == MRGsubridge:
        return cstr("subridge")
    elif mergetype == MRGvertices:
        return cstr("vertices")
    elif mergetype == MRGdegen:
        return cstr("degen")
    elif mergetype == MRGredundant:
        return cstr("redundant")
    elif mergetype == MRGmirror:
        return cstr("mirror")
    elif mergetype == MRGcoplanarhorizon:
        return cstr("coplanarhorizon")
    return cstr("none")


def mergefacet(qh: Ref[QhT], facet1: Ref[Facet], facet2: Ref[Facet], mergetype: Int32, mindist: Maybe[Float64], maxdist: Maybe[Float64],
               mergeapex: Bool) raises QhullFailure:
    """qh_mergefacet: merges facet1 into facet2 (mindist/maxdist both NULL or both set)."""
    var traceonce = False
    var tracerestore: Int32 = 0
    var hasdist = Bool(mindist)
    var mergename = mergetype_name(mergetype)
    if facet1[].has(Facet.TRICOPLANAR) or facet2[].has(Facet.TRICOPLANAR):
        if not qh[].TRInormals:
            fprintf(qh, 6226, ferr(qh).address, cformat("qhull internal error (qh_mergefacet): merge f%d into f%d for mergetype %d (%s) does not work for tricoplanar facets.  Use option 'Q11'\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype), mergename.address)
            errexit2(qh, qh_ERRqhull, facet1, facet2)
        if facet2[].has(Facet.TRICOPLANAR):
            facet2[].put(Facet.TRICOPLANAR, False)
            facet2[].put(Facet.KEEPCENTRUM, False)
    zinc_(qh, Ztotmerge)
    if qh[].REPORTfreq2 != 0 and Bool(qh[].POSTmerging):
        if zval_(qh, Ztotmerge) > qh[].mergereport + qh[].REPORTfreq2:
            tracemerging(qh)
    if qh[].build_cnt >= qh[].RERUN:
        if hasdist and (-mindist.value()[] > qh[].TRACEdist
                        or maxdist.value()[] > qh[].TRACEdist):
            tracerestore = 0
            qh[].IStracing = qh[].TRACElevel
            traceonce = True
            fprintf(qh, 8075, ferr(qh).address, cformat("qh_mergefacet: ========= trace wide merge #%d(%2.2g) for f%d into f%d for mergetype %d (%s), last point was p%d\n"), Int32(zval_(qh, Ztotmerge)), Float64(fmax_(-mindist.value()[], maxdist.value()[])), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype), mergename.address, Int32(qh[].furthest_id))
        elif facet1 == qh[].tracefacet or facet2 == qh[].tracefacet:
            tracerestore = qh[].IStracing
            qh[].IStracing = 4
            traceonce = True
            fprintf(qh, 8076, ferr(qh).address, cformat("qh_mergefacet: ========= trace merge #%d for f%d into f%d for mergetype %d (%s), furthest is p%d\n"), Int32(zval_(qh, Ztotmerge)), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype), mergename.address, Int32(qh[].furthest_id))
    if qh[].IStracing >= 2:
        var mergemin = -2.0
        var mergemax = -2.0
        if hasdist:
            mergemin = mindist.value()[]
            mergemax = maxdist.value()[]
        fprintf(qh, 2081, ferr(qh).address, cformat("qh_mergefacet: #%d merge f%d into f%d for merge for mergetype %d (%s), mindist= %2.2g, maxdist= %2.2g, max_outside %2.2g\n"), Int32(zval_(qh, Ztotmerge)), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype), mergename.address, Float64(mergemin), Float64(mergemax), Float64(qh[].max_outside))
    if not qh[].ALLOWwide and hasdist:
        var mintwisted = WIDEmaxoutside * qh[].ONEmerge
        mintwisted = fmax_(mintwisted, facet1[].maxoutside)
        mintwisted = fmax_(mintwisted, facet2[].maxoutside)
        var dmax = maxdist.value()[]
        var dmin = mindist.value()[]
        if dmax > mintwisted or -dmin > mintwisted:
            var vertexdist = vertex_bestdist(qh, facet1[].vertices)
            var onemerge = qh[].ONEmerge + qh[].DISTround
            if vertexdist > mintwisted:
                fprintf(qh, 6347, ferr(qh).address, cformat("qhull precision error (qh_mergefacet): wide merge for facet f%d into f%d for mergetype %d (%s).  maxdist %2.2g (%.1fx) mindist %2.2g (%.1fx) vertexdist %2.2g  Allow with 'Q12' (allow-wide)\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype), mergename.address, Float64(dmax), Float64(dmax / onemerge), Float64(dmin), Float64(-dmin / onemerge), Float64(vertexdist))
            else:
                fprintf(qh, 6348, ferr(qh).address, cformat("qhull precision error (qh_mergefacet): wide merge for pinched facet f%d into f%d for mergetype %d (%s).  maxdist %2.2g (%.fx) mindist %2.2g (%.1fx) vertexdist %2.2g  Allow with 'Q12' (allow-wide)\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype), mergename.address, Float64(dmax), Float64(dmax / onemerge), Float64(dmin), Float64(-dmin / onemerge), Float64(vertexdist))
            errexit2(qh, qh_ERRwide, facet1, facet2)
    if facet1 == facet2 or facet1[].has(Facet.VISIBLE) or facet2[].has(Facet.VISIBLE):
        fprintf(qh, 6099, ferr(qh).address, cformat("qhull internal error (qh_mergefacet): either f%d and f%d are the same or one is a visible facet, mergetype %d (%s)\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype), mergename.address)
        errexit2(qh, qh_ERRqhull, facet1, facet2)
    if qh[].num_facets - qh[].num_visible <= hull_dim(qh) + 1:
        fprintf(qh, 6227, ferr(qh).address, cformat("qhull topology error: Only %d facets remain.  The input is too degenerate or the convexity constraints are too strong.\n"), Int32(hull_dim(qh) + 1))
        if hull_dim(qh) >= 5 and not qh[].MERGEexact:
            fprintf(qh, 8079, ferr(qh).address, cformat("    Option 'Qx' may avoid this problem.\n"))
        errexit(qh, qh_ERRtopology)
    if not qh[].VERTEXneighbors:
        vertexneighbors(qh)
    makeridges(qh, facet1)
    makeridges(qh, facet2)
    if qh[].IStracing >= 4:
        errprint(qh, cstr("MERGING"), facet1, facet2, None, None)
    if hasdist:
        var dmax = maxdist.value()[]
        var dmin = mindist.value()[]
        if qh[].max_outside < dmax:
            qh[].max_outside = dmax
        if qh[].max_vertex < dmax:
            qh[].max_vertex = dmax
        if facet2[].maxoutside < dmax:
            facet2[].maxoutside = dmax
        if qh[].min_vertex > dmin:
            qh[].min_vertex = dmin
        if not facet2[].has(Facet.KEEPCENTRUM) and (dmax > qh[].WIDEfacet or dmin < -qh[].WIDEfacet):
            facet2[].put(Facet.KEEPCENTRUM, True)
            zinc_(qh, Zwidefacet)
    var nummerge = Int(facet1[].nummerge()) + Int(
        facet2[].nummerge()) + 1
    if nummerge >= qh_MAXnummerge:
        facet2[].set_nummerge(UInt32(qh_MAXnummerge))
    else:
        facet2[].set_nummerge(UInt32(nummerge))
    facet2[].put(Facet.NEWMERGE, True)
    facet2[].put(Facet.DUPRIDGE, False)
    updatetested(qh, facet1, facet2)
    if hull_dim(qh) > 2 and set_size(qh, facet1[].vertices) == hull_dim(qh):
        mergesimplex(qh, facet1, facet2, mergeapex)
    else:
        qh[].vertex_visit = qh[].vertex_visit + 1
        var visit = qh[].vertex_visit
        for vertex in facet2[].vertices:
            vertex[].visitid = visit
        if hull_dim(qh) == 2:
            mergefacet2d(qh, facet1, facet2)
        else:
            mergeneighbors(qh, facet1, facet2)
            mergevertices(qh, facet1[].vertices, facet2[].vertices)
        mergeridges(qh, facet1, facet2)
        mergevertex_neighbors(qh, facet1, facet2)
        if not facet2[].has(Facet.NEWFACET):
            newvertices(qh, facet2[].vertices)
    if facet2[].has(Facet.COPLANARHORIZON):
        zinc_(qh, Zmergeintocoplanar)
    elif not facet2[].has(Facet.NEWFACET):
        zinc_(qh, Zmergeintohorizon)
    elif not facet1[].has(Facet.NEWFACET) and facet2[].has(Facet.NEWFACET):
        zinc_(qh, Zmergehorizon)
    else:
        zinc_(qh, Zmergenew)
    removefacet(qh, facet2)
    appendfacet(qh, facet2)
    facet2[].put(Facet.NEWFACET, True)
    facet2[].put(Facet.TESTED, False)
    tracemerge(qh, facet1, facet2, mergetype)
    if traceonce:
        fprintf(qh, 8080, ferr(qh).address, cformat("qh_mergefacet: end of wide tracing\n"))
        qh[].IStracing = tracerestore
    if mergetype != MRGcoplanarhorizon:
        if tracing(qh, 3):
            fprintf(qh, 3076, ferr(qh).address, cformat("qh_mergefacet: check f%d and f%d for redundant and degenerate neighbors\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
        test_redundant_neighbors(qh, facet2)
        test_degen_neighbors(qh, facet1)
        degen_redundant_facet(qh, facet2)
        maybe_duplicateridges(qh, facet2)
    willdelete(qh, facet1, facet2)


def mergefacet2d(qh: Ref[QhT], facet1: Ref[Facet], facet2: Ref[Facet]) raises QhullFailure:
    """qh_mergefacet2d: in 2-d, merges the neighbors and vertices of facet1 into facet2."""
    var v1 = facet1[].vertices.first()
    var v2 = facet2[].vertices.first()
    var n1 = facet1[].neighbors.first()
    var n2 = facet2[].neighbors.first()
    var vertex1A = v1[]
    var vertex1B = v1[1]
    var vertex2A = v2[]
    var vertex2B = v2[1]
    var neighbor1A = n1[]
    var neighbor1B = n1[1]
    var neighbor2A = n2[]
    var neighbor2B = n2[1]
    var vertexA: Ref[Vertex]
    var vertexB: Ref[Vertex]
    var neighborA: Ref[Facet]
    var neighborB: Ref[Facet]
    if vertex1A == vertex2A:
        vertexA = vertex1B
        vertexB = vertex2B
        neighborA = neighbor2A
        neighborB = neighbor1A
    elif vertex1A == vertex2B:
        vertexA = vertex1B
        vertexB = vertex2A
        neighborA = neighbor2B
        neighborB = neighbor1A
    elif vertex1B == vertex2A:
        vertexA = vertex1A
        vertexB = vertex2B
        neighborA = neighbor2A
        neighborB = neighbor1B
    else:
        vertexA = vertex1A
        vertexB = vertex2A
        neighborA = neighbor2B
        neighborB = neighbor1B
    if vertex_id(vertexA) > vertex_id(vertexB):
        v2[] = vertexA
        v2[1] = vertexB
        if vertexB == vertex2A:
            facet2[].put(Facet.TOPORIENT, not facet2[].has(Facet.TOPORIENT))
        n2[] = neighborA
        n2[1] = neighborB
    else:
        v2[] = vertexB
        v2[1] = vertexA
        if vertexB == vertex2B:
            facet2[].put(Facet.TOPORIENT, not facet2[].has(Facet.TOPORIENT))
        n2[] = neighborB
        n2[1] = neighborA
    set_replace(qh, neighborB[].neighbors, facet1, facet2)
    if tracing(qh, 4):
        fprintf(qh, 4036, ferr(qh).address, cformat("qh_mergefacet2d: merged v%d and neighbor f%d of f%d into f%d\n"), Int32(vertex_id(vertexA)), Int32(facet_id(neighborB)), Int32(facet_id(facet1)), Int32(facet_id(facet2)))


def mergeneighbors(qh: Ref[QhT], facet1: Ref[Facet], facet2: Ref[Facet]) raises QhullFailure:
    """qh_mergeneighbors: merges the neighbors of facet1 into facet2 (hull_dim >= 3)."""
    if tracing(qh, 4):
        fprintf(qh, 4037, ferr(qh).address, cformat("qh_mergeneighbors: merge neighbors of f%d and f%d\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
    var visit = next_visit_id(qh)
    for neighbor in facet2[].neighbors:
        neighbor[].visitid = visit
    for neighbor in facet1[].neighbors:
        if neighbor[].visitid == visit:
            if neighbor[].has(Facet.SIMPLICIAL):
                makeridges(qh, neighbor)
            if neighbor[].neighbors[0] != facet1:
                _ = set_del(neighbor[].neighbors, facet1)
            else:
                _ = set_del(neighbor[].neighbors, facet2)
                set_replace(qh, neighbor[].neighbors, facet1, facet2)
        elif neighbor != facet2:
            set_append(qh, facet2[].neighbors, neighbor)
            set_replace(qh, neighbor[].neighbors, facet1, facet2)
    _ = set_del(facet1[].neighbors, facet2)
    _ = set_del(facet2[].neighbors, facet1)


def mergeridges(qh: Ref[QhT], facet1: Ref[Facet], facet2: Ref[Facet]) raises QhullFailure:
    """qh_mergeridges: merges the ridges of facet1 into facet2, deleting the ridges between them."""
    if tracing(qh, 4):
        fprintf(qh, 4038, ferr(qh).address, cformat("qh_mergeridges: merge ridges of f%d into f%d\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
    var rp = facet2[].ridges.first()
    while rp and rp[]:
        var ridge = rp[]
        if ridge[].top == facet1 or ridge[].bottom == facet1:
            delridge_merge(qh, ridge)
            continue
        rp += 1
    for ridge in facet1[].ridges:
        if ridge[].top == facet1:
            ridge[].top = facet2
            ridge[].put(Ridge.SIMPLICIALTOP, False)
        else:
            ridge[].bottom = facet2
            ridge[].put(Ridge.SIMPLICIALBOT, False)
        set_append(qh, facet2[].ridges, ridge)


def mergesimplex(qh: Ref[QhT], facet1: Ref[Facet], facet2: Ref[Facet], mergeapex: Bool) raises QhullFailure:
    """qh_mergesimplex: merges simplicial facet1 into facet2 (via the apex or the opposite vertex)."""
    var opposite: Ref[Vertex] = None
    var isnew = False
    if mergeapex:
        opposite = facet1[].vertices[0]
        if tracing(qh, 4):
            fprintf(qh, 4086, ferr(qh).address, cformat("qh_mergesimplex: merge apex v%d of f%d into facet f%d\n"), Int32(vertex_id(opposite)), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
        if not facet2[].has(Facet.NEWFACET):
            newvertices(qh, facet2[].vertices)
        if facet2[].vertices[0] != opposite:
            set_addnth(qh, facet2[].vertices, 0, opposite)
            isnew = True
    else:
        zinc_(qh, Zmergesimplex)
        for vertex in facet1[].vertices:
            vertex[].put(Vertex.SEEN, False)
        for ridge in facet1[].ridges:
            if otherfacet_(ridge, facet1) == facet2:
                for vertex in ridge[].vertices:
                    vertex[].put(Vertex.SEEN, True)
                    vertex[].put(Vertex.DELRIDGE, True)
                break
        var vp = facet1[].vertices.first()
        while vp and vp[]:
            if not vp[][].has(Vertex.SEEN):
                break
            vp += 1
        if vp:
            opposite = vp[]
        if tracing(qh, 4):
            fprintf(qh, 4039, ferr(qh).address, cformat("qh_mergesimplex: merge opposite v%d of f%d into facet f%d\n"), Int32(vertex_id(opposite)), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
        isnew = addfacetvertex(qh, facet2, opposite)
        if not facet2[].has(Facet.NEWFACET):
            newvertices(qh, facet2[].vertices)
        elif not opposite[].has(Vertex.NEWFACET):
            removevertex(qh, opposite)
            appendvertex(qh, opposite)
    if tracing(qh, 4):
        fprintf(qh, 4040, ferr(qh).address, cformat("qh_mergesimplex: update vertex neighbors of f%d\n"), Int32(facet_id(facet1)))
    for vertex in facet1[].vertices:
        if vertex == opposite and isnew:
            set_replace(qh, vertex[].neighbors, facet1, facet2)
        else:
            _ = set_del(vertex[].neighbors, facet1)
            if not vertex[].neighbors.first()[1]:
                mergevertex_del(qh, vertex, facet1, facet2)
    if tracing(qh, 4):
        fprintf(qh, 4041, ferr(qh).address, cformat("qh_mergesimplex: merge ridges and neighbors of f%d into f%d\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
    var visit = next_visit_id(qh)
    for neighbor in facet2[].neighbors:
        neighbor[].visitid = visit
    var rp = facet1[].ridges.first()
    while rp and rp[]:
        var ridge = rp[]
        var otherfacet = otherfacet_(ridge, facet1)
        if otherfacet == facet2:
            delridge_merge(qh, ridge)
            _ = set_del(facet2[].neighbors, facet1)
            continue  # deleted this ridge, repeat with the next ridge at the same slot
        elif otherfacet[].has(Facet.DUPRIDGE) and not set_in(otherfacet[].neighbors, facet1):
            fprintf(qh, 6356, ferr(qh).address, cformat("qhull topology error (qh_mergesimplex): f%d is a dupridge of f%d, cannot merge f%d into f%d\n"), Int32(facet_id(facet1)), Int32(facet_id(otherfacet)), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
            errexit2(qh, qh_ERRqhull, facet1, otherfacet)
        else:
            if tracing(qh, 4):
                fprintf(qh, 4059, ferr(qh).address, cformat("qh_mergesimplex: move r%d with f%d to f%d, new neighbor? %d, maybe horizon? %d\n"), Int32(ridge_id(ridge)), Int32(facet_id(otherfacet)), Int32(facet_id(facet2)), Int32(1 if otherfacet[].visitid != visit else 0), Int32(1 if otherfacet[].neighbors[0] == facet1 else 0))
            set_append(qh, facet2[].ridges, ridge)
            if otherfacet[].visitid != visit:
                set_append(qh, facet2[].neighbors, otherfacet)
                set_replace(qh, otherfacet[].neighbors, facet1, facet2)
                otherfacet[].visitid = visit
            else:
                if otherfacet[].has(Facet.SIMPLICIAL):
                    makeridges(qh, otherfacet)
                if otherfacet[].neighbors[0] == facet1:
                    _ = set_del(otherfacet[].neighbors, facet2)
                    set_replace(qh, otherfacet[].neighbors, facet1, facet2)
                else:
                    _ = set_del(otherfacet[].neighbors, facet1)
            if ridge[].top == facet1:
                ridge[].top = facet2
                ridge[].put(Ridge.SIMPLICIALTOP, False)
            else:
                ridge[].bottom = facet2
                ridge[].put(Ridge.SIMPLICIALBOT, False)
        rp += 1
    if tracing(qh, 3):
        fprintf(qh, 3006, ferr(qh).address, cformat("qh_mergesimplex: merged simplex f%d v%d into facet f%d\n"), Int32(facet_id(facet1)), Int32(vertex_id(opposite)), Int32(facet_id(facet2)))


def mergevertex_del(qh: Ref[QhT], vertex: Ref[Vertex], facet1: Ref[Facet], facet2: Ref[Facet]) raises QhullFailure:
    """qh_mergevertex_del: deletes vertex from facet2 and queues it on qh.del_vertices."""
    zinc_(qh, Zmergevertex)
    if tracing(qh, 2):
        fprintf(qh, 2035, ferr(qh).address, cformat("qh_mergevertex_del: deleted v%d when merging f%d into f%d\n"), Int32(vertex_id(vertex)), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
    _ = set_delsorted(facet2[].vertices, vertex)
    vertex[].put(Vertex.DELETED, True)
    set_append(qh, qh[].del_vertices, vertex)


def mergevertex_neighbors(qh: Ref[QhT], facet1: Ref[Facet], facet2: Ref[Facet]) raises QhullFailure:
    """qh_mergevertex_neighbors: merges the vertex neighbors of facet1 into facet2."""
    if tracing(qh, 4):
        fprintf(qh, 4042, ferr(qh).address, cformat("qh_mergevertex_neighbors: merge vertex neighborset for f%d into f%d\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
    var tracevertex = qh[].tracevertex
    if tracevertex:
        fprintf(qh, 8081, ferr(qh).address, cformat("qh_mergevertex_neighbors: of f%d into f%d at furthest p%d f0= %p\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(qh[].furthest_id), tracevertex[].neighbors[0].address)
        errprint(qh, cstr("TRACE"), None, None, None, tracevertex)
    var vertex_visit = qh[].vertex_visit
    for vertex in facet1[].vertices:
        if vertex[].visitid != vertex_visit:
            set_replace(qh, vertex[].neighbors, facet1, facet2)
        else:
            _ = set_del(vertex[].neighbors, facet1)
            if not vertex[].neighbors.first()[1]:
                mergevertex_del(qh, vertex, facet1, facet2)
    if qh[].tracevertex:
        errprint(qh, cstr("TRACE"), None, None, None, qh[].tracevertex)


def mergevertices(qh: Ref[QhT], vertices1: Set[Vertex], mut vertices2: Set[Vertex]) raises QhullFailure:
    """qh_mergevertices: merges vertices1 into *vertices2, in inverse id order."""
    var newsize = set_size(qh, vertices1) + set_size(qh, vertices2) - hull_dim(qh) + 1
    var mergedvertices = set_temp[Vertex](qh, newsize)
    var v2 = vertices2.first()
    for vertex in vertices1:
        if not v2[] or vertex_id(vertex) > vertex_id(v2[]):
            set_append(qh, mergedvertices, vertex)
        else:
            while v2[] and vertex_id(v2[]) > vertex_id(vertex):
                set_append(qh, mergedvertices, v2[])
                v2 += 1
            if not v2[] or vertex_id(v2[]) < vertex_id(vertex):
                set_append(qh, mergedvertices, vertex)
            else:
                set_append(qh, mergedvertices, v2[])
                v2 += 1
    while v2[]:
        set_append(qh, mergedvertices, v2[])
        v2 += 1
    if newsize < set_size(qh, mergedvertices):
        fprintf(qh, 6100, ferr(qh).address, cformat("qhull internal error (qh_mergevertices): facets did not share a ridge\n"))
        errexit(qh, qh_ERRqhull)
    set_free(qh, vertices2)
    vertices2 = mergedvertices
    _ = set_temppop[NoneType](qh)


def neighbor_intersections(qh: Ref[QhT], vertex: Ref[Vertex]) raises QhullFailure -> Set[Vertex]:
    """qh_neighbor_intersections: temporary set of the vertices shared by all neighbors of vertex, or NULL."""
    for neighbor in vertex[].neighbors:
        if neighbor[].has(Facet.SIMPLICIAL):
            return None
    var neighbors = vertex[].neighbors
    var neighborA = neighbors[0]
    var neighborB = neighbors.first()[1]
    zinc_(qh, Zintersectnum)
    if not neighborA:
        return None
    var intersect: Set[Vertex]
    if not neighborB:
        intersect = set_copy(qh, neighborA[].vertices, 0)
    else:
        intersect = vertexintersect_new(qh, neighborA[].vertices, neighborB[].vertices)
    set_temppush(qh, intersect)
    _ = set_delsorted(intersect, vertex)
    var neighbor_n = set_size(qh, neighbors)
    var neighbor_i: Int32 = 2
    while neighbor_i < neighbor_n:
        var neighbor = neighbors[Int(neighbor_i)]
        zinc_(qh, Zintersectnum)
        vertexintersect(qh, intersect, neighbor[].vertices)
        if not intersect[0]:
            zinc_(qh, Zintersectfail)
            set_tempfree(qh, intersect)
            return None
        neighbor_i += 1
    if tracing(qh, 3):
        fprintf(qh, 3007, ferr(qh).address, cformat("qh_neighbor_intersections: %d vertices in neighbor intersection of v%d\n"), Int32(set_size(qh, intersect)), Int32(vertex_id(vertex)))
    return intersect


def neighbor_vertices(qh: Ref[QhT], vertexA: Ref[Vertex], subridge: Set[Vertex]) raises QhullFailure -> Set[Vertex]:
    """qh_neighbor_vertices: temporary set of the vertices adjacent to vertexA by a ridge, without subridge."""
    var vertices = set_temp[Vertex](qh, qh[].TEMPsize)
    var visit = next_visit_id(qh)
    for neighbor in vertexA[].neighbors:
        neighbor[].visitid = visit
    qh[].vertex_visit = qh[].vertex_visit + 1
    var vertex_visit = qh[].vertex_visit
    vertexA[].visitid = vertex_visit
    for vertex in subridge:
        vertex[].visitid = vertex_visit
    var np = vertexA[].neighbors.first()
    while np and np[]:
        var neighbor = np[]
        np += 1
        if np[]:  # no new ridges in the last neighbor
            neighbor_vertices_facet(qh, vertexA, neighbor, vertices)
    if tracing(qh, 3):
        fprintf(qh, 3035, ferr(qh).address, cformat("qh_neighbor_vertices: %d non-subridge, vertex neighbors for v%d\n"), Int32(set_size(qh, vertices)), Int32(vertex_id(vertexA)))
    return vertices


def neighbor_vertices_facet(qh: Ref[QhT], vertexA: Ref[Vertex], facet: Ref[Facet], mut vertices: Set[Vertex]) raises QhullFailure:
    """qh_neighbor_vertices_facet: appends the unvisited vertices of facet's ridges with vertexA."""
    var last_i = hull_dim(qh) - 2
    var count = 0
    var vertex_visit = qh[].vertex_visit
    var visit_id = qh[].visit_id
    if facet[].has(Facet.SIMPLICIAL):
        for vertex in facet[].vertices:
            if vertex[].visitid != vertex_visit:
                vertex[].visitid = vertex_visit
                set_append(qh, vertices, vertex)
                count += 1
    else:
        for ridge in facet[].ridges:
            var neighbor = otherfacet_(ridge, facet)
            if neighbor[].visitid == visit_id:
                var isridge = False
                var rverts = ridge[].vertices
                if rverts[0] == vertexA:
                    isridge = True
                elif last_i > 2:
                    var second = rverts.first()[1]
                    var last = rverts[Int(last_i)]
                    if vertex_id(second) >= vertex_id(vertexA) and vertex_id(last) <= vertex_id(vertexA):
                        if second == vertexA or last == vertexA:
                            isridge = True
                        elif set_in(rverts, vertexA):
                            isridge = True
                elif rverts[Int(last_i)] == vertexA:
                    isridge = True
                elif last_i > 1 and rverts.first()[1] == vertexA:
                    isridge = True
                if isridge:
                    for vertex in rverts:
                        if vertex[].visitid != vertex_visit:
                            vertex[].visitid = vertex_visit
                            set_append(qh, vertices, vertex)
                            count += 1
    facet[].visitid = visit_id - 1
    if count != 0:
        if tracing(qh, 4):
            fprintf(qh, 4079, ferr(qh).address, cformat("qh_neighbor_vertices_facet: found %d vertex neighbors for v%d in f%d (simplicial? %d)\n"), Int32(count), Int32(vertex_id(vertexA)), Int32(facet_id(facet)), Int32(1 if facet[].has(Facet.SIMPLICIAL) else 0))


def newvertices(qh: Ref[QhT], vertices: Set[Vertex]) raises QhullFailure:
    """qh_newvertices: moves the vertices that are not new to qh.newvertex_list."""
    for vertex in vertices:
        if not vertex[].has(Vertex.NEWFACET):
            removevertex(qh, vertex)
            appendvertex(qh, vertex)


def next_vertexmerge(qh: Ref[QhT]) raises QhullFailure -> Ref[Merge]:
    """qh_next_vertexmerge: removes and returns the vertex merge with the smallest distance, or NULL."""
    var mergeset = qh[].vertex_mergeset
    var best_i: Int32 = -1
    var bestdist = REALmax
    var merge_n = set_size(qh, mergeset)
    var merge_i: Int32 = 0
    while merge_i < merge_n:
        var merge = mergeset[Int(merge_i)]
        var vertex1 = merge[].vertex1
        var vertex2 = merge[].vertex2
        if not vertex1 or not vertex2:
            fprintf(qh, 6299, ferr(qh).address, cformat("qhull internal error (qh_next_vertexmerge): expecting two vertices for vertex merge.  Got v%d v%d and optional f%d\n"), Int32(vgetid_(vertex1)), Int32(vgetid_(vertex2)), Int32(getid_(merge[].facet1)))
            errexit(qh, qh_ERRqhull, merge[].facet1)
        if vertex1[].has(Vertex.DELETED) or vertex2[].has(Vertex.DELETED):
            if tracing(qh, 3):
                fprintf(qh, 3030, ferr(qh).address, cformat("qh_next_vertexmerge: drop merge of v%d (del? %d) into v%d (del? %d) due to deleted vertex of r%d and r%d\n"), Int32(vertex_id(vertex1)), Int32(1 if vertex1[].has(Vertex.DELETED) else 0), Int32(vertex_id(vertex2)), Int32(1 if vertex2[].has(Vertex.DELETED) else 0), Int32(rgetid_(merge[].ridge1)), Int32(rgetid_(merge[].ridge2)))
            drop_mergevertex(qh, merge)
            _ = set_delnth(qh, mergeset, merge_i)
            merge_i -= 1
            merge_n -= 1
            mem_free(qh, merge, MERGE_SIZE)
        elif merge[].distance < bestdist:
            bestdist = merge[].distance
            best_i = merge_i
        merge_i += 1
    var merge: Ref[Merge] = None
    if best_i >= 0:
        merge = mergeset[Int(best_i)]
        var onemerge = qh[].ONEmerge
        if bestdist / onemerge > WIDEpinched:
            var ridge1 = merge[].ridge1
            var ridge2 = merge[].ridge2
            var vid1 = vertex_id(merge[].vertex1)
            var vid2 = vertex_id(merge[].vertex2)
            if merge[].mergetype == MRGvertices:
                if ridge1[].top == ridge2[].bottom and ridge1[].bottom == ridge2[].top:
                    fprintf(qh, 6391, ferr(qh).address, cformat("qhull topology error (qh_next_vertexmerge): no nearly adjacent vertices to resolve opposite oriented ridges r%d and r%d in f%d and f%d.  Nearest v%d and v%d dist %2.2g (%.1fx)\n"), Int32(ridge_id(ridge1)), Int32(ridge_id(ridge2)), Int32(facet_id(ridge1[].top)), Int32(facet_id(ridge1[].bottom)), Int32(vid1), Int32(vid2), Float64(bestdist), Float64(bestdist / onemerge))
                else:
                    fprintf(qh, 6381, ferr(qh).address, cformat("qhull topology error (qh_next_vertexmerge): no nearly adjacent vertices to resolve duplicate ridges r%d and r%d.  Nearest v%d and v%d dist %2.2g (%.1fx)\n"), Int32(ridge_id(ridge1)), Int32(ridge_id(ridge2)), Int32(vid1), Int32(vid2), Float64(bestdist), Float64(bestdist / onemerge))
            else:
                fprintf(qh, 6208, ferr(qh).address, cformat("qhull topology error (qh_next_vertexmerge): no nearly adjacent vertices to resolve dupridge.  Nearest v%d and v%d dist %2.2g (%.1fx)\n"), Int32(vid1), Int32(vid2), Float64(bestdist), Float64(bestdist / onemerge))
            errexit(qh, qh_ERRtopology, None, ridge1)
        _ = set_delnth(qh, mergeset, best_i)
    return merge


def opposite_horizonfacet(qh: Ref[QhT], merge: Ref[Merge], mut opposite: Ref[Vertex]) raises QhullFailure -> Ref[Facet]:
    """qh_opposite_horizonfacet: horizon facet of the mergehorizon facet of merge; sets *opposite."""
    var facet1 = merge[].facet1
    var facet2 = merge[].facet2
    if not facet1[].has(Facet.SIMPLICIAL) or not facet2[].has(Facet.SIMPLICIAL) or (
            not facet1[].has(Facet.MERGEHORIZON) and not facet2[].has(Facet.MERGEHORIZON)):
        fprintf(qh, 6273, ferr(qh).address, cformat("qhull internal error (qh_opposite_horizonfacet): expecting merge of simplicial facets, at least one of which is mergehorizon.  Either simplicial or mergehorizon is wrong\n"))
        errexit2(qh, qh_ERRqhull, facet1, facet2)
    var facet: Ref[Facet]
    var otherfacet: Ref[Facet]
    if facet1[].has(Facet.MERGEHORIZON):
        facet = facet1
        otherfacet = facet2
    else:
        facet = facet2
        otherfacet = facet1
    var horizon = facet[].neighbors[0]
    var neighbor_i = set_index(otherfacet[].neighbors, facet)
    if neighbor_i == -1:
        neighbor_i = set_index(otherfacet[].neighbors, MERGE_RIDGE)
    if neighbor_i == -1:
        fprintf(qh, 6238, ferr(qh).address, cformat("qhull internal error (qh_opposite_horizonfacet): merge facet f%d not connected to mergehorizon f%d\n"), Int32(facet_id(otherfacet)), Int32(facet_id(facet)))
        errexit2(qh, qh_ERRqhull, otherfacet, facet)
    opposite = otherfacet[].vertices[Int(neighbor_i)]
    return horizon


def reducevertices(qh: Ref[QhT]) raises QhullFailure -> Bool:
    """qh_reducevertices: removes extra, shared and redundant vertices of new facets; True if degen/redundant merged."""
    var numshare = 0
    var numrename = 0
    var degenredun = False
    if hull_dim(qh) == 2:
        return False
    if tracing(qh, 2):
        fprintf(qh, 2101, ferr(qh).address, cformat("qh_reducevertices: reduce extra vertices, shared vertices, and redundant vertices\n"))
    if merge_degenredundant(qh) != 0:
        degenredun = True
    var mergevertices_on = Bool(qh[].MERGEvertices)
    while True:  # LABELrestart
        var restart = False
        var newfacet = qh[].newfacet_list
        while newfacet and newfacet[].next:
            if newfacet[].has(Facet.NEWMERGE):
                if not mergevertices_on:
                    newfacet[].put(Facet.NEWMERGE, False)
                if remove_extravertices(qh, newfacet):
                    degen_redundant_facet(qh, newfacet)
                    if merge_degenredundant(qh) != 0:
                        degenredun = True
                        restart = True
                        break
            newfacet = newfacet[].next
        if restart:
            continue
        if not mergevertices_on:
            return False
        newfacet = qh[].newfacet_list
        while newfacet and newfacet[].next:
            if newfacet[].has(Facet.NEWMERGE):
                newfacet[].put(Facet.NEWMERGE, False)
                var vp = newfacet[].vertices.first()
                while vp and vp[]:
                    var vertex = vp[]
                    if vertex[].has(Vertex.DELRIDGE):
                        if rename_sharedvertex(qh, vertex, newfacet):
                            numshare += 1
                            if merge_degenredundant(qh) != 0:
                                degenredun = True
                                restart = True
                                break
                            continue  # repeat since deleted vertex
                    vp += 1
                if restart:
                    break
            newfacet = newfacet[].next
        if restart:
            continue
        var vertex = qh[].newvertex_list
        while vertex and vertex[].next:
            if vertex[].has(Vertex.DELRIDGE) and not vertex[].has(Vertex.DELETED):
                vertex[].put(Vertex.DELRIDGE, False)
                if hull_dim(qh) >= 4 and Bool(redundant_vertex(qh, vertex)):
                    numrename += 1
                    if merge_degenredundant(qh) != 0:
                        degenredun = True
                        restart = True
                        break
            vertex = vertex[].next
        if restart:
            continue
        break
    if tracing(qh, 1):
        fprintf(qh, 1014, ferr(qh).address, cformat("qh_reducevertices: renamed %d shared vertices and %d redundant vertices. Degen? %d\n"), Int32(numshare), Int32(numrename), Int32(1 if degenredun else 0))
    return degenredun


def redundant_vertex(qh: Ref[QhT], vertex: Ref[Vertex]) raises QhullFailure -> Ref[Vertex]:
    """qh_redundant_vertex: renames a redundant vertex if qh_find_newvertex succeeds; returns the new vertex."""
    var newvertex: Ref[Vertex] = None
    if tracing(qh, 3):
        fprintf(qh, 3008, ferr(qh).address, cformat("qh_redundant_vertex: check if v%d from a deleted ridge can be renamed\n"), Int32(vertex_id(vertex)))
    var vertices = neighbor_intersections(qh, vertex)
    if vertices:
        var ridges = vertexridges(qh, vertex, NOT_ALL)
        newvertex = find_newvertex(qh, vertex, vertices, ridges)
        if newvertex:
            zinc_(qh, Zrenameall)
            renamevertex(qh, vertex, newvertex, ridges, None, None)
        set_tempfree(qh, ridges)
        set_tempfree(qh, vertices)
    return newvertex


def remove_extravertices(qh: Ref[QhT], facet: Ref[Facet]) raises QhullFailure -> Bool:
    """qh_remove_extravertices: removes the vertices of a non-simplicial facet that are in no ridge."""
    var foundrem = False
    if facet[].has(Facet.SIMPLICIAL):
        return False
    if tracing(qh, 4):
        fprintf(qh, 4043, ferr(qh).address, cformat("qh_remove_extravertices: test non-simplicial f%d for extra vertices\n"), Int32(facet_id(facet)))
    for vertex in facet[].vertices:
        vertex[].put(Vertex.SEEN, False)
    for ridge in facet[].ridges:
        for vertex in ridge[].vertices:
            vertex[].put(Vertex.SEEN, True)
    var vp = facet[].vertices.first()
    while vp and vp[]:
        var vertex = vp[]
        if not vertex[].has(Vertex.SEEN):
            foundrem = True
            zinc_(qh, Zremvertex)
            _ = set_delsorted(facet[].vertices, vertex)
            _ = set_del(vertex[].neighbors, facet)
            if set_size(qh, vertex[].neighbors) == 0:
                vertex[].put(Vertex.DELETED, True)
                set_append(qh, qh[].del_vertices, vertex)
                zinc_(qh, Zremvertexdel)
                if tracing(qh, 2):
                    fprintf(qh, 2036, ferr(qh).address, cformat("qh_remove_extravertices: v%d deleted because it's lost all ridges\n"), Int32(vertex_id(vertex)))
            elif tracing(qh, 3):
                fprintf(qh, 3009, ferr(qh).address, cformat("qh_remove_extravertices: v%d removed from f%d because it's lost all ridges\n"), Int32(vertex_id(vertex)), Int32(facet_id(facet)))
            continue  # repeat at the same slot
        vp += 1
    return foundrem


def remove_mergetype(qh: Ref[QhT], mergeset: Set[Merge], type: Int32) raises QhullFailure:
    """qh_remove_mergetype: removes the merges of the given type from mergeset."""
    var merge_n = set_size(qh, mergeset)
    var merge_i: Int32 = 0
    while merge_i < merge_n:
        var merge = mergeset[Int(merge_i)]
        if merge[].mergetype == type:
            if tracing(qh, 3):
                fprintf(qh, 3037, ferr(qh).address, cformat("qh_remove_mergetype: remove merge f%d f%d v%d v%d r%d r%d dist %2.2g type %d"), Int32(getid_(merge[].facet1)), Int32(getid_(merge[].facet2)), Int32(vgetid_(merge[].vertex1)), Int32(vgetid_(merge[].vertex2)), Int32(rgetid_(merge[].ridge1)), Int32(rgetid_(merge[].ridge2)), Float64(merge[].distance), Int32(type))
            _ = set_delnth(qh, mergeset, merge_i)
            merge_i -= 1
            merge_n -= 1
        merge_i += 1


def rename_adjacentvertex(qh: Ref[QhT], oldvertex: Ref[Vertex], newvertex: Ref[Vertex], dist: Float64) raises QhullFailure:
    """qh_rename_adjacentvertex: renames oldvertex to the nearly adjacent newvertex in all its facets."""
    var istrace = False
    var oldsize = set_size(qh, oldvertex[].neighbors)
    var newsize = set_size(qh, newvertex[].neighbors)
    var maxfacet: Ref[Facet] = None
    var maxdist2 = -REALmax
    var tracevertex_id = qh[].tracevertex_id
    if qh[].IStracing >= 4 or UInt32(vertex_id(oldvertex)) == tracevertex_id or UInt32(
            vertex_id(newvertex)) == tracevertex_id:
        istrace = True
    zinc_(qh, Ztotmerge)
    if istrace:
        fprintf(qh, 2071, ferr(qh).address, cformat("qh_rename_adjacentvertex: merge #%d rename v%d (%d neighbors) to v%d (%d neighbors) dist %2.2g\n"), Int32(zval_(qh, Ztotmerge)), Int32(vertex_id(oldvertex)), Int32(oldsize), Int32(vertex_id(newvertex)), Int32(newsize), Float64(dist))
    if oldvertex[].has(Vertex.DELETED) or newvertex[].has(Vertex.DELETED):
        if istrace or qh[].IStracing >= 2:
            fprintf(qh, 2072, ferr(qh).address, cformat("qh_rename_adjacentvertex: ignore rename.  Either v%d (%d) or v%d (%d) is deleted\n"), Int32(vertex_id(oldvertex)), Int32(1 if oldvertex[].has(Vertex.DELETED) else 0), Int32(vertex_id(newvertex)), Int32(1 if newvertex[].has(Vertex.DELETED) else 0))
        return
    if oldsize == 0 or newsize == 0:
        fprintf(qh, 2072, ferr(qh).address, cformat("qhull internal error (qh_rename_adjacentvertex): expecting neighbor facets for v%d and v%d.  Got %d and %d neighbors resp.\n"), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)), Int32(oldsize), Int32(newsize))
        errexit(qh, qh_ERRqhull)
    for neighbor in oldvertex[].neighbors:
        if neighbor[].has(Facet.SIMPLICIAL):
            if set_in(neighbor[].vertices, newvertex):
                if istrace or qh[].IStracing >= 2:
                    fprintf(qh, 2070, ferr(qh).address, cformat("qh_rename_adjacentvertex: simplicial f%d contains old v%d and new v%d.  Will be marked degenerate by qh_renamevertex\n"), Int32(facet_id(neighbor)), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)))
                makeridges(qh, neighbor)
            else:
                replacefacetvertex(qh, neighbor, oldvertex, newvertex)
                _ = set_unique(qh, newvertex[].neighbors, neighbor)
                newvertices(qh, neighbor[].vertices)
    var ridges = vertexridges(qh, oldvertex, ALL)
    if istrace:
        for ridge in ridges:
            printridge(qh, ferr(qh), ridge)
    var np = oldvertex[].neighbors.first()
    while np and np[]:
        var neighbor = np[]
        np += 1
        if not neighbor[].has(Facet.SIMPLICIAL):
            _ = Int32(addfacetvertex(qh, neighbor, newvertex))
            _ = set_unique(qh, newvertex[].neighbors, neighbor)
            newvertices(qh, neighbor[].vertices)
            if qh[].newfacet_list == qh[].facet_tail:
                removefacet(qh, neighbor)
                appendfacet(qh, neighbor)
                neighbor[].put(Facet.NEWFACET, True)
    renamevertex(qh, oldvertex, newvertex, ridges, None, None)
    if oldvertex[].has(Vertex.DELETED) and not oldvertex[].has(Vertex.PARTITIONED):
        var dist2: Float64
        for neighbor in newvertex[].neighbors:
            if not neighbor[].has(Facet.VISIBLE):
                dist2 = distplane_value(qh, oldvertex[].point, neighbor)
                if dist2 > maxdist2:
                    maxdist2 = dist2
                    maxfacet = neighbor
        if tracing(qh, 2):
            fprintf(qh, 2096, ferr(qh).address, cformat("qh_rename_adjacentvertex: partition old p%d(v%d) as a coplanar point for furthest f%d dist %2.2g.  Maybe repartition later (QH0031)\n"), Int32(pointid(qh, oldvertex[].point)), Int32(vertex_id(oldvertex)), Int32(facet_id(maxfacet)), Float64(maxdist2))
        partitioncoplanar(qh, oldvertex[].point, maxfacet, None, NOT_ALL)
        oldvertex[].put(Vertex.PARTITIONED, True)
    set_tempfree(qh, ridges)


def rename_sharedvertex(qh: Ref[QhT], vertex: Ref[Vertex], facet: Ref[Facet]) raises QhullFailure -> Ref[Vertex]:
    """qh_rename_sharedvertex: renames a vertex shared by facet and one neighbor; returns the new vertex or NULL."""
    var neighborA: Ref[Facet] = None
    var newvertex: Ref[Vertex] = None
    var vneighbors = vertex[].neighbors
    if set_size(qh, vneighbors) == 2:
        neighborA = vneighbors[0]
        if neighborA == facet:
            neighborA = vneighbors.first()[1]
    elif hull_dim(qh) == 3:
        return None
    else:
        var visit = next_visit_id(qh)
        for neighbor in facet[].neighbors:
            neighbor[].visitid = visit
        for neighbor in vneighbors:
            if neighbor[].visitid == visit:
                if neighborA:
                    return None
                neighborA = neighbor
    if not neighborA:
        fprintf(qh, 6101, ferr(qh).address, cformat("qhull internal error (qh_rename_sharedvertex): v%d's neighbors not in f%d\n"), Int32(vertex_id(vertex)), Int32(facet_id(facet)))
        errprint(qh, cstr("ERRONEOUS"), facet, None, None, vertex)
        errexit(qh, qh_ERRqhull)
    if neighborA:
        var ridges = set_temp[Ridge](qh, qh[].TEMPsize)
        neighborA[].visitid = next_visit_id(qh)
        vertexridges_facet(qh, vertex, facet, ridges)
        if tracing(qh, 2):
            fprintf(qh, 2037, ferr(qh).address, cformat("qh_rename_sharedvertex: p%d(v%d) is shared by f%d(%d ridges) and f%d\n"), Int32(pointid(qh, vertex[].point)), Int32(vertex_id(vertex)), Int32(facet_id(facet)), Int32(set_size(qh, ridges)), Int32(facet_id(neighborA)))
        zinc_(qh, Zintersectnum)
        var vertices = vertexintersect_new(qh, facet[].vertices, neighborA[].vertices)
        _ = set_del(vertices, vertex)
        set_temppush(qh, vertices)
        newvertex = find_newvertex(qh, vertex, vertices, ridges)
        if newvertex:
            renamevertex(qh, vertex, newvertex, ridges, facet, neighborA)
        set_tempfree(qh, vertices)
        set_tempfree(qh, ridges)
    return newvertex


def renameridgevertex(qh: Ref[QhT], ridge: Ref[Ridge], oldvertex: Ref[Vertex], newvertex: Ref[Vertex]) raises QhullFailure -> Bool:
    """qh_renameridgevertex: renames oldvertex to newvertex in ridge; False if the ridge was deleted."""
    var nth: Int32 = 0
    var oldnth = set_index(ridge[].vertices, oldvertex)
    if oldnth < 0:
        fprintf(qh, 6424, ferr(qh).address, cformat("qhull internal error (qh_renameridgevertex): oldvertex v%d not found in r%d.  Cannot rename to v%d\n"), Int32(vertex_id(oldvertex)), Int32(ridge_id(ridge)), Int32(vertex_id(newvertex)))
        errexit(qh, qh_ERRqhull, None, ridge)
    _ = set_delnthsorted(qh, ridge[].vertices, oldnth)
    for vertex in ridge[].vertices:
        if vertex == newvertex:
            zinc_(qh, Zdelridge)
            if ridge[].has(Ridge.NONCONVEX):
                copynonconvex(qh, ridge)
            if tracing(qh, 2):
                fprintf(qh, 2038, ferr(qh).address, cformat("qh_renameridgevertex: ridge r%d deleted.  It contained both v%d and v%d\n"), Int32(ridge_id(ridge)), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)))
            delridge_merge(qh, ridge)
            return False
        if vertex_id(vertex) < vertex_id(newvertex):
            break
        nth += 1
    set_addnth(qh, ridge[].vertices, nth, newvertex)
    ridge[].put(Ridge.SIMPLICIALTOP, False)
    ridge[].put(Ridge.SIMPLICIALBOT, False)
    if abs(oldnth - nth) % 2 != 0:
        if tracing(qh, 3):
            fprintf(qh, 3010, ferr(qh).address, cformat("qh_renameridgevertex: swapped the top and bottom of ridge r%d\n"), Int32(ridge_id(ridge)))
        var temp = ridge[].top
        ridge[].top = ridge[].bottom
        ridge[].bottom = temp
    return True


def renamevertex(qh: Ref[QhT], oldvertex: Ref[Vertex], newvertex: Ref[Vertex], ridges: Set[Ridge], oldfacet: Ref[Facet],
                 neighborA: Ref[Facet]) raises QhullFailure:
    """qh_renamevertex: renames oldvertex to newvertex in ridges and in the facets of oldvertex."""
    var istrace = False
    var tracevertex_id = qh[].tracevertex_id
    if qh[].IStracing >= 2 or UInt32(vertex_id(oldvertex)) == tracevertex_id or UInt32(
            vertex_id(newvertex)) == tracevertex_id:
        istrace = True
        fprintf(qh, 2086, ferr(qh).address, cformat("qh_renamevertex: rename v%d to v%d in %d ridges with old f%d and neighbor f%d\n"), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)), Int32(set_size(qh, ridges)), Int32(getid_(oldfacet)), Int32(getid_(neighborA)))
    for ridge in ridges:
        if renameridgevertex(qh, ridge, oldvertex, newvertex):
            var top = ridge[].top
            var bottom = ridge[].bottom
            var topsize = set_size(qh, top[].vertices)
            var bottomsize = set_size(qh, bottom[].vertices)
            if topsize < hull_dim(qh) or (topsize == hull_dim(qh) and not top[].has(Facet.SIMPLICIAL)
                                          and set_in(top[].vertices, newvertex)):
                if tracing(qh, 4):
                    fprintf(qh, 4070, ferr(qh).address, cformat("qh_renamevertex: ignore duplicate check for r%d.  top f%d (size %d) will be degenerate after rename v%d to v%d\n"), Int32(ridge_id(ridge)), Int32(facet_id(top)), Int32(topsize), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)))
            elif bottomsize < hull_dim(qh) or (bottomsize == hull_dim(qh) and not bottom[].has(Facet.SIMPLICIAL)
                                               and set_in(bottom[].vertices, newvertex)):
                if tracing(qh, 4):
                    fprintf(qh, 4071, ferr(qh).address, cformat("qh_renamevertex: ignore duplicate check for r%d.  bottom f%d (size %d) will be degenerate after rename v%d to v%d\n"), Int32(ridge_id(ridge)), Int32(facet_id(bottom)), Int32(bottomsize), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)))
            else:
                maybe_duplicateridge(qh, ridge)
    if not oldfacet:
        if istrace:
            fprintf(qh, 2087, ferr(qh).address, cformat("qh_renamevertex: renaming v%d to v%d in several facets for qh_redundant_vertex or MRGsubridge\n"), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)))
        var np = oldvertex[].neighbors.first()
        while np and np[]:
            var neighbor = np[]
            np += 1
            if neighbor[].has(Facet.SIMPLICIAL):
                degen_redundant_facet(qh, neighbor)
            else:
                if istrace:
                    fprintf(qh, 4080, ferr(qh).address, cformat("qh_renamevertex: rename vertices in non-simplicial neighbor f%d of v%d\n"), Int32(facet_id(neighbor)), Int32(vertex_id(oldvertex)))
                maydropneighbor(qh, neighbor)
                _ = set_delsorted(neighbor[].vertices, oldvertex)
                if remove_extravertices(qh, neighbor):
                    np -= 1  # neighborp--: repeat this slot
                degen_redundant_facet(qh, neighbor)
                test_redundant_neighbors(qh, neighbor)
                test_degen_neighbors(qh, neighbor)
        if not oldvertex[].has(Vertex.DELETED):
            oldvertex[].put(Vertex.DELETED, True)
            set_append(qh, qh[].del_vertices, oldvertex)
    elif set_size(qh, oldvertex[].neighbors) == 2:
        zinc_(qh, Zrenameshare)
        if istrace:
            fprintf(qh, 3039, ferr(qh).address, cformat("qh_renamevertex: renaming v%d to v%d in oldfacet f%d for qh_rename_sharedvertex\n"), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)), Int32(facet_id(oldfacet)))
        for neighbor in oldvertex[].neighbors:
            _ = set_delsorted(neighbor[].vertices, oldvertex)
            degen_redundant_facet(qh, neighbor)
        oldvertex[].put(Vertex.DELETED, True)
        set_append(qh, qh[].del_vertices, oldvertex)
    else:
        zinc_(qh, Zrenamepinch)
        if istrace or qh[].IStracing >= 1:
            fprintf(qh, 3040, ferr(qh).address, cformat("qh_renamevertex: renaming pinched v%d to v%d between f%d and f%d\n"), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)), Int32(facet_id(oldfacet)), Int32(facet_id(neighborA)))
        _ = set_delsorted(oldfacet[].vertices, oldvertex)
        _ = set_del(oldvertex[].neighbors, oldfacet)
        if remove_extravertices(qh, neighborA):
            degen_redundant_facet(qh, neighborA)
    if oldfacet:
        degen_redundant_facet(qh, oldfacet)


def test_appendmerge(qh: Ref[QhT], facet: Ref[Facet], neighbor: Ref[Facet], simplicial: Bool) raises QhullFailure -> Bool:
    """qh_test_appendmerge: appends a merge if facet and neighbor are coplanar or concave."""
    var angle = -REALmax
    var okangle = False
    if Bool(qh[].SKIPconvex) and not qh[].POSTmerging:
        return False
    if qh[].cos_max < REALmax / 2 and (not qh[].MERGEexact or Bool(qh[].POSTmerging)):
        angle = getangle(qh, facet[].normal, neighbor[].normal)
        okangle = True
        zinc_(qh, Zangletests)
        if angle > qh[].cos_max:
            zinc_(qh, Zcoplanarangle)
            appendmergeset(qh, facet, neighbor, MRGanglecoplanar, 0.0, angle)
            if tracing(qh, 2):
                fprintf(qh, 2039, ferr(qh).address, cformat("qh_test_appendmerge: coplanar angle %4.4g between f%d and f%d\n"), Float64(angle), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            return True
    if simplicial or hull_dim(qh) <= 3:
        return test_centrum_merge(qh, facet, neighbor, angle, okangle)
    else:
        return test_nonsimplicial_merge(qh, facet, neighbor, angle, okangle)


def test_centrum_merge(qh: Ref[QhT], facet: Ref[Facet], neighbor: Ref[Facet], angle_in: Float64, okangle: Bool) raises QhullFailure -> Bool:
    """qh_test_centrum_merge: appends a merge if the centrums of facet and neighbor are concave or coplanar."""
    var angle = angle_in
    var dist: Float64
    var dist2: Float64
    var isconcave = False
    var iscoplanar = False
    if not facet[].center:
        facet[].center = getcentrum(qh, facet)
    zinc_(qh, Zcentrumtests)
    dist = distplane_value(qh, facet[].center, neighbor)
    var radius = qh[].centrum_radius
    if dist > radius:
        isconcave = True
    elif dist >= -radius:
        iscoplanar = True
    if not neighbor[].center:
        neighbor[].center = getcentrum(qh, neighbor)
    zinc_(qh, Zcentrumtests)
    dist2 = distplane_value(qh, neighbor[].center, facet)
    if dist2 > radius:
        isconcave = True
    elif not iscoplanar and dist2 >= -radius:
        iscoplanar = True
    if not isconcave and (not iscoplanar or (Bool(qh[].MERGEexact) and not qh[].POSTmerging)):
        return False
    if not okangle and Bool(qh[].ANGLEmerge):
        angle = getangle(qh, facet[].normal, neighbor[].normal)
        zinc_(qh, Zangletests)
    if isconcave and iscoplanar:
        zinc_(qh, Zconcavecoplanarridge)
        if dist > dist2:
            appendmergeset(qh, facet, neighbor, MRGconcavecoplanar, dist, angle)
        else:
            appendmergeset(qh, neighbor, facet, MRGconcavecoplanar, dist2, angle)
        if tracing(qh, 0):
            fprintf(qh, 36, ferr(qh).address, cformat("qh_test_centrum_merge: concave f%d to coplanar f%d, dist %4.4g and reverse dist %4.4g, angle %4.4g during p%d\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)), Float64(dist), Float64(dist2), Float64(angle), Int32(qh[].furthest_id))
    elif isconcave:
        var mergedist = fmax_(dist, dist2)
        zinc_(qh, Zconcaveridge)
        appendmergeset(qh, facet, neighbor, MRGconcave, mergedist, angle)
        if tracing(qh, 0):
            fprintf(qh, 37, ferr(qh).address, cformat("qh_test_centrum_merge: concave f%d to f%d, dist %4.4g and reverse dist %4.4g, angle %4.4g during p%d\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)), Float64(dist), Float64(dist2), Float64(angle), Int32(qh[].furthest_id))
    else:
        var mergedist = fmin_(fabs_(dist), fabs_(dist2))
        zinc_(qh, Zcoplanarcentrum)
        appendmergeset(qh, facet, neighbor, MRGcoplanar, mergedist, angle)
        if tracing(qh, 2):
            fprintf(qh, 2097, ferr(qh).address, cformat("qh_test_centrum_merge: coplanar f%d to f%d dist %4.4g, reverse dist %4.4g angle %4.4g\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)), Float64(dist), Float64(dist2), Float64(angle))
    return True


def test_degen_neighbors(qh: Ref[QhT], facet: Ref[Facet]) raises QhullFailure:
    """qh_test_degen_neighbors: appends MRGdegen merges for the neighbors of facet with too few neighbors."""
    if tracing(qh, 4):
        fprintf(qh, 4073, ferr(qh).address, cformat("qh_test_degen_neighbors: test for degenerate neighbors of f%d\n"), Int32(facet_id(facet)))
    for neighbor in facet[].neighbors:
        if neighbor[].has(Facet.VISIBLE):
            fprintf(qh, 6359, ferr(qh).address, cformat("qhull internal error (qh_test_degen_neighbors): facet f%d has deleted neighbor f%d (qh.visible_list)\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            errexit2(qh, qh_ERRqhull, facet, neighbor)
        if neighbor[].has(Facet.DEGENERATE) or neighbor[].has(Facet.REDUNDANT) or neighbor[].has(Facet.DUPRIDGE):
            continue
        var size = set_size(qh, neighbor[].neighbors)
        if size < hull_dim(qh):
            appendmergeset(qh, neighbor, neighbor, MRGdegen, 0.0, 1.0)
            if tracing(qh, 2):
                fprintf(qh, 2019, ferr(qh).address, cformat("qh_test_degen_neighbors: f%d is degenerate with %d neighbors.  Neighbor of f%d.\n"), Int32(facet_id(neighbor)), Int32(size), Int32(facet_id(facet)))


def test_nonsimplicial_merge(qh: Ref[QhT], facet: Ref[Facet], neighbor: Ref[Facet], angle_in: Float64, okangle: Bool) raises QhullFailure -> Bool:
    """qh_test_nonsimplicial_merge: appends a merge if non-simplicial facet and neighbor are concave, coplanar or twisted."""
    var angle = angle_in
    var dist: Float64
    var dist2: Float64
    var mindist = Float64(0.0)
    var maxdist = Float64(0.0)
    var mindist2 = Float64(0.0)
    var maxdist2 = Float64(0.0)
    var isconcave = False
    var iscoplanar = False
    var maybeconvex = False
    var isredundant = False
    var maxvertex: Ref[Vertex] = None
    var maxvertex2: Ref[Vertex] = None
    var maxoutside = fmax_(neighbor[].maxoutside, qh[].ONEmerge + qh[].DISTround)
    maxoutside = fmax_(maxoutside, facet[].maxoutside)
    var clearlyconcave = RATIOconcavehorizon * maxoutside
    var minvertex = fmax_(-qh[].min_vertex, qh[].MAXcoplanar)
    var clearlyconvex = RATIOconvexmerge * minvertex
    var coplanarcentrum: Float64
    if Bool(qh[].MERGEexact) and not qh[].POSTmerging and (
            Int(facet[].nummerge()) > MAXcoplanarcentrum
            or Int(neighbor[].nummerge()) > MAXcoplanarcentrum):
        coplanarcentrum = maxoutside
    else:
        coplanarcentrum = qh[].centrum_radius
    if not facet[].center:
        facet[].center = getcentrum(qh, facet)
    zinc_(qh, Zcentrumtests)
    dist = distplane_value(qh, facet[].center, neighbor)
    if dist > coplanarcentrum:
        isconcave = True
    elif dist >= -qh[].centrum_radius:
        iscoplanar = True
    elif dist < -clearlyconvex:
        maybeconvex = True
    if not neighbor[].center:
        neighbor[].center = getcentrum(qh, neighbor)
    zinc_(qh, Zcentrumtests)
    dist2 = distplane_value(qh, neighbor[].center, facet)
    if dist2 > coplanarcentrum:
        isconcave = True
    elif dist2 >= -qh[].centrum_radius:
        iscoplanar = True
    elif dist2 < -clearlyconvex:
        if maybeconvex:
            return False
        maybeconvex = True
    if isconcave:
        if not okangle and Bool(qh[].ANGLEmerge):
            angle = getangle(qh, facet[].normal, neighbor[].normal)
            zinc_(qh, Zangletests)
        var mergedist = fmax_(dist, dist2)
        zinc_(qh, Zconcaveridge)
        appendmergeset(qh, facet, neighbor, MRGconcave, mergedist, angle)
        if tracing(qh, 0):
            fprintf(qh, 18, ferr(qh).address, cformat("qh_test_nonsimplicial_merge: concave centrum for f%d or f%d, dist %4.4g and reverse dist %4.4g, angle %4.4g during p%d\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)), Float64(dist), Float64(dist2), Float64(angle), Int32(qh[].furthest_id))
        return True
    if maybeconvex:
        if dist < -clearlyconvex:
            maxdist = dist
            mindist = dist
            maxvertex2 = furthestvertex(qh, neighbor, facet, maxdist2, mindist2)
            if not maxvertex2:
                appendmergeset(qh, neighbor, facet, MRGredundant, maxdist2, ANGLEnone)
                isredundant = True
        else:
            maxdist2 = dist2
            mindist2 = dist2
            maxvertex = furthestvertex(qh, facet, neighbor, maxdist, mindist)
            if not maxvertex:
                appendmergeset(qh, facet, neighbor, MRGredundant, maxdist, ANGLEnone)
                isredundant = True
    else:
        maxvertex = furthestvertex(qh, facet, neighbor, maxdist, mindist)
        if maxvertex:
            maxvertex2 = furthestvertex(qh, neighbor, facet, maxdist2, mindist2)
            if not maxvertex2:
                appendmergeset(qh, neighbor, facet, MRGredundant, maxdist2, ANGLEnone)
                isredundant = True
            elif mindist < -clearlyconvex or mindist2 < -clearlyconvex:
                maybeconvex = True
        else:
            appendmergeset(qh, facet, neighbor, MRGredundant, maxdist, ANGLEnone)
            isredundant = True
    if isredundant:
        zinc_(qh, Zredundantmerge)
        return True
    if maxdist > clearlyconcave or maxdist2 > clearlyconcave:
        isconcave = True
    elif maybeconvex:
        if maxdist > maxoutside or maxdist2 > maxoutside:
            isconcave = True
    if not isconcave and Bool(qh[].MERGEexact) and not qh[].POSTmerging:
        return False
    var maxcoplanar = qh[].MAXcoplanar
    if isconcave and not iscoplanar:
        if maxdist < maxoutside and (-maxcoplanar != 0.0 or (maxdist2 < maxoutside and mindist2 >= -maxcoplanar)):
            iscoplanar = True
    elif not iscoplanar:
        if mindist >= -maxcoplanar or mindist2 >= -maxcoplanar:
            iscoplanar = True
    if not isconcave and not iscoplanar:
        return False
    if not okangle and Bool(qh[].ANGLEmerge):
        angle = getangle(qh, facet[].normal, neighbor[].normal)
        zinc_(qh, Zangletests)
    if isconcave and maybeconvex:
        zinc_(qh, Ztwistedridge)
        if maxdist > maxdist2:
            appendmergeset(qh, facet, neighbor, MRGtwisted, maxdist, angle)
        else:
            appendmergeset(qh, neighbor, facet, MRGtwisted, maxdist2, angle)
        if tracing(qh, 0):
            fprintf(qh, 27, ferr(qh).address, cformat("qh_test_nonsimplicial_merge: twisted concave f%d v%d to f%d v%d, dist %4.4g and reverse dist %4.4g, angle %4.4g during p%d\n"), Int32(facet_id(facet)), Int32(vgetid_(maxvertex)), Int32(facet_id(neighbor)), Int32(vgetid_(maxvertex2)), Float64(maxdist), Float64(maxdist2), Float64(angle), Int32(qh[].furthest_id))
    elif isconcave and iscoplanar:
        zinc_(qh, Zconcavecoplanarridge)
        if maxdist > maxdist2:
            appendmergeset(qh, facet, neighbor, MRGconcavecoplanar, maxdist, angle)
        else:
            appendmergeset(qh, neighbor, facet, MRGconcavecoplanar, maxdist2, angle)
        if tracing(qh, 0):
            fprintf(qh, 28, ferr(qh).address, cformat("qh_test_nonsimplicial_merge: concave coplanar f%d v%d to f%d v%d, dist %4.4g and reverse dist %4.4g, angle %4.4g during p%d\n"), Int32(facet_id(facet)), Int32(vgetid_(maxvertex)), Int32(facet_id(neighbor)), Int32(vgetid_(maxvertex2)), Float64(maxdist), Float64(maxdist2), Float64(angle), Int32(qh[].furthest_id))
    elif isconcave:
        var mergedist = fmax_(maxdist, maxdist2)
        zinc_(qh, Zconcaveridge)
        appendmergeset(qh, facet, neighbor, MRGconcave, mergedist, angle)
        if tracing(qh, 0):
            fprintf(qh, 29, ferr(qh).address, cformat("qh_test_nonsimplicial_merge: concave f%d v%d to f%d v%d, dist %4.4g and reverse dist %4.4g, angle %4.4g during p%d\n"), Int32(facet_id(facet)), Int32(vgetid_(maxvertex)), Int32(facet_id(neighbor)), Int32(vgetid_(maxvertex2)), Float64(maxdist), Float64(maxdist2), Float64(angle), Int32(qh[].furthest_id))
    else:
        var mergedist = fmax_(fmax_(maxdist, maxdist2), fmax_(-mindist, -mindist2))
        zinc_(qh, Zcoplanarcentrum)
        appendmergeset(qh, facet, neighbor, MRGcoplanar, mergedist, angle)
        if tracing(qh, 2):
            fprintf(qh, 2099, ferr(qh).address, cformat("qh_test_nonsimplicial_merge: coplanar f%d v%d to f%d v%d, dist %4.4g and reverse dist %4.4g, angle %4.4g during p%d\n"), Int32(facet_id(facet)), Int32(vgetid_(maxvertex)), Int32(facet_id(neighbor)), Int32(vgetid_(maxvertex2)), Float64(maxdist), Float64(maxdist2), Float64(angle), Int32(qh[].furthest_id))
    return True


def test_redundant_neighbors(qh: Ref[QhT], facet: Ref[Facet]) raises QhullFailure:
    """qh_test_redundant_neighbors: appends MRGredundant merges for neighbors whose vertices are all in facet."""
    if tracing(qh, 4):
        fprintf(qh, 4022, ferr(qh).address, cformat("qh_test_redundant_neighbors: test neighbors of f%d vertex_visit %d\n"), Int32(facet_id(facet)), Int32(qh[].vertex_visit + 1))
    var size = set_size(qh, facet[].neighbors)
    if size < hull_dim(qh):
        appendmergeset(qh, facet, facet, MRGdegen, 0.0, 1.0)
        if tracing(qh, 2):
            fprintf(qh, 2017, ferr(qh).address, cformat("qh_test_redundant_neighbors: f%d is degenerate with %d neighbors.\n"), Int32(facet_id(facet)), Int32(size))
    else:
        qh[].vertex_visit = qh[].vertex_visit + 1
        var vertex_visit = qh[].vertex_visit
        for vertex in facet[].vertices:
            vertex[].visitid = vertex_visit
        for neighbor in facet[].neighbors:
            if neighbor[].has(Facet.VISIBLE):
                fprintf(qh, 6360, ferr(qh).address, cformat("qhull internal error (qh_test_redundant_neighbors): facet f%d has deleted neighbor f%d (qh.visible_list)\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
                errexit2(qh, qh_ERRqhull, facet, neighbor)
            if neighbor[].has(Facet.DEGENERATE) or neighbor[].has(Facet.REDUNDANT) or neighbor[].has(Facet.DUPRIDGE):
                continue
            if facet[].has(Facet.FLIPPED) and not neighbor[].has(Facet.FLIPPED):
                continue
            var allin = True
            for vertex in neighbor[].vertices:
                if vertex[].visitid != vertex_visit:
                    allin = False
                    break
            if allin:
                appendmergeset(qh, neighbor, facet, MRGredundant, 0.0, 1.0)
                if tracing(qh, 2):
                    fprintf(qh, 2018, ferr(qh).address, cformat("qh_test_redundant_neighbors: f%d is contained in f%d.  merge\n"), Int32(facet_id(neighbor)), Int32(facet_id(facet)))


def test_vneighbors(qh: Ref[QhT]) raises QhullFailure -> Bool:
    """qh_test_vneighbors: tests the vertex neighbors of new facets for convexity; True if merges were appended."""
    var nummerges: Int32 = 0
    if tracing(qh, 1):
        fprintf(qh, 1015, ferr(qh).address, cformat("qh_test_vneighbors: testing vertex neighbors for convexity\n"))
    if not qh[].VERTEXneighbors:
        vertexneighbors(qh)
    var newfacet = qh[].newfacet_list
    while newfacet and newfacet[].next:
        newfacet[].put(Facet.SEEN, False)
        newfacet = newfacet[].next
    newfacet = qh[].newfacet_list
    while newfacet and newfacet[].next:
        newfacet[].put(Facet.SEEN, True)
        newfacet[].visitid = qh[].visit_id
        qh[].visit_id = qh[].visit_id + 1
        for _ in newfacet[].neighbors:
            newfacet[].visitid = qh[].visit_id  # as in C: sets newfacet, not neighbor
        for vertex in newfacet[].vertices:
            for neighbor in vertex[].neighbors:
                if neighbor[].has(Facet.SEEN) or neighbor[].visitid == qh[].visit_id:
                    continue
                if test_appendmerge(qh, newfacet, neighbor, False):
                    nummerges += 1
        newfacet = newfacet[].next
    zadd_(qh, Ztestvneighbor, nummerges)
    if tracing(qh, 1):
        fprintf(qh, 1016, ferr(qh).address, cformat("qh_test_vneighbors: found %d non-convex, vertex neighbors\n"), Int32(nummerges))
    return nummerges > 0


def tracemerge(qh: Ref[QhT], facet1: Ref[Facet], facet2: Ref[Facet], mergetype: Int32) raises QhullFailure:
    """qh_tracemerge: traces and checks the result of merging facet1 into facet2."""
    var waserror = CBool(False)
    var mergename = mergetype_name(mergetype)
    if qh[].IStracing >= 4:
        errprint(qh, cstr("MERGED"), facet2, None, None, None)
    var tracefacet = qh[].tracefacet
    var tracevertex = qh[].tracevertex
    if facet2 == tracefacet or (tracevertex and tracevertex[].has(Vertex.NEWFACET)):
        fprintf(qh, 8085, ferr(qh).address, cformat("qh_tracemerge: trace facet and vertex after merge of f%d into f%d type %d (%s), furthest p%d\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype), mergename.address, Int32(qh[].furthest_id))
        if facet2 != tracefacet:
            var f2: Ref[Facet] = None
            if tracevertex and tracevertex[].neighbors:
                f2 = tracevertex[].neighbors[0]
            errprint(qh, cstr("TRACE"), tracefacet, f2, None, tracevertex)
    if tracevertex:
        if tracevertex[].has(Vertex.DELETED):
            fprintf(qh, 8086, ferr(qh).address, cformat("qh_tracemerge: trace vertex deleted at furthest p%d\n"), Int32(qh[].furthest_id))
        else:
            checkvertex(qh, tracevertex, UInt32(ALL) != 0, waserror)
    if tracefacet and tracefacet[].normal and not tracefacet[].has(Facet.VISIBLE):
        checkfacet(qh, tracefacet, True, waserror)
    if Bool(qh[].CHECKfrequently) or qh[].IStracing >= 4:
        if qh[].IStracing >= 4 and qh[].num_facets < 500:
            printlists(qh)
        checkfacet(qh, facet2, True, waserror)
    if Bool(waserror):
        errexit(qh, qh_ERRqhull)


def tracemerging(qh: Ref[QhT]) raises QhullFailure:
    """qh_tracemerging: prints the merge progress (time, CPU seconds, merged facets)."""
    qh[].mergereport = zval_(qh, Ztotmerge)
    var tp = local_tm()
    var cpu = Float64(cpu_clock())
    cpu /= SECticks
    var total = zval_(qh, Ztotmerge) - zval_(qh, Zcyclehorizon) + zval_(qh, Zcyclefacettot)
    fprintf(qh, 8087, ferr(qh).address, cformat("\nAt %d:%d:%d & %2.5g CPU secs, qhull has merged %d facets with max_outside %2.2g, min_vertex %2.2g.\n  The hull contains %d facets and %d vertices.\n"), Int32(tp[2]), Int32(tp[1]), Int32(tp[0]), Float64(cpu), Int32(total), Float64(qh[].max_outside), Float64(qh[].min_vertex), Int32(qh[].num_facets - qh[].num_visible), Int32(qh[].num_vertices - set_size(qh, qh[].del_vertices)))


def updatetested(qh: Ref[QhT], facet1: Ref[Facet], facet2: Ref[Facet]) raises QhullFailure:
    """qh_updatetested: clears the tested flags after merging facet1 into facet2; drops facet2.center if stale."""
    facet2[].put(Facet.TESTED, False)
    for ridge in facet1[].ridges:
        ridge[].put(Ridge.TESTED, False)
    if not facet2[].center:
        return
    var size = set_size(qh, facet2[].vertices)
    if not facet2[].has(Facet.KEEPCENTRUM):
        if size > hull_dim(qh) + MAXnewcentrum:
            facet2[].put(Facet.KEEPCENTRUM, True)
            zinc_(qh, Zwidevertices)
    elif size <= hull_dim(qh) + MAXnewcentrum:
        if size == hull_dim(qh) or Bool(qh[].POSTmerging):
            facet2[].put(Facet.KEEPCENTRUM, False)
    if not facet2[].has(Facet.KEEPCENTRUM):
        mem_free(qh, facet2[].center, qh[].normal_size)
        facet2[].center = None
        for ridge in facet2[].ridges:
            ridge[].put(Ridge.TESTED, False)


def vertexridges(qh: Ref[QhT], vertex: Ref[Vertex], allneighbors: Bool) raises QhullFailure -> Set[Ridge]:
    """qh_vertexridges: temporary set of the ridges containing vertex."""
    var ridges = set_temp[Ridge](qh, qh[].TEMPsize)
    qh[].visit_id = qh[].visit_id + 2
    var visit = qh[].visit_id
    for neighbor in vertex[].neighbors:
        neighbor[].visitid = visit
    var np = vertex[].neighbors.first()
    while np and np[]:
        var neighbor = np[]
        np += 1
        if np[] or allneighbors:
            vertexridges_facet(qh, vertex, neighbor, ridges)
    if Bool(qh[].PRINTstatistics) or qh[].IStracing != 0:
        var size = set_size(qh, ridges)
        zinc_(qh, Zvertexridge)
        zadd_(qh, Zvertexridgetot, size)
        zmax_(qh, Zvertexridgemax, size)
        if tracing(qh, 3):
            fprintf(qh, 3011, ferr(qh).address, cformat("qh_vertexridges: found %d ridges for v%d\n"), Int32(size), Int32(vertex_id(vertex)))
    return ridges


def vertexridges_facet(qh: Ref[QhT], vertex: Ref[Vertex], facet: Ref[Facet], mut ridges: Set[Ridge]) raises QhullFailure:
    """qh_vertexridges_facet: appends the ridges of facet with vertex and a visited neighbor."""
    var last_i = hull_dim(qh) - 2
    var visit = qh[].visit_id
    for ridge in facet[].ridges:
        var neighbor = otherfacet_(ridge, facet)
        if neighbor[].visitid == visit:
            var rverts = ridge[].vertices
            if rverts[0] == vertex:
                set_append(qh, ridges, ridge)
            elif last_i > 2:
                var second = rverts.first()[1]
                var last = rverts[Int(last_i)]
                if vertex_id(second) >= vertex_id(vertex) and vertex_id(last) <= vertex_id(vertex):
                    if second == vertex or last == vertex:
                        set_append(qh, ridges, ridge)
                    elif set_in(rverts, vertex):
                        set_append(qh, ridges, ridge)
            elif rverts[Int(last_i)] == vertex or (
                    last_i > 1 and rverts.first()[1] == vertex):
                set_append(qh, ridges, ridge)
    facet[].visitid = visit - 1


def willdelete(qh: Ref[QhT], facet: Ref[Facet], replace: Ref[Facet]) raises QhullFailure:
    """qh_willdelete: moves facet to qh.visible_list with its replacement; clears f.neighbors and f.ridges."""
    if tracing(qh, 4):
        fprintf(qh, 4081, ferr(qh).address, cformat("qh_willdelete: move f%d to visible list, set its replacement as f%d, and clear f.neighbors and f.ridges\n"), Int32(facet_id(facet)), Int32(getid_(replace)))
    if not qh[].visible_list and qh[].newfacet_list:
        fprintf(qh, 6378, ferr(qh).address, cformat("qhull internal error (qh_willdelete): expecting qh.visible_list at before qh.newfacet_list f%d.   Got NULL\n"), Int32(facet_id(qh[].newfacet_list)))
        errexit2(qh, qh_ERRqhull, None, None)
    removefacet(qh, facet)
    prependfacet(qh, facet, qh[].visible_list)
    qh[].num_visible = qh[].num_visible + 1
    facet[].put(Facet.VISIBLE, True)
    facet[].f = replace
    if facet[].ridges:
        facet[].ridges[0] = None
    if facet[].neighbors:
        facet[].neighbors[0] = None
