# Mojo port: henlamp.
# Copyright (c) 1993-2020 C.B. Barber.
# SPDX-License-Identifier: LicenseRef-Qhull
"""Facet and vertex merging, ridge repair and convexity tests (merge_r.c).

Set iteration preserves the reference deletion and comparison order.
"""
from cstdio import cptr, cformat
from qhull_errors import QhullFailure
from std.collections import Array
from raw import load, store
from qhull import cstr, errexit, f64, fprintf, i32, ptr, set_f64, set_i32, set_ptr, set_u32, u32, \
    flag, set_flag, bits, set_bits, out_ptr, out_at, out_addr, RealOut, IntOut, BoolOut, SetOut, QHMEM_ISTRACING
from qhull_layout import *
from qhull_libqhull import SECticks, buildtracing, cpu_clock, errexit2, local_tm, partitioncoplanar, partitionvisible, \
    printsummary
from qhull_geom2 import furthestvertex, hull_dim, outerinner, pointdist, vertex_bestdist, vertex_bestdist2
from qhull_geom import distplane_value, fabs_, facet_id, ferr, first_, fmax_, getangle, getcentrum, getdistance, getid_, \
    is_true, next_visit_id, pointid, vertexneighbors
from qhull_mem import mem_alloc_quick, mem_free, mem_free_quick
from qhull_poly import ALL, NOT_ALL, AS_VORONOI, appendfacet, appendvertex, bool_u32, deletevisible, delridge, gethash, \
    getreplacement, newfacet, newridge, otherfacet_, removefacet, removevertex, tracing, update_vertexneighbors, \
    vertex_id, vgetid_
from qhull_poly2 import ALGORITHMfault, WIDEmaxoutside, addfacetvertex, checkconvex, checkfacet, checkpolygon, \
    checkvertex, fmin_, infiniteloop, newhashtable, newvertex, prependfacet, printlists, qh_RESETvisible, \
    replacefacetvertex, resetlists, ridge_id, vertexintersect, vertexintersect_new
from qhull_set import elem_addr, set_addnth, set_append, set_compact, set_copy, set_del, set_dellast, set_delnth, \
    set_delnthsorted, set_delsorted, set_equal, set_equal_except, set_free, set_in, set_index, set_last, \
    set_new_delnthsorted, set_replace, set_size, set_temp, set_tempfree, set_temppop, set_temppush, set_truncate, \
    set_unique
from qhull_stat import printallstatistics, wadd_, wmax_, zadd_, zinc_, zmax_, zval_
from qhull_sort import sort_set
from qhull_user import errprint
from qhull_io import printridge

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
def qh_field(obj: UInt64, offset: Int) -> SetOut:
    """The address of a set or list field (setT **) of the struct at obj."""
    return out_at[UInt64](obj + UInt64(offset))


@inline(.always)
def rgetid_(ridge: UInt64) -> Int64:
    """getid_ for a ridge: its id, or -1 for NULL."""
    return Int64(u32(ridge, RIDGE_id)) if ridge else -1


@inline(.always)
def set_empty_(set: UInt64) -> Bool:
    """SETempty_(set): NULL or no elements."""
    return not set or load[UInt64](first_(set)) == 0


@inline(.always)
def visible_(facet: UInt64) -> Bool:
    return flag(facet, FACET_visible_BIT)


@inline(.always)
def redundant_(facet: UInt64) -> Bool:
    return flag(facet, FACET_redundant_BIT)


@inline(.always)
def next_vertex_visit(qh: UInt64) -> UInt32:
    """++qh.vertex_visit."""
    var visit = u32(qh, QH_vertex_visit) + 1
    set_u32(qh, QH_vertex_visit, visit)
    return visit
def premerge(qh: UInt64, apexpointid: Int32, maxcentrum: Float64, maxangle: Float64) raises QhullFailure:
    """qh_premerge: pre-merges the non-convex facets of qh.newfacet_list for apexpointid."""
    var othermerge = Array[UInt32, 1](fill=0)
    if is_true(qh, QH_ZEROcentrum) and checkzero(qh, NOT_ALL):
        return
    if tracing(qh, 2):
        fprintf(qh, 2008, cptr(ferr(qh)), cformat("qh_premerge: premerge centrum %2.2g angle %4.4g for apex p%d newfacet_list f%d\n"), Float64(maxcentrum), Float64(maxangle), Int32(apexpointid), Int32(getid_(ptr(qh, QH_newfacet_list))))
    if tracing(qh, 4) and i32(qh, QH_num_facets) < 100:
        printlists(qh)
    set_f64(qh, QH_centrum_radius, maxcentrum)
    set_f64(qh, QH_cos_max, maxangle)
    if hull_dim(qh) >= 3:
        mark_dupridges(qh, ptr(qh, QH_newfacet_list), ALL)
        mergecycle_all(qh, ptr(qh, QH_newfacet_list), out_ptr(othermerge))
        forcedmerges(qh, out_ptr(othermerge))
    else:
        mergecycle_all(qh, ptr(qh, QH_newfacet_list), out_ptr(othermerge))
    flippedmerges(qh, ptr(qh, QH_newfacet_list), out_ptr(othermerge))
    if not is_true(qh, QH_MERGEexact) or zval_(qh, Ztotmerge) != 0:
        zinc_(qh, Zpremergetot)
        set_u32(qh, QH_POSTmerging, 0)
        getmergeset_initial(qh, ptr(qh, QH_newfacet_list))
        all_merges(qh, othermerge[0], 0)


def postmerge(qh: UInt64, reason: UInt64, maxcentrum: Float64, maxangle: Float64, vneighbors: UInt32) raises QhullFailure:
    """qh_postmerge: post-merges the non-convex facets of qh.facet_list with maxcentrum and maxangle."""
    var othermerges = Array[UInt32, 1](fill=0)
    if i32(qh, QH_REPORTfreq) != 0 or i32(qh, QH_IStracing) != 0:
        buildtracing(qh, UInt64(0), UInt64(0))
        printsummary(qh, ferr(qh))
        if is_true(qh, QH_PRINTstatistics):
            printallstatistics(qh, ferr(qh), reason)
        fprintf(qh, 8062, cptr(ferr(qh)), cformat("\n%s with 'C%.2g' and 'A%.2g'\n"), cptr(reason), Float64(maxcentrum), Float64(maxangle))
    if tracing(qh, 2):
        fprintf(qh, 2009, cptr(ferr(qh)), cformat("qh_postmerge: postmerge.  test vneighbors? %d\n"), Int32(vneighbors))
    set_f64(qh, QH_centrum_radius, maxcentrum)
    set_f64(qh, QH_cos_max, maxangle)
    set_u32(qh, QH_POSTmerging, 1)
    if ptr(qh, QH_visible_list) != ptr(qh, QH_facet_list):
        set_u32(qh, QH_NEWfacets, 1)
        set_ptr(qh, QH_newfacet_list, ptr(qh, QH_facet_list))
        set_ptr(qh, QH_visible_list, ptr(qh, QH_newfacet_list))
        var newfacet = ptr(qh, QH_newfacet_list)
        while newfacet and ptr(newfacet, FACET_next):
            set_flag(newfacet, FACET_newfacet_BIT, True)
            if not flag(newfacet, FACET_simplicial_BIT):
                set_flag(newfacet, FACET_newmerge_BIT, True)
            zinc_(qh, Zpostfacets)
            newfacet = ptr(newfacet, FACET_next)
        set_ptr(qh, QH_newvertex_list, ptr(qh, QH_vertex_list))
        var vertex = ptr(qh, QH_vertex_list)
        while vertex and ptr(vertex, VERTEX_next):
            set_flag(vertex, VERTEX_newfacet_BIT, True)
            vertex = ptr(vertex, VERTEX_next)
        if is_true(qh, QH_VERTEXneighbors):
            if is_true(qh, QH_MERGEexact) and hull_dim(qh) <= DIMreduceBuild:
                _ = reducevertices(qh)
        if not is_true(qh, QH_PREmerge) and not is_true(qh, QH_MERGEexact):
            flippedmerges(qh, ptr(qh, QH_newfacet_list), out_ptr(othermerges))
    getmergeset_initial(qh, ptr(qh, QH_newfacet_list))
    all_merges(qh, 0, vneighbors)
    var newfacet = ptr(qh, QH_newfacet_list)
    while newfacet and ptr(newfacet, FACET_next):
        set_flag(newfacet, FACET_newmerge_BIT, False)
        newfacet = ptr(newfacet, FACET_next)


def all_merges(qh: UInt64, othermerge_in: UInt32, vneighbors: UInt32) raises QhullFailure:
    """qh_all_merges: merges all non-convex facets of qh.facet_mergeset and qh.degen_mergeset."""
    var othermerge = othermerge_in != 0
    var wasmerge: Bool
    var numcoplanar: Int32 = 0
    var numconcave: Int32 = 0
    var numconcavecoplanar: Int32 = 0
    var numdegenredun: Int32 = 0
    var numnewmerges: Int32 = 0
    var numtwisted: Int32 = 0
    if tracing(qh, 2):
        fprintf(qh, 2010, cptr(ferr(qh)), cformat("qh_all_merges: starting to merge %d facet and %d degenerate merges for new facets f%d, othermerge? %d\n"), Int32(set_size(qh, ptr(qh, QH_facet_mergeset))), Int32(set_size(qh, ptr(qh, QH_degen_mergeset))), Int32(getid_(ptr(qh, QH_newfacet_list))), Int32(bool_u32(othermerge)))
    while True:
        wasmerge = False
        while set_size(qh, ptr(qh, QH_facet_mergeset)) > 0 or set_size(qh, ptr(qh, QH_degen_mergeset)) > 0:
            if set_size(qh, ptr(qh, QH_degen_mergeset)) > 0:
                numdegenredun += merge_degenredundant(qh)
                wasmerge = True
            while True:
                var merge = set_dellast(ptr(qh, QH_facet_mergeset))
                if not merge:
                    break
                var facet1 = ptr(merge, MERGE_facet1)
                var facet2 = ptr(merge, MERGE_facet2)
                var vertex = ptr(merge, MERGE_vertex1)
                var mergetype = i32(merge, MERGE_mergetype)
                var angle = f64(merge, MERGE_angle)
                var distance = f64(merge, MERGE_distance)
                mem_free_quick(qh, merge, Int32(MERGE_SIZE))
                if flag(facet1, FACET_visible_BIT) or flag(facet2, FACET_visible_BIT):
                    if tracing(qh, 3):
                        fprintf(qh, 3045, cptr(ferr(qh)), cformat("qh_all_merges: drop merge of f%d (del? %d) into f%d (del? %d) mergetype %d, dist %4.4g, angle %4.4g.  One or both facets is deleted\n"), Int32(facet_id(facet1)), Int32(Int(visible_(facet1))), Int32(facet_id(facet2)), Int32(Int(visible_(facet2))), Int32(mergetype), Float64(distance), Float64(angle))
                    continue
                elif mergetype == MRGcoplanar or mergetype == MRGanglecoplanar:
                    if is_true(qh, QH_MERGEindependent):
                        if ((not flag(facet1, FACET_tested_BIT) and flag(facet1, FACET_newfacet_BIT))
                                or (not flag(facet2, FACET_tested_BIT) and flag(facet2, FACET_newfacet_BIT))):
                            if tracing(qh, 3):
                                fprintf(qh, 3064, cptr(ferr(qh)), cformat("qh_all_merges: drop merge of f%d (tested? %d) into f%d (tested? %d) mergetype %d, dist %2.2g, angle %4.4g.  Merge independent sets of coplanar merges\n"), Int32(facet_id(facet1)), Int32(Int(visible_(facet1))), Int32(facet_id(facet2)), Int32(Int(visible_(facet2))), Int32(mergetype), Float64(distance), Float64(angle))
                            continue
                if tracing(qh, 3):
                    fprintf(qh, 3047, cptr(ferr(qh)), cformat("qh_all_merges: merge f%d and f%d type %d dist %2.2g angle %4.4g\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype), Float64(distance), Float64(angle))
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
                    fprintf(qh, 6394, cptr(ferr(qh)), cformat("qhull internal error (qh_all_merges): expecting concave, coplanar, or twisted merge.  Got merge f%d f%d v%d mergetype %d\n"), Int32(getid_(facet1)), Int32(getid_(facet2)), Int32(vgetid_(vertex)), Int32(mergetype))
                    errexit2(qh, qh_ERRqhull, facet1, facet2)
            if (is_true(qh, QH_POSTmerging) and hull_dim(qh) <= DIMreduceBuild
                    and numnewmerges > MAXnewmerges):
                numnewmerges = 0
                othermerge = False
                wasmerge = False
                _ = reducevertices(qh)
            getmergeset(qh, ptr(qh, QH_newfacet_list))
        if is_true(qh, QH_VERTEXneighbors):
            var isreduce = False
            if is_true(qh, QH_POSTmerging) and hull_dim(qh) >= 4:
                isreduce = True
            elif is_true(qh, QH_POSTmerging) or not is_true(qh, QH_MERGEexact):
                if (wasmerge or othermerge) and hull_dim(qh) > 2 and hull_dim(qh) <= DIMreduceBuild:
                    isreduce = True
            if isreduce:
                othermerge = False
                wasmerge = False
                if reducevertices(qh):
                    getmergeset(qh, ptr(qh, QH_newfacet_list))
                    continue
        if vneighbors != 0 and test_vneighbors(qh):
            continue
        break
    if wasmerge or othermerge:
        if tracing(qh, 3):
            fprintf(qh, 3033, cptr(ferr(qh)), cformat("qh_all_merges: skip qh_reducevertices due to post-merging, no qh.VERTEXneighbors (%d), or hull_dim %d ==2 or >%d\n"), Int32(u32(qh, QH_VERTEXneighbors)), Int32(hull_dim(qh)), Int32(DIMreduceBuild))
        var newfacet = ptr(qh, QH_newfacet_list)
        while newfacet and ptr(newfacet, FACET_next):
            set_flag(newfacet, FACET_newmerge_BIT, False)
            newfacet = ptr(newfacet, FACET_next)
    if is_true(qh, QH_CHECKfrequently) and not is_true(qh, QH_MERGEexact):
        set_u32(qh, QH_old_randomdist, u32(qh, QH_RANDOMdist))
        set_u32(qh, QH_RANDOMdist, 0)
        checkconvex(qh, ptr(qh, QH_newfacet_list), ALGORITHMfault)
        set_u32(qh, QH_RANDOMdist, u32(qh, QH_old_randomdist))
    if tracing(qh, 1):
        fprintf(qh, 1009, cptr(ferr(qh)), cformat("qh_all_merges: merged %d coplanar %d concave %d concavecoplanar %d twisted facets and %d degen or redundant facets.\n"), Int32(numcoplanar), Int32(numconcave), Int32(numconcavecoplanar), Int32(numtwisted), Int32(numdegenredun))
    if tracing(qh, 4) and i32(qh, QH_num_facets) < 500:
        printlists(qh)


def all_vertexmerges(qh: UInt64, apexpointid: Int32, facet: UInt64, retryfacet: SetOut) raises QhullFailure:
    """qh_all_vertexmerges: merges all pinched vertices of qh.vertex_mergeset; updates *retryfacet."""
    var numpoints = Array[Int32, 1](fill=0)
    var retryp = out_addr(retryfacet)
    if retryp:
        store[UInt64](retryp, facet)
    while set_size(qh, ptr(qh, QH_vertex_mergeset)) > 0:
        if tracing(qh, 1):
            fprintf(qh, 1057, cptr(ferr(qh)), cformat("qh_all_vertexmerges: starting to merge %d vertex merges for apex p%d facet f%d\n"), Int32(set_size(qh, ptr(qh, QH_vertex_mergeset))), Int32(apexpointid), Int32(getid_(facet)))
        if tracing(qh, 4) and i32(qh, QH_num_facets) < 1000:
            printlists(qh)
        merge_pinchedvertices(qh, apexpointid)
        update_vertexneighbors(qh)
        getmergeset(qh, ptr(qh, QH_newfacet_list))
        all_merges(qh, 1, 0)
        if is_true(qh, QH_CHECKfrequently):
            checkpolygon(qh, ptr(qh, QH_facet_list))
        partitionvisible(qh, NOT_ALL, out_ptr(numpoints))
        if retryp:
            store[UInt64](retryp, getreplacement(qh, load[UInt64](retryp)))
        deletevisible(qh)
        resetlists(qh, 0, qh_RESETvisible)
        if tracing(qh, 4) and i32(qh, QH_num_facets) < 1000:
            printlists(qh)
            checkpolygon(qh, ptr(qh, QH_facet_list))


def appendmergeset(qh: UInt64, facet: UInt64, neighbor: UInt64, mergetype: Int32, dist: Float64, angle: Float64) raises QhullFailure:
    """qh_appendmergeset: appends a merge of facet into neighbor to qh.facet_mergeset or qh.degen_mergeset."""
    if (flag(facet, FACET_redundant_BIT) and mergetype != MRGmirror) or flag(neighbor, FACET_redundant_BIT):
        if tracing(qh, 3):
            fprintf(qh, 3051, cptr(ferr(qh)), cformat("qh_appendmergeset: f%d is already redundant (%d) or f%d is already redundant (%d).  Ignore merge f%d and f%d type %d\n"), Int32(facet_id(facet)), Int32(Int(redundant_(facet))), Int32(facet_id(neighbor)), Int32(Int(redundant_(neighbor))), Int32(facet_id(facet)), Int32(facet_id(neighbor)), Int32(mergetype))
        return
    if flag(facet, FACET_degenerate_BIT) and mergetype == MRGdegen:
        if tracing(qh, 3):
            fprintf(qh, 3077, cptr(ferr(qh)), cformat("qh_appendmergeset: f%d is already degenerate.  Ignore merge f%d type %d (MRGdegen)\n"), Int32(facet_id(facet)), Int32(facet_id(facet)), Int32(mergetype))
        return
    if not ptr(qh, QH_facet_mergeset) or not ptr(qh, QH_degen_mergeset):
        fprintf(qh, 6403, cptr(ferr(qh)), cformat("qhull internal error (qh_appendmergeset): expecting temp set defined for qh.facet_mergeset (%p) and qh.degen_mergeset (%p).  Got NULL\n"), cptr(ptr(qh, QH_facet_mergeset)), cptr(ptr(qh, QH_degen_mergeset)))
        errexit(qh, qh_ERRqhull)
    if flag(neighbor, FACET_flipped_BIT) and not flag(facet, FACET_flipped_BIT):
        if mergetype != MRGdupridge:
            fprintf(qh, 6355, cptr(ferr(qh)), cformat("qhull internal error (qh_appendmergeset): except for MRGdupridge, cannot merge a non-flipped facet f%d into flipped f%d, mergetype %d, dist %4.4g\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)), Int32(mergetype), Float64(dist))
            errexit(qh, qh_ERRqhull)
        elif tracing(qh, 2):
            fprintf(qh, 2106, cptr(ferr(qh)), cformat("qh_appendmergeset: dupridge will merge a non-flipped facet f%d into flipped f%d, dist %4.4g\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)), Float64(dist))
    var merge = mem_alloc_quick(qh, Int32(MERGE_SIZE))
    set_f64(merge, MERGE_angle, angle)
    set_f64(merge, MERGE_distance, dist)
    set_ptr(merge, MERGE_facet1, facet)
    set_ptr(merge, MERGE_facet2, neighbor)
    set_ptr(merge, MERGE_vertex1, 0)
    set_ptr(merge, MERGE_vertex2, 0)
    set_ptr(merge, MERGE_ridge1, 0)
    set_ptr(merge, MERGE_ridge2, 0)
    set_i32(merge, MERGE_mergetype, mergetype)
    var mergename = mergetype_name(mergetype)
    if mergetype < MRGdegen:
        set_append(qh, qh_field(qh, QH_facet_mergeset), merge)
    elif mergetype == MRGdegen:
        set_flag(facet, FACET_degenerate_BIT, True)
        var lastmerge = set_last(ptr(qh, QH_degen_mergeset))
        if not lastmerge or i32(lastmerge, MERGE_mergetype) == MRGdegen:
            set_append(qh, qh_field(qh, QH_degen_mergeset), merge)
        else:
            set_addnth(qh, qh_field(qh, QH_degen_mergeset), 0, merge)
    elif mergetype == MRGredundant:
        set_flag(facet, FACET_redundant_BIT, True)
        set_append(qh, qh_field(qh, QH_degen_mergeset), merge)
    else:
        if flag(facet, FACET_redundant_BIT) or flag(neighbor, FACET_redundant_BIT):
            fprintf(qh, 6092, cptr(ferr(qh)), cformat("qhull internal error (qh_appendmergeset): facet f%d or f%d is already a mirrored facet (i.e., 'redundant')\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            errexit2(qh, qh_ERRqhull, facet, neighbor)
        if set_equal(ptr(facet, FACET_vertices), ptr(neighbor, FACET_vertices)) == 0:
            fprintf(qh, 6093, cptr(ferr(qh)), cformat("qhull internal error (qh_appendmergeset): mirrored facets f%d and f%d do not have the same vertices\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            errexit2(qh, qh_ERRqhull, facet, neighbor)
        set_flag(facet, FACET_redundant_BIT, True)
        set_flag(neighbor, FACET_redundant_BIT, True)
        set_append(qh, qh_field(qh, QH_degen_mergeset), merge)
    if i32(merge, MERGE_mergetype) >= MRGdegen:
        if tracing(qh, 3):
            fprintf(qh, 3044, cptr(ferr(qh)), cformat("qh_appendmergeset: append merge f%d and f%d type %d (%s) to qh.degen_mergeset (size %d)\n"), Int32(facet_id(ptr(merge, MERGE_facet1))), Int32(facet_id(ptr(merge, MERGE_facet2))), Int32(i32(merge, MERGE_mergetype)), cptr(mergename), Int32(set_size(qh, ptr(qh, QH_degen_mergeset))))
    elif tracing(qh, 3):
        fprintf(qh, 3027, cptr(ferr(qh)), cformat("qh_appendmergeset: append merge f%d and f%d type %d (%s) dist %2.2g angle %4.4g to qh.facet_mergeset (size %d)\n"), Int32(facet_id(ptr(merge, MERGE_facet1))), Int32(facet_id(ptr(merge, MERGE_facet2))), Int32(i32(merge, MERGE_mergetype)), cptr(mergename), Float64(f64(merge, MERGE_distance)), Float64(f64(merge, MERGE_angle)), Int32(set_size(qh, ptr(qh, QH_facet_mergeset))))


def appendvertexmerge(qh: UInt64, vertex: UInt64, destination: UInt64, mergetype: Int32, distance: Float64,
                      ridge1: UInt64, ridge2: UInt64) raises QhullFailure:
    """qh_appendvertexmerge: appends a merge of vertex into destination to qh.vertex_mergeset."""
    if not ptr(qh, QH_vertex_mergeset):
        fprintf(qh, 6387, cptr(ferr(qh)), cformat("qhull internal error (qh_appendvertexmerge): expecting temp set defined for qh.vertex_mergeset.  Got NULL\n"))
        errexit(qh, qh_ERRqhull)
    var merge = mem_alloc_quick(qh, Int32(MERGE_SIZE))
    set_f64(merge, MERGE_angle, ANGLEnone)
    set_f64(merge, MERGE_distance, distance)
    set_ptr(merge, MERGE_facet1, 0)
    set_ptr(merge, MERGE_facet2, 0)
    set_ptr(merge, MERGE_vertex1, vertex)
    set_ptr(merge, MERGE_vertex2, destination)
    set_ptr(merge, MERGE_ridge1, ridge1)
    set_ptr(merge, MERGE_ridge2, ridge2)
    set_i32(merge, MERGE_mergetype, mergetype)
    var mergename = mergetype_name(mergetype)
    if mergetype == MRGvertices:
        if not ridge1 or not ridge2 or ridge1 == ridge2:
            fprintf(qh, 6106, cptr(ferr(qh)), cformat("qhull internal error (qh_appendvertexmerge): expecting two distinct ridges for MRGvertices.  Got r%d r%d\n"), Int32(rgetid_(ridge1)), Int32(rgetid_(ridge2)))
            errexit(qh, qh_ERRqhull, 0, ridge1)
    set_append(qh, qh_field(qh, QH_vertex_mergeset), merge)
    if tracing(qh, 3):
        fprintf(qh, 3034, cptr(ferr(qh)), cformat("qh_appendvertexmerge: append merge v%d into v%d r%d r%d dist %2.2g type %d (%s)\n"), Int32(vertex_id(vertex)), Int32(vertex_id(destination)), Int32(rgetid_(ridge1)), Int32(rgetid_(ridge2)), Float64(distance), Int32(i32(merge, MERGE_mergetype)), cptr(mergename))


def basevertices(qh: UInt64, samecycle: UInt64) raises QhullFailure -> UInt64:
    """qh_basevertices: the vertices of the facets of samecycle except the apex (a temp set)."""
    var vertices = Array[UInt64, 1](fill=set_temp(qh, i32(qh, QH_TEMPsize)))
    var apex = load[UInt64](first_(ptr(samecycle, FACET_vertices)))
    set_u32(apex, VERTEX_visitid, next_vertex_visit(qh))
    var same = ptr(samecycle, FACET_f)
    while same:
        if not flag(same, FACET_mergeridge_BIT):
            var vp = first_(ptr(same, FACET_vertices))
            while vp and load[UInt64](vp):
                var vertex = load[UInt64](vp)
                vp += 8
                if u32(vertex, VERTEX_visitid) != u32(qh, QH_vertex_visit):
                    set_append(qh, out_ptr(vertices), vertex)
                    set_u32(vertex, VERTEX_visitid, u32(qh, QH_vertex_visit))
                    set_flag(vertex, VERTEX_seen_BIT, False)
        same = 0 if same == samecycle else ptr(same, FACET_f)
    if tracing(qh, 4):
        fprintf(qh, 4019, cptr(ferr(qh)), cformat("qh_basevertices: found %d vertices\n"), Int32(set_size(qh, vertices[0])))
    return vertices[0]


def check_dupridge(qh: UInt64, facet1: UInt64, dist1: Float64, facet2: UInt64, dist2: Float64) raises QhullFailure:
    """qh_check_dupridge: reports a wide merge due to a dupridge between facet1 and facet2."""
    var innerplane = Array[Float64, 1](fill=0)
    var outerplane = Array[Float64, 1](fill=0)
    var minvertex = REALmax
    var mergedist = fmin_(dist1, dist2)
    outerinner(qh, UInt64(0), out_ptr(outerplane), out_ptr(innerplane))
    var vp = first_(ptr(facet1, FACET_vertices))
    while vp and load[UInt64](vp):
        var vertex = load[UInt64](vp)
        vp += 8
        var vap = first_(ptr(facet1, FACET_vertices))
        while vap and load[UInt64](vap):
            var vertexA = load[UInt64](vap)
            vap += 8
            if vertex > vertexA:
                var dist = pointdist(ptr(vertex, VERTEX_point), ptr(vertexA, VERTEX_point), hull_dim(qh))
                minvertex = fmin_(minvertex, dist)
    var prevdist = fmax_(outerplane[0], innerplane[0])
    prevdist = fmax_(prevdist, f64(qh, QH_ONEmerge) + f64(qh, QH_DISTround))
    prevdist = fmax_(prevdist, f64(qh, QH_MINoutside) + f64(qh, QH_DISTround))
    var ratio = mergedist / prevdist
    var vertexratio = minvertex / prevdist
    if tracing(qh, 0):
        fprintf(qh, 16, cptr(ferr(qh)), cformat("qh_check_dupridge: dupridge between f%d and f%d (vertex dist %2.2g), dist %2.2g, reverse dist %2.2g, ratio %2.2g while processing p%d\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Float64(minvertex), Float64(dist1), Float64(dist2), Float64(ratio), Int32(i32(qh, QH_furthest_id)))
    if ratio > WIDEduplicate:
        fprintf(qh, 6271, cptr(ferr(qh)), cformat("qhull topology error (qh_check_dupridge): wide merge (%.1fx wider) due to dupridge between f%d and f%d (vertex dist %2.2g), merge dist %2.2g, while processing p%d\n- Allow error with option 'Q12'\n"), Float64(ratio), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Float64(minvertex), Float64(mergedist), Int32(i32(qh, QH_furthest_id)))
        if vertexratio < WIDEpinched:
            fprintf(qh, 8145, cptr(ferr(qh)), cformat("- Experimental option merge-pinched-vertices ('Q14') may avoid this error.  It merges nearly adjacent vertices.\n"))
        if is_true(qh, QH_DELAUNAY):
            fprintf(qh, 8145, cptr(ferr(qh)), cformat("- A bounding box for the input sites may alleviate this error.\n"))
        if not is_true(qh, QH_ALLOWwide):
            errexit2(qh, qh_ERRwide, facet1, facet2)


def checkconnect(qh: UInt64) raises QhullFailure:
    """qh_checkconnect: checks that the new facets are connected (moves them to the end of qh.facet_list)."""
    var errfacet = UInt64(0)
    var facet = ptr(qh, QH_newfacet_list)
    removefacet(qh, facet)
    appendfacet(qh, facet)
    set_u32(facet, FACET_visitid, next_visit_id(qh))
    while facet and ptr(facet, FACET_next):
        var np = first_(ptr(facet, FACET_neighbors))
        while np and load[UInt64](np):
            var neighbor = load[UInt64](np)
            np += 8
            if u32(neighbor, FACET_visitid) != u32(qh, QH_visit_id):
                removefacet(qh, neighbor)
                appendfacet(qh, neighbor)
                set_u32(neighbor, FACET_visitid, u32(qh, QH_visit_id))
        facet = ptr(facet, FACET_next)
    var newfacet = ptr(qh, QH_newfacet_list)
    while newfacet and ptr(newfacet, FACET_next):
        if u32(newfacet, FACET_visitid) == u32(qh, QH_visit_id):
            break
        fprintf(qh, 6094, cptr(ferr(qh)), cformat("qhull internal error (qh_checkconnect): f%d is not attached to the new facets\n"), Int32(facet_id(newfacet)))
        errfacet = newfacet
        newfacet = ptr(newfacet, FACET_next)
    if errfacet:
        errexit(qh, qh_ERRqhull, errfacet, 0)


def checkdelfacet(qh: UInt64, facet: UInt64, mergeset: UInt64) raises QhullFailure:
    """qh_checkdelfacet: checks that facet is not referenced by a merge of mergeset."""
    var mp = first_(mergeset)
    while mp and load[UInt64](mp):
        var merge = load[UInt64](mp)
        mp += 8
        if ptr(merge, MERGE_facet1) == facet or ptr(merge, MERGE_facet2) == facet:
            fprintf(qh, 6390, cptr(ferr(qh)), cformat("qhull internal error (qh_checkdelfacet): cannot delete f%d.  It is referenced by merge f%d f%d mergetype %d\n"), Int32(facet_id(facet)), Int32(facet_id(ptr(merge, MERGE_facet1))), Int32(getid_(ptr(merge, MERGE_facet2))), Int32(i32(merge, MERGE_mergetype)))
            errexit2(qh, qh_ERRqhull, ptr(merge, MERGE_facet1), ptr(merge, MERGE_facet2))


def checkdelridge(qh: UInt64) raises QhullFailure:
    """qh_checkdelridge: checks that qh.vertex_mergeset is empty and no new or visible ridge is nonconvex."""
    if not set_empty_(ptr(qh, QH_vertex_mergeset)):
        fprintf(qh, 6382, cptr(ferr(qh)), cformat("qhull internal error (qh_checkdelridge): expecting empty qh.vertex_mergeset in order to avoid calling qh_delridge_merge.  Got %d merges\n"), Int32(set_size(qh, ptr(qh, QH_vertex_mergeset))))
        errexit(qh, qh_ERRqhull)
    var newfacet = ptr(qh, QH_newfacet_list)
    while newfacet and ptr(newfacet, FACET_next):
        var rp = first_(ptr(newfacet, FACET_ridges))
        while rp and load[UInt64](rp):
            var ridge = load[UInt64](rp)
            rp += 8
            if flag(ridge, RIDGE_nonconvex_BIT):
                fprintf(qh, 6313, cptr(ferr(qh)), cformat("qhull internal error (qh_checkdelridge): unexpected 'nonconvex' flag for ridge r%d in newfacet f%d.  Otherwise need to call qh_delridge_merge\n"), Int32(ridge_id(ridge)), Int32(facet_id(newfacet)))
                errexit(qh, qh_ERRqhull, newfacet, ridge)
        newfacet = ptr(newfacet, FACET_next)
    var visible = ptr(qh, QH_visible_list)
    while visible and flag(visible, FACET_visible_BIT):
        var rp = first_(ptr(visible, FACET_ridges))
        while rp and load[UInt64](rp):
            var ridge = load[UInt64](rp)
            rp += 8
            if flag(ridge, RIDGE_nonconvex_BIT):
                fprintf(qh, 6385, cptr(ferr(qh)), cformat("qhull internal error (qh_checkdelridge): unexpected 'nonconvex' flag for ridge r%d in visible facet f%d.  Otherwise need to call qh_delridge_merge\n"), Int32(ridge_id(ridge)), Int32(facet_id(visible)))
                errexit(qh, qh_ERRqhull, visible, ridge)
        visible = ptr(visible, FACET_next)


def checkzero(qh: UInt64, testall: UInt32) raises QhullFailure -> Bool:
    """qh_checkzero: True if the new facets (or all facets) are clearly convex; may clear qh.ZEROall_ok."""
    var facetlist: UInt64
    var dist: Float64
    if testall != 0:
        facetlist = ptr(qh, QH_facet_list)
    else:
        facetlist = ptr(qh, QH_newfacet_list)
        var facet = facetlist
        while facet and ptr(facet, FACET_next):
            var horizon = load[UInt64](first_(ptr(facet, FACET_neighbors)))
            if (not flag(horizon, FACET_simplicial_BIT) or flag(facet, FACET_flipped_BIT)
                    or flag(facet, FACET_dupridge_BIT) or not ptr(facet, FACET_normal)):
                set_u32(qh, QH_ZEROall_ok, 0)
                if tracing(qh, 2):
                    fprintf(qh, 2013, cptr(ferr(qh)), cformat("qh_checkzero: qh_premerge is needed.  New facet f%d or its horizon f%d is non-simplicial, flipped, dupridge, or mergehorizon\n"), Int32(facet_id(facet)), Int32(facet_id(horizon)))
                return False
            facet = ptr(facet, FACET_next)
        if is_true(qh, QH_MERGEexact) and is_true(qh, QH_ZEROall_ok):
            if tracing(qh, 2):
                fprintf(qh, 2011, cptr(ferr(qh)), cformat("qh_checkzero: skip convexity check until first pre-merge\n"))
            return True
    var facet = facetlist
    while facet and ptr(facet, FACET_next):
        var visit = next_vertex_visit(qh)
        var horizon = UInt64(0)
        var neighbors = ptr(facet, FACET_neighbors)
        var neighbor_n = set_size(qh, neighbors)
        for neighbor_i in range(Int(neighbor_n)):
            var neighbor = load[UInt64](first_(neighbors) + UInt64(8 * neighbor_i))
            if neighbor_i == 0 and testall == 0:
                horizon = neighbor
                continue
            var vertex = load[UInt64](first_(ptr(facet, FACET_vertices)) + UInt64(8 * neighbor_i))
            set_u32(vertex, VERTEX_visitid, visit)
            zinc_(qh, Zdistzero)
            dist = distplane_value(qh, ptr(vertex, VERTEX_point), neighbor)
            if dist >= -2 * f64(qh, QH_DISTround):
                set_u32(qh, QH_ZEROall_ok, 0)
                if not is_true(qh, QH_MERGEexact) or testall != 0 or dist > f64(qh, QH_DISTround):
                    if tracing(qh, 2):
                        fprintf(qh, 2014, cptr(ferr(qh)), cformat("qh_checkzero: facet f%d and f%d are not clearly convex.  v%d dist %.2g\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)), Int32(vertex_id(vertex)), Float64(dist))
                    return False
        if testall == 0 and horizon:
            var vp = first_(ptr(horizon, FACET_vertices))
            while vp and load[UInt64](vp):
                var vertex = load[UInt64](vp)
                vp += 8
                if u32(vertex, VERTEX_visitid) != visit:
                    zinc_(qh, Zdistzero)
                    dist = distplane_value(qh, ptr(vertex, VERTEX_point), facet)
                    if dist >= -2 * f64(qh, QH_DISTround):
                        set_u32(qh, QH_ZEROall_ok, 0)
                        if not is_true(qh, QH_MERGEexact) or dist > f64(qh, QH_DISTround):
                            if tracing(qh, 2):
                                fprintf(qh, 2060, cptr(ferr(qh)), cformat("qh_checkzero: facet f%d and horizon f%d are not clearly convex.  v%d dist %.2g\n"), Int32(facet_id(facet)), Int32(facet_id(horizon)), Int32(vertex_id(vertex)), Float64(dist))
                            return False
                    break
        facet = ptr(facet, FACET_next)
    if tracing(qh, 2):
        var what = cstr("clearly convex")
        if is_true(qh, QH_MERGEexact) and testall == 0:
            what = cstr("not concave, flipped, or dupridge")
        fprintf(qh, 2012, cptr(ferr(qh)), cformat("qh_checkzero: testall %d, facets are %s\n"), Int32(testall), cptr(what))
    return True


def compare_anglemerge(a: UInt64, b: UInt64) -> Int32:
    """qh_compare_anglemerge: orders merges by mergetype (descending) then angle (ascending); never 0."""
    if i32(a, MERGE_mergetype) != i32(b, MERGE_mergetype):
        return 1 if i32(a, MERGE_mergetype) < i32(b, MERGE_mergetype) else -1
    return 1 if f64(a, MERGE_angle) > f64(b, MERGE_angle) else -1


def compare_facetmerge(a: UInt64, b: UInt64) -> Int32:
    """qh_compare_facetmerge: orders merges by mergetype, then angle (MRGanglecoplanar) or distance; never 0."""
    if i32(a, MERGE_mergetype) != i32(b, MERGE_mergetype):
        return 1 if i32(a, MERGE_mergetype) < i32(b, MERGE_mergetype) else -1
    if i32(a, MERGE_mergetype) == MRGanglecoplanar:
        return 1 if f64(a, MERGE_angle) > f64(b, MERGE_angle) else -1
    return 1 if f64(a, MERGE_distance) < f64(b, MERGE_distance) else -1


def comparevisit(a: UInt64, b: UInt64) -> Int32:
    """qh_comparevisit: orders vertices by visitid; never 0."""
    return 1 if u32(a, VERTEX_visitid) > u32(b, VERTEX_visitid) else -1


def copynonconvex(qh: UInt64, atridge: UInt64) raises QhullFailure:
    """qh_copynonconvex: moves the nonconvex flag of atridge to another ridge between the same facets."""
    var facet = ptr(atridge, RIDGE_top)
    var otherfacet = ptr(atridge, RIDGE_bottom)
    set_flag(atridge, RIDGE_nonconvex_BIT, False)
    var rp = first_(ptr(facet, FACET_ridges))
    while rp and load[UInt64](rp):
        var ridge = load[UInt64](rp)
        rp += 8
        if otherfacet == ptr(ridge, RIDGE_top) or otherfacet == ptr(ridge, RIDGE_bottom):
            if ridge != atridge:
                set_flag(ridge, RIDGE_nonconvex_BIT, True)
                if tracing(qh, 4):
                    fprintf(qh, 4020, cptr(ferr(qh)), cformat("qh_copynonconvex: moved nonconvex flag from r%d to r%d between f%d and f%d\n"), Int32(ridge_id(atridge)), Int32(ridge_id(ridge)), Int32(facet_id(facet)), Int32(facet_id(otherfacet)))
                break


def degen_redundant_facet(qh: UInt64, facet: UInt64) raises QhullFailure:
    """qh_degen_redundant_facet: appends a merge if facet is redundant (vertices in a neighbor) or degenerate."""
    if tracing(qh, 3):
        fprintf(qh, 3028, cptr(ferr(qh)), cformat("qh_degen_redundant_facet: test facet f%d for degen/redundant\n"), Int32(facet_id(facet)))
    if flag(facet, FACET_flipped_BIT):
        if tracing(qh, 2):
            fprintf(qh, 3074, cptr(ferr(qh)), cformat("qh_degen_redundant_facet: f%d is flipped, will merge later\n"), Int32(facet_id(facet)))
        return
    var np = first_(ptr(facet, FACET_neighbors))
    while np and load[UInt64](np):
        var neighbor = load[UInt64](np)
        np += 8
        if flag(neighbor, FACET_flipped_BIT):
            continue
        if flag(neighbor, FACET_visible_BIT):
            fprintf(qh, 6357, cptr(ferr(qh)), cformat("qhull internal error (qh_degen_redundant_facet): facet f%d has deleted neighbor f%d (qh.visible_list)\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            errexit2(qh, qh_ERRqhull, facet, neighbor)
        var visit = next_vertex_visit(qh)
        var vp = first_(ptr(neighbor, FACET_vertices))
        while vp and load[UInt64](vp):
            set_u32(load[UInt64](vp), VERTEX_visitid, visit)
            vp += 8
        var contained = True
        vp = first_(ptr(facet, FACET_vertices))
        while vp and load[UInt64](vp):
            if u32(load[UInt64](vp), VERTEX_visitid) != visit:
                contained = False
                break
            vp += 8
        if contained:
            if tracing(qh, 2):
                fprintf(qh, 2015, cptr(ferr(qh)), cformat("qh_degen_redundant_facet: f%d is contained in f%d.  merge\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            appendmergeset(qh, facet, neighbor, MRGredundant, 0.0, 1.0)
            return
    if set_size(qh, ptr(facet, FACET_neighbors)) < hull_dim(qh):
        appendmergeset(qh, facet, facet, MRGdegen, 0.0, 1.0)
        if tracing(qh, 2):
            fprintf(qh, 2016, cptr(ferr(qh)), cformat("qh_degen_redundant_facet: f%d is degenerate.\n"), Int32(facet_id(facet)))


def delridge_merge(qh: UInt64, ridge: UInt64) raises QhullFailure:
    """qh_delridge_merge: deletes ridge due to a merge (drops its vertex merges, unlinks and frees it)."""
    if tracing(qh, 3):
        fprintf(qh, 3036, cptr(ferr(qh)), cformat("qh_delridge_merge: delete ridge r%d between f%d and f%d\n"), Int32(ridge_id(ridge)), Int32(facet_id(ptr(ridge, RIDGE_top))), Int32(facet_id(ptr(ridge, RIDGE_bottom))))
    if flag(ridge, RIDGE_nonconvex_BIT):
        copynonconvex(qh, ridge)
    var vp = first_(ptr(ridge, RIDGE_vertices))
    while vp and load[UInt64](vp):
        set_flag(load[UInt64](vp), VERTEX_delridge_BIT, True)
        vp += 8
    var mergeset = ptr(qh, QH_vertex_mergeset)
    var merge_n = set_size(qh, mergeset)
    var merge_i: Int32 = 0
    while merge_i < merge_n:
        var merge = load[UInt64](first_(mergeset) + UInt64(8 * Int(merge_i)))
        if ptr(merge, MERGE_ridge1) == ridge or ptr(merge, MERGE_ridge2) == ridge:
            if tracing(qh, 3):
                fprintf(qh, 3029, cptr(ferr(qh)), cformat("qh_delridge_merge: drop merge of v%d into v%d (dist %2.2g r%d r%d) due to deleted, duplicated ridge r%d\n"), Int32(vertex_id(ptr(merge, MERGE_vertex1))), Int32(vertex_id(ptr(merge, MERGE_vertex2))), Float64(f64(merge, MERGE_distance)), Int32(ridge_id(ptr(merge, MERGE_ridge1))), Int32(ridge_id(ptr(merge, MERGE_ridge2))), Int32(ridge_id(ridge)))
            if ptr(merge, MERGE_ridge1) == ridge:
                set_flag(ptr(merge, MERGE_ridge2), RIDGE_mergevertex_BIT, False)
            else:
                set_flag(ptr(merge, MERGE_ridge1), RIDGE_mergevertex_BIT, False)
            _ = set_delnth(qh, mergeset, merge_i)
            merge_i -= 1
            merge_n -= 1
        merge_i += 1
    _ = set_del(ptr(ptr(ridge, RIDGE_top), FACET_ridges), ridge)
    _ = set_del(ptr(ptr(ridge, RIDGE_bottom), FACET_ridges), ridge)
    delridge(qh, ridge)


def drop_mergevertex(qh: UInt64, merge: UInt64) raises QhullFailure:
    """qh_drop_mergevertex: clears the mergevertex flags of the ridges of a vertex merge (sets mergevertex2)."""
    if i32(merge, MERGE_mergetype) == MRGvertices:
        var r1 = ptr(merge, MERGE_ridge1)
        var r2 = ptr(merge, MERGE_ridge2)
        set_flag(r1, RIDGE_mergevertex_BIT, False)
        set_flag(r1, RIDGE_mergevertex2_BIT, True)
        set_flag(r2, RIDGE_mergevertex_BIT, False)
        set_flag(r2, RIDGE_mergevertex2_BIT, True)
        if tracing(qh, 3):
            fprintf(qh, 3032, cptr(ferr(qh)), cformat("qh_drop_mergevertex: unset mergevertex for r%d and r%d due to dropped vertex merge v%d to v%d.  Sets mergevertex2\n"), Int32(ridge_id(r1)), Int32(ridge_id(r2)), Int32(vertex_id(ptr(merge, MERGE_vertex1))), Int32(vertex_id(ptr(merge, MERGE_vertex2))))


def find_newvertex(qh: UInt64, oldvertex: UInt64, vertices: UInt64, ridges: UInt64) raises QhullFailure -> UInt64:
    """qh_find_newvertex: a vertex of vertices to rename oldvertex as without a duplicate ridge, or NULL."""
    if i32(qh, QH_IStracing) >= 4:
        fprintf(qh, 8063, cptr(ferr(qh)), cformat("qh_find_newvertex: find new vertex for v%d from "), Int32(vertex_id(oldvertex)))
        var vp = first_(vertices)
        while vp and load[UInt64](vp):
            fprintf(qh, 8064, cptr(ferr(qh)), cformat("v%d "), Int32(vertex_id(load[UInt64](vp))))
            vp += 8
        var rp = first_(ridges)
        while rp and load[UInt64](rp):
            fprintf(qh, 8065, cptr(ferr(qh)), cformat("r%d "), Int32(ridge_id(load[UInt64](rp))))
            rp += 8
        fprintf(qh, 8066, cptr(ferr(qh)), cformat("\n"))
    var rp = first_(ridges)
    while rp and load[UInt64](rp):
        var vp = first_(ptr(load[UInt64](rp), RIDGE_vertices))
        while vp and load[UInt64](vp):
            set_flag(load[UInt64](vp), VERTEX_seen_BIT, False)
            vp += 8
        rp += 8
    var vp = first_(vertices)
    while vp and load[UInt64](vp):
        var vertex = load[UInt64](vp)
        set_u32(vertex, VERTEX_visitid, 0)
        set_flag(vertex, VERTEX_seen_BIT, True)
        vp += 8
    rp = first_(ridges)
    while rp and load[UInt64](rp):
        var rvp = first_(ptr(load[UInt64](rp), RIDGE_vertices))
        while rvp and load[UInt64](rvp):
            var vertex = load[UInt64](rvp)
            if flag(vertex, VERTEX_seen_BIT):
                set_u32(vertex, VERTEX_visitid, u32(vertex, VERTEX_visitid) + 1)
            rvp += 8
        rp += 8
    vp = first_(vertices)
    while vp and load[UInt64](vp):
        var vertex = load[UInt64](vp)
        if u32(vertex, VERTEX_visitid) == 0:
            _ = set_delnth(qh, vertices, set_index(vertices, vertex))  # the last vertex moves here; repeat
            continue
        vp += 8
    var maxvisit = UInt32(set_size(qh, ridges))
    if u32(qh, QH_vertex_visit) < maxvisit:
        set_u32(qh, QH_vertex_visit, maxvisit)
    if set_size(qh, vertices) == 0:
        if tracing(qh, 4):
            fprintf(qh, 4023, cptr(ferr(qh)), cformat("qh_find_newvertex: vertices not in ridges for v%d\n"), Int32(vertex_id(oldvertex)))
        return 0
    sort_set[comparevisit](qh, vertices)
    if is_true(qh, QH_PRINTstatistics):
        var size = set_size(qh, vertices)
        zinc_(qh, Zintersect)
        zadd_(qh, Zintersecttot, size)
        zmax_(qh, Zintersectmax, size)
    var hashsize = newhashtable(qh, set_size(qh, ridges))
    rp = first_(ridges)
    while rp and load[UInt64](rp):
        hashridge(qh, ptr(qh, QH_hash_table), hashsize, load[UInt64](rp), oldvertex)
        rp += 8
    var hash = Array[Int32, 1](fill=0)
    var found = UInt64(0)
    vp = first_(vertices)
    while vp and load[UInt64](vp):
        var vertex = load[UInt64](vp)
        vp += 8
        var newridges = Array[UInt64, 1](fill=vertexridges(qh, vertex, 0))
        var duplicate = False
        var np = first_(newridges[0])
        while np and load[UInt64](np):
            if hashridge_find(qh, ptr(qh, QH_hash_table), hashsize, load[UInt64](np), vertex, oldvertex,
                              out_ptr(hash)):
                zinc_(qh, Zvertexridge)
                duplicate = True
                break
            np += 8
        set_tempfree(qh, out_ptr(newridges))
        if not duplicate:
            found = vertex
            break
    if found:
        if tracing(qh, 2):
            fprintf(qh, 2020, cptr(ferr(qh)), cformat("qh_find_newvertex: found v%d for old v%d from %d vertices and %d ridges.\n"), Int32(vertex_id(found)), Int32(vertex_id(oldvertex)), Int32(set_size(qh, vertices)), Int32(set_size(qh, ridges)))
    else:
        zinc_(qh, Zfindfail)
        if tracing(qh, 0):
            fprintf(qh, 14, cptr(ferr(qh)), cformat("qh_find_newvertex: no vertex for renaming v%d (all duplicated ridges) during p%d\n"), Int32(vertex_id(oldvertex)), Int32(i32(qh, QH_furthest_id)))
    set_free(qh, qh_field(qh, QH_hash_table))
    return found


def findbest_pinchedvertex(qh: UInt64, merge: UInt64, apex: UInt64, nearestp: SetOut, distp: RealOut) raises QhullFailure -> UInt64:
    """qh_findbest_pinchedvertex: the pinched vertex to rename as its nearest vertex (*nearestp, *distp)."""
    var facet1 = ptr(merge, MERGE_facet1)
    var facet2 = ptr(merge, MERGE_facet2)
    var bestvertex = Array[UInt64, 1](fill=0)
    var bestpinched = Array[UInt64, 1](fill=0)
    var bestdist = REALmax
    var pincheddist = (f64(qh, QH_ONEmerge) + f64(qh, QH_DISTround)) * RATIOpinchedsubridge
    if not flag(facet1, FACET_simplicial_BIT) or not flag(facet2, FACET_simplicial_BIT):
        fprintf(qh, 6351, cptr(ferr(qh)), cformat("qhull internal error (qh_findbest_pinchedvertex): expecting merge of adjacent, simplicial new facets.  f%d or f%d is not simplicial\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
        errexit2(qh, qh_ERRqhull, facet1, facet2)
    var subridge = Array[UInt64, 1](
        fill=vertexintersect_new(qh, ptr(facet1, FACET_vertices), ptr(facet2, FACET_vertices)))
    if set_size(qh, subridge[0]) == hull_dim(qh):
        bestdist = vertex_bestdist2(qh, subridge[0], out_ptr(bestvertex), out_ptr(bestpinched))
        if bestvertex[0] == apex:
            bestvertex[0] = bestpinched[0]
            bestpinched[0] = apex
    else:
        _ = set_del(subridge[0], apex)
        if set_size(qh, subridge[0]) != hull_dim(qh) - 2:
            fprintf(qh, 6409, cptr(ferr(qh)), cformat("qhull internal error (qh_findbest_pinchedvertex): expecting subridge of qh.hull_dim-2 vertices for the intersection of new facets f%d and f%d minus their apex.  Got %d vertices\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(set_size(qh, subridge[0])))
            errexit2(qh, qh_ERRqhull, facet1, facet2)
        var vp = first_(subridge[0])
        while vp and load[UInt64](vp):
            var vertex = load[UInt64](vp)
            vp += 8
            var dist = pointdist(ptr(vertex, VERTEX_point), ptr(apex, VERTEX_point), hull_dim(qh))
            if dist < bestdist:
                bestpinched[0] = apex
                bestvertex[0] = vertex
                bestdist = dist
        if bestdist > pincheddist:
            vp = first_(subridge[0])
            while vp and load[UInt64](vp):
                var vertex = load[UInt64](vp)
                vp += 8
                var vap = first_(subridge[0])
                while vap and load[UInt64](vap):
                    var vertexA = load[UInt64](vap)
                    vap += 8
                    if vertex_id(vertexA) > vertex_id(vertex):
                        var dist = pointdist(ptr(vertexA, VERTEX_point), ptr(vertex, VERTEX_point), hull_dim(qh))
                        if dist < bestdist:
                            bestpinched[0] = vertexA
                            bestvertex[0] = vertex
                            bestdist = dist
        if bestdist > pincheddist:
            var vap = first_(subridge[0])
            while vap and load[UInt64](vap):
                var vertexA = load[UInt64](vap)
                vap += 8
                var maybepinched = Array[UInt64, 1](fill=neighbor_vertices(qh, vertexA, subridge[0]))
                var vp2 = first_(maybepinched[0])
                while vp2 and load[UInt64](vp2):
                    var vertex = load[UInt64](vp2)
                    vp2 += 8
                    var dist = pointdist(ptr(vertex, VERTEX_point), ptr(vertexA, VERTEX_point), hull_dim(qh))
                    if dist < bestdist:
                        bestvertex[0] = vertex
                        bestpinched[0] = vertexA
                        bestdist = dist
                set_tempfree(qh, out_ptr(maybepinched))
    store[Float64](out_addr(distp), bestdist)
    set_free(qh, out_ptr(subridge))
    if not bestvertex[0]:
        fprintf(qh, 6274, cptr(ferr(qh)), cformat("qhull internal error (qh_findbest_pinchedvertex): did not find best vertex for subridge of dupridge between f%d and f%d, while processing p%d\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(i32(qh, QH_furthest_id)))
        errexit2(qh, qh_ERRqhull, facet1, facet2)
    store[UInt64](out_addr(nearestp), bestvertex[0])
    if tracing(qh, 2):
        fprintf(qh, 2061, cptr(ferr(qh)), cformat("qh_findbest_pinchedvertex: best pinched p%d(v%d) and vertex p%d(v%d) are closest (%2.2g) for duplicate subridge between f%d and f%d\n"), Int32(pointid(qh, ptr(bestpinched[0], VERTEX_point))), Int32(vertex_id(bestpinched[0])), Int32(pointid(qh, ptr(bestvertex[0], VERTEX_point))), Int32(vertex_id(bestvertex[0])), Float64(bestdist), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
    return bestpinched[0]


def findbest_ridgevertex(qh: UInt64, ridge: UInt64, pinchedp: SetOut, distp: RealOut) raises QhullFailure -> UInt64:
    """qh_findbest_ridgevertex: the vertex/pinched-vertex pair to merge for a ridge with duplicate vertices."""
    var bestvertex = Array[UInt64, 1](fill=0)
    var dist = vertex_bestdist2(qh, ptr(ridge, RIDGE_vertices), out_ptr(bestvertex), pinchedp)
    store[Float64](out_addr(distp), dist)
    if tracing(qh, 4):
        var pinched = load[UInt64](out_addr(pinchedp))
        fprintf(qh, 4069, cptr(ferr(qh)), cformat("qh_findbest_ridgevertex: best pinched p%d(v%d) and vertex p%d(v%d) are closest (%2.2g) for duplicated ridge r%d (same vertices) between f%d and f%d\n"), Int32(pointid(qh, ptr(pinched, VERTEX_point))), Int32(vertex_id(pinched)), Int32(pointid(qh, ptr(bestvertex[0], VERTEX_point))), Int32(vertex_id(bestvertex[0])), Float64(dist), Int32(ridge_id(ridge)), Int32(facet_id(ptr(ridge, RIDGE_top))), Int32(facet_id(ptr(ridge, RIDGE_bottom))))
    return bestvertex[0]


def findbest_test(qh: UInt64, testcentrum: Bool, facet: UInt64, neighbor: UInt64, bestfacet: SetOut,
                  distp: RealOut, mindistp: RealOut, maxdistp: RealOut) raises QhullFailure:
    """qh_findbest_test: updates *bestfacet etc. if neighbor is closer to facet (centrum or vertices)."""
    var best = load[UInt64](out_addr(bestfacet))
    if (flag(facet, FACET_flipped_BIT) and flag(neighbor, FACET_flipped_BIT) and best
            and not flag(best, FACET_flipped_BIT)):
        return
    var dist: Float64
    var mindist = Array[Float64, 1](fill=0)
    var maxdist = Array[Float64, 1](fill=0)
    if testcentrum:
        zinc_(qh, Zbestdist)
        dist = distplane_value(qh, ptr(facet, FACET_center), neighbor)
        dist *= Float64(hull_dim(qh))
        if dist < 0:
            maxdist[0] = 0
            mindist[0] = dist
            dist = -dist
        else:
            mindist[0] = 0
            maxdist[0] = dist
    else:
        dist = getdistance(qh, facet, neighbor, out_ptr(mindist), out_ptr(maxdist))
    if dist < load[Float64](out_addr(distp)):
        store[UInt64](out_addr(bestfacet), neighbor)
        store[Float64](out_addr(mindistp), mindist[0])
        store[Float64](out_addr(maxdistp), maxdist[0])
        store[Float64](out_addr(distp), dist)


def findbestneighbor(qh: UInt64, facet: UInt64, distp: RealOut, mindistp: RealOut, maxdistp: RealOut) raises QhullFailure -> UInt64:
    """qh_findbestneighbor: the neighbor of facet with the least distance for merging (and its distances)."""
    var bestfacet = Array[UInt64, 1](fill=0)
    var nonconvex = True
    var testcentrum = False
    var size = set_size(qh, ptr(facet, FACET_vertices))
    if i32(qh, QH_CENTERtype) == AS_VORONOI:
        fprintf(qh, 6272, cptr(ferr(qh)), cformat("qhull internal error: cannot call qh_findbestneighor for f%d while qh.CENTERtype is qh_ASvoronoi\n"), Int32(facet_id(facet)))
        errexit(qh, qh_ERRqhull, facet, 0)
    store[Float64](out_addr(distp), REALmax)
    if size > BESTcentrum2 * hull_dim(qh) + BESTcentrum:
        testcentrum = True
        zinc_(qh, Zbestcentrum)
        if not ptr(facet, FACET_center):
            set_ptr(facet, FACET_center, getcentrum(qh, facet))
    if size > hull_dim(qh) + BESTnonconvex:
        var rp = first_(ptr(facet, FACET_ridges))
        while rp and load[UInt64](rp):
            var ridge = load[UInt64](rp)
            rp += 8
            if flag(ridge, RIDGE_nonconvex_BIT):
                var neighbor = otherfacet_(ridge, facet)
                findbest_test(qh, testcentrum, facet, neighbor, out_ptr(bestfacet), distp, mindistp, maxdistp)
    if not bestfacet[0]:
        nonconvex = False
        var np = first_(ptr(facet, FACET_neighbors))
        while np and load[UInt64](np):
            var neighbor = load[UInt64](np)
            np += 8
            findbest_test(qh, testcentrum, facet, neighbor, out_ptr(bestfacet), distp, mindistp, maxdistp)
    if not bestfacet[0]:
        fprintf(qh, 6095, cptr(ferr(qh)), cformat("qhull internal error (qh_findbestneighbor): no neighbors for f%d\n"), Int32(facet_id(facet)))
        errexit(qh, qh_ERRqhull, facet, 0)
    if testcentrum:
        _ = getdistance(qh, facet, bestfacet[0], mindistp, maxdistp)
    if tracing(qh, 3):
        fprintf(qh, 3002, cptr(ferr(qh)), cformat("qh_findbestneighbor: f%d is best neighbor for f%d testcentrum? %d nonconvex? %d dist %2.2g min %2.2g max %2.2g\n"), Int32(facet_id(bestfacet[0])), Int32(facet_id(facet)), Int32(bool_u32(testcentrum)), Int32(bool_u32(nonconvex)), Float64(load[Float64](out_addr(distp))), Float64(load[Float64](out_addr(mindistp))), Float64(load[Float64](out_addr(maxdistp))))
    return bestfacet[0]


def trace_merge_start(qh: UInt64):
    """if (qh->TRACEmerge-1 == zzval_(Ztotmerge)) qh->qhmem.IStracing= qh->IStracing= qh->TRACElevel."""
    if i32(qh, QH_TRACEmerge) - 1 == zval_(qh, Ztotmerge):
        set_i32(qh, QH_IStracing, i32(qh, QH_TRACElevel))
        set_i32(qh, QHMEM_ISTRACING, i32(qh, QH_TRACElevel))


def flippedmerges(qh: UInt64, facetlist: UInt64, wasmerge: BoolOut) raises QhullFailure:
    """qh_flippedmerges: merges the flipped facets of facetlist into their best neighbors."""
    var dist = Array[Float64, 1](fill=0)
    var mindist = Array[Float64, 1](fill=0)
    var maxdist = Array[Float64, 1](fill=0)
    var nummerge: Int32 = 0
    var numdegen: Int32 = 0
    if tracing(qh, 4):
        fprintf(qh, 4024, cptr(ferr(qh)), cformat("qh_flippedmerges: begin\n"))
    var facet = facetlist
    while facet and ptr(facet, FACET_next):
        if flag(facet, FACET_flipped_BIT) and not flag(facet, FACET_visible_BIT):
            appendmergeset(qh, facet, facet, MRGflip, 0.0, 1.0)
        facet = ptr(facet, FACET_next)
    var othermerges = Array[UInt64, 1](fill=set_temppop(qh))
    if othermerges[0] != ptr(qh, QH_facet_mergeset):
        fprintf(qh, 6392, cptr(ferr(qh)), cformat("qhull internal error (qh_flippedmerges): facet_mergeset (%d merges) not at top of tempstack (%d merges)\n"), Int32(set_size(qh, ptr(qh, QH_facet_mergeset))), Int32(set_size(qh, othermerges[0])))
        errexit(qh, qh_ERRqhull)
    set_ptr(qh, QH_facet_mergeset, set_temp(qh, i32(qh, QH_TEMPsize)))
    set_temppush(qh, othermerges[0])
    var mp = first_(othermerges[0])
    while mp and load[UInt64](mp):
        var merge = load[UInt64](mp)
        mp += 8
        var facet1 = ptr(merge, MERGE_facet1)
        if i32(merge, MERGE_mergetype) != MRGflip or flag(facet1, FACET_visible_BIT):
            continue
        trace_merge_start(qh)
        var neighbor = findbestneighbor(qh, facet1, out_ptr(dist), out_ptr(mindist), out_ptr(maxdist))
        if tracing(qh, 0):
            fprintf(qh, 15, cptr(ferr(qh)), cformat("qh_flippedmerges: merge flipped f%d into f%d dist %2.2g during p%d\n"), Int32(facet_id(facet1)), Int32(facet_id(neighbor)), Float64(dist[0]), Int32(i32(qh, QH_furthest_id)))
        mergefacet(qh, facet1, neighbor, i32(merge, MERGE_mergetype), out_ptr(mindist), out_ptr(maxdist),
                   bool_u32(not MERGEapex))
        nummerge += 1
        if is_true(qh, QH_PRINTstatistics):
            zinc_(qh, Zflipped)
            wadd_(qh, Wflippedtot, dist[0])
            wmax_(qh, Wflippedmax, dist[0])
    mp = first_(othermerges[0])
    while mp and load[UInt64](mp):
        var merge = load[UInt64](mp)
        mp += 8
        if flag(ptr(merge, MERGE_facet1), FACET_visible_BIT) or flag(ptr(merge, MERGE_facet2), FACET_visible_BIT):
            mem_free(qh, merge, Int32(MERGE_SIZE))
        else:
            set_append(qh, qh_field(qh, QH_facet_mergeset), merge)
    set_tempfree(qh, out_ptr(othermerges))
    numdegen += merge_degenredundant(qh)
    if nummerge != 0:
        store[UInt32](out_addr(wasmerge), 1)
    if tracing(qh, 1):
        fprintf(qh, 1010, cptr(ferr(qh)), cformat("qh_flippedmerges: merged %d flipped and %d degenredundant facets into a good neighbor\n"), Int32(nummerge), Int32(numdegen))


def forcedmerges(qh: UInt64, wasmerge: BoolOut) raises QhullFailure:
    """qh_forcedmerges: merges the dupridges of qh.facet_mergeset (checking for wide merges)."""
    var mindist = Array[Float64, 1](fill=0)
    var maxdist = Array[Float64, 1](fill=0)
    var mindist2 = Array[Float64, 1](fill=0)
    var maxdist2 = Array[Float64, 1](fill=0)
    var nummerge: Int32 = 0
    var numflip: Int32 = 0
    var numdegen: Int32 = 0
    var wasdupridge = False
    trace_merge_start(qh)
    if tracing(qh, 3):
        fprintf(qh, 3054, cptr(ferr(qh)), cformat("qh_forcedmerges: merge dupridges\n"))
    var othermerges = Array[UInt64, 1](fill=set_temppop(qh))
    if ptr(qh, QH_facet_mergeset) != othermerges[0]:
        fprintf(qh, 6279, cptr(ferr(qh)), cformat("qhull internal error (qh_forcedmerges): qh_settemppop (size %d) is not qh->facet_mergeset (size %d)\n"), Int32(set_size(qh, othermerges[0])), Int32(set_size(qh, ptr(qh, QH_facet_mergeset))))
        errexit(qh, qh_ERRqhull)
    set_ptr(qh, QH_facet_mergeset, set_temp(qh, i32(qh, QH_TEMPsize)))
    set_temppush(qh, othermerges[0])
    var mp = first_(othermerges[0])
    while mp and load[UInt64](mp):
        var merge = load[UInt64](mp)
        mp += 8
        if i32(merge, MERGE_mergetype) != MRGdupridge:
            continue
        wasdupridge = True
        trace_merge_start(qh)
        var facet1 = getreplacement(qh, ptr(merge, MERGE_facet1))
        var facet2 = getreplacement(qh, ptr(merge, MERGE_facet2))
        if facet1 == facet2:
            continue
        if set_in(ptr(facet2, FACET_neighbors), facet1) == 0:
            fprintf(qh, 6096, cptr(ferr(qh)), cformat("qhull internal error (qh_forcedmerges): f%d and f%d had a dupridge but as f%d and f%d they are no longer neighbors\n"), Int32(facet_id(ptr(merge, MERGE_facet1))), Int32(facet_id(ptr(merge, MERGE_facet2))), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
            errexit2(qh, qh_ERRqhull, facet1, facet2)
        var dist = getdistance(qh, facet1, facet2, out_ptr(mindist), out_ptr(maxdist))
        var dist2 = getdistance(qh, facet2, facet1, out_ptr(mindist2), out_ptr(maxdist2))
        check_dupridge(qh, facet1, dist, facet2, dist2)
        var merging: UInt64
        var merged: UInt64
        var widedup = WIDEdupridge * (f64(qh, QH_ONEmerge) + f64(qh, QH_DISTround))
        if dist < dist2:
            if flag(facet2, FACET_flipped_BIT) and not flag(facet1, FACET_flipped_BIT) and dist2 < widedup:
                merging = facet2
                merged = facet1
                dist = dist2
                mindist[0] = mindist2[0]
                maxdist[0] = maxdist2[0]
            else:
                merging = facet1
                merged = facet2
        else:
            if flag(facet1, FACET_flipped_BIT) and not flag(facet2, FACET_flipped_BIT) and dist < widedup:
                merging = facet1
                merged = facet2
            else:
                merging = facet2
                merged = facet1
                dist = dist2
                mindist[0] = mindist2[0]
                maxdist[0] = maxdist2[0]
        mergefacet(qh, merging, merged, i32(merge, MERGE_mergetype), out_ptr(mindist), out_ptr(maxdist),
                   bool_u32(not MERGEapex))
        numdegen += merge_degenredundant(qh)
        if flag(facet1, FACET_flipped_BIT):
            zinc_(qh, Zmergeflipdup)
            numflip += 1
        else:
            nummerge += 1
        if is_true(qh, QH_PRINTstatistics):
            zinc_(qh, Zduplicate)
            wadd_(qh, Wduplicatetot, dist)
            wmax_(qh, Wduplicatemax, dist)
    mp = first_(othermerges[0])
    while mp and load[UInt64](mp):
        var merge = load[UInt64](mp)
        mp += 8
        if i32(merge, MERGE_mergetype) == MRGdupridge:
            mem_free(qh, merge, Int32(MERGE_SIZE))
        else:
            set_append(qh, qh_field(qh, QH_facet_mergeset), merge)
    set_tempfree(qh, out_ptr(othermerges))
    if wasdupridge:
        var newfacet = ptr(qh, QH_newfacet_list)
        while newfacet and ptr(newfacet, FACET_next):
            if flag(newfacet, FACET_dupridge_BIT):
                set_flag(newfacet, FACET_dupridge_BIT, False)
                set_flag(newfacet, FACET_mergeridge_BIT, False)
                set_flag(newfacet, FACET_mergeridge2_BIT, False)
                if set_size(qh, ptr(newfacet, FACET_neighbors)) < hull_dim(qh):
                    appendmergeset(qh, newfacet, newfacet, MRGdegen, 0.0, 1.0)
                    if tracing(qh, 2):
                        fprintf(qh, 2107, cptr(ferr(qh)), cformat("qh_forcedmerges: dupridge f%d is degenerate with fewer than %d neighbors\n"), Int32(facet_id(newfacet)), Int32(hull_dim(qh)))
            newfacet = ptr(newfacet, FACET_next)
        numdegen += merge_degenredundant(qh)
    if nummerge != 0 or numflip != 0:
        store[UInt32](out_addr(wasmerge), 1)
        if tracing(qh, 1):
            fprintf(qh, 1011, cptr(ferr(qh)), cformat("qh_forcedmerges: merged %d facets, %d flipped facets, and %d degenredundant facets across dupridges\n"), Int32(nummerge), Int32(numflip), Int32(numdegen))


def freemergesets(qh: UInt64) raises QhullFailure:
    """qh_freemergesets: frees qh.facet_mergeset, qh.vertex_mergeset and qh.degen_mergeset (expected empty)."""
    if not ptr(qh, QH_facet_mergeset) or not ptr(qh, QH_degen_mergeset) or not ptr(qh, QH_vertex_mergeset):
        fprintf(qh, 6388, cptr(ferr(qh)), cformat("qhull internal error (qh_freemergesets): expecting mergesets.  Got a NULL mergeset, qh.facet_mergeset (%p), qh.degen_mergeset (%p), qh.vertex_mergeset (%p)\n"), cptr(ptr(qh, QH_facet_mergeset)), cptr(ptr(qh, QH_degen_mergeset)), cptr(ptr(qh, QH_vertex_mergeset)))
        errexit(qh, qh_ERRqhull)
    if (not set_empty_(ptr(qh, QH_facet_mergeset)) or not set_empty_(ptr(qh, QH_degen_mergeset))
            or not set_empty_(ptr(qh, QH_vertex_mergeset))):
        fprintf(qh, 6389, cptr(ferr(qh)), cformat("qhull internal error (qh_freemergesets): expecting empty mergesets.  Got qh.facet_mergeset (%d merges), qh.degen_mergeset (%d merges), qh.vertex_mergeset (%d merges)\n"), Int32(set_size(qh, ptr(qh, QH_facet_mergeset))), Int32(set_size(qh, ptr(qh, QH_degen_mergeset))), Int32(set_size(qh, ptr(qh, QH_vertex_mergeset))))
        errexit(qh, qh_ERRqhull)
    set_tempfree(qh, qh_field(qh, QH_facet_mergeset))
    set_tempfree(qh, qh_field(qh, QH_vertex_mergeset))
    set_tempfree(qh, qh_field(qh, QH_degen_mergeset))


def sort_facet_mergeset(qh: UInt64) raises QhullFailure:
    """qsort qh.facet_mergeset with qh_compare_anglemerge ('Q1') or qh_compare_facetmerge."""
    if is_true(qh, QH_ANGLEmerge):
        sort_set[compare_anglemerge](qh, ptr(qh, QH_facet_mergeset))
    else:
        sort_set[compare_facetmerge](qh, ptr(qh, QH_facet_mergeset))


def getmergeset(qh: UInt64, facetlist: UInt64) raises QhullFailure:
    """qh_getmergeset: appends the nonconvex untested ridges of facetlist to qh.facet_mergeset (sorted)."""
    if tracing(qh, 4):
        fprintf(qh, 4026, cptr(ferr(qh)), cformat("qh_getmergeset: started.\n"))
    var visit = next_visit_id(qh)
    var facet = facetlist
    while facet and ptr(facet, FACET_next):
        if flag(facet, FACET_tested_BIT):
            facet = ptr(facet, FACET_next)
            continue
        set_u32(facet, FACET_visitid, visit)
        var np = first_(ptr(facet, FACET_neighbors))
        while np and load[UInt64](np):
            set_flag(load[UInt64](np), FACET_seen_BIT, False)
            np += 8
        var rp = first_(ptr(facet, FACET_ridges))
        while rp and load[UInt64](rp):
            var ridge = load[UInt64](rp)
            rp += 8
            if flag(ridge, RIDGE_tested_BIT) and not flag(ridge, RIDGE_nonconvex_BIT):
                continue
            var neighbor = otherfacet_(ridge, facet)
            if flag(neighbor, FACET_seen_BIT):
                set_flag(ridge, RIDGE_tested_BIT, True)
                set_flag(ridge, RIDGE_nonconvex_BIT, False)
            elif u32(neighbor, FACET_visitid) != visit:
                set_flag(neighbor, FACET_seen_BIT, True)
                set_flag(ridge, RIDGE_nonconvex_BIT, False)
                var simplicial = flag(ridge, RIDGE_simplicialbot_BIT) and flag(ridge, RIDGE_simplicialtop_BIT)
                if test_appendmerge(qh, facet, neighbor, simplicial):
                    set_flag(ridge, RIDGE_nonconvex_BIT, True)
                set_flag(ridge, RIDGE_tested_BIT, True)
        set_flag(facet, FACET_tested_BIT, True)
        facet = ptr(facet, FACET_next)
    var nummerges = set_size(qh, ptr(qh, QH_facet_mergeset))
    sort_facet_mergeset(qh)
    nummerges += set_size(qh, ptr(qh, QH_degen_mergeset))
    if is_true(qh, QH_POSTmerging):
        zadd_(qh, Zmergesettot2, nummerges)
    else:
        zadd_(qh, Zmergesettot, nummerges)
        zmax_(qh, Zmergesetmax, nummerges)
    if tracing(qh, 2):
        fprintf(qh, 2021, cptr(ferr(qh)), cformat("qh_getmergeset: %d merges found\n"), Int32(nummerges))


def getmergeset_initial(qh: UInt64, facetlist: UInt64) raises QhullFailure:
    """qh_getmergeset_initial: tests all facet-neighbor pairs of facetlist into qh.facet_mergeset (sorted)."""
    var visit = next_visit_id(qh)
    var facet = facetlist
    while facet and ptr(facet, FACET_next):
        set_u32(facet, FACET_visitid, visit)
        var np = first_(ptr(facet, FACET_neighbors))
        while np and load[UInt64](np):
            var neighbor = load[UInt64](np)
            np += 8
            if u32(neighbor, FACET_visitid) != visit:
                var simplicial = flag(facet, FACET_simplicial_BIT) and flag(neighbor, FACET_simplicial_BIT)
                if test_appendmerge(qh, facet, neighbor, simplicial):
                    var rp = first_(ptr(neighbor, FACET_ridges))
                    while rp and load[UInt64](rp):
                        var ridge = load[UInt64](rp)
                        rp += 8
                        if facet == otherfacet_(ridge, neighbor):
                            set_flag(ridge, RIDGE_nonconvex_BIT, True)
                            break
        set_flag(facet, FACET_tested_BIT, True)
        var rp = first_(ptr(facet, FACET_ridges))
        while rp and load[UInt64](rp):
            set_flag(load[UInt64](rp), RIDGE_tested_BIT, True)
            rp += 8
        facet = ptr(facet, FACET_next)
    var nummerges = set_size(qh, ptr(qh, QH_facet_mergeset))
    sort_facet_mergeset(qh)
    nummerges += set_size(qh, ptr(qh, QH_degen_mergeset))
    if is_true(qh, QH_POSTmerging):
        zadd_(qh, Zmergeinittot2, nummerges)
    else:
        zadd_(qh, Zmergeinittot, nummerges)
        zmax_(qh, Zmergeinitmax, nummerges)
    if tracing(qh, 2):
        fprintf(qh, 2022, cptr(ferr(qh)), cformat("qh_getmergeset_initial: %d merges found\n"), Int32(nummerges))


def getpinchedmerges(qh: UInt64, apex: UInt64, maxdupdist: Float64, iscoplanar: BoolOut) raises QhullFailure -> Bool:
    """qh_getpinchedmerges: appends the best pinched-vertex merge of the dupridges to qh.vertex_mergeset."""
    var bestmerge = UInt64(0)
    var bestvertex = UInt64(0)
    var bestpinched = UInt64(0)
    var nearest = Array[UInt64, 1](fill=0)
    var dist = Array[Float64, 1](fill=0)
    var bestdist = REALmax / (RATIOcoplanarapex + 1.0)
    if tracing(qh, 2):
        fprintf(qh, 2062, cptr(ferr(qh)), cformat("qh_getpinchedmerges: try to merge pinched vertices for dupridges in new facets with apex p%d(v%d) max dupdist %2.2g\n"), Int32(pointid(qh, ptr(apex, VERTEX_point))), Int32(vertex_id(apex)), Float64(maxdupdist))
    store[UInt32](out_addr(iscoplanar), 0)
    var prevdist = fmax_(f64(qh, QH_ONEmerge) + f64(qh, QH_DISTround), f64(qh, QH_MINoutside) + f64(qh, QH_DISTround))
    if prevdist < f64(qh, QH_max_outside):
        prevdist = f64(qh, QH_max_outside)
    if prevdist < -f64(qh, QH_min_vertex):
        prevdist = -f64(qh, QH_min_vertex)
    mark_dupridges(qh, ptr(qh, QH_newfacet_list), NOT_ALL)
    var mp = first_(ptr(qh, QH_facet_mergeset))
    while mp and load[UInt64](mp):
        var merge = load[UInt64](mp)
        mp += 8
        if i32(merge, MERGE_mergetype) != MRGdupridge:
            fprintf(qh, 6393, cptr(ferr(qh)), cformat("qhull internal error (qh_getpinchedmerges): expecting MRGdupridge from qh_mark_dupridges.  Got merge f%d f%d type %d\n"), Int32(getid_(ptr(merge, MERGE_facet1))), Int32(getid_(ptr(merge, MERGE_facet2))), Int32(i32(merge, MERGE_mergetype)))
            errexit(qh, qh_ERRqhull)
        var pinched = findbest_pinchedvertex(qh, merge, apex, out_ptr(nearest), out_ptr(dist))
        if pinched == apex and dist[0] < RATIOcoplanarapex * bestdist:
            bestdist = dist[0] / RATIOcoplanarapex
            bestmerge = merge
            bestpinched = pinched
            bestvertex = nearest[0]
        elif dist[0] < bestdist:
            bestdist = dist[0]
            bestmerge = merge
            bestpinched = pinched
            bestvertex = nearest[0]
    var result = False
    if bestmerge and bestdist < maxdupdist:
        var ratio = bestdist / prevdist
        var bf1 = ptr(bestmerge, MERGE_facet1)
        var bf2 = ptr(bestmerge, MERGE_facet2)
        if ratio > WIDEpinched:
            if flag(bf1, FACET_mergehorizon_BIT) or flag(bf2, FACET_mergehorizon_BIT):
                if tracing(qh, 1):
                    fprintf(qh, 1051, cptr(ferr(qh)), cformat("qh_getpinchedmerges: dupridge (MRGdupridge) of coplanar horizon would produce a wide merge (%.0fx) due to pinched vertices v%d and v%d (dist %2.2g) for f%d and f%d.  qh_mergecycle_all will merge one or both facets\n"), Float64(ratio), Int32(vertex_id(bestpinched)), Int32(vertex_id(bestvertex)), Float64(bestdist), Int32(facet_id(bf1)), Int32(facet_id(bf2)))
            else:
                fprintf(qh, 7081, cptr(ferr(qh)), cformat("qhull precision warning (qh_getpinchedmerges): pinched vertices v%d and v%d (dist %2.2g, %.0fx) would produce a wide merge for f%d and f%d.  Will merge dupridge instead\n"), Int32(vertex_id(bestpinched)), Int32(vertex_id(bestvertex)), Float64(bestdist), Float64(ratio), Int32(facet_id(bf1)), Int32(facet_id(bf2)))
        else:
            if bestpinched == apex:
                if tracing(qh, 2):
                    fprintf(qh, 2063, cptr(ferr(qh)), cformat("qh_getpinchedmerges: will make the apex a coplanar point.  apex p%d(v%d) is the nearest vertex to v%d on dupridge.  Dist %2.2g\n"), Int32(pointid(qh, ptr(apex, VERTEX_point))), Int32(vertex_id(apex)), Int32(vertex_id(bestvertex)), Float64(bestdist * RATIOcoplanarapex))
                set_ptr(qh, QH_coplanar_apex, ptr(apex, VERTEX_point))
                store[UInt32](out_addr(iscoplanar), 1)
                result = True
            elif set_in(ptr(bf1, FACET_vertices), bestpinched) != set_in(ptr(bf2, FACET_vertices), bestpinched):
                if tracing(qh, 2):
                    fprintf(qh, 2064, cptr(ferr(qh)), cformat("qh_getpinchedmerges: will merge new facets to resolve dupridge between f%d and f%d with pinched v%d and v%d\n"), Int32(facet_id(bf1)), Int32(facet_id(bf2)), Int32(vertex_id(bestpinched)), Int32(vertex_id(bestvertex)))
                appendvertexmerge(qh, bestpinched, bestvertex, MRGsubridge, bestdist, 0, 0)
                result = True
            else:
                if tracing(qh, 2):
                    fprintf(qh, 2065, cptr(ferr(qh)), cformat("qh_getpinchedmerges: will merge pinched v%d into v%d to resolve dupridge between f%d and f%d\n"), Int32(vertex_id(bestpinched)), Int32(vertex_id(bestvertex)), Int32(facet_id(bf1)), Int32(facet_id(bf2)))
                appendvertexmerge(qh, bestpinched, bestvertex, MRGsubridge, bestdist, 0, 0)
                result = True
    while True:
        var merge = set_dellast(ptr(qh, QH_facet_mergeset))
        if not merge:
            break
        mem_free(qh, merge, Int32(MERGE_SIZE))
    return result


def hasmerge(mergeset: UInt64, type: Int32, facetA: UInt64, facetB: UInt64) -> Bool:
    """qh_hasmerge: True if mergeset has a merge of type between facetA and facetB."""
    var mp = first_(mergeset)
    while mp and load[UInt64](mp):
        var merge = load[UInt64](mp)
        mp += 8
        if i32(merge, MERGE_mergetype) == type:
            if ptr(merge, MERGE_facet1) == facetA and ptr(merge, MERGE_facet2) == facetB:
                return True
            if ptr(merge, MERGE_facet1) == facetB and ptr(merge, MERGE_facet2) == facetA:
                return True
    return False


def hashridge(qh: UInt64, hashtable: UInt64, hashsize: Int32, ridge: UInt64, oldvertex: UInt64) raises QhullFailure:
    """qh_hashridge: adds ridge (hashed without oldvertex) to hashtable."""
    var hash = gethash(qh, hashsize, ptr(ridge, RIDGE_vertices), hull_dim(qh) - 1, 0, oldvertex)
    while True:
        var slot = elem_addr(hashtable, hash)
        var ridgeA = load[UInt64](slot)
        if not ridgeA:
            store[UInt64](slot, ridge)
            break
        elif ridgeA == ridge:
            break
        hash += 1
        if hash == hashsize:
            hash = 0


def hashridge_find(qh: UInt64, hashtable: UInt64, hashsize: Int32, ridge: UInt64, vertex: UInt64,
                   oldvertex: UInt64, hashslot: IntOut) raises QhullFailure -> UInt64:
    """qh_hashridge_find: the ridge of hashtable matching ridge without vertex/oldvertex, or NULL (*hashslot)."""
    var slotp = out_addr(hashslot)
    store[Int32](slotp, 0)
    zinc_(qh, Zhashridge)
    var hash = gethash(qh, hashsize, ptr(ridge, RIDGE_vertices), hull_dim(qh) - 1, 0, vertex)
    while True:
        var ridgeA = load[UInt64](elem_addr(hashtable, hash))
        if not ridgeA:
            break
        if ridgeA == ridge:
            store[Int32](slotp, -1)
        else:
            zinc_(qh, Zhashridgetest)
            if set_equal_except(ptr(ridge, RIDGE_vertices), vertex, ptr(ridgeA, RIDGE_vertices), oldvertex) != 0:
                return ridgeA
        hash += 1
        if hash == hashsize:
            hash = 0
    if load[Int32](slotp) == 0:
        store[Int32](slotp, hash)
    return 0


def initmergesets(qh: UInt64) raises QhullFailure:
    """qh_initmergesets: creates the temp sets qh.degen_mergeset, qh.vertex_mergeset and qh.facet_mergeset."""
    if ptr(qh, QH_facet_mergeset) or ptr(qh, QH_degen_mergeset) or ptr(qh, QH_vertex_mergeset):
        fprintf(qh, 6386, cptr(ferr(qh)), cformat("qhull internal error (qh_initmergesets): expecting NULL mergesets.  Got qh.facet_mergeset (%p), qh.degen_mergeset (%p), qh.vertex_mergeset (%p)\n"), cptr(ptr(qh, QH_facet_mergeset)), cptr(ptr(qh, QH_degen_mergeset)), cptr(ptr(qh, QH_vertex_mergeset)))
        errexit(qh, qh_ERRqhull)
    set_ptr(qh, QH_degen_mergeset, set_temp(qh, i32(qh, QH_TEMPsize)))
    set_ptr(qh, QH_vertex_mergeset, set_temp(qh, i32(qh, QH_TEMPsize)))
    set_ptr(qh, QH_facet_mergeset, set_temp(qh, i32(qh, QH_TEMPsize)))


def makeridges(qh: UInt64, facet: UInt64) raises QhullFailure:
    """qh_makeridges: creates the explicit ridges of a simplicial facet (deletes qh_MERGEridge neighbors)."""
    if not flag(facet, FACET_simplicial_BIT):
        return
    if tracing(qh, 4):
        fprintf(qh, 4027, cptr(ferr(qh)), cformat("qh_makeridges: make ridges for f%d\n"), Int32(facet_id(facet)))
    set_flag(facet, FACET_simplicial_BIT, False)
    var mergeridge = False
    var neighbors = ptr(facet, FACET_neighbors)
    var np = first_(neighbors)
    while np and load[UInt64](np):
        var neighbor = load[UInt64](np)
        np += 8
        if neighbor == qh_MERGEridge:
            mergeridge = True
        else:
            set_flag(neighbor, FACET_seen_BIT, False)
    var rp = first_(ptr(facet, FACET_ridges))
    while rp and load[UInt64](rp):
        set_flag(otherfacet_(load[UInt64](rp), facet), FACET_seen_BIT, True)
        rp += 8
    var neighbor_n = set_size(qh, neighbors)
    for neighbor_i in range(Int(neighbor_n)):
        var neighbor = load[UInt64](first_(neighbors) + UInt64(8 * neighbor_i))
        if neighbor == qh_MERGEridge:
            continue
        elif not flag(neighbor, FACET_seen_BIT):
            var ridge = newridge(qh)
            set_ptr(ridge, RIDGE_vertices,
                    set_new_delnthsorted(qh, ptr(facet, FACET_vertices), hull_dim(qh), Int32(neighbor_i), 0))
            var toporient = flag(facet, FACET_toporient_BIT) != ((neighbor_i & 1) != 0)
            if toporient:
                set_ptr(ridge, RIDGE_top, facet)
                set_ptr(ridge, RIDGE_bottom, neighbor)
                set_flag(ridge, RIDGE_simplicialtop_BIT, True)
                set_flag(ridge, RIDGE_simplicialbot_BIT, flag(neighbor, FACET_simplicial_BIT))
            else:
                set_ptr(ridge, RIDGE_top, neighbor)
                set_ptr(ridge, RIDGE_bottom, facet)
                set_flag(ridge, RIDGE_simplicialtop_BIT, flag(neighbor, FACET_simplicial_BIT))
                set_flag(ridge, RIDGE_simplicialbot_BIT, True)
            if flag(facet, FACET_tested_BIT) and not mergeridge:
                set_flag(ridge, RIDGE_tested_BIT, True)
            set_append(qh, out_at[UInt64](facet + UInt64(FACET_ridges)), ridge)
            if tracing(qh, 5):
                fprintf(qh, 5005, cptr(ferr(qh)), cformat("makeridges: appended r%d to ridges for f%d.  Next is ridges for neighbor f%d\n"), Int32(ridge_id(ridge)), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            set_append(qh, out_at[UInt64](neighbor + UInt64(FACET_ridges)), ridge)
            if u32(qh, QH_ridge_id) == u32(qh, QH_traceridge_id):
                set_ptr(qh, QH_traceridge, ridge)
    if mergeridge:
        while set_del(ptr(facet, FACET_neighbors), qh_MERGEridge):
            pass


def mark_dupridges(qh: UInt64, facetlist: UInt64, allmerges: UInt32) raises QhullFailure:
    """qh_mark_dupridges: appends MRGdupridge merges for facets with qh_MERGEridge neighbors."""
    var nummerge = 0
    if tracing(qh, 4):
        fprintf(qh, 4028, cptr(ferr(qh)), cformat("qh_mark_dupridges: identify dupridges in facetlist f%d, allmerges? %d\n"), Int32(facet_id(facetlist)), Int32(allmerges))
    var facet = facetlist
    while facet and ptr(facet, FACET_next):
        set_flag(facet, FACET_mergeridge2_BIT, False)
        set_flag(facet, FACET_mergeridge_BIT, False)
        facet = ptr(facet, FACET_next)
    facet = facetlist
    while facet and ptr(facet, FACET_next):
        if flag(facet, FACET_dupridge_BIT):
            var np = first_(ptr(facet, FACET_neighbors))
            while np and load[UInt64](np):
                var neighbor = load[UInt64](np)
                np += 8
                if neighbor == qh_MERGEridge:
                    set_flag(facet, FACET_mergeridge_BIT, True)
                    continue
                if flag(neighbor, FACET_dupridge_BIT):
                    if set_in(ptr(neighbor, FACET_neighbors), facet) == 0:
                        appendmergeset(qh, facet, neighbor, MRGdupridge, 0.0, 1.0)
                        set_flag(facet, FACET_mergeridge2_BIT, True)
                        set_flag(facet, FACET_mergeridge_BIT, True)
                        nummerge += 1
                    elif set_equal(ptr(facet, FACET_vertices), ptr(neighbor, FACET_vertices)) != 0:
                        if tracing(qh, 3):
                            fprintf(qh, 3043, cptr(ferr(qh)), cformat("qh_mark_dupridges): dupridge due to duplicate vertices for subridges f%d and f%d\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
                        appendmergeset(qh, facet, neighbor, MRGdupridge, 0.0, 1.0)
                        set_flag(facet, FACET_mergeridge2_BIT, True)
                        set_flag(facet, FACET_mergeridge_BIT, True)
                        nummerge += 1
                        break
        facet = ptr(facet, FACET_next)
    if nummerge == 0:
        return
    if allmerges == 0:
        if tracing(qh, 1):
            fprintf(qh, 1012, cptr(ferr(qh)), cformat("qh_mark_dupridges: found %d duplicated ridges (MRGdupridge) for qh_getpinchedmerges\n"), Int32(nummerge))
        return
    if tracing(qh, 1):
        fprintf(qh, 1048, cptr(ferr(qh)), cformat("qh_mark_dupridges: found %d duplicated ridges (MRGdupridge) for qh_premerge.  Prepare facets for merging\n"), Int32(nummerge))
    facet = facetlist
    while facet and ptr(facet, FACET_next):
        if flag(facet, FACET_mergeridge_BIT) and not flag(facet, FACET_mergeridge2_BIT):
            makeridges(qh, facet)
        facet = ptr(facet, FACET_next)
    if tracing(qh, 3):
        fprintf(qh, 3075, cptr(ferr(qh)), cformat("qh_mark_dupridges: restore missing neighbors and ridges due to qh_MERGEridge\n"))
    var mp = first_(ptr(qh, QH_facet_mergeset))
    while mp and load[UInt64](mp):
        var merge = load[UInt64](mp)
        mp += 8
        if i32(merge, MERGE_mergetype) == MRGdupridge:
            var f1 = ptr(merge, MERGE_facet1)
            var f2 = ptr(merge, MERGE_facet2)
            if flag(f2, FACET_mergeridge2_BIT) and set_in(ptr(f2, FACET_neighbors), f1) != 0:
                fprintf(qh, 6361, cptr(ferr(qh)), cformat("qhull topological error (qh_mark_dupridges): multiple dupridges for f%d and f%d, including reverse\n"), Int32(facet_id(f1)), Int32(facet_id(f2)))
                errexit2(qh, qh_ERRtopology, f1, f2)
            else:
                set_append(qh, out_at[UInt64](f2 + UInt64(FACET_neighbors)), f1)
            makeridges(qh, f1)


def ridges_samevertices(ridge: UInt64, ridgeA: UInt64, last: Int) -> Bool:
    """True if the middle vertices 1..last-1 of ridge and ridgeA agree (first and last checked by the caller)."""
    var a = first_(ptr(ridge, RIDGE_vertices))
    var b = first_(ptr(ridgeA, RIDGE_vertices))
    for k in range(1, last):
        if load[UInt64](a + UInt64(8 * k)) != load[UInt64](b + UInt64(8 * k)):
            return False
    return True


def maybe_duplicateridge(qh: UInt64, ridgeA: UInt64) raises QhullFailure:
    """qh_maybe_duplicateridge: adds MRGvertices if a neighbor has another ridge with the same vertices."""
    if hull_dim(qh) < 3:
        return
    var last = Int(hull_dim(qh)) - 2
    var pinched = Array[UInt64, 1](fill=0)
    var dist = Array[Float64, 1](fill=0)
    var neighbor = ptr(ridgeA, RIDGE_top)
    for i in range(2):
        if i == 1:
            neighbor = ptr(ridgeA, RIDGE_bottom)
        if not flag(neighbor, FACET_simplicial_BIT) and bits(neighbor, FACET_nummerge_BIT, FACET_nummerge_WIDTH) > 0:
            var rp = first_(ptr(neighbor, FACET_ridges))
            while rp and load[UInt64](rp):
                var ridge = load[UInt64](rp)
                rp += 8
                var va = first_(ptr(ridge, RIDGE_vertices))
                var vb = first_(ptr(ridgeA, RIDGE_vertices))
                if ridge != ridgeA and load[UInt64](va) == load[UInt64](vb):
                    if load[UInt64](va + UInt64(8 * last)) == load[UInt64](vb + UInt64(8 * last)):
                        if ridges_samevertices(ridge, ridgeA, last):
                            var vertex = findbest_ridgevertex(qh, ridge, out_ptr(pinched), out_ptr(dist))
                            if tracing(qh, 2):
                                fprintf(qh, 2069, cptr(ferr(qh)), cformat("qh_maybe_duplicateridge: will merge v%d into v%d (dist %2.2g) due to duplicate ridges r%d/r%d with the same vertices.  mergevertex set\n"), Int32(vertex_id(pinched[0])), Int32(vertex_id(vertex)), Float64(dist[0]), Int32(ridge_id(ridgeA)), Int32(ridge_id(ridge)))
                            appendvertexmerge(qh, pinched[0], vertex, MRGvertices, dist[0], ridgeA, ridge)
                            set_flag(ridge, RIDGE_mergevertex_BIT, True)
                            set_flag(ridgeA, RIDGE_mergevertex_BIT, True)


def willmerge_(f: UInt64) -> Bool:
    return flag(f, FACET_degenerate_BIT) or flag(f, FACET_redundant_BIT) or flag(f, FACET_dupridge_BIT) or flag(f, FACET_flipped_BIT)


def maybe_duplicateridges(qh: UInt64, facet: UInt64) raises QhullFailure:
    """qh_maybe_duplicateridges: if Q17, adds MRGvertices for ridge pairs of facet with the same vertices."""
    if hull_dim(qh) < 3 or u32(qh, QH_CHECKduplicates) == 0:
        return
    var last_v = Int(hull_dim(qh)) - 2
    var pinched = Array[UInt64, 1](fill=0)
    var dist = Array[Float64, 1](fill=0)
    var ridges = ptr(facet, FACET_ridges)
    var ridge_n = Int(set_size(qh, ridges))
    for ridge_i in range(ridge_n):
        var ridge = load[UInt64](first_(ridges) + UInt64(8 * ridge_i))
        if willmerge_(otherfacet_(ridge, facet)):
            continue
        for i in range(ridge_i + 1, ridge_n):
            var ridge2 = load[UInt64](first_(ridges) + UInt64(8 * i))
            if willmerge_(otherfacet_(ridge2, facet)):
                continue
            var va = first_(ptr(ridge, RIDGE_vertices))
            var vb = first_(ptr(ridge2, RIDGE_vertices))
            if load[UInt64](va + UInt64(8 * last_v)) == load[UInt64](vb + UInt64(8 * last_v)):
                if load[UInt64](va) == load[UInt64](vb):
                    if ridges_samevertices(ridge, ridge2, last_v):
                        var vertex = findbest_ridgevertex(qh, ridge, out_ptr(pinched), out_ptr(dist))
                        if ptr(ridge, RIDGE_top) == ptr(ridge2, RIDGE_bottom) and ptr(ridge, RIDGE_bottom) == ptr(ridge2, RIDGE_top):
                            if tracing(qh, 2):
                                fprintf(qh, 2088, cptr(ferr(qh)), cformat("qh_maybe_duplicateridges: will merge v%d into v%d (dist %2.2g) due to opposite oriented ridges r%d/r%d for f%d and f%d\n"), Int32(vertex_id(pinched[0])), Int32(vertex_id(vertex)), Float64(dist[0]), Int32(ridge_id(ridge)), Int32(ridge_id(ridge2)), Int32(facet_id(ptr(ridge, RIDGE_top))), Int32(facet_id(ptr(ridge, RIDGE_bottom))))
                        else:
                            if tracing(qh, 2):
                                fprintf(qh, 2083, cptr(ferr(qh)), cformat("qh_maybe_duplicateridges: will merge v%d into v%d (dist %2.2g) due to duplicate ridges with the same vertices r%d/r%d in merged facet f%d\n"), Int32(vertex_id(pinched[0])), Int32(vertex_id(vertex)), Float64(dist[0]), Int32(ridge_id(ridge)), Int32(ridge_id(ridge2)), Int32(facet_id(facet)))
                        appendvertexmerge(qh, pinched[0], vertex, MRGvertices, dist[0], ridge, ridge2)
                        set_flag(ridge, RIDGE_mergevertex_BIT, True)
                        set_flag(ridge2, RIDGE_mergevertex_BIT, True)


def maydropneighbor(qh: UInt64, facet: UInt64) raises QhullFailure:
    """qh_maydropneighbor: drops neighbors of facet without a ridge; appends degenerate facets (MRGdegen)."""
    var visit = next_visit_id(qh)
    if tracing(qh, 4):
        fprintf(qh, 4029, cptr(ferr(qh)), cformat("qh_maydropneighbor: test f%d for no ridges to a neighbor\n"), Int32(facet_id(facet)))
    if flag(facet, FACET_simplicial_BIT):
        fprintf(qh, 6278, cptr(ferr(qh)), cformat("qhull internal error (qh_maydropneighbor): not valid for simplicial f%d while adding furthest p%d\n"), Int32(facet_id(facet)), Int32(i32(qh, QH_furthest_id)))
        errexit(qh, qh_ERRqhull, facet)
    var rp = first_(ptr(facet, FACET_ridges))
    while rp and load[UInt64](rp):
        var ridge = load[UInt64](rp)
        set_u32(ptr(ridge, RIDGE_top), FACET_visitid, visit)
        set_u32(ptr(ridge, RIDGE_bottom), FACET_visitid, visit)
        rp += 8
    var np = first_(ptr(facet, FACET_neighbors))
    while np and load[UInt64](np):
        var neighbor = load[UInt64](np)
        if flag(neighbor, FACET_visible_BIT):
            fprintf(qh, 6358, cptr(ferr(qh)), cformat("qhull internal error (qh_maydropneighbor): facet f%d has deleted neighbor f%d (qh.visible_list)\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            errexit2(qh, qh_ERRqhull, facet, neighbor)
        if u32(neighbor, FACET_visitid) != visit:
            if tracing(qh, 2):
                fprintf(qh, 2104, cptr(ferr(qh)), cformat("qh_maydropneighbor: facets f%d and f%d are no longer neighbors while adding furthest p%d\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)), Int32(i32(qh, QH_furthest_id)))
            if flag(neighbor, FACET_simplicial_BIT):
                fprintf(qh, 6280, cptr(ferr(qh)), cformat("qhull internal error (qh_maydropneighbor): not valid for simplicial neighbor f%d of f%d while adding furthest p%d\n"), Int32(facet_id(neighbor)), Int32(facet_id(facet)), Int32(i32(qh, QH_furthest_id)))
                errexit2(qh, qh_ERRqhull, neighbor, facet)
            zinc_(qh, Zdropneighbor)
            _ = set_del(ptr(neighbor, FACET_neighbors), facet)
            if set_size(qh, ptr(neighbor, FACET_neighbors)) < hull_dim(qh):
                zinc_(qh, Zdropdegen)
                appendmergeset(qh, neighbor, neighbor, MRGdegen, 0.0, ANGLEnone)
                if tracing(qh, 2):
                    fprintf(qh, 2023, cptr(ferr(qh)), cformat("qh_maydropneighbors: f%d is degenerate.\n"), Int32(facet_id(neighbor)))
            _ = set_del(ptr(facet, FACET_neighbors), neighbor)
            continue
        np += 8
    if set_size(qh, ptr(facet, FACET_neighbors)) < hull_dim(qh):
        zinc_(qh, Zdropdegen)
        appendmergeset(qh, facet, facet, MRGdegen, 0.0, ANGLEnone)
        if tracing(qh, 2):
            fprintf(qh, 2024, cptr(ferr(qh)), cformat("qh_maydropneighbors: f%d is degenerate.\n"), Int32(facet_id(facet)))


def merge_degenredundant(qh: UInt64) raises QhullFailure -> Int32:
    """qh_merge_degenredundant: merges all degenerate, redundant and mirror facets of qh.degen_mergeset."""
    var nummerges: Int32 = 0
    var dist = Array[Float64, 1](fill=0)
    var mindist = Array[Float64, 1](fill=0)
    var maxdist = Array[Float64, 1](fill=0)
    if tracing(qh, 2):
        fprintf(qh, 2095, cptr(ferr(qh)), cformat("qh_merge_degenredundant: merge %d degenerate, redundant, and mirror facets\n"), Int32(set_size(qh, ptr(qh, QH_degen_mergeset))))
    var mergedfacets = Array[UInt64, 1](fill=set_temp(qh, i32(qh, QH_TEMPsize)))
    while True:
        var merge = set_dellast(ptr(qh, QH_degen_mergeset))
        if not merge:
            break
        var facet1 = ptr(merge, MERGE_facet1)
        var facet2 = ptr(merge, MERGE_facet2)
        var mergetype = i32(merge, MERGE_mergetype)
        mem_free(qh, merge, Int32(MERGE_SIZE))
        if flag(facet1, FACET_visible_BIT):
            continue
        set_flag(facet1, FACET_degenerate_BIT, False)
        set_flag(facet1, FACET_redundant_BIT, False)
        trace_merge_start(qh)
        if mergetype == MRGredundant:
            zinc_(qh, Zredundant)
            var facet3 = getreplacement(qh, facet2)
            if not facet3:
                fprintf(qh, 6097, cptr(ferr(qh)), cformat("qhull internal error (qh_merge_degenredunant): f%d is redundant but visible f%d has no replacement\n"), Int32(facet_id(facet1)), Int32(getid_(facet2)))
                errexit2(qh, qh_ERRqhull, facet1, facet2)
            _ = set_unique(qh, out_ptr(mergedfacets), facet3)
            if facet1 == facet3:
                continue
            if tracing(qh, 2):
                fprintf(qh, 2025, cptr(ferr(qh)), cformat("qh_merge_degenredundant: merge redundant f%d into f%d (arg f%d)\n"), Int32(facet_id(facet1)), Int32(facet_id(facet3)), Int32(facet_id(facet2)))
            mergefacet(qh, facet1, facet3, mergetype, out_at[Float64](0), out_at[Float64](0), bool_u32(not MERGEapex))
            nummerges += 1
        else:
            var size = set_size(qh, ptr(facet1, FACET_neighbors))
            if size == 0:
                zinc_(qh, Zdelfacetdup)
                if tracing(qh, 2):
                    fprintf(qh, 2026, cptr(ferr(qh)), cformat("qh_merge_degenredundant: facet f%d has no neighbors.  Deleted\n"), Int32(facet_id(facet1)))
                willdelete(qh, facet1, 0)
                var vp = first_(ptr(facet1, FACET_vertices))
                while vp and load[UInt64](vp):
                    var vertex = load[UInt64](vp)
                    vp += 8
                    _ = set_del(ptr(vertex, VERTEX_neighbors), facet1)
                    if not load[UInt64](first_(ptr(vertex, VERTEX_neighbors))):
                        zinc_(qh, Zdegenvertex)
                        if tracing(qh, 2):
                            fprintf(qh, 2027, cptr(ferr(qh)), cformat("qh_merge_degenredundant: deleted v%d because f%d has no neighbors\n"), Int32(vertex_id(vertex)), Int32(facet_id(facet1)))
                        set_flag(vertex, VERTEX_deleted_BIT, True)
                        set_append(qh, qh_field(qh, QH_del_vertices), vertex)
                nummerges += 1
            elif size < hull_dim(qh):
                var bestneighbor = findbestneighbor(qh, facet1, out_ptr(dist), out_ptr(mindist), out_ptr(maxdist))
                if tracing(qh, 2):
                    fprintf(qh, 2028, cptr(ferr(qh)), cformat("qh_merge_degenredundant: facet f%d has %d neighbors, merge into f%d dist %2.2g\n"), Int32(facet_id(facet1)), Int32(size), Int32(facet_id(bestneighbor)), Float64(dist[0]))
                mergefacet(qh, facet1, bestneighbor, mergetype, out_ptr(mindist), out_ptr(maxdist),
                           bool_u32(not MERGEapex))
                nummerges += 1
                if u32(qh, QH_PRINTstatistics) != 0:
                    zinc_(qh, Zdegen)
                    wadd_(qh, Wdegentot, dist[0])
                    wmax_(qh, Wdegenmax, dist[0])
    set_tempfree(qh, out_ptr(mergedfacets))
    return nummerges


def merge_nonconvex(qh: UInt64, facet1_in: UInt64, facet2_in: UInt64, mergetype: Int32) raises QhullFailure:
    """qh_merge_nonconvex: removes a non-convex ridge by merging the nearer facet into its best neighbor."""
    var facet1 = facet1_in
    var facet2 = facet2_in
    var dist = Array[Float64, 1](fill=0)
    var mindist = Array[Float64, 1](fill=0)
    var maxdist = Array[Float64, 1](fill=0)
    var dist2 = Array[Float64, 1](fill=0)
    var mindist2 = Array[Float64, 1](fill=0)
    var maxdist2 = Array[Float64, 1](fill=0)
    if mergetype < MRGcoplanar or mergetype > MRGconcavecoplanar:
        fprintf(qh, 6398, cptr(ferr(qh)), cformat("qhull internal error (qh_merge_nonconvex): expecting mergetype MRGcoplanar..MRGconcavecoplanar.  Got merge f%d and f%d type %d\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype))
        errexit2(qh, qh_ERRqhull, facet1, facet2)
    trace_merge_start(qh)
    if tracing(qh, 3):
        fprintf(qh, 3003, cptr(ferr(qh)), cformat("qh_merge_nonconvex: merge #%d for f%d and f%d type %d\n"), Int32(zval_(qh, Ztotmerge) + 1), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype))
    var bestfacet: UInt64
    if not flag(facet1, FACET_newfacet_BIT):
        bestfacet = facet2
        facet2 = facet1
        facet1 = bestfacet
    else:
        bestfacet = facet1
    var bestneighbor = findbestneighbor(qh, bestfacet, out_ptr(dist), out_ptr(mindist), out_ptr(maxdist))
    var neighbor = findbestneighbor(qh, facet2, out_ptr(dist2), out_ptr(mindist2), out_ptr(maxdist2))
    var merging: UInt64
    var merged: UInt64
    if dist[0] < dist2[0]:
        merging = bestfacet
        merged = bestneighbor
    elif u32(qh, QH_AVOIDold) != 0 and not flag(facet2, FACET_newfacet_BIT) and (
        (mindist[0] >= -f64(qh, QH_MAXcoplanar) and maxdist[0] <= f64(qh, QH_max_outside))
        or dist[0] * 1.5 < dist2[0]
    ):
        zinc_(qh, Zavoidold)
        wadd_(qh, Wavoidoldtot, dist[0])
        wmax_(qh, Wavoidoldmax, dist[0])
        if tracing(qh, 2):
            fprintf(qh, 2029, cptr(ferr(qh)), cformat("qh_merge_nonconvex: avoid merging old facet f%d dist %2.2g.  Use f%d dist %2.2g instead\n"), Int32(facet_id(facet2)), Float64(dist2[0]), Int32(facet_id(facet1)), Float64(dist2[0]))
        merging = bestfacet
        merged = bestneighbor
    else:
        merging = facet2
        merged = neighbor
        dist[0] = dist2[0]
        mindist[0] = mindist2[0]
        maxdist[0] = maxdist2[0]
    mergefacet(qh, merging, merged, mergetype, out_ptr(mindist), out_ptr(maxdist), bool_u32(not MERGEapex))
    if u32(qh, QH_PRINTstatistics) != 0:
        if mergetype == MRGanglecoplanar:
            zinc_(qh, Zacoplanar)
            wadd_(qh, Wacoplanartot, dist[0])
            wmax_(qh, Wacoplanarmax, dist[0])
        elif mergetype == MRGconcave:
            zinc_(qh, Zconcave)
            wadd_(qh, Wconcavetot, dist[0])
            wmax_(qh, Wconcavemax, dist[0])
        elif mergetype == MRGconcavecoplanar:
            zinc_(qh, Zconcavecoplanar)
            wadd_(qh, Wconcavecoplanartot, dist[0])
            wmax_(qh, Wconcavecoplanarmax, dist[0])
        else:
            zinc_(qh, Zcoplanar)
            wadd_(qh, Wcoplanartot, dist[0])
            wmax_(qh, Wcoplanarmax, dist[0])


def merge_pinchedvertices(qh: UInt64, apexpointid: Int32) raises QhullFailure:
    """qh_merge_pinchedvertices: merges the pinched vertices of qh.vertex_mergeset, one at a time."""
    var firstmerge = True
    vertexneighbors(qh)
    if ptr(qh, QH_visible_list) or ptr(qh, QH_newfacet_list) or ptr(qh, QH_newvertex_list):
        fprintf(qh, 6402, cptr(ferr(qh)), cformat("qhull internal error (qh_merge_pinchedvertices): qh.visible_list (f%d), newfacet_list (f%d), or newvertex_list (v%d) not empty\n"), Int32(getid_(ptr(qh, QH_visible_list))), Int32(getid_(ptr(qh, QH_newfacet_list))), Int32(getid_(ptr(qh, QH_newvertex_list))))
        errexit(qh, qh_ERRqhull)
    set_ptr(qh, QH_newfacet_list, ptr(qh, QH_facet_tail))
    set_ptr(qh, QH_visible_list, ptr(qh, QH_facet_tail))
    set_ptr(qh, QH_newvertex_list, ptr(qh, QH_vertex_tail))
    set_u32(qh, QH_isRenameVertex, 1)
    while True:
        var merge = next_vertexmerge(qh)
        if not merge:
            break
        trace_merge_start(qh)
        if i32(merge, MERGE_mergetype) == MRGsubridge:
            zinc_(qh, Zpinchedvertex)
            if tracing(qh, 1):
                fprintf(qh, 1050, cptr(ferr(qh)), cformat("qh_merge_pinchedvertices: merge one of %d pinched vertices before adding apex p%d.  Try to resolve duplicate ridges in newfacets\n"), Int32(set_size(qh, ptr(qh, QH_vertex_mergeset)) + 1), Int32(apexpointid))
            remove_mergetype(qh, ptr(qh, QH_vertex_mergeset), MRGsubridge)
        else:
            zinc_(qh, Zpinchduplicate)
            if firstmerge:
                if tracing(qh, 1):
                    fprintf(qh, 1056, cptr(ferr(qh)), cformat("qh_merge_pinchedvertices: merge %d pinched vertices from dupridges in merged facets, apex p%d\n"), Int32(set_size(qh, ptr(qh, QH_vertex_mergeset)) + 1), Int32(apexpointid))
            firstmerge = False
        var vertex = ptr(merge, MERGE_vertex1)
        var vertex2 = ptr(merge, MERGE_vertex2)
        var dist = f64(merge, MERGE_distance)
        mem_free(qh, merge, Int32(MERGE_SIZE))
        rename_adjacentvertex(qh, vertex, vertex2, dist)
        if i32(qh, QH_IStracing) >= 2:
            var mp = first_(ptr(qh, QH_degen_mergeset))
            while mp and load[UInt64](mp):
                var mergeA = load[UInt64](mp)
                mp += 8
                if i32(mergeA, MERGE_mergetype) == MRGdegen:
                    fprintf(qh, 2072, cptr(ferr(qh)), cformat("qh_merge_pinchedvertices: merge degenerate f%d into an adjacent facet\n"), Int32(facet_id(ptr(mergeA, MERGE_facet1))))
                else:
                    fprintf(qh, 2084, cptr(ferr(qh)), cformat("qh_merge_pinchedvertices: merge f%d into f%d mergeType %d\n"), Int32(facet_id(ptr(mergeA, MERGE_facet1))), Int32(facet_id(ptr(mergeA, MERGE_facet2))), Int32(i32(mergeA, MERGE_mergetype)))
        _ = merge_degenredundant(qh)
    set_u32(qh, QH_isRenameVertex, 0)


def merge_twisted(qh: UInt64, facet1: UInt64, facet2: UInt64) raises QhullFailure:
    """qh_merge_twisted: removes a twisted ridge by merging the nearer facet into its best neighbor, or errors."""
    var dist = Array[Float64, 1](fill=0)
    var mindist = Array[Float64, 1](fill=0)
    var maxdist = Array[Float64, 1](fill=0)
    var dist2 = Array[Float64, 1](fill=0)
    var mindist2 = Array[Float64, 1](fill=0)
    var maxdist2 = Array[Float64, 1](fill=0)
    trace_merge_start(qh)
    if tracing(qh, 3):
        fprintf(qh, 3050, cptr(ferr(qh)), cformat("qh_merge_twisted: merge #%d for twisted f%d and f%d\n"), Int32(zval_(qh, Ztotmerge) + 1), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
    var neighbor = findbestneighbor(qh, facet1, out_ptr(dist), out_ptr(mindist), out_ptr(maxdist))
    var neighbor2 = findbestneighbor(qh, facet2, out_ptr(dist2), out_ptr(mindist2), out_ptr(maxdist2))
    var mintwisted = RATIOtwisted * f64(qh, QH_ONEmerge)
    mintwisted = fmax_(mintwisted, f64(facet1, FACET_maxoutside))
    mintwisted = fmax_(mintwisted, f64(facet2, FACET_maxoutside))
    if dist[0] > mintwisted and dist2[0] > mintwisted:
        var bestvertex = Array[UInt64, 1](fill=0)
        var bestpinched = Array[UInt64, 1](fill=0)
        var bestdist = vertex_bestdist2(qh, ptr(facet1, FACET_vertices), out_ptr(bestvertex), out_ptr(bestpinched))
        if bestdist > mintwisted:
            fprintf(qh, 6417, cptr(ferr(qh)), cformat("qhull precision error (qh_merge_twisted): twisted facet f%d does not contain pinched vertices.  Too wide to merge into neighbor.  mindist %2.2g maxdist %2.2g vertexdist %2.2g maxpinched %2.2g neighbor f%d mindist %2.2g maxdist %2.2g\n"), Int32(facet_id(facet1)), Float64(mindist[0]), Float64(maxdist[0]), Float64(bestdist), Float64(mintwisted), Int32(facet_id(facet2)), Float64(mindist2[0]), Float64(maxdist2[0]))
        else:
            fprintf(qh, 6418, cptr(ferr(qh)), cformat("qhull precision error (qh_merge_twisted): twisted facet f%d with pinched vertices.  Could merge vertices, but too wide to merge into neighbor.   mindist %2.2g maxdist %2.2g vertexdist %2.2g neighbor f%d mindist %2.2g maxdist %2.2g\n"), Int32(facet_id(facet1)), Float64(mindist[0]), Float64(maxdist[0]), Float64(bestdist), Int32(facet_id(facet2)), Float64(mindist2[0]), Float64(maxdist2[0]))
        errexit2(qh, qh_ERRwide, facet1, facet2)
    var merging: UInt64
    var merged: UInt64
    if dist[0] < dist2[0]:
        merging = facet1
        merged = neighbor
    else:
        merging = facet2
        merged = neighbor2
        dist[0] = dist2[0]
        mindist[0] = mindist2[0]
        maxdist[0] = maxdist2[0]
    mergefacet(qh, merging, merged, MRGtwisted, out_ptr(mindist), out_ptr(maxdist), bool_u32(not MERGEapex))
    zinc_(qh, Ztwisted)
    wadd_(qh, Wtwistedtot, dist[0])
    wmax_(qh, Wtwistedmax, dist[0])


def mergecycle(qh: UInt64, samecycle: UInt64, newfacet: UInt64) raises QhullFailure:
    """qh_mergecycle: merges the cycle of facets at samecycle into the horizon facet newfacet."""
    var traceonce = False
    var tracerestore: Int32 = 0
    zinc_(qh, Ztotmerge)
    if i32(qh, QH_REPORTfreq2) != 0 and u32(qh, QH_POSTmerging) != 0:
        if zval_(qh, Ztotmerge) > i32(qh, QH_mergereport) + i32(qh, QH_REPORTfreq2):
            tracemerging(qh)
    if i32(qh, QH_TRACEmerge) == zval_(qh, Ztotmerge):
        set_i32(qh, QH_IStracing, i32(qh, QH_TRACElevel))
        set_i32(qh, QHMEM_ISTRACING, i32(qh, QH_TRACElevel))
    if tracing(qh, 2):
        fprintf(qh, 2030, cptr(ferr(qh)), cformat("qh_mergecycle: merge #%d for facets from cycle f%d into coplanar horizon f%d\n"), Int32(zval_(qh, Ztotmerge)), Int32(facet_id(samecycle)), Int32(facet_id(newfacet)))
    if newfacet == ptr(qh, QH_tracefacet):
        tracerestore = i32(qh, QH_IStracing)
        set_i32(qh, QH_IStracing, 4)
        fprintf(qh, 8068, cptr(ferr(qh)), cformat("qh_mergecycle: ========= trace merge %d of samecycle %d into trace f%d, furthest is p%d\n"), Int32(zval_(qh, Ztotmerge)), Int32(facet_id(samecycle)), Int32(facet_id(newfacet)), Int32(i32(qh, QH_furthest_id)))
        traceonce = True
    if i32(qh, QH_IStracing) >= 4:
        fprintf(qh, 8069, cptr(ferr(qh)), cformat("  same cycle:"))
        var same = ptr(samecycle, FACET_f)
        while same:
            fprintf(qh, 8070, cptr(ferr(qh)), cformat(" f%d"), Int32(facet_id(same)))
            same = 0 if same == samecycle else ptr(same, FACET_f)
        fprintf(qh, 8071, cptr(ferr(qh)), cformat("\n"))
    if i32(qh, QH_IStracing) >= 4:
        errprint(qh, cstr("MERGING CYCLE"), samecycle, newfacet, 0, 0)
    if flag(newfacet, FACET_tricoplanar_BIT):
        if u32(qh, QH_TRInormals) == 0:
            fprintf(qh, 6224, cptr(ferr(qh)), cformat("qhull internal error (qh_mergecycle): does not work for tricoplanar facets.  Use option 'Q11'\n"))
            errexit(qh, qh_ERRqhull, newfacet)
        set_flag(newfacet, FACET_tricoplanar_BIT, False)
        set_flag(newfacet, FACET_keepcentrum_BIT, False)
    if u32(qh, QH_CHECKfrequently) != 0:
        checkdelridge(qh)
    if u32(qh, QH_VERTEXneighbors) == 0:
        vertexneighbors(qh)
    var apex = load[UInt64](first_(ptr(samecycle, FACET_vertices)))
    makeridges(qh, newfacet)
    mergecycle_neighbors(qh, samecycle, newfacet)
    mergecycle_ridges(qh, samecycle, newfacet)
    mergecycle_vneighbors(qh, samecycle, newfacet)
    if load[UInt64](first_(ptr(newfacet, FACET_vertices))) != apex:
        set_addnth(qh, qh_field(newfacet, FACET_vertices), 0, apex)
    if not flag(newfacet, FACET_newfacet_BIT):
        newvertices(qh, ptr(newfacet, FACET_vertices))
    mergecycle_facets(qh, samecycle, newfacet)
    tracemerge(qh, samecycle, newfacet, MRGcoplanarhorizon)
    if traceonce:
        fprintf(qh, 8072, cptr(ferr(qh)), cformat("qh_mergecycle: end of trace facet\n"))
        set_i32(qh, QH_IStracing, tracerestore)


def mergecycle_all(qh: UInt64, facetlist: UInt64, wasmerge: BoolOut) raises QhullFailure:
    """qh_mergecycle_all: merges all samecycles of coplanar new facets into their horizon facets."""
    var cycles = 0
    var total = 0
    var numdegen: Int32 = 0
    if tracing(qh, 2):
        fprintf(qh, 2031, cptr(ferr(qh)), cformat("qh_mergecycle_all: merge new facets into coplanar horizon facets.  Bulk merge a cycle of facets with the same horizon facet\n"))
    var facet = facetlist
    while facet:
        var nextfacet = ptr(facet, FACET_next)
        if not nextfacet:
            break
        if ptr(facet, FACET_normal):
            facet = nextfacet
            continue
        if not flag(facet, FACET_mergehorizon_BIT):
            fprintf(qh, 6225, cptr(ferr(qh)), cformat("qhull internal error (qh_mergecycle_all): f%d without normal\n"), Int32(facet_id(facet)))
            errexit(qh, qh_ERRqhull, facet)
        var horizon = load[UInt64](first_(ptr(facet, FACET_neighbors)))
        if ptr(facet, FACET_f) == facet:
            trace_merge_start(qh)
            zinc_(qh, Zonehorizon)
            var apex = load[UInt64](first_(ptr(facet, FACET_vertices)))
            var vp = first_(ptr(facet, FACET_vertices))
            while vp and load[UInt64](vp):
                var vertex = load[UInt64](vp)
                vp += 8
                if vertex != apex:
                    set_flag(vertex, VERTEX_delridge_BIT, True)
            set_ptr(horizon, FACET_f, 0)
            mergefacet(qh, facet, horizon, MRGcoplanarhorizon, out_at[Float64](0), out_at[Float64](0),
                       bool_u32(MERGEapex))
        else:
            var samecycle = facet
            var facets = 0
            var prev = facet
            var same = ptr(facet, FACET_f)
            while same:
                var nextsame = ptr(same, FACET_f)
                if flag(same, FACET_cycledone_BIT) or flag(same, FACET_visible_BIT):
                    infiniteloop(qh, same)
                set_flag(same, FACET_cycledone_BIT, True)
                if ptr(same, FACET_normal):
                    set_ptr(prev, FACET_f, ptr(same, FACET_f))
                    set_ptr(same, FACET_f, 0)
                else:
                    prev = same
                    facets += 1
                same = 0 if same == facet else nextsame
            while nextfacet and flag(nextfacet, FACET_cycledone_BIT):
                nextfacet = ptr(nextfacet, FACET_next)
            set_ptr(horizon, FACET_f, 0)
            mergecycle(qh, samecycle, horizon)
            var nummerge = Int(bits(horizon, FACET_nummerge_BIT, FACET_nummerge_WIDTH)) + facets
            if nummerge > qh_MAXnummerge:
                set_bits(horizon, FACET_nummerge_BIT, FACET_nummerge_WIDTH, UInt32(qh_MAXnummerge))
            else:
                set_bits(horizon, FACET_nummerge_BIT, FACET_nummerge_WIDTH, UInt32(nummerge))
            zinc_(qh, Zcyclehorizon)
            total += facets
            zadd_(qh, Zcyclefacettot, Int32(facets))
            zmax_(qh, Zcyclefacetmax, Int32(facets))
        cycles += 1
        facet = nextfacet
    if cycles != 0:
        var newfacet = ptr(qh, QH_newfacet_list)
        while newfacet and ptr(newfacet, FACET_next):
            if flag(newfacet, FACET_coplanarhorizon_BIT):
                test_redundant_neighbors(qh, newfacet)
                maybe_duplicateridges(qh, newfacet)
                set_flag(newfacet, FACET_coplanarhorizon_BIT, False)
            newfacet = ptr(newfacet, FACET_next)
        numdegen += merge_degenredundant(qh)
        store[UInt32](out_addr(wasmerge), 1)
        if tracing(qh, 1):
            fprintf(qh, 1013, cptr(ferr(qh)), cformat("qh_mergecycle_all: merged %d same cycles or facets into coplanar horizons and %d degenredundant facets\n"), Int32(cycles), Int32(numdegen))


def mergecycle_facets(qh: UInt64, samecycle: UInt64, newfacet: UInt64) raises QhullFailure:
    """qh_mergecycle_facets: finishes the merge of samecycle into newfacet (samecycle to qh.visible_list)."""
    if tracing(qh, 4):
        fprintf(qh, 4030, cptr(ferr(qh)), cformat("qh_mergecycle_facets: make newfacet new and samecycle deleted\n"))
    removefacet(qh, newfacet)
    appendfacet(qh, newfacet)
    set_flag(newfacet, FACET_newfacet_BIT, True)
    set_flag(newfacet, FACET_simplicial_BIT, False)
    set_flag(newfacet, FACET_newmerge_BIT, True)
    var same = ptr(samecycle, FACET_f)
    while same:
        var next = ptr(same, FACET_f)
        willdelete(qh, same, newfacet)
        same = 0 if same == samecycle else next
    if ptr(newfacet, FACET_center) and set_size(qh, ptr(newfacet, FACET_vertices)) <= hull_dim(qh) + MAXnewcentrum:
        mem_free(qh, ptr(newfacet, FACET_center), i32(qh, QH_normal_size))
        set_ptr(newfacet, FACET_center, 0)
    if tracing(qh, 3):
        fprintf(qh, 3004, cptr(ferr(qh)), cformat("qh_mergecycle_facets: merged facets from cycle f%d into f%d\n"), Int32(facet_id(samecycle)), Int32(facet_id(newfacet)))


def mergecycle_neighbors(qh: UInt64, samecycle: UInt64, newfacet: UInt64) raises QhullFailure:
    """qh_mergecycle_neighbors: adds the neighbors of the samecycle facets to newfacet."""
    var delneighbors = 0
    var newneighbors = 0
    var samevisitid = next_visit_id(qh)
    var same = ptr(samecycle, FACET_f)
    while same:
        if u32(same, FACET_visitid) == samevisitid or flag(same, FACET_visible_BIT):
            infiniteloop(qh, samecycle)
        set_u32(same, FACET_visitid, samevisitid)
        same = 0 if same == samecycle else ptr(same, FACET_f)
    var visit = next_visit_id(qh)
    set_u32(newfacet, FACET_visitid, visit)
    if tracing(qh, 4):
        fprintf(qh, 4031, cptr(ferr(qh)), cformat("qh_mergecycle_neighbors: delete shared neighbors from newfacet\n"))
    var np = first_(ptr(newfacet, FACET_neighbors))
    while np and load[UInt64](np):
        var neighbor = load[UInt64](np)
        if u32(neighbor, FACET_visitid) == samevisitid:
            store[UInt64](np, 0)
            delneighbors += 1
        else:
            set_u32(neighbor, FACET_visitid, visit)
        np += 8
    set_compact(qh, ptr(newfacet, FACET_neighbors))
    if tracing(qh, 4):
        fprintf(qh, 4032, cptr(ferr(qh)), cformat("qh_mergecycle_neighbors: update neighbors\n"))
    same = ptr(samecycle, FACET_f)
    while same:
        var sp = first_(ptr(same, FACET_neighbors))
        while sp and load[UInt64](sp):
            var neighbor = load[UInt64](sp)
            sp += 8
            if u32(neighbor, FACET_visitid) == samevisitid:
                continue
            if flag(neighbor, FACET_simplicial_BIT):
                if u32(neighbor, FACET_visitid) != visit:
                    set_append(qh, qh_field(newfacet, FACET_neighbors), neighbor)
                    set_replace(qh, ptr(neighbor, FACET_neighbors), same, newfacet)
                    newneighbors += 1
                    set_u32(neighbor, FACET_visitid, visit)
                    var rp = first_(ptr(neighbor, FACET_ridges))
                    while rp and load[UInt64](rp):
                        var ridge = load[UInt64](rp)
                        rp += 8
                        if ptr(ridge, RIDGE_top) == same:
                            set_ptr(ridge, RIDGE_top, newfacet)
                            break
                        elif ptr(ridge, RIDGE_bottom) == same:
                            set_ptr(ridge, RIDGE_bottom, newfacet)
                            break
                else:
                    makeridges(qh, neighbor)
                    _ = set_del(ptr(neighbor, FACET_neighbors), same)
            else:
                _ = set_del(ptr(neighbor, FACET_neighbors), same)
                if u32(neighbor, FACET_visitid) != visit:
                    set_append(qh, qh_field(neighbor, FACET_neighbors), newfacet)
                    set_append(qh, qh_field(newfacet, FACET_neighbors), neighbor)
                    set_u32(neighbor, FACET_visitid, visit)
                    newneighbors += 1
        same = 0 if same == samecycle else ptr(same, FACET_f)
    if tracing(qh, 2):
        fprintf(qh, 2032, cptr(ferr(qh)), cformat("qh_mergecycle_neighbors: deleted %d neighbors and added %d\n"), Int32(delneighbors), Int32(newneighbors))


def free_ridge(qh: UInt64, ridge: UInt64) raises QhullFailure:
    """Frees ridge and its vertex set (qh_setfree + qh_memfree_), clearing qh.traceridge."""
    if ptr(qh, QH_traceridge) == ridge:
        set_ptr(qh, QH_traceridge, 0)
    set_free(qh, qh_field(ridge, RIDGE_vertices))
    mem_free_quick(qh, ridge, Int32(RIDGE_SIZE))


def mergecycle_ridges(qh: UInt64, samecycle: UInt64, newfacet: UInt64) raises QhullFailure:
    """qh_mergecycle_ridges: adds the ridges of the samecycle facets to newfacet."""
    var numold = 0
    var numnew = 0
    if tracing(qh, 4):
        fprintf(qh, 4033, cptr(ferr(qh)), cformat("qh_mergecycle_ridges: delete shared ridges from newfacet\n"))
    var samevisitid = u32(qh, QH_visit_id) - 1
    var rp = first_(ptr(newfacet, FACET_ridges))
    while rp and load[UInt64](rp):
        var neighbor = otherfacet_(load[UInt64](rp), newfacet)
        if u32(neighbor, FACET_visitid) == samevisitid:
            store[UInt64](rp, 0)
        rp += 8
    set_compact(qh, ptr(newfacet, FACET_ridges))
    if tracing(qh, 4):
        fprintf(qh, 4034, cptr(ferr(qh)), cformat("qh_mergecycle_ridges: add ridges to newfacet\n"))
    var same = ptr(samecycle, FACET_f)
    while same:
        var sp = first_(ptr(same, FACET_ridges))
        while sp and load[UInt64](sp):
            var ridge = load[UInt64](sp)
            sp += 8
            var neighbor: UInt64
            if ptr(ridge, RIDGE_top) == same:
                set_ptr(ridge, RIDGE_top, newfacet)
                neighbor = ptr(ridge, RIDGE_bottom)
            elif ptr(ridge, RIDGE_bottom) == same:
                set_ptr(ridge, RIDGE_bottom, newfacet)
                neighbor = ptr(ridge, RIDGE_top)
            elif ptr(ridge, RIDGE_top) == newfacet or ptr(ridge, RIDGE_bottom) == newfacet:
                set_append(qh, qh_field(newfacet, FACET_ridges), ridge)
                numold += 1
                continue
            else:
                fprintf(qh, 6098, cptr(ferr(qh)), cformat("qhull internal error (qh_mergecycle_ridges): bad ridge r%d\n"), Int32(ridge_id(ridge)))
                errexit(qh, qh_ERRqhull, 0, ridge)
                neighbor = 0
            if neighbor == newfacet:
                free_ridge(qh, ridge)
                numold += 1
            elif u32(neighbor, FACET_visitid) == samevisitid:
                _ = set_del(ptr(neighbor, FACET_ridges), ridge)
                free_ridge(qh, ridge)
                numold += 1
            else:
                set_append(qh, qh_field(newfacet, FACET_ridges), ridge)
                numold += 1
        if ptr(same, FACET_ridges):
            set_truncate(qh, ptr(same, FACET_ridges), 0)
        if flag(same, FACET_simplicial_BIT):
            var neighbors = ptr(same, FACET_neighbors)
            var neighbor_n = Int(set_size(qh, neighbors))
            for neighbor_i in range(neighbor_n):
                var neighbor = load[UInt64](first_(neighbors) + UInt64(8 * neighbor_i))
                if u32(neighbor, FACET_visitid) != samevisitid and flag(neighbor, FACET_simplicial_BIT):
                    var ridge = newridge(qh)
                    set_ptr(ridge, RIDGE_vertices,
                            set_new_delnthsorted(qh, ptr(same, FACET_vertices), hull_dim(qh), Int32(neighbor_i), 0))
                    var toporient = flag(same, FACET_toporient_BIT) != ((neighbor_i & 1) != 0)
                    if toporient:
                        set_ptr(ridge, RIDGE_top, newfacet)
                        set_ptr(ridge, RIDGE_bottom, neighbor)
                        set_flag(ridge, RIDGE_simplicialbot_BIT, True)
                    else:
                        set_ptr(ridge, RIDGE_top, neighbor)
                        set_ptr(ridge, RIDGE_bottom, newfacet)
                        set_flag(ridge, RIDGE_simplicialtop_BIT, True)
                    set_append(qh, qh_field(newfacet, FACET_ridges), ridge)
                    set_append(qh, qh_field(neighbor, FACET_ridges), ridge)
                    if u32(qh, QH_ridge_id) == u32(qh, QH_traceridge_id):
                        set_ptr(qh, QH_traceridge, ridge)
                    numnew += 1
        same = 0 if same == samecycle else ptr(same, FACET_f)
    if tracing(qh, 2):
        fprintf(qh, 2033, cptr(ferr(qh)), cformat("qh_mergecycle_ridges: found %d old ridges and %d new ones\n"), Int32(numold), Int32(numnew))


def mergecycle_vneighbors(qh: UInt64, samecycle: UInt64, newfacet: UInt64) raises QhullFailure:
    """qh_mergecycle_vneighbors: updates the vertex neighbors of the samecycle vertices for newfacet."""
    if tracing(qh, 4):
        fprintf(qh, 4035, cptr(ferr(qh)), cformat("qh_mergecycle_vneighbors: update vertex neighbors for newfacet\n"))
    var mergeid = u32(qh, QH_visit_id) - 1
    set_u32(newfacet, FACET_visitid, mergeid)
    var vertices = Array[UInt64, 1](fill=basevertices(qh, samecycle))
    var apex = load[UInt64](first_(ptr(samecycle, FACET_vertices)))
    set_append(qh, out_ptr(vertices), apex)
    var vp = first_(vertices[0])
    while vp and load[UInt64](vp):
        var vertex = load[UInt64](vp)
        vp += 8
        set_flag(vertex, VERTEX_delridge_BIT, True)
        var np = first_(ptr(vertex, VERTEX_neighbors))
        while np and load[UInt64](np):
            if u32(load[UInt64](np), FACET_visitid) == mergeid:
                store[UInt64](np, 0)
            np += 8
        set_compact(qh, ptr(vertex, VERTEX_neighbors))
        set_append(qh, qh_field(vertex, VERTEX_neighbors), newfacet)
        if not load[UInt64](first_(ptr(vertex, VERTEX_neighbors)) + 8):
            zinc_(qh, Zcyclevertex)
            if tracing(qh, 2):
                fprintf(qh, 2034, cptr(ferr(qh)), cformat("qh_mergecycle_vneighbors: deleted v%d when merging cycle f%d into f%d\n"), Int32(vertex_id(vertex)), Int32(facet_id(samecycle)), Int32(facet_id(newfacet)))
            _ = set_delsorted(ptr(newfacet, FACET_vertices), vertex)
            set_flag(vertex, VERTEX_deleted_BIT, True)
            set_append(qh, qh_field(qh, QH_del_vertices), vertex)
    set_tempfree(qh, out_ptr(vertices))
    if tracing(qh, 3):
        fprintf(qh, 3005, cptr(ferr(qh)), cformat("qh_mergecycle_vneighbors: merged vertices from cycle f%d into f%d\n"), Int32(facet_id(samecycle)), Int32(facet_id(newfacet)))


def mergetype_name(mergetype: Int32) -> UInt64:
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


def mergefacet(qh: UInt64, facet1: UInt64, facet2: UInt64, mergetype: Int32, mindist: RealOut, maxdist: RealOut,
               mergeapex: UInt32) raises QhullFailure:
    """qh_mergefacet: merges facet1 into facet2 (mindist/maxdist both NULL or both set)."""
    var traceonce = False
    var tracerestore: Int32 = 0
    var hasdist = out_addr(mindist) != 0
    var mergename = mergetype_name(mergetype)
    if flag(facet1, FACET_tricoplanar_BIT) or flag(facet2, FACET_tricoplanar_BIT):
        if u32(qh, QH_TRInormals) == 0:
            fprintf(qh, 6226, cptr(ferr(qh)), cformat("qhull internal error (qh_mergefacet): merge f%d into f%d for mergetype %d (%s) does not work for tricoplanar facets.  Use option 'Q11'\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype), cptr(mergename))
            errexit2(qh, qh_ERRqhull, facet1, facet2)
        if flag(facet2, FACET_tricoplanar_BIT):
            set_flag(facet2, FACET_tricoplanar_BIT, False)
            set_flag(facet2, FACET_keepcentrum_BIT, False)
    zinc_(qh, Ztotmerge)
    if i32(qh, QH_REPORTfreq2) != 0 and u32(qh, QH_POSTmerging) != 0:
        if zval_(qh, Ztotmerge) > i32(qh, QH_mergereport) + i32(qh, QH_REPORTfreq2):
            tracemerging(qh)
    if i32(qh, QH_build_cnt) >= i32(qh, QH_RERUN):
        if hasdist and (-load[Float64](out_addr(mindist)) > f64(qh, QH_TRACEdist)
                        or load[Float64](out_addr(maxdist)) > f64(qh, QH_TRACEdist)):
            tracerestore = 0
            set_i32(qh, QH_IStracing, i32(qh, QH_TRACElevel))
            traceonce = True
            fprintf(qh, 8075, cptr(ferr(qh)), cformat("qh_mergefacet: ========= trace wide merge #%d(%2.2g) for f%d into f%d for mergetype %d (%s), last point was p%d\n"), Int32(zval_(qh, Ztotmerge)), Float64(fmax_(-load[Float64](out_addr(mindist)), load[Float64](out_addr(maxdist)))), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype), cptr(mergename), Int32(i32(qh, QH_furthest_id)))
        elif facet1 == ptr(qh, QH_tracefacet) or facet2 == ptr(qh, QH_tracefacet):
            tracerestore = i32(qh, QH_IStracing)
            set_i32(qh, QH_IStracing, 4)
            traceonce = True
            fprintf(qh, 8076, cptr(ferr(qh)), cformat("qh_mergefacet: ========= trace merge #%d for f%d into f%d for mergetype %d (%s), furthest is p%d\n"), Int32(zval_(qh, Ztotmerge)), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype), cptr(mergename), Int32(i32(qh, QH_furthest_id)))
    if i32(qh, QH_IStracing) >= 2:
        var mergemin = -2.0
        var mergemax = -2.0
        if hasdist:
            mergemin = load[Float64](out_addr(mindist))
            mergemax = load[Float64](out_addr(maxdist))
        fprintf(qh, 2081, cptr(ferr(qh)), cformat("qh_mergefacet: #%d merge f%d into f%d for merge for mergetype %d (%s), mindist= %2.2g, maxdist= %2.2g, max_outside %2.2g\n"), Int32(zval_(qh, Ztotmerge)), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype), cptr(mergename), Float64(mergemin), Float64(mergemax), Float64(f64(qh, QH_max_outside)))
    if u32(qh, QH_ALLOWwide) == 0 and hasdist:
        var mintwisted = WIDEmaxoutside * f64(qh, QH_ONEmerge)
        mintwisted = fmax_(mintwisted, f64(facet1, FACET_maxoutside))
        mintwisted = fmax_(mintwisted, f64(facet2, FACET_maxoutside))
        var dmax = load[Float64](out_addr(maxdist))
        var dmin = load[Float64](out_addr(mindist))
        if dmax > mintwisted or -dmin > mintwisted:
            var vertexdist = vertex_bestdist(qh, ptr(facet1, FACET_vertices))
            var onemerge = f64(qh, QH_ONEmerge) + f64(qh, QH_DISTround)
            if vertexdist > mintwisted:
                fprintf(qh, 6347, cptr(ferr(qh)), cformat("qhull precision error (qh_mergefacet): wide merge for facet f%d into f%d for mergetype %d (%s).  maxdist %2.2g (%.1fx) mindist %2.2g (%.1fx) vertexdist %2.2g  Allow with 'Q12' (allow-wide)\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype), cptr(mergename), Float64(dmax), Float64(dmax / onemerge), Float64(dmin), Float64(-dmin / onemerge), Float64(vertexdist))
            else:
                fprintf(qh, 6348, cptr(ferr(qh)), cformat("qhull precision error (qh_mergefacet): wide merge for pinched facet f%d into f%d for mergetype %d (%s).  maxdist %2.2g (%.fx) mindist %2.2g (%.1fx) vertexdist %2.2g  Allow with 'Q12' (allow-wide)\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype), cptr(mergename), Float64(dmax), Float64(dmax / onemerge), Float64(dmin), Float64(-dmin / onemerge), Float64(vertexdist))
            errexit2(qh, qh_ERRwide, facet1, facet2)
    if facet1 == facet2 or flag(facet1, FACET_visible_BIT) or flag(facet2, FACET_visible_BIT):
        fprintf(qh, 6099, cptr(ferr(qh)), cformat("qhull internal error (qh_mergefacet): either f%d and f%d are the same or one is a visible facet, mergetype %d (%s)\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype), cptr(mergename))
        errexit2(qh, qh_ERRqhull, facet1, facet2)
    if i32(qh, QH_num_facets) - i32(qh, QH_num_visible) <= hull_dim(qh) + 1:
        fprintf(qh, 6227, cptr(ferr(qh)), cformat("qhull topology error: Only %d facets remain.  The input is too degenerate or the convexity constraints are too strong.\n"), Int32(hull_dim(qh) + 1))
        if hull_dim(qh) >= 5 and u32(qh, QH_MERGEexact) == 0:
            fprintf(qh, 8079, cptr(ferr(qh)), cformat("    Option 'Qx' may avoid this problem.\n"))
        errexit(qh, qh_ERRtopology)
    if u32(qh, QH_VERTEXneighbors) == 0:
        vertexneighbors(qh)
    makeridges(qh, facet1)
    makeridges(qh, facet2)
    if i32(qh, QH_IStracing) >= 4:
        errprint(qh, cstr("MERGING"), facet1, facet2, 0, 0)
    if hasdist:
        var dmax = load[Float64](out_addr(maxdist))
        var dmin = load[Float64](out_addr(mindist))
        if f64(qh, QH_max_outside) < dmax:
            set_f64(qh, QH_max_outside, dmax)
        if f64(qh, QH_max_vertex) < dmax:
            set_f64(qh, QH_max_vertex, dmax)
        if f64(facet2, FACET_maxoutside) < dmax:
            set_f64(facet2, FACET_maxoutside, dmax)
        if f64(qh, QH_min_vertex) > dmin:
            set_f64(qh, QH_min_vertex, dmin)
        if not flag(facet2, FACET_keepcentrum_BIT) and (dmax > f64(qh, QH_WIDEfacet) or dmin < -f64(qh, QH_WIDEfacet)):
            set_flag(facet2, FACET_keepcentrum_BIT, True)
            zinc_(qh, Zwidefacet)
    var nummerge = Int(bits(facet1, FACET_nummerge_BIT, FACET_nummerge_WIDTH)) + Int(
        bits(facet2, FACET_nummerge_BIT, FACET_nummerge_WIDTH)) + 1
    if nummerge >= qh_MAXnummerge:
        set_bits(facet2, FACET_nummerge_BIT, FACET_nummerge_WIDTH, UInt32(qh_MAXnummerge))
    else:
        set_bits(facet2, FACET_nummerge_BIT, FACET_nummerge_WIDTH, UInt32(nummerge))
    set_flag(facet2, FACET_newmerge_BIT, True)
    set_flag(facet2, FACET_dupridge_BIT, False)
    updatetested(qh, facet1, facet2)
    if hull_dim(qh) > 2 and set_size(qh, ptr(facet1, FACET_vertices)) == hull_dim(qh):
        mergesimplex(qh, facet1, facet2, mergeapex)
    else:
        set_u32(qh, QH_vertex_visit, u32(qh, QH_vertex_visit) + 1)
        var visit = u32(qh, QH_vertex_visit)
        var vp = first_(ptr(facet2, FACET_vertices))
        while vp and load[UInt64](vp):
            set_u32(load[UInt64](vp), VERTEX_visitid, visit)
            vp += 8
        if hull_dim(qh) == 2:
            mergefacet2d(qh, facet1, facet2)
        else:
            mergeneighbors(qh, facet1, facet2)
            mergevertices(qh, ptr(facet1, FACET_vertices), qh_field(facet2, FACET_vertices))
        mergeridges(qh, facet1, facet2)
        mergevertex_neighbors(qh, facet1, facet2)
        if not flag(facet2, FACET_newfacet_BIT):
            newvertices(qh, ptr(facet2, FACET_vertices))
    if flag(facet2, FACET_coplanarhorizon_BIT):
        zinc_(qh, Zmergeintocoplanar)
    elif not flag(facet2, FACET_newfacet_BIT):
        zinc_(qh, Zmergeintohorizon)
    elif not flag(facet1, FACET_newfacet_BIT) and flag(facet2, FACET_newfacet_BIT):
        zinc_(qh, Zmergehorizon)
    else:
        zinc_(qh, Zmergenew)
    removefacet(qh, facet2)
    appendfacet(qh, facet2)
    set_flag(facet2, FACET_newfacet_BIT, True)
    set_flag(facet2, FACET_tested_BIT, False)
    tracemerge(qh, facet1, facet2, mergetype)
    if traceonce:
        fprintf(qh, 8080, cptr(ferr(qh)), cformat("qh_mergefacet: end of wide tracing\n"))
        set_i32(qh, QH_IStracing, tracerestore)
    if mergetype != MRGcoplanarhorizon:
        if tracing(qh, 3):
            fprintf(qh, 3076, cptr(ferr(qh)), cformat("qh_mergefacet: check f%d and f%d for redundant and degenerate neighbors\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
        test_redundant_neighbors(qh, facet2)
        test_degen_neighbors(qh, facet1)
        degen_redundant_facet(qh, facet2)
        maybe_duplicateridges(qh, facet2)
    willdelete(qh, facet1, facet2)


def mergefacet2d(qh: UInt64, facet1: UInt64, facet2: UInt64) raises QhullFailure:
    """qh_mergefacet2d: in 2-d, merges the neighbors and vertices of facet1 into facet2."""
    var v1 = first_(ptr(facet1, FACET_vertices))
    var v2 = first_(ptr(facet2, FACET_vertices))
    var n1 = first_(ptr(facet1, FACET_neighbors))
    var n2 = first_(ptr(facet2, FACET_neighbors))
    var vertex1A = load[UInt64](v1)
    var vertex1B = load[UInt64](v1 + 8)
    var vertex2A = load[UInt64](v2)
    var vertex2B = load[UInt64](v2 + 8)
    var neighbor1A = load[UInt64](n1)
    var neighbor1B = load[UInt64](n1 + 8)
    var neighbor2A = load[UInt64](n2)
    var neighbor2B = load[UInt64](n2 + 8)
    var vertexA: UInt64
    var vertexB: UInt64
    var neighborA: UInt64
    var neighborB: UInt64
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
        store[UInt64](v2, vertexA)
        store[UInt64](v2 + 8, vertexB)
        if vertexB == vertex2A:
            set_flag(facet2, FACET_toporient_BIT, not flag(facet2, FACET_toporient_BIT))
        store[UInt64](n2, neighborA)
        store[UInt64](n2 + 8, neighborB)
    else:
        store[UInt64](v2, vertexB)
        store[UInt64](v2 + 8, vertexA)
        if vertexB == vertex2B:
            set_flag(facet2, FACET_toporient_BIT, not flag(facet2, FACET_toporient_BIT))
        store[UInt64](n2, neighborB)
        store[UInt64](n2 + 8, neighborA)
    set_replace(qh, ptr(neighborB, FACET_neighbors), facet1, facet2)
    if tracing(qh, 4):
        fprintf(qh, 4036, cptr(ferr(qh)), cformat("qh_mergefacet2d: merged v%d and neighbor f%d of f%d into f%d\n"), Int32(vertex_id(vertexA)), Int32(facet_id(neighborB)), Int32(facet_id(facet1)), Int32(facet_id(facet2)))


def mergeneighbors(qh: UInt64, facet1: UInt64, facet2: UInt64) raises QhullFailure:
    """qh_mergeneighbors: merges the neighbors of facet1 into facet2 (hull_dim >= 3)."""
    if tracing(qh, 4):
        fprintf(qh, 4037, cptr(ferr(qh)), cformat("qh_mergeneighbors: merge neighbors of f%d and f%d\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
    var visit = next_visit_id(qh)
    var np = first_(ptr(facet2, FACET_neighbors))
    while np and load[UInt64](np):
        set_u32(load[UInt64](np), FACET_visitid, visit)
        np += 8
    np = first_(ptr(facet1, FACET_neighbors))
    while np and load[UInt64](np):
        var neighbor = load[UInt64](np)
        np += 8
        if u32(neighbor, FACET_visitid) == visit:
            if flag(neighbor, FACET_simplicial_BIT):
                makeridges(qh, neighbor)
            if load[UInt64](first_(ptr(neighbor, FACET_neighbors))) != facet1:
                _ = set_del(ptr(neighbor, FACET_neighbors), facet1)
            else:
                _ = set_del(ptr(neighbor, FACET_neighbors), facet2)
                set_replace(qh, ptr(neighbor, FACET_neighbors), facet1, facet2)
        elif neighbor != facet2:
            set_append(qh, qh_field(facet2, FACET_neighbors), neighbor)
            set_replace(qh, ptr(neighbor, FACET_neighbors), facet1, facet2)
    _ = set_del(ptr(facet1, FACET_neighbors), facet2)
    _ = set_del(ptr(facet2, FACET_neighbors), facet1)


def mergeridges(qh: UInt64, facet1: UInt64, facet2: UInt64) raises QhullFailure:
    """qh_mergeridges: merges the ridges of facet1 into facet2, deleting the ridges between them."""
    if tracing(qh, 4):
        fprintf(qh, 4038, cptr(ferr(qh)), cformat("qh_mergeridges: merge ridges of f%d into f%d\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
    var rp = first_(ptr(facet2, FACET_ridges))
    while rp and load[UInt64](rp):
        var ridge = load[UInt64](rp)
        if ptr(ridge, RIDGE_top) == facet1 or ptr(ridge, RIDGE_bottom) == facet1:
            delridge_merge(qh, ridge)
            continue
        rp += 8
    rp = first_(ptr(facet1, FACET_ridges))
    while rp and load[UInt64](rp):
        var ridge = load[UInt64](rp)
        rp += 8
        if ptr(ridge, RIDGE_top) == facet1:
            set_ptr(ridge, RIDGE_top, facet2)
            set_flag(ridge, RIDGE_simplicialtop_BIT, False)
        else:
            set_ptr(ridge, RIDGE_bottom, facet2)
            set_flag(ridge, RIDGE_simplicialbot_BIT, False)
        set_append(qh, qh_field(facet2, FACET_ridges), ridge)


def mergesimplex(qh: UInt64, facet1: UInt64, facet2: UInt64, mergeapex: UInt32) raises QhullFailure:
    """qh_mergesimplex: merges simplicial facet1 into facet2 (via the apex or the opposite vertex)."""
    var opposite: UInt64 = 0
    var isnew = False
    if mergeapex != 0:
        opposite = load[UInt64](first_(ptr(facet1, FACET_vertices)))
        if tracing(qh, 4):
            fprintf(qh, 4086, cptr(ferr(qh)), cformat("qh_mergesimplex: merge apex v%d of f%d into facet f%d\n"), Int32(vertex_id(opposite)), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
        if not flag(facet2, FACET_newfacet_BIT):
            newvertices(qh, ptr(facet2, FACET_vertices))
        if load[UInt64](first_(ptr(facet2, FACET_vertices))) != opposite:
            set_addnth(qh, qh_field(facet2, FACET_vertices), 0, opposite)
            isnew = True
    else:
        zinc_(qh, Zmergesimplex)
        var vp = first_(ptr(facet1, FACET_vertices))
        while vp and load[UInt64](vp):
            set_flag(load[UInt64](vp), VERTEX_seen_BIT, False)
            vp += 8
        var rp = first_(ptr(facet1, FACET_ridges))
        while rp and load[UInt64](rp):
            var ridge = load[UInt64](rp)
            rp += 8
            if otherfacet_(ridge, facet1) == facet2:
                var rv = first_(ptr(ridge, RIDGE_vertices))
                while rv and load[UInt64](rv):
                    set_flag(load[UInt64](rv), VERTEX_seen_BIT, True)
                    set_flag(load[UInt64](rv), VERTEX_delridge_BIT, True)
                    rv += 8
                break
        vp = first_(ptr(facet1, FACET_vertices))
        while vp and load[UInt64](vp):
            if not flag(load[UInt64](vp), VERTEX_seen_BIT):
                break
            vp += 8
        if vp:
            opposite = load[UInt64](vp)
        if tracing(qh, 4):
            fprintf(qh, 4039, cptr(ferr(qh)), cformat("qh_mergesimplex: merge opposite v%d of f%d into facet f%d\n"), Int32(vertex_id(opposite)), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
        isnew = addfacetvertex(qh, facet2, opposite) != 0
        if not flag(facet2, FACET_newfacet_BIT):
            newvertices(qh, ptr(facet2, FACET_vertices))
        elif not flag(opposite, VERTEX_newfacet_BIT):
            removevertex(qh, opposite)
            appendvertex(qh, opposite)
    if tracing(qh, 4):
        fprintf(qh, 4040, cptr(ferr(qh)), cformat("qh_mergesimplex: update vertex neighbors of f%d\n"), Int32(facet_id(facet1)))
    var vp = first_(ptr(facet1, FACET_vertices))
    while vp and load[UInt64](vp):
        var vertex = load[UInt64](vp)
        vp += 8
        if vertex == opposite and isnew:
            set_replace(qh, ptr(vertex, VERTEX_neighbors), facet1, facet2)
        else:
            _ = set_del(ptr(vertex, VERTEX_neighbors), facet1)
            if load[UInt64](first_(ptr(vertex, VERTEX_neighbors)) + 8) == 0:
                mergevertex_del(qh, vertex, facet1, facet2)
    if tracing(qh, 4):
        fprintf(qh, 4041, cptr(ferr(qh)), cformat("qh_mergesimplex: merge ridges and neighbors of f%d into f%d\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
    var visit = next_visit_id(qh)
    var np = first_(ptr(facet2, FACET_neighbors))
    while np and load[UInt64](np):
        set_u32(load[UInt64](np), FACET_visitid, visit)
        np += 8
    var rp = first_(ptr(facet1, FACET_ridges))
    while rp and load[UInt64](rp):
        var ridge = load[UInt64](rp)
        var otherfacet = otherfacet_(ridge, facet1)
        if otherfacet == facet2:
            delridge_merge(qh, ridge)
            _ = set_del(ptr(facet2, FACET_neighbors), facet1)
            continue  # deleted this ridge, repeat with the next ridge at the same slot
        elif flag(otherfacet, FACET_dupridge_BIT) and set_in(ptr(otherfacet, FACET_neighbors), facet1) == 0:
            fprintf(qh, 6356, cptr(ferr(qh)), cformat("qhull topology error (qh_mergesimplex): f%d is a dupridge of f%d, cannot merge f%d into f%d\n"), Int32(facet_id(facet1)), Int32(facet_id(otherfacet)), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
            errexit2(qh, qh_ERRqhull, facet1, otherfacet)
        else:
            if tracing(qh, 4):
                fprintf(qh, 4059, cptr(ferr(qh)), cformat("qh_mergesimplex: move r%d with f%d to f%d, new neighbor? %d, maybe horizon? %d\n"), Int32(ridge_id(ridge)), Int32(facet_id(otherfacet)), Int32(facet_id(facet2)), Int32(1 if u32(otherfacet, FACET_visitid) != visit else 0), Int32(1 if load[UInt64](first_(ptr(otherfacet, FACET_neighbors))) == facet1 else 0))
            set_append(qh, qh_field(facet2, FACET_ridges), ridge)
            if u32(otherfacet, FACET_visitid) != visit:
                set_append(qh, qh_field(facet2, FACET_neighbors), otherfacet)
                set_replace(qh, ptr(otherfacet, FACET_neighbors), facet1, facet2)
                set_u32(otherfacet, FACET_visitid, visit)
            else:
                if flag(otherfacet, FACET_simplicial_BIT):
                    makeridges(qh, otherfacet)
                if load[UInt64](first_(ptr(otherfacet, FACET_neighbors))) == facet1:
                    _ = set_del(ptr(otherfacet, FACET_neighbors), facet2)
                    set_replace(qh, ptr(otherfacet, FACET_neighbors), facet1, facet2)
                else:
                    _ = set_del(ptr(otherfacet, FACET_neighbors), facet1)
            if ptr(ridge, RIDGE_top) == facet1:
                set_ptr(ridge, RIDGE_top, facet2)
                set_flag(ridge, RIDGE_simplicialtop_BIT, False)
            else:
                set_ptr(ridge, RIDGE_bottom, facet2)
                set_flag(ridge, RIDGE_simplicialbot_BIT, False)
        rp += 8
    if tracing(qh, 3):
        fprintf(qh, 3006, cptr(ferr(qh)), cformat("qh_mergesimplex: merged simplex f%d v%d into facet f%d\n"), Int32(facet_id(facet1)), Int32(vertex_id(opposite)), Int32(facet_id(facet2)))


def mergevertex_del(qh: UInt64, vertex: UInt64, facet1: UInt64, facet2: UInt64) raises QhullFailure:
    """qh_mergevertex_del: deletes vertex from facet2 and queues it on qh.del_vertices."""
    zinc_(qh, Zmergevertex)
    if tracing(qh, 2):
        fprintf(qh, 2035, cptr(ferr(qh)), cformat("qh_mergevertex_del: deleted v%d when merging f%d into f%d\n"), Int32(vertex_id(vertex)), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
    _ = set_delsorted(ptr(facet2, FACET_vertices), vertex)
    set_flag(vertex, VERTEX_deleted_BIT, True)
    set_append(qh, qh_field(qh, QH_del_vertices), vertex)


def mergevertex_neighbors(qh: UInt64, facet1: UInt64, facet2: UInt64) raises QhullFailure:
    """qh_mergevertex_neighbors: merges the vertex neighbors of facet1 into facet2."""
    if tracing(qh, 4):
        fprintf(qh, 4042, cptr(ferr(qh)), cformat("qh_mergevertex_neighbors: merge vertex neighborset for f%d into f%d\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)))
    var tracevertex = ptr(qh, QH_tracevertex)
    if tracevertex:
        fprintf(qh, 8081, cptr(ferr(qh)), cformat("qh_mergevertex_neighbors: of f%d into f%d at furthest p%d f0= %p\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(i32(qh, QH_furthest_id)), cptr(load[UInt64](first_(ptr(tracevertex, VERTEX_neighbors)))))
        errprint(qh, cstr("TRACE"), 0, 0, 0, tracevertex)
    var vertex_visit = u32(qh, QH_vertex_visit)
    var vp = first_(ptr(facet1, FACET_vertices))
    while vp and load[UInt64](vp):
        var vertex = load[UInt64](vp)
        vp += 8
        if u32(vertex, VERTEX_visitid) != vertex_visit:
            set_replace(qh, ptr(vertex, VERTEX_neighbors), facet1, facet2)
        else:
            _ = set_del(ptr(vertex, VERTEX_neighbors), facet1)
            if load[UInt64](first_(ptr(vertex, VERTEX_neighbors)) + 8) == 0:
                mergevertex_del(qh, vertex, facet1, facet2)
    if ptr(qh, QH_tracevertex):
        errprint(qh, cstr("TRACE"), 0, 0, 0, ptr(qh, QH_tracevertex))


def mergevertices(qh: UInt64, vertices1: UInt64, vertices2: SetOut) raises QhullFailure:
    """qh_mergevertices: merges vertices1 into *vertices2, in inverse id order."""
    var newsize = set_size(qh, vertices1) + set_size(qh, load[UInt64](out_addr(vertices2))) - hull_dim(qh) + 1
    var mergedvertices = Array[UInt64, 1](fill=set_temp(qh, newsize))
    var v2 = first_(load[UInt64](out_addr(vertices2)))
    var vp = first_(vertices1)
    while vp and load[UInt64](vp):
        var vertex = load[UInt64](vp)
        vp += 8
        if load[UInt64](v2) == 0 or vertex_id(vertex) > vertex_id(load[UInt64](v2)):
            set_append(qh, out_ptr(mergedvertices), vertex)
        else:
            while load[UInt64](v2) and vertex_id(load[UInt64](v2)) > vertex_id(vertex):
                set_append(qh, out_ptr(mergedvertices), load[UInt64](v2))
                v2 += 8
            if load[UInt64](v2) == 0 or vertex_id(load[UInt64](v2)) < vertex_id(vertex):
                set_append(qh, out_ptr(mergedvertices), vertex)
            else:
                set_append(qh, out_ptr(mergedvertices), load[UInt64](v2))
                v2 += 8
    while load[UInt64](v2):
        set_append(qh, out_ptr(mergedvertices), load[UInt64](v2))
        v2 += 8
    if newsize < set_size(qh, mergedvertices[0]):
        fprintf(qh, 6100, cptr(ferr(qh)), cformat("qhull internal error (qh_mergevertices): facets did not share a ridge\n"))
        errexit(qh, qh_ERRqhull)
    set_free(qh, vertices2)
    store[UInt64](out_addr(vertices2), mergedvertices[0])
    _ = set_temppop(qh)


def neighbor_intersections(qh: UInt64, vertex: UInt64) raises QhullFailure -> UInt64:
    """qh_neighbor_intersections: temporary set of the vertices shared by all neighbors of vertex, or NULL."""
    var np = first_(ptr(vertex, VERTEX_neighbors))
    while np and load[UInt64](np):
        if flag(load[UInt64](np), FACET_simplicial_BIT):
            return 0
        np += 8
    var neighbors = ptr(vertex, VERTEX_neighbors)
    var neighborA = load[UInt64](first_(neighbors))
    var neighborB = load[UInt64](first_(neighbors) + 8)
    zinc_(qh, Zintersectnum)
    if not neighborA:
        return 0
    var intersect = Array[UInt64, 1](fill=0)
    if not neighborB:
        intersect[0] = set_copy(qh, ptr(neighborA, FACET_vertices), 0)
    else:
        intersect[0] = vertexintersect_new(qh, ptr(neighborA, FACET_vertices), ptr(neighborB, FACET_vertices))
    set_temppush(qh, intersect[0])
    _ = set_delsorted(intersect[0], vertex)
    var neighbor_n = set_size(qh, neighbors)
    var neighbor_i: Int32 = 2
    while neighbor_i < neighbor_n:
        var neighbor = load[UInt64](elem_addr(neighbors, neighbor_i))
        zinc_(qh, Zintersectnum)
        vertexintersect(qh, out_ptr(intersect), ptr(neighbor, FACET_vertices))
        if load[UInt64](first_(intersect[0])) == 0:
            zinc_(qh, Zintersectfail)
            set_tempfree(qh, out_ptr(intersect))
            return 0
        neighbor_i += 1
    if tracing(qh, 3):
        fprintf(qh, 3007, cptr(ferr(qh)), cformat("qh_neighbor_intersections: %d vertices in neighbor intersection of v%d\n"), Int32(set_size(qh, intersect[0])), Int32(vertex_id(vertex)))
    return intersect[0]


def neighbor_vertices(qh: UInt64, vertexA: UInt64, subridge: UInt64) raises QhullFailure -> UInt64:
    """qh_neighbor_vertices: temporary set of the vertices adjacent to vertexA by a ridge, without subridge."""
    var vertices = Array[UInt64, 1](fill=set_temp(qh, i32(qh, QH_TEMPsize)))
    var visit = next_visit_id(qh)
    var np = first_(ptr(vertexA, VERTEX_neighbors))
    while np and load[UInt64](np):
        set_u32(load[UInt64](np), FACET_visitid, visit)
        np += 8
    set_u32(qh, QH_vertex_visit, u32(qh, QH_vertex_visit) + 1)
    var vertex_visit = u32(qh, QH_vertex_visit)
    set_u32(vertexA, VERTEX_visitid, vertex_visit)
    var vp = first_(subridge)
    while vp and load[UInt64](vp):
        set_u32(load[UInt64](vp), VERTEX_visitid, vertex_visit)
        vp += 8
    np = first_(ptr(vertexA, VERTEX_neighbors))
    while np and load[UInt64](np):
        var neighbor = load[UInt64](np)
        np += 8
        if load[UInt64](np):  # no new ridges in the last neighbor
            neighbor_vertices_facet(qh, vertexA, neighbor, out_ptr(vertices))
    if tracing(qh, 3):
        fprintf(qh, 3035, cptr(ferr(qh)), cformat("qh_neighbor_vertices: %d non-subridge, vertex neighbors for v%d\n"), Int32(set_size(qh, vertices[0])), Int32(vertex_id(vertexA)))
    return vertices[0]


def neighbor_vertices_facet(qh: UInt64, vertexA: UInt64, facet: UInt64, vertices: SetOut) raises QhullFailure:
    """qh_neighbor_vertices_facet: appends the unvisited vertices of facet's ridges with vertexA."""
    var last_i = hull_dim(qh) - 2
    var count = 0
    var vertex_visit = u32(qh, QH_vertex_visit)
    var visit_id = u32(qh, QH_visit_id)
    if flag(facet, FACET_simplicial_BIT):
        var vp = first_(ptr(facet, FACET_vertices))
        while vp and load[UInt64](vp):
            var vertex = load[UInt64](vp)
            vp += 8
            if u32(vertex, VERTEX_visitid) != vertex_visit:
                set_u32(vertex, VERTEX_visitid, vertex_visit)
                set_append(qh, vertices, vertex)
                count += 1
    else:
        var rp = first_(ptr(facet, FACET_ridges))
        while rp and load[UInt64](rp):
            var ridge = load[UInt64](rp)
            rp += 8
            var neighbor = otherfacet_(ridge, facet)
            if u32(neighbor, FACET_visitid) == visit_id:
                var isridge = False
                var rverts = ptr(ridge, RIDGE_vertices)
                if load[UInt64](first_(rverts)) == vertexA:
                    isridge = True
                elif last_i > 2:
                    var second = load[UInt64](first_(rverts) + 8)
                    var last = load[UInt64](elem_addr(rverts, last_i))
                    if vertex_id(second) >= vertex_id(vertexA) and vertex_id(last) <= vertex_id(vertexA):
                        if second == vertexA or last == vertexA:
                            isridge = True
                        elif set_in(rverts, vertexA) != 0:
                            isridge = True
                elif load[UInt64](elem_addr(rverts, last_i)) == vertexA:
                    isridge = True
                elif last_i > 1 and load[UInt64](first_(rverts) + 8) == vertexA:
                    isridge = True
                if isridge:
                    var vp = first_(rverts)
                    while vp and load[UInt64](vp):
                        var vertex = load[UInt64](vp)
                        vp += 8
                        if u32(vertex, VERTEX_visitid) != vertex_visit:
                            set_u32(vertex, VERTEX_visitid, vertex_visit)
                            set_append(qh, vertices, vertex)
                            count += 1
    set_u32(facet, FACET_visitid, visit_id - 1)
    if count != 0:
        if tracing(qh, 4):
            fprintf(qh, 4079, cptr(ferr(qh)), cformat("qh_neighbor_vertices_facet: found %d vertex neighbors for v%d in f%d (simplicial? %d)\n"), Int32(count), Int32(vertex_id(vertexA)), Int32(facet_id(facet)), Int32(1 if flag(facet, FACET_simplicial_BIT) else 0))


def newvertices(qh: UInt64, vertices: UInt64) raises QhullFailure:
    """qh_newvertices: moves the vertices that are not new to qh.newvertex_list."""
    var vp = first_(vertices)
    while vp and load[UInt64](vp):
        var vertex = load[UInt64](vp)
        vp += 8
        if not flag(vertex, VERTEX_newfacet_BIT):
            removevertex(qh, vertex)
            appendvertex(qh, vertex)


def next_vertexmerge(qh: UInt64) raises QhullFailure -> UInt64:
    """qh_next_vertexmerge: removes and returns the vertex merge with the smallest distance, or NULL."""
    var mergeset = ptr(qh, QH_vertex_mergeset)
    var best_i: Int32 = -1
    var bestdist = REALmax
    var merge_n = set_size(qh, mergeset)
    var merge_i: Int32 = 0
    while merge_i < merge_n:
        var merge = load[UInt64](elem_addr(mergeset, merge_i))
        var vertex1 = ptr(merge, MERGE_vertex1)
        var vertex2 = ptr(merge, MERGE_vertex2)
        if not vertex1 or not vertex2:
            fprintf(qh, 6299, cptr(ferr(qh)), cformat("qhull internal error (qh_next_vertexmerge): expecting two vertices for vertex merge.  Got v%d v%d and optional f%d\n"), Int32(getid_(vertex1)), Int32(getid_(vertex2)), Int32(getid_(ptr(merge, MERGE_facet1))))
            errexit(qh, qh_ERRqhull, ptr(merge, MERGE_facet1))
        if flag(vertex1, VERTEX_deleted_BIT) or flag(vertex2, VERTEX_deleted_BIT):
            if tracing(qh, 3):
                fprintf(qh, 3030, cptr(ferr(qh)), cformat("qh_next_vertexmerge: drop merge of v%d (del? %d) into v%d (del? %d) due to deleted vertex of r%d and r%d\n"), Int32(vertex_id(vertex1)), Int32(1 if flag(vertex1, VERTEX_deleted_BIT) else 0), Int32(vertex_id(vertex2)), Int32(1 if flag(vertex2, VERTEX_deleted_BIT) else 0), Int32(rgetid_(ptr(merge, MERGE_ridge1))), Int32(rgetid_(ptr(merge, MERGE_ridge2))))
            drop_mergevertex(qh, merge)
            _ = set_delnth(qh, mergeset, merge_i)
            merge_i -= 1
            merge_n -= 1
            mem_free(qh, merge, MERGE_SIZE)
        elif f64(merge, MERGE_distance) < bestdist:
            bestdist = f64(merge, MERGE_distance)
            best_i = merge_i
        merge_i += 1
    var merge: UInt64 = 0
    if best_i >= 0:
        merge = load[UInt64](elem_addr(mergeset, best_i))
        var onemerge = f64(qh, QH_ONEmerge)
        if bestdist / onemerge > WIDEpinched:
            var ridge1 = ptr(merge, MERGE_ridge1)
            var ridge2 = ptr(merge, MERGE_ridge2)
            var vid1 = vertex_id(ptr(merge, MERGE_vertex1))
            var vid2 = vertex_id(ptr(merge, MERGE_vertex2))
            if i32(merge, MERGE_mergetype) == MRGvertices:
                if ptr(ridge1, RIDGE_top) == ptr(ridge2, RIDGE_bottom) and ptr(ridge1, RIDGE_bottom) == ptr(ridge2, RIDGE_top):
                    fprintf(qh, 6391, cptr(ferr(qh)), cformat("qhull topology error (qh_next_vertexmerge): no nearly adjacent vertices to resolve opposite oriented ridges r%d and r%d in f%d and f%d.  Nearest v%d and v%d dist %2.2g (%.1fx)\n"), Int32(ridge_id(ridge1)), Int32(ridge_id(ridge2)), Int32(facet_id(ptr(ridge1, RIDGE_top))), Int32(facet_id(ptr(ridge1, RIDGE_bottom))), Int32(vid1), Int32(vid2), Float64(bestdist), Float64(bestdist / onemerge))
                else:
                    fprintf(qh, 6381, cptr(ferr(qh)), cformat("qhull topology error (qh_next_vertexmerge): no nearly adjacent vertices to resolve duplicate ridges r%d and r%d.  Nearest v%d and v%d dist %2.2g (%.1fx)\n"), Int32(ridge_id(ridge1)), Int32(ridge_id(ridge2)), Int32(vid1), Int32(vid2), Float64(bestdist), Float64(bestdist / onemerge))
            else:
                fprintf(qh, 6208, cptr(ferr(qh)), cformat("qhull topology error (qh_next_vertexmerge): no nearly adjacent vertices to resolve dupridge.  Nearest v%d and v%d dist %2.2g (%.1fx)\n"), Int32(vid1), Int32(vid2), Float64(bestdist), Float64(bestdist / onemerge))
            errexit(qh, qh_ERRtopology, 0, ridge1)
        _ = set_delnth(qh, mergeset, best_i)
    return merge


def opposite_horizonfacet(qh: UInt64, merge: UInt64, opposite: SetOut) raises QhullFailure -> UInt64:
    """qh_opposite_horizonfacet: horizon facet of the mergehorizon facet of merge; sets *opposite."""
    var facet1 = ptr(merge, MERGE_facet1)
    var facet2 = ptr(merge, MERGE_facet2)
    if not flag(facet1, FACET_simplicial_BIT) or not flag(facet2, FACET_simplicial_BIT) or (
            not flag(facet1, FACET_mergehorizon_BIT) and not flag(facet2, FACET_mergehorizon_BIT)):
        fprintf(qh, 6273, cptr(ferr(qh)), cformat("qhull internal error (qh_opposite_horizonfacet): expecting merge of simplicial facets, at least one of which is mergehorizon.  Either simplicial or mergehorizon is wrong\n"))
        errexit2(qh, qh_ERRqhull, facet1, facet2)
    var facet: UInt64
    var otherfacet: UInt64
    if flag(facet1, FACET_mergehorizon_BIT):
        facet = facet1
        otherfacet = facet2
    else:
        facet = facet2
        otherfacet = facet1
    var horizon = load[UInt64](first_(ptr(facet, FACET_neighbors)))
    var neighbor_i = set_index(ptr(otherfacet, FACET_neighbors), facet)
    if neighbor_i == -1:
        neighbor_i = set_index(ptr(otherfacet, FACET_neighbors), qh_MERGEridge)
    if neighbor_i == -1:
        fprintf(qh, 6238, cptr(ferr(qh)), cformat("qhull internal error (qh_opposite_horizonfacet): merge facet f%d not connected to mergehorizon f%d\n"), Int32(facet_id(otherfacet)), Int32(facet_id(facet)))
        errexit2(qh, qh_ERRqhull, otherfacet, facet)
    store[UInt64](out_addr(opposite), load[UInt64](elem_addr(ptr(otherfacet, FACET_vertices), neighbor_i)))
    return horizon


def reducevertices(qh: UInt64) raises QhullFailure -> Bool:
    """qh_reducevertices: removes extra, shared and redundant vertices of new facets; True if degen/redundant merged."""
    var numshare = 0
    var numrename = 0
    var degenredun = False
    if hull_dim(qh) == 2:
        return False
    if tracing(qh, 2):
        fprintf(qh, 2101, cptr(ferr(qh)), cformat("qh_reducevertices: reduce extra vertices, shared vertices, and redundant vertices\n"))
    if merge_degenredundant(qh) != 0:
        degenredun = True
    var mergevertices_on = u32(qh, QH_MERGEvertices) != 0
    while True:  # LABELrestart
        var restart = False
        var newfacet = ptr(qh, QH_newfacet_list)
        while newfacet and ptr(newfacet, FACET_next):
            if flag(newfacet, FACET_newmerge_BIT):
                if not mergevertices_on:
                    set_flag(newfacet, FACET_newmerge_BIT, False)
                if remove_extravertices(qh, newfacet):
                    degen_redundant_facet(qh, newfacet)
                    if merge_degenredundant(qh) != 0:
                        degenredun = True
                        restart = True
                        break
            newfacet = ptr(newfacet, FACET_next)
        if restart:
            continue
        if not mergevertices_on:
            return False
        newfacet = ptr(qh, QH_newfacet_list)
        while newfacet and ptr(newfacet, FACET_next):
            if flag(newfacet, FACET_newmerge_BIT):
                set_flag(newfacet, FACET_newmerge_BIT, False)
                var vp = first_(ptr(newfacet, FACET_vertices))
                while vp and load[UInt64](vp):
                    var vertex = load[UInt64](vp)
                    if flag(vertex, VERTEX_delridge_BIT):
                        if rename_sharedvertex(qh, vertex, newfacet):
                            numshare += 1
                            if merge_degenredundant(qh) != 0:
                                degenredun = True
                                restart = True
                                break
                            continue  # repeat since deleted vertex
                    vp += 8
                if restart:
                    break
            newfacet = ptr(newfacet, FACET_next)
        if restart:
            continue
        var vertex = ptr(qh, QH_newvertex_list)
        while vertex and ptr(vertex, VERTEX_next):
            if flag(vertex, VERTEX_delridge_BIT) and not flag(vertex, VERTEX_deleted_BIT):
                set_flag(vertex, VERTEX_delridge_BIT, False)
                if hull_dim(qh) >= 4 and redundant_vertex(qh, vertex) != 0:
                    numrename += 1
                    if merge_degenredundant(qh) != 0:
                        degenredun = True
                        restart = True
                        break
            vertex = ptr(vertex, VERTEX_next)
        if restart:
            continue
        break
    if tracing(qh, 1):
        fprintf(qh, 1014, cptr(ferr(qh)), cformat("qh_reducevertices: renamed %d shared vertices and %d redundant vertices. Degen? %d\n"), Int32(numshare), Int32(numrename), Int32(1 if degenredun else 0))
    return degenredun


def redundant_vertex(qh: UInt64, vertex: UInt64) raises QhullFailure -> UInt64:
    """qh_redundant_vertex: renames a redundant vertex if qh_find_newvertex succeeds; returns the new vertex."""
    var newvertex: UInt64 = 0
    if tracing(qh, 3):
        fprintf(qh, 3008, cptr(ferr(qh)), cformat("qh_redundant_vertex: check if v%d from a deleted ridge can be renamed\n"), Int32(vertex_id(vertex)))
    var vertices = Array[UInt64, 1](fill=neighbor_intersections(qh, vertex))
    if vertices[0]:
        var ridges = Array[UInt64, 1](fill=vertexridges(qh, vertex, NOT_ALL))
        newvertex = find_newvertex(qh, vertex, vertices[0], ridges[0])
        if newvertex:
            zinc_(qh, Zrenameall)
            renamevertex(qh, vertex, newvertex, ridges[0], 0, 0)
        set_tempfree(qh, out_ptr(ridges))
        set_tempfree(qh, out_ptr(vertices))
    return newvertex


def remove_extravertices(qh: UInt64, facet: UInt64) raises QhullFailure -> Bool:
    """qh_remove_extravertices: removes the vertices of a non-simplicial facet that are in no ridge."""
    var foundrem = False
    if flag(facet, FACET_simplicial_BIT):
        return False
    if tracing(qh, 4):
        fprintf(qh, 4043, cptr(ferr(qh)), cformat("qh_remove_extravertices: test non-simplicial f%d for extra vertices\n"), Int32(facet_id(facet)))
    var vp = first_(ptr(facet, FACET_vertices))
    while vp and load[UInt64](vp):
        set_flag(load[UInt64](vp), VERTEX_seen_BIT, False)
        vp += 8
    var rp = first_(ptr(facet, FACET_ridges))
    while rp and load[UInt64](rp):
        var rv = first_(ptr(load[UInt64](rp), RIDGE_vertices))
        while rv and load[UInt64](rv):
            set_flag(load[UInt64](rv), VERTEX_seen_BIT, True)
            rv += 8
        rp += 8
    vp = first_(ptr(facet, FACET_vertices))
    while vp and load[UInt64](vp):
        var vertex = load[UInt64](vp)
        if not flag(vertex, VERTEX_seen_BIT):
            foundrem = True
            zinc_(qh, Zremvertex)
            _ = set_delsorted(ptr(facet, FACET_vertices), vertex)
            _ = set_del(ptr(vertex, VERTEX_neighbors), facet)
            if set_size(qh, ptr(vertex, VERTEX_neighbors)) == 0:
                set_flag(vertex, VERTEX_deleted_BIT, True)
                set_append(qh, qh_field(qh, QH_del_vertices), vertex)
                zinc_(qh, Zremvertexdel)
                if tracing(qh, 2):
                    fprintf(qh, 2036, cptr(ferr(qh)), cformat("qh_remove_extravertices: v%d deleted because it's lost all ridges\n"), Int32(vertex_id(vertex)))
            elif tracing(qh, 3):
                fprintf(qh, 3009, cptr(ferr(qh)), cformat("qh_remove_extravertices: v%d removed from f%d because it's lost all ridges\n"), Int32(vertex_id(vertex)), Int32(facet_id(facet)))
            continue  # repeat at the same slot
        vp += 8
    return foundrem


def remove_mergetype(qh: UInt64, mergeset: UInt64, type: Int32) raises QhullFailure:
    """qh_remove_mergetype: removes the merges of the given type from mergeset."""
    var merge_n = set_size(qh, mergeset)
    var merge_i: Int32 = 0
    while merge_i < merge_n:
        var merge = load[UInt64](elem_addr(mergeset, merge_i))
        if i32(merge, MERGE_mergetype) == type:
            if tracing(qh, 3):
                fprintf(qh, 3037, cptr(ferr(qh)), cformat("qh_remove_mergetype: remove merge f%d f%d v%d v%d r%d r%d dist %2.2g type %d"), Int32(getid_(ptr(merge, MERGE_facet1))), Int32(getid_(ptr(merge, MERGE_facet2))), Int32(getid_(ptr(merge, MERGE_vertex1))), Int32(getid_(ptr(merge, MERGE_vertex2))), Int32(rgetid_(ptr(merge, MERGE_ridge1))), Int32(rgetid_(ptr(merge, MERGE_ridge2))), Float64(f64(merge, MERGE_distance)), Int32(type))
            _ = set_delnth(qh, mergeset, merge_i)
            merge_i -= 1
            merge_n -= 1
        merge_i += 1


def rename_adjacentvertex(qh: UInt64, oldvertex: UInt64, newvertex: UInt64, dist: Float64) raises QhullFailure:
    """qh_rename_adjacentvertex: renames oldvertex to the nearly adjacent newvertex in all its facets."""
    var istrace = False
    var oldsize = set_size(qh, ptr(oldvertex, VERTEX_neighbors))
    var newsize = set_size(qh, ptr(newvertex, VERTEX_neighbors))
    var maxfacet: UInt64 = 0
    var maxdist2 = -REALmax
    var tracevertex_id = u32(qh, QH_tracevertex_id)
    if i32(qh, QH_IStracing) >= 4 or UInt32(vertex_id(oldvertex)) == tracevertex_id or UInt32(
            vertex_id(newvertex)) == tracevertex_id:
        istrace = True
    zinc_(qh, Ztotmerge)
    if istrace:
        fprintf(qh, 2071, cptr(ferr(qh)), cformat("qh_rename_adjacentvertex: merge #%d rename v%d (%d neighbors) to v%d (%d neighbors) dist %2.2g\n"), Int32(zval_(qh, Ztotmerge)), Int32(vertex_id(oldvertex)), Int32(oldsize), Int32(vertex_id(newvertex)), Int32(newsize), Float64(dist))
    if flag(oldvertex, VERTEX_deleted_BIT) or flag(newvertex, VERTEX_deleted_BIT):
        if istrace or i32(qh, QH_IStracing) >= 2:
            fprintf(qh, 2072, cptr(ferr(qh)), cformat("qh_rename_adjacentvertex: ignore rename.  Either v%d (%d) or v%d (%d) is deleted\n"), Int32(vertex_id(oldvertex)), Int32(1 if flag(oldvertex, VERTEX_deleted_BIT) else 0), Int32(vertex_id(newvertex)), Int32(1 if flag(newvertex, VERTEX_deleted_BIT) else 0))
        return
    if oldsize == 0 or newsize == 0:
        fprintf(qh, 2072, cptr(ferr(qh)), cformat("qhull internal error (qh_rename_adjacentvertex): expecting neighbor facets for v%d and v%d.  Got %d and %d neighbors resp.\n"), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)), Int32(oldsize), Int32(newsize))
        errexit(qh, qh_ERRqhull)
    var np = first_(ptr(oldvertex, VERTEX_neighbors))
    while np and load[UInt64](np):
        var neighbor = load[UInt64](np)
        np += 8
        if flag(neighbor, FACET_simplicial_BIT):
            if set_in(ptr(neighbor, FACET_vertices), newvertex) != 0:
                if istrace or i32(qh, QH_IStracing) >= 2:
                    fprintf(qh, 2070, cptr(ferr(qh)), cformat("qh_rename_adjacentvertex: simplicial f%d contains old v%d and new v%d.  Will be marked degenerate by qh_renamevertex\n"), Int32(facet_id(neighbor)), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)))
                makeridges(qh, neighbor)
            else:
                replacefacetvertex(qh, neighbor, oldvertex, newvertex)
                _ = set_unique(qh, qh_field(newvertex, VERTEX_neighbors), neighbor)
                newvertices(qh, ptr(neighbor, FACET_vertices))
    var ridges = Array[UInt64, 1](fill=vertexridges(qh, oldvertex, ALL))
    if istrace:
        var rp = first_(ridges[0])
        while rp and load[UInt64](rp):
            printridge(qh, ferr(qh), load[UInt64](rp))
            rp += 8
    np = first_(ptr(oldvertex, VERTEX_neighbors))
    while np and load[UInt64](np):
        var neighbor = load[UInt64](np)
        np += 8
        if not flag(neighbor, FACET_simplicial_BIT):
            _ = addfacetvertex(qh, neighbor, newvertex)
            _ = set_unique(qh, qh_field(newvertex, VERTEX_neighbors), neighbor)
            newvertices(qh, ptr(neighbor, FACET_vertices))
            if ptr(qh, QH_newfacet_list) == ptr(qh, QH_facet_tail):
                removefacet(qh, neighbor)
                appendfacet(qh, neighbor)
                set_flag(neighbor, FACET_newfacet_BIT, True)
    renamevertex(qh, oldvertex, newvertex, ridges[0], 0, 0)
    if flag(oldvertex, VERTEX_deleted_BIT) and not flag(oldvertex, VERTEX_partitioned_BIT):
        var dist2: Float64
        np = first_(ptr(newvertex, VERTEX_neighbors))
        while np and load[UInt64](np):
            var neighbor = load[UInt64](np)
            np += 8
            if not flag(neighbor, FACET_visible_BIT):
                dist2 = distplane_value(qh, ptr(oldvertex, VERTEX_point), neighbor)
                if dist2 > maxdist2:
                    maxdist2 = dist2
                    maxfacet = neighbor
        if tracing(qh, 2):
            fprintf(qh, 2096, cptr(ferr(qh)), cformat("qh_rename_adjacentvertex: partition old p%d(v%d) as a coplanar point for furthest f%d dist %2.2g.  Maybe repartition later (QH0031)\n"), Int32(pointid(qh, ptr(oldvertex, VERTEX_point))), Int32(vertex_id(oldvertex)), Int32(facet_id(maxfacet)), Float64(maxdist2))
        partitioncoplanar(qh, ptr(oldvertex, VERTEX_point), maxfacet, UInt64(0), UInt32(NOT_ALL))
        set_flag(oldvertex, VERTEX_partitioned_BIT, True)
    set_tempfree(qh, out_ptr(ridges))


def rename_sharedvertex(qh: UInt64, vertex: UInt64, facet: UInt64) raises QhullFailure -> UInt64:
    """qh_rename_sharedvertex: renames a vertex shared by facet and one neighbor; returns the new vertex or NULL."""
    var neighborA: UInt64 = 0
    var newvertex: UInt64 = 0
    var vneighbors = ptr(vertex, VERTEX_neighbors)
    if set_size(qh, vneighbors) == 2:
        neighborA = load[UInt64](first_(vneighbors))
        if neighborA == facet:
            neighborA = load[UInt64](first_(vneighbors) + 8)
    elif hull_dim(qh) == 3:
        return 0
    else:
        var visit = next_visit_id(qh)
        var np = first_(ptr(facet, FACET_neighbors))
        while np and load[UInt64](np):
            set_u32(load[UInt64](np), FACET_visitid, visit)
            np += 8
        np = first_(vneighbors)
        while np and load[UInt64](np):
            var neighbor = load[UInt64](np)
            np += 8
            if u32(neighbor, FACET_visitid) == visit:
                if neighborA:
                    return 0
                neighborA = neighbor
    if not neighborA:
        fprintf(qh, 6101, cptr(ferr(qh)), cformat("qhull internal error (qh_rename_sharedvertex): v%d's neighbors not in f%d\n"), Int32(vertex_id(vertex)), Int32(facet_id(facet)))
        errprint(qh, cstr("ERRONEOUS"), facet, 0, 0, vertex)
        errexit(qh, qh_ERRqhull)
    if neighborA:
        var ridges = Array[UInt64, 1](fill=set_temp(qh, i32(qh, QH_TEMPsize)))
        set_u32(neighborA, FACET_visitid, next_visit_id(qh))
        vertexridges_facet(qh, vertex, facet, out_ptr(ridges))
        if tracing(qh, 2):
            fprintf(qh, 2037, cptr(ferr(qh)), cformat("qh_rename_sharedvertex: p%d(v%d) is shared by f%d(%d ridges) and f%d\n"), Int32(pointid(qh, ptr(vertex, VERTEX_point))), Int32(vertex_id(vertex)), Int32(facet_id(facet)), Int32(set_size(qh, ridges[0])), Int32(facet_id(neighborA)))
        zinc_(qh, Zintersectnum)
        var vertices = Array[UInt64, 1](fill=vertexintersect_new(qh, ptr(facet, FACET_vertices), ptr(neighborA, FACET_vertices)))
        _ = set_del(vertices[0], vertex)
        set_temppush(qh, vertices[0])
        newvertex = find_newvertex(qh, vertex, vertices[0], ridges[0])
        if newvertex:
            renamevertex(qh, vertex, newvertex, ridges[0], facet, neighborA)
        set_tempfree(qh, out_ptr(vertices))
        set_tempfree(qh, out_ptr(ridges))
    return newvertex


def renameridgevertex(qh: UInt64, ridge: UInt64, oldvertex: UInt64, newvertex: UInt64) raises QhullFailure -> Bool:
    """qh_renameridgevertex: renames oldvertex to newvertex in ridge; False if the ridge was deleted."""
    var nth: Int32 = 0
    var oldnth = set_index(ptr(ridge, RIDGE_vertices), oldvertex)
    if oldnth < 0:
        fprintf(qh, 6424, cptr(ferr(qh)), cformat("qhull internal error (qh_renameridgevertex): oldvertex v%d not found in r%d.  Cannot rename to v%d\n"), Int32(vertex_id(oldvertex)), Int32(ridge_id(ridge)), Int32(vertex_id(newvertex)))
        errexit(qh, qh_ERRqhull, 0, ridge)
    _ = set_delnthsorted(qh, ptr(ridge, RIDGE_vertices), oldnth)
    var vp = first_(ptr(ridge, RIDGE_vertices))
    while vp and load[UInt64](vp):
        var vertex = load[UInt64](vp)
        vp += 8
        if vertex == newvertex:
            zinc_(qh, Zdelridge)
            if flag(ridge, RIDGE_nonconvex_BIT):
                copynonconvex(qh, ridge)
            if tracing(qh, 2):
                fprintf(qh, 2038, cptr(ferr(qh)), cformat("qh_renameridgevertex: ridge r%d deleted.  It contained both v%d and v%d\n"), Int32(ridge_id(ridge)), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)))
            delridge_merge(qh, ridge)
            return False
        if vertex_id(vertex) < vertex_id(newvertex):
            break
        nth += 1
    set_addnth(qh, qh_field(ridge, RIDGE_vertices), nth, newvertex)
    set_flag(ridge, RIDGE_simplicialtop_BIT, False)
    set_flag(ridge, RIDGE_simplicialbot_BIT, False)
    if abs(oldnth - nth) % 2 != 0:
        if tracing(qh, 3):
            fprintf(qh, 3010, cptr(ferr(qh)), cformat("qh_renameridgevertex: swapped the top and bottom of ridge r%d\n"), Int32(ridge_id(ridge)))
        var temp = ptr(ridge, RIDGE_top)
        set_ptr(ridge, RIDGE_top, ptr(ridge, RIDGE_bottom))
        set_ptr(ridge, RIDGE_bottom, temp)
    return True


def renamevertex(qh: UInt64, oldvertex: UInt64, newvertex: UInt64, ridges: UInt64, oldfacet: UInt64,
                 neighborA: UInt64) raises QhullFailure:
    """qh_renamevertex: renames oldvertex to newvertex in ridges and in the facets of oldvertex."""
    var istrace = False
    var tracevertex_id = u32(qh, QH_tracevertex_id)
    if i32(qh, QH_IStracing) >= 2 or UInt32(vertex_id(oldvertex)) == tracevertex_id or UInt32(
            vertex_id(newvertex)) == tracevertex_id:
        istrace = True
        fprintf(qh, 2086, cptr(ferr(qh)), cformat("qh_renamevertex: rename v%d to v%d in %d ridges with old f%d and neighbor f%d\n"), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)), Int32(set_size(qh, ridges)), Int32(getid_(oldfacet)), Int32(getid_(neighborA)))
    var rp = first_(ridges)
    while rp and load[UInt64](rp):
        var ridge = load[UInt64](rp)
        rp += 8
        if renameridgevertex(qh, ridge, oldvertex, newvertex):
            var top = ptr(ridge, RIDGE_top)
            var bottom = ptr(ridge, RIDGE_bottom)
            var topsize = set_size(qh, ptr(top, FACET_vertices))
            var bottomsize = set_size(qh, ptr(bottom, FACET_vertices))
            if topsize < hull_dim(qh) or (topsize == hull_dim(qh) and not flag(top, FACET_simplicial_BIT)
                                          and set_in(ptr(top, FACET_vertices), newvertex) != 0):
                if tracing(qh, 4):
                    fprintf(qh, 4070, cptr(ferr(qh)), cformat("qh_renamevertex: ignore duplicate check for r%d.  top f%d (size %d) will be degenerate after rename v%d to v%d\n"), Int32(ridge_id(ridge)), Int32(facet_id(top)), Int32(topsize), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)))
            elif bottomsize < hull_dim(qh) or (bottomsize == hull_dim(qh) and not flag(bottom, FACET_simplicial_BIT)
                                               and set_in(ptr(bottom, FACET_vertices), newvertex) != 0):
                if tracing(qh, 4):
                    fprintf(qh, 4071, cptr(ferr(qh)), cformat("qh_renamevertex: ignore duplicate check for r%d.  bottom f%d (size %d) will be degenerate after rename v%d to v%d\n"), Int32(ridge_id(ridge)), Int32(facet_id(bottom)), Int32(bottomsize), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)))
            else:
                maybe_duplicateridge(qh, ridge)
    if not oldfacet:
        if istrace:
            fprintf(qh, 2087, cptr(ferr(qh)), cformat("qh_renamevertex: renaming v%d to v%d in several facets for qh_redundant_vertex or MRGsubridge\n"), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)))
        var np = first_(ptr(oldvertex, VERTEX_neighbors))
        while np and load[UInt64](np):
            var neighbor = load[UInt64](np)
            np += 8
            if flag(neighbor, FACET_simplicial_BIT):
                degen_redundant_facet(qh, neighbor)
            else:
                if istrace:
                    fprintf(qh, 4080, cptr(ferr(qh)), cformat("qh_renamevertex: rename vertices in non-simplicial neighbor f%d of v%d\n"), Int32(facet_id(neighbor)), Int32(vertex_id(oldvertex)))
                maydropneighbor(qh, neighbor)
                _ = set_delsorted(ptr(neighbor, FACET_vertices), oldvertex)
                if remove_extravertices(qh, neighbor):
                    np -= 8  # neighborp--: repeat this slot
                degen_redundant_facet(qh, neighbor)
                test_redundant_neighbors(qh, neighbor)
                test_degen_neighbors(qh, neighbor)
        if not flag(oldvertex, VERTEX_deleted_BIT):
            set_flag(oldvertex, VERTEX_deleted_BIT, True)
            set_append(qh, qh_field(qh, QH_del_vertices), oldvertex)
    elif set_size(qh, ptr(oldvertex, VERTEX_neighbors)) == 2:
        zinc_(qh, Zrenameshare)
        if istrace:
            fprintf(qh, 3039, cptr(ferr(qh)), cformat("qh_renamevertex: renaming v%d to v%d in oldfacet f%d for qh_rename_sharedvertex\n"), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)), Int32(facet_id(oldfacet)))
        var np = first_(ptr(oldvertex, VERTEX_neighbors))
        while np and load[UInt64](np):
            var neighbor = load[UInt64](np)
            np += 8
            _ = set_delsorted(ptr(neighbor, FACET_vertices), oldvertex)
            degen_redundant_facet(qh, neighbor)
        set_flag(oldvertex, VERTEX_deleted_BIT, True)
        set_append(qh, qh_field(qh, QH_del_vertices), oldvertex)
    else:
        zinc_(qh, Zrenamepinch)
        if istrace or i32(qh, QH_IStracing) >= 1:
            fprintf(qh, 3040, cptr(ferr(qh)), cformat("qh_renamevertex: renaming pinched v%d to v%d between f%d and f%d\n"), Int32(vertex_id(oldvertex)), Int32(vertex_id(newvertex)), Int32(facet_id(oldfacet)), Int32(facet_id(neighborA)))
        _ = set_delsorted(ptr(oldfacet, FACET_vertices), oldvertex)
        _ = set_del(ptr(oldvertex, VERTEX_neighbors), oldfacet)
        if remove_extravertices(qh, neighborA):
            degen_redundant_facet(qh, neighborA)
    if oldfacet:
        degen_redundant_facet(qh, oldfacet)


def test_appendmerge(qh: UInt64, facet: UInt64, neighbor: UInt64, simplicial: Bool) raises QhullFailure -> Bool:
    """qh_test_appendmerge: appends a merge if facet and neighbor are coplanar or concave."""
    var angle = -REALmax
    var okangle = False
    if u32(qh, QH_SKIPconvex) != 0 and u32(qh, QH_POSTmerging) == 0:
        return False
    if f64(qh, QH_cos_max) < REALmax / 2 and (u32(qh, QH_MERGEexact) == 0 or u32(qh, QH_POSTmerging) != 0):
        angle = getangle(qh, ptr(facet, FACET_normal), ptr(neighbor, FACET_normal))
        okangle = True
        zinc_(qh, Zangletests)
        if angle > f64(qh, QH_cos_max):
            zinc_(qh, Zcoplanarangle)
            appendmergeset(qh, facet, neighbor, MRGanglecoplanar, 0.0, angle)
            if tracing(qh, 2):
                fprintf(qh, 2039, cptr(ferr(qh)), cformat("qh_test_appendmerge: coplanar angle %4.4g between f%d and f%d\n"), Float64(angle), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            return True
    if simplicial or hull_dim(qh) <= 3:
        return test_centrum_merge(qh, facet, neighbor, angle, okangle)
    else:
        return test_nonsimplicial_merge(qh, facet, neighbor, angle, okangle)


def test_centrum_merge(qh: UInt64, facet: UInt64, neighbor: UInt64, angle_in: Float64, okangle: Bool) raises QhullFailure -> Bool:
    """qh_test_centrum_merge: appends a merge if the centrums of facet and neighbor are concave or coplanar."""
    var angle = angle_in
    var dist: Float64
    var dist2: Float64
    var isconcave = False
    var iscoplanar = False
    if not ptr(facet, FACET_center):
        set_ptr(facet, FACET_center, getcentrum(qh, facet))
    zinc_(qh, Zcentrumtests)
    dist = distplane_value(qh, ptr(facet, FACET_center), neighbor)
    var radius = f64(qh, QH_centrum_radius)
    if dist > radius:
        isconcave = True
    elif dist >= -radius:
        iscoplanar = True
    if not ptr(neighbor, FACET_center):
        set_ptr(neighbor, FACET_center, getcentrum(qh, neighbor))
    zinc_(qh, Zcentrumtests)
    dist2 = distplane_value(qh, ptr(neighbor, FACET_center), facet)
    if dist2 > radius:
        isconcave = True
    elif not iscoplanar and dist2 >= -radius:
        iscoplanar = True
    if not isconcave and (not iscoplanar or (u32(qh, QH_MERGEexact) != 0 and u32(qh, QH_POSTmerging) == 0)):
        return False
    if not okangle and u32(qh, QH_ANGLEmerge) != 0:
        angle = getangle(qh, ptr(facet, FACET_normal), ptr(neighbor, FACET_normal))
        zinc_(qh, Zangletests)
    if isconcave and iscoplanar:
        zinc_(qh, Zconcavecoplanarridge)
        if dist > dist2:
            appendmergeset(qh, facet, neighbor, MRGconcavecoplanar, dist, angle)
        else:
            appendmergeset(qh, neighbor, facet, MRGconcavecoplanar, dist2, angle)
        if tracing(qh, 0):
            fprintf(qh, 36, cptr(ferr(qh)), cformat("qh_test_centrum_merge: concave f%d to coplanar f%d, dist %4.4g and reverse dist %4.4g, angle %4.4g during p%d\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)), Float64(dist), Float64(dist2), Float64(angle), Int32(i32(qh, QH_furthest_id)))
    elif isconcave:
        var mergedist = fmax_(dist, dist2)
        zinc_(qh, Zconcaveridge)
        appendmergeset(qh, facet, neighbor, MRGconcave, mergedist, angle)
        if tracing(qh, 0):
            fprintf(qh, 37, cptr(ferr(qh)), cformat("qh_test_centrum_merge: concave f%d to f%d, dist %4.4g and reverse dist %4.4g, angle %4.4g during p%d\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)), Float64(dist), Float64(dist2), Float64(angle), Int32(i32(qh, QH_furthest_id)))
    else:
        var mergedist = fmin_(fabs_(dist), fabs_(dist2))
        zinc_(qh, Zcoplanarcentrum)
        appendmergeset(qh, facet, neighbor, MRGcoplanar, mergedist, angle)
        if tracing(qh, 2):
            fprintf(qh, 2097, cptr(ferr(qh)), cformat("qh_test_centrum_merge: coplanar f%d to f%d dist %4.4g, reverse dist %4.4g angle %4.4g\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)), Float64(dist), Float64(dist2), Float64(angle))
    return True


def test_degen_neighbors(qh: UInt64, facet: UInt64) raises QhullFailure:
    """qh_test_degen_neighbors: appends MRGdegen merges for the neighbors of facet with too few neighbors."""
    if tracing(qh, 4):
        fprintf(qh, 4073, cptr(ferr(qh)), cformat("qh_test_degen_neighbors: test for degenerate neighbors of f%d\n"), Int32(facet_id(facet)))
    var np = first_(ptr(facet, FACET_neighbors))
    while np and load[UInt64](np):
        var neighbor = load[UInt64](np)
        np += 8
        if flag(neighbor, FACET_visible_BIT):
            fprintf(qh, 6359, cptr(ferr(qh)), cformat("qhull internal error (qh_test_degen_neighbors): facet f%d has deleted neighbor f%d (qh.visible_list)\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
            errexit2(qh, qh_ERRqhull, facet, neighbor)
        if flag(neighbor, FACET_degenerate_BIT) or flag(neighbor, FACET_redundant_BIT) or flag(neighbor, FACET_dupridge_BIT):
            continue
        var size = set_size(qh, ptr(neighbor, FACET_neighbors))
        if size < hull_dim(qh):
            appendmergeset(qh, neighbor, neighbor, MRGdegen, 0.0, 1.0)
            if tracing(qh, 2):
                fprintf(qh, 2019, cptr(ferr(qh)), cformat("qh_test_degen_neighbors: f%d is degenerate with %d neighbors.  Neighbor of f%d.\n"), Int32(facet_id(neighbor)), Int32(size), Int32(facet_id(facet)))


def test_nonsimplicial_merge(qh: UInt64, facet: UInt64, neighbor: UInt64, angle_in: Float64, okangle: Bool) raises QhullFailure -> Bool:
    """qh_test_nonsimplicial_merge: appends a merge if non-simplicial facet and neighbor are concave, coplanar or twisted."""
    var angle = angle_in
    var dist: Float64
    var dist2: Float64
    var mindist = Array[Float64, 1](fill=0.0)
    var maxdist = Array[Float64, 1](fill=0.0)
    var mindist2 = Array[Float64, 1](fill=0.0)
    var maxdist2 = Array[Float64, 1](fill=0.0)
    var isconcave = False
    var iscoplanar = False
    var maybeconvex = False
    var isredundant = False
    var maxvertex: UInt64 = 0
    var maxvertex2: UInt64 = 0
    var maxoutside = fmax_(f64(neighbor, FACET_maxoutside), f64(qh, QH_ONEmerge) + f64(qh, QH_DISTround))
    maxoutside = fmax_(maxoutside, f64(facet, FACET_maxoutside))
    var clearlyconcave = RATIOconcavehorizon * maxoutside
    var minvertex = fmax_(-f64(qh, QH_min_vertex), f64(qh, QH_MAXcoplanar))
    var clearlyconvex = RATIOconvexmerge * minvertex
    var coplanarcentrum: Float64
    if u32(qh, QH_MERGEexact) != 0 and u32(qh, QH_POSTmerging) == 0 and (
            Int(bits(facet, FACET_nummerge_BIT, FACET_nummerge_WIDTH)) > MAXcoplanarcentrum
            or Int(bits(neighbor, FACET_nummerge_BIT, FACET_nummerge_WIDTH)) > MAXcoplanarcentrum):
        coplanarcentrum = maxoutside
    else:
        coplanarcentrum = f64(qh, QH_centrum_radius)
    if not ptr(facet, FACET_center):
        set_ptr(facet, FACET_center, getcentrum(qh, facet))
    zinc_(qh, Zcentrumtests)
    dist = distplane_value(qh, ptr(facet, FACET_center), neighbor)
    if dist > coplanarcentrum:
        isconcave = True
    elif dist >= -f64(qh, QH_centrum_radius):
        iscoplanar = True
    elif dist < -clearlyconvex:
        maybeconvex = True
    if not ptr(neighbor, FACET_center):
        set_ptr(neighbor, FACET_center, getcentrum(qh, neighbor))
    zinc_(qh, Zcentrumtests)
    dist2 = distplane_value(qh, ptr(neighbor, FACET_center), facet)
    if dist2 > coplanarcentrum:
        isconcave = True
    elif dist2 >= -f64(qh, QH_centrum_radius):
        iscoplanar = True
    elif dist2 < -clearlyconvex:
        if maybeconvex:
            return False
        maybeconvex = True
    if isconcave:
        if not okangle and u32(qh, QH_ANGLEmerge) != 0:
            angle = getangle(qh, ptr(facet, FACET_normal), ptr(neighbor, FACET_normal))
            zinc_(qh, Zangletests)
        var mergedist = fmax_(dist, dist2)
        zinc_(qh, Zconcaveridge)
        appendmergeset(qh, facet, neighbor, MRGconcave, mergedist, angle)
        if tracing(qh, 0):
            fprintf(qh, 18, cptr(ferr(qh)), cformat("qh_test_nonsimplicial_merge: concave centrum for f%d or f%d, dist %4.4g and reverse dist %4.4g, angle %4.4g during p%d\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)), Float64(dist), Float64(dist2), Float64(angle), Int32(i32(qh, QH_furthest_id)))
        return True
    if maybeconvex:
        if dist < -clearlyconvex:
            maxdist[0] = dist
            mindist[0] = dist
            maxvertex2 = furthestvertex(qh, neighbor, facet, out_ptr(maxdist2), out_ptr(mindist2))
            if not maxvertex2:
                appendmergeset(qh, neighbor, facet, MRGredundant, maxdist2[0], ANGLEnone)
                isredundant = True
        else:
            maxdist2[0] = dist2
            mindist2[0] = dist2
            maxvertex = furthestvertex(qh, facet, neighbor, out_ptr(maxdist), out_ptr(mindist))
            if not maxvertex:
                appendmergeset(qh, facet, neighbor, MRGredundant, maxdist[0], ANGLEnone)
                isredundant = True
    else:
        maxvertex = furthestvertex(qh, facet, neighbor, out_ptr(maxdist), out_ptr(mindist))
        if maxvertex:
            maxvertex2 = furthestvertex(qh, neighbor, facet, out_ptr(maxdist2), out_ptr(mindist2))
            if not maxvertex2:
                appendmergeset(qh, neighbor, facet, MRGredundant, maxdist2[0], ANGLEnone)
                isredundant = True
            elif mindist[0] < -clearlyconvex or mindist2[0] < -clearlyconvex:
                maybeconvex = True
        else:
            appendmergeset(qh, facet, neighbor, MRGredundant, maxdist[0], ANGLEnone)
            isredundant = True
    if isredundant:
        zinc_(qh, Zredundantmerge)
        return True
    if maxdist[0] > clearlyconcave or maxdist2[0] > clearlyconcave:
        isconcave = True
    elif maybeconvex:
        if maxdist[0] > maxoutside or maxdist2[0] > maxoutside:
            isconcave = True
    if not isconcave and u32(qh, QH_MERGEexact) != 0 and u32(qh, QH_POSTmerging) == 0:
        return False
    var maxcoplanar = f64(qh, QH_MAXcoplanar)
    if isconcave and not iscoplanar:
        if maxdist[0] < maxoutside and (-maxcoplanar != 0.0 or (maxdist2[0] < maxoutside and mindist2[0] >= -maxcoplanar)):
            iscoplanar = True
    elif not iscoplanar:
        if mindist[0] >= -maxcoplanar or mindist2[0] >= -maxcoplanar:
            iscoplanar = True
    if not isconcave and not iscoplanar:
        return False
    if not okangle and u32(qh, QH_ANGLEmerge) != 0:
        angle = getangle(qh, ptr(facet, FACET_normal), ptr(neighbor, FACET_normal))
        zinc_(qh, Zangletests)
    if isconcave and maybeconvex:
        zinc_(qh, Ztwistedridge)
        if maxdist[0] > maxdist2[0]:
            appendmergeset(qh, facet, neighbor, MRGtwisted, maxdist[0], angle)
        else:
            appendmergeset(qh, neighbor, facet, MRGtwisted, maxdist2[0], angle)
        if tracing(qh, 0):
            fprintf(qh, 27, cptr(ferr(qh)), cformat("qh_test_nonsimplicial_merge: twisted concave f%d v%d to f%d v%d, dist %4.4g and reverse dist %4.4g, angle %4.4g during p%d\n"), Int32(facet_id(facet)), Int32(getid_(maxvertex)), Int32(facet_id(neighbor)), Int32(getid_(maxvertex2)), Float64(maxdist[0]), Float64(maxdist2[0]), Float64(angle), Int32(i32(qh, QH_furthest_id)))
    elif isconcave and iscoplanar:
        zinc_(qh, Zconcavecoplanarridge)
        if maxdist[0] > maxdist2[0]:
            appendmergeset(qh, facet, neighbor, MRGconcavecoplanar, maxdist[0], angle)
        else:
            appendmergeset(qh, neighbor, facet, MRGconcavecoplanar, maxdist2[0], angle)
        if tracing(qh, 0):
            fprintf(qh, 28, cptr(ferr(qh)), cformat("qh_test_nonsimplicial_merge: concave coplanar f%d v%d to f%d v%d, dist %4.4g and reverse dist %4.4g, angle %4.4g during p%d\n"), Int32(facet_id(facet)), Int32(getid_(maxvertex)), Int32(facet_id(neighbor)), Int32(getid_(maxvertex2)), Float64(maxdist[0]), Float64(maxdist2[0]), Float64(angle), Int32(i32(qh, QH_furthest_id)))
    elif isconcave:
        var mergedist = fmax_(maxdist[0], maxdist2[0])
        zinc_(qh, Zconcaveridge)
        appendmergeset(qh, facet, neighbor, MRGconcave, mergedist, angle)
        if tracing(qh, 0):
            fprintf(qh, 29, cptr(ferr(qh)), cformat("qh_test_nonsimplicial_merge: concave f%d v%d to f%d v%d, dist %4.4g and reverse dist %4.4g, angle %4.4g during p%d\n"), Int32(facet_id(facet)), Int32(getid_(maxvertex)), Int32(facet_id(neighbor)), Int32(getid_(maxvertex2)), Float64(maxdist[0]), Float64(maxdist2[0]), Float64(angle), Int32(i32(qh, QH_furthest_id)))
    else:
        var mergedist = fmax_(fmax_(maxdist[0], maxdist2[0]), fmax_(-mindist[0], -mindist2[0]))
        zinc_(qh, Zcoplanarcentrum)
        appendmergeset(qh, facet, neighbor, MRGcoplanar, mergedist, angle)
        if tracing(qh, 2):
            fprintf(qh, 2099, cptr(ferr(qh)), cformat("qh_test_nonsimplicial_merge: coplanar f%d v%d to f%d v%d, dist %4.4g and reverse dist %4.4g, angle %4.4g during p%d\n"), Int32(facet_id(facet)), Int32(getid_(maxvertex)), Int32(facet_id(neighbor)), Int32(getid_(maxvertex2)), Float64(maxdist[0]), Float64(maxdist2[0]), Float64(angle), Int32(i32(qh, QH_furthest_id)))
    return True


def test_redundant_neighbors(qh: UInt64, facet: UInt64) raises QhullFailure:
    """qh_test_redundant_neighbors: appends MRGredundant merges for neighbors whose vertices are all in facet."""
    if tracing(qh, 4):
        fprintf(qh, 4022, cptr(ferr(qh)), cformat("qh_test_redundant_neighbors: test neighbors of f%d vertex_visit %d\n"), Int32(facet_id(facet)), Int32(u32(qh, QH_vertex_visit) + 1))
    var size = set_size(qh, ptr(facet, FACET_neighbors))
    if size < hull_dim(qh):
        appendmergeset(qh, facet, facet, MRGdegen, 0.0, 1.0)
        if tracing(qh, 2):
            fprintf(qh, 2017, cptr(ferr(qh)), cformat("qh_test_redundant_neighbors: f%d is degenerate with %d neighbors.\n"), Int32(facet_id(facet)), Int32(size))
    else:
        set_u32(qh, QH_vertex_visit, u32(qh, QH_vertex_visit) + 1)
        var vertex_visit = u32(qh, QH_vertex_visit)
        var vp = first_(ptr(facet, FACET_vertices))
        while vp and load[UInt64](vp):
            set_u32(load[UInt64](vp), VERTEX_visitid, vertex_visit)
            vp += 8
        var np = first_(ptr(facet, FACET_neighbors))
        while np and load[UInt64](np):
            var neighbor = load[UInt64](np)
            np += 8
            if flag(neighbor, FACET_visible_BIT):
                fprintf(qh, 6360, cptr(ferr(qh)), cformat("qhull internal error (qh_test_redundant_neighbors): facet f%d has deleted neighbor f%d (qh.visible_list)\n"), Int32(facet_id(facet)), Int32(facet_id(neighbor)))
                errexit2(qh, qh_ERRqhull, facet, neighbor)
            if flag(neighbor, FACET_degenerate_BIT) or flag(neighbor, FACET_redundant_BIT) or flag(neighbor, FACET_dupridge_BIT):
                continue
            if flag(facet, FACET_flipped_BIT) and not flag(neighbor, FACET_flipped_BIT):
                continue
            var allin = True
            vp = first_(ptr(neighbor, FACET_vertices))
            while vp and load[UInt64](vp):
                if u32(load[UInt64](vp), VERTEX_visitid) != vertex_visit:
                    allin = False
                    break
                vp += 8
            if allin:
                appendmergeset(qh, neighbor, facet, MRGredundant, 0.0, 1.0)
                if tracing(qh, 2):
                    fprintf(qh, 2018, cptr(ferr(qh)), cformat("qh_test_redundant_neighbors: f%d is contained in f%d.  merge\n"), Int32(facet_id(neighbor)), Int32(facet_id(facet)))


def test_vneighbors(qh: UInt64) raises QhullFailure -> Bool:
    """qh_test_vneighbors: tests the vertex neighbors of new facets for convexity; True if merges were appended."""
    var nummerges: Int32 = 0
    if tracing(qh, 1):
        fprintf(qh, 1015, cptr(ferr(qh)), cformat("qh_test_vneighbors: testing vertex neighbors for convexity\n"))
    if u32(qh, QH_VERTEXneighbors) == 0:
        vertexneighbors(qh)
    var newfacet = ptr(qh, QH_newfacet_list)
    while newfacet and ptr(newfacet, FACET_next):
        set_flag(newfacet, FACET_seen_BIT, False)
        newfacet = ptr(newfacet, FACET_next)
    newfacet = ptr(qh, QH_newfacet_list)
    while newfacet and ptr(newfacet, FACET_next):
        set_flag(newfacet, FACET_seen_BIT, True)
        set_u32(newfacet, FACET_visitid, u32(qh, QH_visit_id))
        set_u32(qh, QH_visit_id, u32(qh, QH_visit_id) + 1)
        var np = first_(ptr(newfacet, FACET_neighbors))
        while np and load[UInt64](np):
            set_u32(newfacet, FACET_visitid, u32(qh, QH_visit_id))  # as in C: sets newfacet, not neighbor
            np += 8
        var vp = first_(ptr(newfacet, FACET_vertices))
        while vp and load[UInt64](vp):
            var vertex = load[UInt64](vp)
            vp += 8
            var vn = first_(ptr(vertex, VERTEX_neighbors))
            while vn and load[UInt64](vn):
                var neighbor = load[UInt64](vn)
                vn += 8
                if flag(neighbor, FACET_seen_BIT) or u32(neighbor, FACET_visitid) == u32(qh, QH_visit_id):
                    continue
                if test_appendmerge(qh, newfacet, neighbor, False):
                    nummerges += 1
        newfacet = ptr(newfacet, FACET_next)
    zadd_(qh, Ztestvneighbor, nummerges)
    if tracing(qh, 1):
        fprintf(qh, 1016, cptr(ferr(qh)), cformat("qh_test_vneighbors: found %d non-convex, vertex neighbors\n"), Int32(nummerges))
    return nummerges > 0


def tracemerge(qh: UInt64, facet1: UInt64, facet2: UInt64, mergetype: Int32) raises QhullFailure:
    """qh_tracemerge: traces and checks the result of merging facet1 into facet2."""
    var waserror = Array[UInt32, 1](fill=0)
    var mergename = mergetype_name(mergetype)
    if i32(qh, QH_IStracing) >= 4:
        errprint(qh, cstr("MERGED"), facet2, 0, 0, 0)
    var tracefacet = ptr(qh, QH_tracefacet)
    var tracevertex = ptr(qh, QH_tracevertex)
    if facet2 == tracefacet or (tracevertex and flag(tracevertex, VERTEX_newfacet_BIT)):
        fprintf(qh, 8085, cptr(ferr(qh)), cformat("qh_tracemerge: trace facet and vertex after merge of f%d into f%d type %d (%s), furthest p%d\n"), Int32(facet_id(facet1)), Int32(facet_id(facet2)), Int32(mergetype), cptr(mergename), Int32(i32(qh, QH_furthest_id)))
        if facet2 != tracefacet:
            var f2: UInt64 = 0
            if tracevertex and ptr(tracevertex, VERTEX_neighbors):
                f2 = load[UInt64](first_(ptr(tracevertex, VERTEX_neighbors)))
            errprint(qh, cstr("TRACE"), tracefacet, f2, 0, tracevertex)
    if tracevertex:
        if flag(tracevertex, VERTEX_deleted_BIT):
            fprintf(qh, 8086, cptr(ferr(qh)), cformat("qh_tracemerge: trace vertex deleted at furthest p%d\n"), Int32(i32(qh, QH_furthest_id)))
        else:
            checkvertex(qh, tracevertex, UInt32(ALL), out_ptr(waserror))
    if tracefacet and ptr(tracefacet, FACET_normal) and not flag(tracefacet, FACET_visible_BIT):
        checkfacet(qh, tracefacet, 1, out_ptr(waserror))
    if u32(qh, QH_CHECKfrequently) != 0 or i32(qh, QH_IStracing) >= 4:
        if i32(qh, QH_IStracing) >= 4 and i32(qh, QH_num_facets) < 500:
            printlists(qh)
        checkfacet(qh, facet2, 1, out_ptr(waserror))
    if waserror[0] != 0:
        errexit(qh, qh_ERRqhull)


def tracemerging(qh: UInt64) raises QhullFailure:
    """qh_tracemerging: prints the merge progress (time, CPU seconds, merged facets)."""
    set_i32(qh, QH_mergereport, zval_(qh, Ztotmerge))
    var tp = local_tm()
    var cpu = Float64(cpu_clock())
    cpu /= SECticks
    var total = zval_(qh, Ztotmerge) - zval_(qh, Zcyclehorizon) + zval_(qh, Zcyclefacettot)
    fprintf(qh, 8087, cptr(ferr(qh)), cformat("\nAt %d:%d:%d & %2.5g CPU secs, qhull has merged %d facets with max_outside %2.2g, min_vertex %2.2g.\n  The hull contains %d facets and %d vertices.\n"), Int32(load[Int32](tp + 8)), Int32(load[Int32](tp + 4)), Int32(load[Int32](tp)), Float64(cpu), Int32(total), Float64(f64(qh, QH_max_outside)), Float64(f64(qh, QH_min_vertex)), Int32(i32(qh, QH_num_facets) - i32(qh, QH_num_visible)), Int32(i32(qh, QH_num_vertices) - set_size(qh, ptr(qh, QH_del_vertices))))


def updatetested(qh: UInt64, facet1: UInt64, facet2: UInt64) raises QhullFailure:
    """qh_updatetested: clears the tested flags after merging facet1 into facet2; drops facet2.center if stale."""
    set_flag(facet2, FACET_tested_BIT, False)
    var rp = first_(ptr(facet1, FACET_ridges))
    while rp and load[UInt64](rp):
        set_flag(load[UInt64](rp), RIDGE_tested_BIT, False)
        rp += 8
    if not ptr(facet2, FACET_center):
        return
    var size = set_size(qh, ptr(facet2, FACET_vertices))
    if not flag(facet2, FACET_keepcentrum_BIT):
        if size > hull_dim(qh) + MAXnewcentrum:
            set_flag(facet2, FACET_keepcentrum_BIT, True)
            zinc_(qh, Zwidevertices)
    elif size <= hull_dim(qh) + MAXnewcentrum:
        if size == hull_dim(qh) or u32(qh, QH_POSTmerging) != 0:
            set_flag(facet2, FACET_keepcentrum_BIT, False)
    if not flag(facet2, FACET_keepcentrum_BIT):
        mem_free(qh, ptr(facet2, FACET_center), i32(qh, QH_normal_size))
        set_ptr(facet2, FACET_center, 0)
        rp = first_(ptr(facet2, FACET_ridges))
        while rp and load[UInt64](rp):
            set_flag(load[UInt64](rp), RIDGE_tested_BIT, False)
            rp += 8


def vertexridges(qh: UInt64, vertex: UInt64, allneighbors: UInt32) raises QhullFailure -> UInt64:
    """qh_vertexridges: temporary set of the ridges containing vertex."""
    var ridges = Array[UInt64, 1](fill=set_temp(qh, i32(qh, QH_TEMPsize)))
    set_u32(qh, QH_visit_id, u32(qh, QH_visit_id) + 2)
    var visit = u32(qh, QH_visit_id)
    var np = first_(ptr(vertex, VERTEX_neighbors))
    while np and load[UInt64](np):
        set_u32(load[UInt64](np), FACET_visitid, visit)
        np += 8
    np = first_(ptr(vertex, VERTEX_neighbors))
    while np and load[UInt64](np):
        var neighbor = load[UInt64](np)
        np += 8
        if load[UInt64](np) or allneighbors != 0:
            vertexridges_facet(qh, vertex, neighbor, out_ptr(ridges))
    if u32(qh, QH_PRINTstatistics) != 0 or i32(qh, QH_IStracing) != 0:
        var size = set_size(qh, ridges[0])
        zinc_(qh, Zvertexridge)
        zadd_(qh, Zvertexridgetot, size)
        zmax_(qh, Zvertexridgemax, size)
        if tracing(qh, 3):
            fprintf(qh, 3011, cptr(ferr(qh)), cformat("qh_vertexridges: found %d ridges for v%d\n"), Int32(size), Int32(vertex_id(vertex)))
    return ridges[0]


def vertexridges_facet(qh: UInt64, vertex: UInt64, facet: UInt64, ridges: SetOut) raises QhullFailure:
    """qh_vertexridges_facet: appends the ridges of facet with vertex and a visited neighbor."""
    var last_i = hull_dim(qh) - 2
    var visit = u32(qh, QH_visit_id)
    var rp = first_(ptr(facet, FACET_ridges))
    while rp and load[UInt64](rp):
        var ridge = load[UInt64](rp)
        rp += 8
        var neighbor = otherfacet_(ridge, facet)
        if u32(neighbor, FACET_visitid) == visit:
            var rverts = ptr(ridge, RIDGE_vertices)
            if load[UInt64](first_(rverts)) == vertex:
                set_append(qh, ridges, ridge)
            elif last_i > 2:
                var second = load[UInt64](first_(rverts) + 8)
                var last = load[UInt64](elem_addr(rverts, last_i))
                if vertex_id(second) >= vertex_id(vertex) and vertex_id(last) <= vertex_id(vertex):
                    if second == vertex or last == vertex:
                        set_append(qh, ridges, ridge)
                    elif set_in(rverts, vertex) != 0:
                        set_append(qh, ridges, ridge)
            elif load[UInt64](elem_addr(rverts, last_i)) == vertex or (
                    last_i > 1 and load[UInt64](first_(rverts) + 8) == vertex):
                set_append(qh, ridges, ridge)
    set_u32(facet, FACET_visitid, visit - 1)


def willdelete(qh: UInt64, facet: UInt64, replace: UInt64) raises QhullFailure:
    """qh_willdelete: moves facet to qh.visible_list with its replacement; clears f.neighbors and f.ridges."""
    if tracing(qh, 4):
        fprintf(qh, 4081, cptr(ferr(qh)), cformat("qh_willdelete: move f%d to visible list, set its replacement as f%d, and clear f.neighbors and f.ridges\n"), Int32(facet_id(facet)), Int32(getid_(replace)))
    if not ptr(qh, QH_visible_list) and ptr(qh, QH_newfacet_list):
        fprintf(qh, 6378, cptr(ferr(qh)), cformat("qhull internal error (qh_willdelete): expecting qh.visible_list at before qh.newfacet_list f%d.   Got NULL\n"), Int32(facet_id(ptr(qh, QH_newfacet_list))))
        errexit2(qh, qh_ERRqhull, 0, 0)
    removefacet(qh, facet)
    prependfacet(qh, facet, qh_field(qh, QH_visible_list))
    set_i32(qh, QH_num_visible, i32(qh, QH_num_visible) + 1)
    set_flag(facet, FACET_visible_BIT, True)
    set_ptr(facet, FACET_f, replace)
    if ptr(facet, FACET_ridges):
        store[UInt64](first_(ptr(facet, FACET_ridges)), 0)
    if ptr(facet, FACET_neighbors):
        store[UInt64](first_(ptr(facet, FACET_neighbors)), 0)
